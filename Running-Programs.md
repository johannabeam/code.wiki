### ANGSD and NGSADMIX ###

Running these programs is great for low coverage (0.5-~5x) genomic data because it uses genotype likelihoods instead of hard-called genotypes like bcftools, GATK, and others. It also uses .bam files instead of vcf and filtered vcf files, meaning there is less wait time to get some results. 

There are two basic steps to running these two programs. First, you must compute the genotype likelihoods using angsd. This is fairly simple. You provide a file list that has the paths to each of your bam files on separate lines and name it something like bam.filelist. You can customize the parameters as you see fit, but this is fairly standard. You might want to adjust the SNP p-value depending on your data. 
This step may take some time depending on how many files you have. With smaller sample sizes (less than 30), it's pretty fast (less than 12 hours). Be sure to give the job enough memory though (I run this with 10 tasks per node and 20G memory per task. It is a greedy program.)

```
source ~/.bashrc
mamba activate pipeline

angsd -GL 2 -out genolike -nThreads 10 -doGlf 2 -doMajorMinor 1 -SNP_pval 1e-6 -doMaf 1  -bam /path/to/list/of/files/bam.filelist
```

This will output a few files: `genolike.arg`, `genolike.mafs.gz`, and `genolike.beagle.gz` (depending on what you name them with the `-out` command). NGSAdmix just uses the `genolike.beagle.gz` for its analysis. The K-value (number of populations) in this case is 2. I haven't made a loop yet to run through a bunch of K-values in one script (yet), but I suppose it could be done fairly easily, depending again on how much memory and the number of threads you have available. This script took me about 30-some hours to run for 69 samples, so I expect it to take a whole lot more for the 247 that I am using currently. Also, make sure the number of threads `-P` is equal to the number of tasks per node in your job submission script.

```
source ~/.bashrc
mamba activate pipeline

NGSadmix -likes /path/to/genolike/file/genolike.beagle.gz -K 2 -o ybch_ngsadmixk2 -minMaf 0.05 -P 10
```

### PCA PLOTS, WINDOWED FST PLOTS, AND TRIANGLE PLOTS ###

Before I run some of these plots, I like to have an ideal on how many populations there are, or at least what the ancestry composition is for the triangle hybrid index plots. I do all my plotting in R, but some of these figures do require you to make a few more input files for the programs.

**PCA Plots**

The input to the PCA plots is just your filtered vcf file! If that file is too large, though, it may take too long to read in and crash R. I run this on the cluster so I can allocate a lot of resources to R.
I use SNPRelate, which is easy to install and use to make the plots. You can read in a csv file that has a list of your sample names along with the color you want them to be, well, colored. I put these in as hex codes so they are totally customizable.
You do have to manually input the variance proportion into the labels on the plot after computing them, though. And you can omit or delete the last line of the plot with the text function if you do not want to have sample labels on all of your points.

```
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("SNPRelate")


library("SNPRelate")
vcf.fn<-"ybch_2023_2024_filtered_mm75_mq_30.recode.vcf"
snpgdsVCF2GDS(vcf.fn, "ybch_nomaf.gds",  method="biallelic.only")
new_genofile <- snpgdsOpen("ybch_nomaf.gds")
pca<-snpgdsPCA(new_genofile,autosome.only = F, remove.monosnp = F)

pca$sample.id # a check just to verify
species.colors<-read.csv("species_file.csv",header = T,stringsAsFactors = F)

# variance proportion (%)
pc.percent <- pca$varprop*100
head(round(pc.percent, 2))

#trying to get PC1 to flip, if you want to reverse anything in the plot
pca$eigenvect[,1] <- -1*pca$eigenvect[,1]

# Plot the PCA
pdf(file='ybch_nomaf_pca_PC2_3.pdf', height=10, width=10, useDingbats = F)
plot(pca$eigenvect[,1],pca$eigenvect[,2] ,col=alpha(species.colors$color, 0.7), 
     pch=19,cex=2,
     main = "YBCH Whole Genome, 55,447,471 SNPs" ,
     xlab = "PC1 2.4% variance",ylab = "PC2 2.29% variance") 
text(pca$eigenvect[,1], pca$eigenvect[,2], labels=pca$sample.id, pos=4, cex=0.1)
dev.off()
```

**FST Plots**

For these, you will first need to compute fst values for your two "parental" or comparison species. I do this with vcftools, and it doesn't take particularly long. You can compute fst values for every single SNP, but your file will be quite large, so I do it for 10kb windows `--fst-window-size 10000` instead. You can also do it for a select chromosome if you wish `--chr chr2`.


```
source ~/.bashrc
conda activate pipeline

vcftools --gzvcf /path/to/vcf/ybch_filtered_mm75_mq_30.recode.vcf.gz --weir-fst-pop /path/to/txt/of/pop1/eastern_haplo.txt --weir-fst-pop /path/to/txt/of/pop2/western_haplo.txt --fst-window-size 10000 --chr chr2 --out ybch_allo_easternAA_easternBB_10kb_chr2
```

Now we can run the actual package in R, using qqman. It is also pretty quick.

```
#Install or load the qqman package
#Read in your fst file

FILE<-read.table("ybch_filtered.windowed.weir.fst",header =  T,stringsAsFactors = F)
str(FILE)
NEW_FILE<-FILE



head(NEW_FILE)
#add a snps column and bind it to the dataframe
snps<-c()
for (i in 1:length(NEW_FILE[,1])){
  snps[i]<-i
}
NEW_FILE<-cbind(NEW_FILE,snps)

#Rename the columns to be consistent
names(NEW_FILE)<-c("CHR","BIN_START","BIN_END","N_VARIANTS","W_FST","FST")

#Change all the chromosome names to be numbers
NEW_FILE$CHR <- sub("^chr", "", NEW_FILE$CHR)
NEW_FILE$CHR <- sub("^scaffold", "", NEW_FILE$CHR)
NEW_FILE$CHR <- sub("1a", "1.5", NEW_FILE$CHR) # 1A has to be changed to something unique
NEW_FILE$CHR <- sub("4a", "4.5", NEW_FILE$CHR)
NEW_FILE$CHR <- sub("z", "30", NEW_FILE$CHR)
NEW_FILE$CHR <- sub("mito", "31", NEW_FILE$CHR)
NEW_FILE$CHR<-as.numeric(NEW_FILE$CHR) #now change the column into numeric

# Check for missing values in CHR and Fst columns
any(is.na(NEW_FILE$CHR))
any(is.na(NEW_FILE$Fst))

unique(NEW_FILE$CHR)

str(NEW_FILE)

NEW_FILE$CHR<-as.numeric(chroms)

head(NEW_FILE)

pdf("ybch_fst_plot_newnames.pdf",width=20,height=10)
manhattan(subset(subsetted), bp= "BIN_START", snp="N_VARIANTS", chr="CHR", p="W_FST", ylab = "FST", chrlabs=c("1","1a","2","3","4","4a","5","6","7","8","9","10","11","12","13","14","15","17","18","19","20","21","22","23","24","25","26","27","28","29","Z"), logp = FALSE, genomewideline = FALSE, suggestiveline = F, main = "virens v auricollis")
dev.off()



pdf("ybch_fst_regions_plot.pdf",width=20,height=10)
manhattan(NEW_FILE, bp= "BIN_START",chr="CHR", p="FST", ylab = "FST", logp = FALSE, genomewideline = FALSE, suggestiveline = F, main = "virens v auricollis")
dev.off()



##NEW CODE FOR Z CHROM
zchrom <- FILE[37558:40487,]

head(zchrom)
#add a snps column and bind it to the dataframe
snps<-c()
for (i in 1:length(NEW_FILE[,1])){
  snps[i]<-i
}
NEW_FILE<-cbind(NEW_FILE,snps)

#Rename the columns to be consistent
names(zchrom)<-c("CHR","BIN_START","BIN_END","N_VARIANTS","W_FST","FST")

#Change all the chromosome names to be numbers
NEW_FILE$CHR <- sub("^chr", "", NEW_FILE$CHR)
NEW_FILE$CHR <- sub("^scaffold", "", NEW_FILE$CHR)
NEW_FILE$CHR <- sub("1a", "1.5", NEW_FILE$CHR) # 1A has to be changed to something unique
NEW_FILE$CHR <- sub("4a", "4.5", NEW_FILE$CHR)
zchrom$CHR <- sub("chrz", "30", zchrom$CHR)
NEW_FILE$CHR <- sub("mito", "31", NEW_FILE$CHR)
NEW_FILE$CHR<-as.numeric(NEW_FILE$CHR) #now change the column into numeric

subsetted <- NEW_FILE[1:40487,]
40487

# Check for missing values in CHR and Fst columns
any(is.na(NEW_FILE$CHR))
any(is.na(NEW_FILE$Fst))

zchrom$CHR<-as.numeric(zchrom$CHR)

pdf("ybch_fst_plot_zchrom.pdf",width=20,height=10)
manhattan(zchrom, bp= "BIN_START", snp="N_VARIANTS", chr="CHR", p="W_FST", ylab = "FST", logp = FALSE, genomewideline = FALSE, suggestiveline = F, main = "virens v auricollis")
dev.off()
```
Yay! Now you've made a few different types of plots.

**Triangle Plots**

Triangle plots use heterozygosity values and estimates of hybrid index to plot ancestry proportions of hybrid populations. I use this for my chat data, because there is a hybrid zone.
