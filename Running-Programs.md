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

If you want to also make a PCA plot with the angsd genotype likelihoods, you can use the following code to do so. The `-e` flag denotes have many eigenvectors you want (though I'm pretty sure it calculates all of them...?). The `-t` flag is for how many threads you have (if you are running this on a cluster, make sure this matches how many cores you are using). Finally, if your sample size is low (I've found <100), you may need to increase the number of iterations (I think the default is 100) so that it converges. I tried 500 iterations in this case. Oh, and the output flag `-o` only needs a name/path for the file, and not a file type extension.
```
pcangsd -b /path/to/beagle/file/species.beagle.gz -e 4 -t 5 --iter 500 -o /path/to/output/species
```
NOTE: these programs DO NOT make the plots themselves, but only the *input* files for the plots! You will have to use R to make the plots themselves, which I will outline below as well.

**PLOTTING NGSADMIX AND PCANGSD RESULTS**
All plotting I do is in R for simplicity. You can of course use a different program to make your plots. I find R is suitable enough to make plots for my use/publication.
```
colors<-read.csv("hz_file.csv",header = T,stringsAsFactors = F) # Read in your color file. Format should just be a header with sample, color and the sample IDs and hex codes for colors.
C <- as.matrix(read.table("pcangsd_YBCH_hz_itertest.cov")) # This is your .cov file the is the output from pcangsd
e <- eigen(C) #Run an eigen function

eigs <- e$values^2
eigs[2]/sum(eigs)

e$values/sum(e$values)

pc.percent <- e$vectors*100
head(round(pc.percent, 2)) # Find the percent variation explained by various eigenvectors


pdf("PCAngsd1.pdf")
# Assuming 'e' and 'pop' are your data frames. This will make a fairly simple plot.
plot(e$vectors[,], pch = 20, cex=3, col = colors$color, xlab = "PC1, 10.72% variance", ylab = "PC2, 2.84% variance", main = "YBCH Contact Zone", cex.axis = 0.5)
text(e$vectors[,1], e$vector[,2], labels=colors$sample, pos=4, cex=0.4) # This adds IDs to the points so you know which are which. It is optional.
dev.off()


# To look at other eigenvectors, we can extract them to make a plot
# Extract eigenvectors 1 through 4
eigenvector1 <- e$vectors[, 1]  # First eigenvector (PC1)
eigenvector2 <- e$vectors[, 2]  # Second eigenvector (PC2)
eigenvector3 <- e$vectors[, 3]  # Third eigenvector (PC3)
eigenvector4 <- e$vectors[, 4]  # Fourth eigenvector (PC4)

# Optionally flip vector one to make it look nicer (this is just aesthetics)
e$vectors[,1] <- -1*e$vector[,1]

# Create a scatter plot of eigenvector 1 vs eigenvector 2. This is the more sophisticated looking plot with a fancy legend and everything. 
# You can customize where on the plot the legend sits. For my plot, it worked nicely to have this as bottomleft.
plot(eigenvector1, eigenvector2, pch = 21, cex = 3, 
     col = "black", 
     bg = colors$color,
     xlab = "PC1 %", ylab = "PC2 %", 
     main = "YBCH Contact Zone 43,578,580 SNPs", cex.axis = 0.5)
text(e$vectors[,1], e$vector[,2], labels=colors$sample, pos=4, cex=0.4)
legend("bottomleft",  # Position of the legend (can be "topright", "bottomleft", or specific coordinates like c(x, y))
       legend = c("Western", "Eastern", "Hybrids"),  # Text labels for the categories (replace with your own labels)
       fill = c("#004488", "#5aae61", "#df65a6"),  # Colors for each category (match with your `colors$color` or other color vectors)
       title = "Legend",  # Title of the legend
       cex = 1,  # Font size of the legend text
       bty = "o",  # No border around the legend (use "o" for a border)
       box.lwd = 2,  # Set the border line width if you want a border (only if bty = "o")
       box.col = "black",  # Color of the box
       border = "black"
)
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
The inputs for this are a filtered vcf file, such as the ones we've used before in the tutorial, and a pop file that has population assignment for each sample in csv format. These should be labeled as P1, P2, BC1, BC2, or F1, F2 for parental populations, backcrosses, and first or second generation hybrids. 

```
library(triangulaR) # You'll just need these two packages 
library(vcfR)

# Read in the data and make the popmap. You can have these in the same csv file, but I had this info in to separate files and just combined them.
pop <- read.csv("pop.csv") # pop assignment file
species.colors<-read.csv("hz_longnames.csv",header = T,stringsAsFactors = F) # this just has the sample ID
id <- species.colors$sample
popmap <- data.frame(id, pop) # Make a dataframe with the ID and the pop assignments
str(popmap)


# Read in data
vcfRdata <- read.vcfR("ybch_hz_mm80_mq_30_maf01.recode.vcf", verbose=T) # Read in your vcf file

# Check to see what the individual names are
individuals_vcfR <- colnames(vcfRdata@gt) # Your file names here MUST match those in the popmap exactly. Check this here.
print(individuals_vcfR)

vcfR.diff90 <- alleleFreqDiff(vcfR = vcfRdata, pm = popmap, p1 = "P1", p2 = "P2", difference = 0.90) # First step of the triangulaR, looking for differences. Name files if you are trying different allele frequencies!

hi.het <- hybridIndex(vcfR = vcfR.diff90, pm = popmap, p1 = "P1", p2 = "P2") # Calculate the hybrid index and heterozygosity values

# Generate colors (This is the color palette for the chats!)
cols <- c("#eecc66", "#df65a6", "#004488","#5aae61") 

# View triangle plot
triangle.plot(hi.het, colors = cols, cex=5, alpha = 0.8)
text(hi.het[,1], hi.het[,2], labels = popmap$id, cex = 1.5, col = "black", pos = 3) # Same as with the PCA plots, this just shows the sample IDs attached to the points.

# If you think missing data is confounding the results in your plot, make a plot that colors the points on the plot by the missing data value.
missing.plot(hi.het)
```
Now you've learned how to make triangle plots!

### Making pi plot maps ###
These can be very useful at visualizing where geographically your samples with various structure values are falling. For instance, if you want to see if individuals with mixed ancestry are coming from a certain zone (a hybrid zone!) you can just visualize the structure bars as pi charts plotted on a map. It's fantastic. 
You can either have your gps coordinates in a separate file, or modify your structure output file to add the lat and long in there. I choose to modify it by just copy-and-pasting the lat/long using excel. Your choice.

```
# Load packages
library(maps)
library(plotrix)

gps <- read.csv("gps_data.csv",header=TRUE) # Read input files (If you have a separate gps file)
admix <- read.csv("ybch_hz_k2.qopt.csv", header=T) 

admix$Long <- as.numeric(admix$Long) # I have my lat/long in the admix file. This is to make sure there is no bad formatting.

# Plot the state map. You can also use world or others as needed.
map('state', 
    xlim=c(-128, -70), # Set the long bounds
    ylim=c(26, 52), # Set the lat bounds
    fill=TRUE, 
    col="lightgrey")

# Add axes
map.axes(cex.axis=0.8)
points(admix$Long, admix$Lat,
       cex = 1, col='red', pch=19) # To add just points
for (x in 1:nrow(admix)) {floating.pie(admix$Long[x],admix$Lat[x],  # You can modify your loop to reflect this
                                     c(admix$pop1[x],admix$pop2[x]),radius=0.9,
                                     col=c("#5aae61","#004488")) # Adjust colors as needed
}
```



### Cline Analysis using R package `gghybrid`

I'm attempting to run some cline analyses with the program outlined above, but it is quite vague on what input file it needed for the program. It states that the file needs to be "structure file or similar" but given that structure files are a bit... shall we say, old... this complicates things. I'm using angsd to make a plink file, and I might have to do some tweaking to get that file ready to input into `gghybrid`. Firstly, call angsd to make a plink file:
```
angsd -doPlink 2 \
-bam /path/to/file/bam.filelist -out plink_hz -doGeno -4 -doPost 1 -doMajorMinor 1 -GL 1 -doCounts 1 -doMaf 2 -postCutoff 0.99  -SNP_pval 1e-6 -geno_minDepth 4
```