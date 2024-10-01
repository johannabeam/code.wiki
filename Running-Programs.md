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

### PCA PLOTS, STRUCTURE ANALYSES, WINDOWED FST PLOTS, AND TRIANGLE PLOTS ###

Before I run some of these plots, I like to have an ideal on how many populations there are, or at least what the ancestry composition is for the triangle hybrid index plots. I do all my plotting in R, but some of these figures do require you to make a few more input files for the programs.

**PCA Plots**



