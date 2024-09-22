Welcome to the code wiki!
This will be my interactive page for setting up and running some basic pipeline code for running initial steps on WGS data.

Fastq files the most common form of raw genomic data, and come in two main forms: single-end and paired-end reads. Single-end are one strand of reads with no matching strands. Paired-end, are as they sound, paired. This means that each forward and reverse strand of the reads must be used together to align to a single reference genome. These are usually in the format of (samplename).R1.fq.gz, or something similar. 
Generally speaking, when you obtain raw genomic data, you should always do a quality check with a program such as FastQC, which will compile a list of stats and provide you with an output html file that you can view in your browser. 
After visualizing the results of your data, you may need to remove the adapter sequences if they still remain. These adapters are used during the sequencing process and are not your actual organism's DNA. They are attached to the 3' end of the sequence, and should be flagged in FastQC if they are still there. 
If your sequences do not contain any adapters, you may move on to the alignment step. 

### FastQC
The first step is to make sure your samples sequenced well. For this, I use fastqc. It's pretty standard in the field, and outputs an html file you can look at with graphs. Plus, it's fast!

```
for i in /path/to/your/folder/here/*.fq.gz 
do
    fastqc "$i"
done
```
That is a quick for loop that will iterate through your files. 

### Remove adapter sequences from raw fastq files
This one is fun because I *cannot* get it to work through snakemake, my usual pipeline, and I don't know why. That doesn't really matter though, because this will still do the trick. 
We have to remove the adapter sequences from our raw sequencing files because, well, we don't want to analyze them!
This bit of code will make jobs for each of your files and remove the adapters, leaving you with several outputs. 
```
#!/bin/bash

# Set the job directory
source ~/.bashrc


# Loop through the input files
for infile in /path/to/files/here*fq.gz
do
    # Extract the sample name from the input file
    sample=$(basename $infile _1.fq.gz)
    echo "Working with file $sample"


    # Create a SLURM script for the job
    echo "#!/bin/bash
    #SBATCH all your sbatch items here

    
    source ~/.bashrc
    mamba activate pipeline #or whatever it's called for you

    AdapterRemoval \
        --file1 /path/to/samples/${sample}_1.fq.gz \
        --file2 /path/to/samples/${sample}_2.fq.gz \
        --collapse --trimns --minlength 20 --qualitybase 33 --gzip \
        --basename /path/to/output/{sample}_adrm" > ${sample}_adaptrm.slurm

    # Submit the SLURM job
    sbatch ${sample}_adaptrm.slurm
done
```
You will of course want to make sure the ends of your forward and backward reads have the same extensions as this code does, because different sequencers have different file configurations. And make sure your mamba/conda environment has AdapterRemoval already installed.

### Snakefile steps
I generally use a snakefile to work through the next few steps because they finish up fairly quickly and it's just nice to have them move on through without my constant watch.

This is the real first step in analyzing genomic data! You must align your raw reads to an assembled reference genome, which is in the .fasta format. Picking an appropriate reference genome can be tricky, but depending on what your goals are, it's usually best to pick a reference closest to your study organism. In my case, I'm using a reference genome for the Yellow-rumped Warbler, which is a closely related species that has a chromosome level reference genome.
There are many different alignment programs to use, but my personal favorite is BWA MEM, which stands for the Burrows-Wheeler Alignment. The inputs for this program are quite simple and are outlined below. 

```
samples = [
    "yoursampleshere", "allseparated", "bycommas", "andinquotes"

]

rule all:
    input:
        expand("/path/to/samples/{sample}.bai", sample=samples)


rule bwa_mapping:
    input:
        "/path/to/reference/genome/mywagenomev2.1.fa",
        "/path/to/adapterremoved/reads/raw_fastq/{sample}_adrm.pair1.truncated.gz",
        "/path/to/adapterremoved/reads/raw_fastq/{sample}_adrm.pair2.truncated.gz"
    output:
        "/path/to/aligned/{sample}.aln.sam"
    resources:
        time='4-00:00:00'
    log:
        "logs/align/{sample}.log"
    shell:
        "bwa mem -M {input} -t 16 > {output}"

rule sam_to_bam:
    input:
        "/aligned/{sample}.aln.sam"
    output:
        "/bam/{sample}.aln.bam"
    log:
         "logs/bam/{sample}.log"
    shell:
        "samtools view -Sb {input} > {output}"

rule sort_sam:
    input:
        "/bam/{sample}.aln.bam"
    output:
        "/bam/{sample}.sorted.bam"
    log:
        "logs/sort/{sample}.log"
    shell:
        "picard SortSam I={input} O={output} SORT_ORDER=coordinate TMP_DIR=~/scratch/ > {log} 2>&1"

rule mark_duplicates:
    input:
        "/bam/{sample}.sorted.bam"
    output:
        "/final/{sample}.bam"
    log:
        metrics="{sample}.metrics.txt",
        log="logs/mark/{sample}.log"
    resources:
        time='4-00:00:00'
    shell:
        "picard MarkDuplicates -Xmx10g I={input} O={output} METRICS_FILE={log.metrics} MAX_FILE_HANDLES_FOR_READ_ENDS_MAP=25000 TMP_DIR=~/scratch/ > {log.log} 2>&1"

rule samtools_index:
    input:
        "/final/{sample}.bam"
    output:
        "/final/{sample}.bai"
    resources:
        time='4-00:00:00'
    log:
        "logs/index/{sample}.log"
    shell:
        "samtools index {input} {output} > {log} 2>&1"
```

After this, you can choose what downstream analyses you want to do. Some options would be Angsd, bcftools, GATK... or others!
I usually do a combo of angsd and bcftools because I find their results are pretty similar and work for the data I use.

I prefer to merge the bams prior to calling variants and filtering.

### Merge Bams

```
source ~/.bashrc
conda activate pipeline

samtools merge -o /storage/group/dut374/default/johanna/YBCH_BGP/hybrid_zone/final/merged_ybch_hz.bam \
/your/files/here \
/ending/without/a/forwardslash
```

Just make sure the last file doesn't have a slash after it!

### Call Variants
I keep the depth pretty high so all variants are kept until filtering in the next step.
```
source ~/.bashrc
conda activate pipeline

bcftools mpileup -f /reference/genome/mywagenomev2.1.fa \
/path/to/merged/bam/final/merged_ybch_hz.bam -d 2000 |
bcftools call -m -o /merged/vcf/final/merged_ybch_hz.vcf
```

### Filter Variants
I use a pretty strict filtering system that I use. Firstly, remove insertions and deletions because we're not looking at structural variants here. We're only looking for biallelic sites, hence and min and max alleles at 2. We're keeping max missing data at 90% to be stringent, minimum quality at 30, and minor allele frequency at 5%. You can of course adjust these to your data.

```
source ~/.bashrc
conda activate pipeline

vcftools --vcf /merged/vcf/merged_ybch_hz.vcf --recode --recode-INFO-all --remove-indels --min-alleles 2 --max-alleles 2 --max-missing 0.90 --minQ 30 --maf 0.05  --out ybch_hz_filtered_mm90_mq_30_maf05
```

There is a lot you can do with your newly filtered vcf files. You can generate a PCA plot, run a structure analysis, calculate basic population genetic statistics, or make a phylogenetic tree. We will go through a lot of these steps and talk about what kind of input data is required of each. As annoying as it may be, not every program wants the same type of file as an input. 
