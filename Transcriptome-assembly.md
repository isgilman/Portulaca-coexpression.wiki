# 0. Setting up
I'll be continuing with the [`super_funannotate`](https://github.com/isgilman/finalproject/wiki/Genome-annotation-with-FUNannotate#a21-conda-environment-super_funannotate) conda environment that I used during genome annotation and set up a new directory in `scratch`.

```bash
(base) [isg4@c19n09 scratch60]$ conda activate super_funannotate
(super_funannotate) [isg4@c19n09 scratch60]$ mkdir drought-diff-exp
(super_funannotate) [isg4@c19n09 scratch60]$ cd drought-diff-exp
```

I've already downloaded all of sequence data from the Yale Center for Genome Analysis serves into our shared storage space, so I'll make a working copy of those directories in a working `data` directory here.

```bash
(super_funannotate) [isg4@c19n09 scratch60]$ mkdir data
(super_funannotate) [isg4@c19n09 drought-diff-exp]$ cp -r path/to/my/data/Portulaca/Drought_Exp-2019/P_amilis/* ./data/
(super_funannotate) [isg4@c19n09 drought-diff-exp]$ cp -r path/to/my/data/Portulaca/Drought_Exp-2019/P_oleracea-Florida/ ./data/
```

# 1. Quality control and read trimming
The first things I'll do with the raw reads are to look at a few quality metrics with [FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/) and do read filtering and trimming with [PRINSEQ](http://prinseq.sourceforge.net/manual.html#STANDALONE). I tried using the popular Trimmomatic but found it wasn't removing PolyA/T tails properly (more below).

## 1.1 Quality control with FastQC
FastQC is a fairly standard QC program that analyses metrics like per base/sequence quality, GC content, N content, sequence length distribution, duplication levels, ad adapter content. It nicely summarizes these in `html` files with visuals to discern between low, moderate, and high quality data.

```bash
(super_funannotate) [isg4@c14n03 drought-diff-exp]$ mkdir -p quality_control/FastQC
(super_funannotate) [isg4@c14n03 drought-diff-exp]$ cd quality_control/
```

Then, in an array-format batch file, I ran my FastQC command:
```bash
fastqc -t 12 --outdir ./FastQC/ ../data/*/*.fastq.gz
```

I found that my forward (`_R1_`) reads frequently have poly-A as an over-represented sequence.

## 1.2 QC and trimming with PRINSEQ
First, to try a test case, I'll work with one of the _P. oleracea_ files. Note that PRINSEQ cannot take zipped files as input, so I'll decompress them first.

```bash
(super_funannotate) [isg4@c14n09 drought-diff-exp]$ makdir -p quality_control/PRINSEQ/P-oleracea-F_001_186_007
(super_funannotate) [isg4@c14n09 drought-diff-exp]$ cd quality_control/PRINSEQ
(super_funannotate) [isg4@c14n09 PRINSEQ]$ for f in ../../data/P-oleracea-F_001_186_007/*.gz; do STEM=$(basename "${f}" .gz); echo $STEM; gunzip -c "${f}" > ./P-oleracea-F_001_186_007/"${STEM}";done
(super_funannotate) [isg4@c14n09 PRINSEQ]$ cd P-oleracea-F_001_186_007/
(super_funannotate) [isg4@c14n09 P-oleracea-F_001_186_007]$ prinseq-lite.pl -verbose -fastq ISG_001_186_007_S17_L001_R1_001.fastq -fastq2 ISG_001_186_007_S17_L001_R2_001.fastq -out_format 3 -min_qual_mean 25 -trim_tail_left 12 -trim_tail_right 12 -trim_qual_left 20 -trim_qual_right 20 -ns_max_p 1  -stats_all
```

Here is an explanation the flags:
- `min_qual_mean` 25 : filter sequences with mean Phred < 25
- `trim_tail_left`/`right` 12 : trim poly-A/T tails longer than 12bp
- `trim_qual_left`/`right` 20 : trim tails with Phred < 20
- `ns_max_p` 1 : filter out sequences with 1\% or more `N`s

This run ended up removing about 250,000 reads (~1\%) from this library because they were singletons, had low quality scores, or were too short after trimming. PRINSEQ did a good job removing the poly-A/T tails that were found in ~34,000 reads. The remaining libraries were processed with the following batch file, which unzips `.fastq.gz` file, runs PRINSEQ, and then produces the related graphs based on the output