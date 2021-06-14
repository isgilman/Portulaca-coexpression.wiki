In this Wiki I'll walk through the transcription-related analyses of _Portulaca amilis_ and _P. oleracea_ that formed the basis for our recent paper

>**Gilman IS, Moreno-Villena J, Lewis ZR, Goolsby EW, Edwards EJ. _submitted_. Gene co-expression networks reveal orthology among multiple photosynthetic pathways in _Portulaca_**

that investigated the two photosynthetic systems of _Portulaca_ (C4 and CAM). I'll try to include everything necessary to reproduce our results and figures.

The two main sources of information we are using to investigate _Portulaca_'s C4+CAM system are 1) the _P. amilis_ genome and 2) transcripts from a CAM induction experiment. All raw RNAseq data can be found on the NCBI's SRA under **BioProject PRJNA732408**, and the _P. amilis_ genome is hosted on [Phtyozome](https://phytozome-next.jgi.doe.gov). These data will be used separately to understand the transcript abundance of genes and their genomic context in the _P. amilis_ genome. The _P. amilis_ transcriptome was also used during the [genome annotation process](https://github.com/isgilman/Portulaca-amilis-genome/wiki), but in this wiki I'll stick to 

 1. _P. oleracea de novo_ transcriptome assembly
 2. transcript differential abundance analyses (aka 'differential expression')
 3. gene co-expression network analysis
 4. _cis_-element analysis

I've found [this review](https://reader.elsevier.com/reader/sd/pii/S2001037019300625?token=530E541585A058B3434A2B7B0EA48CF2AC12C7CB3681D7FF1237BCC02E81A75EEAFF65E6334F13B947901A0311EA30BA) by Babarinde et al. (2019) to be very helpful in understanding the mechanics and design of RNAseq projects. References within that review, as well as [this paper](https://bmcgenomics.biomedcentral.com/articles/10.1186/s12864-019-5452-4) by Wilhelmsson et al. (2019) highlight that there are trade offs between different methods, and that employing a few different methods or a consensus of results is best if possible. During the evolution of this paper I worked through many transcriptome assembly processes with varying filtering and trimming stringencies, multiple read quantification tools (RSEM, STAR, Kallisto), multiple clustering techniques (maSigPro, WGCNA, and custom methods), and multiple quantification programs (EdgeR, DESeq2, and sleuth), but I'll mostly show the final analyses here.