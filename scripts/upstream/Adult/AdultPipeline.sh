#!/bin/bash
#Pipeline to process and map Adult tissue-specific RNAseq data on the cold ramp time series

#Data had high ribo contamination and were thus sequenced in multiple runs to provide higher coverage
#Have to start by concatenating multiple fastq.gz files

#Change into diretory with scripts
cd /path/to/scripts

# copy all raw data to scratch (requires creating required scratch directories in advance)
cpFastqToScratch.job

# trim adapters and generate QC reports with fastp
#Note - had to re-run one file due to memory issue, see the job script...
sbatch fastpAdapterClip.job


#concanate three fq files for each sample/read.
#data was provided in 3 separate directories (1 per run) by sequencing core. Note SRA files will likely all download in a single directory
cd /path/to/raw/data/210423_A00405_0392_AHWK53DSXY

writeDir=/scratch/alpine/grra3428/tissueRnaSeq/fastq/concatData

for file in *
do
    if echo $file | grep 'demux'; then
	continue
    fi
    export file
    prefix=`perl -e '$var=$ENV{file}; $var =~ m/(^\S*?(R\d))/; print "$1"'`
    read=`perl -e '$var=$ENV{file} =~ m/(R\d_001.fastq.gz)/ ; print "$1"'`
    file2=`find ../210514_A00405_0400_AH5CV3DSX2/ | grep "\/.*\/$prefix.*$read"`
    file3=`find ../210603_A00405_0404_BHCJL2DSX2/ | grep "\/.*\/$prefix.*$read"`
    echo -e "$file\n$file2\n$file3\n\n"
    cat $file $file2 $file3 > $writeDir/$file
done

#Index the dmel genome with STAR
#STAR version=2.7.6a
#dmel genome from flybase version r6.49
cd /pl/active/raglandlab/Dros/DmelTissueRNAseq/DmelTissueRNAseqSpring2021/scripts
sbatch StarIndex.job

#Map concatenated reads with STAR
#Note that reads were mapped twice
#First to current (at the time) flybase genome for standard DE analysis
#Later to the current enseml genome  BDGP6.46 (see note in StarIndex.job file) for compatibility with dexseq
cd /pl/active/raglandlab/Dros/DmelTissueRNAseq/DmelTissueRNAseqSpring2021/scripts
sbatch StarMap.job

files=(`find ../210514_A00405_0400_AH5CV3DSX2/ | grep "$prefix"`)


targets=($(grep -HRl "pattern" .))

targets=($(find ../210603_A00405_0404_BHCJL2DSX2/ | grep "$prefix"))

echo ${targets[1]}
