#!/bin/bash
#SBATCH -A core
#SBATCH -p core
#SBATCH -N 1
#SBATCH -n 30
#SBATCH --mem=60G
#SBATCH --job-name=QASalmonMicro

# Purpose:  Quality assessment of the raw NextSeq run (all co-multiplexed
#           libraries) with FastQC, summarised with MultiQC (Methods).
# Run from the directory that holds the raw .fq.gz files.

mkdir -p fastqc_results/QC
fastqc *.fq.gz -o ./fastqc_results -t 30
cd fastqc_results/
multiqc .  -o QC/

