#!/bin/bash
#SBATCH --job-name=nonpareil
#SBATCH --array=1-100
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=02:00:00
#SBATCH --output=logs/nonpareil_%A_%a.out
#SBATCH --error=logs/nonpareil_%A_%a.err

module load Mamba/23.11.0-0
module load seqtk/1.3-GCC-11.3.0

mamba create -p /PATH_TO_INSTALL/nonpareil \
    -c defaults -c conda-forge -c bioconda nonpareil

mamba activate /PATH_TO_INSTALL/nonpareil


##### Run non pareil on the raw reads:

R1_DIR="~/PATH_TO_RAW_DATA/all_reads/"
OUT_DIR="./"

mkdir -p "$OUT_DIR" logs

FILES=("$R1_DIR"/*_1.fastq.gz)
FILE="${FILES[$((SLURM_ARRAY_TASK_ID-1))]}"

SAMPLE=$(basename "$FILE" _1.fastq.gz)

nonpareil \
    -s "$FILE" \
    -T kmer \
    -f fastq \
    -b "$OUT_DIR/$SAMPLE" \
    -t "$SLURM_CPUS_PER_TASK" \
    -n 100
