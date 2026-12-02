#!/bin/bash
#SBATCH --job-name=vOTU_mapping
#SBATCH --time=00:50:00
#SBATCH --mem=10G
#SBATCH --cpus-per-task=8
#SBATCH --array=1-100
#SBATCH --output=logs/bt2_%A_%a.out
#SBATCH --error=logs/bt2_%A_%a.err


module load Bowtie2/2.5.4-GCC-13.2.0
module load SAMtools/1.17-GCC-12.2.0

# Map reads to viral databases

####### Use bowtie 2 in very sensitive mode

# Run as array job:

# Index contigs
# bowtie2-build stringent_representative_viral_sequences.fna stringent_rep_viral_sequences

# ------------------------------
# Define directories
# ------------------------------
READ_DIR=../trimmed_data
OUT_DIR=./stringent_bam_files
#INDEX=rep_rel_viral_sequences  # prefix for Bowtie2 index
INDEX=stringent_rep_viral_sequences

# Create output directories if missing
mkdir -p "$OUT_DIR" logs

# ------------------------------
# Generate sample list dynamically
# ------------------------------
SAMPLES=($(ls ${READ_DIR}/*_1_trimmed.fastq.gz | sed 's/_1_trimmed.fastq.gz//' | xargs -n1 basename))

# Select sample for this array job
SAMPLE=${SAMPLES[$SLURM_ARRAY_TASK_ID-1]}

# ------------------------------
# Define file paths
# ------------------------------
R1=${READ_DIR}/${SAMPLE}_1_trimmed.fastq.gz
R2=${READ_DIR}/${SAMPLE}_2_trimmed.fastq.gz
OUT_BAM=${OUT_DIR}/${SAMPLE}_bt2_sorted.bam

echo "Processing sample: $SAMPLE"
echo "Forward reads: $R1"
echo "Reverse reads: $R2"
echo "Output BAM: $OUT_BAM"
echo "Running on $(hostname) using $SLURM_CPUS_PER_TASK threads"

# ------------------------------
# Run Bowtie2 and Samtools
# ------------------------------
bowtie2 -x "$INDEX" \
  -1 "$R1" -2 "$R2" \
  --sensitive \
  --no-unal \
  -p "$SLURM_CPUS_PER_TASK" \
  | samtools sort -@ "$SLURM_CPUS_PER_TASK" -o "$OUT_BAM"

# Index the sorted BAM
samtools index "$OUT_BAM"

