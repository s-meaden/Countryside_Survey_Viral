#!/bin/bash
#SBATCH --job-name=fastp_run
#SBATCH --time=00:20:00
#SBATCH --mem=15G
#SBATCH --cpus-per-task=8
#SBATCH --array=1-100
#SBATCH --output=logs/fastp_%A_%a.out
#SBATCH --error=logs/fastp_%A_%a.err

# ------------------------------
# SETUP
# ------------------------------
module load fastp/0.23.4-GCC-13.2.0

# Path to reads
READ_DIR=~/PATH_TO_FASTQ_DATA/all_reads
OUT_DIR=./trimmed_data

# Create output directories if missing
mkdir -p "$OUT_DIR" logs

# Make a list of all unique sample prefixes
SAMPLES=($(ls $READ_DIR/*_1.fastq.gz | sed 's/_1.fastq.gz//' | xargs -n1 basename))

# Select the sample for this array task
SAMPLE=${SAMPLES[$SLURM_ARRAY_TASK_ID-1]}

# Input and output files
R1=${READ_DIR}/${SAMPLE}_1.fastq.gz
R2=${READ_DIR}/${SAMPLE}_2.fastq.gz
OUT_R1=${OUT_DIR}/${SAMPLE}_1_trimmed.fastq.gz
OUT_R2=${OUT_DIR}/${SAMPLE}_2_trimmed.fastq.gz
HTML=${OUT_DIR}/${SAMPLE}_fastp.html
JSON=${OUT_DIR}/${SAMPLE}_fastp.json

echo "Processing sample: $SAMPLE"
echo "Input: $R1, $R2"
echo "Output: $OUT_R1, $OUT_R2"
echo "Running on $(hostname) with $SLURM_CPUS_PER_TASK threads"

# ------------------------------
# RUN FASTP
# ------------------------------
fastp \
  -i "$R1" -I "$R2" \
  -o "$OUT_R1" -O "$OUT_R2" \
  --detect_adapter_for_pe \
  --cut_mean_quality 20 \
  --cut_right \
  --length_required 75 \
  --thread $SLURM_CPUS_PER_TASK \
  --html "$HTML" \
  --json "$JSON"

echo "fastp finished for $SAMPLE at $(date)"