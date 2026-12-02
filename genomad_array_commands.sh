#!/bin/bash
#SBATCH --job-name=genomad_processing
#SBATCH --output=logs/genomad_processing_%A_%a.out
#SBATCH --error=logs/genomad_processing_%A_%a.err
#SBATCH --array=1-211%75 # Update to match number of input files
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=12:00:00

module load Mamba/23.11.0-0
mamba activate /PATH_TO_CONDAS/conda_envs/genomad

# Check version numbers of genomad and the database:
# genomad --version # 1.11.0

# Put the outputs of file_split.sh into a list (breaks main assembly final.contigs.fa.gz into 211 smaller files)
# Each with 100k sequences
#ls split_assembly/final.contigs.part_*.fa.gz > assemblies_list.txt

# Define the input directory, output directory, and the file list
INPUT_DIR="~/PATH_TO_DATA/split_assembly/"
OUTPUT_DIR="~/PATH_TO_DATA/genomad_outputs/"
FILE_LIST="~/PATH_TO_DATA/assemblies_list.txt"
FAILED_LOG="~/PATH_TO_DATA/genomad_failed_files.log"


# Get the specific input file based on the SLURM_ARRAY_TASK_ID
INPUT_FILE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $FILE_LIST)

# Define the output directory name (matching the input file name without extension)
OUTPUT_DIR_PER_SAMPLE="${OUTPUT_DIR}/$(basename ${INPUT_FILE} .fa.gz)_genomad"

# Print the input and output file names for logging
echo "Processing file: ${INPUT_FILE}"
echo "Output directory: ${OUTPUT_DIR_PER_SAMPLE}"

# Function to log failures
log_failure() {
    echo "${INPUT_FILE}" >> "${FAILED_LOG}"
}

# Trap any exit signals indicating failure (non-zero exit code)
trap 'log_failure' ERR


# Create the output directory for the current sample
mkdir -p "${OUTPUT_DIR_PER_SAMPLE}"

# Run genomad with the specified input file and output directory
genomad end-to-end --cleanup --threads 4 "${INPUT_DIR}/$(basename ${INPUT_FILE})" "${OUTPUT_DIR_PER_SAMPLE}" PATH_TO_GENOMAD_DATABASE/genomad_db/


############# Now combine the output file
#### >> not actually needed. But fine to run once.

# Viral proteins
cat genomad_outputs/final.contigs.part_*_genomad/final.contigs.part_*_summary/final.contigs.part_*_virus_proteins.faa >> combined_summaries/virus_proteins.faa

# Viral sequences
cat genomad_outputs/final.contigs.part_*_genomad/final.contigs.part_*_summary/final.contigs.part_*_virus.fna >> combined_summaries/virus.fna

# Plasmid proteins
cat genomad_outputs/final.contigs.part_*_genomad/final.contigs.part_*_summary/final.contigs.part_*_plasmid_proteins.faa >> combined_summaries/plasmid_proteins.faa

# Plasmid sequences
cat genomad_outputs/final.contigs.part_*_genomad/final.contigs.part_*_summary/final.contigs.part_*_plasmid.fna > combined_summaries/plasmid.fna

# Viral genes
tail -n +2 -q genomad_outputs/final.contigs.part_*_genomad/final.contigs.part_*_summary/final.contigs.part_*_virus_genes.tsv \
> combined_summaries/virus_genes.tsv

head -n 1 genomad_outputs/final.contigs.part_001_genomad/final.contigs.part_001_summary/final.contigs.part_001_virus_genes.tsv > virus_header.txt
# Paste into nano

# Plasmid genes
tail -n +2 -q genomad_outputs/final.contigs.part_*_genomad/final.contigs.part_*_summary/final.contigs.part_*_plasmid_genes.tsv \
> combined_summaries/plasmid_genes.tsv

head -n 1 genomad_outputs/final.contigs.part_001_genomad/final.contigs.part_001_summary/final.contigs.part_001_plasmid_genes.tsv

# Plasmid summaries
tail -n +2 -q genomad_outputs/final.contigs.part_*_genomad/final.contigs.part_*_summary/final.contigs.part_*plasmid_summary.tsv \
> combined_summaries/plasmid_summary.tsv

# Viral summaries
tail -n +2 -q genomad_outputs/final.contigs.part_*_genomad/final.contigs.part_*_summary/final.contigs.part_*virus_summary.tsv \
> combined_summaries/virus_summary.tsv

# Adjust headers so tab formatting is correct.

# Check no duplications in contig names.

cut -f1 combined_summaries/virus_summary.tsv | sort | uniq -c | sort -nr | head -n 10
# All good. 

# Filter out short contigs and/or lacking viral hallmarks
# as per: https://www.nature.com/articles/s41564-024-01686-x#Sec7

# 2 sets of seqeunces- as above (called stringent filtering)
# And relaxed (1kb+ and 1+ viral hallmark)

# Then cluster them.