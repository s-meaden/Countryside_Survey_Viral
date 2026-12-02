#!/bin/bash
#SBATCH --job-name=coverm_contig
#SBATCH --output=coverm_contig_%j.log
#SBATCH --error=coverm_contig_%j.err
#SBATCH --time=12:00:00              # Adjust as needed
#SBATCH --cpus-per-task=8            # Matches --threads 8
#SBATCH --mem=32G                    # Adjust based on dataset size

module load Mamba/23.11.0-0
module load  SAMtools/1.20-GCC-13.2.0

mamba activate /PATH_TO_ENV/coverM

# Update for Oct. 2025 with new outputs.

# All clustered vOTUs

#coverm contig \
#  --bam-files ./bam_files/*.bam \
#  --methods mean count reads_per_base length \
#  --min-read-percent-identity 95 \
#  --min-read-aligned-percent 75 \
#  --threads 8 \
#  --output-file coverm_relaxed_vOTU_table.tsv

# Stringent dataset of filtered vOTUs

  coverm contig \
  --bam-files ./stringent_bam_files/*.bam \
  --methods mean count reads_per_base length \
  --min-read-percent-identity 95 \
  --min-read-aligned-percent 75 \
  --threads 8 \
  --output-file coverm_stringent_vOTU_table.tsv