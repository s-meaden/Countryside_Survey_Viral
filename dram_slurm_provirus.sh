#!/bin/bash
#SBATCH --job-name=DRAM
#SBATCH --output=dram_%j.out
#SBATCH --error=dram_%j.err
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=24
#SBATCH --mem=50G

module load Apptainer/latest

export NXF_APPTAINER_ENABLED=true
export NXF_SINGULARITY_CACHEDIR=/PATH_TO_CACHE/apptainer_cache

nextflow run /PATH_TO_NEXTFLOW_LOCATION/DRAM \
  --outdir dram_full_virus_output \
  --input_fasta full_virus_db/filtered_viral_contigs/ \
  --rename \
  --annotate \
  --anno_dbs kofam \
  --qc \
  -profile apptainer \
#  -resume

# Wrking with this output for R analysis. USe output from below for better analysis.
# functional_DE_seq.R
