#!/bin/bash
#SBATCH --job-name=checkV             # job name (shows up in the queue)
#SBATCH --time=10:00:00                                         # Walltime (HH:MM:SS)
#SBATCH --mem=50G                                                       # memory/cpu (in MB)
#SBATCH --cpus-per-task=12

module load Miniconda3/23.5.2-0

#conda create --name checkV
conda activate checkV

# Install CheckV:

#conda install -c conda-forge -c bioconda checkv
#export CHECKVDB=/PATH_OF_CHOICE/checkv-db-v1.5/

checkv end_to_end all_viral_seqs.fna checkV_run -t 12