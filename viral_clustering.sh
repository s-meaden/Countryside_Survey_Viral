#!/bin/bash
#SBATCH --job-name=viral_clustering
#SBATCH --output=viral_clustering_%j.log
#SBATCH --error=viral_clustering_%j.err
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G

# Load necessary modules
module load Biopython/1.84-foss-2024a
module load BLAST+/2.14.1-gompi-2023a

echo "Starting viral BLAST pipeline on $(date)"
echo "Running on node $(hostname)"
echo "-------------------------------------------"

# Step 1: Create BLAST database
echo "Step 1: Creating BLAST database..."
# makeblastdb -in relaxed_virus.fna -out relaxed_viral_blastdb -dbtype nucl
 makeblastdb -in stringent_virus.fna -out stringent_viral_blastdb -dbtype nucl
echo "Database created."
echo "-------------------------------------------"

# Modified
#blastn -query relaxed_virus.fna \
#-db relaxed_viral_blastdb \
#       -out relaxed_viral_blast.tsv \

# Step 2: Run BLAST search
echo "Step 2: Running BLAST..."
blastn -query stringent_virus.fna \
       -db stringent_viral_blastdb \
       -out stringent_viral_blast.tsv \
       -outfmt '6 std qlen slen' \
       -max_target_seqs 60000 \
       -perc_identity 90 \
       -num_threads $SLURM_CPUS_PER_TASK
echo "BLAST search complete."
echo "-------------------------------------------"


#       -i relaxed_viral_blast.tsv \
#       -o relaxed_viral_ani.tsv

# Step 3: Compute ANI (Average Nucleotide Identity)
# Get blastani.py from here: https://github.com/snayfach/MGV
echo "Step 3: Computing ANI..."
python ~/PATH_TO_SCRIPT/blastani.py \
       -i stringent_viral_blast.tsv \
       -o stringent_viral_ani.tsv
echo "ANI computation complete."
echo "-------------------------------------------"

# Step 4: Cluster sequences
echo "Step 4: Clustering sequences..."
python ~/PATH_TO_SCRIPT/cluster.py \
       --fna stringent_virus.fna \
       --ani stringent_viral_ani.tsv \
       --out stringent_viral_clusters.tsv \
       --min_ani 95 \
       --min_qcov 0 \
       --min_tcov 85
echo "Clustering complete."
echo "-------------------------------------------"

# Step 5: Extract representative sequences
echo "Step 5: Extracting representative sequences..."
cut -f1 stringent_viral_clusters.tsv > stringent_relaxed_viral_sequences_list.txt

# The script below 'extract_seqs.py' is a short script to extract sequences from a multifasta based on headers.

python ../extract_seqs.py \
       stringent_virus.fna \
       stringent_viral_sequences_list.txt \
       > stringent_viral_sequences.fna
echo "Representative sequences extracted."
echo "-------------------------------------------"

# Removes ~200 phages for relaxed subset. Not many but not surprising as input is co-assembly. 50k ish
# And removes none for the stringent set. 3082.





