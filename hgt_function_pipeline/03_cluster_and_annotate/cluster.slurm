#!/bin/bash
#SBATCH --job-name=CDHIT_Cluster    # job name
#SBATCH --output=logs/cdhit_%j.out  # stdout log (%j is replaced by the job ID)
#SBATCH --error=logs/cdhit_%j.err   # stderr log
#SBATCH --cpus-per-task=20          # number of CPU cores (CD-HIT scales well with threads)

# Print node information
echo "Starting CD-HIT clustering on node: $HOSTNAME"
echo "Allocated CPUs: $SLURM_CPUS_PER_TASK"

# 1. Activate environment (uncomment and adapt if cd-hit lives in conda)
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate CD_hit

# 2. Directories and file names
INPUT_DIR="../02_extract_gene_sequences/extract_results/"
# Here we use the amino-acid sequences in 10 kb breakpoint windows as an example.
# For all genes on the contigs, change to *_contig_genes.faa
MERGED_FASTA="new_all_samples_window_genes.faa" 
mkdir -p ./output
CLUSTER_OUT="./output/non_redundant_window_proteins.faa"

# 3. Concatenate FASTA files (skip this block if already merged)
echo "=== Step 1: Concatenating FASTA files ==="
# Use cat to concatenate all .faa files quickly
cat ${INPUT_DIR}/*_window_genes.faa > ${MERGED_FASTA}
echo "Concatenation complete. Checking merged file size:"
ls -lh ${MERGED_FASTA}

# 4. CD-HIT clustering
echo "=== Step 2: Running CD-HIT for amino acids ==="
# Notes:
# 1. Use cd-hit (protein mode), not cd-hit-est
# 2. -n 5 works for -c values between 0.7 and 1.0
# 3. -T uses the Slurm-allocated core count $SLURM_CPUS_PER_TASK so we never exceed the allocation
cd-hit \
    -i ${MERGED_FASTA} \
    -o ${CLUSTER_OUT} \
    -c 0.9 \
    -n 5 \
    -M 0 \
    -T ${SLURM_CPUS_PER_TASK} \
    -d 0

echo "=== CD-HIT clustering finished successfully! ==="
