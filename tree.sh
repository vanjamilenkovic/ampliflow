#!/bin/bash
#SBATCH --job-name=phylo_tree
#SBATCH --time=45:00
#SBATCH --ntasks=4
#SBATCH --mem=8G

# ── USER CONFIGURATION ────────────────────────────────────────────────────────
# Directory containing the ASV FASTA file exported from DADA2.
WORKDIR="/path/to/your/filtered/output"

# Input FASTA file name (relative to WORKDIR).
FASTA_IN="abundance_ASVs.fasta"

# Output file names.
ALIGNED_FASTA="aligned.fasta"
TREE_OUT="phylo_tree.nwk"
# ─────────────────────────────────────────────────────────────────────────────

set -euo pipefail

# Load modules (adjust versions to match your HPC environment)
module purge
module load bluebear
module load bear-apps/2020a
module load MAFFT/7.453-GCC-9.3.0-with-extensions
module load FastTree/2.1.11-GCCcore-9.3.0

cd "${WORKDIR}"

echo "[$(date)] Aligning sequences with MAFFT..."
mafft --auto "${FASTA_IN}" > "${ALIGNED_FASTA}"

echo "[$(date)] Building phylogenetic tree with FastTree..."
FastTree -gamma -nt "${ALIGNED_FASTA}" > "${TREE_OUT}"

echo "[$(date)] Done. Tree written to ${WORKDIR}/${TREE_OUT}"
