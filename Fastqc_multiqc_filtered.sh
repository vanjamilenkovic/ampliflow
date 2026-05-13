#!/bin/bash
#SBATCH --job-name=fastqc_multiqc
#SBATCH --nodes=1
#SBATCH --time=2:00:00
#SBATCH --ntasks=4
#SBATCH --mem=8G

# ── USER CONFIGURATION ────────────────────────────────────────────────────────
# Directory containing filtered .fastq.gz files to quality-check.
INPATH="/path/to/your/filtered/reads"

# Output directory for FastQC reports and MultiQC summary.
OUTPATH="/path/to/your/fastqc_output"

# Number of threads for FastQC (should match --ntasks above).
THREADS=4
# ─────────────────────────────────────────────────────────────────────────────

set -euo pipefail

# Load modules (adjust versions to match your HPC environment)
module purge
module load bluebear
module load FastQC/0.11.9-Java-11
module load MultiQC/1.9-foss-2019b-Python-3.7.4

mkdir -p "${OUTPATH}"

# Run FastQC on all .fastq.gz files in the input directory
echo "[$(date)] Running FastQC on files in ${INPATH}..."
for file in "${INPATH}"/*.fastq.gz; do
    fastqc "$file" -o "${OUTPATH}" -t "${THREADS}"
done

# Aggregate all FastQC reports with MultiQC
echo "[$(date)] Running MultiQC on ${OUTPATH}..."
multiqc "${OUTPATH}" -o "${OUTPATH}"

echo "[$(date)] Done. MultiQC report: ${OUTPATH}/multiqc_report.html"
