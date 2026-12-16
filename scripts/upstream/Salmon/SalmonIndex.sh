#!/bin/bash
#SBATCH --account=rmacc14_asc1
#SBATCH --partition=acpu
#SBATCH --qos=cpu-normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=6
#SBATCH --time=12:00:00
#SBATCH --job-name=SalmonIndex
#SBATCH --output=SalmonIndex.%j.out
#SBATCH --error=SalmonIndex.%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=XXXXXX

set -euo pipefail

# Load Salmon environment
module purge
module load anaconda
conda activate salmon1.10

echo "Using salmon: $(which salmon)"
salmon --version

# Navigate to genome directory
cd /path/to/genome

# Define reference files
transcriptome=dmel-all-transcript-r6.49.fasta.gz
genome=dmel-all-chromosome-r6.49.fasta.gz

# Confirm reference files exist
test -f "$transcriptome"
test -f "$genome"

# Decompress reference sequences while preserving original files
gunzip -c "$transcriptome" > dmel-all-transcript-r6.49.fasta
gunzip -c "$genome" > dmel-all-chromosome-r6.49.fasta

# Generate decoy list from genome chromosome headers
grep "^>" dmel-all-chromosome-r6.49.fasta \
    | cut -d " " -f 1 \
    | sed 's/^>//' \
    > decoys.txt

# Combine transcriptome and genome into gentrome
cat \
    dmel-all-transcript-r6.49.fasta \
    dmel-all-chromosome-r6.49.fasta \
    > gentrome.fa

# Build Salmon decoy-aware index
salmon index \
    -t gentrome.fa \
    -d decoys.txt \
    -p 6 \
    -i salmon_index

echo "Salmon index construction completed."
