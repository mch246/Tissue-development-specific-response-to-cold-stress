#!/bin/bash
#SBATCH --account=rmacc14_asc1
#SBATCH --partition=acpu
#SBATCH --qos=cpu-normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=6
#SBATCH --time=12:00:00
#SBATCH --job-name=SalmonQuant
#SBATCH --output=SalmonQuant.%A_%a.out
#SBATCH --error=SalmonQuant.%A_%a.err
#SBATCH --array=0-63%3
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=XXXXXX

set -euo pipefail

# Load Salmon environment
module purge
module load anaconda
conda activate salmon1.10

echo "Using salmon: $(which salmon)"
salmon --version

# Salmon index
index=/path/to/tissueRnaSeq/genome/salmon_index

# Output directories
adult_outdir=/path/to/tissueRnaSeq/quant/adults
larv_outdir=/path/to/tissueRnaSeq/quant/larvae

mkdir -p "$adult_outdir"
mkdir -p "$larv_outdir"

# Input directories
adult_indir=path/to/tissueRnaSeq/fastq/concatData
larv_indir=path/to/tissueRnaSeq/fastq/trimmedData/Larv

# Gather all R1 files
readarray -t read1_files < <(
    find \
        "$adult_indir" \
        "$larv_indir" \
        -type f \
        -name "*R1_001.fastq.gz" \
        | sort
)

# Select current sample based on SLURM array task ID
read1=${read1_files[$SLURM_ARRAY_TASK_ID]}

# Determine matching R2 file
read2=${read1/R1_001.fastq.gz/R2_001.fastq.gz}

# Extract sample name
sample=$(basename "$read1" _R1_001.fastq.gz)

echo "Processing sample: $sample"
echo "R1: $read1"
echo "R2: $read2"

# Verify paired-end files exist
if [[ ! -f "$read1" ]]; then
    echo "ERROR: R1 file missing: $read1"
    exit 1
fi

if [[ ! -f "$read2" ]]; then
    echo "ERROR: R2 file missing: $read2"
    exit 1
fi

# Choose output directory
if [[ "$read1" == "$larv_indir/"* ]]; then
    outdir=$larv_outdir
else
    outdir=$adult_outdir
fi

echo "Output directory: $outdir"

# Run Salmon quantification
salmon quant \
    -i "$index" \
    -l A \
    -1 "$read1" \
    -2 "$read2" \
    --validateMappings \
    -o "$outdir/$sample" \
    -p 6 \
    --numGibbsSamples 100 \
    --dumpEq

echo "Finished $sample"
