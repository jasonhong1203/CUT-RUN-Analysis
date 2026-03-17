#!/bin/bash
#SBATCH --time=12:00:00           # Request 12 hours of runtime
#SBATCH --ntasks=1                # Request 1 task
#SBATCH --cpus-per-task=60        # Request 60 CPU cores
#SBATCH --mem=256G                # Request 256 GB of memory
#SBATCH --partition=HTC           # Partition to use
#SBATCH --mail-user=jah550@pitt.edu  # Replace with your email
#SBATCH --mail-type=BEGIN,END,FAIL              # Send email on job start, end, and fail

# Source your Miniconda installation
source $HOME/miniconda/etc/profile.d/conda.sh

# Activate your new CUT&RUN environment
conda activate env_3
module load samtools

# Define paths
DATA_PATH=/ix1/bnacev/JJH/LMS_CutandRun/LMS_cutrun_rep3/01.RawData
INDEX_PATH=/ix1/bnacev/JJH/ref/hg38/hg38
DROSOPHILA_PATH=/ix1/bnacev/JJH/ref/drosophila/Drosophila_melanogaster/UCSC/dm6/Sequence/Bowtie2Index/genome
THREADS=60


# === Step 1: Per-sample alignment and filtering ===
for folder in "$DATA_PATH"/*; do
    if [ -d "$folder" ]; then
        folder_name=$(basename "$folder")
        echo "Processing sample: $folder_name"

        gunzip -c "$folder/${folder_name}_R1_paired.fq.gz" > "$folder/${folder_name}_R1.fq"
        gunzip -c "$folder/${folder_name}_R2_paired.fq.gz" > "$folder/${folder_name}_R2.fq"

        echo "Aligning $folder_name..."
        bowtie2 --very-sensitive-local --no-unal --no-mixed --no-discordant --phred33 -I 10 -X 700 \
            -x "$INDEX_PATH" \
            -1 "$folder/${folder_name}_R1.fq" \
            -2 "$folder/${folder_name}_R2.fq" \
            -p "$THREADS" \
            -S "$folder/${folder_name}.sam"

        echo "Aligning $folder_name to drosophila..."
        bowtie2 --very-sensitive-local --no-unal --no-mixed --no-discordant --phred33 --no-overlap --no-dovetail -I 10 -X 700 \
            -x "$DROSOPHILA_PATH" \
            -1 "$folder/${folder_name}_R1.fq" \
            -2 "$folder/${folder_name}_R2.fq" \
            -p "$THREADS" \
            -S "$folder/${folder_name}_drosophila.sam"       

      samtools stats "$folder/${folder_name}.sam" > "$folder/${folder_name}.txt"
	samtools stats "$folder/${folder_name}_drosophila.sam" > "$folder/${folder_name}_drosophila.txt"

    fi
done


echo "All processing complete."
