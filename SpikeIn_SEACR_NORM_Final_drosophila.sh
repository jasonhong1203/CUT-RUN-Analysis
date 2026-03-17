#!/bin/bash
#SBATCH --time=12:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=60
#SBATCH --mem=256G
#SBATCH --partition=HTC
#SBATCH --mail-user=jah550@pitt.edu
#SBATCH --mail-type=BEGIN,END,FAIL

module purge
module load picard/3.0.0
module load samtools

# ---------- Environment ----------
# Source Conda so `conda activate` works
source "$HOME/miniconda/etc/profile.d/conda.sh"
conda activate env_3

# ---------- User paths & params (edit as needed) ----------
DATA_PATH=/ix1/bnacev/JJH/LMS_CutandRun/LMS_cutrun_rep3/01.RawData
INDEX_PATH=/ix1/bnacev/JJH/ref/hg38/hg38
DROSOPHILA_PATH=/ix1/bnacev/JJH/ref/drosophila/Drosophila_melanogaster/UCSC/dm6/Sequence/Bowtie2Index/genome
BLACKLIST=/ix1/bnacev/JJH/BlacklistFile/hg38-blacklist.v2.bed
BAM_DIR="$DATA_PATH"
OUTPUT_DIR=/ix1/bnacev/JJH/LMS_CutandRun/LMS_cutrun_rep3/Processed
SEACR_SCRIPT="/ix1/bnacev/JJH/CutandRunScripts/SEACR_1.3.sh"
GENOME_SIZES=/ix1/bnacev/JJH/ref/hg38/hg38.fa.fai   # chrom sizes or .fai
NORM_METHOD="norm"
THRESHOLDS=("stringent" "relaxed")
BASE_DIR="$OUTPUT_DIR"
THREADS=60


# ---------- Subsampling / scaling factors ----------
declare -A subsample_factors=(
    ["WT_SKUT_H3K4me3"]=1
    ["WT_SKUT_H3K4me1"]=1
    ["WT_SKUT_H327me3"]=1
    ["WT_SKUT_H3K27ac"]=1
    ["WT_SKUT_H3K9me3"]=1
    ["WT_SKUT_IgG"]=0.795987563
    ["WT_SKUT_SMARCAL1"]=1
    ["WT_SKUT_CTCF"]=1
    ["SKUT_SG1_3_H3K4me3"]=0.512175388
    ["SKUT_SG1_3_H3K4me1"]=0.536766131
    ["SKUT_SG1_3_H327me3"]=0.547897727
    ["SKUT_SG1_3_H3K27ac"]=0.507630157
    ["SKUT_SG1_3_H3K9me3"]=0.690743155
    ["SKUT_SG1_3_IgG"]=0.688466094
    ["SKUT_SG1_3_SMARCAL1"]=0.491478533
    ["SKUT_SG1_3_CTCF"]=0.62830385
    ["SKUT_SG3_5_H3K4me3"]=0.645769997
    ["SKUT_SG3_5_H3K4me1"]=0.597921914
    ["SKUT_SG3_5_H327me3"]=0.687215909
    ["SKUT_SG3_5_H3K27ac"]=0.519002896
    ["SKUT_SG3_5_H3K9me3"]=0.692378808
    ["SKUT_SG3_5_IgG"]=1
    ["SKUT_SG3_5_SMARCAL1"]=0.692650479
    ["SKUT_SG3_5_CTCF"]=0.719466605
)

# ---------- Step 1: Process SAM -> filtered final BAMs ----------
echo "STEP 1: SAM -> dedup -> filter -> index"
for folder in "$DATA_PATH"/*; do
    if [ -d "$folder" ]; then
        folder_name=$(basename "$folder")
        echo "Processing sample: $folder_name"

        SAM="$folder/${folder_name}.sam"
        if [ ! -f "$SAM" ]; then
            echo "  WARNING: SAM file not found for $folder_name: $SAM  (skipping)"
            continue
        fi

        # Convert SAM -> BAM (remove secondary/other flags)
        samtools view -b -h -F 3852 "$SAM" -o "$folder/${folder_name}.bam"
        rm -f "$SAM"

        # Sort
        samtools sort "$folder/${folder_name}.bam" -o "$folder/${folder_name}_sorted.bam"
        rm -f "$folder/${folder_name}.bam"

        # Mark / remove duplicates with Picard
        picard MarkDuplicates \
            I="$folder/${folder_name}_sorted.bam" \
            O="$folder/${folder_name}_dedup.bam" \
            M="$folder/${folder_name}_dup_metrics.txt" \
            REMOVE_DUPLICATES=true
        rm -f "$folder/${folder_name}_sorted.bam"

        # Remove blacklist regions
        bedtools intersect -v -abam "$folder/${folder_name}_dedup.bam" -b "$BLACKLIST" > "$folder/${folder_name}_dedup_filtered.bam"
        rm -f "$folder/${folder_name}_dedup.bam"

        # MAPQ >=30, properly paired, remove chrM & chrY
        samtools view -b -q 30 -f 2 "$folder/${folder_name}_dedup_filtered.bam" \
            | samtools view -h - \
            | awk 'BEGIN{OFS="\t"} /^@/ || ($3!="chrM" && $3!="chrY")' \
            | samtools view -b - > "$folder/${folder_name}_final.bam"
        rm -f "$folder/${folder_name}_dedup_filtered.bam"

        # Index final BAM
        samtools index "$folder/${folder_name}_final.bam"

        echo "Completed processing sample: $folder_name"
    fi
done

# ---------- Step 2: Generate coverage files (bedGraph + BigWig) ----------
echo "STEP 2: Generating BedGraph and BigWig (scaled if scale factor provided)"
for FOLDER in "$BAM_DIR"/*; do
    if [ -d "$FOLDER" ]; then
        BASENAME=$(basename "$FOLDER")
        mkdir -p "$OUTPUT_DIR/$BASENAME"

        # iterate over *_final.bam files
        shopt -s nullglob
        for BAM_FILE in "$FOLDER"/*_final.bam; do
            if [ -f "$BAM_FILE" ]; then
                FILE_BASENAME=$(basename "$BAM_FILE" _final.bam)
                BEDGRAPH_FILE="$OUTPUT_DIR/$BASENAME/${FILE_BASENAME}.bedgraph"
                BIGWIG_FILE="$OUTPUT_DIR/$BASENAME/${FILE_BASENAME}.bw"

                SCALE="${subsample_factors[$FILE_BASENAME]:-1}"

                echo "  $FILE_BASENAME -> bedGraph (scale=$SCALE)"
                bedtools genomecov -bg -scale "$SCALE" -ibam "$BAM_FILE" -g "$GENOME_SIZES" > "$BEDGRAPH_FILE"

                echo "  $FILE_BASENAME -> BigWig (scale=$SCALE)"
                # If you want RPKM normalization instead of scaleFactor, change flags accordingly.
                bamCoverage -b "$BAM_FILE" \
                    -o "$BIGWIG_FILE" \
                    --scaleFactor "$SCALE" \
                    -p "$THREADS"
            fi
        done
        shopt -u nullglob
    fi
done

# ---------- Step 3: Run SEACR Peak Calling ----------
echo "STEP 3: Running SEACR peak calling"

# --- NEW: SEACR output directory ---
SEACR_DIR="$OUTPUT_DIR/SEACR_Peaks_norm"
mkdir -p "$SEACR_DIR"


# Experiment → control
declare -A filePairs=(
    ["WT_SKUT_H3K4me3"]="WT_SKUT_IgG"
    ["WT_SKUT_H3K4me1"]="WT_SKUT_IgG"
    ["WT_SKUT_H327me3"]="WT_SKUT_IgG"
    ["WT_SKUT_H3K27ac"]="WT_SKUT_IgG"
    ["WT_SKUT_H3K9me3"]="WT_SKUT_IgG"
    ["WT_SKUT_SMARCAL1"]="WT_SKUT_IgG"
    ["WT_SKUT_CTCF"]="WT_SKUT_IgG"
    ["SKUT_SG1_3_H3K4me3"]="SKUT_SG1_3_IgG"
    ["SKUT_SG1_3_H3K4me1"]="SKUT_SG1_3_IgG"
    ["SKUT_SG1_3_H327me3"]="SKUT_SG1_3_IgG"
    ["SKUT_SG1_3_H3K27ac"]="SKUT_SG1_3_IgG"
    ["SKUT_SG1_3_H3K9me3"]="SKUT_SG1_3_IgG"
    ["SKUT_SG1_3_SMARCAL1"]="SKUT_SG1_3_IgG"
    ["SKUT_SG1_3_CTCF"]="SKUT_SG1_3_IgG"
    ["SKUT_SG3_5_H3K4me3"]="SKUT_SG3_5_IgG"
    ["SKUT_SG3_5_H3K4me1"]="SKUT_SG3_5_IgG"
    ["SKUT_SG3_5_H327me3"]="SKUT_SG3_5_IgG"
    ["SKUT_SG3_5_H3K27ac"]="SKUT_SG3_5_IgG"
    ["SKUT_SG3_5_H3K9me3"]="SKUT_SG3_5_IgG"
    ["SKUT_SG3_5_SMARCAL1"]="SKUT_SG3_5_IgG"
    ["SKUT_SG3_5_CTCF"]="SKUT_SG3_5_IgG"
)

for expKey in "${!filePairs[@]}"; do
    controlKey=${filePairs[$expKey]}
    expFile="$OUTPUT_DIR/${expKey}/${expKey}.bedgraph"
    controlFile="$OUTPUT_DIR/${controlKey}/${controlKey}.bedgraph"

    if [[ -f "$expFile" && -f "$controlFile" ]]; then
        cd "$OUTPUT_DIR/${expKey}" || exit
        for THRESHOLD in "${THRESHOLDS[@]}"; do
            echo "  Running SEACR for $expFile with $controlFile using threshold $THRESHOLD..."
            bash "$SEACR_SCRIPT" "$expFile" "$controlFile" $NORM_METHOD "$THRESHOLD" "$SEACR_DIR/${expKey}_${THRESHOLD}_SEACR_0.01"
            echo "  Processed $expFile with $THRESHOLD threshold, output saved"
        done
    else
        echo "  Error: Either $expFile or $controlFile is missing."
    fi
done


echo "All processing complete."