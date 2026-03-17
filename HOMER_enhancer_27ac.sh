#!/bin/bash
#SBATCH --time=12:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=60
#SBATCH --mem=256G
#SBATCH --partition=HTC
#SBATCH --mail-user=jah550@pitt.edu
#SBATCH --mail-type=BEGIN,END,FAIL

# -----------------------------
# Environment setup
# -----------------------------
source $HOME/miniconda/etc/profile.d/conda.sh
conda activate env_3
module load bedtools

PROMOTER_BED="/ix1/bnacev/JJH/Promoter_bed/hg38_promoters_final.bed"

OUTPUT_DIR="/ix1/bnacev/JJH/LMS_CutandRun/LMS_cutrun_rep3/Processed/HOMER"

# ===================================================================================================
# STEP 1 — Filter out promoters from differential 27ac peaks from consensus and each KO individually
# ===================================================================================================

bedtools intersect -a "/ix1/bnacev/JJH/LMS_CutandRun/LMS_cutrun_rep3/Processed/Deseq2/H3K27ac/consensus_H3K27ac_up.bed" \
		   -b "$PROMOTER_BED" \
		   -v > "/ix1/bnacev/JJH/LMS_CutandRun/LMS_cutrun_rep3/Processed/Deseq2/H3K27ac/consensus_H3K27ac_up_enhancers.bed"


bedtools intersect -a "/ix1/bnacev/JJH/LMS_CutandRun/LMS_cutrun_rep3/Processed/Deseq2/H3K27ac/consensus_H3K27ac_down.bed" \
		   -b "$PROMOTER_BED" \
		   -v > "/ix1/bnacev/JJH/LMS_CutandRun/LMS_cutrun_rep3/Processed/Deseq2/H3K27ac/consensus_H3K27ac_down_enhancers.bed"

bedtools intersect -a "/ix1/bnacev/JJH/LMS_CutandRun/LMS_cutrun_rep3/Processed/Deseq2/H3K27ac/SG35_vs_WT_up.bed" \
		   -b "$PROMOTER_BED" \
		   -v > "/ix1/bnacev/JJH/LMS_CutandRun/LMS_cutrun_rep3/Processed/Deseq2/H3K27ac/SG35_vs_WT_up_enhancers.bed"

bedtools intersect -a "/ix1/bnacev/JJH/LMS_CutandRun/LMS_cutrun_rep3/Processed/Deseq2/H3K27ac/SG35_vs_WT_down.bed" \
		   -b "$PROMOTER_BED" \
		   -v > "/ix1/bnacev/JJH/LMS_CutandRun/LMS_cutrun_rep3/Processed/Deseq2/H3K27ac/SG35_vs_WT_down_enhancers.bed"

bedtools intersect -a "/ix1/bnacev/JJH/LMS_CutandRun/LMS_cutrun_rep3/Processed/Deseq2/H3K27ac/SG13_vs_WT_up.bed" \
		   -b "$PROMOTER_BED" \
		   -v > "/ix1/bnacev/JJH/LMS_CutandRun/LMS_cutrun_rep3/Processed/Deseq2/H3K27ac/SG13_vs_WT_up_enhancers.bed"

bedtools intersect -a "/ix1/bnacev/JJH/LMS_CutandRun/LMS_cutrun_rep3/Processed/Deseq2/H3K27ac/SG13_vs_WT_down.bed" \
		   -b "$PROMOTER_BED" \
		   -v > "/ix1/bnacev/JJH/LMS_CutandRun/LMS_cutrun_rep3/Processed/Deseq2/H3K27ac/SG13_vs_WT_down_enhancers.bed"


# ===========================================
# STEP 1 — Create background set of WT peaks
# ===========================================

bedtools intersect -a "/ix1/bnacev/JJH/LMS_CutandRun/LMS_cutrun_rep2/Processed/SEACR_Peaks_norm/WT_SKUT_H3K27ac_R2_stringent_SEACR_0.01.stringent.bed" \
		   -b "/ix1/bnacev/JJH/LMS_CutandRun/LMS_cutrun_rep3/Processed/SEACR_Peaks_norm/WT_SKUT_H3K27ac_stringent_SEACR_0.01.stringent.bed" \
		   -u > "$OUTPUT_DIR/WT_consensus.bed"


# =====================================================
# STEP 2 — Paths to differential BED files
# =====================================================
WT_BG="$OUTPUT_DIR/WT_consensus.bed"
KO1_Enhancer_UP="/ix1/bnacev/JJH/LMS_CutandRun/LMS_cutrun_rep3/Processed/Deseq2/H3K27ac/SG13_vs_WT_up_enhancers.bed"
KO1_Enhancer_DOWN="/ix1/bnacev/JJH/LMS_CutandRun/LMS_cutrun_rep3/Processed/Deseq2/H3K27ac/SG13_vs_WT_down_enhancers.bed"
KO2__Enhancer_UP="/ix1/bnacev/JJH/LMS_CutandRun/LMS_cutrun_rep3/Processed/Deseq2/H3K27ac/SG35_vs_WT_up_enhancers.bed"
KO2__Enhancer_DOWN="/ix1/bnacev/JJH/LMS_CutandRun/LMS_cutrun_rep3/Processed/Deseq2/H3K27ac/SG35_vs_WT_down_enhancers.bed"
CON__Enhancer_UP="/ix1/bnacev/JJH/LMS_CutandRun/LMS_cutrun_rep3/Processed/Deseq2/H3K27ac/consensus_H3K27ac_up_enhancers.bed"
CON_Enhancer_DOWN="/ix1/bnacev/JJH/LMS_CutandRun/LMS_cutrun_rep3/Processed/Deseq2/H3K27ac/consensus_H3K27ac_down_enhancers.bed"

# =====================================================
# STEP 3 — Run HOMER motif finding
# =====================================================
mkdir -p $OUTPUT_DIR

run_homer () {
    INPUT=$1
    NAME=$2

    findMotifsGenome.pl "$INPUT" hg38 "$OUTPUT_DIR/$NAME" \
        -bg "$WT_BG" \
        -size 200 \
        -p 60
}

run_homer "$KO1_Enhancer_UP"   "KO1_UP_enhancer_motifs"
run_homer "$KO1_Enhancer_DOWN" "KO1_DOWN_enhancer_motifs"
run_homer "$KO2__Enhancer_UP"   "KO2_UP_enhancer_motifs"
run_homer "$KO2__Enhancer_DOWN" "KO2_DOWN_enhancer_motifs"
run_homer "$CON__Enhancer_UP"   "Consensus_UP_enhancer_motifs"
run_homer "$CON_Enhancer_DOWN" "Consensus_DOWN_enhancer_motifs"

echo "[INFO] 🎉 All HOMER motif analyses completed successfully."
