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
conda activate deseq2_new
module load bedtools

# =====================================================
# STEP 1: Define Bash Output paths
# =====================================================
OUTPUT_DIR="/ix1/bnacev/JJH/LMS_CutandRun/LMS_cutrun_rep3/Processed/Deseq2/H3K27ac"
mkdir -p "$OUTPUT_DIR"

Rscript - << 'EOF'
library(GenomicRanges)
library(chromVAR)
library(DESeq2)
library(magrittr)
library(ChIPseeker)
library(TxDb.Hsapiens.UCSC.hg38.knownGene)
library(org.Hs.eg.db)
library(dplyr)
library(ggplot2)
library(ggrepel)
library(data.table)

# ==========================
# 1. HARDCODED INPUT PATHS 
# ==========================
bedFilePaths <- c(
    "/ix1/bnacev/JJH/LMS_CutandRun/LMS_cutrun_rep2/Processed/SEACR_Peaks_norm/SKUT_SG1_3_H3K27ac_R2_stringent_SEACR_0.01.stringent.bed",
    "/ix1/bnacev/JJH/LMS_CutandRun/LMS_cutrun_rep3/Processed/SEACR_Peaks_norm/SKUT_SG1_3_H3K27ac_stringent_SEACR_0.01.stringent.bed",
    "/ix1/bnacev/JJH/LMS_CutandRun/LMS_cutrun_rep2/Processed/SEACR_Peaks_norm/SKUT_SG3_5_H3K27ac_R2_stringent_SEACR_0.01.stringent.bed",
    "/ix1/bnacev/JJH/LMS_CutandRun/LMS_cutrun_rep3/Processed/SEACR_Peaks_norm/SKUT_SG3_5_H3K27ac_stringent_SEACR_0.01.stringent.bed",
    "/ix1/bnacev/JJH/LMS_CutandRun/LMS_cutrun_rep2/Processed/SEACR_Peaks_norm/WT_SKUT_H3K27ac_R2_stringent_SEACR_0.01.stringent.bed",
    "/ix1/bnacev/JJH/LMS_CutandRun/LMS_cutrun_rep3/Processed/SEACR_Peaks_norm/WT_SKUT_H3K27ac_stringent_SEACR_0.01.stringent.bed"
)

bamFilePaths <- c(
    "/ix1/bnacev/JJH/LMS_CutandRun/LMS_cutrun_rep2/01.RawData/SKUT_SG1_3_H3K27ac/SKUT_SG1_3_H3K27ac_final.bam",
    "/ix1/bnacev/JJH/LMS_CutandRun/LMS_cutrun_rep3/01.RawData/SKUT_SG1_3_H3K27ac/SKUT_SG1_3_H3K27ac_final.bam",
    "/ix1/bnacev/JJH/LMS_CutandRun/LMS_cutrun_rep2/01.RawData/SKUT_SG3_5_H3K27ac/SKUT_SG3_5_H3K27ac_final.bam",
    "/ix1/bnacev/JJH/LMS_CutandRun/LMS_cutrun_rep3/01.RawData/SKUT_SG3_5_H3K27ac/SKUT_SG3_5_H3K27ac_final.bam",
    "/ix1/bnacev/JJH/LMS_CutandRun/LMS_cutrun_rep2/01.RawData/WT_SKUT_H3K27ac/WT_SKUT_H3K27ac_final.bam",
    "/ix1/bnacev/JJH/LMS_CutandRun/LMS_cutrun_rep3/01.RawData/WT_SKUT_H3K27ac/WT_SKUT_H3K27ac_final.bam"
)

OUT_DIR <- "/ix1/bnacev/JJH/LMS_CutandRun/LMS_cutrun_rep3/Processed/Deseq2/H3K27ac/"

# =====================================================
# 2. Master Peak Set Generation
# =====================================================
mPeak <- GRanges()
for(bf in bedFilePaths){
    peakRes <- read.table(bf, header = FALSE, fill = TRUE)
    mPeak <- GRanges(seqnames = peakRes$V1, IRanges(start = peakRes$V2, end = peakRes$V3), strand = "*") %>% append(mPeak, .)
}
masterPeak <- reduce(mPeak)

# =====================================================
# 3. Raw Count Matrix Generation
# =====================================================
countMat <- matrix(NA, length(masterPeak), length(bamFilePaths))
for(i in 1:length(bamFilePaths)){
    fragment_counts <- getCounts(bamFilePaths[i], masterPeak, paired = TRUE, by_rg = FALSE, format = "bam")
    countMat[, i] <- counts(fragment_counts)[,1]
}
rownames(countMat) <- paste(seqnames(masterPeak), start(masterPeak), end(masterPeak), sep="_")
colnames(countMat) <- c("SG13_R1", "SG13_R2", "SG35_R1", "SG35_R2", "WT_R1", "WT_R2")

# =====================================================
# 4. DESeq2 Analysis
# =====================================================
selectR = which(rowSums(countMat) > 5) 
dataS = countMat[selectR,]
condition = factor(c("SG13", "SG13", "SG35", "SG35", "WT", "WT"))
dds = DESeqDataSetFromMatrix(countData = dataS, colData = DataFrame(condition), design = ~ condition)
dds$condition <- relevel(dds$condition, ref = "WT")
DDS = DESeq(dds)

normDDS = counts(DDS, normalized = TRUE)
colnames(normDDS) = paste0(colnames(normDDS), "_norm")

# =====================================================
# 5. Process Results, Export BEDs, and Plot Volcano
# =====================================================
process_results_and_plot <- function(DDS_obj, contrast_vec, norm_matrix, prefix, out_dir) {
    
    # Extract Results
    res <- results(DDS_obj, contrast = contrast_vec, independentFiltering = FALSE, altHypothesis = "greaterAbs")
    countMatDiff <- cbind(as.data.frame(counts(DDS_obj)), as.data.frame(norm_matrix), as.data.frame(res))
    
    # Parse Coordinates
    rn <- rownames(countMatDiff)
    pat <- "^(.+)_([0-9]+)_([0-9]+)$"
    countMatDiff$chr   <- sub(pat, "\\1", rn)
    countMatDiff$start <- as.numeric(sub(pat, "\\2", rn))
    countMatDiff$end   <- as.numeric(sub(pat, "\\3", rn))
    countMatDiff <- countMatDiff[!is.na(countMatDiff$start), ]
    
    # SAVE BROAD BED FILES (Any significant peak with padj < 0.05)
    up_bed_data <- countMatDiff[which(countMatDiff$padj < 0.05 & countMatDiff$log2FoldChange > 0), ]
    down_bed_data <- countMatDiff[which(countMatDiff$padj < 0.05 & countMatDiff$log2FoldChange < 0), ]
    
    fwrite(up_bed_data[, c("chr", "start", "end")], 
           file.path(out_dir, paste0(prefix, "_up.bed")), sep="\t", col.names=F)
    fwrite(down_bed_data[, c("chr", "start", "end")], 
           file.path(out_dir, paste0(prefix, "_down.bed")), sep="\t", col.names=F)

    # ANNOTATE FOR VOLCANO PLOT
    gr <- GRanges(seqnames = countMatDiff$chr, 
                  ranges = IRanges(start = countMatDiff$start, end = countMatDiff$end))
    mcols(gr) <- countMatDiff
    
    peak_anno <- annotatePeak(gr, 
                              TxDb = TxDb.Hsapiens.UCSC.hg38.knownGene, 
                              annoDb = "org.Hs.eg.db", 
                              tssRegion = c(-3000, 3000), 
                              verbose = FALSE)
    
    peak_df <- as.data.frame(peak_anno)
    peak_df$Gene <- peak_df$SYMBOL
    
    # Visual Thresholds
    lfc_v_line <- 1    
    pval_h_line <- 0.05 
    
    # Assign Status for Colors
    peak_df$diffexpressed <- "Not Significant"
    peak_df$diffexpressed[peak_df$log2FoldChange > 0 & peak_df$padj < pval_h_line] <- "Up-regulated"
    peak_df$diffexpressed[peak_df$log2FoldChange < 0 & peak_df$padj < pval_h_line] <- "Down-regulated"
    
    # RANKING LOGIC (Using combined score for top 40)
    peak_df <- peak_df %>%
      mutate(
        rank_padj = rank(padj, ties.method = "first"),
        rank_logFC = rank(-abs(log2FoldChange), ties.method = "first"),
        combined_rank = (rank_padj + rank_logFC) / 2,
        peak_id = row_number()
      )

    get_top_unique_genes <- function(df, diff_type, n = 40) {
      df %>%
        filter(diffexpressed == diff_type, !is.na(Gene), Gene != "") %>%
        group_by(Gene) %>%
        slice_min(combined_rank, n = 1, with_ties = FALSE) %>%
        ungroup() %>%
        arrange(combined_rank) %>%
        slice_head(n = n)
    }

    top_up   <- get_top_unique_genes(peak_df, "Up-regulated", 40)
    top_down <- get_top_unique_genes(peak_df, "Down-regulated", 40)
    
    selected_ids <- c(top_up$peak_id, top_down$peak_id)
    peak_df$label <- ifelse(peak_df$peak_id %in% selected_ids, peak_df$Gene, NA)

    # VOLCANO PLOT
    
    volcano <- ggplot(peak_df, aes(x = log2FoldChange, y = -log10(padj), color = diffexpressed)) +
      geom_point(size = 1.2, alpha = 0.4) +
      geom_hline(yintercept = -log10(pval_h_line), linetype = "dashed", color = "black", alpha = 0.7) +
      geom_vline(xintercept = c(-lfc_v_line, lfc_v_line), linetype = "dashed", color = "black", alpha = 0.7) +
      scale_color_manual(values = c("Down-regulated" = "royalblue3", 
                                    "Not Significant" = "grey80", 
                                    "Up-regulated" = "firebrick3")) +
      geom_text_repel(aes(label = label), 
                      size = 3.5, fontface = "bold",
                      max.overlaps = Inf, force = 3,
                      box.padding = 0.6, point.padding = 0.3,
                      segment.color = "grey30", na.rm = TRUE) +
      labs(title = paste("Differential H3K27ac:", prefix),
           subtitle = "Labels: Top 40 Unique Genes (Ranked) | BEDs: padj < 0.05",
           x = "Log2 Fold Change", y = "-Log10 Adjusted P-value") +
      theme_classic() +
      theme(legend.position = "bottom")

    # Save
    ggsave(file.path(out_dir, paste0(prefix, "_Volcano_Plot.pdf")), volcano, width = 10, height = 10)
    fwrite(peak_df, file.path(out_dir, paste0(prefix, "_Annotated_Results.csv")))
}

# Run the process
process_results_and_plot(DDS, c("condition", "SG13", "WT"), normDDS, "SG13_vs_WT", OUT_DIR)
process_results_and_plot(DDS, c("condition", "SG35", "WT"), normDDS, "SG35_vs_WT", OUT_DIR)

EOF

# =====================================================
# 6. Consensus bedtools intersection
# =====================================================
SG13_UP="$OUTPUT_DIR/SG13_vs_WT_up.bed"
SG13_DOWN="$OUTPUT_DIR/SG13_vs_WT_down.bed"
SG35_UP="$OUTPUT_DIR/SG35_vs_WT_up.bed"
SG35_DOWN="$OUTPUT_DIR/SG35_vs_WT_down.bed"

bedtools intersect -a "$SG13_UP" -b "$SG35_UP" -u > "$OUTPUT_DIR/consensus_H3K27ac_up.bed"
bedtools intersect -a "$SG13_DOWN" -b "$SG35_DOWN" -u > "$OUTPUT_DIR/consensus_H3K27ac_down.bed"

echo "[INFO] DONE. Results in $OUTPUT_DIR"