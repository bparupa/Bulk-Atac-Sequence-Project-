library(DESeq2)
library(pheatmap)
library(ggplot2)
library(matrixStats)
counts <- read.table(
  "C:/Users/bhava/Desktop/peak_counts.txt",
  header = TRUE,
  row.names = 1,
  comment.char = "#"
)

counts <- counts[,6:ncol(counts)]
dim(counts)

metadata <- data.frame(
  sample = colnames(counts),
  
  tissue = c(
    "Lung","Lung","Lung",
    "Lung","Lung","Lung",
    "Liver","Liver",
    "Liver","Liver",
    "Pan","Pan","Pan",
    "Pan","Pan","Pan"
  ),
  
  condition = c(
    "ON","ON","ON",
    "OFF","OFF","OFF",
    "ON","ON",
    "OFF","OFF",
    "ON","ON","ON",
    "OFF","OFF","OFF"
  )
)

rownames(metadata) <- metadata$sample
metadata$sample <- NULL

metadata

dds <- DESeqDataSetFromMatrix(
  countData = counts,
  colData = metadata,
  design = ~ tissue + condition
)


keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep, ]
dds <- DESeq(dds)
#pan
pan_counts <- counts[, metadata$tissue == "Pan"]

pan_meta <- metadata[metadata$tissue == "Pan", ]

dds_pan <- DESeqDataSetFromMatrix(
  countData = pan_counts,
  colData = pan_meta,
  design = ~ condition
)

dds_pan <- DESeq(dds_pan)

res_pan <- results(dds_pan, contrast=c("condition","ON","OFF"))

write.csv(as.data.frame(res_pan), "Pan_ON_vs_OFF.csv")

#lung 
lung_counts <- counts[, metadata$tissue == "Lung"]

lung_meta <- metadata[metadata$tissue == "Lung", ]

dds_lung <- DESeqDataSetFromMatrix(
  countData = lung_counts,
  colData = lung_meta,
  design = ~ condition
)

dds_lung <- DESeq(dds_lung)

res_lung <- results(dds_lung, contrast=c("condition","ON","OFF"))

write.csv(as.data.frame(res_lung), "Lung_ON_vs_OFF.csv")

#liver
liver_counts <- counts[, metadata$tissue == "Liver"]

liver_meta <- metadata[metadata$tissue == "Liver", ]

dds_liver <- DESeqDataSetFromMatrix(
  countData = liver_counts,
  colData = liver_meta,
  design = ~ condition
)

dds_liver <- DESeq(dds_liver)

res_liver <- results(dds_liver, contrast=c("condition","ON","OFF"))

write.csv(as.data.frame(res_liver), "Liver_ON_vs_OFF.csv")

getwd()
#pca
vsd <- vst(dds)

plotPCA(vsd, intgroup=c("tissue","condition"))
#pan vs lung on
on_counts <- counts[, metadata$condition == "ON"]

on_meta <- metadata[metadata$condition == "ON", ]

dds_on <- DESeqDataSetFromMatrix(
  countData = on_counts,
  colData = on_meta,
  design = ~ tissue
)

dds_on <- DESeq(dds_on)
off_counts <- counts[, metadata$condition == "OFF"]
off_meta <- metadata[metadata$condition == "OFF", ]

dds_off <- DESeqDataSetFromMatrix(
  countData = off_counts,
  colData = off_meta,
  design = ~ tissue
)

dds_off <- DESeq(dds_off)

res_pan_lung_on <- results(
  dds_on,
  contrast=c("tissue","Pan","Lung")
)

write.csv(as.data.frame(res_pan_lung_on),
          "C:/Users/bhava/OneDrive/Documents/Pan_vs_Lung_ON.csv")
#pan vs lung off 
res_pan_lung_off <- results(
  dds_off,
  contrast=c("tissue","Pan","Lung")
)

write.csv(
  as.data.frame(res_pan_lung_off),
  "C:/Users/bhava/Desktop/Pan_vs_Lung_OFF.csv"
)
#pan vs liver on
res_pan_liver_on <- results(
  dds_on,
  contrast=c("tissue","Pan","Liver")
)

write.csv(
  as.data.frame(res_pan_liver_on),
  "C:/Users/bhava/Desktop/Pan_vs_Liver_ON.csv"
)
#pan vs liver off
res_pan_liver_off <- results(
  dds_off,
  contrast=c("tissue","Pan","Liver")
)

write.csv(as.data.frame(res_pan_liver_off),
          "C:/Users/bhava/Desktop/Pan_vs_Liver_OFF.csv")

#liver vs lung ON
res_liver_lung_on <- results(
  dds_on,
  contrast=c("tissue","Liver","Lung")
)

write.csv(as.data.frame(res_liver_lung_on),
          "C:/Users/bhava/Desktop/Liver_vs_Lung_ON.csv")
#liver vs lung Off
res_liver_lung_off <- results(
  dds_off,
  contrast=c("tissue","Liver","Lung")
)

write.csv(as.data.frame(res_liver_lung_off),
          "C:/Users/bhava/Desktop/Liver_vs_Lung_OFF.csv")



pan <- read.csv(
  "C:/Users/bhava/OneDrive/Documents/Pan_ON_vs_OFF.csv",
  row.names = 1
)
pan <- pan[!is.na(pan$padj), ]
pan_sig <- pan[
  pan$padj < 0.05 & abs(pan$log2FoldChange) > 1,
]
nrow(pan_sig)
pan_up <- pan_sig[pan_sig$log2FoldChange > 1, ]
pan_down <- pan_sig[pan_sig$log2FoldChange < -1, ]
nrow(pan_up)
nrow(pan_down)
write.csv(pan_up,
          "C:/Users/bhava/Desktop/Pan_DOX_positive_peaks.csv")

write.csv(pan_down,
          "C:/Users/bhava/Desktop/Pan_DOX_negative_peaks.csv")
 


#VOLCANO PLOTS


library(ggplot2)

folder <-  "C:/Users/bhava/OneDrive/Documents"

files <- list.files(folder, pattern="csv$", full.names=TRUE)

make_volcano <- function(file){
  
  df <- read.csv(file)
  
  # skip files that do not have required columns
  if(!all(c("log2FoldChange","padj") %in% colnames(df))){
    message("Skipping (not DESeq result): ", basename(file))
    return(NULL)
  }
  
  df <- df[!is.na(df$padj), ]
  
  # skip if no rows left
  if(nrow(df) == 0){
    message("Skipping (no valid rows): ", basename(file))
    return(NULL)
  }
  
  df$group <- "NS"
  df$group[df$padj < 0.05 & df$log2FoldChange > 1] <- "UP"
  df$group[df$padj < 0.05 & df$log2FoldChange < -1] <- "DOWN"
  
  p <- ggplot(df, aes(log2FoldChange, -log10(padj), color = group)) +
    geom_point(size = 1) +
    scale_color_manual(values = c("DOWN"="blue","NS"="yellow","UP"="red")) +
    theme_bw()
  
  name <- tools::file_path_sans_ext(basename(file))
  p <- p + ggtitle(name)
  
  ggsave(
    paste0(folder,"/",name,"_volcano.png"),
    p,
    width = 6,
    height = 5
  )
  
}

lapply(files, make_volcano)



#Peak annotation

# Load libraries
library(ChIPseeker)
library(TxDb.Mmusculus.UCSC.mm10.knownGene)
library(org.Mm.eg.db)
library(GenomicRanges)
library(dplyr)

# Load merged peaks (consensus peaks)
peaks <- read.table(
  "C:/Users/bhava/Desktop/merged_peaks.bed",
  sep="\t",
  stringsAsFactors=FALSE
)

colnames(peaks) <- c("chr","start","end")

# Create peak IDs
peaks$peak <- paste0("peak", seq_len(nrow(peaks)))

# Convert to GRanges
peak_gr <- GRanges(
  seqnames = peaks$chr,
  ranges = IRanges(
    start = peaks$start + 1,
    end = peaks$end
  ),
  peak = peaks$peak
)

# Load genome annotation
txdb <- TxDb.Mmusculus.UCSC.mm10.knownGene

# All DESeq result files
files <- c(
  "C:/Users/bhava/OneDrive/Documents/Pan_ON_vs_OFF.csv",
  "C:/Users/bhava/OneDrive/Documents/Lung_ON_vs_OFF.csv",
  "C:/Users/bhava/OneDrive/Documents/Liver_ON_vs_OFF.csv",
  "C:/Users/bhava/OneDrive/Documents/Pan_vs_Lung_ON.csv",
  "C:/Users/bhava/OneDrive/Documents/Pan_vs_Lung_OFF.csv",
  "C:/Users/bhava/OneDrive/Documents/Pan_vs_Liver_ON.csv",
  "C:/Users/bhava/OneDrive/Documents/Pan_vs_Liver_OFF.csv",
  "C:/Users/bhava/OneDrive/Documents/Liver_vs_Lung_ON.csv",
  "C:/Users/bhava/OneDrive/Documents/Liver_vs_Lung_OFF.csv"
)

# Loop through each comparison
for(file in files){
  
  df <- read.csv(file, row.names=1)
  
  # Remove NA rows
  df <- df[!is.na(df$padj), ]
  
  # Significant peaks
  df <- df[df$padj < 0.05 & abs(df$log2FoldChange) > 1, ]
  
  # Skip if none
  if(nrow(df) == 0) next
  
  # Peak IDs
  df$peak <- rownames(df)
  
  # Match peaks
  sig_gr <- peak_gr[peak_gr$peak %in% df$peak]
  
  # Annotate peaks
  anno <- annotatePeak(
    sig_gr,
    TxDb = txdb,
    tssRegion = c(-3000,3000),
    annoDb = "org.Mm.eg.db"
  )
  
  anno_df <- as.data.frame(anno)
  
  # Save result
  name <- tools::file_path_sans_ext(basename(file))
  
  write.csv(
    anno_df,
    paste0("C:/Users/bhava/Desktop/", name, "_annotation.csv"),
    row.names = FALSE
  )
  
}

folder <- "C:/Users/bhava/Desktop"

files <- list.files(
  folder,
  pattern="_annotation.csv$",
  full.names=TRUE
)

for(file in files){
  
  df <- read.csv(file)
  
  # Simplify annotation categories
  df$region <- df$annotation
  
  df$region[grepl("Promoter",df$region)] <- "Promoter"
  df$region[grepl("Exon",df$region)] <- "Exon"
  df$region[grepl("Intron",df$region)] <- "Intron"
  df$region[grepl("UTR",df$region)] <- "UTR"
  df$region[grepl("Downstream",df$region)] <- "Downstream"
  
  df$region[!df$region %in%
              c("Promoter","Exon","Intron","UTR","Downstream")] <- "Intergenic"
  
  anno_summary <- df %>%
    count(region)
  
  p <- ggplot(
    anno_summary,
    aes(x=reorder(region,n),y=n)
  ) +
    geom_bar(
      stat="identity",
      fill="steelblue"
    ) +
    coord_flip() +
    theme_bw() +
    xlab("Genomic Region") +
    ylab("Number of ATAC Peaks") +
    ggtitle(
      tools::file_path_sans_ext(basename(file))
    )
  
  name <- tools::file_path_sans_ext(basename(file))
  
  ggsave(
    paste0(folder,"/",name,"_ATAC_annotation_barplot.png"),
    p,
    width=8,
    height=6
  )
  
}




# ATAC TSS Enrichment


library(ChIPseeker)
library(TxDb.Mmusculus.UCSC.mm10.knownGene)
library(org.Mm.eg.db)
library(GenomicRanges)

# Load merged peaks
peaks <- read.table(
  "C:/Users/bhava/Desktop/merged_peaks.bed",
  sep="\t",
  stringsAsFactors=FALSE
)

colnames(peaks) <- c("chr","start","end")

# Convert to GRanges
peak_gr <- GRanges(
  seqnames = peaks$chr,
  ranges = IRanges(
    start = peaks$start + 1,
    end = peaks$end
  )
)

# Load genome annotation
txdb <- TxDb.Mmusculus.UCSC.mm10.knownGene

# Annotate peaks
peakAnno <- annotatePeak(
  peak_gr,
  TxDb = txdb,
  tssRegion = c(-3000,3000),
  annoDb = "org.Mm.eg.db"
)

anno_df <- as.data.frame(peakAnno)


 
# ️ TSS ENRICHMENT DISTRIBUTION


png(
  "C:/Users/bhava/Desktop/TSS_distance_distribution.png",
  width=1000,
  height=700
)

plotDistToTSS(peakAnno)

dev.off()





#MOTIF bed files 


library(dplyr)

# load merged peak coordinates
peaks <- read.table(
  "C:/Users/bhava/Desktop/merged_peaks.bed",
  sep = "\t",
  stringsAsFactors = FALSE
)
colnames(peaks) <- c("chr","start","end")
peaks$peak <- paste0("peak", seq_len(nrow(peaks)))

# all DESeq result files
files <- c(
  "C:/Users/bhava/OneDrive/Documents/Pan_ON_vs_OFF.csv",
  "C:/Users/bhava/OneDrive/Documents/Lung_ON_vs_OFF.csv",
  "C:/Users/bhava/OneDrive/Documents/Liver_ON_vs_OFF.csv",
  "C:/Users/bhava/OneDrive/Documents/Pan_vs_Lung_ON.csv",
  "C:/Users/bhava/OneDrive/Documents/Pan_vs_Lung_OFF.csv",
  "C:/Users/bhava/OneDrive/Documents/Pan_vs_Liver_ON.csv",
  "C:/Users/bhava/OneDrive/Documents/Pan_vs_Liver_OFF.csv",
  "C:/Users/bhava/OneDrive/Documents/Liver_vs_Lung_ON.csv",
  "C:/Users/bhava/OneDrive/Documents/Liver_vs_Lung_OFF.csv"
)

for(file in files){
  
  df <- read.csv(file, row.names = 1)
  df$peak <- rownames(df)
  
  # significant peaks
  sig <- df %>%
    filter(!is.na(padj) & padj < 0.05 & abs(log2FoldChange) > 1)
  
  if(nrow(sig) == 0) next
  
  # up peaks
  up <- sig %>% filter(log2FoldChange > 1)
  if(nrow(up) > 0){
    up_bed <- peaks[peaks$peak %in% up$peak, c("chr","start","end")]
    write.table(
      up_bed,
      file = paste0(sub("\\.csv$","",file), "_UP.bed"),
      sep = "\t",
      row.names = FALSE,
      col.names = FALSE,
      quote = FALSE
    )
  }
  
  # down peaks
  down <- sig %>% filter(log2FoldChange < -1)
  if(nrow(down) > 0){
    down_bed <- peaks[peaks$peak %in% down$peak, c("chr","start","end")]
    write.table(
      down_bed,
      file = paste0(sub("\\.csv$","",file), "_DOWN.bed"),
      sep = "\t",
      row.names = FALSE,
      col.names = FALSE,
      quote = FALSE
    )
  }
}




#Peak Normalization
# normalized counts
norm_counts <- counts(dds, normalized = TRUE)

norm_df <- as.data.frame(norm_counts)
norm_df$peak <- rownames(norm_df)

norm_long <- melt(norm_df, id.vars = "peak")

# PLOT — same style as BEFORE
ggplot(norm_long, aes(x = variable, y = value)) +
  geom_boxplot(outlier.size = 0.3) +
  scale_y_log10() +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, size = 7)  # same as before
  ) +
  labs(
    x = "variable",
    y = "value",
    title = "Normalized Counts (After Normalization)"
  )

# save
ggsave("normalized_same_style.png", width = 10, height = 5)




#all peaks volcano plot

library(dplyr)
library(ggplot2)

results <- data.frame(
  Comparison = c("Pancreas Smad4 ON vs. OFF",
                 "Liver Smad4 ON vs. OFF",
                 "Lung Smad4 ON vs. OFF",
                 "Liver vs. Pancreas Smad4 ON",
                 "Liver vs. Pancreas Smad4 OFF",
                 "Lung vs. Pancreas Smad4 ON",
                 "Lung vs. Pancreas Smad4 OFF",
                 "Liver vs. Lung Smad4 ON",
                 "Liver vs. Lung Smad4 OFF"),
  Gain = c(2606, 2606, 452, 36355, 35629, 17215, 12341, 24418, 30503),
  Loss = c(6644, 571, 551, 44870, 42539, 21598, 15606, 24515, 37098)
)

results$Comparison <- factor(results$Comparison, levels = rev(results$Comparison))

plot_data <- rbind(
  data.frame(Comparison = results$Comparison, Type = "GAIN", Peaks = results$Gain),
  data.frame(Comparison = results$Comparison, Type = "LOSS", Peaks = -results$Loss)
)

ggplot(plot_data, aes(x = Comparison, y = Peaks, fill = Type)) +
  geom_bar(stat = "identity", width = 0.6) +
  geom_text(
    data = subset(plot_data, Type == "LOSS"),
    aes(label = abs(Peaks), y = Peaks - 400),
    hjust = 1, size = 3, color = "black"
  ) +
  geom_text(
    data = subset(plot_data, Type == "GAIN"),
    aes(label = Peaks, y = Peaks + 400),
    hjust = 0, size = 3, color = "black"
  ) +
  coord_flip(clip = "off") +
  scale_fill_manual(values = c("GAIN" = "red", "LOSS" = "blue")) +
  scale_y_continuous(
    breaks = c(-40000, -20000, 0, 20000, 40000),
    labels = c("-40000", "-20000", "0", "20000", "40000"),
    limits = c(-55000, 46000)
  ) +
  labs(
    title    = expression(italic("In vivo") ~ "ATAC-seq (differentially accessible peaks)"),
    subtitle = "Cutoffs: |log2 FC| ≥ 1.5, FDR ≤ 0.1",
    x        = "Comparison",
    y        = "Differentially accessible peaks (number)",
    fill     = NULL
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.major.y  = element_line(linetype = "dashed", color = "gray80"),
    panel.grid.minor    = element_blank(),
    legend.position     = c(0.92, 0.85),
    legend.key.size     = unit(0.4, "cm"),
    legend.background   = element_rect(fill = "white", color = "black", linewidth = 0.3),
    axis.text.y         = element_text(size = 9, color = "black"),
    axis.text.x         = element_text(size = 9),
    plot.title          = element_text(size = 10, hjust = 0.5, face = "bold"),
    plot.subtitle       = element_text(size = 9,  hjust = 0.5, color = "gray30", face = "italic"),
    plot.margin         = margin(t = 10, r = 60, b = 10, l = 10)
  )

ggsave("DAR_peak_counts.png", width = 11, height = 5.5, dpi = 300)








#Heatmap v1

# setwd needs the FOLDER, not the file
setwd("C:/Users/bhava/Desktop")

# confirm
getwd()

# now load
counts_raw <- read.table(
  "peak_counts.txt",
  header    = TRUE,
  skip      = 1,
  sep       = "\t",
  row.names = 1
)

dim(counts_raw)
colnames(counts_raw)



library(ComplexHeatmap)
library(circlize)
library(DESeq2)

# 1. Load 
counts_raw <- read.table("C:/Users/bhava/Downloads/peak_counts (1).txt", header=TRUE, skip=1, sep="\t", row.names=1)
counts <- as.matrix(counts_raw[, 6:ncol(counts_raw)])
colnames(counts) <- gsub("bam_mm10\\.|bam_mm10/|\\.dedup\\.bam", "", colnames(counts))

# 2. Metadata 
col_data <- data.frame(
  Organ = c(rep("Pancreas",6), rep("Lung",4), rep("Liver",6)),
  Smad4 = c(rep("Off",3), rep("On",3),
            rep("Off",2), rep("On",2),
            rep("Off",3), rep("On",3)),
  row.names = colnames(counts)
)

# 3. Load saved DESeq2 (skip if first time)

dds     <- readRDS("dds_saved.rds")
vst_mat <- readRDS("vst_mat_saved.rds")

#  4. Tissue-specific peaks
get_up <- function(a, b) {
  res <- results(dds, contrast=c("Organ", a, b), independentFiltering=TRUE)
  rownames(res)[which(!is.na(res$padj) &
                        res$log2FoldChange >= 1.5 &
                        res$padj < 0.1)]
}

liver_open   <- intersect(get_up("Liver","Pancreas"),   get_up("Liver","Lung"))
lung_open    <- intersect(get_up("Lung","Pancreas"),    get_up("Lung","Liver"))
pan_open     <- intersect(get_up("Pancreas","Lung"),    get_up("Pancreas","Liver"))
panlung_open <- setdiff(
  intersect(get_up("Pancreas","Liver"), get_up("Lung","Liver")),
  c(pan_open, lung_open)
)

cat("Liver OPEN:",     length(liver_open),   "\n")
cat("Panc/Lung OPEN:", length(panlung_open), "\n")
cat("Pan OPEN:",       length(pan_open),     "\n")
cat("Lung OPEN:",      length(lung_open),    "\n")

#  5. Cap each group to 2000 peaks 
cap_peaks <- function(peaks, n=2000) {
  if(length(peaks) <= n) return(peaks)
  vars <- apply(vst_mat[peaks, ], 1, var)
  peaks[order(vars, decreasing=TRUE)[1:n]]
}

liver_open_sub   <- cap_peaks(liver_open,   2000)
panlung_open_sub <- cap_peaks(panlung_open, 2000)
pan_open_sub     <- cap_peaks(pan_open,     2000)
lung_open_sub    <- cap_peaks(lung_open,    2000)

cat("\nFinal group sizes:\n")
cat("Liver OPEN:",     length(liver_open_sub),   "\n")
cat("Panc/Lung OPEN:", length(panlung_open_sub), "\n")
cat("Pan OPEN:",       length(pan_open_sub),     "\n")
cat("Lung OPEN:",      length(lung_open_sub),    "\n")

#  6. Combine & z-score 
all_peaks <- c(liver_open_sub, panlung_open_sub, pan_open_sub, lung_open_sub)

peak_group <- factor(
  c(rep("Liver OPEN",     length(liver_open_sub)),
    rep("Panc/Lung OPEN", length(panlung_open_sub)),
    rep("Pan OPEN",       length(pan_open_sub)),
    rep("Lung OPEN",      length(lung_open_sub))),
  levels = c("Liver OPEN","Panc/Lung OPEN","Pan OPEN","Lung OPEN")
)

mat_sub <- vst_mat[all_peaks, ]
mat_z   <- t(scale(t(mat_sub)))
mat_z[mat_z >  2] <-  2
mat_z[mat_z < -2] <- -2

#  7. Force row order 
forced_order <- c(
  which(peak_group == "Liver OPEN"),
  which(peak_group == "Panc/Lung OPEN"),
  which(peak_group == "Pan OPEN"),
  which(peak_group == "Lung OPEN")
)

#  8. Annotations
col_ann <- HeatmapAnnotation(
  Smad4 = col_data$Smad4,
  Organ = col_data$Organ,
  col   = list(
    Smad4 = c(Off="white", On="gray30"),
    Organ = c(Pancreas="#4CAF50", Lung="#F44336", Liver="#2196F3")
  ),
  annotation_name_side = "left",
  border = TRUE,
  simple_anno_size = unit(4, "mm")
)

col_fun <- colorRamp2(c(-2,0,2), c("#2166AC","white","#B2182B"))

#  9. Heatmap 
ht <- Heatmap(
  mat_z,
  name                 = "z score",
  col                  = col_fun,
  top_annotation       = col_ann,
  cluster_rows         = FALSE,
  cluster_columns      = FALSE,
  row_order            = forced_order,
  show_row_names       = FALSE,
  show_column_names    = FALSE,
  row_split            = peak_group[forced_order],
  column_split         = factor(col_data$Organ,
                                levels = c("Pancreas","Lung","Liver")),
  row_title_rot        = 0,
  row_title_gp         = gpar(fontsize=9, fontface="bold"),
  row_title_side       = "left",
  row_gap              = unit(2, "mm"),
  column_gap           = unit(2, "mm"),
  border               = TRUE,
  use_raster           = TRUE,
  column_title_gp      = gpar(fontsize=11, fontface="bold",
                              col=c("#4CAF50","#F44336","#2196F3")),
  heatmap_legend_param = list(at=c(-2,-1,0,1,2),
                              legend_height=unit(3,"cm"))
)

#  10. Save 
pdf("ATAC_heatmap_final.pdf", width=10, height=12)
draw(ht, heatmap_legend_side="right", annotation_legend_side="right")
dev.off()

draw(ht, heatmap_legend_side="right", annotation_legend_side="right")


#Heatmap V2

setwd("C:/Users/bhava/Desktop")

# Load counts
counts_raw <- read.table("peak_counts.txt", header=TRUE, skip=1, sep="\t", row.names=1)
counts     <- as.matrix(counts_raw[, 6:ncol(counts_raw)])
colnames(counts) <- gsub("bam_mm10\\.|bam_mm10/|\\.dedup\\.bam", "", colnames(counts))

# Correct metadata
col_data <- data.frame(
  Organ = c(rep("Lung",3),    rep("Lung",3),
            rep("Liver",2),   rep("Liver",2),
            rep("Pancreas",3), rep("Pancreas",3)),
  Smad4 = c(rep("On",3),     rep("Off",3),
            rep("On",2),     rep("Off",2),
            rep("On",3),     rep("Off",3)),
  row.names = colnames(counts)
)

# VST normalization
dds     <- DESeqDataSetFromMatrix(round(counts), col_data, design=~Organ+Smad4)
dds     <- estimateSizeFactors(dds)
vst_mat <- assay(vst(dds, blind=TRUE))


liver_peaks    <- readLines("Liver_OPEN_matched.txt")
panclung_peaks <- readLines("PancLung_OPEN_matched.txt")
pan_peaks      <- readLines("Pan_OPEN_matched.txt")
lung_peaks     <- readLines("Lung_OPEN_matched.txt")

# Keep only peaks present in vst matrix
liver_peaks    <- liver_peaks[liver_peaks %in% rownames(vst_mat)]
panclung_peaks <- panclung_peaks[panclung_peaks %in% rownames(vst_mat)]
pan_peaks      <- pan_peaks[pan_peaks %in% rownames(vst_mat)]
lung_peaks     <- lung_peaks[lung_peaks %in% rownames(vst_mat)]

cat("Liver OPEN:", length(liver_peaks), "\n")
cat("PancLung OPEN:", length(panclung_peaks), "\n")
cat("Pan OPEN:", length(pan_peaks), "\n")
cat("Lung OPEN:", length(lung_peaks), "\n")

# Cap to top 2000 most variable per group
cap_peaks <- function(peaks, n=2000) {
  if(length(peaks) <= n) return(peaks)
  vars <- apply(vst_mat[peaks, ], 1, var)
  peaks[order(vars, decreasing=TRUE)[1:n]]
}

liver_sub    <- cap_peaks(liver_peaks)
panclung_sub <- cap_peaks(panclung_peaks)
pan_sub      <- cap_peaks(pan_peaks)
lung_sub     <- cap_peaks(lung_peaks)

# Combine
all_peaks <- c(liver_sub, panclung_sub, pan_sub, lung_sub)

peak_group <- factor(
  c(rep("Liver OPEN",     length(liver_sub)),
    rep("Panc/Lung OPEN", length(panclung_sub)),
    rep("Pan OPEN",       length(pan_sub)),
    rep("Lung OPEN",      length(lung_sub))),
  levels = c("Liver OPEN","Panc/Lung OPEN","Pan OPEN","Lung OPEN")
)

# Z-score & cap
mat_sub <- vst_mat[all_peaks, ]
mat_z   <- t(scale(t(mat_sub)))
mat_z[mat_z >  2] <-  2
mat_z[mat_z < -2] <- -2

# Column order: Pan Off/On, Lung Off/On, Liver Off/On
col_order <- c(
  which(col_data$Organ=="Pancreas" & col_data$Smad4=="Off"),
  which(col_data$Organ=="Pancreas" & col_data$Smad4=="On"),
  which(col_data$Organ=="Lung"     & col_data$Smad4=="Off"),
  which(col_data$Organ=="Lung"     & col_data$Smad4=="On"),
  which(col_data$Organ=="Liver"    & col_data$Smad4=="Off"),
  which(col_data$Organ=="Liver"    & col_data$Smad4=="On")
)
mat_z        <- mat_z[, col_order]
col_data_ord <- col_data[col_order, ]


forced_order <- c(
  which(peak_group == "Liver OPEN"),
  which(peak_group == "Panc/Lung OPEN"),
  which(peak_group == "Pan OPEN"),
  which(peak_group == "Lung OPEN")
)

# Annotations
col_ann <- HeatmapAnnotation(
  Smad4 = col_data_ord$Smad4,
  Organ = col_data_ord$Organ,
  col   = list(
    Smad4 = c(Off="white", On="gray30"),
    Organ = c(Pancreas="#4CAF50", Lung="#F44336", Liver="#2196F3")
  ),
  annotation_name_side = "left",
  border               = TRUE,
  simple_anno_size     = unit(4, "mm")
)

col_fun <- colorRamp2(c(-2,0,2), c("#2166AC","white","#B2182B"))

# Heatmap
ht <- Heatmap(
  mat_z[forced_order, ],
  name                 = "z score",
  col                  = col_fun,
  top_annotation       = col_ann,
  cluster_rows         = FALSE,
  cluster_columns      = FALSE,
  row_split            = peak_group[forced_order],
  show_row_names       = FALSE,
  show_column_names    = FALSE,
  column_split         = factor(col_data_ord$Organ,
                                levels = c("Pancreas","Lung","Liver")),
  row_title_rot        = 0,
  row_title_gp         = gpar(fontsize=11, fontface="bold"),
  row_title_side       = "left",
  row_gap              = unit(2, "mm"),
  column_gap           = unit(2, "mm"),
  border               = TRUE,
  use_raster           = TRUE,
  raster_quality       = 2,
  column_title_gp      = gpar(fontsize=13, fontface="bold",
                              col=c("#4CAF50","#F44336","#2196F3")),
  width                = unit(8, "cm"),
  heatmap_legend_param = list(at=c(-2,-1,0,1,2),
                              legend_height=unit(3,"cm"),
                              labels_gp=gpar(fontsize=10),
                              title_gp=gpar(fontsize=11))
)

pdf("ATAC_heatmap_paper_final.pdf", width=12, height=12)
draw(ht, heatmap_legend_side="right", annotation_legend_side="right")
dev.off()

cat("Done!\n")












#Depth Normalization

counts <- read.table("peak_counts.txt", header=TRUE, row.names=1)
counts <- counts[,6:ncol(counts)]

# Transform
log_counts <- log10(counts + 1)

# DepthNorm (CPM)
lib_sizes <- colSums(counts)
cpm <- t(t(counts) / lib_sizes * 1e6)
log_cpm <- log10(cpm + 1)


png("ATAC_Normalization_FINAL.png", width=2400, height=900, res=150)

par(mfrow=c(1,2),
    mar=c(10,5,4,2),   
    cex.axis=0.8,
    cex.lab=1.2,
    cex.main=1.4)

# BEFORE
boxplot(log_counts,
        las=2,
        main="Raw Counts (Before Normalization)",
        ylab="log10(counts)",
        col="lightgray",
        outline=FALSE)

# AFTER
boxplot(log_cpm,
        las=2,
        main="Depth Normalized (CPM)",
        ylab="log10(CPM)",
        col="lightblue",
        outline=FALSE)

dev.off()


png("ATAC_Normalization_FINAL_clean.png", width=2600, height=1000, res=150)

par(mfrow=c(1,2),
    mar=c(12,5,4,2),   
    cex.axis=0.7,      
    cex.lab=1.2,
    cex.main=1.4)

boxplot(log_counts,
        las=2,
        main="Raw Counts (Before Normalization)",
        ylab="log10(counts)",
        col="lightgray",
        outline=FALSE)

boxplot(log_cpm,
        las=2,
        main="Depth Normalized (CPM)",
        ylab="log10(CPM)",
        col="lightblue",
        outline=FALSE)

dev.off()