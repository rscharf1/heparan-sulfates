Sys.setenv(TZ = "America/New_York")
library(data.table)
library(dplyr)
library(DESeq2)
library(rtracklayer)
library(ggplot2)

counts <- fread("../featurecounts/gene_counts.txt")

counts_df <- as.data.frame(counts)

# Extract only the four BAM count columns
bam_cols <- grep("\\.bam$", names(counts_df), value = TRUE)
count_matrix <- as.matrix(counts_df[, bam_cols, drop = FALSE])

rownames(count_matrix) <- counts_df$Geneid
colnames(count_matrix) <- sub(
  "\\.Aligned\\.sortedByCoord\\.out\\.bam$",
  "",
  basename(bam_cols)
)

# Put samples in an explicit order
samples <- c("51_high", "51_low", "73_high", "73_low")
count_matrix <- count_matrix[, samples]

# Matched samples: subject 51 and subject 73
metadata <- data.frame(
  row.names = samples,
  subject = factor(c("51", "51", "73", "73")),
  condition = factor(
    c("high", "low", "high", "low"),
    levels = c("low", "high")
  )
)

# Use raw counts; DESeq2 handles normalization
dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData = metadata,
  design = ~ subject + condition
)

# Retain genes with at least 10 counts in at least 2 samples
dds <- dds[rowSums(DESeq2::counts(dds) >= 10) >= 2, ]

dds <- DESeq(dds)

# High versus low: positive log2FoldChange means higher in high
res <- results(
  dds,
  contrast = c("condition", "high", "low"),
  alpha = 0.05
)

summary(res)

##################

gtf_path <- "~/Tools/star_files/GRCm39/reference/gencode.vM39.primary_assembly.basic.annotation.gtf"

gtf <- rtracklayer::import(gtf_path)
gene_rows <- gtf[gtf$type == "gene"]

gene_annotation <- unique(data.frame(
  gene_id = as.character(gene_rows$gene_id),
  gene_name = as.character(gene_rows$gene_name)
))

results_df <- data.frame(
  gene_id = rownames(res),
  as.data.frame(res),
  row.names = NULL
)

results_df$gene_name <- gene_annotation$gene_name[
  match(results_df$gene_id, gene_annotation$gene_id)
]

results_df <- results_df[
  order(results_df$padj, na.last = TRUE),
  c("gene_id", "gene_name", "baseMean",
    "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")
]

results_dt <- data.table(results_df)


results_dt[padj < 0.05]

results_dt[gene_name == "Spi1"]




# Transformation for visualization only
vsd <- varianceStabilizingTransformation(dds, blind = TRUE)

pca_data <- plotPCA(
  vsd,
  intgroup = c("condition", "subject"),
  returnData = TRUE
)
percent_var <- round(100 * attr(pca_data, "percentVar"))

pdf("1.pdf")

ggplot(pca_data, aes(PC1, PC2, color = condition, shape = subject)) +
  geom_point(size = 4) +
  geom_text(aes(label = name), vjust = -0.8, show.legend = FALSE) +
  xlab(paste0("PC1: ", percent_var[1], "% variance")) +
  ylab(paste0("PC2: ", percent_var[2], "% variance")) +
  theme_classic()

# Correlations between transformed expression profiles
round(cor(assay(vsd)), 3)

plotMA(res, ylim = c(-5, 5))

dev.off()

norm_counts <- DESeq2::counts(dds, normalized = TRUE)

top20 <- head(
  results_df[!is.na(results_df$padj), ],
  20
)

cbind(
  top20[, c("gene_id", "gene_name", "log2FoldChange", "padj")],
  norm_counts[top20$gene_id, , drop = FALSE]
)

saveRDS(
  list(
    dds = dds,
    vsd = vsd,
    res = res,
    results_df = results_df,
    metadata = metadata,
    gene_annotation = gene_annotation
  ),
  file = "11272026_analysis_checkpoint.rds"
)


















