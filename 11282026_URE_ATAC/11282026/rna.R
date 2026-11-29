Sys.setenv(TZ = "America/New_York")

library(DESeq2)
library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)

# Read counts
rna <- read.delim(
  "GSE250622_rnaseq_exVivo_rawCounts.tsv",
  check.names = FALSE
)

# Split identifiers such as ENSMUSG00000000001_Gnai3
annotation <- data.frame(
  gene_id = sub("_.*$", "", rna$gene),
  gene_name = sub("^[^_]+_", "", rna$gene)
)

samples <- c(
  paste0("WT_LSK_rep", 1:4),
  paste0("URE_LSK_rep", 1:4)
)

count_matrix <- as.matrix(rna[, samples])
rownames(count_matrix) <- annotation$gene_id

# Missing values should not be treated as zero counts
stopifnot(
  !anyNA(count_matrix),
  all(count_matrix >= 0),
  !anyDuplicated(rownames(count_matrix))
)

# Handle fractional estimated counts if present
count_matrix <- round(count_matrix)

metadata_rna <- data.frame(
  row.names = samples,
  genotype = factor(
    c(rep("WT", 4), rep("URE", 4)),
    levels = c("WT", "URE")
  )
)

# Replicate numbers do not imply pairing between genotypes
dds_rna <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData = metadata_rna,
  design = ~ genotype
)

# Keep genes with >=10 counts in at least 4 samples
dds_rna <- dds_rna[
  rowSums(DESeq2::counts(dds_rna) >= 10) >= 4,
]

dds_rna <- DESeq(dds_rna)

res_rna <- results(
  dds_rna,
  contrast = c("genotype", "URE", "WT"),
  alpha = 0.05
)

rna_results <- as.data.frame(res_rna) %>%
  rownames_to_column("gene_id") %>%
  left_join(annotation, by = "gene_id") %>%
  relocate(gene_name, .after = gene_id) %>%
  arrange(padj)

summary(res_rna)



vsd_rna <- varianceStabilizingTransformation(dds_rna, blind = TRUE)

pca <- plotPCA(
  vsd_rna,
  intgroup = "genotype",
  returnData = TRUE
)

percent_var <- round(100 * attr(pca, "percentVar"))

pdf("3.pdf")
ggplot(pca, aes(PC1, PC2, color = genotype)) +
  geom_point(size = 3) +
  geom_text(aes(label = name), vjust = -0.8, size = 3) +
  labs(
    x = paste0("PC1: ", percent_var[1], "%"),
    y = paste0("PC2: ", percent_var[2], "%")
  ) +
  theme_classic(base_size = 14)
dev.off()




normalized_rna <- DESeq2::counts(dds_rna, normalized = TRUE) %>%
  as.data.frame() %>%
  rownames_to_column("gene_id")

target_results <- rna_results %>%
  filter(toupper(gene_name) %in% c("SPI1", "SFPI1", "EXT1")) %>%
  left_join(normalized_rna, by = "gene_id")

target_results %>%
  select(
    gene_name, baseMean, log2FoldChange, lfcSE, padj,
    all_of(samples)
  ) %>%
  as_tibble() %>%
  print(n = Inf, width = Inf)

target_plot_data <- target_results %>%
  select(gene_id, gene_name, all_of(samples)) %>%
  pivot_longer(
    cols = all_of(samples),
    names_to = "sample",
    values_to = "normalized_count"
  ) %>%
  mutate(
    genotype = factor(
      sub("_LSK.*", "", sample),
      levels = c("WT", "URE")
    ),
    gene_label = if_else(
      toupper(gene_name) %in% c("SPI1", "SFPI1"),
      "Spi1 (PU.1)",
      "Ext1"
    )
  )

pdf("4.pdf")
ggplot(target_plot_data, aes(genotype, normalized_count, color = genotype)) +
  geom_point(
    position = position_jitter(width = 0.08, height = 0, seed = 42),
    size = 3
  ) +
  stat_summary(
    fun = mean,
    geom = "point",
    shape = 95,
    size = 10,
    color = "black"
  ) +
  facet_wrap(~ gene_label, scales = "free_y") +
  scale_y_continuous(
    limits = c(0, NA),
    expand = expansion(mult = c(0.02, 0.1))
  ) +
  labs(
    x = NULL,
    y = "DESeq2-normalized counts",
    subtitle = "Each point is one sample; black bars indicate group means"
  ) +
  theme_classic(base_size = 14) +
  theme(legend.position = "none")
dev.off()













