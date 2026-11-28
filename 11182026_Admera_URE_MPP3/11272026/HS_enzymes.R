Sys.setenv(TZ = "America/New_York")
library(data.table)
library(dplyr)
library(DESeq2)
library(ggplot2)
library(tidyr)
library(tibble)
library(ggrepel)

obj <- readRDS("11272026_analysis_checkpoint.rds")

str(obj, max.level = 1)

# Goal: Look at HS gene expression between high and low 

hs_genes <- fread("~/steidl_lab/heparan-sulfates/useful_stuff/HS_genes_10182026.csv")

# Your HS gene list
hs_list <- as.data.frame(hs_genes) %>%
  transmute(
    requested_gene = trimws(Gene),
    Category,
    symbol_key = toupper(requested_gene)
  ) %>%
  distinct()

# Results from the saved analysis
de_results <- obj$results_df %>%
  mutate(symbol_key = toupper(gene_name))

# Normalized counts for genes retained in DESeq2
norm_counts <- DESeq2::counts(obj$dds, normalized = TRUE) %>%
  as.data.frame() %>%
  rownames_to_column("gene_id")

# Match the HS list to results and counts
hs_results <- hs_list %>%
  left_join(de_results, by = "symbol_key") %>%
  left_join(norm_counts, by = "gene_id") %>%
  mutate(
    # Descriptive paired fold changes; +1 avoids division by zero
    log2FC_51 = log2((`51_high` + 1) / (`51_low` + 1)),
    log2FC_73 = log2((`73_high` + 1) / (`73_low` + 1)),

    paired_direction = case_when(
      is.na(log2FC_51) | is.na(log2FC_73) ~ NA_character_,
      log2FC_51 > 0 & log2FC_73 > 0 ~ "Higher in HS-high in both",
      log2FC_51 < 0 & log2FC_73 < 0 ~ "Higher in HS-low in both",
      TRUE ~ "Mixed or unchanged"
    ),

    significant = !is.na(padj) & padj < 0.05
  ) %>%
  select(-symbol_key) %>%
  arrange(is.na(padj), padj)

# Inspect the panel
hs_results %>%
  select(
    requested_gene, gene_name, Category,
    log2FoldChange, padj, paired_direction,
    `51_high`, `51_low`, `73_high`, `73_low`
  ) %>% tail(10)

pdf("2.pdf")

hs_plot_data <- hs_results %>%
  filter(!is.na(gene_id)) %>%
  distinct(gene_id, .keep_all = TRUE) %>%
  pivot_longer(
    cols = all_of(c("51_high", "51_low", "73_high", "73_low")),
    names_to = "sample",
    values_to = "normalized_count"
  ) %>%
  mutate(
    subject = sub("_.*", "", sample),
    condition = factor(
      sub(".*_", "", sample),
      levels = c("low", "high")
    )
  )

ggplot(
  hs_plot_data,
  aes(
    x = condition,
    y = log2(normalized_count + 1),
    color = subject,
    group = subject
  )
) +
  geom_line() +
  geom_point(size = 2) +
  facet_wrap(~ gene_name, scales = "free_y", ncol = 4) +
  labs(
    x = "HS population",
    y = "log2(normalized count + 1)",
    color = "Mouse"
  ) +
  theme_bw()

dev.off()

###############
hs_symbols <- unique(toupper(trimws(hs_genes$Gene)))

volcano_df <- obj$results_df %>%
  mutate(
    HS_gene = toupper(trimws(gene_name)) %in% hs_symbols,
    neg_log10_padj = -log10(pmax(padj, .Machine$double.xmin))
  ) %>%
  filter(
    is.finite(log2FoldChange),
    is.finite(neg_log10_padj)
  )

pdf("3.pdf")

ggplot(volcano_df, aes(log2FoldChange, neg_log10_padj)) +
  geom_point(color = "grey75", alpha = 0.6, size = 1.3) +
  geom_point(
    data = filter(volcano_df, HS_gene),
    color = "#D73027",
    size = 2,
    alpha = 0.9
  ) +
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed",
    color = "grey45"
  ) +
  geom_vline(
    xintercept = 0,
    linetype = "dotted",
    color = "grey45"
  ) +
  labs(
    x = "log2 fold change (HS-high / HS-low)",
    y = expression(-log[10]("adjusted p-value")),
    subtitle = "HS-related genes highlighted in red"
  ) +
  theme_classic(base_size = 14)

ggplot(volcano_df, aes(log2FoldChange, neg_log10_padj)) +
  geom_point(color = "grey75", alpha = 0.6, size = 1.3) +
  geom_point(
    data = filter(volcano_df, HS_gene),
    color = "#D73027",
    size = 2
  ) +
  geom_text_repel(
    data = filter(
      volcano_df,
      HS_gene,
      abs(log2FoldChange) > 2,
      padj < 0.05
    ),
    aes(label = gene_name),
    size = 3.5,
    max.overlaps = Inf,
    box.padding = 0.5,
    seed = 42
  ) +
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed",
    color = "grey45"
  ) +
  geom_vline(
    xintercept = c(-2, 2),
    linetype = "dashed",
    color = "grey45"
  ) +
  labs(
    x = "log2 fold change (HS-high / HS-low)",
    y = expression(-log[10]("adjusted p-value")),
    subtitle = "HS-related genes highlighted in red"
  ) +
  theme_classic(base_size = 14)

dev.off()

###########

# Find the mouse Ext1 gene ID
ext1_id <- obj$gene_annotation %>%
  filter(toupper(gene_name) == "EXT1") %>%
  pull(gene_id) %>%
  unique()

ext1_id <- intersect(ext1_id, rownames(obj$dds))
stopifnot(length(ext1_id) == 1)

# Extract normalized counts and match sample metadata
nc <- DESeq2::counts(obj$dds, normalized = TRUE)
meta <- as.data.frame(obj$metadata)[colnames(nc), , drop = FALSE]

ext1_df <- data.frame(
  sample = colnames(nc),
  expression = as.numeric(nc[ext1_id, ]),
  condition = factor(meta$condition, levels = c("low", "high")),
  subject = factor(meta$subject)
)

pdf("4.pdf")

ggplot(
  ext1_df,
  aes(condition, expression, color = subject, group = subject)
) +
  geom_line(linewidth = 0.7, alpha = 0.7) +
  geom_point(size = 4) +
  geom_text_repel(
    aes(label = sample),
    size = 3.5,
    seed = 42,
    show.legend = FALSE
  ) +
  scale_x_discrete(labels = c(low = "HS-low", high = "HS-high")) +
  scale_y_continuous(
    limits = c(0, NA),
    expand = expansion(mult = c(0.05, 0.15))
  ) +
  labs(
    title = "Ext1 expression",
    x = NULL,
    y = "Normalized counts",
    color = "Mouse"
  ) +
  theme_classic(base_size = 14)

dev.off()

# Show the underlying values
ext1_df





