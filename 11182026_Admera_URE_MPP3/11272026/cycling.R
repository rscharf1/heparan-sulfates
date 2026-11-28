Sys.setenv(TZ = "America/New_York")
library(data.table)
library(dplyr)
library(DESeq2)
library(ggplot2)
library(tidyr)
library(tibble)
library(ggrepel)
library(msigdbr)
library(fgsea)

obj <- readRDS("11272026_analysis_checkpoint.rds")
str(obj, max.level = 1)

# Goal: Look at cell cycling 

# Mouse Hallmark gene sets
hallmark <- msigdbr(
  db_species = "MM",
  species = "Mus musculus",
  collection = "MH"
)

pathways <- split(hallmark$gene_symbol, hallmark$gs_name)
pathways <- lapply(pathways, unique)

cycling_sets <- c(
  "HALLMARK_E2F_TARGETS",
  "HALLMARK_G2M_CHECKPOINT"
)

# Rank all eligible genes by signed DESeq2 Wald statistic.
# For duplicate symbols, retain the most highly expressed gene ID.
rank_df <- obj$results_df %>%
  filter(
    !is.na(gene_name),
    gene_name != "",
    is.finite(stat),
    !is.na(pvalue)
  ) %>%
  arrange(desc(baseMean), gene_id) %>%
  distinct(gene_name, .keep_all = TRUE)

ranks <- setNames(rank_df$stat, rank_df$gene_name)
ranks <- sort(ranks, decreasing = TRUE)

set.seed(42)

hallmark_gsea <- fgseaMultilevel(
  pathways = pathways,
  stats = ranks,
  minSize = 15,
  maxSize = 500,
  nproc = 1
)

hallmark_gsea %>% 
	select(pathway, padj, NES) %>% 
	filter(padj < 0.05)

cycling_gsea <- as.data.frame(hallmark_gsea) %>%
  filter(pathway %in% cycling_sets) %>%
  select(pathway, NES, pval, padj, size, leadingEdge)

cycling_gsea %>%
  select(-leadingEdge)

cycling_names <- c(
  "HALLMARK_E2F_TARGETS",
  "HALLMARK_G2M_CHECKPOINT",
  "HALLMARK_MITOTIC_SPINDLE"
)

# Genes driving each enrichment
leading_edge_genes <- hallmark_gsea %>%
  as.data.frame() %>%
  filter(pathway %in% cycling_names) %>%
  select(pathway, NES, padj, leadingEdge) %>%
  unnest_longer(leadingEdge, values_to = "gene_name") %>%
  as_tibble()

leading_edge_genes %>%
  group_by(pathway) %>%
  slice_head(n = 5) %>%
  ungroup() %>%
  print(n = Inf)



cycling_markers <- c(
  "Mki67", "Pcna",
  "Mcm2", "Mcm3", "Mcm4", "Mcm5", "Mcm6", "Mcm7",
  "Cdk1", "Ccna2", "Ccnb1", "Ccnb2",
  "Top2a", "Ube2c", "Birc5"
)

norm_df <- DESeq2::counts(obj$dds, normalized = TRUE) %>%
  as.data.frame() %>%
  tibble::rownames_to_column("gene_id")

cycling_check <- obj$results_df %>%
  filter(gene_name %in% cycling_markers) %>%
  left_join(norm_df, by = "gene_id") %>%
  mutate(
    log2FC_51 = log2((`51_high` + 1) / (`51_low` + 1)),
    log2FC_73 = log2((`73_high` + 1) / (`73_low` + 1))
  ) %>%
  select(
    gene_name, log2FoldChange, padj,
    log2FC_51, log2FC_73,
    `51_high`, `51_low`, `73_high`, `73_low`
  ) %>%
  arrange(match(gene_name, cycling_markers))

print(as_tibble(cycling_check), n = Inf, width = Inf)





