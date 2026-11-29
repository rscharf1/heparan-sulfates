Sys.setenv(TZ = "America/New_York")

library(DESeq2)
library(dplyr)
library(tibble)
library(tidyr)
library(ggplot2)

atac <- read.delim(
  "GSE250619_atacseq_rawCounts.tsv",
  check.names = FALSE
)

samples <- c(
  paste0("WT_LSK_rep", 1:3),
  paste0("URE_LSK_rep", 1:3)
)

atac_matrix <- as.matrix(atac[, samples])
rownames(atac_matrix) <- atac$peak

metadata_atac <- data.frame(
  row.names = samples,
  genotype = factor(
    c(rep("WT", 3), rep("URE", 3)),
    levels = c("WT", "URE")
  )
)

# These are independent mice; replicate numbers do not imply pairing.
dds_atac <- DESeqDataSetFromMatrix(
  countData = atac_matrix,
  colData = metadata_atac,
  design = ~ genotype
)

# Retain peaks with >=10 counts in at least 3 samples
keep <- rowSums(DESeq2::counts(dds_atac) >= 10) >= 3
dds_atac <- dds_atac[keep, ]

dds_atac <- DESeq(dds_atac)

res_atac <- results(
  dds_atac,
  contrast = c("genotype", "URE", "WT"),
  alpha = 0.05
)

atac_results <- as.data.frame(res_atac) %>%
  rownames_to_column("peak")

# Check whether any sample behaves unusually
vsd_atac <- varianceStabilizingTransformation(dds_atac, blind = TRUE)

pdf("1.pdf")
	plotPCA(vsd_atac, intgroup = "genotype")
dev.off()

#####################

# Install once if needed:
BiocManager::install(c(
  "TxDb.Mmusculus.UCSC.mm10.knownGene",
  "org.Mm.eg.db"
))

library(GenomicRanges)
library(GenomicFeatures)
library(TxDb.Mmusculus.UCSC.mm10.knownGene)
library(org.Mm.eg.db)

txdb <- TxDb.Mmusculus.UCSC.mm10.knownGene

ext1_entrez <- AnnotationDbi::mapIds(
  org.Mm.eg.db,
  keys = "Ext1",
  keytype = "SYMBOL",
  column = "ENTREZID",
  multiVals = "first"
)

# ext1_transcripts <- transcriptsBy(txdb, by = "gene")[
#   [unname(ext1_entrez)]
# ]

ext1_transcripts <- transcriptsBy(txdb, by = "gene")[[unname(ext1_entrez)]]

ext1_tss <- unique(resize(ext1_transcripts, width = 1, fix = "start"))

ext1_promoters <- promoters(
  ext1_tss,
  upstream = 2000,
  downstream = 2001
)

as.data.frame(ext1_tss)

# Parse ALL input peaks, including those removed by the count filter
peak_coordinates <- atac %>%
  dplyr::select(peak) %>%
  extract(
    peak,
    into = c("chr", "start", "end"),
    regex = "^([^:]+):([0-9]+)-([0-9]+)$",
    remove = FALSE,
    convert = TRUE
  )

peak_gr <- makeGRangesFromDataFrame(
  peak_coordinates,
  keep.extra.columns = TRUE,
  starts.in.df.are.0based = FALSE
)

promoter_hits <- overlapsAny(
  peak_gr,
  ext1_promoters,
  ignore.strand = TRUE
)

ext1_peaks <- peak_coordinates %>%
  filter(promoter_hits)

ext1_peaks

ext1_accessibility <- ext1_peaks %>%
  left_join(atac_results, by = "peak") %>%
  mutate(
    tested = peak %in% rownames(dds_atac)
  ) %>%
  dplyr::select(
    peak, tested, baseMean,
    log2FoldChange, lfcSE, pvalue, padj
  )

ext1_accessibility  

# Apply the fitted size factors to all original peaks
normalized_atac <- sweep(
  atac_matrix,
  MARGIN = 2,
  STATS = sizeFactors(dds_atac),
  FUN = "/"
)

ext1_plot_data <- normalized_atac[
  ext1_peaks$peak, ,
  drop = FALSE
] %>%
  as.data.frame() %>%
  rownames_to_column("peak") %>%
  pivot_longer(
    cols = all_of(samples),
    names_to = "sample",
    values_to = "normalized_count"
  ) %>%
  mutate(
    genotype = factor(
      sub("_LSK.*", "", sample),
      levels = c("WT", "URE")
    )
  )

pdf("2.pdf")
ggplot(
  ext1_plot_data,
  aes(genotype, normalized_count, color = genotype)
) +
  geom_point(
    position = position_jitter(width = 0.08, height = 0, seed = 42),
    size = 3
  ) +
  facet_wrap(~ peak, scales = "free_y") +
  labs(
    title = "Accessibility near Ext1 transcription start sites",
    x = NULL,
    y = "Normalized ATAC peak counts"
  ) +
  theme_classic(base_size = 14) +
  theme(legend.position = "none")
dev.off()

