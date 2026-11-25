Sys.setenv(TZ = "Etc/UTC")
library(data.table)
library(dplyr)
library(rtracklayer)
library(ggplot2)

# Set it up 
counts <- fread("gene_normalized_counts.tsv")

gtf_path <- "/gs/gsfs0/users/rscharf/Tools/star_files/index/gencode.v44.annotation.gtf"

# Read only feature type (column 3) and attributes (column 9).
gtf <- read.delim(
    gtf_path,
    header = FALSE,
    sep = "\t",
    quote = "",
    comment.char = "#",
    stringsAsFactors = FALSE,
    colClasses = c(
        "NULL", "NULL", "character",
        rep("NULL", 5), "character"
    )
)

# Extract identifiers from gene records.
attributes <- gtf$V9[gtf$V3 == "gene"]

gene_map <- unique(data.table(
    gene_id = sub('.*gene_id "([^"]+)".*', '\\1', attributes),
    gene_name = sub('.*gene_name "([^"]+)".*', '\\1', attributes)
))

# Match without changing row order.
setDT(counts)
counts[, gene_name := gene_map$gene_name[
    match(gene_id, gene_map$gene_id)
]]

setcolorder(
    counts,
    c("gene_id", "gene_name",
      setdiff(names(counts), c("gene_id", "gene_name")))
)

# Correlatoin PU1 and EXT1 
counts[gene_name %in% c("SPI1", "EXT1")]

# Keep the two genes
expr <- counts[gene_name %in% c("EXT1", "SPI1")]

# Use only sample columns here. Add any other annotation columns to this list.
sample_cols <- setdiff(names(expr), c("gene_id", "gene_name"))

# Get each gene's values in the same sample order
ext1 <- unlist(
  expr[gene_name == "EXT1", ..sample_cols],
  use.names = FALSE
)
spi1 <- unlist(
  expr[gene_name == "SPI1", ..sample_cols],
  use.names = FALSE
)

# Exclude samples missing either value
keep <- complete.cases(ext1, spi1)

# Correlate log-transformed values
cor.test(log2(ext1[keep] + 1), log2(spi1[keep] + 1), method = "pearson")
cor.test(ext1[keep], spi1[keep], method = "spearman", exact = FALSE)