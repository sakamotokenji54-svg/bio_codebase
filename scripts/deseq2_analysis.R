#!/usr/bin/env Rscript
# Differential expression from Salmon output with tximport + DESeq2.
#
# Rscript deseq2_analysis.R \
#   --salmon results/salmon --metadata samples_meta.csv \
#   --tx2gene tx2gene.tsv --condition condition --ref ctrl --out de_results
#
# metadata needs a "sample" column (matching salmon folder names)
# and the condition column.

suppressPackageStartupMessages({
  library(optparse)
  library(tximport)
  library(DESeq2)
  library(ggplot2)
})

opts <- parse_args(OptionParser(option_list = list(
  make_option("--salmon",    type = "character", help = "folder with salmon sample dirs"),
  make_option("--metadata",  type = "character", help = "sample metadata CSV"),
  make_option("--tx2gene",   type = "character", help = "TSV: transcript_id, gene_id"),
  make_option("--condition", type = "character", default = "condition"),
  make_option("--ref",       type = "character", help = "reference level, e.g. ctrl"),
  make_option("--padj",      type = "double",    default = 0.05),
  make_option("--out",       type = "character", default = "de_results")
)))

dir.create(opts$out, showWarnings = FALSE, recursive = TRUE)

meta <- read.csv(opts$metadata, stringsAsFactors = FALSE)
rownames(meta) <- meta$sample
meta[[opts$condition]] <- relevel(factor(meta[[opts$condition]]), ref = opts$ref)

files <- file.path(opts$salmon, meta$sample, "quant.sf")
names(files) <- meta$sample
stopifnot(all(file.exists(files)))

tx2gene <- read.delim(opts$tx2gene, header = TRUE)
txi <- tximport(files, type = "salmon", tx2gene = tx2gene, ignoreTxVersion = TRUE)

dds <- DESeqDataSetFromTximport(txi, colData = meta,
                                design = as.formula(paste("~", opts$condition)))
dds <- dds[rowSums(counts(dds) >= 10) >= 2, ]   # drop very low-count genes
dds <- DESeq(dds)

# QC: PCA on variance-stabilized counts
vsd <- vst(dds, blind = TRUE)
pca <- plotPCA(vsd, intgroup = opts$condition) + theme_bw()
ggsave(file.path(opts$out, "pca.png"), pca, width = 6, height = 5, dpi = 150)

# one result table per non-reference level
for (lvl in setdiff(levels(meta[[opts$condition]]), opts$ref)) {
  coef_name <- paste0(opts$condition, "_", lvl, "_vs_", opts$ref)
  res <- lfcShrink(dds, coef = coef_name, type = "apeglm")
  res <- res[order(res$padj), ]
  tab <- as.data.frame(res)
  tab$gene_id <- rownames(tab)
  write.csv(tab, file.path(opts$out, paste0(coef_name, ".csv")), row.names = FALSE)

  tab$sig <- !is.na(tab$padj) & tab$padj < opts$padj & abs(tab$log2FoldChange) > 1
  volcano <- ggplot(tab, aes(log2FoldChange, -log10(pvalue), colour = sig)) +
    geom_point(size = 0.6, alpha = 0.6) +
    scale_colour_manual(values = c(`FALSE` = "grey70", `TRUE` = "firebrick")) +
    labs(title = coef_name, colour = paste("padj <", opts$padj)) +
    theme_bw()
  ggsave(file.path(opts$out, paste0(coef_name, "_volcano.png")), volcano,
         width = 6, height = 5, dpi = 150)

  message(sprintf("%s: %d significant genes", coef_name, sum(tab$sig)))
}

write.csv(counts(dds, normalized = TRUE), file.path(opts$out, "normalized_counts.csv"))
