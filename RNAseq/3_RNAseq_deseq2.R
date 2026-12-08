#!/usr/bin/env Rscript
# Author: Dae Kwan Ko (Michigan State University)
# Publication preparation: 2026-12-08; original statistical analysis retained.
# Usage: Rscript 3_RNAseq_deseq2.R sample_manifest.tsv NEW_OUTDIR
# The manifest contains sample_id and count_file columns. Paths relative to
# the manifest directory are supported. Confirm file identities from metadata.
# Original analysis: first 28,775 rows, separate genotype models, summed
# counts >100, stress vs ctrl, apeglm shrinkage, adjusted P <0.05.
# The original export did NOT apply a fold-change threshold.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: Rscript 3_RNAseq_deseq2.R sample_manifest.tsv NEW_OUTDIR")
}
manifest_path <- normalizePath(args[1], mustWork = TRUE)
out <- args[2]
if (file.exists(out)) stop("Output already exists: ", out)
packages <- c("limma", "edgeR", "DESeq2", "apeglm", "EnhancedVolcano", "S4Vectors")
missing_packages <- packages[!vapply(packages, requireNamespace,
                                    logical(1), quietly = TRUE)]
if (length(missing_packages)) {
  stop("Install the required packages: ", paste(missing_packages, collapse = ", "))
}
suppressPackageStartupMessages({
  library(edgeR)
  library(DESeq2)
})

# Explicit design and ordering, taken from the original script.
genotype_codes <- c("c", "m", "s")
genotype_labels <- c(c = "Col-0", m = "bzip2860", s = "coffin1")
expected <- do.call(rbind, lapply(genotype_codes, function(code) {
  data.frame(sample_id = paste(code, rep(c("D6", "T6"), each = 3L),
                               rep(1:3, times = 2L), sep = "_"),
             genotype = code, treatments = rep(c("ctrl", "stress"), each = 3L),
             replicate = rep(1:3, times = 2L), stringsAsFactors = FALSE)
}))
manifest <- read.delim(manifest_path, header = TRUE, colClasses = "character",
                       check.names = FALSE, quote = "", comment.char = "",
                       na.strings = character(), stringsAsFactors = FALSE)
if (!all(c("sample_id", "count_file") %in% names(manifest))) {
  stop("Manifest must have sample_id and count_file columns")
}
if (nrow(manifest) != 18L || anyDuplicated(manifest$sample_id) ||
    !setequal(manifest$sample_id, expected$sample_id)) {
  stop("Manifest must contain exactly the 18 original sample IDs, once each")
}
manifest <- manifest[match(expected$sample_id, manifest$sample_id), , drop = FALSE]
if (anyNA(manifest$count_file) || any(!nzchar(trimws(manifest$count_file)))) {
  stop("Fill in all count_file paths using verified original sample identities")
}
resolve_path <- function(path) {
  path <- path.expand(path)
  if (!grepl("^/", path)) path <- file.path(dirname(manifest_path), path)
  normalizePath(path, mustWork = TRUE)
}
paths <- vapply(manifest$count_file, resolve_path, character(1), USE.NAMES = FALSE)
if (anyDuplicated(paths)) stop("Each sample must have a distinct count file")
expected$count_file <- paths

# Keep historical row selection; fail rather than silently change gene universe.
n_genes <- 28775L
read_counts <- function(path) {
  x <- read.table(path, header = FALSE, sep = "\t", quote = "",
                  comment.char = "", colClasses = c("character", "numeric"),
                  stringsAsFactors = FALSE)
  if (ncol(x) != 2L || nrow(x) < n_genes) stop("Unexpected HTSeq format: ", path)
  gene_rows <- seq_len(n_genes)
  ids <- x[gene_rows, 1]
  vals <- x[gene_rows, 2]
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids) || any(grepl("^__", ids))) {
    stop("Invalid or duplicate gene IDs within first 28,775 rows: ", path)
  }
  if (nrow(x) > n_genes && any(!grepl("^__", x[-gene_rows, 1]))) {
    stop("Rows after 28,775 include non-summary features; verify original gene universe: ", path)
  }
  if (any(!is.finite(vals)) || any(vals < 0 | vals != floor(vals)) ||
      any(vals > .Machine$integer.max)) stop("Invalid integer counts: ", path)
  setNames(as.integer(vals), ids)
}
count_list <- lapply(paths, read_counts)
reference_ids <- names(count_list[[1]])
for (i in seq_along(count_list)) {
  if (!identical(names(count_list[[i]]), reference_ids)) {
    stop("Gene IDs/order differ from first count file: ", paths[i],
         "; verify original files before rerunning")
  }
}
counts <- do.call(cbind, count_list)
rownames(counts) <- reference_ids
colnames(counts) <- expected$sample_id

if (!dir.create(out, recursive = FALSE)) stop("Cannot create output directory: ", out)
write.table(expected, file.path(out, "sample_manifest_resolved.tsv"), sep = "\t",
            row.names = FALSE, quote = FALSE)
write.table(counts, file.path(out, "raw_counts.tsv"), sep = "\t", quote = FALSE,
            col.names = NA)
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
write.table(data.frame(file = paths, md5 = unname(tools::md5sum(paths))),
            file.path(out, "input_md5.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

# PDF helper ensures device closure even if plotting fails.
write_pdf <- function(path, draw, width = 7, height = 7) {
  grDevices::pdf(path, width = width, height = height)
  on.exit(grDevices::dev.off(), add = TRUE)
  draw()
  invisible(NULL)
}
write_result <- function(result, filename) {
  write.table(as.data.frame(result), file.path(out, filename), sep = "\t")
}

run_genotype <- function(code) {
  label <- unname(genotype_labels[code])
  keep_samples <- expected$genotype == code
  meta <- expected[keep_samples, , drop = FALSE]
  mat <- counts[, meta$sample_id, drop = FALSE]
  mat <- mat[rowSums(mat) > 100, , drop = FALSE] # strict >100, not >=100
  if (!nrow(mat)) stop("No genes pass original count filter for ", label)
  # Reference level and coefficient match the original script.
  treatments <- factor(meta$treatments, levels = c("ctrl", "stress"))
  col_data <- S4Vectors::DataFrame(treatments = treatments, row.names = meta$sample_id)
  dge <- edgeR::DGEList(counts = mat, group = treatments, remove.zeros = TRUE)
  write_pdf(file.path(out, paste0("MDS_", label, ".pdf")), function() {
    limma::plotMDS(dge, main = paste("MDS:", label), pch = 19,
                   col = c(rep("black", 3), rep("red", 3)))
  })
  dds <- DESeq2::DESeqDataSetFromMatrix(countData = mat, colData = col_data,
                                         design = ~ treatments)
  dds <- DESeq2::DESeq(dds)
  coef_name <- "treatments_stress_vs_ctrl"
  if (!coef_name %in% DESeq2::resultsNames(dds)) stop("Unexpected model coefficient")
  # Preserve DESeq2's original default results() settings (including alpha).
  # alpha=0.05 here could change independent filtering; do not introduce it.
  res <- DESeq2::results(dds, name = coef_name)
  shr <- DESeq2::lfcShrink(dds, coef = coef_name, type = "apeglm")
  # Original diagnostic plots; use public metadata access instead of slots.
  md <- as.data.frame(S4Vectors::mcols(dds))
  if (all(c("dispGeneEst", coef_name) %in% names(md))) {
    write_pdf(file.path(out, paste0("fold_change_vs_dispersion_", label, ".pdf")), function() {
      plot(md[[coef_name]], md$dispGeneEst, xlab = "Fold change of expression (T/D)",
           ylab = "Gene dispersion estimate", pch = 19, cex = 0.4)
    })
  } else warning("Dispersion diagnostic metadata unavailable for ", label)
  write_pdf(file.path(out, paste0("dispersion_", label, ".pdf")), function() DESeq2::plotDispEsts(dds))
  write_pdf(file.path(out, paste0("MA_shrunken_", label, ".pdf")), function() {
    DESeq2::plotMA(shr, ylim = c(-5, 5), alpha = 0.05, main = paste(label, "with shrinkage"))
  })
  write_pdf(file.path(out, paste0("MA_unshrunken_", label, ".pdf")), function() {
    DESeq2::plotMA(res, ylim = c(-5, 5), alpha = 0.05, main = paste(label, "without shrinkage"))
  })
  for (labels in c(TRUE, FALSE)) {
    # Retain original volcano plot display thresholds and limits only.
    p_args <- list(toptable = shr, lab = rownames(shr), x = "log2FoldChange", y = "padj",
                   pCutoff = 0.05, FCcutoff = 1, ylim = c(0, 320), xlim = c(-6, 12))
    if (!labels) p_args$labSize <- 0
    volcano <- do.call(EnhancedVolcano::EnhancedVolcano, p_args)
    suffix <- if (labels) "with_labels" else "without_labels"
    write_pdf(file.path(out, paste0("Volcano_", label, "_", suffix, ".pdf")), function() print(volcano))
  }
  # Preserve the original DEG selection: adjusted P <0.05, regardless of LFC.
  deg <- shr[!is.na(shr$padj) & shr$padj < 0.05, ]
  write_result(res, paste0("deseq2_all_unshrunken_", label, ".tsv"))
  write_result(shr, paste0("deseq2_all_shrunken_", label, ".tsv"))
  write_result(deg, paste0("deseq2_gene_list_0.05_padj_", label, ".txt"))
  write.table(DESeq2::counts(dds, normalized = TRUE),
              file.path(out, paste0("normalized_counts_", label, ".tsv")),
              sep = "\t", quote = FALSE, col.names = NA)
  write.table(data.frame(sample_id = colnames(dds), size_factor = DESeq2::sizeFactors(dds)),
              file.path(out, paste0("size_factors_", label, ".tsv")),
              sep = "\t", row.names = FALSE, quote = FALSE)
  saveRDS(dds, file.path(out, paste0("dds_", label, ".rds")))
  data.frame(genotype = label, genes_retained = nrow(mat), DEGs = nrow(deg))
}
summary <- do.call(rbind, lapply(genotype_codes, run_genotype))
# Historical retained-gene counts, from comments in the original code only.
summary$historical_retained <- c(20370L, 20366L, 19954L)
summary$matches_historical <- summary$genes_retained == summary$historical_retained
write.table(summary, file.path(out, "analysis_summary.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
if (!all(summary$matches_historical)) warning("Retained gene counts differ from original script comments; investigate before claiming reproduction")
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
print(summary)
