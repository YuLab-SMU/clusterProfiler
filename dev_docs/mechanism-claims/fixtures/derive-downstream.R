#!/usr/bin/env Rscript
## Derive the frozen downstream-attribution evaluation fixture from the
## 43_propose_verify experiment (adjudicate-interpret). Run from the package root:
##   R_LIBS_USER=~/Rlib Rscript dev_docs/mechanism-claims/fixtures/derive-downstream.R
##
## This script only reconstructs the DE membership of the candidates the old
## pipeline reported as GPSAdb A-level corroborated. It does not call GPSAdb:
## the frozen summary records which candidates reached A-level, and this script
## re-derives whether each candidate is itself one of the DE genes using the
## same thresholds as scripts/43_propose_verify_experiment.R.

.libPaths(c("~/Rlib", .libPaths()))
suppressMessages({
    pkgload::load_all(".", quiet = TRUE)
    library(org.Hs.eg.db)
    library(DESeq2)
})

ai <- "../adjudicate-interpret"
stopifnot(dir.exists(ai))
outdir <- "dev_docs/mechanism-claims/fixtures"

all_sym <- AnnotationDbi::keys(org.Hs.eg.db, keytype = "SYMBOL")
alias_of <- function(g) tryCatch(unique(unlist(clusterProfiler:::mechanism_gpsadb_names(g))),
                                 error = function(e) g)

prep_de_from_table <- function(path, gene_col, lfc_col, padj_col) {
    res <- read.delim(path, stringsAsFactors = FALSE)
    e2s <- suppressMessages(clusterProfiler::bitr(res[[gene_col]], "ENSEMBL", "SYMBOL",
                                               org.Hs.eg.db, drop = TRUE))
    res <- merge(res, e2s[!duplicated(e2s$SYMBOL), ],
                 by.x = gene_col, by.y = "ENSEMBL")
    sig <- res[!is.na(res[[padj_col]]) & res[[padj_col]] < 0.05 &
                   abs(res[[lfc_col]]) >= 1, ]
    de <- data.frame(gene = sig$SYMBOL, log2FoldChange = sig[[lfc_col]],
                     padj = sig[[padj_col]])
    unique(de$gene[!is.na(de$gene)])
}

prep_hypoxia <- function() prep_de_from_table(file.path(ai, "data/hif_res.tsv"),
                                              "gene_id", "log2FoldChange", "padj")
prep_airway <- function() prep_de_from_table(file.path(ai, "data/airway_de_table.tsv"),
                                             "gene_id", "log2FoldChange", "padj")

prep_mcf7 <- function(ko_a) {
    cts <- as.matrix(read.delim(gzfile(file.path(ai, "data/GSE246363_counts.tsv.gz")),
                                row.names = 1, check.names = FALSE))
    ntc <- c("SAM24423296", "SAM24423297")
    cols <- c(ntc, ko_a)
    cd <- data.frame(row.names = cols,
                     condition = factor(c(rep("ctrl", 2), rep("ko", 2)),
                                        levels = c("ctrl", "ko")))
    dds <- DESeqDataSetFromMatrix(cts[, cols], cd, ~condition)
    dds <- dds[rowSums(counts(dds)) >= 10, ]
    dds <- DESeq(dds, quiet = TRUE)
    res <- as.data.frame(results(dds, contrast = c("condition", "ko", "ctrl")))
    res$gene_id <- rownames(res)
    res <- res[!is.na(res$padj), ]
    e2s <- suppressMessages(clusterProfiler::bitr(res$gene_id, "ENSEMBL", "SYMBOL",
                                               org.Hs.eg.db, drop = TRUE))
    res <- merge(res, e2s[!duplicated(e2s$SYMBOL), ],
                 by.x = "gene_id", by.y = "ENSEMBL")
    sig <- res[res$padj < 0.05 & abs(res$log2FoldChange) >= 1, ]
    unique(sig$SYMBOL[!is.na(sig$SYMBOL)])
}

de_sets <- list(
    hypoxia = prep_hypoxia(),
    airway = prep_airway(),
    mcf7_esr1 = prep_mcf7(c("SAM24423300", "SAM24423301")),
    mcf7_foxa1 = prep_mcf7(c("SAM24423302", "SAM24423303"))
)

summ <- read.delim(file.path(ai, "results/43_propose_verify_summary.tsv"),
                   stringsAsFactors = FALSE, check.names = FALSE)
stopifnot(all(c("dataset", "truth", "n_corrob", "n_corrob_DE_target",
                "false_verif_DE_frac", "corroborated") %in% names(summ)))

rows <- list(); sums <- list()
for (i in seq_len(nrow(summ))) {
    lab <- summ$dataset[i]
    de <- de_sets[[lab]]
    stopifnot(!is.null(de))
    cand <- strsplit(summ$corroborated[i], "|", fixed = TRUE)[[1]]
    cand <- cand[nzchar(cand)]
    stopifnot(length(cand) == summ$n_corrob[i])
    is_de <- vapply(cand, function(g) any(alias_of(g) %in% de), logical(1))
    stopifnot(sum(is_de) == summ$n_corrob_DE_target[i])
    truth_aliases <- alias_of(summ$truth[i])
    rows[[i]] <- data.frame(
        case = lab,
        truth = summ$truth[i],
        candidate = cand,
        candidate_aliases = vapply(cand, function(g) paste(alias_of(g), collapse = ","), ""),
        entity_is_de = is_de,
        old_corroborated = TRUE,
        expected_necessity_state = "support",
        expected_driver_state = "undetermined",
        required_driver_gaps = ifelse(
            is_de,
            "upstreamness_not_established;entity_is_de",
            "upstreamness_not_established"),
        stringsAsFactors = FALSE
    )
    sums[[i]] <- data.frame(
        case = lab, truth = summ$truth[i], truth_aliases = paste(truth_aliases, collapse = ","),
        n_corrob = length(cand), n_corrob_de = sum(is_de),
        n_corrob_non_de = sum(!is_de),
        old_false_verif_de_frac = if (length(cand)) round(sum(is_de) / length(cand), 3) else NA_real_,
        truth_in_corroborated = any(vapply(truth_aliases, function(a) any(toupper(cand) == toupper(a)), logical(1))),
        truth_is_de = any(truth_aliases %in% de),
        stringsAsFactors = FALSE
    )
}

out <- do.call(rbind, rows)
sm <- do.call(rbind, sums)
stopifnot(nrow(out) == sum(summ$n_corrob),
          sum(out$entity_is_de) == sum(summ$n_corrob_DE_target))

write.table(out, file.path(outdir, "downstream-cases.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE, na = "NA", fileEncoding = "UTF-8")
write.table(sm, file.path(outdir, "downstream-summary.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE, na = "NA", fileEncoding = "UTF-8")
cat(sprintf("wrote %d candidates (%d DE, frac %.3f)\n",
            nrow(out), sum(out$entity_is_de), mean(out$entity_is_de)))
print(sm)
