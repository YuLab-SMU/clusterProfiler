#!/usr/bin/env Rscript
## Build per-case "proposed mechanism" data for the diagram.
## Run from the package root:
##   R_LIBS_USER=~/Rlib Rscript dev_docs/mechanism-claims/figure/case_data.R
## Writes dev_docs/mechanism-claims/figure/case-data.json
##
## For each case: programs (top by padj), proposed regulators (profile activity,
## restricted collection hits), the evidence actually available offline
## (legacy-A necessity labels + KnockTF where a significant target set exists),
## the adjudicated states/gaps, and the next test for the truth regulator.

options(stringsAsFactors = FALSE, warn = 1)
root <- normalizePath(".")
suppressMessages({
    pkgload::load_all(root, quiet = TRUE, helpers = FALSE)
    library(org.Hs.eg.db)
    library(jsonlite)
})
ai <- file.path(root, "../adjudicate-interpret")
alias_of <- function(g) {
    tryCatch(unique(unlist(clusterProfiler:::mechanism_gpsadb_names(g))),
             error = function(e) g)
}
out_path <- file.path(root, "dev_docs/mechanism-claims/figure/case-data.json")

## ---------------------------------------------------------------- inputs
down <- utils::read.delim(file.path(root, "dev_docs/mechanism-claims/fixtures/downstream-cases.tsv"),
                          check.names = FALSE)
net <- utils::read.delim(file.path(ai, "results/audit-benchmark-4215/inputs/collectri_net.tsv"),
                         check.names = FALSE)
tft <- suppressMessages(clusterProfiler::mechanism_sets(
    "tf", cache_dir = file.path(root, "../biomedical-knowledge-mining-book/cache")))
tft_reg <- stats::setNames(vapply(tft@gsid2name$gsid, function(g) {
    r <- clusterProfiler:::mechanism_regulator(g)
    if (!length(r) || all(is.na(r))) NA_character_ else as.character(r[[1]])
}, character(1)), tft@gsid2name$gsid)
tft_sets <- data.frame(entity = unname(tft_reg[tft@gsid2gene$gsid]),
                       gene = tft@gsid2gene$gene, stringsAsFactors = FALSE)
tft_sets <- tft_sets[!is.na(tft_sets$entity) & nzchar(tft_sets$entity) &
                         !is.na(tft_sets$gene), , drop = FALSE]
tft_sets <- tft_sets[!duplicated(tft_sets[, c("entity", "gene")]), , drop = FALSE]

## KnockTF: significant target-set overlap per truth TF (as in P7 channel B)
ktf_meta <- utils::read.delim(file.path(ai, "results/p4/knocktf_drivers_meta.tsv"),
                              check.names = FALSE)
ktf_prof <- as.matrix(utils::read.delim(file.path(ai, "results/p4/knocktf_drivers_profiles.tsv"),
                                         row.names = 1, check.names = FALSE))
ktf_sets <- lapply(seq_len(nrow(ktf_meta)), function(i)
    rownames(ktf_prof)[abs(ktf_prof[, ktf_meta$dataset[i]]) >= 1])
names(ktf_sets) <- ktf_meta$driver
ktf_agg <- split(unlist(ktf_sets), rep(names(ktf_sets), lengths(ktf_sets)))

## ---------------------------------------------------------------- case prep
prep_table <- function(path, gene_col = "gene_id", lfc_col = "log2FoldChange",
                       padj_col = "padj") {
    res <- utils::read.delim(path, stringsAsFactors = FALSE)
    e2s <- suppressMessages(clusterProfiler::bitr(res[[gene_col]], "ENSEMBL", "SYMBOL",
                                                  org.Hs.eg.db, drop = TRUE))
    res <- merge(res, e2s[!duplicated(e2s$SYMBOL), ], by.x = gene_col, by.y = "ENSEMBL")
    sig <- res[!is.na(res[[padj_col]]) & res[[padj_col]] < 0.05 &
                   abs(res[[lfc_col]]) >= 1, ]
    de <- data.frame(gene = sig$SYMBOL, log2FoldChange = sig[[lfc_col]],
                     padj = sig[[padj_col]])
    ## the activity generator takes the WHOLE measured vector, not the DE subset
    sv <- stats::setNames(suppressWarnings(as.numeric(res[[lfc_col]])), res$SYMBOL)
    sv <- sv[is.finite(sv)]
    list(de = de[!duplicated(de$gene), ], universe = unique(res$SYMBOL), signed = sv)
}
prep_de_obj <- function(res) {
    res$gene_id <- rownames(res); res <- res[!is.na(res$padj), ]
    e2s <- suppressMessages(clusterProfiler::bitr(res$gene_id, "ENSEMBL", "SYMBOL",
                                                  org.Hs.eg.db, drop = TRUE))
    res <- merge(res, e2s[!duplicated(e2s$SYMBOL), ], by.x = "gene_id", by.y = "ENSEMBL")
    sig <- res[res$padj < 0.05 & abs(res$log2FoldChange) >= 1, ]
    de <- data.frame(gene = sig$SYMBOL, log2FoldChange = sig$log2FoldChange,
                     padj = sig$padj)
    sv <- stats::setNames(as.numeric(res$log2FoldChange), res$SYMBOL)
    sv <- sv[is.finite(sv)]
    list(de = de[!duplicated(de$gene), ], universe = unique(res$SYMBOL), signed = sv)
}
prep_mcf7 <- function(ko_a) {
    cts <- as.matrix(utils::read.delim(gzfile(file.path(ai, "data/GSE246363_counts.tsv.gz")),
                                       row.names = 1, check.names = FALSE))
    cols <- c(c("SAM24423296", "SAM24423297"), ko_a)
    cd <- data.frame(row.names = cols,
                     condition = factor(c(rep("ctrl", 2), rep("ko", 2)),
                                        levels = c("ctrl", "ko")))
    suppressMessages({
        dds <- DESeq2::DESeqDataSetFromMatrix(cts[, cols], cd, ~condition)
        dds <- dds[rowSums(DESeq2::counts(dds)) >= 10, ]
        dds <- DESeq2::DESeq(dds, quiet = TRUE)
        res <- as.data.frame(DESeq2::results(dds, contrast = c("condition", "ko", "ctrl")))
    })
    prep_de_obj(res)
}

cases <- list(
    list(id = "hypoxia", title = "缺氧 · Panc1", contrast = "hypoxia vs normoxia",
         truth = "EPAS1", truth_alias = "HIF2A", cell_line = "Panc1",
         dat = function() prep_table(file.path(ai, "data/hif_res.tsv"))),
    list(id = "airway", title = "气道平滑肌 · 地塞米松", contrast = "dexamethasone vs control",
         truth = "NR3C1", truth_alias = "GR", cell_line = "airway smooth muscle",
         dat = function() prep_table(file.path(ai, "data/airway_de_table.tsv"))),
    list(id = "mcf7_esr1", title = "MCF-7 · ESR1 敲除", contrast = "ESR1 KO vs control",
         truth = "ESR1", truth_alias = "ESR1", cell_line = "MCF-7",
         dat = function() prep_mcf7(c("SAM24423300", "SAM24423301"))),
    list(id = "mcf7_foxa1", title = "MCF-7 · FOXA1 敲除", contrast = "FOXA1 KO vs control",
         truth = "FOXA1", truth_alias = "FOXA1", cell_line = "MCF-7",
         dat = function() prep_mcf7(c("SAM24423302", "SAM24423303")))
)

out_cases <- list()
for (cs in cases) {
    message("== ", cs$id)
    dat <- cs$dat()
    de <- dat$de; universe <- dat$universe
    signed <- dat$signed
    ego <- suppressWarnings(enrichGO(de$gene, OrgDb = org.Hs.eg.db, keyType = "SYMBOL",
                                     ont = "BP", universe = universe,
                                     pvalueCutoff = 0.05, qvalueCutoff = 0.2,
                                     readable = FALSE))
    ego_red <- reduce_redundancy(ego, threshold = 0.5)
    progs_all <- claim_programs(ego_red, signed = signed)
    ## The diagram is drawn on the five most significant programs; the full
    ## program set is reported as a count so the reduced scope is explicit.
    progs <- utils::head(progs_all[order(progs_all$padj), , drop = FALSE], 5L)
    rownames(progs) <- NULL
    ## Claims are scoped to species only: the offline evidence (candidate-level
    ## GPSAdb labels, KnockTF sets) carries no cell-line identity, and claiming a
    ## cell line the evidence cannot match would make every claim "unknown system".
    ## The cell line stays a display attribute and the next test names it.
    q <- claim_question(id = cs$id, contrast = cs$contrast, species = "Homo sapiens",
                        aliases = c(HIF2A = "EPAS1", GR = "NR3C1"))
    g_act <- claim_generate_activity(progs, signed, net, top = 10L,
                                     max_claims = 5000L, de_genes = de$gene)
    ## collection generator restricted to the activity pool + truth (documented)
    interest <- unique(c(toupper(g_act$entity), toupper(cs$truth),
                         toupper(alias_of(cs$truth))))
    sets_sub <- tft_sets[toupper(tft_sets$entity) %in% interest, , drop = FALSE]
    g_col <- if (nrow(sets_sub)) {
        claim_generate_collection(progs, sets_sub, signed = signed, universe = universe,
                                  alpha = 0.05, min_size = 5L, de_genes = de$gene)
    } else NULL
    ## caller-supplied candidates: the old GPSAdb A-level labels for this case
    dd0 <- down[down$case == cs$id, , drop = FALSE]
    g_supplied <- if (nrow(dd0)) {
        do.call(rbind, lapply(seq_len(nrow(dd0)), function(i) data.frame(
            entity = dd0$candidate[i], program_id = progs$program_id,
            claim_type = "driver", polarity = "activates",
            entity_is_de = toupper(as.character(dd0$entity_is_de[i])) == "TRUE",
            provenance = "caller-supplied: old GPSAdb A label",
            stringsAsFactors = FALSE)))
    } else NULL
    ## necessity claims: "does perturbing R move program P" is asked as its own
    ## claim type, for the same entities the generators proposed.
    ent_src <- rbind(
        data.frame(entity = g_act$entity, program_id = g_act$program_id,
                   entity_is_de = g_act$entity_is_de, stringsAsFactors = FALSE),
        if (!is.null(g_supplied)) data.frame(entity = g_supplied$entity,
                                             program_id = g_supplied$program_id,
                                             entity_is_de = g_supplied$entity_is_de,
                                             stringsAsFactors = FALSE) else NULL)
    ent_src <- ent_src[!duplicated(ent_src[, c("entity", "program_id")]), , drop = FALSE]
    g_nec <- data.frame(entity = ent_src$entity, program_id = ent_src$program_id,
                        claim_type = "necessity", polarity = "activates",
                        entity_is_de = ent_src$entity_is_de,
                        provenance = "necessity claim for the proposed entity",
                        stringsAsFactors = FALSE)
    gens <- list(activity = g_act, necessity = g_nec)
    if (!is.null(g_col) && nrow(g_col)) gens$collection <- g_col
    if (!is.null(g_supplied)) gens$supplied <- g_supplied
    cand <- claim_candidates(gens, programs = progs, question = q, de_genes = de$gene)

    ## evidence 1: legacy-A necessity labels (frozen 43 fixture)
    ## Candidate-level legacy labels carry no program statistic, so each one is
    ## replicated per program with that provenance stated.  Replicating is the
    ## conservative reading: "perturbing R moves this DE list" is not a
    ## program-specific measurement.
    dd <- down[down$case == cs$id, , drop = FALSE]
    ev_legacy <- if (nrow(dd)) {
        do.call(rbind, lapply(seq_len(nrow(dd)), function(i) data.frame(
            entity = dd$candidate[i], program_id = progs$program_id,
            evidence_kind = "perturb_necessity", source = "GPSAdb (legacy A label)",
            dataset = paste0("43:", cs$id, ":", dd$candidate[i]),
            witness_id = paste0("gpsadb:", cs$id, ":", dd$candidate[i]),
            method = "knockdown", species = "Homo sapiens",
            effect = "activates", significant = TRUE, status = "computed",
            notes = "candidate-level legacy A label, replicated across programs",
            provenance = "43_propose_verify_summary.tsv",
            stringsAsFactors = FALSE)))
    } else NULL
    ## evidence 2: KnockTF targets of the truth TF, if the overlap is significant
    truth_set <- ktf_agg[[cs$truth]]
    ev_ktf <- NULL; ktf_info <- list(has_set = !is.null(truth_set), padj = NA_real_,
                                     K = NA_integer_, S = NA_integer_)
    if (!is.null(truth_set) && length(truth_set) >= 5L) {
        S <- length(intersect(truth_set, universe))
        K <- length(intersect(truth_set, de$gene))
        pv <- stats::phyper(K - 1, S, length(universe) - S, length(de$gene),
                            lower.tail = FALSE)
        ktf_info <- list(has_set = TRUE, padj = signif(pv, 3), K = K, S = S)
        if (pv <= 0.05) {
            ev_ktf <- data.frame(
                entity = cs$truth, program_id = progs$program_id,
                evidence_kind = "perturb_necessity", source = "KnockTF",
                dataset = paste0("knocktf:", cs$truth),
                witness_id = paste0("knocktf:", cs$truth),
                method = "knockdown", species = "Homo sapiens",
                effect = "activates", significant = TRUE, status = "computed",
                notes = paste0("KnockTF target set vs DE list, p=", signif(pv, 3),
                               ", replicated across programs"),
                provenance = "knocktf_drivers_profiles.tsv",
                stringsAsFactors = FALSE)
        }
    }
    ev <- do.call(rbind, Filter(Negate(is.null), list(ev_legacy, ev_ktf)))
    adj <- claim_adjudicate(cand, claim_evidence(ev), question = q, programs = progs,
                            min_witnesses = 2L)
    nt <- claim_next_tests(adj)

    st <- adj$states
    ## activity rank per entity (best program), for display only
    act_agg <- stats::aggregate(score ~ entity, data = g_act, FUN = max)
    act_agg$rank <- rank(-act_agg$score, ties.method = "first")
    act_rank <- stats::setNames(act_agg$rank, toupper(act_agg$entity))
    act_score <- stats::setNames(act_agg$score, toupper(act_agg$entity))
    ## per-regulator summary: keep activity top 6 + truth
    act_top <- utils::head(unique(g_act$entity), 6L)
    keep <- unique(c(act_top, cs$truth))
    regs <- lapply(keep, function(r) {
        rr <- st[toupper(st$entity) == toupper(r) & st$claim_type == "driver", ,
                 drop = FALSE]
        nr <- st[toupper(st$entity) == toupper(r) & st$claim_type == "necessity", ,
                 drop = FALSE]
        ar <- act_rank[toupper(r)]
        sc <- act_score[toupper(r)]
        n_sup <- if (nrow(nr)) sum(nr$state == "support") else 0L
        d_states <- if (nrow(rr)) unique(rr$state) else "no_claim"
        g <- if (nrow(rr)) rr$gaps[1] else NA_character_
        list(entity = r,
             is_truth = toupper(r) %in% toupper(c(cs$truth, alias_of(cs$truth))),
             activity_rank = if (length(ar) && !is.na(ar)) as.integer(ar) else NA_integer_,
             activity_score = if (length(sc) && !is.na(sc)) signif(as.numeric(sc), 3) else NA_real_,
             entity_is_de = if (nrow(rr)) isTRUE(rr$entity_is_de[1]) else NA,
             necessity_support_programs = n_sup,
             n_programs = nrow(nr),
             necessity_state = if (!nrow(nr)) "no_claim" else
                 if (n_sup == nrow(nr)) "support" else if (n_sup > 0) "partial" else nr$state[1],
             necessity_witnesses = if (nrow(nr)) max(nr$support_witnesses) else NA_integer_,
             driver_state = paste(d_states, collapse = "/"),
             gaps = g)
    })
    nt_truth <- nt[toupper(nt$entity) %in% toupper(c(cs$truth, alias_of(cs$truth))), ,
                   drop = FALSE]
    prog_top <- utils::head(progs[order(progs$padj), , drop = FALSE], 5L)

    out_cases[[cs$id]] <- list(
        id = cs$id, title = cs$title, contrast = cs$contrast,
        truth = cs$truth, truth_alias = cs$truth_alias, cell_line = cs$cell_line,
        n_de = nrow(de), n_up = sum(de$log2FoldChange > 0),
        n_down = sum(de$log2FoldChange < 0),
        n_programs = nrow(progs_all), n_programs_drawn = nrow(progs),
        n_candidates = nrow(cand),
        programs = lapply(seq_len(nrow(prog_top)), function(i) list(
            program_id = prog_top$program_id[i], term = prog_top$term[i],
            direction = prog_top$direction[i],
            n_members = prog_top$n_members[i], n_input = prog_top$n_input[i],
            support_fraction = round(prog_top$support_fraction[i], 3),
            padj = signif(prog_top$padj[i], 2))),
        regulators = regs,
        knocktf = ktf_info,
        adjudication = list(
            n_claims = nrow(st),
            states = as.list(table(st$state)),
            necessity_support = sum(st$state == "support" & st$claim_type == "necessity"),
            driver_support = sum(st$state == "support" & st$claim_type == "driver"),
            driver_undetermined = sum(st$state == "undetermined" & st$claim_type == "driver")),
        next_test = if (nrow(nt_truth)) list(
            entity = nt_truth$entity[1], priority = nt_truth$priority[1],
            test = nt_truth$test[1], intervention = nt_truth$intervention[1],
            readout = nt_truth$readout[1],
            expected_if_true = nt_truth$expected_if_true[1],
            expected_if_false = nt_truth$expected_if_false[1],
            rationale = nt_truth$rationale[1]) else NULL
    )
}

jsonlite::write_json(out_cases, out_path, auto_unbox = TRUE, pretty = TRUE,
                     digits = 6)
cat("wrote", out_path, "\n")
for (nm in names(out_cases)) {
    x <- out_cases[[nm]]
    cat(sprintf("%-12s DE=%-4d programs=%-3d candidates=%-4d necessity=%-3d driver_support=%d\n",
                nm, x$n_de, x$n_programs, x$n_candidates,
                x$adjudication$necessity_support, x$adjudication$driver_support))
}
