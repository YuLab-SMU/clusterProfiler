#!/usr/bin/env Rscript
## Exploratory benchmark: old mechanism chain vs claims-first implementation.
## Run from the package root:
##   R_LIBS_USER=~/Rlib Rscript dev_docs/mechanism-claims/benchmark-run.R
##
## This is an exploratory benchmark, NOT part of the frozen evaluation gates
## (dev_docs/mechanism-claims/evaluation-spec.md).  It answers:
##   A. ranking parity and speed: mechanism_discover() vs claim_score_activity()
##   B. downstream head-to-head: adjudicate() vs claim_adjudicate() per case
##   C. end-to-end pipeline cost/semantics on the four real datasets
## Results are written to dev_docs/mechanism-claims/benchmark-report.md (+ .tsv).

options(stringsAsFactors = FALSE)
root <- normalizePath(".")
suppressMessages({
    pkgload::load_all(root, quiet = TRUE, helpers = FALSE)
    library(org.Hs.eg.db)
})
options(clusterProfiler_cache_dir =
            file.path(root, "../biomedical-knowledge-mining-book/cache"))
set.seed(1)

docdir <- file.path(root, "dev_docs/mechanism-claims")
out_md <- file.path(docdir, "benchmark-report.md")
out_tsv <- file.path(docdir, "benchmark-results.tsv")
ai <- file.path(root, "../adjudicate-interpret")
audit <- file.path(ai, "results/audit-benchmark-4215/inputs")

tget <- function(tab, key) if (key %in% names(tab)) as.integer(tab[[key]]) else 0L

## Takes a zero-argument function, not an expression: a promise is evaluated
## once, so passing an expression would time only the first of `times` runs.
timer <- function(fn, times = 1L) {
    best <- Inf
    val <- NULL
    for (i in seq_len(times)) {
        t0 <- proc.time()[["elapsed"]]
        val <- fn()
        el <- proc.time()[["elapsed"]] - t0
        best <- min(best, el)
    }
    list(value = val, seconds = best)
}

lines_md <- c("# 机制解读 benchmark（旧实现 vs claims-first）",
              "",
              paste0("运行时间：", format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")),
              paste0("环境：", R.version.string, "；clusterProfiler ", as.character(packageVersion("clusterProfiler"))),
              "",
              "> 探索性 benchmark，不属于冻结评价门槛（见 evaluation-spec.md）。不改变任何合并结论。",
              "")

res_rows <- list()
add_row <- function(section, metric, old = NA, new = NA, unit = "", note = "") {
    res_rows[[length(res_rows) + 1L]] <<- data.frame(
        section = section, metric = metric, old = old, new = new, unit = unit,
        note = note, stringsAsFactors = FALSE)
}

## ===========================================================================
## A. Ranking parity and speed on the frozen 17-profile corpus
## ===========================================================================
profiles <- readRDS(file.path(audit, "profiles.rds"))
meta <- utils::read.delim(file.path(audit, "metadata.tsv"), check.names = FALSE)
net <- utils::read.delim(file.path(audit, "collectri_net.tsv"), check.names = FALSE)
n_top <- length(unique(net$source))

rank_old <- list(); rank_new <- list()
t_old <- numeric(length(profiles)); t_new <- numeric(length(profiles))
for (i in seq_along(profiles)) {
    z <- profiles[[i]]
    a <- timer(function() mechanism_discover(z$signed, net, top = n_top,
                                            min_targets = 5L, rank_by = "score",
                                            keep_self_targets = FALSE), times = 3L)
    b <- timer(function() claim_score_activity(z$signed, net, top = n_top,
                                              min_targets = 5L, rank_by = "score",
                                              keep_self_targets = FALSE), times = 3L)
    rank_old[[i]] <- a$value; rank_new[[i]] <- b$value
    t_old[i] <- a$seconds; t_new[i] <- b$seconds
}

score_compare <- do.call(rbind, lapply(seq_along(profiles), function(i) {
    o <- rank_old[[i]]; n <- rank_new[[i]]
    m <- merge(data.frame(entity = o$source, old = o$score, old_r = o$r),
               data.frame(entity = n$entity, new = n$score, new_r = n$r),
               by = "entity")
    data.frame(profile = profiles[[i]]$label, n_common = nrow(m),
               max_abs_diff = max(abs(m$old - m$new), na.rm = TRUE),
               rank_identical = identical(o$source, n$entity),
               stringsAsFactors = FALSE)
}))
hit <- function(rs, mode, k) {
    ok <- vapply(seq_along(profiles), function(i) {
        lab <- meta$expected_label[i]
        ent <- if (mode == "old") rank_old[[i]]$source else rank_new[[i]]$entity
        pos <- match(toupper(lab), toupper(ent))
        !is.na(pos) && pos <= k
    }, logical(1))
    sum(ok)
}
pool <- function(mode) {
    sum(vapply(seq_along(profiles), function(i) {
        lab <- meta$expected_label[i]
        ent <- if (mode == "old") rank_old[[i]]$source else rank_new[[i]]$entity
        any(toupper(ent) == toupper(lab))
    }, logical(1)))
}
k_old <- c(hit1 = hit(rank_old, "old", 1L), hit5 = hit(rank_old, "old", 5L),
           hit10 = hit(rank_old, "old", 10L), pool = pool("old"))
k_new <- c(hit1 = hit(rank_new, "new", 1L), hit5 = hit(rank_new, "new", 5L),
           hit10 = hit(rank_new, "new", 10L), pool = pool("new"))

for (m in names(k_old)) add_row("A_ranking", m, k_old[[m]], k_new[[m]], "profiles")
add_row("A_ranking", "score_max_abs_diff", NA,
        max(score_compare$max_abs_diff), "", "old vs new score, per profile max")
add_row("A_ranking", "rank_identical_profiles", NA,
        sum(score_compare$rank_identical), "/17", "identical ordering")
add_row("A_ranking", "seconds_total", sum(t_old), sum(t_new), "s",
        "3-run best per profile, summed")
add_row("A_ranking", "seconds_median", stats::median(t_old), stats::median(t_new),
        "s", "per profile")

lines_md <- c(lines_md, "## A. 候选召回与速度（17-profile 冻结语料）", "",
    "| 指标 | 旧 `mechanism_discover()` | 新 `claim_score_activity()` |",
    "|---|---|---|",
    paste0("| hit@1 / hit@5 / hit@10 | ", k_old[["hit1"]], " / ", k_old[["hit5"]],
           " / ", k_old[["hit10"]], " | ", k_new[["hit1"]], " / ", k_new[["hit5"]],
           " / ", k_new[["hit10"]], " |"),
    paste0("| 可评分池含 expected_label | ", k_old[["pool"]], "/17 | ",
           k_new[["pool"]], "/17 |"),
    paste0("| 总分最大绝对差（逐 profile） | - | ",
           signif(max(score_compare$max_abs_diff), 4), " |"),
    paste0("| 排序逐位相同 | - | ", sum(score_compare$rank_identical), "/17 |"),
    paste0("| 耗时（17 profile 合计，3 次取最快） | ",
           signif(sum(t_old), 4), " s | ", signif(sum(t_new), 4), " s |"),
    "")

## ===========================================================================
## B. Downstream head-to-head per case (old adjudicate vs new claim_adjudicate)
## ===========================================================================
down <- utils::read.delim(file.path(docdir, "fixtures/downstream-cases.tsv"),
                          check.names = FALSE)
is_de <- toupper(as.character(down$entity_is_de)) == "TRUE"
old_bundle <- function(d) {
    r <- data.frame(regulator = d$candidate, source = "perturbagen",
                    term = paste0("legacy-A:", d$case, ":", d$candidate),
                    named = TRUE, level = "A", padj_within_source = 1e-6,
                    setSize = 8L, Count = 5L, family = FALSE,
                    evidence_kind = "measured", direction = "up", method = "legacy-A",
                    stringsAsFactors = FALSE)
    structure(list(regulators = r,
                   diagnostics = list(counts = data.frame(
                       source = character(0), coverage_tested = numeric(0),
                       coverage_floor = numeric(0), status = character(0))),
                   input = list(design = list(), species = "Homo sapiens"),
                   provenance = list()), class = c("evidenceBundle", "list"))
}
b_rows <- list()
for (cs in unique(down$case)) {
    d <- down[down$case == cs, , drop = FALSE]
    a <- timer(function() adjudicate(old_bundle(d)), times = 3L)
    ev <- data.frame(entity = d$candidate, program_id = cs,
                     evidence_kind = "perturb_necessity", source = "legacy-A",
                     dataset = paste0("legacy-A:", cs, ":", d$candidate),
                     witness_id = paste0("legacy-A:", cs, ":", d$candidate),
                     witness_derived = FALSE, method = "legacy-A",
                     species = "Homo sapiens", effect = "activates",
                     significant = TRUE, status = "computed",
                     stringsAsFactors = FALSE)
    cl <- do.call(rbind, lapply(seq_len(nrow(d)), function(i) {
        data.frame(claim_id = paste("downstream", cs, c("necessity", "driver"),
                                    d$candidate[i], sep = ":"),
                   claim_type = c("necessity", "driver"),
                   entity = d$candidate[i], program_id = cs,
                   polarity = "activates", species = "Homo sapiens",
                   cell_line = NA_character_, tissue = NA_character_,
                   condition = NA_character_,
                   entity_is_de = is_de[down$case == cs][i],
                   stringsAsFactors = FALSE)
    }))
    b <- timer(function() claim_adjudicate(cl, ev, min_witnesses = 2L), times = 3L)
    old_v <- table(a$value$verdicts$verdict)
    new_s <- table(b$value$states$state)
    b_rows[[cs]] <- data.frame(
        case = cs, n = nrow(d),
        old_supported = tget(old_v, "supported"),
        old_single = tget(old_v, "single_source"),
        old_absent = tget(old_v, "absent"),
        new_necessity_support = sum(b$value$states$state[b$value$states$claim_type == "necessity"] == "support"),
        new_driver_support = sum(b$value$states$state[b$value$states$claim_type == "driver"] == "support"),
        new_driver_undetermined = sum(b$value$states$state[b$value$states$claim_type == "driver"] == "undetermined"),
        old_seconds = a$seconds, new_seconds = b$seconds,
        stringsAsFactors = FALSE)
}
b_df <- do.call(rbind, b_rows)
for (i in seq_len(nrow(b_df))) {
    add_row("B_downstream", paste0(b_df$case[i], ":old_supported"),
            b_df$old_supported[i], b_df$new_driver_support[i], "candidates",
            "old 'supported' vs new driver support")
    add_row("B_downstream", paste0(b_df$case[i], ":new_necessity_support"),
            NA, b_df$new_necessity_support[i], "candidates", "")
}
add_row("B_downstream", "seconds_total", sum(b_df$old_seconds),
        sum(b_df$new_seconds), "s", "")

lines_md <- c(lines_md, "## B. 下游案例 head-to-head（按 case 分别运行）", "",
    paste0("注意：旧链的 A 级 corroboration 发生在 `evidence_perturbation()` 内部，",
           "而不是 `adjudicate()` 的 verdict；把同一批候选喂给旧 `adjudicate()` 只得到一个 source，",
           "因此旧 verdict 是 `single_source`（supported=0）。这正说明下游误归属在**表征层**",
           "（候选级 A 标签被当成核验通过），不在 adjudicate 的裁决规则里。"), "",
    "| case | 候选 | 旧 supported | 旧 single_source | 新 necessity support | 新 driver support | 新 driver undetermined |",
    "|---|---|---|---|---|---|---|",
    vapply(seq_len(nrow(b_df)), function(i) paste0(
        "| ", b_df$case[i], " | ", b_df$n[i], " | ", b_df$old_supported[i], " | ",
        b_df$old_single[i], " | ", b_df$new_necessity_support[i], " | ",
        b_df$new_driver_support[i], " | ", b_df$new_driver_undetermined[i], " |"), ""),
    "")

## ===========================================================================
## C. End-to-end pipeline on the four real datasets
## ===========================================================================
prep_symbols <- function(res, gene_col, lfc_col, padj_col) {
    e2s <- suppressMessages(clusterProfiler::bitr(res[[gene_col]], "ENSEMBL", "SYMBOL",
                                                  org.Hs.eg.db, drop = TRUE))
    res <- merge(res, e2s[!duplicated(e2s$SYMBOL), ], by.x = gene_col, by.y = "ENSEMBL")
    sig <- res[!is.na(res[[padj_col]]) & res[[padj_col]] < 0.05 &
                   abs(res[[lfc_col]]) >= 1, ]
    de <- data.frame(gene = sig$SYMBOL, log2FoldChange = sig[[lfc_col]],
                     padj = sig[[padj_col]])
    de <- de[!duplicated(de$gene), ]
    list(de = de, universe = unique(res$SYMBOL))
}
prep_hypoxia <- function() {
    prep_symbols(utils::read.delim(file.path(ai, "data/hif_res.tsv")),
                 "gene_id", "log2FoldChange", "padj")
}
prep_airway <- function() {
    prep_symbols(utils::read.delim(file.path(ai, "data/airway_de_table.tsv")),
                 "gene_id", "log2FoldChange", "padj")
}
prep_mcf7 <- function(ko_a) {
    cts <- as.matrix(read.delim(gzfile(file.path(ai, "data/GSE246363_counts.tsv.gz")),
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
    res$gene_id <- rownames(res); res <- res[!is.na(res$padj), ]
    prep_symbols(res, "gene_id", "log2FoldChange", "padj")
}

tft <- suppressMessages(mechanism_sets("tf"))
tft_reg <- stats::setNames(vapply(tft@gsid2name$gsid, function(g) {
    r <- clusterProfiler:::mechanism_regulator(g)
    if (!length(r) || all(is.na(r))) NA_character_ else as.character(r[[1]])
}, character(1)), tft@gsid2name$gsid)
tft_sets <- data.frame(
    entity = unname(tft_reg[tft@gsid2gene$gsid]),
    gene = tft@gsid2gene$gene,
    stringsAsFactors = FALSE)
tft_sets <- tft_sets[!is.na(tft_sets$entity) & nzchar(tft_sets$entity) &
                         !is.na(tft_sets$gene), , drop = FALSE]
tft_sets <- tft_sets[!duplicated(tft_sets[, c("entity", "gene")]), , drop = FALSE]

cases <- list(
    list(label = "hypoxia", prep = prep_hypoxia, truth = "EPAS1",
         context = "Panc1 hypoxia vs normoxia", system = list(cell_line = "Panc1")),
    list(label = "airway", prep = prep_airway, truth = "NR3C1",
         context = "airway smooth muscle + dexamethasone", system = list(cell_line = "airway smooth muscle")),
    list(label = "mcf7_esr1", prep = function() prep_mcf7(c("SAM24423300", "SAM24423301")),
         truth = "ESR1", context = "MCF-7 ESR1 knockout", system = list(cell_line = "MCF-7")),
    list(label = "mcf7_foxa1", prep = function() prep_mcf7(c("SAM24423302", "SAM24423303")),
         truth = "FOXA1", context = "MCF-7 FOXA1 knockout", system = list(cell_line = "MCF-7"))
)

c_rows <- list()
for (cs in cases) {
    dat <- cs$prep()
    de <- dat$de; universe <- dat$universe
    signed <- stats::setNames(de$log2FoldChange, de$gene)
    t1 <- proc.time()[["elapsed"]]
    ego <- suppressWarnings(enrichGO(de$gene, OrgDb = org.Hs.eg.db, keyType = "SYMBOL",
                                     ont = "BP", universe = universe,
                                     pvalueCutoff = 0.05, qvalueCutoff = 0.2,
                                     readable = FALSE))
    ego_red <- reduce_redundancy(ego, threshold = 0.5)
    progs <- claim_programs(ego_red, signed = signed)
    qobj <- claim_question(id = cs$label, contrast = cs$context,
                           species = "Homo sapiens",
                           cell_line = cs$system$cell_line %||% NA_character_)
    t2 <- proc.time()[["elapsed"]]
    g_act <- claim_generate_activity(progs, signed, net, top = 10L,
                                     max_claims = 5000L, de_genes = de$gene)
    t3 <- proc.time()[["elapsed"]]
    g_col <- claim_generate_collection(progs, tft_sets, signed = signed,
                                       universe = universe, alpha = 0.05,
                                       min_size = 5L, de_genes = de$gene)
    t4 <- proc.time()[["elapsed"]]
    cand <- claim_candidates(list(activity = g_act, collection = g_col),
                             programs = progs, question = qobj, de_genes = de$gene)
    t5 <- proc.time()[["elapsed"]]
    ## regime 1: no measurement evidence at all
    adj_none <- claim_adjudicate(cand, claim_evidence(NULL), question = qobj,
                                 programs = progs)
    ## regime 2: legacy-A-like necessity evidence for the top activity candidates
    top_ent <- unique(g_act$entity)[seq_len(min(20L, length(unique(g_act$entity))))]
    ev_legacy <- data.frame(
        entity = rep(top_ent, each = 1),
        program_id = progs$program_id[1],
        evidence_kind = "perturb_necessity", source = "legacy-A",
        dataset = paste0("legacy-A:", cs$label, ":", top_ent),
        witness_id = paste0("legacy-A:", cs$label, ":", top_ent),
        witness_derived = FALSE, method = "legacy-A",
        species = "Homo sapiens", cell_line = cs$system$cell_line %||% NA_character_,
        effect = "activates", significant = TRUE, status = "computed",
        stringsAsFactors = FALSE)
    adj_leg <- claim_adjudicate(cand, claim_evidence(ev_legacy), question = qobj,
                                programs = progs)
    t6 <- proc.time()[["elapsed"]]
    st1 <- table(adj_none$states$state)
    st2 <- table(adj_leg$states$state)
    truth_rows <- adj_leg$states[toupper(adj_leg$states$entity) == cs$truth, , drop = FALSE]
    c_rows[[cs$label]] <- data.frame(
        dataset = cs$label, n_DE = nrow(de), n_programs = nrow(progs),
        n_activity = nrow(g_act), n_collection = nrow(g_col),
        n_candidates = nrow(cand),
        cand_de_fraction = round(mean(toupper(cand$entity) %in% toupper(de$gene)), 3),
        state_none_undetermined = tget(st1, "undetermined"),
        state_none_noncomputable = tget(st1, "noncomputable"),
        state_none_support = tget(st1, "support"),
        state_legacy_support = tget(st2, "support"),
        state_legacy_undetermined = tget(st2, "undetermined"),
        truth_in_candidates = nrow(truth_rows) > 0,
        truth_driver_state = if (nrow(truth_rows) && any(truth_rows$claim_type == "driver")) paste(unique(truth_rows$state[truth_rows$claim_type == "driver"]), collapse = ",") else NA_character_,
        enrich_seconds = round(t2 - t1, 2), activity_seconds = round(t3 - t2, 2),
        collection_seconds = round(t4 - t3, 2), candidates_seconds = round(t5 - t4, 2),
        adjudicate_seconds = round(t6 - t5, 2),
        stringsAsFactors = FALSE)
}
c_df <- do.call(rbind, c_rows)
saveRDS(c_df, file.path(docdir, "benchmark-e2e.rds"))
for (i in seq_len(nrow(c_df))) {
    add_row("C_end_to_end", paste0(c_df$dataset[i], ":candidates"),
            NA, c_df$n_candidates[i], "claims", "")
    add_row("C_end_to_end", paste0(c_df$dataset[i], ":e2e_seconds"),
            NA, round(c_df$enrich_seconds[i] + c_df$activity_seconds[i] +
                          c_df$collection_seconds[i] + c_df$candidates_seconds[i] +
                          c_df$adjudicate_seconds[i], 2), "s", "")
}

lines_md <- c(lines_md, "## C. 端到端（4 个真实数据集，离线）", "",
    "| 数据集 | DE | 程序 | 活性候选 | 集合候选 | 合并候选 | 候选里 DE 占比 | 无证据 support | legacy-A support | 真值在候选 | 真值 driver 状态 | 端到端耗时 (s) |",
    "|---|---|---|---|---|---|---|---|---|---|---|---|",
    vapply(seq_len(nrow(c_df)), function(i) paste0(
        "| ", c_df$dataset[i], " | ", c_df$n_DE[i], " | ", c_df$n_programs[i], " | ",
        c_df$n_activity[i], " | ", c_df$n_collection[i], " | ", c_df$n_candidates[i], " | ",
        c_df$cand_de_fraction[i], " | ", c_df$state_none_support[i], " | ",
        c_df$state_legacy_support[i], " | ", c_df$truth_in_candidates[i], " | ",
        c_df$truth_driver_state[i], " | ",
        round(c_df$enrich_seconds[i] + c_df$activity_seconds[i] +
                  c_df$collection_seconds[i] + c_df$candidates_seconds[i] +
                  c_df$adjudicate_seconds[i], 2), " |"), ""),
    "注：legacy-A 是候选级合成证据（本地离线，无 GPSAdb 原始统计）；无证据 regime 下 support 应为 0。",
    "")

## ===========================================================================
## Write outputs
## ===========================================================================
res_df <- do.call(rbind, res_rows)
utils::write.table(res_df, out_tsv, sep = "\t", row.names = FALSE, quote = FALSE,
                   na = "NA")
writeLines(lines_md, out_md, useBytes = TRUE)
cat("wrote", out_md, "and", out_tsv, "\n")
print(res_df[res_df$section == "A_ranking", ], row.names = FALSE)
print(b_df, row.names = FALSE)
print(c_df[, c("dataset", "n_DE", "n_programs", "n_activity", "n_collection",
               "n_candidates", "cand_de_fraction", "state_none_support",
               "state_legacy_support", "truth_in_candidates", "truth_driver_state")],
      row.names = FALSE)
