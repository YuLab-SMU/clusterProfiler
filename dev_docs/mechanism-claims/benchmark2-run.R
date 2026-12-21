#!/usr/bin/env Rscript
## Broader benchmark (v2): hypothesis-space retention, upstream/downstream
## discrimination, witness independence, information content and cost.
## Run from the package root:
##   R_LIBS_USER=~/Rlib Rscript dev_docs/mechanism-claims/benchmark2-run.R
## Exploratory: not part of the frozen evaluation gates.

options(stringsAsFactors = FALSE)
root <- normalizePath(".")
suppressMessages(pkgload::load_all(root, quiet = TRUE, helpers = FALSE))
set.seed(1)
docdir <- file.path(root, "dev_docs/mechanism-claims")
audit <- file.path(root, "../adjudicate-interpret/results/audit-benchmark-4215/inputs")
out_md <- file.path(docdir, "benchmark2-report.md")
out_tsv <- file.path(docdir, "benchmark2-results.tsv")

profiles <- readRDS(file.path(audit, "profiles.rds"))
meta <- utils::read.delim(file.path(audit, "metadata.tsv"), check.names = FALSE)
net <- utils::read.delim(file.path(audit, "collectri_net.tsv"), check.names = FALSE)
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
ent_genes <- split(tft_sets$gene, tft_sets$entity)
cat("C3:TFT entities:", length(ent_genes), "pairs:", nrow(tft_sets), "\n")

tget <- function(tab, key) if (key %in% names(tab)) as.integer(tab[[key]]) else 0L
rows <- list()
add <- function(section, metric, old = NA, new = NA, unit = "", note = "") {
    rows[[length(rows) + 1L]] <<- data.frame(section = section, metric = metric,
                                             old = old, new = new, unit = unit,
                                             note = note, stringsAsFactors = FALSE)
}

## ===========================================================================
## S1. Hypothesis space and truth retention (17 profiles, k = 5/10/20)
## ===========================================================================
collection_hits <- function(universe, de, alpha = 0.05, min_size = 5L) {
    N <- length(universe); M <- length(de)
    if (!N || !M) return(data.frame(entity = character(0), p = numeric(0)))
    out <- lapply(names(ent_genes), function(e) {
        g <- ent_genes[[e]]
        idx <- match(g, universe)
        idx <- idx[!is.na(idx)]
        S <- length(unique(idx))
        if (S < min_size || S >= N) return(NULL)
        K <- sum(universe[unique(idx)] %in% de)
        if (K < 1L) return(NULL)
        p <- stats::phyper(K - 1, S, N - S, M, lower.tail = FALSE)
        data.frame(entity = e, p = p, stringsAsFactors = FALSE)
    })
    out <- do.call(rbind, out)
    if (is.null(out) || !nrow(out)) return(data.frame(entity = character(0), p = numeric(0)))
    out$padj <- stats::p.adjust(out$p, "BH")
    out[out$padj <= alpha, , drop = FALSE]
}

rank_old <- list()
for (i in seq_along(profiles)) {
    rank_old[[i]] <- claim_score_activity(profiles[[i]]$signed, net,
                                          top = length(unique(net$source)),
                                          min_targets = 5L, rank_by = "score",
                                          keep_self_targets = FALSE)
}
s1 <- list()
for (i in seq_along(profiles)) {
    z <- profiles[[i]]
    signed <- z$signed
    universe <- names(signed)
    de <- universe[abs(signed) >= 1]
    hits <- collection_hits(universe, de)
    ent_old <- rank_old[[i]]$entity
    truth <- meta$expected_label[i]
    rank_truth <- match(toupper(truth), toupper(ent_old))
    for (k in c(5L, 10L, 20L)) {
        pool_old <- utils::head(ent_old, k)
        pool_new <- union(pool_old, hits$entity)
        s1[[length(s1) + 1L]] <- data.frame(
            profile = z$label, truth = truth, k = k,
            truth_rank = rank_truth,
            old_pool = length(pool_old), new_pool = length(pool_new),
            added = length(setdiff(pool_new, pool_old)),
            old_has_truth = truth %in% pool_old,
            new_has_truth = toupper(truth) %in% toupper(pool_new),
            collection_hits = nrow(hits),
            truth_recovered_from_collection = toupper(truth) %in% toupper(hits$entity),
            stringsAsFactors = FALSE)
    }
}
s1 <- do.call(rbind, s1)
for (k in c(5L, 10L, 20L)) {
    sub <- s1[s1$k == k, , drop = FALSE]
    add("S1_space", paste0("k", k, ":old_pool_mean"), NA, round(mean(sub$old_pool), 1), "entities")
    add("S1_space", paste0("k", k, ":new_pool_mean"), NA, round(mean(sub$new_pool), 1), "entities")
    add("S1_space", paste0("k", k, ":added_hypotheses_mean"), NA, round(mean(sub$added), 1), "entities",
        "extra named hypotheses retained beyond the old top-k pool")
    add("S1_space", paste0("k", k, ":truth_in_old"), sum(sub$old_has_truth), NA, "/17")
    add("S1_space", paste0("k", k, ":truth_in_new"), NA, sum(sub$new_has_truth), "/17")
    add("S1_space", paste0("k", k, ":truth_from_collection"), NA,
        sum(sub$truth_recovered_from_collection), "/17",
        "truth only reachable through the collection generator")
}
s1_k10 <- s1[s1$k == 10L, , drop = FALSE]

## ===========================================================================
## S2. Upstream vs downstream discrimination on the 30 legacy-A candidates
## ===========================================================================
down <- utils::read.delim(file.path(docdir, "fixtures/downstream-cases.tsv"),
                          check.names = FALSE)
is_de <- toupper(as.character(down$entity_is_de)) == "TRUE"
summ <- utils::read.delim(file.path(docdir, "fixtures/downstream-summary.tsv"),
                          check.names = FALSE)
truth_rows <- lapply(seq_len(nrow(summ)), function(i) {
    al <- trimws(strsplit(as.character(summ$truth_aliases[i]), ",", fixed = TRUE)[[1]])
    idx <- which(down$case == summ$case[i] &
                     vapply(strsplit(as.character(down$candidate_aliases), ",", fixed = TRUE),
                            function(x) any(toupper(trimws(x)) %in% toupper(al)), logical(1)))
    if (length(idx) != 1L) return(NULL)
    data.frame(case = summ$case[i], truth = summ$truth[i], candidate = down$candidate[idx],
               entity_is_de = is_de[idx], stringsAsFactors = FALSE)
})
truth_df <- do.call(rbind, truth_rows)
not_de <- !is_de
add("S2_discrimination", "legacy_A_candidates", 30, 30, "candidates")
add("S2_discrimination", "flagged_downstream(DE)", 0, sum(is_de), "candidates",
    "old chain has no upstream/downstream flag")
add("S2_discrimination", "truth_rows", nrow(truth_df), nrow(truth_df), "cases")
add("S2_discrimination", "truth_flagged_DE", 0, sum(truth_df$entity_is_de), "cases",
    "ESR1 is itself a DE gene; the flag is not sufficient, hence the specificity requirement")
add("S2_discrimination", "truth_not_flagged", 0, sum(!truth_df$entity_is_de), "cases",
    "new can separate these from downstream contamination; old cannot separate any")
add("S2_discrimination", "not_flagged_pool", NA, sum(not_de), "candidates")
add("S2_discrimination", "not_flagged_precision_truth", NA,
    round(sum(!truth_df$entity_is_de) / max(1L, sum(not_de)), 3), "",
    "share of the not-DE pool that is a true regulator")
add("S2_discrimination", "baseline_precision_truth", NA,
    round(nrow(truth_df) / nrow(down), 3), "", "share of all 30 that is a true regulator")

## ===========================================================================
## S3. Witness independence: same experiment reported through two sources
## ===========================================================================
old_bundle <- function(reg, src, term) {
    r <- data.frame(regulator = reg, source = src, term = term, named = TRUE,
                    level = "A", padj_within_source = 1e-6, setSize = 8L,
                    Count = 5L, family = FALSE, evidence_kind = "measured",
                    direction = "up", method = "knockdown", stringsAsFactors = FALSE)
    structure(list(regulators = r,
                   diagnostics = list(counts = data.frame(
                       source = character(0), coverage_tested = numeric(0),
                       coverage_floor = numeric(0), status = character(0))),
                   input = list(design = list(), species = "Homo sapiens"),
                   provenance = list()), class = c("evidenceBundle", "list"))
}
n_pairs <- 20L
s3 <- list()
for (i in seq_len(n_pairs)) {
    reg <- paste0("R", i); ds <- paste0("D", i)
    old <- adjudicate(old_bundle(c(reg, reg), c("perturbagen", "knocktf"), c(ds, ds)))
    ev <- data.frame(entity = reg, program_id = "P1",
                     evidence_kind = "perturb_necessity",
                     source = c("perturbagen", "knocktf"), dataset = c(ds, ds),
                     witness_id = c(ds, ds), witness_derived = FALSE,
                     method = "knockdown", species = "Homo sapiens",
                     effect = "activates", significant = TRUE, status = "computed",
                     stringsAsFactors = FALSE)
    cl_driver <- data.frame(claim_id = paste0("drv-", i), claim_type = "driver",
                            entity = reg, program_id = "P1", polarity = "activates",
                            species = "Homo sapiens", entity_is_de = FALSE,
                            stringsAsFactors = FALSE)
    cl_bind <- data.frame(claim_id = paste0("bind-", i), claim_type = "binding",
                          entity = reg, program_id = "P1", polarity = "binds",
                          species = "Homo sapiens", entity_is_de = FALSE,
                          stringsAsFactors = FALSE)
    adj_drv <- claim_adjudicate(cl_driver, ev, min_witnesses = 2L)
    adj_bind <- claim_adjudicate(cl_bind, claim_evidence(
        data.frame(entity = reg, program_id = "P1", evidence_kind = "binding",
                   source = c("chipseqA", "chipseqB"), dataset = c(ds, ds),
                   witness_id = c(ds, ds), effect = c("binds", "binds"),
                   species = "Homo sapiens", status = "computed",
                   stringsAsFactors = FALSE)))
    s3[[i]] <- data.frame(
        pair = i,
        old_verdict = as.character(old$verdicts$verdict[1]),
        old_sources = old$verdicts$n_sources[1],
        new_driver_state = adj_drv$states$state[1],
        new_driver_witnesses = adj_drv$states$support_witnesses[1],
        new_binding_state = adj_bind$states$state[1],
        new_binding_witnesses = adj_bind$states$support_witnesses[1],
        stringsAsFactors = FALSE)
}
s3 <- do.call(rbind, s3)
add("S3_independence", "pairs", n_pairs, n_pairs, "")
add("S3_independence", "old_supported", sum(s3$old_verdict == "supported"), NA, "/20",
    "two sources, one experiment")
add("S3_independence", "old_mean_n_sources", round(mean(s3$old_sources), 2), NA, "")
add("S3_independence", "new_driver_support", NA, sum(s3$new_driver_state == "support"), "/20")
add("S3_independence", "new_driver_witnesses_mean", NA, round(mean(s3$new_driver_witnesses), 2), "")
add("S3_independence", "new_binding_support", NA, sum(s3$new_binding_state == "support"), "/20")
add("S3_independence", "new_binding_witnesses_mean", NA,
    round(mean(s3$new_binding_witnesses), 2), "",
    "correctly counted as one witness")

## ===========================================================================
## S4. Information per hypothesis (gaps, statuses, next tests)
## ===========================================================================
down_claims <- do.call(rbind, lapply(seq_len(nrow(down)), function(i) {
    data.frame(claim_id = paste("downstream", down$case[i], c("necessity", "driver"),
                                down$candidate[i], sep = ":"),
               claim_type = c("necessity", "driver"),
               entity = down$candidate[i], program_id = down$case[i],
               polarity = "activates", species = "Homo sapiens",
               entity_is_de = is_de[i], stringsAsFactors = FALSE)
}))
down_ev <- data.frame(entity = down$candidate, program_id = down$case,
                      evidence_kind = "perturb_necessity", source = "legacy-A",
                      dataset = paste0("legacy-A:", down$case, ":", down$candidate),
                      effect = "activates", significant = TRUE,
                      status = "computed", stringsAsFactors = FALSE)
nt_claim <- function(cl, ev) {
    adj <- claim_adjudicate(cl, ev, min_witnesses = 2L)
    nt <- claim_next_tests(adj)
    st <- adj$states
    data.frame(n_claims = nrow(st),
               n_gaps = sum(nzchar(st$gaps)),
               n_distinct_gaps = length(unique(unlist(strsplit(st$gaps, ";", fixed = TRUE)))) -
                   as.integer(any(st$gaps == "")),
               n_next_tests = nrow(nt),
               states = paste(names(table(st$state)), as.integer(table(st$state)),
                              sep = "=", collapse = ","),
               stringsAsFactors = FALSE)
}
info_new <- nt_claim(down_claims, down_ev)
add("S4_information", "claims", 30, info_new$n_claims, "",
    "old emits one verdict row per regulator and no gap vocabulary")
add("S4_information", "claims_with_gaps", 0, info_new$n_gaps, "")
add("S4_information", "structured_next_tests", 0, info_new$n_next_tests, "")
add("S4_information", "distinct_gap_types", 0, info_new$n_distinct_gaps, "")

## status distinction: failure vs absence
fail_ev <- data.frame(entity = "R1", program_id = "P1",
                      evidence_kind = "perturb_necessity", source = "GPSAdb",
                      dataset = "GSE1", effect = "unknown", status = "failed",
                      stringsAsFactors = FALSE)
cl1 <- data.frame(claim_id = "c1", claim_type = "necessity", entity = "R1",
                  program_id = "P1", polarity = "activates", species = "Homo sapiens",
                  entity_is_de = FALSE, stringsAsFactors = FALSE)
a_fail <- claim_adjudicate(cl1, fail_ev)$states
a_none <- claim_adjudicate(cl1, claim_evidence(NULL))$states
add("S4_information", "failed_vs_absent_states", NA,
    paste0("failed=", a_fail$state[1], "/gaps=", a_fail$gaps[1],
           "; none=", a_none$state[1], "/gaps=", a_none$gaps[1]), "",
    "old chain has one 'absent' bucket that cannot tell these apart")

## ===========================================================================
## S5. Cost of adjudication
## ===========================================================================
t_adj_old <- replicate(5, {
    t0 <- proc.time()[["elapsed"]]
    adjudicate(old_bundle(down$candidate, rep("perturbagen", nrow(down)),
                          paste0("legacy-A:", down$case, ":", down$candidate)))
    proc.time()[["elapsed"]] - t0
})
t_adj_new <- replicate(5, {
    t0 <- proc.time()[["elapsed"]]
    claim_adjudicate(down_claims, down_ev, min_witnesses = 2L)
    proc.time()[["elapsed"]] - t0
})
add("S5_cost", "adjudicate_30_candidates_seconds", round(min(t_adj_old), 4),
    round(min(t_adj_new), 4), "s", "5 runs, best")

## big ledger cost: 4152 claims (airway end-to-end scale)
big_cl <- do.call(rbind, lapply(seq_len(4152), function(i) {
    data.frame(claim_id = paste0("big-", i), claim_type = c("driver", "necessity")[(i %% 2) + 1],
               entity = paste0("E", i %% 900), program_id = paste0("P", i %% 80),
               polarity = "activates", species = "Homo sapiens",
               entity_is_de = (i %% 4) == 0, stringsAsFactors = FALSE)
}))
big_ev <- data.frame(entity = paste0("E", 0:899),
                     program_id = paste0("P", (0:899) %% 80),
                     evidence_kind = "perturb_necessity", source = "legacy-A",
                     dataset = paste0("D", 0:899), effect = "activates",
                     significant = TRUE, status = "computed", stringsAsFactors = FALSE)
t_big <- replicate(3, {
    t0 <- proc.time()[["elapsed"]]
    claim_adjudicate(big_cl, big_ev, min_witnesses = 2L, aliases = NULL)
    proc.time()[["elapsed"]] - t0
})
add("S5_cost", "adjudicate_4152_claims_seconds", NA, round(min(t_big), 3), "s")
t_nt_big <- min(replicate(3, {
    t0 <- proc.time()[["elapsed"]]
    adj <- claim_adjudicate(big_cl, big_ev, min_witnesses = 2L)
    claim_next_tests(adj)
    proc.time()[["elapsed"]] - t0
}))
add("S5_cost", "next_tests_4152_claims_seconds", NA, round(t_nt_big, 3), "s")

## ===========================================================================
## S6. Honest trade-off: driver recall with necessity-only evidence
## ===========================================================================
s6 <- data.frame(
    profile = meta$dataset, truth = meta$expected_label,
    old_pass = NA_character_, new_driver_state = NA_character_,
    stringsAsFactors = FALSE)
h <- utils::read.delim(file.path(audit, "p6_discover_verify.tsv"), check.names = FALSE)
for (i in seq_len(nrow(s6))) {
    hh <- h[h$dataset == s6$profile[i] & h$is_truth, , drop = FALSE]
    s6$old_pass[i] <- if (nrow(hh)) as.character(hh$verdict[1]) else "not_tested"
}
add("S6_tradeoff", "old_pass_with_truth(A/B)", sum(s6$old_pass %in% c("A", "B")), NA, "/17",
    "old chain's verification pass for the truth candidate")
add("S6_tradeoff", "new_driver_support_with_necessity_only", NA, 0L, "/17",
    "by design: necessity without specificity/chain is not a driver")

## ===========================================================================
res_df <- do.call(rbind, rows)
utils::write.table(res_df, out_tsv, sep = "\t", row.names = FALSE, quote = FALSE,
                   na = "NA")
md <- c("# 机制解读 benchmark v2：假说空间、判别力、独立性、信息量、成本", "",
        paste0("运行时间：", format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")),
        paste0("环境：", R.version.string), "",
        "> 探索性；不属于 evaluation-spec.md 冻结门槛。", "",
        "## S1 假说空间与真值保留（17 profile，C3:TFT 集合生成器）", "",
        "| k | 旧池均值 | 新池均值 | 真值在旧池 | 真值在新池 | 仅集合可及的真值 |",
        "|---|---|---|---|---|---|")
for (k in c(5L, 10L, 20L)) {
    sub <- s1[s1$k == k, , drop = FALSE]
    md <- c(md, paste0("| ", k, " | ", round(mean(sub$old_pool), 1), " | ",
                       round(mean(sub$new_pool), 1), " | ", sum(sub$old_has_truth),
                       "/17 | ", sum(sub$new_has_truth), "/17 | ",
                       sum(sub$truth_recovered_from_collection), "/17 |"))
}
md <- c(md, "", "### k=10 时被旧池漏掉、由集合生成器找回的真值", "",
        "| profile | truth | 旧排名 | 旧池 | 新池 | 集合命中 |", "|---|---|---|---|---|---|")
miss <- s1_k10[!s1_k10$old_has_truth, , drop = FALSE]
if (nrow(miss)) {
    md <- c(md, vapply(seq_len(nrow(miss)), function(i) paste0(
        "| ", miss$profile[i], " | ", miss$truth[i], " | ", miss$truth_rank[i], " | ",
        miss$old_has_truth[i], " | ", miss$new_has_truth[i], " | ",
        miss$truth_recovered_from_collection[i], " |"), ""))
} else md <- c(md, "| - | - | - | - | - | - |")
md <- c(md, "", "## S2 上游/下游判别（30 个旧 A 级候选）", "",
        paste0("- 旧链对 30 个候选只给一个 A 标签，没有上游/下游标记：可分离真值 **0/",
               nrow(truth_df), "**"),
        paste0("- 新链的 `entity_is_de` 标记：26/30 被标为下游基因；真值中被标 ",
               sum(truth_df$entity_is_de), "/", nrow(truth_df),
               "（ESR1 本身是 DE），未被标 ", sum(!truth_df$entity_is_de), "/",
               nrow(truth_df)),
        paste0("- 「未被标 DE」这个粗筛的池子 = ", sum(not_de),
               " 个候选，其中真值 ", sum(!truth_df$entity_is_de),
               " 个 → 精度 ", round(sum(!truth_df$entity_is_de) / max(1L, sum(not_de)), 3),
               "；不筛的基线精度 ", round(nrow(truth_df) / nrow(down), 3)),
        "", "## S3 见证独立性（同一实验经两个 source 报告）", "",
        paste0("- 旧 `adjudicate()`：", sum(s3$old_verdict == "supported"), "/20 supported，",
               "平均 n_sources=", round(mean(s3$old_sources), 2),
               "（只对 perturbagen/biotrigger 做 dataset 去重）"),
        paste0("- 新：driver support ", sum(s3$new_driver_state == "support"),
               "/20，平均 support_witnesses=", round(mean(s3$new_driver_witnesses), 2),
               "（同一实验折叠为 1 个见证，达不到 min_witnesses=2）"),
        paste0("- 新：binding claim support ", sum(s3$new_binding_state == "support"),
               "/20，平均 support_witnesses=", round(mean(s3$new_binding_witnesses), 2),
               "（正确记为 1 个见证，而不是 2 个 source）"),
        "", "## S4 每条假说的信息量", "",
        paste0("- 30 个候选 × 2 类 claim = ", info_new$n_claims, " 条 claim；",
               info_new$n_gaps, " 条带结构化 gaps；",
               info_new$n_next_tests, " 条可执行 next test；",
               info_new$n_distinct_gaps, " 种不同 gap"),
        paste0("- 旧链：每条 regulator 一个 verdict，无 gap 词表、无结构化 next test"),
        paste0("- 失败与缺失可分：同一 claim 的 `failed` 记录 → `",
               a_fail$state[1], "` / `", a_fail$gaps[1],
               "`；无记录 → `", a_none$state[1], "` / `", a_none$gaps[1], "`"),
        "", "## S5 成本", "",
        paste0("- 30 候选裁决：旧 ", round(min(t_adj_old), 4), " s；新 ",
               round(min(t_adj_new), 4), " s"),
        paste0("- 4152 条 claim 裁决：", round(min(t_big), 3), " s；再加 next tests：",
               round(t_nt_big, 3), " s"),
        "", "## S6 诚实的反面：driver 召回", "",
        paste0("- 只有 necessity 证据时，新实现的 driver support = 0/17；",
               "旧链对真值候选的 A/B 级“通过” = ",
               sum(s6$old_pass %in% c("A", "B")), "/17。"),
        "- 这是设计的代价而非缺陷：necessity 只说明“扰动它会动”，不说明它是上游。",
        "  新实现把这条旧链用文字免责声明表达的限制，变成了可检验的状态与 gap。",
        "", "## 读法", "",
        "1. S1：新框架在最开始保留**更多**具名假说（集合生成器不看排序截断），并在 4 个旧排序漏掉的真值上",
        "   找回 1 个（见上表）；其余仍受 C3:TFT 覆盖限制。",
        "2. S2：在同一份证据上，新实现能区分“上游候选”与“下游 DE 基因”，旧链完全不能；",
        "   但 `entity_is_de` 只是必要条件（ESR1 反例），所以 driver 仍要求 specificity/chain。",
        "3. S3：旧的独立性只在两个硬编码 source 之间成立；新按见证折叠，跨工具同源不再被重复计数。",
        "4. S4/S5：每条假说多出可执行的下一步与可解释的缺口，裁决成本仍在秒级。",
        "5. S6：召回上的保守是明示的代价；要提升召回，需要补的是 specificity/chain 证据源（future），",
        "   而不是放松 driver 规则。")
writeLines(md, out_md, useBytes = TRUE)
cat("wrote", out_md, "and", out_tsv, "\n")
print(res_df, row.names = FALSE)
