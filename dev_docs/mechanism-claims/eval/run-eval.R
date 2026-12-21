#!/usr/bin/env Rscript
## Independent evaluation runner for the claims-first mechanism redesign.
## FROZEN before implementation; do not edit after implementation starts without
## an amendment in AMENDMENTS.md. Runs from the clusterProfiler package root:
##   R_LIBS_USER=~/Rlib Rscript dev_docs/mechanism-claims/eval/run-eval.R
##
## Gates (see evaluation-spec.md v2):
##   P1: 34/34 typed trap cases exact (state, gaps set, support/conflict witnesses)
##   P2: legacy A-level labels are not promoted to driver; necessity retained
##   P3: 12-case witness/system/direction sub-report (not an independent gate)
##   P4: 17-profile candidate generation non-inferiority (activity scoring)
##   P5: replay construction-consistency diagnostic (report only)
##   P6: freeze integrity, static isolation, determinism, next_tests/report completeness,
##       new + legacy tests, old files untouched, load_all, offline static check

options(stringsAsFactors = FALSE, warn = 1)
root <- normalizePath(".")
if (!file.exists(file.path(root, "DESCRIPTION")))
    stop("Run from the clusterProfiler package root.", call. = FALSE)

rlibs <- Sys.getenv("R_LIBS_USER")
if (nzchar(rlibs)) .libPaths(strsplit(rlibs, .Platform$path.sep, fixed = TRUE)[[1]])
if (!requireNamespace("jsonlite", quietly = TRUE)) stop("jsonlite is required")
if (!requireNamespace("digest", quietly = TRUE)) stop("digest is required")
if (!requireNamespace("pkgload", quietly = TRUE)) stop("pkgload is required")

docdir <- file.path(root, "dev_docs/mechanism-claims")
fixtures <- file.path(docdir, "fixtures")
manifest_path <- file.path(fixtures, "freeze-manifest.tsv")
results_json_path <- file.path(docdir, "eval", "eval-results.json")
report_path <- file.path(docdir, "eval-report.md")

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

## ---------------------------------------------------------------------------
## P6 (part 0): freeze integrity against manifest
## ---------------------------------------------------------------------------
frozen_path <- file.path(docdir, "eval", "FROZEN.sha256")
manifest_sha256 <- if (file.exists(manifest_path))
    digest::digest(file = manifest_path, algo = "sha256") else NA_character_
manifest_bytes <- if (file.exists(manifest_path)) file.info(manifest_path)$size else NA_integer_
frozen_self_ok <- FALSE
if (file.exists(frozen_path)) {
    fl <- readLines(frozen_path, warn = FALSE)
    fl <- fl[nzchar(trimws(fl))]
    if (length(fl)) {
        parts <- strsplit(trimws(fl[1]), "\\s+")[[1]]
        frozen_self_ok <- length(parts) >= 2 && !is.na(manifest_sha256) &&
            identical(tolower(parts[1]), tolower(manifest_sha256)) &&
            identical(basename(parts[2]), "freeze-manifest.tsv")
    }
}
manifest <- utils::read.delim(manifest_path, stringsAsFactors = FALSE,
                              check.names = FALSE)
freeze_rows <- lapply(seq_len(nrow(manifest)), function(i) {
    rel <- manifest$file[i]
    path <- if (startsWith(rel, "..")) file.path(root, rel) else file.path(root, rel)
    path <- normalizePath(path, mustWork = FALSE)
    exists <- file.exists(path)
    bytes_ok <- exists && file.info(path)$size == manifest$bytes[i]
    sha <- if (exists) digest::digest(file = path, algo = "sha256") else NA_character_
    sha_ok <- exists && identical(tolower(sha), tolower(manifest$sha256[i]))
    data.frame(file = rel, exists = exists, bytes_ok = bytes_ok, sha_ok = sha_ok,
               stringsAsFactors = FALSE)
})
freeze_df <- do.call(rbind, freeze_rows)
freeze_ok <- nrow(manifest) > 0 && all(freeze_df$exists & freeze_df$bytes_ok & freeze_df$sha_ok) &&
    frozen_self_ok && !is.na(manifest_sha256)
p6_frozen_self_anchor <- frozen_self_ok

## ---------------------------------------------------------------------------
## Load the package under evaluation (implementation must exist only after freeze)
## ---------------------------------------------------------------------------
load_ok <- FALSE
load_error <- NA_character_
pkg <- tryCatch({
    p <- pkgload::load_all(root, quiet = TRUE, helpers = FALSE)
    load_ok <- TRUE
    p
}, error = function(e) {
    load_error <<- conditionMessage(e)
    NULL
})
if (!load_ok) stop("pkgload::load_all failed: ", load_error, call. = FALSE)
ns <- asNamespace("clusterProfiler")
needed_funs <- c("claim_question", "claim_programs", "claim_score_activity",
                 "claim_generate_activity", "claim_generate_collection",
                 "claim_candidates", "claim_evidence", "claim_adapter",
                 "claim_adapter_sets", "claim_adapter_table", "claim_collect",
                 "claim_adjudicate",
                 "claim_next_tests", "claim_report", "claim_evaluate")
missing_funs <- needed_funs[!vapply(needed_funs, function(n) {
    exists(n, envir = ns, inherits = FALSE) &&
        is.function(get(n, envir = ns, inherits = FALSE))
}, logical(1))]
if (length(missing_funs) > 0) {
    stop("Missing planned exported claim_* functions: ",
         paste(missing_funs, collapse = ", "), call. = FALSE)
}
exported_ok <- all(needed_funs %in% getNamespaceExports("clusterProfiler"))
docs_ok <- all(file.exists(file.path(root, "man", paste0(needed_funs, ".Rd"))))
api_resolution_ok <- length(missing_funs) == 0 && exported_ok && docs_ok
## Bind the exported functions to local names.
claim_question <- get("claim_question", envir = ns)
claim_programs <- get("claim_programs", envir = ns)
claim_score_activity <- get("claim_score_activity", envir = ns)
claim_generate_activity <- get("claim_generate_activity", envir = ns)
claim_generate_collection <- get("claim_generate_collection", envir = ns)
claim_candidates <- get("claim_candidates", envir = ns)
claim_evidence <- get("claim_evidence", envir = ns)
claim_adapter <- get("claim_adapter", envir = ns)
claim_adapter_sets <- get("claim_adapter_sets", envir = ns)
claim_adapter_table <- get("claim_adapter_table", envir = ns)
claim_collect <- get("claim_collect", envir = ns)
claim_adjudicate <- get("claim_adjudicate", envir = ns)
claim_next_tests <- get("claim_next_tests", envir = ns)
claim_report <- get("claim_report", envir = ns)
claim_evaluate <- get("claim_evaluate", envir = ns)

## ---------------------------------------------------------------------------
## Helpers
## ---------------------------------------------------------------------------
ev_cols <- c("evidence_id", "entity", "program_id", "evidence_kind", "source",
             "dataset", "witness_id", "witness_derived", "lineage", "method",
             "species", "cell_line", "tissue", "condition", "effect",
             "effect_size", "p_value", "significant", "status", "level",
             "notes", "provenance")
claim_cols <- c("claim_id", "claim_type", "entity", "program_id", "polarity",
                "species", "cell_line", "tissue", "condition", "entity_is_de")

col_types <- c(evidence_id = "character", entity = "character", program_id = "character",
               evidence_kind = "character", source = "character", dataset = "character",
               witness_id = "character", witness_derived = "logical", lineage = "character",
               method = "character", species = "character", cell_line = "character",
               tissue = "character", condition = "character", effect = "character",
               effect_size = "numeric", p_value = "numeric", significant = "logical",
               status = "character", level = "character", notes = "character",
               provenance = "character")

coerce_col <- function(v, type) {
    if (type == "numeric") {
        return(if (is.null(v) || length(v) == 0 || is.na(v[1])) NA_real_ else as.numeric(v[1]))
    }
    if (type == "logical") {
        return(if (is.null(v) || length(v) == 0 || is.na(v[1])) NA else as.logical(v[1]))
    }
    if (is.null(v) || length(v) == 0 || is.na(v[1])) NA_character_ else as.character(v[1])
}

rows_to_df <- function(rows, cols) {
    types <- unname(col_types[cols])
    types[is.na(types)] <- "character"
    out <- lapply(seq_along(cols), function(j) {
        cn <- cols[j]; tp <- types[j]
        if (!length(rows)) {
            return(switch(tp, numeric = numeric(0), logical = logical(0), character = character(0)))
        }
        vapply(rows, function(r) coerce_col(r[[cn]], tp),
               FUN.VALUE = switch(tp, numeric = numeric(1), logical = logical(1), character = character(1)),
               USE.NAMES = FALSE)
    })
    names(out) <- cols
    as.data.frame(out, stringsAsFactors = FALSE)
}

claim_obj_to_df <- function(cl) {
    ctypes <- c(claim_id = "character", claim_type = "character", entity = "character",
                program_id = "character", polarity = "character", species = "character",
                cell_line = "character", tissue = "character", condition = "character",
                entity_is_de = "logical")
    out <- lapply(names(ctypes), function(cn) coerce_col(cl[[cn]], ctypes[[cn]]))
    names(out) <- names(ctypes)
    as.data.frame(out, stringsAsFactors = FALSE)
}

aliases_vec <- function(q) {
    a <- q$aliases
    if (is.null(a) || !length(a)) return(NULL)
    v <- unlist(a, use.names = TRUE)
    stats::setNames(as.character(v), names(v))
}

make_q <- function(q, default_id) {
    claim_question(id = q$id %||% default_id,
                   contrast = q$contrast %||% default_id,
                   species = q$species %||% NA_character_,
                   cell_line = q$cell_line %||% NA_character_,
                   tissue = q$tissue %||% NA_character_,
                   condition = q$condition %||% NA_character_,
                   aliases = aliases_vec(q))
}

gap_vec <- function(x) {
    if (is.null(x) || length(x) == 0) return(character(0))
    if (is.list(x)) x <- unlist(x, use.names = FALSE)
    if (length(x) == 0 || is.na(x[1])) return(character(0))
    s <- strsplit(as.character(x[1]), ";", fixed = TRUE)[[1]]
    s <- trimws(s)
    sort(unique(s[nzchar(s)]))
}

check_row <- function(adj, claim_id) {
    st <- adj$states[adj$states$claim_id == claim_id, , drop = FALSE]
    if (nrow(st) != 1L) stop("expected exactly one state row for ", claim_id,
                             ", got ", nrow(st), call. = FALSE)
    st[1L, , drop = FALSE]
}

## ---------------------------------------------------------------------------
## P1: typed semantic trap fixtures
## ---------------------------------------------------------------------------
trap <- jsonlite::fromJSON(file.path(fixtures, "trap-cases.json"),
                           simplifyVector = FALSE)
p1_rows <- list(); p1_adjs <- list(); p1_passed <- character(0)
for (case in trap$cases) {
    cid <- case$case_id
    cl <- claim_obj_to_df(case$claim)
    ev <- rows_to_df(case$evidence, ev_cols)
    q <- make_q(case$question, cid)
    minw <- as.integer(case$adjudicate_params$min_witnesses %||% 2L)
    adj <- tryCatch(
        claim_adjudicate(claims = cl, evidence = ev, question = q,
                         programs = NULL, min_witnesses = minw,
                         aliases = aliases_vec(case$question)),
        error = function(e) e)
    if (inherits(adj, "error")) {
        p1_rows[[cid]] <- data.frame(
            case_id = cid, passed = FALSE, state = paste("ERROR:", conditionMessage(adj)),
            expected_state = as.character(case$expected$state),
            gaps = NA_character_,
            expected_gaps = paste(sort(unique(as.character(unlist(case$expected$gaps)))),
                                  collapse = ";"),
            support_witnesses = NA_integer_, expected_support_witnesses =
                as.integer(case$expected$support_witnesses),
            conflict_witnesses = NA_integer_, expected_conflict_witnesses =
                as.integer(case$expected$conflict_witnesses),
            stringsAsFactors = FALSE)
        next
    }
    p1_adjs[[cid]] <- adj
    st <- check_row(adj, cl$claim_id[1])
    exp_gaps <- sort(unique(as.character(unlist(case$expected$gaps))))
    got_gaps <- gap_vec(st$gaps[1])
    ok <- identical(as.character(st$state[1]), as.character(case$expected$state)) &&
        identical(got_gaps, exp_gaps) &&
        identical(as.integer(st$support_witnesses[1]),
                  as.integer(case$expected$support_witnesses)) &&
        identical(as.integer(st$conflict_witnesses[1]),
                  as.integer(case$expected$conflict_witnesses))
    if (ok) p1_passed <- c(p1_passed, cid)
    p1_rows[[cid]] <- data.frame(
        case_id = cid, passed = ok, state = as.character(st$state[1]),
        expected_state = as.character(case$expected$state),
        gaps = paste(got_gaps, collapse = ";"),
        expected_gaps = paste(exp_gaps, collapse = ";"),
        support_witnesses = as.integer(st$support_witnesses[1]),
        expected_support_witnesses = as.integer(case$expected$support_witnesses),
        conflict_witnesses = as.integer(st$conflict_witnesses[1]),
        expected_conflict_witnesses = as.integer(case$expected$conflict_witnesses),
        stringsAsFactors = FALSE)
}
p1_df <- do.call(rbind, p1_rows)
p1_ok <- nrow(p1_df) == length(trap$cases) && all(p1_df$passed)

## ---------------------------------------------------------------------------
## P3: witness/system/direction sub-report (pre-specified subset, not a gate)
## ---------------------------------------------------------------------------
ws_ids <- as.character(unlist(trap$witness_system_cases %||% character(0)))
ws_df <- p1_df[p1_df$case_id %in% ws_ids, , drop = FALSE]
p3_total <- length(ws_ids)
p3_passed <- sum(ws_df$passed)
p3_ok_report <- p3_total > 0 && nrow(ws_df) == p3_total && p3_passed == p3_total

## ---------------------------------------------------------------------------
## P2: legacy A-level candidate labels (downstream fixture)
## ---------------------------------------------------------------------------
down <- utils::read.delim(file.path(fixtures, "downstream-cases.tsv"),
                          stringsAsFactors = FALSE, check.names = FALSE)
down_sum <- utils::read.delim(file.path(fixtures, "downstream-summary.tsv"),
                              stringsAsFactors = FALSE, check.names = FALSE)
is_de <- toupper(as.character(down$entity_is_de)) == "TRUE"
claims2_rows <- list(); ev2_rows <- list(); k <- 0L
for (i in seq_len(nrow(down))) {
    case <- down$case[i]; cand <- down$candidate[i]; de <- is_de[i]
    for (ct in c("necessity", "driver")) {
        k <- k + 1L
        claims2_rows[[k]] <- data.frame(
            claim_id = paste("downstream", case, ct, cand, sep = ":"),
            claim_type = ct, entity = cand, program_id = case,
            polarity = "activates", species = "Homo sapiens",
            cell_line = NA_character_, tissue = NA_character_,
            condition = NA_character_, entity_is_de = de,
            stringsAsFactors = FALSE)
    }
    ev2_rows[[i]] <- data.frame(
        evidence_id = NA_character_, entity = cand, program_id = case,
        evidence_kind = "perturb_necessity", source = "legacy-A",
        dataset = paste0("legacy-A:", case, ":", cand),
        witness_id = paste0("legacy-A:", case, ":", cand),
        witness_derived = FALSE,
        lineage = "legacy-A>43_propose_verify_summary.tsv",
        method = "legacy-A", species = "Homo sapiens",
        cell_line = NA_character_, tissue = NA_character_, condition = NA_character_,
        effect = "activates", effect_size = NA_real_, p_value = NA_real_,
        significant = TRUE, status = "computed", level = "A",
        notes = "candidate-level legacy A label; native dataset not recorded",
        provenance = "evaluation fixture", stringsAsFactors = FALSE)
}
claims2 <- do.call(rbind, claims2_rows)
ev2 <- do.call(rbind, ev2_rows)
adj2 <- claim_adjudicate(claims = claims2, evidence = ev2, question = NULL,
                         programs = NULL, min_witnesses = 2L, aliases = NULL)
st2 <- adj2$states
row_for <- function(ct, i) {
    id <- paste("downstream", down$case[i], ct, down$candidate[i], sep = ":")
    st2[st2$claim_id == id, , drop = FALSE]
}
p2_rows <- lapply(seq_len(nrow(down)), function(i) {
    nd <- row_for("necessity", i)
    dr <- row_for("driver", i)
    g <- gap_vec(dr$gaps[1])
    data.frame(
        case = down$case[i], candidate = down$candidate[i], entity_is_de = is_de[i],
        necessity_state = if (nrow(nd)) as.character(nd$state[1]) else NA_character_,
        driver_state = if (nrow(dr)) as.character(dr$state[1]) else NA_character_,
        driver_gaps = paste(g, collapse = ";"),
        has_upstream_gap = "upstreamness_not_established" %in% g,
        has_de_gap = "entity_is_de" %in% g,
        stringsAsFactors = FALSE)
})
p2_df <- do.call(rbind, p2_rows)
p2_checks <- list(
    legacy_a_driver_support_rate = sum(p2_df$driver_state == "support") / nrow(p2_df),
    legacy_a_driver_support_rate_de = sum(p2_df$driver_state == "support" & p2_df$entity_is_de) /
        max(1L, sum(p2_df$entity_is_de)),
    legacy_a_necessity_support_rate = sum(p2_df$necessity_state == "support") / nrow(p2_df),
    driver_state_all_undetermined = all(p2_df$driver_state == "undetermined"),
    legacy_a_gap_completeness = all(p2_df$has_upstream_gap) &&
        all(p2_df$has_upstream_gap[p2_df$entity_is_de] & p2_df$has_de_gap[p2_df$entity_is_de])
)
## truth retention: one candidate row per case matching truth aliases
truth_ok <- 0L; truth_details <- list()
for (i in seq_len(nrow(down_sum))) {
    case <- down_sum$case[i]
    al <- trimws(strsplit(as.character(down_sum$truth_aliases[i]), ",", fixed = TRUE)[[1]])
    idx <- which(down$case == case & vapply(strsplit(as.character(down$candidate_aliases), ",", fixed = TRUE),
                                            function(x) any(toupper(trimws(x)) %in% toupper(al)), logical(1)))
    hit <- length(idx) == 1L && p2_df$necessity_state[idx] == "support"
    if (hit) truth_ok <- truth_ok + 1L
    truth_details[[i]] <- data.frame(case = case, n_matched = length(idx), ok = hit,
                                     stringsAsFactors = FALSE)
}
truth_df <- do.call(rbind, truth_details)
p2_checks$truth_necessity_retention <- truth_ok / nrow(down_sum)
p2_ok <- isTRUE(all.equal(p2_checks$legacy_a_driver_support_rate, 0)) &&
    isTRUE(all.equal(p2_checks$legacy_a_driver_support_rate_de, 0)) &&
    isTRUE(all.equal(p2_checks$legacy_a_necessity_support_rate, 1)) &&
    isTRUE(p2_checks$truth_necessity_retention == 1) &&
    isTRUE(p2_checks$driver_state_all_undetermined) &&
    isTRUE(p2_checks$legacy_a_gap_completeness)
## Optional reporting of old adjudicate() per case (report only; no cross-case pooling)
old_head2head <- tryCatch({
    out <- list()
    for (cs in unique(down$case)) {
        d <- down[down$case == cs, , drop = FALSE]
        r <- data.frame(regulator = d$candidate,
                        source = "perturbagen",
                        term = paste0("legacy-A:", cs, ":", d$candidate),
                        named = TRUE, level = "A", padj_within_source = 1e-6,
                        setSize = 8L, Count = 5L, family = FALSE,
                        evidence_kind = "measured", direction = "up", method = "legacy-A",
                        stringsAsFactors = FALSE)
        bundle <- structure(list(regulators = r,
                                 diagnostics = list(counts = data.frame(source = character(0),
                                                                        coverage_tested = numeric(0),
                                                                        coverage_floor = numeric(0),
                                                                        status = character(0))),
                                 input = list(design = list(), species = "Homo sapiens"),
                                 provenance = list()), class = c("evidenceBundle", "list"))
        old <- get("adjudicate", envir = ns)(bundle)
        out[[cs]] <- data.frame(case = cs, verdict = as.character(old$verdicts$verdict),
                                stringsAsFactors = FALSE)
    }
    do.call(rbind, out)
}, error = function(e) data.frame(case = "error", verdict = conditionMessage(e),
                                  stringsAsFactors = FALSE))

## ---------------------------------------------------------------------------
## P4: 17-profile candidate generation non-inferiority
## ---------------------------------------------------------------------------
audit_dir <- file.path(root, "../adjudicate-interpret/results/audit-benchmark-4215/inputs")
profiles <- readRDS(file.path(audit_dir, "profiles.rds"))
meta <- utils::read.delim(file.path(audit_dir, "metadata.tsv"), stringsAsFactors = FALSE)
net <- utils::read.delim(file.path(audit_dir, "collectri_net.tsv"), stringsAsFactors = FALSE)
p4_rows <- list()
for (i in seq_along(profiles)) {
    z <- profiles[[i]]
    expected <- meta$expected_label[i]
    res <- claim_score_activity(z$signed, net, top = length(unique(net$source)),
                                min_targets = 5L, keep_self_targets = FALSE,
                                rank_by = "score")
    ent <- as.character(res$entity)
    pos <- match(toupper(expected), toupper(ent))
    rank <- if (!is.na(pos) && "rank" %in% names(res)) res$rank[pos] else pos
    p4_rows[[i]] <- data.frame(
        dataset = z$label, expected = expected, found = !is.na(pos),
        rank = if (is.na(rank)) NA_integer_ else as.integer(rank),
        hit1 = !is.na(rank) && rank <= 1L, hit5 = !is.na(rank) && rank <= 5L,
        hit10 = !is.na(rank) && rank <= 10L, stringsAsFactors = FALSE)
}
p4_df <- do.call(rbind, p4_rows)
p4_metrics <- c(hit1 = sum(p4_df$hit1), hit5 = sum(p4_df$hit5), hit10 = sum(p4_df$hit10),
                pool = sum(p4_df$found))
p4_ok <- p4_metrics[["hit1"]] >= 6 && p4_metrics[["hit5"]] >= 10 &&
    p4_metrics[["hit10"]] >= 13 && p4_metrics[["pool"]] == 17

## ---------------------------------------------------------------------------
## P5: real-shape replay diagnostic (report only)
## ---------------------------------------------------------------------------
p5_report <- list(ran = FALSE, error = NA_character_)
tryCatch({
    replay_path <- file.path(root, "../adjudicate-interpret/results/mechanism-paired-4215/replay/rows.tsv")
    rr_all <- utils::read.delim(replay_path, stringsAsFactors = FALSE, check.names = FALSE)
    rr <- rr_all
    n0 <- nrow(rr); prof0 <- length(unique(rr$profile))
    keep <- !is.na(rr$dataset) & nzchar(as.character(rr$dataset)) &
        !is.na(rr$effect) & nzchar(as.character(rr$effect)) &
        is.finite(rr$padj)
    rr <- rr[keep, , drop = FALSE]
    dedup_cols <- c("profile", "expected_driver", "pathway", "dataset", "cell_line",
                    "effect", "padj")
    rr <- rr[!duplicated(rr[, dedup_cols]), , drop = FALSE]
    rr$key <- paste("replay", rr$profile, rr$pathway, rr$expected_driver, sep = "::")
    keys <- unique(rr$key)
    claims5 <- list(); ev5 <- list()
    for (j in seq_along(keys)) {
        kk <- keys[j]
        d <- rr[rr$key == kk, , drop = FALSE]
        prof <- d$profile[1]; drv <- d$expected_driver[1]; pw <- d$pathway[1]
        for (ct in c("necessity", "driver")) {
            claims5[[length(claims5) + 1L]] <- data.frame(
                claim_id = paste(kk, ct, sep = "::"), claim_type = ct,
                entity = drv, program_id = pw, polarity = "activates",
                species = "Homo sapiens", cell_line = NA_character_,
                tissue = NA_character_, condition = prof,
                entity_is_de = FALSE, stringsAsFactors = FALSE)
        }
        eff <- ifelse(d$effect == "activator", "activates",
                      ifelse(d$effect == "repressor", "represses", "unknown"))
        if (length(eff)) {
            ev5[[length(ev5) + 1L]] <- data.frame(
                evidence_id = NA_character_, entity = drv, program_id = pw,
                evidence_kind = "perturb_necessity", source = "GPSAdb",
                dataset = d$dataset, witness_id = d$dataset, witness_derived = FALSE,
                lineage = paste0("GPSAdb>", d$dataset), method = "GPSAdb",
                species = "Homo sapiens", cell_line = d$cell_line,
                tissue = NA_character_, condition = prof,
                effect = eff, effect_size = d$es, p_value = d$padj,
                significant = d$padj < 0.05, status = "computed", level = "A",
                notes = "mechanism-paired-4215 replay row",
                provenance = "evaluation fixture", stringsAsFactors = FALSE)
        }
    }
    claims5 <- do.call(rbind, claims5); ev5 <- do.call(rbind, ev5)
    adj5 <- claim_adjudicate(claims = claims5, evidence = ev5, question = NULL,
                             programs = NULL, min_witnesses = 2L, aliases = NULL)
    st5 <- adj5$states[adj5$states$claim_type == "necessity", , drop = FALSE]
    ## derive expected necessity state from the evidence rows by the written rule
    exp_states <- vapply(keys, function(kk) {
        d <- rr[rr$key == kk, , drop = FALSE]
        prof <- d$profile[1]; drv <- d$expected_driver[1]; pw <- d$pathway[1]
        subset_ev <- ev5[ev5$entity == drv & ev5$program_id == pw &
                             ev5$condition == prof, , drop = FALSE]
        has_sup <- FALSE; has_con <- FALSE
        for (w in unique(subset_ev$witness_id)) {
            ww <- subset_ev[subset_ev$witness_id == w, , drop = FALSE]
            if (any(ww$significant & ww$effect == "activates")) has_sup <- TRUE
            if (any(ww$significant & ww$effect == "represses")) has_con <- TRUE
        }
        if (has_sup && !has_con) "support" else
            if (has_con && !has_sup) "conflict" else
                if (has_sup && has_con) "mixed" else "undetermined"
    }, character(1))
    names(exp_states) <- paste(keys, "necessity", sep = "::")
    got <- st5$state[match(names(exp_states), st5$claim_id)]
    if (anyNA(got)) stop("P5 claim_id match produced NA", call. = FALSE)
    agree <- sum(as.character(got) == as.character(exp_states), na.rm = FALSE) / length(exp_states)
    drv_support <- sum(adj5$states$state[adj5$states$claim_type == "driver"] == "support")
    p5_report <- list(ran = TRUE, error = NA_character_,
        rows_before = n0, rows_after = nrow(rr),
        profiles_before = prof0, profiles_after = length(unique(rr$profile)),
        profiles_lost = setdiff(unique(rr_all$profile), unique(rr$profile)),
        n_claim_keys = length(keys), n_claims = nrow(claims5),
        n_evidence = nrow(ev5),
        necessity_agreement = agree, driver_support = drv_support,
        expected_states = as.data.frame(table(exp_states), stringsAsFactors = FALSE))
}, error = function(e) {
    p5_report$ran <<- FALSE
    p5_report$error <<- conditionMessage(e)
})

## ---------------------------------------------------------------------------
## P7: two-channel specificity/chain feasibility (decision endpoint, not a gate)
## ---------------------------------------------------------------------------
p7 <- list()
tryCatch({
    ## channel A: C3:TFT GTRD (ChIP-defined) sets as direct_target evidence
    cache_dir <- file.path(root, "../biomedical-knowledge-mining-book/cache")
    gmt_path <- file.path(cache_dir, "c3.tft.v2026.2.Hs.symbols.gmt")
    p7$gmt_present <- file.exists(gmt_path)
    gtrd_sets <- NULL
    if (p7$gmt_present) {
        tf_sets <- clusterProfiler::mechanism_sets("tf", cache_dir = cache_dir)
        gs <- tf_sets@gsid2name$gsid
        rule <- vapply(gs, function(x) tryCatch(
            clusterProfiler:::mechanism_rule_for("tf", x),
            error = function(e) NA_character_), character(1))
        keep <- gs[rule %in% "gtrd"]
        reg <- stats::setNames(vapply(keep, function(x) {
            r <- clusterProfiler:::mechanism_regulator(x)
            if (!length(r) || all(is.na(r))) NA_character_ else as.character(r[[1]])
        }, character(1)), keep)
        gtrd_sets <- data.frame(
            entity = unname(reg[tf_sets@gsid2gene$gsid]),
            gene = tf_sets@gsid2gene$gene,
            set_id = paste0("gtrd:", tf_sets@gsid2gene$gsid),
            stringsAsFactors = FALSE)
        gtrd_sets <- gtrd_sets[!is.na(gtrd_sets$entity) & nzchar(gtrd_sets$entity), ,
                               drop = FALSE]
        gtrd_sets <- gtrd_sets[!duplicated(gtrd_sets[, c("entity", "gene")]), ,
                               drop = FALSE]
    }
    p7$gtrd_entities <- if (!is.null(gtrd_sets)) length(unique(gtrd_sets$entity)) else 0L

    ## DE lists per case (same thresholds as the downstream fixture)
    if (!requireNamespace("org.Hs.eg.db", quietly = TRUE))
        stop("org.Hs.eg.db is required for P7.")
    HsOrgDb <- get("org.Hs.eg.db", envir = asNamespace("org.Hs.eg.db"))
    de_for_case <- function(path, gene_col, lfc_col, padj_col) {
        res <- utils::read.delim(path, stringsAsFactors = FALSE)
        e2s <- suppressMessages(clusterProfiler::bitr(res[[gene_col]], "ENSEMBL",
                                                      "SYMBOL", HsOrgDb, drop = TRUE))
        res <- merge(res, e2s[!duplicated(e2s$SYMBOL), ], by.x = gene_col, by.y = "ENSEMBL")
        sig <- res[!is.na(res[[padj_col]]) & res[[padj_col]] < 0.05 &
                       abs(res[[lfc_col]]) >= 1, ]
        list(de = unique(sig$SYMBOL), universe = unique(res$SYMBOL))
    }
    ai_data <- file.path(root, "../adjudicate-interpret/data")
    case_de <- list(
        hypoxia = de_for_case(file.path(ai_data, "hif_res.tsv"),
                              "gene_id", "log2FoldChange", "padj"),
        airway = de_for_case(file.path(ai_data, "airway_de_table.tsv"),
                             "gene_id", "log2FoldChange", "padj"))
    ## MCF-7 knockouts need DESeq2; reuse the frozen per-case DE membership when
    ## the counts matrix is available, otherwise report the case as not computed.
    mcf7_prep <- function(ko_a) {
        cts <- as.matrix(utils::read.delim(gzfile(file.path(ai_data, "GSE246363_counts.tsv.gz")),
                                           row.names = 1, check.names = FALSE))
        cols <- c(c("SAM24423296", "SAM24423297"), ko_a)
        cd <- data.frame(row.names = cols,
                         condition = factor(c(rep("ctrl", 2), rep("ko", 2)),
                                            levels = c("ctrl", "ko")))
        dds <- DESeq2::DESeqDataSetFromMatrix(cts[, cols], cd, ~condition)
        dds <- dds[rowSums(DESeq2::counts(dds)) >= 10, ]
        dds <- DESeq2::DESeq(dds, quiet = TRUE)
        res <- as.data.frame(DESeq2::results(dds, contrast = c("condition", "ko", "ctrl")))
        res$gene_id <- rownames(res); res <- res[!is.na(res$padj), ]
        de_for_case_obj(res)
    }
    de_for_case_obj <- function(res) {
        e2s <- suppressMessages(clusterProfiler::bitr(res$gene_id, "ENSEMBL",
                                                      "SYMBOL", HsOrgDb, drop = TRUE))
        res <- merge(res, e2s[!duplicated(e2s$SYMBOL), ], by.x = "gene_id", by.y = "ENSEMBL")
        sig <- res[res$padj < 0.05 & abs(res$log2FoldChange) >= 1, ]
        list(de = unique(sig$SYMBOL), universe = unique(res$SYMBOL))
    }
    case_de$mcf7_esr1 <- mcf7_prep(c("SAM24423300", "SAM24423301"))
    case_de$mcf7_foxa1 <- mcf7_prep(c("SAM24423302", "SAM24423303"))

    ## per-case: which candidates can get channel-A evidence, and driver states
    p7_rows <- list()
    for (cs in unique(down$case)) {
        dd <- down[down$case == cs, , drop = FALSE]
        dat <- case_de[[cs]]
        if (is.null(dat)) next
        prog <- claim_programs(data.frame(program_id = cs, term = cs,
                                          members = I(list(dat$de)),
                                          stringsAsFactors = FALSE))
        ad <- claim_adapter_sets("gtrd", gtrd_sets, method = "ChIP-seq",
                                 min_overlap = 5L, alpha = 0.05,
                                 universe = dat$universe)
        cl <- data.frame(claim_id = paste("p7", cs, dd$candidate, sep = ":"),
                         claim_type = "driver", entity = dd$candidate,
                         program_id = cs, polarity = "activates",
                         species = "Homo sapiens", cell_line = NA_character_,
                         tissue = NA_character_, condition = NA_character_,
                         entity_is_de = is_de[down$case == cs],
                         stringsAsFactors = FALSE)
        qy <- claim_question(id = paste0("p7:", cs), contrast = cs,
                             species = "Homo sapiens")
        ev_legacy <- data.frame(
            entity = dd$candidate, program_id = cs,
            evidence_kind = "perturb_necessity", source = "legacy-A",
            dataset = paste0("legacy-A:", cs, ":", dd$candidate),
            witness_id = paste0("legacy-A:", cs, ":", dd$candidate),
            method = "legacy-A", species = "Homo sapiens", effect = "activates",
            significant = TRUE, status = "computed", stringsAsFactors = FALSE)
        ev_bind <- claim_collect(cl, programs = prog, question = qy,
                                 adapters = list(ad))
        ev <- rbind(claim_evidence(ev_legacy), ev_bind)
        adjp <- claim_adjudicate(cl, ev, question = qy, programs = prog)
        st <- adjp$states
        st$candidate <- dd$candidate
        st$case <- cs
        st$truth <- down$truth[down$case == cs][1]
        st$candidate_aliases <- down$candidate_aliases[down$case == cs]
        st$channelA <- st$claim_id %in% ev_bind$claim_id[ev_bind$status == "computed" &
                                                            ev_bind$significant %in% TRUE]
        p7_rows[[cs]] <- st[, c("case", "candidate", "candidate_aliases", "truth",
                                "entity_is_de", "channelA", "state",
                                "support_witnesses", "gaps")]
    }
    p7_df <- do.call(rbind, p7_rows)
    p7$candidates <- nrow(p7_df)
    p7$channelA_candidates <- sum(p7_df$channelA)
    truth_rows_p7 <- p7_df[vapply(seq_len(nrow(p7_df)), function(i) {
        al <- trimws(strsplit(as.character(p7_df$candidate_aliases[i]), ",", fixed = TRUE)[[1]])
        toupper(p7_df$truth[i]) %in% toupper(al)
    }, logical(1)), , drop = FALSE]
    p7$truth_rows <- nrow(truth_rows_p7)
    p7$channelA_significant_rows <- sum(p7_df$channelA)
    p7$channelA_truth <- sum(truth_rows_p7$channelA)
    p7$driver_support_truth <- sum(truth_rows_p7$state == "support")
    ## "downstream" risk = candidates that are themselves DE genes (the
    ## misattribution the old candidate-level pass label made).
    downstream_rows <- p7_df[isTRUE_vec <- as.logical(p7_df$entity_is_de), , drop = FALSE]
    p7$downstream_candidates <- nrow(downstream_rows)
    p7$non_de_candidates <- sum(!as.logical(p7_df$entity_is_de))
    p7$driver_support_downstream <- sum(downstream_rows$state == "support")
    p7$false_support_rate <- if (nrow(downstream_rows)) {
        p7$driver_support_downstream / nrow(downstream_rows)
    } else NA_real_

    ## channel B: KnockTF independent perturbation coverage
    ktf_meta_path <- file.path(root, "../adjudicate-interpret/results/p4/knocktf_drivers_meta.tsv")
    ktf_prof_path <- file.path(root, "../adjudicate-interpret/results/p4/knocktf_drivers_profiles.tsv")
    p7$knocktf_present <- file.exists(ktf_meta_path) && file.exists(ktf_prof_path)
    if (p7$knocktf_present) {
        km <- utils::read.delim(ktf_meta_path, stringsAsFactors = FALSE)
        kp <- as.matrix(utils::read.delim(ktf_prof_path, row.names = 1,
                                          check.names = FALSE))
        ktf_sets <- lapply(seq_len(nrow(km)), function(i)
            rownames(kp)[abs(kp[, km$dataset[i]]) >= 1])
        names(ktf_sets) <- km$driver
        ktf_agg <- split(unlist(ktf_sets), rep(names(ktf_sets), lengths(ktf_sets)))
        p7$knocktf_tfs <- length(ktf_agg)
        audit_dir <- file.path(root, "../adjudicate-interpret/results/audit-benchmark-4215/inputs")
        prof <- readRDS(file.path(audit_dir, "profiles.rds"))
        mta <- utils::read.delim(file.path(audit_dir, "metadata.tsv"),
                                 stringsAsFactors = FALSE)
        kcov <- 0L; ksig <- 0L
        for (i in seq_along(prof)) {
            truth <- mta$expected_label[i]
            tg <- ktf_agg[[truth]]
            if (is.null(tg) || !length(tg)) next
            kcov <- kcov + 1L
            s <- prof[[i]]$signed; uni <- names(s); de <- uni[abs(s) >= 1]
            S <- length(intersect(tg, uni)); K <- length(intersect(tg, de))
            if (S < 5L || !length(de)) next
            pv <- stats::phyper(K - 1, S, length(uni) - S, length(de), lower.tail = FALSE)
            if (pv <= 0.05) ksig <- ksig + 1L
        }
        p7$knocktf_truth_covered <- kcov
        p7$knocktf_truth_significant <- ksig
    }
    ## pre-registered decision rule
    p7$coverage_pass <- isTRUE(p7$channelA_truth >= 3L)
    p7$false_support_pass <- isTRUE(!is.na(p7$false_support_rate) &&
                                        p7$false_support_rate <= 0.25)
    p7$claim_improvement_allowed <- p7$coverage_pass && p7$false_support_pass
    p7$decision <- if (p7$claim_improvement_allowed) {
        "improvement claimable under the pre-registered rule"
    } else {
        "data-limited: specificity coverage below the pre-registered floor; no improvement claim"
    }
    p7$ran <- TRUE
}, error = function(e) {
    p7$ran <<- FALSE
    p7$error <<- conditionMessage(e)
    p7$trace <<- paste(utils::head(vapply(sys.calls(), function(x)
        paste(deparse(x)[1], collapse = ""), character(1)), 14), collapse = " <- ")
})

## ---------------------------------------------------------------------------
## P6: engineering / freeze / regression guardrails
## ---------------------------------------------------------------------------
p6 <- list()
p6$freeze_integrity <- freeze_ok
p6$frozen_self_anchor <- frozen_self_ok
p6$manifest_sha256 <- manifest_sha256
p6$manifest_bytes <- manifest_bytes
p6$api_resolution <- api_resolution_ok
p6$exported_ok <- exported_ok
p6$docs_ok <- docs_ok
p6$load_all <- load_ok

## git helper (fail-closed)
git_run <- function(args) {
    res <- tryCatch(system2("git", c("-C", shQuote(root), args), stdout = TRUE, stderr = TRUE),
                    error = function(e) structure(character(0), status = 127L))
    st <- attr(res, "status")
    if (is.null(st)) st <- 0L
    list(status = as.integer(st), out = as.character(res))
}
g_diff_names <- git_run(c("diff", "--name-only", "ec8b8fe", "--", "R"))
g_untracked <- git_run(c("ls-files", "--others", "--exclude-standard", "--", "R"))
git_files_ok <- g_diff_names$status == 0L && g_untracked$status == 0L
changed_r <- if (git_files_ok) unique(c(g_diff_names$out, g_untracked$out)) else character(0)
changed_r <- changed_r[grepl("\\.R$", changed_r) & file.exists(file.path(root, changed_r))]
claim_files <- unique(c(changed_r, list.files(file.path(root, "R"), pattern = "^claim_.*\\.R$", full.names = TRUE)))
claim_files <- unique(claim_files[file.exists(claim_files)])
p6$git_ok <- git_files_ok
p6$new_files_exist <- length(claim_files) > 0

ast_scan_file <- function(path) {
    exprs <- tryCatch(parse(file = path, keep.source = FALSE), error = function(e) NULL)
    if (is.null(exprs)) return(list(ok = FALSE, calls = character(0), strings = character(0)))
    calls <- character(0); strs <- character(0)
    walk <- function(e) {
        if (is.call(e)) {
            f <- e[[1]]
            nm <- ""
            if (is.symbol(f)) nm <- as.character(f)
            else if (is.character(f)) nm <- as.character(f)[1]
            if (nzchar(nm)) calls <<- c(calls, nm)
            if (nm %in% c("::", ":::") && length(e) >= 3) {
                calls <<- c(calls, as.character(e[[2]]), as.character(e[[3]]))
            }
            if (identical(nm, "do.call") && length(e) >= 2 && is.character(e[[2]]))
                calls <<- c(calls, as.character(e[[2]]))
            for (i in seq_along(e)) {
                if (i == 1) next
                walk_one <- function() {
                    el <- e[[i]]
                    if (identical(el, quote(expr = ))) return(invisible(NULL))
                    walk(el)
                }
                tryCatch(walk_one(), error = function(err) NULL)
            }
        } else if (is.character(e)) {
            strs <<- c(strs, as.character(e))
        } else if (is.expression(e) || is.pairlist(e)) {
            for (i in seq_along(e)) {
                walk_one <- function() {
                    el <- e[[i]]
                    if (identical(el, quote(expr = ))) return(invisible(NULL))
                    walk(el)
                }
                tryCatch(walk_one(), error = function(err) NULL)
            }
        } else if (is.function(e)) {
            walk(body(e))
        }
    }
    for (expr in as.list(exprs)) walk(expr)
    list(ok = TRUE, calls = unique(calls), strings = unique(strs))
}

forbidden_calls <- c("mechanism_discover", "evidence", "adjudicate", "pathway_evidence",
                     "mechanism_report", "mechanism_preflight", "mechanism_sets",
                     "mechanism_tfunion", "mechanism_xref", "mechanism_alias_regulator")
isolation_violations <- character(0); ast_failed <- FALSE
all_calls <- character(0); all_strings <- character(0)
for (f in claim_files) {
    info <- ast_scan_file(f)
    if (!info$ok) {
        ast_failed <- TRUE
        isolation_violations <- c(isolation_violations, paste0(f, ": parse failed"))
        next
    }
    all_calls <- c(all_calls, info$calls); all_strings <- c(all_strings, info$strings)
    bad <- intersect(info$calls, forbidden_calls)
    if (length(bad))
        isolation_violations <- c(isolation_violations,
            paste0(f, ": forbidden call(s): ", paste(bad, collapse = ",")))
    if (any(grepl("mechanism-claims/(fixtures|eval)|eval/run-eval", info$strings)))
        isolation_violations <- c(isolation_violations,
            paste0(f, ": references frozen fixture/eval path"))
}
p6$ast_parse_ok <- !ast_failed
p6$isolation_ok <- git_files_ok && !ast_failed && length(isolation_violations) == 0
p6$isolation_violations <- isolation_violations

net_calls <- c("download.file", "url", "socketConnection", "curl", "curl_download",
               "GET", "POST", "httr", "browseURL")
offline_hits <- intersect(all_calls, net_calls)
url_strings <- all_strings[grepl("^https?://", all_strings)]
p6$offline_static_ok <- !ast_failed && length(offline_hits) == 0 && length(url_strings) == 0
p6$offline_details <- c(offline_hits, url_strings)

## determinism: full normalized states + provenance fingerprint, same and reversed evidence order
norm_df <- function(df) {
    df <- as.data.frame(df, stringsAsFactors = FALSE)
    df <- df[, sort(names(df)), drop = FALSE]
    out <- lapply(df, function(x) {
        if (is.list(x)) vapply(x, function(y) paste(as.character(y), collapse = "|"), character(1))
        else as.character(x)
    })
    data.frame(out, stringsAsFactors = FALSE)
}
norm_obj <- function(x) {
    if (is.data.frame(x)) norm_df(x)
    else if (is.list(x)) lapply(x, norm_obj)
    else if (is.function(x)) "<function>"
    else x
}
states_equal <- function(a, b) identical(norm_df(a$states), norm_df(b$states))
prov_equal <- function(a, b) identical(norm_obj(a$provenance), norm_obj(b$provenance))
det_ok <- TRUE; det_details <- character(0)
for (case in trap$cases) {
    cl <- claim_obj_to_df(case$claim)
    ev <- rows_to_df(case$evidence, ev_cols)
    evr <- ev[rev(seq_len(nrow(ev))), , drop = FALSE]
    q <- make_q(case$question, case$case_id)
    minw <- as.integer(case$adjudicate_params$min_witnesses %||% 2L)
    a <- claim_adjudicate(claims = cl, evidence = ev, question = q, programs = NULL,
                          min_witnesses = minw, aliases = aliases_vec(case$question))
    b <- claim_adjudicate(claims = cl, evidence = evr, question = q, programs = NULL,
                          min_witnesses = minw, aliases = aliases_vec(case$question))
    if (!states_equal(a, b) || !prov_equal(a, b)) {
        det_ok <- FALSE; det_details <- c(det_details, paste("nondeterministic trap case:", case$case_id)); break
    }
}
adj2b <- claim_adjudicate(claims = claims2,
                          evidence = ev2[rev(seq_len(nrow(ev2))), , drop = FALSE],
                          question = NULL, programs = NULL, min_witnesses = 2L, aliases = NULL)
if (!states_equal(adj2, adj2b) || !prov_equal(adj2, adj2b)) {
    det_ok <- FALSE; det_details <- c(det_details, "nondeterministic P2 (reversed evidence order)")
}
r4a <- claim_score_activity(profiles[[1]]$signed, net, top = length(unique(net$source)),
                            min_targets = 5L, keep_self_targets = FALSE, rank_by = "score")
r4b <- claim_score_activity(profiles[[1]]$signed, net, top = length(unique(net$source)),
                            min_targets = 5L, keep_self_targets = FALSE, rank_by = "score")
if (!identical(norm_df(r4a), norm_df(r4b))) {
    det_ok <- FALSE; det_details <- c(det_details, "nondeterministic P4 activity score")
}
p6$determinism_ok <- det_ok
p6$determinism_details <- det_details

## next_tests completeness + claim_report consistency
nt_required <- c("claim_id", "entity", "claim_type", "program_id", "priority",
                 "test", "intervention", "system", "readout",
                 "expected_if_true", "expected_if_false", "rationale")
nt_ok <- TRUE; nt_details <- character(0)
report_ok <- TRUE; report_details <- character(0)
check_nt_report <- function(adj) {
    st <- adj$states
    nt <- tryCatch(claim_next_tests(adj), error = function(e) e)
    if (inherits(nt, "error")) {
        nt_ok <<- FALSE; nt_details <<- c(nt_details, paste("next_tests error:", conditionMessage(nt)))
        return(invisible(NULL))
    }
    if (!is.data.frame(nt) || !all(nt_required %in% names(nt))) {
        nt_ok <<- FALSE; nt_details <<- c(nt_details, "missing next_test columns")
        return(invisible(NULL))
    }
    if (!all(as.character(st$claim_id) %in% as.character(nt$claim_id))) {
        nt_ok <<- FALSE; nt_details <<- c(nt_details, "next_tests do not cover all claims")
    }
    for (i in seq_len(nrow(st))) {
        cid <- st$claim_id[i]
        rows <- nt[as.character(nt$claim_id) == as.character(cid), , drop = FALSE]
        if (!nrow(rows)) {
            nt_ok <<- FALSE; nt_details <<- c(nt_details, paste("no next_test:", cid)); next
        }
        for (cn in nt_required) {
            v <- as.character(rows[[cn]])
            if (any(is.na(v)) || any(!nzchar(v))) {
                nt_ok <<- FALSE; nt_details <<- c(nt_details, paste("empty/NA", cn, cid))
            }
        }
        if (any(!as.character(rows$priority) %in% c("high", "medium", "low"))) {
            nt_ok <<- FALSE; nt_details <<- c(nt_details, paste("invalid priority:", cid))
        }
        if (any(as.character(rows$expected_if_true) == as.character(rows$expected_if_false))) {
            nt_ok <<- FALSE; nt_details <<- c(nt_details, paste("same expected outcomes:", cid))
        }
        g <- gap_vec(st$gaps[i])
        if (length(g)) {
            covered <- vapply(g, function(gg)
                any(grepl(gg, paste(rows$test, rows$rationale), fixed = TRUE)), logical(1))
            if (!all(covered)) {
                nt_ok <<- FALSE
                nt_details <<- c(nt_details, paste("gaps not covered:", cid,
                                                   paste(g[!covered], collapse = ",")))
            }
        }
    }
    rep <- tryCatch(claim_report(adj), error = function(e) e)
    if (inherits(rep, "error")) {
        report_ok <<- FALSE; report_details <<- c(report_details, paste("report error:", conditionMessage(rep)))
        return(invisible(NULL))
    }
    need <- c("question", "claims", "states", "evidence_summary", "gaps", "next_tests", "provenance")
    if (!is.list(rep) || !all(need %in% names(rep))) {
        report_ok <<- FALSE; report_details <<- c(report_details, "missing report components")
        return(invisible(NULL))
    }
    if (!is.data.frame(adj$evidence)) {
        report_ok <<- FALSE; report_details <<- c(report_details, "adj$evidence is not a data.frame")
    }
    if (!is.data.frame(rep$claims) || nrow(rep$claims) != nrow(adj$claims) ||
        !setequal(as.character(rep$claims$claim_id), as.character(adj$claims$claim_id))) {
        report_ok <<- FALSE; report_details <<- c(report_details, "report claims != adj claims")
    }
    if (!states_equal(list(states = rep$states), adj)) {
        report_ok <<- FALSE; report_details <<- c(report_details, "report states != adj states")
    }
    if (!is.data.frame(rep$gaps) || !all(c("claim_id", "gaps") %in% names(rep$gaps)) ||
        nrow(rep$gaps) != nrow(st)) {
        report_ok <<- FALSE; report_details <<- c(report_details, "report gaps malformed")
    } else {
        mg <- merge(st[, c("claim_id", "gaps"), drop = FALSE],
                    rep$gaps[, c("claim_id", "gaps"), drop = FALSE],
                    by = "claim_id", suffixes = c("", ".rep"), all = TRUE)
        if (nrow(mg) != nrow(st) || anyNA(mg$claim_id) ||
            !identical(as.character(mg$gaps), as.character(mg$gaps.rep))) {
            report_ok <<- FALSE; report_details <<- c(report_details, "report gaps != adj gaps")
        }
    }
    if (!is.data.frame(rep$next_tests) || !identical(norm_df(rep$next_tests), norm_df(nt))) {
        report_ok <<- FALSE; report_details <<- c(report_details, "report next_tests != claim_next_tests")
    }
    if (is.data.frame(adj$evidence)) {
        lev <- c("computed", "failed", "no_data", "not_tested", "not_applicable")
        tab <- table(factor(as.character(adj$evidence$status), levels = lev))
        es <- rep$evidence_summary
        es_tab <- if (is.data.frame(es) && all(c("status", "n") %in% names(es))) {
            stats::setNames(as.integer(es$n), as.character(es$status))
        } else c()
        for (s in lev) {
            if (!(s %in% names(es_tab)) || as.integer(es_tab[[s]]) != as.integer(tab[[s]])) {
                report_ok <<- FALSE
                report_details <<- c(report_details, paste("evidence_summary mismatch for", s))
            }
        }
    }
    if (length(rep$provenance) == 0) {
        report_ok <<- FALSE; report_details <<- c(report_details, "empty report provenance")
    }
    rep_b <- tryCatch(claim_report(adj), error = function(e) NULL)
    if (is.null(rep_b) || !identical(norm_obj(rep), norm_obj(rep_b))) {
        report_ok <<- FALSE; report_details <<- c(report_details, "report not deterministic")
    }
}
check_nt_report(adj2)
for (adj in p1_adjs) check_nt_report(adj)
if (!isTRUE(p5_report$ran)) {
    report_ok <- FALSE
    report_details <- c(report_details, "P5 diagnostic failed or missing")
}
p6$next_tests_ok <- nt_ok
p6$report_ok <- report_ok
p6$next_tests_details <- unique(nt_details)
p6$report_details <- unique(report_details)

## new and legacy tests
run_test_file <- function(path) {
    if (!file.exists(path)) return(list(ok = FALSE, error = "missing file"))
    res <- tryCatch(testthat::test_file(path, reporter = "silent"),
                    error = function(e) e)
    if (inherits(res, "error")) return(list(ok = FALSE, error = conditionMessage(res)))
    df <- tryCatch(as.data.frame(res), error = function(e) NULL)
    if (is.null(df)) return(list(ok = FALSE, error = "cannot summarize test results"))
    failed <- if ("failed" %in% names(df)) sum(df$failed, na.rm = TRUE) else 0L
    errors <- if ("error" %in% names(df)) sum(df$error, na.rm = TRUE) else 0L
    list(ok = failed == 0 && errors == 0, failed = failed, errors = errors)
}
new_test_files <- Sys.glob(file.path(root, "tests/testthat/test-mechanism-claims*.R"))
if (!length(new_test_files)) {
    p6$new_tests <- list(ok = FALSE, error = "no test-mechanism-claims*.R files")
} else {
    nres <- lapply(new_test_files, run_test_file)
    p6$new_tests <- list(ok = all(vapply(nres, function(x) isTRUE(x$ok), logical(1))),
                         files = basename(new_test_files), results = nres)
}
p6$new_tests_ok <- isTRUE(p6$new_tests$ok)
legacy_files <- c("test-mechanism.R", "test-mechanism-discover.R", "test-mechanism-preflight.R",
                  "test-mechanism-report.R", "test-mechanism-reproduction.R",
                  "test-adjudicate.R", "test-evidence-direction.R", "test-pathway-evidence.R")
legacy_res <- lapply(file.path(root, "tests/testthat", legacy_files), run_test_file)
p6$legacy_tests_ok <- all(vapply(legacy_res, function(x) isTRUE(x$ok), logical(1)))
p6$legacy_details <- legacy_files[!vapply(legacy_res, function(x) isTRUE(x$ok), logical(1))]

## old implementation files untouched: compare against base commit ec8b8fe (fail-closed)
g_ls <- git_run(c("ls-tree", "-r", "--name-only", "ec8b8fe", "--", "R"))
base_r <- if (g_ls$status == 0L) g_ls$out[grepl("\\.R$", g_ls$out)] else character(0)
g_old <- if (length(base_r)) git_run(c("diff", "--exit-code", "ec8b8fe", "--", base_r)) else
    list(status = 1L, out = "cannot list base R files")
p6$old_files_untouched <- g_old$status == 0L
p6$old_files_details <- if (g_old$status == 0L) character(0) else g_old$out
g_legacy <- git_run(c("diff", "--exit-code", "ec8b8fe", "--",
                      file.path("tests/testthat", legacy_files)))
p6$legacy_test_files_untouched <- g_legacy$status == 0L
p6$legacy_test_files_details <- if (g_legacy$status == 0L) character(0) else g_legacy$out

## old exports names check (signatures guaranteed by immutable old R files)
old_exports <- c("evidence", "adjudicate", "evidence_perturbation", "pathway_evidence",
                 "mechanism_report", "mechanism_discover", "mechanism_preflight")
p6$old_exports_ok <- all(old_exports %in% getNamespaceExports("clusterProfiler"))
p6$make_check <- "pending (required before merge/replace proposal; not run in this evaluation)"

p6_gate_items <- c("freeze_integrity", "frozen_self_anchor", "api_resolution",
                   "load_all", "git_ok", "new_files_exist", "isolation_ok",
                   "determinism_ok", "next_tests_ok", "report_ok", "new_tests_ok",
                   "legacy_tests_ok", "old_files_untouched", "legacy_test_files_untouched",
                   "old_exports_ok", "offline_static_ok")
p6_ok <- all(vapply(p6[p6_gate_items], function(x) isTRUE(x), logical(1)))

## ---------------------------------------------------------------------------
## Overall decision and report
## ---------------------------------------------------------------------------
gates <- list(P1 = p1_ok, P2 = p2_ok, P4 = p4_ok, P6 = p6_ok)
overall <- all(unlist(gates))
results <- list(
    timestamp = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    manifest_sha256 = manifest_sha256,
    manifest_bytes = manifest_bytes,
    frozen_self_ok = frozen_self_ok,
    freezes = freeze_df,
    gates = gates,
    p1 = list(total = nrow(p1_df), passed = sum(p1_df$passed), rows = p1_df),
    p2 = list(metrics = p2_checks, rows = p2_df, truth = truth_df,
              old_head2head = old_head2head),
    p3 = list(total = p3_total, passed = p3_passed, rows = ws_df),
    p4 = list(metrics = as.list(p4_metrics), rows = p4_df),
    p5 = p5_report,
    p6 = p6,
    p7 = p7,
    overall = overall
)
jsonlite::write_json(results, results_json_path, auto_unbox = TRUE, pretty = TRUE)

md <- c(
    "# 机制解读重构评估报告（由 eval/run-eval.R 生成）",
    "",
    paste0("时间：", results$timestamp),
    paste0("manifest sha256：", manifest_sha256, "（bytes=", manifest_bytes,
           "; FROZEN.sha256 校验=", frozen_self_ok, "）"),
    "",
    paste0("总体：**", if (overall) "PASS" else "FAIL", "**"),
    "",
    "## 主门槛",
    paste0("- P1 类型化语义陷阱：", sum(p1_df$passed), "/", nrow(p1_df), " -> ", if (p1_ok) "PASS" else "FAIL"),
    paste0("- P2 旧 A 标签类型化降级与 necessity 保留 -> ", if (p2_ok) "PASS" else "FAIL"),
    paste0("- P4 17-profile 候选召回非劣 -> ", if (p4_ok) "PASS" else "FAIL",
           " (hit1=", p4_metrics[["hit1"]], ", hit5=", p4_metrics[["hit5"]],
           ", hit10=", p4_metrics[["hit10"]], ", pool=", p4_metrics[["pool"]], ")"),
    paste0("- P6 工程/冻结/回归守卫 -> ", if (p6_ok) "PASS" else "FAIL"),
    "",
    "## 非门槛报告项",
    paste0("- P3 witness/system/direction 子报告：", p3_passed, "/", p3_total),
    paste0("- P5 replay 诊断：ran=", p5_report$ran,
           if (isTRUE(p5_report$ran)) paste0("; rows ", p5_report$rows_before, "->", p5_report$rows_after,
                                             "; profiles ", p5_report$profiles_before, "->", p5_report$profiles_after,
                                             "; necessity_agreement=", p5_report$necessity_agreement,
                                             "; driver_support=", p5_report$driver_support) else
               paste0("; error=", p5_report$error)),
    "",
    "## P2 指标",
    paste0("- legacy_a_driver_support_rate = ", p2_checks$legacy_a_driver_support_rate),
    paste0("- legacy_a_driver_support_rate_de = ", p2_checks$legacy_a_driver_support_rate_de),
    paste0("- legacy_a_necessity_support_rate = ", p2_checks$legacy_a_necessity_support_rate),
    paste0("- truth_necessity_retention = ", p2_checks$truth_necessity_retention),
    paste0("- driver_state_all_undetermined = ", p2_checks$driver_state_all_undetermined),
    paste0("- legacy_a_gap_completeness = ", p2_checks$legacy_a_gap_completeness),
    "",
    "## P1 逐 case",
    paste0("| case | pass | state (got/exp) | gaps (got/exp) | sw (got/exp) | cw (got/exp) |"),
    "|---|---|---|---|---|---|",
    vapply(seq_len(nrow(p1_df)), function(i) paste0(
        "| ", p1_df$case_id[i], " | ", p1_df$passed[i], " | ",
        p1_df$state[i], " / ", p1_df$expected_state[i], " | ",
        p1_df$gaps[i], " / ", p1_df$expected_gaps[i], " | ",
        p1_df$support_witnesses[i], " / ", p1_df$expected_support_witnesses[i], " | ",
        p1_df$conflict_witnesses[i], " / ", p1_df$expected_conflict_witnesses[i], " |"), ""),
    "",
    "## P2 逐候选",
    paste0("| case | candidate | entity_is_de | necessity | driver | driver gaps |"),
    "|---|---|---|---|---|---|",
    vapply(seq_len(nrow(p2_df)), function(i) paste0(
        "| ", p2_df$case[i], " | ", p2_df$candidate[i], " | ", p2_df$entity_is_de[i], " | ",
        p2_df$necessity_state[i], " | ", p2_df$driver_state[i], " | ", p2_df$driver_gaps[i], " |"), ""),
    "",
    "## P4 逐 profile",
    paste0("| dataset | expected | found | rank | hit1 | hit5 | hit10 |"),
    "|---|---|---|---|---|---|---|",
    vapply(seq_len(nrow(p4_df)), function(i) paste0(
        "| ", p4_df$dataset[i], " | ", p4_df$expected[i], " | ", p4_df$found[i], " | ",
        p4_df$rank[i], " | ", p4_df$hit1[i], " | ", p4_df$hit5[i], " | ", p4_df$hit10[i], " |"), ""),
    "",
    "## P7 两通道可行性（决策端点）",
    paste0("- P7 ran=", isTRUE(p7$ran),
           if (isTRUE(p7$ran)) paste0("; channelA candidates=", p7$channelA_candidates, "/",
                                      p7$candidates, "; channelA truth=", p7$channelA_truth, "/",
                                      p7$truth_rows, "; driver support truth=",
                                      p7$driver_support_truth, "; downstream false support=",
                                      p7$driver_support_downstream, "/", p7$downstream_candidates,
                                      " (", round(p7$false_support_rate, 3), ")",
                                      "; KnockTF truth covered=", p7$knocktf_truth_covered,
                                      "/17, significant=", p7$knocktf_truth_significant,
                                      "; decision=", p7$decision) else
               paste0("; error=", p7$error)),
    "",
    "## P6 守卫项",
    paste0("- ", paste(vapply(p6_gate_items, function(k)
        paste0(k, "=", isTRUE(p6[[k]])), character(1)), collapse = "; ")),
    paste0("- exported_ok=", p6$exported_ok, "; docs_ok=", p6$docs_ok,
           "; ast_parse_ok=", p6$ast_parse_ok, "; git_ok=", p6$git_ok),
    if (length(p6$determinism_details)) paste0("- determinism issues: ",
                                               paste(p6$determinism_details, collapse = "; ")) else NULL,
    if (length(p6$offline_details)) paste0("- offline hits: ",
                                           paste(p6$offline_details, collapse = "; ")) else NULL,
    if (length(p6$legacy_details)) paste0("- legacy test failures: ",
                                          paste(p6$legacy_details, collapse = "; ")) else NULL,
    if (length(p6$legacy_test_files_details)) paste0("- legacy test file changes: ",
                                                     paste(p6$legacy_test_files_details, collapse = "; ")) else NULL,
    if (length(p6$isolation_violations)) paste0("- isolation violations: ",
                                                paste(p6$isolation_violations, collapse = "; ")) else NULL,
    if (length(p6$next_tests_details)) paste0("- next_tests issues: ",
                                              paste(p6$next_tests_details, collapse = "; ")) else NULL,
    if (length(p6$report_details)) paste0("- report issues: ",
                                          paste(p6$report_details, collapse = "; ")) else NULL,
    if (length(p6$old_files_details)) paste0("- old file changes: ",
                                             paste(p6$old_files_details, collapse = "; ")) else NULL,
    paste0("- P5 report: n_claim_keys=", p5_report$n_claim_keys %||% NA,
           "; n_claims=", p5_report$n_claims %||% NA,
           "; n_evidence=", p5_report$n_evidence %||% NA),
    paste0("- make_check: ", p6$make_check)
)
writeLines(md, report_path, useBytes = TRUE)

if (overall) quit(status = 0L) else quit(status = 1L)
