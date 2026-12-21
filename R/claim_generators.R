## Claims-first candidate generation and optional evidence adapters.

.claim_bind_frames <- function(dfs) {
    dfs <- dfs[vapply(dfs, function(d) is.data.frame(d) && nrow(d) > 0, logical(1))]
    if (!length(dfs)) return(NULL)
    cols <- unique(unlist(lapply(dfs, names)))
    aligned <- lapply(dfs, function(d) {
        for (cn in setdiff(cols, names(d))) d[[cn]] <- NA_character_
        d[, cols, drop = FALSE]
    })
    out <- do.call(rbind, aligned)
    rownames(out) <- NULL
    out
}

#' Rank candidate regulators by signed target activity
#'
#' Profile-level score: correlate each regulator's signed target weight vector
#' with the whole measured signed profile (a univariate linear model t-score).
#' Independent implementation; it does not call the old
#' `mechanism_discover()`.  A positive score means the factor looks active.
#'
#' @param signed Named numeric vector (gene -> signed statistic).
#' @param network data.frame with `source`, `target` and optional `weight`
#'   (positive/negative target mode; default 1).
#' @param top Maximum number of ranked candidates returned.
#' @param min_targets Minimum measured targets per regulator.
#' @param rank_by `"score"` (default) or `"abs"`.
#' @param keep_self_targets Logical; drop self-target edges by default.
#' @return A `claimActivityScore` data.frame with `rank`, `entity`, `score`,
#'   `r`, `direction`, `n_targets`, `share`.
#' @export
claim_score_activity <- function(signed, network, top = 50L, min_targets = 5L,
                                 rank_by = c("score", "abs"),
                                 keep_self_targets = FALSE) {
    rank_by <- match.arg(rank_by)
    if (!is.numeric(signed) || is.null(names(signed)))
        stop("`signed` must be a named numeric vector.", call. = FALSE)
    if (anyDuplicated(names(signed))) {
        ord <- order(-abs(signed))
        signed <- signed[ord]
        signed <- signed[!duplicated(names(signed))]
    }
    if (any(!is.finite(signed))) signed <- signed[is.finite(signed)]
    if (!length(signed)) stop("`signed` holds no finite values.", call. = FALSE)
    net <- as.data.frame(network, stringsAsFactors = FALSE)
    if (!all(c("source", "target") %in% names(net)))
        stop("`network` must have `source` and `target` columns.", call. = FALSE)
    if (!"weight" %in% names(net)) net$weight <- 1
    net$source <- as.character(net$source)
    net$target <- as.character(net$target)
    net$weight <- as.numeric(as.character(net$weight))
    net <- net[!is.na(net$source) & !is.na(net$target) & is.finite(net$weight), ,
               drop = FALSE]
    if (!isTRUE(keep_self_targets)) net <- net[net$source != net$target, , drop = FALSE]
    net <- net[!duplicated(net[, c("source", "target", "weight")]), , drop = FALSE]
    if (anyDuplicated(net[, c("source", "target")]))
        stop("Conflicting weights for the same source-target pair in `network`.",
             call. = FALSE)
    net <- net[net$target %in% names(signed), , drop = FALSE]
    if (!nrow(net)) stop("None of the network targets are measured in `signed`.",
                         call. = FALSE)
    genes <- names(signed)
    x <- as.numeric(signed[genes])
    xc <- x - mean(x)
    sx <- sqrt(sum(xc^2))
    if (!is.finite(sx) || sx == 0)
        stop("The measured part of `signed` has no variance.", call. = FALSE)
    split_idx <- split(seq_len(nrow(net)), net$source)
    rows <- lapply(names(split_idx), function(tf) {
        idx <- split_idx[[tf]]
        w <- numeric(length(genes))
        w[match(net$target[idx], genes)] <- net$weight[idx]
        n <- sum(w != 0)
        if (n < min_targets) return(NULL)
        wc <- w - mean(w)
        sw <- sqrt(sum(wc^2))
        if (!is.finite(sw) || sw == 0) return(NULL)
        r <- sum(wc * xc) / (sw * sx)
        r <- max(min(r, 1 - 1e-12), -1 + 1e-12)
        df <- length(genes) - 2L
        data.frame(entity = tf, r = r,
                   score = r * sqrt(df / ((1 - r) * (1 + r))),
                   direction = if (r > 0) "activates" else "represses",
                   n_targets = n, share = n / length(genes),
                   stringsAsFactors = FALSE)
    })
    rows <- rows[!vapply(rows, is.null, logical(1))]
    if (!length(rows)) stop("No factor had enough measured targets.", call. = FALSE)
    n_scored <- length(rows)
    out <- do.call(rbind, rows)
    out <- out[order(if (rank_by == "abs") -abs(out$score) else -out$score), ,
               drop = FALSE]
    out$rank <- seq_len(nrow(out))
    out <- utils::head(out, max(1L, as.integer(top)[1]))
    out <- out[, c("rank", "entity", "score", "r", "direction", "n_targets",
                   "share"), drop = FALSE]
    rownames(out) <- NULL
    attr(out, "n_genes") <- length(genes)
    attr(out, "n_factors_tested") <- n_scored
    attr(out, "n_factors_in_network") <- length(split_idx)
    class(out) <- c("claimActivityScore", "data.frame")
    out
}

#' @rdname claim_score_activity
#' @export
print.claimActivityScore <- function(x, n = 10L, ...) {
    cat("<claim activity score>\n")
    cat("  genes: ", attr(x, "n_genes") %||% NA, "; factors tested: ",
        attr(x, "n_factors_tested") %||% NA, "\n", sep = "")
    print(utils::head(as.data.frame(x), n), row.names = FALSE)
    invisible(x)
}

#' Generate driver claims from profile-level activity ranking
#'
#' The profile-level ranking is copied to every program explicitly supplied by
#' the caller (it is not program-specific).  A size guard refuses to expand
#' more than `max_claims` pairs; `de_genes` is the caller's DE gene set (used
#' only for the `entity_is_de` risk flag; never inferred from `names(signed)`).
#'
#' @param programs A `claimProgramSet` (explicit program scope).
#' @param signed Named numeric vector (gene -> signed statistic).
#' @param network data.frame with `source`, `target` and optional `weight`.
#' @param top Top profile candidates per program (passed to
#'   [claim_score_activity()]).
#' @param max_claims Guard on `nrow(programs) * top`; exceeding it is an error.
#' @param de_genes Optional character vector of DE genes.
#' @param ... Passed to [claim_score_activity()].
#' @return A data.frame of candidate claim rows.
#' @export
claim_generate_activity <- function(programs, signed, network, top = 50L,
                                    max_claims = 5000L, de_genes = NULL, ...) {
    if (!is.data.frame(programs) || !"program_id" %in% names(programs))
        stop("`programs` must be a claimProgramSet with `program_id`.", call. = FALSE)
    if (nrow(programs) == 0) {
        return(data.frame(entity = character(0), program_id = character(0),
                          claim_type = character(0), polarity = character(0),
                          score = numeric(0), entity_is_de = logical(0),
                          provenance = character(0), stringsAsFactors = FALSE))
    }
    top_i <- as.integer(top)[1]
    if (nrow(programs) * top_i > max_claims)
        stop("Activity expansion would create ", nrow(programs) * top_i,
             " claims (> max_claims=", max_claims,
             "); narrow `programs` or lower `top`.", call. = FALSE)
    res <- claim_score_activity(signed, network, top = top, ...)
    de_key <- if (!is.null(de_genes)) toupper(trimws(as.character(de_genes))) else character(0)
    rows <- list(); k <- 0L
    for (i in seq_len(nrow(programs))) {
        for (j in seq_len(nrow(res))) {
            k <- k + 1L
            ent <- res$entity[j]
            pol <- if (identical(res$direction[j], "activates")) "activates" else
                if (identical(res$direction[j], "represses")) "represses" else "unknown"
            rows[[k]] <- data.frame(
                entity = ent, program_id = programs$program_id[i],
                claim_type = "driver", polarity = pol,
                score = res$score[j],
                entity_is_de = toupper(trimws(ent)) %in% de_key,
                provenance = paste0("activity rank=", res$rank[j],
                                    ";r=", res$r[j], ";n_targets=", res$n_targets[j],
                                    "; profile-level score copied to every supplied program (not program-specific)"),
                stringsAsFactors = FALSE
            )
        }
    }
    out <- do.call(rbind, rows)
    rownames(out) <- NULL
    out
}

#' Generate driver claims by program-level over-representation of regulator sets
#'
#' For each program member set and each entity's target set (from `sets`), a
#' hypergeometric over-representation test is run within `universe`.  Polarity
#' comes from the mean signed value of the program members when `signed` is
#' supplied, else from the program direction (`up` -> activates, `down` ->
#' represses, otherwise unknown).
#'
#' @param programs A `claimProgramSet` with a `members` list column.
#' @param sets data.frame with columns `entity` and `gene` (optional `set_id`).
#' @param signed Optional named numeric vector.
#' @param universe Optional background gene character vector; defaults to
#'   `names(signed)` when available, else all set genes plus program members.
#' @param alpha BH-adjusted p-value cutoff (default 0.05).
#' @param min_size Minimum target-set size (default 5).
#' @param de_genes Optional DE gene vector for `entity_is_de`.
#' @param ... Ignored.
#' @return A data.frame of candidate claim rows.
#' @export
claim_generate_collection <- function(programs, sets, signed = NULL,
                                      universe = NULL, alpha = 0.05,
                                      min_size = 5L, de_genes = NULL, ...) {
    if (!is.data.frame(programs) || !"program_id" %in% names(programs) ||
        !"members" %in% names(programs))
        stop("`programs` must have `program_id` and a `members` list column.",
             call. = FALSE)
    sets <- as.data.frame(sets, stringsAsFactors = FALSE)
    if (!all(c("entity", "gene") %in% names(sets)))
        stop("`sets` must have `entity` and `gene` columns.", call. = FALSE)
    sets$entity <- trimws(as.character(sets$entity))
    sets$gene <- trimws(as.character(sets$gene))
    sets <- sets[!is.na(sets$entity) & nzchar(sets$entity) &
                     !is.na(sets$gene) & nzchar(sets$gene), , drop = FALSE]
    sets <- sets[!duplicated(sets[, c("entity", "gene")]), , drop = FALSE]
    if (is.null(universe)) {
        if (!is.null(signed)) universe <- names(signed)
        else {
            pm <- unlist(programs$members, use.names = FALSE)
            universe <- unique(c(sets$gene, as.character(pm)))
        }
    }
    universe <- unique(trimws(as.character(universe)))
    universe <- universe[!is.na(universe) & nzchar(universe)]
    N <- length(universe)
    if (!N) stop("Empty universe for over-representation test.", call. = FALSE)
    de_key <- if (!is.null(de_genes)) toupper(trimws(as.character(de_genes))) else character(0)
    entities <- unique(sets$entity)
    ent_sets <- lapply(entities, function(e) unique(sets$gene[sets$entity == e]))
    names(ent_sets) <- entities
    rows <- list(); k <- 0L
    for (i in seq_len(nrow(programs))) {
        members <- programs$members[[i]]
        members <- unique(trimws(as.character(members)))
        members <- members[!is.na(members) & nzchar(members)]
        pm <- intersect(members, universe)
        M <- length(pm)
        if (!M) next
        p_prog <- if (!is.null(signed)) {
            idx <- match(toupper(pm), toupper(names(signed)))
            v <- signed[idx]; v <- v[!is.na(v)]
            if (!length(v)) "unknown" else if (mean(v) > 0) "activates" else
                if (mean(v) < 0) "represses" else "unknown"
        } else {
            d <- programs$direction[i]
            if (identical(d, "up")) "activates" else if (identical(d, "down")) "represses" else "unknown"
        }
        for (e in entities) {
            setg <- intersect(ent_sets[[e]], universe)
            S <- length(setg)
            if (S < min_size || S >= N) next
            K <- length(intersect(pm, setg))
            if (K == 0) next
            p <- stats::phyper(K - 1, S, N - S, M, lower.tail = FALSE)
            k <- k + 1L
            rows[[k]] <- data.frame(
                entity = e, program_id = programs$program_id[i],
                claim_type = "driver", polarity = p_prog,
                p_value = p, overlap = K, set_size = S, program_size = M,
                entity_is_de = toupper(trimws(e)) %in% de_key,
                provenance = paste0("collection ORA; K=", K, "/", S,
                                    "; program=", M, "; universe=", N),
                stringsAsFactors = FALSE
            )
        }
    }
    if (!length(rows)) {
        return(data.frame(entity = character(0), program_id = character(0),
                          claim_type = character(0), polarity = character(0),
                          score = numeric(0), p_value = numeric(0),
                          padj = numeric(0), entity_is_de = logical(0),
                          provenance = character(0), stringsAsFactors = FALSE))
    }
    out <- do.call(rbind, rows)
    out$padj <- stats::p.adjust(out$p_value, method = "BH")
    out <- out[out$padj <= alpha, , drop = FALSE]
    if (!nrow(out)) {
        out$score <- numeric(0)
        return(out[, c("entity", "program_id", "claim_type", "polarity", "score",
                       "p_value", "padj", "entity_is_de", "provenance"), drop = FALSE])
    }
    out$score <- -log10(pmax(out$padj, .Machine$double.xmin))
    out <- out[order(out$padj, out$p_value, out$entity), , drop = FALSE]
    rownames(out) <- NULL
    out
}

#' Combine candidate claims from multiple generators
#'
#' Generators are a named list of data.frames or functions
#' `function(programs, question)` returning data.frames with `entity`,
#' `program_id`, `claim_type` and `polarity` (and optional score/provenance).
#' Rows are merged by
#' `(question id/contrast, claim_type, entity, program_id, polarity, system
#' fields)`; opposite polarities remain distinct claims.  `de_genes` is used
#' for `entity_is_de`; it is never inferred from `names(signed)`.
#'
#' @param generators Named list of generator functions or data.frames.
#' @param programs Optional `claimProgramSet`; when supplied every candidate
#'   `program_id` must exist in it.
#' @param question Optional `claimQuestion`.
#' @param de_genes Optional DE gene vector.
#' @param ... Ignored.
#' @return A `claimSet` data.frame with deterministic `claim_id`, `generator`
#'   (list column) and `provenance` (list column).
#' @export
claim_candidates <- function(generators, programs = NULL, question = NULL,
                             de_genes = NULL, ...) {
    if (is.null(generators) || !is.list(generators) || !length(generators))
        stop("`generators` must be a non-empty named list.", call. = FALSE)
    if (is.null(names(generators)) || any(!nzchar(names(generators))))
        names(generators) <- paste0("gen_", seq_along(generators))
    q_sys <- list(species = NA_character_, cell_line = NA_character_,
                  tissue = NA_character_, condition = NA_character_)
    q_aliases <- NULL
    if (inherits(question, "claimQuestion")) {
        q_sys <- list(species = question$species, cell_line = question$cell_line,
                      tissue = question$tissue, condition = question$condition)
        q_aliases <- question$aliases
    } else if (is.list(question)) {
        for (f in .claim_system_fields)
            if (!is.null(question[[f]])) q_sys[[f]] <- .claim_chr(question[[f]])
        q_aliases <- .claim_normalize_aliases(question$aliases)
    }
    de_key <- if (!is.null(de_genes)) toupper(trimws(as.character(de_genes))) else character(0)
    frames <- list()
    for (gname in names(generators)) {
        gen <- generators[[gname]]
        df <- if (is.function(gen)) gen(programs = programs, question = question) else gen
        if (!is.data.frame(df))
            stop("Generator '", gname, "' did not return a data.frame.", call. = FALSE)
        if (!nrow(df)) next
        need <- c("entity", "program_id", "claim_type", "polarity")
        miss <- setdiff(need, names(df))
        if (length(miss))
            stop("Generator '", gname, "' output is missing: ",
                 paste(miss, collapse = ", "), call. = FALSE)
        n <- nrow(df)
        df$entity <- .claim_chr_vec(df$entity, n)
        df$program_id <- .claim_chr_vec(df$program_id, n)
        df$claim_type <- .claim_chr_vec(df$claim_type, n)
        df$polarity <- .claim_chr_vec(df$polarity, n)
        if (anyNA(df$entity) || anyNA(df$program_id))
            stop("Generator '", gname, "' produced empty entity/program_id.", call. = FALSE)
        if (length(setdiff(unique(df$claim_type), .claim_claim_types)))
            stop("Generator '", gname, "' produced unknown claim_type.", call. = FALSE)
        if (length(setdiff(unique(df$polarity), .claim_polarities)))
            stop("Generator '", gname, "' produced unknown polarity.", call. = FALSE)
        for (f in .claim_system_fields) {
            v <- if (f %in% names(df)) .claim_chr_vec(df[[f]], n) else rep(NA_character_, n)
            fill <- !is.na(q_sys[[f]])
            v[is.na(v) & fill] <- q_sys[[f]]
            df[[f]] <- v
        }
        df$entity <- vapply(df$entity, function(e) .claim_canonical_entity(e, q_aliases),
                            character(1))
        eid <- if ("entity_is_de" %in% names(df)) as.logical(df$entity_is_de) else
            rep(NA, n)
        if (!"entity_is_de" %in% names(df)) eid <- rep(NA, n)
        if (any(is.na(eid))) {
            computed <- toupper(trimws(df$entity)) %in% de_key
            if (is.null(de_genes)) computed[is.na(eid)] <- FALSE
            eid[is.na(eid)] <- computed[is.na(eid)]
        }
        df$entity_is_de <- as.logical(eid)
        df$score <- if ("score" %in% names(df)) suppressWarnings(as.numeric(df$score)) else NA_real_
        prov <- if ("provenance" %in% names(df)) {
            v <- df$provenance
            if (is.list(v)) vapply(v, function(z) paste(as.character(z), collapse = ";"), character(1))
            else as.character(v)
        } else rep("", n)
        prov[is.na(prov)] <- ""
        df$generator <- rep(gname, n)
        df$provenance <- prov
        frames[[length(frames) + 1L]] <- df[, c("entity", "program_id", "claim_type",
                                                "polarity", .claim_system_fields,
                                                "entity_is_de", "score",
                                                "generator", "provenance"),
                                            drop = FALSE]
    }
    if (!length(frames))
        stop("All generators returned empty output.", call. = FALSE)
    all <- do.call(rbind, frames)
    if (!is.null(programs)) {
        if (!is.data.frame(programs) || !"program_id" %in% names(programs))
            stop("`programs` must have `program_id`.", call. = FALSE)
        if (!all(all$program_id %in% programs$program_id))
            stop("Some candidates reference program_id values absent from `programs`.",
                 call. = FALSE)
    }
    qid <- if (inherits(question, "claimQuestion")) question$id %||% question$contrast %||% ""
        else if (is.list(question)) question$id %||% question$contrast %||% "" else ""
    key_cols <- c("claim_type", "entity", "program_id", "polarity", .claim_system_fields)
    sys_chr <- lapply(all[.claim_system_fields], function(v) ifelse(is.na(v), "<NA>", v))
    key <- do.call(paste, c(list(qid), all[c("claim_type", "entity", "program_id", "polarity")],
                            sys_chr, sep = "\u001e"))
    split_idx <- split(seq_len(nrow(all)), key)
    out_rows <- lapply(names(split_idx), function(k) {
        ii <- split_idx[[k]]
        first <- all[ii[1], , drop = FALSE]
        gens <- unique(as.character(all$generator[ii]))
        provs <- unique(as.character(all$provenance[ii]))
        first$generator <- paste(gens, collapse = "|")
        first$provenance <- paste(provs, collapse = "|")
        if (all(is.na(all$score[ii]))) first$score <- NA_real_
        else first$score <- max(abs(all$score[ii]), na.rm = TRUE)
        first
    })
    out <- do.call(rbind, out_rows)
    out$claim_id <- vapply(seq_len(nrow(out)), function(i) {
        .claim_make_id(question, out$claim_type[i], out$entity[i], out$program_id[i],
                       out$polarity[i],
                       stats::setNames(lapply(.claim_system_fields, function(f) out[[f]][i]),
                                       .claim_system_fields))
    }, character(1))
    out <- out[, c("claim_id", "claim_type", "entity", "program_id", "polarity",
                   .claim_system_fields, "entity_is_de", "score",
                   "generator", "provenance"), drop = FALSE]
    out <- out[order(out$entity, out$program_id, out$claim_type, out$polarity), ,
               drop = FALSE]
    rownames(out) <- NULL
    out$generator <- I(strsplit(as.character(out$generator), "|", fixed = TRUE))
    out$provenance <- I(strsplit(as.character(out$provenance), "|", fixed = TRUE))
    class(out) <- c("claimSet", "data.frame")
    out
}

#' @rdname claim_candidates
#' @export
print.claimSet <- function(x, n = 20L, ...) {
    cat("<claim set>\n")
    cat("  candidates: ", nrow(x), "\n", sep = "")
    if (nrow(x)) {
        print(utils::head(as.data.frame(x)[, c("claim_id", "entity", "claim_type",
                                               "program_id", "polarity",
                                               "entity_is_de")], n),
              row.names = FALSE)
    }
    invisible(x)
}

#' Declare an evidence adapter
#'
#' An adapter function is called for each claim as
#' `fun(entity, program_members, question, program_id, ...)` and returns a
#' data.frame of evidence rows.  Errors are converted into typed `failed`
#' rows by [claim_collect()], never silently dropped.
#'
#' @param name Adapter name (used as `source` and in failed witness ids).
#' @param fun Function(entity, program_members, question, program_id, ...).
#' @param evidence_kind Evidence kind declared for this adapter's records and
#'   for its failure rows.
#' @param method Optional method label.
#' @return A `claimAdapter` object.
#' @export
claim_adapter <- function(name, fun, evidence_kind, method = NULL) {
    name <- .claim_chr(name)
    if (is.na(name)) stop("`name` must be a non-empty string.", call. = FALSE)
    if (!is.function(fun)) stop("`fun` must be a function.", call. = FALSE)
    if (length(evidence_kind) != 1L || !evidence_kind %in% .claim_evidence_kinds)
        stop("`evidence_kind` must be one of: ",
             paste(.claim_evidence_kinds, collapse = ", "), call. = FALSE)
    structure(list(name = name, fun = fun, evidence_kind = evidence_kind,
                   method = .claim_chr(method)), class = "claimAdapter")
}

#' Wrap an existing evidence ledger as an adapter
#'
#' @param ledger A data.frame accepted by [claim_evidence()].
#' @param name Adapter name; default `"table"`.
#' @param evidence_kind Evidence kind declared for failure rows; if `NULL` the
#'   single kind present in `ledger` is used (or `"perturb_necessity"` when
#'   multiple kinds are present).
#' @return A `claimAdapter`.
#' @export
claim_adapter_table <- function(ledger, name = "table", evidence_kind = NULL) {
    led <- claim_evidence(ledger)
    kinds <- unique(led$evidence_kind)
    if (is.null(evidence_kind)) {
        evidence_kind <- if (length(kinds) == 1L) kinds else
            if ("perturb_necessity" %in% kinds) "perturb_necessity" else kinds[1]
    }
    fun <- function(entity, program_members, question, program_id, ...) {
        q_alias <- if (inherits(question, "claimQuestion")) question$aliases else NULL
        key <- .claim_entity_key(entity, q_alias)
        led_key <- if (nrow(led)) unname(vapply(led$entity, .claim_entity_key,
                                                character(1), aliases = q_alias)) else character(0)
        led[!is.na(led_key) & led_key == key & led$program_id == program_id, , drop = FALSE]
    }
    claim_adapter(name, fun, evidence_kind, method = "table")
}

#' Turn a regulator-to-target set table into a binding/direct-target adapter
#'
#' Each row of `sets` is one `entity`-`gene` pair (a curated binding or target
#' table such as ChIP-defined sets).  For a claim's entity and program members it
#' tests whether the entity's targets are over-represented among the program's
#' members; a significant overlap becomes one evidence row of `evidence_kind`
#' (default `"direct_target"`, level B) whose witness is the set identifier.
#'
#' A missing set for the entity is reported as `status = "no_data"` rather than
#' as silence: "we have no binding table for this factor" is different from "we
#' looked and found nothing".  `effect` is taken verbatim (default `"binds"`),
#' because a binding table cannot say what the factor does; asking for
#' activation/repression from it would fabricate a direction.
#'
#' @param name Adapter name (used as `source`).
#' @param sets data.frame with `entity` and `gene` columns; an optional `set_id`
#'   column becomes the witness id, otherwise `paste0("set:", entity)` is used.
#' @param evidence_kind One of the ledger evidence kinds; default
#'   `"direct_target"`.
#' @param method Optional method label (e.g. `"ChIP-seq"`).
#' @param min_overlap Minimum overlapping genes required to test (default 5).
#' @param alpha Significance cutoff on the overlap p-value (default 0.05).
#' @param effect Effect label recorded on a significant overlap (default
#'   `"binds"`).  Use `"activates"`/`"represses"` only when the set carries a
#'   mode of regulation.
#' @param universe Optional background gene vector.  When `NULL` the background
#'   is every gene appearing in `sets` plus the program members -- a minimal,
#'   conservative background that is reported in `notes`/`provenance`.  For a
#'   real analysis pass the measured gene universe explicitly.
#' @return A `claimAdapter` object.
#' @export
claim_adapter_sets <- function(name, sets, evidence_kind = "direct_target",
                               method = NULL, min_overlap = 5L, alpha = 0.05,
                               effect = "binds", universe = NULL) {
    sets <- as.data.frame(sets, stringsAsFactors = FALSE)
    if (!all(c("entity", "gene") %in% names(sets)))
        stop("`sets` must have `entity` and `gene` columns.", call. = FALSE)
    sets$entity <- trimws(as.character(sets$entity))
    sets$gene <- trimws(as.character(sets$gene))
    sets <- sets[!is.na(sets$entity) & nzchar(sets$entity) &
                     !is.na(sets$gene) & nzchar(sets$gene), , drop = FALSE]
    sets <- sets[!duplicated(sets[, c("entity", "gene")]), , drop = FALSE]
    res_by_entity <- split(sets$gene, toupper(sets$entity))
    bg_default <- unique(sets$gene)
    set_id <- if ("set_id" %in% names(sets)) {
        stats::setNames(as.character(sets$set_id), toupper(sets$entity))
    } else NULL
    min_overlap <- as.integer(min_overlap)
    method_col <- if (is.null(method)) NA_character_ else as.character(method)[1]
    fun <- function(entity, program_members, question, program_id, ...) {
        key <- toupper(trimws(entity))
        tg <- res_by_entity[[key]]
        members <- trimws(as.character(program_members))
        members <- members[!is.na(members) & nzchar(members)]
        if (is.null(tg) || !length(tg)) {
            return(data.frame(
                entity = entity, program_id = program_id,
                evidence_kind = evidence_kind, source = name,
                dataset = NA_character_,
                witness_id = paste0("no-data:", name, ":", key),
                witness_derived = TRUE, lineage = paste0(name, ">no-set"),
                method = method_col,
                effect = "unknown", effect_size = NA_real_, p_value = NA_real_,
                significant = NA, status = "no_data", level = NA_character_,
                notes = "no target set for this entity",
                provenance = "adapter ran; entity absent from sets",
                stringsAsFactors = FALSE))
        }
        bg <- if (is.null(universe)) unique(c(bg_default, members)) else
            unique(trimws(as.character(universe)))
        bg <- bg[!is.na(bg) & nzchar(bg)]
        tg_in <- intersect(tg, bg)
        S <- length(tg_in)
        M <- length(intersect(members, bg))
        K <- length(intersect(tg_in, members))
        if (S < min_overlap || M == 0L) {
            return(data.frame(
                entity = entity, program_id = program_id,
                evidence_kind = evidence_kind, source = name,
                dataset = if (!is.null(set_id)) set_id[[key]] %||% NA_character_ else NA_character_,
                witness_id = if (!is.null(set_id)) set_id[[key]] %||% paste0("set:", key) else paste0("set:", key),
                witness_derived = is.null(set_id), lineage = paste0(name, ">", key),
                method = method_col,
                effect = "unknown", effect_size = NA_real_, p_value = NA_real_,
                significant = NA, status = "not_applicable", level = NA_character_,
                notes = paste0("target set too small to test (S=", S, ", overlap=", K, ")"),
                provenance = paste0("adapter ran; universe=", length(bg)),
                stringsAsFactors = FALSE))
        }
        p <- stats::phyper(K - 1, S, length(bg) - S, M, lower.tail = FALSE)
        data.frame(
            entity = entity, program_id = program_id,
            evidence_kind = evidence_kind, source = name,
            dataset = if (!is.null(set_id)) set_id[[key]] %||% NA_character_ else NA_character_,
            witness_id = if (!is.null(set_id)) set_id[[key]] %||% paste0("set:", key) else paste0("set:", key),
            witness_derived = is.null(set_id), lineage = paste0(name, ">", key),
            method = method_col,
            effect = if (p <= alpha) effect else "unknown",
            effect_size = K / S, p_value = p, significant = p <= alpha,
            status = "computed", level = NA_character_,
            notes = paste0("overlap=", K, "/", S, "; program=", M, "; universe=", length(bg)),
            provenance = paste0("adapter sets; alpha=", alpha),
            stringsAsFactors = FALSE)
    }
    claim_adapter(name, fun, evidence_kind, method = method)
}

#' Collect evidence from adapters for candidate claims
#'
#' Every adapter call that throws is recorded as a typed `failed` row (with
#' entity, program_id, declared evidence_kind, source, failed witness id,
#' question system fields, and the error message), then collection continues.
#'
#' @param claims A claim data.frame (or `claimSet`).
#' @param programs Optional `claimProgramSet` with `program_id` and `members`.
#' @param question Optional `claimQuestion`.
#' @param adapters Named or unnamed list of [claim_adapter()] objects.
#' @param ... Ignored.
#' @return A validated `claimEvidence` ledger.
#' @export
claim_collect <- function(claims, programs = NULL, question = NULL, adapters = list(), ...) {
    prep <- .claim_prepare_claims(claims, question = question, programs = programs,
                                  aliases = NULL)
    claims <- prep$claims
    if (is.null(adapters) || !length(adapters)) return(claim_evidence(NULL))
    adapters <- if (inherits(adapters, "claimAdapter")) list(adapters) else adapters
    bad <- !vapply(adapters, function(a) inherits(a, "claimAdapter"), logical(1))
    if (any(bad)) stop("Every adapter must be created with claim_adapter().", call. = FALSE)
    q_sys <- list(species = NA_character_, cell_line = NA_character_,
                  tissue = NA_character_, condition = NA_character_)
    if (inherits(question, "claimQuestion")) {
        q_sys <- list(species = question$species, cell_line = question$cell_line,
                      tissue = question$tissue, condition = question$condition)
    }
    frames <- list()
    for (i in seq_len(nrow(claims))) {
        members <- character(0)
        if (!is.null(programs) && is.data.frame(programs) &&
            "members" %in% names(programs)) {
            idx <- match(claims$program_id[i], programs$program_id)
            if (!is.na(idx)) members <- as.character(programs$members[[idx]])
        }
        for (ad in adapters) {
            res <- tryCatch(
                ad$fun(entity = claims$entity[i], program_members = members,
                       question = question, program_id = claims$program_id[i]),
                error = function(e) e)
            if (inherits(res, "error")) {
                frames[[length(frames) + 1L]] <- data.frame(
                    entity = claims$entity[i], program_id = claims$program_id[i],
                    evidence_kind = ad$evidence_kind, source = ad$name,
                    dataset = NA_character_,
                    witness_id = paste0("failed:", ad$name, ":", claims$claim_id[i]),
                    witness_derived = TRUE, lineage = NA_character_,
                    method = ad$method %||% NA_character_,
                    species = q_sys$species, cell_line = q_sys$cell_line,
                    tissue = q_sys$tissue, condition = q_sys$condition,
                    effect = "unknown", effect_size = NA_real_, p_value = NA_real_,
                    significant = NA, status = "failed", level = NA_character_,
                    notes = conditionMessage(res),
                    provenance = paste0("adapter error: ", conditionMessage(res)),
                    stringsAsFactors = FALSE
                )
                next
            }
            if (!is.data.frame(res)) {
                frames[[length(frames) + 1L]] <- data.frame(
                    entity = claims$entity[i], program_id = claims$program_id[i],
                    evidence_kind = ad$evidence_kind, source = ad$name,
                    dataset = NA_character_,
                    witness_id = paste0("failed:", ad$name, ":", claims$claim_id[i]),
                    witness_derived = TRUE, lineage = NA_character_,
                    method = ad$method %||% NA_character_,
                    species = q_sys$species, cell_line = q_sys$cell_line,
                    tissue = q_sys$tissue, condition = q_sys$condition,
                    effect = "unknown", effect_size = NA_real_, p_value = NA_real_,
                    significant = NA, status = "failed", level = NA_character_,
                    notes = "adapter did not return a data.frame",
                    provenance = "adapter contract violation",
                    stringsAsFactors = FALSE
                )
                next
            }
            if (!nrow(res)) next
            n <- nrow(res)
            if (!"entity" %in% names(res)) res$entity <- rep(claims$entity[i], n)
            if (!"program_id" %in% names(res)) res$program_id <- rep(claims$program_id[i], n)
            if (!"evidence_kind" %in% names(res)) res$evidence_kind <- rep(ad$evidence_kind, n)
            if (!"source" %in% names(res)) res$source <- rep(ad$name, n)
            if (!"status" %in% names(res)) res$status <- rep("computed", n)
            if (!"effect" %in% names(res)) res$effect <- rep("unknown", n)
            if (!"method" %in% names(res) && !is.na(ad$method)) res$method <- ad$method
            for (f in .claim_system_fields) {
                if (!f %in% names(res)) res[[f]] <- rep(q_sys[[f]], n)
            }
            frames[[length(frames) + 1L]] <- res
        }
    }
    bound <- .claim_bind_frames(frames)
    if (is.null(bound)) return(claim_evidence(NULL))
    claim_evidence(bound)
}

#' Evaluate mechanism claims end to end
#'
#' Convenience wrapper: optionally generate candidate claims, optionally
#' collect evidence from adapters (empty ledger otherwise), then adjudicate.
#'
#' @param programs A `claimProgramSet`.
#' @param claims Optional claim data.frame; generated from `generators` when
#'   `NULL`.
#' @param evidence Optional evidence ledger.
#' @param adapters Optional list of [claim_adapter()] objects.
#' @param question Optional `claimQuestion`.
#' @param generators Optional named list of generators (see
#'   [claim_candidates()]).
#' @param de_genes Optional DE gene vector.
#' @param min_witnesses Positive integer, default 2.
#' @param aliases Optional alias overlay.
#' @return A `claimAdjudication` object.
#' @export
claim_evaluate <- function(programs, claims = NULL, evidence = NULL,
                           adapters = list(), question = NULL, generators = NULL,
                           de_genes = NULL, min_witnesses = 2L, aliases = NULL) {
    if (is.null(claims)) {
        if (is.null(generators))
            stop("Provide `claims` or `generators`.", call. = FALSE)
        claims <- claim_candidates(generators, programs = programs,
                                   question = question, de_genes = de_genes)
    }
    if (is.null(evidence)) {
        evidence <- if (length(adapters)) {
            claim_collect(claims, programs = programs, question = question,
                          adapters = adapters)
        } else claim_evidence(NULL)
    }
    claim_adjudicate(claims, evidence, question = question, programs = programs,
                     min_witnesses = min_witnesses, aliases = aliases)
}
