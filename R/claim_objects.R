## Claims-first mechanism interpretation: questions, programs and the evidence ledger.
##
## The old mechanism chain (evidence -> adjudicate -> pathway_evidence) represents
## every relation with one flat verdict.  This module starts from typed claims:
## a claim says which kind of relation is asserted (driver, necessity, binding,
## ...), on which entity and program, with which polarity and in which system.
## Evidence is typed too; only an evidence kind compatible with the claim type
## can count, and independence is counted by witness (primary experiment/study),
## not by tool or database name.  See dev_docs/mechanism-claims/plan.md.

.claim_chr <- function(x) {
    if (is.null(x) || length(x) == 0) return(NA_character_)
    x <- x[1]
    if (is.na(x)) return(NA_character_)
    x <- trimws(as.character(x))
    if (!nzchar(x)) NA_character_ else x
}

.claim_chr_vec <- function(v, n) {
    if (is.null(v)) return(rep(NA_character_, n))
    if (is.factor(v)) v <- as.character(v)
    v <- as.character(v)
    length(v) <- n
    v <- trimws(v)
    v[!is.na(v) & !nzchar(v)] <- NA_character_
    v
}

.claim_system_fields <- c("species", "cell_line", "tissue", "condition")

.claim_claim_types <- c("driver", "binding", "regulatory_prior", "necessity",
                        "sufficiency", "specificity", "chain")
.claim_polarities <- c("activates", "represses", "binds", "unknown")
.claim_status_levels <- c("computed", "failed", "no_data", "not_tested",
                          "not_applicable")
.claim_effects <- c("activates", "represses", "binds", "no_binding",
                    "no_effect", "unknown", "mixed")

.claim_spec_kinds <- c("epistasis", "rescue", "isoform_specificity",
                       "temporal_order", "direct_target")

.claim_stat_kinds <- c("perturb_necessity", "perturb_sufficiency", "epistasis",
                       "rescue", "isoform_specificity", "temporal_order",
                       "chemical_perturbation", "fitness_dependency", "expression",
                       "association", "literature")

.claim_level_map <- c(
    binding = "B", curated_target = "B", perturb_necessity = "A",
    perturb_sufficiency = "A", epistasis = "A", rescue = "A",
    isoform_specificity = "A", temporal_order = "A", direct_target = "B",
    chain = "B", expression = "C", association = "C", literature = "C",
    fitness_dependency = "A", chemical_perturbation = "A"
)
.claim_evidence_kinds <- names(.claim_level_map)

.claim_evidence_cols <- c("evidence_id", "entity", "program_id", "evidence_kind",
                          "source", "dataset", "witness_id", "witness_derived",
                          "lineage", "method", "species", "cell_line", "tissue",
                          "condition", "effect", "effect_size", "p_value",
                          "significant", "status", "level", "notes", "provenance")

.claim_claim_cols <- c("claim_id", "claim_type", "entity", "program_id",
                       "polarity", "species", "cell_line", "tissue", "condition",
                       "entity_is_de")

.claim_allowed_kinds <- function(claim_type) {
    switch(claim_type,
        binding = "binding",
        regulatory_prior = "curated_target",
        necessity = "perturb_necessity",
        sufficiency = "perturb_sufficiency",
        specificity = .claim_spec_kinds,
        chain = "chain",
        driver = c("perturb_necessity", .claim_spec_kinds, "chain"),
        character(0))
}

.claim_normalize_aliases <- function(aliases) {
    if (is.null(aliases) || length(aliases) == 0) return(NULL)
    if (is.data.frame(aliases)) {
        if (!all(c("alias", "entity") %in% names(aliases)))
            stop("`aliases` data.frame must have `alias` and `entity` columns.",
                 call. = FALSE)
        vals <- stats::setNames(as.character(aliases$entity), as.character(aliases$alias))
    } else {
        vals <- aliases
        if (is.list(vals)) vals <- unlist(vals, use.names = TRUE)
        if (is.null(names(vals)))
            stop("`aliases` must be a named vector (alias = canonical entity).",
                 call. = FALSE)
    }
    nm <- names(vals)
    if (length(nm) != length(vals) || any(!nzchar(trimws(nm))))
        stop("`aliases` names must be non-empty.", call. = FALSE)
    nm <- toupper(trimws(nm))
    vals <- trimws(as.character(vals))
    keep <- nzchar(nm) & !is.na(vals) & nzchar(vals)
    if (!any(keep)) return(NULL)
    stats::setNames(vals[keep], nm[keep])
}

.claim_merge_aliases <- function(q_aliases, arg_aliases) {
    q <- .claim_normalize_aliases(q_aliases)
    a <- .claim_normalize_aliases(arg_aliases)
    if (is.null(q)) return(a)
    if (is.null(a)) return(q)
    out <- q
    out[names(a)] <- a
    out
}

.claim_canonical_entity <- function(entity, aliases) {
    x <- .claim_chr(entity)
    if (is.na(x)) return(NA_character_)
    if (!is.null(aliases) && length(aliases)) {
        key <- toupper(x)
        if (key %in% names(aliases)) return(aliases[[key]])
    }
    x
}

.claim_entity_key <- function(entity, aliases) {
    x <- .claim_canonical_entity(entity, aliases)
    if (is.na(x)) NA_character_ else toupper(trimws(x))
}

.claim_system_match <- function(claim, evidence, fields = .claim_system_fields) {
    foreign <- FALSE
    unknown <- FALSE
    for (f in fields) {
        cv <- .claim_chr(claim[[f]])
        ev <- .claim_chr(evidence[[f]])
        if (is.na(cv)) next
        if (is.na(ev)) {
            unknown <- TRUE
            next
        }
        if (!identical(tolower(cv), tolower(ev))) foreign <- TRUE
    }
    if (foreign) "foreign" else if (unknown) "unknown" else "in_system"
}

.claim_gap_string <- function(gaps) {
    gaps <- unique(as.character(gaps[!is.na(gaps) & nzchar(as.character(gaps))]))
    paste(sort(gaps), collapse = ";")
}

.claim_relation <- function(polarity, effect, significant, evidence_kind) {
    if (identical(polarity, "unknown"))
        return(list(rel = "indeterminate", gap = "polarity_unspecified"))
    is_stat <- evidence_kind %in% .claim_stat_kinds
    if (is_stat) {
        if (is.na(significant) || !isTRUE(significant)) {
            if (identical(significant, FALSE))
                return(list(rel = "indeterminate", gap = "not_significant"))
            return(list(rel = "indeterminate", gap = "indeterminate_effect"))
        }
        if (!effect %in% c("activates", "represses"))
            return(list(rel = "indeterminate", gap = "indeterminate_effect"))
    } else {
        if (identical(significant, FALSE))
            return(list(rel = "oppose", gap = NA_character_))
        if (!effect %in% c("activates", "represses", "binds", "no_binding"))
            return(list(rel = "indeterminate", gap = "indeterminate_effect"))
    }
    if (identical(polarity, "activates")) {
        if (identical(effect, "activates")) return(list(rel = "support", gap = NA_character_))
        if (identical(effect, "represses")) return(list(rel = "oppose", gap = NA_character_))
    } else if (identical(polarity, "represses")) {
        if (identical(effect, "represses")) return(list(rel = "support", gap = NA_character_))
        if (identical(effect, "activates")) return(list(rel = "oppose", gap = NA_character_))
    } else if (identical(polarity, "binds")) {
        if (identical(effect, "binds")) return(list(rel = "support", gap = NA_character_))
        if (identical(effect, "no_binding")) return(list(rel = "oppose", gap = NA_character_))
    }
    list(rel = "indeterminate", gap = "indeterminate_effect")
}

.claim_make_id <- function(question, claim_type, entity, program_id, polarity,
                           system_fields) {
    qid <- ""
    if (inherits(question, "claimQuestion")) {
        qid <- question$id %||% question$contrast %||% ""
    } else if (is.list(question)) {
        qid <- question$id %||% question$contrast %||% ""
    }
    key <- paste(c(qid, claim_type, entity, program_id, polarity,
                   unlist(system_fields, use.names = TRUE), sep = "\u001f"),
                 collapse = "\u001e")
    paste0("clm-", substr(rlang::hash(key), 1, 20))
}

.claim_empty_program_set <- function() {
    out <- data.frame(
        program_id = character(0), term = character(0), direction = character(0),
        n_members = integer(0), n_input = integer(0), n_up = integer(0),
        n_down = integer(0), support_fraction = numeric(0),
        pvalue = numeric(0), padj = numeric(0), provenance = character(0),
        stringsAsFactors = FALSE
    )
    out$members <- character(0)
    out$leading_edge <- character(0)
    out <- out[, c("program_id", "term", "direction", "n_members", "n_input",
                   "n_up", "n_down", "support_fraction", "members",
                   "leading_edge", "pvalue", "padj", "provenance")]
    out$members <- I(list())
    out$leading_edge <- I(list())
    class(out) <- c("claimProgramSet", "data.frame")
    out
}

#' Define a mechanism interpretation question
#'
#' A question carries the contrast and the system (species, cell line, tissue,
#' condition) that claims are scoped to, plus optional entity aliases.  Claim
#' system fields default from the question when candidates are generated, but
#' adjudication compares each claim's own fields.
#'
#' @param contrast Character description of the contrast.
#' @param id Optional stable question id.
#' @param species,cell_line,tissue,condition System fields; `NA` when unspecified.
#' @param aliases Optional named character vector (alias = canonical entity) or
#'   a data.frame with `alias` and `entity` columns.
#' @param note Optional free text.
#' @return A `claimQuestion` object.
#' @export
claim_question <- function(contrast = NULL, id = NULL, species = NA_character_,
                           cell_line = NA_character_, tissue = NA_character_,
                           condition = NA_character_, aliases = NULL, note = NULL) {
    qid <- .claim_chr(id)
    if (is.na(qid)) qid <- .claim_chr(contrast)
    if (is.na(qid)) qid <- "question"
    structure(list(
        id = qid,
        contrast = .claim_chr(contrast),
        species = .claim_chr(species),
        cell_line = .claim_chr(cell_line),
        tissue = .claim_chr(tissue),
        condition = .claim_chr(condition),
        aliases = .claim_normalize_aliases(aliases),
        note = .claim_chr(note)
    ), class = "claimQuestion")
}

#' @rdname claim_question
#' @export
print.claimQuestion <- function(x, ...) {
    cat("<claim question>\n")
    cat("  id:       ", x$id, "\n", sep = "")
    cat("  contrast: ", x$contrast %||% NA_character_, "\n", sep = "")
    sys <- .claim_system_label(list(species = x$species, cell_line = x$cell_line,
                                    tissue = x$tissue, condition = x$condition))
    cat("  system:   ", sys, "\n", sep = "")
    if (!is.null(x$aliases)) {
        cat("  aliases:  ", length(x$aliases), " entries\n", sep = "")
    }
    invisible(x)
}

.claim_system_label <- function(claim) {
    parts <- character(0)
    for (f in .claim_system_fields) {
        v <- .claim_chr(claim[[f]])
        if (!is.na(v)) parts <- c(parts, paste0(f, "=", v))
    }
    if (length(parts)) paste(parts, collapse = "; ") else "unspecified"
}

#' Build a program set from an enrichment result
#'
#' One row per enriched term/program.  The user's enrichment result is the
#' skeleton; thresholds and p-values are kept unchanged.  When a named `signed`
#' vector is supplied, program direction, up/down member counts and a leading
#' edge are derived from the members that can be matched to `signed`.
#'
#' @param x An `enrichResult`, `gseaResult`, or a data.frame with either
#'   `program_id`/`ID` and `term`/`Description`, plus member information in a
#'   list column `members`, or a `geneID`/`core_enrichment` string, or
#'   `Count`/`n_input` and `setSize`/`BgRatio`/`n_members`.
#' @param signed Optional named numeric vector (gene -> signed statistic).
#' @param ... Ignored.
#' @return A `claimProgramSet` data.frame.
#' @export
claim_programs <- function(x, signed = NULL, ...) {
    if (!is.null(signed)) {
        if (!is.numeric(signed) || is.null(names(signed)))
            stop("`signed` must be a named numeric vector.", call. = FALSE)
        keep <- !is.na(names(signed)) & nzchar(names(signed))
        signed <- signed[keep]
        if (anyDuplicated(names(signed))) {
            signed <- signed[order(-abs(signed))]
            signed <- signed[!duplicated(names(signed))]
        }
    }
    if (inherits(x, c("enrichResult", "gseaResult"))) {
        df <- tryCatch(as.data.frame(x), error = function(e) NULL)
        if (is.null(df)) stop("Cannot convert enrichment result to data.frame.", call. = FALSE)
        src_class <- class(x)[1]
    } else if (is.data.frame(x)) {
        df <- x
        src_class <- "data.frame"
    } else {
        stop("`x` must be an enrichResult, gseaResult or data.frame.", call. = FALSE)
    }
    n <- nrow(df)
    if (n == 0) return(.claim_empty_program_set())

    id_col <- if ("program_id" %in% names(df)) df$program_id else
        if ("ID" %in% names(df)) df$ID else
            if ("term" %in% names(df)) df$term else
                if ("Description" %in% names(df)) df$Description else NULL
    if (is.null(id_col))
        stop("Input needs a `program_id`, `ID`, `term` or `Description` column.",
             call. = FALSE)
    program_id <- .claim_chr_vec(id_col, n)
    if (anyNA(program_id))
        stop("Program identifiers cannot be empty.", call. = FALSE)
    if (anyDuplicated(program_id))
        stop("Duplicate program_id values are not allowed.", call. = FALSE)
    term <- if ("term" %in% names(df)) .claim_chr_vec(df$term, n) else
        if ("Description" %in% names(df)) .claim_chr_vec(df$Description, n) else program_id
    term[is.na(term)] <- program_id[is.na(term)]

    get_members <- function(i) {
        if ("members" %in% names(df)) {
            v <- df$members[[i]]
            if (is.null(v) || length(v) == 0) return(character(0))
            v <- trimws(as.character(v))
            return(unique(v[nzchar(v) & !is.na(v)]))
        }
        col <- if ("geneID" %in% names(df)) df$geneID else
            if ("core_enrichment" %in% names(df)) df$core_enrichment else NULL
        if (is.null(col)) return(NULL)
        v <- col[i]
        if (is.na(v) || !nzchar(as.character(v))) return(character(0))
        v <- strsplit(as.character(v), "/", fixed = TRUE)[[1]]
        v <- trimws(v)
        unique(v[nzchar(v) & !is.na(v)])
    }
    members_list <- lapply(seq_len(n), get_members)
    if (all(vapply(members_list, is.null, logical(1))))
        stop("Input needs member information: a `members` list column, `geneID`, or `core_enrichment`.",
             call. = FALSE)
    members_list <- lapply(members_list, function(v) if (is.null(v)) character(0) else v)

    parse_num <- function(col) {
        if (is.null(col)) return(rep(NA_real_, n))
        if (is.numeric(col)) return(as.numeric(col))
        v <- as.character(col)
        v <- sub("/.*$", "", v)
        suppressWarnings(as.numeric(v))
    }
    if ("n_input" %in% names(df)) n_input <- as.integer(df$n_input) else
        if ("Count" %in% names(df)) n_input <- as.integer(df$Count) else
            n_input <- vapply(members_list, length, integer(1))
    if ("n_members" %in% names(df)) n_members <- as.integer(df$n_members) else
        if ("setSize" %in% names(df)) n_members <- as.integer(df$setSize) else
            if ("BgRatio" %in% names(df)) n_members <- as.integer(parse_num(df$BgRatio)) else
                n_members <- rep(NA_integer_, n)
    n_input[is.na(n_input)] <- vapply(members_list[is.na(n_input)], length, integer(1))
    support_fraction <- ifelse(!is.na(n_members) & n_members > 0,
                               n_input / n_members, NA_real_)

    pvalue <- if ("pvalue" %in% names(df)) as.numeric(df$pvalue) else rep(NA_real_, n)
    padj <- if ("padj" %in% names(df)) as.numeric(df$padj) else
        if ("p.adjust" %in% names(df)) as.numeric(df$p.adjust) else rep(NA_real_, n)

    n_up <- integer(n); n_down <- integer(n); direction <- rep("none", n)
    leading_edge <- vector("list", n)
    for (i in seq_len(n)) {
        m <- members_list[[i]]
        if (is.null(signed) || length(m) == 0 || length(signed) == 0) {
            leading_edge[[i]] <- character(0)
            next
        }
        idx <- match(toupper(m), toupper(names(signed)))
        vals <- signed[idx]
        ok <- !is.na(vals)
        if (!any(ok)) {
            leading_edge[[i]] <- character(0)
            next
        }
        m_ok <- m[ok]; vals_ok <- vals[ok]
        n_up[i] <- sum(vals_ok > 0); n_down[i] <- sum(vals_ok < 0)
        direction[i] <- if (n_up[i] == 0 && n_down[i] == 0) "none" else
            if (n_up[i] > n_down[i]) "up" else if (n_down[i] > n_up[i]) "down" else "mixed"
        keep <- if (direction[i] == "up") vals_ok > 0 else
            if (direction[i] == "down") vals_ok < 0 else vals_ok != 0
        tmp <- data.frame(gene = m_ok[keep], val = vals_ok[keep], stringsAsFactors = FALSE)
        if (nrow(tmp)) {
            tmp <- tmp[order(-abs(tmp$val)), , drop = FALSE]
            leading_edge[[i]] <- tmp$gene
        } else {
            leading_edge[[i]] <- character(0)
        }
    }
    out <- data.frame(
        program_id = program_id, term = term, direction = direction,
        n_members = n_members, n_input = n_input, n_up = n_up, n_down = n_down,
        support_fraction = support_fraction, pvalue = pvalue, padj = padj,
        provenance = paste0("source_class=", src_class, ";signed=", !is.null(signed)),
        stringsAsFactors = FALSE
    )
    out$members <- I(members_list)
    out$leading_edge <- I(leading_edge)
    out <- out[, c("program_id", "term", "direction", "n_members", "n_input",
                   "n_up", "n_down", "support_fraction", "members",
                   "leading_edge", "pvalue", "padj", "provenance")]
    rownames(out) <- NULL
    class(out) <- c("claimProgramSet", "data.frame")
    out
}

#' @rdname claim_programs
#' @export
print.claimProgramSet <- function(x, n = 10L, ...) {
    cat("<claim program set>\n")
    cat("  programs: ", nrow(x), "\n", sep = "")
    show <- utils::head(as.data.frame(x)[, c("program_id", "term", "direction",
                                             "n_members", "n_input")], n)
    print(show, row.names = FALSE)
    invisible(x)
}

.claim_empty_evidence <- function() {
    out <- data.frame(
        evidence_id = character(0), entity = character(0), program_id = character(0),
        evidence_kind = character(0), source = character(0), dataset = character(0),
        witness_id = character(0), witness_derived = logical(0),
        lineage = character(0), method = character(0), species = character(0),
        cell_line = character(0), tissue = character(0), condition = character(0),
        effect = character(0), effect_size = numeric(0), p_value = numeric(0),
        significant = logical(0), status = character(0), level = character(0),
        notes = character(0), provenance = character(0),
        stringsAsFactors = FALSE
    )
    class(out) <- c("claimEvidence", "data.frame")
    out
}

#' Build and validate a claim evidence ledger
#'
#' Each row is one typed evidence record.  Only evidence whose kind is
#' compatible with a claim type can support or oppose that claim; records are
#' counted once per `witness_id` (primary experiment/study), not per source.
#' Missing `evidence_id`, `witness_id`, `level` and `witness_derived` are
#' derived deterministically; `status` distinguishes computed evidence from
#' failed, missing, untested and not-applicable records.
#'
#' @param x A data.frame (or list of data.frames) with required columns
#'   `entity`, `program_id`, `evidence_kind`, `source`, `status`. Optional
#'   columns follow the ledger contract in
#'   `dev_docs/mechanism-claims/plan.md`; extra columns are preserved.
#' @param ... Ignored.
#' @return A `claimEvidence` data.frame.
#' @export
claim_evidence <- function(x = NULL, ...) {
    if (is.null(x)) return(.claim_empty_evidence())
    if (is.list(x) && !is.data.frame(x)) {
        if (length(x) == 0) return(.claim_empty_evidence())
        if (!all(vapply(x, is.data.frame, logical(1))))
            stop("`x` must be a data.frame or a list of data.frames.", call. = FALSE)
        x <- do.call(rbind, lapply(x, function(d) as.data.frame(d, stringsAsFactors = FALSE)))
    }
    if (!is.data.frame(x)) stop("`x` must be a data.frame.", call. = FALSE)
    n <- nrow(x)
    if (n == 0) return(.claim_empty_evidence())
    req <- c("entity", "program_id", "evidence_kind", "source", "status")
    missing <- setdiff(req, names(x))
    if (length(missing))
        stop("evidence is missing required column(s): ",
             paste(missing, collapse = ", "), call. = FALSE)
    input_names <- names(x)
    extra_cols <- setdiff(input_names, .claim_evidence_cols)
    defaults <- list(
        evidence_id = rep(NA_character_, n), dataset = rep(NA_character_, n),
        witness_id = rep(NA_character_, n), witness_derived = rep(NA, n),
        lineage = rep(NA_character_, n), method = rep(NA_character_, n),
        species = rep(NA_character_, n), cell_line = rep(NA_character_, n),
        tissue = rep(NA_character_, n), condition = rep(NA_character_, n),
        effect = rep("unknown", n), effect_size = rep(NA_real_, n),
        p_value = rep(NA_real_, n), significant = rep(NA, n),
        level = rep(NA_character_, n), notes = rep(NA_character_, n),
        provenance = rep(NA_character_, n)
    )
    for (nm in names(defaults)) if (!nm %in% names(x)) x[[nm]] <- defaults[[nm]]
    char_cols <- c("evidence_id", "entity", "program_id", "evidence_kind",
                   "source", "dataset", "witness_id", "lineage", "method",
                   "species", "cell_line", "tissue", "condition", "effect",
                   "status", "level", "notes")
    for (nm in char_cols) {
        v <- x[[nm]]
        if (is.factor(v)) v <- as.character(v)
        v <- as.character(v)
        v <- trimws(v)
        v[!is.na(v) & !nzchar(v)] <- NA_character_
        x[[nm]] <- v
    }
    if (is.list(x$provenance) && !is.data.frame(x$provenance)) {
        x$provenance <- vapply(x$provenance, function(z)
            if (is.null(z)) NA_character_ else paste(as.character(z), collapse = ";"),
            character(1))
    } else {
        x$provenance <- as.character(x$provenance)
    }
    x$effect_size <- suppressWarnings(as.numeric(x$effect_size))
    x$p_value <- suppressWarnings(as.numeric(x$p_value))
    sig <- x$significant
    if (is.factor(sig)) sig <- as.character(sig)
    x$significant <- as.logical(sig)
    wd <- x$witness_derived
    if (is.factor(wd)) wd <- as.character(wd)
    x$witness_derived <- as.logical(wd)

    for (cn in c("entity", "program_id", "source"))
        if (anyNA(x[[cn]]))
            stop("Column `", cn, "` cannot be NA or empty.", call. = FALSE)
    bad_kind <- setdiff(unique(x$evidence_kind[!is.na(x$evidence_kind)]),
                        .claim_evidence_kinds)
    if (length(bad_kind))
        stop("Unknown evidence_kind: ", paste(bad_kind, collapse = ", "), call. = FALSE)
    if (anyNA(x$evidence_kind))
        stop("`evidence_kind` cannot be NA.", call. = FALSE)
    bad_status <- setdiff(unique(x$status[!is.na(x$status)]), .claim_status_levels)
    if (length(bad_status))
        stop("Unknown status: ", paste(bad_status, collapse = ", "), call. = FALSE)
    if (anyNA(x$status))
        stop("`status` cannot be NA.", call. = FALSE)
    if (anyNA(x$effect)) x$effect[is.na(x$effect)] <- "unknown"
    bad_effect <- setdiff(unique(x$effect), .claim_effects)
    if (length(bad_effect))
        stop("Unknown effect: ", paste(bad_effect, collapse = ", "), call. = FALSE)
    x$level <- unname(.claim_level_map[x$evidence_kind])

    miss_wid <- is.na(x$witness_id)
    if (any(miss_wid)) {
        use_ds <- miss_wid & !is.na(x$dataset)
        x$witness_id[use_ds] <- x$dataset[use_ds]
        use_src <- miss_wid & !use_ds
        x$witness_id[use_src] <- paste0("source:", x$source[use_src])
    }
    x$witness_derived <- miss_wid

    user_ids <- !is.na(x$evidence_id)
    if (anyDuplicated(x$evidence_id[user_ids]))
        stop("Duplicate evidence_id values are not allowed.", call. = FALSE)
    miss_id <- !user_ids
    if (any(miss_id)) {
        key_cols <- setdiff(.claim_evidence_cols,
                            c("evidence_id", "level", "witness_derived"))
        key_part <- lapply(x[miss_id, key_cols, drop = FALSE], function(v)
            ifelse(is.na(v), "<NA>", as.character(v)))
        key_vec <- do.call(paste, c(key_part, sep = "\u001f"))
        ord <- order(key_vec)
        keys_sorted <- key_vec[ord]
        occ <- stats::ave(seq_along(keys_sorted), keys_sorted, FUN = seq_along)
        ids_sorted <- sprintf("ev-%s-%03d",
                              vapply(keys_sorted, function(k) substr(rlang::hash(k), 1, 12),
                                     character(1)), as.integer(occ))
        new_ids <- character(length(key_vec))
        new_ids[ord] <- ids_sorted
        x$evidence_id[miss_id] <- new_ids
    }
    if (anyDuplicated(x$evidence_id))
        stop("Duplicate evidence_id values are not allowed.", call. = FALSE)

    keep <- c(.claim_evidence_cols, extra_cols)
    keep <- keep[keep %in% names(x)]
    out <- x[, keep, drop = FALSE]
    out <- out[order(out$evidence_id), , drop = FALSE]
    rownames(out) <- NULL
    class(out) <- c("claimEvidence", "data.frame")
    out
}

#' @rdname claim_evidence
#' @export
print.claimEvidence <- function(x, n = 10L, ...) {
    cat("<claim evidence ledger>\n")
    cat("  records: ", nrow(x), "\n", sep = "")
    if (nrow(x)) {
        st <- table(factor(x$status, levels = .claim_status_levels))
        cat("  status:  ", paste(names(st), as.integer(st), sep = "=", collapse = ", "),
            "\n", sep = "")
        print(utils::head(as.data.frame(x)[, c("evidence_id", "entity", "program_id",
                                               "evidence_kind", "source", "status",
                                               "effect")], n), row.names = FALSE)
    }
    invisible(x)
}
