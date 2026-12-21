## Claims-first adjudication: typed state machine, gaps, next tests and report.

.claim_prepare_claims <- function(claims, question = NULL, programs = NULL,
                                  aliases = NULL) {
    if (is.null(claims)) stop("`claims` is required.", call. = FALSE)
    if (!is.data.frame(claims)) {
        if (is.list(claims) && length(claims) > 0 &&
            all(vapply(claims, function(z) is.list(z) || is.data.frame(z), logical(1)))) {
            cols <- unique(unlist(lapply(claims, names)))
            claims <- as.data.frame(stats::setNames(lapply(cols, function(cn) {
                vapply(claims, function(z) {
                    v <- z[[cn]]
                    if (is.null(v) || length(v) == 0) NA_character_ else as.character(v[[1]])
                }, character(1))
            }), cols), stringsAsFactors = FALSE)
        } else {
            stop("`claims` must be a data.frame or a list of rows.", call. = FALSE)
        }
    }
    n <- nrow(claims)
    if (n == 0) stop("`claims` has no rows.", call. = FALSE)
    need <- c("claim_type", "entity", "program_id", "polarity")
    missing <- setdiff(need, names(claims))
    if (length(missing))
        stop("claims is missing required column(s): ", paste(missing, collapse = ", "),
             call. = FALSE)
    for (nm in .claim_system_fields)
        if (!nm %in% names(claims)) claims[[nm]] <- rep(NA_character_, n)
    if (!"entity_is_de" %in% names(claims)) claims$entity_is_de <- rep(FALSE, n)
    if (!"claim_id" %in% names(claims)) claims$claim_id <- rep(NA_character_, n)
    if (!"generator" %in% names(claims)) claims$generator <- rep(NA_character_, n)
    if (!"provenance" %in% names(claims)) claims$provenance <- rep(NA_character_, n)

    claims$claim_type <- trimws(as.character(claims$claim_type))
    claims$entity <- trimws(as.character(claims$entity))
    claims$program_id <- trimws(as.character(claims$program_id))
    claims$polarity <- trimws(as.character(claims$polarity))
    for (nm in .claim_system_fields) {
        v <- trimws(as.character(claims[[nm]]))
        v[!is.na(v) & !nzchar(v)] <- NA_character_
        claims[[nm]] <- v
    }
    if (anyNA(claims$entity) || any(!nzchar(claims$entity)))
        stop("`entity` cannot be NA or empty.", call. = FALSE)
    if (anyNA(claims$program_id) || any(!nzchar(claims$program_id)))
        stop("`program_id` cannot be NA or empty.", call. = FALSE)
    bad_ct <- setdiff(unique(claims$claim_type), .claim_claim_types)
    if (length(bad_ct))
        stop("Unknown claim_type: ", paste(bad_ct, collapse = ", "), call. = FALSE)
    bad_pol <- setdiff(unique(claims$polarity), .claim_polarities)
    if (length(bad_pol))
        stop("Unknown polarity: ", paste(bad_pol, collapse = ", "), call. = FALSE)
    eid <- claims$entity_is_de
    if (is.factor(eid)) eid <- as.character(eid)
    claims$entity_is_de <- as.logical(eid)
    claims$entity_is_de[is.na(claims$entity_is_de)] <- FALSE

    q_aliases <- if (inherits(question, "claimQuestion")) question$aliases else
        if (is.list(question)) question$aliases else NULL
    aliases_eff <- .claim_merge_aliases(q_aliases, aliases)
    for (nm in .claim_system_fields)
        claims[[nm]] <- .claim_chr_vec(claims[[nm]], n)

    miss <- is.na(claims$claim_id) | !nzchar(claims$claim_id)
    if (any(miss)) {
        for (i in which(miss)) {
            ent <- .claim_canonical_entity(claims$entity[i], aliases_eff)
            claims$claim_id[i] <- .claim_make_id(
                question, claims$claim_type[i], ent, claims$program_id[i],
                claims$polarity[i],
                stats::setNames(lapply(.claim_system_fields, function(f) claims[[f]][i]),
                                .claim_system_fields))
        }
    }
    if (anyDuplicated(claims$claim_id))
        stop("Duplicate claim_id values are not allowed.", call. = FALSE)

    if (!is.null(programs)) {
        if (!is.data.frame(programs) || !"program_id" %in% names(programs))
            stop("`programs` must be a data.frame with `program_id`.", call. = FALSE)
        if (!all(claims$program_id %in% programs$program_id))
            stop("Some claims reference program_id values not present in `programs`.",
                 call. = FALSE)
    }
    list(claims = claims, aliases = aliases_eff)
}

#' Adjudicate typed mechanism claims against an evidence ledger
#'
#' Typed state machine: only evidence kinds compatible with the claim type can
#' support or oppose it; only in-system computed evidence counts; hypotheses are
#' counted once per witness (`witness_id`), not per source or tool; failed/not
#' tested/not applicable records are reported as gaps rather than as absence of
#' evidence.  A `driver` claim additionally requires necessity evidence plus
#' specificity or chain evidence from distinct witnesses (default 2); binding,
#' curated prior and context evidence never support a driver claim.
#'
#' @param claims A data.frame (or list of rows) with `claim_type`, `entity`,
#'   `program_id`, `polarity`; optional `claim_id`, system fields,
#'   `entity_is_de`, `generator`, `provenance`.
#' @param evidence A `claimEvidence` data.frame or a data.frame accepted by
#'   [claim_evidence()].
#' @param question Optional `claimQuestion` (aliases/context).
#' @param programs Optional `claimProgramSet`; when supplied every claim's
#'   `program_id` must exist in it.
#' @param min_witnesses Positive integer; default 2.  Must be >= 1.
#' @param aliases Optional named alias vector overlay (wins over
#'   `question$aliases`).
#' @return A `claimAdjudication` object with `states`, `claims`, `evidence`,
#'   `question`, `parameters` and `provenance`.
#' @export
claim_adjudicate <- function(claims, evidence, question = NULL, programs = NULL,
                             min_witnesses = 2L, aliases = NULL) {
    if (length(min_witnesses) != 1L || is.na(min_witnesses) ||
        !is.numeric(min_witnesses) || min_witnesses < 1 ||
        min_witnesses != as.integer(min_witnesses))
        stop("`min_witnesses` must be a positive integer (>= 1).", call. = FALSE)
    min_witnesses <- as.integer(min_witnesses)
    prep <- .claim_prepare_claims(claims, question = question, programs = programs,
                                  aliases = aliases)
    claims <- prep$claims
    aliases_eff <- prep$aliases
    ev <- claim_evidence(evidence)
    n_claims <- nrow(claims)
    ev_key <- if (nrow(ev)) unname(vapply(ev$entity, .claim_entity_key, character(1),
                                          aliases = aliases_eff)) else character(0)

    rows <- vector("list", n_claims)
    for (i in seq_len(n_claims)) {
        ci <- claims[i, , drop = FALSE]
        ct <- ci$claim_type[1]
        pol <- ci$polarity[1]
        ent_key <- .claim_entity_key(ci$entity[1], aliases_eff)
        idx <- which(!is.na(ev_key) & ev_key == ent_key &
                         ev$program_id == ci$program_id[1])
        allowed <- .claim_allowed_kinds(ct)
        gaps <- character(0)
        if (length(idx) == 0) gaps <- c(gaps, "no_evidence")
        if (identical(pol, "unknown")) gaps <- c(gaps, "polarity_unspecified")
        if (isTRUE(ci$entity_is_de[1])) gaps <- c(gaps, "entity_is_de")

        sup_w <- character(0); con_w <- character(0)
        nec_sup_w <- character(0); spec_sup_w <- character(0)
        chain_sup_w <- character(0)
        sup_kinds <- character(0); con_kinds <- character(0)
        has_in_sys <- FALSE
        failed_compat <- 0L; untested_compat <- 0L; comp_computed_any <- FALSE
        E <- NULL
        if (length(idx) > 0) {
            E <- ev[idx, , drop = FALSE]
            comp <- E$evidence_kind %in% allowed
            computed <- E$status == "computed"
            comp_computed_any <- any(comp & computed)
            failed_compat <- sum(comp & E$status %in% c("failed", "no_data"))
            untested_compat <- sum(comp & E$status %in% c("not_tested", "not_applicable"))
            if (failed_compat > 0) {
                if (comp_computed_any) gaps <- c(gaps, "partial_failed")
                else gaps <- c(gaps, "only_failed_or_no_data")
            }
            if (untested_compat > 0 && !comp_computed_any && failed_compat == 0)
                gaps <- c(gaps, "not_computed_evidence")

            in_sys <- logical(nrow(E))
            rel <- rep("indeterminate", nrow(E))
            for (j in seq_len(nrow(E))) {
                comp_j <- comp[j]
                if (!comp_j && computed[j]) {
                    gaps <- c(gaps, "wrong_evidence_kind")
                    next
                }
                if (!comp_j || !computed[j]) next
                sm <- .claim_system_match(ci, E[j, , drop = FALSE])
                if (identical(sm, "foreign")) {
                    gaps <- c(gaps, "foreign_system_evidence")
                    next
                }
                if (identical(sm, "unknown")) {
                    gaps <- c(gaps, "unknown_system_evidence")
                    next
                }
                in_sys[j] <- TRUE
                if (identical(pol, "unknown")) next
                rr <- .claim_relation(pol, E$effect[j], E$significant[j],
                                      E$evidence_kind[j])
                rel[j] <- rr$rel
                if (!is.na(rr$gap)) gaps <- c(gaps, rr$gap)
            }
            has_in_sys <- any(in_sys)
            sup_mask <- in_sys & rel == "support"
            opp_mask <- in_sys & rel == "oppose"
            sup_w <- sort(unique(E$witness_id[sup_mask]))
            con_w <- sort(unique(E$witness_id[opp_mask]))
            sup_kinds <- sort(unique(E$evidence_kind[sup_mask]))
            con_kinds <- sort(unique(E$evidence_kind[opp_mask]))
            if (identical(ct, "driver")) {
                nec_sup_w <- sort(unique(E$witness_id[sup_mask &
                    E$evidence_kind == "perturb_necessity"]))
                spec_sup_w <- sort(unique(E$witness_id[sup_mask &
                    E$evidence_kind %in% .claim_spec_kinds]))
                chain_sup_w <- sort(unique(E$witness_id[sup_mask &
                    E$evidence_kind == "chain"]))
            }
        }

        if (identical(ct, "driver")) {
            trigger <- !identical(pol, "unknown") &&
                length(nec_sup_w) >= 1 &&
                length(union(spec_sup_w, chain_sup_w)) >= 1 &&
                length(sup_w) >= min_witnesses
            if (trigger && length(con_w) == 0) {
                state <- "support"
            } else if (trigger && length(con_w) > 0) {
                state <- "mixed"
            } else if (length(con_w) > 0) {
                state <- "conflict"
            } else if (!has_in_sys && failed_compat > 0) {
                state <- "noncomputable"
            } else {
                state <- "undetermined"
            }
            if (state %in% c("undetermined", "noncomputable") && length(idx) > 0) {
                if (!has_in_sys) {
                    if (failed_compat > 0) {
                        ## only_failed_or_no_data already recorded
                    } else if (untested_compat > 0 && !comp_computed_any) {
                        ## not_computed_evidence already recorded
                    } else if (any(comp & E$status == "computed")) {
                        ## foreign/unknown already recorded
                    } else if (any(!comp & E$status == "computed")) {
                        gaps <- c(gaps, "necessity_not_established")
                    }
                } else {
                    if (length(nec_sup_w) == 0) {
                        gaps <- c(gaps, "necessity_not_established")
                    } else if (length(spec_sup_w) + length(chain_sup_w) == 0) {
                        gaps <- c(gaps, "upstreamness_not_established")
                    } else if (length(sup_w) < min_witnesses) {
                        gaps <- c(gaps, "insufficient_independent_witnesses")
                    }
                }
            }
        } else {
            if (length(sup_w) > 0 && length(con_w) == 0) {
                state <- "support"
            } else if (length(con_w) > 0 && length(sup_w) == 0) {
                state <- "conflict"
            } else if (length(sup_w) > 0 && length(con_w) > 0) {
                state <- "mixed"
            } else if (!has_in_sys && failed_compat > 0) {
                state <- "noncomputable"
            } else {
                state <- "undetermined"
            }
        }

        rows[[i]] <- data.frame(
            claim_id = claims$claim_id[i],
            claim_type = ct,
            entity = claims$entity[i],
            program_id = claims$program_id[i],
            polarity = pol,
            state = state,
            support_witnesses = as.integer(length(sup_w)),
            conflict_witnesses = as.integer(length(con_w)),
            support_kinds = paste(sup_kinds, collapse = ";"),
            conflict_kinds = paste(con_kinds, collapse = ";"),
            gaps = .claim_gap_string(gaps),
            entity_is_de = isTRUE(claims$entity_is_de[i]),
            notes = "",
            stringsAsFactors = FALSE
        )
    }
    states <- do.call(rbind, rows)
    rownames(states) <- NULL

    ev_sort <- ev
    if (nrow(ev_sort)) {
        ev_sort <- ev_sort[order(ev_sort$evidence_id), , drop = FALSE]
    }
    ev_text <- .claim_table_text(ev_sort)
    claims_sort <- claims[order(claims$claim_id), , drop = FALSE]
    cl_text <- .claim_table_text(claims_sort)
    sha <- rlang::hash(list(evidence = ev_text, claims = cl_text,
                            min_witnesses = min_witnesses,
                            aliases = aliases_eff))
    structure(list(
        states = states,
        claims = claims,
        evidence = ev,
        question = question,
        parameters = list(min_witnesses = min_witnesses, aliases = aliases_eff),
        provenance = list(evidence_sha = sha, min_witnesses = min_witnesses,
                          n_claims = n_claims, n_evidence = nrow(ev))
    ), class = "claimAdjudication")
}

.claim_table_text <- function(df) {
    df <- as.data.frame(df, stringsAsFactors = FALSE)
    if (!nrow(df)) return("")
    cols <- sort(names(df))
    parts <- lapply(cols, function(cn) {
        v <- df[[cn]]
        if (is.list(v)) vapply(v, function(z) paste(as.character(z), collapse = "|"), character(1))
        else as.character(v)
    })
    paste(unlist(parts, use.names = FALSE), collapse = "\u001f")
}

#' @rdname claim_adjudicate
#' @export
print.claimAdjudication <- function(x, n = 20L, ...) {
    cat("<claim adjudication>\n")
    cat("  claims: ", nrow(x$states), "\n", sep = "")
    if (nrow(x$states)) {
        st <- table(factor(x$states$state,
                           levels = c("support", "conflict", "mixed",
                                      "undetermined", "noncomputable")))
        cat("  states: ", paste(names(st), as.integer(st), sep = "=", collapse = ", "),
            "\n", sep = "")
        show <- utils::head(as.data.frame(x$states)[, c("claim_id", "entity",
                                                        "claim_type", "program_id",
                                                        "state", "gaps")], n)
        print(show, row.names = FALSE)
    }
    invisible(x)
}

#' Produce falsifiable next tests for adjudicated claims
#'
#' For every state row at least one structured test is returned: intervention,
#' system, readout, and expected observations if the claim is true vs false.
#' For claims with gaps, every gap token appears literally in the `test` or
#' `rationale` text (only the first row per claim may carry all tokens).
#'
#' @param adj A `claimAdjudication` from [claim_adjudicate()].
#' @return A data.frame with columns `claim_id, entity, claim_type, program_id,
#'   priority, test, intervention, system, readout, expected_if_true,
#'   expected_if_false, rationale`.
#' @export
claim_next_tests <- function(adj) {
    if (!inherits(adj, "claimAdjudication"))
        stop("`adj` must be a claimAdjudication object.", call. = FALSE)
    st <- adj$states
    claims <- adj$claims
    out <- vector("list", nrow(st))
    for (i in seq_len(nrow(st))) {
        s <- st[i, , drop = FALSE]
        cid <- s$claim_id[1]
        crow <- claims[match(cid, claims$claim_id), , drop = FALSE]
        sys <- if (nrow(crow)) .claim_system_label(as.list(crow)) else "unspecified"
        entity <- s$entity[1]; program <- s$program_id[1]
        ct <- s$claim_type[1]; pol <- s$polarity[1]; state <- s$state[1]
        g <- strsplit(s$gaps[1] %||% "", ";", fixed = TRUE)[[1]]
        g <- trimws(g); g <- g[nzchar(g)]
        priority <- if (state %in% c("conflict", "mixed")) "high" else
            if (state == "support") "low" else "medium"
        dir_text <- if (identical(pol, "activates")) "activates" else
            if (identical(pol, "represses")) "represses" else
                if (identical(pol, "binds")) "binds" else "unknown-direction"

        if (identical(ct, "driver")) {
            test <- paste0("perturb ", entity, " in ", sys,
                           " and measure whether the ", program, " program moves")
            intervention <- paste0("CRISPR/RNAi knockdown or validated inhibitor of ",
                                   entity, " in ", sys)
            readout <- paste0("expression of the ", program, " program members")
            if ("upstreamness_not_established" %in% g) {
                test <- paste0("establish upstream specificity of ", entity,
                               " for ", program, " in ", sys)
                intervention <- paste0("epistasis/rescue or isoform-specific perturbation of ",
                                       entity, " in ", sys)
                readout <- paste0(program, " program response with and without rescue of ",
                                  entity)
            } else if ("necessity_not_established" %in% g) {
                test <- paste0("establish necessity of ", entity, " for ", program,
                               " in ", sys)
            }
            expected_if_true <- paste0("perturbing ", entity, " in ", sys,
                                       " changes the ", program, " program in the ",
                                       dir_text, " direction")
            expected_if_false <- paste0("no consistent ", dir_text,
                                        " change in the ", program, " program after perturbing ",
                                        entity, " in ", sys)
        } else if (identical(ct, "binding")) {
            test <- paste0("test occupancy of ", entity, " at ", program,
                           " regulatory loci in ", sys)
            intervention <- paste0("ChIP/CUT&RUN for ", entity, " in ", sys)
            readout <- paste0("binding enrichment at ", program, " loci")
            expected_if_true <- paste0(entity, " binds ", program, " regulatory loci in ", sys)
            expected_if_false <- paste0("no enrichment of ", entity,
                                        " at ", program, " regulatory loci in ", sys)
        } else if (identical(ct, "regulatory_prior")) {
            test <- paste0("test the recorded ", entity, " -> ", program,
                           " regulatory relation in ", sys)
            intervention <- paste0("perturb ", entity, " and measure ", program,
                                   " (reporter or perturbation assay) in ", sys)
            readout <- paste0(program, " expression/reporter output")
            expected_if_true <- paste0("the ", dir_text, " effect of ", entity,
                                       " on ", program, " is reproduced in ", sys)
            expected_if_false <- paste0("the recorded ", dir_text, " effect of ", entity,
                                        " on ", program, " is absent or opposite in ", sys)
        } else if (identical(ct, "necessity")) {
            test <- paste0("perturb ", entity, " in ", sys,
                           " and measure the ", program, " program")
            intervention <- paste0("CRISPR/RNAi knockdown or validated inhibitor of ",
                                   entity, " in ", sys)
            readout <- paste0("expression of the ", program, " program members")
            expected_if_true <- paste0("perturbing ", entity, " changes the ", program,
                                       " program in the ", dir_text, " direction in ", sys)
            expected_if_false <- paste0("no consistent ", dir_text,
                                        "-direction change in the ", program,
                                        " program after perturbing ", entity, " in ", sys)
        } else if (identical(ct, "sufficiency")) {
            test <- paste0("activate or overexpress ", entity, " in ", sys,
                           " and measure the ", program, " program")
            intervention <- paste0("overexpression or activation of ", entity, " in ", sys)
            readout <- paste0("expression of the ", program, " program members")
            expected_if_true <- paste0("activating ", entity, " changes the ", program,
                                       " program in the ", dir_text, " direction in ", sys)
            expected_if_false <- paste0("no consistent ", dir_text,
                                        "-direction change in the ", program,
                                        " program after activating ", entity, " in ", sys)
        } else if (identical(ct, "specificity")) {
            test <- paste0("test specificity/upstreamness of ", entity, " on ",
                           program, " in ", sys, " (rescue/epistasis/isoform)")
            intervention <- paste0("epistasis, rescue or isoform-specific perturbation of ",
                                   entity, " in ", sys)
            readout <- paste0("the ", program, " program response and the mediating step")
            expected_if_true <- paste0(entity, " shows a direct/upstream ", dir_text,
                                       " effect on ", program, " in ", sys)
            expected_if_false <- paste0("the ", dir_text, " effect of ", entity,
                                        " on ", program, " is not direct/upstream in ", sys)
        } else {
            test <- paste0("test the chain from ", entity, " to ", program, " in ", sys)
            intervention <- paste0("perturb ", entity, " and measure every intermediate plus ",
                                   program, " in ", sys)
            readout <- paste0("intermediate nodes and the ", program, " program")
            expected_if_true <- paste0("perturbing ", entity, " transmits the ",
                                       dir_text, " chain to ", program, " in ", sys)
            expected_if_false <- paste0("perturbing ", entity, " does not transmit the ",
                                        dir_text, " chain to ", program, " in ", sys)
        }
        gaps_text <- if (length(g)) paste0("; gaps: ", paste(g, collapse = "; ")) else ""
        rationale <- paste0("state=", state, gaps_text,
                            "; claim_type=", ct, "; polarity=", pol)
        out[[i]] <- data.frame(
            claim_id = cid, entity = entity, claim_type = ct,
            program_id = program, priority = priority, test = test,
            intervention = intervention, system = sys, readout = readout,
            expected_if_true = expected_if_true,
            expected_if_false = expected_if_false,
            rationale = rationale,
            stringsAsFactors = FALSE
        )
    }
    res <- do.call(rbind, out)
    rownames(res) <- NULL
    res
}

#' Render a structured report from a claim adjudication
#'
#' @param adj A `claimAdjudication` from [claim_adjudicate()].
#' @return A `claimReport` list with `question`, `claims`, `states`,
#'   `evidence_summary` (data.frame with `status` and `n` for all five
#'   statuses), `gaps` (data.frame `claim_id`, `gaps` matching `states`),
#'   `next_tests`, `provenance`, `evidence` and `parameters`.
#' @export
claim_report <- function(adj) {
    if (!inherits(adj, "claimAdjudication"))
        stop("`adj` must be a claimAdjudication object.", call. = FALSE)
    if (!is.data.frame(adj$evidence))
        stop("`adj$evidence` must be a data.frame ledger.", call. = FALSE)
    st <- adj$states
    tab <- table(factor(adj$evidence$status, levels = .claim_status_levels))
    es <- data.frame(status = .claim_status_levels, n = as.integer(tab),
                     stringsAsFactors = FALSE)
    nt <- claim_next_tests(adj)
    gaps <- data.frame(claim_id = st$claim_id, gaps = st$gaps,
                       stringsAsFactors = FALSE)
    structure(list(
        question = adj$question,
        claims = adj$claims,
        states = st,
        evidence_summary = es,
        gaps = gaps,
        next_tests = nt,
        provenance = adj$provenance,
        evidence = adj$evidence,
        parameters = adj$parameters
    ), class = "claimReport")
}

#' @rdname claim_report
#' @export
print.claimReport <- function(x, ...) {
    cat("<claim report>\n")
    cat("  claims: ", nrow(x$states), "\n", sep = "")
    if (nrow(x$states)) {
        st <- table(factor(x$states$state,
                           levels = c("support", "conflict", "mixed",
                                      "undetermined", "noncomputable")))
        cat("  states: ", paste(names(st), as.integer(st), sep = "=", collapse = ", "),
            "\n", sep = "")
        cat("  next tests: ", nrow(x$next_tests), "\n", sep = "")
    }
    invisible(x)
}
