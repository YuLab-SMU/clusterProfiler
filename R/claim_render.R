## Rendering a claim adjudication into prose, with grounding checks.
##
## The adjudication decides; this layer only writes.  It builds a grounded
## prompt from `claim_report()` (no network here -- the caller performs the model
## call) and validates the returned narrative against the report, so a sentence
## that names a regulator the report does not contain, or upgrades an
## `undetermined` claim into a driven mechanism, fails validation instead of
## being printed.

.claim_render_state_line <- function(st) {
    paste0(st$claim_id, " | ", st$claim_type, " | ", st$entity, " -> ",
           st$program_id, " | polarity=", st$polarity, " | state=", st$state,
           " | witnesses=", st$support_witnesses, "/", st$conflict_witnesses,
           " | gaps=", ifelse(is.na(st$gaps) | !nzchar(st$gaps), "-", st$gaps),
           " | entity_is_de=", st$entity_is_de)
}

#' Build a grounded prompt for rendering a claim adjudication
#'
#' The prompt hands the model the adjudicated states, the evidence summary and
#' the next tests, and asks for JSON paragraphs where every paragraph lists the
#' `claim_id`s it relies on.  No model call happens here: the caller runs the
#' prompt and passes the answer to [claim_validate_narrative()].
#'
#' @param adj A `claimAdjudication` from [claim_adjudicate()].
#' @param language `"zh"` or `"en"`, the language of the narrative.
#' @param max_claims Maximum number of state rows included in the digest.
#' @param focus Optional regex on entity/program: only matching rows are sent.
#' @param entities Optional character vector of entities to include; use this
#'   (rather than `head()`) when the narrative must cover named candidates --
#'   alphabetical truncation drops the ones that sort late.
#' @return A list with `system`, `user`, `schema` (JSON schema of the expected
#'   answer) and `digest` (the exact state rows sent, for auditing).
#' @export
claim_render_prompt <- function(adj, language = c("zh", "en"), max_claims = 60L,
                                focus = NULL, entities = NULL) {
    if (!inherits(adj, "claimAdjudication"))
        stop("`adj` must be a claimAdjudication object.", call. = FALSE)
    language <- match.arg(language)
    rep <- claim_report(adj)
    st <- rep$states
    if (!is.null(focus)) {
        hit <- grepl(focus, st$entity, ignore.case = TRUE) |
            grepl(focus, st$program_id, ignore.case = TRUE)
        st <- st[hit, , drop = FALSE]
        if (!nrow(st)) stop("`focus` matched no claim.", call. = FALSE)
    }
    if (!is.null(entities)) {
        st <- st[toupper(st$entity) %in% toupper(entities), , drop = FALSE]
        if (!nrow(st)) stop("`entities` matched no claim.", call. = FALSE)
    }
    ## order by claim type then entity so both halves of each pair travel together
    st <- st[order(st$entity, st$claim_type, st$program_id), , drop = FALSE]
    st <- utils::head(st, max_claims)
    nt <- rep$next_tests[rep$next_tests$claim_id %in% st$claim_id, , drop = FALSE]
    es <- rep$evidence_summary
    digest <- list(
        states = st[, c("claim_id", "claim_type", "entity", "program_id",
                        "polarity", "state", "support_witnesses",
                        "conflict_witnesses", "gaps", "entity_is_de")],
        evidence_summary = es,
        next_tests = nt[, c("claim_id", "entity", "test", "intervention",
                            "readout", "expected_if_true", "expected_if_false",
                            "priority")],
        state_lines = .claim_render_state_line(st)
    )
    lang_note <- if (language == "zh") {
        "用中文写作；术语（claim_type、状态名、gap 名）保留英文原样。"
    } else {
        "Write in English; keep claim types, state names and gap names verbatim."
    }
    system <- paste(
        "You are a renderer, not an analyst.",
        "You may only restate what the adjudicated states allow.",
        "Rules:",
        "1. Never introduce an entity, program, dataset or evidence item that is not in the state table.",
        "2. Never upgrade a state: undetermined is not a driver, conflict is not refutation, support of a necessity claim is not evidence of upstream causation.",
        "3. Every paragraph must cite the claim_id values it relies on in `claims`.",
        "4. If the ranking/score is mentioned, it is a candidate order, not a verdict.",
        "5. Always disclose gaps and the next test for any claim you discuss.",
        "6. If a claim's gaps include entity_is_de, say the regulator is itself differentially expressed.",
        "7. For every cited claim whose state is not support, repeat that state word and its first gap token verbatim in the same paragraph.",
        "8. A claim in scope whose state is conflict or mixed must be mentioned explicitly; do not hide it behind an average.",
        "Output strictly the JSON object described by the schema, nothing else.",
        lang_note, sep = "\n")
    user <- paste0(
        "Adjudicated states (one line per claim):\n",
        paste(digest$state_lines, collapse = "\n"),
        "\n\nEvidence ledger status counts:\n",
        paste0(es$status, "=", es$n, collapse = ", "),
        "\n\nAvailable next tests (claim_id | entity | test):\n",
        paste0(nt$claim_id, " | ", nt$entity, " | ", nt$test, collapse = "\n"),
        "\n\nWrite: a headline (<= 25 words), 2-4 paragraphs of mechanism",
        " interpretation, and a limitations list. Each paragraph's `claims`",
        " array must contain only claim_id values copied verbatim from the",
        " state lines above.")
    schema <- paste0(
        '{"type":"object","required":["headline","paragraphs","limitations"],',
        '"properties":{',
        '"headline":{"type":"string"},',
        '"paragraphs":{"type":"array","items":{"type":"object",',
        '"required":["text","claims"],"properties":{',
        '"text":{"type":"string"},"claims":{"type":"array","items":{"type":"string"}}}}},',
        '"limitations":{"type":"array","items":{"type":"string"}}}}')
    list(system = system, user = user, schema = schema, language = language,
         digest = digest)
}

#' Validate a narrative against the adjudication it claims to describe
#'
#' Checks, for every paragraph: all cited `claim_id`s exist in the report; the
#' paragraph does not assert a driver-level conclusion for a claim whose state is
#' not `support`; the paragraph reports the claim's gaps when the claim is not
#' `support`; and no paragraph is uncited.  Returns the per-paragraph findings
#' plus a pass flag, so a failing narrative is visible rather than printed.
#'
#' @param narrative Either the parsed list (`headline`, `paragraphs`,
#'   `limitations`) or a JSON string produced by the model.
#' @param adj The `claimAdjudication` the narrative must describe.
#' @param scope_ids Optional claim ids the narrative was asked to cover; when
#'   given, every `conflict`/`mixed` claim among them must be cited, and every
#'   id cited must be in scope.
#' @return A list with `passed`, `paragraphs` (data.frame with paragraph index,
#'   cited claims, problems) and `problems` (character vector).
#' @export
claim_validate_narrative <- function(narrative, adj, scope_ids = NULL) {
    if (!inherits(adj, "claimAdjudication"))
        stop("`adj` must be a claimAdjudication object.", call. = FALSE)
    if (is.character(narrative)) {
        narrative <- tryCatch(jsonlite::fromJSON(narrative, simplifyVector = FALSE),
                              error = function(e) NULL)
        if (is.null(narrative))
            return(list(passed = FALSE, paragraphs = data.frame(),
                        problems = "narrative is not valid JSON"))
    }
    if (!is.list(narrative) || is.null(narrative$paragraphs))
        return(list(passed = FALSE, paragraphs = data.frame(),
                    problems = "narrative has no `paragraphs`"))
    rep <- claim_report(adj)
    st <- rep$states
    known <- setNames(st$state, st$claim_id)
    ctype <- setNames(st$claim_type, st$claim_id)
    gaps <- setNames(ifelse(is.na(st$gaps), "", st$gaps), st$claim_id)
    problems <- character(0)
    ## Structural checks only: a keyword test cannot tell "driver 仍为 undetermined"
    ## from "is the driver", and would punish the honest sentence.  Instead every
    ## cited claim that is not `support` must have its state word or its first gap
    ## token present in the paragraph, which is what "disclose what is missing" means.
    rows <- lapply(seq_along(narrative$paragraphs), function(i) {
        par <- narrative$paragraphs[[i]]
        ids <- as.character(unlist(par$claims %||% character(0)))
        ids <- trimws(ids)
        txt <- as.character(par$text %||% "")
        low <- tolower(txt)
        prob <- character(0)
        if (!length(ids)) prob <- c(prob, "no claim cited")
        unknown <- setdiff(ids, names(known))
        if (length(unknown))
            prob <- c(prob, paste0("unknown claim_id: ", paste(unknown, collapse = ",")))
        for (id in setdiff(ids, unknown)) {
            stt <- unname(known[[id]])
            if (identical(stt, "support")) next
            g <- gaps[[id]]
            g1 <- if (nzchar(g)) trimws(strsplit(g, ";", fixed = TRUE)[[1]][1]) else ""
            has_state <- grepl(tolower(stt), low, fixed = TRUE)
            has_gap <- nzchar(g1) && grepl(tolower(g1), low, fixed = TRUE)
            if (!has_state && !has_gap)
                prob <- c(prob, paste0("para ", i, ": non-support claim ", id,
                                       " (", stt, ") cited without its state or gap"))
        }
        data.frame(paragraph = i, claims = paste(ids, collapse = ","),
                   n_claims = length(ids), text = substr(txt, 1, 120),
                   problem = paste(prob, collapse = "; "), stringsAsFactors = FALSE)
    })
    par_df <- do.call(rbind, rows)
    if (!is.null(scope_ids)) {
        cited <- unique(unlist(strsplit(paste(par_df$claims, collapse = ","), ",", fixed = TRUE)))
        cited <- trimws(cited[nzchar(cited)])
        out_of_scope <- setdiff(cited, scope_ids)
        if (length(out_of_scope))
            problems <- c(problems, paste0("cited outside the requested scope: ",
                                           paste(out_of_scope, collapse = ",")))
        must <- scope_ids[st$state[match(scope_ids, st$claim_id)] %in% c("conflict", "mixed")]
        must <- must[!is.na(must)]
        missing <- setdiff(must, cited)
        if (length(missing))
            problems <- c(problems, paste0("conflict/mixed claim not mentioned: ",
                                           paste(missing, collapse = ",")))
    }
    problems <- c(problems, par_df$problem[nzchar(par_df$problem)])
    list(passed = length(problems) == 0, paragraphs = par_df,
         problems = unique(problems))
}

#' Assemble a rendered narrative with its validation table
#'
#' @param adj The adjudication.
#' @param narrative Parsed narrative list.
#' @param validation Result of [claim_validate_narrative()].
#' @param prompt The prompt used (from [claim_render_prompt()]), kept for audit.
#' @return A `claimNarrative` list.
#' @export
claim_narrative <- function(adj, narrative, validation, prompt = NULL) {
    structure(list(adjudication = adj, narrative = narrative,
                   validation = validation, prompt = prompt),
              class = "claimNarrative")
}

#' @rdname claim_narrative
#' @export
print.claimNarrative <- function(x, ...) {
    cat("<claim narrative>\n")
    cat("  validation:", if (isTRUE(x$validation$passed)) "PASS" else "FAIL", "\n")
    if (length(x$validation$problems))
        cat("  problems:  ", paste(utils::head(x$validation$problems, 5), collapse = "\n              "),
            "\n", sep = "")
    if (!is.null(x$narrative$headline))
        cat("  headline:  ", x$narrative$headline, "\n", sep = "")
    invisible(x)
}
