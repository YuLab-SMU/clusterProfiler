## Tests for the claims-first mechanism interpretation implementation.
## Fixtures are read from the frozen evaluation directory; the implementation
## files under R/claim_*.R never reference those paths.

claims_fixture <- function(name) {
    testthat::test_path("..", "..", "dev_docs", "mechanism-claims", "fixtures", name)
}

claim_fixture_col_types <- c(
    evidence_id = "character", entity = "character", program_id = "character",
    evidence_kind = "character", source = "character", dataset = "character",
    witness_id = "character", witness_derived = "logical", lineage = "character",
    method = "character", species = "character", cell_line = "character",
    tissue = "character", condition = "character", effect = "character",
    effect_size = "numeric", p_value = "numeric", significant = "logical",
    status = "character", level = "character", notes = "character",
    provenance = "character"
)
claim_fixture_ev_cols <- names(claim_fixture_col_types)

claim_fixture_rows <- function(rows) {
    if (!length(rows)) {
        out <- lapply(claim_fixture_col_types, function(tp)
            switch(tp, numeric = numeric(0), logical = logical(0), character = character(0)))
        return(as.data.frame(out, stringsAsFactors = FALSE))
    }
    out <- lapply(names(claim_fixture_col_types), function(cn) {
        tp <- claim_fixture_col_types[[cn]]
        vapply(rows, function(r) {
            v <- r[[cn]]
            if (is.null(v) || length(v) == 0 || is.na(v[1])) {
                switch(tp, numeric = NA_real_, logical = NA, character = NA_character_)
            } else {
                switch(tp, numeric = as.numeric(v[1]), logical = as.logical(v[1]),
                       character = as.character(v[1]))
            }
        }, FUN.VALUE = switch(tp, numeric = numeric(1), logical = logical(1),
                              character = character(1)), USE.NAMES = FALSE)
    })
    names(out) <- names(claim_fixture_col_types)
    as.data.frame(out, stringsAsFactors = FALSE)
}

claim_fixture_claim <- function(cl) {
    types <- c(claim_id = "character", claim_type = "character", entity = "character",
               program_id = "character", polarity = "character", species = "character",
               cell_line = "character", tissue = "character", condition = "character",
               entity_is_de = "logical")
    out <- lapply(names(types), function(cn) {
        tp <- types[[cn]]; v <- cl[[cn]]
        if (is.null(v) || length(v) == 0 || is.na(v[1]))
            switch(tp, logical = NA, character = NA_character_)
        else switch(tp, logical = as.logical(v[1]), character = as.character(v[1]))
    })
    names(out) <- names(types)
    as.data.frame(out, stringsAsFactors = FALSE)
}

claim_fixture_gaps <- function(x) {
    if (is.null(x) || length(x) == 0) return(character(0))
    s <- strsplit(as.character(x[1]), ";", fixed = TRUE)[[1]]
    s <- trimws(s)
    sort(unique(s[nzchar(s)]))
}

test_that("all 36 frozen typed trap cases are adjudicated exactly", {
    trap <- jsonlite::fromJSON(claims_fixture("trap-cases.json"),
                               simplifyVector = FALSE)
    expect_length(trap$cases, 36)
    for (case in trap$cases) {
        cl <- claim_fixture_claim(case$claim)
        ev <- claim_fixture_rows(case$evidence)
        q <- case$question
        al <- if (is.null(q$aliases) || !length(q$aliases)) NULL else {
            v <- unlist(q$aliases); stats::setNames(as.character(v), names(v))
        }
        qq <- claim_question(id = q$id %||% case$case_id,
                             contrast = q$contrast %||% case$case_id,
                             species = q$species %||% NA_character_,
                             cell_line = q$cell_line %||% NA_character_,
                             tissue = q$tissue %||% NA_character_,
                             condition = q$condition %||% NA_character_,
                             aliases = al)
        adj <- claim_adjudicate(cl, ev, question = qq, programs = NULL,
                                min_witnesses = as.integer(case$adjudicate_params$min_witnesses %||% 2L),
                                aliases = al)
        st <- adj$states
        expect_equal(nrow(st), 1L, info = case$case_id)
        exp <- case$expected
        expect_identical(as.character(st$state[1]), as.character(exp$state), info = case$case_id)
        expect_identical(claim_fixture_gaps(st$gaps[1]),
                         sort(unique(as.character(unlist(exp$gaps)))), info = case$case_id)
        expect_identical(as.integer(st$support_witnesses[1]),
                         as.integer(exp$support_witnesses), info = case$case_id)
        expect_identical(as.integer(st$conflict_witnesses[1]),
                         as.integer(exp$conflict_witnesses), info = case$case_id)
    }
})

test_that("frozen downstream fixture: legacy A labels are not promoted to driver", {
    down <- utils::read.delim(claims_fixture("downstream-cases.tsv"),
                              stringsAsFactors = FALSE, check.names = FALSE)
    is_de <- toupper(as.character(down$entity_is_de)) == "TRUE"
    expect_equal(nrow(down), 30L)
    expect_equal(sum(is_de), 26L)
    claims <- list(); evs <- list(); k <- 0L
    for (i in seq_len(nrow(down))) {
        cs <- down$case[i]; cand <- down$candidate[i]; de <- is_de[i]
        for (ct in c("necessity", "driver")) {
            k <- k + 1L
            claims[[k]] <- data.frame(
                claim_id = paste("downstream", cs, ct, cand, sep = ":"),
                claim_type = ct, entity = cand, program_id = cs,
                polarity = "activates", species = "Homo sapiens",
                cell_line = NA_character_, tissue = NA_character_,
                condition = NA_character_, entity_is_de = de,
                stringsAsFactors = FALSE)
        }
        evs[[i]] <- data.frame(
            evidence_id = NA_character_, entity = cand, program_id = cs,
            evidence_kind = "perturb_necessity", source = "legacy-A",
            dataset = paste0("legacy-A:", cs, ":", cand),
            witness_id = paste0("legacy-A:", cs, ":", cand),
            witness_derived = FALSE, lineage = "legacy-A>43_propose_verify_summary.tsv",
            method = "legacy-A", species = "Homo sapiens",
            cell_line = NA_character_, tissue = NA_character_, condition = NA_character_,
            effect = "activates", effect_size = NA_real_, p_value = NA_real_,
            significant = TRUE, status = "computed", level = "A",
            notes = "candidate-level legacy A label; native dataset not recorded",
            provenance = "evaluation fixture", stringsAsFactors = FALSE)
    }
    adj <- claim_adjudicate(do.call(rbind, claims), do.call(rbind, evs),
                            question = NULL, programs = NULL, min_witnesses = 2L)
    st <- adj$states
    nd <- st[st$claim_type == "necessity", , drop = FALSE]
    dr <- st[st$claim_type == "driver", , drop = FALSE]
    expect_equal(sum(nd$state == "support"), 30L)
    expect_equal(sum(dr$state == "support"), 0L)
    expect_equal(sum(dr$state == "undetermined"), 30L)
    expect_true(all(grepl("upstreamness_not_established", dr$gaps)))
    dr_de <- dr[is_de[match(dr$claim_id,
                            paste("downstream", down$case, "driver", down$candidate, sep = ":"))], , drop = FALSE]
    expect_true(all(grepl("entity_is_de", dr_de$gaps)))
    expect_equal(nrow(dr_de), 26L)
})

test_that("programs, evidence defaults and validation behave as specified", {
    df <- data.frame(
        program_id = c("P1", "P2"),
        term = c("program one", "program two"),
        geneID = c("G1/G2/G3", "G4/G5"),
        Count = c(3, 2),
        BgRatio = c("10/100", "20/100"),
        pvalue = c(0.001, 0.2),
        p.adjust = c(0.01, 0.2),
        stringsAsFactors = FALSE
    )
    signed <- stats::setNames(c(2, -1, 3, 0.5, -0.5, 1, 1, 1, 1, 1), paste0("G", 1:10))
    pgs <- claim_programs(df, signed = signed)
    expect_s3_class(pgs, "claimProgramSet")
    expect_equal(pgs$direction[1], "up")
    expect_equal(pgs$n_up[1], 2L)
    expect_equal(pgs$n_down[1], 1L)
    expect_equal(pgs$support_fraction[1], 0.3)
    expect_identical(pgs$leading_edge[[1]], c("G3", "G1"))
    expect_error(claim_programs(df[rep(1, 2), ]), "Duplicate program_id")

    ev <- claim_evidence(data.frame(
        entity = c("R1", "R2", "R1"), program_id = c("P1", "P1", "P1"),
        evidence_kind = c("binding", "perturb_necessity", "perturb_necessity"),
        source = c("ENCODE", "GPSAdb", "GPSAdb"),
        dataset = c("ENCSR1", NA, NA),
        effect = c("binds", "activates", "unknown"),
        significant = c(NA, TRUE, NA),
        status = c("computed", "computed", "not_tested"),
        stringsAsFactors = FALSE))
    expect_s3_class(ev, "claimEvidence")
    expect_identical(ev$witness_id[ev$entity == "R1" & ev$evidence_kind == "binding"], "ENCSR1")
    expect_identical(ev$witness_derived[ev$entity == "R1" & ev$evidence_kind == "binding"], TRUE)
    expect_true(all(ev$witness_derived[is.na(ev$dataset)]))
    expect_identical(ev$witness_id[ev$entity == "R2"], "source:GPSAdb")
    expect_true(all(ev$level[ev$evidence_kind == "binding"] == "B"))
    expect_true(all(ev$level[ev$evidence_kind == "perturb_necessity"] == "A"))
    expect_error(claim_evidence(data.frame(entity = "R", program_id = "P",
                                           evidence_kind = "bogus", source = "s",
                                           status = "computed")), "Unknown evidence_kind")
    expect_error(claim_evidence(data.frame(entity = "R", program_id = "P",
                                           evidence_kind = "binding", source = "s",
                                           status = "bogus")), "Unknown status")
    dup <- data.frame(entity = c("R", "R"), program_id = "P",
                      evidence_kind = "binding", source = "s", status = "computed",
                      evidence_id = c("E1", "E1"))
    expect_error(claim_evidence(dup), "Duplicate evidence_id")
})

test_that("activity scoring is deterministic and ranks a matching regulator first", {
    genes <- paste0("G", 1:40)
    signed <- stats::setNames(c(rep(1.5, 6), stats::rnorm(34, 0, 0.1)), genes)
    net <- data.frame(source = rep(c("TF1", "TF2"), each = 6),
                      target = c(genes[1:6], genes[7:12]), weight = 1,
                      stringsAsFactors = FALSE)
    out <- claim_score_activity(signed, net, top = 2L, min_targets = 5L)
    expect_s3_class(out, "claimActivityScore")
    expect_equal(out$entity[1], "TF1")
    expect_equal(out$direction[1], "activates")
    expect_true(all(c("rank", "entity", "score", "r", "direction", "n_targets", "share") %in%
                        names(out)))
    out2 <- claim_score_activity(signed, net, top = 2L, min_targets = 5L)
    expect_identical(out, out2)
    bad <- rbind(net, data.frame(source = "TF1", target = genes[1], weight = -1))
    expect_error(claim_score_activity(signed, bad), "Conflicting weights")
})

test_that("activity and collection generators and candidate union behave as specified", {
    genes <- paste0("G", 1:30)
    signed <- stats::setNames(c(rep(1.2, 8), stats::rnorm(22, 0, 0.1)), genes)
    net <- data.frame(source = rep(c("TF1", "TF2"), each = 8),
                      target = c(genes[1:8], genes[9:16]), weight = 1,
                      stringsAsFactors = FALSE)
    pgs <- claim_programs(data.frame(
        program_id = c("P1", "P2"), term = c("t1", "t2"),
        members = I(list(genes[1:8], genes[9:16])),
        stringsAsFactors = FALSE))
    ga <- claim_generate_activity(pgs, signed, net, top = 2L, max_claims = 10L,
                                  de_genes = "TF1")
    expect_true(all(ga$claim_type == "driver"))
    expect_true(any(ga$entity == "TF1" & ga$program_id == "P1"))
    expect_true(all(ga$entity_is_de[ga$entity == "TF1"]))
    expect_false(any(ga$entity_is_de[ga$entity == "TF2"]))
    expect_error(claim_generate_activity(pgs, signed, net, top = 10L, max_claims = 5L),
                 "max_claims")

    sets <- data.frame(entity = rep(c("TF1", "TF2"), each = 8),
                       gene = c(genes[1:8], genes[9:16]), stringsAsFactors = FALSE)
    gc <- claim_generate_collection(pgs, sets, signed = signed, universe = genes,
                                    alpha = 0.5, min_size = 5L, de_genes = genes[1:2])
    expect_true(nrow(gc) >= 2L)
    expect_true(all(c("entity", "program_id", "claim_type", "polarity", "score") %in% names(gc)))
    expect_true(any(gc$entity == "TF1" & gc$program_id == "P1"))

    q <- claim_question(id = "Q1", contrast = "contrast", species = "Homo sapiens",
                        cell_line = "MCF-7", aliases = c(HIF2A = "EPAS1"))
    g1 <- function(programs, question) data.frame(
        entity = c("HIF2A", "R1"), program_id = "P1",
        claim_type = "driver", polarity = c("activates", "represses"),
        stringsAsFactors = FALSE)
    g2 <- function(programs, question) data.frame(
        entity = c("EPAS1"), program_id = "P1",
        claim_type = "driver", polarity = "activates",
        stringsAsFactors = FALSE)
    cs <- claim_candidates(list(g1 = g1, g2 = g2), programs = pgs, question = q,
                           de_genes = c("EPAS1"))
    expect_s3_class(cs, "claimSet")
    expect_equal(nrow(cs), 2L)
    ep <- cs[cs$entity == "EPAS1", , drop = FALSE]
    r1 <- cs[cs$entity == "R1", , drop = FALSE]
    expect_equal(nrow(ep), 1L)
    expect_true(all(ep$polarity == "activates"))
    expect_true(all(ep$entity_is_de))
    expect_length(cs$generator[[which(cs$entity == "EPAS1")]], 2L)
    expect_equal(nrow(r1), 1L)
    expect_true(all(r1$polarity == "represses"))
    expect_false(r1$entity_is_de)
    expect_error(claim_candidates(list(bad = function(programs, question)
        data.frame(entity = "X", program_id = "NO_SUCH", claim_type = "driver",
                   polarity = "activates", stringsAsFactors = FALSE)),
        programs = pgs, question = q), "program_id")
})

test_that("adapters record typed failures and collect evidence", {
    q <- claim_question(id = "Q", contrast = "c", species = "Homo sapiens",
                        cell_line = "MCF-7")
    claims <- data.frame(claim_id = "C1", claim_type = "necessity", entity = "R1",
                         program_id = "P1", polarity = "activates",
                         species = "Homo sapiens", cell_line = "MCF-7",
                         tissue = NA_character_, condition = NA_character_,
                         entity_is_de = FALSE, stringsAsFactors = FALSE)
    good <- claim_adapter("good", function(entity, program_members, question, program_id) {
        data.frame(entity = entity, program_id = program_id,
                   evidence_kind = "perturb_necessity", source = "good",
                   dataset = "GSE1", witness_id = "GSE1", method = "knockdown",
                   species = "Homo sapiens", cell_line = "MCF-7",
                   effect = "activates", significant = TRUE, p_value = 1e-6,
                   status = "computed", stringsAsFactors = FALSE)
    }, evidence_kind = "perturb_necessity", method = "knockdown")
    bad <- claim_adapter("bad", function(entity, program_members, question, program_id) {
        stop("service down")
    }, evidence_kind = "binding", method = "ChIP")
    led <- claim_collect(claims, programs = NULL, question = q,
                         adapters = list(good = good, bad = bad))
    expect_s3_class(led, "claimEvidence")
    expect_equal(nrow(led), 2L)
    expect_identical(sort(unique(led$status)), c("computed", "failed"))
    fr <- led[led$status == "failed", , drop = FALSE]
    expect_equal(fr$source, "bad")
    expect_equal(fr$entity, "R1")
    expect_equal(fr$program_id, "P1")
    expect_true(startsWith(fr$witness_id, "failed:bad:"))
    expect_true(grepl("service down", fr$notes))
    expect_equal(fr$cell_line, "MCF-7")
    expect_false(is.na(fr$witness_derived))

    tab <- claim_adapter_table(led)
    got <- claim_collect(claims, programs = NULL, question = q, adapters = list(tab))
    expect_equal(nrow(got), 2L)
    expect_true(all(got$entity == "R1"))
})

test_that("set-table adapters report overlap, no_data and not_applicable", {
    q <- claim_question(id = "Q", contrast = "c", species = "Homo sapiens")
    sets <- data.frame(entity = c(rep("TF1", 8), rep("TF2", 3)),
                       gene = c(paste0("G", 1:8), paste0("G", 9:11)),
                       stringsAsFactors = FALSE)
    ad <- claim_adapter_sets("chipseq", sets, method = "ChIP-seq",
                             min_overlap = 5L, alpha = 0.05,
                             universe = paste0("G", 1:40))
    expect_s3_class(ad, "claimAdapter")
    rows <- ad$fun(entity = "TF1", program_members = paste0("G", 1:5),
                   question = q, program_id = "P1")
    expect_equal(nrow(rows), 1L)
    expect_identical(rows$status, "computed")
    expect_identical(rows$evidence_kind, "direct_target")
    expect_identical(rows$effect, "binds")
    expect_true(rows$significant)
    expect_identical(rows$witness_id, "set:TF1")

    none <- ad$fun(entity = "TF9", program_members = paste0("G", 1:5),
                   question = q, program_id = "P1")
    expect_identical(none$status, "no_data")

    small <- ad$fun(entity = "TF2", program_members = paste0("G", 1:5),
                    question = q, program_id = "P1")
    expect_identical(small$status, "not_applicable")

    cl <- data.frame(claim_id = "C1", claim_type = "specificity", entity = "TF1",
                     program_id = "P1", polarity = "binds",
                     species = "Homo sapiens", cell_line = NA_character_,
                     tissue = NA_character_, condition = NA_character_,
                     entity_is_de = FALSE, stringsAsFactors = FALSE)
    pgs <- claim_programs(data.frame(program_id = "P1", term = "t",
                                     members = I(list(paste0("G", 1:5)))))
    led <- claim_collect(cl, programs = pgs, question = q, adapters = list(ad))
    expect_equal(nrow(led), 1L)
    adj <- claim_adjudicate(cl, led, question = q)
    expect_identical(adj$states$state[1], "support")
    expect_identical(adj$states$support_witnesses[1], 1L)
})

test_that("adjudication validation, next tests and report are complete", {
    q <- claim_question(id = "Q", contrast = "c", species = "Homo sapiens",
                        cell_line = "MCF-7")
    cl <- data.frame(claim_id = c("C1", "C2"), claim_type = c("driver", "necessity"),
                     entity = "R1", program_id = "P1",
                     polarity = c("activates", "activates"),
                     species = "Homo sapiens", cell_line = "MCF-7",
                     tissue = NA_character_, condition = NA_character_,
                     entity_is_de = c(FALSE, FALSE), stringsAsFactors = FALSE)
    ev <- data.frame(entity = "R1", program_id = "P1",
                     evidence_kind = "perturb_necessity", source = "GPSAdb",
                     dataset = "GSE1", witness_id = "GSE1", method = "knockdown",
                     species = "Homo sapiens", cell_line = "MCF-7",
                     tissue = NA_character_, condition = NA_character_,
                     effect = "activates", significant = TRUE, p_value = 1e-6,
                     status = "computed", stringsAsFactors = FALSE)
    adj <- claim_adjudicate(cl, ev, question = q)
    nt <- claim_next_tests(adj)
    expect_true(all(c("claim_id", "entity", "claim_type", "program_id", "priority",
                      "test", "intervention", "system", "readout",
                      "expected_if_true", "expected_if_false", "rationale") %in%
                        names(nt)))
    expect_true(all(nt$priority %in% c("high", "medium", "low")))
    expect_true(all(nzchar(nt$system)))
    expect_true(all(nt$expected_if_true != nt$expected_if_false))
    for (cid in adj$states$claim_id) {
        rows <- nt[nt$claim_id == cid, , drop = FALSE]
        expect_true(nrow(rows) >= 1L)
        g <- claim_fixture_gaps(adj$states$gaps[adj$states$claim_id == cid])
        for (gg in g)
            expect_true(any(grepl(gg, paste(rows$test, rows$rationale), fixed = TRUE)),
                        info = paste(cid, gg))
    }
    rep <- claim_report(adj)
    expect_s3_class(rep, "claimReport")
    expect_true(all(c("question", "claims", "states", "evidence_summary", "gaps",
                      "next_tests", "provenance") %in% names(rep)))
    expect_equal(rep$states$state, adj$states$state)
    expect_identical(rep$gaps$gaps, adj$states$gaps)
    expect_identical(rep$next_tests, nt)
    expect_equal(as.integer(rep$evidence_summary$n[rep$evidence_summary$status == "computed"]), 1L)
    expect_equal(sum(rep$evidence_summary$n), 1L)

    dup <- rbind(cl, cl[1, , drop = FALSE])
    expect_error(claim_adjudicate(dup, ev, question = q), "Duplicate claim_id")
    expect_error(claim_adjudicate(cl, ev, question = q, min_witnesses = 0), "min_witnesses")
    pgs <- claim_programs(data.frame(program_id = "P1", term = "t",
                                     members = I(list(c("G1", "G2")))))
    expect_error(claim_adjudicate(transform(cl, program_id = "NOPE"), ev,
                                  question = q, programs = pgs), "not present")
})

test_that("render prompt is grounded and the validator rejects ungrounded prose", {
    q <- claim_question(id = "Q", contrast = "c", species = "Homo sapiens",
                        aliases = c(GR = "NR3C1"))
    cl <- data.frame(
        claim_id = c("c-supp", "c-undet", "c-conf"),
        claim_type = "necessity", entity = "NR3C1", program_id = "P1",
        polarity = c("activates", "represses", "represses"),
        species = "Homo sapiens", cell_line = NA_character_,
        tissue = NA_character_, condition = NA_character_,
        entity_is_de = FALSE, stringsAsFactors = FALSE)
    ev <- data.frame(
        entity = "NR3C1", program_id = "P1",
        evidence_kind = "perturb_necessity",
        source = c("A", "B"), dataset = c("D1", "D2"),
        witness_id = c("D1", "D2"), species = "Homo sapiens",
        effect = "activates", significant = TRUE, status = "computed",
        stringsAsFactors = FALSE)
    adj <- claim_adjudicate(cl, ev, question = q)
    pr <- claim_render_prompt(adj, language = "zh", entities = "NR3C1")
    expect_true(grepl("claim_id", pr$system, fixed = TRUE))
    expect_true(any(grepl("c-supp", pr$digest$state_lines)))
    expect_equal(length(pr$digest$state_lines), 3L)

    scope <- pr$digest$states$claim_id
    ## a passing narrative must also mention the in-scope conflict claim
    good <- list(headline = "h", limitations = list("l"),
                 paragraphs = list(list(text = "NR3C1 necessity 为 support；两条同向 conflict",
                                        claims = list("c-supp", "c-undet", "c-conf"))))
    expect_true(claim_validate_narrative(good, adj, scope_ids = scope)$passed)

    ## unknown id
    bad1 <- list(headline = "h", limitations = list("l"),
                 paragraphs = list(list(text = "x", claims = list("nope"))))
    expect_false(claim_validate_narrative(bad1, adj, scope_ids = scope)$passed)

    ## a non-support claim cited without its state or gap word
    bad2 <- list(headline = "h", limitations = list("l"),
                 paragraphs = list(list(text = "NR3C1 驱动该程序", claims = list("c-undet"))))
    expect_false(claim_validate_narrative(bad2, adj, scope_ids = scope)$passed)

    ## an in-scope conflict claim must be mentioned
    bad3 <- list(headline = "h", limitations = list("l"),
                 paragraphs = list(list(text = "state=support 的情况", claims = list("c-supp"))))
    res3 <- claim_validate_narrative(bad3, adj, scope_ids = scope)
    expect_false(res3$passed)
    expect_true(any(grepl("conflict/mixed claim not mentioned", res3$problems)))
})

test_that("adjudication is deterministic under evidence row reversal", {
    q <- claim_question(id = "Q", contrast = "c", species = "Homo sapiens",
                        cell_line = "MCF-7")
    cl <- data.frame(claim_id = "C1", claim_type = "driver", entity = "R1",
                     program_id = "P1", polarity = "activates",
                     species = "Homo sapiens", cell_line = "MCF-7",
                     tissue = NA_character_, condition = NA_character_,
                     entity_is_de = FALSE, stringsAsFactors = FALSE)
    ev <- data.frame(
        entity = "R1", program_id = "P1",
        evidence_kind = c("perturb_necessity", "epistasis"),
        source = c("GPSAdb", "LabStudy"), dataset = c("GSE1", "S1"),
        witness_id = c("W1", "W2"), species = "Homo sapiens",
        cell_line = "MCF-7", effect = c("activates", "activates"),
        significant = TRUE, status = "computed", stringsAsFactors = FALSE)
    a <- claim_adjudicate(cl, ev, question = q)
    b <- claim_adjudicate(cl, ev[2:1, , drop = FALSE], question = q)
    expect_identical(a$states, b$states)
    expect_identical(a$provenance, b$provenance)
})
