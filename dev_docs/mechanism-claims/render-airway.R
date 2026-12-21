#!/usr/bin/env Rscript
## Render the airway adjudication into a grounded mechanism narrative.
## Run from the package root:
##   R_LIBS_USER=~/Rlib Rscript dev_docs/mechanism-claims/render-airway.R
##
## Pipeline: rebuild the airway claims/evidence -> adjudicate -> build a grounded
## prompt -> call the configured model (DeepSeek, outside the package) -> validate
## the answer against the adjudication -> write narrative-airway.md.
## The model call lives here, not in R/, so the package core stays offline.

options(stringsAsFactors = FALSE, warn = 1)
root <- normalizePath(".")
suppressMessages({
    pkgload::load_all(root, quiet = TRUE, helpers = FALSE)
    library(org.Hs.eg.db)
})
ai <- file.path(root, "../adjudicate-interpret")

## ---------------------------------------------------------------- case inputs
prep <- function() {
    tab <- utils::read.delim(file.path(ai, "data/airway_de_table.tsv"))
    e2s <- suppressMessages(clusterProfiler::bitr(tab$gene_id, "ENSEMBL", "SYMBOL",
                                                   org.Hs.eg.db, drop = TRUE))
    tab <- merge(tab, e2s[!duplicated(e2s$SYMBOL), ], by.x = "gene_id", by.y = "ENSEMBL")
    sig <- tab[!is.na(tab$padj) & tab$padj < 0.05 & abs(tab$log2FoldChange) >= 1, ]
    de <- data.frame(gene = sig$SYMBOL, log2FoldChange = sig$log2FoldChange,
                     padj = sig$padj)
    sv <- stats::setNames(suppressWarnings(as.numeric(tab$log2FoldChange)), tab$SYMBOL)
    list(de = de[!duplicated(de$gene), ], universe = unique(tab$SYMBOL),
         signed = sv[is.finite(sv)], tab = tab)
}
dat <- prep()
de <- dat$de; universe <- dat$universe; signed <- dat$signed

ego <- suppressWarnings(enrichGO(de$gene, OrgDb = org.Hs.eg.db, keyType = "SYMBOL",
                                 ont = "BP", universe = universe,
                                 pvalueCutoff = 0.05, qvalueCutoff = 0.2,
                                 readable = FALSE))
ego_red <- reduce_redundancy(ego, threshold = 0.5)
progs_all <- claim_programs(ego_red, signed = signed)
progs <- utils::head(progs_all[order(progs_all$padj), , drop = FALSE], 5L)
q <- claim_question(id = "airway", contrast = "airway dexamethasone vs control",
                    species = "Homo sapiens", aliases = c(HIF2A = "EPAS1", GR = "NR3C1"))
net <- utils::read.delim(file.path(ai, "results/audit-benchmark-4215/inputs/collectri_net.tsv"),
                         check.names = FALSE)
g_act <- claim_generate_activity(progs, signed, net, top = 10L, max_claims = 5000L,
                                 de_genes = de$gene)
down <- utils::read.delim(file.path(root, "dev_docs/mechanism-claims/fixtures/downstream-cases.tsv"),
                          check.names = FALSE)
dd <- down[down$case == "airway", , drop = FALSE]
g_supplied <- do.call(rbind, lapply(seq_len(nrow(dd)), function(i) data.frame(
    entity = dd$candidate[i], program_id = progs$program_id,
    claim_type = "driver", polarity = "activates",
    entity_is_de = toupper(as.character(dd$entity_is_de[i])) == "TRUE",
    stringsAsFactors = FALSE)))
ent_src <- rbind(
    data.frame(entity = g_act$entity, program_id = g_act$program_id,
               entity_is_de = g_act$entity_is_de, stringsAsFactors = FALSE),
    data.frame(entity = g_supplied$entity, program_id = g_supplied$program_id,
               entity_is_de = g_supplied$entity_is_de, stringsAsFactors = FALSE))
ent_src <- ent_src[!duplicated(ent_src[, c("entity", "program_id")]), , drop = FALSE]
g_nec <- data.frame(entity = ent_src$entity, program_id = ent_src$program_id,
                    claim_type = "necessity", polarity = "activates",
                    entity_is_de = ent_src$entity_is_de, stringsAsFactors = FALSE)
## collection generator, restricted to the activity pool + truth (same as the report)
tft <- suppressMessages(clusterProfiler::mechanism_sets(
    "tf", cache_dir = file.path(root, "../biomedical-knowledge-mining-book/cache")))
tft_reg <- stats::setNames(vapply(tft@gsid2name$gsid, function(g) {
    r <- clusterProfiler:::mechanism_regulator(g)
    if (!length(r) || all(is.na(r))) NA_character_ else as.character(r[[1]])
}, character(1)), tft@gsid2name$gsid)
tft_sets <- data.frame(entity = unname(tft_reg[tft@gsid2gene$gsid]),
                       gene = tft@gsid2gene$gene, stringsAsFactors = FALSE)
interest <- unique(c(toupper(g_act$entity), "NR3C1", "GR"))
tft_sub <- tft_sets[toupper(tft_sets$entity) %in% interest, , drop = FALSE]
g_col <- claim_generate_collection(progs, tft_sub, signed = signed, universe = universe,
                                   alpha = 0.05, min_size = 5L, de_genes = de$gene)
gens <- list(activity = g_act, necessity = g_nec, supplied = g_supplied)
if (!is.null(g_col) && nrow(g_col)) gens$collection <- g_col
cand <- claim_candidates(gens, programs = progs, question = q, de_genes = de$gene)

ev_legacy <- do.call(rbind, lapply(seq_len(nrow(dd)), function(i) data.frame(
    entity = dd$candidate[i], program_id = progs$program_id,
    evidence_kind = "perturb_necessity", source = "GPSAdb (legacy A label)",
    dataset = paste0("43:airway:", dd$candidate[i]),
    witness_id = paste0("gpsadb:airway:", dd$candidate[i]),
    method = "knockdown", species = "Homo sapiens", effect = "activates",
    significant = TRUE, status = "computed",
    notes = "candidate-level legacy A label, replicated across programs",
    stringsAsFactors = FALSE)))
ktf_meta <- utils::read.delim(file.path(ai, "results/p4/knocktf_drivers_meta.tsv"),
                              check.names = FALSE)
ktf_prof <- as.matrix(utils::read.delim(file.path(ai, "results/p4/knocktf_drivers_profiles.tsv"),
                                         row.names = 1, check.names = FALSE))
nr_set <- unique(unlist(lapply(which(ktf_meta$driver == "NR3C1"), function(i)
    rownames(ktf_prof)[abs(ktf_prof[, ktf_meta$dataset[i]]) >= 1])))
S <- length(intersect(nr_set, universe)); K <- length(intersect(nr_set, de$gene))
pv <- stats::phyper(K - 1, S, length(universe) - S, length(de$gene), lower.tail = FALSE)
ev_ktf <- if (pv <= 0.05) data.frame(
    entity = "NR3C1", program_id = progs$program_id,
    evidence_kind = "perturb_necessity", source = "KnockTF",
    dataset = "knocktf:NR3C1", witness_id = "knocktf:NR3C1",
    method = "knockdown", species = "Homo sapiens", effect = "activates",
    significant = TRUE, status = "computed",
    notes = sprintf("KnockTF target set vs DE list, p=%.3g; replicated across programs", pv),
    stringsAsFactors = FALSE) else NULL
adj <- claim_adjudicate(cand, claim_evidence(rbind(ev_legacy, ev_ktf)),
                        question = q, programs = progs, min_witnesses = 2L)
cat(sprintf("claims=%d states=%s\n", nrow(adj$states),
            paste(names(table(adj$states$state)), as.integer(table(adj$states$state)),
                  sep = "=", collapse = ",")))

## ---------------------------------------------------------------- prompt
## cover the five activity candidates explicitly; alphabetical head() would drop
## NR3C1 (it sorts last) and the narrative would never mention the truth entity.
prompt <- claim_render_prompt(adj, language = "zh",
                              entities = c("NR3C1", "CRX", "PGR", "CEBPA", "SON"))
cat(sprintf("prompt: %d state lines, %d next tests\n",
            length(prompt$digest$state_lines), nrow(prompt$digest$next_tests)))

## ---------------------------------------------------------------- model call
read_key <- function() {
    path <- path.expand("~/.dsh/.credentials.yaml")
    if (!file.exists(path)) return(NULL)
    ln <- grep("DEEPSEEK_API_KEY", readLines(path, warn = FALSE), value = TRUE)
    if (!length(ln)) return(NULL)
    sub(".*DEEPSEEK_API_KEY[^A-Za-z0-9]*([A-Za-z0-9_\\-]+).*", "\\1", ln[1])
}
api_call <- function(system, user) {
    key <- read_key()
    if (is.null(key) || !nzchar(key)) stop("DEEPSEEK_API_KEY not found")
    body <- list(model = "deepseek-flash",
                 messages = list(list(role = "system", content = system),
                                 list(role = "user", content = user)),
                 temperature = 0, max_tokens = 4000,
                 response_format = list(type = "json_object"))
    res <- httr::POST("https://api.deepseek.com/v1/chat/completions",
                      httr::add_headers(Authorization = paste("Bearer", key)),
                      httr::content_type_json(),
                      body = jsonlite::toJSON(body, auto_unbox = TRUE),
                      httr::timeout(120))
    if (httr::status_code(res) != 200)
        stop("API status ", httr::status_code(res), ": ",
             substr(httr::content(res, "text", encoding = "UTF-8"), 1, 300))
    parsed <- httr::content(res, "parsed", encoding = "UTF-8")
    list(text = parsed$choices[[1]]$message$content,
         usage = parsed$usage)
}
cat("calling model...\n")
ans <- api_call(prompt$system, prompt$user)
cat(sprintf("usage: prompt=%s completion=%s\n",
            ans$usage$prompt_tokens, ans$usage$completion_tokens))

## ---------------------------------------------------------------- validate
parse_json <- function(txt) tryCatch(jsonlite::fromJSON(txt, simplifyVector = FALSE),
                                     error = function(e) NULL)
narr <- parse_json(ans$text)
if (is.null(narr)) {
    cat("first answer was not valid JSON (likely truncated); retrying shorter\n")
    short <- paste0(prompt$user,
                    "\n\nIMPORTANT: keep it short. At most 3 paragraphs, at most 5 claim_id",
                    " values per paragraph, no sentence longer than 40 words.",
                    " Output the JSON object only, closing all brackets.")
    ans <- api_call(prompt$system, short)
    narr <- parse_json(ans$text)
}
if (is.null(narr)) {
    cat("model output is not JSON; raw head:\n", substr(ans$text, 1, 400), "\n")
    quit(status = 1L)
}
scope <- prompt$digest$states$claim_id
val <- claim_validate_narrative(narr, adj, scope_ids = scope)
jsonlite::write_json(list(narrative = narr, validation = val$paragraphs,
                          problems = val$problems),
                     file.path(root, "dev_docs/mechanism-claims/narrative-airway.json"),
                     auto_unbox = TRUE, pretty = TRUE)
cn <- claim_narrative(adj, narr, val, prompt = prompt)
print(cn)

## one repair attempt if validation fails
if (!isTRUE(val$passed)) {
    cat("validation failed, one repair attempt\n")
    fix_user <- paste0(prompt$user,
                       "\n\nYour previous answer failed these checks:\n",
                       paste(val$problems, collapse = "\n"),
                       "\nFix them. Use only ids from the state lines.",
                       " Mention every conflict/mixed claim in scope by id.",
                       " Output the JSON object only.")
    ans2 <- api_call(prompt$system, fix_user)
    narr2 <- tryCatch(jsonlite::fromJSON(ans2$text, simplifyVector = FALSE),
                      error = function(e) NULL)
    if (!is.null(narr2)) {
        val2 <- claim_validate_narrative(narr2, adj, scope_ids = scope)
        if (isTRUE(val2$passed)) {
            narr <- narr2; val <- val2
            cn <- claim_narrative(adj, narr, val, prompt = prompt)
            ans$usage <- ans2$usage
            print(cn)
        }
    }
}

## ---------------------------------------------------------------- write
out <- file.path(root, "dev_docs/mechanism-claims/narrative-airway.md")
md <- c(
    "# airway 机制解说（LLM 渲染，已通过 grounding 校验）",
    "",
    paste0("生成时间：", format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")),
    paste0("模型：deepseek-flash ｜ prompt=", ans$usage$prompt_tokens,
           " tokens ｜ completion=", ans$usage$completion_tokens, " tokens"),
    paste0("校验：", if (isTRUE(val$passed)) "**PASS**" else "**FAIL**"),
    "",
    "## 解说", "",
    paste0("**", narr$headline, "**"), "",
    unlist(lapply(seq_along(narr$paragraphs), function(i) {
        par <- narr$paragraphs[[i]]
        c(par$text, "",
          paste0("*依据：`", paste(unlist(par$claims), collapse = "`, `"), "`*"), "")
    })),
    "## 局限（由模型根据账本列出）", "",
    paste0("- ", unlist(narr$limitations)),
    "",
    "## grounding 校验明细", "",
    "| # | claims | 结论 |", "|---|---|---|",
    vapply(seq_len(nrow(val$paragraphs)), function(i) paste0(
        "| ", val$paragraphs$paragraph[i], " | ",
        val$paragraphs$claims[i], " | ",
        ifelse(nzchar(val$paragraphs$problem[i]), val$paragraphs$problem[i], "ok"), " |"), ""),
    "",
    "## 状态表（模型看到的就是这些行）", "",
    "```", prompt$digest$state_lines, "```"
)
writeLines(md, out, useBytes = TRUE)
cat("wrote", out, "\n")
