#!/usr/bin/env Rscript
## Reproduce the airway walkthrough numbers for the report.
## R_LIBS_USER=~/Rlib Rscript dev_docs/mechanism-claims/report-airway-numbers.R
options(stringsAsFactors = FALSE, warn = 1)
root <- normalizePath(".")
suppressMessages({
    pkgload::load_all(root, quiet = TRUE, helpers = FALSE)
    library(org.Hs.eg.db)
})
t0 <- proc.time()[["elapsed"]]

de_tab <- utils::read.delim(file.path(root, "../adjudicate-interpret/data/airway_de_table.tsv"))
e2s <- suppressMessages(clusterProfiler::bitr(de_tab$gene_id, "ENSEMBL", "SYMBOL",
                                              org.Hs.eg.db, drop = TRUE))
de_tab <- merge(de_tab, e2s[!duplicated(e2s$SYMBOL), ], by.x = "gene_id", by.y = "ENSEMBL")
universe <- unique(de_tab$SYMBOL)
sig <- de_tab[!is.na(de_tab$padj) & de_tab$padj < 0.05 & abs(de_tab$log2FoldChange) >= 1, ]
de <- data.frame(gene = sig$SYMBOL, log2FoldChange = sig$log2FoldChange,
                 padj = sig$padj)
de <- de[!duplicated(de$gene), ]
## the activity generator takes the WHOLE measured vector, not the DE subset
signed <- stats::setNames(suppressWarnings(as.numeric(de_tab$log2FoldChange)), de_tab$SYMBOL)
signed <- signed[is.finite(signed)]
cat(sprintf("universe=%d DE=%d up=%d down=%d\n", length(universe), nrow(de),
            sum(de$log2FoldChange > 0), sum(de$log2FoldChange < 0)))

t1 <- proc.time()[["elapsed"]]
ego <- suppressWarnings(enrichGO(de$gene, OrgDb = org.Hs.eg.db, keyType = "SYMBOL",
                                 ont = "BP", universe = universe,
                                 pvalueCutoff = 0.05, qvalueCutoff = 0.2,
                                 readable = FALSE))
t2 <- proc.time()[["elapsed"]]
ego_red <- reduce_redundancy(ego, threshold = 0.5)
t3 <- proc.time()[["elapsed"]]
progs_all <- claim_programs(ego_red, signed = signed)
progs <- utils::head(progs_all[order(progs_all$padj), , drop = FALSE], 5L)
cat(sprintf("enrichGO terms=%d reduced=%d programs=%d; enrich %.1fs reduce %.1fs\n",
            nrow(as.data.frame(ego)), nrow(as.data.frame(ego_red)), nrow(progs_all),
            t2 - t1, t3 - t2))

net <- utils::read.delim(file.path(root, "../adjudicate-interpret/results/audit-benchmark-4215/inputs/collectri_net.tsv"),
                         check.names = FALSE)
q <- claim_question(id = "airway", contrast = "airway dexamethasone vs control",
                    species = "Homo sapiens", aliases = c(HIF2A = "EPAS1", GR = "NR3C1"))
t4 <- proc.time()[["elapsed"]]
g_act <- claim_generate_activity(progs, signed, net, top = 10L, max_claims = 5000L,
                                 de_genes = de$gene)
t5 <- proc.time()[["elapsed"]]

down <- utils::read.delim(file.path(root, "dev_docs/mechanism-claims/fixtures/downstream-cases.tsv"),
                          check.names = FALSE)
dd <- down[down$case == "airway", , drop = FALSE]
g_supplied <- do.call(rbind, lapply(seq_len(nrow(dd)), function(i) data.frame(
    entity = dd$candidate[i], program_id = progs$program_id,
    claim_type = "driver", polarity = "activates",
    entity_is_de = toupper(as.character(dd$entity_is_de[i])) == "TRUE",
    stringsAsFactors = FALSE)))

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

ent_src <- rbind(
    data.frame(entity = g_act$entity, program_id = g_act$program_id,
               entity_is_de = g_act$entity_is_de, stringsAsFactors = FALSE),
    data.frame(entity = g_supplied$entity, program_id = g_supplied$program_id,
               entity_is_de = g_supplied$entity_is_de, stringsAsFactors = FALSE))
ent_src <- ent_src[!duplicated(ent_src[, c("entity", "program_id")]), , drop = FALSE]
g_nec <- data.frame(entity = ent_src$entity, program_id = ent_src$program_id,
                    claim_type = "necessity", polarity = "activates",
                    entity_is_de = ent_src$entity_is_de, stringsAsFactors = FALSE)
gens <- list(activity = g_act, necessity = g_nec, supplied = g_supplied)
if (!is.null(g_col) && nrow(g_col)) gens$collection <- g_col
cand <- claim_candidates(gens, programs = progs, question = q, de_genes = de$gene)
t6 <- proc.time()[["elapsed"]]
act <- stats::aggregate(score ~ entity, data = g_act, FUN = max)
act$rank <- rank(-act$score, ties.method = "first")
nr_rank <- act$rank[match("NR3C1", act$entity)]
nr_score <- act$score[match("NR3C1", act$entity)]
cat(sprintf("NR3C1 activity rank=%s score=%.3f (of %d activity candidates)\n",
            if (length(nr_rank) && !is.na(nr_rank)) as.character(nr_rank) else "NA",
            if (length(nr_score)) nr_score else NA_real_, nrow(act)))
cat(sprintf("candidates activity=%d supplied=%d collection=%d -> claims %d (gen %.1fs, cand %.1fs)\n",
            nrow(g_act), nrow(g_supplied), nrow(g_col), nrow(cand), t5 - t4, t6 - t5))

## evidence
ev_legacy <- do.call(rbind, lapply(seq_len(nrow(dd)), function(i) data.frame(
    entity = dd$candidate[i], program_id = progs$program_id,
    evidence_kind = "perturb_necessity", source = "GPSAdb (legacy A label)",
    dataset = paste0("43:airway:", dd$candidate[i]),
    witness_id = paste0("gpsadb:airway:", dd$candidate[i]),
    method = "knockdown", species = "Homo sapiens", effect = "activates",
    significant = TRUE, status = "computed",
    notes = "candidate-level legacy A label, replicated across programs",
    stringsAsFactors = FALSE)))
ktf_meta <- utils::read.delim(file.path(root, "../adjudicate-interpret/results/p4/knocktf_drivers_meta.tsv"),
                              check.names = FALSE)
ktf_prof <- as.matrix(utils::read.delim(file.path(root, "../adjudicate-interpret/results/p4/knocktf_drivers_profiles.tsv"),
                                         row.names = 1, check.names = FALSE))
nr_set <- unique(unlist(lapply(which(ktf_meta$driver == "NR3C1"), function(i)
    rownames(ktf_prof)[abs(ktf_prof[, ktf_meta$dataset[i]]) >= 1])))
S <- length(intersect(nr_set, universe)); K <- length(intersect(nr_set, de$gene))
pv <- stats::phyper(K - 1, S, length(universe) - S, length(de$gene), lower.tail = FALSE)
cat(sprintf("KnockTF NR3C1: set=%d in-universe=%d overlap-with-DE=%d p=%.3g\n",
            length(nr_set), S, K, pv))
ev <- rbind(ev_legacy, data.frame(
    entity = "NR3C1", program_id = progs$program_id,
    evidence_kind = "perturb_necessity", source = "KnockTF",
    dataset = "knocktf:NR3C1", witness_id = "knocktf:NR3C1",
    method = "knockdown", species = "Homo sapiens", effect = "activates",
    significant = TRUE, status = "computed",
    notes = "KnockTF target set vs DE list; replicated across programs",
    stringsAsFactors = FALSE))
adj <- claim_adjudicate(cand, claim_evidence(ev), question = q, programs = progs,
                        min_witnesses = 2L)
st <- adj$states
cat("claims:", nrow(st), " by type:", paste(names(table(st$claim_type)),
    as.integer(table(st$claim_type)), sep = "=", collapse = ", "), "\n")
cat("states:", paste(names(table(st$state)), as.integer(table(st$state)),
    sep = "=", collapse = ", "), "\n")
for (ct in unique(st$claim_type)) {
    s <- st[st$claim_type == ct, , drop = FALSE]
    cat(sprintf("  %-10s support=%d conflict=%d mixed=%d undetermined=%d noncomputable=%d\n",
                ct, sum(s$state == "support"), sum(s$state == "conflict"),
                sum(s$state == "mixed"), sum(s$state == "undetermined"),
                sum(s$state == "noncomputable")))
}
conf <- st[st$state == "conflict", , drop = FALSE]
cat("\nconflict claims:\n"); print(conf[, c("claim_id", "claim_type", "entity",
    "program_id", "polarity", "support_witnesses", "conflict_witnesses", "gaps")],
    row.names = FALSE)
nr <- st[toupper(st$entity) == "NR3C1", , drop = FALSE]
cat("\nNR3C1 claims:\n"); print(nr[, c("claim_type", "program_id", "polarity", "state",
    "support_witnesses", "conflict_witnesses", "gaps")], row.names = FALSE)
nt <- claim_next_tests(adj)
cat("\nNR3C1 next test:\n"); print(nt[toupper(nt$entity) == "NR3C1", ][1, ], row.names = FALSE)
rep <- claim_report(adj)
cat("\nevidence summary:\n"); print(rep$evidence_summary, row.names = FALSE)
cat(sprintf("\ntotal wall %.1fs\n", proc.time()[["elapsed"]] - t0))
