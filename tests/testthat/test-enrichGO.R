library(clusterProfiler)

context("enrichGO")

test_that("non-ENTREZID universe is converted together with gene", {
    skip_if_not_installed("org.Hs.eg.db")

    raw_accnum_gene <- c(
        "O00411", "Q9BQP7", "Q8TCS8", "Q8WV74", "O14734", "Q96C36",
        "P48728", "Q5T440", "Q9NYK5", "Q92665", "Q92947", "Q969S9",
        "Q8WWH5", "Q9BSH4", "M0QWZ7", "P09543", "A0A0G2JL52", "Q7L8L6",
        "Q92506", "Q96GW9", "A0A0C4DGA2", "Q9BTZ2", "Q9NUB1", "P35914",
        "F6T1Q0", "P14174", "Q15067", "P30085", "J3KS15", "Q9BY49",
        "Q96GK7", "Q08426", "P52948", "A0A182DWF2", "O00161", "Q9P0Z9",
        "P22570", "P62760", "P43155", "Q99714", "P43897", "O75439",
        "Q96I99", "Q86X76", "F5H5I6", "Q8NE62", "H7BXY3", "Q9NVV4",
        "A0A0B4J1R2", "Q02252", "Q9BQ69", "P23378", "Q5JTZ9", "C9JQS9",
        "P04179", "P51649", "G3V325", "A0A2R8Y6Y7", "C9JRZ6", "P51659",
        "P36551", "Q9HCC0", "P04040", "P42765", "O15118", "F5GX62",
        "Q9NPJ3", "P55084", "O14561", "Q13011", "P35270", "P36957",
        "F6TLX2", "R4GN18", "Q9HBH1", "Q9Y624", "P53999", "Q9UIJ7",
        "Q8N5N7", "P24752", "Q6YN16", "P30084", "P23141", "P11413",
        "Q9BQA1", "H0YFD6", "P42126", "Q9UMS0", "Q13268", "Q00059",
        "Q86TX2", "P49748", "Q9HAV7", "O00330", "P61604", "P00390",
        "Q04837", "O76021", "P00352", "P27695", "Q9Y4W6", "P34897",
        "P28838", "P45954", "Q8TD30"
    )

    accnum_map <- suppressWarnings(bitr(
        raw_accnum_gene,
        fromType = "ACCNUM",
        toType = "ENTREZID",
        OrgDb = "org.Hs.eg.db"
    ))
    accnum_gene <- unique(accnum_map$ACCNUM)
    entrez_gene <- unique(accnum_map$ENTREZID)

    accnum_res <- enrichGO(
        accnum_gene,
        OrgDb = "org.Hs.eg.db",
        keyType = "ACCNUM",
        ont = "BP",
        universe = accnum_gene,
        pvalueCutoff = 1,
        qvalueCutoff = 1,
        minGSSize = 1
    )
    expect_s4_class(accnum_res, "enrichResult")
    expect_identical(accnum_res@keytype, "ACCNUM")

    entrez_res <- enrichGO(
        entrez_gene,
        OrgDb = "org.Hs.eg.db",
        keyType = "ENTREZID",
        ont = "BP",
        universe = entrez_gene,
        pvalueCutoff = 1,
        qvalueCutoff = 1,
        minGSSize = 1
    )
    expect_s4_class(entrez_res, "enrichResult")

    compare_cols <- c(
        "ID", "Description", "GeneRatio", "BgRatio", "RichFactor",
        "FoldEnrichment", "zScore", "pvalue", "p.adjust", "qvalue", "Count"
    )

    expect_equal(
        as.data.frame(accnum_res)[, compare_cols],
        as.data.frame(entrez_res)[, compare_cols],
        tolerance = 1e-12
    )
})

test_that("the GO cache is not reused for an unidentifiable OrgDb (#232)", {
    ## The cache holds the all-ontology annotation and `ont` is not part of
    ## the key, so a cache written by any ont serves any other ont. Keying on
    ## `ont` used to evict the annotation on every ontology switch:
    ## five alternating BP/MF enrichGO() calls took 85.5 s and 11.9 s after
    ## the key change (human SYMBOL, 2026-10-27).
    mk_env <- function(organism = "Homo sapiens", keytype = "ENTREZID",
                       goAnno = TRUE) {
        e <- new.env()
        assign("organism", organism, envir = e)
        assign("keytype", keytype, envir = e)
        if (goAnno) assign("goAnno", data.frame(a = 1), envir = e)
        e
    }

    # a matching request can reuse the cache
    expect_true(go_cache_usable(mk_env(), "Homo sapiens", "BP", "ENTREZID"))
    # a cache written under one ont serves a request for any other ont
    expect_true(go_cache_usable(mk_env(), "Homo sapiens", "MF", "ENTREZID"))
    expect_true(go_cache_usable(mk_env(), "Homo sapiens", "ALL", "ENTREZID"))
    expect_true(go_cache_usable(mk_env(), "Homo sapiens", "CC", "ENTREZID"))

    # get_organism() returns NA for an OrgDb it cannot identify (an
    # AnnotationHub OrgDb, say); that used to abort with
    # "missing value where TRUE/FALSE needed"
    expect_false(go_cache_usable(mk_env(), NA_character_, "BP", "ENTREZID"))
    expect_false(go_cache_usable(mk_env(), "Homo sapiens", "BP", NA_character_))

    # nothing cached yet
    expect_false(go_cache_usable(new.env(), "Homo sapiens", "BP", "ENTREZID"))
    expect_false(go_cache_usable(mk_env(goAnno = FALSE), "Homo sapiens", "BP", "ENTREZID"))

    # a different organism or keytype must not be served from the cache
    expect_false(go_cache_usable(mk_env(), "Mus musculus", "BP", "ENTREZID"))
    expect_false(go_cache_usable(mk_env(), "Homo sapiens", "BP", "SYMBOL"))
})

test_that("the GO cache survives an ontology switch", {
    skip_if_not_installed("org.Hs.eg.db")
    skip_if_not_installed("GO.db")

    odb <- getExportedValue("org.Hs.eg.db", "org.Hs.eg.db")
    gene <- head(AnnotationDbi::keys(odb, "ENTREZID"), 150)
    run <- function(ont) {
        enrichGO(gene, OrgDb = "org.Hs.eg.db", ont = ont,
                 pvalueCutoff = 1, qvalueCutoff = 1)
    }

    GO_Env <- get_GO_Env()
    ## start from a known cache state -- drop the annotation cache and the built
    ## objects this test exercises, so no earlier block can make this one pass from
    ## survives and no earlier block can make this one pass from a stale object
    rm(list = intersect(c("goAnno", "keytype", "organism", "goBuilt"),
                        ls(GO_Env, all.names = TRUE)),
       envir = GO_Env)

    bp <- run("BP")
    expect_s4_class(bp, "enrichResult")

    ## switching ontology used to evict the annotation and pay a full
    ## mapIds rebuild; it must now be a cache hit with identical results
    expect_identical(as.data.frame(bp), as.data.frame(run("BP")))
    expect_s4_class(mf <- run("MF"), "enrichResult")
    expect_identical(as.data.frame(bp), as.data.frame(run("BP")))
    expect_identical(as.data.frame(mf), as.data.frame(run("MF")))
    expect_s4_class(all <- run("ALL"), "enrichResult")
    expect_identical(as.data.frame(bp), as.data.frame(run("BP")))

    ## the cached annotation is the all-ontology superset
    expect_true(exists("goAnno", envir = GO_Env, inherits = FALSE))
    goAnno <- get("goAnno", envir = GO_Env)
    expect_true(is.factor(goAnno$ONTOLOGYALL))
    expect_true(setequal(unique(as.character(goAnno$ONTOLOGYALL)), c("BP", "CC", "MF")))
})

test_that("the built GO cache is keyed exactly and bounded", {
    e <- new.env()
    expect_null(go_built_cache_get(e, "Homo sapiens", "BP", "ENTREZID"))

    ## an unidentifiable organism must never share a key with another one
    expect_null(go_built_cache_key(NA_character_, "BP", "ENTREZID"))
    expect_null(go_built_cache_key("Homo sapiens", "BP", NA_character_))
    expect_null(go_built_cache_key("Homo sapiens", NA_character_, "ENTREZID"))
    go_built_cache_put(e, NA_character_, "BP", "ENTREZID", "x")
    expect_null(go_built_cache_get(e, NA_character_, "BP", "ENTREZID"))

    go_built_cache_put(e, "Homo sapiens", "BP", "ENTREZID", "bp")
    expect_identical(go_built_cache_get(e, "Homo sapiens", "BP", "ENTREZID"), "bp")

    ## exact key: another ontology, keytype or organism is a miss
    expect_null(go_built_cache_get(e, "Homo sapiens", "MF", "ENTREZID"))
    expect_null(go_built_cache_get(e, "Homo sapiens", "BP", "SYMBOL"))
    expect_null(go_built_cache_get(e, "Mus musculus", "BP", "ENTREZID"))

    ## bounded, least recently used first out: BP was just served, so the three
    ## further puts push it out while ALL stays
    for (ont in c("MF", "CC", "ALL")) {
        go_built_cache_put(e, "Homo sapiens", ont, "ENTREZID", ont)
    }
    expect_identical(length(get("goBuilt", envir = e)), 3L)
    expect_null(go_built_cache_get(e, "Homo sapiens", "BP", "ENTREZID"))
    expect_identical(go_built_cache_get(e, "Homo sapiens", "ALL", "ENTREZID"), "ALL")

    ## re-inserting a key that is already stored moves it to the end instead of
    ## leaving it at the front, so the entry a caller keeps asking for is the one
    ## that survives the next eviction
    go_built_cache_put(e, "Homo sapiens", "MF", "ENTREZID", "mf again")
    expect_identical(names(get("goBuilt", envir = e))[3], "Homo sapiens|MF|ENTREZID")
    expect_identical(get("goBuilt", envir = e)[[3]], "mf again")
    go_built_cache_put(e, "Homo sapiens", "BP", "ENTREZID", "bp")
    expect_null(go_built_cache_get(e, "Homo sapiens", "CC", "ENTREZID"))
    expect_identical(go_built_cache_get(e, "Homo sapiens", "MF", "ENTREZID"), "mf again")
})

test_that("a built GO gene-set object is cached by (organism, ont, keytype)", {
    skip_if_not_installed("org.Hs.eg.db")
    skip_if_not_installed("GO.db")

    odb <- getExportedValue("org.Hs.eg.db", "org.Hs.eg.db")
    GO_Env <- get_GO_Env()
    rm(list = intersect(c("goAnno", "keytype", "organism", "goBuilt"),
                        ls(GO_Env, all.names = TRUE)),
       envir = GO_Env)

    bp <- get_GO_data("org.Hs.eg.db", "BP", "ENTREZID")
    key <- go_built_cache_key(get_organism(odb), "BP", "ENTREZID")
    ## a helper rather than `get("goBuilt")`, so a regression reports a failed
    ## expectation instead of an "object not found" error
    built <- function() {
        if (exists("goBuilt", envir = GO_Env, inherits = FALSE)) {
            get("goBuilt", envir = GO_Env)
        } else {
            list()
        }
    }
    expect_true(key %in% names(built()))
    expect_identical(unname(built()[key]), list(bp))

    ## the second call must come from the built-object cache. The annotation
    ## frame is dropped first, so a rebuild would have to re-create it; that it
    ## is still absent afterwards is what proves the early return.
    rm(list = c("goAnno", "keytype", "organism"), envir = GO_Env)
    expect_identical(get_GO_data("org.Hs.eg.db", "BP", "ENTREZID"), bp)
    expect_false(exists("goAnno", envir = GO_Env, inherits = FALSE))

    ## a second ontology is a second object, and both stay cached
    mf <- get_GO_data("org.Hs.eg.db", "MF", "ENTREZID")
    expect_false(identical(mf, bp))
    expect_true(all(c(key, go_built_cache_key(get_organism(odb), "MF", "ENTREZID")) %in%
                    names(built())))
    expect_identical(get_GO_data("org.Hs.eg.db", "BP", "ENTREZID"), bp)

    ## an evidence-filtered annotation is never cached
    before <- names(built())
    invisible(get_GO_data("org.Hs.eg.db", "BP", "ENTREZID", evidence = "IDA"))
    expect_identical(names(built()), before)
})

test_that("enrichGO() can restrict the annotation by evidence code (#160)", {
    skip_if_not_installed("org.Hs.eg.db")
    skip_if_not_installed("GO.db")
    skip_if_not_installed("AnnotationDbi")

    odb <- getExportedValue("org.Hs.eg.db", "org.Hs.eg.db")
    gene <- head(AnnotationDbi::keys(odb, "ENTREZID"), 150)
    run <- function(...) {
        enrichGO(gene, OrgDb = "org.Hs.eg.db", ont = "BP",
                 pvalueCutoff = 0.9, qvalueCutoff = 0.9, ...)
    }

    full <- run()
    expect_s4_class(full, "enrichResult")

    # keeping only non-electronic annotations changes the annotation, and so the
    # result; it is not merely a subset of the unfiltered terms
    filt <- run(evidence = c("IDA", "IPI", "IMP", "IGI", "IEP", "TAS", "EXP",
                             "HDA", "HEP", "HMP", "HTP", "IBA", "IC"))
    expect_s4_class(filt, "enrichResult")
    expect_true(nrow(as.data.frame(filt)) > 0)
    expect_false(identical(as.data.frame(full), as.data.frame(filt)))

    # an evidence code the OrgDb does not use leaves nothing, and says so
    expect_error(run(evidence = "NOT_AN_EVIDENCE_CODE"), "no GO annotation left")

    # a filtered run must not poison the cached, unfiltered path
    expect_identical(as.data.frame(full), as.data.frame(run()))
})

test_that("canonical annotation keeps unmapped input IDs in the result object", {
    skip_if_not_installed("org.Hs.eg.db")

    res <- enrichGO(
        c("TP53", "FAKE_GENE_X"),
        OrgDb = "org.Hs.eg.db",
        keyType = "SYMBOL",
        ont = "BP",
        universe = c("TP53", "BRCA1", "EGFR"),
        pvalueCutoff = 1,
        qvalueCutoff = 1,
        minGSSize = 1
    )

    expect_s4_class(res, "enrichResult")
    expect_identical(res@keytype, "SYMBOL")
    expect_true("FAKE_GENE_X" %in% res@gene)
    expect_false(any(grepl("^(E:|N:)", as.character(res@result$geneID))))
})

test_that("canonical annotation reports an implicit annotated universe", {
    skip_if_not_installed("org.Hs.eg.db")

    res <- expect_message(
        suppressWarnings(enrichGO(
            c("TP53", "FAKE_GENE_X"),
            OrgDb = "org.Hs.eg.db",
            keyType = "SYMBOL",
            ont = "BP",
            pvalueCutoff = 1,
            qvalueCutoff = 1,
            minGSSize = 1
        )),
        "No universe supplied; using"
    )

    expect_s4_class(res, "enrichResult")
    expect_identical(res@keytype, "SYMBOL")
    expect_true(length(res@universe) > 0)
    expect_false(any(grepl("^(E:|N:)", as.character(res@result$geneID))))
})

## -- canonical GO data cache ------------------------------------------------
## build_canonical_go_data() maps every OrgDb key to Entrez once and merges the
## native annotations. The object depends only on (organism, ont, keyType), not
## on the queried gene list, so the same object serves all-mapped and mixed
## inputs and explicit-universe calls. These tests pin that reuse and that an
## evidence-filtered run never poisons the unfiltered cache.

test_that("canonical mapping cache keys by organism and keyType", {
    env <- new.env(parent = emptyenv())
    expect_null(clusterProfiler:::canonical_mapping_get(env, "Homo sapiens", "SYMBOL"))
    clusterProfiler:::canonical_mapping_put(env, "Homo sapiens", "SYMBOL", "map")
    expect_identical(clusterProfiler:::canonical_mapping_get(env, "Homo sapiens", "SYMBOL"), "map")
    expect_null(clusterProfiler:::canonical_mapping_get(env, "Mus musculus", "SYMBOL"))
    expect_null(clusterProfiler:::canonical_mapping_get(env, "Homo sapiens", "ACCNUM"))
    expect_null(clusterProfiler:::canonical_mapping_get(env, NA_character_, "SYMBOL"))
})

test_that("canonical built cache is bounded and keyed exactly", {
    env <- new.env(parent = emptyenv())
    expect_null(clusterProfiler:::canonical_built_get(env, "Homo sapiens", "BP", "SYMBOL"))
    clusterProfiler:::canonical_built_put(env, "Homo sapiens", "BP", "SYMBOL", "bp")
    expect_identical(clusterProfiler:::canonical_built_get(env, "Homo sapiens", "BP", "SYMBOL"), "bp")
    expect_null(clusterProfiler:::canonical_built_get(env, "Homo sapiens", "MF", "SYMBOL"))
    expect_null(clusterProfiler:::canonical_built_get(env, "Homo sapiens", "BP", "ACCNUM"))
    ## unidentifiable organisms are never cached
    clusterProfiler:::canonical_built_put(env, NA_character_, "BP", "SYMBOL", "na")
    expect_identical(length(get("canonicalBuilt", envir = env)), 1L)
    for (ont in c("CC", "MF", "ALL")) {
        clusterProfiler:::canonical_built_put(env, "Homo sapiens", ont, "SYMBOL", ont)
    }
    expect_identical(length(get("canonicalBuilt", envir = env)), 3L)
    expect_null(clusterProfiler:::canonical_built_get(env, "Homo sapiens", "BP", "SYMBOL"))
})

test_that("input mappability does not select a different GO data path", {
    skip_if_not_installed("org.Hs.eg.db")

    env <- clusterProfiler:::get_GO_Env()
    for (what in c("canonicalMapping", "canonicalBuilt")) {
        if (exists(what, envir = env, inherits = FALSE)) {
            rm(list = what, envir = env)
        }
    }
    run <- function(g) suppressWarnings(suppressMessages(enrichGO(
        g, OrgDb = "org.Hs.eg.db", keyType = "SYMBOL",
        ont = "BP", pvalueCutoff = 1, qvalueCutoff = 1, minGSSize = 1
    )))

    all_mapped <- run(c("TP53", "BRCA1", "EGFR"))
    mixed <- run(c("TP53", "BRCA1", "EGFR", "FAKE_GENE_X"))

    expect_s4_class(all_mapped, "enrichResult")
    expect_s4_class(mixed, "enrichResult")
    expect_identical(all_mapped@keytype, "SYMBOL")
    expect_equal(as.data.frame(all_mapped), as.data.frame(mixed))
    expect_identical(all_mapped@universe, mixed@universe)
    ## the canonical GSON is cached by (organism, ont, keyType)
    expect_true("Homo sapiens|BP|SYMBOL" %in%
                names(get("canonicalBuilt", envir = env)))
})

test_that("canonical GO data is cached across universe and evidence variants", {
    skip_if_not_installed("org.Hs.eg.db")

    env <- clusterProfiler:::get_GO_Env()
    for (what in c("canonicalMapping", "canonicalBuilt")) {
        if (exists(what, envir = env, inherits = FALSE)) {
            rm(list = what, envir = env)
        }
    }
    mixed <- c("TP53", "BRCA1", "EGFR", "FAKE_GENE_X")
    run <- function(...) suppressWarnings(suppressMessages(enrichGO(
        mixed, OrgDb = "org.Hs.eg.db", keyType = "SYMBOL",
        ont = "BP", pvalueCutoff = 1, qvalueCutoff = 1, minGSSize = 1, ...
    )))

    first <- run()
    key <- "Homo sapiens|BP|SYMBOL"
    expect_true(key %in% names(get("canonicalBuilt", envir = env)))
    cached <- get("canonicalBuilt", envir = env)[[key]]

    second <- run()
    expect_identical(get("canonicalBuilt", envir = env)[[key]], cached)
    expect_equal(as.data.frame(first), as.data.frame(second))

    ## A universe-scoped run must not replace the shared object.
    universe_run <- run(universe = c("TP53", "BRCA1"))
    expect_s4_class(universe_run, "enrichResult")
    expect_identical(get("canonicalBuilt", envir = env)[[key]], cached)

    ## An evidence-filtered annotation must not poison the unfiltered cache.
    evidence_run <- run(evidence = "IEA")
    expect_s4_class(evidence_run, "enrichResult")
    expect_identical(get("canonicalBuilt", envir = env)[[key]], cached)
})

test_that("non-ENTREZID background and ont=ALL metadata ignore unmappable IDs (#836)", {
    skip_if_not_installed("org.At.tair.db")
    skip_if_not_installed("AnnotationDbi")

    odb <- getExportedValue("org.At.tair.db", "org.At.tair.db")
    tair <- AnnotationDbi::keys(odb, "TAIR")
    go <- suppressMessages(AnnotationDbi::select(
        odb, keys = tair, keytype = "TAIR",
        columns = c("GOALL", "ONTOLOGYALL")
    ))
    bp_loci <- unique(go$TAIR[!is.na(go$GOALL) & go$ONTOLOGYALL == "BP"])
    ez <- suppressMessages(AnnotationDbi::select(
        odb, keys = tair, keytype = "TAIR", columns = "ENTREZID"
    ))
    has_ez <- unique(ez$TAIR[!is.na(ez$ENTREZID)])
    set.seed(1)
    gene <- sample(intersect(bp_loci, has_ez), 300)
    run <- function(g, ont) suppressWarnings(suppressMessages(enrichGO(
        g, OrgDb = odb, keyType = "TAIR", ont = ont,
        pvalueCutoff = 1, qvalueCutoff = 1
    )))

    bp_a <- run(gene, "BP")
    bp_b <- run(c(gene, "NOT_A_LOCUS"), "BP")
    expect_equal(as.data.frame(bp_a), as.data.frame(bp_b), tolerance = 0)
    bg_n <- as.integer(sub(".*/", "", as.data.frame(bp_a)$BgRatio))
    expect_true(all(bg_n == length(bp_loci)))

    all_a <- run(gene, "ALL")
    all_b <- run(c(gene, "NOT_A_LOCUS"), "ALL")
    for (x in list(all_a, all_b)) {
        expect_identical(x@ontology, "GOALL")
        expect_true("ONTOLOGY" %in% names(as.data.frame(x)))
    }
    expect_equal(as.data.frame(all_a), as.data.frame(all_b), tolerance = 0)
})

## -- vectorized gene-set label mapping --------------------------------------
## restore_canonical_result() used to map each gene set separately; on a BP
## result that is ~5,900 sets / 390k ID slots and
## measured 7.5 s per call (13 clusters: ~55 s of unname/index work). The
## vectorized helper must be byte-identical, including names and empty sets.
test_that("map_gene_set_labels matches the per-set loop exactly", {
    ids_list <- list(
        g1 = c("a", "b", "c"),
        g2 = character(),
        g3 = c("b", "d"),
        g4 = "e",
        g5 = c("a", "a")
    )
    labels <- stats::setNames(c("A", "B", "C", "D", "E"), c("a", "b", "c", "d", "e"))
    old_sets <- lapply(ids_list, function(ids) unique(unname(labels[as.character(ids)])))
    old_gene_id <- vapply(ids_list, function(ids) {
        paste0(unique(unname(labels[as.character(ids)])), collapse = "/")
    }, character(1))
    got <- clusterProfiler:::map_gene_set_labels(ids_list, labels)
    expect_identical(got$sets, old_sets)
    expect_identical(got$gene_id, old_gene_id)

    ## No gene sets at all must not produce a broken structure.
    empty <- clusterProfiler:::map_gene_set_labels(list(), labels)
    expect_identical(empty$sets, list())
    expect_identical(empty$gene_id, character())
})

test_that("canonical_ids_for_input keeps every Entrez match and marks unmapped ids", {
    mapping <- data.frame(
        source = c("A", "A", "B", "C"),
        entrez = c("1", "2", "3", "4"),
        stringsAsFactors = FALSE
    )
    got <- clusterProfiler:::canonical_ids_for_input(c("A", "B", "Z"), mapping, "SYMBOL")
    expect_equal(got, c("E:1", "E:2", "E:3", "N:SYMBOL:Z"))
    ## Duplicated input ids are collapsed, and an empty input stays empty.
    expect_equal(clusterProfiler:::canonical_ids_for_input(c("A", "A"), mapping, "SYMBOL"),
                 c("E:1", "E:2"))
    expect_identical(clusterProfiler:::canonical_ids_for_input(character(), mapping, "SYMBOL"),
                     character())
})
