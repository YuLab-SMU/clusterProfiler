library(testthat)
library(clusterProfiler)

## setReadable() and EXTID2NAME() are enrichit functions that clusterProfiler
## re-exports and calls from its own front ends (enrichGO(), enrichDisease(), ...),
## so their contract is decided here and tested here; enrichit deliberately has
## no test for them (see enrichit/AGENTS.md, section 2).
##
## What matters at this level is not "AnnotationDbi::select() was called" but that
## readable IDs appear in the result, that every statistic survives the rewrite,
## and that a partly mappable OrgDb does not silently drop genes.

skip_if_no_orgdb <- function() {
    skip_if_not_installed("org.Hs.eg.db")
    skip_if_not_installed("GO.db")
}

run_enrichgo <- function(...) {
    odb <- getExportedValue("org.Hs.eg.db", "org.Hs.eg.db")
    gene <- head(AnnotationDbi::keys(odb, "ENTREZID"), 120)
    suppressWarnings(enrichGO(
        gene, OrgDb = "org.Hs.eg.db", keyType = "ENTREZID", ont = "BP",
        pvalueCutoff = 1, qvalueCutoff = 1, ...
    ))
}

test_that("setReadable rewrites geneID and leaves the statistics alone", {
    skip_if_no_orgdb()
    res <- run_enrichgo()
    expect_s4_class(res, "enrichResult")
    expect_false(res@readable)

    conv <- suppressWarnings(setReadable(res, "org.Hs.eg.db", keyType = "ENTREZID"))
    expect_true(conv@readable)

    ## Entrez ids became symbols -- no bare integer is left in geneID
    ids <- unlist(strsplit(as.character(conv@result$geneID), "/", fixed = TRUE))
    ids <- ids[nzchar(ids)]
    expect_true(length(ids) > 0)
    expect_false(any(grepl("^[0-9]+$", ids)))

    ## every statistic column is byte-identical: this is display only
    expect_identical(conv@result$pvalue, res@result$pvalue)
    expect_identical(conv@result$p.adjust, res@result$p.adjust)
    expect_identical(conv@result$Count, res@result$Count)
    expect_identical(conv@result$ID, res@result$ID)
    expect_identical(conv@result$GeneRatio, res@result$GeneRatio)
    expect_identical(conv@result$BgRatio, res@result$BgRatio)

    ## and the gene sets they came from are still whole
    expect_identical(conv@result$Count,
                     vapply(strsplit(as.character(conv@result$geneID), "/", fixed = TRUE),
                            function(x) sum(nzchar(x)), integer(1)))
})

test_that("setReadable leaves the query record in its input namespace", {
    skip_if_no_orgdb()
    res <- run_enrichgo()
    conv <- suppressWarnings(setReadable(res, "org.Hs.eg.db", keyType = "ENTREZID"))

    ## @gene records what was asked for, not what it was displayed as
    expect_identical(conv@gene, res@gene)
    ## The mapping itself is kept and covers exactly the query genes -- it is not
    ## a global symbol table, so an id outside the subset is out of range. Only
    ## the shape is asserted here: which symbols come back is fixed by the OrgDb,
    ## not by this package, and a test that read the answer back off the object
    ## under test would pass whatever the mapping did. The actual id -> symbol
    ## correspondence is specified with a fixed input in the EXTID2NAME test.
    expect_identical(length(conv@gene2Symbol), length(res@gene))
    expect_setequal(names(conv@gene2Symbol), res@gene)
    expect_false(anyNA(names(conv@gene2Symbol)))
})

test_that("setReadable is stable when applied twice", {
    skip_if_no_orgdb()
    res <- run_enrichgo()
    once <- suppressWarnings(setReadable(res, "org.Hs.eg.db", keyType = "ENTREZID"))
    twice <- suppressWarnings(setReadable(once, "org.Hs.eg.db", keyType = "SYMBOL"))
    expect_identical(twice@result$geneID, once@result$geneID)
    expect_identical(twice@result$pvalue, once@result$pvalue)
})

test_that("readable = TRUE in enrichGO() matches an explicit setReadable() call", {
    skip_if_no_orgdb()
    ## the front end applies setReadable internally when readable = TRUE; the two
    ## routes must agree, which is the whole point of testing this at this level
    direct <- run_enrichgo()
    direct <- suppressWarnings(setReadable(direct, "org.Hs.eg.db", keyType = "ENTREZID"))

    via_arg <- run_enrichgo(readable = TRUE)
    expect_identical(via_arg@result$geneID, direct@result$geneID)
    expect_identical(via_arg@result$pvalue, direct@result$pvalue)
})

test_that("EXTID2NAME maps ids and passes unmappable ones through", {
    skip_if_no_orgdb()
    ## EXTID2NAME() is not exported by clusterProfiler -- setReadable() calls it
    ## internally -- so it is reached through the namespace here. It is tested at
    ## this level because the behaviour that matters (ids with no symbol are
    ## passed through rather than becoming NA) is what setReadable() relies on.
    X <- enrichit::EXTID2NAME

    ## Fixed input, stated expectation. The three ids below are the canonical
    ## HGNC assignments for these genes and are what a caller of setReadable()
    ## relies on seeing; the input is specified here instead of being read off the
    ## result, and the order is part of the contract (a caller indexing the vector
    ## positionally must get the gene it asked for).
    expect_identical(
        X("org.Hs.eg.db", c("7157", "672", "1"), "ENTREZID", "SYMBOL"),
        c("7157" = "TP53", "672" = "BRCA1", "1" = "A1BG")
    )

    ## An id the OrgDb cannot map comes back as itself, NOT as NA.
    ## AnnotationDbi::select() returns a row with NA in the value column even
    ## for an unknown key, so EXTID2NAME() must treat that row as "no mapping"
    ## and let the key fall through to its pass-through branch (enrichplot#231).
    out2 <- X("org.Hs.eg.db", c("7157", "999999999"), "ENTREZID", "SYMBOL")
    expect_identical(unname(out2["7157"]), "TP53")
    expect_identical(unname(out2[["999999999"]]), "999999999")

    ## an unsupported keytype is an error, not a silent empty map
    expect_error(X("org.Hs.eg.db", "7157", "NOT_A_KEYTYPE", "SYMBOL"),
                 "keytype is not supported")
})

test_that("EXTID2NAME keeps the original ID for a gene with no symbol", {
    skip_if_no_orgdb()
    ## The exact case in enrichplot#231: the id IS annotated, but the OrgDb
    ## has no SYMBOL for it. select() returns a real row with NA in SYMBOL,
    ## which must pass through unchanged instead of becoming the string "NA"
    ## when setReadable() pastes the geneID column together.
    X <- enrichit::EXTID2NAME

    mock_select <- function(x, keys, keytype, columns, ...) {
        data.frame(ENTREZID = c("7157", "672"),
                   SYMBOL = c("TP53", NA_character_))
    }

    out <- with_mocked_bindings(
        X("org.Hs.eg.db", c("7157", "672"), "ENTREZID", "SYMBOL"),
        select = mock_select,
        .package = "AnnotationDbi"
    )
    expect_identical(out, c(`7157` = "TP53", `672` = "672"))
})

test_that("setReadable never writes NA into the readable geneID column", {
    skip_if_no_orgdb()
    ## End-to-end version of enrichplot#231: one gene maps to a symbol, one has
    ## none. The result must show the original ID for the second gene, not the
    ## literal string "NA" produced by paste() on an NA mapping.
    result <- data.frame(
        ID = c("T1", "T2"),
        Description = c("term 1", "term 2"),
        GeneRatio = c("2/3", "1/3"),
        BgRatio = c("2/10", "1/10"),
        pvalue = c(0.01, 0.02),
        qvalue = c(0.02, 0.03),
        geneID = c("1/2", "3"),
        Count = c(2L, 1L),
        stringsAsFactors = FALSE
    )
    rownames(result) <- result$ID
    x <- new("enrichResult",
        result = result,
        pvalueCutoff = 1, pAdjustMethod = "BH", qvalueCutoff = 1,
        organism = "custom", ontology = "TEST",
        gene = c("1", "2", "3"), keytype = "ENTREZID",
        universe = as.character(1:10), gene2Symbol = character(0),
        geneSets = list(T1 = c("1", "2"), T2 = "3"),
        readable = FALSE, termsim = matrix(0, 0, 0),
        method = "ORA", dr = list())

    mock_select <- function(x, keys, keytype, columns, ...) {
        data.frame(ENTREZID = c("1", "2", "3"),
                   SYMBOL = c("A", NA_character_, "C"))
    }
    conv <- with_mocked_bindings(
        setReadable(x, "org.Hs.eg.db", keyType = "ENTREZID"),
        select = mock_select,
        .package = "AnnotationDbi"
    )

    expect_identical(conv@result$geneID, c("A/2", "C"))
    expect_identical(unname(conv@gene2Symbol[["2"]]), "2")
})

test_that("setReadable rejects something that is not an enrichment result", {
    skip_if_no_orgdb()
    expect_error(setReadable(data.frame(a = 1), "org.Hs.eg.db"), "input should be")
})

test_that("setReadable errors on a toType the OrgDb does not have", {
    skip_if_no_orgdb()
    ## setReadable() has its own "Fail to convert ..." warning for a toType
    ## missing from the OrgDb, but AnnotationDbi rejects an invalid column name
    ## before that branch is reached, so the observable behaviour is an error.
    ## Pinned as-is: the point is that it does not silently return unchanged ids.
    res <- run_enrichgo()
    expect_error(
        suppressWarnings(setReadable(res, "org.Hs.eg.db", keyType = "ENTREZID",
                                     toType = "NOT_A_COLUMN")),
        "Invalid columns"
    )
})
