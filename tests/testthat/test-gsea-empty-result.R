library(testthat)
library(enrichit)

## A cutoff that removes every term now yields a 0-row gseaResult (enrichit#4).
## These consumers used to see NULL and early-return; without the guards they
## crash or fail deep inside another package.
empty_gsea <- function(setType = "GOALL") {
    new("gseaResult",
        result = data.frame(ID = character(), Description = character(),
                            pvalue = numeric(), p.adjust = numeric(),
                            qvalue = numeric(), stringsAsFactors = FALSE),
        organism = "UNKNOWN",
        setType = setType,
        keytype = "UNKNOWN",
        params = list(pvalueCutoff = 0.05, pAdjustMethod = "BH", nPerm = 100))
}

test_that("simplify() keeps a 0-row GOALL GSEA result (#4)", {
    y <- simplify(empty_gsea(), cutoff = 0.7, measure = "Wang")
    expect_s4_class(y, "gseaResult")
    expect_identical(nrow(y@result), 0L)
})

test_that("an empty GSEA result has no mechanism pathway layer (#4)", {
    expect_null(clusterProfiler:::.mechanism_pathways_from_result(empty_gsea()))
})

test_that("plotGOgraph() refuses an empty result before loading topGO (#4)", {
    expect_error(clusterProfiler::plotGOgraph(empty_gsea()),
                 "no enriched terms to plot", fixed = TRUE)
})
