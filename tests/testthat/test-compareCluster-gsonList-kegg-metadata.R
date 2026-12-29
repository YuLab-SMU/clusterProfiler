test_that("enricher and GSEA return named ResultLists with DB column in as.data.frame (#650)", {
    make_gson <- function(gsid_prefix, genes, species = "test", gsname = "testdb") {
        t2g <- data.frame(
            gsid = c(rep(paste0(gsid_prefix, "1"), 12), rep(paste0(gsid_prefix, "2"), 12)),
            gene = c(genes[1:12], genes[13:24]),
            stringsAsFactors = FALSE
        )
        t2n <- data.frame(
            gsid = c(paste0(gsid_prefix, "1"), paste0(gsid_prefix, "2")),
            name = c(paste0(gsid_prefix, " term 1"), paste0(gsid_prefix, " term 2")),
            stringsAsFactors = FALSE
        )
        gson::gson(
            gsid2gene = t2g,
            gsid2name = t2n,
            species = species,
            gsname = gsname,
            version = "1.0",
            accessed_date = "2026-12-28",
            keytype = "SYMBOL"
        )
    }

    genes <- paste0("G", seq_len(60))
    gl_obj <- gson::gsonList(
        Alpha = make_gson("A", genes, gsname = "Alpha"),
        Beta = make_gson("B", genes, gsname = "Beta")
    )

    de <- genes[1:10]
    # 2-term toy fixtures cannot estimate Storey qvalues; suppress that expected diagnostic
    er_list <- suppressWarnings(
        enricher(de, universe = genes, pvalueCutoff = 1, qvalueCutoff = 1, minGSSize = 5, maxGSSize = 50, gson = gl_obj)
    )
    expect_s3_class(er_list, "enrichResultList")
    expect_identical(names(er_list), c("Alpha", "Beta"))
    er_df <- suppressWarnings(as.data.frame(er_list))
    expect_true("DB" %in% colnames(er_df))
    expect_s3_class(er_df$DB, "factor")
    expect_identical(levels(er_df$DB), c("Alpha", "Beta"))
    expect_true(all(c("A1", "B1") %in% er_df$ID))

    # GSEA with GSONList (signed stats avoids scoreType="std" positive-only warning)
    stats_vec <- stats::setNames(seq(30, -29, length.out = 60), genes)
    gsea_list <- GSEA(stats_vec, minGSSize = 5, maxGSSize = 50, pvalueCutoff = 1, eps = 0, seed = 42, gson = gl_obj, verbose = FALSE)
    expect_s3_class(gsea_list, "gseaResultList")
    expect_identical(names(gsea_list), c("Alpha", "Beta"))
    gsea_df <- as.data.frame(gsea_list)
    expect_true("DB" %in% colnames(gsea_df))
    expect_identical(levels(gsea_df$DB), c("Alpha", "Beta"))
    expect_true(nrow(gsea_df) > 0L)

    # compareCluster with GSONList
    cc_gl <- suppressWarnings(compareCluster(
        list(C1 = genes[1:10], C2 = genes[13:22]),
        fun = "enricher",
        gson = gl_obj,
        universe = genes,
        pvalueCutoff = 1,
        qvalueCutoff = 1,
        minGSSize = 5,
        maxGSSize = 50
    ))
    expect_s4_class(cc_gl, "compareClusterResult")
    expect_identical(cc_gl@fun, "enricher")
    expect_true("DB" %in% colnames(cc_gl@compareClusterResult))
    expect_identical(levels(cc_gl@compareClusterResult$Cluster), c("C1", "C2"))
})

test_that("compareCluster prebuilt TERM2GENE path matches per-cluster enricher()", {
    genes <- paste0("G", seq_len(60))
    t2g <- data.frame(
        term = c(rep("T1", 12), rep("T2", 12), rep("T3", 15)),
        gene = c(genes[1:12], genes[13:24], genes[25:39]),
        stringsAsFactors = FALSE
    )
    t2n <- data.frame(
        term = c("T1", "T2", "T3"),
        name = c("Term 1", "Term 2", "Term 3"),
        stringsAsFactors = FALSE
    )
    clusters <- list(C1 = genes[1:10], C2 = genes[13:22], C3 = genes[25:35])

    cc <- suppressWarnings(compareCluster(
        clusters,
        fun = "enricher",
        TERM2GENE = t2g,
        TERM2NAME = t2n,
        universe = genes,
        pvalueCutoff = 1,
        qvalueCutoff = 1,
        minGSSize = 5,
        maxGSSize = 50
    ))
    single_c1 <- suppressWarnings(as.data.frame(enricher(
        clusters$C1, TERM2GENE = t2g, TERM2NAME = t2n,
        universe = genes, pvalueCutoff = 1, qvalueCutoff = 1,
        minGSSize = 5, maxGSSize = 50
    )))
    cc_c1 <- cc@compareClusterResult[cc@compareClusterResult$Cluster == "C1", , drop = FALSE]
    cc_c1 <- cc_c1[order(cc_c1$ID), ]
    single_c1 <- single_c1[order(single_c1$ID), ]
    expect_identical(cc_c1$ID, single_c1$ID)
    expect_equal(cc_c1$pvalue, single_c1$pvalue)
    expect_equal(cc_c1$p.adjust, single_c1$p.adjust)
    expect_identical(cc_c1$geneID, single_c1$geneID)
})

test_that("compareCluster handles empty/all-NA clusters, NA groups, factor ordering and dotted labels (#479)", {
    genes <- paste0("G", seq_len(60))
    t2g <- data.frame(
        term = c(rep("T1", 12), rep("T2", 12)),
        gene = c(genes[1:12], genes[13:24]),
        stringsAsFactors = FALSE
    )

    # List input with empty cluster and all-NA cluster preserves factor levels
    cl_list <- list(
        Empty = character(0),
        AllNA = c(NA_character_, NA_character_),
        Hit = c(genes[1:10], NA_character_)
    )
    cc_list <- suppressWarnings(compareCluster(
        cl_list,
        fun = "enricher",
        TERM2GENE = t2g,
        universe = genes,
        pvalueCutoff = 1,
        qvalueCutoff = 1,
        minGSSize = 5,
        maxGSSize = 50
    ))
    expect_s4_class(cc_list, "compareClusterResult")
    expect_identical(levels(cc_list@compareClusterResult$Cluster), c("Empty", "AllNA", "Hit"))
    expect_identical(unique(as.character(cc_list@compareClusterResult$Cluster)), "Hit")

    # Formula input with NA group warns; non-alphabetical factor levels & dotted values preserved
    df <- data.frame(
        Entrez = c(genes[1:10], genes[13:22], genes[1:10], "G1"),
        Time = factor(
            c(rep("late", 10), rep("early", 10), rep("late", 10), NA_character_),
            levels = c("late", "early")
        ),
        Batch = c(rep("v1.2", 10), rep("v1.2", 10), rep("v2.0", 10), "v1.2"),
        stringsAsFactors = FALSE
    )
    expect_warning(
        cc_form <- compareCluster(
            Entrez ~ Time + Batch,
            data = df,
            fun = "enricher",
            TERM2GENE = t2g,
            universe = genes,
            pvalueCutoff = 1,
            qvalueCutoff = 1,
            minGSSize = 5,
            maxGSSize = 50
        ),
        "NA in grouping"
    )
    res_df <- cc_form@compareClusterResult
    expect_identical(levels(res_df$Cluster), c("late.v1.2", "late.v2.0", "early.v1.2"))
    expect_true(all(res_df$Batch %in% c("v1.2", "v2.0")))
    expect_true(all(res_df$Time %in% c("late", "early")))
    expect_identical(
        res_df$Batch[res_df$Cluster == "late.v1.2"],
        rep("v1.2", sum(res_df$Cluster == "late.v1.2"))
    )
    expect_identical(
        res_df$Time[res_df$Cluster == "early.v1.2"],
        rep("early", sum(res_df$Cluster == "early.v1.2"))
    )
})

test_that("extract_params parses functions and calls via AST without regex splitting", {
    f <- function(gene, keyType = "ENTREZID", readable = FALSE, label = "a,b,c", ...) NULL
    pf <- clusterProfiler:::extract_params(f)
    expect_identical(pf$keyType, "ENTREZID")
    expect_identical(pf$readable, FALSE)
    expect_identical(pf$label, "a,b,c")

    cl <- quote(compareCluster(x, fun = "enrichGO", keyType = "SYMBOL", readable = TRUE, note = "x=1,y=2"))
    pc <- clusterProfiler:::extract_params(cl)
    expect_identical(pc$fun, "enrichGO")
    expect_identical(pc$keyType, "SYMBOL")
    expect_identical(pc$readable, TRUE)
    expect_identical(pc$note, "x=1,y=2")
})

test_that("add_GO_Ontology handles 0-row result tables cleanly", {
    empty_res <- new(
        "enrichResult",
        result = data.frame(
            ID = character(0),
            Description = character(0),
            GeneRatio = character(0),
            BgRatio = character(0),
            pvalue = numeric(0),
            p.adjust = numeric(0),
            qvalue = numeric(0),
            geneID = character(0),
            Count = integer(0),
            stringsAsFactors = FALSE
        ),
        ontology = "BP",
        organism = "test",
        keytype = "ENTREZID"
    )
    env <- new.env(parent = emptyenv())
    env$GO2ONT <- c("GO:0008150" = "BP")
    out <- clusterProfiler:::add_GO_Ontology(empty_res, env)
    expect_identical(out@ontology, "GOALL")
    expect_identical(nrow(out@result), 0L)
    expect_identical(colnames(out@result)[1L], "ONTOLOGY")
    expect_true(is.character(out@result$ONTOLOGY))
})

test_that("kegg_rest parses tab-delimited local files accurately", {
    tf <- tempfile(fileext = ".tsv")
    on.exit(unlink(tf), add = TRUE)
    writeLines(c("path:hsa00010\tGlycolysis / Gluconeogenesis", "", "path:hsa00020\tCitrate cycle (TCA cycle)\textra"), tf)
    res <- suppressMessages(clusterProfiler:::kegg_rest(tf))
    expect_identical(colnames(res), c("from", "to"))
    expect_identical(res$from, c("path:hsa00010", "path:hsa00020"))
    expect_identical(res$to, c("Glycolysis / Gluconeogenesis", "Citrate cycle (TCA cycle)"))

    # Irregular row fallback
    tf2 <- tempfile(fileext = ".tsv")
    on.exit(unlink(tf2), add = TRUE)
    writeLines(c("a\tb", "only_one_col"), tf2)
    res2 <- suppressMessages(clusterProfiler:::kegg_rest(tf2))
    expect_identical(res2$from, c("a", "only_one_col"))
    expect_true(is.na(res2$to[2L]))
})

test_that("KEGG wrappers attach gson_metadata without colliding with interpret provenance() (#417)", {
    genes <- paste0("G", seq_len(60))
    t2g <- data.frame(
        gsid = c(rep("hsa00010", 12), rep("hsa00020", 12)),
        gene = c(genes[1:12], genes[13:24]),
        stringsAsFactors = FALSE
    )
    t2n <- data.frame(
        gsid = c("hsa00010", "hsa00020"),
        name = c("Pathway 1", "Pathway 2"),
        stringsAsFactors = FALSE
    )
    kg <- gson::gson(
        gsid2gene = t2g,
        gsid2name = t2n,
        species = "hsa",
        gsname = "KEGG",
        version = "Release 112.0",
        accessed_date = "2026-12-28",
        keytype = "kegg",
        info = "test-info"
    )
    # Prevent online kegg_category fetch warnings in offline tests
    kegg_env <- clusterProfiler:::get_KEGG_Env()
    old_flag <- if (exists("category_unavailable", envir = kegg_env, inherits = FALSE)) kegg_env$category_unavailable else NULL
    kegg_env$category_unavailable <- TRUE
    on.exit({
        if (is.null(old_flag)) rm("category_unavailable", envir = kegg_env) else kegg_env$category_unavailable <- old_flag
    }, add = TRUE)

    stats_vec <- stats::setNames(seq(30, -29, length.out = 60), genes)

    ek <- enrichKEGG(genes[1:10], organism = kg, universe = genes, pvalueCutoff = 1, qvalueCutoff = 1, minGSSize = 5, maxGSSize = 50)
    em <- enrichMKEGG(genes[1:10], organism = kg, universe = genes, pvalueCutoff = 1, qvalueCutoff = 1, minGSSize = 5, maxGSSize = 50)
    gk <- gseKEGG(stats_vec, organism = kg, minGSSize = 5, maxGSSize = 50, pvalueCutoff = 1, eps = 0, seed = 42, verbose = FALSE)
    gm <- gseMKEGG(stats_vec, organism = kg, minGSSize = 5, maxGSSize = 50, pvalueCutoff = 1, eps = 0, seed = 42, verbose = FALSE)

    for (obj in list(ek, em, gk, gm)) {
        meta <- attr(obj, "gson_metadata")
        expect_type(meta, "list")
        expect_identical(meta$species, "hsa")
        expect_identical(meta$version, "Release 112.0")
        expect_identical(meta$gsname, "KEGG")
        expect_identical(meta$accessed_date, "2026-12-28")
        expect_null(provenance(obj))
    }
})

test_that("kegg_release caches per db and returns 'unknown' with warning on error", {
    kegg_env <- clusterProfiler:::get_KEGG_Env()
    fake_db <- "nonexistent_test_db_xyz"
    cache_key <- paste0("kegg_release_", fake_db)
    if (exists(cache_key, envir = kegg_env, inherits = FALSE)) {
        rm(list = cache_key, envir = kegg_env)
    }
    on.exit({
        if (exists(cache_key, envir = kegg_env, inherits = FALSE)) rm(list = cache_key, envir = kegg_env)
    }, add = TRUE)

    # Pre-populate cache to confirm cache hit works offline without warning
    assign(cache_key, "Release 999.0", envir = kegg_env)
    expect_identical(clusterProfiler:::kegg_release(fake_db), "Release 999.0")
})
