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
        meta <- gson_metadata(obj)
        expect_identical(meta, attr(obj, "gson_metadata"))
        expect_type(meta, "list")
        expect_identical(meta$species, "hsa")
        expect_identical(meta$version, "Release 112.0")
        expect_identical(meta$gsname, "KEGG")
        expect_identical(meta$accessed_date, "2026-12-28")
        expect_null(provenance(obj))
    }
})

test_that("kegg_release warns and does not cache 'unknown' on transient error, then caches on retry", {
    kegg_env <- clusterProfiler:::get_KEGG_Env()
    fake_db <- "transient_test_db_xyz"
    cache_key <- paste0("kegg_release_", fake_db)
    if (exists(cache_key, envir = kegg_env, inherits = FALSE)) {
        rm(list = cache_key, envir = kegg_env)
    }
    on.exit({
        if (exists(cache_key, envir = kegg_env, inherits = FALSE)) rm(list = cache_key, envir = kegg_env)
    }, add = TRUE)

    # 1. Simulate network error via mocked yread: returns "unknown", warns, does NOT cache
    testthat::local_mocked_bindings(
        yread = function(url, ...) stop("simulated connection timeout"),
        .package = "yulab.utils"
    )
    expect_warning(
        rel_err <- clusterProfiler:::kegg_release(fake_db),
        "simulated connection timeout"
    )
    expect_identical(rel_err, "unknown")
    expect_false(exists(cache_key, envir = kegg_env, inherits = FALSE))

    # 2. Empty response without Release line: returns "unknown" without caching
    testthat::local_mocked_bindings(
        yread = function(url, ...) c("pathway   KEGG Pathway Database"),
        .package = "yulab.utils"
    )
    expect_identical(clusterProfiler:::kegg_release(fake_db), "unknown")
    expect_false(exists(cache_key, envir = kegg_env, inherits = FALSE))

    # 3. Subsequent successful response is cached and reused without calling yread again
    calls <- 0L
    testthat::local_mocked_bindings(
        yread = function(url, ...) {
            calls <<- calls + 1L
            c("pathway          KEGG Pathway Database", "path             Release 112.0+/12-29, Dec 26")
        },
        .package = "yulab.utils"
    )
    rel_ok1 <- clusterProfiler:::kegg_release(fake_db)
    rel_ok2 <- clusterProfiler:::kegg_release(fake_db)
    expect_identical(rel_ok1, "Release 112.0+/12-29, Dec 26")
    expect_identical(rel_ok2, rel_ok1)
    expect_identical(calls, 1L)
    expect_true(exists(cache_key, envir = kegg_env, inherits = FALSE))
})

test_that("compareCluster evaluates computed formula RHS terms and supports Entrez ~ 1", {
    df <- data.frame(
        Entrez = c("G1", "G2", "G3", "G4", "G5", "G6"),
        logFC = c(2.5, 1.8, -1.2, -2.4, 0.5, -0.5),
        Group = c("A", "A", "B", "B", "A", "B"),
        Batch = c("x1", "x2", "x1", "x2", "x1", "x2"),
        stringsAsFactors = FALSE
    )
    t2g <- data.frame(
        t = c("T1", "T1", "T2", "T2", rep("T3", 10), rep("T4", 10)),
        g = c("G1", "G2", "G3", "G4", paste0("G", 5:14), paste0("G", 6:15)),
        stringsAsFactors = FALSE
    )
    univ <- paste0("G", 1:30)

    # Computed grouping expression substr(Batch, 1, 1) collapses x1/x2 -> x
    cc_comp <- compareCluster(
        Entrez ~ Group + substr(Batch, 1, 1),
        data = df,
        fun = "enricher",
        TERM2GENE = t2g,
        universe = univ,
        minGSSize = 1,
        pvalueCutoff = 1,
        qvalueCutoff = 1
    )
    expect_s4_class(cc_comp, "compareClusterResult")
    expect_identical(names(cc_comp@geneClusters), c("A.x", "B.x"))
    expect_identical(levels(cc_comp@compareClusterResult$Cluster), c("A.x", "B.x"))
    expect_true("substr(Batch, 1, 1)" %in% colnames(cc_comp@compareClusterResult))
    expect_identical(unique(cc_comp@compareClusterResult[["substr(Batch, 1, 1)"]]), "x")

    # factor() with explicit reverse levels on RHS
    cc_fac <- compareCluster(
        Entrez ~ factor(Group, levels = c("B", "A")),
        data = df,
        fun = "enricher",
        TERM2GENE = t2g,
        universe = univ,
        minGSSize = 1,
        pvalueCutoff = 1,
        qvalueCutoff = 1
    )
    expect_identical(levels(cc_fac@compareClusterResult$Cluster), c("B", "A"))

    # Entrez ~ 1 (no grouping variable) produces a single cluster named "1"
    cc_one <- compareCluster(
        Entrez ~ 1,
        data = df,
        fun = "enricher",
        TERM2GENE = t2g,
        universe = univ,
        minGSSize = 1,
        pvalueCutoff = 1,
        qvalueCutoff = 1
    )
    expect_s4_class(cc_one, "compareClusterResult")
    expect_identical(names(cc_one@geneClusters), "1")
    expect_identical(levels(cc_one@compareClusterResult$Cluster), "1")
    expect_true(all(c("T1", "T2") %in% cc_one@compareClusterResult$ID))
})

test_that("gson_GO_local expands un-input ancestors for BP and ALL and pins deterministic row order", {
    skip_if_not_installed("GO.db")

    # GO:0006915 (apoptotic process, BP) has BP ancestors (e.g. GO:0008219, GO:0009987, GO:0008150)
    # GO:0005737 (cytoplasm, CC) has CC ancestors (e.g. GO:0005575, GO:0110165) not present in input
    annot <- data.frame(
        gene_id = c("G1", "G2", "G3"),
        go_id = c("GO:0006915", "GO:0006915", "GO:0005737"),
        stringsAsFactors = FALSE
    )

    g_bp <- gson_GO_local(annot, species = "test_sp", ont = "BP")
    expect_s4_class(g_bp, "GSON")
    expect_true("GO:0008150" %in% g_bp@gsid2gene$gsid)
    expect_false("GO:0005737" %in% g_bp@gsid2gene$gsid)
    expect_false("all" %in% g_bp@gsid2gene$gsid)
    expect_identical(anyDuplicated(paste(g_bp@gsid2gene$gsid, g_bp@gsid2gene$gene, sep = "\037")), 0L)
    # Direct rows appear first in input order
    expect_identical(g_bp@gsid2gene$gsid[1:2], c("GO:0006915", "GO:0006915"))
    expect_identical(g_bp@gsid2gene$gene[1:2], c("G1", "G2"))

    g_all <- gson_GO_local(annot, species = "test_sp", ont = "ALL")
    expect_s4_class(g_all, "GSON")
    expect_true(all(c("GO:0008150", "GO:0005575") %in% g_all@gsid2gene$gsid))
    expect_false("all" %in% g_all@gsid2gene$gsid)
    expect_identical(anyDuplicated(paste(g_all@gsid2gene$gsid, g_all@gsid2gene$gene, sep = "\037")), 0L)
    # Direct rows (1..3) come first, followed by ancestor rows ordered by sorted parent go_id (GO:0005737 before GO:0006915)
    expect_identical(g_all@gsid2gene$gsid[1:3], c("GO:0006915", "GO:0006915", "GO:0005737"))
    expect_identical(g_all@gsid2gene$gene[1:3], c("G1", "G2", "G3"))
    expect_identical(g_all@gsid2gene$gene[4], "G3")
    expect_true(all(g_all@gsid2gene$gsid %in% g_all@gsid2name$gsid))
})

test_that("as.data.frame.enrichResultList handles heterogeneous columns and factor levels cleanly", {
    r1 <- methods::new(
        "enrichResult",
        result = data.frame(
            ID = "T1",
            Description = "Term 1",
            GeneRatio = "2/2",
            BgRatio = "2/10",
            pvalue = 0.01,
            p.adjust = 0.01,
            qvalue = 0.01,
            geneID = "G1/G2",
            Count = 2L,
            tag = factor("alpha", levels = c("alpha", "beta")),
            extra_only_1 = 42L,
            stringsAsFactors = FALSE
        ),
        pvalueCutoff = 1,
        pAdjustMethod = "BH",
        qvalueCutoff = 1
    )
    r2 <- methods::new(
        "enrichResult",
        result = data.frame(
            ID = "T2",
            Description = "Term 2",
            GeneRatio = "2/2",
            BgRatio = "2/10",
            pvalue = 0.02,
            p.adjust = 0.02,
            qvalue = 0.02,
            geneID = "G3/G4",
            Count = 2L,
            tag = factor("gamma", levels = c("gamma")),
            extra_only_2 = "ok",
            stringsAsFactors = FALSE
        ),
        pvalueCutoff = 1,
        pAdjustMethod = "BH",
        qvalueCutoff = 1
    )
    el <- structure(list(DB_A = r1, DB_B = r2), class = "enrichResultList")
    df <- as.data.frame(el)
    expect_s3_class(df, "data.frame")
    expect_identical(nrow(df), 2L)
    expect_identical(levels(df$DB), c("DB_A", "DB_B"))
    expect_identical(as.character(df$tag), c("alpha", "gamma"))
    expect_identical(df$extra_only_1, c(42L, NA_integer_))
    expect_identical(df$extra_only_2, c(NA_character_, "ok"))
})

