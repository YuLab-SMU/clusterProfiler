#' GO Enrichment Analysis of a gene set.
#' Given a vector of genes, this function will return the enrichment GO
#' categories after FDR control.
#'
#'
#' @param gene a vector of entrez gene id.
#' @param OrgDb OrgDb
#' @param keyType keytype of input gene
#' @param ont One of "BP", "MF", and "CC" subontologies, or "ALL" for all three.
#' @inheritParams enricher
#' @param minGSSize minimal size of genes annotated by Ontology term for testing.
#' @param maxGSSize maximal size of genes annotated for testing
#' @param readable whether mapping gene ID to gene Name
#' @param pool If ont='ALL', whether pool 3 GO sub-ontologies
#' @param evidence optional character vector of GO evidence codes to keep (for
#'   example `c("IDA", "IPI", "IMP")`, or `"IEA"` for electronic annotations
#'   only). When supplied, annotations carrying any other evidence code are
#'   dropped before the analysis — useful to avoid circular reasoning (dropping
#'   `IEP` when the gene sets come from co-expression clustering) or to keep only
#'   manually reviewed annotations (dropping `IEA`). Because the annotation
#'   changes, so does the background, so the resulting terms are not simply a
#'   subset of the unfiltered run. Filtered runs are not cached, so they rebuild
#'   the annotation each time. `NULL` (default) uses every annotation.
#' @return An \code{enrichResult} instance.
#' @importClassesFrom enrichit enrichResult
#' @importFrom enrichit setReadable
#' @importFrom utils stack
#' @seealso [enrichResult-class], [compareCluster]
#' @keywords manip
#' @export
#' @author Guangchuang Yu \url{https://yulab-smu.top}
#' @examples
#' \dontrun{
#'   data(geneList, package = "DOSE")
#' 	de <- names(geneList)[1:100]
#' 	yy <- enrichGO(de, 'org.Hs.eg.db', ont="BP", pvalueCutoff=0.01)
#' 	head(yy)
#' }
enrichGO <- function(
    gene,
    OrgDb,
    keyType = "ENTREZID",
    ont = "MF",
    pvalueCutoff = 0.05,
    pAdjustMethod = "BH",
    universe,
    qvalueCutoff = 0.2,
    minGSSize = 10,
    maxGSSize = 500,
    readable = FALSE,
    pool = FALSE,
    evidence = NULL
) {
    has_universe <- !missing(universe)
    universe_value <- if (has_universe) universe else NULL

    ont <- toupper(ont)
    ont <- match.arg(ont, c("BP", "MF", "CC", "ALL"))

    ## Historical context for this dispatch -- do not simplify it back to an
    ## input-dependent Entrez/native branch:
    ##
    ## * #805 (ACCNUM memory boom): get_GO_data() builds a GSON in the
    ##   requested keyType via mapIds(GOALL -> keyType). For ACCNUM,
    ##   org.Hs.eg.db has 1,011,216 accessions for 47,260 Entrez genes
    ##   (mean 21.4 accessions/gene, max 6,429). Mapping GO terms to ACCNUM
    ##   expands the ~1.12M BP (Entrez, GO) pairs to ~63M rows and takes
    ##   ~64GB of R memory. Therefore a native-keyType GSON must never be
    ##   built for ACCNUM; the work has to happen in Entrez/canonical space.
    ## * #816: after #805, `universe` also had to be mapped to Entrez.
    ##   Leaving it in TAIR left no intersection with the Entrez gene sets and
    ##   the call returned NULL ("No gene sets have size ...").
    ## * #823: not every OrgDb has an ENTREZID keytype (e.g. custom non-model
    ##   organism OrgDbs). Those OrgDbs cannot take the Entrez shortcut and
    ##   must keep the native-keyType path below (`get_GO_data()` + ora_gson),
    ##   which is why this branch requires "ENTREZID" %in% keytypes(OrgDb).
    ## * #829: the #805 shortcut silently dropped query genes that had no
    ##   ENTREZID, and setReadable() overwrote @keytype. The hybrid path was
    ##   introduced to retain those genes; this unified canonical path keeps
    ##   the same guarantee.
    ## * #836: the old fast/hybrid split depended on whether *every* input ID
    ##   mapped to EntrezID. Adding one unmappable ID (e.g. "NOT_A_LOCUS")
    ##   changed the implicit background in org.At.tair.db from 21,006
    ##   Entrez-only loci to 21,192 BP-annotated TAIR loci, and changed the
    ##   ont = "ALL" metadata. The gene-set object must depend only on
    ##   (OrgDb, keyType, ont), never on whether one input ID happens to map.
    ##   That is why all non-ENTREZID + ENTREZID-capable calls now go through
    ##   the single canonical implementation below, instead of choosing a
    ##   path per input.
    if (keyType != "ENTREZID" &&
        "ENTREZID" %in% keytypes(yulab.utils::load_OrgDb(OrgDb))) {
        return(enrichGO_canonical(
            gene = gene,
            OrgDb = OrgDb,
            keyType = keyType,
            ont = ont,
            pvalueCutoff = pvalueCutoff,
            pAdjustMethod = pAdjustMethod,
            universe = universe_value,
            has_universe = has_universe,
            qvalueCutoff = qvalueCutoff,
            minGSSize = minGSSize,
            maxGSSize = maxGSSize,
            readable = readable,
            pool = pool,
            evidence = evidence
        ))
    }

    GO_DATA <- get_GO_data(OrgDb, ont, keyType, evidence = evidence)

    if (missing(universe)) {
        universe <- NULL
    }

    if (ont == "ALL" && !pool) {
        lres <- lapply(c("BP", "CC", "MF"), function(ont) {
            suppressMessages(enrichGO(
                gene,
                OrgDb,
                keyType,
                ont,
                pvalueCutoff,
                pAdjustMethod,
                universe,
                qvalueCutoff,
                minGSSize,
                maxGSSize,
                evidence = evidence
            ))
        })

        lres <- lres[!vapply(lres, is.null, logical(1))]
        if (length(lres) == 0) {
            return(NULL)
        }

        res <- merge_enrich_go_results(lres)
    } else {
        res <- enrichit::ora_gson(
            gene,
            pvalueCutoff = pvalueCutoff,
            pAdjustMethod = pAdjustMethod,
            universe = universe,
            qvalueCutoff = qvalueCutoff,
            minGSSize = minGSSize,
            maxGSSize = maxGSSize,
            gson = GO_DATA
        )

        if (is.null(res)) {
            return(res)
        }
    }
    if (keyType == 'SYMBOL') {
        res@readable <- TRUE
    }
    res@keytype <- keyType
    res@organism <- get_organism(OrgDb)
    if (readable) {
        res <- setReadable(res, OrgDb)
    }
    res@ontology <- ont

    if (ont == "ALL") {
        res <- add_GO_Ontology(res, GO_DATA)
    }
    return(res)
}

## Single enrichment path for a non-ENTREZID keyType on an OrgDb that has
## ENTREZID. See the historical context in enrichGO() above (#805, #816, #823,
## #829, #836).
##
## Internal "canonical gene space":
##   E:<entrez>            a source ID that maps to an Entrez gene
##   N:<keyType>:<native>  a source ID with no EntrezID
## One Entrez gene is one unit even when several source IDs map to it
## (e.g. many ACCNUMs per gene); this keeps ACCNUM canonical and memory-bounded
## and matches the existing ACCNUM == Entrez expectation (#805/#829).
## The mapping and GSON are built once per (organism, keyType, ont), so the
## default background is the complete annotated keyType space (#836).
enrichGO_canonical <- function(gene, OrgDb, keyType, ont, pvalueCutoff,
                               pAdjustMethod, universe, has_universe,
                               qvalueCutoff, minGSSize, maxGSSize,
                               readable, pool, evidence) {
    OrgDb <- yulab.utils::load_OrgDb(OrgDb)
    gene_ids <- unique(as.character(gene))
    universe_ids <- if (has_universe && !is.null(universe)) {
        unique(as.character(universe))
    } else {
        NULL
    }

    ## `ont = "ALL"` with pool = FALSE historically runs BP, CC and MF
    ## separately and binds the tables (each has its own annotation universe);
    ## pool = TRUE runs one combined ORA. Keep that contract on the canonical
    ## path too. The post-merge @ontology / ONTOLOGY-column fix is applied
    ## below for *both* the merged and the single-ontology results (#836).
    if (ont == "ALL" && !pool) {
        lres <- lapply(c("BP", "CC", "MF"), function(one_ont) {
            suppressMessages(enrichGO_canonical_one(
                gene_ids = gene_ids,
                OrgDb = OrgDb,
                keyType = keyType,
                ont = one_ont,
                pvalueCutoff = pvalueCutoff,
                pAdjustMethod = pAdjustMethod,
                universe_ids = universe_ids,
                qvalueCutoff = qvalueCutoff,
                minGSSize = minGSSize,
                maxGSSize = maxGSSize,
                readable = readable,
                evidence = evidence
            ))
        })
        lres <- lres[!vapply(lres, is.null, logical(1))]
        if (!length(lres)) {
            return(NULL)
        }
        res <- merge_enrich_go_results(lres)
        res@ontology <- "ALL"
        res <- add_GO_Ontology(res, unique(as.character(res@result$ID)))
        return(res)
    }

    enrichGO_canonical_one(
        gene_ids = gene_ids,
        OrgDb = OrgDb,
        keyType = keyType,
        ont = ont,
        pvalueCutoff = pvalueCutoff,
        pAdjustMethod = pAdjustMethod,
        universe_ids = universe_ids,
        qvalueCutoff = qvalueCutoff,
        minGSSize = minGSSize,
        maxGSSize = maxGSSize,
        readable = readable,
        evidence = evidence
    )
}

## Run one ontology in the canonical gene space.
enrichGO_canonical_one <- function(gene_ids, OrgDb, keyType, ont,
                                   pvalueCutoff, pAdjustMethod, universe_ids,
                                   qvalueCutoff, minGSSize, maxGSSize,
                                   readable, evidence) {
    canonical <- build_canonical_go_data(
        OrgDb = OrgDb,
        ont = ont,
        keyType = keyType,
        evidence = evidence
    )

    gene_internal <- canonical_ids_for_input(
        gene_ids, canonical$mapping, keyType
    )
    if (!length(gene_internal)) {
        message("--> No gene can be mapped....")
        return(NULL)
    }

    universe_internal <- NULL
    if (!is.null(universe_ids)) {
        universe_internal <- canonical_ids_for_input(
            universe_ids, canonical$mapping, keyType
        )
        if (!length(universe_internal)) {
            message("--> No universe can be mapped....")
            return(NULL)
        }
    } else {
        ## Let ora_gson() use the GSON's full canonical gene space as the
        ## default background. It is the same space regardless of the input
        ## list (#836). The message wording is kept from the old hybrid path so
        ## users see which background was implicitly selected (some tests and
        ## callers suppress it with suppressMessages()).
        universe_internal <- NULL
        message(
            "--> No universe supplied; using ",
            length(unique(canonical$gson@gsid2gene$gene)),
            " genes with ", ont,
            " annotations as the background."
        )
    }

    res <- enrichit::ora_gson(
        gene_internal,
        pvalueCutoff = pvalueCutoff,
        pAdjustMethod = pAdjustMethod,
        universe = universe_internal,
        qvalueCutoff = qvalueCutoff,
        minGSSize = minGSSize,
        maxGSSize = maxGSSize,
        gson = canonical$gson
    )
    if (is.null(res)) {
        return(NULL)
    }

    res@organism <- get_organism(OrgDb)
    res@ontology <- ont
    res@keytype <- keyType
    ## restores gene IDs from E:/N: back to the user's keyType; @keytype is set
    ## after restoration because setReadable()/EXTID2NAME() can overwrite it
    ## (the #829 regression).
    res <- restore_canonical_result(
        res,
        OrgDb = OrgDb,
        keyType = keyType,
        mapping = canonical$mapping,
        readable = readable
    )
    ## Old hybrid path returned early for ont="ALL" && !pool, before the main
    ## path set @ontology and added the ONTOLOGY column (issue #836). Both
    ## merged and pooled ALL results now run through the same finalization.
    if (ont == "ALL") {
        res <- add_GO_Ontology(res, canonical$gson)
    }
    res
}

## Bind per-ontology enrichResult objects for `ont = "ALL", pool = FALSE`.
## Kept as a helper so the canonical and the ENTREZID/no-ENTREZID main path
## share identical merge semantics. The caller is responsible for the
## @ontology = "ALL" / ONTOLOGY-column finalization (see #836).
merge_enrich_go_results <- function(lres) {
    df <- do.call("rbind", lapply(lres, as.data.frame))
    geneSets <- lres[[1]]@geneSets
    if (length(lres) > 1) {
        for (i in 2:length(lres)) {
            geneSets <- append(geneSets, lres[[i]]@geneSets)
        }
    }
    res <- lres[[1]]
    res@result <- df
    res@geneSets <- geneSets
    res
}

canonical_cache_key <- function(org, ont, keyType) {
    if (length(org) != 1L || is.na(org) ||
        length(ont) != 1L || is.na(ont) ||
        length(keyType) != 1L || is.na(keyType)) {
        return(NULL)
    }
    paste(org, ont, keyType, sep = "|")
}

canonical_mapping_key <- function(org, keyType) {
    if (length(org) != 1L || is.na(org) ||
        length(keyType) != 1L || is.na(keyType)) {
        return(NULL)
    }
    paste(org, keyType, sep = "|")
}

lru_cache_get <- function(env, store_name, key) {
    if (is.null(key) || !exists(store_name, envir = env, inherits = FALSE)) {
        return(NULL)
    }
    store <- get(store_name, envir = env)
    if (!key %in% names(store)) {
        return(NULL)
    }
    assign(store_name,
           store[c(setdiff(names(store), key), key)],
           envir = env)
    store[[key]]
}

lru_cache_put <- function(env, store_name, key, value, max_n = 3L) {
    if (is.null(key)) {
        return(invisible(NULL))
    }
    store <- if (exists(store_name, envir = env, inherits = FALSE)) {
        get(store_name, envir = env)
    } else {
        list()
    }
    store <- store[setdiff(names(store), key)]
    store[[key]] <- value
    if (length(store) > max_n) {
        store <- store[-seq_len(length(store) - max_n)]
    }
    assign(store_name, store, envir = env)
    invisible(NULL)
}

## -- canonical caches -------------------------------------------------------
## Two caches, both bounded LRU and both in the package GO environment:
##
## * canonicalMapping: keyType -> Entrez mapping, keyed by (organism, keyType).
##   Building it is the expensive step for wide keyTypes: org.Hs.eg.db ACCNUM
##   has 1,011,216 keys -> 1,012,084 select rows, ~80MB and ~12s in one SQL
##   call; it is independent of ont/evidence, so every call reuses it.
## * canonicalBuilt: the assembled canonical GSON, keyed by
##   (organism, ont, keyType). It deliberately does NOT depend on gene/universe,
##   so an explicit universe also gets a cache hit. Before #836 the old hybrid
##   object was built from `gene + universe` when an explicit universe was
##   supplied, while the no-universe branch used all keyType keys; that made
##   the implicit background depend on call shape as well as on input ID
##   mappability.
##
## Unidentifiable organisms (get_organism() -> NA, e.g. some AnnotationHub
## OrgDbs) get no cache key. Evidence-filtered GSONs are never cached (same
## rule as get_GO_data()) so a filtered run can never poison the unfiltered
## cache. Three entries hold BP, CC and MF -- the usual working set (#829/#836).
canonical_mapping_get <- function(GO_Env, org, keyType) {
    lru_cache_get(GO_Env, "canonicalMapping",
                  canonical_mapping_key(org, keyType))
}

canonical_mapping_put <- function(GO_Env, org, keyType, value) {
    lru_cache_put(GO_Env, "canonicalMapping",
                  canonical_mapping_key(org, keyType), value)
}

canonical_built_get <- function(GO_Env, org, ont, keyType) {
    lru_cache_get(GO_Env, "canonicalBuilt",
                  canonical_cache_key(org, ont, keyType))
}

canonical_built_put <- function(GO_Env, org, ont, keyType, value) {
    lru_cache_put(GO_Env, "canonicalBuilt",
                  canonical_cache_key(org, ont, keyType), value)
}

## Map the complete keyType key space to Entrez and remember which keys have
## no EntrezID. The complete mapping (not just the current gene list) is
## needed so the default background is identical for every input list (#836);
## the native-only set lets build_canonical_go_data() add their annotations
## without ever expanding GO terms to the full keyType (the #805 memory trap).
get_canonical_mapping <- function(OrgDb, keyType, GO_Env, org) {
    cached <- canonical_mapping_get(GO_Env, org, keyType)
    if (!is.null(cached)) {
        return(cached)
    }
    all_keys <- unique(as.character(AnnotationDbi::keys(OrgDb, keytype = keyType)))
    mapping <- map_keytype_to_entrez(all_keys, keyType, OrgDb, chunk_size = 1e6L)
    native_ids <- setdiff(all_keys, unique(as.character(mapping$source)))
    result <- list(mapping = mapping, native_ids = native_ids)
    canonical_mapping_put(GO_Env, org, keyType, result)
    result
}

## Chunked keyType -> ENTREZID mapping. chunk_size used to be 50,000, which
## made the 1M-key ACCNUM mapping run 21 separate AnnotationDbi::select()
## queries (~58s vs ~12s for one query of 1M keys; the resulting frame is only
## ~80MB). 1e6 keeps the SQL round trips down while still bounding memory for
## pathologically large key spaces. Do not go back to a small chunk size
## without re-measuring ACCNUM (#805).
map_keytype_to_entrez <- function(ids, fromType, OrgDb, chunk_size = 1e6L) {
    ids <- unique(as.character(ids))
    ids <- ids[!is.na(ids)]
    if (!length(ids)) {
        return(data.frame(source = character(), entrez = character(),
                          stringsAsFactors = FALSE))
    }

    chunks <- split(ids, ceiling(seq_along(ids) / chunk_size))
    mapped <- lapply(chunks, function(chunk) {
        x <- suppressWarnings(suppressMessages(
            AnnotationDbi::select(
                OrgDb,
                keys = chunk,
                keytype = fromType,
                columns = "ENTREZID"
            )
        ))
        if (!nrow(x) || !fromType %in% names(x) || !"ENTREZID" %in% names(x)) {
            return(NULL)
        }
        x <- x[, c(fromType, "ENTREZID"), drop = FALSE]
        colnames(x) <- c("source", "entrez")
        x
    })
    mapped <- mapped[!vapply(mapped, is.null, logical(1))]
    if (!length(mapped)) {
        return(data.frame(source = character(), entrez = character(),
                          stringsAsFactors = FALSE))
    }

    mapped <- unique(do.call(rbind, mapped))
    mapped <- mapped[!is.na(mapped$source) & !is.na(mapped$entrez), , drop = FALSE]
    mapped$source <- as.character(mapped$source)
    mapped$entrez <- as.character(mapped$entrez)
    mapped
}

## Translate user IDs into canonical internal IDs. A source key may map to
## several Entrez genes; every match is kept, in mapping order. Unmapped IDs
## become N:<keyType>:<id> so they remain in @gene (the #829 fix) but cannot
## enter any gene set. Only the requested ids are looked up, rather than
## splitting a 1M-row ACCNUM mapping on every compareCluster cluster.
canonical_ids_for_input <- function(ids, mapping, keyType) {
    ids <- unique(as.character(ids))
    if (!length(ids)) {
        return(character())
    }

    ## Restrict the mapping to the requested ids once, then split only that
    ## small table. Splitting a full 1M-row ACCNUM mapping per cluster was
    ## needlessly expensive. A source id may map to several Entrez ids, so the
    ## lookup keeps every match, in mapping order.
    hit <- mapping$source %in% ids
    if (!any(hit)) {
        return(unique(paste0("N:", keyType, ":", ids)))
    }
    by_source <- split(mapping$entrez[hit], mapping$source[hit])
    out <- lapply(ids, function(id) {
        entrez <- unique(by_source[[id]])
        if (length(entrez)) {
            paste0("E:", entrez)
        } else {
            paste0("N:", keyType, ":", id)
        }
    })
    unique(unlist(out, use.names = FALSE))
}

## Build the single gene-set object used by all non-ENTREZID calls:
##   * Entrez annotations from the cached Entrez GSON, prefixed E:, restricted
##     to Entrez genes reachable from this keyType. Restricting matters: the
##     old #805 fast path used all Entrez annotations, which over-counted the
##     background for keyTypes that do not cover every Entrez gene (e.g.
##     org.Hs.eg.db ENSEMBL has 234 BP-annotated Entrez genes with no Ensembl
##     key); the old pre-#805 native path did not include those either.
##   * native-only annotations via a direct select() over only the keys with no
##     EntrezID (186 BP-annotated TAIR loci out of 21,192; 698 native-only TAIR
##     keys in total). Never map all GO terms onto the full keyType -- that is
##     the #805 ACCNUM ~63M-row / ~64GB explosion.
##   * term names from GO2TERM for all assembled terms: the Entrez GSON has no
##     Description for terms annotated only to native-only loci (6 BP terms in
##     org.At.tair.db), so reusing entrez_gson@gsid2name would leave NAs.
##
## The result depends only on (OrgDb, keyType, ont), never on `gene` or
## `universe`; that is the structural fix for the input-dependent background
## and ont="ALL" metadata in #836. Evidence-filtered builds are not cached.
build_canonical_go_data <- function(OrgDb, ont, keyType, evidence = NULL) {
    OrgDb <- yulab.utils::load_OrgDb(OrgDb)
    org <- get_organism(OrgDb)
    cacheable <- is.null(evidence)
    GO_Env <- get_GO_Env()
    if (cacheable) {
        cached <- canonical_built_get(GO_Env, org, ont, keyType)
        if (!is.null(cached)) {
            return(cached)
        }
    }

    ## The canonical object depends only on the OrgDb key space, never on the
    ## queried gene list, so every call with the same (organism, ont, keyType)
    ## shares one build (including calls with an explicit universe).
    map_info <- get_canonical_mapping(OrgDb, keyType, GO_Env, org)
    mapping <- map_info$mapping
    mapped_entrez <- unique(as.character(mapping$entrez))
    native_ids <- map_info$native_ids

    entrez_gson <- get_GO_data(
        OrgDb,
        ont = ont,
        keytype = "ENTREZID",
        evidence = evidence
    )
    entrez_anno <- unique(entrez_gson@gsid2gene[, c("gsid", "gene"), drop = FALSE])
    entrez_anno$gene <- as.character(entrez_anno$gene)
    ## Keep only Entrez genes reachable from this keyType. This is the gene
    ## space the user can actually name with `keyType`; it also avoids silently
    ## widening the default background with genes that have no keyType key.
    entrez_anno <- entrez_anno[entrez_anno$gene %in% mapped_entrez, , drop = FALSE]
    entrez_anno$gene <- paste0("E:", as.character(entrez_anno$gene))

    native_anno <- data.frame(
        gsid = character(),
        gene = character(),
        stringsAsFactors = FALSE
    )
    if (length(native_ids)) {
        columns <- c("GOALL", "ONTOLOGYALL")
        if (!is.null(evidence)) {
            columns <- c(columns, "EVIDENCEALL")
        }
        native <- tryCatch(
            suppressWarnings(suppressMessages(
                AnnotationDbi::select(
                    OrgDb,
                    keys = native_ids,
                    keytype = keyType,
                    columns = columns
                )
            )),
            error = function(e) data.frame()
        )
        if (nrow(native)) {
            native <- native[!is.na(native$GOALL) &
                             !is.na(native$ONTOLOGYALL), , drop = FALSE]
            if (ont != "ALL") {
                native <- native[native$ONTOLOGYALL == ont, , drop = FALSE]
            }
            if (!is.null(evidence) && "EVIDENCEALL" %in% names(native)) {
                native <- native[native$EVIDENCEALL %in% evidence, , drop = FALSE]
            }
            if (nrow(native)) {
                native_anno <- unique(data.frame(
                    gsid = as.character(native$GOALL),
                    gene = paste0("N:", keyType, ":",
                                  as.character(native[[keyType]])),
                    stringsAsFactors = FALSE
                ))
            }
        }
    }

    gsid2gene <- unique(rbind(entrez_anno, native_anno))
    if (!nrow(gsid2gene)) {
        stop("No GO annotation is available for the requested canonical key space.")
    }

    ## Entrez-space GSON does not contain terms that are annotated only to
    ## native-only loci (6 BP terms in org.At.tair.db), so take names from the
    ## GO term table for every assembled term.
    termmap <- get_GO2TERM_table()
    gsid2name <- termmap[termmap$go_id %in% unique(gsid2gene$gsid), , drop = FALSE]
    colnames(gsid2name) <- c("gsid", "name")

    canonical_gson <- gson::gson(
        gsid2gene = gsid2gene,
        gsid2name = gsid2name,
        species = entrez_gson@species,
        gsname = entrez_gson@gsname,
        version = entrez_gson@version,
        accessed_date = entrez_gson@accessed_date,
        keytype = keyType
    )

    result <- list(gson = canonical_gson, mapping = mapping)
    if (cacheable) {
        canonical_built_put(GO_Env, org, ont, keyType, result)
    }
    result
}

## Internal canonical ID -> user-facing source label. For an E: unit the
## reverse mapping picks one representative source key (mapping order); this is
## the intentional gene-unit contract for many-to-one keyTypes such as ACCNUM
## (multiple accessions of one gene collapse to one unit; #805/#829).
canonical_source_labels <- function(ids, mapping, keyType) {
    ids <- as.character(ids)
    labels <- ids
    native <- startsWith(ids, paste0("N:", keyType, ":"))
    labels[native] <- sub(paste0("^N:", keyType, ":"), "", ids[native])

    entrez <- startsWith(ids, "E:")
    if (any(entrez)) {
        e <- sub("^E:", "", ids[entrez])
        reverse <- mapping$source[match(e, mapping$entrez)]
        reverse[is.na(reverse)] <- e[is.na(reverse)]
        labels[entrez] <- reverse
    }
    names(labels) <- ids
    labels
}

## Labels for readable=TRUE / SYMBOL results: use SYMBOL for both E: and N:
## units, falling back to the source label when the OrgDb has no symbol.
canonical_symbol_labels <- function(ids, source_labels, mapping, OrgDb, keyType) {
    symbols <- source_labels[ids]
    entrez <- startsWith(ids, "E:")
    native <- startsWith(ids, paste0("N:", keyType, ":"))

    if (any(native)) {
        native_ids <- source_labels[ids[native]]
        native_names <- tryCatch(
            enrichit::EXTID2NAME(OrgDb, native_ids, keyType, "SYMBOL"),
            error = function(e) setNames(native_ids, native_ids)
        )
        symbols[native] <- unname(native_names[native_ids])
    }

    if (any(entrez)) {
        e <- sub("^E:", "", ids[entrez])
        mapped_source <- mapping$source[match(e, mapping$entrez)]
        have_source <- !is.na(mapped_source)
        if (any(have_source)) {
            source_names <- tryCatch(
                enrichit::EXTID2NAME(
                    OrgDb,
                    mapped_source[have_source],
                    keyType,
                    "SYMBOL"
                ),
                error = function(e) setNames(
                    mapped_source[have_source],
                    mapped_source[have_source]
                )
            )
            symbols[which(entrez)[have_source]] <-
                unname(source_names[mapped_source[have_source]])
        }
        if (any(!have_source)) {
            entrez_names <- tryCatch(
                enrichit::EXTID2NAME(
                    OrgDb,
                    e[!have_source],
                    "ENTREZID",
                    "SYMBOL"
                ),
                error = function(err) setNames(e[!have_source], e[!have_source])
            )
            symbols[which(entrez)[!have_source]] <-
                unname(entrez_names[e[!have_source]])
        }
    }
    names(symbols) <- ids
    symbols
}

## Translate the internal E:/N: result back to the user's keyType. @keytype is
## assigned here (not before) because setReadable()/EXTID2NAME() can overwrite
## it -- the #829 regression. @readable mirrors the historical rule that
## SYMBOL results are readable even when readable = FALSE.
restore_canonical_result <- function(x, OrgDb, keyType, mapping, readable) {
    internal <- unique(c(
        as.character(x@gene),
        as.character(x@universe),
        unlist(x@geneSets, use.names = FALSE)
    ))
    internal <- internal[!is.na(internal)]
    source_labels <- canonical_source_labels(internal, mapping, keyType)
    symbol_labels <- canonical_symbol_labels(
        internal, source_labels, mapping, OrgDb, keyType
    )

    gc <- geneInCategory(x)
    if (length(gc)) {
        values <- if (readable || keyType == "SYMBOL") {
            symbol_labels
        } else {
            source_labels
        }
        x@result$geneID <- map_gene_set_labels(gc, values)$gene_id
    }

    x@geneSets <- map_gene_set_labels(x@geneSets, source_labels)$sets
    result_gene_ids <- unique(unlist(strsplit(
        as.character(x@result$geneID), "/", fixed = TRUE
    )))
    x@gene <- unique(c(
        unname(source_labels[as.character(x@gene)]),
        unlist(x@geneSets, use.names = FALSE),
        result_gene_ids
    ))
    x@universe <- unique(unname(source_labels[as.character(x@universe)]))
    x@gene2Symbol <- symbol_labels
    x@keytype <- keyType
    x@readable <- isTRUE(readable) || keyType == "SYMBOL"
    x
}

#' Map the gene IDs of many gene sets in one pass
#'
#' `restore_canonical_result()` translates the IDs inside every gene set back
#' to the source keyType. Doing that with
#' one `labels[ids]` + `unname()` per set is cheap per set and expensive in
#' aggregate: on a BP result with ~5,900 tested sets (390k ID slots) it cost
#' 7.5 s per call, measured 2026-10-18, and `compareCluster()` calls it once per
#' cluster. This maps the concatenated IDs once, splits the result back by the
#' original set lengths, and preserves both the list names (GO ids) and the
#' empty sets. Output is byte-identical to the per-set loop (pinned by a test).
#'
#' @param ids_list named list of character ID vectors, one per gene set
#' @param labels named character vector mapping internal ID -> label
#' @return list(sets = named list of unique labels, gene_id = named vector of
#'   "/"-joined labels)
#' @noRd
map_gene_set_labels <- function(ids_list, labels) {
    if (!length(ids_list)) {
        return(list(sets = list(), gene_id = character()))
    }
    all_ids <- unlist(ids_list, use.names = FALSE)
    mapped <- unname(labels[as.character(all_ids)])
    group <- rep(seq_along(ids_list), lengths(ids_list))
    parts <- split(mapped, factor(group, levels = seq_along(ids_list)), drop = FALSE)
    sets <- lapply(parts, unique)
    names(sets) <- names(ids_list)
    gene_id <- vapply(parts, function(ids) {
        paste0(unique(ids), collapse = "/")
    }, character(1))
    names(gene_id) <- names(ids_list)
    list(sets = sets, gene_id = gene_id)
}

#' Can the cached GO annotation serve this request?
#'
#' Compares a requested `(OrgDb organism, keytype)` against what is already
#' in the package's GO data environment.
#'
#' The cache always holds the **all-ontology** annotation, and `ont` is
#' deliberately not part of the key: a stored all-ontology annotation is a
#' superset of every single-ontology view, which is filtered per call by
#' `get_GO_data()`. Keying the cache on `ont` evicted the annotation whenever a
#' session switched ontology — BP then MF then BP paid the full
#' `AnnotationDbi::mapIds(GOALL → keytype)` rebuild twice, 22.3 s per miss on
#' human SYMBOL (2026-10-27); five alternating BP/MF `enrichGO()` calls took
#' 85.5 s and 11.9 s after the key change.
#'
#' Every comparison goes through `isTRUE()`: `get_organism()` returns `NA` for an
#' OrgDb it cannot identify — an AnnotationHub OrgDb, for instance — and a bare
#' `if (NA && ...)` aborts the whole call with the unhelpful
#' "missing value where TRUE/FALSE needed" (#232). Treating an unidentifiable
#' organism as "not cached" is the correct fallback: the annotation is rebuilt.
#'
#' @param GO_Env the package GO data environment
#' @param org organism of the requested OrgDb, possibly NA
#' @param ont requested ontology; accepted for call compatibility, not compared
#' @param keytype requested keytype
#' @return TRUE when the cache can be reused
#' @noRd
go_cache_usable <- function(GO_Env, org, ont, keytype) {
    for (what in c("organism", "keytype", "goAnno")) {
        if (!exists(what, envir = GO_Env, inherits = FALSE)) {
            return(FALSE)
        }
    }

    isTRUE(org == get("organism", envir = GO_Env)) &&
        isTRUE(keytype == get("keytype", envir = GO_Env))
}

#' How many built GO gene-set objects to keep
#'
#' One entry is the object `get_GO_data()` hands to the engine for one
#' (organism, ont, keytype) triple. Three holds BP, MF and CC of a single
#' organism -- the usual working set -- and costs about 35 MB on human ENTREZID
#' (BP 21.8 MB, CC 7.3 MB, MF 6.3 MB, 2026-10-29). A session that walks through
#' organisms evicts the least recently used entry instead of accumulating.
#'
#' @return the maximum number of entries
#' @noRd
go_built_cache_max <- function() 3L

#' Cache key for a built GO gene-set object
#'
#' Exact by construction: the object is already built and has no later ontology
#' filter, so -- unlike the annotation cache (`go_cache_usable()`) -- `ont` must
#' be part of the key. A stored MF object cannot serve a BP request.
#'
#' An unidentifiable organism (`NA`, an AnnotationHub OrgDb for instance) gets no
#' key at all, so it can never collide with another unidentifiable OrgDb.
#'
#' The key is the annotation cache's key plus the ontology, which is deliberate:
#' a request that takes a wrong annotation frame upstream (two OrgDbs reporting
#' the same organism, say) takes the same wrong gene sets here. Holding the same
#' granularity means this cache cannot disagree with the one it is built from,
#' and so adds no failure mode of its own.
#'
#' @param org organism of the requested OrgDb, possibly NA
#' @param ont requested ontology
#' @param keytype requested keytype
#' @return a character key, or NULL when the request cannot be cached
#' @noRd
go_built_cache_key <- function(org, ont, keytype) {
    if (length(org) != 1L || is.na(org)) {
        return(NULL)
    }
    if (length(ont) != 1L || is.na(ont)) {
        return(NULL)
    }
    if (length(keytype) != 1L || is.na(keytype)) {
        return(NULL)
    }
    paste(org, ont, keytype, sep = "|")
}

#' A built GO gene-set object for this request, or NULL
#'
#' @param GO_Env the package GO data environment
#' @param org organism of the requested OrgDb, possibly NA
#' @param ont requested ontology
#' @param keytype requested keytype
#' @return the cached object, or NULL when there is no entry for this key
#' @noRd
go_built_cache_get <- function(GO_Env, org, ont, keytype) {
    key <- go_built_cache_key(org, ont, keytype)
    if (is.null(key)) {
        return(NULL)
    }
    if (!exists("goBuilt", envir = GO_Env, inherits = FALSE)) {
        return(NULL)
    }
    store <- get("goBuilt", envir = GO_Env)
    if (!key %in% names(store)) {
        return(NULL)
    }
    ## `names(store)` is kept in least-recently-used order: the entry just served
    ## moves to the end, so the next eviction drops what nobody has asked for
    assign("goBuilt", store[c(setdiff(names(store), key), key)], envir = GO_Env)
    store[[key]]
}

#' Remember a built GO gene-set object
#'
#' @param GO_Env the package GO data environment
#' @param org organism of the requested OrgDb, possibly NA
#' @param ont requested ontology
#' @param keytype requested keytype
#' @param value the object to keep
#' @return invisibly NULL
#' @noRd
go_built_cache_put <- function(GO_Env, org, ont, keytype, value) {
    key <- go_built_cache_key(org, ont, keytype)
    if (is.null(key)) {
        return(invisible(NULL))
    }
    store <- if (exists("goBuilt", envir = GO_Env, inherits = FALSE)) {
        get("goBuilt", envir = GO_Env)
    } else {
        list()
    }
    ## re-inserting an existing key must also move it to the end
    store <- store[setdiff(names(store), key)]
    store[[key]] <- value
    if (length(store) > go_built_cache_max()) {
        store <- store[-seq_len(length(store) - go_built_cache_max())]
    }
    assign("goBuilt", store, envir = GO_Env)
    invisible(NULL)
}

#' Build a gene-to-GO annotation table restricted to given evidence codes
#'
#' Enrichment normally uses every annotation in the OrgDb, including
#' electronically inferred ones. Restricting the annotation by evidence code is
#' a methodological choice — for example dropping `IEP` when the gene sets came
#' from co-expression clustering, to avoid reasoning in a circle, or dropping
#' `IEA` to keep only manually reviewed annotations (#160).
#'
#' Note the consequence: genes whose annotations are all filtered away leave the
#' background as well, so the universe becomes "genes with at least one
#' annotation carrying an allowed evidence code". That is usually what is wanted,
#' but it does change the p-values beyond simply removing terms.
#'
#' @param OrgDb a loaded OrgDb object
#' @param keytype gene id type to report
#' @param evidence character vector of evidence codes to keep
#' @return a data.frame with the gene id, `GOALL` and `ONTOLOGYALL`
#' @importFrom AnnotationDbi keys
#' @noRd
go_annotation_by_evidence <- function(OrgDb, keytype, evidence) {
    evidence <- unique(as.character(evidence))
    if (!length(evidence)) {
        stop("`evidence` must contain at least one evidence code")
    }

    genes <- AnnotationDbi::keys(OrgDb, keytype = keytype)
    anno <- suppressMessages(
        AnnotationDbi::select(
            OrgDb,
            keys = genes,
            columns = c("GOALL", "EVIDENCEALL", "ONTOLOGYALL"),
            keytype = keytype
        )
    )

    anno <- anno[!is.na(anno$GOALL) & !is.na(anno$EVIDENCEALL), , drop = FALSE]
    anno <- anno[anno$EVIDENCEALL %in% evidence, , drop = FALSE]

    if (nrow(anno) == 0) {
        stop("no GO annotation left after keeping evidence code(s): ",
             paste(evidence, collapse = ", "),
             "; check `AnnotationDbi::columns(OrgDb)` for the codes available")
    }

    unique(anno[, c(keytype, "GOALL", "ONTOLOGYALL")])
}

#' @importFrom AnnotationDbi keys
#' @importFrom AnnotationDbi keytypes
#' @importFrom AnnotationDbi toTable
#' @importFrom GO.db GOTERM
get_GO_data <- function(OrgDb, ont, keytype, evidence = NULL) {
    GO_Env <- get_GO_Env()

    ## The gene-set object handed to the engine depends only on
    ## (organism, ont, keytype), not on the gene list, so a second call can reuse
    ## it. Rebuilding it from the annotation frame is 1.4 s of a 2.8 s warm BP
    ## call on human ENTREZID, and `compareCluster()` pays it once per cluster:
    ## 13 clusters take 39.5 s and 19.7 s with the built object cached
    ## (2026-10-29). An evidence-filtered annotation is never cached -- same rule
    ## as the annotation cache below.
    if (is.null(evidence)) {
        built <- go_built_cache_get(GO_Env, get_organism(OrgDb), ont, keytype)
        if (!is.null(built)) {
            return(built)
        }
    }

    use_cached <- FALSE

    ## An evidence-filtered annotation is deliberately never cached: the cache is
    ## keyed by (organism, keytype) only, so storing a filtered annotation
    ## under that key — or serving the unfiltered one for a filtered request —
    ## would quietly answer with the wrong annotation.
    if (is.null(evidence) &&
        go_cache_usable(GO_Env, get_organism(OrgDb), ont, keytype)) {
        use_cached <- TRUE
    }

    if (use_cached) {
        goAnno <- get("goAnno", envir = GO_Env)
    } else {
        OrgDb <- load_OrgDb(OrgDb)
        kt <- keytypes(OrgDb)
        if (!keytype %in% kt) {
            stop("keytype is not supported...")
        }

        if (is.null(evidence)) {
        ## Build the all-ontology annotation: it is a superset of every
        ## single-ontology view, so the cache can serve any later `ont`
        ## without another mapIds pass. Filtering to the requested ontology
        ## happens below, after the cache lookup.
        goterms <- AnnotationDbi::Ontology(GO.db::GOTERM)
        go2gene <- suppressMessages(
            AnnotationDbi::mapIds(
                OrgDb,
                keys = names(goterms),
                column = keytype,
                keytype = "GOALL",
                multiVals = 'list'
            )
        )
        goAnno <- stack(go2gene)
        colnames(goAnno) <- c(keytype, "GOALL")
        goAnno <- unique(goAnno[!is.na(goAnno[, 1]), ])
        ## Stored as a factor: the all-ontology frame is ~1.8 M rows and the
        ## three-level ontology column is pure redundancy. As characters it
        ## cost 29 MB of the frame's 45 MB; as a factor it costs 22 MB, so the
        ## always-store-ALL cache costs +9 MB over the old single-ontology one
        ## instead of +16 MB. Filtering is also slightly faster (4 ms vs 62 ms
        ## over 1.79 M rows).
        goAnno$ONTOLOGYALL <- factor(goterms[goAnno$GOALL])

        assign("goAnno", goAnno, envir = GO_Env)
        assign("keytype", keytype, envir = GO_Env)
        assign("organism", get_organism(OrgDb), envir = GO_Env)
        } else {
            goAnno <- go_annotation_by_evidence(OrgDb, keytype, evidence)
        }
    }

    # Filter if needed (if cached was ALL but we want specific)
    if (ont != "ALL") {
        goAnno <- goAnno[goAnno$ONTOLOGYALL == ont, ]
    }

    # Build GSON
    GO2GENE <- unique(goAnno[, c(2, 1)])
    gsid2gene <- GO2GENE
    colnames(gsid2gene) <- c("gsid", "gene")
    
    termmap <- get_GO2TERM_table()
    gsid2name <- termmap[termmap$go_id %in% gsid2gene$gsid, ]
    colnames(gsid2name) <- c("gsid", "name")
    
    gson_obj <- gson::gson(gsid2gene = gsid2gene,
                           gsid2name = gsid2name,
                           species = get_organism(OrgDb),
                           gsname = paste0("GO_", ont),
                           keytype = keytype,
                           version = "unknown",
                           accessed_date = as.character(Sys.Date()))
    
    if (is.null(evidence)) {
        go_built_cache_put(GO_Env, get_organism(OrgDb), ont, keytype, gson_obj)
    }

    return(gson_obj)
}

get_GO_Env <- function() {
    if (!exists(".GO_clusterProfiler_Env", envir = .GlobalEnv)) {
        pos <- 1
        envir <- as.environment(pos)
        assign(".GO_clusterProfiler_Env", new.env(), envir = envir)
    }
    get(".GO_clusterProfiler_Env", envir = .GlobalEnv)
}


## #' @importMethodsFrom AnnotationDbi Ontology
## #' @importFrom GO.db GOTERM
## #' @importMethodsFrom AnnotationDbi mappedkeys
## #' @importFrom plyr dlply
## #' @importFrom plyr .
## #' @importClassesFrom methods data.frame
## EXTID2TERMID.GO <- function(gene, ont, organism) {

##     gene <- as.character(gene)

##     ## get all goterms within the specific ontology
##     goterms <- Ontology(GOTERM)
##     goterms <- names(goterms[goterms == ont])

##     supported_Org <- getSupported_Org()
##     if (organism %in% supported_Org) {
##         mappedDb <- getGO2ALLEG_MappedDb(organism)

##         orgTerm <- mappedkeys(mappedDb)

##         ## narrow down goterms to specific organism
##         Terms <- goterms[goterms %in% orgTerm]

##         ## mapping GO to External gene ID
##         class(Terms) <- ont
##         GO2ExtID <- TERMID2EXTID(Terms, organism)

##         qGO2ExtID = lapply(GO2ExtID, function(i) gene[gene %in% i])
##         len <- sapply(qGO2ExtID, length)
##         notZero.idx <- len != 0
##         qGO2ExtID <- qGO2ExtID[notZero.idx]

##         len <- sapply(qGO2ExtID, length)
##         qGO2ExtID.df <- data.frame(GO=rep(names(qGO2ExtID), times=len),
##                                    ExtID=unlist(qGO2ExtID))

##         ExtID <- NULL ## to satisfy codetools
##         qExtID2GO <- dlply(qGO2ExtID.df, .(ExtID), function(i) as.character(i$GO))
##     } else {
##         oldwd <- getwd()

##         if (file.exists("EG2ALLGO.rda")) {
##             EG2ALLGO <- NULL # to satisfy codetools
##             load("EG2ALLGO.rda")
##             qExtID2GO <- EG2ALLGO[gene]
##             qExtID2GO <- lapply(qExtID2GO, function(i) i[i %in% goterms])
##         } else if (organism == "D39") {
##             dir <- system.file("extdata/D39/", package="clusterProfiler")
##             setwd(dir)
##         } else if (organism == "M5005") {
##             dir <- system.file("extdata/M5005/", package="clusterProfiler")
##             setwd(dir)
##         } else {
##             setwd(oldwd)
##             stop("GO mapping files not found in the working directory")
##         }

##         setwd(oldwd)
##     }
##     return(qExtID2GO)
## }

## #' @importMethodsFrom AnnotationDbi mget
## #' @importFrom GOSemSim getSupported_Org
## TERMID2EXTID.GO <- function(term, organism, ...) {
##     term <- as.character(term)

##     GO2ALLEG <- GO2EXTID(organism)
##     if (is(GO2ALLEG, "Go3AnnDbBimap")) {
##         GO2ExtID <- mget(term, GO2ALLEG, ifnotfound=NA)
##         GO2ExtID <- lapply(GO2ExtID, function(i) unique(i))
##     } else {
##         GO2ExtID <- GO2ALLEG[term]
##     }
##     return(GO2ExtID)
## }

## GO2EXTID <- function(organism) {
##     supported_Org <- getSupported_Org()
##     if (organism %in% supported_Org) {
##         GO2ALLEG <- getGO2ALLEG_MappedDb(organism)
##     } else {
##         oldwd <- getwd()
##         if(organism == "D39") {
##             dir <- system.file("extdata/D39/", package="clusterProfiler")
##             setwd(dir)
##         }
##         if(organism == "M5005") {
##             dir <- system.file("extdata/M5005/", package="clusterProfiler")
##             setwd(dir)
##         }
##         if (file.exists("GO2ALLEG.rda")) {
##             GO2ALLEG <- NULL # to satisfy codetools
##             load("GO2ALLEG.rda")
##         } else {
##             setwd(oldwd)
##             stop("GO Mapping file not found in the working directory")
##         }
##         setwd(oldwd)
##     }
##     return(GO2ALLEG)
## }

## #' @importMethodsFrom AnnotationDbi mappedkeys
## #' @importFrom GOSemSim getSupported_Org
## ALLEXTID.GO <- function(organism) {
##     supported_Org <- getSupported_Org()
##     if (organism %in% supported_Org) {
##         mappedDb <- getEG2GO_MappedDb(organism)
##         extID <- mappedkeys(mappedDb)
##     } else {
##         oldwd <- getwd()
##         if(organism == "D39") {
##             dir <- system.file("extdata/D39/", package="clusterProfiler")
##             setwd(dir)
##         }
##         if(organism == "M5005") {
##             dir <- system.file("extdata/M5005/", package="clusterProfiler")
##             setwd(dir)
##         }
##         if (file.exists("EG2ALLGO.rda")) {
##             EG2ALLGO <- NULL ## to satisfy codetools
##             load("EG2ALLGO.rda")
##             extID <- names(EG2ALLGO)
##         } else {
##             setwd(oldwd)
##             stop("GO mapping file not found in the working directory")
##         }
##         setwd(oldwd)
##     }
##     return(extID)
## }

#' drop GO term of specific level or specific terms (mostly too general).
#'
#'
#' @title dropGO
#' @param x an instance of 'enrichResult' or 'compareClusterResult'
#' @param level GO level
#' @param term GO term
#' @return modified version of x
#' @importFrom GO.db GOTERM
#' @importFrom AnnotationDbi Ontology
#' @export
#' @author Guangchuang Yu
dropGO <- function(x, level = NULL, term = NULL) {
    if (!(is(x, "enrichResult") || is(x, "compareClusterResult"))) {
        stop(
            "x should be an instance of 'enrichResult' or 'compareClusterResult' ..."
        )
    }

    res <- as.data.frame(x)

    if (!is.null(level)) {
        if (is(x, "enrichResult")) {
            ont <- x@ontology
        } else {
            ont <- x@.call$ont
            if (is.null(ont)) {
                ## should be "MF", default value of enrichGO
                ## it's safe to determine from the output
                ont <- res$ID[1] %>% GOTERM[[.]] %>% Ontology
            }
        }

        tt <- getGOLevel(ont, level)
        term <- c(term, tt) %>% unique
    }
    if (is.null(term)) {
        return(x)
    }

    if (is(x, "enrichResult")) {
        res <- res[!res$ID %in% term, ]
        x@result <- res
    } else {
        res <- res[!res$ID %in% term, ]
        x@compareClusterResult <- res
    }

    return(x)
}
