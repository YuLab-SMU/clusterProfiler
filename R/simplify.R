#' simplify output from enrichGO and gseGO by removing redundancy of enriched GO terms
#'
#' `simplify()` removes redundant enriched terms by grouping the terms whose
#' similarity exceeds `cutoff` and keeping one representative per group.
#'
#' For GO results the similarity is semantic and comes from GOSemSim
#' (`measure = "Wang"`, `"Resnik"`, `"Rel"`, `"Jiang"`, `"Lin"`, `"TC"`),
#' which needs an ontology and a `GOSemSimDATA` object.
#'
#' For KEGG, Reactome, MSigDB and any other gene-set collection, set
#' `measure = "JC"` (Jaccard index of the gene sets) or
#' `measure = "overlap"` (shared genes over the smaller set). These measures
#' are computed from `@geneSets`, need no ontology, and therefore work on any
#' enrichment result, including Reactome and KEGG results for which GO
#' semantic similarity is undefined (#743). A Reactome or KEGG hierarchy gives
#' many significantly enriched terms that share most of their genes; keeping
#' the best-scoring term of each overlapping group compresses them into the
#' distinct biological programs.
#'
#' @name simplify
#' @docType methods
#' @rdname simplify-methods
#' @title simplify method
#' @param x output of enrichGO
#' @param cutoff similarity cutoff
#' @param by feature to select representative term, selected by 'select_fun' function
#' @param select_fun function to select feature passed by 'by' parameter
#' @param measure method to measure similarity. One of `"Wang"` (default),
#'   `"Resnik"`, `"Rel"`, `"Jiang"`, `"Lin"`, `"TC"` for GO semantic
#'   similarity, or `"JC"` / `"overlap"` to compare the term gene sets, which
#'   works for every collection (KEGG, Reactome, MSigDB, ...)
#' @param semData GOSemSimDATA object
#' @return updated enrichResult object
#' @exportMethod simplify
#' @references issue #28
#' \url{https://github.com/GuangchuangYu/clusterProfiler/issues/28}
#' @seealso [enrichplot::pairwise_termsim]
#' @aliases simplify,enrichResult-method
#' @author Guangchuang Yu
setMethod("simplify", signature(x="enrichResult"),
          function(x, cutoff=0.7, by="p.adjust", select_fun=min, measure="Wang", semData = NULL) {
              if (is_gene_overlap_measure(measure)) {
                  x@result <- simplify_gene_overlap(x,
                      cutoff = cutoff, by = by, select_fun = select_fun,
                      measure = measure)
                  return(x)
              }

              ontology <- x@ontology
              if (!ontology %in% c("BP", "MF", "CC", "GOALL")) {
                  ## `enricher()` (and other ORA entry points) may be run over a GO
                  ## gene-set collection without recording an ontology in @ontology.
                  ## Derive it from the GO IDs, so users no longer have to assign
                  ## the slot by hand (#369, #753).
                  ontology <- infer_go_ontology(as.data.frame(x)$ID)
              }
              if (!ontology %in% c("BP", "MF", "CC", "GOALL"))
                  stop("simplify only applied to output from gseGO and enrichGO, ",
                       "or to a result whose gene sets are GO terms... ",
                       "For KEGG, Reactome and other non-GO results, set ",
                       "measure = \"JC\" to remove redundancy by gene overlap.")
              res <- as.data.frame(x)
              if (ontology == "GOALL") {
                  x@result <- simplify_ALL(res = res, cutoff = cutoff, by = by,
                      select_fun = select_fun, measure = measure,
                      semData = semData)
              } else {
                  x@result <- simplify_internal(res = res, cutoff = cutoff,
                                    by = by, select_fun = select_fun, 
                                    measure = measure,
                                    ontology = ontology, 
                                    semData = semData)                      
              }
              return(x)
          }
)

#' @rdname simplify-methods
#' @exportMethod simplify
#' @references issue #162
#' \url{https://github.com/GuangchuangYu/clusterProfiler/issues/162}
#' @aliases simplify,gseaResult-method
#' @author Gwang-Jin Kim and Guangchuang Yu
setMethod("simplify", signature(x="gseaResult"),
          function(x, cutoff=0.7, by="p.adjust", select_fun=min, measure="Wang", semData=NULL) {
            if (is_gene_overlap_measure(measure)) {
                x@result <- simplify_gene_overlap(x,
                    cutoff = cutoff, by = by, select_fun = select_fun,
                    measure = measure)
                return(x)
            }

            ontology <- x@setType
            if (!ontology %in% c("BP", "MF", "CC", "GOALL")) {
                ## `simplify()` removes redundancy using GO semantic similarity, so
                ## it must know which ontology the terms belong to. A GSEA run over
                ## a GO gene-set collection (MSigDB C5, a gson GO file, ...) stores
                ## the collection name in @setType instead of an ontology, so derive
                ## it from the GO IDs themselves before giving up (#753).
                ontology <- infer_go_ontology(as.data.frame(x)$ID)
            }
            if (!ontology %in% c("BP", "MF", "CC", "GOALL")) {
                stop("simplify only applied to output from gseGO and enrichGO, ",
                     "or to a GSEA result whose gene sets are GO terms... ",
                     "For KEGG, Reactome and other non-GO results, set ",
                     "measure = \"JC\" to remove redundancy by gene overlap.")
            }
            res <- as.data.frame(x)
            if (ontology == "GOALL") {
                x@result <- simplify_ALL(res = res, cutoff = cutoff, by = by,
                                select_fun = select_fun, measure = measure,
                                semData = semData)
              } else {
                x@result <- simplify_internal(res = res, cutoff = cutoff,
                                by = by, select_fun = select_fun, 
                                measure = measure,
                                ontology = ontology, 
                                semData = semData)
              }
            return(x)
          }
)

#' Infer the GO ontology of a set of gene-set IDs
#'
#' Returns "BP", "CC" or "MF" when every ID is a GO term belonging to a single
#' ontology, "GOALL" when the GO terms span several ontologies, and the empty
#' string when the IDs are not GO terms (so the caller can keep its own error).
#'
#' @param ids character vector of gene-set IDs
#' @return a single string
#' @noRd
infer_go_ontology <- function(ids) {
    ids <- unique(as.character(ids))
    ids <- ids[!is.na(ids)]
    if (!length(ids) || !all(grepl("^GO:[0-9]{7}$", ids))) {
        return("")
    }
    if (!requireNamespace("GO.db", quietly = TRUE)) {
        return("")
    }
    ont <- AnnotationDbi::Ontology(GO.db::GOTERM)[ids]
    ont <- unique(as.character(ont[!is.na(ont)]))
    if (length(ont) == 1) {
        return(ont)
    }
    if (length(ont) > 1) {
        return("GOALL")
    }
    ""
}

#' @importFrom GOSemSim mgoSim
#' @importFrom GOSemSim godata
simplify_internal <- function(res, cutoff=0.7, by="p.adjust", select_fun=min, 
                              measure="Rel", ontology, semData) {
    if (missing(semData) || is.null(semData)) {
        if (measure == "Wang") {
            yulab.utils::yulab_warn("semData is not provided. It will be calculated automatically.")
            semData <- godata(ont = ontology)
        } else if (measure == "TC") {
            stop(
                "semData with TCSS data (tcssprocess = TRUE) must be provided for measure = \"TC\" ",
                "(e.g. via GOSemSim::godata(OrgDb, ont = \"", ontology, "\", tcssprocess = TRUE))."
            )
        } else {
            stop(
                "semData with IC data (computeIC = TRUE) must be provided for measure = \"",
                measure, "\" (e.g. via GOSemSim::godata(OrgDb, ont = \"", ontology,
                "\", computeIC = TRUE))."
            )
        }
    } else {
        if (ontology != semData@ont) {
            msg <- paste("semData is for", semData@ont, "ontology, while enrichment result is for", ontology)
            stop(msg)
        }
    }

    if (nrow(res) <= 1L) {
        return(res)
    }
    if (!by %in% colnames(res)) {
        stop("'by' should be one of the columns of the result: ",
             paste(colnames(res), collapse = ", "), call. = FALSE)
    }

    sim <- mgoSim(res$ID, res$ID,
                  semData = semData,
                  measure=measure,
                  combine=NULL)

    ## Walk the terms best-first and let each surviving term absorb the terms
    ## it dominates, matching simplify_gene_overlap(). Checking every term
    ## without skipping already-removed ones causes removal cascades where a
    ## term is dropped behind a partner that was itself removed (#834).
    sim_ids <- rownames(sim)
    idx <- match(res$ID, sim_ids)
    has_sim <- !is.na(idx)
    if (!any(has_sim)) {
        return(res)
    }

    anc <- GOSemSim:::getAncestors(ontology)
    anc_len <- vapply(res$ID, function(.id) length(anc[[.id]]), numeric(1))
    by_value <- res[[by]]
    decreasing <- !identical(select_fun, min)
    row_tie <- if (decreasing) -seq_along(res$ID) else seq_along(res$ID)
    ord <- order(by_value, if (decreasing) anc_len else -anc_len,
                 row_tie, decreasing = decreasing, na.last = TRUE)
    priority <- match(seq_along(res$ID), ord)

    removed <- logical(nrow(res))
    for (k in ord) {
        if (removed[k] || !has_sim[k]) {
            next
        }
        s_row <- sim[idx[k], idx]
        absorbed <- !removed & has_sim & !is.na(s_row) & s_row > cutoff &
            priority > priority[k]
        removed[absorbed] <- TRUE
    }

    res[!removed, , drop = FALSE]
}



#' simplify output from compareCluster by removing redundancy of enriched GO terms
#'
#'
#' @name simplify
#' @docType methods
#' @rdname simplify-methods
#' @title simplify method
#' @return updated compareClusterResult object
#' @exportMethod simplify
#' @aliases simplify,compareClusterResult-method
#' @author Guangchuang Yu
setMethod("simplify", signature(x="compareClusterResult"),
          function(x, cutoff=0.7, by="p.adjust", select_fun=min, measure="Wang", semData=NULL) {
              res <- x@compareClusterResult
              if (is_gene_overlap_measure(measure)) {
                  ## gene-overlap measures need no ontology; each cluster is an
                  ## independent reduction group so terms never merge across clusters
                  x@compareClusterResult <- simplify_gene_overlap(x, cutoff = cutoff,
                      by = by, select_fun = select_fun, measure = measure,
                      groups = res$Cluster)
                  return(x)
              }
              ont <- get_go_ontology(x)

              ## organism <- x@.call$organism
              ## if (is.null(organism)) {
              ##     organism <- "human"
              ## }

              ## to satisfy codetools in calling subset
              Cluster <- NULL
              lres <- lapply(unique(res$Cluster), function(cls) subset(res, Cluster == cls))
              if (ont == "ALL") {
                  lres %<>% lapply(., simplify_ALL,
                      cutoff = cutoff, by = by,
                      select_fun = select_fun,
                      measure = measure,
                      semData = semData)
              } else {
                  lres %<>% lapply(., simplify_internal,
                                   cutoff=cutoff,
                                   by = by,
                                   select_fun = select_fun,
                                   measure = measure,
                                   ontology = ont,
                                   semData = semData)
              }
              x@compareClusterResult <- do.call("rbind", lres)
              return(x)
          }
)


#' @param data.frame of enrichment result 
#' @param cutoff similarity cutoff
#' @param by feature to select representative term, selected by 'select_fun' function
#' @param select_fun function to select feature passed by 'by' parameter
#' @param measure method to measure similarity
#' @param semData GOSemSimDATA object
#' @noRd
simplify_ALL <- function(res, cutoff, by, select_fun, measure, semData) {
    if (nrow(res) == 0L) {
        return(res)
    }
    ONTOLOGY <- NULL
    lres <- lapply(unique(res[, "ONTOLOGY"]), function(y) {
                      sub_sem <- if (is.list(semData)) {
                          semData[[y]]
                      } else if (methods::is(semData, "GOSemSimDATA") && identical(semData@ont, y)) {
                          semData
                      } else {
                          NULL
                      }
                      simplify_internal(dplyr::filter(res, ONTOLOGY == y),
                          cutoff = cutoff,
                          by = by,
                          select_fun = select_fun,
                          measure = measure,
                          ontology = y,
                          semData = sub_sem)
                  })
    do.call(rbind, lres)
}


## Gene-overlap based redundancy removal -------------------------------
##
## `simplify()` historically measured redundancy with GO semantic
## similarity, which needs an ontology and a GOSemSimDATA object. KEGG,
## Reactome, MSigDB and every other non-GO collection returned results that
## `simplify()` refused to touch (#743). Those collections are already
## gene-set annotations, so the genes themselves give the similarity:
## measure = "JC" compares the term's gene set with the gene sets of the
## other terms, exactly like the emapplot similarity used by enrichplot.

#' measures that are computed from gene sets rather than a GO ontology
#' @noRd
is_gene_overlap_measure <- function(measure) {
    is.character(measure) && length(measure) == 1L &&
        !is.na(measure) &&
        toupper(measure) %in% c("JC", "JACCARD", "OVERLAP")
}

#' gene sets of the enriched terms, for overlap-based similarity
#'
#' Terms whose gene set is missing from `@geneSets` are reconstructed from the
#' `geneID` / `core_enrichment` column of the result, so results that were read
#' back from a table still work.
#' @noRd
gene_overlap_sets <- function(x, res) {
    ids <- as.character(res$ID)
    gene_sets <- tryCatch(x@geneSets, error = function(e) list())

    sets <- lapply(seq_along(ids), function(i) {
        id <- ids[i]
        gs <- gene_sets[[id]]
        if (!is.null(gs)) {
            return(unique(as.character(gs)))
        }
        col <- intersect(c("geneID", "core_enrichment"), names(res))
        if (length(col) == 0L) {
            return(character(0))
        }
        val <- as.character(res[[col[1]]][i])
        if (is.na(val) || !nzchar(val)) {
            return(character(0))
        }
        unique(strsplit(val, "/", fixed = TRUE)[[1]])
    })
    names(sets) <- ids
    sets
}

#' Jaccard (or overlap) similarity matrix of gene sets
#'
#' Both measures are symmetric, so only the upper triangle is computed.
#' @noRd
gene_overlap_similarity <- function(sets, measure) {
    n <- length(sets)
    sim <- matrix(0, n, n)
    if (n == 0L) {
        return(sim)
    }
    if (n == 1L) {
        sim[1, 1] <- 1
        return(sim)
    }
    jaccard <- !toupper(measure) %in% c("OVERLAP")
    for (i in seq_len(n - 1L)) {
        a <- sets[[i]]
        if (length(a) == 0L) {
            next
        }
        for (j in seq.int(i + 1L, n)) {
            b <- sets[[j]]
            if (length(b) == 0L) {
                next
            }
            shared <- length(intersect(a, b))
            if (shared == 0L) {
                next
            }
            s <- if (jaccard) {
                shared / length(union(a, b))
            } else {
                shared / min(length(a), length(b))
            }
            sim[i, j] <- s
            sim[j, i] <- s
        }
    }
    diag(sim) <- 1
    sim
}

#' remove redundant terms by gene-set overlap
#'
#' Same greedy logic as `simplify_internal()`: for every term, the terms whose
#' similarity exceeds `cutoff` form a redundant group, and only the
#' representative picked by `select_fun(by)` is kept. Ties are broken towards
#' the larger gene set when `select_fun` is `min`, the way the GO version
#' breaks ties towards the more specific term.
#'
#' `groups` optionally partitions the rows into independent sets (one per
#' cluster, or one per GO ontology); similarity is never compared across
#' groups. `NULL` treats every row as one group.
#' @noRd
simplify_gene_overlap <- function(x, cutoff = 0.7, by = "p.adjust",
                                  select_fun = min, measure = "JC",
                                  groups = NULL) {
    if (!is_gene_overlap_measure(measure)) {
        measure <- "JC"
    }
    res <- as.data.frame(x)
    if (nrow(res) == 0L) {
        return(res)
    }
    if (!by %in% colnames(res)) {
        stop("'by' should be one of the columns of the result: ",
             paste(colnames(res), collapse = ", "), call. = FALSE)
    }

    ids <- as.character(res$ID)
    sets <- gene_overlap_sets(x, res)
    sim <- gene_overlap_similarity(sets, measure)
    dimnames(sim) <- list(ids, ids)

    by_value <- res[[by]]
    set_size <- vapply(sets, length, integer(1))
    ## `select_fun` says which value of `by` marks the preferred representative,
    ## so the ordering has to follow the function rather than assume `min`:
    ## `select_fun = max` picks the largest value, and its partners are the
    ## smaller ones. Ties prefer the bigger gene set, then the earlier row, the
    ## way the GO version prefers the more specific term.
    decreasing <- !identical(select_fun, min)
    rank_secondary <- order(by_value, if (decreasing) set_size else -set_size,
                            seq_along(ids), decreasing = decreasing, na.last = TRUE)
    priority <- match(seq_along(ids), rank_secondary)

    if (is.null(groups)) {
        groups <- rep(1L, nrow(res))
    }
    groups <- as.integer(factor(groups))

    ## Walk the terms from the best representative to the worst and let each
    ## surviving term absorb the terms it dominates. Removing from a term that
    ## was itself already absorbed would delete terms whose only similar
    ## partner is gone: with A~B and B~C above `cutoff` but A~C below it, B
    ## disappears behind A, and C must then stay -- testing only "is anything
    ## similar to C" would have dropped C behind the already-removed B.
    removed <- logical(nrow(res))
    for (g in seq_len(max(groups))) {
        members <- which(groups == g)
        for (k in members[order(priority[members])]) {
            if (removed[k]) {
                next
            }
            absorbed <- members[sim[k, members] > cutoff & priority[members] > priority[k]]
            removed[absorbed] <- TRUE
        }
    }

    res[!removed, , drop = FALSE]
}
