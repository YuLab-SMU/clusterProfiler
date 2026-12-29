#' Compare gene clusters functional profile
#'
#' Given a list of gene set, this function will compute profiles of each gene
#' cluster.
#'
#'
#' @param geneClusters a list of entrez gene id. Alternatively, a formula of type \code{Entrez~group}
#' or a formula of type \code{Entrez | logFC ~ group} for "gseGO", "gseKEGG" and "GSEA".
#' @param fun One of "groupGO", "enrichGO", "enrichKEGG", "enrichMKEGG", "enricher",
#' "enrichWP", "enrichPC", "enrichDO", "enrichDGN", "enrichDGNv", "enrichNCG",
#' "enrichPathway", "enrichMeSH", "gseGO", "gseKEGG", "gseMKEGG", "GSEA",
#' "gseWP", "gsePC", "gseDO", "gseNCG", "gseDGN", "gsePathway", or "gseMeSH".
#' Users can also supply their own function.
#' @param data if geneClusters is a formula, the data from which the clusters must be extracted.
#' @param source_from If using a custom function in "fun", provide the source package as
#' a string here. Otherwise, the function will be obtained from the global environment.
#' @param ...  Other arguments.
#' @return A \code{compareClusterResult} instance.
#' @importFrom methods new
#' @importFrom stats formula as.formula model.frame na.pass complete.cases setNames
#' @importFrom dplyr bind_rows
#' @importFrom utils modifyList
#' @importFrom rlang %||%
#' @importClassesFrom enrichit compareClusterResult
#' @export
#' @author Guangchuang Yu \url{https://yulab-smu.top}
#' @seealso [compareClusterResult-class], [groupGO], [enrichGO], [enrichKEGG],
#' [enrichDO][DOSE::enrichDO], [enrichPathway][ReactomePA::enrichPathway]
#' @keywords manip
#' @examples
#' \dontrun{
#' data(gcSample)
#' xx <- compareCluster(gcSample, fun="enrichKEGG",
#'                      organism="hsa", pvalueCutoff=0.05)
#' as.data.frame(xx)
#' # plot(xx, type="dot", caption="KEGG Enrichment Comparison")
#' dotplot(xx)
#'
#' ## formula interface
#' mydf <- data.frame(Entrez=c('1', '100', '1000', '100101467',
#'                             '100127206', '100128071'),
#'                    logFC = c(1.1, -0.5, 5, 2.5, -3, 3),
#'                    group = c('A', 'A', 'A', 'B', 'B', 'B'),
#'                    othergroup = c('good', 'good', 'bad', 'bad', 'good', 'bad'))
#' xx.formula <- compareCluster(Entrez~group, data=mydf,
#'                              fun='groupGO', OrgDb='org.Hs.eg.db')
#' as.data.frame(xx.formula)
#'
#' ## formula interface with more than one grouping variable
#' xx.formula.twogroups <- compareCluster(Entrez~group+othergroup, data=mydf,
#'                                        fun='groupGO', OrgDb='org.Hs.eg.db')
#' as.data.frame(xx.formula.twogroups)
#'
#' }
compareCluster <- function(
    geneClusters,
    fun = "enrichGO",
    data = '',
    source_from = NULL,
    ...
) {
    ## compareCluster() wraps every per-cluster call in suppressMessages(), which
    ## silently swallows the "universe is not in character and will be ignored"
    ## message that enrichGO()/enricher() raise. A numeric universe therefore
    ## appeared to be accepted while having no effect, so warn once here (#654).
    dots <- list(...)
    if (!is.null(dots$universe) && !is.character(dots$universe)) {
        warning(
            "`universe` is not in character and will be ignored by the ",
            "underlying enrichment function; please supply a character vector ",
            "of gene IDs, e.g. `universe = as.character(universe)`.",
            call. = FALSE
        )
    }

    fun_chr <- if (is.character(fun) && length(fun) == 1L) fun else NULL
    if (is.character(fun)) {
        if (
            fun %in%
                c(
                    "groupGO",
                    "enrichGO",
                    "enrichKEGG",
                    "enrichMKEGG",
                    "enricher",
                    "enrichWP",
                    "enrichPC",
                    "gseGO",
                    "gseKEGG",
                    "gseMKEGG",
                    "GSEA",
                    "gseWP",
                    "gsePC"
                )
        ) {
            fun <- utils::getFromNamespace(fun, "clusterProfiler")
        } else if (
            fun %in%
                c(
                    "enrichDO",
                    "enrichDGN",
                    "enrichDGNv",
                    "enrichNCG",
                    "gseDO",
                    "gseNCG",
                    "gseDGN"
                )
        ) {
            check_installed(
                'DOSE',
                paste0('for compareCluster with "fun =', fun, ' ."'),
                action = BiocManager::install
            )
            fun <- utils::getFromNamespace(fun, "DOSE")
        } else if (fun %in% c("enrichPathway", "gsePathway")) {
            check_installed(
                'ReactomePA',
                paste0('for compareCluster with "fun =', fun, ' ."'),
                action = BiocManager::install
            )
            fun <- utils::getFromNamespace(fun, "ReactomePA")
        } else if (fun %in% c("enrichMeSH", "gseMeSH")) {
            check_installed(
                'meshes',
                paste0('for compareCluster with "fun =', fun, ' ."'),
                action = BiocManager::install
            )
            fun <- utils::getFromNamespace(fun, "meshes")
        } else {
            source_env <- .GlobalEnv
            if (!is.null(source_from)) {
                source_env <- loadNamespace(source_from)
            }
            # If fun is in global or any loaded package, this will get it
            # This assumes that a user will actually load said package.
            fun <- get(fun, envir = source_env)
        }
    }

    groupVarName <- NULL
    group_meta <- NULL

    # Use formula interface for compareCluster
    if (typeof(geneClusters) == 'language') {
        if (!is.data.frame(data)) {
            stop('no data provided with formula for compareCluster')
        } else {
            if (!identical(geneClusters[[1L]], as.name("~")) || length(geneClusters) != 3L) {
                stop(
                    'only Entrez~group or Entrez|logFC~group type formula is supported'
                )
            }
            lhs <- geneClusters[[2L]]
            if (is.symbol(lhs)) {
                is_gsea_formula <- FALSE
                genes.var <- as.character(lhs)
                fc.var <- NULL
            } else if (
                is.call(lhs) &&
                    identical(lhs[[1L]], as.name("|")) &&
                    length(lhs) == 3L &&
                    is.symbol(lhs[[2L]]) &&
                    is.symbol(lhs[[3L]])
            ) {
                is_gsea_formula <- TRUE
                genes.var <- as.character(lhs[[2L]])
                fc.var <- as.character(lhs[[3L]])
            } else {
                stop(
                    'only Entrez~group or Entrez|logFC~group type formula is supported'
                )
            }
            req_lhs <- c(genes.var, fc.var)
            miss_lhs <- setdiff(req_lhs, colnames(data))
            if (length(miss_lhs) > 0L) {
                stop(
                    sprintf(
                        "Column(s) not found in `data`: %s",
                        paste(miss_lhs, collapse = ", ")
                    ),
                    call. = FALSE
                )
            }

            # Evaluate the formula RHS via stats::model.frame so computed grouping
            # expressions (substr(), factor(), cut(), ifelse(), ...) and ~ 1 work
            # identically to the historical plyr::dlply() interface.
            rhs_env <- environment(geneClusters) %||% parent.frame()
            rhs_formula <- stats::as.formula(call("~", geneClusters[[3L]]), env = rhs_env)
            grp_df <- stats::model.frame(
                rhs_formula,
                data = data,
                na.action = stats::na.pass,
                drop.unused.levels = FALSE
            )
            groupVarName <- colnames(grp_df)
            n.group.var <- ncol(grp_df)

            if (n.group.var == 0L) {
                if (nrow(data) == 0L) {
                    idx_list <- list()
                    disp_names <- character(0L)
                } else {
                    idx_list <- list("1" = seq_len(nrow(data)))
                    disp_names <- "1"
                }
            } else {
                complete_grp <- stats::complete.cases(grp_df)
                if (any(!complete_grp)) {
                    warning(
                        sprintf(
                            "Dropping %d row(s) with NA in grouping variable(s) (%s).",
                            sum(!complete_grp),
                            paste(groupVarName, collapse = ", ")
                        ),
                        call. = FALSE
                    )
                    data <- data[complete_grp, , drop = FALSE]
                    grp_df <- grp_df[complete_grp, , drop = FALSE]
                }
                if (nrow(data) == 0L) {
                    idx_list <- list()
                    disp_names <- character(0L)
                } else {
                    # Order unique grouping combinations with order() to match plyr::dlply
                    # semantics (respects factor levels, numeric order, first var slowest),
                    # while mapping exact group values via internal keys rather than splitting
                    # display labels on "." (which breaks values containing dots).
                    internal_sep <- "\037"
                    combos <- unique(grp_df)
                    combos <- combos[do.call(order, unname(as.list(combos))), , drop = FALSE]
                    grp_chr <- lapply(grp_df, as.character)
                    combo_chr <- lapply(combos, as.character)
                    internal_key <- if (n.group.var == 1L) {
                        grp_chr[[1L]]
                    } else {
                        do.call(paste, c(grp_chr, list(sep = internal_sep)))
                    }
                    combo_keys <- if (n.group.var == 1L) {
                        combo_chr[[1L]]
                    } else {
                        do.call(paste, c(combo_chr, list(sep = internal_sep)))
                    }
                    idx_list <- split(
                        seq_len(nrow(data)),
                        factor(internal_key, levels = combo_keys)
                    )
                    if (n.group.var == 1L) {
                        disp_names <- combo_keys
                    } else {
                        disp_names <- do.call(paste, c(combo_chr, list(sep = ".")))
                        if (anyDuplicated(disp_names)) {
                            disp_names <- make.unique(disp_names, sep = "_")
                        }
                        group_meta <- as.data.frame(
                            combo_chr,
                            stringsAsFactors = FALSE,
                            check.names = FALSE
                        )
                        names(group_meta) <- groupVarName
                        group_meta$.cluster_id <- disp_names
                    }
                }
            }
            geneClusters <- stats::setNames(
                lapply(idx_list, function(ri) {
                    if (!is_gsea_formula) {
                        g <- as.character(data[[genes.var]][ri])
                        g[!is.na(g)]
                    } else {
                        nm <- as.character(data[[genes.var]][ri])
                        val <- as.numeric(data[[fc.var]][ri])
                        ok <- !is.na(nm) & !is.na(val) & is.finite(val)
                        sort(stats::setNames(val[ok], nm[ok]), decreasing = TRUE)
                    }
                }),
                disp_names
            )
        }
    } else if (is.list(geneClusters)) {
        if (is.null(names(geneClusters))) {
            names(geneClusters) <- as.character(seq_along(geneClusters))
        }
        geneClusters <- lapply(geneClusters, function(cl) {
            if (is.character(cl)) {
                cl[!is.na(cl)]
            } else if (is.numeric(cl) && !is.null(names(cl))) {
                ok <- !is.na(names(cl)) & !is.na(cl) & is.finite(cl)
                cl[ok]
            } else {
                cl
            }
        })
    }

    clusters.levels <- names(geneClusters)
    if (is.null(clusters.levels)) {
        clusters.levels <- as.character(seq_along(geneClusters))
        names(geneClusters) <- clusters.levels
    }

    # Prebuild GSON once across all clusters when TERM2GENE is supplied to
    # enricher() or GSEA(), avoiding redundant GSON construction per cluster.
    is_term2gene_fun <- identical(fun_chr, "enricher") ||
        identical(fun_chr, "GSEA") ||
        identical(fun, enricher) ||
        identical(fun, GSEA)
    if (is_term2gene_fun && is.null(dots$gson) && !is.null(dots$TERM2GENE)) {
        dots$gson <- .build_gson_from_term2gene(dots$TERM2GENE, dots$TERM2NAME)
        dots$TERM2GENE <- NULL
        dots$TERM2NAME <- NULL
    }

    clProf <- lapply(seq_along(geneClusters), function(idx) {
        cl_genes <- geneClusters[[idx]]
        if (length(cl_genes) == 0L) {
            return(NULL)
        }
        x <- suppressMessages(do.call(fun, c(list(cl_genes), dots)))
        if (
            inherits(
                x,
                c(
                    "enrichResult",
                    "groupGOResult",
                    "gseaResult",
                    "enrichResultList",
                    "gseaResultList"
                )
            )
        ) {
            df <- as.data.frame(x)
            if (is.data.frame(df) && nrow(df) > 0L) {
                cbind(
                    Cluster = rep(clusters.levels[[idx]], nrow(df)),
                    df,
                    stringsAsFactors = FALSE
                )
            } else {
                NULL
            }
        } else {
            NULL
        }
    })
    clProf.df <- as.data.frame(dplyr::bind_rows(clProf), stringsAsFactors = FALSE)

    if (nrow(clProf.df) == 0L) {
        warning(
            "No enrichment found in any of gene cluster, please check your input..."
        )
        return(NULL)
    }

    clProf.df$Cluster <- factor(clProf.df$Cluster, levels = clusters.levels)

    if (!is.null(group_meta) && length(groupVarName) > 1L) {
        m_idx <- match(as.character(clProf.df$Cluster), group_meta$.cluster_id)
        grp_cols <- setdiff(groupVarName, "Cluster")
        for (gv in grp_cols) {
            clProf.df[[gv]] <- group_meta[[gv]][m_idx]
        }
        i <- which(colnames(clProf.df) %in% grp_cols)
        j <- setdiff(seq_len(ncol(clProf.df)), c(1L, i))
        clProf.df <- clProf.df[, c(1L, i, j), drop = FALSE]
    }

    res <- new(
        "compareClusterResult",
        compareClusterResult = clProf.df,
        geneClusters = geneClusters,
        .call = match.call(expand.dots = TRUE)
    )

    params <- modifyList(extract_params(fun), extract_params(res@.call))

    keytype <- params[['keyType']]
    if (is.null(keytype) || !is.character(keytype) || length(keytype) != 1L) {
        keytype <- "UNKNOWN"
    }
    readable_raw <- params[['readable']]
    readable <- if (length(readable_raw) == 1L && is.logical(readable_raw) && !is.na(readable_raw)) {
        readable_raw
    } else if (length(readable_raw) == 1L && is.character(readable_raw)) {
        isTRUE(as.logical(readable_raw))
    } else {
        FALSE
    }

    fun_slot <- params[['fun']]
    if (is.null(fun_slot) || !is.character(fun_slot) || length(fun_slot) != 1L) {
        fun_slot <- fun_chr %||% 'enrichGO'
    }

    res@keytype <- keytype
    res@readable <- readable
    res@fun <- fun_slot

    return(res)
}

extract_params <- function(x) {
    .is_missing_arg <- function(lst, idx) {
        identical(lst[[idx]], quote(expr = ))
    }
    .eval_simple_arg <- function(val) {
        if (is.null(val)) {
            return(NULL)
        }
        if (is.atomic(val)) {
            return(val)
        }
        if (is.symbol(val)) {
            nm <- as.character(val)
            if (!nzchar(nm)) {
                return(NULL)
            }
            return(nm)
        }
        if (is.call(val)) {
            return(paste(deparse(val), collapse = ""))
        }
        NULL
    }

    if (is.function(x)) {
        fmls <- formals(x)
        if (is.null(fmls)) {
            return(list())
        }
        out <- list()
        for (nm in names(fmls)) {
            if (nm == "..." || .is_missing_arg(fmls, nm)) {
                next
            }
            ev <- .eval_simple_arg(fmls[[nm]])
            if (!is.null(ev)) {
                out[[nm]] <- ev
            }
        }
        return(out)
    }

    if (is.call(x)) {
        args_list <- as.list(x)[-1L]
        nms <- names(args_list)
        if (is.null(nms)) {
            return(list())
        }
        out <- list()
        for (k in seq_along(args_list)) {
            nm <- nms[[k]]
            if (is.na(nm) || !nzchar(nm) || .is_missing_arg(args_list, k)) {
                next
            }
            ev <- .eval_simple_arg(args_list[[k]])
            if (!is.null(ev)) {
                out[[nm]] <- ev
            }
        }
        return(out)
    }

    list()
}


## show method for \code{compareClusterResult} instance
##
##
## @name show
## @alias show
## @docType methods
## @rdname show-methods
##
## @title show method
## @param object A \code{compareClusterResult} instance.
## @return message
## @importFrom methods show
## @author Guangchuang Yu \url{https://yulab-smu.top}
#' @importFrom utils str
setMethod("show", signature(object = "compareClusterResult"), function(object) {
    cmsg <- paste(
        "T Wu, E Hu, S Xu, M Chen, P Guo, Z Dai, T Feng, L Zhou, ",
        "W Tang, L Zhan, X Fu, S Liu, X Bo, and G Yu. ",
        "clusterProfiler 4.0: A universal enrichment tool for interpreting omics data. ",
        "The Innovation. 2021, 2(3):100141",
        sep = "\n",
        collapse = "\n"
    )

    geneClusterLen <- length(object@geneClusters)
    fun <- object@fun
    result <- object@compareClusterResult
    clusts <- split(result, result$Cluster)
    nterms <- sapply(clusts, nrow)

    cat("#\n# Result of Comparing", geneClusterLen, "gene clusters", "\n#\n")
    cat("#.. @fun", "\t", fun, "\n")
    cat("#.. @geneClusters", "\t")
    str(object@geneClusters)
    cat("#...Result", "\t")
    str(result)
    cat("#.. number of enriched terms found for each gene cluster:\n")
    for (i in seq_along(clusts)) {
        cat("#..  ", paste0(names(nterms)[i], ":"), nterms[i], "\n")
    }
    cat("#\n#...Citation\n")
    citation_msg <- NULL
    if (length(fun) == 0) {
        # do nothing
    } else if (fun == "enrichDO" || fun == "enrichNCG") {
        citation_msg <- paste(
            "  Guangchuang Yu, Li-Gen Wang, Guang-Rong Yan, Qing-Yu He. DOSE: an",
            "  R/Bioconductor package for Disease Ontology Semantic and Enrichment",
            "  analysis. Bioinformatics 2015 31(4):608-609",
            sep = "\n",
            collapse = "\n"
        )
    } else if (fun == "enrichPathway") {
        citation_msg <- paste(
            "  Guangchuang Yu, Qing-Yu He. ReactomePA: an R/Bioconductor package for",
            "  reactome pathway analysis and visualization. Molecular BioSystems",
            "  2016, 12(2):477-479",
            sep = "\n",
            collapse = "\n"
        )
    }
    if (!is.null(citation_msg)) {
        cat(paste0("1.", citation_msg), "\n\n")
        cat(paste0("2.", cmsg), "\n\n")
    } else {
        cat(cmsg, "\n\n")
    }
})

## summary method for \code{compareClusterResult} instance
##
##
## @name summary
## @alias summary
## @docType methods
## @rdname summary-methods
##
## @title summary method
## @param object A \code{compareClusterResult} instance.
## @return A data frame
## @importFrom stats4 summary
## @exportMethod summary
## @author Guangchuang Yu \url{https://yulab-smu.top}
setMethod(
    "summary",
    signature(object = "compareClusterResult"),
    function(object, ...) {
        warning(
            "summary method to convert the object to data.frame is deprecated, please use as.data.frame instead."
        )
        return(as.data.frame(object, ...))
    }
)


#' merge a list of enrichResult objects to compareClusterResult
#'
#'
#' @title merge_result
#' @param enrichResultList a list of enrichResult objects
#' @return a compareClusterResult instance
#' @author Guangchuang Yu
#' @importFrom plyr ldply
#' @importFrom methods is
#' @export
merge_result <- function(enrichResultList) {
    if (!is(enrichResultList, "list")) {
        stop("input should be a name list...")
    }
    if (is.null(names(enrichResultList))) {
        stop("input should be a name list...")
    }
    x <- lapply(enrichResultList, as.data.frame)
    names(x) <- names(enrichResultList)
    y <- ldply(x, "rbind")
    y <- plyr::rename(y, c(.id = "Cluster"))
    y$Cluster = factor(y$Cluster, levels = names(enrichResultList))
    new("compareClusterResult", compareClusterResult = y)
}
