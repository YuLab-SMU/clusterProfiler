#' @method as.data.frame compareClusterResult
#' @export
as.data.frame.compareClusterResult <- getFromNamespace("as.data.frame.compareClusterResult", "enrichplot")

#' @method as.data.frame groupGOResult
#' @export
as.data.frame.groupGOResult <- function(x, ...) {
    as.data.frame(x@result, ...)
}

.bind_df_list_union <- function(dfs) {
    if (length(dfs) == 0L) {
        return(data.frame(stringsAsFactors = FALSE))
    }
    valid <- vapply(dfs, function(d) is.data.frame(d), logical(1))
    dfs_v <- dfs[valid]
    if (length(dfs_v) == 0L) {
        return(data.frame(stringsAsFactors = FALSE))
    }
    nrows <- vapply(dfs_v, nrow, integer(1))
    dfs_nz <- dfs_v[nrows > 0L]
    if (length(dfs_nz) == 0L) {
        return(dfs_v[[1L]][0L, , drop = FALSE])
    }
    all_cols <- unique(unlist(lapply(dfs_nz, colnames), use.names = FALSE))
    templates <- vector("list", length(all_cols))
    names(templates) <- all_cols
    col_is_char <- logical(length(all_cols))
    names(col_is_char) <- all_cols
    for (col in all_cols) {
        for (d in dfs_nz) {
            if (col %in% colnames(d)) {
                v <- d[[col]]
                if (is.null(templates[[col]])) {
                    templates[[col]] <- v
                }
                if (is.character(v)) {
                    col_is_char[[col]] <- TRUE
                }
            }
        }
    }
    normalized <- lapply(dfs_nz, function(d) {
        nr <- nrow(d)
        missing_cols <- setdiff(all_cols, colnames(d))
        if (length(missing_cols) > 0L) {
            for (mc in missing_cols) {
                tmpl <- templates[[mc]]
                if (is.factor(tmpl) || col_is_char[[mc]]) {
                    d[[mc]] <- rep(NA_character_, nr)
                } else {
                    d[[mc]] <- tmpl[rep(NA_integer_, nr)]
                }
            }
        }
        d <- d[, all_cols, drop = FALSE]
        for (col in all_cols) {
            if (col_is_char[[col]] && is.factor(d[[col]])) {
                d[[col]] <- as.character(d[[col]])
            }
        }
        rownames(d) <- NULL
        d
    })
    out <- do.call(rbind, normalized)
    rownames(out) <- NULL
    out
}

.result_list_to_df <- function(x, ...) {
    if (length(x) == 0L) {
        return(data.frame(stringsAsFactors = FALSE))
    }
    nms <- names(x)
    if (is.null(nms)) {
        nms <- paste0("DB", seq_along(x))
    } else {
        bad <- is.na(nms) | !nzchar(nms)
        if (any(bad)) {
            nms[bad] <- paste0("DB", which(bad))
        }
    }
    dfs <- lapply(seq_along(x), function(i) {
        el <- x[[i]]
        if (is.null(el)) {
            return(NULL)
        }
        df <- as.data.frame(el, ...)
        if (nrow(df) == 0L) {
            return(NULL)
        }
        df <- cbind(DB = rep(nms[[i]], nrow(df)), df, stringsAsFactors = FALSE)
        df
    })
    out <- .bind_df_list_union(dfs)
    if (nrow(out) > 0L && "DB" %in% colnames(out)) {
        lvls <- unique(nms)
        out$DB <- factor(out$DB, levels = lvls)
    }
    out
}

#' @method as.data.frame enrichResultList
#' @export
as.data.frame.enrichResultList <- function(x, ...) {
    .result_list_to_df(x, ...)
}

#' @method as.data.frame gseaResultList
#' @export
as.data.frame.gseaResultList <- function(x, ...) {
    .result_list_to_df(x, ...)
}

#' @method [ compareClusterResult
#' @export
`[.compareClusterResult` <- function(x, i, j, asis = FALSE, ...) {
    result <- as.data.frame(x)
    y <- result[i,j, ...]
    if (!asis)
        return(y)
    x@compareClusterResult <- y
    return(x)
}

#' @method [[ compareClusterResult
#' @export
`[[.compareClusterResult` <- function(x, i) {
    ## gc <- geneInCategory(x)
    ## if (!i %in% names(gc))
    ##     stop("input term not found...")
    ## gc[[i]]

    idx <- which(i == x[, "ID"])
    if (length(idx) == 0) 
        stop("input term not found...")

    y <- x[idx, asis = TRUE]
    geneInCategory(y)
}


#' @importFrom utils head
#' @method head compareClusterResult
#' @export
head.compareClusterResult <- function(x, n=6L, ...) {
    head(as.data.frame(x), n, ...)
}


#' @importFrom utils tail
#' @method tail compareClusterResult
#' @export
tail.compareClusterResult <- function(x, n=6L, ...) {
    tail(as.data.frame(x), n, ...)
}


#' @method dim compareClusterResult
#' @export
dim.compareClusterResult <- function(x) {
    dim(as.data.frame(x))
}

#' @method geneID groupGOResult
#' @export
geneID.groupGOResult <- function(x) as.character(x@result$geneID)


#' @method geneInCategory groupGOResult
#' @export
#' @importFrom enrichit geneInCategory
#' @importFrom stats setNames
geneInCategory.groupGOResult <- function(x)
    setNames(strsplit(geneID(x), "/", fixed=TRUE), rownames(x@result))
