#' @method as.data.frame compareClusterResult
#' @export
as.data.frame.compareClusterResult <- getFromNamespace("as.data.frame.compareClusterResult", "enrichplot")

#' @method as.data.frame groupGOResult
#' @export
as.data.frame.groupGOResult <- function(x, ...) {
    as.data.frame(x@result, ...)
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
        cbind(DB = rep(nms[[i]], nrow(df)), df, stringsAsFactors = FALSE)
    })
    out <- as.data.frame(dplyr::bind_rows(dfs), stringsAsFactors = FALSE)
    if (nrow(out) > 0L && "DB" %in% colnames(out)) {
        lvls <- unique(nms)
        out$DB <- factor(out$DB, levels = lvls)
    }
    out
}

#' Extract GSON annotation metadata attached to an enrichment result
#'
#' Returns the annotation metadata list (`gsname`, `species`, `version`,
#' `accessed_date`, `keytype`, `info`) recorded from the underlying `GSON`
#' object on results returned by [enrichKEGG()], [enrichMKEGG()], [gseKEGG()],
#' and [gseMKEGG()], or `NULL` if no `GSON` metadata is attached.
#'
#' @param x An enrichment result object (e.g. `enrichResult` or `gseaResult`).
#' @return A named list of `GSON` metadata fields, or `NULL`.
#' @export
gson_metadata <- function(x) {
    attr(x, "gson_metadata", exact = TRUE)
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
