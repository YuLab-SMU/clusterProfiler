#' plot GO graph
#'
#' `plotGOgraph()` is deprecated: it now delegates to `goplot()`, which draws
#' the enriched GO induced graph with the current enrichplot rendering. New
#' code should call `goplot()` directly.
#'
#' `firstSigNodes` is forwarded as `showCategory`; the topGO-only arguments
#' `useInfo`, `sigForAll` and `useFullNames` are accepted for backward
#' compatibility but no longer have any effect.
#'
#' @title plotGOgraph
#' @param x output of enrichGO or gseGO
#' @param firstSigNodes number of significant nodes (retangle nodes in the graph),
#'   forwarded to `goplot(showCategory = )`
#' @param useInfo additional info (topGO only; ignored)
#' @param sigForAll if TRUE the score/p-value of all nodes in the DAG is shown,
#'   otherwise only score will be shown (topGO only; ignored)
#' @param useFullNames logical (topGO only; ignored)
#' @param ... additional parameters passed to `goplot()`
#' @return the `ggplot` object returned by `goplot()`
#' @export
#' @author Guangchuang Yu
plotGOgraph <- function(x,
                        firstSigNodes = 10,
                        useInfo = "all",
                        sigForAll = TRUE,
                        useFullNames = TRUE, ...) {

    warning("plotGOgraph() is deprecated; please use goplot() instead.",
            call. = FALSE)

    if (! class(x) %in% c("gseaResult", "enrichResult")) {
        stop("x should be output of gseGO or enrichGO...")
    }

    if (nrow(x) == 0L) {
        stop("no enriched terms to plot")
    }

    dots <- list(...)
    if (! "showCategory" %in% names(dots)) {
        dots$showCategory <- firstSigNodes
    }

    do.call(goplot, c(list(x), dots))
}
