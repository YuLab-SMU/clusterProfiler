#' add KEGG pathway category information
#'
#' This function appends the KEGG pathway category information to KEGG enrichment result
#' (either output of 'enrichKEGG' or 'gseKEGG')
#'
#' The classification is the KEGG PATHWAY hierarchy published on
#' \url{https://www.genome.jp/kegg/pathway.html}, shipped as a cached table
#' rather than fetched on every call. A pathway released after the cache was
#' built has no row there and comes back with \code{NA} in \code{category} and
#' \code{subcategory}; the cache is refreshed with the package. If the table
#' cannot be downloaded, the classification is skipped with one warning and the
#' result is returned unchanged, without those two columns.
#'
#' @title append_kegg_category
#' @param x KEGG enrichment result
#' @return update KEGG enrichment result with category information
#' @export
#' @author Guangchuang Yu
append_kegg_category <- function(x) {
    if (inherits(x, "enrichResult")) {
        type <- x@ontology
    } else if (inherits(x, "gseaResult")) {
        type <- x@setType
    } else {
        message("--> Not an enrichment result.\n")
        return(x)
    }

    if (type != "KEGG") {
        message("--> Not a KEGG enrichment result")
        return(x)
    }
    kegg_category <- kegg_category_data()
    if (is.null(kegg_category)) {
        ## the table could not be fetched; kegg_category_data() has warned and
        ## the result is still complete apart from the two decoration columns
        return(x)
    }
    d <- x@result
    id <- sub("^\\D+", "", d$ID)
    idx <- match(id, kegg_category$id)
    d2 <- cbind(kegg_category[idx, 1:2], d)
    x@result <- d2
    return(x)
}

#' open KEGG pathway with web browser
#'
#'
#' @title browseKEGG
#' @param x an instance of enrichResult or gseaResult
#' @param pathID pathway ID
#' @return url
#' @importFrom utils browseURL
#' @export
#' @author Guangchuang Yu
browseKEGG <- function(x, pathID) {
    url <- paste0("https://www.kegg.jp/kegg-bin/show_pathway?", pathID, "/", x[pathID, "geneID"])
    browseURL(url)
    invisible(url)
}

#' search kegg organism, listed in https://www.genome.jp/kegg/catalog/org_list.html
#'
#'
#' @title search_kegg_organism
#' @param str string
#' @param by one of 'kegg.code', 'scientific_name' and 'common_name'
#' @param ignore.case TRUE or FALSE
#' @param use_internal_data logical, use kegg_species.rda or latest online KEGG data
#' @return data.frame
#' @export
#' @author Guangchuang Yu
search_kegg_organism <- function(str, by = "scientific_name", ignore.case = FALSE,
                                 use_internal_data = TRUE) {
    if (use_internal_data) {
        by <- match.arg(by, c("kegg_code", "scientific_name", "common_name"))
        kegg_species <- kegg_species_data()
        # Message <- paste("You are using the internal data. ",
        #               "If you want to use the latest data",
        #               "and your internet speed is fast enough, ",
        #                "please set use_internal_data = FALSE")
        # message(Message)
    } else {
        kegg_species <- get_kegg_species()
    }
    idx <- grep(str, kegg_species[, by], ignore.case = ignore.case)
    kegg_species[idx, ]
}


kegg_species_data <- function() {
    get_cached_kegg_data("species")
}

kegg_category_data <- function() {
    KEGG_Env <- get_KEGG_Env()
    if (isTRUE(KEGG_Env$category_unavailable)) {
        return(NULL)
    }

    tryCatch(get_cached_kegg_data("category"), error = function(e) {
        ## The classification decorates a result the enrichment has already
        ## computed, and its table is fetched from GitHub-hosted mirrors that
        ## some networks cannot reach (#833). Losing the two columns is worth a
        ## warning; losing the whole result is not. Remember the failure so a
        ## session that runs one analysis per cluster does not pay for the same
        ## attempt every time.
        KEGG_Env$category_unavailable <- TRUE
        warning(
            "KEGG pathway classification is unavailable: ", conditionMessage(e),
            "\nThe enrichment result is returned without the 'category' and ",
            "'subcategory' columns.",
            "\nThe classification is downloaded once as 'kegg_category.rda' from ",
            "https://yulab-smu.top/clusterProfiler; to restore the columns, fetch ",
            "that file and place it in '", yulab.utils::user_dir("clusterProfiler"),
            "', then restart R.",
            call. = FALSE
        )
        NULL
    })
}

#' @importFrom yulab.utils download_yulab_file
#' @importFrom yulab.utils get_cache
#' @importFrom yulab.utils get_cache_item
get_cached_kegg_data <- function(type = "category") {
    type <- match.arg(type, c("category", "species"))
    basefile <- sprintf("kegg_%s", type)
    file <- sprintf("%s.rda", basefile)
    urls <- c(
        "https://yulab-smu.top/clusterProfiler",
        "https://raw.githubusercontent.com/YuLab-SMU/clusterProfiler/gh-pages"
    )

    d <- download_yulab_file(file, urls, gzfile = FALSE, appname = "clusterProfiler")
    load(d, envir = get_cache())
    get_cache_item(basefile)
}

get_kegg_species <- function(save = FALSE) {
    ## KEGG retired the 'organism' special database name (it now answers
    ## HTTP 400); '/list/genome' returns the same organisms as
    ## '<T number>\t<code>; <scientific name> (<common name>)'.
    url <- "https://rest.kegg.jp/list/genome"
    species <- read.table(url, fill = TRUE, sep = "\t", header = F, quote = "")
    entry <- trimws(sub("^[^;]*;", "", species[, 2]))
    common_name <- sub(".*\\(", "", entry)
    common_name <- sub("\\)", "", common_name)
    scientific_name <- sub(" \\(.*", "", entry)
    ## most organisms have no common name in KEGG; use the scientific name
    ## so that the column is never empty, as '/list/organism' did.
    common_name[!grepl("\\(", entry)] <- scientific_name[!grepl("\\(", entry)]
    kegg_species <- data.frame(
        kegg_code = trimws(sub(";.*", "", species[, 2])),
        scientific_name = scientific_name,
        common_name = common_name
    )

    file <- "kegg_species.rda"
    if (dir.exists("data")) file <- paste0("data/", file)
    if (save) {
        message(sprintf("--> Number of species %s", nrow(kegg_species)))
        message(sprintf("--> Save to %s\n", file))
        save(kegg_species, file = file)
    }
    invisible(kegg_species)
}


## get_kegg_species <- function() {
##     pkg <- "XML"
##     requireNamespace(pkg)
##     readHTMLTable <- eval(parse(text="XML::readHTMLTable"))
##     x <- readHTMLTable("https://www.genome.jp/kegg/catalog/org_list.html")

##     y <- get_species_name(x[[2]], "Eukaryotes")
##     y2 <- get_species_name(x[[3]], 'Prokaryotes')

##     sci_name <- gsub(" \\(.*$", '', y[,2])
##     com_name <- gsub("[^\\(]+ \\(([^\\)]+)\\)$", '\\1', y[,2])
##     eu <- data.frame(kegg_code=unlist(y[,1]),
##                      scientific_name = sci_name,
##                      common_name = com_name,
##                      stringsAsFactors = FALSE)
##     pr <- data.frame(kegg_code=unlist(y2[,1]),
##                      scientific_name = unlist(y2[,2]),
##                      common_name = NA,
##                      stringsAsFactors = FALSE)
##     kegg_species <- rbind(eu, pr)
##     save(kegg_species, file="kegg_species.rda")
##     invisible(kegg_species)
## }

## get_species_name <- function(y, table) {
##     idx <- get_species_name_idx(y, table)
##     t(sapply(1:nrow(idx), function(i) {
##         y[] = lapply(y, as.character)
##         y[i, idx[i,]]
##     }))
## }


## get_species_name_idx <- function(y, table='Eukaryotes') {
##     table <- match.arg(table, c("Eukaryotes", "Prokaryotes"))
##     t(apply(y, 1, function(x) {
##         ii <- which(!is.na(x))
##         n <- length(ii)
##         if (table == "Eukaryotes") {
##             return(ii[(n-2):(n-1)])
##         } else {
##             return(ii[(n-3):(n-2)])
##         }
##     }))
## }

#' Diagnose a failed KEGG REST download
#'
#' Probes the HTTP status with a HEAD request (no response body is downloaded)
#' so that a network failure can be told apart from an HTTP error. Only called
#' after a download has already failed, so the normal path costs no extra
#' request.
#'
#' @param rest_url the URL that failed
#' @param reason the underlying error message
#' @noRd
kegg_rest_failure_message <- function(rest_url, reason) {
    status <- tryCatch(
        httr::status_code(httr::HEAD(rest_url, httr::timeout(15))),
        error = function(e) NA_integer_
    )

    if (is.na(status)) {
        return(paste0(
            "Failed to reach the KEGG REST API at '", rest_url, "'. ",
            "The network is unreachable (connection failed, timed out or DNS ",
            "lookup failed). Please check your network connection and try ",
            "again later, or build a local KEGG database with 'createKEGGdb()'. ",
            "(", reason, ")"
        ))
    }

    if (status >= 400) {
        return(paste0(
            "Failed to download KEGG annotation from '", rest_url,
            "': the request returned HTTP status ", status, ". ",
            "The KEGG REST API may have changed or is temporarily unavailable. ",
            "Please check your network connection and update clusterProfiler, ",
            "or build a local KEGG database with 'createKEGGdb()'. ",
            "(", reason, ")"
        ))
    }

    ## the server answered, yet the download did not complete: usually a
    ## timeout or an interrupted connection on a large response.
    paste0(
        "Failed to download KEGG annotation from '", rest_url,
        "': the server responded with HTTP status ", status,
        " but the download did not complete. This is usually a network ",
        "timeout or an interrupted connection; please try again later. ",
        "(", reason, ")"
    )
}

#' @importFrom yulab.utils yread
kegg_rest <- function(rest_url) {
    message('Reading KEGG annotation online: "', rest_url, '"...')

    ## yread() (readLines) reports HTTP and network failures obscurely, and may
    ## return an empty vector for an error response, which used to surface much
    ## later as a misleading "No gene can be mapped". Fail here instead, and
    ## say which of the two happened.
    content <- tryCatch(
        yread(rest_url),
        error = function(e) {
            stop(kegg_rest_failure_message(rest_url, conditionMessage(e)),
                 call. = FALSE)
        }
    )

    content <- content[!grepl("^[[:space:]]*$", content)]
    if (length(content) == 0) {
        stop("Failed to download KEGG annotation from '", rest_url,
             "': the response was empty. The requested data may not exist ",
             "in KEGG or the KEGG REST API is temporarily unavailable.",
             call. = FALSE)
    }

    tab_pos <- regexpr("\t", content, fixed = TRUE)
    if (all(tab_pos > 0L)) {
        col1 <- substr(content, 1L, tab_pos - 1L)
        rest <- substr(content, tab_pos + 1L, nchar(content))
        tab_pos2 <- regexpr("\t", rest, fixed = TRUE)
        col2 <- ifelse(tab_pos2 > 0L, substr(rest, 1L, tab_pos2 - 1L), rest)
        res <- data.frame(
            from = col1,
            to = col2,
            stringsAsFactors = FALSE
        )
    } else {
        parts <- strsplit(content, "\t", fixed = TRUE)
        res <- data.frame(
            from = vapply(parts, function(p) if (length(p) >= 1L) p[[1L]] else NA_character_, character(1)),
            to = vapply(parts, function(p) if (length(p) >= 2L) p[[2L]] else NA_character_, character(1)),
            stringsAsFactors = FALSE
        )
    }
    return(res)
}


## https://www.genome.jp/kegg/rest/keggapi.html
## kegg_link('hsa', 'pathway')
kegg_link <- function(target_db, source_db) {
    url <- paste0("https://rest.kegg.jp/link/", target_db, "/", source_db, collapse = "")
    kegg_rest(url)
}


kegg_list <- function(db, species = NULL) {
    if (db == "pathway") {
        url <- paste("https://rest.kegg.jp/list", db, species, sep = "/")
    } else {
        ## module do not need species
        url <- paste("https://rest.kegg.jp/list", db, sep = "/")
    }

    kegg_rest(url)
}

#' convert ko ID to descriptive name
#'
#'
#' @title ko2name
#' @param ko ko ID
#' @return data.frame
#' @importFrom stats na.omit
#' @export
#' @author guangchuang yu
ko2name <- function(ko) {
    ko <- unique(stats::na.omit(as.character(ko)))
    res <- lapply(ko, function(k) {
        url <- paste0("https://rest.kegg.jp/get/", k)
        content <- tryCatch(yulab.utils::yread(url), error = function(e) character())
        if (!length(content)) {
            data.frame(ko = k, name = NA_character_, stringsAsFactors = FALSE)
        } else {
            nm_line <- content[grep("^NAME[[:space:]]+", content)][1]
            if (is.na(nm_line)) {
                nm <- NA_character_
            } else {
                m <- regexpr("^NAME[[:space:]]+(.+)$", nm_line, perl = TRUE)
                whole <- regmatches(nm_line, m)
                nm <- sub("^NAME[[:space:]]+", "", whole)
            }
            data.frame(ko = k, name = nm, stringsAsFactors = FALSE)
        }
    })
    do.call(rbind, res)
}
