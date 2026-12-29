#' KEGG Enrichment Analysis of a gene set.
#' Given a vector of genes, this function will return the enrichment KEGG
#' categories with FDR control.
#'
#'
#' @rdname enrichKEGG
#' @param gene a vector of entrez gene id.
#' @param organism supported organism listed in 'https://www.genome.jp/kegg/catalog/org_list.html';
#'   alternatively a `GSON` object (e.g. from `gson_KEGG()`) holding the annotation, which
#'   allows the analysis to run without contacting KEGG
#' @param keyType one of "kegg", 'ncbi-geneid', 'ncbi-proteinid' and 'uniprot'
#' @param minGSSize minimal size of genes annotated by Ontology term for testing.
#' @param maxGSSize maximal size of genes annotated for testing
#' @inheritParams enricher
#' @param use_internal_data logical, use KEGG.db or latest online KEGG data
#' @return An \code{enrichResult} instance. When \code{use_internal_data = FALSE}
#'   or a \code{GSON} object is supplied, the underlying \code{GSON} release and
#'   access date are recorded in \code{attr(x, "gson_metadata")} and can be
#'   inspected with \code{\link{gson_metadata}}.
#' @export
#' @importMethodsFrom AnnotationDbi mappedkeys
#' @importMethodsFrom AnnotationDbi mget
#' @importClassesFrom methods data.frame
#' @author Guangchuang Yu \url{https://yulab-smu.top}
#' @seealso [enrichResult-class], [compareCluster], [gson_metadata]
#' @keywords manip
#' @examples
#' \dontrun{
#'   data(geneList, package='DOSE')
#'   de <- names(geneList)[1:100]
#'   yy <- enrichKEGG(de, pvalueCutoff=0.01)
#'   head(yy)
#' }
enrichKEGG <- function(
    gene,
    organism = "hsa",
    keyType = "kegg",
    pvalueCutoff = 0.05,
    pAdjustMethod = "BH",
    universe,
    minGSSize = 10,
    maxGSSize = 500,
    qvalueCutoff = 0.2,
    use_internal_data = FALSE
) {
    if (inherits(organism, "character")) {
        if (organism == "cpd") {
            organism = gson_cpd()
        }
    }

    if (inherits(organism, "character")) {
        species <- organismMapper(organism)
        if (use_internal_data) {
            KEGG_DATA <- get_data_from_KEGG_db(species)
        } else {
            KEGG_DATA <- prepare_KEGG(species, "KEGG", keyType)
        }
    } else if (inherits(organism, "GSON")) {
        KEGG_DATA <- organism
        species <- KEGG_DATA@species
        keyType <- KEGG_DATA@keytype
    } else {
        stop("organism should be a species name or a GSON object")
    }

    res <- enrichit::ora_gson(
        gene,
        pvalueCutoff = pvalueCutoff,
        pAdjustMethod = pAdjustMethod,
        universe = universe,
        minGSSize = minGSSize,
        maxGSSize = maxGSSize,
        qvalueCutoff = qvalueCutoff,
        gson = KEGG_DATA
    )
    if (is.null(res)) {
        return(res)
    }

    res@ontology <- "KEGG"
    res@organism <- species
    res@keytype <- keyType

    res <- .attach_gson_metadata(res, KEGG_DATA)
    res <- append_kegg_category(res)
    return(res)
}

.attach_gson_metadata <- function(res, gson_obj) {
    if (is.null(res) || !inherits(gson_obj, "GSON")) {
        return(res)
    }
    avail <- methods::slotNames(gson_obj)
    fields <- c("gsname", "species", "version", "accessed_date", "keytype", "info")
    keep <- intersect(fields, avail)
    meta <- stats::setNames(
        lapply(keep, function(s) methods::slot(gson_obj, s)),
        keep
    )
    attr(res, "gson_metadata") <- meta
    res
}

get_KEGG_Env <- function() {
    if (!exists(".KEGG_clusterProfiler_Env", envir = .GlobalEnv)) {
        pos <- 1
        envir <- as.environment(pos)
        assign(".KEGG_clusterProfiler_Env", new.env(), envir = envir)
    }
    get(".KEGG_clusterProfiler_Env", envir = .GlobalEnv)
}

#' download the latest version of KEGG pathway/module
#'
#'
#' @title download_KEGG
#' @param species species
#' @param keggType one of 'KEGG' or 'MKEGG'
#' @param keyType supported keyType, see bitr_kegg
#' @return list
#' @author Guangchuang Yu
#' @importFrom magrittr %<>%
#' @export
download_KEGG <- function(species, keggType = "KEGG", keyType = "kegg") {
    KEGG_Env <- get_KEGG_Env()

    use_cached <- FALSE

    if (
        exists("organism", envir = KEGG_Env, inherits = FALSE) &&
            exists("_type_", envir = KEGG_Env, inherits = FALSE)
    ) {
        org <- get("organism", envir = KEGG_Env)
        type <- get("_type_", envir = KEGG_Env)

        if (
            org == species &&
                type == keggType &&
                exists("KEGGPATHID2NAME", envir = KEGG_Env, inherits = FALSE) &&
                exists("KEGGPATHID2EXTID", envir = KEGG_Env, inherits = FALSE)
        ) {
            use_cached <- TRUE
        }
    }

    if (use_cached) {
        KEGGPATHID2EXTID <- get("KEGGPATHID2EXTID", envir = KEGG_Env)
        KEGGPATHID2NAME <- get("KEGGPATHID2NAME", envir = KEGG_Env)
    } else {
        if (keggType == "KEGG") {
            kres <- download.KEGG.Path(species)
        } else {
            kres <- download.KEGG.Module(species)
        }

        KEGGPATHID2EXTID <- kres$KEGGPATHID2EXTID
        KEGGPATHID2NAME <- kres$KEGGPATHID2NAME

        assign("organism", species, envir = KEGG_Env)
        assign("_type_", keggType, envir = KEGG_Env)
        assign("KEGGPATHID2NAME", KEGGPATHID2NAME, envir = KEGG_Env)
        assign("KEGGPATHID2EXTID", KEGGPATHID2EXTID, envir = KEGG_Env)
    }

    if (keyType != "kegg") {
        need_idconv <- FALSE
        idconv <- NULL
        if (
            use_cached &&
                exists("key", envir = KEGG_Env, inherits = FALSE) &&
                exists("idconv", envir = KEGG_Env, inherits = FALSE) &&
                exists("idconv_species", envir = KEGG_Env, inherits = FALSE)
        ) {
            key <- get("key", envir = KEGG_Env)
            idconv_sp <- get("idconv_species", envir = KEGG_Env)
            if (identical(key, keyType) && identical(idconv_sp, species)) {
                idconv <- get("idconv", envir = KEGG_Env)
            } else {
                need_idconv <- TRUE
            }
        } else {
            need_idconv <- TRUE
        }

        if (need_idconv || is.null(idconv)) {
            idconv <- KEGG_convert("kegg", keyType, species)
            assign("key", keyType, envir = KEGG_Env)
            assign("idconv_species", species, envir = KEGG_Env)
            assign("idconv", idconv, envir = KEGG_Env)
        }
        colnames(KEGGPATHID2EXTID) <- c("from", "kegg")
        KEGGPATHID2EXTID <- merge(
            KEGGPATHID2EXTID,
            idconv,
            by.x = 'kegg',
            by.y = 'from'
        )
        KEGGPATHID2EXTID <- unique(KEGGPATHID2EXTID[, -1])
    }

    return(list(
        KEGGPATHID2EXTID = KEGGPATHID2EXTID,
        KEGGPATHID2NAME = KEGGPATHID2NAME
    ))
}

prepare_KEGG <- function(species, KEGG_Type = "KEGG", keyType = "kegg") {
    gson_KEGG(species, KEGG_Type, keyType)
}

##' strip KEGG pathway name suffix (e.g., " - Homo sapiens (human)")
##'
##' @param x character vector of pathway names
##' @return character vector with species suffix removed
##' @noRd
strip_kegg_species_suffix <- function(x) {
    sub("\\s-\\s[^-]+$", "", x)
}

## TRUE when a downloaded KEGG table is missing or carries no rows.
##
## @param x value returned by kegg_link()/kegg_list()
## @return logical
## @noRd
download_empty_kegg_data <- function(x) {
    is.null(x) || !is.data.frame(x) || nrow(x) == 0
}

## Message for a failed/empty KEGG download.
## @noRd
kegg_download_failure_message <- function(species) {
    paste(
        sprintf("Failed to download KEGG data for species '%s'.", species),
        "The KEGG response may be empty or its format may have changed.",
        "The 'species' should be one of organisms listed in",
        "'https://www.genome.jp/kegg/catalog/org_list.html'.",
        "Please check your network connection and update the package.",
        "You can also build a local KEGG database with 'createKEGGdb()'",
        "and supply it via the 'KEGG.db' argument."
    )
}

## Message for a non-empty ID table that shares no pathway ID with the name table.
## @noRd
kegg_empty_intersection_message <- function(species) {
    paste(
        sprintf(
            "No KEGG pathway annotation could be assembled for species '%s':",
            species
        ),
        "the downloaded gene/pathway table shares no ID with the pathway-name table.",
        "This usually means the KEGG response format has changed or the 'species'",
        "name is wrong, so the ID/name formats no longer match.",
        "Please check your network connection and update the package.",
        "Alternatively, build a local KEGG database with 'createKEGGdb()'",
        "and supply it via the 'KEGG.db' argument."
    )
}

download.KEGG.Path <- function(species) {
    keggpathid2extid.df <- kegg_link(species, "pathway")
    if (download_empty_kegg_data(keggpathid2extid.df)) {
        stop(kegg_download_failure_message(species), call. = FALSE)
    }

    keggpathid2extid.df[, 1] %<>% gsub("[^:]+:", "", .)
    keggpathid2extid.df[, 2] %<>% gsub("[^:]+:", "", .)

    keggpathid2name.df <- kegg_list("pathway", species)
    if (download_empty_kegg_data(keggpathid2name.df)) {
        stop(kegg_download_failure_message(species), call. = FALSE)
    }

    # keggpathid2name.df[,2] <- sub("\\s-\\s[a-zA-Z ]+\\([a-zA-Z ]+\\)$", "", keggpathid2name.df[,2])
    keggpathid2name.df[, 2] <- strip_kegg_species_suffix(keggpathid2name.df[, 2])
    # keggpathid2name.df[,1] %<>% gsub("path:map", species, .)

    ## if 'species="ko"', ko and map path are duplicated, only keep ko path.
    ##
    ## https://www.kegg.jp/dbget-bin/www_bget?ko+ko00010
    ## https://www.kegg.jp/dbget-bin/www_bget?ko+map0001
    ##
    keggpathid2extid.df <- keggpathid2extid.df[
        keggpathid2extid.df[, 1] %in% keggpathid2name.df[, 1],
    ]

    if (download_empty_kegg_data(keggpathid2extid.df)) {
        stop(kegg_empty_intersection_message(species), call. = FALSE)
    }

    return(list(
        KEGGPATHID2EXTID = keggpathid2extid.df,
        KEGGPATHID2NAME = keggpathid2name.df
    ))
}

download.KEGG.Module <- function(species) {
    keggmodule2extid.df <- kegg_link(species, "module")
    if (download_empty_kegg_data(keggmodule2extid.df)) {
        stop(kegg_download_failure_message(species), call. = FALSE)
    }

    keggmodule2extid.df[, 1] %<>%
        gsub("[^:]+:", "", .) %>%
        gsub(species, "", .) %>%
        gsub("^_", "", .)
    keggmodule2extid.df[, 2] %<>% gsub("[^:]+:", "", .)

    keggmodule2name.df <- kegg_list("module")
    # now module do not nedd sub 'md:'
    # keggmodule2name.df[,1] %<>% gsub("md:", "", .)
    return(list(
        KEGGPATHID2EXTID = keggmodule2extid.df,
        KEGGPATHID2NAME = keggmodule2name.df
    ))
}


#' viewKEGG function is for visualize KEGG pathways
#' works with enrichResult object to visualize enriched KEGG pathway
#'
#'
#' @param obj enrichResult object
#' @param pathwayID pathway ID or index
#' @param foldChange fold change values
#' @param color.low color of low foldChange genes
#' @param color.high color of high foldChange genes
#' @param kegg.native logical
#' @param out.suffix suffix of output file
## @importFrom pathview pathview
## @importFrom pathview kegg.species.code
#' @importFrom utils citation
#' @references Luo et al. (2013) Pathview: an R/Bioconductor package for
#'pathway-based data integration and visualization. \emph{Bioinformatics} (Oxford,
#'England), 29:14 1830--1831, 2013. ISSN 1367-4803
#'\url{http://bioinformatics.oxfordjournals.org/content/abstract/29/14/1830.abstract}
#'PMID: 23740750
#' @noRd
viewKEGG <- function(
    obj,
    pathwayID,
    foldChange,
    color.low = "green",
    color.high = "red",
    kegg.native = TRUE,
    out.suffix = "clusterProfiler"
) {
    if (!inherits(obj, "enrichResult")) {
        stop("only enrichResult object supported.")
    }
    if (obj@ontology != "KEGG") {
        stop("only KEGG supported.")
    }

    print("viewKEGG is a wrapper function of pathview")
    citation("pathview")

    pkg <- "pathview"
    suppressMessages(require(pkg, character.only = TRUE))
    if (is.numeric(pathwayID)) {
        pathwayID <- as.data.frame(obj)[pathwayID, 1]
    }
    if (length(pathwayID) == 1 & pathwayID == "all") {
        pathwayID <- as.data.frame(obj)[, 1]
    }
    m.fc <- max(abs(foldChange))
    bins <- ceiling(m.fc) * 2
    if (bins < 10) {
        bins <- 10
    }
    pathview <- eval(parse(text = pkg))
    res <- lapply(pathwayID, function(pid) {
        pathview(
            gene.data = foldChange,
            pathway.id = pid,
            species = "hsa",
            limit = list(gene = m.fc, cpd = 1),
            bins = list(gene = bins, cpd = 10),
            low = list(gene = color.low, cpd = "blue"),
            high = list(gene = color.high, cpd = "yellow"),
            kegg.native = kegg.native,
            out.suffix = out.suffix,
            new.signature = FALSE
        )
    })
    return(res)
}

organismMapper <- function(organism) {
    ## it only map those previous supported organism

    if (organism == "anopheles") {
        species <- "aga"
    } else if (organism == "arabidopsis") {
        species <- "ath"
    } else if (organism == "bovine") {
        species <- "bta"
    } else if (organism == "canine") {
        species <- "cfa"
    } else if (organism == "chicken") {
        species <- "gga"
    } else if (organism == "chipm") {
        species <- "ptr"
    } else if (organism == "ecolik12") {
        species <- "eco"
    } else if (organism == "ecsakai") {
        species <- "ecs"
    } else if (organism == "fly") {
        species <- "dme"
    } else if (organism == "human") {
        species <- "hsa"
    } else if (organism == "malaria") {
        species <- "pfa"
    } else if (organism == "mouse") {
        species <- "mmu"
    } else if (organism == "pig") {
        species <- "ssc"
    } else if (organism == "rat") {
        species <- "rno"
    } else if (organism == "rhesus") {
        species <- "mcc"
    } else if (organism == "worm" || organism == "celegans") {
        species <- "cel"
    } else if (organism == "xenopus") {
        species <- "xla"
    } else if (organism == "yeast") {
        species <- "sce"
    } else if (organism == "zebrafish") {
        species <- "dre"
    } else {
        species <- organism
    }
    return(species)
}

get_data_from_KEGG_db <- function(species) {
    package <- "KEGG.db"
    if (!requireNamespace(package, quietly = TRUE)) {
        stop("Package 'KEGG.db' is not installed. Please install it.")
    }
    
    KEGGPATHID2EXTID <- get("KEGGPATHID2EXTID", envir = asNamespace(package))
    KEGGPATHID2NAME <- get("KEGGPATHID2NAME", envir = asNamespace(package))
    
    # Filter by species
    # keys are like "hsa00010"
    all_keys <- AnnotationDbi::keys(KEGGPATHID2EXTID)
    pattern <- paste0("^", species)
    species_keys <- all_keys[grep(pattern, all_keys)]
    
    if (length(species_keys) == 0) {
        stop("No data found for species '", species, "' in KEGG.db")
    }
    
    # Get gene IDs
    genes_list <- AnnotationDbi::mget(species_keys, KEGGPATHID2EXTID)
    
    gsid2gene <- data.frame(
        gsid = rep(names(genes_list), times = sapply(genes_list, length)),
        gene = unlist(genes_list),
        stringsAsFactors = FALSE
    )
    
    # Get names
    # KEGGPATHID2NAME keys are usually "00010" (without species prefix)
    path_ids <- sub(pattern, "", species_keys)
    
    names_list <- AnnotationDbi::mget(path_ids, KEGGPATHID2NAME, ifnotfound = NA)
    
    gsid2name <- data.frame(
        gsid = species_keys,
        name = unlist(names_list),
        stringsAsFactors = FALSE
    )
    
    gsid2name <- gsid2name[!is.na(gsid2name$name), ]
    gsid2name$name <- strip_kegg_species_suffix(gsid2name$name)
    
    gson::gson(
        gsid2gene = gsid2gene,
        gsid2name = gsid2name,
        species = species,
        gsname = "KEGG",
        version = "KEGG.db",
        keytype = "ENTREZID"
    )
}
