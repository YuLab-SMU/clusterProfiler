#' @title Interpret Enrichment Results Using LLMs
#' @description
#' Functions for interpreting functional enrichment analysis results using
#' Large Language Models. Supports single-call interpretation, multi-agent
#' deep analysis, and hierarchical cluster strategies.
#'
#' Built on top of aisdk's `generate_object()` for reliable structured output,
#' and the Agent/Session system for multi-agent pipelines.
#' @name interpret
NULL

# ============================================================================
# Schema Definitions
# ============================================================================
#' @importFrom aisdk generate_object z_object z_string z_array z_enum ChatSession Agent
.interpretation_schema <- function() {
  z_object(
    overview = z_string("High-level summary of the key biological processes identified"),
    regulatory_drivers = z_string(
      "Key transcription factors or master regulators and their potential role in driving the observed pathways"
    ),
    key_mechanisms = z_string(
      "Explanation of underlying biological mechanisms, grouping pathways into major themes"
    ),
    crosstalk = z_string(
      "Discussion of potential interactions and regulatory networks between pathways"
    ),
    hypothesis = z_string(
      "A coherent biological hypothesis connecting the pathways (What) to biological meaning (So What)"
    ),
    narrative = z_string(
      "A cohesive paragraph suitable for the Results or Discussion section of a scientific paper"
    ),
    refined_network = z_array(
      z_object(
        source = z_string("Source gene or protein"),
        target = z_string("Target gene or protein"),
        interaction = z_string("Type of interaction: binding, activation, inhibition, etc."),
        reason = z_string("Why this edge is biologically relevant")
      ),
      description = "Core regulatory network edges"
    ),
    network_evidence = z_string(
      "Description of specific protein complexes or signaling modules that support the conclusion"
    )
  )
}

.annotation_schema <- function() {
  z_object(
    cell_type = z_string("The identified cell type label"),
    confidence = z_enum(c("High", "Medium", "Low"), description = "Confidence level of the annotation"),
    reasoning = z_string(
      "Explanation of why this cell type was assigned, citing specific markers or pathways from the input"
    ),
    regulatory_drivers = z_string("Key TFs or master regulators that define this cell type/state"),
    markers = z_array(
      z_string(),
      description = "Key markers or pathways from the input that support this decision"
    ),
    refined_network = z_array(
      z_object(
        source = z_string("Source gene or protein"),
        target = z_string("Target gene or protein"),
        interaction = z_string("Type of interaction"),
        reason = z_string("Why this edge is relevant")
      ),
      description = "Core regulatory network edges"
    ),
    network_evidence = z_string("Protein complexes or signaling modules that support the conclusion")
  )
}

# Synthesizer output of interpret_agent(): the interpretation fields plus a direct answer to the
# question the context poses and, when other tools' results were supplied as `prior`, a verdict on
# them. Kept separate from .interpretation_schema() so interpret() returns exactly what it did.
.synthesis_schema <- function(has_prior = FALSE) {
  base <- .interpretation_schema()
  extra <- list(
    conclusion = z_string(paste(
      "The single most direct answer to the question the context poses (for example a cell type,",
      "a regulator, or a disrupted complex), in a few words. 'None' if the context poses no such question."
    ))
  )
  if (has_prior) {
    extra$prior_verdict <- z_enum(
      c("Confirmed", "Refined", "Corrected", "Not assessable"),
      description = "Whether the enrichment and gene evidence confirms, refines or corrects the results supplied by other tools"
    )
    extra$prior_rationale <- z_string(
      "Why the other tools' results were confirmed, refined or corrected, citing pathways or genes from the input"
    )
  }
  do.call(z_object, c(base$properties, extra))
}

.cleaner_schema <- function() {
  z_object(
    kept_pathways = z_array(z_string(), description = "Pathway names to keep"),
    discarded_pathways = z_array(z_string(), description = "Discarded pathway names"),
    reasoning = z_string("Explanation of the filtering strategy used")
  )
}

.detective_schema <- function() {
  z_object(
    key_drivers = z_array(
      z_string(),
      description = "Top 3-5 driver genes (TFs, Kinases)"
    ),
    functional_modules = z_array(
      z_string(),
      description = "Identified functional modules (e.g., TCR Complex, Cell Cycle G1/S)"
    ),
    refined_network = z_array(
      z_object(
        source = z_string("Source gene"),
        target = z_string("Target gene"),
        interaction = z_string("Type: activation, inhibition, binding, etc."),
        reason = z_string("Evidence for this interaction")
      ),
      description = "Core regulatory sub-network"
    ),
    network_evidence = z_string("How the network supports the identified drivers")
  )
}

# ============================================================================
# Model ID Helper
# ============================================================================

#' @title Infer Model ID
#' @description
#' Maps bare model names to the aisdk `provider:model` format for backward
#' compatibility. Emits a warning when guessing and suggests the explicit form.
#' If the model already contains a colon, it is returned as-is.
#'
#' @param model A model string, either bare (e.g., "deepseek-chat") or fully
#'   qualified (e.g., "deepseek:deepseek-chat").
#' @return A string in `provider:model` format.
#' @keywords internal
infer_model_id <- function(model) {
  if (!is.character(model) || length(model) != 1 || !nzchar(model)) {
    rlang::abort("`model` must be a non-empty model ID string.")
  }

  if (grepl(":", model, fixed = TRUE)) {
    return(model)
  }

  provider <- NULL

  patterns <- list(
    deepseek = "^deepseek-",
    openai = "^(gpt-|o[0-9]|chatgpt-)",
    anthropic = "claude",
    gemini = "^gemini-",
    bailian = "^(qwen-|qwq-|glm-)",
    volcengine = "^(doubao-|deepseek-r1)",
    stepfun = "^step-",
    xai = "^grok-",
    nvidia = "^(nvidia/|meta/llama)",
    openrouter = "/"
  )

  for (name in names(patterns)) {
    if (grepl(patterns[[name]], model, ignore.case = TRUE)) {
      provider <- name
      break
    }
  }

  if (is.null(provider)) {
    rlang::abort(c(
      paste0("Cannot infer provider for model: ", model),
      "i" = "Use the explicit 'provider:model' format.",
      "i" = "Example: 'gemini:gemini-3-flash-preview', 'openai:gpt-4o', 'deepseek:deepseek-chat'"
    ))
  }

  full_id <- paste0(provider, ":", model)
  rlang::warn(c(
    paste0("Inferred model ID as '", full_id, "'. Consider using the explicit format."),
    "i" = paste0("Use: model = '", full_id, "'")
  ))
  full_id
}

#' @keywords internal
.normalize_interpret_model <- function(model = NULL) {
  if (is.null(model) || inherits(model, "LanguageModelV1")) {
    return(model)
  }

  infer_model_id(model)
}

# ============================================================================
# Input Processing
# ============================================================================

#' @keywords internal
process_enrichment_input <- function(x, n_pathways) {
  get_df <- function(obj) {
    if (inherits(obj, "compareClusterResult") || inherits(obj, "enrichResult") || inherits(obj, "gseaResult")) {
      return(as.data.frame(obj))
    } else if (is.data.frame(obj)) {
      return(obj)
    }
    rlang::abort("Unsupported input type. Expected enrichResult, compareClusterResult, gseaResult, or data.frame.")
  }

  get_top_n <- function(df, n) {
    if (nrow(df) == 0) {
      return(df)
    }
    if ("ID" %in% names(df)) df <- df[!is.na(df$ID), , drop = FALSE]
    if ("p.adjust" %in% names(df)) {
      df <- df[order(df$p.adjust), ]
    } else if ("pvalue" %in% names(df)) {
      df <- df[order(df$pvalue), ]
    }
    if (is.null(n) || !is.finite(n)) df else utils::head(df, n)
  }

  # The input gene slots hold the IDs the enrichment was run on (often ENTREZID), while the
  # term table of a readable object holds symbols. Return symbols so the marker list the
  # model reads is gene names rather than bare numeric IDs.
  get_genes <- function(obj, cluster = NULL) {
    if (inherits(obj, "enrichResult")) {
      return(.ids_to_symbols(obj@gene, obj))
    } else if (inherits(obj, "compareClusterResult")) {
      if (!is.null(cluster) && !is.null(obj@geneClusters)) {
        if (cluster %in% names(obj@geneClusters)) {
          return(.ids_to_symbols(obj@geneClusters[[cluster]], obj))
        }
      }
    }
    NULL
  }

  if (is.list(x) && !inherits(x, "enrichResult") && !inherits(x, "gseaResult") &&
    !inherits(x, "compareClusterResult") && !is.data.frame(x)) {
    if ("df" %in% names(x) && is.data.frame(x$df)) {
      return(list(Default = x))
    }
    dfs <- lapply(x, get_df)
    has_cluster <- all(vapply(dfs, function(d) "Cluster" %in% names(d), logical(1)))
    combined_df <- do.call(rbind, dfs)
    if (has_cluster) {
      df_list <- split(combined_df, combined_df$Cluster)
      res_list <- lapply(names(df_list), function(cl) {
        list(df = get_top_n(df_list[[cl]], n_pathways), genes = NULL)
      })
      names(res_list) <- names(df_list)
      return(res_list)
    } else {
      return(list(Default = list(df = get_top_n(combined_df, n_pathways), genes = NULL)))
    }
  } else {
    df <- get_df(x)
    if ("Cluster" %in% names(df)) {
      df_list <- split(df, df$Cluster)
      res_list <- lapply(names(df_list), function(cl) {
        list(df = get_top_n(df_list[[cl]], n_pathways), genes = get_genes(x, cl))
      })
      names(res_list) <- names(df_list)
      return(res_list)
    } else {
      return(list(Default = list(df = get_top_n(df, n_pathways), genes = get_genes(x))))
    }
  }
}

# ============================================================================
# PPI Helper
# ============================================================================

#' @keywords internal
.get_ppi_context_text <- function(genes, x = NULL, limit = 50) {
  if (length(genes) == 0) {
    return(NULL)
  }

  input_for_ppi <- utils::head(genes, limit)
  current_taxID <- "auto"
  if (!is.null(x) && inherits(x, "enrichResult") && !is.list(x)) {
    current_taxID <- tryCatch(getTaxID(x@organism), error = function(e) "auto")
  }

  tryCatch(
    {
      g <- getPPI(input_for_ppi, taxID = current_taxID, output = "igraph", network_type = "functional")
      if (is.null(g)) {
        return(NULL)
      }
      el <- igraph::as_data_frame(g, what = "edges")
      if (nrow(el) == 0) {
        return(NULL)
      }
      if ("score" %in% names(el)) el <- el[order(el$score, decreasing = TRUE), ]
      el_subset <- utils::head(el, limit)
      edges_text <- apply(el_subset, 1, function(row) {
        score_info <- if ("score" %in% names(row)) paste0(" (Score: ", row["score"], ")") else ""
        paste0(row["from"], " -- ", row["to"], score_info)
      })
      paste(edges_text, collapse = "\n")
    },
    # A failed STRING query used to return NULL silently, so a call with add_ppi = TRUE ran without any
    # network and nothing said so (observed 2026-09-30: an unreadable CA bundle made every query fail).
    error = function(e) {
      rlang::warn(paste0("add_ppi = TRUE, but the STRING query failed; interpreting without PPI evidence. ",
                         conditionMessage(e)))
      NULL
    }
  )
}

# ============================================================================
# Prompt Helpers (return system + user prompt pair)
# ============================================================================

.format_pathway_text <- function(df) {
  # A gseaResult reports its member genes (the leading edge) as core_enrichment, not geneID;
  # without it the model saw GSEA terms with no genes at all.
  cols <- intersect(c("ID", "Description", "GeneRatio", "NES", "p.adjust", "pvalue", "geneID", "core_enrichment"), names(df))
  paste(
    apply(df[, cols, drop = FALSE], 1, function(row) {
      paste(names(row), row, sep = ": ", collapse = ", ")
    }),
    collapse = "\n"
  )
}

.build_data_sections <- function(pathway_text, context = NULL, ppi_network = NULL,
                                 fold_change = NULL, top_genes = NULL,
                                 fold_change_label = NULL, gene_stats = NULL,
                                 pathway_context = NULL) {
  parts <- character(0)
  if (!is.null(context) && nzchar(context)) {
    parts <- c(parts, paste0("Experimental Context:\n", context))
  }
  parts <- c(parts, paste0("Enriched Terms:\n", pathway_text))
  ## Rendered next to the terms rather than after the gene list, because it is a
  ## reading of those terms; the block carries its own "context, not evidence"
  ## instruction so the legacy prompts stay byte-identical.
  if (!is.null(pathway_context) && length(pathway_context)) {
    parts <- c(parts, paste0("Regulator-Pathway Attribution (context only):\n",
                             paste(pathway_context, collapse = "\n")))
  }
  if (!is.null(top_genes) && nzchar(top_genes)) {
    parts <- c(parts, paste0("Input Genes (most up-regulated first when fold changes are supplied):\n", top_genes))
  }
  if (!is.null(ppi_network)) {
    parts <- c(parts, paste0("PPI Network (Edge List from STRING):\n", ppi_network))
  }
  if (!is.null(fold_change)) {
    parts <- c(parts, paste0(fold_change_label %||% "Top Regulated Genes (Log2 Fold Change)", ":\n", fold_change))
  }
  if (!is.null(gene_stats) && nzchar(gene_stats)) {
    parts <- c(parts, paste0("Gene-Level Statistics:\n", gene_stats))
  }
  paste(parts, collapse = "\n\n")
}

.interpretation_system_prompt <- function() {
  paste0(
    "You are an expert biologist and bioinformatics researcher.\n\n",
    "Analyze enrichment results using Chain-of-Thought reasoning:\n",
    "1. Source Deconvolution: Distinguish Biological Processes/Pathways (WHAT), ",
    "Upstream Regulators/TFs (WHO), and Phenotypes/Diseases (OUTCOME).\n",
    "2. Gene-Level Analysis: Identify shared key genes and unique functional modules.\n",
    "3. Causal Integration: Connect Regulators -> Processes -> Outcomes.\n",
    "4. Contextual Mapping: Map themes to the experimental context.\n",
    "5. Network Analysis: Identify functional modules and key hubs from PPI data.\n",
    "6. Network Refinement: Prune PPI to the most biologically relevant edges.\n\n",
    "GROUNDING INSTRUCTION:\n",
    "- Every claim MUST be supported by specific evidence from the provided enrichment results.\n",
    "- Cite supporting pathway names in parentheses.\n",
    "- Do not make claims that cannot be directly inferred from the provided data."
  )
}

## Authority is serialized separately from term evidence so pathway reduction
## cannot erase an entity's verdict or its writable ceiling.
.adjudication_declaration <- function(verdicts = NULL) {
  rules <- paste0(
    "ADJUDICATION: Only `supported` findings may be discussed as mechanisms, ",
    "and never more strongly than their `writable` sentence permits. ",
    "`single_source` is a hypothesis: never promote it to an established mechanism ",
    "or a verified driver. `absent` means no source found evidence rather than ",
    "that none exists; `untested` is not an absence. ",
    "Only entities in the structured rows below may be discussed as findings. ",
    "These rows are authoritative over term descriptions, pathway ",
    "context and prior knowledge: preserve exact regulator identity; do not replace ",
    "a family, complex, alias or collided label with a specific gene. ",
    "Preserve `direction` (the collection programme) separately from ",
    "`measured_direction` (the perturbation response) and `perturbation_effect`. ",
    "Do not reverse these fields or infer a direction where that field is null or mixed. ",
    "Preserve an explicit `perturbation_effect` even when `measured_direction` is mixed: ",
    "opposite perturbation methods can have opposite responses yet imply the same effect. ",
    "Never infer an effect when `perturbation_effect` is null. ",
    "No verdict proves an upstream causal driver in the caller's experiment. ",
    "These are writing constraints, not a guarantee of model compliance.")
  rows <- .adjudication_prompt_rows(verdicts)
  if (is.null(rows)) rules else paste0(rules, "\nADJUDICATION_ROWS_JSON:\n", rows)
}

## The interpretation system prompt, with the adjudication declaration appended
## when there is one. Annotation prompts are built elsewhere and never carry it.
##
## Split out from the caller so "append, never substitute" can be tested without
## a model: the four legacy input types have to keep the prompt they had byte for
## byte, and comparing strings is the only way to know that.
.interpretation_system_prompt_for <- function(system_extra = NULL) {
  sys <- .interpretation_system_prompt()
  if (is.null(system_extra) || !length(system_extra)) return(sys)
  paste0(sys, "\n\n", system_extra)
}

## What interpret() adds to the system prompt when `prior` is supplied. The verdict rules are
## those of the Synthesizer in interpret_agent(), so the two entry points judge another tool's
## answer the same way.
.prior_instruction <- function() {
  paste0(
    "OTHER TOOLS' RESULTS:\n",
    "- The input ends with results of other tools. They are claims to check, not evidence.\n",
    "- Judge them against the enriched terms and the input genes: Confirmed if the evidence ",
    "supports them as given, Refined if it supports a more specific or partly different answer, ",
    "Corrected if it contradicts them, Not assessable if the evidence cannot decide.\n",
    "- Conclusion: answer the question the context poses in a few words, from the evidence. ",
    "Your conclusion follows the evidence, not the tools."
  )
}

.annotation_system_prompt <- function(cluster_id) {
  base <- paste0(
    "You are an expert cell biologist analyzing cluster ", cluster_id,
    " from a single-cell RNA-seq experiment.\n\n",
    "Use the following logic:\n",
    "1. Source Deconvolution: Distinguish Cell Type Markers, Biological Pathways, and Upstream TFs.\n",
    "2. Comparative Analysis (CRITICAL): Do NOT just look at the top 1 enriched term.\n",
    "   - Compare the top 3-5 enriched terms as candidates.\n",
    "   - Use specific Marker Genes to vote among candidates.\n",
    "   - Rule of Exclusion: If top term is 'Cell Type A' but gene list has markers for 'Cell Type B' ",
    "and lacks key markers for 'Cell Type A', assign 'Cell Type B'.\n",
    "3. Pathway Context: Use functional pathways to infer cell state or function.\n",
    "4. Integration: Combine marker specificity with pathway function.\n",
    "5. Network Analysis: Use PPI data to identify functional modules.\n\n",
    "Confidence Calibration:\n",
    "- High: Specific markers definitively distinguish the label.\n",
    "- Medium: Strong shared markers but weak discriminatory markers.\n",
    "- Low: Conflicting evidence.\n\n",
    "GROUNDING INSTRUCTION (STRICT):\n",
    "- NO HALLUCINATION: Do not invent markers or pathways not present in the input.\n",
    "- CITATION REQUIRED: Every conclusion must cite specific pathways or markers from the data."
  )
  paste0(base, "\n\nTask: Identify the cell type of this cluster based on the enrichment results and marker genes.")
}

# ============================================================================
# Core: interpret()
# ============================================================================

#' Interpret enrichment results using LLMs
#'
#' Sends enrichment results along with optional experimental context to an LLM
#' to generate a structured biological interpretation, hypothesis, and narrative
#' suitable for a publication.
#'
#' Uses `generate_object()` internally for reliable structured output with
#' automatic JSON repair, eliminating manual parsing failures.
#'
#' @param x An enrichment result object (`enrichResult`, `gseaResult`,
#'   `compareClusterResult`, or a `data.frame` with pathway columns).
#' @param context A string describing the experimental background
#'   (e.g., "scRNA-seq of mouse myocardial infarction at day 3").
#' @param n_pathways Maximum number of terms (per cluster) sent to the model, taken in order
#'   of adjusted p-value after reduction. `NULL` (default) sends every term that passes the
#'   object's cutoffs; with `reduce = TRUE`, those left after [reduce_redundancy()]. On five
#'   public lists a cap below the number of representatives named fewer themes of the full
#'   result; for a model with a short context, lower `reduce_threshold` (for example 0.3)
#'   before setting a cap.
#' @param model Optional LLM model. When `NULL` (default), uses the aisdk
#'   package-wide default model configured via `aisdk::set_model()`.
#'   You can also supply a model ID in `provider:model` format
#'   (e.g., `"deepseek:deepseek-chat"`, `"gemini:gemini-2.5-flash"`) or a
#'   `LanguageModelV1` object. Bare model names are supported with a warning
#'   (e.g., `"deepseek-chat"`).
#' @param add_ppi Logical, whether to query STRING PPI network data. Default FALSE.
#' @param gene_fold_change Named numeric vector of log fold changes for expression context.
#'   For a `gseaResult` left `NULL`, the ranked list the GSEA was run on (`x@geneList`) is
#'   used, so the leading-edge genes reach the model with their values.
#' @param gene_stats Optional data frame of per-gene statistics from the differential
#'   analysis behind `x` (a limma `topTable()`, DESeq2 `results()`, edgeR `topTags()` or
#'   Seurat `FindMarkers()` table). Recognised columns: the gene (`gene`, `SYMBOL`, `symbol`,
#'   `gene_symbol`, `ENTREZID`, `ID`, or the row names), the log fold change (`log2FC`,
#'   `logFC`, `log2FoldChange`, `avg_log2FC`) and the adjusted p-value (`padj`, `adj.P.Val`,
#'   `FDR`, `p_val_adj`, `p.adjust`). When supplied, the genes of the enriched terms are listed
#'   with log fold change and FDR, and the most significant up- and down-regulated genes are
#'   added, so that the genes the model names are read from the data rather than from the term
#'   names. It also supplies `gene_fold_change` when that is `NULL`.
#' @param prior Optional results of other tools to be checked against the enrichment
#'   evidence (a SingleR or scGPT label, a TF-activity ranking): a string, or a named list or
#'   vector with one element per cluster. They are sent as claims to check, not as evidence,
#'   and the result gains `conclusion` (the answer to the question the context poses),
#'   `prior_verdict` (Confirmed, Refined, Corrected or Not assessable) and `prior_rationale`.
#'   Left `NULL` (default), the request is the one made before this argument existed.
#' @param max_tokens Maximum tokens for the LLM response. Default 8192.
#'   Some models (especially reasoning models) may need much higher values
#'   (e.g., 16384 or more) to produce complete structured output.
#' @param temperature Sampling temperature. Default 0.3.
#' @param reduce Logical. Run [reduce_redundancy()] before building the prompt, so every
#'   significant theme reaches the model once: Wang similarity for GO results, Jaccard
#'   overlap of member genes for KEGG and other gene-set collections. Default `TRUE`; a
#'   no-op for data frames and lists.
#' @param reduce_threshold Similarity threshold passed to [reduce_redundancy()]. `NULL`
#'   (default) uses its default of 0.7.
#' @param reasoning Optional reasoning/thinking configuration passed through to the
#'   provider, e.g. \code{list(type = "enabled", budget_tokens = 4096)}. Left \code{NULL}
#'   the request is byte-identical to one made before this argument existed. Whatever is
#'   passed is recorded in the execution stamp as \code{reasoning_requested}, alongside
#'   \code{reasoning_evidence} -- whether the response actually carried a reasoning block.
#' @param verbose Logical, whether to print debug messages showing raw API
#'   responses, token usage, and JSON parsing details. Default FALSE.
#'   Equivalent to setting `options(aisdk.debug = TRUE)` for the call.
#' @param reduce_go,go_reduction_threshold Earlier names of `reduce` and `reduce_threshold`,
#'   still accepted; a call that passes `reduce_go` keeps its earlier default threshold of 0.7.
#' @return An `interpretation` object (list): overview, regulatory_drivers, key_mechanisms,
#'   crosstalk, hypothesis, narrative, refined_network and network_evidence; with `prior`,
#'   also `conclusion`, `prior_verdict` and `prior_rationale`.
#' @md
#' @export
#' @examples
#' \dontrun{
#' # Basic usage with a data frame
#' df <- data.frame(
#'   ID = c("GO:0006915", "GO:0008284"),
#'   Description = c("apoptotic process", "positive regulation of proliferation"),
#'   GeneRatio = c("10/100", "20/100"),
#'   p.adjust = c(0.01, 0.02),
#'   geneID = c("TP53/BAX", "MYC/CCND1/CDK4")
#' )
#' res <- interpret(df,
#'   model = "deepseek:deepseek-chat",
#'   context = "Cancer proliferation study"
#' )
#' # Every significant term left after reduce_redundancy() (the default)
#' ego <- enrichGO(gene = genes, OrgDb = org.Mm.eg.db, ont = "BP")
#' res <- interpret(ego)
#' # A shorter prompt for a model with a short context: merge more terms per theme
#' res <- interpret(ego, reduce_threshold = 0.3)
#' # Reuse aisdk's global default model
#' # aisdk::set_model("openai:gpt-4o-mini")
#' # res <- interpret(df, context = "Cancer proliferation study")
#' print(res)
#' }
interpret <- function(x,
                      context = NULL,
                      n_pathways = NULL,
                      model = NULL,
                      add_ppi = FALSE,
                      gene_fold_change = NULL,
                      gene_stats = NULL,
                      prior = NULL,
                      max_tokens = 8192,
                      temperature = 0.3,
                      reduce = TRUE,
                      reduce_threshold = NULL,
                      reasoning = NULL,
                      verbose = FALSE,
                      reduce_go = NULL,
                      go_reduction_threshold = NULL) {
  if (missing(x)) rlang::abort("Enrichment result 'x' is required.")
  .interpret_run(
    x, context = context, n_pathways = n_pathways, model = model, task = "interpretation",
    add_ppi = add_ppi, gene_fold_change = gene_fold_change, gene_stats = gene_stats, prior = prior,
    max_tokens = max_tokens,
    temperature = temperature, reduce = reduce, reduce_threshold = reduce_threshold,
    reasoning = reasoning, verbose = verbose, reduce_go = reduce_go,
    go_reduction_threshold = go_reduction_threshold
  )
}

# One structured call per unit. `task = "cell_type"` is kept internal for interpret_hierarchical(),
# whose Major -> Minor constraint needs a cell-type label at the major level; interpret() itself
# always runs the interpretation schema.
.interpret_run <- function(x,
                           context = NULL,
                           n_pathways = NULL,
                           model = NULL,
                           task = "interpretation",
                           add_ppi = FALSE,
                           gene_fold_change = NULL,
                           gene_stats = NULL,
                           prior = NULL,
                           max_tokens = 8192,
                           temperature = 0.3,
                           reduce = TRUE,
                           reduce_threshold = NULL,
                           reasoning = NULL,
                           verbose = FALSE,
                           reduce_go = NULL,
                           go_reduction_threshold = NULL) {

  old_debug <- getOption("aisdk.debug", FALSE)
  if (isTRUE(verbose)) {
    options(aisdk.debug = TRUE)
    on.exit(options(aisdk.debug = old_debug), add = TRUE)
  }

  # An evidenceBundle is reduced to the entities its own evidence supports
  # before anything else runs, and becomes a named list of per-collection data
  # frames -- the shape process_enrichment_input() already handles. Every other
  # input type takes the existing path unchanged.
  bundle <- NULL
  verdicts <- NULL
  pathway_context <- NULL
  system_extra <- NULL
  ## Adjudication is a step, not an option. Accepting a bundle here as well
  ## would let a caller pay for a model call while skipping the decision about
  ## which claims survive it, and the whole point of separating
  ## adjudicate() is that the decision happens before the prose.
  if (inherits(x, "evidenceBundle")) {
    rlang::abort(c(
      "`interpret()` no longer accepts an `evidenceBundle`.",
      i = "Call `adjudicate()` first, then pass the `adjudication` to `interpret()`.",
      i = paste0("The verdict decides which claims may be written; skipping it ",
                 "would let a single-source finding be narrated as a mechanism.")
    ))
  }
  if (inherits(x, "adjudication")) {
    bundle <- x$evidence
    ## The verdict table is the authority for what may be said. It has to be
    ## carried, not recomputed: a caller may have adjudicated at a stricter
    ## `min_independent`, and recomputing here with the default would quietly
    ## admit exactly what their adjudication ruled out.
    verdicts <- x$verdicts
    pathway_context <- .mechanism_pathway_context(x)
    ## Only an adjudicated run carries the declaration; the legacy types keep
    ## their prompt unchanged, which is what lets the four of them stay frozen.
    system_extra <- .adjudication_declaration(verdicts)
    x <- .process_evidence_input(bundle, n_pathways, verdicts = verdicts)
    if (is.null(x)) {
      rlang::abort(c(
        paste0("No entity in this adjudication carries level A or B with a ",
               "`supported` or `single_source` verdict."),
        i = "Nothing may be asserted about a mechanism, so there is nothing to interpret.",
        i = "Inspect the `adjudication` and its `$diagnostics` to see what was tested."
      ))
    }
  }

  # Deterministic reduction before any prompt is built (see reduce_redundancy()).
  x <- .reduce_for_prompt(x, reduce, reduce_threshold, reduce_go, go_reduction_threshold)
  x <- .readable_for_prompt(x)

  model <- .normalize_interpret_model(model)
  res_list <- process_enrichment_input(x, n_pathways)
  gene_fold_change <- .fc_to_symbols(gene_fold_change, x)
  gene_stats <- .gene_stats_table(gene_stats, x)
  fc_label <- NULL
  gene_padj <- NULL
  if (!is.null(gene_stats)) {
    if (is.null(gene_fold_change)) gene_fold_change <- stats::setNames(gene_stats$log2FC, gene_stats$gene)
    gene_padj <- stats::setNames(gene_stats$padj, gene_stats$gene)
    fc_label <- "Genes of the Enriched Terms (log2 fold change, FDR)"
  } else if (is.null(gene_fold_change) && inherits(x, "gseaResult") && length(x@geneList) > 0) {
    # A gseaResult holds the ranked list it was run on, but no input-gene slot: without this the
    # model read leading-edge gene names with no value, and had to guess each gene's direction
    # from the sign of the term's NES.
    gene_fold_change <- .fc_to_symbols(x@geneList, x)
    fc_label <- "Genes of the Enriched Terms (the ranking statistic the GSEA was run on)"
  }
  gene_stats_text <- .gene_stats_text(gene_stats)

  .prov <- .prov_new()

  if (length(res_list) == 0) {
    return(.attach_provenance(
      structure(
        list(overview = "No significant pathways found to interpret.", confidence = "None"),
        class = c("interpretation", "list")
      ),
      .prov_finalize(.prov, "interpret", NA_character_)
    ))
  }

  .ev_sha <- .evidence_digest_all(x, res_list)

  results <- lapply(names(res_list), function(name) {
    item <- res_list[[name]]
    df <- item$df
    message(sprintf("Interpreting cluster: %s (%d terms)", name, nrow(df)))
    genes <- item$genes

    top_genes_text <- .get_top_genes_text(genes, gene_fold_change)

    if (nrow(df) == 0 && is.null(top_genes_text)) {
      res <- list(
        cluster = name,
        overview = "No significant pathways enriched and no marker genes available for interpretation.",
        confidence = "None"
      )
      class(res) <- c("interpretation", "list")
      return(res)
    }

    pathway_text <- if (nrow(df) > 0) .format_pathway_text(df) else "No significant enriched pathways found."

    ppi_text <- .get_ppi_if_requested(add_ppi, df, genes, x)
    fc_text <- .get_fc_text(gene_fold_change, df, genes, padj = gene_padj)

    user_prompt <- .build_data_sections(
      pathway_text, context, ppi_text, fc_text, top_genes_text,
      fold_change_label = fc_label, gene_stats = gene_stats_text,
      pathway_context = pathway_context
    )

    # Another tool's answer is appended after the evidence, labelled as a claim to check.
    current_prior <- .resolve_prior(prior, name)
    if (!is.null(current_prior)) current_prior <- paste(unlist(current_prior), collapse = "\n")
    has_prior <- identical(task, "interpretation") && !is.null(current_prior) && nzchar(current_prior)
    if (has_prior) {
      user_prompt <- paste0(user_prompt,
        "\n\nResults of other tools (claims to check against the evidence above, not evidence):\n",
        current_prior)
    }

    res <- .call_generate_object(
      model = model,
      task = task,
      cluster_id = name,
      user_prompt = user_prompt,
      system_extra = system_extra,
      max_tokens = max_tokens,
      temperature = temperature,
      reasoning = reasoning,
      collector = .prov,
      stage = paste0("interpret:", name),
      has_prior = has_prior
    )

    res$cluster <- name
    .postprocess_network(res)
  })

  names(results) <- names(res_list)
  .p <- .prov_finalize(.prov, "interpret", .ev_sha,
                       extra = if (!is.null(prior)) list(prior_supplied = TRUE) else list())

  if (length(results) == 1 && names(results)[1] == "Default") {
    return(.attach_evidence(.attach_provenance(results[[1]], .p), bundle,
                            verdicts = verdicts))
  }
  class(results) <- c("interpretation_list", "list")
  .attach_evidence(.attach_provenance(results, .p), bundle, verdicts = verdicts)
}

# ============================================================================
# Core: interpret_agent()
# ============================================================================

## Agent 4 (Reviewer): schema + system prompt, used by interpret_agent() when review = TRUE.
## Internal helpers (not exported); audits the synthesized draft for grounding,
## overclaiming, and experimental-label fidelity.
.reviewer_schema <- function() {
  z_object(
    verdict = z_string("'pass' if every claim is grounded; 'revise' if any unsupported, overclaimed, or mislabeled claim exists"),
    grounding_score = z_string("High / Medium / Low: how well the draft's claims are supported by the provided evidence"),
    issues = z_array(
      z_object(
        claim = z_string("the specific problematic statement, quoted from the draft"),
        problem = z_string("why it is unsupported, overclaimed, or mislabeled"),
        severity = z_string("high / medium / low")
      ),
      description = "Grounding problems found; empty array if none"
    ),
    evidence_sufficiency = z_enum(
      c("sufficient", "partial", "insufficient"),
      description = "Whether the supplied evidence classes can support a claim at the resolution the draft asserts. 'insufficient' when the draft names a specific entity that the evidence cannot single out."
    ),
    supported_resolution = z_string(
      "The finest level of claim the evidence actually supports, stated plainly (e.g. 'pathway/module level: oxidative phosphorylation is perturbed' rather than 'gene level: ATP5F1C was knocked down'). Use the draft's own domain vocabulary."
    ),
    abstain_recommended = z_enum(
      c("no", "yes"),
      description = "'yes' if the specific attribution should be withheld entirely and only the supported-resolution statement reported. Independent of grounding_score: a draft can cite only real genes and still over-resolve."
    ),
    corrected_overview = z_string("Overview rewritten to remove unsupported claims, fix any mislabeled experimental groups or contrast direction, and downgrade any claim that exceeds supported_resolution to that resolution; if nothing needs fixing, faithfully restate the original"),
    adjusted_confidence = z_string("High / Medium / Low after audit"),
    warnings = z_array(z_string(), description = "Caveats a reader must be told")
  )
}

.reviewer_system_prompt <- function() {
  paste0(
    "You are 'Agent Reviewer', a skeptical bioinformatics auditor. You did NOT run the analysis; ",
    "your only job is to verify the DRAFT interpretation against the PROVIDED EVIDENCE.\n",
    "Rules:\n",
    "1. GROUNDING: every mechanism, driver, cell-type or phenotype claim must trace to an enriched pathway or gene present in the evidence. Flag any pathway or gene cited that is NOT in the evidence. Distinguish an explicitly-labelled *inferred* regulator (allowed if marked as an inference) from a gene falsely presented as observed in the data (a hallucination).\n",
    "2. CONTRAST / LABEL FIDELITY: the draft must describe the experimental groups exactly as the context states. If the context's contrast is 'A_vs_B', the draft must NOT silently relabel it (e.g. calling a susceptible-vs-control contrast 'resilient vs non-resilient').\n",
    "3. OVERCLAIMING: flag correlation-as-causation, claims of 'discovered/proven' mechanism, or phenotype attribution unsupported by enrichment.\n",
    "4. EVIDENCE SUFFICIENCY (resolution): judge whether the evidence CLASSES supplied can support a claim as specific as the draft makes, and set evidence_sufficiency, supported_resolution and abstain_recommended accordingly. This is separate from grounding: a draft may cite only genes that are present and still resolve far beyond what the evidence can single out. Guidance: enrichment of a shared process (e.g. many members of one complex or pathway) supports a claim at PATHWAY/COMPLEX level, but does not single out WHICH member was perturbed; without directionality, upstream-regulator or TF enrichment, or interaction evidence, a named single-gene cause is not supported. Naming a gene while separately declaring low confidence does NOT resolve this -- if the evidence cannot support the attribution, set abstain_recommended = 'yes' and state the supported claim instead. Do not manufacture doubt either: when the evidence does single out the entity, say sufficient.\n",
    "5. Do NOT introduce new biology, genes, or pathways. Only audit and, where needed, soften, downgrade in resolution, or correct.\n",
    "Return verdict, grounding_score, evidence_sufficiency, supported_resolution, abstain_recommended, issues, a corrected_overview, adjusted_confidence, and reader warnings."
  )
}

#' Interpret enrichment results using a multi-agent pipeline (Deep Mode)
#'
#' Employs specialized AI agents in sequence for rigorous interpretation, and is the entry
#' point that combines the enrichment evidence with the results of other tools (`prior`)
#' into a conclusion:
#' \enumerate{
#'   \item Agent Cleaner: Filters noise and selects relevant pathways.
#'   \item Agent Detective: Identifies key regulators and functional modules.
#'   \item Agent Synthesizer: Produces a coherent biological narrative.
#'   \item Agent Reviewer (optional, \code{review = TRUE}): Audits the draft for
#'     grounding, overclaiming, and experimental-label fidelity; flags issues and
#'     returns a corrected overview.
#' }
#'
#' Uses aisdk's Agent and Session system for shared context across agents.
#'
#' @param x An enrichment result object.
#' @param context A string describing the experimental background. State the question the
#'   analysis should answer here (for example "which cell type is this cluster?"); the answer
#'   is returned as `conclusion`.
#' @param prior Optional results of other tools to be checked against the enrichment
#'   evidence, as text: a SingleR or scGPT label, a ranked list of transcription factors from
#'   a regulon analysis, the protein complexes enriched in the gene list, and so on. A single
#'   string applies to every cluster; a named character vector or list supplies one entry
#'   per cluster. The Detective and the Synthesizer see it as a claim to check, not as
#'   evidence, and the result gains `prior_verdict` (Confirmed, Refined, Corrected or Not
#'   assessable) and `prior_rationale`.
#' @param n_pathways Maximum number of terms (per cluster) the Cleaner starts from, taken in
#'   order of adjusted p-value after reduction. `NULL` (default) uses every term that passes
#'   the object's cutoffs; with `reduce = TRUE`, those left after [reduce_redundancy()].
#' @param model Optional LLM model. When `NULL` (default), uses the aisdk
#'   package-wide default model configured via `aisdk::set_model()`. You can
#'   also supply a model ID in `provider:model` format or a `LanguageModelV1`
#'   object. Bare model names are supported with a warning.
#' @param add_ppi Logical, whether to query PPI data. Default FALSE.
#' @param gene_fold_change Named numeric vector of log fold changes. When supplied, every
#'   input gene is also listed to the Detective and the Synthesizer, most up-regulated first.
#' @param max_tokens Maximum tokens per agent call. Default 8192.
#' @param temperature Sampling temperature. Default 0.3.
#' @param review Logical, whether to run a final Reviewer agent (Agent 4) that
#'   audits the synthesized draft against the input evidence for grounding,
#'   overclaiming, experimental-label fidelity, and **evidence sufficiency**
#'   (whether the supplied evidence classes can support a claim as specific as
#'   the draft makes). When `TRUE`, the result gains a `review` field
#'   (verdict, grounding_score, evidence_sufficiency, supported_resolution,
#'   abstain_recommended, issues, adjusted_confidence, warnings) and
#'   `overview_original`; if the verdict is `"revise"`, `overview` is replaced
#'   by the corrected version, in which claims exceeding `supported_resolution`
#'   are downgraded to that resolution. Default `FALSE`, which reproduces the released
#'   three-agent behavior exactly: the audit is an addition a caller opts into,
#'   and leaving it off keeps existing scripts measuring what they measured
#'   before. Note that the audit roughly doubles wall-clock time per unit and
#'   adds one model call, and that it is not infallible -- on objects where the
#'   Synthesizer returned nothing it has been observed to return `pass` with a
#'   `High` grounding score.
#' @param reduce Logical. Run [reduce_redundancy()] before building any prompt, as
#'   [interpret()] does: Wang similarity for GO results, Jaccard overlap of member genes
#'   for other gene-set collections. Deterministic and makes no model call. Default `TRUE`.
#' @param reduce_threshold Similarity threshold passed to [reduce_redundancy()]. `NULL`
#'   (default) uses its default of 0.7.
#' @param reasoning Optional reasoning/thinking configuration passed through to the
#'   provider, e.g. `list(type = "enabled", budget_tokens = 4096)`. Left `NULL` the
#'   request is byte-identical to one made before this argument existed. Whatever is
#'   passed is recorded in the execution stamp as `reasoning_requested`, alongside
#'   `reasoning_evidence` -- whether the response actually carried a reasoning block.
#'   The two are separate because a gateway can accept the parameter and drop it, and
#'   the caller can only observe the second.
#' @param verbose Logical, whether to print debug messages. Default FALSE.
#' @param reduce_go,go_reduction_threshold Earlier names of `reduce` and `reduce_threshold`,
#'   still accepted; a call that passes `reduce_go` keeps its earlier default threshold of 0.7.
#' @return An `interpretation` object with deep analysis fields, `conclusion` (the answer to
#'   the question the context poses), plus regulatory_drivers, refined_network, and
#'   network_evidence from the detective agent. When `prior` is supplied, also
#'   `prior_verdict` and `prior_rationale`. When `review = TRUE`, also includes `review` and
#'   `overview_original`. The `review` field reports grounding separately from
#'   resolution: `abstain_recommended = "yes"` flags a draft whose cited
#'   evidence is real but which resolves to a more specific entity than that
#'   evidence can single out, with `supported_resolution` giving the claim the
#'   evidence does support.
#' @md
#' @export
#' @examples
#' \dontrun{
#' res <- interpret_agent(df,
#'   model = "openai:gpt-4o",
#'   context = "scRNA-seq of mouse MI day 3"
#' )
#' print(res)
#' # Check another tool's answer against the enrichment evidence
#' res <- interpret_agent(ego_cluster3,
#'   context = "PBMC scRNA-seq; which cell type is cluster 3?",
#'   gene_fold_change = fc3, prior = "SingleR (HPCA): T_cell:CD4+_Naive"
#' )
#' res$conclusion; res$prior_verdict
#' }
interpret_agent <- function(x,
                            context = NULL,
                            prior = NULL,
                            n_pathways = NULL,
                            model = NULL,
                            add_ppi = FALSE,
                            gene_fold_change = NULL,
                            max_tokens = 8192,
                            temperature = 0.3,
                            review = FALSE,
                            reduce = TRUE,
                            reduce_threshold = NULL,
                            reasoning = NULL,
                            verbose = FALSE,
                            reduce_go = NULL,
                            go_reduction_threshold = NULL) {
  if (missing(x)) rlang::abort("Enrichment result 'x' is required.")

  old_debug <- getOption("aisdk.debug", FALSE)
  if (isTRUE(verbose)) {
    options(aisdk.debug = TRUE)
    on.exit(options(aisdk.debug = old_debug), add = TRUE)
  }

  # The same deterministic reduction interpret() runs, before any model call.
  x <- .reduce_for_prompt(x, reduce, reduce_threshold, reduce_go, go_reduction_threshold)
  x <- .readable_for_prompt(x)

  model <- .normalize_interpret_model(model)
  res_list <- process_enrichment_input(x, n_pathways)
  gene_fold_change <- .fc_to_symbols(gene_fold_change, x)

  .prov <- .prov_new()

  if (length(res_list) == 0) {
    return(.attach_provenance(
      structure(
        list(overview = "No significant pathways found to interpret."),
        class = c("interpretation", "list")
      ),
      .prov_finalize(.prov, "interpret_agent", NA_character_)
    ))
  }

  .ev_sha <- .evidence_digest_all(x, res_list)

  results <- lapply(names(res_list), function(name) {
    item <- res_list[[name]]
    df <- item$df
    original_genes <- item$genes
    fallback_mode <- FALSE

    if (nrow(df) == 0) {
      if (!is.null(original_genes) && length(original_genes) > 0) {
        fallback_mode <- TRUE
        rlang::warn(sprintf(
          "Cluster '%s': No enriched pathways. Falling back to gene-based interpretation.", name
        ))
        pathway_text <- paste(
          "No significant pathways enriched.",
          "Input Genes:", paste(original_genes, collapse = ", ")
        )
      } else {
        return(NULL)
      }
    } else {
      pathway_text <- .format_pathway_text(df)
    }

    ppi_text <- .get_ppi_if_requested(add_ppi, df, original_genes, x, fallback_mode)
    fc_text <- .get_fc_text(gene_fold_change, df, original_genes, fallback_mode)
    marker_text <- if (!is.null(gene_fold_change)) .get_top_genes_text(original_genes, gene_fold_change) else NULL
    current_prior <- .resolve_prior(prior, name)
    if (!is.null(current_prior)) current_prior <- paste(unlist(current_prior), collapse = "\n")
    has_prior <- !is.null(current_prior) && nzchar(current_prior)
    prior_text <- if (has_prior) {
      paste0("\n\nResults of other tools (claims to check against the evidence above, not evidence):\n", current_prior)
    } else {
      ""
    }

    session <- ChatSession$new(model = model)

    # --- Agent 1: Cleaner ---
    cleaned_pathways <- pathway_text
    if (!fallback_mode) {
      message(sprintf("Processing cluster '%s' with Agent 1: The Cleaner...", name))
      cleaner <- Agent$new(
        name = "cleaner",
        description = "Filters noise and selects relevant pathways from enrichment results",
        system_prompt = paste0(
          "You are 'Agent Cleaner', an expert bioinformatics curator.\n",
          "Your task is to filter enriched pathways to retain only those relevant to the experimental context.\n\n",
          "Instructions:\n",
          "1. REMOVE 'housekeeping' pathways (Ribosome, Spliceosome, RNA transport) unless specifically relevant.\n",
          "2. REMOVE redundant or overly broad terms.\n",
          "3. KEEP disease-specific, tissue-specific, or phenotype-driving pathways."
        ),
        model = model
      )

      cleaner_prompt <- paste0(
        if (!is.null(context)) paste0("Context: ", context, "\n\n") else "",
        "Raw Enriched Pathways:\n", pathway_text
      )

      cleaner_res <- tryCatch(
        {
          gen <- .gen_object_stamped(
            reasoning = reasoning,
            collector = .prov, stage = "cleaner",
            model = model, prompt = cleaner_prompt,
            schema = .cleaner_schema(), schema_name = "cleaner_result",
            system = cleaner$system_prompt,
            temperature = temperature, max_tokens = max_tokens
          )
          # A 200 that does not parse is a failure, not a result. generate_object() raises no
          # condition in that case, so a bare `gen$object` hands NULL to the caller; every
          # downstream is.list()/!is.null() guard then skips silently, and for the synthesizer
          # the NULL reaches .postprocess_network(), where `class(res) <-` on NULL aborts the
          # whole run with "attempt to set an attribute on NULL" (observed 2026-08-27, both
          # review = TRUE arms of the A1 public-case ablation). Raising here routes the failure
          # to the handler below, which warns and -- for the synthesizer -- returns a marked
          # placeholder, so the call is reported rather than fatal.
          .stop_if_unparsed(gen, "Cleaner")
          gen$object
        },
        error = function(e) {
          rlang::warn(paste0("Agent Cleaner failed: ", e$message, ". Using unfiltered pathways."))
          NULL
        }
      )

      if (!is.null(cleaner_res) && !is.null(cleaner_res$kept_pathways)) {
        cleaned_pathways <- paste(
          "Selected Relevant Pathways (filtered by Agent Cleaner):",
          paste(cleaner_res$kept_pathways, collapse = ", "),
          "\nReasoning:", cleaner_res$reasoning,
          sep = "\n"
        )
        session$set_memory("cleaner_result", cleaner_res)
      }
    }

    # --- Agent 2: Detective ---
    message(sprintf("Processing cluster '%s' with Agent 2: The Detective...", name))
    detective <- Agent$new(
      name = "detective",
      description = "Identifies key regulators and functional modules from enrichment and network data",
      system_prompt = paste0(
        "You are 'Agent Detective', an expert systems biologist.\n",
        "Identify Key Drivers (Regulators) and Functional Modules from the filtered pathways and network data.\n\n",
        "Instructions:\n",
        "1. Identify potential Master Regulators (TFs, Kinases) that explain the pathways.\n",
        "2. Define Functional Modules using PPI network connections.\n",
        "3. Refine the PPI network to a core regulatory sub-network."
      ),
      model = model
    )

    detective_prompt <- paste0(
      if (!is.null(context)) paste0("Context: ", context, "\n\n") else "",
      if (fallback_mode) "WARNING: No significant enriched pathways found. Analyzing RAW GENE LISTS.\n\n" else "",
      "Filtered Pathways:\n", cleaned_pathways,
      if (!is.null(ppi_text)) paste0("\n\nPPI Network Evidence:\n", ppi_text) else "",
      if (!is.null(fc_text)) paste0("\n\nGene Fold Changes:\n", fc_text) else "",
      if (!is.null(marker_text)) paste0("\n\nInput Genes (most up-regulated first):\n", marker_text) else "",
      prior_text
    )

    detective_res <- tryCatch(
      {
        gen <- .gen_object_stamped(
          reasoning = reasoning,
          collector = .prov, stage = "detective",
          model = model, prompt = detective_prompt,
          schema = .detective_schema(), schema_name = "detective_result",
          system = detective$system_prompt,
          temperature = temperature, max_tokens = max_tokens
        )
        .stop_if_unparsed(gen, "Detective")
        gen$object
      },
      error = function(e) {
        rlang::warn(paste0("Agent Detective failed: ", e$message))
        NULL
      }
    )

    if (!is.null(detective_res)) {
      session$set_memory("detective_result", detective_res)
    }

    # --- Agent 3: Synthesizer ---
    message(sprintf("Processing cluster '%s' with Agent 3: The Storyteller...", name))
    detective_text <- .format_detective_report(detective_res)

    synthesizer_prompt <- paste0(
      if (!is.null(context)) paste0("Context: ", context, "\n\n") else "",
      if (fallback_mode) "WARNING: No significant enriched pathways found. Interpret with caution.\n\n" else "",
      "Data Sources:\n",
      "1. Relevant Pathways:\n", cleaned_pathways, "\n\n",
      "2. Detective's Report (Drivers & Modules):\n", detective_text,
      if (!is.null(marker_text)) paste0("\n\n3. Input Genes (most up-regulated first):\n", marker_text) else "",
      prior_text
    )

    synth_system <- paste0(
      "You are 'Agent Storyteller', a senior scientific writer.\n",
      "Synthesize the findings from previous agents into a coherent biological narrative.\n\n",
      "Instructions:\n",
      "1. Write a comprehensive Overview.\n",
      "2. Explain Key Mechanisms, linking Regulators -> Modules -> Pathways.\n",
      "3. Formulate a Hypothesis.\n",
      "4. Draft a Narrative paragraph for a paper.\n",
      "5. Conclusion: answer the question the context poses in a few words, from the evidence.",
      if (has_prior) paste0(
        "\n6. Other tools' results were supplied. Judge them against the pathways, the Detective's ",
        "report and the marker genes: Confirmed if the evidence supports them as given, Refined if ",
        "it supports a more specific or partly different answer, Corrected if it contradicts them, ",
        "Not assessable if the evidence cannot decide. Your conclusion follows the evidence, not the tools."
      ) else ""
    )

    final_res <- tryCatch(
      {
        gen <- .gen_object_stamped(
          reasoning = reasoning,
          collector = .prov, stage = "synthesizer",
          model = model, prompt = synthesizer_prompt,
          schema = .synthesis_schema(has_prior), schema_name = "synthesis_result",
          system = synth_system,
          temperature = temperature, max_tokens = max_tokens
        )
        .stop_if_unparsed(gen, "Synthesizer")
        gen$object
      },
      error = function(e) {
        rlang::warn(paste0("Agent Synthesizer failed: ", e$message))
        list(overview = "Agent Synthesizer failed to produce structured output.", confidence = "None")
      }
    )

    if (is.list(final_res)) {
      final_res$cluster <- name
      if (fallback_mode) final_res$data_source <- "gene_list_only"
      if (!is.null(detective_res)) {
        final_res$regulatory_drivers <- detective_res$key_drivers
        final_res$refined_network <- detective_res$refined_network
        final_res$network_evidence <- detective_res$network_evidence
      }
    }

    ## Agent 4: The Reviewer -- audit the draft for grounding, overclaiming, label fidelity,
    ## and whether the evidence class present can support the resolution the draft claims.
    if (isTRUE(review) && is.list(final_res) && !is.null(final_res$overview)) {
      message(sprintf("Processing cluster '%s' with Agent 4: The Reviewer...", name))
      ## Evidence inventory: state which evidence classes are present and which are ABSENT.
      ## Without this the Reviewer cannot judge sufficiency -- it sees what was given but has no
      ## way to know what was withheld, so it audits only what is in front of it and lets a
      ## single-gene attribution built on term-level evidence pass.
      evidence_inventory <- paste0(
        "EVIDENCE INVENTORY (what the analysts did and did NOT have)\n",
        "- Enriched term table with member genes: PRESENT\n",
        "- Experimental context: ", if (!is.null(context) && nzchar(context)) "PRESENT" else "ABSENT", "\n",
        "- Gene-level directionality (log fold change): ",
        if (!is.null(fc_text)) "PRESENT" else "ABSENT (no up/down direction available)", "\n",
        "- Protein-protein interaction network: ",
        if (!is.null(ppi_text)) "PRESENT" else "ABSENT (no physical-interaction evidence)", "\n",
        "- Inferred-driver report from the Detective agent: ",
        if (!is.null(detective_text) && nzchar(detective_text))
          "PRESENT (these are INFERENCES, not observations)" else "ABSENT", "\n",
        "- Upstream regulator / TF enrichment, ChIP or perturbation evidence: ",
        "ABSENT unless it appears in the term table above\n\n"
      )
      reviewer_prompt <- paste0(
        "EVIDENCE GIVEN TO THE ANALYSTS\n",
        if (!is.null(context)) paste0("Experimental context: ", context, "\n\n") else "",
        "Enriched pathways (name and member genes):\n", cleaned_pathways, "\n\n",
        if (!is.null(detective_text) && nzchar(detective_text))
          paste0("Detective's report (inferred drivers/modules):\n", detective_text, "\n\n") else "",
        evidence_inventory,
        "DRAFT INTERPRETATION TO AUDIT\n",
        "Overview: ", final_res$overview %||% "", "\n",
        "Key mechanisms: ", final_res$key_mechanisms %||% "", "\n",
        "Hypothesis: ", final_res$hypothesis %||% "", "\n",
        "Narrative: ", final_res$narrative %||% "", "\n",
        "Regulatory drivers: ", paste(unlist(final_res$regulatory_drivers), collapse = ", "), "\n\n",
        "Audit the draft strictly against the evidence, and judge separately whether the ",
        "evidence classes listed in the inventory can support the resolution the draft claims. ",
        "A draft that states LOW confidence and then asserts a specific attribution anyway is ",
        "exactly the case rule 4 exists to catch: report it, set the resolution the evidence ",
        "does support, and rewrite the overview at that resolution."
      )
      review_res <- tryCatch(
        {
          gen <- .gen_object_stamped(
            reasoning = reasoning,
            collector = .prov, stage = "reviewer",
            model = model, prompt = reviewer_prompt,
            schema = .reviewer_schema(), schema_name = "reviewer_result",
            system = .reviewer_system_prompt(),
            temperature = temperature, max_tokens = max_tokens
          )
          .stop_if_unparsed(gen, "Reviewer")
          gen$object
        },
        error = function(e) {
          rlang::warn(paste0("Agent Reviewer failed: ", e$message))
          NULL
        }
      )
      if (!is.null(review_res)) {
        final_res$overview_original <- final_res$overview
        final_res$review <- review_res
        if (!is.null(review_res$verdict) && tolower(review_res$verdict) == "revise" &&
            !is.null(review_res$corrected_overview) && nzchar(review_res$corrected_overview)) {
          final_res$overview <- review_res$corrected_overview
        }
      }
    }

    .postprocess_network(final_res)
  })

  results <- Filter(Negate(is.null), results)
  names(results) <- vapply(results, function(r) r$cluster %||% "Unknown", character(1))
  .p <- .prov_finalize(.prov, "interpret_agent", .ev_sha,
                       extra = list(review_enabled = isTRUE(review), prior_supplied = !is.null(prior)))

  if (length(results) == 1 && names(results)[1] == "Default") {
    return(.attach_provenance(results[[1]], .p))
  }
  class(results) <- c("interpretation_list", "list")
  .attach_provenance(results, .p)
}

# ============================================================================
# Core: interpret_hierarchical()
# ============================================================================

#' Interpret enrichment results using a hierarchical strategy
#'
#' First interprets major clusters to establish lineage context, then interprets
#' sub-clusters with hierarchical constraints from the major cluster annotations.
#'
#' @param x_minor Enrichment result for sub-clusters.
#' @param x_major Enrichment result for major clusters.
#' @param mapping A named vector mapping sub-cluster IDs to major cluster IDs.
#' @param model Optional LLM model. When `NULL` (default), uses the aisdk
#'   package-wide default model configured via `aisdk::set_model()`. You can
#'   also supply a model ID in `provider:model` format or a `LanguageModelV1`
#'   object. Bare model names are supported with a warning.
#' @param max_tokens Maximum tokens. Default 8192.
#' @param temperature Sampling temperature. Default 0.3.
#' @param n_pathways,reduce,reduce_threshold Passed to both levels, as in \code{interpret()}:
#'   by default every significant term left after [reduce_redundancy()].
#' @return An `interpretation_list` object with a cell-type label (`cell_type`, `confidence`,
#'   `reasoning`, `markers`) per sub-cluster.
#' @export
interpret_hierarchical <- function(x_minor,
                                   x_major,
                                   mapping,
                                   model = NULL,
                                   max_tokens = 8192,
                                   temperature = 0.3,
                                   n_pathways = NULL,
                                   reduce = TRUE,
                                   reduce_threshold = NULL) {
  model <- .normalize_interpret_model(model)

  message("Step 1: Interpreting Major Clusters to establish lineage context...")
  res_major <- .interpret_run(
    x_major,
    context = NULL, model = model, task = "cell_type",
    max_tokens = max_tokens, temperature = temperature,
    n_pathways = n_pathways, reduce = reduce, reduce_threshold = reduce_threshold
  )

  message("Step 2: Interpreting Sub-clusters using hierarchical constraints...")
  x_minor <- .reduce_for_prompt(x_minor, reduce, reduce_threshold)
  x_minor <- .readable_for_prompt(x_minor)
  res_list_minor <- process_enrichment_input(x_minor, n_pathways = n_pathways)

  results <- lapply(names(res_list_minor), function(name) {
    specific_context <- NULL
    if (name %in% names(mapping)) {
      major_id <- mapping[[name]]
      major_info <- .extract_major_info(res_major, major_id)
      if (!is.null(major_info) && !is.null(major_info$cell_type)) {
        specific_context <- paste0(
          "Hierarchical Constraint: This cluster is a confirmed subcluster of the '",
          major_info$cell_type,
          "' lineage. Focus on distinguishing the specific subtype or state within this lineage."
        )
      }
    }

    if (is.null(specific_context)) {
      rlang::warn(paste("No major lineage context found for sub-cluster:", name))
    }

    res <- .interpret_run(
      res_list_minor[[name]],
      context = specific_context, model = model,
      task = "cell_type", max_tokens = max_tokens, temperature = temperature
    )
    if (is.list(res)) res$cluster <- name
    res
  })

  names(results) <- names(res_list_minor)
  class(results) <- c("interpretation_list", "list")
  results
}

# ============================================================================
# Internal Helpers
# ============================================================================

.diagnose_failure <- function(finish_reason, raw_text, max_tokens) {
  raw_len <- nchar(raw_text %||% "")

  if (finish_reason == "length" && raw_len == 0) {
    return(list(
      message = paste0(
        "Token limit exhausted (max_tokens=", max_tokens, "). ",
        "The model used all tokens on internal reasoning and produced no output."
      ),
      suggestion = paste0(
        "Increase max_tokens. Try: max_tokens = ", max(max_tokens * 4, 16384)
      ),
      fallback_overview = paste0(
        "Model ran out of tokens (max_tokens=", max_tokens,
        "). Re-run with a higher max_tokens value."
      )
    ))
  }

  if (finish_reason == "length" && raw_len > 0) {
    return(list(
      message = paste0(
        "Token limit exhausted (max_tokens=", max_tokens, "). ",
        "The JSON output was truncated, causing parse failure."
      ),
      suggestion = paste0(
        "Increase max_tokens. Try: max_tokens = ", max(max_tokens * 2, 8192)
      ),
      fallback_overview = raw_text
    ))
  }

  if (raw_len > 0) {
    return(list(
      message = "Model returned text but it could not be parsed as valid JSON.",
      suggestion = "The model may not follow JSON instructions well. Try a different model or lower temperature.",
      fallback_overview = raw_text
    ))
  }

  list(
    message = "Model returned an empty response.",
    suggestion = "Try a different model, or check that your API key has access to this model.",
    fallback_overview = "Model returned empty response. Try a different model or increase max_tokens."
  )
}

# Map input gene IDs to symbols using the object's own gene2Symbol table (filled by
# setReadable / readable = TRUE). IDs without a mapping are kept unchanged, so objects that
# were never made readable, or were built on symbols, pass through untouched.
.ids_to_symbols <- function(ids, obj) {
  if (length(ids) == 0) return(ids)
  map <- tryCatch(obj@gene2Symbol, error = function(e) NULL)
  if (length(map) == 0 || is.null(names(map))) return(ids)
  sym <- unname(map[as.character(ids)])
  ifelse(is.na(sym) | !nzchar(sym), ids, sym)
}

# Objects built on Entrez IDs without a symbol table -- gseGO() on the DOSE geneList, the vignette
# path, is one -- carry numbers in geneID / core_enrichment, and a model cannot read a number as a
# gene. For the prompt such an object is made readable through the OrgDb of its organism when that
# package is installed; anything else passes through unchanged.
.readable_for_prompt <- function(x) {
  if (!inherits(x, c("enrichResult", "gseaResult", "compareClusterResult"))) return(x)
  if (isTRUE(tryCatch(x@readable, error = function(e) FALSE))) return(x)
  if (!identical(toupper(tryCatch(x@keytype, error = function(e) "")), "ENTREZID")) return(x)
  org <- tryCatch(x@organism, error = function(e) "")
  orgdb <- if (grepl("sapiens|human|^hsa$", org, ignore.case = TRUE)) {
    "org.Hs.eg.db"
  } else if (grepl("musculus|mouse|^mmu$", org, ignore.case = TRUE)) {
    "org.Mm.eg.db"
  } else {
    NA_character_
  }
  if (is.na(orgdb) || !requireNamespace(orgdb, quietly = TRUE)) return(x)
  tryCatch(setReadable(x, OrgDb = orgdb, keyType = "ENTREZID"), error = function(e) x)
}

# gene_fold_change is documented as keyed by the IDs used in the enrichment; rename it to
# symbols with the same table so it can be matched against the symbol-keyed term table.
.fc_to_symbols <- function(gene_fold_change, obj) {
  if (is.null(gene_fold_change) || is.null(names(gene_fold_change))) return(gene_fold_change)
  if (!inherits(obj, c("enrichResult", "compareClusterResult", "gseaResult"))) return(gene_fold_change)
  new <- .ids_to_symbols(names(gene_fold_change), obj)
  out <- gene_fold_change; names(out) <- new
  out[!duplicated(names(out))]
}

# Every input gene is listed (previously the first 20): with fold changes, the genes that have
# one come first, most up-regulated first, then the rest in input order.
.get_top_genes_text <- function(genes, gene_fold_change) {
  genes <- unique(genes[!is.na(genes) & nzchar(genes)])
  if (length(genes) == 0) {
    return(NULL)
  }
  if (!is.null(gene_fold_change)) {
    common <- intersect(genes, names(gene_fold_change))
    if (length(common) > 0) {
      fc <- gene_fold_change[common]
      genes <- c(names(fc[order(fc, decreasing = TRUE)]), setdiff(genes, common))
    }
  }
  paste(genes, collapse = ", ")
}

.resolve_prior <- function(prior, name) {
  if (is.null(prior)) {
    return(NULL)
  }
  if (length(prior) == 1 && is.null(names(prior))) {
    return(prior)
  }
  if (name %in% names(prior)) {
    return(prior[[name]])
  }
  NULL
}

.get_ppi_if_requested <- function(add_ppi, df, genes, x, fallback_mode = FALSE) {
  if (!add_ppi) {
    return(NULL)
  }
  if (fallback_mode) {
    all_genes <- genes
  } else {
    all_genes <- unique(unlist(strsplit(as.character(df$geneID), "/")))
    if (length(all_genes) == 0 && !is.null(genes)) all_genes <- utils::head(genes, 50)
  }
  if (length(all_genes) > 0) .get_ppi_context_text(all_genes, x) else NULL
}

.get_fc_text <- function(gene_fold_change, df, genes, fallback_mode = FALSE, padj = NULL) {
  if (is.null(gene_fold_change)) {
    return(NULL)
  }
  if (fallback_mode) {
    all_genes <- genes
  } else {
    gene_col <- intersect(c("geneID", "core_enrichment"), names(df))
    all_genes <- unique(unlist(strsplit(as.character(unlist(df[gene_col])), "/")))
    if (length(all_genes) == 0 && !is.null(genes)) all_genes <- genes
  }
  common_genes <- intersect(all_genes, names(gene_fold_change))
  if (length(common_genes) == 0) {
    return(NULL)
  }
  fc_subset <- gene_fold_change[common_genes]
  fc_subset <- fc_subset[order(abs(fc_subset), decreasing = TRUE)]
  if (!is.null(padj)) {
    q <- unname(padj[names(fc_subset)])
    return(paste(sprintf("%s:%s%s", names(fc_subset), round(fc_subset, 2),
                         ifelse(is.na(q), "", sprintf(" (FDR %.1e)", q))), collapse = ", "))
  }
  paste(names(fc_subset), round(fc_subset, 2), sep = ":", collapse = ", ")
}

# Per-gene statistics of the differential analysis behind an enrichment result, normalised to
# gene (symbol where the object can map it), log2FC and padj; one row per gene, the most
# significant kept when a gene appears twice.
.gene_stats_table <- function(gene_stats, obj = NULL) {
  if (is.null(gene_stats)) return(NULL)
  if (!is.data.frame(gene_stats)) rlang::abort("`gene_stats` must be a data frame of per-gene statistics.")
  pick <- function(cands) {
    hit <- intersect(cands, names(gene_stats))
    if (length(hit)) gene_stats[[hit[1]]] else NULL
  }
  gene <- pick(c("gene", "SYMBOL", "symbol", "gene_symbol", "ENTREZID", "ID")) %||% rownames(gene_stats)
  fc <- pick(c("log2FC", "logFC", "log2FoldChange", "avg_log2FC"))
  if (is.null(fc)) {
    rlang::abort("`gene_stats` needs a log fold change column: log2FC, logFC, log2FoldChange or avg_log2FC.")
  }
  padj <- pick(c("padj", "adj.P.Val", "FDR", "p_val_adj", "p.adjust"))
  gene <- as.character(gene)
  if (!is.null(obj)) gene <- .ids_to_symbols(gene, obj)
  out <- data.frame(gene = gene, log2FC = as.numeric(fc),
                    padj = if (is.null(padj)) NA_real_ else as.numeric(padj), stringsAsFactors = FALSE)
  out <- out[!is.na(out$gene) & nzchar(out$gene) & is.finite(out$log2FC), , drop = FALSE]
  out <- out[order(out$padj, -abs(out$log2FC), na.last = TRUE), , drop = FALSE]
  out <- out[!duplicated(out$gene), , drop = FALSE]
  if (nrow(out) == 0) rlang::abort("`gene_stats` has no gene with a finite log fold change.")
  rownames(out) <- NULL
  out
}

# Summary of the per-gene statistics for the prompt: how many genes changed at FDR < 0.05, and
# the most significant up- and down-regulated genes (ranked by FDR, then |log2FC|; by |log2FC|
# alone when no FDR is given).
.gene_stats_text <- function(st, n = 50) {
  if (is.null(st)) return(NULL)
  has_q <- any(!is.na(st$padj))
  sig <- has_q & !is.na(st$padj) & st$padj < 0.05
  fmt <- function(d) {
    if (!nrow(d)) return("(none)")
    paste(sprintf("%s: log2FC %.2f%s", d$gene, d$log2FC,
                  ifelse(is.na(d$padj), "", sprintf(", FDR %.1e", d$padj))), collapse = "\n")
  }
  side <- function(up) {
    d <- st[if (up) st$log2FC > 0 else st$log2FC < 0, , drop = FALSE]
    d <- if (has_q) d[order(d$padj, -abs(d$log2FC), na.last = TRUE), , drop = FALSE] else d[order(-abs(d$log2FC)), , drop = FALSE]
    utils::head(d, n)
  }
  paste0(
    nrow(st), " genes measured",
    if (has_q) sprintf("; %d up-regulated and %d down-regulated at FDR < 0.05", sum(sig & st$log2FC > 0), sum(sig & st$log2FC < 0)) else "",
    ". When naming genes, state the direction observed here", if (has_q) " and prefer genes significant at FDR < 0.05" else "", ".\n\n",
    "Most significant up-regulated genes (up to ", n, "):\n", fmt(side(TRUE)), "\n\n",
    "Most significant down-regulated genes (up to ", n, "):\n", fmt(side(FALSE))
  )
}

# ============================================================================
# Execution provenance
# ============================================================================
#
# Why this exists. A remote model is not a versionable artifact the way a Bioconductor
# dependency is: the string "gpt-5.5" names whatever the gateway serves today. Two failures
# in this project made the consequence concrete. (1) A decoding parameter the caller set was
# silently dropped before reaching the model, and nothing in the returned object would have
# revealed it. (2) A batch of runs recorded an HTTP 401 error string as though it were the
# interpretation, because the call raised no condition the caller could catch and the result
# object carried no status. Both are invisible to an analyst holding only the result.
#
# The stamp below closes that gap: every model call in this module records what was asked
# for, what came back, and what evidence it was asked about, hashed so that a claim can be
# tied to the exact input that licensed it.

#' @keywords internal
.sha256 <- function(x) {
  if (is.null(x)) return(NA_character_)
  s <- paste(as.character(x), collapse = "\n")
  if (requireNamespace("digest", quietly = TRUE)) {
    return(digest::digest(s, algo = "sha256", serialize = FALSE))
  }
  NA_character_
}

#' @keywords internal
.model_identity <- function(model) {
  out <- list(model_id = NA_character_, provider = NA_character_, endpoint = NA_character_)
  if (is.null(model)) return(out)
  if (is.character(model) && length(model) == 1L) {
    out$model_id <- model
    parts <- strsplit(model, ":", fixed = TRUE)[[1]]
    if (length(parts) > 1L) {
      out$provider <- parts[1]
      out$model_id <- paste(parts[-1], collapse = ":")
    }
    return(out)
  }
  # aisdk LanguageModelV1 (or a custom provider's model object): introspect defensively,
  # since the field names are not part of a stable public contract.
  grab <- function(...) {
    for (f in list(...)) {
      v <- tryCatch(f(), error = function(e) NULL)
      if (!is.null(v) && is.character(v) && length(v) == 1L && nzchar(v)) return(v)
    }
    NA_character_
  }
  out$model_id <- grab(function() model$modelId, function() model$model_id,
                       function() model$model, function() attr(model, "modelId"))
  out$provider <- grab(function() model$provider, function() model$providerName,
                       function() model$provider_name, function() attr(model, "provider"))
  url <- grab(function() model$config$baseURL, function() model$config$base_url,
              function() model$baseURL, function() model$base_url)
  if (!is.na(url)) {
    # host only: the full URL can carry a key in a query string
    out$endpoint <- sub("^([a-z]+://[^/]+).*$", "\\1", url)
  }
  out
}

#' @keywords internal
.evidence_digest <- function(x, df = NULL, genes = NULL) {
  # The evidence set is what makes grounding a set-membership test rather than an opinion.
  # Hashing it lets a reader prove that a given interpretation was produced from a given
  # enrichment table, and detect the case where the object was edited in between.
  bits <- character(0)
  if (!is.null(df) && is.data.frame(df) && nrow(df) > 0) {
    for (col in c("ID", "Description", "p.adjust", "geneID", "core_enrichment")) {
      if (col %in% names(df)) bits <- c(bits, paste(df[[col]], collapse = "|"))
    }
    bits <- c(bits, paste0("nrow=", nrow(df)))
  }
  if (!is.null(genes) && length(genes) > 0) {
    bits <- c(bits, paste(sort(unique(as.character(genes))), collapse = "|"))
  }
  if (length(bits) == 0) return(NA_character_)
  .sha256(bits)
}

#' What evidence is there that the model actually reasoned?
#'
#' Two wire formats put it in two places, and both are checked. The Anthropic format emits a
#' `thinking` content block; the OpenAI format reports `usage.completion_tokens_details.
#' reasoning_tokens` and may return `message$reasoning_content`. Returns NA when there is no
#' response to inspect.
#'
#' The distinction matters in practice: on one relay we measured, a `thinking` request is
#' accepted and silently discarded -- 0 blocks over 11 calls, no change in output length --
#' while on another an explicit `reasoning_effort` produces a monotone, countable
#' `reasoning_tokens`. A FALSE here therefore means "no reasoning came back", which is not
#' the same claim as "the model did not reason": a relay can strip the evidence.
#' @noRd
.reasoning_evidence <- function(gen) {
  if (is.null(gen)) return(NA)
  tryCatch({
    # aisdk's GenerateResult exposes `object`, `usage`, `raw_text`, `finish_reason` and no
    # raw_response, so the provider payload is only reachable through `usage`. An earlier
    # version of this function read gen$raw_response$... and therefore returned NA on every
    # call, including calls that did reason -- the field looked implemented and measured
    # nothing. It is checked here against a live response rather than against the API docs.
    u <- tryCatch(gen$usage, error = function(e) NULL)
    if (is.null(u)) return(NA)
    rt <- u$completion_tokens_details$reasoning_tokens
    if (!is.null(rt) && is.numeric(rt) && length(rt) == 1L && !is.na(rt)) return(rt > 0)
    # Anthropic-format responses report thinking as content blocks rather than in usage; where
    # aisdk surfaces them they appear here, and where it does not this stays NA rather than
    # asserting that no reasoning occurred.
    body <- tryCatch(gen$object$content, error = function(e) NULL)
    if (!is.null(body)) {
      types <- vapply(body, function(b) as.character(b$type %||% ""), character(1))
      return(any(types %in% c("thinking", "redacted_thinking", "reasoning")))
    }
    NA
  }, error = function(e) NA)
}

#' Reasoning tokens the provider reports, where it reports any.
#' @noRd
.reasoning_tokens <- function(gen) {
  if (is.null(gen)) return(NA_integer_)
  tryCatch({
    rt <- gen$usage$completion_tokens_details$reasoning_tokens
    if (is.null(rt) || !is.numeric(rt) || length(rt) != 1L) NA_integer_ else as.integer(rt)
  }, error = function(e) NA_integer_)
}

#' @keywords internal
.prov_new <- function() {
  e <- new.env(parent = emptyenv())
  e$calls <- list()
  e$t_start <- Sys.time()
  e
}

#' Record one model call. Never throws: provenance must not be able to break a run.
#' @noRd
.prov_record <- function(collector, stage, model, system, prompt, schema_name,
                         temperature, max_tokens, gen = NULL, t0 = NULL,
                         error_message = NULL, reasoning = NULL) {
  if (is.null(collector)) return(invisible(NULL))
  tryCatch({
    id <- .model_identity(model)
    raw <- tryCatch(gen$raw_text, error = function(e) NULL)
    obj <- tryCatch(gen$object, error = function(e) NULL)
    fin <- tryCatch(gen$finish_reason, error = function(e) NULL)
    usage <- tryCatch(gen$usage, error = function(e) NULL)
    # The model the caller ASKED for and the model that ANSWERED are different facts. Most
    # of this project's runs went through a relay whose catalogue changed under a stable
    # interface, so the requested identifier is not evidence of what served the request.
    # Where the provider echoes a model id in the response body, record it; where it does
    # not, leave NA rather than copying the request over it.
    served <- tryCatch(gen$raw_response$model, error = function(e) NULL)
    if (is.null(served)) served <- tryCatch(gen$raw_response$body$model, error = function(e) NULL)
    if (!is.character(served) || length(served) != 1L) served <- NA_character_
    status <- if (!is.null(error_message)) "call_failed" else if (!is.null(obj)) "ok" else "unparsed"
    # Anthropic-format responses report CACHED prompt tokens separately from `prompt_tokens`, so a
    # largely cached prompt can report `prompt_tokens = 2` while the model in fact read thousands.
    # This project's own stamps show exactly that: cleaner calls at 2 against a synthesizer at 505
    # on the same run. Capture the cache fields wherever the provider emits them, and leave them
    # NA where it does not -- 0 would assert that no caching occurred, which is a different claim
    # from not knowing whether it did.
    .usage_field <- function(nm) {
      v <- if (is.null(usage)) NULL else usage[[nm]]
      if (is.null(v)) v <- tryCatch(gen$raw_response$usage[[nm]], error = function(e) NULL)
      if (is.null(v)) v <- tryCatch(gen$raw_response$body$usage[[nm]], error = function(e) NULL)
      if (is.null(v) || !is.numeric(v) || length(v) != 1L) NA_integer_ else as.integer(v)
    }
    cache_read_tok <- .usage_field("cache_read_input_tokens")
    cache_creat_tok <- .usage_field("cache_creation_input_tokens")
    prompt_tok <- usage$prompt_tokens %||% NA_integer_
    # Effective input = everything the model read, cached or not. NA-safe on purpose: if no
    # component is reported the total stays NA rather than collapsing to a confident 0.
    .parts <- c(prompt_tok, cache_read_tok, cache_creat_tok)
    prompt_tok_eff <- if (all(is.na(.parts))) NA_integer_ else as.integer(sum(.parts, na.rm = TRUE))
    collector$calls[[length(collector$calls) + 1L]] <- list(
      stage = stage,
      status = status,
      error_message = error_message %||% NA_character_,
      model_requested = id$model_id,
      model_served = served,
      model_matches_request = if (is.na(served)) NA else identical(served, id$model_id),
      provider = id$provider,
      endpoint = id$endpoint,
      schema_name = schema_name,
      # what was asked for
      temperature_requested = temperature,
      max_tokens_requested = max_tokens,
      # what came back. The absence of an echo of the requested parameters is itself the
      # finding: aisdk/gateway responses do not report the settings actually applied, so
      # `*_applied` stays NA and the caller can see that it is unverified rather than assume
      # the request was honoured.
      temperature_applied = NA_real_,
      max_tokens_applied = NA_real_,
      # Reasoning effort is a decoding parameter like the others and belongs in the stamp for
      # the same reason: it changes what the model does, and a gateway may accept the request
      # and drop it. `reasoning_requested` is what we asked for. `reasoning_evidence` is the
      # only thing a client can observe about what happened -- whether the response actually
      # carried a reasoning/thinking block. On relays that strip those blocks this stays
      # FALSE even when reasoning ran, so it is evidence of reasoning, never proof of its
      # absence, and it is named to say so.
      reasoning_requested = if (is.null(reasoning)) NA_character_
                            else paste(utils::capture.output(str(reasoning)), collapse = " "),
      reasoning_evidence = .reasoning_evidence(gen),
      reasoning_tokens = .reasoning_tokens(gen),
      finish_reason = fin %||% NA_character_,
      response_chars = if (is.null(raw)) NA_integer_ else nchar(raw),
      prompt_tokens = prompt_tok,
      cache_read_tokens = cache_read_tok,
      cache_creation_tokens = cache_creat_tok,
      prompt_tokens_effective = prompt_tok_eff,
      completion_tokens = usage$completion_tokens %||% NA_integer_,
      total_tokens = usage$total_tokens %||% NA_integer_,
      system_sha256 = .sha256(system),
      prompt_sha256 = .sha256(prompt),
      response_sha256 = .sha256(raw),
      runtime_sec = if (is.null(t0)) NA_real_ else
        round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 2),
      timestamp_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
    )
  }, error = function(e) invisible(NULL))
  invisible(NULL)
}

#' @keywords internal
.pkg_ver <- function(p) tryCatch(as.character(utils::packageVersion(p)),
                                 error = function(e) NA_character_)

#' @keywords internal
.prov_finalize <- function(collector, entry_point, evidence_sha256 = NA_character_,
                           extra = list()) {
  if (is.null(collector)) return(NULL)
  calls <- collector$calls
  st <- vapply(calls, function(c) c$status, character(1))
  prov <- c(list(
    entry_point = entry_point,
    ok = length(st) > 0 && all(st == "ok"),
    n_calls = length(calls),
    n_calls_failed = sum(st != "ok"),
    evidence_sha256 = evidence_sha256,
    started_utc = format(collector$t_start, "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    runtime_sec = round(as.numeric(difftime(Sys.time(), collector$t_start, units = "secs")), 2),
    software = list(
      r = paste0(R.version$major, ".", R.version$minor),
      clusterProfiler = .pkg_ver("clusterProfiler"),
      aisdk = .pkg_ver("aisdk"),
      DOSE = .pkg_ver("DOSE"),
      GOSemSim = .pkg_ver("GOSemSim")
    ),
    calls = calls
  ), extra)
  class(prov) <- c("interpret_provenance", "list")
  prov
}

# Upper-case words and abbreviations that are also official gene symbols but, in an
# interpretation, are almost never used as genes.
.evidence_stop <- c("SET", "MAX", "CAT", "REST", "IMPACT", "CAMP", "MET", "ACE", "CLOCK", "SHE",
                    "NOT", "AND", "FOR", "GO", "BP", "CC", "MF", "DNA", "RNA", "ATP", "PPI", "TF")

#' Split free text into sentence-like statements for deterministic auditing
#' @noRd
.split_statements <- function(txt) {
  if (is.null(txt) || !length(txt)) return(character(0))
  s <- paste(unlist(txt), collapse = " ")
  s <- trimws(gsub("\\s+", " ", s))
  if (!nzchar(s)) return(character(0))
  parts <- unlist(strsplit(s, "(?<=[.!?;])\\s+", perl = TRUE))
  parts <- trimws(parts)
  parts[nzchar(parts)]
}

#' Infer claimed direction from a statement or explicit direction string
#' @noRd
.infer_claim_direction <- function(text_val, dir_val = NULL) {
  if (!is.null(dir_val) && !is.na(dir_val) && nzchar(trimws(as.character(dir_val)))) {
    d <- tolower(trimws(as.character(dir_val)))
    if (d %in% c("up", "positive", "activated", "increased", "enriched")) return("up")
    if (d %in% c("down", "negative", "suppressed", "decreased", "depleted", "inhibited")) return("down")
    if (d %in% c("mixed", "none", "neutral")) return(NA_character_)
  }
  if (!is.null(text_val) && !is.na(text_val) && nzchar(text_val)) {
    t <- tolower(as.character(text_val))
    has_up <- grepl("\\b(upregul\\w*|up-regul\\w*|activat\\w*|increas\\w*|elevat\\w*|induc\\w*|positiv\\w* enrich\\w*|overexpress\\w*)", t, perl = TRUE)
    has_dn <- grepl("\\b(downregul\\w*|down-regul\\w*|suppress\\w*|decreas\\w*|reduc\\w*|inhibit\\w*|deplet\\w*|negativ\\w* enrich\\w*|loss of|attenuat\\w*)", t, perl = TRUE)
    if (has_up && !has_dn) return("up")
    if (has_dn && !has_up) return("down")
  }
  NA_character_
}

#' Extract candidate gene tokens using clusterProfiler's deterministic rule
#' @noRd
.extract_gene_tokens <- function(txt, ev, vocab = NULL, stop_words = .evidence_stop) {
  if (!nzchar(txt)) return(character(0))
  caps <- unique(unlist(regmatches(txt, gregexpr("\\b[A-Z][A-Z0-9-]{1,11}\\b", txt))))
  caps <- unique(c(caps, unlist(strsplit(caps[grepl("-", caps)], "-"))))
  caps <- setdiff(caps, stop_words)
  title <- unique(toupper(unlist(regmatches(txt, gregexpr("\\b[A-Z][a-z0-9]{1,9}\\b", txt)))))
  unique(c(caps[caps %in% ev | (!is.null(vocab) & caps %in% vocab)], title[title %in% ev]))
}

#' Evidence status and term/direction traceability of an interpretation
#'
#' Deterministically classifies each gene symbol that an interpretation names as
#' `observed` (a member gene of the enrichment result it was given) or `out_of_evidence`
#' (a valid symbol that is not), while also auditing sentence-level term attribution
#' (`term_grounded`, `matched_term_ids`, `matched_term_padj`), direction concordance
#' against enrichment direction (`direction_status`), single-gene supporting terms
#' (`has_single_gene_term`), and direct-evidence vs. hypothesis statement tiers
#' (`attr(res, "statement_audit")`). No model is called.
#'
#' @param x An `interpretation` or `interpretation_list` returned by [interpret()],
#'   [interpret_agent()] or [interpret_hierarchical()].
#' @param enrichment The `enrichResult`, `compareClusterResult`, `gseaResult` or data.frame
#'   the interpretation was produced from (readable, so that member genes are symbols).
#' @param OrgDb Optional `OrgDb` used to recognise out-of-evidence symbols. Without it, only
#'   tokens that look like gene symbols and appear in `symbols` are considered.
#' @param symbols Optional character vector of valid gene symbols (alternative to `OrgDb`).
#' @param gene_fold_change Optional named numeric vector of gene log2FC values (used to infer
#'   term direction for ORA objects lacking `NES`).
#' @param padj_cutoff Optional adjusted p-value filter (`NULL` uses all rows in `enrichment`).
#' @param fields Record fields to scan.
#' @return A data.frame with backward-compatible columns `cluster`, `field`, `gene` and `status`,
#'   plus `matched_term_ids`, `matched_term_padj`, `term_grounded`, `claimed_direction`,
#'   `enrichment_direction`, `direction_status`, and `has_single_gene_term`, carrying attributes
#'   `"statement_audit"`, `"single_gene_terms"`, and `"summary"`.
#' @md
#' @export
evidence_status <- function(x, enrichment, OrgDb = NULL, symbols = NULL,
                            gene_fold_change = NULL, padj_cutoff = NULL,
                            fields = c("overview", "key_mechanisms", "regulatory_drivers", "crosstalk",
                                       "hypothesis", "narrative", "reasoning", "network_evidence")) {
  if (inherits(enrichment, c("enrichResult", "gseaResult", "compareClusterResult"))) {
    df_chk <- as.data.frame(enrichment)
    gcol_chk <- intersect(c("geneID", "core_enrichment"), names(df_chk))[1]
    if (!is.na(gcol_chk) && nrow(df_chk) > 0L) {
      gvals <- stats::na.omit(utils::head(as.character(df_chk[[gcol_chk]]), 20L))
      gvals <- gvals[nzchar(trimws(gvals))]
      if (length(gvals) > 0L && all(grepl("^[0-9/]+$", gvals))) {
        enrichment <- if (!is.null(OrgDb)) {
          tryCatch(
            setReadable(enrichment, OrgDb = OrgDb, keyType = "ENTREZID"),
            error = function(e) {
              tryCatch(
                setReadable(enrichment, OrgDb = OrgDb),
                error = function(e2) .readable_for_prompt(enrichment)
              )
            }
          )
        } else {
          .readable_for_prompt(enrichment)
        }
      }
    }
  }
  df <- if (is.data.frame(enrichment)) enrichment else as.data.frame(enrichment)
  gcol <- intersect(c("geneID", "core_enrichment"), names(df))[1]
  if (is.na(gcol)) rlang::abort("`enrichment` has no geneID or core_enrichment column.")
  if (!is.null(padj_cutoff) && "p.adjust" %in% names(df)) {
    sig <- df[!is.na(df$p.adjust) & df$p.adjust <= padj_cutoff, , drop = FALSE]
    if (nrow(sig) > 0L) df <- sig
  }
  if (is.null(symbols) && !is.null(OrgDb)) {
    symbols <- AnnotationDbi::keys(OrgDb, keytype = "SYMBOL")
  }
  vocab <- if (is.null(symbols)) NULL else toupper(symbols)
  fc_vec <- NULL
  if (!is.null(gene_fold_change) && length(gene_fold_change) > 0L && !is.null(names(gene_fold_change))) {
    fc_vec <- stats::setNames(as.numeric(gene_fold_change), toupper(names(gene_fold_change)))
  }
  split_genes <- function(s) {
    if (is.na(s) || !nzchar(trimws(as.character(s)))) return(character(0))
    unique(toupper(trimws(unlist(strsplit(as.character(s), "/", fixed = TRUE)))))
  }

  recs <- if (inherits(x, "interpretation_list")) unclass(x) else list(Default = x)
  hypothesis_fields <- c("hypothesis", "regulatory_drivers", "crosstalk")
  all_gene_rows <- list()
  all_stmt_rows <- list()
  all_single_gene_terms <- character(0)

  for (cl in names(recs)) {
    r <- recs[[cl]]
    if (!is.list(r)) next
    d <- if ("Cluster" %in% names(df) && cl %in% df$Cluster) df[df$Cluster == cl, , drop = FALSE] else df
    if (nrow(d) == 0L) next

    term_ids <- as.character(d$ID)
    term_desc <- if ("Description" %in% names(d)) as.character(d$Description) else term_ids
    term_desc_low <- tolower(term_desc)
    term_padj <- if ("p.adjust" %in% names(d)) as.numeric(d$p.adjust) else rep(NA_real_, nrow(d))
    term_genes <- lapply(d[[gcol]], split_genes)
    names(term_genes) <- term_ids
    term_counts <- if ("Count" %in% names(d)) as.integer(d$Count) else vapply(term_genes, length, integer(1))
    single_gene_ids <- unique(term_ids[!is.na(term_counts) & term_counts == 1L])
    all_single_gene_terms <- unique(c(all_single_gene_terms, single_gene_ids))

    term_dir <- vapply(seq_len(nrow(d)), function(k) {
      if ("NES" %in% names(d) && !is.na(d$NES[k]) && d$NES[k] != 0) {
        return(if (d$NES[k] > 0) "up" else "down")
      }
      if (!is.null(fc_vec)) {
        v <- fc_vec[intersect(term_genes[[k]], names(fc_vec))]
        v <- v[!is.na(v)]
        if (length(v) > 0L) {
          med <- stats::median(v)
          if (med > 0) return("up")
          if (med < 0) return("down")
        }
      }
      NA_character_
    }, character(1))

    ev <- unique(unlist(term_genes, use.names = FALSE))
    match_terms_in_text <- function(stmt) {
      stmt_low <- tolower(stmt)
      id_hits <- which(vapply(term_ids, function(id) nzchar(id) && grepl(id, stmt, fixed = TRUE), logical(1)))
      desc_hits <- which(vapply(term_desc_low, function(ds) nchar(ds) >= 6L && grepl(ds, stmt_low, fixed = TRUE), logical(1)))
      sort(unique(c(id_hits, desc_hits)))
    }

    for (f in intersect(fields, names(r))) {
      full_txt <- paste(unlist(r[[f]]), collapse = " ")
      full_tok <- .extract_gene_tokens(full_txt, ev = ev, vocab = vocab)
      stmts <- .split_statements(r[[f]])
      field_gene_map <- list()

      for (si in seq_along(stmts)) {
        st <- stmts[si]
        tok <- .extract_gene_tokens(st, ev = ev, vocab = vocab)
        m_idx <- match_terms_in_text(st)
        cl_dir <- .infer_claim_direction(st)
        matched_ids <- if (length(m_idx)) term_ids[m_idx] else character(0)
        matched_padj <- if (length(m_idx)) term_padj[m_idx] else numeric(0)
        matched_dirs <- if (length(m_idx)) unique(stats::na.omit(term_dir[m_idx])) else character(0)
        matched_genes <- if (length(m_idx)) unique(unlist(term_genes[m_idx], use.names = FALSE)) else character(0)
        has_sg <- any(matched_ids %in% single_gene_ids)

        dir_status <- if (is.na(cl_dir) || !length(matched_dirs)) {
          "not_applicable"
        } else if (cl_dir %in% matched_dirs && length(matched_dirs) == 1L) {
          "concordant"
        } else if (cl_dir %in% matched_dirs && length(matched_dirs) > 1L) {
          "mixed_terms"
        } else {
          "discordant"
        }

        in_union <- tok[tok %in% ev]
        in_matched <- tok[tok %in% matched_genes]
        ev_tier <- if (identical(dir_status, "discordant")) {
          "direction_mismatch"
        } else if (length(m_idx) > 0L && (length(in_matched) > 0L || length(tok) == 0L) && !(f %in% hypothesis_fields && length(in_matched) == 0L)) {
          if (length(tok) == 0L || length(in_matched) == length(tok)) "directly_supported" else "partially_supported"
        } else if (length(in_union) > 0L && length(m_idx) == 0L && !(f %in% hypothesis_fields)) {
          "union_only_unlinked"
        } else {
          "hypothesis_or_unlinked"
        }

        all_stmt_rows[[length(all_stmt_rows) + 1L]] <- data.frame(
          cluster = cl, field = f, statement_index = si,
          statement_preview = substr(st, 1L, 140L),
          n_genes_cited = length(tok), n_genes_in_union = length(in_union),
          n_genes_in_matched_terms = length(in_matched),
          matched_term_ids = paste(matched_ids, collapse = ";"),
          min_padj = if (length(matched_padj) && any(!is.na(matched_padj))) min(matched_padj, na.rm = TRUE) else NA_real_,
          claimed_direction = ifelse(is.na(cl_dir), "", cl_dir),
          enrichment_direction = paste(matched_dirs, collapse = ";"),
          direction_status = dir_status, evidence_tier = ev_tier,
          has_single_gene_term = has_sg, stringsAsFactors = FALSE
        )

        for (g in tok) {
          g_term_idx <- m_idx[vapply(m_idx, function(k) g %in% term_genes[[k]], logical(1))]
          t_grounded <- length(g_term_idx) > 0L
          prev <- field_gene_map[[g]]
          if (is.null(prev) || (t_grounded && !prev$term_grounded)) {
            field_gene_map[[g]] <- list(
              cluster = cl, field = f, gene = g,
              status = if (g %in% ev) "observed" else "out_of_evidence",
              matched_term_ids = paste(term_ids[g_term_idx], collapse = ";"),
              matched_term_padj = if (length(g_term_idx) && any(!is.na(term_padj[g_term_idx]))) min(term_padj[g_term_idx], na.rm = TRUE) else NA_real_,
              term_grounded = t_grounded,
              claimed_direction = ifelse(is.na(cl_dir), "", cl_dir),
              enrichment_direction = paste(unique(stats::na.omit(term_dir[g_term_idx])), collapse = ";"),
              direction_status = if (t_grounded) dir_status else "not_applicable",
              has_single_gene_term = any(term_ids[g_term_idx] %in% single_gene_ids)
            )
          }
        }
      }

      # Preserve exact full-field gene ordering and any token straddling a split boundary
      for (g in setdiff(full_tok, names(field_gene_map))) {
        field_gene_map[[g]] <- list(
          cluster = cl, field = f, gene = g,
          status = if (g %in% ev) "observed" else "out_of_evidence",
          matched_term_ids = "", matched_term_padj = NA_real_, term_grounded = FALSE,
          claimed_direction = "", enrichment_direction = "",
          direction_status = "not_applicable", has_single_gene_term = FALSE
        )
      }
      if (length(full_tok) > 0L) {
        ordered_map <- field_gene_map[full_tok]
        all_gene_rows[[length(all_gene_rows) + 1L]] <- do.call(rbind, lapply(ordered_map, as.data.frame, stringsAsFactors = FALSE))
      }
    }
  }

  res <- if (length(all_gene_rows) > 0L) {
    out_df <- do.call(rbind, all_gene_rows)
    rownames(out_df) <- NULL
    out_df
  } else {
    data.frame(
      cluster = character(), field = character(), gene = character(), status = character(),
      matched_term_ids = character(), matched_term_padj = numeric(), term_grounded = logical(),
      claimed_direction = character(), enrichment_direction = character(),
      direction_status = character(), has_single_gene_term = logical(),
      stringsAsFactors = FALSE
    )
  }
  stmt_df <- if (length(all_stmt_rows) > 0L) {
    s_df <- do.call(rbind, all_stmt_rows)
    rownames(s_df) <- NULL
    s_df
  } else data.frame()

  ug <- unique(res$gene)
  obs_g <- unique(res$gene[res$status == "observed"])
  tg_g <- unique(res$gene[res$term_grounded])
  dir_eval <- if (nrow(stmt_df) > 0L) sum(stmt_df$direction_status %in% c("concordant", "discordant")) else 0L
  dir_ok <- if (nrow(stmt_df) > 0L) sum(stmt_df$direction_status == "concordant") else 0L

  attr(res, "statement_audit") <- stmt_df
  attr(res, "single_gene_terms") <- all_single_gene_terms
  attr(res, "summary") <- data.frame(
    n_unique_genes = length(ug), n_genes_observed = length(obs_g),
    gene_union_rate = if (length(ug) > 0L) length(obs_g) / length(ug) else NA_real_,
    n_genes_term_grounded = length(tg_g),
    gene_term_level_rate = if (length(ug) > 0L) length(tg_g) / length(ug) else NA_real_,
    n_statements = nrow(stmt_df),
    n_directly_supported = if (nrow(stmt_df) > 0L) sum(stmt_df$evidence_tier == "directly_supported") else 0L,
    n_partially_supported = if (nrow(stmt_df) > 0L) sum(stmt_df$evidence_tier == "partially_supported") else 0L,
    n_union_only_unlinked = if (nrow(stmt_df) > 0L) sum(stmt_df$evidence_tier == "union_only_unlinked") else 0L,
    n_direction_mismatch = if (nrow(stmt_df) > 0L) sum(stmt_df$evidence_tier == "direction_mismatch") else 0L,
    n_hypothesis_or_unlinked = if (nrow(stmt_df) > 0L) sum(stmt_df$evidence_tier == "hypothesis_or_unlinked") else 0L,
    n_direction_evaluated = dir_eval,
    direction_concordance_rate = if (dir_eval > 0L) dir_ok / dir_eval else NA_real_,
    n_single_gene_terms_in_object = length(all_single_gene_terms),
    n_statements_touching_single_gene_term = if (nrow(stmt_df) > 0L) sum(stmt_df$has_single_gene_term) else 0L,
    stringsAsFactors = FALSE
  )
  res
}

#' Execution provenance of an interpretation
#'
#' Returns the execution record attached to a result of [interpret()],
#' [interpret_agent()] or [interpret_hierarchical()]: the model actually addressed, the
#' decoding parameters requested (and whether the response confirmed them), SHA-256 digests
#' of the system prompt, user prompt, raw response and input evidence, token usage,
#' `finish_reason`, per-call status and package versions.
#'
#' A remote model is not a versionable dependency. Without this record an interpretation
#' cannot be reproduced, and a call that failed at the transport layer is indistinguishable
#' from a model that had nothing to say -- both arrive as an ordinary result object. Check
#' `provenance(x)$ok` before treating any interpretation as data.
#'
#' @param x An `interpretation`, `interpretation_list` or agent result.
#' @return An `interpret_provenance` list, or `NULL` if the object carries no stamp.
#' @md
#' @export
provenance <- function(x) {
  p <- attr(x, "provenance")
  if (!is.null(p)) return(p)
  if (is.list(x) && !is.null(x$provenance)) return(x$provenance)
  NULL
}

#' @export
print.interpret_provenance <- function(x, ...) {
  cat("<interpret provenance>\n")
  cat(sprintf("  entry point : %s\n", x$entry_point))
  cat(sprintf("  status      : %s (%d call%s, %d failed)\n",
              if (isTRUE(x$ok)) "ok" else "INCOMPLETE",
              x$n_calls, if (x$n_calls == 1) "" else "s", x$n_calls_failed))
  cat(sprintf("  started     : %s  (%.1fs)\n", x$started_utc, x$runtime_sec))
  cat(sprintf("  evidence    : sha256 %s\n", substr(x$evidence_sha256, 1, 16)))
  for (c in x$calls) {
    served <- if (is.na(c$model_served)) "not reported" else
      if (isTRUE(c$model_matches_request)) "as requested" else paste0("SERVED ", c$model_served)
    cat(sprintf("  - %-11s %-10s req=%s%s (%s)  T=%s max_tokens=%s  finish=%s  %sc  %.1fs\n",
                c$stage, c$status,
                if (is.na(c$provider)) "" else paste0(c$provider, ":"),
                c$model_requested, served,
                format(c$temperature_requested), format(c$max_tokens_requested),
                c$finish_reason, format(c$response_chars), c$runtime_sec))
    if (!is.na(c$error_message)) cat(sprintf("      error: %s\n", c$error_message))
  }
  cat(sprintf("  software    : R %s / clusterProfiler %s / aisdk %s\n",
              x$software$r, x$software$clusterProfiler, x$software$aisdk))
  cat("  note        : *_applied are NA because the response does not echo the settings\n")
  cat("                actually used; requested != verified. A model id shown as\n")
  cat("                'not reported' means the provider returned none -- the requested\n")
  cat("                identifier is then a request, not a record of what answered.\n")
  invisible(x)
}

#' Digest of the whole evidence set handed to one entry-point call.
#' @noRd
.evidence_digest_all <- function(x, res_list) {
  bits <- character(0)
  for (nm in names(res_list)) {
    it <- res_list[[nm]]
    d <- .evidence_digest(x, it$df, it$genes)
    bits <- c(bits, paste0(nm, "=", if (is.na(d)) "" else d))
  }
  if (length(bits) == 0) return(NA_character_)
  .sha256(bits)
}

#' @keywords internal
.attach_provenance <- function(obj, prov) {
  if (is.null(prov)) return(obj)
  attr(obj, "provenance") <- prov
  obj
}

#' @keywords internal
.gen_object_stamped <- function(collector, stage, model, prompt, schema, schema_name,
                                system, temperature, max_tokens, reasoning = NULL) {
  t0 <- Sys.time()
  # Capture through the tryCatch return value rather than by assignment from inside it.
  # `gen <<- ...` here would be a bug: `<<-` starts its search in the PARENT environment, so
  # it skips the local binding, silently creates a global, and leaves this function returning
  # NULL on every call -- which reaches the caller as a model that produced nothing.
  cap <- tryCatch(
    list(gen = do.call(generate_object, c(
           list(model = model, prompt = prompt, schema = schema,
                schema_name = schema_name, system = system,
                temperature = temperature, max_tokens = max_tokens),
           # Passed through only when the caller asked for it, so a run that does not set
           # `reasoning` sends exactly the request shape it sent before this argument existed.
           if (is.null(reasoning)) list() else list(reasoning = reasoning))),
         err = NULL),
    error = function(e) list(gen = NULL, err = conditionMessage(e))
  )
  gen <- cap$gen
  err <- cap$err
  .prov_record(collector, stage, model, system, prompt, schema_name,
               temperature, max_tokens, gen = gen, t0 = t0, error_message = err,
               reasoning = reasoning)
  # Re-raise so each call site keeps the error handling it already had; the stamp is
  # recorded first, so a failed call is still visible in provenance().
  if (!is.null(err)) stop(err, call. = FALSE)
  gen
}

.call_generate_object <- function(model, task, cluster_id, user_prompt,
                                  max_tokens = 8192,
                                  temperature = 0.3, collector = NULL,
                                  stage = "interpret", reasoning = NULL,
                                  system_extra = NULL, has_prior = FALSE) {
  if (identical(task, "cell_type")) {
    sys <- .annotation_system_prompt(cluster_id)
    schema <- .annotation_schema()
    schema_name <- "annotation_result"
  } else if (isTRUE(has_prior)) {
    sys <- paste0(.interpretation_system_prompt_for(system_extra), "\n\n", .prior_instruction())
    schema <- .synthesis_schema(has_prior = TRUE)
    schema_name <- "interpretation_prior_result"
  } else {
    sys <- .interpretation_system_prompt_for(system_extra)
    schema <- .interpretation_schema()
    schema_name <- "interpretation_result"
  }

  debug <- isTRUE(getOption("aisdk.debug", FALSE))

  # `model` may be a character id OR an aisdk LanguageModelV1, which is an ENVIRONMENT. Pasting an
  # environment into a message raises "cannot coerce type 'environment' to vector of type
  # 'character'". Every place this function names the model in human-readable text must therefore
  # go through .model_identity(), never through `model` directly. The two sites in the FAILURE
  # branches below are the ones that mattered: they turned every failed call into a bogus
  # input-contract error and destroyed the real diagnosis with it.
  model_label <- {
    id <- tryCatch(.model_identity(model)$model_id, error = function(e) NA_character_)
    if (is.null(id) || is.na(id)) "<unnamed model object>" else id
  }

  if (debug) {
    message(
      "[DEBUG] .call_generate_object: model=", model_label,
      " task=", task, " cluster=", cluster_id, " max_tokens=", max_tokens
    )
  }

  result <- tryCatch(
    {
      gen <- .gen_object_stamped(
        reasoning = reasoning,
        collector = collector, stage = stage,
        model = model, prompt = user_prompt, schema = schema,
        schema_name = schema_name, system = sys,
        temperature = temperature, max_tokens = max_tokens
      )

      if (debug) {
        message("[DEBUG] generate_object result:")
        message("[DEBUG]   finish_reason: ", gen$finish_reason %||% "NULL")
        message("[DEBUG]   raw_text length: ", nchar(gen$raw_text %||% ""), " chars")
        message("[DEBUG]   object is NULL: ", is.null(gen$object))
        if (!is.null(gen$usage)) {
          message(
            "[DEBUG]   usage: prompt=", gen$usage$prompt_tokens,
            " completion=", gen$usage$completion_tokens,
            " total=", gen$usage$total_tokens
          )
        }
        if (!is.null(gen$raw_text) && nchar(gen$raw_text) > 0) {
          preview <- substr(gen$raw_text, 1, min(500, nchar(gen$raw_text)))
          message(
            "[DEBUG]   raw_text preview:\n", preview,
            if (nchar(gen$raw_text) > 500) "\n... [truncated]" else ""
          )
        }
      }

      if (!is.null(gen$object)) {
        obj <- gen$object
        class(obj) <- c("interpretation", class(obj))
        obj
      } else {
        raw <- gen$raw_text %||% ""
        finish <- gen$finish_reason %||% "unknown"
        raw_preview <- if (nchar(raw) > 200) paste0(substr(raw, 1, 200), "...") else raw

        diagnosis <- .diagnose_failure(finish, raw, max_tokens)

        warn_parts <- c(
          paste0("generate_object() returned NULL for cluster '", cluster_id, "'."),
          "i" = paste0("Model: ", model_label),
          "i" = paste0("finish_reason: ", finish),
          "i" = paste0(
            "raw_text (", nchar(raw), " chars): ",
            if (nzchar(raw_preview)) raw_preview else "<empty>"
          )
        )
        warn_parts <- c(warn_parts, "!" = diagnosis$message)
        if (!is.null(diagnosis$suggestion)) {
          warn_parts <- c(warn_parts, ">" = diagnosis$suggestion)
        }
        rlang::warn(warn_parts)

        fallback_text <- if (nzchar(raw)) raw else diagnosis$fallback_overview
        res <- list(
          overview = fallback_text,
          confidence = "Low",
          cluster = cluster_id
        )
        class(res) <- c("interpretation", "list")
        res
      }
    },
    error = function(e) {
      rlang::warn(c(
        paste0("LLM call failed for cluster '", cluster_id, "': ", e$message),
        "i" = paste0("Model: ", model_label),
        "i" = "Tip: Re-run with verbose=TRUE for full debug output"
      ))
      res <- list(
        overview = paste0("LLM call failed: ", e$message),
        confidence = "None",
        cluster = cluster_id
      )
      class(res) <- c("interpretation", "list")
      res
    }
  )

  result
}

.format_detective_report <- function(detective_res) {
  if (is.null(detective_res) || !is.list(detective_res)) {
    return("No detective report available.")
  }
  key_drivers <- if (!is.null(detective_res$key_drivers)) {
    paste(detective_res$key_drivers, collapse = ", ")
  } else {
    "None identified"
  }
  modules <- if (!is.null(detective_res$functional_modules)) {
    paste(detective_res$functional_modules, collapse = ", ")
  } else {
    "None identified"
  }
  evidence <- detective_res$network_evidence %||% "None provided"
  paste0(
    "Key Drivers: ", key_drivers, "\n",
    "Functional Modules: ", modules, "\n",
    "Network Evidence: ", evidence
  )
}

#' Raise when a model call returned successfully but produced no parsable object.
#'
#' `generate_object()` signals nothing when the transport succeeds and the body fails to
#' validate against the schema: it returns normally with `object = NULL` and the raw text
#' intact. Every agent in `interpret_agent()` therefore has to decide for itself whether a
#' missing object is "this agent had nothing to add" or "this call failed", and until
#' 2026-08-27 all four treated it as the former. `finish_reason` is carried into the message
#' because it is the one field that distinguishes a truncated response from a well-formed
#' answer the schema rejected.
#' @noRd
.stop_if_unparsed <- function(gen, agent) {
  if (!is.null(gen) && !is.null(gen$object)) return(invisible(TRUE))
  fr <- tryCatch(gen$finish_reason, error = function(e) NULL) %||% "NA"
  n  <- tryCatch(nchar(gen$raw_text %||% ""), error = function(e) 0L)
  stop(sprintf("Agent %s returned no parsable object (finish_reason=%s, raw_text=%d chars)",
               agent, fr, n), call. = FALSE)
}

.postprocess_network <- function(res) {
  # Defence in depth for the failure above. `class(res) <- ...` on NULL raises "attempt to set
  # an attribute on NULL" and aborts the entire run, so a cluster whose synthesizer produced
  # nothing took the whole call down with it instead of being reported as an empty result.
  # Every caller of this function is at the end of a pipeline that may legitimately have
  # produced nothing; none of them should have to crash to say so.
  if (is.null(res)) {
    res <- list(overview = "No interpretation was produced for this unit.", confidence = "None")
  }
  if (!is.list(res) || is.null(res$refined_network)) {
    class(res) <- union("interpretation", class(res))
    return(res)
  }
  rn <- res$refined_network
  rn_df <- tryCatch(
    {
      if (is.data.frame(rn)) {
        rn
      } else if (is.list(rn) && length(rn) > 0 && all(vapply(rn, is.list, logical(1)))) {
        do.call(rbind, lapply(rn, function(r) as.data.frame(r, stringsAsFactors = FALSE)))
      } else {
        NULL
      }
    },
    error = function(e) NULL
  )

  if (!is.null(rn_df) && nrow(rn_df) > 0) {
    colnames(rn_df)[colnames(rn_df) == "source"] <- "from"
    colnames(rn_df)[colnames(rn_df) == "target"] <- "to"
    if ("from" %in% names(rn_df) && "to" %in% names(rn_df)) {
      if (requireNamespace("igraph", quietly = TRUE)) {
        res$network <- igraph::graph_from_data_frame(rn_df, directed = FALSE)
      }
    }
  }
  class(res) <- union("interpretation", class(res))
  res
}

.extract_major_info <- function(res_major, major_id) {
  if (inherits(res_major, "interpretation_list") && major_id %in% names(res_major)) {
    return(res_major[[major_id]])
  }
  if (inherits(res_major, "interpretation")) {
    if (!is.null(res_major$cluster) && res_major$cluster == major_id) {
      return(res_major)
    }
    if (is.null(res_major$cluster)) {
      return(res_major)
    }
  }
  NULL
}

# ============================================================================
# Print Methods
# ============================================================================

#' @method print interpretation
#' @export
print.interpretation <- function(x, ...) {
  if (!is.null(x$cell_type)) {
    cat("## Cell Type Annotation\n\n")
    if (!is.null(x$cluster)) cat(sprintf("### Cluster: %s\n\n", x$cluster))
    cat(sprintf("**Cell Type:** %s\n", x$cell_type))
    cat(sprintf("**Confidence:** %s\n", x$confidence))
    cat("\n**Reasoning:**\n", x$reasoning, "\n")
    if (!is.null(x$markers)) {
      cat("\n**Supporting Markers/Pathways:**\n")
      cat(paste("-", unlist(x$markers), collapse = "\n"), "\n")
    }
    cat("\n")
    return(invisible(x))
  }

  cat("## Interpretation Result\n\n")
  if (!is.null(x$cluster)) cat(sprintf("### Cluster: %s\n\n", x$cluster))

  if (!is.null(x$conclusion) && nzchar(x$conclusion) && !identical(x$conclusion, "None")) {
    cat(sprintf("**Conclusion:** %s\n", x$conclusion))
    if (!is.null(x$prior_verdict)) {
      cat(sprintf("**Other tools' result:** %s\n", x$prior_verdict))
      if (!is.null(x$prior_rationale)) cat(x$prior_rationale, "\n")
    }
    cat("\n")
  }

  if (!is.null(x$overview)) {
    cat("### 1. Overview\n")
    cat(x$overview, "\n\n")
  }

  if (!is.null(x$regulatory_drivers)) {
    cat("### 2. Regulatory Drivers\n")
    drivers <- unlist(x$regulatory_drivers)
    if (length(drivers) > 1) {
      cat(paste("-", drivers, collapse = "\n"), "\n\n")
    } else {
      cat(drivers, "\n\n")
    }
  }

  if (!is.null(x$key_mechanisms)) {
    cat("### 3. Key Mechanisms\n")
    if (is.list(x$key_mechanisms) && !is.null(names(x$key_mechanisms))) {
      for (mname in names(x$key_mechanisms)) {
        cat(sprintf("#### %s\n", mname))
        mechanism <- x$key_mechanisms[[mname]]
        if (is.list(mechanism)) {
          if (!is.null(mechanism$explanation)) cat(mechanism$explanation, "\n")
          if (!is.null(mechanism$pathways)) {
            cat("**Pathways:** ", paste(mechanism$pathways, collapse = ", "), "\n")
          }
          if (!is.null(mechanism$genes)) {
            cat(
              "**Key Genes:** ", paste(utils::head(mechanism$genes, 10), collapse = ", "),
              if (length(mechanism$genes) > 10) "..." else "", "\n"
            )
          }
        } else {
          cat(mechanism, "\n")
        }
        cat("\n")
      }
    } else {
      cat(as.character(x$key_mechanisms), "\n\n")
    }
  }

  if (!is.null(x$crosstalk)) {
    cat("### 4. Crosstalk & Interactions\n")
    cat(x$crosstalk, "\n\n")
  }

  if (!is.null(x$hypothesis)) {
    cat("### 5. Hypothesis\n")
    if (is.list(x$hypothesis)) {
      if (!is.null(x$hypothesis$what)) cat("**Observation (What):** ", x$hypothesis$what, "\n\n")
      if (!is.null(x$hypothesis$so_what)) cat("**Implication (So What):** ", x$hypothesis$so_what, "\n\n")
    } else {
      cat(x$hypothesis, "\n\n")
    }
  }

  if (!is.null(x$narrative)) {
    cat("### 6. Narrative Draft\n")
    cat(x$narrative, "\n\n")
  }

  if (!is.null(x$network) && requireNamespace("igraph", quietly = TRUE) && inherits(x$network, "igraph")) {
    cat("### 7. Refined Regulatory Network\n")
    el <- igraph::as_data_frame(x$network, what = "edges")
    if (nrow(el) > 0) {
      cat("Key Interactions:\n")
      for (i in seq_len(nrow(el))) {
        interaction_type <- if ("interaction" %in% names(el)) paste0(" (", el[i, "interaction"], ")") else ""
        reason <- if ("reason" %in% names(el)) paste0(" - ", el[i, "reason"]) else ""
        cat(sprintf("  %s -- %s%s%s\n", el[i, "from"], el[i, "to"], interaction_type, reason))
      }
      cat("\n")
    }
    if (!is.null(x$network_evidence)) {
      cat("**Network Evidence:**\n")
      cat(x$network_evidence, "\n\n")
    }
  }

  invisible(x)
}

#' @method print interpretation_list
#' @export
print.interpretation_list <- function(x, ...) {
  cat("# Enrichment Interpretation Report\n\n")
  for (i in seq_along(x)) {
    print(x[[i]])
    cat("---\n\n")
  }
  invisible(x)
}

# ============================================================================
# Redundancy reduction before interpretation
# ============================================================================

#' Reduce redundant terms in an enrichment result before interpretation
#'
#' Removes near-duplicate significant terms with [simplify()], so that a long result can be
#' shown to the model without repeating its near-synonyms. GO results are compared by Wang
#' semantic similarity over the GO DAG (GOSemSim); every other gene-set collection (KEGG,
#' Reactome, WikiPathways, MSigDB, custom `TERM2GENE`) by the Jaccard overlap of the member
#' genes the result reports (`geneID`, or `core_enrichment` for GSEA). For each term, of the
#' terms more similar to it than `threshold`, the one with the smallest adjusted p-value is
#' kept and the others are removed. A lower `threshold` removes more. Only terms that pass the object's
#' cutoffs are considered; a `compareClusterResult` is reduced within each cluster, and a
#' GO result spanning several ontologies within each ontology. Deterministic, and makes no
#' model call. [interpret()] and [interpret_agent()] call it by default (`reduce = TRUE`).
#'
#' @param x An `enrichResult`, `gseaResult` or `compareClusterResult`.
#' @param threshold Similarity above which the less significant of two terms is removed.
#'   `NULL` (default) uses 0.7, the default of [simplify()], for both measures.
#' @param method `"auto"` (default) uses `"Wang"` when every term is a GO term and
#'   `"jaccard"` otherwise; either can be forced. Wang on non-GO terms falls back to Jaccard.
#' @param semData Optional `GOSemSimDATA` for the Wang measure; built with
#'   `GOSemSim::godata(ont = )` when `NULL`. Wang reads only the GO DAG, so no OrgDb is needed.
#' @return `x` with the redundant significant terms removed. Attributes record the step:
#'   `reduced`, `n_original`, `n_reduced`, `reduction_method` and `reduction_threshold`,
#'   and the legacy `rrvgo_*` names read by earlier analysis scripts.
#' @md
#' @export
#' @examples
#' \dontrun{
#' ego <- enrichGO(gene = genes, OrgDb = org.Hs.eg.db, ont = "BP")
#' reduce_redundancy(ego)                 # Wang, 0.7
#' kk <- enrichKEGG(gene = genes, organism = "hsa")
#' reduce_redundancy(kk)                  # Jaccard on member genes, 0.7
#' }
#' @seealso [simplify()], which does the actual reduction.
reduce_redundancy <- function(x, threshold = NULL, method = c("auto", "Wang", "jaccard"), semData = NULL) {
  method <- match.arg(method)
  if (!inherits(x, c("enrichResult", "gseaResult", "compareClusterResult"))) {
    message("Input is not an enrichResult, gseaResult or compareClusterResult; skipping reduction.")
    return(x)
  }
  df <- as.data.frame(x)
  # rows without an ID (all-NA padding some result tables carry) are not terms
  df <- df[!is.na(df$ID), , drop = FALSE]
  if (nrow(df) < 2) return(x)
  threshold <- threshold %||% 0.7
  gcol <- intersect(c("geneID", "core_enrichment"), names(df))[1]
  is_go <- all(grepl("^GO:[0-9]{7}$", df$ID))
  if (method == "auto") method <- if (is_go) "Wang" else "jaccard"
  if (method == "Wang" && !is_go) {
    warning("Wang similarity needs GO terms; using Jaccard overlap of member genes instead.")
    method <- "jaccard"
  }
  # compareClusterResult has no geneSets slot, so the access must be guarded
  gene_sets <- tryCatch(x@geneSets, error = function(e) list())
  if (method == "jaccard" && is.na(gcol) && !length(gene_sets)) {
    warning("No geneID or core_enrichment column to compare; skipping reduction.")
    return(x)
  }
  measure <- if (method == "jaccard") "JC" else "Wang"
  # a semData for a different ontology than the object's own would stop simplify();
  # the previous implementation silently rebuilt the correct one instead
  if (measure == "Wang" && !is.null(semData)) {
    own <- if (inherits(x, "gseaResult")) x@setType else x@ontology
    if (!identical(semData@ont, own)) semData <- NULL
  }
  # GO results whose IDs span several ontologies must be reduced per ontology: a single
  # Wang call over mixed BP/MF/CC IDs would score terms against the wrong DAG. simplify()
  # handles this itself only when the slot does not already say BP/MF/CC (then
  # infer_go_ontology derives GOALL and simplify_ALL splits); when the slot says one
  # ontology but the IDs say otherwise, this wrapper splits into per-ontology subsets.
  y <- x
  if (measure == "Wang" && nrow(df) >= 2) {
    ont_terms <- .go_ontology_per_term(x, df)
    if (length(unique(ont_terms)) > 1) {
      kept <- character(0)
      for (o in unique(ont_terms)) {
        rows <- df$ID[ont_terms == o]
        sub <- x
        sub@result <- x@result[match(rows, x@result$ID), , drop = FALSE]
        sub_sem <- if (!is.null(semData) && identical(semData@ont, o)) semData else NULL
        kept <- c(kept, as.character(simplify(
          sub, cutoff = threshold, by = "p.adjust", select_fun = min,
          measure = measure, semData = sub_sem
        )@result$ID))
      }
      y@result <- y@result[match(kept, y@result$ID), , drop = FALSE]
      n0 <- nrow(df); n1 <- length(kept)
      message(sprintf("Reduced redundant terms (Wang > %.2f): %d -> %d significant terms",
                      threshold, n0, n1))
      attr(y, "reduced") <- TRUE
      attr(y, "n_original") <- n0
      attr(y, "n_reduced") <- n1
      attr(y, "reduction_method") <- method
      attr(y, "reduction_threshold") <- threshold
      # names read by the earlier ablation scorers
      attr(y, "rrvgo_reduced") <- TRUE
      attr(y, "rrvgo_original_n") <- n0
      attr(y, "rrvgo_reduced_n") <- n1
      attr(y, "rrvgo_threshold") <- threshold
      attr(y, "rrvgo_method") <- method
      return(y)
    }
  }
  y <- tryCatch(
    simplify(x, cutoff = threshold, by = "p.adjust", select_fun = min,
             measure = measure, semData = semData),
    error = function(e) {
      warning(sprintf("Redundancy reduction failed (%s); returning the input unchanged.",
                      conditionMessage(e)))
      NULL
    }
  )
  if (is.null(y)) return(x)
  n0 <- nrow(df)
  n1 <- nrow(as.data.frame(y))
  message(sprintf("Reduced redundant terms (%s > %.2f): %d -> %d significant terms",
                  if (measure == "Wang") "Wang" else "Jaccard", threshold, n0, n1))
  attr(y, "reduced") <- TRUE
  attr(y, "n_original") <- n0
  attr(y, "n_reduced") <- n1
  attr(y, "reduction_method") <- method
  attr(y, "reduction_threshold") <- threshold
  # names read by the earlier ablation scorers
  attr(y, "rrvgo_reduced") <- TRUE
  attr(y, "rrvgo_original_n") <- n0
  attr(y, "rrvgo_reduced_n") <- n1
  attr(y, "rrvgo_threshold") <- threshold
  attr(y, "rrvgo_method") <- method
  y
}

# The reduction step as the entry points run it. `reduce_go` / `go_reduction_threshold` are
# the earlier names of `reduce` / `reduce_threshold`; when a caller still passes `reduce_go`,
# its old default threshold (0.7) is kept so a rerun of an existing script reduces as before.
.reduce_for_prompt <- function(x, reduce = TRUE, threshold = NULL, reduce_go = NULL, go_reduction_threshold = NULL) {
  if (!is.null(reduce_go)) {
    reduce <- reduce_go
    threshold <- go_reduction_threshold %||% threshold %||% 0.7
  } else if (!is.null(go_reduction_threshold)) {
    threshold <- go_reduction_threshold
  }
  if (!isTRUE(reduce) || !inherits(x, c("enrichResult", "gseaResult", "compareClusterResult"))) return(x)
  tryCatch(reduce_redundancy(x, threshold = threshold), error = function(e) {
    warning(sprintf("Redundancy reduction failed (%s); interpreting the unreduced result.", conditionMessage(e)))
    x
  })
}

# The GO ontology of each significant term: the ONTOLOGY column of an ont = "ALL" result,
# else the object's own record (@ontology, @setType) -- but only when every term really
# belongs to it (the slot can say "BP" while the result also holds MF/CC terms) -- else
# looked up per term in GO.db.
.go_ontology_per_term <- function(x, df) {
  if ("ONTOLOGY" %in% names(df)) return(as.character(df$ONTOLOGY))
  slot_ont <- tryCatch(if (inherits(x, "gseaResult")) x@setType else x@ontology, error = function(e) "")
  if (length(slot_ont) == 1 && slot_ont %in% c("BP", "MF", "CC")) {
    ont_map <- AnnotationDbi::Ontology(GO.db::GOTERM)[df$ID]
    ont_map <- as.character(ont_map)
    if (all(!is.na(ont_map) & ont_map == slot_ont)) return(rep(slot_ont, nrow(df)))
    return(ifelse(is.na(ont_map), slot_ont, ont_map))
  }
  all_ont <- infer_go_ontology(df$ID)
  if (all_ont %in% c("BP", "MF", "CC")) return(rep(all_ont, nrow(df)))
  vapply(df$ID, infer_go_ontology, character(1), USE.NAMES = FALSE)
}


## Record what the narrative was allowed to see, and what it named anyway.
##
## The two are kept on the result rather than printed, so a reader can check a
## published sentence against the evidence that admitted it.
.attach_evidence <- function(res, bundle, verdicts = NULL) {
  if (is.null(bundle)) return(res)
  res$evidence_admitted <- evidence_admitted(bundle, verdicts = verdicts)
  res$evidence_excluded <- evidence_excluded(bundle, verdicts = verdicts)
  res$unsupported_claims <- if (inherits(res, "interpretation_list")) {
    lapply(res, unsupported_claims, x = bundle, verdicts = verdicts)
  } else {
    unsupported_claims(res, bundle, verdicts = verdicts)
  }
  res
}
