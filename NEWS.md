# clusterProfiler 4.23.1.005

+ `enrichResultList` and `gseaResultList` returned by `enricher()`/`GSEA()` with a `GSONList` now have `as.data.frame()` methods (with a `DB` column and `dplyr::bind_rows()` schema-union binding) and are supported in `compareCluster()` (#650) (2026-12-29)
+ `compareCluster()` evaluates formula RHS terms via `stats::model.frame()` (supporting computed grouping expressions such as `substr()`, `factor()`, `cut()`, `ifelse()`, as well as `Entrez ~ 1`), strips `NA` gene IDs/scores cleanly, preserves empty cluster factor levels, warns and drops rows with `NA` grouping values, preserves exact multi-variable grouping values containing dots and `order()`-based cluster ordering, and replaces regex `extract_params()` with AST-based extraction (#479) (2026-12-29)
+ `compareCluster()` namespace dispatch and `@param fun` documentation now cover all built-in wrappers (`enricher`, `enrichWP`, `enrichMKEGG`, `gseMKEGG`, `enrichPC`, `gsePC`, etc.); `add_GO_Ontology()` handles 0-row result tables safely (2026-12-29)
+ `enrichKEGG()`, `enrichMKEGG()`, `gseKEGG()`, and `gseMKEGG()` attach `GSON` release and access metadata accessible via `gson_metadata()` (`attr(x, "gson_metadata")`) without conflicting with `provenance()` from `interpret()` (#417) (2026-12-29)
+ `download_KEGG()` fixes the `neec_idconv` typo and keys the cached `idconv` table by species; `gson_KEGG()` sets `gsname = KEGG_Type`; `kegg_release()` caches successful release strings per database and falls back to `"unknown"` with a warning (without caching transient failures) on error (2026-12-29)
+ Prebuilt GSON reuse across `compareCluster()` clusters for `TERM2GENE`, vectorized `gson_GO_local()` ancestor expansion (preserving `go_id`-sorted ancestor row order), and single-pass `kegg_rest()` tab parsing reduce runtime and peak memory substantially (2026-12-29)

# clusterProfiler 4.23.1.004

+ `enrichGO()` with a non-ENTREZID `keyType` now runs in one canonical gene space (Entrez where a mapping exists, the native ID otherwise): the default background includes annotated native-only loci and no longer changes when the input contains an unmappable ID, `ont = "ALL"` always returns `@ontology = "GOALL"` with the `ONTOLOGY` column, and ACCNUM inputs are still processed through Entrez without expanding GO annotations to accessions (#836) (2026-12-21, Mon)
+ `enrichKEGG()`/`gseKEGG()` no longer fail when the KEGG pathway classification cannot be downloaded: the result is returned without `category`/`subcategory` and one warning says where to put the table (#833) (2026-12-15, Tue)
+ `plotGOgraph()` is deprecated; use `goplot()` instead (2026-12-10, Wed)
+ A `pvalueCutoff` that filters out every term now yields an empty result that downstream analysis and plotting handle gracefully (2026-12-09, Wed)
+ NSEA wrappers likewise keep a well-formed empty result when every term is filtered out (2026-12-09, Wed)

# clusterProfiler 4.23.1

+ Attaching clusterProfiler no longer creates a cache directory; the cache is created only when a download needs it, and follows `tools::R_user_dir()` so `R_USER_DATA_DIR` is honored. The cache moves from `~/.local/share/clusterProfiler` to `~/.local/share/R/clusterProfiler`, so previously cached resources are downloaded once more. `options(clusterProfiler_cache_dir = ...)` still wins (2026-11-26, Thu)

# clusterProfiler 4.22.0

+ Bioconductor RELEASE_3_24 (2026-11-25, Wed)

# clusterProfiler 4.21.6

## mechanism evidence

+ Pathway and mechanism reports lead with data-derived evidence (support, conflict, mixed, undetermined, noncomputable) before the legacy A/B/C grades; the grading rules themselves are unchanged (2026-11-11, Wed)
+ A failed dataset lookup is no longer reported as "no data": GPSAdb outages and missing `gpsadb` now give a `lookup-failed` reason with a warning, while a partial failure is disclosed (2026-11-11, Wed)
+ Missing fold changes are distinguished from members absent from the fold-change table; column subsetting keeps the evidence ledger; GPSAdb fallbacks recognize CRISPRi, knockout, siRNA and shRNA as well as knockdown (2026-11-11, Wed)
+ `adjudicate()` no longer changes its effect when measurement rows are reordered, and keeps explicit mixed measurements (2026-11-11, Wed)
+ `mechanism_report()` reports per-candidate support/conflict summaries. Corrected earlier benchmark claims: all 17 expected drivers were scorable, with signed hit rates 6/10/13 of 17 at ranks 1/5/10; earlier denominators and module PPV gains were invalid (2026-11-10/11, Nov)

# clusterProfiler 4.21.5

## interpret()

+ `evidence_status()` retains backward-compatible gene-union columns (`cluster`, `field`, `gene`, `status`) while adding deterministic sentence-level term attribution (`matched_term_ids`, `matched_term_padj`, `term_grounded`), direction concordance (`claimed_direction`, `enrichment_direction`, `direction_status` against `NES` or optional `gene_fold_change`), single-gene term warnings (`has_single_gene_term`, `Count == 1`), and an attached `statement_audit` attribute separating enrichment-supported findings from unlinked hypotheses. Bundled `inst/extdata/cached_interpret_record.rds` enables a zero-cost offline `reduce_redundancy()` / `evidence_status()` / `provenance()` workflow with no API key (2026-12-11, Fri)
+ `interpret()` takes `prior`: another tool's answer (a SingleR or scGPT label, a TF-activity ranking), sent after the evidence as a claim to check, not as evidence. The record then adds `conclusion`, `prior_verdict` (Confirmed, Refined, Corrected or Not assessable) and `prior_rationale`, judged by the same rules as the Synthesizer of `interpret_agent()`. Without `prior` the request is unchanged. On PBMC 10k with SingleR labels (`gpt-6-luna`, two runs), 12 of 14 verdicts on misassigned subtypes were Corrected and 1 of 14 on correct ones (2026-11-02, Mon)
+ `reduce_redundancy()` now defaults to a threshold of 0.7, the default of `simplify()`, which it calls; its documentation described the earlier greedy selection and now says what `simplify()` does. Cisplatin GO ORA keeps 81 of 141 terms (0.5: 40), geneList GO ORA 76 of 195; KEGG lists are kept whole (2026-11-02, Mon)

## GO annotation cache

+ GO annotations are cached per (organism, ont, keytype), so repeated and per-cluster `enrichGO()` calls reuse the annotation; evidence-filtered annotations are not cached (2026-10-29, Thu)

## pathway-level mechanism evidence

+ New `pathway_evidence()` tests enriched pathways against measured perturbation data; candidate drivers are supplied by the caller. Level A requires replication in two cell lines and a pathway direction not derived from the pathway's own members (2026-10-30, Fri)
+ `reason` explains why a pathway stopped short of A, so "nothing found" is distinct from "nothing could be checked"; a failed GPSAdb call warns rather than reading as no evidence (2026-10-31, Sat)
+ `mechanism_preflight()` checks in advance whether the data can support a driver claim; `mechanism_report()` turns reasons into suggested next steps and resolves aliases so `GR` finds `NR3C1` (2026-11-03, Mon)
+ `mechanism_report()` gains `network`, `min_overlap` and `global_effect_de`: overlapping regulator sets are grouped as modules, and drivers whose knockdown moves more than 3000 genes are flagged as large perturbations rather than specific drivers (2026-11-08, Sat)
+ `mechanism_reproduction()` reports how many independent datasets move a pathway the same way; `mechanism_discover()` ranks candidate drivers so verification need not search every candidate. The shortlist is not a verdict: passing decoys are often the true driver's network neighbours (2026-11-07, Sat)
+ Fixes: clearer reasons for single-cell-line limits, member-derived directions and small datasets; alias lookup works in both directions (2026-10-31, Sat)

## mechanism analysis: collect, adjudicate, write

+ `evidence()` grades a gene list against upstream regulator collections; `adjudicate()` (formerly `consensus()`) decides which claims survive, and `interpret()` requires the adjudication (2026-10-28, Wed)
+ `upstream = "perturbagen"` queries measured perturbations; `upstream = "tfunion"` adds ChIP-seq, TF-perturbation and TRRUST collections, covering hundreds of factors absent from C3:TFT (2026-10-27, Tue)
+ New exports: `mechanism_writable()`, `mechanism_xref()`, `collapse_findings()`, `mechanism_graph()`/`plot_mechanism()`, `mechanism_sets()`, `consensus_findings()`, `mechanism_significant()` and `mechanism_alias_regulator()`; `simplify()` now removes redundancy from any collection, not only GO (#743, 2026-10-26, Mon)
+ Fixes: perturbation direction is no longer inverted by the caller's contrast; unsupported-claim filtering no longer drops real symbols; `print()` reports coverage and failed sources (2026-10-29, Thu)

# clusterProfiler 4.21.4

## fixes

+ Symbol collisions (e.g. TRANSFAC `NF1` vs HGNC `NF1`) can no longer produce a "supported" verdict; protein names such as `GR` and `HIF2A` are no longer mistaken for family labels (2026-10-25/26, Oct)
+ Regulators are looked up in perturbation databases under every known name in both directions (`GR` ↔ `NR3C1`); a hyphenated symbol such as `NKX2-5` is no longer read as a family (2026-10-25/27, Oct)
+ The perturbation sweep no longer runs in parallel: GPSAdb returned inconsistent data under concurrent queries. Opt in with `options(clusterProfiler_perturb_workers = 4)` (2026-10-26, Mon)
+ Corroboration now requires the sources to cite different datasets, not just different source names (2026-10-26, Mon)
+ microRNA seed matches are no longer tested by default; `upstream` also accepts `"cellstate"` (C8) and `"tissue"` (C4:CGN) (2026-10-25, Sun)
+ `network = TRUE` is informational: `$ppi` is reference material and does not change a verdict. `evidence_ppi()` grades STRING edges, but no edge can reach level A because STRING does not measure perturbations (2026-10-25/28, Oct)
+ Switching ontology no longer evicts the GO annotation cache: alternating `enrichGO()` calls are much faster with identical results (2026-10-27, Tue)
+ A `gseaResult` is re-tested with GSEA rather than ORA on the union of `core_enrichment`. ORA and GSEA can legitimately disagree because they answer different questions (2026-10-27, Tue)
+ An interrupted Enrichr download no longer poisons the cache (2026-10-28, Wed)
+ `tft` with `upstream = "tfunion"` is now an error rather than a silent no-op; use `tft = "gtrd"` to opt out of family and consensus labels (2026-10-28, Wed)
+ `enrichDAVID()` applies `qvalueCutoff` row by row (#710, #584, #614, #332, 2026-10-27, Tue)
+ `gseKEGG()` reports the same `category`/`subcategory` columns as `enrichKEGG()` (#787, 2026-10-26, Mon)

## interpret()

+ `$pathways` carries the pathway's own `pathway_padj` beside the attribution's `padj_within_pathway` (2026-10-28, Wed)
+ Adjudicated runs add a fixed prompt rule: only `supported` findings may be stated as mechanisms; `single_source` is a hypothesis, and `absent`/`untested` are not absences (2026-10-28, Wed)
+ The pathway layer reaches the narrative only for entities the adjudication already graded, so context cannot introduce a regulator or strengthen a claim (2026-10-28, Wed)
+ `interpret()` no longer overrides a caller's adjudication with default settings (2026-10-28, Wed)
+ `evidence_status()` deterministically checks that every gene named in an interpretation is in the evidence (2026-09-26, Sat)
+ `interpret()`, `interpret_agent()` and `interpret_hierarchical()` record `provenance()`: the model actually addressed, decoding parameters, prompt/response digests, token usage and `finish_reason` (2026-09-03, Thu)
+ `interpret()` reads per-gene statistics through `gene_stats` and sends every input gene without truncation (2026-09-26 to 2026-10-18, Sep/Oct)
+ `interpret()` interprets enrichment results only: `task` and `prior` are removed, and combining tools moves to `interpret_agent(prior = )` (2026-09-30, Wed)
+ `reduce_redundancy()`/`reduce_go_redundancy()` exported; `interpret()` gains `reduce`/`reduce_threshold` (2026-09-20, Sun)
+ `interpret()`/`interpret_agent()` take `reasoning`, recorded in the execution stamp; `interpret_agent()` gains a Reviewer agent (`review = TRUE`) (2026-09-03/20, Sep)
+ `interpret()` warns when `add_ppi = TRUE` and the STRING query fails; an unparsed model response is reported instead of returning `NULL` (2026-09-26/30, Sep)
+ `digest` added to `Suggests` for provenance digests (2026-10-23, Fri)

# clusterProfiler 4.21.3

+ `get_kegg_species()` and `kegg_taxa()` work with KEGG's switch from `/list/organism` to `/list/genome`; the weekly "Update KEGG Data" workflow and `search_kegg_organism()` work again (2026-10-18, Sun)
+ Faster ID restoration and a hybrid GSON cache make a 13-cluster `compareCluster()` about twice as fast (roughly 140 s to 70 s), with identical results (2026-10-18, Sun)
+ `read.gmt.pc()` keeps Pathway Commons names containing semicolons intact and returns `NA` for missing description fields; `enrichPC()`/`gsePC()` take the species from the first set that declares one (#789, 2026-10-08, Thu)
+ `enrichGO()` handles custom OrgDb packages without an `ENTREZID` keytype and restores the source `keyType` in result metadata and gene sets (#829, 2026-10-03, Sat)

# clusterProfiler 4.21.2

+ `enrichMKEGG()`/`gseMKEGG()` accept a `GSON` object for `organism`, so KEGG module enrichment can run offline (#623, 2026-09-22, Tue)
+ `enrichGO(evidence = )` restricts annotation by evidence code, e.g. `c("IDA","IPI","IMP")` or `"IEA"`; filtered results are not cached (#160, 2026-09-22, Tue)
+ `enrichGO()` no longer fails when an OrgDb's organism cannot be identified (#232, 2026-09-22, Tue)
+ `Gff2GeneTable()` reads Ensembl/GTF-style GFF3 in addition to NCBI/RefSeq files (#193, 2026-09-22, Tue)
+ `add_go_level()` appends a `level` column so results can be filtered by GO level (#793, 2026-09-22, Tue)
+ `simplify()` infers the ontology from GO IDs when the result object does not carry one (#753, #369, 2026-09-22, Tue)
+ `compareCluster()` warns when a non-character `universe` is ignored (#654, 2026-09-22, Tue)
+ `gsePC()`/`gseWP()` gain `eps`, matching the other GSEA wrappers (2026-09-22, Tue)
+ KEGG helpers: `gson_cpd()` uses the `compound` endpoint (#828); `kegg_rest()` reports download failures where they happen; `download.KEGG.Path()`/`Module()` stop with actionable messages on empty annotation (#146, #378, #561, #646, 2026-09-22, Tue)
+ GSEA `pvalueCutoff` again requires both raw and adjusted p-values to pass, matching clusterProfiler ≤ 4.18.x (2026-08-14, Thu)
+ `seed` restored on `GSEA()`, `gseGO()`, `gseMKEGG()` and `gseKEGG()` for reproducible permutations (2026-08-14, Thu)
+ `get_data_from_KEGG_db()` strips species suffixes with `use_internal_data=TRUE` (#783, 2026-08-04, Tue)
+ `enrichGO()` checks an OrgDb for `ENTREZID` before the remapping optimization (#823, 2026-08-04, Tue)

# clusterProfiler 4.21.1

+ `bitr_kegg()` converts UniProt accessions to KO; `gson_KO()` exported for KEGG Orthology workflows (2026-06-24, Wed)
+ New topology-aware wrappers powered by enrichit: `nseGO()`, `nseKEGG()`, `nseMKEGG()`, `nseWP()` and their `mnse*` counterparts (2026-06-24, Wed)
+ Re-exported from enrichit: `aggregate_omics()`, `aggregate_enrichment()`, `harmonize_ids()`, `select_features_for_ora()`, `bayes_enrich()` and `bayes_summary()` (2026-06-16/24, Jun)
+ `get_ppi_network()` downloads and caches the STRING network for a species; `getPPI` is now an alias of `get_ppi` (2026-06-23, Tue)
+ GSEA wrappers restore `eps` and forward extra arguments such as `sampleSize` (#822, 2026-06-22, Mon)

# clusterProfiler 4.20.0

+ Bioconductor RELEASE_3_23 (2026-04-29, Wed)

# clusterProfiler 4.19.8

+ Fix mapping of a non-ENTREZID universe in `enrichGO()` (2026-04-22, Wed)

# clusterProfiler 4.19.7

+ `interpret()`, `interpret_agent()` and `interpret_hierarchical()` use aisdk's global default model when `model = NULL`, so `aisdk::set_model()` sets a package-wide default that a per-call `model` can still override (2026-03-31, Tue)

# clusterProfiler 4.19.6

+ `ko2name()` parses KO names via KEGG REST more robustly, accepts vectors with deduplication, and returns `NA` when NAME is missing (2026-02-25, Wed)
+ Fix `plot.interpret()` (2026-02-05, Thu)

# clusterProfiler 4.19.5

+ `interpret()` gains knowledge-guided interpretation: `add_ppi` for hub genes, `gene_fold_change`, mixed-source enrichment and LLM-guided network refinement; a `plot()` method visualizes the inferred regulatory network (2026-01-20, Tue)
+ `interpret_agent()` supports a multi-agent Deep Mode (Cleaner, Detective, Synthesizer), and `interpret_hierarchical()` handles hierarchical interpretation (2026-01-20, Tue)
+ `interpret()` supports `prior` for reference-guided interpretation (e.g. from SingleR/scGPT), uses marker genes and a comparative/exclusion prompt to distinguish cell types with shared functions, and falls back to a gene-based analysis when no terms are enriched (2026-01-20/22, Jan)
+ `gson_GO_local()` supports local GO annotation with ancestral terms (2026-01-21, Wed)
+ `enrichGO()` avoids a memory spike for non-ENTREZID key types (#805, 2026-01-21, Wed)
+ Fix: empty interpretation results from incorrect list handling in `process_enrichment_input` (2026-01-22, Thu)

# clusterProfiler 4.19.4

+ `interpret()` supports `task` = 'interpretation', 'annotation' or 'phenotyping' (2025-01-18, Sat)
+ `interpret()` supports `enrichResult`, `gseaResult`, `compareClusterResult` and lists of enrichment results (2025-01-18, Sat)

# clusterProfiler 4.19.3

+ KEGG cache data is now downloaded from <https://yulab-smu.top/clusterProfiler> instead of being packaged (2025-12-15, Mon)
+ GitHub Action automatically updates the KEGG cache (2025-12-09, Tue)
+ Use `enrichit` as the enrichment engine (2025-12-07, Sun)

# clusterProfiler 4.19.2

+ Use `quarto` as the vignette engine; update KEGG cache data (582 pathways with category information, 11344 species) (2025-11-20, Thu, #792)

# clusterProfiler 4.19.1

+ Fix `enrichPC()` (2025-11-01, Sat, #789)

# clusterProfiler 4.18.0

+ Bioconductor RELEASE_3_22 (2025-10-30, Thu)

# clusterProfiler 4.16.0

+ Bioconductor RELEASE_3_21 (2025-04-17, Thu)

# clusterProfiler 4.15.2

+ More general regular expression to remove species suffixes from KEGG pathway names (2025-02-27, Thu)
+ Remove duplicated input genes in `groupGO()` (2024-11-29, Fri, #741)

# clusterProfiler 4.15.1

+ `simplify()` keeps the most informative term when several terms meet the criteria (2024-11-29, Fri, #744)
+ `enrichDAVID()` result adds `RichFactor`, `FoldEnrichment` and `zScore` (2024-11-12, Tue)
+ Update the DAVID Web Service URL so `enrichDAVID()` works again (2024-11-09, Sat)
+ Add a new citation: <https://doi.org/10.1016/j.xinn.2024.100722> (2024-11-07, Thu)

# clusterProfiler 4.14.0

+ Bioconductor RELEASE_3_20 (2024-10-30, Wed)

# clusterProfiler 4.13.4

+ Re-export `DOSE::enrichDO()` and `DOSE::gseDO()` (2024-10-01, Tue)

# clusterProfiler 4.13.3

+ Fix `enrichPC()` (2024-08-26, Mon)

# clusterProfiler 4.13.2

+ Fix `gson_KEGG()` (2024-08-19, Mon)

# clusterProfiler 4.13.1

+ Update functions accessing Pathway Commons data (2024-08-11, Sun, gson#9)
+ Use `yulab.utils::yulab_msg()` for the startup message (2024-07-26, Fri)
+ Update KEGG category information (7 categories, 572 subcategories) (2024-07-26, Fri)

# clusterProfiler 4.12.0

+ Bioconductor RELEASE_3_19 (2024-05-15, Wed)

# clusterProfiler 4.10.1

+ Fix parsing of KEGG category (2024-03-07, Thu, #664)
+ Update citation and Wikipedia data URL (#656, #633, 2024-01-10, Wed)

# clusterProfiler 4.10.0

+ Bioconductor RELEASE_3_18 (2023-10-25, Wed)

# clusterProfiler 4.9.5

+ Fix R check (2023-10-18, Wed)

# clusterProfiler 4.9.4

+ Use `check_installed()` to check package dependencies (#621, 2023-09-08, Fri)
+ Use `yread()` in WikiPathway utilities (2023-09-07, Thu)

# clusterProfiler 4.9.3

+ `enrichKEGG()`/`gseKEGG()` accept `organism = 'cpd'` for KEGG Compound IDs, with `gson_cpd()` and `gson_ko()` (2023-08-31, Thu)
+ Use `yulab.utils::yread()` to parse files (2023-08-15, Tue)
+ Support Pathway Commons (#613, 2023-08-02, Wed)

# clusterProfiler 4.9.2

+ `append_kegg_category()` adds KEGG pathway category information to enrichment results, now the default for `enrichKEGG()`/`gseKEGG()` (2023-07-12, Wed)
+ Parse KEGG pathway category information (2023-07-11, Tue)
+ Move `parse_gff()` and `buildGOmap()` to `GOSemSim` and re-export them (2023-07-10, Mon)

# clusterProfiler 4.9.1

+ `getPPI()` queries the PPI network from STRINGdb (2023-05-15, Mon)
+ `getTaxID()` and `getTaxInfo()` query taxonomy information (2023-05-14, Sun)

# clusterProfiler 4.8.0

+ Bioconductor RELEASE_3_17 (2023-05-03, Wed)

# clusterProfiler 4.7.2

+ Update the WikiPathways link (2023-03-10, Fri)
+ Update `get_data_from_KEGG_db()` for KEGG API changes and remove species suffixes from pathway names (2023-03-05, Sun)

# clusterProfiler 4.7.1

+ Update for KEGG API changes (2023-03-01, Wed)

# clusterProfiler 4.6.0

+ Bioconductor 3.16 release

# clusterProfiler 4.5.3

+ `GSEA()` and `enricher()` support `GSONList` objects (2022-09-21 and 2022-09-06, Wed/Tue)

# clusterProfiler 4.5.2

+ Pass a `GSON` object to `enricher(USER_DATA)`, `GSEA(USER_DATA)`, `gseKEGG(organism)` and `enrichKEGG(organism)` (2022-06 to 2022-08, Mon)
+ `gson_KEGG()` downloads the latest KEGG and outputs a GSON object; `gson_kegg_mapper()` builds one from KEGG Mapper output (#492, 2022-06/07, Wed)
+ Fix the `show` method for `compareClusterResult` (#473, 2022-06-21, Tue)

# clusterProfiler 4.5.1

+ Follow the KEGG API switch from http to https (2022-06-06, Mon)
+ Use 'wininet' to download KEGG data on Windows (2022-06-03, Fri)
+ Move `read.gmt` and `read.gmt.wp` to `gson` and re-export them from there (2022-04-28, Thu)
+ Fix `compareCluster()` when `fun = enrichPathway` (2022-04-28, Thu)

# clusterProfiler 4.4.0

+ Bioconductor 3.15 release

# clusterProfiler 4.3.4

+ Fix `enrichGO()`, `gseGO()` and `groupGO()` when `keyType = 'SYMBOL'` and `readable = TRUE` (2022-04-09, Sat)

# clusterProfiler 4.3.3

+ Parse GAF files to prepare GO annotation data, especially for proteomics (#397, #418, #421, #442, 2022-03-08, Tue)
+ Fix `compareCluster()` (#424, 2022-01-27, Thu)

# clusterProfiler 4.3.2

+ Fix `extract_params()` (#392, 2022-01-12, Wed, @amcdavid)
+ `simplify()` works for `gseGO()` in `compareCluster()` (2022-01, Wed)
+ Support the formula interface for GSEA methods in `compareCluster()` (#416, 2022-01-04, Tue, @altairwei)

# clusterProfiler 4.3.1

+ `compareCluster()` supports GSEA (2021-12-11, Sat)
+ Update error messages of `download.KEGG.Path()` and `download.KEGG.Module()` (2021-11-21, Sun)
+ `simplify()` supports `ont = ALL` (2021-10-27, Wed)

# clusterProfiler 4.2.0

+ Bioconductor 3.14 release

# clusterProfiler 4.1.4

+ Import `yulab.utils` (2021-08-20, Fri)

# clusterProfiler 4.1.3

+ Remove the Human Gut Microbiome dataset; the functionality is provided by <https://github.com/YuLab-SMU/MicrobiomeProfiler> (2021-08-15, Sun)

# clusterProfiler 4.1.2

+ Update citation and DESCRIPTION (2021-08-15, Sun)
+ Update `kegg_species.rda` and allow online download via the KEGG API (2021-08-14, Sat)

# clusterProfiler 4.1.1

+ Add citation for the new paper in The Innovation (2021-07-04, Sun)

# clusterProfiler 4.0.0

+ Bioconductor 3.13 release

# clusterProfiler 3.99.1

+ Add `DE_GSE8057`, the DE genes from GSE8057 (2020-03-08, Mon)

# clusterProfiler 3.99.0

+ Add KEGG enrichment analysis of Human Gut Microbiome data (2021-02-20, Sat)

# clusterProfiler 3.19.1

+ Set a default download timeout of 300; allow setting the KEGG download method via `options(clusterProfiler.download.method = METHOD)` (2020-12-31, Thu)

# clusterProfiler 3.18.0

+ Bioconductor 3.12 release (2020-10-28, Wed)

# clusterProfiler 3.17.5

+ Update `[[.compareClusterResult()` (2020-10-14, Wed)

# clusterProfiler 3.17.3

+ Internal support for enrichment analyses using WikiPathways: `enrichWP()`, `gseWP()`, `get_wp_organisms()` and `read.gmt.wp()` (2020-09-09, Wed)

# clusterProfiler 3.17.2

+ Use `libcurl` when available (<https://github.com/YuLab-SMU/clusterProfiler/pull/290>, 2020-09-08, Tue)

# clusterProfiler 3.17.1

+ Fix `extract_params()` (#282, 2020-08-18, Tue)

# clusterProfiler 3.16.0

+ Bioconductor 3.11 release

# clusterProfiler 3.15.3

+ Incorporate clusterProfiler.dplyr: `arrange`, `filter`, `group_by`, `mutate`, `rename`, `select`, `slice` and `summarize` (2020-03-12, Thu)

# clusterProfiler 3.15.2

+ Remove the `Suggests` of `KEGG.db`, which is deprecated in Bioconductor 3.11 (2020-01-14, Tue)
+ Optimize `enrichGO()` to use less memory (2019-12-13, Fri)
+ Re-implement `read.gmt()` without GSEABase (2019-12-13, Fri)

# clusterProfiler 3.15.1

+ Pass `fun = enrichGO` to `compareCluster()` without quoting (2019-12-02, Mon)
+ Add `keytype` and `readable` information to `compareCluster()` output (2019-11, Sat)
+ Move the `compareClusterResult` class definition to `DOSE`; move `fortify`, `barplot` and `dotplot` for `compareClusterResult` to `enrichplot` (2019-11-02, Sat)

# clusterProfiler 3.14.0

+ Bioconductor 3.10 release

# clusterProfiler 3.12.0

+ Bioconductor 3.9 release

# clusterProfiler 3.11.1

+ Add `asis` parameter to `[.compareClusterResult()` (2018-12-24, Mon)

# clusterProfiler 3.10.0

+ Bioconductor 3.8 release

# clusterProfiler 3.9.2

+ Re-export `DOSE::gsfilter()` and `DOSE::setReadable()` (2018-05-25, Fri)

# clusterProfiler 3.9.1

+ Revert the dotplot color scheme of `compareClusterResult` to red→purple (2018-05-17, Thu)

# clusterProfiler 3.8.0

+ Bioconductor 3.7 release

# clusterProfiler 3.7.1

+ Add `uniprot_get()` (2018-01-30, Tue)
+ Import `enrichplot` (2018-01-29, Mon)
