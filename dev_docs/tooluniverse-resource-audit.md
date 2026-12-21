# ToolUniverse 接入资源对 clusterProfiler 机制解读的可用性盘点

盘点日期：2026-12-20。对象：`mims-harvard/ToolUniverse`（main，sparse clone）。
范围：`src/tooluniverse/data/` 顶层 739 个 JSON、3090 个 tool 定义（734 个文件含工具；README 宣 2700+），
`skills/` 156 个 skill。机制解读口径沿用 `pathway-mechanism-design.md` 与
`mechanism-evidence-workflow.md`：A=实测扰动，B=记录下来的机制，C=关联；
`evidence()`/`adjudicate()` 的 ledger 状态 `support/conflict/mixed/undetermined/noncomputable`；
同实体 ≥2 独立来源；P7 异源；`dataset`/`system` 级独立性。

## 0. 结论先行

1. 资源面足够服务机制解读的**证据补充与上下文化**：细胞类型特异的 TF 结合、方向性调控网络、
   遗传/化合物扰动旁证、表达与 isoform、文献全文章节、实体归一。
2. 但 ToolUniverse **没有** GPSAdb 型 TF 扰动转录组（全仓 grep `gpsadb|knocktf|perturb-seq|scperturb` 为 0），
   也没有我们的 adjudication/ledger、独立性判定、上游性判别。这些方法核心仍在我们这边。
3. 大量资源和现有来源**同源**：Enrichr 的 ENCODE/ChEA/TRRUST 就是 `tfunion` 那批，MSigDB C3:TFT
   就是 `tf` 集合，STRING 就是 `evidence_ppi()`。**不能算独立见证**。
4. 新工具之间也常共享原始实验（ChIPAtlas/UniBind/ReMap/FactorBook 都聚合 ENCODE/GEO ChIP-seq），
   独立性要按 accession/实验/细胞系去重，不是按工具名。
5. 最值得先试的三块：①细胞系上下文 TF 结合（UniBind / ReMap peaks / ChIPAtlas experiments /
   FactorBook）；②OmniPath 的有方向、带符号调控关系；③UniProt isoform/别名 + APPRIS + GTEx transcript
   （对应 EPAS1/HIF2A 那条教训）。DepMap/ORCS/L1000 是新的扰动**模态**，不是 GPSAdb 替代品。

## 1. 我们的机制解读要什么

来自现有代码与设计文档（`R/evidence.R`、`R/adjudicate.R`、`R/evidence_perturbation.R`、
`dev_docs/pathway-mechanism-design.md`、`dev_docs/mechanism-accuracy.md`）：

| 需求 | 现状 / 已定位的短板 |
|---|---|
| 候选发现（propose） | `evidence()` 上游集合 `tf`（C3:TFT）/ `tfunion`（+ENCODE/ChEA/TF_Perturbations/TRRUST）/ `mirna` / `perturbagen`（GPSAdb）/ `cellstate` / `tissue`；缺库外因子时 propose 漏（缺氧 EPAS1：LLM 只提 HIF1A） |
| 上下文与异源 | P7 异源、`system`/`in_system`；MCF7 真值+MCF7 证据=同一实验的教训 |
| 方向与机制链 | A/B/C 分级里 B 需要"记录下来的机制"与方向；naive verify 把下游 DE 当驱动者（87% 误核验） |
| 扰动实测（A） | 目前只有 GPSAdb（TF 敲低/过表达转录组）；`TF_Perturbations` 集合在 tfunion |
| 实体归一 | `mechanism_xref()`；别名/isoform（EPAS1↔HIF2A） |
| 文献证据 | 仅 PubMed 检索；没有句子级定位与溯源 |
| 可复现 | evidence ledger、dataset/system/method 字段、RDS 保存 |

## 2. 可用资源（按用途）

### 2.1 细胞类型/组织特异的 TF 结合（最有价值）

| 资源 | 工具 | 提供 | 接入点/级别 | 限制 |
|---|---|---|---|---|
| UniBind | `UniBind_search_datasets`、`UniBind_get_dataset`、`UniBind_list_tfs` | 按 TF/物种/**细胞系**过滤的 curated direct binding 数据集；Robust/Permissive；JASPAR motif；BED/FASTA 直链；来源 GEO/ENCODE/PubMed | 可做 cell-type 特异的 TF→靶集（`evidence()` 新 collection，B 级 direct binding）；返回 cell line 可填 `system` | 每数据集返回 motif 锚定的 direct binding；与 ChIPAtlas/ReMap 共享原始 ChIP 实验需按 accession 去重 |
| ReMap | `ReMap_get_peaks_in_region`（真实 ReMap REST）、`ReMap_list_datasets_for_target` | 按区域返回所有重叠峰：TF、cell line/tissue、GEO/ENCODE accession、treatment | 判断候选 TF 是否在相关细胞类型结合到通路基因附近；填 dataset/system | **`ReMap_get_transcription_factor_binding` 实际打的是 ENCODE search 端点，不是 ReMap**，勿用；无 cell-type 过滤的 wrapper 不可靠 |
| ChIPAtlas | `ChIPAtlas_get_target_genes`（按 antigen 的全细胞类型均值排名）、`ChIPAtlas_get_experiments`/`search_datasets`（可按 cell_type 过滤）、`get_peak_data`、`get_colocalization` | TF 靶基因（MACS2 average_binding_score，不是计数）、实验元数据、峰下载、共定位 | 可作为无细胞系限定的 TF→靶集；**注意 get_target_genes 无 cell_type 参数**，细胞特异用 experiments+peaks 自行处理 | `ChIPAtlas_enrichment_analysis` 是 **stub**（固定文本、不计算）；average_binding_score 与 colocalization 分数不可比 |
| FactorBook | `FactorBook_get_tf_peaks_in_region`、`FactorBook_list_tf_datasets`、`FactorBook_get_peak_motifs` | ENCODE 重处理的 TF 峰：坐标、q-value、target、biosample | 区域级直接结合证据（启动子/增强子），填 biosample | 仍是 ENCODE 实验，与 ChIPAtlas/ReMap/UniBind 同源风险 |
| JASPAR/HOCOMOCO/MEME | `jaspar_search_matrices`、`HOCOMOCO_*`、`MEME_fimo_scan`、`MEME_discover_motifs` | motif 库与扫描 | 计算证据=C，只作候选，不作 direct binding | motif 存在≠体内结合 |
| ENCODE | `ENCODE_search_experiments`、`ENCODE_search_histone_experiments`、`ENCODE_search_chromatin_accessibility`、`ENCODE_get_chromatin_state` | TF ChIP/组蛋白/ATAC/chromatin state | 观察性上下文；biosample 可填 `system` | 需看 assay/biosample，不能直接当调控 |

### 2.2 有方向的调控/信号网络（mechanism chain）

| 资源 | 工具 | 提供 | 接入点/级别 | 限制 |
|---|---|---|---|---|
| OmniPath | `OmniPath_get_signaling_interactions`、`get_tf_target_interactions`、`get_dorothea_regulon`、`get_complexes`、`get_ligand_receptor_interactions`、`get_enzyme_substrate` | directed/signed（stimulation/inhibition）signaling；CollecTRI/DoRothEA 的 MoR ±1 与 confidence A–E；复合物；配体-受体；激酶-底物 | B 级"记录下来的机制"；补机制链（受体→激酶→TF→程序）；signed TF-target 可扩展 `mechanism_discover` 的 `tf_network` | 仍是 curated annotation（非实测扰动）；数据库内不同 dataset 可能重叠，独立性按底层 dataset 数 |
| Pathway Commons | `PathwayCommons_paths_between`、`get_neighborhood`、`search`、`get_pathway` | 基因间机制路径、定向邻域、通路 | 机制链假设生成、报告深度（B） | 未缓存图查询慢；路径是数据库连接而非因果证明 |
| Reactome | `Reactome_get_pathway_reactions`、`get_pathway_hierarchy`、`get_event_ancestors`、`get_participants`、`map_uniprot_to_pathways` 等 20 个 | 反应/子通路、层级、参与者、亚细胞区室 | 通路层细节；B 级；`mechanism_report` 的链条 | 与 MSigDB C2 的 Reactome 集合同源；不能当独立 source |
| KEGG/WikiPathways | `KEGG_get_gene_pathways`、`KEGG_get_pathway_genes`、`WikiPathways_get_pathway_genes` 等 | 基因↔通路成员 | 同上 | 同上；KEGG 许可 |
| Decoupler ULM | `Activity_infer_ulm`（配合 DoRothEA/PROGENy） | 由基因统计量+网络推断 TF/通路活性（t 值、p 值） | **propose/排序层**，不是独立证据；可作为 `mechanism_discover` 的另一种打分 | 用同一份 DE 统计 → 与待验证结论同源，绝不能作为 adjudicate 的支持证据 |

### 2.3 扰动 / 功能基因组（扩展证据模态，非 GPSAdb 替代）

| 资源 | 工具 | 提供 | 接入点/级别 | 限制 |
|---|---|---|---|---|
| DepMap / Project Score | `DepMap_get_gene_dependencies`（Sanger 的 `bf_scaled`/`fc_clean_qn`，按 model/tissue）、`DepMap_get_cell_lines`、`CellModelPassports_*` | CRISPR KO 的 fitness 依赖，逐细胞系 | 细胞系语境的必要性/遗传依赖旁证；填 `dataset`/`system` | **不是**靶基因程序响应；是 Sanger 分数，非 Chronos（<0=loss of fitness）；`cell-line-profiling` skill 提供 Chronos CSV 脚本 |
| BioGRID ORCS | `BioGRIDORCS_get_gene_screens`、`list_screens`、`get_screen` | 基因在各 CRISPR screen 的 hit 与分数 | 同上 | 需 `BIOGRID_ACCESS_KEY` |
| L1000FWD | `L1000FWD_sig_search`（需 up/down 基因；mode similar/opposite）、`L1000FWD_get_signature`、`L1000FWD_resolve_drug` | 化合物扰动的转录组 signature（up/down、cell line、剂量、时间） | 实测扰动（A 级模态），用于检验"化合物扭转程序"；填 dataset/system | 返回 top 50 截断；化合物→特定 TF 归因需药物靶点注释（B）；与 GPSAdb（遗传敲除）不同源也不同模态 |
| LINCS | `LINCS_search_signatures`、`LINCS_list_libraries` | 药物扰动签名元数据 | 同上 | 与 L1000FWD 数据重叠，按 signature/dataset 去重 |
| Open Targets | `OpenTargets_get_target_depmap_essentiality`、`get_evidence_by_datasource` 等 | 靶点-疾病-证据汇总 | 下游校验/优先级 | 综述性聚合，不是机制实验 |

全仓 **无** GPSAdb、KnockTF、Perturb-seq、scPerturb 类工具。

### 2.4 上下文表达与异源匹配

| 资源 | 工具 | 用途 | 级别/注意 |
|---|---|---|---|
| GTEx | `GTEx_get_expression_summary`、`GTEx_get_gene_expression`、`GTEx_query_eqtl`、`GTEx_get_median_transcript_expression`（isoform 级 TPM）、`GTEx_get_single_tissue_eqtls` | 候选因子在相关组织的表达/eQTL/转录本使用 | 进 `in_system`/preflight 的合理性检查；eQTL 是遗传关联，非扰动；表达≠活性 |
| HPA | `HPA_get_contextual_biological_process_analysis`（指定 tissue/cell line 上下文）、`HPA_get_rna_expression_in_specific_tissues`、`HPA_get_comparative_expression_by_gene_and_cellline` | 基因在指定细胞系的表达与 GO 过程上下文 | preflight；可用 `system` 匹配 |
| ARCHS4 / ExpressionAtlas / Bgee | `ARCHS4_get_gene_expression`、`ARCHS4_get_gene_correlations`、`ExpressionAtlas_*`、`Bgee_*` | 表达与共表达 | 共表达=C 级，不能投票 |
| CELLxGENE / SCP / CellMarker | `CELLxGENE_get_expression_data`、`CxGDisc_search_datasets`、`SCP_search_studies`、`CellMarker_search_by_gene` | 单细胞/细胞类型语境 | 用于细胞状态/组织匹配与 preflight；需注意数据版本 |
| cBioPortal/GDC | `cBioPortal_get_*`、`GDC_get_gene_expression` | 肿瘤语境表达/突变 | 仅作特定疾病语境校验 |

### 2.5 Isoform / 别名 / 实体归一（对应 EPAS1/HIF2A 教训）

| 资源 | 工具 | 用途 | 注意 |
|---|---|---|---|
| UniProt | `UniProt_get_alternative_names_by_accession`、`get_isoform_ids_by_accession`、`get_function_by_accession`、`UniProt_id_mapping` | 别名、isoform、功能描述 | 补 `mechanism_xref()`；但 propose 端的先验/枚举仍需我们做 |
| APPRIS | `APPRIS_get_principal_isoform`、`APPRIS_get_isoforms`、`APPRIS_get_functional_annotations` | 主 isoform（结构/功能/保守性/蛋白组证据）与 isoform 功能注释 | 需 Ensembl gene ID；回答"哪个 isoform 是功能主型" |
| MyGene/Ensembl/HGNC/Bioregistry/BridgeDb | `MyGene_*`、`Ensembl_get_*`、`Bioregistry_*`、`BridgeDb_*` | 符号/Ensembl/UniProt/Entrez 互转 | 归一工具，不是证据；跨物种用 `gProfiler_find_orthologs`/`Alliance_get_gene_orthologs`/`eggNOG_*` |

### 2.6 文献与证据审计

| 资源 | 工具 | 用途 | 注意 |
|---|---|---|---|
| Europe PMC | `EuropePMC_search_articles`、`EuropePMC_get_fulltext_snippets`（多级回退 + retrieval_trace）、`EuropePMC_get_citations`/`references`、`EPMC_get_text_mined_annotations` | 句子级证据片段、引用网络、文本挖掘实体 | C 级文献断言；摘要/共现≠机制确证；引用片段保留 PMID/PMCID 溯源 |
| PubMed / Semantic Scholar / OpenAlex / bioRxiv / iCite / Consensus / scite | `PubMed_*`、`SemanticScholar_*`（含 PDF snippets）、`openalex_*`、`BioRxiv_*`、`iCite_*`、`Consensus_search_papers`、`scite_get_tallies` | 文献检索、引用、支持/反驳计数 | scite/Consensus 是二级信号；都需要版本/日期记录 |
| Crossref | `Crossref_check_retraction` | 撤稿检查 | 可作为证据可靠性过滤 |

### 2.7 通路详情与 PPI/复合物

| 资源 | 工具 | 用法 | 注意 |
|---|---|---|---|
| Reactome/KEGG/WikiPathways/PathwayCommons/GO/MSigDB/Enrichr/gProfiler/STRING enrichment | 见 2.2；另有 `GO_get_genes_for_term`（含子项闭包、排除 NOT）、`GO_get_annotations_for_gene`、`MSigDB_get_geneset`、`gProfiler_enrichment`、`STRING_get_enrichment` | 通路层级、成员、富集（替代接口） | 与我们的集合来源大量重叠；**通路层本来就派生自集合，不能反向算成独立来源**（我们的既有规则） |
| PPI/复合物 | `STRING_get_network`/`get_interaction_partners`、`intact_get_*`、`BioGRID_get_interactions`、`HPA_get_protein_interactions_by_gene`、`huMap3_*`、`ComplexPortal_*`、`CORUM_*`、`ReactomeInteractors_get_protein_interactors` | B 级记录机制/链的合理性；复合物成员 | 既有实测：PPI 命中真调控者 35/54 但没改变任何答案 → 维持"参考不投票" |

## 3. 同源去重清单（不能当独立见证）

| ToolUniverse 资源 | 与我们的同源 | 处理 |
|---|---|---|
| Enrichr `ENCODE_TF_ChIP-seq_2015`/`ChEA_2022`/`TRRUST_2019` | `tfunion` 的四个库中的后三个 | 同一 source family |
| MSigDB `C3:TFT`（GTRD/motif） | `evidence()` 的 `tf` 集合 | 同一集合，勿重复计 |
| STRING | `evidence_ppi()` | 同一通道 |
| Reactome/KEGG/WikiPathways 通路集合 | MSigDB C2/C5、我们的通路层 | 不构成 source |
| ChIPAtlas / UniBind / ReMap / FactorBook | 都聚合 ENCODE/GEO ChIP-seq；UniBind 也含 GEO | 按实验 accession（SRX/GSE）与 cell line 去重 |
| L1000FWD / LINCS | 重叠的 L1000 签名 | 按 signature_id/source/dataset 去重 |
| GTEx / ARCHS4 / ExpressionAtlas / Bgee / CELLxGENE | 表达样本可能重叠、且多为相关性 | 不作为独立支持；只填 context |
| UniProt/MyGene/Ensembl/Bioregistry/BridgeDb/g:Profiler | 归一接口 | 不算证据 |

## 4. 缺口：ToolUniverse 不能补我们的什么

1. **GPSAdb 型实测 TF 扰动转录组**（敲低/过表达后靶基因程序响应）——我们唯一 A 级主证据，全仓没有；
   也没有 KnockTF/Perturb-seq/scPerturb。
2. **adjudication / ledger / 独立性 / 上下游判别**：support|conflict|mixed|undetermined|noncomputable
   状态、同实体≥2 独立来源、按 dataset/system 去重、"下游基因被当驱动者"的 87% 误核验。
   ToolUniverse 是检索/计算层，不产出这些判定。
3. **细胞类型特异的 TF-KO 转录响应**：DepMap 是 fitness 依赖；L1000 是化合物；都不是 TF 敲除后的程序方向。
4. **方法层面的方向感知集合检验**：OmniPath 给 signed TF-target，但怎么把它接入我们 unsigned 的
   `evidence()`/通路检验，需要自己扩展。
5. **质量与工程风险**：stub 工具（ChIPAtlas_enrichment_analysis）、错配 wrapper
   （ReMap_get_transcription_factor_binding 实为 ENCODE）、需要 API key（BioGRID、OpenAlex、
   Consensus 等）、限流、DB 版本漂移 → 抓取失败必须是 `noncomputable`/`undetermined`，不能当"无证据"；
   provenance 里写工具名+版本+日期+数据集快照。R 侧无原生绑定，只能经 MCP/CLI/HTTP 做可选适配，
   **不能进离线默认路径的硬依赖**（`CONTEXT.md` 的 offline default path）。

## 5. 建议的最小接入顺序与判据（用我们已冻结的 benchmark）

| 优先级 | 接什么 | 解决哪个已定位问题 | 判据（看什么，不看什么） |
|---|---|---|---|
| P0 | UniProt 别名/isoform、APPRIS、GTEx transcript、HPA context、UniBind/ReMap/ChIPAtlas experiments/FactorBook | EPAS1/HIF2A 别名+isoform；P7 异源与 `in_system`；17-profile 覆盖 | 在 4 个 propose→verify 案例 + 17 profiles 上：是否新增**异源、方向一致**的独立 source；是否改变 verdict；是否新增假支持 |
| P1 | OmniPath signed TF-target + signaling + complexes；PathwayCommons paths_between | naive verify 下游误判（87%）；缺"上游性"证据 | 只把有方向/上游性的证据计入时，下游误判是否下降；冲突是否显式进 ledger |
| P2 | DepMap/ORCS（fitness）、L1000/LINCS（化合物 transcriptome） | 扰动证据仅 GPSAdb；扩展模态 | 按 cell line/dataset 独立性去重后，是否产生新 support/conflict；不能替代 GPSAdb 的 A 证据 |
| P3 | EuropePMC snippets + 撤回检查 | 文献证据无句子级溯源；propose 覆盖 | 是否能给 PMID+snippet 的 claim 级证据；propose recall 是否提升（检索增强枚举库外因子） |
| P4 | Reactome reactions/participants/hierarchy | mechanism_report 深度 | 报告可读性/可证伪性，不期望改变 verdict |

接入形态：可选适配器，经 `aisdk.mcp` 或 CLI→JSON，落进现有 evidence 表字段
（`regulator, source, term, named, level, padj_within_source, setSize, Count, family,
evidence_kind, direction, dataset, system, method, significant, effect_size, in_system`），
按 dataset/accession 去重；离线默认路径不动。
