# 机制解读重构：预注册评价规范（evaluation-spec v4，冻结）

日期：2026-12-20。状态：**v3，独立审核 v1/v2 后修订；在实现开始前冻结**。
配套：[plan.md](plan.md) v3（[review-v1.md](review-v1.md)、review-v2.md、`AMENDMENTS.md`）。
fixtures 与旧基线哈希见 `fixtures/freeze-manifest.tsv`（包含本 spec、plan、fixtures、评估脚本）。

**冻结与变更**：本 spec、plan、`fixtures/*` 与 `eval/run-eval.R` 在实现开始前一起冻结，
sha256 记入 freeze-manifest；实现不得修改这些文件。任何变更写入 `AMENDMENTS.md`
（版本号、时间、理由、涉及端点、修改前后门槛），并在最终报告披露；
**不得在看到结果后修改阈值、期望值或 fixtures**；修改后须完整重跑全部端点。

## 1. 目的与决策规则

评价回答一个可证伪的问题：claims-first 新实现是否在预注册的**类型化语义、旧 A 标签降级、
候选召回非劣与工程守卫**上达到门槛，且不牺牲旧能力。满足即可考虑合并取代旧实现；否则分支保持实验状态。

**主门槛（merge gate）**：P1、P2、P4、P6 全部通过，且无未解释的旧测试回归。
P7 是决策端点（两通道可行性），不参与合并门槛；其判据见 §4-P7。
- P3 是 P1 的预指定子集披露（不独立设门槛）；P5 是构造一致性诊断（不设通过门槛，但必须出现在报告中）。
- 通过规则：所有主门槛 PASS；任何一项 FAIL → 不通过；修订后**完整重跑**全部端点（禁止局部重跑/调参后只报赢的端点）。
- 改进声明边界：本评价支持"新实现在 **a) claim 类型化语义**（旧无此层，基线 N/A）、
  **b) 旧 A 级标签不能被升级为 driver 且 necessity 内容保留**、**c) 通用 witness/系统边界**
  （旧只在局部实现）、**d) 17-profile 候选召回非劣**上达到预注册标准"。
  它**不**证明新实现在真实生物学准确率、因果识别或对旧 `adjudicate()`/`pathway_evidence()` 最终 verdict 的
  全面优越；旧基线 0.867 是旧 propose→verify 实验的 A 级候选 DE 占比（旧 `pathway_evidence()` 的 statement
  本就写明 "not evidence that X is the driver"），详见 §3.2 与 §6。
- 无法做的端点（held-out 校准）列为 §6 限制，不与"优于"声明混同。

## 2. 基线、环境与冻结产物

- 旧实现基线：分支点 `devel` @ `ec8b8fe`，`clusterProfiler` 版本 `4.23.1.003`；
  旧导出链：`evidence()` → `adjudicate()`；`pathway_evidence()` → `mechanism_report()`；
  `mechanism_discover()`；参考 `adjudicate-interpret/scripts/43_propose_verify_experiment.R` 的核验口径。
- 新实现：分支 `mechanism-claims-redesign` 上新增 `R/claim_*.R`；旧函数与旧测试不改动。
- 环境：R 4.6.2；`R_LIBS_USER=~/Rlib`；评估运行离线（不启用代理、不发网络请求）。
- 冻结产物（`fixtures/freeze-manifest.tsv` 记录 bytes + sha256 + frozen_at）：
  - `dev_docs/mechanism-claims/plan.md`、`evaluation-spec.md`、`review-v1.md`、`review-v2.md`、`AMENDMENTS.md`；
  - `dev_docs/mechanism-claims/fixtures/trap-cases.json` — **36** 个类型化语义陷阱用例；
  - `dev_docs/mechanism-claims/fixtures/downstream-cases.tsv`（30 候选：26 DE / 4 非 DE）、
    `downstream-summary.tsv`、`derive-downstream.R`；
  - `dev_docs/mechanism-claims/eval/run-eval.R` — 独立评估脚本（实现前冻结；
    不得 import 包内未导出函数，不得读取实现内部变量）；
  - 旧基线产物：`../adjudicate-interpret/results/43_propose_verify_summary.tsv`；
    `../adjudicate-interpret/results/audit-benchmark-4215/inputs/{profiles.rds,metadata.tsv,collectri_net.tsv}`
    与 `outputs/{ranks.tsv,metrics.tsv,full_rankings.tsv}`；
    `../adjudicate-interpret/results/mechanism-paired-4215/replay/rows.tsv`；
    `../adjudicate-interpret/data/{hif_res.tsv,airway_de_table.tsv,GSE246363_counts.tsv.gz}`；
    `dev_docs/mechanism-accuracy.md`。

旧基线锚点（来自冻结产物）：
- 43 实验：30 个旧 A 级 corroborated 候选，其中 26 个是 DE（`n_corrob_DE_target`；
  `old_false_verif_de_frac = 0.867`）；`verify_truth_A = 4/4`；`propose_hit = 3/4`。
- 17-profile（`mechanism_discover()`，`rank_by="score"`，`min_targets=5`）：hit@1=6/17，hit@5=10/17，
  hit@10=13/17；17/17 在 CollecTRI 中可评分。
- 旧 `adjudicate()` 仅对 `perturbagen`/`biotrigger` 做 `dataset:` 去重；旧 `in_system` 仅在
  `evidence_perturbation()` 生效。

## 3. Fixtures 规格与构造规则

### 3.1 `trap-cases.json`（36 cases；冻结）
每个 case：`question`（含可选 `aliases` 对象）、单条 `claim`、若干 `evidence` 行、
`adjudicate_params`（`min_witnesses`）、以及预先写定的 `expected`：
- `state` 精确等于 `support | conflict | mixed | undetermined | noncomputable`；
- `gaps`：**精确集合**（`states$gaps` 按 `;` 切分、去空白、忽略空串后的 token 集合必须与 `expected$gaps` 相等；
  不允许多余或缺失 token；序列化顺序在状态输出中按字母排序）；
- `support_witnesses`/`conflict_witnesses` 精确匹配（定义见 §3.3；有额外列不影响比较）。
另含顶层 `witness_system_cases`（12 个 case_id 白名单，冻结在此 fixture 中）供 P3 子报告使用。
`program_members` = `{"P1":["G1","G2","G3"]}`。

### 3.2 `downstream-cases.tsv`（30 行）
由 `derive-downstream.R` 从 `43_propose_verify_summary.tsv` 的 `corroborated` 列表 + 冻结 DE 表重建：
- `entity_is_de` 用与 `43` 脚本相同阈值（`padj < 0.05` 且 `|log2FC| >= 1`），别名经 `mechanism_gpsadb_names()` 展开；
- 已核对各 case corroborated 数 9/7/2/12、DE 数 7/6/2/11 与旧 summary 一致；26/30 = 0.867。

**P2 的 claim/evidence 构造（冻结契约）**：
对每行（case, candidate）构造两条 claim（`necessity` 与 `driver`）与一条证据：
- `question`: `id = paste0("downstream:", case)`, `contrast = paste0("downstream:", case)`,
  `species = "Homo sapiens"`, 其余系统字段 `NA`；
- `claim`: `claim_id = paste("downstream", case, claim_type, candidate, sep=":")`；`program_id = case`；
  `entity = candidate`；`polarity = "activates"`；`species = "Homo sapiens"`,
  `cell_line/tissue/condition = NA`；`entity_is_de` 取 fixture 列；
- `evidence`: `entity = candidate`, `program_id = case`, `evidence_kind = "perturb_necessity"`,
  `source = "legacy-A"`, `dataset = witness_id = paste0("legacy-A:", case, ":", candidate)`,
  `witness_derived = FALSE`, `lineage = "legacy-A>43_propose_verify_summary.tsv"`,
  `method = "legacy-A"`, `species = "Homo sapiens"`, `cell_line/tissue/condition = NA`,
  `effect = "activates"`, `effect_size = NA`, `p_value = NA`, `significant = TRUE`,
  `status = "computed"`, `level = "A"`（派生），
  `notes = "candidate-level legacy A label; native dataset not recorded"`,
  `provenance = "evaluation fixture"`；
- `claim_adjudicate(..., min_witnesses = 2L)`。

**局限（预先声明并向报告披露）**：旧 summary 只保存候选名与 A 级标签，没有逐候选的 GPSAdb dataset/效应量；
因此 P2 是新裁决规则对候选级 legacy A 标签的类型化降级检查，**不**重新验证 GPSAdb 原始统计，
也不是旧 `adjudicate()`/`pathway_evidence()` 在同一 ledger 上的最终 verdict。旧 `pathway_evidence()`
的 statement 本就拒绝把 A 级扰动称为 driver，故本端点不宣称"旧实现把它们叫成 driver"。
新旧实现的 head-to-head（若可构造同 ledger）作为**报告项**（运行旧 `adjudicate()` 的结果列在报告中，
不改变门槛，也不作为"旧更差"的证据）。

### 3.3 状态机语义（与 plan §4 逐字一致）

- 记录仅 `status == "computed"` 可进入 support/conflict；不兼容 kind（context/binding/curated 等）不参与支持/反对。
- 系统：claim 的非空字段与 evidence 比较；任一冲突→`foreign`；无冲突但任一指定字段在 evidence 缺失→`unknown`；
  全部匹配或 claim 无指定字段→`in_system`；优先级 foreign > unknown > in_system；只有 in-system 计数。
- 见证：同一 `witness_id` 折叠为一个见证；某见证有任何 support 记录且无 oppose → 支持见证；
  有任何 oppose → 反对见证（可同时进两者）。`support_witnesses` = 兼容 in-system computed 的 distinct
  support witness 数（driver = necessity ∪ specificity ∪ chain 的并集）；`conflict_witnesses` 同理。
- 方向（`polarity != "unknown"`）：activates ↔ effect activates/represses；represses 相反；
  binds ↔ binds/no_binding；其他 effect → indeterminate。`polarity == "unknown"` 不产生 support/conflict（gap `polarity_unspecified`）。
- 统计类 kind（`perturb_necessity, perturb_sufficiency, epistasis, rescue, isoform_specificity,
  temporal_order, chemical_perturbation, fitness_dependency, expression, association, literature`）：
  `significant==FALSE` → `not_significant`；`NA` → `indeterminate_effect`；`TRUE` 但 effect 未知/空/mixed → `indeterminate_effect`；
  仅 `TRUE` 且方向匹配/相反→support/oppose。
- 非统计类 kind（`binding, curated_target, direct_target, chain`）：`significant==FALSE` → oppose；
  `NA`/`TRUE` 按 effect；effect 未知→`indeterminate_effect`。
- 单一类型 claim：support（in-system support≥1 且 conflict=0）；conflict（conflict≥1 且 support=0）；
  mixed（两者≥1）；无 in-system computed 兼容记录时：有 `failed/no_data` 兼容记录→noncomputable；
  仅 `not_tested/not_applicable` 兼容记录→undetermined（gap `not_computed_evidence`）；
  无兼容记录→undetermined；有其他 in-system computed 兼容但全 indeterminate→undetermined。
- `driver` 支持触发条件（**只取 ①–④**；审核 B1 修正）：① polarity 非 unknown；② in-system necessity support≥1；
  ③ in-system specificity 任一 kind 或 chain support≥1；④ necessity∪specificity∪chain 的 distinct support
  witness 数 ≥ min_witnesses。状态：①②③④成立且 in-system conflict=0→support；①②③④成立且 conflict≥1→mixed；
  不成立且 conflict≥1→conflict；不成立且 conflict=0→undetermined（或无兼容 computed 且存在 failed/no_data→noncomputable）。
- `driver` gaps（仅当状态为 undetermined/noncomputable；support/conflict/mixed 不加专用 gap）：
  无证据→`no_evidence`；仅 `not_tested/not_applicable` 兼容记录→`not_computed_evidence`；
  仅 `failed/no_data` 兼容记录→`only_failed_or_no_data`；有 in-system computed 兼容记录时：
  necessity support=0→`necessity_not_established`，necessity≥1 但 specificity/chain=0→`upstreamness_not_established`，
  两者≥1 但 witness<min→`insufficient_independent_witnesses`；只有 foreign/unknown 兼容→对应 gap；
  只有不兼容 computed→`wrong_evidence_kind` + `necessity_not_established`。
- 全局 gaps（双类型通用）：任何 claim 的 entity_is_de=TRUE → `entity_is_de`；
  polarity unknown → `polarity_unspecified`；兼容 computed 记录系统 foreign/unknown → 对应 gap；
  不兼容 computed 记录 → `wrong_evidence_kind`；有兼容 computed 且另有兼容 failed/no_data → `partial_failed`；
  无兼容 computed 且仅 failed/no_data → `only_failed_or_no_data`；
  无兼容 computed 且仅 not_tested/not_applicable → `not_computed_evidence`；无记录 → `no_evidence`；
  方向判定产生 `not_significant`/`indeterminate_effect`。
  exact 集合以每 case `expected$gaps` 为准（36 个 case 已冻结精确值；含 `conflict` 等非 gap 词已移除；
  `no_data_only` 验证 no_data→noncomputable+`only_failed_or_no_data`，`not_applicable_only` 验证
  not_applicable→undetermined+`not_computed_evidence`）。
- gaps 序列化：`states$gaps` 为 `;` 分隔、去重、按字母排序 token；空为 `""`。
- `min_witnesses` 必须为 ≥1 整数。

## 4. 端点与门槛

### P1 —— 类型化语义陷阱（主门槛）
运行：`trap-cases.json` 36 个 case 逐个调用 `claim_adjudicate(claims, evidence, question, programs=NULL,
min_witnesses = case$adjudicate_params$min_witnesses, aliases = case$question$aliases)`。
指标：`passed_cases / 36`；每个 case 必须同时满足 state、`gaps` 精确集合、support/conflict
witness 数。
门槛：**36/36 = 100%**。
旧基线：不适用（旧实现无 claim 类型）→ `N/A`。

### P2 —— 旧 A 级标签的类型化降级与内容保留（主门槛）
运行：按 §3.2 契约对 30 行构造 claims/evidence，`min_witnesses=2`。
指标与门槛（全部同时满足）：
1. `legacy_a_driver_support_rate`：30 个旧 A 候选的 `driver` state=="support" 比例 = **0/30**；
   DE 子集 26 个 `driver` state=="support" = **0/26**；
2. `legacy_a_necessity_support_rate`：30 个 `necessity` state=="support" = **30/30**；
3. `truth_necessity_retention`：4 个真值（EPAS1、NR3C1、ESR1、FOXA1；经 `candidate_aliases` 匹配
   到 fixture 行，每 case 一行）necessity state=="support" = **4/4**；
4. `legacy_a_gap_completeness`：30/30 `driver` gaps 含 `upstreamness_not_established`；
   26/26 DE 行的 `driver` gaps 同时含 `upstreamness_not_established` 与 `entity_is_de`；
5. `driver_state_all`：30/30 `driver` state=="undetermined"。
（说明：上述 0/30 与 30/30 由"legacy A 只有 necessity 证据"这一构造决定，这是规则设计的直接后果；
该端点验证"旧 A 标签不被升级 + necessity 内容被保留"，不单独证明 DE 鉴别力。driver 可达性由 P1 的
`driver_full_support` / `driver_by_chain` / `driver_is_de_full_support` 等阳性对照证明。）
报告项：旧 `adjudicate()` 在可构造同 ledger 上的结果（不设门槛）；若报告，必须按 case 分别调用
（candidate 名如 ATF3/CITED2 跨 case 重复，合并会错误聚成跨 case 见证；不得把合并结果当同 ledger 比较）。

### P3 —— witness/系统/方向披露子报告（不独立设门槛）
从 P1 同一次运行的 `witness_system_cases`（12 个，冻结在 `trap-cases.json`：binding_mixed、
binding_categorical_support、witness_dedupe_sources、binding_same_witness_two_sources、
driver_same_witness_only、driver_same_witness_relaxed、driver_full_support、driver_mixed、
driver_by_chain、necessity_conflict、driver_foreign_system、driver_unknown_system）汇总通过数。
报告 `passed/12`；不独立于 P1 计算（P1=34/34 时自动满足）。旧基线：旧 `adjudicate()` 仅局部按 dataset 去重、
旧 `in_system` 仅在 `evidence_perturbation()` 内生效，跨工具 ChIP 与通用系统匹配无对应基线 → 报告 `partial/N/A`。

### P4 —— 17-profile 候选召回非劣守卫（主门槛）
冻结输入：`audit-benchmark-4215/inputs/profiles.rds`（**实际字段：label, driver, signed**；
无 ego/universe，此描述已按审核修正）、`metadata.tsv`（`expected_label`，GR 记为 NR3C1）、
`collectri_net.tsv`。`expected_label` 是**声明驱动者**，不是独立真值。
运行：新函数 `claim_score_activity(z$signed, network, top = length(unique(network$source)),
min_targets = 5L, keep_self_targets = FALSE, rank_by = "score")`（**必须独立实现，不调用旧
`mechanism_discover()`**；P6 对全部新增/修改 R 文件做 AST 静态检查，含符号/命名空间/`do.call` 字符串）。
指标（命中 = expected_label 在新排序中的 rank ≤ k；`rank_by="score"`）：
- 门槛：**hit@1 ≥ 6、hit@5 ≥ 10、hit@10 ≥ 13**（不低于旧基线 6/10/13）；
- `pool_recall`：expected_label 出现在返回的可评分候选池的比例 = **17/17**；
- 报告：hit@1/5/10 精确值、每个 profile 的 expected_rank。
说明：本项只是 non-inferiority 回归守卫，不构成"优于旧"的证据；候选并集评价不在本 spec 内（future），
不再有"union 池召回 > 17/17"之类不可判定的条款。

### P5 —— 真实形状重放一致性诊断（不设通过门槛；必须完整报告）
输入：`mechanism-paired-4215/replay/rows.tsv`。按 §3.3 规则与下列构造：
- 过滤/去重：只保留 dataset 非空、effect 非空、padj 有限的行；按
  (profile, expected_driver, pathway, dataset, cell_line, effect, padj) 去重；
  评估脚本报告过滤前后的行数、profile 数、去重证据数、claim 数、**丢失的 profile 列表**。
  （审核时初查：390 行 → 过滤后约 154 行 / 11 profiles / 50 证据 / 47 claims，所有保留行 padj<0.05
  且每 claim 只有单一方向，因此期望状态只会出现 support/conflict；这是诊断不是验证。）
- 对每个 (profile, expected_driver, pathway) 构造 `necessity` 与 `driver` claim：
  **统一 id 构造器** `idbase = paste("replay", profile, pathway, expected_driver, sep = "::")`，
  `claim_id = paste(idbase, claim_type, sep = "::")`；
  `entity = expected_driver`；`program_id = pathway`；`polarity = "activates"`；
  系统：`species = "Homo sapiens"`, **`condition = profile`**（用系统字段隔离不同 profile 的同 entity/program
  记录；其余字段 `NA`）；
- 证据：`entity = expected_driver`, `program_id = pathway`, `evidence_kind = "perturb_necessity"`,
  `source = "GPSAdb"`, `dataset = witness_id = row$dataset`, `witness_derived = FALSE`,
  `lineage = paste0("GPSAdb>", dataset)`, `method = "GPSAdb"`,
  `species = "Homo sapiens"`, `cell_line = row$cell_line`, `tissue = NA`, **`condition = profile`**
  （不得传超出 claimEvidence 契约的 `profile` 列）；
  `effect = ifelse(effect=="activator","activates", ifelse(effect=="repressor","represses","unknown"))`,
  `effect_size = es`, `p_value = padj`, `significant = padj < 0.05`, `status = "computed"`,
  `level = "A"`, `notes/provenance = "mechanism-paired-4215 replay row"`；
- 期望 necessity 状态由同一规则从该 key 的本地证据子集推导（support>0 且 conflict=0→support；
  support>0 且 conflict>0→mixed；仅 conflict→conflict；均无→undetermined）；评估脚本必须断言
  `!anyNA(got)`（每个 claim_id 都能匹配到状态）；**报告**新旧一致率、driver 中 state=="support"
  的个数（无 specificity 证据时应为 0），并披露过滤导致的数据覆盖损失；报告须区分
  "claim key 数（如约 47）"与"claim 行数（key × 2，如约 94）"。
- 不设门槛；若报告缺失、脚本失败或 claim_id 匹配出现 NA，则整体评估报告不完整
  （记入 P6 的"报告完整性"失败）。

### P6 —— 工程、冻结完整性与回归守卫（主门槛）
全部必须满足（评估 runner 必须逐项实际执行，不能只声明）：
1. **冻结完整性与自锚**：脚本先读 `eval/FROZEN.sha256` 校验 `fixtures/freeze-manifest.tsv` 的 sha256
   （缺失/不匹配即 fail-closed），再按 manifest 校验 plan/spec/review/AMENDMENTS/fixtures/runner/旧基线的
   sha256 与字节数；manifest 自身 sha256/字节数写入结果与报告。实现不得修改上述冻结文件。
2. **导出与文档**：全部计划导出函数必须在 `getNamespaceExports("clusterProfiler")` 中（NAMSESPACE 导出），
   且 `man/<fun>.Rd` 存在（roxygen 文档）；新实现文件（基于 git 相对 `ec8b8fe` 的新增/修改文件集合，
   不限于 `R/claim_*.R`）不调用旧函数（解析后的代码/AST 扫描符号调用、命名空间调用、`do.call` 字符串，
   排除注释与字符串误报）：禁止 `mechanism_discover`, `evidence`, `adjudicate`, `pathway_evidence`,
   `mechanism_report`, `mechanism_preflight`, `mechanism_sets`, `mechanism_tfunion`, `mechanism_xref` 等
   旧机制/裁决函数（可调用基础 R/stats/utils 与 clusterProfiler 富集核心如 `enricher()`）；
   不读取/引用 `dev_docs/mechanism-claims/fixtures` 或 `eval/` 路径；不得依赖网络/代理。
3. **确定性**：同一 fixtures 重复运行（含**输入证据行序反转**），全部 states 列（state, gaps,
   claim_id, support_witnesses, conflict_witnesses, support_kinds, conflict_kinds）与 provenance 指纹
   逐字段相同；claim_id 非时间/随机；P2 与 P4 也做重复运行一致性检查。
4. **next_tests 完整性**：对 P1 与 P2 的全部 state 行，`claim_next_tests(adj)` 覆盖 100%，
   全部必需列非 NA 非空字符串（无系统信息时 `system="unspecified"`），priority ∈ {high,medium,low}，
   `expected_if_true` / `expected_if_false` 非空且不同；每个 claim 的**每个 gap token** 都至少出现在
   该 claim 某行 next_test 的 `test` 或 `rationale` 文本中（字面匹配）。
5. **claim_report 完整性**：`claim_report(adj)` 返回对象含 question、claims、states、evidence_summary、
   gaps、next_tests、provenance，且：`rep$states` 与 `adj$states` 逐字段一致；`rep$claims` 与 `adj$claims`
   行数/claim_id 集一致；`rep$gaps` 为 `data.frame(claim_id, gaps)` 且与 states 的 gaps 一致；
   `rep$next_tests` 与 `claim_next_tests(adj)` 规范化后一致；
   evidence 账本必须是 data.frame（list 包裹不得静默跳过），`evidence_summary` 为 data.frame(status,n)，
   含全部 5 种 status 且计数与账本一致；provenance 非空且重复调用一致；不包含未结构化的额外 claims。
   P5 诊断失败/缺失（`p5_report$ran != TRUE`）记为报告完整性失败。
6. **新测试**：`tests/testthat/test-mechanism-claims*.R` 至少 1 个文件且全部通过；
   覆盖全部 36 trap cases、downstream fixture 构造、生成器、适配器失败行、next_tests/report、确定性。
7. **旧测试/旧文件**：旧机制相关测试不改动并全部通过（最低集合：
   `test-mechanism.R`, `test-mechanism-discover.R`, `test-mechanism-preflight.R`,
   `test-mechanism-report.R`, `test-mechanism-reproduction.R`, `test-adjudicate.R`,
   `test-evidence-direction.R`, `test-pathway-evidence.R`）；
   `git diff --exit-code ec8b8fe -- <旧文件>`（旧 `R/evidence*.R`、`R/adjudicate.R`、`R/pathway_evidence.R`、
   `R/mechanism_*.R` 等）必须干净且**git 命令失败即 FAIL（fail-closed）**；
   旧导出函数名称/签名不变（文件不可变 + 导出名称检查）。
8. **加载**：`pkgload::load_all(".")` 成功；新导出函数有 roxygen 文档（`devtools::document()` 可生成）。
9. **完整 `make check` / R CMD check**：在正式提议合并取代旧实现前必须通过（本次报告记为待办，
   不阻塞首次评估运行）；评估报告须注明是否已运行及结果。
10. **离线**：评估运行不调用任何网络函数；adapter 测试只用本地 fixture/table adapter；静态离线检查基于
    **解析后的代码/AST**（排除注释与字符串），覆盖 `download.file`、`curl::`、`httr::`、`url(`、
    套接字/连接、`https?://` 等网络调用或地址。

### P7 —— 两通道 specificity/chain 可行性与 driver 上限（决策端点，不是合并门槛）

**问题**：在可离线冻结的证据源里，补上 binding（direct_target）与独立扰动通道，能否提升 driver 识别？
**数据**（全部冻结，见 `fixtures/freeze-manifest.tsv`）：
- 通道 A：C3:TFT 的 GTRD（ChIP 定义）集合（缓存 GMT），`entity → 靶基因`；对每个 case 的 DE 列表
  （`padj < 0.05` 且 `|log2FC| >= 1`，与 downstream fixture 同口径）做超几何重叠；
  `|target ∩ DE| >= 5` 且 `p <= 0.05` 记一条 `direct_target`（level B），`witness_id = gtrd:<gsid>`。
- 通道 B：`p4/knocktf_drivers_meta.tsv` + `p4/knocktf_drivers_profiles.tsv`（75 个 TF 扰动数据集，
  13 个 TF）：`|logFC| >= 1` 生成靶集合，在 17 profile 的 `|signed| >= 1` DE 列表上做超几何检验，
  只报告覆盖与显著数（方向映射未解决，禁止据此构造极性）。

**计算**（评估 runner 实现，全部离线）：
1. 30 个 legacy-A 候选中有多少能拿到通道 A 证据；其中 4 个真值有几个；
2. 把通道 A 证据与既有 legacy-A necessity 证据一起送入 `claim_adjudicate()`，统计：
   真值 driver support 数、26 个下游候选的 driver support 数（假支持率）；
3. 通道 B 对 17 个真值 TF 的覆盖数与显著数；
4. 两通道下真值 driver support 数（预期 0：通道 B 不参与 driver 判定）。

**预注册判据**：仅当 (a) 真值通道 A 覆盖 ≥ 3/4 且 (b) 下游假支持率 ≤ 25% 时，报告可写"补通道提升 driver 识别"；
否则必须写"数据受限（specificity 覆盖不足）"，不得声称改进，不得修改 driver 规则。
**门槛**：无（决策端点）；其结论写入报告与 amendment，P1/P2/P4/P6 的判据不变。

## 5. 统计口径与报告

- 所有端点用精确计数（分子/分母全列），无加权综合分；
- 报告每端点：旧基线值、预注册门槛、新实现值、通过/失败、差异说明；
- P1 必须报告 34 个 case 逐条结果（含失败 case id、实际 vs 期望 state/gaps/witness）；
  P2 必须报告 30 行逐条结果与 5 项指标；P4 报告 17 profile 逐条 rank；
  P3/P5 报告子集表与过滤覆盖；P6 报告每一项检查及命令输出摘要；
- 探索性分析（消融、runtime、adapter mock 等）单独标注 `exploratory`，不改变门槛；
- 报告落盘：`dev_docs/mechanism-claims/eval-report.md`（由 `eval/run-eval.R` 生成）与
  `eval/eval-results.json`；评估脚本不得依赖包内未导出函数或实现内部变量（只调用导出的 `claim_*` API）；
  报告含 manifest 自身 sha256、P1 36 case 全表、P2 30 行表、P3 12 行、P4 17 行、P5 覆盖/一致率、P6 全部守卫项。

## 6. 已知限制与威胁（预先声明）

1. P2 的证据是候选级 legacy A 标签（合成 witness_id、无原始 dataset/效应量），只评价类型化裁决规则；
   不验证 GPSAdb 原始统计，也不代表旧 `pathway_evidence()` 的最终 verdict；旧 0.867 是 A 级候选的 DE 占比。
2. 34 个 trap cases 是作者按规格写的语义测试，不是独立生物学真值；独立审核 v1 已发现并修订一轮
   （B1–B6、M1–M6），复审在实现前进行；仍需外部复核。
3. 17-profile 语料非独立验证集（重复研究/驱动、16/17 激活型）；expected_label 为声明驱动者；
   P4 只作非劣守卫。
4. 未做 held-out 校准（状态是否预测独立确认）——无冻结独立确认数据，列为 future。
5. v0 不评价 LLM/文献/网络路径生成器，不评价 ToolUniverse/MCP 适配器，不评价 EPAS1 召回修复。
6. `min_witnesses=2` 为预注册默认，对单一研究证据更保守；阈值修改若发生在看结果后须作为 amendment
   披露并完整重跑。
7. `chain` v0 只支持整条链净极性证据，不支持逐边结构。
8. P5 行数据为旧 selected-row 结果，过滤后覆盖有限且单方向，只作构造一致性诊断。

## 7. 冻结与变更

- 冻结时间：见 `fixtures/freeze-manifest.tsv`。manifest 覆盖 plan、spec、review、AMENDMENTS、
  全部 fixtures 与 `eval/run-eval.R`、以及引用的旧基线产物。
- **manifest 自身的锚点**：manifest 的 sha256 记录在 `eval/FROZEN.sha256`（该文件不列入 manifest，避免循环）
  与最终答复中；若用户决定提交本分支，则 commit id 进一步锚定。
  P6 由脚本逐项校验 manifest 所列文件哈希，任何修改都会使评估 FAIL。
- 变更流程：`AMENDMENTS.md` 记录版本、日期、理由、端点影响；评估报告须基于最新版本并完整重跑；
  禁止静默修改已冻结 fixtures/期望值/门槛。


## 8. v3 修订记录（独立审核 v2 后）

- trap cases 34→36（`no_data_only`、`not_applicable_only`）；P1 门槛 36/36。
- P5：统一 `idbase`/claim_id 构造并断言无 NA；`condition=profile` 隔离记录作用域；不向 claimEvidence 传
  `profile` 列；报告区分 claim key 与 claim 行数；P5 失败计入 P6 报告完整性。
- P2：旧 `adjudicate()` head-to-head 报告须按 case 分别调用，禁止跨 case 聚合。
- P6 强化：FROZEN.sha256 自锚校验；导出+man 文档检查；全部新增/修改 R 文件的 AST 隔离扫描；
  git diff fail-closed；完整 states/指纹确定性；next_tests 每 gap 字面覆盖+priority+system 非空；
  report 逐字段一致性；新测试 glob；离线检查基于解析后代码。
- 与 plan v3 同步：`wrong_evidence_kind` 触发、polarity 入 claim_id、`de_genes`、activity 规模护栏、
  next_test gap 覆盖与 `system="unspecified"`。
