# 机制解读重构方案（claims-first）：计划 v3（独立审核 v2 后修订）

日期：2026-12-20。分支：`mechanism-claims-redesign`（从 `devel` @ `ec8b8fe` 切出）。
状态：**v3，已按独立审核 v1/v2 修订**（[review-v1.md](review-v1.md)、review-v2.md）；可进入实现。
配套：[evaluation-spec.md](evaluation-spec.md)（v3）、`fixtures/`、[review-v1.md](review-v1.md)、`AMENDMENTS.md`。

## 0. 目标与非目标

**目标**：在旧机制解读链（`evidence()` → `adjudicate()`；`pathway_evidence()` → `mechanism_report()`；
`mechanism_discover()`）之外，交付一套独立的 claims-first 实现，并在预注册评价上达到合并门槛后才讨论取代旧实现。

**非目标**：
- 不改富集统计核心（`enricher()`、`GSEA()`、`simplify()` 等）；
- 不承诺因果真值；`support` 只是"当前证据账本允许的最大陈述"；
- 不让 LLM 参与裁决；LLM 只允许作为调用者提供的候选生成器与最终叙述渲染；
- 不在 v0 接入任何网络证据源；v0 内置只有 profile 活性打分与程序级集合富集两个生成器，
  文献/LLM/网络路径生成器只通过**调用者自带函数/表**接入，不在本轮评价内；
- 不删除、不改名旧导出函数；旧实现与旧测试在分支上保持不动，直到评价通过并决定合并；
- 新模块（`R/claim_*.R`）**不调用**旧机制/裁决函数（`mechanism_discover()`, `evidence()`,
  `adjudicate()`, `pathway_evidence()`, `mechanism_report()` 等）；v0 不依赖它们。

## 1. 旧实现的问题清单（设计依据，全部来自已有实测）

| # | 问题 | 既有证据 | 新实现怎么改 |
|---|---|---|---|
| 1 | **旧 A 级"扰动 corroborated"只是候选级标签，容易被误读成上游驱动** | `43_propose_verify_summary.tsv`：30 个 A 级 corroborated 候选里 26 个本身是 DE（86.7%，`n_corrob_DE_target`）。注意：旧 `pathway_evidence()` 的 statement 已写明 "not evidence that X is the driver"，86.7% 是旧 propose→verify 实验的 A 级候选构成，**不是**旧 `adjudicate()`/`pathway_evidence()` 的最终 verdict；错误在于表征层没有类型把 necessity 与 driver 分开 | 主张分类型；`driver` 要求 necessity + specificity/chain；necessity 单独只有 `undetermined` + gap `upstreamness_not_established`；`entity_is_de` 永远披露 |
| 2 | **证据类型混用**：结合、注解、扰动、关联落在一张表里靠 A/B/C 区分不了 | 旧 `evidence()` 行表 `evidence_kind` 只做描述；`adjudicate()` 按 source 计数 | `claim_type` + `evidence_kind` 兼容矩阵；binding/curated_target/context 不参与 driver 支持 |
| 3 | **独立性只在局部成立** | 旧 `adjudicate()` 只对 `perturbagen`/`biotrigger` 按 `dataset:` 去重；跨工具同源 ChIP/同一 GEO 实验无统一见证模型 | `witness_id` 一等公民；同一实验/研究算一个见证；工具/数据库名不算；`witness_derived` 显式标记推导来源 |
| 4 | **系统边界弱** | 旧 `system` / `in_system` 只在 `evidence_perturbation()` 内使用；P7 异源靠人工注意 | 主张/证据都带 `species/cell_line/tissue/condition`；`foreign > unknown > in_system` 三态；只有 in-system 计数 |
| 5 | **失败与无证据混淆** | 旧代码部分已修（failures collector、noncomputable），但口径分散 | 证据 `status` 类型化（`computed/failed/no_data/not_tested/not_applicable`）；状态 `noncomputable` 与 `undetermined` 分开；gaps 精确词汇与规则 |
| 6 | **方向/极性没有贯穿** | 旧 `direction`/`measured_direction` 只覆盖集合/扰动两列 | 主张 `polarity`（`activates/represses/binds/unknown`）+ 证据 `effect`；符号相反→conflict；不显著→undetermined 而非 conflict |
| 7 | **候选生成覆盖与 LLM 先验** | `mechanism-accuracy.md`：C3:TFT 缺 EPAS1 等，union 补 398 TF；`43`：LLM propose 3/4，漏 EPAS1 | **v0**：候选由并列生成器（集合富集、profile 活性打分、调用者自带表/函数）并集产生，每个带生成器溯源；别名/isoform 由显式 alias 表归一。**LLM/文献/网络路径生成器与 EPAS1 召回端点列为 future，不在 v0 承诺/评价内**（M5） |
| 8 | **PPI/关联类资源动不了结论** | `mechanism-accuracy.md`：真调控者在 STRING 覆盖 35/54 但未改变任何答案 | PPI/表达/关联/文献默认归 `context` 类证据，只进上下文，不参与 driver/necessity 支持计数 |
| 9 | **机制陈述不可证伪** | 旧 `mechanism_writable()` 只把等级转成句子 | 每条主张产出结构化 `next_test`（干预、系统、读出、成立/不成立预期），并有完整性 gate |
| 10 | **可复现与溯源** | 旧 evidenceBundle 有 provenance/sha | 账本记录带 `source/dataset/witness_id/lineage/method/provenance`；状态输出稳定指纹（不含时间、与行序无关） |

## 2. 核心原则

1. **主张带类型、带系统范围、带极性**；一条主张只断言一种关系。
2. **证据类型必须匹配主张类型**；类型不匹配的证据是上下文/缺口，不是支持。
3. **独立性按见证（primary experiment/study）计**，不按 provider/工具名计。
4. **生成与裁决隔离**：生成器只产出候选假设；LLM（非 v0）只能当生成器。
5. **状态机代替综合评分**：`support / conflict / mixed / undetermined / noncomputable` + 精确 `gaps`；
   不输出不透明综合分；A/B/C 仅作证据元数据。
6. **失败≠无证据；未测≠无数据**：`failed/no_data/not_tested/not_applicable` 分开记录、分别产生 gap。
7. **方向贯穿**：claims、evidence、状态判定都带极性；`polarity="unknown"` 不产生支持/反对。
8. **离线确定性核心 + 可选适配器**：默认路径不联网；外部源经声明式适配器与快照接入。

## 3. 对象模型与字段契约

### 3.1 `claimQuestion`
字段：`id`（可选稳定 id；`claim_id` 生成含它/contrast）、`contrast`、`species`、`cell_line`、`tissue`、
`condition`（未指定为 `NA`）、`aliases`（可选命名字符向量 alias→canonical，别名键大写匹配）、`note`。
`claim_question(...)` 构造 S3 `claimQuestion`。

### 3.2 `claimProgramSet`
一行一个富集模块：

| 列 | 说明 |
|---|---|
| `program_id` | 稳定 ID（富集结果 `ID`；缺失用 `term`）；重复时报错 |
| `term` | 通路/GO 名 |
| `direction` | `up`/`down`/`mixed`/`none`（由 `signed` 成员多数方向推；无 signed 时 `none`） |
| `n_members`, `n_input`, `n_up`, `n_down` | 程序规模与输入覆盖；`support_fraction = n_input / n_members`（分母缺失为 NA） |
| `members`, `leading_edge` | list 列（字符向量）；`leading_edge` 为方向一致成员按 `|signed|` 降序，无 signed 为空 |
| `pvalue`, `padj` | 来源富集结果字段，原样保留 |
| `provenance` | 方法/阈值/来源 |

`claim_programs(x, signed = NULL, ...)`：接受 `enrichResult`/`gseaResult`/data.frame。
- 对 `enrichResult`/`gseaResult`：从 `ID`、`Description`、`pvalue`、`p.adjust`、`Count`、`GeneRatio`、
  `BgRatio`/`setSize`、`geneID`/`core_enrichment` 取字段；`geneID` 按 `/` 切分（或 `core_enrichment`）。
  `n_input = Count`；`n_members` 取 `BgRatio` 分子（enrichResult）或 `setSize`（gseaResult），缺失为 `NA`。
- 对 data.frame：要求 `program_id`（或 `ID`）、`term`（或 `Description`）；成员来自 list 列 `members`
  或字符串列 `geneID`（按 `/` 切分）；其余字段有则用、缺则 `NA`。
- `direction` 由成员与 `signed` 的交集：多数正→`up`，多数负→`down`，数量相等且都非零→`mixed`，
  无交集或无 `signed`→`none`；同时填 `n_up`/`n_down`。
- 不改变用户富集阈值；成员/方向计算写入 provenance；`signed` 的 DE 阈值属于调用者。

### 3.3 `claimSet`（候选假设）
| 列 | 必填? | 取值/默认 |
|---|---|---|
| `claim_id` | 否 | 缺省由 `(question$id/contrast, claim_type, canonical entity, program_id, polarity, system fields)` 稳定生成（非时间/随机）；`claim_adjudicate` 遇重复 claim_id 报错 |
| `claim_type` | 是 | `driver`, `binding`, `regulatory_prior`, `necessity`, `sufficiency`, `specificity`, `chain` |
| `entity` | 是 | 调控实体字符串（原始保存；匹配用 canonical alias/大写去空白） |
| `program_id` | 是 | 关联 `claimProgramSet$program_id` |
| `polarity` | 是 | `activates` / `represses` / `binds` / `unknown`；`chain` 为整条链对程序的净极性 |
| `species`, `cell_line`, `tissue`, `condition` | 否 | 默认 `NA`；`claim_candidates` 生成时若缺失可从 question 继承；`claim_adjudicate` 按 claim 现有字段匹配（不再悄悄回填） |
| `entity_is_de` | 否 | 逻辑，默认 `FALSE` |
| `generator` | 否 | list 列或字符串；来源生成器名与分数 |
| `provenance` | 否 | list 列/字符串 |

语义：
- `driver`：R 是 P 在 S 中的上游驱动者（组合型，规则 §4.4）。
- `binding`：R 在 S 中结合 P 基因调控区。
- `regulatory_prior`：记录在案的带方向 R→P 关系；`polarity` 是 R 对 P 的净作用方向。
- `necessity`：在 S 中扰动 R，P 程序按给定极性显著改变。
- `sufficiency`：在 S 中激活/过表达 R，P 程序按给定极性显著改变。
- `specificity`：效应直接/位于上游/isoform 特异（epistasis、rescue、isoform_specificity、temporal_order、direct_target）。
- `chain`：R1→R2→P 的有向链；**v0 的 `chain` 证据记录整条链对 P 的净极性**（`effect`），
  逐边极性/节点结构仅能放在 `provenance`/`notes`（结构化的边表留待后续版本，明确不在 v0 契约）。

### 3.4 `claimEvidence`（证据账本）
必填列：`entity`, `program_id`, `evidence_kind`, `source`, `status`。缺省/派生：

| 列 | 取值/规则 |
|---|---|
| `evidence_id` | 缺省/全 NA 时按排序后 `ev-0001`… 生成；用户提供重复值报错 |
| `entity`, `program_id` | 字符串，去空白；匹配在裁决时进行 |
| `evidence_kind` | 词表白名单（见下表）；未知词表报错 |
| `source` | 来源名（GPSAdb, UniBind, OmniPath, EuropePMC, legacy-A, …） |
| `dataset` | 数据集/实验号；缺省 `NA` |
| `witness_id` | 独立性单元：显式提供优先；缺省时若 `dataset` 非空取 `dataset`，否则取 `source`；此时 `witness_derived=TRUE`。**调用者若使用非全局唯一 dataset 名（如本地 `D1`）必须显式给 `witness_id`** |
| `witness_derived` | 逻辑；缺省/NA 时由实现按是否派生设置（派生 TRUE，显式 FALSE）；显式提供时必须为逻辑 |
| `lineage`, `method`, `notes`, `provenance` | 字符串/list；缺省 `NA`；`provenance` 记查询/版本/日期/快照 |
| `species`, `cell_line`, `tissue`, `condition` | 字符串；缺省 `NA`；未知系统字段不能算 in-system |
| `effect` | `activates` / `represses` / `binds` / `no_binding` / `no_effect` / `unknown` / `mixed`（缺省 `unknown`） |
| `effect_size`, `p_value` | 数值或 `NA` |
| `significant` | `TRUE`/`FALSE`/`NA`（非统计类允许 NA） |
| `status` | `computed` / `failed` / `no_data` / `not_tested` / `not_applicable` |
| `level` | **由 evidence_kind 派生**（缺省/NA 时自动派生；仅元数据，见下表） |

`evidence_kind` → 兼容 claim_type / level：

| `evidence_kind` | 兼容 claim_type | level |
|---|---|---|
| `binding` | `binding` | B |
| `curated_target` | `regulatory_prior` | B |
| `perturb_necessity` | `necessity` | A |
| `perturb_sufficiency` | `sufficiency` | A |
| `epistasis`, `rescue`, `isoform_specificity`, `temporal_order` | `specificity` | A |
| `direct_target` | `specificity` | B |
| `chain` | `chain` | B |
| `expression`, `association`, `literature` | context only | C |
| `fitness_dependency`, `chemical_perturbation` | context only（除非适配器改写为相应干预 kind 并标 method） | A（meta） |

兼容性判定：`claim_type` 对应的允许 kind 集合；`context only`/不兼容 kind 不参与任何支持/反对计数。
**存在不兼容且 `status="computed"` 的记录时产生 `wrong_evidence_kind` gap**（不要求存在兼容 computed 记录）。

### 3.5 `claimAdjudication`
返回 S3 对象：`states`（一行一 claim）、`claims`、`evidence`、`question`、`parameters`、`provenance`
（含稳定指纹，不含时间、行序无关）。`states` 列：

`claim_id, claim_type, entity, program_id, polarity, state, support_witnesses, conflict_witnesses,
 support_kinds, conflict_kinds, gaps, entity_is_de, notes`

- `support_witnesses` = 该 claim 兼容且 in-system computed 记录中，产生支持的不同见证数
  （`driver` 取 necessity ∪ specificity ∪ chain 的并集）；`conflict_witnesses` 同理。
- `gaps` 为 `;` 分隔、去重、**按字母排序**的 gap token 字符串；空= `""`；评估脚本按 `;` 切分比较集合。
- `support_kinds` / `conflict_kinds`：产生支持/反对的 evidence_kind 的 `;` 分隔排序去重字符串。

## 4. 裁决状态机

### 4.1 系统匹配（对每条证据 vs 每条 claim）
claim 的 `species/cell_line/tissue/condition` 中非空字段逐一与证据比较（去空白、大小写不敏感）：
- 任一指定字段与证据冲突 → `foreign`；
- 无冲突但任一指定字段在证据为 `NA`/空 → `unknown`；
- 全部指定字段匹配，或 claim 未指定任何字段 → `in_system`。
优先级 `foreign > unknown > in_system`。只有 `in_system` + `status="computed"` + 兼容 kind 的记录进入
support/conflict 计数；`foreign`/`unknown` 只进 gaps；系统不匹配不自动构成反对。

### 4.2 见证折叠与方向/显著性
- 同一 `witness_id` 的多条相关记录折成一个见证：该见证只要有任意 support 记录且无 oppose → 支持见证；
  只要有任意 oppose → 反对见证（即使也有 support，即同时进两者）。计数按 witness 集合。
- 方向关系（仅对 `status="computed"`、兼容、in-system 且 `polarity != "unknown"`）：
  - `activates`：effect `activates`→support，`represses`→oppose，其他→indeterminate；
  - `represses`：`represses`→support，`activates`→oppose；
  - `binds`：`binds`→support，`no_binding`→oppose；
  - `unknown`：skip 方向分类（只产生 `polarity_unspecified` gap）。
- 统计类 kind：`perturb_necessity, perturb_sufficiency, epistasis, rescue, isoform_specificity,
  temporal_order, chemical_perturbation, fitness_dependency, expression, association, literature`：
  - `significant == FALSE` → indeterminate（gap `not_significant`）；
  - `significant == NA` → indeterminate（gap `indeterminate_effect`）；
  - `significant == TRUE` 但 effect 为空/unknown/no_effect/mixed → indeterminate（gap `indeterminate_effect`）；
  - 只有 `significant == TRUE` 且 effect 匹配/相反方向才算 support/oppose。
- 非统计类 kind：`binding, curated_target, direct_target, chain`：
  - `significant == FALSE` → oppose（"测了但未成立"）；
  - `significant == NA`/`TRUE` → 按 effect 判方向；effect 未知→`indeterminate_effect`。

### 4.3 单一类型主张（binding/regulatory_prior/necessity/sufficiency/specificity/chain）
只取兼容 kind（§3.4）且 `status="computed"` 的记录：
- `support`：in-system support 见证 ≥1 且 conflict 见证 =0；
- `conflict`：in-system conflict 见证 ≥1 且 support 见证 =0；
- `mixed`：两者都 ≥1；
- 无可用的 in-system computed 兼容记录时：
  - 若兼容记录中存在 `failed`/`no_data`（至少一条）→ `noncomputable`；
  - 否则若兼容记录中只存在 `not_tested`/`not_applicable` → `undetermined`；
  - 否则（没有兼容记录）→ `undetermined`（若只有不兼容 computed 记录则伴随 `wrong_evidence_kind`）；
- 有其他 in-system computed 兼容记录但方向均 indeterminate → `undetermined`。

`gaps` 生成规则（精确，全部按 token 去重排序）：
1. 匹配到该 (entity, program_id) 的记录为空 → `no_evidence`；
2. `claim$polarity == "unknown"` → `polarity_unspecified`；
3. `claim$entity_is_de == TRUE` → `entity_is_de`；
4. 每条记录（按状态/兼容性）：
   - 兼容记录 `status` 为 `failed`/`no_data`：若存在至少一条兼容 computed 记录 → `partial_failed`；
     若不存在 → `only_failed_or_no_data`（仅当没有任何 in-system computed 兼容记录且不是 foreign/unknown-only 情况）；
   - 兼容记录 `status` 为 `not_tested`/`not_applicable` 且没有任何 computed/failed/no_data 兼容记录 → `not_computed_evidence`；
   - 兼容 computed 记录系统 foreign → `foreign_system_evidence`；unknown → `unknown_system_evidence`；
   - 不兼容 computed 记录 → `wrong_evidence_kind`；
   - in-system computed 兼容记录方向判定产生 `not_significant` / `indeterminate_effect`（按 §4.2，同一 token 去重）。
5. 上文状态定义中需要补充的 gap（`only_failed_or_no_data` / `not_computed_evidence`）按相应分支只加对应 token。

### 4.4 `driver` 组合主张（关键规则）
支持触发条件（**①–④**，不含反对条件）：
1. `polarity != "unknown"`；
2. in-system `perturb_necessity` support 见证 ≥1；
3. in-system `specificity` 任一 kind **或** `chain` 的 support 见证 ≥1；
4. 参与支持的不同见证数（necessity ∪ specificity ∪ chain 的 support 见证并集）≥ `min_witnesses`（默认 2）。

状态：
- ①②③④成立且 in-system necessity/specificity/chain 的 conflict 见证 =0 → `support`；
- ①②③④成立且 conflict 见证 ≥1 → `mixed`；
- ①②③④不成立且 conflict 见证 ≥1 → `conflict`；
- ①②③④不成立且 conflict =0 → `undetermined`（或无兼容 computed 且存在 failed/no_data → `noncomputable`）。

`driver` 专用 gaps（状态为 `undetermined`/`noncomputable` 时，按下列分支；`support/conflict/mixed` 不加专用 gap）：
- 无证据记录 → 仅 `no_evidence`（及 entity_is_de 等全局 gap）；
- 只有 `not_tested`/`not_applicable` 兼容记录 → `not_computed_evidence`；
- 只有 `failed`/`no_data` 兼容记录 → `only_failed_or_no_data` 且状态 `noncomputable`；
- 有 in-system computed 兼容记录：
  - necessity support 见证 =0 → `necessity_not_established`；
  - necessity ≥1 但 specificity/chain support =0 → `upstreamness_not_established`；
  - 上述均有但并集见证 < `min_witnesses` → `insufficient_independent_witnesses`；
- 无 in-system computed 兼容记录但只有 foreign/unknown 兼容记录 → 分别 `foreign_system_evidence` / `unknown_system_evidence`；
- 只有不兼容 computed 记录（context/binding/curated 等）→ `wrong_evidence_kind` + `necessity_not_established`；
- `entity_is_de=TRUE` 始终加 `entity_is_de`（即使 `support`）。
- `binding`/`curated_target`/context 永不进入 driver 的 support/conflict 计数。

说明：旧 `pathway_evidence()` 的结论句本就拒绝把 A 级扰动称作驱动者；新系统把它编码为状态机规则，
使"necessity 支持"与"driver 支持"成为两个可分别检验的状态，而不是靠文字免责声明。

## 5. 生成器与适配器

### 5.1 生成器（两层接口）
**层 A：profile 级排名函数（P4 评价对象）**
`claim_score_activity(signed, network, top = 50L, min_targets = 5L,
 rank_by = c("score","abs"), keep_self_targets = FALSE)`
- 输入：命名数值向量 `signed`（基因→log2FC）；`network` data.frame(source, target, weight 可选)。
- 输出 data.frame：`rank, entity, score, r, direction, n_targets, share`；
  语义与旧 `mechanism_discover()` 的 ULM 口径对齐（去自环、去重、冲突 weight 报错、目标覆盖披露）；
  **独立实现，不调用旧 `mechanism_discover()`**。P4 用 `top = length(unique(network$source))`。
**层 B：claim 级生成器（接受 `claimProgramSet`）**
1. `claim_generate_activity(programs, signed, network, top = 50L, max_claims = 5000L,
   de_genes = NULL, ...)`：
   调 `claim_score_activity()` 得 profile 候选后，把每个候选**绑定到调用者显式提供的 `programs` 的每个 program_id**
   （生成器是 profile 级打分，不能自行决定 program；调用者若要 program 特异打分用 collection 或自定义生成器）。
   保护：若 `nrow(programs) * top > max_claims` 报错并要求缩小 programs/top；provenance 明写
   `"profile-level score copied to every supplied program (not program-specific)"`；不得静默展开成全量。
   返回候选行：`entity, program_id, claim_type="driver", polarity`（direction activates/represses 映射），
   `score` 及 provenance（rank/r/n_targets/share）。`entity_is_de = canonical(entity) %in% canonical(de_genes)`；
   `de_genes = NULL` 时为 FALSE（不得用 `names(signed)` 代替 DE 集合）。
2. `claim_generate_collection(programs, sets, signed = NULL, universe = NULL,
   alpha = 0.05, min_size = 5L, de_genes = NULL, ...)`：
   `sets` 为 data.frame（至少 `entity`, `gene`；可选 `set_id`；一行一个 entity-target 对）。
   对每个 program × entity 做超几何 ORA（program 成员 vs entity 靶集；背景大小 = `length(universe)`；
   `universe` 缺省时取 `names(signed)`，再缺省取所有 set 基因∪program 成员并在 provenance 说明）。
   BH 校正（在 entity × program 检验内）；保留 padj ≤ alpha 且集合大小 ≥ min_size 的候选；
   `claim_type="driver"`；`polarity`：`signed` 存在时按 program 成员平均 signed 符号（>0 activates, <0 represses,
   否则 unknown），否则由 `programs$direction`（up→activates/down→represses/其他 unknown）。
   `entity_is_de = canonical(entity) %in% canonical(de_genes)`，`de_genes=NULL` 时为 FALSE。
   返回行含 `entity, program_id, claim_type, polarity, score=-log10(padj), padj, p_value` 等 provenance。
3. 调用者自带生成器：
   - 数据表（需 `entity, program_id, claim_type, polarity` 列），或
   - 函数 `function(programs, question) -> data.frame`（上述列 + 可选 score/generator 列），
   在 `claim_candidates()` 里被调用。

`claim_candidates(generators, programs = NULL, question = NULL, de_genes = NULL, ...)`：
- generators 为**具名 list**；元素是上述表或函数；逐个取输出并 bind，赋 `generator` 名（list 列）；
- 校验 `program_id`（若 programs 非空须存在；否则报错）；校验 claim_type/polarity 词表；
- 应用 `question$aliases` 把 entity 归一为 canonical（保存原值在 provenance）；
- `entity_is_de`：生成行未给时，若 `de_genes` 非空则 `canonical(entity) %in% canonical(de_genes)`，否则 FALSE；
  **不得**把"出现在 signed 名字里"当作 DE（signed 是完整测量向量，几乎所有基因都在其中）；`de_genes` 是调用者按自己的 DE 阈值给出的差异基因集合；
- 去重键 `(question$id/contrast, claim_type, canonical entity, program_id, polarity, system fields)`：
  同键（含极性）合并 `generator`/`provenance` 列表与最大 |score|；相反极性是不同 claim，保留两行、claim_id 不同；生成 `claim_id`（稳定非随机）；
- 稳定排序（entity, program_id, claim_type, polarity）；返回 `claimSet`。
- **不做**任何阈值筛选/裁决；`claim_id` 唯一性校验在 `claim_adjudicate()`。

### 5.2 适配器（`claim_collect`）
- `claim_adapter(name, fun, evidence_kind, method = NULL)`：声明式适配器对象。
  `fun(entity, program_members, question, program_id, ...) -> data.frame`（claimEvidence 列契约；
  至少含 entity, program_id, evidence_kind, source, status；其余可有默认）。
- `claim_collect(claims, programs, question, adapters = list(), ...)`：
  对每个 claim × 每个适配器调用；适配器抛错时**生成一条失败证据行**并继续：
  `entity=claim$entity, program_id=claim$program_id, evidence_kind=适配器声明的 evidence_kind,
   source=适配器 name, dataset=NA, witness_id=paste0("failed:", name, ":", claim$claim_id),
   witness_derived=TRUE, lineage=NA, method=适配器 method,
   species/cell_line/tissue/condition 复制 question 对应字段, effect="unknown",
   effect_size=NA, p_value=NA, significant=NA, notes=conditionMessage(error),
   provenance=列表/字符串含 error 与调用参数, status="failed"`；
  全部结果 bind 后经 `claim_evidence()` 规范化返回 `claimEvidence`。
- `claim_adapter_table(ledger)`：从已有 `claimEvidence` 按 (entity canonical, program_id) 过滤的适配器，
  用于组合离线/外部账本。
- 外部源（ToolUniverse/MCP 等）不在 v0；后续按同一契约接入，失败行规则不变。

## 6. API 与输入契约

导出函数（拟）：
- `claim_question(contrast = NULL, id = NULL, species = NA_character_, cell_line = NA_character_,
   tissue = NA_character_, condition = NA_character_, aliases = NULL, note = NULL)` → `claimQuestion`
- `claim_programs(x, signed = NULL, ...)` → `claimProgramSet`
- `claim_score_activity(signed, network, top = 50L, min_targets = 5L,
   rank_by = c("score","abs"), keep_self_targets = FALSE)` → data.frame（profile 排名）
- `claim_generate_activity(programs, signed, network, top = 50L, max_claims = 5000L,
   de_genes = NULL, ...)` → data.frame（claim 行）
- `claim_generate_collection(programs, sets, signed = NULL, universe = NULL,
   alpha = 0.05, min_size = 5L, de_genes = NULL, ...)` → data.frame（claim 行）
- `claim_candidates(generators, programs = NULL, question = NULL, de_genes = NULL, ...)` → `claimSet`
- `claim_evidence(x, ...)` → `claimEvidence`（校验/派生：evidence_id、witness_id/witness_derived、
  effect 默认 unknown、significant/effect_size/p_value 默认 NA、level 按 kind 派生、status 校验）
- `claim_adapter(name, fun, evidence_kind, method = NULL)`；`claim_adapter_table(ledger)`
- `claim_collect(claims, programs, question, adapters = list(), ...)` → `claimEvidence`
- `claim_adjudicate(claims, evidence, question = NULL, programs = NULL,
   min_witnesses = 2L, aliases = NULL)` → `claimAdjudication`
- `claim_next_tests(adj)` → data.frame
- `claim_report(adj)` → `claimReport`（含 question, claims, states, evidence_summary, gaps, next_tests, provenance；
  契约：`states = adj$states`、`claims = adj$claims`、`gaps = data.frame(claim_id, gaps)` 与 states 一致、
  `next_tests = claim_next_tests(adj)`、`evidence_summary` 为 data.frame(status, n) 含全部 5 种 status 且 n 与账本一致、
  `provenance` 非空且重复调用一致、`adj$evidence` 必须是 data.frame）
- `claim_evaluate(programs, claims = NULL, evidence = NULL, adapters = list(),
   question = NULL, generators = NULL, ...)` 便利全流程
- S3：`print.claimQuestion/claimProgramSet/claimSet/claimEvidence/claimAdjudication/claimReport`

关键规则：
- **别名**：实体规范标准为 HGNC symbol（人类）；`aliases` 为命名字符向量 alias→canonical，键匹配前
  `toupper(trimws())`；匹配时同时归一 claim.entity 与 evidence.entity（保留原始 entity 列，另存
  `entity_canonical` 于状态输出可选）。alias 合并优先级：`claim_adjudicate(aliases=)` 覆盖 `question$aliases`；
  **不自动复用** 旧 `mechanism_alias_regulator()`（它把 EPAS1 归到 HIF2A，与 HGNC 方向相反）。
- `claim_adjudicate(programs = NULL)` 不校验 program；若提供 programs，claim 的 program_id 必须在其中否则报错；
  证据中未被任何 claim 引用的行保留在账本中，不计入任何状态（报告 `unused_evidence` 数）。
- 输入 claims 可为 data.frame；缺 claim_id 时按 §3.3 生成；重复 claim_id 报错；
  同一 entity/program 的不同 claim_type 允许；claim_type 词表外/极性词表外报错。
- `min_witnesses` 必须为 ≥1 整数，0 或负值报错。
- `claim_next_tests(adj)` 列：`claim_id, entity, claim_type, program_id, priority, test,
  intervention, system, readout, expected_if_true, expected_if_false, rationale`；
  每个 state 行至少 1 行，所有必需列为非 NA 非空字符串（无系统信息时 `system` 填 `"unspecified"`）；
  `expected_if_true` 与 `expected_if_false` 必须非空且不同；priority ∈ {high, medium, low}；
  文本填入 entity/program/polarity/system 信息；若该 claim 有 gaps，则**每个 gap token** 必须至少出现在
  该 claim 某一行 next_test 的 `test` 或 `rationale` 文本中（字面匹配，供评估脚本核对）。
- `claim_report(adj)` 必须包含所有 claims 的 state、gaps、support/conflict 见证/种类、next_tests 覆盖、
  证据状态计数（computed/failed/no_data/not_tested/not_applicable）与 provenance；
  LLM 不在本函数内；叙述可由调用者另行生成且不得添加结构里没有的 claim。

## 7. 实现顺序（评价先于实现）

本轮（实现前，已/待冻结）：
- [evaluation-spec.md](evaluation-spec.md) v2 + `fixtures/`（34 trap cases、downstream 30、freeze manifest）；
- 评估脚本 `dev_docs/mechanism-claims/eval/run-eval.R`（实现前写好并纳入 freeze manifest）；
- 独立审核 v1（[review-v1.md](review-v1.md)）+ 修订 v2；**复审通过后**才进入实现。

实现阶段：
- **W1** 核心对象/校验/S3 print（Question, ProgramSet, ClaimSet, Evidence, 派生规则）。
- **W2** 系统匹配、见证折叠、指纹（stable hash）。
- **W3** 裁决状态机（单一类型 + driver；精确 gaps；support/conflict 见证与 kinds）。
- **W4** next_tests + claim_report（结构完整性）。
- **W5** 生成器：claim_score_activity、claim_generate_activity、claim_generate_collection、claim_candidates。
- **W6** 适配器与 claim_collect（失败行 schema、table adapter）。
- **W7** 新测试文件（覆盖 34 trap + downstream + 生成器/适配器/报告）；旧机制测试不改动并回归。
- **W8** 按 evaluation-spec 运行冻结 fixtures 与 17-profile 语料；产出 `eval-report.md`；
  通过全部主门槛后才另提合并/取代旧实现方案；未通过则留在实验分支，按 AMENDMENTS 流程修订后完整重跑。

## 8. 风险与开放问题

- 严格 driver 规则会让许多真实案例是 `undetermined`；这是有意的诚实，gaps + next_test 必须同视图呈现。
- P2 是**旧 A 级标签的类型化降级检查**，不是对 GPSAdb 原始统计或旧 `pathway_evidence()` 结论的重新验证；
  旧实现的 statement 本来就不把 A 级当 driver。不能用它证明"生物学准确率优于旧实现"。
- 34 个 trap cases 是作者按规格写的语义测试，不是独立生物学真值；靠复审、真实语料端点与隔离约定缓解。
- 17-profile 语料（重复研究/驱动、16/17 激活型）只作候选召回非劣守卫；expected_label 是声明驱动者。
- v0 不承诺修复 LLM/EPAS1 召回、文献/网络路径/外部 ToolUniverse 适配；列为 future。
- P5 replay 行是旧实现 selected-row 结果（过滤后覆盖有限、单方向），只作构造一致性诊断。
- `chain` v0 只支持净极性证据，不支持逐边结构。
- 若后续加入外部证据源，必须走同一 ledger/witness/系统契约并另行预注册评价；不得改变已冻结规则解释。


## 9. v3 修订记录（独立审核 v2 后）

- 修正 §3.4 `wrong_evidence_kind` 触发条件为"存在不兼容 computed 记录时产生"（消除与 §4.3/fixtures 的矛盾）。
- `claim_id`/去重键加入 `polarity`；相反极性保留为两条 claim。
- `entity_is_de` 改由调用者 `de_genes` 显式给出（默认 FALSE），不得用 `names(signed)` 充当 DE。
- `claim_generate_activity()` 增加 `max_claims` 护栏与 profile-level score copied provenance 声明。
- `claim_next_tests()` 的 gap 覆盖要求统一为：每个 gap token 字面出现在该 claim 某行 `test`/`rationale`；
  `system` 无信息时填 `"unspecified"`；priority 仅 high/medium/low。
- `claim_evidence()`：`evidence_id`/`level`/`witness_derived` 为 NA 或缺省时派生；数值列接受 NA_real_、
  逻辑列接受 NA（评估脚本显式构造类型，不传全 NULL 列）。
- 评估 runner 同步补强：FROZEN.sha256 自锚校验、导出+roxygen 文档检查、git diff fail-closed、
  完整状态/指纹确定性、next_tests/report 逐字段核对、P5 claim_id/条件作用域修复、旧 adjudicate head-to-head 分 case。
- trap cases 增至 36（补 `no_data_only`、`not_applicable_only`）。
