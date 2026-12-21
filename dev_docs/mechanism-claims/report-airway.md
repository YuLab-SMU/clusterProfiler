# 以 airway（地塞米松）为例：现在的做法与全过程

日期：2026-12-21。分支 `mechanism-claims-redesign`。
数据：`adjudicate-interpret/data/airway_de_table.tsv`（气道平滑肌 + 地塞米松 vs control 的 DE 表）。
真值（文献报告的驱动者）：**NR3C1 / GR**（糖皮质激素受体）。
配套图：`figure/mechanism-claims-cases.png` 第 2 页（airway）。
本文所有数字由 `dev_docs/mechanism-claims/report-airway-numbers.R` 现算，可复跑。

---

## 0. 一句话结论

这套流程对 airway 给出的结论是：**NR3C1 的"必要性"成立（5/5 个程序、2 个独立实验），
但它不是被判定为 driver，而是 `undetermined`，缺口写得很具体：`upstreamness_not_established`
（缺 specificity/chain 证据）**，并附一条可执行的判别实验。
也就是说：**排序会告诉你"谁最像"，状态机告诉你"现在还不能说它是"。**

---

## 1. 输入与口径

| 项 | 值 |
|---|---|
| 背景基因（universe） | 34,436 |
| DE 基因（padj < 0.05 且 \|log2FC\| ≥ 1） | **893**（↑475 / ↓418） |
| 传给活性打分的向量 | 全部 34,436 个测量基因的 log2FC（**不是**只取 893 个 DE） |
| 系统字段 | claims 只限定 `species = Homo sapiens`（原因见 §7） |

一个容易写错、也曾经写错的点：**活性打分必须用全测量向量**。用 DE 子集算相关，
NR3C1 会掉到 rank 9（我第一次就是这样，已修正）；用全向量时它回到 **rank 1、score 4.200**，
与旧实现 `mechanism_discover()` 的 4.195 一致（差异来自网络子集与自环处理）。

---

## 2. 全过程（六步，每步都可单独调用）

### 第 1 步：把富集结果变成"程序"（不重跑用户的富集）

```r
ego     <- enrichGO(de$gene, OrgDb = org.Hs.eg.db, keyType = "SYMBOL",
                    ont = "BP", universe = universe,
                    pvalueCutoff = 0.05, qvalueCutoff = 0.2)
ego_red <- reduce_redundancy(ego, threshold = 0.5)
progs   <- claim_programs(ego_red, signed = signed)   # 86 行
```

实测：**305 个 BP term → 去冗余后 86 个程序**（enrich 34.8 s，reduce 12.6 s）。
`claim_programs()` 只加三样东西，不动用户的阈值与 p 值：

- `direction`：成员在全向量上的多数方向（up / down / mixed）；
- `support_fraction = n_input / n_members`：这条程序被输入覆盖了多少；
- `leading_edge`：方向一致成员按 \|log2FC\| 排序。

本例画图用的前 5 条程序：

| program | term | 方向 | 成员支持 | padj |
|---|---|---|---|---|
| GO:0007411 | axon guidance | ↓ down | 28/182 (0.154) | 7.9e-06 |
| GO:0030198 | extracellular matrix organization | ↑ up | 35/269 (0.130) | 7.9e-06 |
| GO:0032970 | regulation of actin filament-based process | ↑ up | 42/368 (0.114) | 9.1e-06 |
| GO:0008015 | blood circulation | ↓ down | 48/470 (0.102) | 2.5e-05 |
| GO:0007015 | actin filament organization | ↑ up | 42/437 (0.096) | 0.0006 |

注意 `support_fraction` 都在 0.10–0.15：**这些程序都是"少数成员被改变"的通路**，
后面判断"这条通路由谁驱动"时必须带着这个比例读，不能只看 padj。

### 第 2 步：生成候选（生成器只提假设，不下结论）

```r
g_act <- claim_generate_activity(progs, signed, net, top = 10, de_genes = de$gene)
g_col <- claim_generate_collection(progs, tft_sub, signed = signed,
                                   universe = universe, alpha = 0.05, min_size = 5)
g_sup <- <旧 GPSAdb A 级标签，作为"调用方候选">
cand  <- claim_candidates(list(activity = g_act, necessity = g_nec,
                               collection = g_col, supplied = g_sup),
                          programs = progs, question = q, de_genes = de$gene)
```

实测规模：活性 50 行（10/program × 5 program）、调用方候选 35 行（7 个旧 A 级候选 × 5）、
集合生成器 3 行 → 合并去重后 **162 条 claim（82 条 driver + 80 条 necessity）**。

三条设计细节：

- **每个 claim 都带 `claim_type`**：同一对 (实体, 程序) 上"它可能是驱动者"（driver）与
  "扰动它会动这个程序"（necessity）是**两条独立主张**，不是一条主张的两种说法。
- **`entity_is_de`**：本例 7 个旧候选都**不在** DE 里（`DE: no`），这是好事——真值若本身是
  差异基因，才有下游/反馈风险（mcf7_esr1 的 ESR1 就是反例）。
- **极性来自生成器**：集合生成器对 down 程序会给 `represses`。这条极性只是"程序方向"的推断，
  **不是测量**，后面 §5 会看到它带来一条需要解释的 conflict。

### 第 3 步：证据装配（两种证据，两个见证）

```r
ev <- claim_evidence(rbind(legacy_rows, knocktf_rows))
```

| 证据 | 类型 | 见证 (witness_id) | 行数 |
|---|---|---|---|
| 43 实验的候选级 A 标签 | `perturb_necessity` | `gpsadb:airway:<candidate>` | 35（7 实体 × 5 程序） |
| KnockTF 的 NR3C1 靶集合 | `perturb_necessity` | `knocktf:NR3C1` | 5 |

KnockTF 这条是**独立实验**：NR3C1 扰动靶集合 21 个基因，落在 universe 内 15 个，
与 893 个 DE 重叠 4 个，超几何 **p = 4.88e-4**。它和 GPSAdb 标签来自不同数据库、不同实验，
所以在 NR3C1 上是**两个独立见证**（`support_witnesses = 2`）。

账本状态：**computed 40 行，failed / no_data / not_tested / not_applicable 都是 0**。
这一点必须显示出来——"没有失败"和"没有查"在这套账本里是两种不同的东西。

### 第 4 步：裁决（状态机，不做综合分）

```r
adj <- claim_adjudicate(cand, ev, question = q, programs = progs, min_witnesses = 2)
```

实测 162 条 claim 的结果：

| claim 类型 | support | conflict | mixed | undetermined | noncomputable |
|---|---|---|---|---|---|
| necessity（80） | **35** | 0 | 0 | 45 | 0 |
| driver（82） | **0** | **1** | 0 | 81 | 0 |

拆开看：

- **necessity = support 35**：7 个旧候选 × 5 个程序，每个都被两个见证支持（GPSAdb + KnockTF）。
  这是一个真实的、可复现的陈述："扰动这些因子，会让这 5 个程序移动。"
- **driver = support 0**：一条都没有。原因是 driver 的触发条件 ①–④里，③（specificity 或 chain）
  在本例没有任何证据。缺什么就写什么：`upstreamness_not_established`。
- **driver = undetermined 81**：其中 7 个实体 × 5 程序里，4 个程序是 `undetermined`，
  1 个程序是 `conflict`（见 §5）。

### 第 5 步：输出（每条主张都带下一步）

```r
claim_report(adj)        # states + gaps + evidence_summary + next_tests + provenance
claim_next_tests(adj)    # 每个 state 行至少一条结构化实验
```

NR3C1 的 next test（原文）：

> **test**：establish upstream specificity of NR3C1 for GO:0007015 in species=Homo sapiens
> **intervention**：epistasis/rescue or isoform-specific perturbation of NR3C1
> **readout**：GO:0007015 program response with and without rescue of NR3C1
> **成立**：perturbing NR3C1 changes the program in the activates direction
> **不成立**：no consistent activates change in the program after perturbing NR3C1
> **rationale**：state=undetermined; gaps: upstreamness_not_established; claim_type=driver

### 第 6 步：可复现

`claim_adjudicate()` 返回的 `provenance$evidence_sha` 只对"账本 + claims + 参数 + 别名"取指纹，
不含时间、与行序无关：同一份证据两次运行哈希相同，改一个 p 值就不同。
本例总墙钟 **49 s**（enrich 35 + reduce 13 + 其余 < 2 s）。

---

## 3. 读这个结果：三件事

1. **排序不是判决。** 本例 NR3C1 活性 rank 1（score 4.200），看起来"一眼就对"；
   但在 17 个真值 profile 的冻结语料里，rank 1 只命中 6/17，rank 10 内 13/17。
   所以 rank 只能当**候选顺序**，不能当结论——这就是为什么它必须先变成 claim、再被裁决。
2. **necessity ≠ driver。** 35 条 necessity support 全部成立，同时 0 条 driver support。
   旧实现把"扰动会动"当成核验通过（候选级 A 标签），从这一步开始就把二者混为一谈；
   新实现让它们成为两个可分别检验的状态。
3. **缺口是可执行的。** `upstreamness_not_established` 不是一句道歉，它对应一条具体实验：
   在 airway 平滑肌细胞里做 NR3C1 的 epistasis/rescue 或 isoform 特异扰动。

---

## 4. 一条必须诚实报告的 conflict

裁决里有 **1 条 conflict**：

| claim | 实体 | 程序 | 极性 | 见证 |
|---|---|---|---|---|
| driver | NR3C1 | GO:0007411（axon guidance，↓） | **represses** | 2 个反对 |

原因链：集合生成器看到 GO:0007411 是 down，给出 `polarity = represses` 的候选；
而两条证据（GPSAdb 标签、KnockTF）里我们填的 `effect = activates`，于是判为反对。

**这条 conflict 不能解释成生物学反证**，它暴露的是我们证据格式的一个真实缺陷：

- 旧实验的 GPSAdb 标签**没有保存方向**（43 实验只留了候选名与 A/B/C），我们只能用占位方向；
- KnockTF 的靶集合也只有"受影响基因"，没有"往哪边变"。

因此正确做法不是改判据，而是**要求证据适配器提供测量得到的方向**（旧链里 GPSAdb 的
sign test 本来就有，只是没进冻结产物）。在拿到方向之前，这条 conflict 应读作
"极性未测"，这也提示一个待办：给 `claim_evidence()` 增加"方向缺失"的显式表达，
避免占位值制造伪冲突。这一条已记入改进项，不改本轮任何门槛。

---

## 5. 与旧链在同一个 case 上的对比

| | 旧链（`p6_discover_verify.tsv`，其自身 discover+verify） | 新链（本文） |
|---|---|---|
| NR3C1 排名 | rank 1，score 4.195 | rank 1，score 4.200 |
| NR3C1 的核验标签 | verdict **B**（A0 / B3 / C5）→ "pass" | necessity **support**（2 见证） |
| 同 case 的其它 pass | CRX(C)、PGR(C)、CEBPA(B)、SON(B) 也在 top5 | 它们只有 activity 分数，**没有证据 → `no_evidence`** |
| 最终结论 | "通过核验"（一个词，无法区分必要性与上游性） | driver `undetermined` + gap + next test |
| 全语料的 pass 精度 | 37 个 pass 中 7 个真值 = **0.189** | driver support 0，缺口明示 |

关键差别不在排序（两者一样），而在**同一个"pass"标签被拆成了三种可读状态**：
有证据但不定方向（undetermined）、有反向证据（conflict）、从来没查过（no_evidence）。
旧链无法表达这三种，只能给一个 B。

---

## 6. 本例的局限（读数前必须知道）

1. **程序只画了 5 条**（按 padj 取前 5），完整 86 条；裁决本身跑的是这 5 条。
2. **claims 只限定到 species**：离线证据没有 cell-line 身份，若把 claim 限定到"airway smooth muscle"，
   所有证据都会变成 `unknown system` 而无法计数。cell line 只写在 next test 里。
3. **legacy-A 是候选级标签**：没有 program 级统计量，按程序复制并注明
   `replicated across programs`；它不等于"这个程序被这个因子调控"的测量。
4. **KnockTF 是靶集合不是程序级响应**：它只说明"扰动 NR3C1 会改变哪些基因"，
   与"程序整体移动"不是同一粒度的测量。
5. **无 specificity/chain 通道**：这就是 driver 恒为 0 的原因；GTRD/ChIP 类 binding 通道在
   本语料覆盖 0/4 真值（P7 实测），所以补 binding 也不解决问题——需要因果干预数据。

---

## 7. 复跑

```bash
cd clusterProfiler
R_LIBS_USER=~/Rlib Rscript dev_docs/mechanism-claims/report-airway-numbers.R   # 本文全部数字
R_LIBS_USER=~/Rlib Rscript dev_docs/mechanism-claims/figure/case_data.R         # 4 个 case 的图数据
python3 dev_docs/mechanism-claims/figure/make_case_diagrams.py                  # 重画 4 页
```

产物：

- 本文数字：`report-airway-numbers.R` 的标准输出；
- 图：`figure/mechanism-claims-cases.{drawio,png,svg}`（第 2 页）；
- 状态机全貌：`figure/mechanism-claims-method.{drawio,png,svg}`；
- 门槛与冻结：`evaluation-spec.md`、`eval-report.md`。

---

## 8. 裁决之后的 LLM 渲染（narrative 层）

裁决完成后，`claim_render_prompt()` 把**状态表**（每行：claim_id / 类型 / 实体→程序 / 极性 /
状态 / 见证数 / gaps / entity_is_de）连同证据计数与 next tests 打包成 grounded prompt；
模型只允许改写这份表，回答必须是 JSON：

```json
{"headline": "...", "paragraphs": [{"text": "...", "claims": ["clm-..."]}], "limitations": ["..."]}
```

模型调用**不在包内**（`R/claim_render.R` 只做 prompt 与校验，保持离线内核），
由 `dev_docs/mechanism-claims/render-airway.R` 调用 deepseek-flash。

### grounding 校验（`claim_validate_narrative()`）

| 检查 | 规则 |
|---|---|
| 引用存在 | 每个 `claim_id` 必须在裁决表里 |
| 不越界 | 引用必须在本次送入模型的 scope 内 |
| 不升级 | 引用非 support 的 claim，同段必须出现它的状态词或第一个 gap |
| 不隐瞒 | scope 内任何 `conflict` / `mixed` 的 claim 必须被提到 |
| 不断言 | 每段至少一个引用；空引用即失败 |

失败时脚本自动重试一次（附失败原因 + “只允许用状态表里的 id”），
仍失败则写出 **FAIL** 的 narrative，而不是假装通过。

### airway 实例的渲染结果

`narrative-airway.md`（本次 PASS，prompt 5,168 tokens / completion 3,682 tokens）摘要：

> **候选结论：NR3C1 必要性获支持，但驱动性与冲突并存，其余因子证据空缺**
>
> NR3C1 对五个 GO 程序的 necessity 状态均为 support（2/0），但这只支持必要性，不提供上游因果关系。
> NR3C1 的 driver 条目在三个程序上为 undetermined，首个 gap 为 `upstreamness_not_established`；
> 其中 GO:0007411 另有相反极性条目 `clm-6455fe5c07a6f8d422ee`，state=conflict，不可用平均值掩盖。
> CEBPA、CRX、PGR、SON 的代表性 driver 与 necessity 条目均为 undetermined，首个 gap 为 `no_evidence`。

值得注意的三点：

1. 它**自己写出了**“necessity 支持不能外推为上游因果”，没有把 35 条 support 说成机制；
2. 它**主动点名**了那条 conflict（并说明不能用平均掩盖），这是校验强制要求；
3. 它的每一句都能回到 claim_id，报告里附了逐段校验表与完整的 51 行状态表。

### 这一层的边界

- LLM **不参与裁决**，也不重新排序；它只写“账本允许的句子”。
- 状态词、gap 词是**逐字**进入文本的（校验按字符串比对），所以下游机器可再解析。
- 账本里 `gaps` 为空显示为 `-`；文本中“首个 gap token 为 -”就是“没有记录 gap”，
  这是格式问题、不是判断问题，后续可在 prompt 里改成“无 gap 记录”。
