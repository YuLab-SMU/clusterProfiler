# 机制解读 benchmark v2：假说空间、判别力、独立性、信息量、成本

运行时间：2026-12-21T08:28:58+0800
环境：R version 4.6.2 (2026-10-29)

> 探索性；不属于 evaluation-spec.md 冻结门槛。

## S1 假说空间与真值保留（17 profile，C3:TFT 集合生成器）

| k | 旧池均值 | 新池均值 | 真值在旧池 | 真值在新池 | 仅集合可及的真值 |
|---|---|---|---|---|---|
| 5 | 5 | 22.2 | 10/17 | 11/17 | 1/17 |
| 10 | 10 | 27.2 | 13/17 | 14/17 | 1/17 |
| 20 | 20 | 37.2 | 14/17 | 15/17 | 1/17 |

### k=10 时被旧池漏掉、由集合生成器找回的真值

| profile | truth | 旧排名 | 旧池 | 新池 | 集合命中 |
|---|---|---|---|---|---|
| 3 MCF-7 ESR1 敲除 | ESR1 | 639 | FALSE | FALSE | FALSE |
| 6 GSE275316 舒拉芬 | NFE2L2 | 20 | FALSE | FALSE | FALSE |
| 9 GSE348245 IL-6 | STAT3 | 247 | FALSE | FALSE | FALSE |
| 10 GSE315572 骨化三醇 | VDR | 151 | FALSE | TRUE | TRUE |

## S2 上游/下游判别（30 个旧 A 级候选）

- 旧链对 30 个候选只给一个 A 标签，没有上游/下游标记：可分离真值 **0/4**
- 新链的 `entity_is_de` 标记：26/30 被标为下游基因；真值中被标 1/4（ESR1 本身是 DE），未被标 3/4
- 「未被标 DE」这个粗筛的池子 = 4 个候选，其中真值 3 个 → 精度 0.75；不筛的基线精度 0.133

## S3 见证独立性（同一实验经两个 source 报告）

- 旧 `adjudicate()`：20/20 supported，平均 n_sources=2（只对 perturbagen/biotrigger 做 dataset 去重）
- 新：driver support 0/20，平均 support_witnesses=1（同一实验折叠为 1 个见证，达不到 min_witnesses=2）
- 新：binding claim support 20/20，平均 support_witnesses=1（正确记为 1 个见证，而不是 2 个 source）

## S4 每条假说的信息量

- 30 个候选 × 2 类 claim = 60 条 claim；60 条带结构化 gaps；60 条可执行 next test；2 种不同 gap
- 旧链：每条 regulator 一个 verdict，无 gap 词表、无结构化 next test
- 失败与缺失可分：同一 claim 的 `failed` 记录 → `noncomputable` / `only_failed_or_no_data`；无记录 → `undetermined` / `no_evidence`

## S5 成本

- 30 候选裁决：旧 0.032 s；新 0.096 s
- 4152 条 claim 裁决：5.127 s；再加 next tests：9.159 s

## S6 诚实的反面：driver 召回

- 只有 necessity 证据时，新实现的 driver support = 0/17；旧链对真值候选的 A/B 级“通过” = 7/17。
- 这是设计的代价而非缺陷：necessity 只说明“扰动它会动”，不说明它是上游。
  新实现把这条旧链用文字免责声明表达的限制，变成了可检验的状态与 gap。

## 读法

1. S1：新框架在最开始保留**更多**具名假说（集合生成器不看排序截断），并在 4 个旧排序漏掉的真值上
   找回 1 个（见上表）；其余仍受 C3:TFT 覆盖限制。
2. S2：在同一份证据上，新实现能区分“上游候选”与“下游 DE 基因”，旧链完全不能；
   但 `entity_is_de` 只是必要条件（ESR1 反例），所以 driver 仍要求 specificity/chain。
3. S3：旧的独立性只在两个硬编码 source 之间成立；新按见证折叠，跨工具同源不再被重复计数。
4. S4/S5：每条假说多出可执行的下一步与可解释的缺口，裁决成本仍在秒级。
5. S6：召回上的保守是明示的代价；要提升召回，需要补的是 specificity/chain 证据源（future），
   而不是放松 driver 规则。

## S8 旧链 “verification pass” 标签本身的精度（85 候选）

数据：`audit-benchmark-4215/inputs/p6_discover_verify.tsv`（旧链自己的 discover+verify 结果；pass = 判 A 或 B）。

| 指标 | 值 |
|---|---|
| 候选总数 | 85 |
| 旧链 pass（A/B） | 37（A 13 + B 24） |
| 其中真值 | 7 |
| **pass 精度** | **0.189** |
| 真值在 pass 中的比例（对 10 个进榜真值） | 0.70 |

含义：旧链的“通过核验”标签里，**81% 不是真值**。这不是因为 GPSAdb 数据差，而是因为“敲掉它会动这批基因”
对网络邻居普遍成立，pass 标签把相关性与上游性混为一谈。新实现不产出这种 pass 标签，而是：
necessity 支持（可以有）+ driver 未定（因为缺 specificity）+ 明确 gap + next test。

注：10 个进榜真值 / 17 个 profile（另外 7 个真值没进 top-20 候选），因此 0.70 不是全语料召回。

## S9 第二个扰动通道的收益（KnockTF，独立于 GPSAdb）

用本地 KnockTF（75 个 TF 扰动数据集，13 个 TF）为每个真值 TF 构建"扰动受影响基因集合"，
在其自身 profile 的 DE 列表上做超几何检验（与 `claim_adapter_sets()` 同一口径）：

| 通道 | 真值覆盖 | 显著（p≤0.05） |
|---|---|---|
| 旧链 GPSAdb pass（A/B） | 7/17 | 7 |
| KnockTF（独立扰动库） | 16/17 | **8** |
| 两通道并集 | **11/17（65%）** | — |
| 仅 KnockTF 找回、旧链未 pass | — | **4**（MCF-7 ESR1 KO、雌二醇 ESR1、依托泊苷 TP53、PDAC-CAF LPS RELA） |

说明：
- 这是 **necessity 层的覆盖增益**，不是 driver 层的：新实现照旧把 driver 判为 `undetermined`
  （缺 specificity），并在 gaps 里写 `upstreamness_not_established`。
- 接入成本：新增 1 个 adapter（`claim_adapter_sets()`），内核 0 行改动、旧链 0 行改动。
- 该结果与 P7 的预注册判据一致：覆盖增益出现在 necessity 通道，specificity 通道仍然覆盖 0/4 真值，
  因此**不能**声称 driver 召回提升。

## S10 driver 层的通道缺口（P7 预注册端点的结论）

| 通道 | 30 候选覆盖 | 4 真值覆盖 | 显著 |
|---|---|---|---|
| C3:TFT GTRD（ChIP 定义集合，direct_target） | 1/30（仅 NOTCH3） | 0/4 | 0 |
| 30 候选 × GTRD 与 DE 的重叠 | — | — | 0/30 显著 |

预注册判据：真值 specificity 覆盖 ≥3/4 且下游假支持率 ≤25% 才可声称改进。
实测覆盖 0/4 → **判据不成立，结论为"数据受限"**。对照组：下游假支持率 0/26（因为通道本身没有覆盖，
不是规则起了作用）。要提升 driver 识别，需要的是**因果干预**证据（perturb-seq、isoform 特异敲除、
epistasis/rescue），而不是更多 binding 表或更多扰动靶集合。
