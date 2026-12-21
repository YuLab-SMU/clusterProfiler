# 机制解读 benchmark（旧实现 vs claims-first）

运行时间：2026-12-21T00:44:21+0800
环境：R version 4.6.2 (2026-10-29)；clusterProfiler 4.23.1.3

> 探索性 benchmark，不属于冻结评价门槛（见 evaluation-spec.md）。不改变任何合并结论。

## A. 候选召回与速度（17-profile 冻结语料）

| 指标 | 旧 `mechanism_discover()` | 新 `claim_score_activity()` |
|---|---|---|
| hit@1 / hit@5 / hit@10 | 6 / 10 / 13 | 6 / 10 / 13 |
| 可评分池含 expected_label | 17/17 | 17/17 |
| 总分最大绝对差（逐 profile） | - | 0 |
| 排序逐位相同 | - | 17/17 |
| 耗时（17 profile 合计，3 次取最快） | 22.64 s | 22.43 s |

## B. 下游案例 head-to-head（按 case 分别运行）

注意：旧链的 A 级 corroboration 发生在 `evidence_perturbation()` 内部，而不是 `adjudicate()` 的 verdict；把同一批候选喂给旧 `adjudicate()` 只得到一个 source，因此旧 verdict 是 `single_source`（supported=0）。这正说明下游误归属在**表征层**（候选级 A 标签被当成核验通过），不在 adjudicate 的裁决规则里。

| case | 候选 | 旧 supported | 旧 single_source | 新 necessity support | 新 driver support | 新 driver undetermined |
|---|---|---|---|---|---|---|
| hypoxia | 9 | 0 | 9 | 9 | 0 | 9 |
| airway | 7 | 0 | 7 | 7 | 0 | 7 |
| mcf7_esr1 | 2 | 0 | 2 | 2 | 0 | 2 |
| mcf7_foxa1 | 12 | 0 | 12 | 12 | 0 | 12 |

## C. 端到端（4 个真实数据集，离线）

| 数据集 | DE | 程序 | 活性候选 | 集合候选 | 合并候选 | 候选里 DE 占比 | 无证据 support | legacy-A support | 真值在候选 | 真值 driver 状态 | 端到端耗时 (s) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| hypoxia | 403 | 32 | 320 | 33 | 353 | 0 | 0 | 0 | FALSE | NA | 77.19 |
| airway | 893 | 86 | 860 | 3296 | 4152 | 0.009 | 0 | 0 | TRUE | undetermined | 266.39 |
| mcf7_esr1 | 66 | 4 | 40 | 13 | 53 | 0 | 0 | 0 | FALSE | NA | 10.26 |
| mcf7_foxa1 | 273 | 74 | 740 | 103 | 839 | 0.088 | 0 | 0 | FALSE | NA | 104.04 |
注：legacy-A 是候选级合成证据（本地离线，无 GPSAdb 原始统计）；无证据 regime 下 support 应为 0。


## D. 冻结评估复跑（可复现性）

| 项 | 结果 |
|---|---|
| 运行次数 | 2 次（2026-12-21T00:15、00:32） |
| 主门槛 | P1 36/36、P2、P4（6/10/13, pool 17）、P6 全 TRUE；两次均 PASS |
| 墙钟 | 98.35 s（单次，含 8 个旧测试文件 + 36 trap + 30 downstream + 17 profile + P5） |
| 峰值 RSS | ~2.87 GB |
| 确定性 | 同一 fixtures 两次输出一致（P6 内含证据行序反转检查与重复运行比较） |

## E. 读法说明与限制

1. **A 段说明新实现与旧排序在数值上完全等价**（score 最大绝对差 0，17/17 排序逐位相同）。
   这既是回归守卫，也说明新东西的价值**不在排序算法**，而在类型化主张、见证独立性与系统边界。
   速度基本持平（22.6 s vs 22.4 s，17 profile × 3 次）。
2. **B 段说明下游误归属是表征层问题**：旧 `adjudicate()` 对同一批候选同样拒绝 `supported`（全部
   `single_source`）。旧链真正的风险在于 `evidence_perturbation()` 的候选级 A 标签被当成"核验通过"。
   新实现把 necessity 与 driver 拆成两个状态：necessity 30/30 保留，driver 0/30 支持。
3. **C 段真值在候选里的覆盖率只有 1/4**，原因是生成层的覆盖上限，不是裁决层：
   C3:TFT 缺 `EPAS1`（缺氧）、`ER_Q6` 是 motif 家族而非 `ESR1`；活性生成器按 top10/program 截断时
   `ESR1`（rank 639）、`FOXA1` 落在池外。这与 `dev_docs/mechanism-accuracy.md` 记录的
   "TF collection is the binding constraint" 一致；v0 不承诺修复生成覆盖（LLM/文献/网络路径生成器列为 future）。
4. C 段的 legacy-A 证据是离线合成的候选级标签（无 GPSAdb 原始统计），只用于展示"仅 necessity 不构成 driver"。
5. airway 的集合候选膨胀到 3296 是 C3:TFT 在 893 个 DE 基因、alpha=0.05 下的真实规模；合并后 4152 条
   claim 的裁决耗时仍在秒级（见 benchmark-results.tsv 的分段耗时）。
6. 本 benchmark 是**探索性**的，不属于 `evaluation-spec.md` 的冻结门槛，不改变合并结论。
