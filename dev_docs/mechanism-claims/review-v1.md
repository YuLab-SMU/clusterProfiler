# 独立审核报告（v1，2026-12-20）

审核者：独立子代理 `plan-reviewer`（与方案作者分离，只审文档/fixtures/旧代码，不做实现）。
审核对象：`plan.md` v1、`evaluation-spec.md` v1、`fixtures/*`（初版 23 trap cases）与冻结基线。

## 判定

**REJECT / REDESIGN REQUIRED** — claim-typed 核心模型方向正确，但评价设计（尤其 P2/P4 与通过规则）、生成器/claimSet 契约和冻结机制存在根本性缺口；应先重设计评价与接口，再实现。

## Blocking findings（审核原文要点）

1. **B1 driver 状态机自相矛盾**：§4.4 条件⑤"无 oppose"写进支持触发条件，又与"支持+oppose→mixed"冲突；严格按字面 `driver_mixed` 得 `conflict`，模拟仅 22/23。修复：支持触发只取①–④；无 oppose→support / 有 oppose 且①–④成立→mixed / 仅 oppose→conflict；同步两份文档并补同一 witness 同时 support+oppose 的 case。
2. **B2 P2 不能公平检验下游 DE 误归属**：P2 只合成 necessity 证据，driver=0 由构造保证与 `entity_is_de` 无关；`necessity_retention` 同样由证据构造保证；真值 4 个里 ESR1 本身 DE；旧基线 0.867 是 43 脚本 A 级候选 DE 占比（来自 `evidence_perturbation()`），不是旧 `adjudicate()`/`pathway_evidence()` 在同一 ledger 的最终状态；旧 `pathway_evidence()` 的 statement 已写明 "not evidence that X is the driver"；P2 未定义 claim_id/program_id/system，ATF3 等跨 case 重复会撞 ID；claim 继承 question 的 cell_line 而证据只有 species 会造成 unknown。修复：明确 P2 契约（program_id=case、system 只 species、claim_id 含 case）；增加阳性/阴性对照；同 ledger 与旧实现做 head-to-head 或把 0.867 标为 legacy A-label 并撤回过度表述。
3. **B3 生成器与 claimSet 模型不匹配，P4 union 不可实现**：`claim_generate_activity(signed, network)` 与 `claim_generate_collection(signed, sets, universe)` 不接受 programs，无法绑定 program_id；collection 的 sets（regulator 靶集）≠用户程序；activity 是 profile 级打分不能直接决定每个 program；签名缺 top/min_targets/keep_self_targets/rank_by；P4 写"union 池召回 ≥17/17，若 >17"不可判定（比例不可能 >17/17）；`audit-benchmark-4215/inputs/profiles.rds` 实际只有 label/driver/signed，没有 ego/universe；`entity_is_de` 的 DE 阈值参数未定义。修复：拆两层接口（profile 级排名 + 显式接收 claimProgramSet 的 claim 级生成器）、定义绑定规则与 DE 阈值；P4 只评 profile 级或用明确 programs；重写 union 条款。
4. **B4 预注册缺少可验证锚点，评估器未冻结**：目录未提交、manifest 未提交、runner 不存在；P6 无冻结文件 sha 校验；"实现不得读 fixtures"仅口头。修复：实现前冻结 spec/fixtures/runner 并锚定哈希（提交或外部可信哈希）；runner 纳入 manifest；P6 增加 sha 校验与静态/运行检查；明确答案比较与 gaps 序列化。
5. **B5 通过规则漏掉 P6，P5 无通过标准**：§1 写 P1–P5 全过，但 P6 标为主门槛；P5 报告不设门槛又被"任一失败不通过"覆盖。修复：明确主门槛集合；P5 定义仅报告完整性要求或移出通过计算；同步 plan §7-W8。
6. **B6 实现前必须补全字段/API 契约**：P2/P5 构造字段与默认值；未知 program/entity、重复 claim_id、多 claim 同 entity/program、programs=NULL 规则；not_tested/not_applicable 与 failed/no_data 在 noncomputable 上口径不一；partial_failed 触发未定义；P5 证据 species 未指定; witness_id 缺省派生会使跨源通用 D1 误合并；alias 方向（旧 mechanism_alias_regulator 把 EPAS1→HIF2A，与 P4 期望 NR3C1 相反）；chain 每边极性无法用单值 polarity 表达；gaps 序列化与词汇（`conflict` 不是 gap 词）；report/next_test 精确列与模板。

## Major findings（审核原文要点）

- **M1** trap 覆盖不足：无 `regulatory_prior`、`sufficiency`、独立 `chain`/`specificity`；`partial_failed`、`indeterminate_effect`、`polarity_unspecified` 未出现；`no_data/not_tested/not_applicable`、`no_effect/unknown/mixed`、同 witness 同时 support+oppose、全 NA system、非统计 kind `significant=FALSE`、`min_witnesses=0` 未测。
- **M2** P3 白名单 12/12 核对无误，但是 P1 的冗余子集且不在冻结 fixture（只在 spec 正文）；`necessity_conflict` 是方向用例不是 witness/system；建议存进 frozen fixture、定位为披露子报告。
- **M3** P4 只是非劣性守卫（等于旧基线，可被包装旧 `mechanism_discover()` 通过）；`ego` 描述与文件不符；expected_label 是声明驱动者；建议明确 non-inferiority guard、禁止委托旧函数、修正 schema、可加 EPAS1/tfunion 端点。
- **M4** P5 过滤后仅 154 行/11 profile/50 去重记录/47 claim；所有 padj<0.05 且单方向，期望只有 support/conflict；species 未指定会得 unknown；定位应降级为构造一致性示例，并报告丢失覆盖。
- **M5** v0 对多生成器并集（集合/活性/网络路径/文献/LLM）与 EPAS1 修复的承诺超出实现；LLM/文献/网络路径没有内置 adapter/评估；failed-row schema 未定义；chain 每边极性无法表示。修复：标 future 或加 adapter/端点；定义失败行完整 schema；决定 chain 结构。
- **M6** next_test/claim_report 是核心目标却无任何门槛：无模板/列/内容 gate；report 状态/gaps/provenance 完整性无 gate。

## 23 个 trap case 核对结果

- case_id 与 P3 白名单 12/12 一致；按严格文字（⑤ 纳入支持）22/23，唯一不匹配 `driver_mixed`（期望 mixed，得 conflict）；按一致解释（支持触发①–④、⑤ 只作状态）23/23，state/gaps/witness 数全匹配。`gaps_must_exclude` 允许额外 gap，因此通过不证明 gap 规则完全明确。

## 正面点

- claim_type/polarity/evidence_kind 兼容矩阵、witness 折叠、system 三态、typed status、driver 必须 necessity+上游特异性、`entity_is_de` 风险标记、`next_test` 方向正确，直接针对旧流程真实失败。
- 冻结 manifest 18 文件 sha 与大小核对一致；downstream 30 行=26 DE/4 非 DE，四个 truth 候选行存在；旧 17-profile 指标 6/10/13 与 17/17 可评分属实；无导出命名冲突；v0 预计无需新依赖；限制披露诚实。

## 已核对 / 无法核对

- 已核对：全部指定文档/fixtures/manifest/旧代码条款；23 trap 模拟；P3 白名单；downstream 30/26/4；P4 旧 ranks/metrics；17-profile 网络覆盖；P5 390→154/11/47 统计；`dev_docs/mechanism-claims/` 未跟踪；无 `claim_*` 冲突；8 个旧测试存在。
- 无法核对：无实现，无法验状态机/生成器/runner 实际行为或确定性；未在同 ledger 跑旧 `adjudicate()`/`pathway_evidence()`；未重跑 DESeq2 原 DE 重建；无外部可信冻结时间戳/提交锚点；无生物学外部真值验证。
