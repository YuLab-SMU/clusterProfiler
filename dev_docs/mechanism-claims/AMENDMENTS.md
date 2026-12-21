# AMENDMENTS — 机制解读重构评价规范

## v1 → v2（2026-12-20T23:57+08:00，独立审核 v1 后）

**状态**：尚未有任何实现代码，尚未运行任何针对新实现的评价；本次修订发生在实现开始之前。
**触发**：独立审核 v1（[review-v1.md](review-v1.md)）判定 `REJECT / REDESIGN REQUIRED`，
提出 B1–B6 与 M1–M6。逐条处理如下（工作区文档 `plan.md`、`evaluation-spec.md` 与 fixtures 同步升级为 v2）。

| 审核项 | 处理 |
|---|---|
| B1 driver 状态机矛盾 | 支持触发条件改为只需 ①–④（polarity、necessity support≥1、specificity/chain support≥1、distinct support witnesses≥min_witnesses）；状态规则：①–④成立且无 in-system conflict→support；①–④成立且有 conflict→mixed；不成立且有 conflict→conflict；否则 undetermined/noncomputable。新增 trap `driver_same_witness_support_oppose`（同一 witness 同时 support+oppose→mixed）。 |
| B2 P2 公平性/契约 | 重写 P2：明确它是"旧 A 级候选级标签的类型化降级与 necessity 内容保留"检查；承认旧 `pathway_evidence()` 本就拒绝把 A 级称作 driver，0.867 是旧 A 级候选的 DE 占比（`n_corrob_DE_target`），不是旧最终 verdict；不再宣称"旧实现称它们为 driver"。补齐 P2 的 claim/evidence 完整构造契约（claim_id 含 case、program_id=case、system 仅 species=Homo sapiens、完整字段）；driver 支持可达性由 P1 阳性对照（`driver_full_support`/`driver_by_chain`/`driver_is_de_full_support`）证明；旧 `adjudicate()` 同 ledger 结果列为报告项。 |
| B3 生成器/P4 | 拆分接口为层 A `claim_score_activity()`（profile 级排名，P4 评价对象）与层 B `claim_generate_activity(programs, ...)`/`claim_generate_collection(programs, ...)`（显式接受 `claimProgramSet` 并绑定 program_id）；明确 activity→每 program 展开规则、collection ORA 语义/极性/默认 universe、`entity_is_de` 由 `signed` 成员判定；P4 只评 profile 级排名，删除不可判定的 union>17/17 条款；修正 `audit-benchmark-4215/inputs/profiles.rds` 字段说明（仅 label/driver/signed）；明确 P4 为 non-inferiority guard 并在 P6 禁止调用旧 `mechanism_discover()`。 |
| B4 冻结锚点/评估器 | 实现前新增 `eval/run-eval.R` 并冻结进 manifest；manifest 覆盖 plan/spec/review/AMENDMENTS/fixtures/runner/旧基线；P6 增加对 manifest 所列文件的 sha256/字节校验；新增静态扫描禁止 `R/claim_*.R` 调用旧机制函数或读取 fixtures/eval 路径；记录 manifest 自身 sha256 于 spec 末尾与答复（未提交时仍可由脚本校验各文件哈希；若用户提交则 commit 进一步锚定）。 |
| B5 通过规则 | §1 明确主门槛为 P1、P2、P4、P6；P3 改为 P1 的预指定子集披露（非独立门槛）；P5 为构造一致性诊断（不设门槛，但报告完整性计入 P6 的报告完整性）；P6 明确列出 10 项必须满足。 |
| B6 字段/API 契约 | plan §3、§6 与 eval spec §3 补齐：claimEvidence 必填列/缺省与派生、`witness_derived`、alias 方向（HGNC canonical，EPAS1→不反向；旧 `mechanism_alias_regulator` 不复用）、claimSet 必填/默认与重复 claim_id 报错、多 claim 不同 type 允许、programs=NULL/未知 program 规则、status 词表与 noncomputable 口径（failed/no_data；not_tested/not_applicable→undetermined+`not_computed_evidence`；`partial_failed` 触发）、gaps 序列化（`;` 排序去重精确集合）与冻结词汇、chain v0 仅整链净极性、adapter 失败行完整 schema、`claim_report`/`claim_next_tests` 精确列与 P6 完整性检查。 |
| M1 trap 覆盖 | trap cases 由 23 增至 **34**：补 `regulatory_prior`、`sufficiency`、独立 `specificity`、`chain`；补 `partial_failed`、`indeterminate_effect`、`polarity_unspecified`、`not_computed_evidence`、非统计 kind `significant=FALSE`、同 witness 同时 support/oppose、全 NA 系统字段等。 |
| M2 P3 冗余/白名单 | 12 个 case_id 白名单写入 `trap-cases.json` 顶层 `witness_system_cases`；P3 降为披露子报告，不独立设门槛；注明 `necessity_conflict` 是方向用例。 |
| M3 P4 非劣/包装旧函数 | 明确 P4 只是 non-inferiority 回归守卫；P6 静态禁止调用旧 `mechanism_discover()` 等；修正 profiles schema；expected_label 标注为声明驱动者而非独立真值。 |
| M4 P5 覆盖/方向/species | P5 证据 `species="Homo sapiens"` 明确规定；要求报告过滤前后行/profile/证据/claim 数与丢失 profile 列表；说明保留行全 padj<0.05 且单方向，期望只出现 support/conflict；降级为构造一致性诊断。 |
| M5 承诺范围/失败行/chain | v0 明确内置只有 profile activity 与 program collection 生成器；LLM/文献/网络路径与 EPAS1 召回修复列为 future、不在 v0 承诺/评价；定义 adapter 失败行完整 schema；明确 chain v0 仅净极性，逐边结构 future。 |
| M6 next_test/report 门槛 | P6 增加 next_tests 覆盖 100%、列齐全、expected_if_true/false 非空且不同、gaps 在 rationale/test 中覆盖；增加 claim_report 结构/证据计数/无额外 claims 检查。 |

**fixture 变更**：`trap-cases.json` 由 23 个 case 变为 34 个，且所有 case 的 `expected` 从
`gaps_must_include/exclude` 改为**精确 `gaps` 集合**（按 plan §4 的精确 gap 规则重算）。
`downstream-cases.tsv`/`downstream-summary.tsv`/`derive-downstream.R` 未改动（已核对 30 行=26 DE/4 非 DE）。

**未变的门槛**：P4 阈值（hit@1≥6、hit@5≥10、hit@10≥13、pool 17/17）、min_witnesses 默认 2。

**下一步**：将 v2 文档/fixtures/runner 提交复审（独立审核 v2）；通过后才开始 W1 实现。


## v2 → v3（2026-12-20，独立审核 v2 后）

**触发**：独立审核 v2（review-v2.md）判定 `APPROVE WITH MANDATORY FIXES`，要求修完再开始 W1。
**状态**：仍无实现代码；修订在实现前完成。

| 审核项 | 处理 |
|---|---|
| P5 runner claim_id 不匹配 | 统一 `idbase` 构造器生成 claim_id 与预期名字；断言 `!anyNA(got)`；claim/evidence 系统加 `condition=profile` 隔离不同 profile 的同 entity/program；不传未声明 `profile` 列；P5 失败计入 P6 报告完整性。 |
| 冻结自锚 | runner 读取 `eval/FROZEN.sha256` 校验 manifest 的 sha256/字节数，fail-closed；结果与报告记录 manifest 自身哈希。 |
| P6 执行漏洞 | 新增导出/命名空间导出+`man/<fun>.Rd` 检查；旧文件检查改为 `git diff --exit-code ec8b8fe -- <old files>` 且 git 失败即 FAIL；确定性比较完整 states（state/gaps/claim_id/support_kinds/conflict_kinds/witness 数）与 provenance 指纹，含 P2 重复与 P1 证据行序反转；report 与 adj states/claims/gaps/next_tests 逐字段一致、evidence_summary 强制 data.frame、priority 词表、provenance 非空一致；新测试 glob `test-mechanism-claims*.R`；隔离/离线静态扫描基于解析 AST 并覆盖全部新增/修改 R 文件（含命名空间调用/do.call 字符串）。 |
| wrong_evidence_kind 文字矛盾 | plan §3.4 改为"存在不兼容且 status=computed 的记录时产生"，与 §4.3/fixtures 一致。 |
| next_test gap 覆盖口径 | 统一为每个 gap token 字面出现在该 claim 某行 next_test 的 `test` 或 `rationale`；`system` 无信息填 `"unspecified"`；priority 仅 high/medium/low；plan/spec/runner 同步。 |
| entity_is_de 语义 | 生成器增加 `de_genes` 参数（默认 NULL→FALSE），不得用 `names(signed)` 当 DE；与 P1/P2 的 DE 定义语义一致。 |
| claim_candidates 合并键 | 去重键与 claim_id 均加入 `polarity`；相反极性保留为两条不同 claim。 |
| head-to-head 跨 case | runner 旧 `adjudicate()` 报告改为按 case 分别调用（禁止跨 case 聚合）。 |
| P1 全 NULL 列类型 | runner `rows_to_df()`/`claim_obj_to_df()` 按列显式构造 character/numeric/logical 类型；plan 明确 NA 派生字段语义。 |
| activity 生成器规模护栏 | 新增 `max_claims = 5000L`（超过即报错要求缩小 programs/top），provenance 注明 profile-level score 复制到每个 supplied program；plan 明示调用者需显式给 programs。 |
| trap 覆盖 | 34→36：补 `no_data_only`（noncomputable+only_failed_or_no_data）、`not_applicable_only`（undetermined+not_computed_evidence）；P1 门槛 36/36。 |
| P5 报告计数文字 | 明确区分 claim key（约 47）与 claim 行（key×2，约 94）。 |

**门槛未变**：P4 阈值（hit@1≥6、hit@5≥10、hit@10≥13、pool 17/17）、`min_witnesses=2` 默认。


## v3 → v4（2026-12-21，评估 runner 技术修复；尚未产生评估结果）

**触发**：首次运行冻结的 `eval/run-eval.R` 在 P6 AST 扫描时因解析函数调用/形参中的缺失参数（missing argument）崩溃：
`Error in walk(e[[i]]) : argument "x" is missing, with no default`。**此前未产生任何端点结果**；不涉及门槛、
fixture、期望值或状态规则变化。

**处理**：`ast_scan_file()` 在遍历 call / expression / pairlist 参数时用 `tryCatch` 跳过缺失参数（同时保留
parse 失败检测）；修改已写入 runner 并重新生成 freeze-manifest 与 `FROZEN.sha256`。


## v4 → v5（2026-12-21，新增 P7 决策端点：两通道 specificity/chain 可行性）

**触发**：benchmark v2（`benchmark2-report.md`）显示 P1/P2/P4/P6 已通过、而 driver 召回在 necessity-only
证据下为 0/17，瓶颈被定位为**缺少 specificity/chain 证据通道**。用户要求扩大范围，验证"补通道能否提升
driver 识别"。**在跑 P7 之前**先写死端点定义、判据与决策规则（本节即预注册）。

**新增（不改变 P1/P2/P4/P6 合并门槛）**
- 新增实现：`claim_adapter_sets()`（把 entity→gene 的集合表转成 `direct_target` 证据适配器；缺集合记为
  `no_data`，集合过小记 `not_applicable`，不伪造方向）。属于新 API，不修改旧链。
- 新增端点 **P7（决策端点，不是合并门槛）**：用两个**可离线冻结**的通道检验"补通道是否提升 driver 识别"：
  - 通道 A（binding/direct_target）：C3:TFT 中 GTRD（ChIP 定义）集合，按 case 的 DE 列表做超几何重叠检验，
    ≥5 成员、p≤0.05 记一条 `direct_target`（B），witness = `gtrd:<gsid>`。
  - 通道 B（独立 necessity/扰动）：本地 KnockTF 表（75 个 TF 扰动数据集，13 个 TF）构建的靶集合，
    在 17 profile 的 DE 列表上做超几何检验，报告覆盖与显著数；仅作覆盖与可用性指标，不与通道 A 合并成
    driver 判定（方向映射未解决，禁止硬套极性）。
- **预注册判据（固定，不得事后改）**：只有当 (a) 真值的 specificity 通道覆盖 ≥ 3/4 **且**
  (b) 26 个下游候选的 driver 假支持率 ≤ 25% 时，才允许在报告中声称"补通道提升了 driver 识别"；
  否则结论必须是 **"数据受限"**，不得声称改进，也不得因此放松 driver 规则。
- 报告必须给出：通道 A 对 30 个候选的覆盖、对 4 个真值的覆盖、下游假支持数；通道 B 对 17 个真值的覆盖与
  显著数；两通道下真值 driver support 数；以及判据逐条判定结果。

**fixture/哈希**：新增冻结引用 `p4/knocktf_drivers_meta.tsv`、`p4/knocktf_drivers_profiles.tsv`
与 `biomedical-knowledge-mining-book/cache/c3.tft.v2026.2.Hs.symbols.gmt`（GTRD 通道的数据来源），
纳入 freeze-manifest；`evaluation-spec.md` 升为 v4（新增 §4-P7），`eval/run-eval.R` 升为 v5（实现 P7）。

**门槛**：P1 36/36、P2、P4、P6 判据不变；P7 只产出结论与覆盖数字。


### v5 结果（2026-12-21T10:12，首次完整运行 P7）

- P1 36/36、P2、P4、P6 全部 PASS。本轮每次冻结后的 manifest sha256 以
  `dev_docs/mechanism-claims/eval-report.md` 顶部与 `eval/FROZEN.sha256` 为准
  （本文档不内嵌可变哈希，避免冻结自指）。
- P7（决策端点）实测：通道 A 覆盖候选 0/30、真值 0/4、显著 0；下游假支持 0/26。
  预注册判据 (a) 真值覆盖 ≥3/4 → **不成立**；故 `claim_improvement_allowed = FALSE`，
  结论为 **"data-limited：specificity 覆盖不足，不声称 driver 召回提升"**。
- 附带发现（非门槛）：KnockTF 作为独立 necessity 通道覆盖真值 16/17、显著 8/17，与旧 GPSAdb pass（7/17）
  并集后真值覆盖 11/17，其中 4 例仅 KnockTF 找回。该增益属 necessity 层，不改变 driver 判定。
- 期间修正的 runner 缺陷（均在产生最终数字前修复并记录）：P7 的 org.Hs.eg.db 加载、truth 别名匹配、
  P7 子集列缺失、`downstream` 子集口径（应为 entity_is_de=TRUE 的 26 个）；`claim_adapter_sets()`
  的 `method = NULL` 崩溃与默认背景退化。修改后重新冻结 manifest 并完整重跑。
