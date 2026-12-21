# 独立审核报告（v2，2026-12-20）

审核者：独立子代理 `plan-reviewer`。对象：`plan.md` v2、`evaluation-spec.md` v2、`fixtures/`（34 trap cases）、
`eval/run-eval.R`、`freeze-manifest.tsv`、`eval/FROZEN.sha256`。

## 判定

**APPROVE WITH MANDATORY FIXES** — 核心协议、fixtures 和接口已达到可实施水平；34/34 trap 通过。
剩余问题集中在冻结 runner 的 P5 bug、P6 强制执行漏洞，以及几处文档/API 契约不一致。修完这些再开始 W1。

## v1 项处理情况

- B1 已解决（支持只取①–④，34 trap 全符合）。
- B2 基本解决（P2 契约完整，已承认 0/30 由构造决定、0.867 不是旧最终 verdict；runner 旧 head-to-head 仍有跨 case 合并，见 Major）。
- B3 已解决（两层生成器接口、P4 只评 profile 排名、profiles 实际字段修正）。
- B4 部分解决（runner/manifest/FROZEN.sha256 存在且一致；但 runner 从未读取校验 FROZEN.sha256，manifest 自身可被同步改写）。
- B5 已解决（主门槛 P1/P2/P4/P6；P3/P5 明确非门槛）。
- B6 大部分解决（仍有三处矛盾/歧义：wrong_evidence_kind 文字、next_test gap 口径、entity_is_de、claim_candidates 合并键缺 polarity）。
- M1 基本解决（34 case 覆盖全部 7 claim_type 与 14 gap token；仅 no_data/not_applicable 无 trap）。
- M2 已解决（12 白名单入 fixture；P3 仅子报告）。
- M3 已解决（non-inferiority 明确、schema 修正；P4 独立性靠启发式静态扫描，见 Minor）。
- M4 文档已解决，runner 未解决（P5 claim_id 匹配 bug → agreement 恒 NA）。
- M5 已解决（v0 范围、adapter 失败行 schema、chain 整链净极性明确）。
- M6 文档已解决，runner 未完全执行（P6 检查低于 spec）。

## Remaining blocking findings

1. **P5 runner claim_id 对不上，necessity_agreement 恒为 NA**：`keys = paste(profile, expected_driver, pathway, sep="::")` 与
   `names(exp_states)=paste(keys,"necessity")`（`profile::driver::pathway::necessity`）匹配不到实际
   `paste("replay", profile, pathway, expected_driver, claim_type, sep="::")`。修复：同一个 id 构造器生成预期名字、
   `stopifnot(!anyNA(got))`；P5 失败进入 P6 报告完整性失败。
2. **冻结自锚未真正校验**：runner 只验 manifest 所列文件，未读 `eval/FROZEN.sha256`、未记录 manifest 哈希；
   若实现者同步改 fixture+manifest 仍通过。修复：读取 FROZEN.sha256 校验 manifest sha/bytes，fail-closed；结果/报告记录 manifest sha；
   正式冻结时提交 commit 作为外部锚点。
3. **P6 主门槛声明多项但 runner 未真正执行**：
   - API 用 `asNamespace` `exists/get`，不要求导出，也不检查 roxygen 文档；
   - `old_exports_ok` 只查名称未查签名；
   - 旧文件检查用 `git status` 只覆盖工作区；git 失败返回空→通过；
   - 确定性只重跑 P1 第一行 state/gaps/witness，未比较 claim_id/support_kinds/conflict_kinds/指纹，也没 P2/P4/P5；
   - next_tests/report 检查过浅（未逐字段比对 rep$states/gaps/next_tests、priority、provenance；P5 失败未计入）；
   - 新测试只跑单文件 `test-mechanism-claims.R`（spec 允许分文件）；
   - offline 扫描所有行（roxygen 注释 https:// 误报），未覆盖 url/socket。
   修复：导出+formals/man 检查；`git diff --exit-code ec8b8fe -- old_files` 且 git 失败即 FAIL；规范化完整 states/指纹比较；
   report 逐字段一致性；新测试 glob；离线/隔离基于解析代码。
4. **plan §3.4 `wrong_evidence_kind` 文字与 §4.3/fixtures 矛盾**：§3.4 写"仅在兼容 computed 记录存在时产生"，
   但 `binding_only_driver`、`curated_prior_only_driver`、`context_only_driver` 没有兼容 computed 记录却期望有该 gap。
   修复：§3.4 改为"存在不兼容 computed 记录时产生"。
5. **next_test gap 覆盖要求 plan/spec/runner 不一致**：plan="至少一个 gap token"、spec="所有 gap 至少一个 rationale 提及或模板覆盖"、
   runner="每个 gap token 字面出现"。修复：统一为每个 gap token 字面出现在至少一行 `rationale` 或 `test`，并同步 plan/spec。
6. **`entity_is_de` 生成器定义退化为"出现在 signed 名字中"**，失去 DE 含义（P4 传入 14k–35k 基因，几乎全员 TRUE）。
   修复：显式 `de_genes`/逻辑向量/阈值参数；共享 P1/P2 语义。
7. **`claim_candidates()` 合并键不含 polarity**：同键不同极性无保留/合并规则，claim_id 可能重复。修复：polarity 纳入 claim_id/去重键，或定义相反极性合并规则（推荐纳入并保留两行）。

## Major findings

1. **P2 旧 `adjudicate()` head-to-head 报告跨 case 合并**：candidate 名 ATF3/CITED2 跨 case 重复，旧按 regulator 聚合 → 25 single_source/2 supported 不可解释。
   修复：按 case 分别调用或删除该报告项。
2. **P5 evidence 多带未声明 `profile` 列**：若 `claim_evidence()` 严格校验列集合会报错。修复：不放 evidence，或明确允许附加列。
3. **P1 runner 全 NULL 数值列变 logical**：`rows_to_df()` 对全 NULL 列 unlist 得 logical NA，若 `claim_evidence()` 严格 `is.numeric` 会失败。
   修复：按列显式构造类型（numeric/logical/character），claim_evidence 兼容 NA logical。
4. **P6 静态独立检查只扫 `R/claim_*.R` 且只正则**：可藏 `R/utils_activity.R` 或 `do.call`；字符串 `"evidence("` 误报。
   修复：扫所有新增/修改 R 文件、用解析代码，限制在 spec 中明示或加强。
5. **P6 对 report/next_tests 检查低于 spec**：未核对 rep$states/gaps/next_tests/priority/provenance/P5 完整性；需补。
6. **`claim_generate_activity()` 默认把每个 profile 候选绑定到所有 program**：规模/语义易误导；需 top/max_programs/调用者子集、provenance 注明复制、规模与相关性护栏测试。

## Minor findings

- 34 trap 缺 `no_data`、`not_applicable` 独立 case。
- P5 报告 `n_claims=94`（47 keys × 2），spec 文字写 47 claims，需区分。
- P4 独立性只靠字符串静态扫描，可被命名空间/do.call/别名绕过；补更强检查。
- `claim_report()` 的 evidence_summary 检查仅在 adj$evidence 是 data.frame 时执行，list 包裹会静默跳过。
- next_tests 的 `system` 等字段要求非 NA，但部分 claim 无系统；需约定填 `"unspecified"` 或放宽。

## 34 个 trap case 验证结果

- 独立模拟 v2 规则：state、精确 gaps 集合、support_witnesses、conflict_witnesses 全部匹配：**34/34，0 mismatch**。
- 唯一口径注意：采用 §4.3/fixtures 的 wrong_evidence_kind 规则；若逐字照 §3.4 歧义句，3 个 case 会缺该 gap。
- 已核对：34 cases/12 witness cases；downstream 30/26；manifest 21 行 sha/bytes 一致；FROZEN.sha256 与 manifest sha 一致；
  P4 基线 6/10/13、17/17 scored；P5 输入过滤 390→154 行/11 profile/50 证据/47 claim key，并复现 claim_id 不匹配 bug；
  旧 head-to-head 片段可运行但结果跨 case 合并；testthat as.data.frame(res) 的 failed/error 列处理正确；无命名冲突；旧文件存在。
- 无法核对：无实现，无法端到端跑 runner；未验证新生成器/状态机实际行为；未跑完整 make check；冻结目录仍 git untracked。

## 下一步

修完上述 blocking（及建议的 major/minor）并同步 plan/spec/fixtures/runner 版本与 manifest，再开始 W1。
