# 方法设计图（claims-first 机制解读）

| 文件 | 说明 |
|---|---|
| `mechanism-claims-method.drawio` | **可编辑源**，2 页：`1-pipeline`（管线）、`2-state-machine`（状态机） |
| `mechanism-claims-method.png` | 预览（1740×1480，两页竖向拼合） |
| `mechanism-claims-method.svg` | 矢量预览 |
| `make_diagram.py` | 生成脚本：同一份 `MODEL` 同时输出 `.drawio` 与 `.svg` |

## 重新生成

```bash
python3 dev_docs/mechanism-claims/figure/make_diagram.py
python3 ~/.dsh/skills/drawio-skill/scripts/validate.py \
    dev_docs/mechanism-claims/figure/mechanism-claims-method.drawio --score
```

结构校验：`0 error(s), 0 warning(s)`，readability score `0`。
本机没有 `drawio` 二进制，PNG 由脚本自带的极简 SVG 渲染器 + Edge 无头截图得到；
`.drawio` 在 draw.io 桌面版 / diagrams.net 中打开即为可编辑图，可在那里直接导出
原生 PNG/SVG/PDF（`drawio -x -f svg -e -o out.svg in.drawio`）。

## 图与文档的对应

| 图中元素 | 文档 |
|---|---|
| 管线顺序（programs → candidates → adapters → ledger → adjudicate → report） | `plan.md` §3–§6 |
| 7 类 claim_type、证据类型→级别 | `plan.md` §3.3–§3.4；实现 `R/claim_objects.R` |
| 系统三态、见证折叠、类型兼容、关系判定 | `plan.md` §4.1–§4.2；实现 `R/claim_adjudicate.R` |
| driver 组合规则 ①–④ 与状态映射 | `plan.md` §4.4 |
| gaps 词表（14） | `plan.md` §4.3–§4.4；冻结在 `fixtures/trap-cases.json` |
| 冻结评价 P1/P2/P4/P6、决策端点 P7 | `evaluation-spec.md` §4 |
| 「30 个旧 A 级候选：necessity 30/30、driver 0/30、下游 DE 26/30」 | `eval-report.md`；`benchmark2-report.md` S2 |
| 「KnockTF 使 necessity 真值覆盖 7/17 → 11/17」 | `benchmark2-report.md` S9；`AMENDMENTS.md` v5 结果 |

## 注意

`figure/` 与 `benchmark*.R`、`benchmark*-report.md` 都是**探索性/说明性产物**，
不在 `fixtures/freeze-manifest.tsv` 内，不参与 P6 冻结校验，也不改变任何门槛。

## 实例图：4 个 case 的"提议机制"

数据由 `case_data.R` 现算（`case-data.json`），图由 `make_case_diagrams.py` 生成：

```bash
R_LIBS_USER=~/Rlib Rscript dev_docs/mechanism-claims/figure/case_data.R
python3 dev_docs/mechanism-claims/figure/make_case_diagrams.py
```

| 文件 | 内容 |
|---|---|
| `mechanism-claims-cases.drawio` | 4 页可编辑：hypoxia / airway / mcf7_esr1 / mcf7_foxa1 |
| `mechanism-claims-cases.png` | 预览（4 页竖向拼合） |
| `mechanism-claims-cases.svg` | 矢量预览 |
| `case-data.json` | 每页的数据来源（程序、候选、证据、状态、next test） |

每页三段：**程序（用户富集结果原样保留）→ 提议的调控者（生成器 + 调用方候选）→ 证据与状态**，
右侧是**下一步判别实验**。橙色 ★ 为该 case 的真值调控者。

### 这一版图的口径（必须与文档一起读）

1. **只画前 5 个程序**（按 padj），完整程序数写在该页标题里。
2. **claims 只限定到 species**：离线证据（候选级 GPSAdb 标签、KnockTF 靶集合）没有 cell-line 身份，
   若把 claim 限定到 Panc1/MCF-7，所有证据都会变成 `unknown system` 而无法计数。cell line 仅作展示，
   由 next test 指名。
3. **legacy-A 标签按 program 复制**：它是候选级标签，没有 program 级统计量；证据行的 `notes` 明写
   `replicated across programs`。
4. 结果：necessity 有支持（45/35/8/60 条 claim），**driver 全部 `undetermined`**，gap 为
   `upstreamness_not_established`；`mcf7_esr1` 与 `mcf7_foxa1` 的部分候选还带 `entity_is_de`。
