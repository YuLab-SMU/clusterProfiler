#!/usr/bin/env python3
"""Generate the claims-first method-design diagram (.drawio) plus an SVG preview.

Single source of truth: MODEL below. Emits
  - mechanism-claims-method.drawio   (editable, 2 pages)
  - mechanism-claims-method.svg      (preview; rendered by our own tiny renderer
                                      because the draw.io binary is not installed)
Run:  python3 dev_docs/mechanism-claims/figure/make_diagram.py
"""
import html
import os
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_DRAWIO = os.path.join(HERE, "mechanism-claims-method.drawio")
OUT_SVG = os.path.join(HERE, "mechanism-claims-method.svg")

STYLES = {
    "input": "rounded=0;whiteSpace=wrap;html=1;fillColor=#f5f5f5;strokeColor=#666666;",
    "core": "rounded=1;whiteSpace=wrap;html=1;fillColor=#dae8fc;strokeColor=#6c8ebf;",
    "gen": "rounded=1;whiteSpace=wrap;html=1;fillColor=#d5e8d4;strokeColor=#82b366;",
    "evid": "rounded=1;whiteSpace=wrap;html=1;fillColor=#ffe6cc;strokeColor=#d79b00;",
    "judge": "rounded=1;whiteSpace=wrap;html=1;fillColor=#e1d5e7;strokeColor=#9673a6;",
    "out": "rounded=1;whiteSpace=wrap;html=1;fillColor=#fff2cc;strokeColor=#d6b656;",
    "note": "rounded=0;whiteSpace=wrap;html=1;fillColor=#ffffff;strokeColor=#999999;dashed=1;",
    "lane": "swimlane;startSize=34;html=1;fillColor=#fafafa;strokeColor=#999999;"
            "pointerEvents=0;fontStyle=1;",
}
SVG_FILL = {
    "input": ("#f5f5f5", "#666666"),
    "core": ("#dae8fc", "#6c8ebf"),
    "gen": ("#d5e8d4", "#82b366"),
    "evid": ("#ffe6cc", "#d79b00"),
    "judge": ("#e1d5e7", "#9673a6"),
    "out": ("#fff2cc", "#d6b656"),
    "note": ("#ffffff", "#999999"),
    "lane": ("#fafafa", "#999999"),
}

PAGES = []

# ---------------------------------------------------------------- page 1
p1 = {
    "name": "1-pipeline",
    "w": 1720, "h": 730,
    "nodes": [
        # inputs
        ("a1", "input", 60, 120, 190, 78,
         "富集结果\nenrichResult / gseaResult\n(阈值原样保留)"),
        ("a2", "input", 60, 218, 190, 78,
         "signed 统计量\ngene → log2FC / t\n(全测量向量)"),
        # program layer
        ("b1", "core", 300, 140, 215, 150,
         "claim_programs()\nclaimProgramSet\nprogram_id / term\ndirection (up/down/mixed)\n"
         "members / leading_edge\nsupport_fraction = n_input/n_members"),
        # generators lane
        ("cg", "lane", 560, 96, 250, 320, "候选生成（只生成，不裁决）"),
        ("c1", "gen", 20, 46, 210, 62, "集合 ORA\nclaim_generate_collection()", "cg"),
        ("c2", "gen", 20, 126, 210, 62, "profile 活性\nclaim_generate_activity()", "cg"),
        ("c3", "gen", 20, 206, 210, 62, "调用方自带\n文献 / LLM / 网络路径", "cg"),
        ("c4", "core", 560, 430, 250, 110,
         "claim_candidates()\nclaimSet\nclaim_type / entity\nprogram_id / polarity\n"
         "entity_is_de + generator 溯源"),
        # evidence lane
        ("dg", "lane", 850, 96, 250, 320, "证据适配器"),
        ("d1", "evid", 20, 46, 210, 62, "claim_adapter_sets()\n集合表 → direct_target", "dg"),
        ("d2", "evid", 20, 126, 210, 62, "claim_adapter_table()\n已有账本 → 证据", "dg"),
        ("d3", "evid", 20, 206, 210, 62, "自定义适配器\n(失败必须落成 failed 行)", "dg"),
        ("d4", "evid", 850, 430, 250, 130,
         "claim_collect()\nclaimEvidence 账本\nwitness_id / lineage\n"
         "system (4 字段)\neffect / significant\nstatus: 5 态"),
        # judge lane
        ("eg", "lane", 1140, 96, 320, 462, "裁决 claim_adjudicate()"),
        ("e1", "judge", 20, 44, 280, 52, "① 系统三态：foreign > unknown > in_system", "eg"),
        ("e2", "judge", 20, 106, 280, 52, "② 见证折叠：同一 witness_id 只算一次", "eg"),
        ("e3", "judge", 20, 168, 280, 52, "③ 类型兼容：claim_type × evidence_kind", "eg"),
        ("e4", "judge", 20, 230, 280, 52,
         "④ 关系判定：support / oppose / indeterminate\n(显著性 + 极性)", "eg"),
        ("e5", "judge", 20, 302, 280, 130,
         "⑤ 状态：support / conflict / mixed /\nundetermined / noncomputable\n"
         "⑥ driver 组合规则：\nnecessity + (specificity|chain)\n+ ≥2 独立见证", "eg"),
        # outputs
        ("f1", "out", 1500, 130, 195, 70, "claim_next_tests()\n干预 / 系统 / 读出\n成立与不成立预期"),
        ("f2", "out", 1500, 216, 195, 84, "claim_report()\nstates + gaps\n+ evidence_summary\n+ provenance"),
        ("f3", "note", 1500, 316, 195, 120,
         "冻结评价\nP1 36/36 语义陷阱\nP2 旧 A 标签降级\nP4 17-profile 非劣\n"
         "P6 工程/冻结守卫\nP7 两通道可行性(决策)"),
        # bottom notes
        ("g1", "note", 60, 560, 430, 150,
         "图例\n蓝=核心对象  绿=候选生成  橙=证据通道\n紫=裁决  黄=输出  灰=输入\n"
         "旧链对照：evidence() → adjudicate()\n候选级 A 标签被当成“核验通过”"),
        ("g2", "note", 560, 560, 250, 130,
         "LLM 边界（虚线）\n只允许：候选生成 + 叙述渲染\n禁止：参与裁决\n"
         "claim_candidates() 与\nclaim_report() 之外无 LLM"),
        ("g3", "note", 850, 560, 250, 130,
         "失败 ≠ 缺失\nfailed / no_data / not_tested /\nnot_applicable 分开记录\n"
         "→ noncomputable vs undetermined\n→ 全部进 gaps，不进 support"),
        ("g4", "note", 1140, 580, 320, 130,
         "独立性按“一次实验”计\n工具名 / 库名 / source 名不算见证\n"
         "同一 ENCSR/GSE 经两个工具 = 1 见证\n旧链只对 perturbagen/biotrigger 做去重"),
        ("g5", "note", 1500, 560, 195, 130,
         "结果对照\n30 个旧 A 级候选：\nnecessity 30/30 support\ndriver 0/30\n"
         "下游 DE 标记 26/30"),
    ],
    "edges": [
        ("a1", "b1", ""), ("a2", "b1", ""),
        ("b1", "c1", ""), ("b1", "c2", ""), ("b1", "c3", ""),
        ("c1", "c4", ""), ("c2", "c4", ""), ("c3", "c4", ""),
        ("c4", "d1", ""), ("c4", "d2", ""), ("c4", "d3", ""),
        ("d1", "d4", ""), ("d2", "d4", ""), ("d3", "d4", ""),
        ("d4", "e1", ""), ("c4", "e3", "", "dashed"),
        ("e1", "e2", ""), ("e2", "e3", ""), ("e3", "e4", ""), ("e4", "e5", ""),
        ("e5", "f1", ""), ("e5", "f2", ""), ("f1", "f2", ""),
        ("f2", "f3", "", "dashed"),
    ],
}
PAGES.append(p1)

# ---------------------------------------------------------------- page 2
p2 = {
    "name": "2-state-machine",
    "w": 1720, "h": 760,
    "nodes": [
        ("t1", "core", 60, 120, 330, 300,
         "7 类主张 claim_type\n\ndriver            上游驱动者（组合）\n"
         "binding           结合调控区\nregulatory_prior  记录在案的带方向关系\n"
         "necessity         扰动 R → 程序改变\nsufficiency       激活 R → 程序改变\n"
         "specificity       直接 / 上游 / isoform 特异\nchain             R1→R2→P 有向链"),
        ("t2", "evid", 420, 120, 380, 300,
         "证据类型 → 级别（元数据）\n\n"
         "binding                     B\ncurated_target              B\n"
         "perturb_necessity           A\nperturb_sufficiency         A\n"
         "epistasis / rescue          A\nisoform_specificity         A\n"
         "temporal_order              A\ndirect_target               B\nchain                       B\n"
         "expression / association /\nliterature                  C（仅上下文）"),
        ("t3", "judge", 830, 120, 380, 300,
         "单类型主张判定\n\n只取兼容 kind + computed + in-system\n\n"
         "support        support 见证 ≥1 且 conflict = 0\n"
         "conflict       conflict ≥1 且 support = 0\n"
         "mixed          两者都有\n"
         "undetermined   有 computed 但方向不定\n"
         "noncomputable  无 computed，且有 failed/no_data"),
        ("t4", "judge", 1240, 120, 420, 380,
         "driver 组合规则（关键）\n\n触发条件 ①–④：\n"
         "① polarity ≠ unknown\n② necessity support ≥ 1\n"
         "③ specificity 或 chain support ≥ 1\n④ 并集独立见证 ≥ min_witnesses(2)\n\n"
         "状态映射：\n①–④ 成立 且 无 oppose → support\n①–④ 成立 且 有 oppose → mixed\n"
         "①–④ 不成立 且 有 oppose → conflict\n否则 → undetermined / noncomputable\n\n"
         "binding / curated / context 永不计数"),
        ("t5", "note", 60, 520, 760, 220,
         "gaps 词表（14，按字母排序、; 分隔、精确集合）\n\n"
         "no_evidence  wrong_evidence_kind  only_failed_or_no_data  partial_failed\n"
         "not_significant  indeterminate_effect  not_computed_evidence\n"
         "foreign_system_evidence  unknown_system_evidence\n"
         "polarity_unspecified  entity_is_de\n"
         "necessity_not_established  upstreamness_not_established\n"
         "insufficient_independent_witnesses"),
        ("t6", "note", 830, 520, 830, 220,
         "可复现与评价\n\n"
         "指纹 = 证据账本 + claims + min_witnesses + aliases（不含时间，行序无关）\n"
         "冻结：plan / spec / fixtures / runner / 旧基线，sha256 记入 freeze-manifest\n"
         "门槛：P1 36/36、P2 下游不升级、P4 召回非劣、P6 工程守卫\n"
         "决策端点：P7 两通道可行性（真值 specificity 覆盖 ≥3/4 才可声称改进）\n"
         "实测：通道 A 覆盖 0/4 → 数据受限，不声称改进；KnockTF 通道使 necessity 真值覆盖 7/17 → 11/17"),
    ],
    "edges": [
        ("t1", "t3", ""), ("t2", "t3", ""), ("t3", "t4", ""),
    ],
}
PAGES.append(p2)


def esc(s):
    return html.escape(s, quote=True).replace("\n", "&#xa;")


def drawio_xml():
    out = ['<?xml version="1.0" encoding="UTF-8"?>',
           '<mxfile host="drawio" version="26.0.0">']
    for pg in PAGES:
        out.append(f'  <diagram name="{pg["name"]}">')
        out.append('    <mxGraphModel dx="1600" dy="900" grid="1" gridSize="10" guides="1" '
                   'tooltips="1" connect="1" arrows="1" fold="1" page="1" pageScale="1" '
                   f'pageWidth="{pg["w"]}" pageHeight="{pg["h"]}" math="0" shadow="0">')
        out.append('      <root>')
        out.append('        <mxCell id="0" />')
        out.append('        <mxCell id="1" parent="0" />')
        for n in pg["nodes"]:
            nid, kind, x, y, w, h, text = n[:7]
            parent = n[7] if len(n) > 7 else "1"
            out.append(
                f'        <mxCell id="{nid}" value="{esc(text)}" style="{STYLES[kind]}" '
                f'vertex="1" parent="{parent}">')
            out.append(f'          <mxGeometry x="{x}" y="{y}" width="{w}" height="{h}" as="geometry" />')
            out.append('        </mxCell>')
        eid = 900
        for e in pg["edges"]:
            src, dst = e[0], e[1]
            label = e[2] if len(e) > 2 else ""
            extra = "dashed=1;" if len(e) > 3 and e[3] == "dashed" else ""
            out.append(
                f'        <mxCell id="e{eid}" value="{esc(label)}" '
                f'style="edgeStyle=orthogonalEdgeStyle;rounded=1;orthogonalLoop=1;'
                f'jettySize=auto;html=1;endArrow=block;{extra}fontSize=10;" '
                f'edge="1" parent="1" source="{src}" target="{dst}">')
            out.append('          <mxGeometry relative="1" as="geometry" />')
            out.append('        </mxCell>')
            eid += 1
        out.append('      </root>')
        out.append('    </mxGraphModel>')
        out.append('  </diagram>')
    out.append('</mxfile>')
    return "\n".join(out) + "\n"


def anchor(n, by_id):
    nid, kind, x, y, w, h = n[:6]
    parent = n[7] if len(n) > 7 else "1"
    off_x = off_y = 0
    while parent != "1" and parent in by_id:
        p = by_id[parent]
        off_x += p[2]
        off_y += p[3]
        parent = p[7] if len(p) > 7 else "1"
    return dict(x=x + off_x, y=y + off_y, w=w, h=h,
                cx=x + off_x + w / 2, cy=y + off_y + h / 2)


def svg_page(pg, offset_y=0):
    parts = []
    parts.append(f'<g transform="translate(0,{offset_y})">')
    parts.append(f'<text x="20" y="28" font-family="sans-serif" font-size="20" '
                 f'font-weight="bold" fill="#222">{html.escape(pg["name"])}</text>')
    by_id = {n[0]: n for n in pg["nodes"]}
    idx = {n[0]: anchor(n, by_id) for n in pg["nodes"]}
    # edges first so boxes cover endpoints
    for e in pg["edges"]:
        a, b = idx[e[0]], idx[e[1]]
        dashed = len(e) > 3 and e[3] == "dashed"
        dash_attr = ' stroke-dasharray="6 4"' if dashed else ""
        # choose horizontal or vertical routing by relative position
        ax, ay, bx, by = a["cx"], a["cy"], b["cx"], b["cy"]
        if abs(bx - ax) >= abs(by - ay):
            x1 = a["x"] + a["w"] if bx > ax else a["x"]
            x2 = b["x"] if bx > ax else b["x"] + b["w"]
            mid = (x1 + x2) / 2
            d = f"M {x1} {ay} H {mid} V {by} H {x2}"
        else:
            y1 = a["y"] + a["h"] if by > ay else a["y"]
            y2 = b["y"] if by > ay else b["y"] + b["h"]
            mid = (y1 + y2) / 2
            d = f"M {ax} {y1} V {mid} H {bx} V {y2}"
        parts.append(f'<path d="{d}" fill="none" stroke="#666" stroke-width="1.4"{dash_attr} '
                     f'marker-end="url(#arrow)" />')
        if len(e) > 2 and e[2]:
            parts.append(f'<text x="{(ax + bx) / 2}" y="{(ay + by) / 2 - 4}" '
                         f'font-family="sans-serif" font-size="11" fill="#555" '
                         f'text-anchor="middle">{html.escape(e[2])}</text>')
    for n in pg["nodes"]:
        nid, kind = n[0], n[1]
        a = idx[nid]
        x, y, w, h = a["x"], a["y"], a["w"], a["h"]
        text = n[6]
        fill, stroke = SVG_FILL[kind]
        dashed = ' stroke-dasharray="5 4"' if kind == "note" else ""
        rx = 6 if kind in ("core", "gen", "evid", "judge", "out") else 0
        parts.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{rx}" '
                     f'fill="{fill}" stroke="{stroke}" stroke-width="1.2"{dashed} />')
        lines = text.split("\n")
        size = 12 if kind != "lane" else 13
        line_h = size + 4
        total = len(lines) * line_h
        ty = y + (24 if kind == "lane" else (h - total) / 2) + size
        for i, line in enumerate(lines):
            weight = "bold" if (kind == "lane" or i == 0) else "normal"
            parts.append(f'<text x="{x + 10}" y="{ty + i * line_h}" '
                         f'font-family="sans-serif" font-size="{size}" '
                         f'font-weight="{weight}" fill="#222">{html.escape(line)}</text>')
    parts.append('</g>')
    return "\n".join(parts)


def svg_doc():
    total_h = sum(pg["h"] for pg in PAGES) + 20
    width = max(pg["w"] for pg in PAGES)
    body = []
    offset = 10
    for pg in PAGES:
        body.append(svg_page(pg, offset_y=offset))
        offset += pg["h"] + 20
    return (
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{total_h}" '
        f'viewBox="0 0 {width} {total_h}">\n'
        '<defs><marker id="arrow" viewBox="0 0 10 10" refX="9" refY="5" '
        'markerWidth="7" markerHeight="7" orient="auto-start-reverse">'
        '<path d="M 0 0 L 10 5 L 0 10 z" fill="#666"/></marker></defs>\n'
        f'<rect width="{width}" height="{total_h}" fill="#ffffff"/>\n'
        + "\n".join(body) + "\n</svg>\n"
    )


if __name__ == "__main__":
    with open(OUT_DRAWIO, "w", encoding="utf-8") as fh:
        fh.write(drawio_xml())
    with open(OUT_SVG, "w", encoding="utf-8") as fh:
        fh.write(svg_doc())
    print("wrote", OUT_DRAWIO)
    print("wrote", OUT_SVG)
