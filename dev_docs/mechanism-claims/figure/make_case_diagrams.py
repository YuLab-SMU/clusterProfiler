#!/usr/bin/env python3
"""Draw the per-case proposed mechanisms from case-data.json.

Outputs:
  mechanism-claims-cases.drawio   (4 pages, editable)
  mechanism-claims-cases.svg      (preview; own renderer, no drawio binary needed)
Run:  python3 dev_docs/mechanism-claims/figure/make_case_diagrams.py
"""
import html
import json
import os
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "case-data.json")
OUT_DRAWIO = os.path.join(HERE, "mechanism-claims-cases.drawio")
OUT_SVG = os.path.join(HERE, "mechanism-claims-cases.svg")

STYLES = {
    "title": "rounded=0;whiteSpace=wrap;html=1;fillColor=#f5f5f5;strokeColor=#666666;"
             "align=left;spacingLeft=10;fontSize=14;fontStyle=1;",
    "lane": "swimlane;startSize=30;html=1;fillColor=#fafafa;strokeColor=#999999;"
            "pointerEvents=0;fontStyle=1;",
    "prog": "rounded=0;whiteSpace=wrap;html=1;fillColor=#dae8fc;strokeColor=#6c8ebf;"
            "align=left;spacingLeft=8;fontSize=11;",
    "reg": "rounded=1;whiteSpace=wrap;html=1;fillColor=#d5e8d4;strokeColor=#82b366;"
           "align=left;spacingLeft=8;fontSize=11;",
    "truth": "rounded=1;whiteSpace=wrap;html=1;fillColor=#ffe6cc;strokeColor=#d79b00;"
             "align=left;spacingLeft=8;fontSize=11;fontStyle=1;strokeWidth=2;",
    "mono": "rounded=0;whiteSpace=wrap;html=1;fillColor=#ffffff;strokeColor=#999999;"
            "align=left;spacingLeft=8;fontFamily=Courier New;fontSize=11;",
    "test": "rounded=0;whiteSpace=wrap;html=1;fillColor=#fff2cc;strokeColor=#d6b656;"
            "align=left;spacingLeft=8;fontSize=11;",
    "note": "rounded=0;whiteSpace=wrap;html=1;fillColor=#ffffff;strokeColor=#999999;"
            "dashed=1;align=left;spacingLeft=8;fontSize=11;",
}
SVG = {
    "title": ("#f5f5f5", "#666666", "sans", 12, "bold"),
    "lane": ("#fafafa", "#999999", "sans", 12, "bold"),
    "prog": ("#dae8fc", "#6c8ebf", "sans", 11, "normal"),
    "reg": ("#d5e8d4", "#82b366", "sans", 11, "normal"),
    "truth": ("#ffe6cc", "#d79b00", "sans", 11, "bold"),
    "mono": ("#ffffff", "#999999", "mono", 10.5, "normal"),
    "test": ("#fff2cc", "#d6b656", "sans", 11, "normal"),
    "note": ("#ffffff", "#999999", "sans", 10.5, "normal"),
}


def esc(s):
    return html.escape(s, quote=True).replace("\n", "&#xa;")


def wrap(text, width):
    return "\n".join(textwrap.wrap(text, width)) if text else ""


def build_page(case):
    W, H = 1500, 760
    nodes = []
    edges = []
    title = (f"{case['title']} ｜ {case['contrast']} ｜ "
             f"DE {case['n_de']}（↑{case['n_up']} / ↓{case['n_down']}）｜ "
             f"程序 {case['n_programs']}（图中 {case.get('n_programs_drawn', len(case['programs']))}）｜ "
             f"候选 {case['n_candidates']} ｜ "
             f"necessity 支持 {case['adjudication']['necessity_support']} ｜ "
             f"driver 支持 {case['adjudication']['driver_support']}")
    nodes.append(("t", "title", 20, 14, 1460, 46, title))

    nodes.append(("l1", "lane", 20, 82, 380, 500,
                  "程序 program（用户富集结果，原样保留）"))
    for i, p in enumerate(case["programs"]):
        term = wrap(p["term"], 32)
        dirn = {"up": "↑ up", "down": "↓ down", "mixed": "± mixed"}.get(
            p["direction"], p["direction"] or "?")
        frac = (f"{p['n_input']}/{p['n_members']} ({p['support_fraction']})"
                if p.get("n_members") else "")
        text = (f"{p['program_id']}\n{term}\n{dirn} · {frac} · padj {p['padj']}")
        nodes.append((f"p{i}", "prog", 12, 36 + i * 90, 356, 80, text, "l1"))

    nodes.append(("l2", "lane", 420, 82, 440, 500,
                  "提议的调控者（生成器输出 + 调用方候选）"))
    regs = case["regulators"]
    for i, r in enumerate(regs):
        is_truth = r.get("is_truth")
        kind = "truth" if is_truth else "reg"
        if r.get("activity_rank") not in (None, "NA"):
            head = f"{'★ ' if is_truth else ''}{r['entity']} ｜ 活性 rank {r['activity_rank']} · score {r['activity_score']}"
        else:
            head = f"{'★ ' if is_truth else ''}{r['entity']} ｜ 来自调用方候选（旧 GPSAdb A 标签）"
        de = "DE: yes" if r.get("entity_is_de") else "DE: no"
        tail = f"\n{de} ｜ necessity {r['necessity_support_programs']}/{r['n_programs']} 程序"
        nodes.append((f"r{i}", kind, 12, 30 + i * 62, 416, 54, head + tail, "l2"))

    nodes.append(("l3", "lane", 880, 82, 600, 340,
                  "证据与状态（claim_adjudicate）"))
    rows = [f"{'regulator':<12}{'necessity':<16}{'driver':<16}gaps",
            "-" * 74]
    for r in regs:
        nec = f"{r['necessity_state']}"
        necv = f"{nec} {r['necessity_support_programs']}/{r['n_programs']}"
        gaps = (r.get("gaps") or "").replace("_", " ")
        gaps = gaps if gaps not in ("None", "") else "-"
        rows.append(f"{r['entity']:<12}{necv:<16}{r['driver_state'][:15]:<16}{gaps}")
    rows.append("")
    rows.append(f"claims {case['adjudication']['n_claims']} ｜ "
                f"states {case['adjudication']['states']}")
    nodes.append(("ev", "mono", 12, 34, 576,
                  24 + 15 * len(rows), "\n".join(rows), "l3"))

    nt = case.get("next_test") or {}
    test_text = "下一步判别实验（真值）\n"
    if nt:
        test_text += (f"假设：{nt['test']}\n干预：{nt['intervention']}\n"
                      f"读出：wrap").replace("wrap", nt["readout"])
        test_text += (f"\n成立：{wrap(nt['expected_if_true'], 62)}\n"
                      f"不成立：{wrap(nt['expected_if_false'], 62)}\n"
                      f"（{nt['priority']}；{wrap(nt['rationale'], 70)}）")
    else:
        test_text += "（真值不在候选池中）"
    nodes.append(("nt", "test", 880, 436, 600, 168, test_text))

    nodes.append(("lg", "note", 20, 600, 840, 130,
                  "读法\n"
                  "实线箭头 = 生成器的作用域与打分（候选，不是证据）\n"
                  "橙色 ★ = 该 case 的真值调控者；necessity 有支持，但 driver 仍为 undetermined\n"
                  "缺失的边（虚线）= specificity / chain 证据；没有它，“扰动会动”不能升级为“上游驱动”\n"
                  "证据口径：legacy-A = 43 实验的候选级标签（按 program 复制）；KnockTF = 独立扰动靶集合"))
    edges.append(("l1", "l2", "programs 作为作用域"))
    edges.append(("l2", "l3", "claims + ledger"))
    edges.append(("l3", "nt", "gaps ⇒ 判别实验"))
    edges.append(("l2", "l1", "缺失：specificity / chain", True))

    return {"name": case["id"], "w": W, "h": H, "nodes": nodes, "edges": edges}


def drawio_xml(pages):
    out = ['<?xml version="1.0" encoding="UTF-8"?>',
           '<mxfile host="drawio" version="26.0.0">']
    for pg in pages:
        out.append(f'  <diagram name="{pg["name"]}">')
        out.append(f'    <mxGraphModel dx="1500" dy="800" grid="1" gridSize="10" '
                   f'guides="1" tooltips="1" connect="1" arrows="1" fold="1" page="1" '
                   f'pageScale="1" pageWidth="{pg["w"]}" pageHeight="{pg["h"]}" '
                   f'math="0" shadow="0">')
        out.append('      <root>')
        out.append('        <mxCell id="0" />')
        out.append('        <mxCell id="1" parent="0" />')
        for n in pg["nodes"]:
            nid, kind, x, y, w, h, text = n[:7]
            parent = n[7] if len(n) > 7 else "1"
            out.append(f'        <mxCell id="{nid}" value="{esc(text)}" '
                       f'style="{STYLES[kind]}" vertex="1" parent="{parent}">')
            out.append(f'          <mxGeometry x="{x}" y="{y}" width="{w}" '
                       f'height="{h}" as="geometry" />')
            out.append('        </mxCell>')
        eid = 900
        for e in pg["edges"]:
            src, dst, label = e[0], e[1], e[2]
            dashed = len(e) > 3 and e[3]
            extra = "dashed=1;" if dashed else ""
            out.append(f'        <mxCell id="e{eid}" value="{esc(label)}" '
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


def anchors(pg):
    by_id = {n[0]: n for n in pg["nodes"]}
    out = {}
    for n in pg["nodes"]:
        nid, kind, x, y, w, h = n[:6]
        parent = n[7] if len(n) > 7 else "1"
        ox = oy = 0
        while parent != "1" and parent in by_id:
            p = by_id[parent]
            ox += p[2]; oy += p[3]
            parent = p[7] if len(p) > 7 else "1"
        out[nid] = dict(x=x + ox, y=y + oy, w=w, h=h,
                        cx=x + ox + w / 2, cy=y + oy + h / 2)
    return out


def svg_page(pg, offset):
    parts = [f'<g transform="translate(0,{offset})">']
    a = anchors(pg)
    parts.append(f'<text x="24" y="{(a["t"]["y"]) - 6}" font-family="sans-serif" '
                 f'font-size="13" font-weight="bold" fill="#555">{html.escape(pg["name"])}</text>')
    for e in pg["edges"]:
        A, B = a[e[0]], a[e[1]]
        dashed = len(e) > 3 and e[3]
        dash = ' stroke-dasharray="6 4"' if dashed else ""
        ax, ay, bx, by = A["cx"], A["cy"], B["cx"], B["cy"]
        if abs(bx - ax) >= abs(by - ay):
            x1 = A["x"] + A["w"] if bx > ax else A["x"]
            x2 = B["x"] if bx > ax else B["x"] + B["w"]
            mid = (x1 + x2) / 2
            d = f"M {x1} {ay} H {mid} V {by} H {x2}"
        else:
            y1 = A["y"] + A["h"] if by > ay else A["y"]
            y2 = B["y"] if by > ay else B["y"] + B["h"]
            mid = (y1 + y2) / 2
            d = f"M {ax} {y1} V {mid} H {bx} V {y2}"
        parts.append(f'<path d="{d}" fill="none" stroke="#666" stroke-width="1.3"{dash} '
                     f'marker-end="url(#arrow)"/>')
        if e[2]:
            parts.append(f'<text x="{bx}" y="{by - 6}" font-family="sans-serif" '
                         f'font-size="10" fill="#555" text-anchor="end">'
                         f'{html.escape(e[2])}</text>')
    for n in pg["nodes"]:
        nid, kind = n[0], n[1]
        A = a[nid]
        x, y, w, h = A["x"], A["y"], A["w"], A["h"]
        text = n[6]
        fill, stroke, fam, size, weight = SVG[kind]
        dashed = ' stroke-dasharray="5 4"' if kind == "note" else ""
        rx = 6 if kind in ("reg", "truth") else 0
        sw = 2 if kind == "truth" else 1.2
        parts.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{rx}" '
                     f'fill="{fill}" stroke="{stroke}" stroke-width="{sw}"{dashed}/>')
        lines = text.split("\n")
        lh = size + 3.5
        font = ('"Courier New", monospace' if fam == "mono"
                else 'sans-serif')
        top = y + (34 if kind == "lane" else 10)
        for i, line in enumerate(lines):
            ty = top + i * lh
            w_attr = ' font-weight="bold"' if (weight == "bold" and i == 0) or kind == "lane" else ""
            parts.append(f'<text x="{x + 10}" y="{ty}" '
                         f'font-family="{html.escape(font)}" '
                         f'font-size="{size}"{w_attr} fill="#222">'
                         f'{html.escape(line)}</text>')
    parts.append('</g>')
    return "\n".join(parts)


def main():
    with open(DATA, encoding="utf-8") as fh:
        data = json.load(fh)
    pages = [build_page(data[k]) for k in data]
    with open(OUT_DRAWIO, "w", encoding="utf-8") as fh:
        fh.write(drawio_xml(pages))
    width = max(p["w"] for p in pages)
    total = sum(p["h"] + 30 for p in pages) + 20
    body = []
    off = 20
    for pg in pages:
        body.append(svg_page(pg, off))
        off += pg["h"] + 30
    doc = (f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{total}" '
           f'viewBox="0 0 {width} {total}">\n'
           '<defs><marker id="arrow" viewBox="0 0 10 10" refX="9" refY="5" '
           'markerWidth="7" markerHeight="7" orient="auto-start-reverse">'
           '<path d="M 0 0 L 10 5 L 0 10 z" fill="#666"/></marker></defs>\n'
           f'<rect width="{width}" height="{total}" fill="#ffffff"/>\n'
           + "\n".join(body) + "\n</svg>\n")
    with open(OUT_SVG, "w", encoding="utf-8") as fh:
        fh.write(doc)
    print("wrote", OUT_DRAWIO)
    print("wrote", OUT_SVG, f"({len(pages)} pages)")


if __name__ == "__main__":
    main()
