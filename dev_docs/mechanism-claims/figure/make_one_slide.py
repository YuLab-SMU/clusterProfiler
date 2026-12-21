#!/usr/bin/env python3
"""One-slide summary of the airway walkthrough (1920x1080).

Writes slides/airway-one-slide.svg and renders it to PNG with Edge.
"""
import html
import os
import subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
OUT_SVG = os.path.join(ROOT, "dev_docs/mechanism-claims/figure/slide",
                       "airway-one-slide.svg")
OUT_PNG = os.path.join(ROOT, "dev_docs/mechanism-claims/figure/slide",
                       "airway-one-slide.png")

W, H = 1920, 1080
INK = "#1f2933"
MUTED = "#5b6670"
ACCENT = "#2f6f9f"
BLUE = "#dae8fc"; BLUE_S = "#6c8ebf"
GREEN = "#d5e8d4"; GREEN_S = "#82b366"
ORANGE = "#ffe6cc"; ORANGE_S = "#d79b00"
PURPLE = "#e1d5e7"; PURPLE_S = "#9673a6"
YELLOW = "#fff2cc"; YELLOW_S = "#d6b656"
GREY = "#f2f4f6"


def esc(s):
    return html.escape(s, quote=True)


def box(x, y, w, h, fill, stroke, rx=10, sw=1.4, dashed=False):
    d = ' stroke-dasharray="7 5"' if dashed else ""
    return (f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{rx}" '
            f'fill="{fill}" stroke="{stroke}" stroke-width="{sw}"{d}/>')


def text(x, y, s, size=18, weight="normal", fill=INK, anchor="start",
         family="sans", mono=False):
    fam = '"JetBrains Mono","Courier New",monospace' if mono else "sans-serif"
    return (f'<text x="{x}" y="{y}" font-family="{html.escape(fam, quote=True)}" font-size="{size}" '
            f'font-weight="{weight}" fill="{fill}" text-anchor="{anchor}">'
            f'{esc(s)}</text>')


def lines(x, y, ss, size=16, lh=22, fill=INK, weight="normal", mono=False):
    return "\n".join(text(x, y + i * lh, s, size, weight, fill, mono=mono)
                     for i, s in enumerate(ss))


STEPS = [
    ("输入", "universe 34,436\nDE 893（↑475 / ↓418）\n活性打分用全测量向量", GREY, "#9aa5b1"),
    ("① 程序", "305 BP term\n→ reduce_redundancy\n→ 86 程序\n（成员支持 0.10–0.15）", BLUE, BLUE_S),
    ("② 候选", "活性 50 · 调用方 35\n集合 3\n→ 162 claims\n（82 driver / 80 necessity）", GREEN, GREEN_S),
    ("③ 证据", "40 行 computed\n2 个见证：\nGPSAdb 标签 + KnockTF\n（p = 4.9e-4）", ORANGE, ORANGE_S),
    ("④ 裁决", "necessity 35 support\ndriver 0 support\n1 conflict / 81 undetermined", PURPLE, PURPLE_S),
    ("⑤ 输出", "gap =\nupstreamness_not_established\n→ 一条判别实验", YELLOW, YELLOW_S),
]


def build():
    p = []
    p.append(f'<rect width="{W}" height="{H}" fill="#ffffff"/>')
    # header
    p.append(box(0, 0, W, 150, GREY, GREY, rx=0, sw=0))
    p.append(text(80, 70, "airway 实例：从 305 个 term 到一条可执行的实验", 40, "bold"))
    p.append(text(80, 115,
                  "气道平滑肌 + 地塞米松 vs control ｜ 真值 NR3C1 / GR ｜ "
                  "claims-first 机制解读（离线可复现，总墙钟 49 s）",
                  20, "normal", MUTED))

    # step cards
    x0, y0, cw, ch, gap = 80, 200, 268, 250, 32
    for i, (head, body, fill, stroke) in enumerate(STEPS):
        x = x0 + i * (cw + gap)
        p.append(box(x, y0, cw, ch, fill, stroke))
        p.append(text(x + 22, y0 + 42, head, 24, "bold"))
        p.append(lines(x + 22, y0 + 78, body.split("\n"), 15, 24, INK))
        if i < len(STEPS) - 1:
            ax = x + cw + 6
            p.append(f'<path d="M {ax} {y0 + ch / 2} H {ax + 20}" stroke="{ACCENT}" '
                     f'stroke-width="2.5" marker-end="url(#arrow)"/>')

    # result panel
    px, py, pw, ph = 80, 500, 1100, 330
    p.append(box(px, py, pw, ph, "#ffffff", "#c7ced6"))
    p.append(text(px + 26, py + 42, "裁决结果：162 条 claim", 22, "bold"))
    p.append(lines(px + 26, py + 82, [
        "necessity  80 条 → 35 support（7 个候选 × 5 个程序，每个 2 个独立见证）",
        "driver     82 条 → 0 support、1 conflict、81 undetermined",
        "账本       40 行 computed；failed / no_data / not_tested 全为 0",
    ], 17, 30, INK))
    p.append(text(px + 26, py + 196,
                  "为什么 driver 不是 support：触发条件缺 ③（specificity / chain）",
                  17, "normal", MUTED))
    p.append(text(px + 26, py + 232, "gaps = upstreamness_not_established", 19,
                  "bold", "#a15c00", mono=True))
    p.append(text(px + 26, py + 272,
                  "唯一那条 conflict 来自占位方向（旧 A 标签未保存方向），不作生物学反证",
                  15, "normal", MUTED))

    # next test panel
    qx, qy, qw, qh = 1210, 500, 630, 330
    p.append(box(qx, qy, qw, qh, YELLOW, YELLOW_S))
    p.append(text(qx + 24, qy + 40, "next test（自动生成）", 20, "bold"))
    p.append(lines(qx + 24, qy + 78, [
        "establish upstream specificity of",
        "NR3C1 for GO:0007015",
        "",
        "干预：epistasis / rescue 或 isoform",
        "      特异扰动 NR3C1",
        "读出：该程序在有/无 rescue 时的响应",
        "成立：程序按 activates 方向改变",
        "不成立：无一致改变",
    ], 15, 25, INK))

    # comparison strip
    cx, cy, cw2, ch2 = 80, 860, 1760, 130
    p.append(box(cx, cy, cw2, ch2, GREY, GREY))
    p.append(text(cx + 24, cy + 40, "与旧链的差别", 18, "bold"))
    p.append(lines(cx + 24, cy + 72, [
        "排序相同：NR3C1 活性 rank 1，score 4.200（旧 4.195）；前五名 NR3C1 / CRX / PGR / CEBPA / SON 完全一致",
        "结论不同：旧链给一个 B（“通过核验”，全语料 pass 精度 0.189）；新链给出 necessity support + driver undetermined + gap + 可执行实验",
    ], 15, 26, INK))

    # footer
    p.append(text(80, 1035,
                  "数据：airway_de_table.tsv ｜ 复跑：Rscript dev_docs/mechanism-claims/report-airway-numbers.R ｜ "
                  "图：dev_docs/mechanism-claims/figure/mechanism-claims-cases.png（第 2 页）",
                  13, "normal", "#8a949e"))

    defs = ('<defs><marker id="arrow" viewBox="0 0 10 10" refX="9" refY="5" '
            'markerWidth="7" markerHeight="7" orient="auto-start-reverse">'
            f'<path d="M 0 0 L 10 5 L 0 10 z" fill="{ACCENT}"/></marker></defs>')
    return (f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" '
            f'viewBox="0 0 {W} {H}">\n{defs}\n' + "\n".join(p) + "\n</svg>\n")


if __name__ == "__main__":
    os.makedirs(os.path.dirname(OUT_SVG), exist_ok=True)
    with open(OUT_SVG, "w", encoding="utf-8") as fh:
        fh.write(build())
    subprocess.run(["/usr/bin/microsoft-edge", "--headless", "--disable-gpu",
                    "--no-sandbox", "--hide-scrollbars", "--force-device-scale-factor=1",
                    "--window-size=1920,1080", f"--screenshot={OUT_PNG}",
                    f"file://{OUT_SVG}"], check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    print("wrote", OUT_SVG)
    print("wrote", OUT_PNG)
