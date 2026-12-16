#!/usr/bin/env python3
"""Gera os 24 infograficos SVG do germinaFlow + indice.html + catalogo.

Uso:  python3 generate_infographics.py
Saida: ../svg/inf-NN-<slug>.svg, ../indice.html,
       ../catalogo-infograficos.csv
Atlas: build_atlas.py (requer cairosvg + pypdf).
"""
import csv
import html
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import diagrams as dg
from content import EXTRA, INFOGRAPHICS, SEE_ALSO, THEMES
from svgkit import CW, H, INK, LIGHT_BG, MARGIN, MUTED, OI, RULE, W, Doc, wrap

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
SVG_DIR = os.path.join(ROOT, "svg")
VERSION = "0.5.0"
DATE = "2026-12-14"
TOTAL = len(INFOGRAPHICS)

DIAGRAMS = {
    "timeline": lambda d, y, kw: dg.timeline_censor(d, y),
    "design": lambda d, y, kw: dg.design_layouts(d, y),
    "pseudo": lambda d, y, kw: dg.pseudo(d, y),
    "curve_deb": lambda d, y, kw: dg.curve_deb(d, y),
    "curves_two": lambda d, y, kw: dg.curves_two(d, y, **kw),
    "plateau": lambda d, y, kw: dg.plateau(d, y),
    "hydro": lambda d, y, kw: dg.hydro_panels(d, y),
    "seedling": lambda d, y, kw: dg.seedling(d, y),
    "hbars": lambda d, y, kw: dg.hbars(d, y, **kw),
    "forest": lambda d, y, kw: dg.forest(d, y, **kw),
    "power": lambda d, y, kw: dg.power_curve(d, y, **kw),
    "boxes_row": lambda d, y, kw: dg.boxes_row(d, y, **kw),
    "boxes_grid": lambda d, y, kw: dg.boxes_grid(d, y, **kw),
    "checklist": lambda d, y, kw: dg.checklist(d, y, **kw),
    "table": lambda d, y, kw: dg.table_schematic(d, y, **kw),
}


def filename(info):
    return f"inf-{info['num']:02d}-{info['slug']}.svg"


TEXT_COLOR = {"#56B4E9": "#1F7FB8", "#E69F00": "#A66E00",
              "#CC79A7": "#A85B8A"}


def render(info, related=True):
    color = THEMES[info["theme"]]
    tcolor = TEXT_COLOR.get(color, color)
    doc = Doc()
    # cabecalho
    doc.rect(0, 0, W, 14, fill=color)
    doc.text(MARGIN, 58, f"INFOGRAFICO {info['num']:02d} / {TOTAL}",
             size=20, weight="bold")
    doc.text(W - MARGIN, 58, info["theme"], size=20, weight="bold",
             fill=tcolor, anchor="end")
    y = 118
    for ln in wrap(info["title"], 37, CW):
        doc.text(MARGIN, y, ln, size=37, weight="bold")
        y += 46
    y += 2
    for ln in wrap(info["subtitle"], 21, CW):
        doc.text(MARGIN, y, ln, size=21, fill=MUTED, style="italic")
        y += 29
    y += 16
    doc.line(MARGIN, y, W - MARGIN, y, stroke=RULE, sw=2)
    y += 40
    blocks = list(info["blocks"])
    extra = EXTRA.get(info["num"], [])
    if extra:
        pos = len(blocks) - 1 if blocks and blocks[-1][0] == "callout" \
            else len(blocks)
        blocks = blocks[:pos] + extra + blocks[pos:]
    blocks = blocks + ([("related", info)] if related else [])
    # move related para antes do callout final
    if len(blocks) >= 2 and blocks[-2][0] == "callout":
        blocks[-2], blocks[-1] = blocks[-1], blocks[-2]
    for block in blocks:
        kind = block[0]
        if kind == "sec":
            y += doc.section(MARGIN, y, block[1], tcolor) + 10
        elif kind == "para":
            y += doc.para(MARGIN, y, block[1], size=21, leading=31) + 18
        elif kind == "bullets":
            y += doc.bullets(MARGIN, y, block[1], size=21, leading=31,
                             bullet_color=tcolor) + 16
        elif kind == "callout":
            lines = wrap(block[1], 20, CW - 120)
            h = len(lines) * 29 + 36
            doc.rect(MARGIN, y, CW, h, fill=LIGHT_BG, stroke=color, sw=2,
                     r=10)
            doc.rect(MARGIN, y, 10, h, fill=color, r=4)
            doc.para(MARGIN + 32, y + 38, block[1], size=20,
                     max_w=CW - 120, leading=29, weight="bold")
            y += h + 18
        elif kind == "related":
            y += doc.section(MARGIN, y, "FUNCOES RELACIONADAS", tcolor) + 6
            x = MARGIN
            for fn in [f.strip() for f in info["funcoes"].split(";")]:
                wch = int(len(fn) * 10.2) + 30
                if x + wch > W - MARGIN:
                    x = MARGIN
                    y += 52
                doc.rect(x, y, wch, 40, fill="#FFFFFF", stroke=tcolor,
                         sw=1.8, r=8)
                doc.text(x + wch / 2, y + 27, fn, size=17, weight="bold",
                         fill=tcolor, anchor="middle")
                x += wch + 14
            y += 58
            refs = ", ".join(str(n) for n in SEE_ALSO.get(info["num"], []))
            if refs:
                doc.text(MARGIN, y, f"Ver tambem: infografico(s) {refs}.",
                         size=17, fill=MUTED)
                y += 36
        elif kind == "diagram":
            y += DIAGRAMS[block[1]](doc, y, block[2]) + 16
        else:
            raise ValueError(kind)
    # rodape: selo + fonte + funcoes
    quant = info["tipo"] == "quantitativo"
    foot_y = H - 218 if quant else H - 164
    if os.environ.get("GF_DEBUG_Y"):
        print(f"  y_fim={y:.0f} limite={foot_y - 12}")
    if y > foot_y - 12 and related:
        return render(info, related=False)
    if y > foot_y - 12:
        raise ValueError(f"inf {info['num']}: conteudo estoura "
                         f"(y={y:.0f} > {foot_y - 12})")
    doc.line(MARGIN, foot_y, W - MARGIN, foot_y, stroke=RULE, sw=2)
    badge = "QUANTITATIVO" if quant else "ESQUEMATICO"
    badge_color = OI["bluish_green"] if quant else MUTED
    doc.rect(MARGIN, foot_y + 16, 210, 36, fill=badge_color, r=8)
    doc.text(MARGIN + 105, foot_y + 41, badge, size=18, weight="bold",
             fill="#FFFFFF", anchor="middle")
    note = ("Numeros congelados dos relatorios das Fases 2-6; fonte "
            "abaixo e no catalogo." if quant else
            "Diagrama conceitual: sem valores numericos de ensaio.")
    doc.text(MARGIN + 230, foot_y + 41, note, size=17, fill=MUTED)
    if quant:
        doc.para(MARGIN, foot_y + 82, "Fonte: " + info["fonte"], size=15,
                 leading=20, fill=MUTED)
    funcs = info["funcoes"]
    if len(funcs) > 92:
        funcs = funcs[:89].rsplit(";", 1)[0] + "; ... (catalogo)"
    doc.text(MARGIN, H - 24, f"germinaFlow {VERSION} - {funcs}",
             size=15, fill=MUTED)
    doc.text(W - MARGIN, H - 24, DATE, size=15, fill=MUTED, anchor="end")
    return doc.svg()


def write_index(infos):
    cards = []
    for info in infos:
        color = THEMES[info["theme"]]
        fn = filename(info)
        badge = info["tipo"].upper()
        src = (f'<p class="src">Fonte: {html.escape(info["fonte"])}</p>'
               if info["fonte"] else "")
        cards.append(
            f'<div class="card"><a href="svg/{fn}">'
            f'<img src="svg/{fn}" alt="Infografico {info["num"]:02d}: '
            f'{html.escape(info["title"])}"></a><div class="body">'
            f'<span class="chip" style="background:{color}">'
            f'{info["num"]:02d}</span> <span class="theme">'
            f'{html.escape(info["theme"])}</span> '
            f'<span class="badge">{badge}</span>'
            f'<h2><a href="svg/{fn}">{html.escape(info["title"])}</a></h2>'
            f'<p>{html.escape(info["subtitle"])}</p>'
            f'<p class="meta">Funcoes: {html.escape(info["funcoes"])}</p>'
            f'{src}</div></div>')
    nq = sum(1 for i in infos if i["tipo"] == "quantitativo")
    page = f"""<!DOCTYPE html>
<html lang="pt-BR">
<head>
<meta charset="utf-8">
<title>Infograficos — germinaFlow {VERSION}</title>
<style>
body {{ font-family: DejaVu Sans, sans-serif; margin: 0 auto; max-width: 1100px;
  padding: 24px; color: #1a1a1a; }}
h1 {{ font-size: 28px; }} p.lead {{ color: #555; }}
.card {{ display: flex; gap: 20px; border: 1px solid #ccc; border-radius: 10px;
  padding: 16px; margin: 18px 0; }}
.card img {{ width: 220px; border: 1px solid #ddd; border-radius: 6px; }}
.chip {{ color: #fff; font-weight: bold; padding: 2px 8px; border-radius: 6px; }}
.theme {{ font-weight: bold; }} .badge {{ background: #eee; padding: 2px 8px;
  border-radius: 6px; font-size: 13px; }}
h2 {{ font-size: 20px; margin: 8px 0 4px; }} h2 a {{ color: #0072B2; }}
.meta {{ font-size: 14px; color: #555; }} .src {{ font-size: 13px; color: #555; }}
</style>
</head>
<body>
<h1>Infograficos — germinaFlow {VERSION}</h1>
<p class="lead">{TOTAL} infograficos SVG editaveis (Fase 7B). Diagramas
conceituais estao marcados como ESQUEMATICO; os {nq} quantitativos usam
somente numeros congelados dos relatorios das Fases 2-6 e citam a fonte
no proprio infografico e no catalogo
(<a href="catalogo-infograficos.csv">catalogo-infograficos.csv</a>). Atlas em
PDF: <a href="atlas-infograficos.pdf">atlas-infograficos.pdf</a>
({TOTAL} paginas A4, uma por infografico).</p>
{''.join(cards)}
<p class="meta">Gerado por scripts/generate_infographics.py ·
germinaFlow {VERSION} · {DATE}</p>
</body>
</html>
"""
    with open(os.path.join(ROOT, "indice.html"), "w", encoding="utf-8") as fh:
        fh.write(page)


def write_catalog(infos):
    path = os.path.join(ROOT, "catalogo-infograficos.csv")
    with open(path, "w", newline="", encoding="utf-8") as fh:
        wr = csv.writer(fh)
        wr.writerow(["numero", "tema", "titulo", "tipo", "fonte_do_numero",
                     "funcoes_relacionadas", "vinhetas_vinculadas",
                     "arquivo_svg"])
        for info in infos:
            wr.writerow([info["num"], info["theme"], info["title"],
                         info["tipo"], info["fonte"], info["funcoes"],
                         info["vinhetas"], f"svg/{filename(info)}"])


def main():
    os.makedirs(SVG_DIR, exist_ok=True)
    for info in INFOGRAPHICS:
        svg = render(info)
        with open(os.path.join(SVG_DIR, filename(info)), "w",
                  encoding="utf-8") as fh:
            fh.write(svg)
        print(f"{info['num']:02d} {info['tipo'][:5]} {filename(info)}")
    write_index(INFOGRAPHICS)
    write_catalog(INFOGRAPHICS)
    nq = sum(1 for i in INFOGRAPHICS if i["tipo"] == "quantitativo")
    print(f"OK: {TOTAL} infograficos ({nq} quantitativos, "
          f"{TOTAL - nq} esquematicos) + indice.html + catalogo")


if __name__ == "__main__":
    main()
