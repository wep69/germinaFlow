#!/usr/bin/env python3
"""Diagramas dos infograficos do germinaFlow (SVG, paleta Okabe-Ito).

Diagramas esquematicos nao carregam valores numericos inventados:
eixos sem graduacao e curvas qualitativas, marcados como ESQUEMATICO
no cabecalho/rodape do infografico. Diagramas quantitativos recebem
somente numeros congelados dos relatorios das Fases 2-6.
"""
import math

from svgkit import CW, INK, LIGHT_BG, MARGIN, MUTED, OI, RULE

BLUE, ORANGE, GREEN = OI["blue"], OI["orange"], OI["bluish_green"]
VERM, PURPLE, SKY = OI["vermillion"], OI["reddish_purple"], OI["sky_blue"]


def sigmoid_pts(x0, y0, w, h, d=0.85, e=0.45, b=7.0, tmax=1.0):
    pts = []
    for i in range(61):
        t = tmax * i / 60
        f = d / (1 + math.exp(-b * (t - e)))
        pts.append((x0 + w * t, y0 + h * (1 - f)))
    return pts


def axes(doc, x, y, w, h, xlabel="", ylabel=""):
    doc.line(x, y, x, y + h, stroke=MUTED, sw=1.5)
    doc.line(x, y + h, x + w, y + h, stroke=MUTED, sw=1.5)
    if xlabel:
        doc.text(x + w / 2, y + h + 30, xlabel, size=17, fill=MUTED, anchor="middle")
    if ylabel:
        doc.text(x - 8, y + 14, ylabel, size=17, fill=MUTED, anchor="end")


def panel(doc, x, y, w, h):
    doc.rect(x, y, w, h, fill=LIGHT_BG, stroke=RULE, sw=1, r=10)


def hbars(doc, y, rows, xmax=1.0, ref=None, ref_label="", fmt="{:.3f}"):
    """Barras horizontais quantitativas. rows: (rotulo, valor, cor)."""
    x0, lab_w = MARGIN, 430
    bx, bw = x0 + lab_w, CW - lab_w - 110
    yy = y
    for label, val, color in rows:
        doc.text(x0, yy + 22, label, size=18)
        doc.rect(bx, yy, bw, 34, fill="#EEEEEE", r=4)
        doc.rect(bx, yy, max(2, bw * min(val, xmax) / xmax), 34, fill=color, r=4)
        doc.text(bx + bw + 12, yy + 22, fmt.format(val).replace(".", ","),
                 size=18, weight="bold")
        yy += 54
    if ref is not None:
        rx = bx + bw * ref / xmax
        doc.line(rx, y - 8, rx, yy - 14, stroke=VERM, sw=2.5, dash="6 4")
        doc.text(rx, yy + 14, ref_label, size=16, fill=VERM, anchor="middle",
                 weight="bold")
        yy += 22
    return yy - y + 6


def boxes_row(doc, y, items, h=142):
    """items: (titulo, texto, cor). Caixas lado a lado com setas."""
    n = len(items)
    gap = 34
    w = (CW - gap * (n - 1)) / n
    x = MARGIN
    for i, (title, text, color) in enumerate(items):
        panel(doc, x, y, w, h)
        doc.rect(x, y, w, 8, fill=color, r=3)
        doc.para(x + 14, y + 38, title, size=18, max_w=w - 28, weight="bold",
                 leading=23)
        doc.para(x + 14, y + 68, text, size=17, max_w=w - 28, leading=23,
                 fill=MUTED)
        if i < n - 1:
            doc.arrow(x + w + 4, y + h / 2, x + w + gap - 4, y + h / 2,
                      stroke=MUTED, sw=2.5)
        x += w + gap
    return h + 14


def boxes_grid(doc, y, items, cols=3, h=128):
    gap = 22
    w = (CW - gap * (cols - 1)) / cols
    rows = math.ceil(len(items) / cols)
    for i, (title, text, color) in enumerate(items):
        x = MARGIN + (i % cols) * (w + gap)
        yy = y + (i // cols) * (h + gap)
        panel(doc, x, yy, w, h)
        doc.rect(x, yy, w, 8, fill=color, r=3)
        th = doc.para(x + 14, yy + 36, title, size=18, max_w=w - 28,
                      weight="bold", leading=22)
        doc.para(x + 14, yy + 36 + th + 2, text, size=17, max_w=w - 28,
                 leading=23, fill=MUTED)
    return rows * h + (rows - 1) * gap + 14


def dish(doc, cx, cy, r, germinated, total=12, color=BLUE):
    doc.circle(cx, cy, r, "#FFFFFF", stroke=MUTED, sw=2)
    for i in range(total):
        ang = 2 * math.pi * i / total
        rr = r * (0.45 if i % 2 else 0.72)
        sx, sy = cx + rr * math.cos(ang), cy + rr * math.sin(ang)
        if i < germinated:
            doc.circle(sx, sy, 6, color)
            doc.line(sx, sy, sx + 8, sy - 10, stroke=GREEN, sw=2.5)
        else:
            doc.circle(sx, sy, 6, "#FFFFFF", stroke=MUTED, sw=1.5)


def curve_deb(doc, y):
    x, w, h = MARGIN + 90, CW - 220, 330
    panel(doc, MARGIN, y, CW, h + 70)
    axes(doc, x, y + 24, w, h, xlabel="tempo desde a semeadura",
         ylabel="F(t)")
    d, e = 0.82, 0.42
    doc.polyline(sigmoid_pts(x, y + 24, w, h, d=d, e=e), stroke=BLUE, sw=4)
    yplat = y + 24 + h * (1 - d)
    doc.line(x, yplat, x + w, yplat, stroke=VERM, sw=2, dash="7 5")
    doc.text(x + w - 6, yplat - 12, "d = fracao germinavel (plato)",
             size=18, fill=VERM, anchor="end", weight="bold")
    xe = x + w * e
    ye = y + 24 + h * (1 - d / 2)
    doc.line(xe, y + 24 + h, xe, ye, stroke=GREEN, sw=2, dash="7 5")
    doc.circle(xe, ye, 7, GREEN)
    doc.text(xe + 14, ye + 44, "e = mediana do modelo (T50 de d)",
             size=18, fill=GREEN, weight="bold")
    doc.text(x + w * 0.60, y + 24 + h * 0.62,
             "b = inclinacao (uniformidade)", size=18, fill=BLUE,
             weight="bold")
    doc.text(x + w - 6, y + 24 + h - 14, "1 - d nunca germina",
             size=17, fill=MUTED, anchor="end", style="italic")
    return h + 84


def curves_two(doc, y, labels=("celula A", "celula B")):
    x, w, h = MARGIN + 90, CW - 220, 300
    panel(doc, MARGIN, y, CW, h + 70)
    axes(doc, x, y + 24, w, h, xlabel="tempo", ylabel="F(t)")
    doc.polyline(sigmoid_pts(x, y + 24, w, h, d=0.88, e=0.34), stroke=BLUE, sw=4)
    doc.polyline(sigmoid_pts(x, y + 24, w, h, d=0.62, e=0.58), stroke=VERM,
                 sw=4, dash="10 6")
    doc.text(x + w * 0.72, y + 24 + h * 0.10, labels[0], size=19, fill=BLUE,
             weight="bold")
    doc.text(x + w * 0.60, y + 24 + h * 0.90, labels[1], size=19, fill=VERM,
             weight="bold")
    return h + 84


def timeline_censor(doc, y):
    panel(doc, MARGIN, y, CW, 300)
    x0, x1, yy = MARGIN + 70, MARGIN + CW - 70, y + 120
    doc.arrow(x0, yy, x1, yy, stroke=MUTED, sw=2.5)
    insp = [0.02, 0.22, 0.42, 0.62, 0.82]
    for i, f in enumerate(insp):
        xx = x0 + (x1 - x0) * f
        doc.line(xx, yy - 16, xx, yy + 16, stroke=BLUE, sw=3)
        doc.text(xx, yy + 46, f"insp. {i + 1}", size=16, fill=BLUE,
                 anchor="middle")
    # intervalo de censura de uma semente
    a, b = x0 + (x1 - x0) * 0.22, x0 + (x1 - x0) * 0.42
    doc.rect(a, yy - 62, b - a, 30, fill=SKY, opacity=0.55, r=5)
    doc.text((a + b) / 2, yy - 72, "germinou entre insp. 2 e 3",
             size=17, anchor="middle", weight="bold", fill=BLUE)
    doc.text((a + b) / 2, yy - 42, "(censura intervalar)", size=15,
             anchor="middle", fill=MUTED)
    # nao germinadas -> Inf
    xx = x0 + (x1 - x0) * 0.82
    doc.rect(xx, yy - 62, x1 - xx, 30, fill=ORANGE, opacity=0.6, r=5)
    doc.text((xx + x1) / 2, yy - 72, "nao germinou: t_end = Inf",
             size=17, anchor="middle", weight="bold", fill=VERM)
    doc.text(MARGIN + 24, y + 252,
             "Contagem parcial por intervalo; a linha final Inf e obrigatoria.",
             size=18, fill=MUTED)
    doc.text(MARGIN + 24, y + 280,
             "Nao e acumulado: cada semente entra uma unica vez.",
             size=18, fill=MUTED)
    return 314


def design_layouts(doc, y):
    panel(doc, MARGIN, y, CW, 330)
    titles = [("DIC", BLUE), ("DBC", GREEN), ("Fatorial", PURPLE)]
    colw = CW / 3
    for k, (title, color) in enumerate(titles):
        cx = MARGIN + colw * k + colw / 2
        doc.text(cx, y + 42, title, size=21, weight="bold", fill=color,
                 anchor="middle")
        for r in range(3):
            for c in range(3):
                xx = cx - 108 + c * 76
                yy = y + 76 + r * 76
                if k == 0:
                    idx = [[0, 1, 2], [2, 0, 1], [1, 2, 0]][r][c]
                    fill = [BLUE, VERM, GREEN][idx]
                    lab = "ABC"[idx]
                elif k == 1:
                    fill = [BLUE, VERM, GREEN][c]
                    lab = "ABC"[c]
                else:
                    fill = [BLUE, SKY, PURPLE, ORANGE, GREEN, VERM][(r * 3 + c) % 6]
                    lab = f"{'AB'[r % 2]}{c + 1}"
                doc.rect(xx, yy, 62, 62, fill=fill, opacity=0.75, r=8)
                doc.text(xx + 31, yy + 40, lab, size=19, weight="bold",
                         fill="#FFFFFF", anchor="middle")
            if k == 1:
                doc.text(cx - 128, y + 76 + r * 76 + 40, f"B{r + 1}", size=16,
                         fill=MUTED, anchor="middle")
    doc.text(MARGIN + CW / 2, y + 318,
             "Cada quadrado = 1 unidade experimental (placa, bandeja, rolo, parcela)",
             size=17, fill=MUTED, anchor="middle")
    return 344


def pseudo(doc, y):
    panel(doc, MARGIN, y, CW, 330)
    # esquerda: muitas sementes, poucas placas
    doc.text(MARGIN + 270, y + 44, "ERRADO: n = sementes", size=20,
             weight="bold", fill=VERM, anchor="middle")
    for i, g in enumerate([9, 3]):
        dish(doc, MARGIN + 150 + i * 240, y + 150, 92, g, color=VERM)
    doc.text(MARGIN + 270, y + 284, "sementes da mesma placa nao sao",
             size=17, fill=MUTED, anchor="middle")
    doc.text(MARGIN + 270, y + 308, "replicas independentes", size=17,
             fill=MUTED, anchor="middle")
    doc.line(MARGIN + CW / 2, y + 24, MARGIN + CW / 2, y + 306,
             stroke=RULE, sw=2)
    doc.text(MARGIN + CW / 2 + 270, y + 44, "CERTO: n = unidades", size=20,
             weight="bold", fill=GREEN, anchor="middle")
    for i, g in enumerate([9, 7, 4, 6]):
        dish(doc, MARGIN + CW / 2 + 120 + (i % 2) * 260,
             y + 112 + (i // 2) * 118, 50, g, color=BLUE)
    doc.text(MARGIN + CW / 2 + 270, y + 308,
             "incerteza entre unidades, nunca dentro delas", size=17,
             fill=MUTED, anchor="middle")
    return 344


def table_schematic(doc, y, header, rows, col_frac=None):
    n = len(header)
    col_frac = col_frac or [1 / n] * n
    xs = [MARGIN]
    for f in col_frac:
        xs.append(xs[-1] + CW * f)
    rh = 44
    doc.rect(MARGIN, y, CW, rh, fill=BLUE, r=6)
    for i, htxt in enumerate(header):
        doc.text(xs[i] + 14, y + 30, htxt, size=17, weight="bold",
                 fill="#FFFFFF")
    yy = y + rh
    for r, row in enumerate(rows):
        if r % 2 == 0:
            doc.rect(MARGIN, yy, CW, rh, fill=LIGHT_BG)
        for i, val in enumerate(row):
            doc.text(xs[i] + 14, yy + 30, str(val), size=17,
                     fill=VERM if str(val) in ("Inf", "NA") else INK,
                     weight="bold" if str(val) in ("Inf", "NA") else "normal")
        yy += rh
    doc.rect(MARGIN, y, CW, yy - y, fill="none", stroke=RULE, sw=1.5, r=6)
    return yy - y + 14


def forest(doc, y, rows, ref=1.0, xlabel=""):
    """rows: (rotulo, estimativa, inf, sup, cor) em escala linear simples."""
    x0, lab_w = MARGIN, 360
    bx, bw = x0 + lab_w, CW - lab_w - 60
    vals = [r[3] for r in rows] + [ref]
    lo = min([r[2] for r in rows] + [ref])
    hi = max(vals)
    pad = (hi - lo) * 0.12 or 0.1
    lo, hi = lo - pad, hi + pad

    def X(v):
        return bx + bw * (v - lo) / (hi - lo)

    yy = y
    for label, est, a, b, color in rows:
        doc.text(x0, yy + 8, label, size=18)
        doc.line(X(a), yy, X(b), yy, stroke=color, sw=3.5)
        doc.line(X(a), yy - 9, X(a), yy + 9, stroke=color, sw=3)
        doc.line(X(b), yy - 9, X(b), yy + 9, stroke=color, sw=3)
        doc.circle(X(est), yy, 8, color)
        yy += 52
    doc.line(X(ref), y - 22, X(ref), yy - 30, stroke=VERM, sw=2.5, dash="6 4")
    doc.text(X(ref), yy + 2, f"referencia = {ref:g}".replace(".", ","),
             size=16, fill=VERM, anchor="middle", weight="bold")
    if xlabel:
        doc.text(bx + bw / 2, yy + 30, xlabel, size=16, fill=MUTED,
                 anchor="middle")
        yy += 28
    return yy - y + 16


def plateau(doc, y):
    x, w, h = MARGIN + 90, CW - 220, 300
    panel(doc, MARGIN, y, CW, h + 70)
    axes(doc, x, y + 24, w, h, xlabel="tempo (ensaio truncado x completo)",
         ylabel="F(t)")
    doc.polyline(sigmoid_pts(x, y + 24, w, h, d=0.85, e=0.40), stroke=BLUE, sw=4)
    doc.polyline(sigmoid_pts(x, y + 24, w, h, d=1.0, e=0.55, b=4.2),
                 stroke=VERM, sw=3.5, dash="10 6")
    xt = x + w * 0.45
    doc.line(xt, y + 24, xt, y + 24 + h, stroke=MUTED, sw=2, dash="5 5")
    doc.text(xt - 10, y + 52, "fim do ensaio curto", size=17, fill=MUTED,
             anchor="end", weight="bold")
    doc.text(x + w * 0.97, y + 24 + h * 0.10, "plato observado: d identificado",
             size=18, fill=BLUE, anchor="end", weight="bold")
    doc.text(x + w * 0.97, y + 24 + h * 0.64,
             "sem plato: d extrapola (tracejado)", size=18, fill=VERM,
             anchor="end", weight="bold")
    return h + 84


def hydro_panels(doc, y):
    panel(doc, MARGIN, y, CW, 360)
    # esquerda: taxa x psi
    x, w, h = MARGIN + 80, 420, 240
    doc.text(x + w / 2, y + 40, "Hidrotempo", size=20, weight="bold",
             fill=BLUE, anchor="middle")
    axes(doc, x, y + 60, w, h, xlabel="potencial hidrico Psi (MPa)",
         ylabel="taxa 1/t50")
    pts = [(x + w * f, y + 60 + h * (1 - max(0, (f - 0.18)) * 1.15))
           for f in [0.18, 0.4, 0.6, 0.8, 0.97]]
    doc.polyline(pts, stroke=BLUE, sw=4)
    for px, py in pts:
        doc.circle(px, py, 7, BLUE)
    doc.line(x + w * 0.18, y + 60 + h, x + w * 0.18, y + 60 + h - 60,
             stroke=VERM, sw=2, dash="6 4")
    doc.text(x + w * 0.18, y + 60 + h + 56, "Psi_b(50)", size=17, fill=VERM,
             anchor="middle", weight="bold")
    # direita: taxa x T
    x2 = MARGIN + CW - 500
    doc.text(x2 + w / 2, y + 40, "Termotempo (subotimo)", size=20,
             weight="bold", fill=GREEN, anchor="middle")
    axes(doc, x2, y + 60, w, h, xlabel="temperatura T", ylabel="taxa 1/t50")
    pts2 = [(x2 + w * f, y + 60 + h * (1 - max(0, (f - 0.15)) * 1.05))
            for f in [0.15, 0.4, 0.65, 0.9]]
    doc.polyline(pts2, stroke=GREEN, sw=4)
    for px, py in pts2:
        doc.circle(px, py, 7, GREEN)
    doc.line(x2 + w * 0.15, y + 60 + h, x2 + w * 0.15, y + 60 + h - 60,
             stroke=VERM, sw=2, dash="6 4")
    doc.text(x2 + w * 0.15, y + 60 + h + 56, "T_b", size=17, fill=VERM,
             anchor="middle", weight="bold")
    return 374


def seedling(doc, y):
    panel(doc, MARGIN, y, CW, 340)
    cx, base = MARGIN + 300, y + 190
    doc.line(MARGIN + 60, base, MARGIN + 540, base, stroke=MUTED, sw=2,
             dash="7 5")
    doc.text(MARGIN + 60, base - 12, "superficie", size=16, fill=MUTED)
    # parte aerea
    doc.polyline([(cx, base), (cx - 6, base - 90), (cx - 30, base - 140)],
                 stroke=GREEN, sw=5)
    doc.polyline([(cx, base), (cx + 10, base - 100), (cx + 44, base - 128)],
                 stroke=GREEN, sw=5)
    doc.circle(cx, base - 6, 10, ORANGE)
    # raiz
    for dx, dy in [(-46, 96), (-14, 122), (22, 110), (52, 84)]:
        doc.polyline([(cx, base), (cx + dx * 0.4, base + dy * 0.55),
                      (cx + dx, base + dy)], stroke=OI["orange"], sw=4)
    doc.text(cx - 285, base - 110, "parte aerea (shoot)", size=19,
             fill=GREEN, weight="bold")
    doc.text(cx + 120, base + 96, "raiz (root)", size=19, fill=VERM,
             weight="bold")
    doc.para(MARGIN + 620, y + 66,
             "growth = 100 x (0,9 raiz + 0,1 parte aerea)",
             size=19, max_w=CW - 660, leading=26, weight="bold", fill=BLUE)
    doc.para(MARGIN + 620, y + 128,
             "vigor = 0,7 growth + 0,3 uniformidade",
             size=19, max_w=CW - 660, leading=26, weight="bold", fill=BLUE)
    doc.para(MARGIN + 620, y + 196,
             "Indices de Sako/Castan como no SeedCalc, agregados por "
             "unidade experimental: plântulas sao individuos medidos, "
             "nunca replicas.",
             size=18, max_w=CW - 660, leading=26, fill=MUTED)
    return 354


def power_curve(doc, y, series, xlabel, ylabel="poder"):
    """series: lista de (rotulo, [(x, poder)], cor). x categorico numerico."""
    x, w, h = MARGIN + 90, CW - 240, 310
    panel(doc, MARGIN, y, CW, h + 96)
    axes(doc, x, y + 24, w, h, ylabel=ylabel)
    xs = sorted({p[0] for _, pts, _ in series for p in pts})
    xlo, xhi = min(xs), max(xs)

    def X(v):
        return x + w * (v - xlo) / (xhi - xlo) if xhi > xlo else x + w / 2

    def Y(v):
        return y + 24 + h * (1 - v)

    doc.line(x, Y(0.8), x + w, Y(0.8), stroke=MUTED, sw=2, dash="6 4")
    doc.text(x + 8, Y(0.8) - 10, "alvo 0,80", size=16, fill=MUTED)
    for v in xs:
        doc.text(X(v), y + 24 + h + 28, f"{v:g}", size=16, fill=MUTED,
                 anchor="middle")
    for label, pts, color in series:
        doc.polyline([(X(a), Y(b)) for a, b in pts], stroke=color, sw=4)
        for a, b in pts:
            doc.circle(X(a), Y(b), 8, color)
            dy = 34 if 0.65 < b < 0.78 else -18
            doc.text(X(a), Y(b) + dy, f"{b:.3f}".replace(".", ","),
                     size=17, fill=color, anchor="middle", weight="bold")
        lx, ly = X(pts[-1][0]), Y(pts[-1][1])
        doc.text(lx - 14, ly + 92, label, size=17, fill=color,
                 weight="bold", anchor="end")
    doc.text(x + w / 2, y + 24 + h + 64, xlabel, size=17, fill=MUTED,
             anchor="middle")
    return h + 110


def checklist(doc, y, items, cols=2):
    colw = CW / cols
    rows = math.ceil(len(items) / cols)
    yy = y
    for r in range(rows):
        for c in range(cols):
            i = r * cols + c
            if i >= len(items):
                break
            x = MARGIN + c * colw
            doc.rect(x, yy - 20, 26, 26, fill="#FFFFFF", stroke=GREEN, sw=2.5,
                     r=5)
            doc.polyline([(x + 5, yy - 8), (x + 11, yy - 1), (x + 22, yy - 16)],
                         stroke=GREEN, sw=3.5)
            doc.para(x + 40, yy, items[i], size=18, max_w=colw - 56,
                     leading=24)
        yy += 62
    return yy - y + 8
