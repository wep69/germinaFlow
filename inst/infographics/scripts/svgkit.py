#!/usr/bin/env python3
"""Helpers minimalistas para gerar os SVGs dos infograficos do germinaFlow.

Canvas: 1200 x 1700 px (retrato, ~A4). Fonte: DejaVu Sans.
Paleta Okabe-Ito, a mesma dos graficos do pacote (GF_plot()).
Adaptado do padrao visual dos infograficos do EcoOrd.
"""
import html
import math

W, H = 1200, 1700
MARGIN = 48
CW = W - 2 * MARGIN  # 1104

OI = {
    "blue": "#0072B2",
    "orange": "#E69F00",
    "bluish_green": "#009E73",
    "vermillion": "#D55E00",
    "reddish_purple": "#CC79A7",
    "sky_blue": "#56B4E9",
    "yellow": "#F0E442",
    "black": "#000000",
}
INK = "#1A1A1A"
MUTED = "#555555"
LIGHT_BG = "#F7F7F7"
RULE = "#CCCCCC"
FONT = "DejaVu Sans, sans-serif"


def esc(s):
    return html.escape(str(s), quote=True)


def _char_w(size):
    return 0.585 * size


def wrap(text, size, max_w):
    max_chars = max(8, int(max_w / _char_w(size)))
    words = str(text).split()
    lines, cur = [], ""
    for word in words:
        trial = (cur + " " + word).strip()
        if len(trial) <= max_chars:
            cur = trial
        else:
            if cur:
                lines.append(cur)
            while len(word) > max_chars:
                lines.append(word[:max_chars])
                word = word[max_chars:]
            cur = word
    if cur:
        lines.append(cur)
    return lines


class Doc:
    def __init__(self):
        self.parts = []

    def add(self, s):
        self.parts.append(s)

    def text(self, x, y, s, size=20, fill=INK, weight="normal", anchor="start",
             style=""):
        st = f' font-style="{style}"' if style else ""
        self.add(
            f'<text x="{x:.0f}" y="{y:.0f}" font-family="{FONT}" font-size="{size}"'
            f' fill="{fill}" font-weight="{weight}" text-anchor="{anchor}"{st}>'
            f"{esc(s)}</text>"
        )

    def para(self, x, y, text, size=20, max_w=CW, leading=None, fill=INK,
             weight="normal"):
        leading = leading or round(size * 1.45)
        lines = wrap(text, size, max_w)
        for i, ln in enumerate(lines):
            self.text(x, y + i * leading, ln, size=size, fill=fill, weight=weight)
        return len(lines) * leading

    def bullets(self, x, y, items, size=20, max_w=CW, leading=None,
                bullet_color=None, fill=INK):
        leading = leading or round(size * 1.45)
        yy = y
        for it in items:
            lines = wrap(it, size, max_w - 28)
            self.add(
                f'<circle cx="{x + 6:.0f}" cy="{yy - 6:.0f}" r="5" '
                f'fill="{bullet_color or OI["blue"]}"/>'
            )
            for i, ln in enumerate(lines):
                self.text(x + 28, yy + i * leading, ln, size=size, fill=fill)
            yy += len(lines) * leading + 6
        return yy - y

    def rect(self, x, y, w, h, fill="none", stroke="none", sw=1, r=0,
             opacity=None):
        op = f' opacity="{opacity}"' if opacity is not None else ""
        self.add(
            f'<rect x="{x:.0f}" y="{y:.0f}" width="{w:.0f}" height="{h:.0f}"'
            f' rx="{r}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"{op}/>'
        )

    def line(self, x1, y1, x2, y2, stroke=INK, sw=1.5, dash=None):
        d = f' stroke-dasharray="{dash}"' if dash else ""
        self.add(
            f'<line x1="{x1:.0f}" y1="{y1:.0f}" x2="{x2:.0f}" y2="{y2:.0f}"'
            f' stroke="{stroke}" stroke-width="{sw}"{d}/>'
        )

    def circle(self, cx, cy, r, fill, stroke="none", sw=1):
        self.add(
            f'<circle cx="{cx:.0f}" cy="{cy:.0f}" r="{r}" fill="{fill}"'
            f' stroke="{stroke}" stroke-width="{sw}"/>'
        )

    def polyline(self, pts, stroke=INK, sw=2, fill="none", dash=None):
        p = " ".join(f"{a:.0f},{b:.0f}" for a, b in pts)
        d = f' stroke-dasharray="{dash}"' if dash else ""
        self.add(
            f'<polyline points="{p}" fill="{fill}" stroke="{stroke}"'
            f' stroke-width="{sw}"{d}/>'
        )

    def arrow(self, x1, y1, x2, y2, stroke=INK, sw=2):
        self.line(x1, y1, x2, y2, stroke=stroke, sw=sw)
        ang = math.atan2(y2 - y1, x2 - x1)
        L = 12
        for da in (2.6, -2.6):
            a = ang + da
            self.line(x2, y2, x2 + L * math.cos(a), y2 + L * math.sin(a),
                      stroke=stroke, sw=sw)

    def section(self, x, y, label, color):
        self.rect(x, y - 20, 10, 24, fill=color)
        self.text(x + 20, y, label, size=21, weight="bold", fill=color)
        return 34

    def svg(self):
        body = "\n".join(self.parts)
        return (
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}"'
            f' viewBox="0 0 {W} {H}">\n'
            f'<rect width="{W}" height="{H}" fill="#FFFFFF"/>\n{body}\n</svg>\n'
        )
