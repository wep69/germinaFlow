#!/usr/bin/env python3
"""Monta o atlas PDF dos infograficos (1 pagina A4 por infografico).

Uso:  python3 build_atlas.py     (requer cairosvg + pypdf)
Le ../svg/inf-NN-*.svg, converte com cairosvg, encaixa o conteudo
(1200x1700 px) numa pagina A4 centrado e adiciona um marcador
(outline) por infografico. Saida: ../atlas-infograficos.pdf
"""
import io
import os
import re
import sys

import cairosvg
from pypdf import PdfReader, PdfWriter

HERE = os.path.dirname(os.path.abspath(__file__))
SVG_DIR = os.path.join(HERE, "..", "svg")
OUT = os.path.join(HERE, "..", "atlas-infograficos.pdf")

A4_W, A4_H = 595.28, 841.89
SVG_W, SVG_H = 1200.0, 1700.0


def main():
    files = sorted(
        (f for f in os.listdir(SVG_DIR) if f.endswith(".svg")),
        key=lambda fn: int(re.match(r"inf-(\d+)-", fn).group(1)))
    assert files, "nenhum SVG em ../svg/"
    scale = min(A4_W / SVG_W, A4_H / SVG_H)
    tx = (A4_W - SVG_W * scale) / 2
    ty = (A4_H - SVG_H * scale) / 2
    writer = PdfWriter()
    for fn in files:
        m = re.match(r"inf-(\d+)-(.+)\.svg$", fn)
        num, title = m.group(1), m.group(2).replace("-", " ")
        pdf_bytes = cairosvg.svg2pdf(url=os.path.join(SVG_DIR, fn))
        reader = PdfReader(io.BytesIO(pdf_bytes))
        assert len(reader.pages) == 1, fn
        page = writer.add_blank_page(A4_W, A4_H)
        page.merge_transformed_page(reader.pages[0],
                                    [scale, 0, 0, scale, tx, ty])
        writer.add_outline_item(f"{num} - {title}", len(writer.pages) - 1)
        print(f"{num} {title}")
    with open(OUT, "wb") as fh:
        writer.write(fh)
    print(f"OK: {OUT} ({len(files)} paginas)")


if __name__ == "__main__":
    sys.exit(main())
