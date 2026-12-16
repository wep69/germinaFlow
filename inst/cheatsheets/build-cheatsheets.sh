#!/bin/bash
# Fase 7D — build all 8 germinaFlow cheatsheets (MD -> PDF via pandoc + xelatex).
# Usage: ./build-cheatsheets.sh
# Requires: pandoc 3.7.0.2, TinyTeX (xelatex) on PATH.
set -e
cd "$(dirname "$0")"
export PATH="$HOME/.TinyTeX/bin/x86_64-linux:$HOME/workspace/tools/pandoc-3.7.0.2/bin:$PATH"
export TMPDIR="$HOME/workspace/tmp/Rtmp" LC_ALL=C.utf8
for md in cheatsheet-*.md; do
  pdf="${md%.md}.pdf"
  pandoc "$md" --pdf-engine=xelatex --template=latex-template.tex \
    --no-highlight -o "$pdf"
  pages=$(pdfinfo "$pdf" 2>/dev/null | awk '/^Pages:/ {print $2}')
  echo "$pdf: ${pages:-?} pages"
done
