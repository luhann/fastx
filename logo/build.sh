#!/bin/sh
# Rebuild the fastx hex logo.
#   logo/out/              the chosen design (SVG with live text, plus PNG preview)
#   man/figures/logo.svg   the chosen design (5c, central Helix-X with reads -> Nx) with text outlined
# Uses the patroclus design tokens. Needs python3, rsvg-convert, EB Garamond (ExtraBold)
# and IBM Plex Mono (Bold). Run from anywhere.
set -eu
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$here/out" "$here/../man/figures"
python3 -I "$here/make.py" "$here/out"
for f in "$here"/out/*.svg; do rsvg-convert -h 600 "$f" -o "${f%.svg}.png"; done
python3 -I "$here/outline.py" "$here/out/fastx-5c-reads-x-nx.svg" "$here/../man/figures/logo.svg"
echo "wrote $here/../man/figures/logo.svg"
