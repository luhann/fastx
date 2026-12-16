#!/usr/bin/env python3
"""Replace every <text> element of a logo SVG with outlined glyphs (needs rsvg-convert).

Usage: python3 outline.py in.svg out.svg [title]
The title defaults to the plain text of the last <text> element (the package name).
Supports both single-fill <text> elements and multi-color <tspan> children.
"""
import os, re, subprocess, sys, tempfile

src_file, out_file = sys.argv[1], sys.argv[2]
src = open(src_file).read()
texts = re.findall(r"<text.*?</text>", src)
plain_last = re.sub(r"<[^>]+>", "", texts[-1]).strip()
title = sys.argv[3] if len(sys.argv) > 3 else plain_last
viewbox = re.search(r'viewBox="([^"]+)"', src).group(1)
w, h = viewbox.split()[2:]


def rgb_pct_to_hex(rgb_str):
    parts = [float(p.strip().rstrip("%")) for p in rgb_str.split(",")]
    return "#" + "".join(f"{round(p * 255 / 100):02x}" for p in parts)


with tempfile.TemporaryDirectory() as tmp:
    for i, text_el in enumerate(texts):
        default_fill_m = re.search(r'fill="([^"]+)"', text_el)
        default_fill = default_fill_m.group(1) if default_fill_m else "#000000"
        only = os.path.join(tmp, f"text{i}.svg")
        cairo = os.path.join(tmp, f"cairo{i}.svg")
        with open(only, "w") as fh:
            fh.write(
                f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="{viewbox}" '
                f'preserveAspectRatio="xMinYMin meet" width="{round(float(w))}" '
                f'height="{round(float(h))}">{text_el}</svg>'
            )
        subprocess.run(["rsvg-convert", "-f", "svg", only, "-o", cairo], check=True)
        cairo_svg = open(cairo).read()
        grouped = []
        for pm in re.finditer(r"<path\b([^>]*)/?>", cairo_svg):
            attrs = pm.group(1)
            dm = re.search(r'\bd="([^"]+)"', attrs)
            if not dm:
                continue
            fm = re.search(r'\bfill="rgb\(([^)]+)\)"', attrs)
            fill = rgb_pct_to_hex(fm.group(1)) if fm else default_fill
            if grouped and grouped[-1][0] == fill:
                grouped[-1][1].append(dm.group(1))
            else:
                grouped.append((fill, [dm.group(1)]))
        replacement = "\n".join(
            f'<path fill="{fill}" d="{" ".join(ds)}"/>' for fill, ds in grouped
        )
        src = src.replace(text_el, replacement, 1)

if "<title>" not in src:
    src = src.replace("<defs>", f"<title>{title}</title>\n  <defs>", 1)


def rnd(m):
    s = f"{float(m.group(0)):.2f}".rstrip("0").rstrip(".")
    return "0" if s == "-0" else s


src = re.sub(r"-?\d+\.\d+", rnd, src)  # 2 decimal places is plenty at this size
os.makedirs(os.path.dirname(os.path.abspath(out_file)), exist_ok=True)
open(out_file, "w").write(src)
