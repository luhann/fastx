#!/usr/bin/env python3
"""Generate the fastx hex-sticker logo as SVG, using the patroclus design tokens.

All proposals are kept below in `designs` for reference; only CHOSEN is written out.
"""
import math, os, sys

OUT = sys.argv[1]
COS30 = math.sqrt(3) / 2
W, H = 600 * COS30, 600.0
CX, CY = W / 2, H / 2

# patroclus tokens (matching lumisc/logo/make.py)
LIGHT = dict(
    bg="#fbfaf7",
    surface="#ffffff",
    soft="#f1ede4",
    text="#2c2a26",
    headline="#16140f",
    accent="#9a2233",
    cool="#2f6f9f",
    meta="#b5612f",
    line="#ddd6c8",
)
DARK = dict(
    bg="#0b0e12",
    surface="#13171c",
    soft="#191f26",
    text="#abb2b9",
    headline="#f2efe9",
    accent="#d33949",
    cool="#669ac5",
    meta="#cf7d55",
    line="#2e333b",
)
SERIF = "'EB Garamond', serif"
MONO = "'IBM Plex Mono', monospace"


def hex_pts(r, cx=CX, cy=CY):
    return [
        (cx + r * math.cos(math.radians(a)), cy + r * math.sin(math.radians(a)))
        for a in (-90, -30, 30, 90, 150, 210)
    ]


def P(pts):
    return " ".join(f"{x:.2f},{y:.2f}" for x, y in pts)


def sticker(body, bg, border, bw=16, defs=""):
    outer, inner = hex_pts(300), hex_pts(300 - bw / COS30)
    return f"""<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W:.3f} {H:.0f}" width="{W:.0f}" height="{H:.0f}">
  <defs>
    <clipPath id="hex"><polygon points="{P(inner)}"/></clipPath>{defs}
  </defs>
  <polygon points="{P(outer)}" fill="{border}"/>
  <polygon points="{P(inner)}" fill="{bg}"/>
  <g clip-path="url(#hex)">
{body}
  </g>
</svg>
"""


def wordmark(c, family=SERIF, weight=800, size=86, y=496, accent_x=True, spacing=0.5):
    if accent_x:
        label = f'fast<tspan fill="{c["accent"]}">x</tspan>'
    else:
        label = "fastx"
    return (
        f'<text x="{CX:.2f}" y="{y:.2f}" font-family="{family}" font-weight="{weight}" '
        f'font-size="{size}" letter-spacing="{spacing}" text-anchor="middle" '
        f'fill="{c["headline"]}">{label}</text>'
    )


def path_from_pts(pts):
    return "M" + " L".join(f"{x:.2f},{y:.2f}" for x, y in pts)


# ---------------------------------------------------------------- 1. DNA Helix -> Nx Contiguity Staircase
def helix_nx(c=LIGHT, border=None, accent_x=True, family=SERIF):
    out = []
    x0, x_hand, x_end = 74.0, 250.0, 440.0
    yc = 258.0
    a_left, a_right = 76.0, 112.0
    y_top = yc - a_right  # 146
    y_bot = yc + a_right  # 370

    def amp(t):
        s = t * t * (3 - 2 * t)
        return a_left + (a_right - a_left) * s

    def phi(t):
        # 1.72 half-turns ending at phi=0 (horizontal tangent at handoff!)
        # Crossings at phi = -1.5*pi (t ~ 0.128) and phi = -0.5*pi (t ~ 0.709)
        return -1.72 * math.pi * (1.0 - t)

    def strand_a(t):
        return x0 + (x_hand - x0) * t, yc - amp(t) * math.cos(phi(t))

    def strand_b(t):
        return x0 + (x_hand - x0) * t, yc + amp(t) * math.cos(phi(t))

    # Subtle chart grid behind the Nx staircase
    for frac in (0.25, 0.5, 0.75):
        gy = y_bot - frac * (y_bot - y_top)
        out.append(
            f'<line x1="{x_hand:.1f}" y1="{gy:.1f}" x2="{x_end:.1f}" y2="{gy:.1f}" '
            f'stroke="{c["line"]}" stroke-width="2" stroke-dasharray="4 5"/>'
        )

    # Nx staircase steps: (x_right, y_level)
    steps = [
        (294.0, y_top),
        (344.0, y_top + 52.0),
        (390.0, y_top + 108.0),
        (428.0, y_top + 164.0),
    ]
    step_cols = [c["cool"], c["meta"], c["accent"], c["cool"]]
    prev_x = x_hand
    out.append(
        f'<line x1="{x_hand:.1f}" y1="{y_top:.1f}" x2="{x_hand:.1f}" y2="{y_bot:.1f}" '
        f'stroke="{c["line"]}" stroke-width="2.5"/>'
    )
    for (sx, sy), col in zip(steps, step_cols):
        out.append(
            f'<rect x="{prev_x:.1f}" y="{sy:.1f}" width="{sx - prev_x:.1f}" '
            f'height="{y_bot - sy:.1f}" fill="{col}" fill-opacity="0.18"/>'
        )
        out.append(
            f'<line x1="{sx:.1f}" y1="{sy:.1f}" x2="{sx:.1f}" y2="{y_bot:.1f}" '
            f'stroke="{c["line"]}" stroke-width="2"/>'
        )
        prev_x = sx

    # Build orthogonal step path from (x_hand, y_top) down to (428, y_bot)
    ortho = [(x_hand, y_top)]
    cur_y = y_top
    for sx, sy in steps:
        if sy != cur_y:
            ortho.append((ortho[-1][0], sy))
            cur_y = sy
        ortho.append((sx, sy))
    ortho.append((steps[-1][0], y_bot))

    # Base-pair rungs inside the helix (drawn BEFORE backbones so outer tips tuck seamlessly under strands)
    rung_Specs = [
        (0.26, c["accent"], c["meta"]),
        (0.37, c["meta"], c["cool"]),
        (0.48, c["cool"], c["accent"]),
        (0.59, c["meta"], c["cool"]),
        (0.82, c["cool"], c["meta"]),
        (0.91, c["accent"], c["cool"]),
    ]
    for rt, c_top, c_bot in rung_Specs:
        xa, ya = strand_a(rt)
        xb, yb = strand_b(rt)
        ym = (ya + yb) / 2
        gap = 5.5
        if ya < yb:
            out.append(
                f'<line x1="{xa:.2f}" y1="{ya:.2f}" x2="{xa:.2f}" y2="{ym - gap:.2f}" '
                f'stroke="{c_top}" stroke-width="7.5" stroke-linecap="round"/>'
            )
            out.append(
                f'<line x1="{xb:.2f}" y1="{ym + gap:.2f}" x2="{xb:.2f}" y2="{yb:.2f}" '
                f'stroke="{c_bot}" stroke-width="7.5" stroke-linecap="round"/>'
            )
        else:
            out.append(
                f'<line x1="{xb:.2f}" y1="{yb:.2f}" x2="{xb:.2f}" y2="{ym - gap:.2f}" '
                f'stroke="{c_top}" stroke-width="7.5" stroke-linecap="round"/>'
            )
            out.append(
                f'<line x1="{xa:.2f}" y1="{ym + gap:.2f}" x2="{xa:.2f}" y2="{ya:.2f}" '
                f'stroke="{c_bot}" stroke-width="7.5" stroke-linecap="round"/>'
            )

    # Sample smooth helix curves
    N = 120
    pts_a = [strand_a(i / N) for i in range(N + 1)]
    pts_b = [strand_b(i / N) for i in range(N + 1)]
    a_full = pts_a + ortho[1:]
    b_full = pts_b + [(x_end, y_bot)]

    # Zero-artifact 3D weave:
    # 1. Draw full strand A (under at left crossing t~0.128) and full strand B (under at right crossing t~0.709)
    out.append(
        f'<path d="{path_from_pts(b_full)}" fill="none" stroke="{c["text"]}" '
        f'stroke-width="11.5" stroke-linecap="round" stroke-linejoin="round"/>'
    )
    # 2. Right crossing (t ~ 0.709): A crosses OVER B -> halo strictly between rungs, then full A!
    r0, r1 = int(0.68 * N), int(0.735 * N)
    out.append(
        f'<path d="{path_from_pts(pts_a[r0:r1 + 1])}" fill="none" stroke="{c["bg"]}" '
        f'stroke-width="21" stroke-linecap="butt"/>'
    )
    out.append(
        f'<path d="{path_from_pts(a_full)}" fill="none" stroke="{c["cool"]}" '
        f'stroke-width="11.5" stroke-linecap="round" stroke-linejoin="round"/>'
    )
    # 3. Left crossing (t ~ 0.128): B crosses OVER A -> narrow butt-capped halo, then smooth B sub-arc!
    l0, l1 = int(0.095 * N), int(0.16 * N)
    out.append(
        f'<path d="{path_from_pts(pts_b[l0:l1 + 1])}" fill="none" stroke="{c["bg"]}" '
        f'stroke-width="21" stroke-linecap="butt"/>'
    )
    out.append(
        f'<path d="{path_from_pts(pts_b[0:int(0.38 * N)])}" fill="none" stroke="{c["text"]}" '
        f'stroke-width="11.5" stroke-linecap="round" stroke-linejoin="round"/>'
    )
    # 4. Crisp baseline finish so bottom-right corner join is clean
    out.append(
        f'<line x1="{x_hand:.1f}" y1="{y_bot:.1f}" x2="{x_end:.1f}" y2="{y_bot:.1f}" '
        f'stroke="{c["text"]}" stroke-width="11.5" stroke-linecap="round"/>'
    )

    # Highlighted N50 drop line & marker node on the median step
    n50_x, n50_y = 319.0, y_top + 52.0
    out.append(
        f'<line x1="{n50_x:.1f}" y1="{n50_y:.1f}" x2="{n50_x:.1f}" y2="{y_bot - 8:.1f}" '
        f'stroke="{c["accent"]}" stroke-width="4" stroke-dasharray="6 6" stroke-linecap="round"/>'
    )
    out.append(
        f'<circle cx="{n50_x:.1f}" cy="{n50_y:.1f}" r="9.5" fill="{c["bg"]}" '
        f'stroke="{c["accent"]}" stroke-width="5.5"/>'
    )

    weight = 800 if family == SERIF else 700
    size = 86 if family == SERIF else 74
    out.append(wordmark(c, family=family, weight=weight, size=size, accent_x=accent_x))
    return sticker("\n".join(out), c["bg"], border or c["text"])


# ---------------------------------------------------------------- 2. Circular Sequencing Lens: Sorted Reads + Nx Curve
def read_lens(c=LIGHT, border=None, family=SERIF, accent_x=True):
    out = []
    cy_lens, r_lens = 246.0, 156.0
    defs = f'<clipPath id="lens"><circle cx="{CX:.2f}" cy="{cy_lens:.1f}" r="{r_lens:.1f}"/></clipPath>'

    out.append(f'<circle cx="{CX:.2f}" cy="{cy_lens:.1f}" r="{r_lens:.1f}" fill="{c["soft"]}"/>')

    inner = []
    for gx in (CX - 90, CX - 30, CX + 30, CX + 90):
        inner.append(
            f'<line x1="{gx:.1f}" y1="{cy_lens - r_lens:.1f}" x2="{gx:.1f}" y2="{cy_lens + r_lens:.1f}" '
            f'stroke="{c["line"]}" stroke-width="2"/>'
        )

    bars = [
        (140, 266, c["cool"], (165, 228)),
        (170, 232, c["cool"], (194,)),
        (200, 198, c["meta"], (170, 232)),
        (230, 170, c["meta"], (205,)),
        (260, 142, c["accent"], (182,)),
        (290, 112, c["accent"], ()),
        (320, 84, c["text"], ()),
        (350, 56, c["text"], ()),
    ]
    x_left = CX - r_lens - 10
    bar_h = 15.5
    for by, bw_len, col, notches in bars:
        x_right = (CX - 122) + bw_len
        inner.append(
            f'<rect x="{x_left:.1f}" y="{by - bar_h / 2:.1f}" width="{x_right - x_left:.1f}" '
            f'height="{bar_h:.1f}" rx="{bar_h / 2:.1f}" fill="{col}"/>'
        )
        for nx in notches:
            if nx < x_right - 12:
                inner.append(
                    f'<rect x="{nx:.1f}" y="{by - bar_h / 2 - 1:.1f}" width="4.5" '
                    f'height="{bar_h + 2:.1f}" fill="{c["soft"]}"/>'
                )

    nx_steps = [
        (CX - 124, 118),
        (CX - 56, 118),
        (CX - 56, 174),
        (CX + 6, 174),
        (CX + 6, 238),
        (CX + 66, 238),
        (CX + 66, 304),
        (CX + 118, 304),
        (CX + 118, 368),
    ]
    d_nx = path_from_pts(nx_steps)
    inner.append(
        f'<path d="{d_nx}" fill="none" stroke="{c["soft"]}" stroke-width="16" '
        f'stroke-linecap="round" stroke-linejoin="round"/>'
    )
    inner.append(
        f'<path d="{d_nx}" fill="none" stroke="{c["headline"]}" stroke-width="8.5" '
        f'stroke-linecap="round" stroke-linejoin="round"/>'
    )
    inner.append(
        f'<circle cx="{CX + 6:.1f}" cy="238" r="10" fill="{c["surface"]}" '
        f'stroke="{c["accent"]}" stroke-width="5.5"/>'
    )

    out.append(f'<g clip-path="url(#lens)">\n' + "\n".join(inner) + "\n</g>")
    out.append(
        f'<circle cx="{CX:.2f}" cy="{cy_lens:.1f}" r="{r_lens - 9:.1f}" fill="none" '
        f'stroke="{c["surface"]}" stroke-opacity="0.55" stroke-width="3"/>'
    )
    out.append(
        f'<circle cx="{CX:.2f}" cy="{cy_lens:.1f}" r="{r_lens:.1f}" fill="none" '
        f'stroke="{c["text"]}" stroke-width="9"/>'
    )

    weight = 800 if family == SERIF else 700
    size = 86 if family == SERIF else 74
    out.append(wordmark(c, family=family, weight=weight, size=size, accent_x=accent_x))
    return sticker("\n".join(out), c["bg"], border or c["text"], defs=defs)


# ---------------------------------------------------------------- 3. Sculptural Double-Helix "X" Crossover
def crossover_x(c=LIGHT, border=None, accent_x=True):
    out = []
    # Well inside the upper diagonal hex edges (at x = CX +/- 112, inner hex y = 83.1)
    y_top, y_bot = 108.0, 392.0
    yc = (y_top + y_bot) / 2  # 250
    half_h = (y_bot - y_top) / 2  # 142
    max_w = 112.0

    def x_offset(u):
        return max_w * math.sin(u * 0.44 * math.pi)

    N = 100
    strand1, strand2 = [], []
    for i in range(N + 1):
        u = -1.0 + 2.0 * i / N
        y = yc + u * half_h
        dx = x_offset(u)
        strand1.append((CX + dx, y))
        strand2.append((CX - dx, y))

    # Base-pair rungs bridging strand1 and strand2 (tucked directly under strand centers)
    rung_us = [-0.85, -0.66, -0.47, -0.29, 0.29, 0.47, 0.66, 0.85]
    rung_cols = [
        (c["cool"], c["meta"]),
        (c["meta"], c["accent"]),
        (c["accent"], c["cool"]),
        (c["cool"], c["text"]),
        (c["text"], c["cool"]),
        (c["cool"], c["accent"]),
        (c["accent"], c["meta"]),
        (c["meta"], c["cool"]),
    ]
    for u, (c_left, c_right) in zip(rung_us, rung_cols):
        y = yc + u * half_h
        dx = abs(x_offset(u))
        xl, xr = CX - dx, CX + dx
        gap = 6.5
        out.append(
            f'<line x1="{xl:.2f}" y1="{y:.2f}" x2="{CX - gap:.2f}" y2="{y:.2f}" '
            f'stroke="{c_left}" stroke-width="8.5" stroke-linecap="round"/>'
        )
        out.append(
            f'<line x1="{CX + gap:.2f}" y1="{y:.2f}" x2="{xr:.2f}" y2="{y:.2f}" '
            f'stroke="{c_right}" stroke-width="8.5" stroke-linecap="round"/>'
        )

    # Subtle streaming ticks flanking the X waist
    for side in (-1, 1):
        for dy, length, col in ((-24, 34, c["cool"]), (0, 50, c["meta"]), (24, 34, c["accent"])):
            x_in = CX + side * 62
            x_out = x_in + side * length
            out.append(
                f'<line x1="{x_in:.1f}" y1="{yc + dy:.1f}" x2="{x_out:.1f}" y2="{yc + dy:.1f}" '
                f'stroke="{col}" stroke-opacity="0.45" stroke-width="6.5" stroke-linecap="round"/>'
            )

    # Strand 1 (cool blue: top-left -> bottom-right)
    out.append(
        f'<path d="{path_from_pts(strand1)}" fill="none" stroke="{c["cool"]}" '
        f'stroke-width="15.5" stroke-linecap="round"/>'
    )
    # Narrow 3D over-under halo strictly at center crossing so nearby rungs are untouched
    c0, c1 = int(0.43 * N), int(0.57 * N)
    out.append(
        f'<path d="{path_from_pts(strand2[c0:c1 + 1])}" fill="none" stroke="{c["bg"]}" '
        f'stroke-width="26" stroke-linecap="butt"/>'
    )
    out.append(
        f'<path d="{path_from_pts(strand2)}" fill="none" stroke="{c["accent"]}" '
        f'stroke-width="15.5" stroke-linecap="round"/>'
    )

    out.append(wordmark(c, family=SERIF, weight=800, size=86, accent_x=accent_x))
    return sticker("\n".join(out), c["bg"], border or c["text"])


# ---------------------------------------------------------------- 4. FASTA '>' Chevron + Streaming Reads & Phred Skyline
def chevron_stream(c=LIGHT, border=None, accent_x=True):
    out = []
    # Bold FASTA '>' chevron on left
    ch_x0, ch_xm, ch_y, ch_dy = 92.0, 162.0, 250.0, 72.0
    out.append(
        f'<path d="M{ch_x0:.1f},{ch_y - ch_dy:.1f} L{ch_xm:.1f},{ch_y:.1f} L{ch_x0:.1f},{ch_y + ch_dy:.1f}" '
        f'fill="none" stroke="{c["accent"]}" stroke-width="20" stroke-linecap="round" stroke-linejoin="round"/>'
    )

    # Upper track: streaming sequence read pills
    read_rows = [
        (164.0, [(194, 86, c["cool"]), (294, 118, c["cool"])]),
        (194.0, [(206, 126, c["text"]), (346, 66, c["meta"])]),
        (224.0, [(194, 70, c["meta"]), (278, 102, c["cool"])]),
    ]
    for ry, segs in read_rows:
        for sx, sw, col in segs:
            out.append(
                f'<rect x="{sx:.1f}" y="{ry - 7:.1f}" width="{sw:.1f}" height="14" rx="7" fill="{col}"/>'
            )

    # Lower track: Phred Q20/Q30 quality bar skyline
    base_y = 354.0
    q_heights = [50, 74, 90, 84, 96, 92, 86, 72, 58, 42]
    bx0, bw_bar, bgap = 194.0, 15.5, 7.0
    for i, qh in enumerate(q_heights):
        bx = bx0 + i * (bw_bar + bgap)
        col = c["cool"] if qh >= 82 else (c["meta"] if qh >= 56 else c["accent"])
        out.append(
            f'<rect x="{bx:.1f}" y="{base_y - qh:.1f}" width="{bw_bar:.1f}" height="{qh:.1f}" '
            f'rx="5" fill="{col}"/>'
        )

    # Dashed Q30 threshold line across the Phred skyline
    q30_y = base_y - 68.0
    out.append(
        f'<line x1="188" y1="{q30_y:.1f}" x2="418" y2="{q30_y:.1f}" stroke="{c["accent"]}" '
        f'stroke-width="3.5" stroke-dasharray="6 5" stroke-linecap="round"/>'
    )

    out.append(wordmark(c, family=SERIF, weight=800, size=86, accent_x=accent_x))
    return sticker("\n".join(out), c["bg"], border or c["text"])


# ---------------------------------------------------------------- 5a/5b. Upright Helix "X" -> Nx Staircase Hybrid
def x_to_nx(c=LIGHT, border=None, x_strand_col="accent", base_strand_col="cool", pin_col="cool", accent_x=True):
    out = []
    # Left: upright 3a-style Helix-X centered at cx_x = 164, y = 132..372
    x_left, x_hand, x_end = 80.0, 248.0, 438.0
    cx_x = (x_left + x_hand) / 2  # 164.0
    half_w = (x_hand - x_left) / 2  # 84.0
    y_top, y_bot = 132.0, 372.0
    yc = (y_top + y_bot) / 2  # 252.0
    half_h = (y_bot - y_top) / 2  # 120.0

    def x_off(u):
        return half_w * math.sin(u * 0.45 * math.pi) / math.sin(0.45 * math.pi)

    # Subtle chart grid behind Nx staircase on the right
    for frac in (0.25, 0.5, 0.75):
        gy = y_bot - frac * (y_bot - y_top)
        out.append(
            f'<line x1="{x_hand:.1f}" y1="{gy:.1f}" x2="{x_end:.1f}" y2="{gy:.1f}" '
            f'stroke="{c["line"]}" stroke-width="2" stroke-dasharray="4 5"/>'
        )
    out.append(
        f'<line x1="{x_hand:.1f}" y1="{y_top:.1f}" x2="{x_hand:.1f}" y2="{y_bot:.1f}" '
        f'stroke="{c["line"]}" stroke-width="2.5"/>'
    )

    # Nx staircase steps on the right
    steps = [
        (296.0, y_top),
        (346.0, y_top + 56.0),
        (392.0, y_top + 114.0),
        (430.0, y_top + 172.0),
    ]
    step_cols = [c["cool"], c["meta"], c["accent"], c["cool"]]
    prev_x = x_hand
    for (sx, sy), col in zip(steps, step_cols):
        out.append(
            f'<rect x="{prev_x:.1f}" y="{sy:.1f}" width="{sx - prev_x:.1f}" '
            f'height="{y_bot - sy:.1f}" fill="{col}" fill-opacity="0.18"/>'
        )
        out.append(
            f'<line x1="{sx:.1f}" y1="{sy:.1f}" x2="{sx:.1f}" y2="{y_bot:.1f}" '
            f'stroke="{c["line"]}" stroke-width="2"/>'
        )
        prev_x = sx

    # Horizontal split base-pair rungs inside the upper V and lower inverted-V of the X!
    rung_us = [-0.82, -0.58, -0.34, 0.34, 0.58, 0.82]
    rung_cols = [
        (c["cool"], c["meta"]),
        (c["meta"], c["accent"]),
        (c["accent"], c["cool"]),
        (c["cool"], c["accent"]),
        (c["accent"], c["meta"]),
        (c["meta"], c["cool"]),
    ]
    for u, (c_l, c_r) in zip(rung_us, rung_cols):
        ry = yc + u * half_h
        dx = abs(x_off(u))
        gap = 5.5
        out.append(
            f'<line x1="{cx_x - dx:.2f}" y1="{ry:.2f}" x2="{cx_x - gap:.2f}" y2="{ry:.2f}" '
            f'stroke="{c_l}" stroke-width="7.5" stroke-linecap="round"/>'
        )
        out.append(
            f'<line x1="{cx_x + gap:.2f}" y1="{ry:.2f}" x2="{cx_x + dx:.2f}" y2="{ry:.2f}" '
            f'stroke="{c_r}" stroke-width="7.5" stroke-linecap="round"/>'
        )

    # Sample the two X strands:
    # Strand 1 (top-left -> bottom-right -> baseline axis)
    # Strand 2 (bottom-left -> OVER at center -> top-right -> Nx staircase!)
    N = 90
    s1_pts, s2_pts = [], []
    for i in range(N + 1):
        u = -1.0 + 2.0 * i / N
        y = yc + u * half_h
        dx = x_off(u)
        s1_pts.append((cx_x + dx, y))         # u=-1: (x_left, y_top) -> u=+1: (x_hand, y_bot)
        s2_pts.append((cx_x - dx, yc - u * half_h))  # wait: let's parameterize s2 bottom-left -> top-right!

    # Parameterize s2 cleanly from bottom-left (u=-1 -> x_left, y_bot) to top-right (u=+1 -> x_hand, y_top)
    s2_pts = []
    for i in range(N + 1):
        u = -1.0 + 2.0 * i / N
        dx = x_off(u)
        y = yc - u * half_h
        s2_pts.append((cx_x + dx, y))

    # Build orthogonal staircase continuation from (x_hand, y_top)
    ortho = []
    cur_y = y_top
    for sx, sy in steps:
        if sy != cur_y:
            ortho.append((ortho[-1][0], sy))
            cur_y = sy
        ortho.append((sx, sy))
    ortho.append((steps[-1][0], y_bot))

    s1_full = s1_pts + [(x_end, y_bot)]
    s2_full = s2_pts + ortho

    # Draw Strand 1 (under at X center) + baseline
    out.append(
        f'<path d="{path_from_pts(s1_full)}" fill="none" stroke="{c[base_strand_col]}" '
        f'stroke-width="13" stroke-linecap="round" stroke-linejoin="round"/>'
    )
    # 3D over-under halo strictly at X center (u ~ 0 -> i ~ N/2)
    c0, c1 = int(0.43 * N), int(0.57 * N)
    out.append(
        f'<path d="{path_from_pts(s2_pts[c0:c1 + 1])}" fill="none" stroke="{c["bg"]}" '
        f'stroke-width="23" stroke-linecap="butt"/>'
    )
    # Draw Strand 2 (over at X center) + Nx staircase
    out.append(
        f'<path d="{path_from_pts(s2_full)}" fill="none" stroke="{c[x_strand_col]}" '
        f'stroke-width="13" stroke-linecap="round" stroke-linejoin="round"/>'
    )
    # Re-cap baseline finish cleanly over bottom-right staircase landing
    out.append(
        f'<line x1="{x_hand:.1f}" y1="{y_bot:.1f}" x2="{x_end:.1f}" y2="{y_bot:.1f}" '
        f'stroke="{c[base_strand_col]}" stroke-width="13" stroke-linecap="round"/>'
    )

    # N50 drop-line & ringed marker node on median step
    n50_x, n50_y = 321.0, y_top + 56.0
    out.append(
        f'<line x1="{n50_x:.1f}" y1="{n50_y:.1f}" x2="{n50_x:.1f}" y2="{y_bot - 9:.1f}" '
        f'stroke="{c[pin_col]}" stroke-width="4" stroke-dasharray="6 6" stroke-linecap="round"/>'
    )
    out.append(
        f'<circle cx="{n50_x:.1f}" cy="{n50_y:.1f}" r="9.5" fill="{c["bg"]}" '
        f'stroke="{c[pin_col]}" stroke-width="5.5"/>'
    )

    out.append(wordmark(c, family=SERIF, weight=800, size=86, accent_x=accent_x))
    return sticker("\n".join(out), c["bg"], border or c["text"])


# ---------------------------------------------------------------- 5c. Central Helix "X" flanked by Reads In -> Nx Out
def reads_x_nx(c=LIGHT, border=None, accent_x=True):
    out = []
    y_top, y_bot = 110.0, 390.0
    yc = (y_top + y_bot) / 2  # 250.0
    half_h = (y_bot - y_top) / 2  # 140.0
    max_w = 96.0

    def x_offset(u):
        return max_w * math.sin(u * 0.44 * math.pi)

    N = 100
    strand1, strand2 = [], []
    for i in range(N + 1):
        u = -1.0 + 2.0 * i / N
        y = yc + u * half_h
        dx = x_offset(u)
        strand1.append((CX + dx, y))
        strand2.append((CX - dx, y))

    # Left flank: streaming sequence read pills flowing into the central X waist
    left_reads = [
        (yc - 42, 68, 104, c["cool"], (116,)),
        (yc - 14, 50, 140, c["meta"], (98, 146)),
        (yc + 14, 76, 114, c["accent"], (130,)),
        (yc + 42, 60, 112, c["text"], ()),
    ]
    for ry, rx0, rw, col, notches in left_reads:
        out.append(
            f'<rect x="{rx0:.1f}" y="{ry - 6.5:.1f}" width="{rw:.1f}" height="13" rx="6.5" fill="{col}"/>'
        )
        for nx in notches:
            out.append(
                f'<rect x="{nx:.1f}" y="{ry - 7.5:.1f}" width="4" height="15" fill="{c["bg"]}"/>'
            )

    # Right flank: compact Nx contiguity staircase emerging from the central X waist
    nx_x0, nx_xend = 336.0, 456.0
    nx_ytop, nx_ybot = yc - 54.0, yc + 54.0
    r_steps = [
        (368.0, nx_ytop),
        (402.0, nx_ytop + 32.0),
        (434.0, nx_ytop + 66.0),
    ]
    prev_x = nx_x0
    for (sx, sy), col in zip(r_steps, (c["cool"], c["meta"], c["accent"])):
        out.append(
            f'<rect x="{prev_x:.1f}" y="{sy:.1f}" width="{sx - prev_x:.1f}" '
            f'height="{nx_ybot - sy:.1f}" fill="{col}" fill-opacity="0.20"/>'
        )
        prev_x = sx
    r_ortho = [(nx_x0, nx_ytop)]
    cur_y = nx_ytop
    for sx, sy in r_steps:
        if sy != cur_y:
            r_ortho.append((r_ortho[-1][0], sy))
            cur_y = sy
        r_ortho.append((sx, sy))
    r_ortho.append((r_steps[-1][0], nx_ybot))
    out.append(
        f'<line x1="{nx_x0:.1f}" y1="{nx_ytop:.1f}" x2="{nx_x0:.1f}" y2="{nx_ybot:.1f}" '
        f'stroke="{c["line"]}" stroke-width="2.5"/>'
    )
    out.append(
        f'<path d="{path_from_pts(r_ortho)}" fill="none" stroke="{c["cool"]}" '
        f'stroke-width="8.5" stroke-linecap="round" stroke-linejoin="round"/>'
    )
    out.append(
        f'<line x1="{nx_x0:.1f}" y1="{nx_ybot:.1f}" x2="{nx_xend:.1f}" y2="{nx_ybot:.1f}" '
        f'stroke="{c["text"]}" stroke-width="8.5" stroke-linecap="round"/>'
    )
    out.append(
        f'<circle cx="385" cy="{nx_ytop + 32.0:.1f}" r="7" fill="{c["bg"]}" '
        f'stroke="{c["accent"]}" stroke-width="4.5"/>'
    )

    # Central Helix-X base-pair rungs
    rung_us = [-0.85, -0.66, -0.47, -0.29, 0.29, 0.47, 0.66, 0.85]
    rung_cols = [
        (c["cool"], c["meta"]),
        (c["meta"], c["accent"]),
        (c["accent"], c["cool"]),
        (c["cool"], c["text"]),
        (c["text"], c["cool"]),
        (c["cool"], c["accent"]),
        (c["accent"], c["meta"]),
        (c["meta"], c["cool"]),
    ]
    for u, (c_left, c_right) in zip(rung_us, rung_cols):
        y = yc + u * half_h
        dx = abs(x_offset(u))
        gap = 6.0
        out.append(
            f'<line x1="{CX - dx:.2f}" y1="{y:.2f}" x2="{CX - gap:.2f}" y2="{y:.2f}" '
            f'stroke="{c_left}" stroke-width="8" stroke-linecap="round"/>'
        )
        out.append(
            f'<line x1="{CX + gap:.2f}" y1="{y:.2f}" x2="{CX + dx:.2f}" y2="{y:.2f}" '
            f'stroke="{c_right}" stroke-width="8" stroke-linecap="round"/>'
        )

    out.append(
        f'<path d="{path_from_pts(strand1)}" fill="none" stroke="{c["cool"]}" '
        f'stroke-width="15" stroke-linecap="round"/>'
    )
    c0, c1 = int(0.43 * N), int(0.57 * N)
    out.append(
        f'<path d="{path_from_pts(strand2[c0:c1 + 1])}" fill="none" stroke="{c["bg"]}" '
        f'stroke-width="25" stroke-linecap="butt"/>'
    )
    out.append(
        f'<path d="{path_from_pts(strand2)}" fill="none" stroke="{c["accent"]}" '
        f'stroke-width="15" stroke-linecap="round"/>'
    )

    out.append(wordmark(c, family=SERIF, weight=800, size=86, accent_x=accent_x))
    return sticker("\n".join(out), c["bg"], border or c["text"])


os.makedirs(OUT, exist_ok=True)
designs = {
    "fastx-1a-helix-nx": helix_nx(LIGHT, accent_x=True, family=SERIF),
    "fastx-1b-helix-nx-dark": helix_nx(DARK, border=DARK["cool"], accent_x=True, family=SERIF),
    "fastx-1c-helix-nx-mono": helix_nx(LIGHT, accent_x=True, family=MONO),
    "fastx-2a-read-lens": read_lens(LIGHT, family=SERIF, accent_x=True),
    "fastx-2b-read-lens-dark": read_lens(DARK, border=DARK["meta"], family=SERIF, accent_x=True),
    "fastx-3a-crossover-x": crossover_x(LIGHT, accent_x=True),
    "fastx-3b-crossover-x-dark": crossover_x(DARK, border=DARK["accent"], accent_x=True),
    "fastx-4a-chevron-stream": chevron_stream(LIGHT, accent_x=True),
    "fastx-5a-x-to-nx": x_to_nx(LIGHT, x_strand_col="accent", base_strand_col="cool", pin_col="cool"),
    "fastx-5b-x-to-nx-blue": x_to_nx(LIGHT, x_strand_col="cool", base_strand_col="text", pin_col="accent"),
    "fastx-5c-reads-x-nx": reads_x_nx(LIGHT),
}
CHOSEN = "fastx-5c-reads-x-nx"
with open(os.path.join(OUT, f"{CHOSEN}.svg"), "w") as fh:
    fh.write(designs[CHOSEN])
