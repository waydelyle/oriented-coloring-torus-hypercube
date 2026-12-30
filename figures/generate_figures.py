#!/usr/bin/env python3
"""Generate publication-grade PNG figures for the oriented/pushable coloring repository.

Uses Python 3 + Pillow (2x supersampled LANCZOS rendering, PNG-optimized <= 150 KB).
Outputs:
  figures/fig1_torus_and_small_cubes.png
  figures/fig2_hypercube_asymptotics.png
"""
from pathlib import Path
import math
from PIL import Image, ImageDraw, ImageFont

OUT_DIR = Path(__file__).resolve().parent


def load_font(size: int, bold: bool = False) -> ImageFont.FreeTypeFont:
    candidates = [
        "/System/Library/Fonts/Supplemental/" + ("Arial Bold.ttf" if bold else "Arial.ttf"),
        "/usr/share/fonts/truetype/dejavu/" + ("DejaVuSans-Bold.ttf" if bold else "DejaVuSans.ttf"),
        "/Library/Fonts/" + ("Arial Bold.ttf" if bold else "Arial.ttf"),
    ]
    for path in candidates:
        if Path(path).exists():
            return ImageFont.truetype(path, size)
    return ImageFont.load_default()


def save_crisp_png(img_2x: Image.Image, out_path: Path, max_bytes: int = 150_000) -> None:
    w, h = img_2x.size
    img = img_2x.resize((w // 2, h // 2), Image.Resampling.LANCZOS)
    # Adaptive 256-color palette preserves crisp vector plots while keeping PNGs tiny (~45-95 KB).
    pal = img.convert("P", palette=Image.Palette.ADAPTIVE, colors=256)
    pal.save(out_path, format="PNG", optimize=True, dpi=(300, 300))
    if out_path.stat().st_size > max_bytes:
        pal = img.convert("P", palette=Image.Palette.ADAPTIVE, colors=128)
        pal.save(out_path, format="PNG", optimize=True, dpi=(300, 300))
    print(f"Wrote {out_path.name}: {out_path.stat().st_size:,} bytes ({img.size[0]}x{img.size[1]})")


def draw_dashed_line(g: ImageDraw.ImageDraw, x0: float, y0: float, x1: float, y1: float,
                     color: str, width: int, dash: int = 18, gap: int = 12) -> None:
    dist = math.hypot(x1 - x0, y1 - y0)
    if dist <= 0:
        return
    ux, uy = (x1 - x0) / dist, (y1 - y0) / dist
    pos = 0.0
    while pos < dist:
        end = min(pos + dash, dist)
        g.line((x0 + ux * pos, y0 + uy * pos, x0 + ux * end, y0 + uy * end), fill=color, width=width)
        pos += dash + gap


def build_fig1() -> None:
    # 2x supersampled canvas -> final 1800 x 880 px
    W, H = 3600, 1760
    im = Image.new("RGB", (W, H), "#ffffff")
    g = ImageDraw.Draw(im)

    # Palette (colorblind-safe academic palette)
    ink = "#162433"
    slate = "#4b5e71"
    grid_c = "#e4eaf0"
    axis_c = "#33475b"
    teal = "#00727a"
    teal_fill = "#e3f3f4"
    rust = "#b84a27"
    navy = "#2c4c7e"
    amber = "#c4841d"
    gray_bar = "#b7c4d0"
    light_blue = "#7fa6cc"

    # Global title header
    g.text((140, 86), "Toroidal Grid QR_23 Scope (min(m, n) >= 7) and Exact Small Hypercube Bounds",
           fill=ink, font=load_font(62, True), anchor="lm")
    g.text((140, 152), "Left: fixed-target Paley QR_23 upper bound vs. Nenca width bounds and Ochem et al. (max degree 4).  Right: Q_2, Q_3, Q_4 exact values vs. trivial 2^d baselines.",
           fill=slate, font=load_font(34, False), anchor="lm")
    g.line((140, 200, W - 140, 200), fill="#d0dae3", width=4)

    # =========================================================================
    # PANEL A (LEFT): Toroidal Grids C_m x C_n vs min(m, n)
    # =========================================================================
    ax0, ay0, ax1, ay1 = 230, 340, 1780, 1450
    g.text((ax0, 266), "(a) Toroidal Grids C_m x C_n: Oriented Chromatic Upper Bounds",
           fill=ink, font=load_font(44, True), anchor="lm")

    # Y-axis range: 0..30
    y_min, y_max = 0, 30
    def py(val: float) -> float:
        return ay1 - (val - y_min) / (y_max - y_min) * (ay1 - ay0)

    # X categories: widths 3, 4, 5, 6, 7, 8, 9+
    x_labels = ["3", "4", "5", "6", "7", "8", ">=9"]
    n_cats = len(x_labels)
    def px(idx: float) -> float:
        pad = 120
        return ax0 + pad + idx * ((ax1 - ax0 - 2 * pad) / (n_cats - 1))

    # Shaded strict improvement region: min(m, n) >= 7 (x >= idx 3.65)
    imp_x0 = (px(3) + px(4)) / 2.0
    g.rectangle((imp_x0, ay0, ax1, ay1), fill=teal_fill)
    g.line((imp_x0, ay0, imp_x0, ay1), fill=teal, width=3)
    g.text(((imp_x0 + ax1) / 2.0, ay0 + 36), "QR_23 improves prior bounds",
           fill=teal, font=load_font(34, True), anchor="mm")
    g.text(((imp_x0 + ax1) / 2.0, ay0 + 82), "(min(m, n) >= 7)",
           fill=teal, font=load_font(30, False), anchor="mm")

    # Horizontal gridlines
    for yv in range(0, 31, 5):
        yy = py(yv)
        g.line((ax0, yy, ax1, yy), fill=grid_c, width=3)
        g.text((ax0 - 24, yy), str(yv), fill=slate, font=load_font(32, False), anchor="rm")
    # Also tick at 23
    g.line((ax0 - 12, py(23), ax0, py(23)), fill=teal, width=4)
    g.text((ax0 - 24, py(23)), "23", fill=teal, font=load_font(32, True), anchor="rm")

    # Axes
    g.line((ax0, ay0, ax0, ay1), fill=axis_c, width=5)
    g.line((ax0, ay1, ax1, ay1), fill=axis_c, width=5)

    for i, lbl in enumerate(x_labels):
        xx = px(i)
        g.line((xx, ay1, xx, ay1 + 14), fill=axis_c, width=4)
        g.text((xx, ay1 + 46), lbl, fill=ink, font=load_font(34, True if i >= 4 else False), anchor="mm")
    g.text(((ax0 + ax1) / 2.0, ay1 + 114), "Minimum torus width min(m, n)",
           fill=ink, font=load_font(36, True), anchor="mm")

    # Rotated Y label
    ylbl = Image.new("RGBA", (600, 90), (255, 255, 255, 0))
    yg = ImageDraw.Draw(ylbl)
    yg.text((300, 45), "Oriented chromatic bound", fill=ink, font=load_font(36, True), anchor="mm")
    im.paste(ylbl.rotate(90, expand=True), (80, int((ay0 + ay1) / 2 - 300)), ylbl.rotate(90, expand=True))

    # Reference lines:
    # Nenca general torus bound: 27
    draw_dashed_line(g, ax0, py(27), ax1, py(27), "#7a6298", 6, dash=22, gap=14)
    g.text((ax0 + 22, py(27) - 24), "Nenca general torus bound (27, Thm 6.4)",
           fill="#5c4678", font=load_font(28, True), anchor="lm")

    # Ochem et al. max degree 4 bound: 26
    draw_dashed_line(g, ax0, py(26), ax1, py(26), rust, 6, dash=14, gap=10)
    g.text((ax0 + 22, py(26) + 26), "Ochem et al. max degree 4 bound (26, Cor. 14)",
           fill=rust, font=load_font(28, True), anchor="lm")

    # Lower bound from C_3 x C_3 = 9 (kept cleanly inside left white region)
    draw_dashed_line(g, ax0, py(9), ax1, py(9), slate, 4, dash=10, gap=12)
    g.text((ax0 + 36, py(9) - 24), "Family lower bound: chi_o(C_3 x C_3) = 9 (Nenca)",
           fill=slate, font=load_font(28, False), anchor="lm")

    # Nenca width-specific bounds (widths 3..7: 16, 18, 20, 22, 24) + flat 26 for 8, >=9
    nenca_pts = [(px(0), py(16)), (px(1), py(18)), (px(2), py(20)), (px(3), py(22)), (px(4), py(24))]
    for p1, p2 in zip(nenca_pts, nenca_pts[1:]):
        g.line((p1[0], p1[1], p2[0], p2[1]), fill=navy, width=8)
    # Connect width 7 (24) to best prior at width 8 (26) with dotted line
    draw_dashed_line(g, px(4), py(24), px(5), py(26), navy, 5, dash=10, gap=10)
    draw_dashed_line(g, px(5), py(26), px(6), py(26), navy, 5, dash=10, gap=10)

    nenca_vals = [16, 18, 20, 22, 24]
    for i, val in enumerate(nenca_vals):
        cx, cy = px(i), py(val)
        r = 16
        g.ellipse((cx - r, cy - r, cx + r, cy + r), fill="#ffffff", outline=navy, width=7)
        # Put '22' cleanly below the width-6 node so it never touches the dashed y=23 line
        dy_off = 40 if i == 3 else (-34 if i < 4 else -38)
        g.text((cx, cy + dy_off), str(val), fill=navy, font=load_font(32, True), anchor="mm")

    # Mark 26 at widths 8 and >=9
    for i in (5, 6):
        cx, cy = px(i), py(26)
        r = 13
        g.rectangle((cx - r, cy - r, cx + r, cy + r), fill="#ffffff", outline=rust, width=6)

    # Our QR_23 bound: 23 across all widths (solid for >=7, thinner dashed for 3..6 where Nenca is tighter)
    draw_dashed_line(g, px(0), py(23), imp_x0, py(23), teal, 6, dash=14, gap=12)
    g.line((imp_x0, py(23), ax1 - 30, py(23)), fill=teal, width=10)
    for i in (4, 5, 6):
        cx, cy = px(i), py(23)
        r = 17
        g.ellipse((cx - r, cy - r, cx + r, cy + r), fill=teal, outline="#ffffff", width=4)

    # Improvement callout labels with wide horizontal separation
    g.text((px(4), py(23) + 46), "23 (-1 vs. 24)", fill=teal, font=load_font(28, True), anchor="mm")
    g.text(((px(5) + px(6)) / 2.0, py(23) + 46), "23 (-3 vs. 26)", fill=teal, font=load_font(28, True), anchor="mm")

    # Legend box inside Panel A (bottom-left clear space, y=1..14)
    lx0, ly0, lx1, ly1 = ax0 + 36, py(14.0), ax0 + 730, py(10.0)
    g.rounded_rectangle((lx0, ly0, lx1, ly1), radius=14, fill="#ffffff", outline="#ccd6e0", width=3)
    g.line((lx0 + 26, ly0 + 46, lx0 + 96, ly0 + 46), fill=navy, width=8)
    g.ellipse((lx0 + 49, ly0 + 34, lx0 + 73, ly0 + 58), fill="#ffffff", outline=navy, width=5)
    g.text((lx0 + 116, ly0 + 46), "Nenca width bounds (16, 18, 20, 22, 24)",
           fill=ink, font=load_font(27, False), anchor="lm")
    g.line((lx0 + 26, ly0 + 104, lx0 + 96, ly0 + 104), fill=teal, width=10)
    g.ellipse((lx0 + 49, ly0 + 92, lx0 + 73, ly0 + 116), fill=teal, outline="#ffffff", width=3)
    g.text((lx0 + 116, ly0 + 104), "Paley QR_23 fixed target (23, all m, n >= 3)",
           fill=ink, font=load_font(27, True), anchor="lm")

    # Panel A bottom note
    g.text((ax0, ay1 + 188), "Note: For narrow widths 3 to 6, Nenca's width-specific bounds (16 to 22) remain sharper than 23.",
           fill=slate, font=load_font(28, False), anchor="lm")

    # =========================================================================
    # PANEL B (RIGHT): Exact Small Hypercubes Q_2, Q_3, Q_4 vs Baselines
    # =========================================================================
    bx0, by0, bx1, by1 = 2020, 340, 3460, 1450
    g.text((bx0, 266), "(b) Small Hypercubes Q_d: Exact Values vs. Baselines",
           fill=ink, font=load_font(44, True), anchor="lm")

    by_min, by_max = 0, 18
    def bpy(val: float) -> float:
        return by1 - (val - by_min) / (by_max - by_min) * (by1 - by0)

    # Gridlines
    for yv in range(0, 19, 2):
        yy = bpy(yv)
        g.line((bx0, yy, bx1, yy), fill=grid_c, width=3)
        g.text((bx0 - 24, yy), str(yv), fill=slate, font=load_font(32, False), anchor="rm")

    g.line((bx0, by0, bx0, by1), fill=axis_c, width=5)
    g.line((bx0, by1, bx1, by1), fill=axis_c, width=5)

    ylbl2 = Image.new("RGBA", (600, 90), (255, 255, 255, 0))
    yg2 = ImageDraw.Draw(ylbl2)
    yg2.text((300, 45), "Number of colors", fill=ink, font=load_font(36, True), anchor="mm")
    im.paste(ylbl2.rotate(90, expand=True), (1870, int((by0 + by1) / 2 - 300)), ylbl2.rotate(90, expand=True))

    # Grouped bars for Q_2, Q_3, Q_4
    # Each group: Trivial 2^d, Easy harmonious merge, Exact chi_o, Exact chi_p
    groups = [
        ("Q_2 = C_4", "(control)", [4, 4, 4, 4]),
        ("Q_3", "(chi_o <= 7: Pinlou 2006)", [8, 7, 7, 5]),
        ("Q_4 = C_4 x C_4", "(new exact values)", [16, 12, 9, 8]),
    ]
    bar_colors = [gray_bar, light_blue, teal, rust]
    bar_labels = [
        "Trivial baseline |V(Q_d)| = 2^d",
        "Easy harmonious merge (4, 7, 12)",
        "Exact oriented chi_o(Q_d)",
        "Exact pushable chi_p(Q_d)",
    ]

    group_centers = [bx0 + 250, bx0 + 720, bx0 + 1190]
    bar_w = 78
    bar_gap = 12
    total_gw = 4 * bar_w + 3 * bar_gap

    # Highlight box around Q_4 group
    q4_cx = group_centers[2]
    g.rounded_rectangle((q4_cx - total_gw / 2 - 34, by0 + 18, q4_cx + total_gw / 2 + 34, by1 - 6),
                        radius=18, fill="#f4f9fa", outline="#b6d6d9", width=3)
    g.text((q4_cx, by0 + 52), "Exact Q_4 = C_4 x C_4", fill=teal, font=load_font(32, True), anchor="mm")

    for g_idx, (gname, gsub, vals) in enumerate(groups):
        cx = group_centers[g_idx]
        start_x = cx - total_gw / 2.0
        for b_idx, val in enumerate(vals):
            x_l = start_x + b_idx * (bar_w + bar_gap)
            x_r = x_l + bar_w
            y_t = bpy(val)
            g.rectangle((x_l, y_t, x_r, by1), fill=bar_colors[b_idx], outline=ink if b_idx >= 2 else slate, width=3)
            g.text(((x_l + x_r) / 2.0, y_t - 26), str(val),
                   fill=ink if b_idx >= 2 else slate, font=load_font(33, True if b_idx >= 2 else False), anchor="mm")

        g.text((cx, by1 + 46), gname, fill=ink, font=load_font(36, True), anchor="mm")
        g.text((cx, by1 + 92), gsub, fill=teal if g_idx == 2 else slate, font=load_font(27, g_idx == 2), anchor="mm")

    # Legend in Panel B top-left clear area (above Q_2 and Q_3 bars, y=10..17.5)
    blx0, bly0, blx1, bly1 = bx0 + 36, by0 + 24, bx0 + 820, by0 + 292
    g.rounded_rectangle((blx0, bly0, blx1, bly1), radius=14, fill="#ffffff", outline="#ccd6e0", width=3)
    for i, (bc, bl) in enumerate(zip(bar_colors, bar_labels)):
        ry = bly0 + 40 + i * 62
        g.rectangle((blx0 + 28, ry - 18, blx0 + 74, ry + 18), fill=bc, outline=ink if i >= 2 else slate, width=3)
        g.text((blx0 + 96, ry), bl, fill=ink, font=load_font(29, i >= 2), anchor="lm")

    g.text((bx0, by1 + 188), "Note: At Q_4, Nenca's width-4 bound (18) and Wood's Eq. (1) bound (30) exceed the trivial 2^4 = 16.",
           fill=slate, font=load_font(28, False), anchor="lm")

    save_crisp_png(im, OUT_DIR / "fig1_torus_and_small_cubes.png")


def U_value(d: int) -> int:
    s = 0 if d <= 1 else (d - 1).bit_length()
    h = d - 1 - s
    return (1 << s) * ((1 << (h // 2)) + (1 << ((h + 1) // 2)))


def build_fig2() -> None:
    # 2x supersampled canvas -> final 1800 x 880 px
    W, H = 3600, 1760
    im = Image.new("RGB", (W, H), "#ffffff")
    g = ImageDraw.Draw(im)

    ink = "#162433"
    slate = "#4b5e71"
    grid_c = "#e4eaf0"
    axis_c = "#33475b"
    teal = "#00727a"
    rust = "#b84a27"
    navy = "#2c4c7e"
    amber = "#b87914"
    purple = "#6d4c91"

    g.text((140, 86), "Hypercube Harmonious Coloring h(Q_d) = Theta(sqrt(d * 2^d)) and Oriented Coloring Corollaries",
           fill=ink, font=load_font(58, True), anchor="lm")
    g.text((140, 152), "Left: asymptotic scaling on Q_1..Q_20 vs. Wood (2006) and Omega(sqrt(2^d)) lower bound (highlighting remaining sqrt(d) gap).  Right: normalized ratio U(d) / sqrt(d * 2^d).",
           fill=slate, font=load_font(33, False), anchor="lm")
    g.line((140, 200, W - 140, 200), fill="#d0dae3", width=4)

    # =========================================================================
    # PANEL A (LEFT): Log2-scale color bounds for d = 1..20
    # =========================================================================
    ax0, ay0, ax1, ay1 = 240, 340, 1860, 1450
    g.text((ax0, 266), "(a) Hypercube Color Bounds (Logarithmic Scale, d = 1 to 20)",
           fill=ink, font=load_font(44, True), anchor="lm")

    d_min, d_max = 1, 20
    ly_min, ly_max = 0.0, 21.0  # log2(colors): 2^0 = 1 to 2^21

    def px(d: float) -> float:
        return ax0 + (d - d_min) / (d_max - d_min) * (ax1 - ax0)

    def py(val: float) -> float:
        lv = math.log2(max(val, 1.0))
        return ay1 - (lv - ly_min) / (ly_max - ly_min) * (ay1 - ay0)

    # Horizontal gridlines at powers of 2: 2^0, 2^3, 2^6, 2^9, 2^12, 2^15, 2^18, 2^21
    for p in range(0, 22, 3):
        yy = py(2 ** p)
        g.line((ax0, yy, ax1, yy), fill=grid_c, width=3)
        lbl = f"2^{p}" if p > 0 else "1"
        g.text((ax0 - 22, yy), lbl, fill=slate, font=load_font(31, False), anchor="rm")

    # Vertical gridlines
    for d in (1, 4, 8, 12, 16, 20):
        xx = px(d)
        g.line((xx, ay0, xx, ay1), fill=grid_c, width=3)
        g.line((xx, ay1, xx, ay1 + 14), fill=axis_c, width=4)
        g.text((xx, ay1 + 46), str(d), fill=ink, font=load_font(33, False), anchor="mm")

    # Shade remaining sqrt(d) gap between U(d) and Wood's 0.8007 * sqrt(2^d) for d >= 8
    poly_top = [(px(d), py(U_value(d))) for d in range(8, 21)]
    poly_bot = [(px(d), py(0.8007 * (2 ** (d / 2.0)))) for d in range(20, 7, -1)]
    g.polygon(poly_top + poly_bot, fill="#eef5f6")

    # Axes
    g.line((ax0, ay0, ax0, ay1), fill=axis_c, width=5)
    g.line((ax0, ay1, ax1, ay1), fill=axis_c, width=5)

    g.text(((ax0 + ax1) / 2.0, ay1 + 112), "Hypercube dimension d", fill=ink, font=load_font(36, True), anchor="mm")
    ylbl = Image.new("RGBA", (600, 90), (255, 255, 255, 0))
    yg = ImageDraw.Draw(ylbl)
    yg.text((300, 45), "Colors (log_2 scale)", fill=ink, font=load_font(36, True), anchor="mm")
    im.paste(ylbl.rotate(90, expand=True), (80, int((ay0 + ay1) / 2 - 300)), ylbl.rotate(90, expand=True))

    # Curves for d = 1..20:
    # 1. Trivial 2^d
    pts_triv = [(px(d), py(2 ** d)) for d in range(1, 21)]
    for p1, p2 in zip(pts_triv, pts_triv[1:]):
        draw_dashed_line(g, p1[0], p1[1], p2[0], p2[1], "#8a99a8", 5, dash=14, gap=10)

    # 2. Wood (2006) / McDiarmid-Luo (1991): 2d * sqrt(2^d - 1)
    pts_wood = [(px(d), py(2.0 * d * math.sqrt((2 ** d) - 1))) for d in range(1, 21)]
    for p1, p2 in zip(pts_wood, pts_wood[1:]):
        g.line((p1[0], p1[1], p2[0], p2[1]), fill=rust, width=7)

    # 3. Envelope (3/sqrt(2)) sqrt(d * 2^d)
    pts_env = [(px(d), py((3.0 / math.sqrt(2.0)) * math.sqrt(d * (2 ** d)))) for d in range(1, 21)]
    for p1, p2 in zip(pts_env, pts_env[1:]):
        draw_dashed_line(g, p1[0], p1[1], p2[0], p2[1], "#6bb2b7", 5, dash=10, gap=8)

    # 4. Explicit harmonious U(d)
    pts_u = [(px(d), py(U_value(d))) for d in range(1, 21)]
    for p1, p2 in zip(pts_u, pts_u[1:]):
        g.line((p1[0], p1[1], p2[0], p2[1]), fill=teal, width=9)
    for d in range(1, 21):
        cx, cy = px(d), py(U_value(d))
        r = 11
        g.ellipse((cx - r, cy - r, cx + r, cy + r), fill=teal, outline="#ffffff", width=3)

    # 5. Harmonious edge-counting LB: sqrt(d * 2^d)
    pts_hlb = [(px(d), py(math.sqrt(d * (2 ** d)))) for d in range(1, 21)]
    for p1, p2 in zip(pts_hlb, pts_hlb[1:]):
        draw_dashed_line(g, p1[0], p1[1], p2[0], p2[1], amber, 5, dash=12, gap=10)

    # 6. Wood oriented LB: 0.8007 * sqrt(2^d)
    pts_olb = [(px(d), py(0.8007 * (2 ** (d / 2.0)))) for d in range(1, 21)]
    for p1, p2 in zip(pts_olb, pts_olb[1:]):
        g.line((p1[0], p1[1], p2[0], p2[1]), fill=navy, width=7)

    # Exact chi_o points for d = 1..4 (2, 4, 7, 9)
    for d, val in [(1, 2), (2, 4), (3, 7), (4, 9)]:
        cx, cy = px(d), py(val)
        r = 12
        g.rectangle((cx - r, cy - r, cx + r, cy + r), fill=purple, outline="#ffffff", width=3)

    # Clean double-headed annotations at d=19.2 with non-overlapping white callout boxes
    x_br = px(19.2)
    y_w19 = py(2.0 * 19.2 * math.sqrt((2 ** 19.2) - 1))
    y_u19 = py((3.0 / math.sqrt(2.0)) * math.sqrt(19.2 * (2 ** 19.2)))
    y_u19_bot = py(U_value(19))
    y_o19 = py(0.8007 * (2 ** (19.2 / 2.0)))

    # Bracket 1: Theta(sqrt(d)) gain over Wood (label box in pure open top-center space right of legend, above 2^d)
    g.line((x_br, y_w19 + 8, x_br, y_u19 - 8), fill=rust, width=5)
    g.line((x_br - 12, y_w19 + 8, x_br + 12, y_w19 + 8), fill=rust, width=4)
    g.line((x_br - 12, y_u19 - 8, x_br + 12, y_u19 - 8), fill=rust, width=4)
    g.line((x_br - 14, (y_w19 + y_u19) / 2.0, px(16.6), py(2 ** 18.8)), fill=rust, width=3)
    g.rounded_rectangle((px(11.6), py(2 ** 20.4), px(16.6), py(2 ** 18.8)),
                        radius=10, fill="#ffffff", outline=rust, width=3)
    g.text((px(14.1), py(2 ** 19.6)), "Theta(sqrt(d)) gain over Wood",
           fill=rust, font=load_font(27, True), anchor="mm")

    # Bracket 2: Remaining sqrt(d) gap for chi_o(Q_d) (label box in pure open space below navy line at d=12.5..19.4)
    g.line((x_br, y_u19_bot + 12, x_br, y_o19 - 8), fill=navy, width=5)
    g.line((x_br - 12, y_u19_bot + 12, x_br + 12, y_u19_bot + 12), fill=navy, width=4)
    g.line((x_br - 12, y_o19 - 8, x_br + 12, y_o19 - 8), fill=navy, width=4)
    g.line((x_br - 14, (y_u19_bot + y_o19) / 2.0, px(17.5), py(2 ** 4.7)), fill=navy, width=3)
    g.rounded_rectangle((px(12.5), py(2 ** 4.75), px(19.4), py(2 ** 2.35)),
                        radius=10, fill="#ffffff", outline=navy, width=3)
    g.text((px(15.95), py(2 ** 3.92)), "Remaining Theta(sqrt(d)) gap",
           fill=navy, font=load_font(27, True), anchor="mm")
    g.text((px(15.95), py(2 ** 3.02)), "for chi_o(Q_d) vs. Omega(sqrt(2^d))",
           fill=navy, font=load_font(25, False), anchor="mm")

    # Legend in Panel A top-left (above curves for d=1..11)
    lx0, ly0, lx1, ly1 = ax0 + 30, ay0 + 24, ax0 + 830, ay0 + 372
    g.rounded_rectangle((lx0, ly0, lx1, ly1), radius=14, fill="#ffffff", outline="#ccd6e0", width=3)
    leg_items = [
        ("#8a99a8", True, "Trivial vertex baseline: 2^d"),
        (rust, False, "Wood (2006) / McDiarmid-Luo: 2d sqrt(2^d - 1)"),
        (teal, False, "Explicit harmonious U(d) < (3/sqrt(2)) sqrt(d * 2^d)"),
        (amber, True, "Harmonious lower bound: sqrt(d * 2^d)"),
        (navy, False, "Oriented lower bound: 0.8007 sqrt(2^d) (Wood)"),
        (purple, None, "Exact chi_o(Q_d) for d = 1..4 (2, 4, 7, 9)"),
    ]
    for i, (col, dashed, text) in enumerate(leg_items):
        ry = ly0 + 38 + i * 54
        if dashed is None:
            g.rectangle((lx0 + 46, ry - 12, lx0 + 70, ry + 12), fill=col, outline="#ffffff", width=2)
        elif dashed:
            draw_dashed_line(g, lx0 + 24, ry, lx0 + 92, ry, col, 6, dash=12, gap=8)
        else:
            g.line((lx0 + 24, ry, lx0 + 92, ry), fill=col, width=8)
        g.text((lx0 + 112, ry), text, fill=ink, font=load_font(27, i == 2), anchor="lm")

    g.text((ax0, ay1 + 188), "Verified exact edge decoding through Q_18 (2,359,296 edges, U(18) = 4,096). Priority provisional pending paywalled checks.",
           fill=slate, font=load_font(27, False), anchor="lm")

    # =========================================================================
    # PANEL B (RIGHT): Normalized Ratio U(d) / sqrt(d * 2^d) for d = 1..64
    # =========================================================================
    bx0, by0, bx1, by1 = 2080, 340, 3460, 1450
    g.text((bx0, 266), "(b) Tight Constant Ratio U(d) / sqrt(d * 2^d) (d = 1 to 64)",
           fill=ink, font=load_font(44, True), anchor="lm")

    ry_min, ry_max = 0.8, 2.35
    def bpx(d: float) -> float:
        return bx0 + (d - 1.0) / 63.0 * (bx1 - bx0)

    def bpy(r: float) -> float:
        return by1 - (r - ry_min) / (ry_max - ry_min) * (by1 - by0)

    # Horizontal gridlines
    for rv in (1.0, 1.25, 1.5, 1.75, 2.0, 2.25):
        yy = bpy(rv)
        g.line((bx0, yy, bx1, yy), fill=grid_c, width=3)
        g.text((bx0 - 22, yy), f"{rv:.2f}", fill=slate, font=load_font(31, False), anchor="rm")

    # Vertical gridlines at powers of 2
    for d in (1, 8, 16, 32, 48, 64):
        xx = bpx(d)
        g.line((xx, by0, xx, by1), fill=grid_c, width=3)
        g.line((xx, by1, xx, by1 + 14), fill=axis_c, width=4)
        g.text((xx, by1 + 46), str(d), fill=ink, font=load_font(33, False), anchor="mm")

    # Shaded feasible band [1.0, 3/sqrt(2)]
    limit = 3.0 / math.sqrt(2.0)
    g.rectangle((bx0, bpy(limit), bx1, bpy(1.0)), fill="#f4f9fa")

    # Axes
    g.line((bx0, by0, bx0, by1), fill=axis_c, width=5)
    g.line((bx0, by1, bx1, by1), fill=axis_c, width=5)

    g.text(((bx0 + bx1) / 2.0, by1 + 112), "Hypercube dimension d", fill=ink, font=load_font(36, True), anchor="mm")
    ylbl2 = Image.new("RGBA", (640, 90), (255, 255, 255, 0))
    yg2 = ImageDraw.Draw(ylbl2)
    yg2.text((320, 45), "Ratio U(d) / sqrt(d * 2^d)", fill=ink, font=load_font(36, True), anchor="mm")
    im.paste(ylbl2.rotate(90, expand=True), (1912, int((by0 + by1) / 2 - 320)), ylbl2.rotate(90, expand=True))

    # Ceiling line 3 / sqrt(2) = 2.12132... (label cleanly top-left above lower peaks)
    draw_dashed_line(g, bx0, bpy(limit), bx1, bpy(limit), rust, 7, dash=18, gap=12)
    g.text((bx0 + 24, bpy(limit) - 34), "Sharp asymptotic ceiling: 3 / sqrt(2) = 2.12132...",
           fill=rust, font=load_font(30, True), anchor="lm")

    # Harmonious lower bound line 1.0
    draw_dashed_line(g, bx0, bpy(1.0), bx1, bpy(1.0), amber, 6, dash=14, gap=10)
    g.text((bx1 - 16, bpy(1.0) + 34), "Harmonious edge-counting lower bound: sqrt(2m / (d * 2^d)) = 1.00",
           fill=amber, font=load_font(28, True), anchor="rm")

    # Plot ratio curve U(d) / sqrt(d * 2^d)
    r_pts = []
    for d in range(1, 65):
        s = 0 if d <= 1 else (d - 1).bit_length()
        h = d - 1 - s
        a = h // 2
        b = h - a
        log2_r = (s + a) + math.log2(2.0 if a == b else 3.0) - 0.5 * (math.log2(d) + d)
        r_pts.append((bpx(d), bpy(2.0 ** log2_r), 2.0 ** log2_r, d))

    for p1, p2 in zip(r_pts, r_pts[1:]):
        g.line((p1[0], p1[1], p2[0], p2[1]), fill=teal, width=7)
    for x, y, val, d in r_pts:
        rad = 10 if d in (17, 34) else 7
        fill_c = rust if d in (17, 34) else teal
        g.ellipse((x - rad, y - rad, x + rad, y + rad), fill=fill_c, outline="#ffffff", width=2)

    # Annotate near-ceiling peak at d = 34 (2^5 + 2) in wide-open upper-right whitespace below ceiling
    x34, y34, v34, _ = r_pts[33]
    g.line((x34 + 14, y34, bpx(43), y34), fill=ink, width=3)
    g.text((bpx(43.8), y34), f"Peak at d = 34: {v34:.4f}", fill=ink, font=load_font(29, True), anchor="lm")

    # Annotate power-of-two dips (d = 16, 32, 64)
    x32, y32, v32, _ = r_pts[31]
    g.line((x32, y32 + 14, x32 + 54, y32 + 64), fill=teal, width=3)
    g.text((x32 + 62, y32 + 68), f"d = 32: {v32:.4f} (power-of-two dip)",
           fill=teal, font=load_font(28, True), anchor="lm")

    g.text((bx0, by1 + 188), "Checked for d = 1..10,000: max ratio 2.12106 at d = 8,194, strictly below 3/sqrt(2).",
           fill=slate, font=load_font(27, False), anchor="lm")

    save_crisp_png(im, OUT_DIR / "fig2_hypercube_asymptotics.png")


if __name__ == "__main__":
    build_fig1()
    build_fig2()
