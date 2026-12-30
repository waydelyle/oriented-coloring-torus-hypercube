#!/usr/bin/env python3
"""Generate publication-grade PNG figures for the oriented/pushable coloring repository.

Performs full preflight validation of .zenodo.json, CSV tables, torus witnesses,
and hypercube lower-bound certificates before rendering to in-memory buffers.
Writes ZERO files if any input validation or rendering check fails.

Uses Python 3 + Pillow (2x supersampled LANCZOS rendering, PNG-optimized <= 150 KB).
Outputs:
  figures/fig1_torus_and_small_cubes.png
  figures/fig2_hypercube_asymptotics.png
"""
from __future__ import annotations

import argparse
import io
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from typing import Any
from PIL import Image, ImageDraw, ImageFont

sys.dont_write_bytecode = True
_VERIF_DIR = str(Path(__file__).resolve().parent.parent / "verification")
if _VERIF_DIR not in sys.path:
    sys.path.insert(0, _VERIF_DIR)

from strict_io import (
    U_value,
    python_subprocess_cmd,
    require,
    run_strict_io_selftest,
    validate_auxiliary_certificates,
    validate_hypercube_bounds_csv,
    validate_torus_comparison_csv,
    validate_zenodo_metadata,
)
import verify_examples as _verify_examples
import verify_hypercube_lb as _verify_hypercube_lb

OUT_DIR = Path(__file__).resolve().parent
_PNG_MAGIC = b"\x89PNG\r\n\x1a\n"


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


def encode_crisp_png_bytes(img_2x: Image.Image, max_bytes: int = 150_000) -> tuple[bytes, tuple[int, int]]:
    w, h = img_2x.size
    img = img_2x.resize((w // 2, h // 2), Image.Resampling.LANCZOS)
    buf = io.BytesIO()
    pal = img.convert("P", palette=Image.Palette.ADAPTIVE, colors=256)
    pal.save(buf, format="PNG", optimize=True, dpi=(300, 300))
    payload = buf.getvalue()
    if len(payload) > max_bytes:
        buf = io.BytesIO()
        pal = img.convert("P", palette=Image.Palette.ADAPTIVE, colors=128)
        pal.save(buf, format="PNG", optimize=True, dpi=(300, 300))
        payload = buf.getvalue()
    require(payload.startswith(_PNG_MAGIC), "Rendered buffer is not a valid PNG")
    require(0 < len(payload) <= max_bytes, f"Rendered PNG exceeds {max_bytes} bytes ({len(payload)})")
    return payload, img.size


def _atomic_write_bytes(target: Path, payload: bytes) -> None:
    tmp_path = target.with_name(f".{target.name}.{os.getpid()}.tmp")
    try:
        tmp_path.write_bytes(payload)
        os.replace(tmp_path, target)
    except Exception:
        if tmp_path.exists():
            tmp_path.unlink()
        raise


def preflight_validate_inputs(repo_root: Path) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """Run complete shared validation on metadata, CSV tables, and all release witnesses."""
    validate_zenodo_metadata(repo_root / ".zenodo.json")
    torus_rows = validate_torus_comparison_csv(repo_root / "data" / "torus_comparison.csv")
    hb_rows = validate_hypercube_bounds_csv(repo_root / "data" / "hypercube_bounds.csv")
    _verify_examples.verify_examples(repo_root / "certificates", quiet=True, force_zenodo=True)
    _verify_hypercube_lb.verify_repo(repo_root, quiet=True)
    validate_auxiliary_certificates(repo_root)
    return torus_rows, hb_rows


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


def build_fig1_buffer(
    torus_rows: list[dict[str, Any]],
    hb_rows: list[dict[str, Any]],
) -> tuple[bytes, tuple[int, int]]:
    # Extract validated data points from CSV tables
    hb_by_d = {row["d"]: row for row in hb_rows}
    nenca_vals = [
        torus_rows[1]["best_prior_upper"],  # width 3: 16
        torus_rows[3]["best_prior_upper"],  # width 4: 18
        torus_rows[4]["best_prior_upper"],  # width 5: 20
        torus_rows[5]["best_prior_upper"],  # width 6: 22
        torus_rows[6]["best_prior_upper"],  # width 7: 24
    ]
    ochem_bound = torus_rows[7]["best_prior_upper"]
    nenca_general = torus_rows[8]["best_prior_upper"]
    qr23_bound = torus_rows[6]["qr23_bound"]
    c3c3_lb = torus_rows[0]["best_prior_upper"]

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

    y_min, y_max = 0, 30

    def py(val: float) -> float:
        return ay1 - (val - y_min) / (y_max - y_min) * (ay1 - ay0)

    x_labels = ["3", "4", "5", "6", "7", "8", ">=9"]
    n_cats = len(x_labels)

    def px(idx: float) -> float:
        pad = 120
        return ax0 + pad + idx * ((ax1 - ax0 - 2 * pad) / (n_cats - 1))

    imp_x0 = (px(3) + px(4)) / 2.0
    g.rectangle((imp_x0, ay0, ax1, ay1), fill=teal_fill)
    g.line((imp_x0, ay0, imp_x0, ay1), fill=teal, width=3)
    g.text(((imp_x0 + ax1) / 2.0, ay0 + 36), "QR_23 improves prior bounds",
           fill=teal, font=load_font(34, True), anchor="mm")
    g.text(((imp_x0 + ax1) / 2.0, ay0 + 82), "(min(m, n) >= 7)",
           fill=teal, font=load_font(30, False), anchor="mm")

    for yv in range(0, 31, 5):
        yy = py(yv)
        g.line((ax0, yy, ax1, yy), fill=grid_c, width=3)
        g.text((ax0 - 24, yy), str(yv), fill=slate, font=load_font(32, False), anchor="rm")
    g.line((ax0 - 12, py(qr23_bound), ax0, py(qr23_bound)), fill=teal, width=4)
    g.text((ax0 - 24, py(qr23_bound)), str(qr23_bound), fill=teal, font=load_font(32, True), anchor="rm")

    g.line((ax0, ay0, ax0, ay1), fill=axis_c, width=5)
    g.line((ax0, ay1, ax1, ay1), fill=axis_c, width=5)

    for i, lbl in enumerate(x_labels):
        xx = px(i)
        g.line((xx, ay1, xx, ay1 + 14), fill=axis_c, width=4)
        g.text((xx, ay1 + 46), lbl, fill=ink, font=load_font(34, True if i >= 4 else False), anchor="mm")
    g.text(((ax0 + ax1) / 2.0, ay1 + 114), "Minimum torus width min(m, n)",
           fill=ink, font=load_font(36, True), anchor="mm")

    ylbl = Image.new("RGBA", (600, 90), (255, 255, 255, 0))
    yg = ImageDraw.Draw(ylbl)
    yg.text((300, 45), "Oriented chromatic bound", fill=ink, font=load_font(36, True), anchor="mm")
    im.paste(ylbl.rotate(90, expand=True), (80, int((ay0 + ay1) / 2 - 300)), ylbl.rotate(90, expand=True))

    draw_dashed_line(g, ax0, py(nenca_general), ax1, py(nenca_general), "#7a6298", 6, dash=22, gap=14)
    g.text((ax0 + 22, py(nenca_general) - 24), f"Nenca general torus bound ({nenca_general}, Thm 6.4)",
           fill="#5c4678", font=load_font(28, True), anchor="lm")

    draw_dashed_line(g, ax0, py(ochem_bound), ax1, py(ochem_bound), rust, 6, dash=14, gap=10)
    g.text((ax0 + 22, py(ochem_bound) + 26), f"Ochem et al. max degree 4 bound ({ochem_bound}, Cor. 14)",
           fill=rust, font=load_font(28, True), anchor="lm")

    draw_dashed_line(g, ax0, py(c3c3_lb), ax1, py(c3c3_lb), slate, 4, dash=10, gap=12)
    g.text((ax0 + 36, py(c3c3_lb) - 24), f"Family lower bound: chi_o(C_3 x C_3) = {c3c3_lb} (Nenca)",
           fill=slate, font=load_font(28, False), anchor="lm")

    nenca_pts = [(px(i), py(val)) for i, val in enumerate(nenca_vals)]
    for p1, p2 in zip(nenca_pts, nenca_pts[1:]):
        g.line((p1[0], p1[1], p2[0], p2[1]), fill=navy, width=8)
    draw_dashed_line(g, px(4), py(nenca_vals[4]), px(5), py(ochem_bound), navy, 5, dash=10, gap=10)
    draw_dashed_line(g, px(5), py(ochem_bound), px(6), py(ochem_bound), navy, 5, dash=10, gap=10)

    for i, val in enumerate(nenca_vals):
        cx, cy = px(i), py(val)
        r = 16
        g.ellipse((cx - r, cy - r, cx + r, cy + r), fill="#ffffff", outline=navy, width=7)
        dy_off = 40 if i == 3 else (-34 if i < 4 else -38)
        g.text((cx, cy + dy_off), str(val), fill=navy, font=load_font(32, True), anchor="mm")

    for i in (5, 6):
        cx, cy = px(i), py(ochem_bound)
        r = 13
        g.rectangle((cx - r, cy - r, cx + r, cy + r), fill="#ffffff", outline=rust, width=6)

    draw_dashed_line(g, px(0), py(qr23_bound), imp_x0, py(qr23_bound), teal, 6, dash=14, gap=12)
    g.line((imp_x0, py(qr23_bound), ax1 - 30, py(qr23_bound)), fill=teal, width=10)
    for i in (4, 5, 6):
        cx, cy = px(i), py(qr23_bound)
        r = 17
        g.ellipse((cx - r, cy - r, cx + r, cy + r), fill=teal, outline="#ffffff", width=4)

    g.text((px(4), py(qr23_bound) + 46), "23 (-1 vs. 24)", fill=teal, font=load_font(28, True), anchor="mm")
    g.text(((px(5) + px(6)) / 2.0, py(qr23_bound) + 46), "23 (-3 vs. 26)", fill=teal, font=load_font(28, True), anchor="mm")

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

    groups = [
        ("Q_2 = C_4", "(control)", [hb_by_d[2]["vertices_2d"], 4, hb_by_d[2]["exact_chi_o"], hb_by_d[2]["exact_chi_p"]]),
        ("Q_3", "(chi_o <= 7: Pinlou 2006)", [hb_by_d[3]["vertices_2d"], 7, hb_by_d[3]["exact_chi_o"], hb_by_d[3]["exact_chi_p"]]),
        ("Q_4 = C_4 x C_4", "(new exact values)", [hb_by_d[4]["vertices_2d"], hb_by_d[4]["harmonious_U_d"], hb_by_d[4]["exact_chi_o"], hb_by_d[4]["exact_chi_p"]]),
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

    blx0, bly0, blx1, bly1 = bx0 + 36, by0 + 24, bx0 + 820, by0 + 292
    g.rounded_rectangle((blx0, bly0, blx1, bly1), radius=14, fill="#ffffff", outline="#ccd6e0", width=3)
    for i, (bc, bl) in enumerate(zip(bar_colors, bar_labels)):
        ry = bly0 + 40 + i * 62
        g.rectangle((blx0 + 28, ry - 18, blx0 + 74, ry + 18), fill=bc, outline=ink if i >= 2 else slate, width=3)
        g.text((blx0 + 96, ry), bl, fill=ink, font=load_font(29, i >= 2), anchor="lm")

    g.text((bx0, by1 + 188), "Note: At Q_4, Nenca's width-4 bound (18) and Wood's Eq. (1) bound (30) exceed the trivial 2^4 = 16.",
           fill=slate, font=load_font(28, False), anchor="lm")

    return encode_crisp_png_bytes(im)


def build_fig2_buffer(hb_rows: list[dict[str, Any]]) -> tuple[bytes, tuple[int, int]]:
    hb_by_d = {row["d"]: row for row in hb_rows}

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

    ax0, ay0, ax1, ay1 = 240, 340, 1860, 1450
    g.text((ax0, 266), "(a) Hypercube Color Bounds (Logarithmic Scale, d = 1 to 20)",
           fill=ink, font=load_font(44, True), anchor="lm")

    d_min, d_max = 1, 20
    ly_min, ly_max = 0.0, 21.0

    def px(d: float) -> float:
        return ax0 + (d - d_min) / (d_max - d_min) * (ax1 - ax0)

    def py(val: float) -> float:
        lv = math.log2(max(val, 1.0))
        return ay1 - (lv - ly_min) / (ly_max - ly_min) * (ay1 - ay0)

    for p in range(0, 22, 3):
        yy = py(2 ** p)
        g.line((ax0, yy, ax1, yy), fill=grid_c, width=3)
        lbl = f"2^{p}" if p > 0 else "1"
        g.text((ax0 - 22, yy), lbl, fill=slate, font=load_font(31, False), anchor="rm")

    for d in (1, 4, 8, 12, 16, 20):
        xx = px(d)
        g.line((xx, ay0, xx, ay1), fill=grid_c, width=3)
        g.line((xx, ay1, xx, ay1 + 14), fill=axis_c, width=4)
        g.text((xx, ay1 + 46), str(d), fill=ink, font=load_font(33, False), anchor="mm")

    poly_top = [(px(d), py(U_value(d))) for d in range(8, 21)]
    poly_bot = [(px(d), py(0.8007 * (2 ** (d / 2.0)))) for d in range(20, 7, -1)]
    g.polygon(poly_top + poly_bot, fill="#eef5f6")

    g.line((ax0, ay0, ax0, ay1), fill=axis_c, width=5)
    g.line((ax0, ay1, ax1, ay1), fill=axis_c, width=5)

    g.text(((ax0 + ax1) / 2.0, ay1 + 112), "Hypercube dimension d", fill=ink, font=load_font(36, True), anchor="mm")
    ylbl = Image.new("RGBA", (600, 90), (255, 255, 255, 0))
    yg = ImageDraw.Draw(ylbl)
    yg.text((300, 45), "Colors (log_2 scale)", fill=ink, font=load_font(36, True), anchor="mm")
    im.paste(ylbl.rotate(90, expand=True), (80, int((ay0 + ay1) / 2 - 300)), ylbl.rotate(90, expand=True))

    pts_triv = [(px(d), py(2 ** d)) for d in range(1, 21)]
    for p1, p2 in zip(pts_triv, pts_triv[1:]):
        draw_dashed_line(g, p1[0], p1[1], p2[0], p2[1], "#8a99a8", 5, dash=14, gap=10)

    pts_wood = [(px(d), py(2.0 * d * math.sqrt((2 ** d) - 1))) for d in range(1, 21)]
    for p1, p2 in zip(pts_wood, pts_wood[1:]):
        g.line((p1[0], p1[1], p2[0], p2[1]), fill=rust, width=7)

    pts_env = [(px(d), py((3.0 / math.sqrt(2.0)) * math.sqrt(d * (2 ** d)))) for d in range(1, 21)]
    for p1, p2 in zip(pts_env, pts_env[1:]):
        draw_dashed_line(g, p1[0], p1[1], p2[0], p2[1], "#6bb2b7", 5, dash=10, gap=8)

    pts_u = [(px(d), py(U_value(d))) for d in range(1, 21)]
    for p1, p2 in zip(pts_u, pts_u[1:]):
        g.line((p1[0], p1[1], p2[0], p2[1]), fill=teal, width=9)
    for d in range(1, 21):
        cx, cy = px(d), py(U_value(d))
        r = 11
        g.ellipse((cx - r, cy - r, cx + r, cy + r), fill=teal, outline="#ffffff", width=3)

    pts_hlb = [(px(d), py(math.sqrt(d * (2 ** d)))) for d in range(1, 21)]
    for p1, p2 in zip(pts_hlb, pts_hlb[1:]):
        draw_dashed_line(g, p1[0], p1[1], p2[0], p2[1], amber, 5, dash=12, gap=10)

    pts_olb = [(px(d), py(0.8007 * (2 ** (d / 2.0)))) for d in range(1, 21)]
    for p1, p2 in zip(pts_olb, pts_olb[1:]):
        g.line((p1[0], p1[1], p2[0], p2[1]), fill=navy, width=7)

    for d in (1, 2, 3, 4):
        val = hb_by_d[d]["exact_chi_o"]
        cx, cy = px(d), py(val)
        r = 12
        g.rectangle((cx - r, cy - r, cx + r, cy + r), fill=purple, outline="#ffffff", width=3)

    x_br = px(19.2)
    y_w19 = py(2.0 * 19.2 * math.sqrt((2 ** 19.2) - 1))
    y_u19 = py((3.0 / math.sqrt(2.0)) * math.sqrt(19.2 * (2 ** 19.2)))
    y_u19_bot = py(U_value(19))
    y_o19 = py(0.8007 * (2 ** (19.2 / 2.0)))

    g.line((x_br, y_w19 + 8, x_br, y_u19 - 8), fill=rust, width=5)
    g.line((x_br - 12, y_w19 + 8, x_br + 12, y_w19 + 8), fill=rust, width=4)
    g.line((x_br - 12, y_u19 - 8, x_br + 12, y_u19 - 8), fill=rust, width=4)
    g.line((x_br - 14, (y_w19 + y_u19) / 2.0, px(16.6), py(2 ** 18.8)), fill=rust, width=3)
    g.rounded_rectangle((px(11.6), py(2 ** 20.4), px(16.6), py(2 ** 18.8)),
                        radius=10, fill="#ffffff", outline=rust, width=3)
    g.text((px(14.1), py(2 ** 19.6)), "Theta(sqrt(d)) gain over Wood",
           fill=rust, font=load_font(27, True), anchor="mm")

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

    bx0, by0, bx1, by1 = 2080, 340, 3460, 1450
    g.text((bx0, 266), "(b) Tight Constant Ratio U(d) / sqrt(d * 2^d) (d = 1 to 64)",
           fill=ink, font=load_font(44, True), anchor="lm")

    ry_min, ry_max = 0.8, 2.35

    def bpx(d: float) -> float:
        return bx0 + (d - 1.0) / 63.0 * (bx1 - bx0)

    def bpy(r: float) -> float:
        return by1 - (r - ry_min) / (ry_max - ry_min) * (by1 - by0)

    for rv in (1.0, 1.25, 1.5, 1.75, 2.0, 2.25):
        yy = bpy(rv)
        g.line((bx0, yy, bx1, yy), fill=grid_c, width=3)
        g.text((bx0 - 22, yy), f"{rv:.2f}", fill=slate, font=load_font(31, False), anchor="rm")

    for d in (1, 8, 16, 32, 48, 64):
        xx = bpx(d)
        g.line((xx, by0, xx, by1), fill=grid_c, width=3)
        g.line((xx, by1, xx, by1 + 14), fill=axis_c, width=4)
        g.text((xx, by1 + 46), str(d), fill=ink, font=load_font(33, False), anchor="mm")

    limit = 3.0 / math.sqrt(2.0)
    g.rectangle((bx0, bpy(limit), bx1, bpy(1.0)), fill="#f4f9fa")

    g.line((bx0, by0, bx0, by1), fill=axis_c, width=5)
    g.line((bx0, by1, bx1, by1), fill=axis_c, width=5)

    g.text(((bx0 + bx1) / 2.0, by1 + 112), "Hypercube dimension d", fill=ink, font=load_font(36, True), anchor="mm")
    ylbl2 = Image.new("RGBA", (640, 90), (255, 255, 255, 0))
    yg2 = ImageDraw.Draw(ylbl2)
    yg2.text((320, 45), "Ratio U(d) / sqrt(d * 2^d)", fill=ink, font=load_font(36, True), anchor="mm")
    im.paste(ylbl2.rotate(90, expand=True), (1912, int((by0 + by1) / 2 - 320)), ylbl2.rotate(90, expand=True))

    draw_dashed_line(g, bx0, bpy(limit), bx1, bpy(limit), rust, 7, dash=18, gap=12)
    g.text((bx0 + 24, bpy(limit) - 34), "Sharp asymptotic ceiling: 3 / sqrt(2) = 2.12132...",
           fill=rust, font=load_font(30, True), anchor="lm")

    draw_dashed_line(g, bx0, bpy(1.0), bx1, bpy(1.0), amber, 6, dash=14, gap=10)
    g.text((bx1 - 16, bpy(1.0) + 34), "Harmonious edge-counting lower bound: sqrt(2m / (d * 2^d)) = 1.00",
           fill=amber, font=load_font(28, True), anchor="rm")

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

    x34, y34, v34, _ = r_pts[33]
    g.line((x34 + 14, y34, bpx(43), y34), fill=ink, width=3)
    g.text((bpx(43.8), y34), f"Peak at d = 34: {v34:.4f}", fill=ink, font=load_font(29, True), anchor="lm")

    x32, y32, v32, _ = r_pts[31]
    g.line((x32, y32 + 14, x32 + 54, y32 + 64), fill=teal, width=3)
    g.text((x32 + 62, y32 + 68), f"d = 32: {v32:.4f} (power-of-two dip)",
           fill=teal, font=load_font(28, True), anchor="lm")

    g.text((bx0, by1 + 188), "Checked for d = 1..10,000: max ratio 2.12106 at d = 8,194, strictly below 3/sqrt(2).",
           fill=slate, font=load_font(27, False), anchor="lm")

    return encode_crisp_png_bytes(im)


def generate_all_figures(repo_root: Path, out_dir: Path, *, quiet: bool = False) -> None:
    torus_rows, hb_rows = preflight_validate_inputs(repo_root)
    fig1_bytes, fig1_size = build_fig1_buffer(torus_rows, hb_rows)
    fig2_bytes, fig2_size = build_fig2_buffer(hb_rows)

    require(out_dir.is_dir(), f"{out_dir}: output directory does not exist")
    p1 = out_dir / "fig1_torus_and_small_cubes.png"
    p2 = out_dir / "fig2_hypercube_asymptotics.png"
    _atomic_write_bytes(p1, fig1_bytes)
    _atomic_write_bytes(p2, fig2_bytes)
    if not quiet:
        print(f"Wrote {p1.name}: {len(fig1_bytes):,} bytes ({fig1_size[0]}x{fig1_size[1]})")
        print(f"Wrote {p2.name}: {len(fig2_bytes):,} bytes ({fig2_size[0]}x{fig2_size[1]})")


def run_selftest() -> None:
    run_strict_io_selftest()
    repo_root = Path(__file__).resolve().parent.parent
    # Pre-validate shipped baselines cleanly before mutating
    preflight_validate_inputs(repo_root)

    with tempfile.TemporaryDirectory(prefix="selftest_figs_") as td:
        tmp = Path(td)
        out_ok = tmp / "out_ok"
        out_ok.mkdir()
        generate_all_figures(repo_root, out_ok, quiet=True)
        for name in ("fig1_torus_and_small_cubes.png", "fig2_hypercube_asymptotics.png"):
            raw = (out_ok / name).read_bytes()
            require(raw.startswith(_PNG_MAGIC), f"Selftest rendered invalid PNG: {name}")

        # Mutated temp repo must fail with ZERO files written
        bad_repo = tmp / "bad_repo"
        bad_repo.mkdir()
        shutil.copy(repo_root / ".zenodo.json", bad_repo / ".zenodo.json")
        shutil.copytree(repo_root / "data", bad_repo / "data")
        shutil.copytree(repo_root / "certificates", bad_repo / "certificates")
        zen = bad_repo / ".zenodo.json"
        zen.write_bytes(zen.read_bytes().replace(b'"v1.0.1"', b'"v9.9.9"'))

        out_bad = tmp / "out_bad"
        out_bad.mkdir()
        proc = subprocess.run(
            python_subprocess_cmd(
                Path(__file__).resolve(),
                "--repo-root",
                str(bad_repo),
                "--out-dir",
                str(out_bad),
            ),
            capture_output=True,
            text=True,
        )
        require(proc.returncode != 0, "Selftest failed: generate_figures accepted corrupted .zenodo.json")
        require(list(out_bad.iterdir()) == [], "Selftest failed: generate_figures wrote files on corrupted input")

    print("PASS generate_figures --selftest")


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate publication figures after strict input preflight.")
    parser.add_argument("--repo-root", type=Path, default=Path(__file__).resolve().parent.parent)
    parser.add_argument("--out-dir", type=Path, default=OUT_DIR)
    parser.add_argument("--selftest", action="store_true")
    args = parser.parse_args()
    if args.selftest:
        run_selftest()
    else:
        generate_all_figures(args.repo_root, args.out_dir)


if __name__ == "__main__":
    main()
