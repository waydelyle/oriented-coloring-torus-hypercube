#!/usr/bin/env python3
"""Verify all explicit toroidal grid homomorphisms into QR_23.

Reads:
  certificates/qr23.arcs     -- 253 directed arcs (u v) of Paley QR_23
  certificates/examples.txt  -- lines in `m n vbits hbits` format (row-major):
                                vbits[i*n + j] = 0 for (i,j)->((i+1)%m,j), 1 reversed
                                hbits[i*n + j] = 0 for (i,j)->(i,(j+1)%n), 1 reversed
  certificates/examples.maps -- corresponding row-major vertex colors in 0..22
"""
from __future__ import annotations

from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True
_SCRIPT_DIR = str(Path(__file__).resolve().parent)
if _SCRIPT_DIR not in sys.path:
    sys.path.insert(0, _SCRIPT_DIR)

from strict_io import (
    load_and_verify_qr23_arcs,
    parse_canonical_int,
    python_subprocess_cmd,
    read_strict_utf8_lf,
    require,
    run_strict_io_selftest,
    split_canonical_spaces,
    split_lf_lines,
    validate_zenodo_metadata,
    verify_torus_coloring,
)

EXPECTED_EXAMPLE_DIMS = (
    (3, 3),
    (3, 4),
    (4, 3),
    (4, 4),
    (7, 7),
    (8, 9),
    (13, 17),
    (31, 29),
)


def _should_validate_zenodo(cert_dir: Path, force_zenodo: bool) -> bool:
    if force_zenodo:
        return True
    parent = cert_dir.parent
    return (
        (parent / ".zenodo.json").exists()
        or (parent / "verification").is_dir()
        or (parent / "data").is_dir()
    )


def verify_examples(cert_dir: Path, *, quiet: bool = False, force_zenodo: bool = False) -> int:
    if _should_validate_zenodo(cert_dir, force_zenodo):
        validate_zenodo_metadata(cert_dir.parent / ".zenodo.json")

    arcs = load_and_verify_qr23_arcs(cert_dir / "qr23.arcs")

    txt_lines = split_lf_lines(
        read_strict_utf8_lf(cert_dir / "examples.txt"),
        require_trailing_lf=True,
        allow_empty=False,
        label=str(cert_dir / "examples.txt"),
    )
    map_lines = split_lf_lines(
        read_strict_utf8_lf(cert_dir / "examples.maps"),
        require_trailing_lf=True,
        allow_empty=False,
        label=str(cert_dir / "examples.maps"),
    )
    require(
        len(txt_lines) == len(map_lines),
        f"Mismatched line count between examples.txt ({len(txt_lines)}) and examples.maps ({len(map_lines)})",
    )
    require(
        len(txt_lines) == len(EXPECTED_EXAMPLE_DIMS),
        f"Expected {len(EXPECTED_EXAMPLE_DIMS)} torus examples, got {len(txt_lines)}",
    )

    dims_seen: list[tuple[int, int]] = []
    for idx, (line, image) in enumerate(zip(txt_lines, map_lines)):
        parts = split_canonical_spaces(line, expected_fields=4, label=f"examples.txt:{idx + 1}")
        m = parse_canonical_int(parts[0], label=f"examples.txt:{idx + 1} m")
        n = parse_canonical_int(parts[1], label=f"examples.txt:{idx + 1} n")
        vbits, hbits = parts[2], parts[3]
        dims_seen.append((m, n))

        color_tokens = split_canonical_spaces(image, expected_fields=m * n, label=f"examples.maps:{idx + 1}")
        colors = [
            parse_canonical_int(tok, label=f"examples.maps:{idx + 1}[{c_idx}]")
            for c_idx, tok in enumerate(color_tokens)
        ]
        verify_torus_coloring(m, n, vbits, hbits, colors, arcs, label=f"Line {idx}")

    require(
        tuple(dims_seen) == EXPECTED_EXAMPLE_DIMS,
        f"Unexpected torus example dimensions: {dims_seen!r}",
    )
    count = len(txt_lines)
    if not quiet:
        print(f"PASS examples | verified={count}/{count} tori (3x3 through 31x29) in QR_23")
    return count


def run_selftest() -> None:
    run_strict_io_selftest()
    repo_root = Path(__file__).resolve().parent.parent
    cert_dir = repo_root / "certificates"
    # Pre-validate shipped baselines cleanly before mutating
    verify_examples(cert_dir, quiet=True, force_zenodo=True)

    with tempfile.TemporaryDirectory(prefix="selftest_examples_") as td:
        tmp = Path(td)
        for name in ("qr23.arcs", "examples.txt", "examples.maps"):
            shutil.copy(cert_dir / name, tmp / name)

        # Baseline temp copy must pass
        proc_ok = subprocess.run(
            python_subprocess_cmd(Path(__file__).resolve(), str(tmp)),
            capture_output=True,
            text=True,
        )
        require(proc_ok.returncode == 0, f"Baseline temp copy failed: {proc_ok.stderr}")

        # Probe 1: reversed arc in qr23.arcs
        p1 = tmp / "p1"
        p1.mkdir()
        for name in ("examples.txt", "examples.maps"):
            shutil.copy(cert_dir / name, p1 / name)
        arc_lines = split_lf_lines(read_strict_utf8_lf(cert_dir / "qr23.arcs"), label="qr23.arcs")
        arc_lines[0] = "1 0"
        (p1 / "qr23.arcs").write_bytes(("\n".join(arc_lines) + "\n").encode("utf-8"))
        proc1 = subprocess.run(python_subprocess_cmd(Path(__file__).resolve(), str(p1)), capture_output=True, text=True)
        require(proc1.returncode != 0, "Selftest failed: accepted reversed qr23.arcs")

        # Probe 2: CRLF injected into examples.maps
        p2 = tmp / "p2"
        p2.mkdir()
        for name in ("qr23.arcs", "examples.txt"):
            shutil.copy(cert_dir / name, p2 / name)
        (p2 / "examples.maps").write_bytes((cert_dir / "examples.maps").read_bytes().replace(b"\n", b"\r\n"))
        proc2 = subprocess.run(python_subprocess_cmd(Path(__file__).resolve(), str(p2)), capture_output=True, text=True)
        require(proc2.returncode != 0, "Selftest failed: accepted CRLF in examples.maps")

        # Probe 3: truncated examples.txt and examples.maps (7 rows instead of 8)
        p3 = tmp / "p3"
        p3.mkdir()
        shutil.copy(cert_dir / "qr23.arcs", p3 / "qr23.arcs")
        for name in ("examples.txt", "examples.maps"):
            rows = split_lf_lines(read_strict_utf8_lf(cert_dir / name), label=name)
            (p3 / name).write_bytes(("\n".join(rows[:-1]) + "\n").encode("utf-8"))
        proc3 = subprocess.run(python_subprocess_cmd(Path(__file__).resolve(), str(p3)), capture_output=True, text=True)
        require(proc3.returncode != 0, "Selftest failed: accepted truncated examples")

    print("PASS verify_examples --selftest")


if __name__ == "__main__":
    if len(sys.argv) == 2 and sys.argv[1] == "--selftest":
        run_selftest()
    elif len(sys.argv) <= 2:
        default_dir = Path(__file__).resolve().parent.parent / "certificates"
        cdir = Path(sys.argv[1]) if len(sys.argv) == 2 else default_dir
        verify_examples(cdir, force_zenodo=(len(sys.argv) == 1))
    else:
        print(f"Usage: {sys.argv[0]} [cert_dir | --selftest]", file=sys.stderr)
        sys.exit(2)
