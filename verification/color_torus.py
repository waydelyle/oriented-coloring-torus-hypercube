#!/usr/bin/env python3
"""Construct a Paley QR_23 homomorphism for a toroidal grid C_m x C_n (m, n >= 3).

Input lines on stdin follow the `m n vbits hbits` format:
  - m, n: integer grid dimensions with m >= 3, n >= 3.
  - vbits: row-major binary string of length m*n; vbits[i*n + j] is '0' if the
    vertical edge goes (i, j) -> ((i + 1) % m, j) and '1' if reversed.
  - hbits: row-major binary string of length m*n; hbits[i*n + j] is '0' if the
    horizontal edge goes (i, j) -> (i, (j + 1) % n) and '1' if reversed.

Outputs row-major vertex colors in {0, ..., 22} on stdout.
"""
from __future__ import annotations

from pathlib import Path
import sys

sys.dont_write_bytecode = True
_SCRIPT_DIR = str(Path(__file__).resolve().parent)
if _SCRIPT_DIR not in sys.path:
    sys.path.insert(0, _SCRIPT_DIR)

from strict_io import (
    decode_strict_utf8_lf,
    ensure_non_bool_int,
    expected_qr23_arcs,
    load_and_verify_qr23_arcs,
    parse_canonical_int,
    read_strict_utf8_lf,
    require,
    run_strict_io_selftest,
    split_canonical_spaces,
    split_lf_lines,
    validate_zenodo_metadata,
    verify_torus_coloring,
)

P = range(23)
QR = {(i * i) % 23 for i in range(1, 12)}
_QR23_ARCS = expected_qr23_arcs()


def is_arc(u: int, v: int, rev: str) -> bool:
    return ((u - v if rev == "1" else v - u) % 23) in QR


def solve_cycle(states, ok):
    require(len(states) >= 3, "Cycle must have at least 3 layers")
    for start in states[0]:
        prev = [{start: None}]
        for i, layer in enumerate(states[1:]):
            pred = {}
            for t in layer:
                for r in prev[-1]:
                    if ok(i, r, t):
                        pred[t] = r
                        break
            if not pred:
                break
            prev.append(pred)
        if len(prev) == len(states):
            for t in prev[-1]:
                if ok(len(states) - 1, t, start):
                    path = []
                    for links in reversed(prev):
                        path.append(t)
                        t = links[t]
                    return path[::-1]
    raise ValueError("No cyclic homomorphism found")


def color_torus(m: int, n: int, vbits: str, hbits: str) -> list[int]:
    ensure_non_bool_int(m, label="m")
    ensure_non_bool_int(n, label="n")
    require(m >= 3 and n >= 3, f"Invalid torus dimensions ({m}, {n}): expected m >= 3 and n >= 3")
    total = m * n
    require(isinstance(vbits, str) and len(vbits) == total, "Invalid vbits length")
    require(isinstance(hbits, str) and len(hbits) == total, "Invalid hbits length")
    require(set(vbits) <= {"0", "1"} and set(hbits) <= {"0", "1"}, "Non-binary orientation bitstrings")

    rows = []
    for i in range(m - 2):
        states = [
            [x for x in P if not i or is_arc(rows[-1][j], x, vbits[(i - 1) * n + j])]
            for j in range(n)
        ]
        rows.append(solve_cycle(states, lambda j, a, b: is_arc(a, b, hbits[i * n + j])))
    ladder = [
        [
            (x, y)
            for x in P
            for y in P
            if is_arc(rows[-1][j], x, vbits[(m - 3) * n + j])
            and is_arc(x, y, vbits[(m - 2) * n + j])
            and is_arc(y, rows[0][j], vbits[(m - 1) * n + j])
        ]
        for j in range(n)
    ]
    last = solve_cycle(
        ladder,
        lambda j, a, b: all(is_arc(a[k], b[k], hbits[(m - 2 + k) * n + j]) for k in range(2)),
    )
    colors = [x for row in rows + list(zip(*last)) for x in row]
    verify_torus_coloring(m, n, vbits, hbits, colors, _QR23_ARCS, label=f"C_{m}xC_{n}")
    return colors


def run_selftest() -> None:
    run_strict_io_selftest()
    repo_root = Path(__file__).resolve().parent.parent
    validate_zenodo_metadata(repo_root / ".zenodo.json")
    arcs = load_and_verify_qr23_arcs(repo_root / "certificates" / "qr23.arcs")

    ex_lines = split_lf_lines(
        read_strict_utf8_lf(repo_root / "certificates" / "examples.txt"),
        require_trailing_lf=True,
        allow_empty=False,
        label="examples.txt",
    )
    require(len(ex_lines) == 8, f"Expected 8 shipped examples, got {len(ex_lines)}")
    for idx, line in enumerate(ex_lines):
        m_s, n_s, v_s, h_s = split_canonical_spaces(line, expected_fields=4, label=f"examples.txt:{idx + 1}")
        m = parse_canonical_int(m_s, label="m")
        n = parse_canonical_int(n_s, label="n")
        cols = color_torus(m, n, v_s, h_s)
        verify_torus_coloring(m, n, v_s, h_s, cols, arcs, label=f"selftest example {idx}")

    # Negative checks on invalid dimensions/bits/bools
    bad_calls = [
        (2, 3, "0" * 6, "0" * 6),
        (True, 3, "0" * 3, "0" * 3),
        (3, 3, "0" * 8 + "2", "0" * 9),
        (3, 3, "0" * 8, "0" * 9),
    ]
    for args in bad_calls:
        try:
            color_torus(*args)
        except ValueError:
            continue
        raise RuntimeError(f"color_torus accepted invalid input: {args!r}")

    print("PASS color_torus --selftest")


def main() -> None:
    if len(sys.argv) == 2 and sys.argv[1] == "--selftest":
        run_selftest()
        return
    if len(sys.argv) != 1:
        print(f"Usage: {sys.argv[0]} [--selftest] < instances.txt", file=sys.stderr)
        sys.exit(2)

    raw = decode_strict_utf8_lf(sys.stdin.buffer.read(), label="stdin")
    lines = split_lf_lines(raw, require_trailing_lf=False, allow_empty=False, label="stdin")
    for idx, line in enumerate(lines):
        m_s, n_s, v_s, h_s = split_canonical_spaces(line, expected_fields=4, label=f"stdin:{idx + 1}")
        m = parse_canonical_int(m_s, label=f"stdin:{idx + 1} m")
        n = parse_canonical_int(n_s, label=f"stdin:{idx + 1} n")
        print(*color_torus(m, n, v_s, h_s))


if __name__ == "__main__":
    main()
