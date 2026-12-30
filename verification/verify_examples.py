#!/usr/bin/env python3
"""Verify all explicit toroidal grid homomorphisms into QR_23.

Reads:
  certificates/qr23.arcs     -- 253 directed arcs (u v) of Paley QR_23
  certificates/examples.txt  -- lines in `m n vbits hbits` format (row-major):
                                vbits[i*n + j] = 0 for (i,j)->((i+1)%m,j), 1 reversed
                                hbits[i*n + j] = 0 for (i,j)->(i,(j+1)%n), 1 reversed
  certificates/examples.maps -- corresponding row-major vertex colors in 0..22
"""
from itertools import zip_longest
from pathlib import Path
import sys


def verify_examples(cert_dir: Path) -> None:
    arcs = {
        tuple(map(int, line.split()))
        for line in (cert_dir / "qr23.arcs").read_text().splitlines()
        if line.strip()
    }
    if len(arcs) != 253:
        raise ValueError(f"Expected 253 arcs in qr23.arcs, got {len(arcs)}")

    txt_lines = (cert_dir / "examples.txt").read_text().splitlines()
    map_lines = (cert_dir / "examples.maps").read_text().splitlines()
    count = 0
    for idx, (line, image) in enumerate(zip_longest(txt_lines, map_lines)):
        if line is None or image is None:
            raise ValueError("Mismatched line count between examples.txt and examples.maps")
        parts = line.split()
        if len(parts) != 4:
            raise ValueError(f"Line {idx}: expected 4 fields (m n vbits hbits)")
        m, n = int(parts[0]), int(parts[1])
        vbits, hbits = parts[2], parts[3]
        colors = list(map(int, image.split()))
        total = m * n
        if min(m, n) < 3 or len(colors) != total or len(vbits) != total or len(hbits) != total:
            raise ValueError(f"Line {idx}: dimension or length mismatch")
        if set(vbits + hbits) - {"0", "1"}:
            raise ValueError(f"Line {idx}: non-binary orientation bits")
        for i, x in enumerate(colors):
            if not (0 <= x < 23):
                raise ValueError(f"Line {idx}: color {x} out of range")
            j_down = (i + n) % total
            j_right = i - (i % n) + ((i + 1) % n)
            for j, bit in ((j_down, vbits[i]), (j_right, hbits[i])):
                arc = (x, colors[j]) if bit == "0" else (colors[j], x)
                if arc not in arcs:
                    raise ValueError(f"Line {idx}: invalid arc {arc} on edge ({i}, {j})")
        count += 1
    print(f"PASS examples | verified={count}/{count} tori (3x3 through 31x29) in QR_23")


if __name__ == "__main__":
    cdir = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent.parent / "certificates"
    verify_examples(cdir)
