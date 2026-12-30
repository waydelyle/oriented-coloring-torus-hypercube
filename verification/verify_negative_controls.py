#!/usr/bin/env python3
"""Hostile negative-control suite (>= 12 mutated certificate tests).

Copies certificates into an isolated temporary directory, injects targeted
corruptions covering every verifier, and asserts 100% non-zero rejection.
"""
import gzip
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


def expect_reject(name: str, cmd: list[str]) -> None:
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode == 0:
        raise RuntimeError(f"NEGATIVE CONTROL FAILED (accepted corrupted input): {name}\n{proc.stdout}")
    reason = (proc.stderr.strip() or proc.stdout.strip()).splitlines()[-1]
    print(f"REJECTED [OK] {name} -> {reason}")


def main() -> None:
    if len(sys.argv) != 3:
        print(f"Usage: {sys.argv[0]} <repo_root> <compiled_bin_dir>", file=sys.stderr)
        sys.exit(2)
    repo = Path(sys.argv[1])
    bindir = Path(sys.argv[2])
    certs = repo / "certificates"
    verif = repo / "verification"

    v_torus = str(bindir / "verify_torus_qr23")
    v_drat = str(bindir / "verify_drat")
    v_ub = str(bindir / "verify_hypercube_ub")
    v_harm = str(bindir / "verify_harmonious")

    with tempfile.TemporaryDirectory(prefix="negctrl_") as td:
        tmp = Path(td)

        # 1. qr23.arcs: reverse single arc 0 -> 1 to 1 -> 0
        c1 = tmp / "qr23_bad.arcs"
        lines = (certs / "qr23.arcs").read_text().splitlines()
        mut = [("1 0" if ln.strip() == "0 1" else ln) for ln in lines]
        c1.write_text("\n".join(mut) + "\n")
        expect_reject("1_qr23_arc_reversal", [v_torus, str(c1), str(certs / "bad23.txt.gz"), "--skip-torus"])

        # 2. bad23.txt.gz: replace B mask in row 0 with A mask (makes square colorable)
        c2 = tmp / "bad23_mut.txt.gz"
        with gzip.open(certs / "bad23.txt.gz", "rt") as f:
            brows = f.read().splitlines()
        parts = brows[0].split()
        # Swap B (parts[1]) with another valid pair list (parts[2], C) to make row 0 colorable
        parts[1] = parts[2]
        brows[0] = " ".join(parts)
        with gzip.open(c2, "wt") as f:
            f.write("\n".join(brows) + "\n")
        expect_reject("2_bad23_colorable_row", [v_torus, str(certs / "qr23.arcs"), str(c2), "--skip-torus"])

        # 3. examples.maps: perturb one vertex color in example 0
        c3dir = tmp / "ex_mut"
        c3dir.mkdir()
        shutil.copy(certs / "qr23.arcs", c3dir / "qr23.arcs")
        shutil.copy(certs / "examples.txt", c3dir / "examples.txt")
        ex_maps = (certs / "examples.maps").read_text().splitlines()
        row0 = list(map(int, ex_maps[0].split()))
        row0[0] = (row0[0] + 1) % 23
        ex_maps[0] = " ".join(map(str, row0))
        (c3dir / "examples.maps").write_text("\n".join(ex_maps) + "\n")
        expect_reject("3_examples_invalid_arc", [sys.executable, str(verif / "verify_examples.py"), str(c3dir)])

        # 4. q3.bin: set vertex 1 color equal to vertex 0 color in map 0 (monochromatic edge)
        c4dir = tmp / "q3_loop"
        c4dir.mkdir()
        shutil.copy(certs / "q3.txt", c4dir / "q3.txt")
        q3b = bytearray((certs / "q3.bin").read_bytes())
        c0 = q3b[0] & 0x0F
        q3b[0] = (c0 << 4) | c0
        (c4dir / "q3.bin").write_bytes(bytes(q3b))
        expect_reject("4_q3_monochromatic_edge", [v_ub, str(c4dir), "--dim", "3"])

        # 5. q4.bin.gz: set vertex 0 color to 9 (out of range 0..8) in map 0
        c5dir = tmp / "q4_oor"
        c5dir.mkdir()
        shutil.copy(certs / "q4.txt", c5dir / "q4.txt")
        with gzip.open(certs / "q4.bin.gz", "rb") as f:
            q4raw = bytearray(f.read())
        q4_oor = bytearray(q4raw)
        q4_oor[0] = (q4_oor[0] & 0xF0) | 9
        with gzip.open(c5dir / "q4.bin.gz", "wb", compresslevel=1) as f:
            f.write(q4_oor)
        expect_reject("5_q4_color_out_of_range", [v_ub, str(c5dir), "--dim", "4"])

        # 6. q4.txt: toggle bit 0 in push mask of rep 0 (causes opposing arcs after push)
        c6dir = tmp / "q4_push"
        c6dir.mkdir()
        q4_lines = (certs / "q4.txt").read_text().splitlines()
        r0, p0, col0 = map(int, q4_lines[0].split())
        q4_lines_push = q4_lines.copy()
        q4_lines_push[0] = f"{r0} {p0 ^ 1} {col0}"
        (c6dir / "q4.txt").write_text("\n".join(q4_lines_push) + "\n")
        shutil.copy(certs / "q4.bin.gz", c6dir / "q4.bin.gz")
        expect_reject("6_q4_push_mask_corrupted", [v_ub, str(c6dir), "--dim", "4"])

        # 7. q4.txt: drop 1 of 560 orbit representatives (incomplete switching-class coverage)
        c7dir = tmp / "q4_gap"
        c7dir.mkdir()
        (c7dir / "q4.txt").write_text("\n".join(q4_lines[:-1]) + "\n")
        # Also trim matching last rep's 16384*8 bytes from q4.bin.gz so truncation isn't the only reason
        rep_bytes = (1 << 14) * 8
        with gzip.open(c7dir / "q4.bin.gz", "wb", compresslevel=1) as f:
            f.write(q4raw[:-rep_bytes])
        expect_reject("7_q4_missing_orbit_rep", [v_ub, str(c7dir), "--dim", "4"])

        # 8. q3.bin: proper coloring with opposing arcs between same color pair
        c8dir = tmp / "q3_opposed"
        c8dir.mkdir()
        shutil.copy(certs / "q3.txt", c8dir / "q3.txt")
        # Construct proper 2-coloring (bipartition) of Q_3 on root=0 (all 0->1..): wait root=0 has
        # edge 0->1 (c0->c1) and edge 1->3 (c1->c0) -> opposing arcs between colors 0 and 1!
        q3_opp = bytearray((certs / "q3.bin").read_bytes())
        packed = 0
        for v in range(8):
            packed |= (bin(v).count("1") & 1) << (4 * v)
        q3_opp[0:4] = packed.to_bytes(4, "little")
        (c8dir / "q3.bin").write_bytes(bytes(q3_opp))
        expect_reject("8_q3_proper_opposed_arcs", [v_ub, str(c8dir), "--dim", "3"])

        # 9. family.txt.gz: change Q_4 vertex 0 color to vertex 3 color (proper, no loop, pair collision)
        c9 = tmp / "family_mut.txt.gz"
        with gzip.open(certs / "family.txt.gz", "rt") as f:
            flines = f.read().splitlines()
        q4f = list(map(int, flines[3].split()))
        # q4f[0] is d=4, q4f[1 + v] is color of vertex v; vertices 0 and 3 are non-adjacent even vertices
        q4f[1 + 0] = q4f[1 + 3]
        flines[3] = " ".join(map(str, q4f))
        with gzip.open(c9, "wt") as f:
            f.write("\n".join(flines) + "\n")
        expect_reject("9_family_harmonious_collision", [v_harm, str(c9)])

        # 10. q4o.drat: flip sign bit of first literal in first 'a' lemma
        c10 = tmp / "q4o_flip.drat"
        drat_bytes = bytearray((certs / "q4o.drat").read_bytes())
        assert drat_bytes[0] == ord("a")
        drat_bytes[1] ^= 1
        c10.write_bytes(bytes(drat_bytes))
        expect_reject("10_drat_flipped_literal_sign", [v_drat, str(certs / "q4o.cnf"), str(c10)])

        # 11. q4p.drat: truncate final empty-clause record ('a', 0x00)
        c11 = tmp / "q4p_trunc.drat"
        drat_p = (certs / "q4p.drat").read_bytes()
        assert drat_p[-2:] == b"a\x00"
        c11.write_bytes(drat_p[:-2])
        expect_reject("11_drat_truncated_empty_clause", [v_drat, str(certs / "q4p.cnf"), str(c11)])

        # 12. Mismatched CNF + DRAT (q3p.cnf with q3o.drat)
        expect_reject("12_drat_mismatched_cnf", [v_drat, str(certs / "q3p.cnf"), str(certs / "q3o.drat")])

    print("PASS negative controls | 12/12 hostile mutations rejected")


if __name__ == "__main__":
    main()
