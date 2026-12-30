#!/usr/bin/env python3
"""Hostile negative-control suite (>= 12 mutated certificate tests).

Pre-validates all shipped baselines cleanly, copies certificates into an isolated
temporary directory, injects targeted corruptions covering every verifier, and
enforces 100% non-zero rejection under -B and -O/-OO.
"""
from __future__ import annotations

import gzip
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
    decode_strict_utf8_lf,
    parse_canonical_int,
    python_subprocess_cmd,
    read_strict_utf8_lf,
    require,
    run_strict_io_selftest,
    split_canonical_spaces,
    split_lf_lines,
    validate_auxiliary_certificates,
    validate_hypercube_bounds_csv,
    validate_torus_comparison_csv,
    validate_zenodo_metadata,
)


def expect_pass(name: str, cmd: list[str]) -> None:
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        detail = (proc.stderr.strip() or proc.stdout.strip())
        raise RuntimeError(f"BASELINE PRE-VALIDATION FAILED ({name}): {detail}")


def expect_reject(name: str, cmd: list[str]) -> None:
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode == 0:
        raise RuntimeError(f"NEGATIVE CONTROL FAILED (accepted corrupted input): {name}\n{proc.stdout}")
    combined = proc.stderr.strip() or proc.stdout.strip()
    reason = combined.split("\n")[-1] if combined else f"exit code {proc.returncode}"
    print(f"REJECTED [OK] {name} -> {reason}")


def prevalidate_python_baselines(repo: Path) -> None:
    verif = repo / "verification"
    certs = repo / "certificates"
    validate_zenodo_metadata(repo / ".zenodo.json")
    validate_hypercube_bounds_csv(repo / "data" / "hypercube_bounds.csv")
    validate_torus_comparison_csv(repo / "data" / "torus_comparison.csv")
    validate_auxiliary_certificates(repo)
    expect_pass("baseline_verify_examples", python_subprocess_cmd(verif / "verify_examples.py", str(certs)))
    expect_pass("baseline_verify_hypercube_lb", python_subprocess_cmd(verif / "verify_hypercube_lb.py", str(repo)))


def run_python_negative_controls(repo: Path, tmp: Path) -> int:
    verif = repo / "verification"
    certs = repo / "certificates"
    tested = 0

    # A. examples.maps: perturb one vertex color in example 0
    c3dir = tmp / "ex_mut"
    c3dir.mkdir()
    shutil.copy(certs / "qr23.arcs", c3dir / "qr23.arcs")
    shutil.copy(certs / "examples.txt", c3dir / "examples.txt")
    ex_maps = split_lf_lines(read_strict_utf8_lf(certs / "examples.maps"), label="examples.maps")
    row0 = [parse_canonical_int(tok, label="examples.maps[0]") for tok in split_canonical_spaces(ex_maps[0])]
    row0[0] = (row0[0] + 1) % 23
    ex_maps[0] = " ".join(str(x) for x in row0)
    (c3dir / "examples.maps").write_bytes(("\n".join(ex_maps) + "\n").encode("utf-8"))
    expect_reject("3_examples_invalid_arc", python_subprocess_cmd(verif / "verify_examples.py", str(c3dir)))
    tested += 1

    # B. Full repo copy mutations targeting strict JSON, CSV, CNF, and LF rules
    repo_mut = tmp / "repo_mut"
    repo_mut.mkdir()
    shutil.copy(repo / ".zenodo.json", repo_mut / ".zenodo.json")
    shutil.copytree(repo / "data", repo_mut / "data")
    shutil.copytree(repo / "certificates", repo_mut / "certificates")

    # B1. Duplicate key in .zenodo.json
    zen_path = repo_mut / ".zenodo.json"
    orig_zen = zen_path.read_bytes()
    zen_path.write_bytes(orig_zen.replace(b'"version": "v1.0.1",', b'"version": "v1.0.1",\n  "version": "v1.0.1",'))
    expect_reject("13_zenodo_duplicate_key", python_subprocess_cmd(verif / "verify_hypercube_lb.py", str(repo_mut)))
    zen_path.write_bytes(orig_zen)
    tested += 1

    # B2. Bad ORCID checksum in .zenodo.json
    zen_path.write_bytes(orig_zen.replace(b"0009-0002-3379-4540", b"0009-0002-3379-4541"))
    expect_reject("14_zenodo_bad_orcid", python_subprocess_cmd(verif / "verify_hypercube_lb.py", str(repo_mut)))
    zen_path.write_bytes(orig_zen)
    tested += 1

    # B3. Corrupted prose cell in torus_comparison.csv
    tcsv = repo_mut / "data" / "torus_comparison.csv"
    orig_tcsv = tcsv.read_bytes()
    tcsv.write_bytes(orig_tcsv.replace(b"Nenca", b"Xenca", 1))
    expect_reject("15_torus_csv_prose_tamper", python_subprocess_cmd(verif / "verify_hypercube_lb.py", str(repo_mut)))
    tcsv.write_bytes(orig_tcsv)
    tested += 1

    # B4. UTF-8 BOM prepended to data/bounds.txt
    btxt = repo_mut / "data" / "bounds.txt"
    orig_btxt = btxt.read_bytes()
    btxt.write_bytes(b"\xef\xbb\xbf" + orig_btxt)
    expect_reject("16_bounds_utf8_bom", python_subprocess_cmd(verif / "verify_hypercube_lb.py", str(repo_mut)))
    btxt.write_bytes(orig_btxt)
    tested += 1

    return tested


def run_selftest() -> None:
    run_strict_io_selftest()
    repo = Path(__file__).resolve().parent.parent
    prevalidate_python_baselines(repo)
    with tempfile.TemporaryDirectory(prefix="negctrl_selftest_") as td:
        count = run_python_negative_controls(repo, Path(td))
    print(f"PASS verify_negative_controls --selftest | {count}/{count} Python hostile mutations rejected")


def main() -> None:
    if len(sys.argv) == 2 and sys.argv[1] == "--selftest":
        run_selftest()
        return

    if len(sys.argv) != 3:
        print(f"Usage: {sys.argv[0]} <repo_root> <compiled_bin_dir> | --selftest", file=sys.stderr)
        sys.exit(2)

    repo = Path(sys.argv[1])
    bindir = Path(sys.argv[2])
    certs = repo / "certificates"

    v_torus = str(bindir / "verify_torus_qr23")
    v_drat = str(bindir / "verify_drat")
    v_ub = str(bindir / "verify_hypercube_ub")
    v_harm = str(bindir / "verify_harmonious")

    # Pre-validate ALL shipped baselines cleanly BEFORE mutating any certificate
    prevalidate_python_baselines(repo)
    expect_pass("baseline_torus_qr23", [v_torus, str(certs / "qr23.arcs"), str(certs / "bad23.txt.gz"), "--skip-torus"])
    for stem in ("q3o", "q3p", "q4o", "q4p"):
        expect_pass(f"baseline_drat_{stem}", [v_drat, str(certs / f"{stem}.cnf"), str(certs / f"{stem}.drat")])
    expect_pass("baseline_ub_q3", [v_ub, str(certs), "--dim", "3"])
    expect_pass("baseline_ub_q4", [v_ub, str(certs), "--dim", "4"])
    expect_pass("baseline_harmonious", [v_harm, str(certs / "family.txt.gz")])

    with tempfile.TemporaryDirectory(prefix="negctrl_") as td:
        tmp = Path(td)

        # 1. qr23.arcs: reverse single arc 0 -> 1 to 1 -> 0
        c1 = tmp / "qr23_bad.arcs"
        lines = split_lf_lines(read_strict_utf8_lf(certs / "qr23.arcs"), label="qr23.arcs")
        mut = [("1 0" if ln == "0 1" else ln) for ln in lines]
        require(mut != lines, "Failed to inject 0 -> 1 reversal into qr23.arcs")
        c1.write_bytes(("\n".join(mut) + "\n").encode("utf-8"))
        expect_reject("1_qr23_arc_reversal", [v_torus, str(c1), str(certs / "bad23.txt.gz"), "--skip-torus"])

        # 2. bad23.txt.gz: replace B mask in row 0 with C mask (makes square colorable)
        c2 = tmp / "bad23_mut.txt.gz"
        with gzip.open(certs / "bad23.txt.gz", "rb") as f:
            brows = split_lf_lines(decode_strict_utf8_lf(f.read(), label="bad23.txt.gz"), label="bad23.txt.gz")
        parts = split_canonical_spaces(brows[0], label="bad23.txt.gz:1")
        require(len(parts) >= 3, "Unexpected bad23.txt.gz row format")
        parts[1] = parts[2]
        brows[0] = " ".join(parts)
        with gzip.open(c2, "wb", compresslevel=1) as f:
            f.write(("\n".join(brows) + "\n").encode("utf-8"))
        expect_reject("2_bad23_colorable_row", [v_torus, str(certs / "qr23.arcs"), str(c2), "--skip-torus"])

        # 3 & 13..16: Python verifier negative controls
        py_count = run_python_negative_controls(repo, tmp)

        # 4. q3.bin: set vertex 1 color equal to vertex 0 color in map 0 (monochromatic edge)
        c4dir = tmp / "q3_loop"
        c4dir.mkdir()
        shutil.copy(certs / "q3.txt", c4dir / "q3.txt")
        q3b = bytearray((certs / "q3.bin").read_bytes())
        require(len(q3b) >= 4, "q3.bin too short")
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
        require(len(q4raw) >= 8, "q4.bin.gz decompressed payload too short")
        q4_oor = bytearray(q4raw)
        q4_oor[0] = (q4_oor[0] & 0xF0) | 9
        with gzip.open(c5dir / "q4.bin.gz", "wb", compresslevel=1) as f:
            f.write(q4_oor)
        expect_reject("5_q4_color_out_of_range", [v_ub, str(c5dir), "--dim", "4"])

        # 6. q4.txt: toggle bit 0 in push mask of rep 0 (causes opposing arcs after push)
        c6dir = tmp / "q4_push"
        c6dir.mkdir()
        q4_lines = split_lf_lines(read_strict_utf8_lf(certs / "q4.txt"), label="q4.txt")
        r0, p0, col0 = [
            parse_canonical_int(tok, label="q4.txt:1") for tok in split_canonical_spaces(q4_lines[0], expected_fields=3)
        ]
        q4_lines_push = q4_lines.copy()
        q4_lines_push[0] = f"{r0} {p0 ^ 1} {col0}"
        (c6dir / "q4.txt").write_bytes(("\n".join(q4_lines_push) + "\n").encode("utf-8"))
        shutil.copy(certs / "q4.bin.gz", c6dir / "q4.bin.gz")
        expect_reject("6_q4_push_mask_corrupted", [v_ub, str(c6dir), "--dim", "4"])

        # 7. q4.txt: drop 1 of 560 orbit representatives (incomplete switching-class coverage)
        c7dir = tmp / "q4_gap"
        c7dir.mkdir()
        (c7dir / "q4.txt").write_bytes(("\n".join(q4_lines[:-1]) + "\n").encode("utf-8"))
        rep_bytes = (1 << 14) * 8
        require(len(q4raw) > rep_bytes, "q4.bin.gz shorter than one orbit representative")
        with gzip.open(c7dir / "q4.bin.gz", "wb", compresslevel=1) as f:
            f.write(q4raw[:-rep_bytes])
        expect_reject("7_q4_missing_orbit_rep", [v_ub, str(c7dir), "--dim", "4"])

        # 8. q3.bin: proper coloring with opposing arcs between same color pair
        c8dir = tmp / "q3_opposed"
        c8dir.mkdir()
        shutil.copy(certs / "q3.txt", c8dir / "q3.txt")
        q3_opp = bytearray((certs / "q3.bin").read_bytes())
        packed = 0
        for v in range(8):
            packed |= (v.bit_count() & 1) << (4 * v)
        q3_opp[0:4] = packed.to_bytes(4, "little")
        (c8dir / "q3.bin").write_bytes(bytes(q3_opp))
        expect_reject("8_q3_proper_opposed_arcs", [v_ub, str(c8dir), "--dim", "3"])

        # 9. family.txt.gz: change Q_4 vertex 0 color to vertex 3 color (proper, no loop, pair collision)
        c9 = tmp / "family_mut.txt.gz"
        with gzip.open(certs / "family.txt.gz", "rb") as f:
            flines = split_lf_lines(decode_strict_utf8_lf(f.read(), label="family.txt.gz"), label="family.txt.gz")
        require(len(flines) >= 4, "family.txt.gz missing Q_4 row")
        q4f = [parse_canonical_int(tok, label="family.txt.gz:4") for tok in split_canonical_spaces(flines[3])]
        require(len(q4f) == 17 and q4f[0] == 4, "Unexpected Q_4 row in family.txt.gz")
        q4f[1 + 0] = q4f[1 + 3]
        flines[3] = " ".join(str(x) for x in q4f)
        with gzip.open(c9, "wb", compresslevel=1) as f:
            f.write(("\n".join(flines) + "\n").encode("utf-8"))
        expect_reject("9_family_harmonious_collision", [v_harm, str(c9)])

        # 10. q4o.drat: flip sign bit of first literal in first 'a' lemma
        c10 = tmp / "q4o_flip.drat"
        drat_bytes = bytearray((certs / "q4o.drat").read_bytes())
        require(len(drat_bytes) >= 2 and drat_bytes[0] == ord("a"), "q4o.drat does not start with binary 'a' lemma")
        drat_bytes[1] ^= 1
        c10.write_bytes(bytes(drat_bytes))
        expect_reject("10_drat_flipped_literal_sign", [v_drat, str(certs / "q4o.cnf"), str(c10)])

        # 11. q4p.drat: truncate final empty-clause record ('a', 0x00)
        c11 = tmp / "q4p_trunc.drat"
        drat_p = (certs / "q4p.drat").read_bytes()
        require(len(drat_p) >= 2 and drat_p[-2:] == b"a\x00", "q4p.drat does not end with empty-clause record")
        c11.write_bytes(drat_p[:-2])
        expect_reject("11_drat_truncated_empty_clause", [v_drat, str(certs / "q4p.cnf"), str(c11)])

        # 12. Mismatched CNF + DRAT (q3p.cnf with q3o.drat)
        expect_reject("12_drat_mismatched_cnf", [v_drat, str(certs / "q3p.cnf"), str(certs / "q3o.drat")])

    total = 11 + py_count
    print(f"PASS negative controls | {total}/{total} hostile mutations rejected")


if __name__ == "__main__":
    main()
