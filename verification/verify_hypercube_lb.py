#!/usr/bin/env python3
"""Standalone verifier for hypercube lower bounds and Q_2 control.

Verifies:
  1. Release metadata (.zenodo.json) and CSV tables (hypercube_bounds.csv,
     torus_comparison.csv).
  2. Exhaustive Q_2 = C_4 control over all 16 orientations (chi_o = chi_p = 4)
     and checks data/control.txt.
  3. Exact .arcs correspondence with data/bounds.txt for q3o, q3p, q4o, q4p.
  4. Exact clause-set and cardinality equality of certificates/{q3o,q3p,q4o,q4p}.cnf
     against the first-principles SAT encoding specification.
  5. Independent zero-SAT GF(2) partition UNSAT proof for all four lower bounds:
     chi_o(Q_3) >= 7 (k=6 UNSAT), chi_p(Q_3) >= 5 (k=4 UNSAT),
     chi_o(Q_4) >= 9 (k=8 UNSAT), chi_p(Q_4) >= 8 (k=7 UNSAT).
"""
from __future__ import annotations

from itertools import combinations, product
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
    ensure_non_bool_int,
    parse_canonical_int,
    python_subprocess_cmd,
    read_strict_utf8_lf,
    require,
    run_strict_io_selftest,
    split_canonical_spaces,
    split_lf_lines,
    validate_hypercube_bounds_csv,
    validate_torus_comparison_csv,
    validate_zenodo_metadata,
)

EXPECTED_BOUNDS_DIMS = {
    3: (7, 5),
    4: (9, 8),
}


def verify_q2_control(data_dir: Path, *, quiet: bool = False) -> None:
    qr7 = {
        (x, y)
        for x in range(7)
        for y in range(7)
        if x != y and ((y - x) % 7) in {1, 2, 4}
    }
    edges_c4 = [(0, 1), (1, 2), (2, 3), (3, 0)]
    control_path = data_dir / "control.txt"
    lines = split_lf_lines(
        read_strict_utf8_lf(control_path),
        require_trailing_lf=True,
        allow_empty=False,
        label=str(control_path),
    )
    require(len(lines) == 16, f"{control_path}: expected 16 rows, got {len(lines)}")

    seen: set[int] = set()
    for idx, line in enumerate(lines):
        tokens = split_canonical_spaces(line, expected_fields=5, label=f"{control_path}:{idx + 1}")
        vals = [parse_canonical_int(tok, label=f"{control_path}:{idx + 1}[{c}]") for c, tok in enumerate(tokens)]
        mask, cols = vals[0], vals[1:]
        require(0 <= mask < 16, f"{control_path}:{idx + 1}: mask {mask} out of range 0..15")
        require(mask not in seen, f"{control_path}:{idx + 1}: duplicate C_4 mask {mask}")
        for v_idx, col in enumerate(cols):
            require(0 <= col < 7, f"{control_path}:{idx + 1}: color {col} out of range 0..6 at vertex {v_idx}")
        used_arcs: set[tuple[int, int]] = set()
        for e_idx, (u, v) in enumerate(edges_c4):
            a, b = (cols[u], cols[v]) if ((mask >> e_idx) & 1) else (cols[v], cols[u])
            require(a != b, f"{control_path}:{idx + 1}: monochromatic edge ({u}, {v}) on mask {mask}")
            require((a, b) in qr7, f"{control_path}:{idx + 1}: invalid QR_7 arc {(a, b)} on C_4 mask {mask}")
            require((b, a) not in used_arcs, f"{control_path}:{idx + 1}: opposing arcs {(a, b)} on mask {mask}")
            used_arcs.add((a, b))
        seen.add(mask)
    require(seen == set(range(16)), f"{control_path}: does not cover all 16 orientations of C_4")

    max_o = 0
    max_p = 0
    for mask in range(16):
        def has_k(k: int, pushable: bool) -> bool:
            pushes = range(16) if pushable else (0,)
            for p in pushes:
                for col in product(range(k), repeat=4):
                    used: set[tuple[int, int]] = set()
                    ok = True
                    for e_idx, (u, v) in enumerate(edges_c4):
                        rev = ((mask >> e_idx) ^ (p >> u) ^ (p >> v)) & 1
                        a, b = (col[u], col[v]) if not rev else (col[v], col[u])
                        if a == b or (b, a) in used:
                            ok = False
                            break
                        used.add((a, b))
                    if ok:
                        return True
            return False

        found_o = 0
        for k in range(1, 5):
            if has_k(k, False):
                found_o = k
                break
        require(found_o > 0, f"No oriented coloring found for C_4 mask {mask}")
        max_o = max(max_o, found_o)

        found_p = 0
        for k in range(1, 5):
            if has_k(k, True):
                found_p = k
                break
        require(found_p > 0, f"No pushable coloring found for C_4 mask {mask}")
        max_p = max(max_p, found_p)

    require(max_o == 4 and max_p == 4, f"Unexpected Q_2 exact values: chi_o={max_o}, chi_p={max_p}")
    if not quiet:
        print("PASS Q_2 = C_4 control | orientations=16 exact chi_o=4 chi_p=4")


def build_expected_cnf(d: int, k: int, mask: int, push: bool):
    ensure_non_bool_int(d, label="d")
    ensure_non_bool_int(k, label="k")
    ensure_non_bool_int(mask, label="mask")
    require(isinstance(push, bool), "push must be bool")
    require(d >= 1 and k >= 1, f"Invalid parameters d={d}, k={k}")
    num_edges = d * (1 << (d - 1))
    require(0 <= mask < (1 << num_edges), f"mask {mask} out of range for Q_{d}")

    n = 1 << d
    clauses: list[list[int]] = []
    X = lambda v, c: 1 + c + v * k
    Z = lambda v: 1 + n * k + v
    offset = n * k + (n if push else 0)
    directions = {pair: offset + i + 1 for i, pair in enumerate(combinations(range(k), 2))}
    for v in range(n):
        clauses.append([X(v, c) for c in range(k)])
        for c, h in combinations(range(k), 2):
            clauses.append([-X(v, c), -X(v, h)])
        for c in range(k):
            if c:
                clauses.append([-X(v, c)] + [X(u, c - 1) for u in range(v)])
            if push:
                clauses.append([-X(v, c), -Z(v)] + [X(u, c) for u in range(v)])
    arcs: list[tuple[int, int]] = []
    for u, v in combinations(range(n), 2):
        if (u ^ v).bit_count() != 1:
            continue
        if (mask >> len(arcs)) & 1:
            u, v = v, u
        arcs.append((u, v))
        for a, b in product(range(k), repeat=2):
            terms = [-X(u, a), -X(v, b)]
            if a == b:
                clauses.append(terms)
                continue
            t = directions[(a, b)] if a < b else -directions[(b, a)]
            if not push:
                clauses.append(terms + [t])
            else:
                for i, j in product(range(2), repeat=2):
                    clauses.append(
                        terms
                        + [
                            -Z(u) if i else Z(u),
                            -Z(v) if j else Z(v),
                            t if i == j else -t,
                        ]
                    )
    return offset + len(directions), clauses, arcs


def load_arcs(path: Path, d: int) -> list[tuple[int, int]]:
    lines = split_lf_lines(
        read_strict_utf8_lf(path),
        require_trailing_lf=True,
        allow_empty=False,
        label=str(path),
    )
    n = 1 << d
    expected_edges = d * (1 << (d - 1))
    require(len(lines) == expected_edges, f"{path}: expected {expected_edges} arcs, got {len(lines)}")
    edges: list[tuple[int, int]] = []
    seen_undir: set[tuple[int, int]] = set()
    for idx, line in enumerate(lines):
        tokens = split_canonical_spaces(line, expected_fields=2, label=f"{path}:{idx + 1}")
        u = parse_canonical_int(tokens[0], label=f"{path}:{idx + 1} u")
        v = parse_canonical_int(tokens[1], label=f"{path}:{idx + 1} v")
        require(0 <= u < n and 0 <= v < n, f"{path}:{idx + 1}: vertex out of range 0..{n - 1}")
        require((u ^ v).bit_count() == 1, f"{path}:{idx + 1}: ({u}, {v}) is not a Q_{d} edge")
        undir = (u, v) if u < v else (v, u)
        require(undir not in seen_undir, f"{path}:{idx + 1}: duplicate edge {undir}")
        seen_undir.add(undir)
        edges.append((u, v))
    return edges


def load_cnf(path: Path) -> tuple[int, list[list[int]]]:
    lines = split_lf_lines(
        read_strict_utf8_lf(path),
        require_trailing_lf=True,
        allow_empty=False,
        label=str(path),
    )
    header_parts = split_canonical_spaces(lines[0], expected_fields=4, label=f"{path}:1")
    require(header_parts[0] == "p" and header_parts[1] == "cnf", f"{path}:1: invalid DIMACS CNF header")
    nvars = parse_canonical_int(header_parts[2], label=f"{path}:1 nvars")
    nclauses = parse_canonical_int(header_parts[3], label=f"{path}:1 nclauses")
    require(nvars >= 1 and nclauses >= 1, f"{path}:1: invalid nvars/nclauses")
    require(
        len(lines) - 1 == nclauses,
        f"{path}: declared {nclauses} clauses, found {len(lines) - 1} clause lines",
    )

    clauses: list[list[int]] = []
    seen_canonical: set[tuple[int, ...]] = set()
    for line_no, line in enumerate(lines[1:], start=2):
        tokens = split_canonical_spaces(line, label=f"{path}:{line_no}")
        require(len(tokens) >= 2, f"{path}:{line_no}: empty or malformed clause")
        require(tokens[-1] == "0", f"{path}:{line_no}: clause must end with terminating 0")
        clause: list[int] = []
        seen_lits: set[int] = set()
        for t_idx, tok in enumerate(tokens[:-1]):
            val = parse_canonical_int(tok, allow_negative=True, label=f"{path}:{line_no}[{t_idx}]")
            require(val != 0, f"{path}:{line_no}: unexpected interior 0 literal")
            require(1 <= abs(val) <= nvars, f"{path}:{line_no}: literal {val} out of range 1..{nvars}")
            require(val not in seen_lits, f"{path}:{line_no}: duplicate literal {val} in clause")
            seen_lits.add(val)
            clause.append(val)
        canon = tuple(sorted(clause))
        require(canon not in seen_canonical, f"{path}:{line_no}: duplicate clause {canon}")
        seen_canonical.add(canon)
        clauses.append(clause)

    require(len(clauses) == nclauses, f"{path}: declared {nclauses} clauses, parsed {len(clauses)}")
    return nvars, clauses


def prove_gf2_unsat(arcs_path: Path, d: int, limit: int, allow_push: bool) -> int:
    n = 1 << d
    edges = load_arcs(arcs_path, d)
    expected_undir = sorted(
        (a, b) for a in range(n) for b in range(a + 1, n) if (a ^ b).bit_count() == 1
    )
    require(
        sorted((min(a, b), max(a, b)) for a, b in edges) == expected_undir,
        f"{arcs_path}: edge set does not match Q_{d}",
    )
    back: list[list[tuple[int, bool]]] = [[] for _ in range(n)]
    for a, b in edges:
        back[max(a, b)].append((min(a, b), a > b))
    colors: list[int] = []
    nodes = 0

    def extend(used: int, basis: dict[int, int]) -> None:
        nonlocal nodes
        v = len(colors)
        if v == n:
            raise ValueError(f"Counterexample found for {arcs_path.name}: {colors}")
        nodes += 1
        for c in range(min(used + 1, limit)):
            rows = basis.copy()
            for w, desc in back[v]:
                h = colors[w]
                if h == c:
                    break
                eq = (1 << (1 + n + min(c, h) * limit + max(c, h))) | int(desc != (h > c))
                if allow_push:
                    eq |= (2 << v) | (2 << w)
                while eq > 1:
                    pivot = eq.bit_length()
                    if pivot not in rows:
                        rows[pivot] = eq
                        break
                    eq ^= rows[pivot]
                if eq == 1:
                    break
            else:
                colors.append(c)
                extend(max(used, c + 1), rows)
                colors.pop()

    extend(0, {})
    return nodes


def verify_repo(root: Path, *, quiet: bool = False) -> None:
    cert_dir = root / "certificates"
    data_dir = root / "data"

    validate_zenodo_metadata(root / ".zenodo.json")
    hb_records = validate_hypercube_bounds_csv(data_dir / "hypercube_bounds.csv")
    validate_torus_comparison_csv(data_dir / "torus_comparison.csv")
    hb_by_dim = {rec["d"]: rec for rec in hb_records}

    verify_q2_control(data_dir, quiet=quiet)

    bounds_path = data_dir / "bounds.txt"
    bound_lines = split_lf_lines(
        read_strict_utf8_lf(bounds_path),
        require_trailing_lf=True,
        allow_empty=False,
        label=str(bounds_path),
    )
    require(
        len(bound_lines) == len(EXPECTED_BOUNDS_DIMS),
        f"{bounds_path}: expected {len(EXPECTED_BOUNDS_DIMS)} rows, got {len(bound_lines)}",
    )

    seen_dims: set[int] = set()
    for idx, line in enumerate(bound_lines):
        tokens = split_canonical_spaces(line, expected_fields=5, label=f"{bounds_path}:{idx + 1}")
        d, chi_o, mask_o, chi_p, mask_p = [
            parse_canonical_int(tok, label=f"{bounds_path}:{idx + 1}[{c}]")
            for c, tok in enumerate(tokens)
        ]
        require(d in EXPECTED_BOUNDS_DIMS, f"{bounds_path}:{idx + 1}: unexpected dimension d={d}")
        require(d not in seen_dims, f"{bounds_path}:{idx + 1}: duplicate dimension d={d}")
        seen_dims.add(d)

        exp_o, exp_p = EXPECTED_BOUNDS_DIMS[d]
        require(chi_o == exp_o and chi_p == exp_p, f"{bounds_path}:{idx + 1}: chi_o/chi_p mismatch for Q_{d}")
        require(
            hb_by_dim[d]["exact_chi_o"] == chi_o and hb_by_dim[d]["exact_chi_p"] == chi_p,
            f"{bounds_path}:{idx + 1}: mismatch with hypercube_bounds.csv for Q_{d}",
        )

        for push, k_unsat, mask in ((False, chi_o - 1, mask_o), (True, chi_p - 1, mask_p)):
            stem = f"q{d}{'p' if push else 'o'}"
            exp_vars, exp_clauses, exp_arcs = build_expected_cnf(d, k_unsat, mask, push)
            got_arcs = load_arcs(cert_dir / f"{stem}.arcs", d)
            require(got_arcs == exp_arcs, f"{stem}.arcs mismatch with bounds.txt")

            got_vars, got_clauses = load_cnf(cert_dir / f"{stem}.cnf")
            require(got_vars == exp_vars, f"{stem}.cnf variable count mismatch: {got_vars} != {exp_vars}")
            require(
                len(got_clauses) == len(exp_clauses),
                f"{stem}.cnf clause count mismatch: {len(got_clauses)} != {len(exp_clauses)}",
            )
            require(
                {tuple(sorted(c)) for c in got_clauses} == {tuple(sorted(c)) for c in exp_clauses},
                f"{stem}.cnf clause-set mismatch",
            )
            nodes = prove_gf2_unsat(cert_dir / f"{stem}.arcs", d, k_unsat, push)
            if not quiet:
                print(
                    f"PASS LB {stem} | k_unsat={k_unsat} vars={got_vars} clauses={len(got_clauses)} "
                    f"gf2_nodes={nodes} UNSAT"
                )

    require(seen_dims == set(EXPECTED_BOUNDS_DIMS.keys()), f"{bounds_path}: missing required dimensions")


def run_selftest() -> None:
    run_strict_io_selftest()
    repo_root = Path(__file__).resolve().parent.parent
    # Pre-validate shipped baselines cleanly before mutating
    verify_repo(repo_root, quiet=True)

    with tempfile.TemporaryDirectory(prefix="selftest_lb_") as td:
        tmp = Path(td)
        shutil.copy(repo_root / ".zenodo.json", tmp / ".zenodo.json")
        shutil.copytree(repo_root / "data", tmp / "data")
        shutil.copytree(repo_root / "certificates", tmp / "certificates")

        # Baseline temp copy must pass
        proc_ok = subprocess.run(
            python_subprocess_cmd(Path(__file__).resolve(), str(tmp)),
            capture_output=True,
            text=True,
        )
        require(proc_ok.returncode == 0, f"Baseline temp copy failed: {proc_ok.stderr}")

        # Probe 1: duplicate clause + bumped header count in q3o.cnf
        cnf_path = tmp / "certificates" / "q3o.cnf"
        orig_cnf = cnf_path.read_bytes()
        cnf_lines = split_lf_lines(read_strict_utf8_lf(cnf_path), label="q3o.cnf")
        hdr = cnf_lines[0].split(" ")
        hdr[3] = str(int(hdr[3]) + 1)
        cnf_lines[0] = " ".join(hdr)
        cnf_lines.append(cnf_lines[1])
        cnf_path.write_bytes(("\n".join(cnf_lines) + "\n").encode("utf-8"))
        proc1 = subprocess.run(python_subprocess_cmd(Path(__file__).resolve(), str(tmp)), capture_output=True, text=True)
        cnf_path.write_bytes(orig_cnf)
        require(proc1.returncode != 0, "Selftest failed: accepted duplicate CNF clause")

        # Probe 2: swapped rows in hypercube_bounds.csv
        csv_path = tmp / "data" / "hypercube_bounds.csv"
        orig_csv = csv_path.read_bytes()
        csv_lines = split_lf_lines(read_strict_utf8_lf(csv_path), label="hypercube_bounds.csv")
        csv_lines[1], csv_lines[2] = csv_lines[2], csv_lines[1]
        csv_path.write_bytes(("\n".join(csv_lines) + "\n").encode("utf-8"))
        proc2 = subprocess.run(python_subprocess_cmd(Path(__file__).resolve(), str(tmp)), capture_output=True, text=True)
        csv_path.write_bytes(orig_csv)
        require(proc2.returncode != 0, "Selftest failed: accepted swapped CSV rows")

        # Probe 3: corrupted .zenodo.json version
        zen_path = tmp / ".zenodo.json"
        orig_zen = zen_path.read_bytes()
        zen_path.write_bytes(orig_zen.replace(b'"v1.0.1"', b'"v1.0.0"'))
        proc3 = subprocess.run(python_subprocess_cmd(Path(__file__).resolve(), str(tmp)), capture_output=True, text=True)
        zen_path.write_bytes(orig_zen)
        require(proc3.returncode != 0, "Selftest failed: accepted wrong .zenodo.json version")

    print("PASS verify_hypercube_lb --selftest")


def main() -> None:
    if len(sys.argv) == 2 and sys.argv[1] == "--selftest":
        run_selftest()
    elif len(sys.argv) <= 2:
        root = Path(sys.argv[1]) if len(sys.argv) == 2 else Path(__file__).resolve().parent.parent
        verify_repo(root)
    else:
        print(f"Usage: {sys.argv[0]} [repo_root | --selftest]", file=sys.stderr)
        sys.exit(2)


if __name__ == "__main__":
    main()
