#!/usr/bin/env python3
"""Standalone verifier for hypercube lower bounds and Q_2 control.

Verifies:
  1. Exhaustive Q_2 = C_4 control over all 16 orientations (chi_o = chi_p = 4)
     and checks data/control.txt.
  2. Exact .arcs correspondence with data/bounds.txt for q3o, q3p, q4o, q4p.
  3. Exact clause-set equality of certificates/{q3o,q3p,q4o,q4p}.cnf against
     the first-principles SAT encoding specification.
  4. Independent zero-SAT GF(2) partition UNSAT proof for all four lower bounds:
     chi_o(Q_3) >= 7 (k=6 UNSAT), chi_p(Q_3) >= 5 (k=4 UNSAT),
     chi_o(Q_4) >= 9 (k=8 UNSAT), chi_p(Q_4) >= 8 (k=7 UNSAT).
"""
from itertools import combinations, product
from pathlib import Path
import sys


def verify_q2_control(data_dir: Path) -> None:
    # Paley tournament QR_7 for control.txt check
    qr7 = {
        (x, y)
        for x in range(7)
        for y in range(7)
        if x != y and ((y - x) % 7) in {1, 2, 4}
    }
    edges_c4 = [(0, 1), (1, 2), (2, 3), (3, 0)]
    seen = set()
    for line in (data_dir / "control.txt").read_text().splitlines():
        if not line.strip():
            continue
        vals = list(map(int, line.split()))
        mask, cols = vals[0], vals[1:]
        if len(cols) != 4 or len(set(cols)) > 4:
            raise ValueError("Invalid control.txt row")
        for idx, (u, v) in enumerate(edges_c4):
            a, b = (cols[u], cols[v]) if ((mask >> idx) & 1) else (cols[v], cols[u])
            if (a, b) not in qr7:
                raise ValueError(f"Invalid QR_7 arc on C_4 mask {mask}")
        seen.add(mask)
    if seen != set(range(16)):
        raise ValueError("control.txt does not cover all 16 orientations of C_4")

    # Exhaustive check that C_4 has chi_o = chi_p = 4:
    # Check mask 7 (directed 3-path + closing arc forming 1-reversal 4-cycle -> Wait:
    # test ALL 16 orientations over all 3-colorings and all 16 push vectors).
    max_o = 0
    max_p = 0
    for mask in range(16):
        def has_k(k: int, pushable: bool) -> bool:
            pushes = range(16) if pushable else (0,)
            for p in pushes:
                for col in product(range(k), repeat=4):
                    used = set()
                    ok = True
                    for idx, (u, v) in enumerate(edges_c4):
                        rev = ((mask >> idx) ^ (p >> u) ^ (p >> v)) & 1
                        a, b = (col[u], col[v]) if not rev else (col[v], col[u])
                        if a == b or (b, a) in used:
                            ok = False
                            break
                        used.add((a, b))
                    if ok:
                        return True
            return False

        for k in range(1, 5):
            if has_k(k, False):
                max_o = max(max_o, k)
                break
        for k in range(1, 5):
            if has_k(k, True):
                max_p = max(max_p, k)
                break
    if max_o != 4 or max_p != 4:
        raise ValueError(f"Unexpected Q_2 exact values: chi_o={max_o}, chi_p={max_p}")
    print("PASS Q_2 = C_4 control | orientations=16 exact chi_o=4 chi_p=4")


def build_expected_cnf(d: int, k: int, mask: int, push: bool):
    n = 1 << d
    clauses = []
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
    arcs = []
    for u, v in combinations(range(n), 2):
        if bin(u ^ v).count("1") != 1:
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


def load_cnf(path: Path):
    nvars = 0
    nclauses = 0
    clauses = []
    cur = []
    for line in path.read_text().splitlines():
        if not line or line.startswith("c"):
            continue
        if line.startswith("p"):
            _, _, nv, nc = line.split()
            nvars, nclauses = int(nv), int(nc)
            continue
        for tok in line.split():
            val = int(tok)
            if val == 0:
                clauses.append(cur)
                cur = []
            else:
                cur.append(val)
    if cur:
        clauses.append(cur)
    if len(clauses) != nclauses:
        raise ValueError(f"{path}: declared {nclauses} clauses, parsed {len(clauses)}")
    return nvars, clauses


def prove_gf2_unsat(arcs_path: Path, n: int, limit: int, allow_push: bool) -> int:
    edges = [tuple(map(int, s.split())) for s in arcs_path.read_text().splitlines() if s.strip()]
    expected_undir = sorted((a, b) for a in range(n) for b in range(a + 1, n) if (a ^ b) in (1, 2, 4, 8))
    if sorted(tuple(sorted(e)) for e in edges) != expected_undir:
        raise ValueError(f"{arcs_path}: edge set does not match Q_d")
    back = [[] for _ in range(n)]
    for a, b in edges:
        back[max(a, b)].append((min(a, b), a > b))
    colors = []
    nodes = 0

    def extend(used: int, basis: dict) -> None:
        nonlocal nodes
        v = len(colors)
        if v == n:
            raise RuntimeError(f"Counterexample found for {arcs_path.name}: {colors}")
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


def main() -> None:
    root = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent.parent
    cert_dir = root / "certificates"
    data_dir = root / "data"
    verify_q2_control(data_dir)

    for line in (data_dir / "bounds.txt").read_text().splitlines():
        if not line.strip():
            continue
        d, chi_o, mask_o, chi_p, mask_p = map(int, line.split())
        for push, k_unsat, mask in ((False, chi_o - 1, mask_o), (True, chi_p - 1, mask_p)):
            stem = f"q{d}{'p' if push else 'o'}"
            exp_vars, exp_clauses, exp_arcs = build_expected_cnf(d, k_unsat, mask, push)
            got_arcs = [
                tuple(map(int, s.split()))
                for s in (cert_dir / f"{stem}.arcs").read_text().splitlines()
                if s.strip()
            ]
            if got_arcs != exp_arcs:
                raise ValueError(f"{stem}.arcs mismatch with bounds.txt")
            got_vars, got_clauses = load_cnf(cert_dir / f"{stem}.cnf")
            if got_vars != exp_vars or {tuple(sorted(c)) for c in got_clauses} != {
                tuple(sorted(c)) for c in exp_clauses
            }:
                raise ValueError(f"{stem}.cnf clause-set mismatch")
            nodes = prove_gf2_unsat(cert_dir / f"{stem}.arcs", 1 << d, k_unsat, push)
            print(
                f"PASS LB {stem} | k_unsat={k_unsat} vars={got_vars} clauses={len(got_clauses)} "
                f"gf2_nodes={nodes} UNSAT"
            )


if __name__ == "__main__":
    main()
