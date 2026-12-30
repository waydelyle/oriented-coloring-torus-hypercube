#!/usr/bin/env python3
"""Generate DIMACS CNF formulas and directed arc lists for hypercube lower bounds."""
from itertools import combinations, product
from pathlib import Path
import sys


def build(d: int, k: int, mask: int, push: bool, out_dir: Path) -> None:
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
    name = f"q{d}{'p' if push else 'o'}"
    (out_dir / f"{name}.arcs").write_text("".join(f"{a} {b}\n" for a, b in arcs))
    with (out_dir / f"{name}.cnf").open("w") as out:
        print("p cnf", offset + len(directions), len(clauses), file=out)
        for c in clauses:
            print(*c, 0, file=out)


if __name__ == "__main__":
    bounds_path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent.parent / "data/bounds.txt"
    out_dir = Path(sys.argv[2]) if len(sys.argv) > 2 else Path(".")
    for row in bounds_path.read_text().splitlines():
        if not row.strip():
            continue
        d, o, mask_o, p, mask_p = map(int, row.split())
        build(d, o - 1, mask_o, False, out_dir)
        build(d, p - 1, mask_p, True, out_dir)
