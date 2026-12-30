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
import sys

P = range(23)
QR = {(i * i) % 23 for i in range(1, 12)}


def is_arc(u: int, v: int, rev: str) -> bool:
    return ((u - v if rev == "1" else v - u) % 23) in QR


def solve_cycle(states, ok):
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
    if min(m, n) < 3 or len(vbits) != m * n or len(hbits) != m * n or (set(vbits + hbits) - {"0", "1"}):
        raise ValueError("Invalid dimensions or orientation bitstrings")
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
    return [x for row in rows + list(zip(*last)) for x in row]


if __name__ == "__main__":
    for line in sys.stdin:
        if not line.strip():
            continue
        m_s, n_s, v_s, h_s = line.split()
        print(*color_torus(int(m_s), int(n_s), v_s, h_s))
