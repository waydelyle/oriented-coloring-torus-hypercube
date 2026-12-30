#!/usr/bin/env python3
"""Generate DIMACS CNF formulas and directed arc lists for hypercube lower bounds."""
from __future__ import annotations

from itertools import combinations, product
import os
from pathlib import Path
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True
_SCRIPT_DIR = str(Path(__file__).resolve().parent)
if _SCRIPT_DIR not in sys.path:
    sys.path.insert(0, _SCRIPT_DIR)

from strict_io import (
    EXPECTED_RELEASE_BOUNDS,
    ensure_non_bool_int,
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
import verify_examples as _verify_examples
import verify_hypercube_lb as _verify_hypercube_lb


def render_payloads(d: int, k: int, mask: int, push: bool) -> tuple[str, bytes, bytes]:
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

    require(len(arcs) == num_edges, f"Internal arc count mismatch: {len(arcs)} != {num_edges}")
    nvars = offset + len(directions)
    name = f"q{d}{'p' if push else 'o'}"
    arcs_bytes = "".join(f"{a} {b}\n" for a, b in arcs).encode("utf-8")
    cnf_lines = [f"p cnf {nvars} {len(clauses)}"]
    for c in clauses:
        cnf_lines.append(" ".join(str(lit) for lit in c) + " 0")
    cnf_bytes = ("\n".join(cnf_lines) + "\n").encode("utf-8")
    return name, arcs_bytes, cnf_bytes


def parse_bounds_file(bounds_path: Path) -> list[tuple[int, int, int, int, int]]:
    parent_root = bounds_path.resolve().parent.parent
    is_repo = (
        bounds_path.resolve().parent.name == "data"
        and ((parent_root / ".zenodo.json").exists() or (parent_root / "verification").is_dir())
    )
    if is_repo:
        validate_zenodo_metadata(parent_root / ".zenodo.json")
        validate_torus_comparison_csv(parent_root / "data" / "torus_comparison.csv")
        validate_hypercube_bounds_csv(parent_root / "data" / "hypercube_bounds.csv")
        _verify_examples.verify_examples(parent_root / "certificates", quiet=True, force_zenodo=True)
        _verify_hypercube_lb.verify_repo(parent_root, quiet=True)
        validate_auxiliary_certificates(parent_root)

    lines = split_lf_lines(
        read_strict_utf8_lf(bounds_path),
        require_trailing_lf=True,
        allow_empty=False,
        label=str(bounds_path),
    )
    rows: list[tuple[int, int, int, int, int]] = []
    seen_dims: set[int] = set()
    for idx, line in enumerate(lines):
        tokens = split_canonical_spaces(line, expected_fields=5, label=f"{bounds_path}:{idx + 1}")
        d, o, mask_o, p, mask_p = [
            parse_canonical_int(tok, label=f"{bounds_path}:{idx + 1}[{c}]")
            for c, tok in enumerate(tokens)
        ]
        require(d >= 1, f"{bounds_path}:{idx + 1}: d must be >= 1")
        require(d not in seen_dims, f"{bounds_path}:{idx + 1}: duplicate dimension d={d}")
        seen_dims.add(d)
        require(o >= 2 and p >= 2, f"{bounds_path}:{idx + 1}: chromatic bounds must be >= 2")
        max_mask = 1 << (d * (1 << (d - 1)))
        require(0 <= mask_o < max_mask, f"{bounds_path}:{idx + 1}: mask_o out of range")
        require(0 <= mask_p < max_mask, f"{bounds_path}:{idx + 1}: mask_p out of range")
        rows.append((d, o, mask_o, p, mask_p))
    require(
        rows == EXPECTED_RELEASE_BOUNDS,
        f"{bounds_path}: release bounds table mismatch (expected {EXPECTED_RELEASE_BOUNDS}, got {rows})",
    )
    return rows


def _atomic_write_bytes(target: Path, payload: bytes) -> None:
    tmp_path = target.with_name(f".{target.name}.{os.getpid()}.tmp")
    try:
        tmp_path.write_bytes(payload)
        os.replace(tmp_path, target)
    except Exception:
        if tmp_path.exists():
            tmp_path.unlink()
        raise


def build(d: int, k: int, mask: int, push: bool, out_dir: Path) -> None:
    name, arcs_bytes, cnf_bytes = render_payloads(d, k, mask, push)
    require(out_dir.is_dir(), f"{out_dir}: output directory does not exist")
    _atomic_write_bytes(out_dir / f"{name}.arcs", arcs_bytes)
    _atomic_write_bytes(out_dir / f"{name}.cnf", cnf_bytes)


def encode_from_bounds(bounds_path: Path, out_dir: Path) -> None:
    rows = parse_bounds_file(bounds_path)
    staged: list[tuple[str, bytes, bytes]] = []
    for d, o, mask_o, p, mask_p in rows:
        staged.append(render_payloads(d, o - 1, mask_o, False))
        staged.append(render_payloads(d, p - 1, mask_p, True))
    require(out_dir.is_dir(), f"{out_dir}: output directory does not exist")
    for name, arcs_bytes, cnf_bytes in staged:
        _atomic_write_bytes(out_dir / f"{name}.arcs", arcs_bytes)
        _atomic_write_bytes(out_dir / f"{name}.cnf", cnf_bytes)


def run_selftest() -> None:
    run_strict_io_selftest()
    repo_root = Path(__file__).resolve().parent.parent
    bounds_path = repo_root / "data" / "bounds.txt"
    cert_dir = repo_root / "certificates"
    validate_zenodo_metadata(repo_root / ".zenodo.json")

    with tempfile.TemporaryDirectory(prefix="selftest_encode_") as td:
        tmp = Path(td)
        out_ok = tmp / "out_ok"
        out_ok.mkdir()
        encode_from_bounds(bounds_path, out_ok)
        for stem in ("q3o", "q3p", "q4o", "q4p"):
            for ext in ("arcs", "cnf"):
                got = (out_ok / f"{stem}.{ext}").read_bytes()
                exp = (cert_dir / f"{stem}.{ext}").read_bytes()
                require(got == exp, f"Regenerated {stem}.{ext} does not match shipped certificate")

        # Corrupted bounds.txt variants must fail and write/modify ZERO files
        bad_payloads = [
            ("noncanon", b"3 7 1314 5 72\n4 9 +1415944462 8 1166590832\n"),
            ("q3_bound6", b"3 6 1314 5 72\n4 9 1415944462 8 1166590832\n"),
            ("q4_push7", b"3 7 1314 5 72\n4 9 1415944462 7 1166590832\n"),
            ("q3_mask0", b"3 7 0 5 72\n4 9 1415944462 8 1166590832\n"),
            ("q4_mask_flip", b"3 7 1314 5 72\n4 9 1415944462 8 1166590833\n"),
            ("missing_q4", b"3 7 1314 5 72\n"),
            ("extra_q2", b"3 7 1314 5 72\n4 9 1415944462 8 1166590832\n2 4 0 4 0\n"),
        ]
        for tag, payload in bad_payloads:
            bad_bounds = tmp / f"bad_{tag}.txt"
            bad_bounds.write_bytes(payload)
            out_empty = tmp / f"out_empty_{tag}"
            out_empty.mkdir()
            proc = subprocess.run(
                python_subprocess_cmd(Path(__file__).resolve(), str(bad_bounds), str(out_empty)),
                capture_output=True,
                text=True,
            )
            require(proc.returncode != 0, f"Selftest failed: encode_cnf accepted {tag}")
            require(list(out_empty.iterdir()) == [], f"Selftest failed: encode_cnf wrote files for {tag}")

            out_seeded = tmp / f"out_seeded_{tag}"
            out_seeded.mkdir()
            sentinel = b"SENTINEL_UNCHANGED\n"
            for stem in ("q3o", "q3p", "q4o", "q4p"):
                for ext in ("arcs", "cnf"):
                    (out_seeded / f"{stem}.{ext}").write_bytes(sentinel)
            proc2 = subprocess.run(
                python_subprocess_cmd(Path(__file__).resolve(), str(bad_bounds), str(out_seeded)),
                capture_output=True,
                text=True,
            )
            require(proc2.returncode != 0, f"Selftest failed: encode_cnf accepted {tag} on seeded dir")
            for stem in ("q3o", "q3p", "q4o", "q4p"):
                for ext in ("arcs", "cnf"):
                    require(
                        (out_seeded / f"{stem}.{ext}").read_bytes() == sentinel,
                        f"Selftest failed: encode_cnf modified {stem}.{ext} for {tag}",
                    )

    print("PASS encode_cnf --selftest")


if __name__ == "__main__":
    if len(sys.argv) == 2 and sys.argv[1] == "--selftest":
        run_selftest()
    elif len(sys.argv) <= 3:
        bounds_p = (
            Path(sys.argv[1])
            if len(sys.argv) > 1
            else Path(__file__).resolve().parent.parent / "data" / "bounds.txt"
        )
        out_p = Path(sys.argv[2]) if len(sys.argv) > 2 else Path(".")
        encode_from_bounds(bounds_p, out_p)
    else:
        print(f"Usage: {sys.argv[0]} [bounds_path [out_dir]] | --selftest", file=sys.stderr)
        sys.exit(2)
