#!/usr/bin/env python3
"""Shared strict I/O, JSON, CSV, metadata, and oriented-coloring validation helpers.

Enforces binary UTF-8 LF-only reads, strict JSON parsing without raw json.loads,
closed-schema .zenodo.json validation with ISO 7064 MOD 11-2 ORCID verification,
strict CSV validation, canonical integer parsing, and -O/-OO-safe invariant checks.
"""
from __future__ import annotations

import csv
import hashlib
import io
import json
import math
from pathlib import Path
import re
import sys
from typing import Any

_FORBIDDEN_TEXT_CHARS = (
    "\ufeff",
    "\x00",
    "\r",
    "\x0b",
    "\x0c",
    "\x85",
    "\u2028",
    "\u2029",
)

_CANONICAL_UINT_RE = re.compile(r"^(?:0|[1-9][0-9]*)$", re.ASCII)
_CANONICAL_INT_RE = re.compile(r"^(?:0|-?[1-9][0-9]*)$", re.ASCII)
_ORCID_RE = re.compile(r"^[0-9]{4}-[0-9]{4}-[0-9]{4}-[0-9]{3}[0-9X]$", re.ASCII)

EXPECTED_ZENODO_KEYS = frozenset(
    {
        "title",
        "upload_type",
        "description",
        "creators",
        "license",
        "version",
        "keywords",
    }
)
EXPECTED_CREATOR_KEYS = frozenset({"name", "affiliation", "orcid"})
EXPECTED_ZENODO_TITLE = (
    "Oriented and Pushable Coloring Bounds for Toroidal Grids and Hypercubes: "
    "Paley QR_23 Proof, Exact Q_4 Determinations, and Explicit Harmonious Coloring"
)
EXPECTED_ZENODO_DESCRIPTION = (
    "Machine-checked proofs, DRAT certificates, symmetry-orbit tables, and standalone "
    "verifiers for three results on oriented, pushable, and harmonious colorings: "
    "(1) every orientation of a toroidal grid C_m x C_n (m, n >= 3) admits a "
    "homomorphism to the 23-vertex Paley tournament QR_23, giving chi_o(C_m x C_n) <= 23 "
    "and improving Ochem et al. (26) and Nenca (27; width-7 bound 24) strictly for "
    "min(m, n) >= 7; (2) exact determinations chi_o(Q_4) = 9 and chi_p(Q_4) = 8 across "
    "all 2^32 orientations of the 4-cube (isomorphic to C_4 x C_4), accompanied by "
    "machine-checked confirmations chi_o(Q_3) = 7 (upper bound previously known from "
    "Pinlou 2006) and chi_p(Q_3) = 5; and (3) an explicit parity-split harmonious "
    "coloring establishing h(Q_d) <= 2^s (2^floor(h/2) + 2^ceil(h/2)) < (3/sqrt(2)) "
    "sqrt(d * 2^d) = Theta(sqrt(d * 2^d)) for all d >= 1, with corollaries "
    "chi_p(Q_d) <= chi_o(Q_d) < (3/sqrt(2)) sqrt(d * 2^d) (priority provisional pending "
    "full-text library review of paywalled harmonious-coloring papers)."
)
EXPECTED_ZENODO_VERSION = "v1.0.1"
EXPECTED_ZENODO_LICENSE = "MIT"
EXPECTED_ZENODO_UPLOAD_TYPE = "dataset"
EXPECTED_ZENODO_CREATOR = {
    "name": "Lyle, Wayde",
    "affiliation": "Independent (Isle of Man)",
    "orcid": "0009-0002-3379-4540",
}
EXPECTED_ZENODO_KEYWORDS = [
    "oriented chromatic number",
    "pushable chromatic number",
    "harmonious coloring",
    "toroidal grids",
    "hypercubes",
    "Paley tournament",
    "DRAT certificates",
]

HYPERCUBE_CSV_HEADER = [
    "d",
    "vertices_2d",
    "edges_d2d_minus_1",
    "wood_lb_08007_sqrt2d",
    "harmonious_lb_sqrt_d2d",
    "exact_chi_p",
    "exact_chi_o",
    "harmonious_U_d",
    "wood_ub_floor",
    "ratio_U_over_sqrt_d2d",
    "verified_edges",
]
HYPERCUBE_CSV_ROW_DIGESTS = (
    "289a36beb2f5100f40a60f480474ff9f0c957c66467a729cfcec408a27c14343",
    "b033d330f8c917c56d3db8d6b84ebad373c0c8056d77155f10cd32a5c2756940",
    "8e9b9d1ce76007e408a2065ea992bc1ea2c84cd5b10afdab89fff0e5a1f0d18e",
    "35d734575373c19daa0f62d1242d1e9340399a314b1cf43fe91bb8359ddb0a0e",
    "6908ebc9ec136ec6a313eef05b4350df3c73305c11f1775a6ea7296cca5df92d",
    "963c1c7fc70a9285de0b7ca26dbdfc883d22fe47c4ecdab03eb4a754be2d9b32",
    "c7a5bdb7ae3e74b8d4c35d7396a9bb00923858a49c41177249172e83f9eebab6",
    "15fb4ab1388e0523e0d4e7f1488444d8103030ef202595230a0e12e8416710a8",
    "211a125fb2713ee665be29e38ee13dec2eff338b6745ad570880d0294f8892df",
    "51eddb7bba981620534ae6f422f52eabeb509ece5c0645ca2908a2c19bfeef4f",
    "5a30528d46a497992c7b47667cd672f4d8013a5308181d115394dc64cc8d9567",
    "760d102ac4b70007849b86a7c37a33f6aa3a0ad249b376d8de4450d981f92512",
    "e864d7f07becfb5e03a0b5221dd0f2e72ab781a710630e50e7aa8b330faa579c",
    "addb4a1dc03665e72a0ef8cd334fbbdd026313c965b92727d987e5c20b994224",
    "ce664dab5b9363836ff8b6055032229c51e88a2fc88d720db51c88db13dab1c8",
    "de6cfd825ccc66e3f73cfd8dc190442a3b468900fe0ef6e9ec6ebec7fcf21f5d",
    "aff8c3a9d5c3a0d7cf2cdbfbeef6a05e3349672e999139060367681346303723",
    "76b1225048a4d45c1dbc9f547621bf54c0b18da77569b1fbda853baa54c2acf7",
)
EXPECTED_EXACT_CUBES = {
    1: (2, 2),
    2: (4, 4),
    3: (5, 7),
    4: (8, 9),
}

TORUS_CSV_HEADER = [
    "scope",
    "min_width",
    "best_prior_upper",
    "prior_source",
    "qr23_bound",
    "improves_prior",
]
TORUS_CSV_ROW_DIGESTS = (
    "a927df081835685bb42cb9602a38456132eec59e56607841c26a1c0a4ba9d095",
    "e3ff99c45fb99f22d75856357f9a3e155d774310a4121d825db833a76f54e33b",
    "9e018a13862b7e0bd6750b3fc577c0c4d149726e5313f1bb0be938dc32beadc7",
    "99dccb3e8c0dbad589fcd3671f5751f80d7f6ff688ffd89f5e2abb1f68dae5a6",
    "41f28a5dabf554a9a081faa7ccebd73d9e49d91f5b6c2f7516530affad3839f0",
    "eedd69748d307ebbc409d2865556e02b7a333f6344e9ccd7f75f6a3a3d33ba14",
    "3f3c8423ae3b4c6e5e13433bb67ed18f19141d5ce806f78176ae296c54b942be",
    "4db87d8a9f02b73b498e22518596699e2df3ffb1bb3fb51c3d5c2eee9528be01",
    "23144dc94124eaa2cf0fb779f5da66f1a111760fde65f40d15f2d7210e8e904c",
)

QR23_RESIDUES = frozenset((i * i) % 23 for i in range(1, 12))


def require(cond: bool, msg: str) -> None:
    """Enforce an invariant even under python3 -O and -OO."""
    if not cond:
        raise ValueError(msg)


def python_subprocess_cmd(script: Path, *args: str) -> list[str]:
    """Build a Python subprocess command preserving -B and -O/-OO flags."""
    cmd = [sys.executable, "-B"]
    if sys.flags.optimize >= 2:
        cmd.append("-OO")
    elif sys.flags.optimize == 1:
        cmd.append("-O")
    cmd.append(str(script))
    cmd.extend(args)
    return cmd


def validate_strict_text(text: str, *, label: str = "input") -> str:
    """Reject BOM, NUL, CR, exotic Unicode line breaks, and unpaired surrogates."""
    require(isinstance(text, str), f"{label}: expected str")
    for ch in _FORBIDDEN_TEXT_CHARS:
        require(ch not in text, f"{label}: forbidden character {ch!r}")
    for ch in text:
        code = ord(ch)
        require(not (0xD800 <= code <= 0xDFFF), f"{label}: unpaired UTF-16 surrogate U+{code:04X}")
    return text


def decode_strict_utf8_lf(raw_bytes: bytes, *, label: str = "input") -> str:
    """Decode bytes strictly as UTF-8 LF-only text with no BOM or forbidden controls."""
    require(isinstance(raw_bytes, (bytes, bytearray)), f"{label}: expected bytes")
    require(not raw_bytes.startswith(b"\xef\xbb\xbf"), f"{label}: UTF-8 BOM is forbidden")
    try:
        text = bytes(raw_bytes).decode("utf-8", errors="strict")
    except UnicodeDecodeError as exc:
        raise ValueError(f"{label}: invalid UTF-8 byte sequence: {exc}") from exc
    return validate_strict_text(text, label=label)


def read_strict_utf8_lf(path: Path) -> str:
    """Read a file in binary mode and decode strictly as UTF-8 LF-only text."""
    require(path.is_file(), f"{path}: file not found")
    return decode_strict_utf8_lf(path.read_bytes(), label=str(path))


def split_lf_lines(
    text: str,
    *,
    require_trailing_lf: bool = True,
    allow_empty: bool = False,
    label: str = "input",
) -> list[str]:
    """Split validated LF-only text strictly on '\\n' (never str.splitlines)."""
    validate_strict_text(text, label=label)
    if not text:
        require(allow_empty, f"{label}: empty input")
        return []
    if require_trailing_lf:
        require(text.endswith("\n"), f"{label}: missing trailing LF")
        body = text[:-1]
    else:
        body = text[:-1] if text.endswith("\n") else text
    if not body:
        require(allow_empty, f"{label}: empty input")
        return []
    return body.split("\n")


def split_canonical_spaces(line: str, *, expected_fields: int | None = None, label: str = "line") -> list[str]:
    """Split a non-empty line on single ASCII spaces without leading/trailing/extra spaces."""
    require(len(line) > 0, f"{label}: blank line is forbidden")
    require("\t" not in line, f"{label}: tab character is forbidden")
    parts = line.split(" ")
    for tok in parts:
        require(len(tok) > 0 and tok == tok.strip(), f"{label}: non-canonical whitespace")
    if expected_fields is not None:
        require(len(parts) == expected_fields, f"{label}: expected {expected_fields} fields, got {len(parts)}")
    return parts


def ensure_non_bool_int(val: Any, *, label: str = "integer") -> int:
    """Verify val is a genuine Python int and not a bool."""
    require(type(val) is int, f"{label}: expected canonical non-bool int, got {type(val).__name__}")
    return val


def parse_canonical_int(tok: str, *, allow_negative: bool = False, label: str = "integer") -> int:
    """Parse an ASCII canonical decimal integer (no +, leading zeros, -0, underscores, or Unicode digits)."""
    require(isinstance(tok, str) and len(tok) > 0, f"{label}: empty or non-string token")
    pattern = _CANONICAL_INT_RE if allow_negative else _CANONICAL_UINT_RE
    require(pattern.fullmatch(tok) is not None, f"{label}: non-canonical integer token {tok!r}")
    return int(tok)


def _reject_json_constant(token: str) -> Any:
    raise ValueError(f"Forbidden JSON constant: {token!r}")


def _parse_strict_json_int(token: str) -> int:
    require(token != "-0" and not token.startswith("-0"), f"Negative zero integer forbidden in JSON: {token!r}")
    require(_CANONICAL_INT_RE.fullmatch(token) is not None, f"Non-canonical JSON integer: {token!r}")
    return int(token)


def _parse_strict_json_float(token: str) -> float:
    val = float(token)
    require(math.isfinite(val), f"Non-finite or overflowing JSON float: {token!r}")
    if val == 0.0:
        require(math.copysign(1.0, val) > 0.0, f"Negative zero float forbidden in JSON: {token!r}")
        mantissa = token.split("e", 1)[0].split("E", 1)[0]
        require(not any(ch in "123456789" for ch in mantissa), f"Underflowing JSON float: {token!r}")
    return val


def _strict_object_pairs_hook(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for key, val in pairs:
        require(key not in out, f"Duplicate JSON object key: {key!r}")
        out[key] = val
    return out


def _validate_decoded_json(obj: Any, *, label: str = "JSON") -> Any:
    if isinstance(obj, str):
        require("\x00" not in obj, f"{label}: decoded NUL character is forbidden")
        for ch in obj:
            code = ord(ch)
            require(
                not (0xD800 <= code <= 0xDFFF),
                f"{label}: decoded unpaired UTF-16 surrogate U+{code:04X}",
            )
        return obj
    if isinstance(obj, bool) or obj is None:
        return obj
    if isinstance(obj, int):
        return obj
    if isinstance(obj, float):
        require(math.isfinite(obj), f"{label}: non-finite float")
        require(not (obj == 0.0 and math.copysign(1.0, obj) < 0.0), f"{label}: negative zero float")
        return obj
    if isinstance(obj, list):
        for item in obj:
            _validate_decoded_json(item, label=label)
        return obj
    if isinstance(obj, dict):
        for key, val in obj.items():
            _validate_decoded_json(key, label=label)
            _validate_decoded_json(val, label=label)
        return obj
    raise ValueError(f"{label}: unsupported JSON value type {type(obj).__name__}")


def loads_strict_json(raw: str, *, label: str = "JSON") -> Any:
    """Strictly parse a UTF-8 LF-only JSON document."""
    validate_strict_text(raw, label=label)
    try:
        parsed = json.loads(
            raw,
            parse_constant=_reject_json_constant,
            parse_float=_parse_strict_json_float,
            parse_int=_parse_strict_json_int,
            object_pairs_hook=_strict_object_pairs_hook,
        )
    except json.JSONDecodeError as exc:
        raise ValueError(f"{label}: invalid JSON syntax: {exc}") from exc
    return _validate_decoded_json(parsed, label=label)


def load_strict_json_file(path: Path) -> Any:
    """Read and strictly parse a JSON file."""
    raw = read_strict_utf8_lf(path)
    return loads_strict_json(raw, label=str(path))


def dumps_strict_json(obj: Any, **kwargs: Any) -> str:
    """Serialize JSON with allow_nan=False and strict string validation."""
    _validate_decoded_json(obj, label="JSON output")
    require(kwargs.get("allow_nan", False) is False, "allow_nan must be False")
    kwargs["allow_nan"] = False
    return json.dumps(obj, **kwargs)


def validate_orcid(orcid: str) -> None:
    """Validate ORCID syntax and ISO 7064 MOD 11-2 check digit."""
    require(isinstance(orcid, str) and _ORCID_RE.fullmatch(orcid) is not None, f"Invalid ORCID format: {orcid!r}")
    digits = orcid.replace("-", "")
    total = 0
    for ch in digits[:15]:
        total = (total + int(ch)) * 2
    remainder = total % 11
    result = (12 - remainder) % 11
    expected_check = "X" if result == 10 else str(result)
    require(digits[15] == expected_check, f"Invalid ORCID ISO 7064 MOD 11-2 checksum: {orcid!r}")


def validate_zenodo_metadata(zenodo_path: Path) -> dict[str, Any]:
    """Validate .zenodo.json against closed schema, checksummed ORCID, and immutable fields."""
    data = load_strict_json_file(zenodo_path)
    require(isinstance(data, dict), f"{zenodo_path}: top-level JSON must be an object")
    require(
        set(data.keys()) == EXPECTED_ZENODO_KEYS,
        f"{zenodo_path}: unexpected top-level keys {sorted(data.keys())}",
    )
    for key in ("title", "upload_type", "description", "license", "version"):
        require(isinstance(data[key], str), f"{zenodo_path}: {key!r} must be a string")
    require(data["title"] == EXPECTED_ZENODO_TITLE, f"{zenodo_path}: title mismatch")
    require(data["upload_type"] == EXPECTED_ZENODO_UPLOAD_TYPE, f"{zenodo_path}: upload_type mismatch")
    require(data["description"] == EXPECTED_ZENODO_DESCRIPTION, f"{zenodo_path}: description mismatch")
    require(data["license"] == EXPECTED_ZENODO_LICENSE, f"{zenodo_path}: license mismatch")
    require(data["version"] == EXPECTED_ZENODO_VERSION, f"{zenodo_path}: version must be {EXPECTED_ZENODO_VERSION!r}")

    creators = data["creators"]
    require(isinstance(creators, list) and len(creators) == 1, f"{zenodo_path}: creators must contain exactly 1 entry")
    creator = creators[0]
    require(isinstance(creator, dict), f"{zenodo_path}: creator entry must be an object")
    require(
        set(creator.keys()) == EXPECTED_CREATOR_KEYS,
        f"{zenodo_path}: unexpected creator keys {sorted(creator.keys())}",
    )
    for key, expected_val in EXPECTED_ZENODO_CREATOR.items():
        require(isinstance(creator[key], str), f"{zenodo_path}: creator.{key} must be a string")
        require(creator[key] == expected_val, f"{zenodo_path}: creator.{key} mismatch")
    validate_orcid(creator["orcid"])

    keywords = data["keywords"]
    require(isinstance(keywords, list), f"{zenodo_path}: keywords must be a list")
    require(all(isinstance(k, str) for k in keywords), f"{zenodo_path}: all keywords must be strings")
    require(len(set(keywords)) == len(keywords), f"{zenodo_path}: duplicate keywords")
    require(keywords == EXPECTED_ZENODO_KEYWORDS, f"{zenodo_path}: keywords mismatch")
    return data


def _read_strict_csv_rows(csv_path: Path, expected_header: list[str]) -> list[list[str]]:
    raw = read_strict_utf8_lf(csv_path)
    physical_lines = split_lf_lines(raw, require_trailing_lf=True, allow_empty=False, label=str(csv_path))
    rows = list(csv.reader(io.StringIO(raw, newline=""), strict=True))
    require(len(rows) == len(physical_lines), f"{csv_path}: embedded newline or row count mismatch")
    for row_idx, row in enumerate(rows):
        for col_idx, cell in enumerate(row):
            require("\n" not in cell and "\r" not in cell, f"{csv_path}: row {row_idx} col {col_idx} has embedded newline")
    header = rows[0]
    require(len(set(header)) == len(header), f"{csv_path}: duplicate CSV header columns")
    require(header == expected_header, f"{csv_path}: header mismatch {header!r}")
    for row_idx, row in enumerate(rows[1:], start=1):
        require(len(row) == len(expected_header), f"{csv_path}: row {row_idx} width mismatch ({len(row)})")
    return rows[1:]


def U_value(d: int) -> int:
    """Explicit parity-split harmonious coloring upper bound U(d) for Q_d."""
    ensure_non_bool_int(d, label="dimension d")
    require(d >= 1, f"dimension d must be >= 1, got {d}")
    s = 0 if d <= 1 else (d - 1).bit_length()
    h = d - 1 - s
    return (1 << s) * ((1 << (h // 2)) + (1 << ((h + 1) // 2)))


def _row_digest(row: list[str]) -> str:
    return hashlib.sha256("\x1f".join(row).encode("utf-8")).hexdigest()


def validate_hypercube_bounds_csv(csv_path: Path) -> list[dict[str, Any]]:
    """Strictly validate data/hypercube_bounds.csv metrics, ordering, and row digests."""
    data_rows = _read_strict_csv_rows(csv_path, HYPERCUBE_CSV_HEADER)
    require(
        len(data_rows) == len(HYPERCUBE_CSV_ROW_DIGESTS),
        f"{csv_path}: expected {len(HYPERCUBE_CSV_ROW_DIGESTS)} rows, got {len(data_rows)}",
    )
    records: list[dict[str, Any]] = []
    for idx, row in enumerate(data_rows):
        expected_d = idx + 1
        d = parse_canonical_int(row[0], label=f"{csv_path} row {idx} d")
        require(d == expected_d, f"{csv_path}: row {idx} expected d={expected_d}, got {d}")
        vertices = parse_canonical_int(row[1], label=f"{csv_path} row {idx} vertices_2d")
        edges = parse_canonical_int(row[2], label=f"{csv_path} row {idx} edges")
        u_val = parse_canonical_int(row[7], label=f"{csv_path} row {idx} harmonious_U_d")
        wood_ub = parse_canonical_int(row[8], label=f"{csv_path} row {idx} wood_ub_floor")
        verified_edges = parse_canonical_int(row[10], label=f"{csv_path} row {idx} verified_edges")

        exp_vertices = 1 << d
        exp_edges = d * (1 << (d - 1))
        exp_u = U_value(d)
        require(vertices == exp_vertices, f"{csv_path}: d={d} vertices mismatch")
        require(edges == exp_edges, f"{csv_path}: d={d} edges mismatch")
        require(verified_edges == exp_edges, f"{csv_path}: d={d} verified_edges mismatch")
        require(u_val == exp_u, f"{csv_path}: d={d} harmonious_U_d mismatch")
        require(row[3] == f"{0.8007 * math.sqrt(exp_vertices):.4f}", f"{csv_path}: d={d} wood_lb mismatch")
        require(row[4] == f"{math.sqrt(d * exp_vertices):.4f}", f"{csv_path}: d={d} harmonious_lb mismatch")
        require(row[9] == f"{exp_u / math.sqrt(d * exp_vertices):.5f}", f"{csv_path}: d={d} ratio mismatch")
        require(wood_ub >= 2, f"{csv_path}: d={d} invalid wood_ub_floor")

        if d in EXPECTED_EXACT_CUBES:
            exp_p, exp_o = EXPECTED_EXACT_CUBES[d]
            got_p = parse_canonical_int(row[5], label=f"{csv_path} d={d} exact_chi_p")
            got_o = parse_canonical_int(row[6], label=f"{csv_path} d={d} exact_chi_o")
            require(got_p == exp_p and got_o == exp_o, f"{csv_path}: d={d} exact chi_p/chi_o mismatch")
        else:
            require(row[5] == "" and row[6] == "", f"{csv_path}: d={d} unexpected exact chi_p/chi_o value")
            got_p = None
            got_o = None

        require(
            _row_digest(row) == HYPERCUBE_CSV_ROW_DIGESTS[idx],
            f"{csv_path}: row {idx} (d={d}) digest mismatch",
        )
        records.append(
            {
                "d": d,
                "vertices_2d": vertices,
                "edges_d2d_minus_1": edges,
                "exact_chi_p": got_p,
                "exact_chi_o": got_o,
                "harmonious_U_d": u_val,
                "wood_ub_floor": wood_ub,
                "verified_edges": verified_edges,
            }
        )
    return records


def validate_torus_comparison_csv(csv_path: Path) -> list[dict[str, Any]]:
    """Strictly validate data/torus_comparison.csv metrics, ordering, and prose digests."""
    data_rows = _read_strict_csv_rows(csv_path, TORUS_CSV_HEADER)
    require(
        len(data_rows) == len(TORUS_CSV_ROW_DIGESTS),
        f"{csv_path}: expected {len(TORUS_CSV_ROW_DIGESTS)} rows, got {len(data_rows)}",
    )
    records: list[dict[str, Any]] = []
    for idx, row in enumerate(data_rows):
        prior_ub = parse_canonical_int(row[2], label=f"{csv_path} row {idx} best_prior_upper")
        qr23_ub = parse_canonical_int(row[4], label=f"{csv_path} row {idx} qr23_bound")
        require(qr23_ub == 23, f"{csv_path}: row {idx} qr23_bound must be 23")
        require(prior_ub >= 9, f"{csv_path}: row {idx} invalid best_prior_upper")
        require(
            _row_digest(row) == TORUS_CSV_ROW_DIGESTS[idx],
            f"{csv_path}: row {idx} prose/metric digest mismatch",
        )
        records.append(
            {
                "scope": row[0],
                "min_width": row[1],
                "best_prior_upper": prior_ub,
                "prior_source": row[3],
                "qr23_bound": qr23_ub,
                "improves_prior": row[5],
            }
        )
    return records


def expected_qr23_arcs() -> set[tuple[int, int]]:
    """Compute the exact 253 directed arcs of Paley tournament QR_23."""
    return {
        (u, v)
        for u in range(23)
        for v in range(23)
        if u != v and ((v - u) % 23) in QR23_RESIDUES
    }


def load_and_verify_qr23_arcs(path: Path) -> set[tuple[int, int]]:
    """Strictly load certificates/qr23.arcs and verify exact Paley QR_23 tournament structure."""
    raw = read_strict_utf8_lf(path)
    lines = split_lf_lines(raw, require_trailing_lf=True, allow_empty=False, label=str(path))
    require(len(lines) == 253, f"{path}: expected 253 lines, got {len(lines)}")
    arcs: set[tuple[int, int]] = set()
    for idx, line in enumerate(lines):
        parts = split_canonical_spaces(line, expected_fields=2, label=f"{path}:{idx + 1}")
        u = parse_canonical_int(parts[0], label=f"{path}:{idx + 1} u")
        v = parse_canonical_int(parts[1], label=f"{path}:{idx + 1} v")
        require(0 <= u < 23 and 0 <= v < 23, f"{path}:{idx + 1}: vertex out of range 0..22")
        require(u != v, f"{path}:{idx + 1}: self-loop ({u}, {v})")
        require((u, v) not in arcs, f"{path}:{idx + 1}: duplicate arc ({u}, {v})")
        require((v, u) not in arcs, f"{path}:{idx + 1}: opposing arcs ({u}, {v}) and ({v}, {u})")
        arcs.add((u, v))
    require(arcs == expected_qr23_arcs(), f"{path}: arc set does not match Paley tournament QR_23")
    return arcs


def verify_torus_coloring(
    m: int,
    n: int,
    vbits: str,
    hbits: str,
    colors: list[int],
    arcs: set[tuple[int, int]],
    *,
    label: str = "torus",
) -> None:
    """Strictly verify a toroidal grid C_m x C_n oriented coloring into QR_23."""
    ensure_non_bool_int(m, label=f"{label} m")
    ensure_non_bool_int(n, label=f"{label} n")
    require(m >= 3 and n >= 3, f"{label}: dimensions must satisfy m >= 3 and n >= 3, got ({m}, {n})")
    total = m * n
    require(isinstance(vbits, str) and len(vbits) == total, f"{label}: vbits length mismatch")
    require(isinstance(hbits, str) and len(hbits) == total, f"{label}: hbits length mismatch")
    require(set(vbits) <= {"0", "1"} and set(hbits) <= {"0", "1"}, f"{label}: non-binary orientation bits")
    require(isinstance(colors, list) and len(colors) == total, f"{label}: color count mismatch")
    for idx, col in enumerate(colors):
        ensure_non_bool_int(col, label=f"{label} color[{idx}]")
        require(0 <= col < 23, f"{label}: color {col} out of range 0..22 at vertex {idx}")

    used_color_arcs: set[tuple[int, int]] = set()
    for i, x in enumerate(colors):
        j_down = (i + n) % total
        j_right = i - (i % n) + ((i + 1) % n)
        for j, bit in ((j_down, vbits[i]), (j_right, hbits[i])):
            y = colors[j]
            require(x != y, f"{label}: monochromatic edge ({i}, {j}) with color {x}")
            arc = (x, y) if bit == "0" else (y, x)
            require(arc in arcs, f"{label}: invalid arc {arc} on edge ({i}, {j})")
            require((arc[1], arc[0]) not in used_color_arcs, f"{label}: opposing color arcs {arc}")
            used_color_arcs.add(arc)


def run_strict_io_selftest() -> None:
    """Exercise strict_io parsers and invariant guards against hostile edge cases."""
    # Verify require raises ValueError even under -O/-OO
    try:
        require(False, "expected failure")
    except ValueError:
        pass
    else:
        raise RuntimeError("require(False) failed to raise ValueError")

    # Reject hostile JSON inputs
    bad_json_samples = [
        '{"a": 1, "a": 2}',
        '{"x": NaN}',
        '{"x": Infinity}',
        '{"x": -Infinity}',
        '{"x": -0}',
        '{"x": -0.0}',
        '{"x": 1e309}',
        '{"x": 1e-400}',
        '{"x": "\\uD800"}',
        '{"x": "\\u0000"}',
        '\ufeff{"x": 1}',
        '{"x": 1}\r\n',
        '{"x": 1}\u2028',
    ]
    for sample in bad_json_samples:
        try:
            loads_strict_json(sample, label="selftest")
        except ValueError:
            continue
        raise RuntimeError(f"strict JSON accepted hostile sample: {sample!r}")

    # Reject invalid ORCID checksum
    validate_orcid("0009-0002-3379-4540")
    try:
        validate_orcid("0009-0002-3379-4541")
    except ValueError:
        pass
    else:
        raise RuntimeError("validate_orcid accepted invalid check digit")

    # Reject non-canonical integers and bools
    for bad_int in ("+1", "01", "-0", "1_0", " 1", "\u0661"):
        try:
            parse_canonical_int(bad_int, allow_negative=True, label="selftest")
        except ValueError:
            continue
        raise RuntimeError(f"parse_canonical_int accepted {bad_int!r}")

    try:
        ensure_non_bool_int(True, label="selftest")
    except ValueError:
        pass
    else:
        raise RuntimeError("ensure_non_bool_int accepted bool")

    # Reject NaN in dumps_strict_json
    try:
        dumps_strict_json({"x": float("nan")})
    except ValueError:
        pass
    else:
        raise RuntimeError("dumps_strict_json accepted NaN")


EXPECTED_RELEASE_BOUNDS: list[tuple[int, int, int, int, int]] = [
    (3, 7, 1314, 5, 72),
    (4, 9, 1415944462, 8, 1166590832),
]

EXPECTED_AUXILIARY_CERT_SHA256: dict[str, str] = {
    "certificates/bad23.txt.gz": "8775e6db4d4bd87b080202f2da656297690fc7443ce7b1a3be95abd8a1c387e9",
    "certificates/family.txt.gz": "80207e52e7de6cf6d6e270e3cd54231a45eb2a892850b873209dc838fc4d9a0a",
    "certificates/q3.bin": "3cee8d24f6013e5fe3407eefd2713c02c35a1fc30f927304b1a6a04270f9b3c0",
    "certificates/q3.txt": "a687dbe6e419b6c29edde22a90cd7348b0f7ca771a59d28e2228177ecd1d3529",
    "certificates/q4.bin.gz": "2789c5f9a74a1d0932852bd1f65b8c608ae39388ad5f1d698963deacbc50faef",
    "certificates/q4.txt": "bb327166be817c4a4e30ca2b277e99ae18e49c86a7dee1f4ac1729d8503ce9d1",
    "certificates/q3o.drat": "29ba27b8f86c82f7c70f642854a417a75a53633e049c6e909819005fa89ce3b6",
    "certificates/q3p.drat": "fe3a5d65ce1d61a0ed77920c63429a3d629100961913725dfab664fbe579e1ee",
    "certificates/q4o.drat": "e06a5ff9d20628a5f3a596f4c8f88e5c11be623838fc8157219c2ab8af8f2e57",
    "certificates/q4p.drat": "8b9fde911af5d3a4637879633395f94e255c3c30ea8b6225e3962e57e054dd53",
}


def validate_auxiliary_certificates(repo_root: Path) -> None:
    """Verify integrity of C++-verified binary/compressed release certificates."""
    for rel, expected in EXPECTED_AUXILIARY_CERT_SHA256.items():
        p = repo_root / rel
        require(p.is_file(), f"{p}: missing required release certificate")
        actual = hashlib.sha256(p.read_bytes()).hexdigest()
        require(
            actual == expected,
            f"{rel}: SHA-256 mismatch ({actual} != {expected})",
        )


if __name__ == "__main__":
    if "--selftest" in sys.argv[1:]:
        run_strict_io_selftest()
        print("PASS strict_io --selftest")
    else:
        run_strict_io_selftest()
        print("PASS strict_io")
