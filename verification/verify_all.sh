#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
CERT_DIR="$REPO_ROOT/certificates"

TMPBIN="$(mktemp -d "${TMPDIR:-/tmp}/oriented_verify.XXXXXX")"
trap 'rm -rf "$TMPBIN"' EXIT

CXX="${CXX:-g++}"
CXXFLAGS="-O2 -std=c++20"

echo "=== Compiling standalone C++20 verifiers into ephemeral temp dir ==="
"$CXX" $CXXFLAGS "$SCRIPT_DIR/verify_torus_qr23.cpp" -lz -o "$TMPBIN/verify_torus_qr23"
"$CXX" $CXXFLAGS "$SCRIPT_DIR/verify_drat.cpp" -o "$TMPBIN/verify_drat"
"$CXX" $CXXFLAGS "$SCRIPT_DIR/verify_hypercube_ub.cpp" -lz -o "$TMPBIN/verify_hypercube_ub"
"$CXX" $CXXFLAGS "$SCRIPT_DIR/verify_harmonious.cpp" -lz -o "$TMPBIN/verify_harmonious"

echo ""
echo "=== 1. Toroidal Grid Paley QR_23 Proof, bad23 Table, and Constructive Suite ==="
"$TMPBIN/verify_torus_qr23" "$CERT_DIR/qr23.arcs" "$CERT_DIR/bad23.txt.gz"
python3 "$SCRIPT_DIR/verify_examples.py" "$CERT_DIR"

echo ""
echo "=== 2. Hypercube Lower Bounds (Q_2 Control, CNF Audit, GF(2) UNSAT, Binary DRAT) ==="
python3 "$SCRIPT_DIR/verify_hypercube_lb.py" "$REPO_ROOT"
for stem in q3o q3p q4o q4p; do
  "$TMPBIN/verify_drat" "$CERT_DIR/${stem}.cnf" "$CERT_DIR/${stem}.drat"
done

echo ""
echo "=== 3. Hypercube Upper Bounds (Burnside Orbits, Switching Classes, Full Map Replay) ==="
"$TMPBIN/verify_hypercube_ub" "$CERT_DIR"

echo ""
echo "=== 4. Explicit Harmonious Coloring of Q_d (Serialized Q_1..Q_16, Decoding Q_1..Q_18, Ratio d=1..10000) ==="
"$TMPBIN/verify_harmonious" "$CERT_DIR/family.txt.gz"

echo ""
echo "=== 5. Hostile Negative Controls (12 Mutated Certificate Tests) ==="
python3 "$SCRIPT_DIR/verify_negative_controls.py" "$REPO_ROOT" "$TMPBIN"

echo ""
echo "=== ALL VERIFICATION CHECKS PASSED ==="
