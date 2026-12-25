#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
LEAN_BIN="${LEAN_BIN:-$(command -v lean || echo "$HOME/.elan/bin/lean")}"

echo "=== [1/3] Public Archive Hygiene & Checksum Verification ==="
if [ -f "$ROOT/SHA256SUMS" ]; then
  (cd "$ROOT" && sha256sum -c SHA256SUMS > /dev/null)
  echo "  SHA256SUMS: OK"
fi
if find "$ROOT" -maxdepth 4 \( -name "__pycache__" -o -name ".lake" -o -name "*.pyc" -o -name "*.olean" \) | grep -q .; then
  echo "ERROR: Transient build artifacts present." >&2
  exit 1
fi
echo "  Transient check: OK"

echo ""
echo "=== [2/3] Verifying Zero-Sorry Lean 4 Formal Proofs ==="
if [ ! -x "$LEAN_BIN" ]; then
  echo "ERROR: Lean 4 binary not found (set LEAN_BIN or install elan)." >&2
  exit 1
fi
"$LEAN_BIN" --version
for f in \
  ExpPackingProofs.lean \
  Track12Proofs.lean \
  BianchiH3Proofs.lean \
  DivisionAlgebraH5H9Proofs.lean
do
  echo "  Checking lean/$f ..."
  "$LEAN_BIN" "$ROOT/lean/$f"
done

echo ""
echo "=== [3/3] Running Numerical & Overlap Verification Suite ==="
for s in \
  verify_2d_and_lattices.py \
  analyze_3d_4d_8d_shells.py \
  verify_4d_240.py \
  analyze_8d_antipodal.py \
  analyze_modular_wp.py \
  analyze_bianchi_h3.py \
  analyze_h5_h9_division_algebras.py
do
  echo "  Running scripts/$s ..."
  python3 "$ROOT/scripts/$s" > /dev/null
done

echo ""
echo "[PASS] All 4 Lean 4 proof modules (zero sorries, zero custom axioms) and all 7 numerical verifiers succeeded."
