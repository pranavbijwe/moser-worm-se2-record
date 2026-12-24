#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

echo "[replay] 1. Lean 4 standalone hexagon geometry & exact-area audit"
python3 verify/audit_lean.py lean/MoserWormSE2Geometry.lean --strict-warnings --require-autoimplicit-false

echo "[replay] 2. Exact zero-float 142,786-leaf SE(2) certificate + Red-Beam verification"
python3 verify/verify_sota_0248489_exact.py certificate/K_S_record_0248489.json certificate/S_record_0248489.txt.xz

echo "[replay] ALL CHECKS PASSED"
