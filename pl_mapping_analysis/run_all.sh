#!/usr/bin/env bash
# Run the whole analysis from the raw files in data/ (about 5 minutes on an Apple Silicon Mac).
set -euo pipefail
cd "$(dirname "$0")"
PY=${PYTHON:-python3}
for s in 00_clean 03_peak_census 04_gauss_fit 05_nmf_regions; do
  echo "=== $s"
  "$PY" "scripts/$s.py"
done
echo "Done. Figures in outputs/figures, tables in outputs/tables."
