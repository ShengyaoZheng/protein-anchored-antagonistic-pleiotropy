#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
HERE="$(cd "$(dirname "$0")" && pwd)"
TARGET="$1"
export HG_CODE_DIR="$HERE"
export HG_DATA_DIR="$HERE/data"
export HG_ANALYSIS_ROOT="$TARGET/analysis"
export HG_OUT="$TARGET/analysis/out"
export HG_SUSIE_DIR="$TARGET/analysis/susie"
export HG_FIG_OUT="${HG_FIG_OUT:-$TARGET/analysis/figures/out}"
mkdir -p "$HG_FIG_OUT" "$TARGET/analysis/logs"
PYTHON="${PYTHON:-python3}"
for s in fig1_study_design_v2.py fig2_domain_matrix.py fig3_paired_forest.py fig4_locus_panels.py fig5_replication_forest.py fig6_direction_map.py; do
  echo "=== $(date '+%F %T') $s ==="
  "$PYTHON" "$HERE/figures/$s" 2>&1 | tee "$TARGET/analysis/logs/fig_${s%.py}.log"
done
echo "FIGURES DONE: $TARGET"
