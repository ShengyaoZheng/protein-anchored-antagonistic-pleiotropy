#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
HERE="$(cd "$(dirname "$0")" && pwd)"
TARGET="${1:-$HERE/repro_run_$(date +%Y%m%d_%H%M%S)}"
mkdir -p "$TARGET/analysis/out" "$TARGET/analysis/susie" "$TARGET/analysis/logs" "$TARGET/analysis/ld_dos_parts"
export HG_CODE_DIR="$HERE"
export HG_DATA_DIR="$HERE/data"
export HG_ANALYSIS_ROOT="$TARGET/analysis"
export HG_OUT="$TARGET/analysis/out"
export HG_SUSIE_DIR="$TARGET/analysis/susie"
export HG_CACHE_DIR="$TARGET/analysis/cache_1000g"
export HG_LD_PARTS_DIR="$TARGET/analysis/ld_dos_parts"
export HG_DISABLE_LIVE_FALLBACK=1
export HG_LIVE_FETCH=0
export HG_LIVE_API=0
export HG_LIVE_LD=0
PYTHON="${PYTHON:-python3}"
RSCRIPT="${RSCRIPT:-Rscript}"
export RSCRIPT
LOG="$TARGET/analysis/logs"
run() {
  local name="$1"; shift
  if [[ "${HG_RESUME:-0}" == "1" && -f "$LOG/.done_$name" ]]; then
    echo "=== skipping completed $name (HG_RESUME=1) ==="
    return 0
  fi
  rm -f "$LOG/.done_$name"
  echo "=== $(date '+%F %T') $name ==="
  "$@" 2>&1 | tee "$LOG/$name.log"
  touch "$LOG/.done_$name"
}
TOTAL_STEPS=30
run 01_stage0_primary_scan  "$PYTHON" "$HERE/stage0_primary_scan.py"
run 02_stage0b_funnel       "$PYTHON" "$HERE/stage0b_upstream_funnel.py"
run 03_stage0c_tier_ledger  "$PYTHON" "$HERE/stage0c_rebuild_tier_ledger.py"
run 04_tractability         "$PYTHON" "$HERE/stage5_tractability65.py"
run 05_stage0_summary       "$PYTHON" "$HERE/stage0_scan_summary.py"
run 06_stage1_discordance   "$PYTHON" "$HERE/stage1_discordance.py"
run 07_stage1c_qtest        "$PYTHON" "$HERE/stage1c_qtest.py"
run 08_stage1e_pairs        "$PYTHON" "$HERE/stage1e_pair_table.py"
run 09_stage2a_instruments  "$PYTHON" "$HERE/stage2a_instruments.py"
run 10_stage2b_mr           "$PYTHON" "$HERE/stage2b_mr.py"
run 11_stage2_pairs         "$PYTHON" "$HERE/stage2_pairs.py"
run 12_stage2c_coloc        "$RSCRIPT" "$HERE/stage2c_coloc_p12.R" "$TARGET/analysis/out/stage2_pairs.txt" "$HERE/data/coloc_input_24" "$TARGET/analysis/out/stage2_coloc_p12.tsv"
run 13_stage2d_summary      "$PYTHON" "$HERE/stage2d_summary.py"
run 14_stage3a_merge        "$PYTHON" "$HERE/stage3a_merge.py"
run 15_stage3b_susie_prep   "$PYTHON" "$HERE/stage3b_susie_prep.py"
run 16_stage3b_susie        "$RSCRIPT" "$HERE/susie_coloc.R" "$TARGET/analysis/out/stage3b_susie_pairs.tsv" "$TARGET/analysis/susie" "$TARGET/analysis/out/stage3b_susie_coloc.tsv"
run 17_mvmr_prep            "$PYTHON" "$HERE/stage3c_mvmr_prep.py"
run 18_mvmr                 "$RSCRIPT" "$HERE/stage3c_mvmr.R" "$TARGET/analysis/out/stage3c_mvmr_data.tsv" "$TARGET/analysis/out/stage3c_mvmr_results.tsv"
run 19_efemp1_sec           "$PYTHON" "$HERE/stage3d_efemp1_second_signal.py"
run 20_steiger_prep         "$PYTHON" "$HERE/stage3e_prepare.py"
run 21_steiger              "$RSCRIPT" "$HERE/stage3e_steiger.R" "$TARGET/analysis/out/stage3e_steiger_input.tsv" "$TARGET/analysis/out/stage3e_steiger_results.tsv" "$TARGET/analysis/out/stage3e_steiger_population_prevalence_sensitivity.tsv"
run 22_stage3f              "$PYTHON" "$HERE/stage3f_summary.py"
run 23_panukb               "$PYTHON" "$HERE/stage4b_panukb_replication.py"
run 24_r13                  "$PYTHON" "$HERE/stage4d_r13_replication.py"
run 25_build_tables         "$PYTHON" "$HERE/stage5_build_tables.py"
run 26_robustness           "$PYTHON" "$HERE/stage6_robustness.py"
run 27_wm_loo               "$PYTHON" "$HERE/wm_loo_robustness.py"
run 28_efemp1_gls           "$PYTHON" "$HERE/efemp1_crosscheck.py"
run 29_bbj_directional      "$PYTHON" "$HERE/stage7b_bbj_directional.py"
run 30_esm                  "$PYTHON" "$HERE/stage7_build_esm.py"
echo "REPRO DONE (${TOTAL_STEPS}/${TOTAL_STEPS} steps): $TARGET"
