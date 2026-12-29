#!/bin/bash
# Poll SCC combine jobs, rsync when done, run local processing pipeline.
# Usage (run from analysis/model_analysis/):
#   mkdir -p logs && nohup bash poll_and_process.sh > logs/poll_and_process.log 2>&1 &

set -e
PROJECT_ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$PROJECT_ROOT"

SCC="zrwerbin@scc2.bu.edu"
SCC_BASE="/projectnb/dietzelab/zrwerbin/microbialForecasts/data/model_outputs/cloglog_beta_driver_uncertainty"
LOCAL_BASE="data/model_outputs/cloglog_beta_driver_uncertainty"

POLL_INTERVAL=300  # 5 minutes

# Track which jobs are done
env_cycl_done=false
env_cov_done=false
cycl_only_done=false

check_and_rsync() {
    local mtype=$1
    local results_file=$2
    local done_var=$3

    status=$(ssh "$SCC" "grep '^Completed' '$results_file' 2>/dev/null" || true)
    if [ -n "$status" ]; then
        n=$(ssh "$SCC" "grep -c '^[a-z]' '$results_file' 2>/dev/null" || echo 0)
        n_conv=$(ssh "$SCC" "awk '\$2 < 1.1' '$results_file' 2>/dev/null | wc -l" || echo 0)
        echo "[$(date +%H:%M)] $mtype DONE: $n taxa, $n_conv converged"

        echo "[$(date +%H:%M)] Rsyncing $mtype..."
        rsync -a \
            --include="samples_${mtype}_*_beta_regression.rds" \
            --include="summary_${mtype}_*_beta_regression.rds" \
            --exclude="*" \
            "$SCC:$SCC_BASE/$mtype/" \
            "$LOCAL_BASE/$mtype/"
        echo "[$(date +%H:%M)] $mtype rsync complete"
        eval "$done_var=true"
    else
        n=$(ssh "$SCC" "grep -c '^[a-z]' '$results_file' 2>/dev/null" || echo 0)
        echo "[$(date +%H:%M)] $mtype: $n taxa combined so far..."
    fi
}

echo "=== Starting poll loop at $(date) ==="
echo "Checking every ${POLL_INTERVAL}s"
echo ""

while true; do
    # Check env_cycl rerun
    if [ "$env_cycl_done" = false ]; then
        check_and_rsync "env_cycl" \
            "/projectnb/dietzelab/zrwerbin/microbialForecasts/data/model_outputs/cloglog_beta_env_cycl_rerun/combine_results.txt" \
            "env_cycl_done"
    fi

    # Check env_cov
    if [ "$env_cov_done" = false ]; then
        check_and_rsync "env_cov" \
            "$SCC_BASE/env_cov_combine_results.txt" \
            "env_cov_done"
    fi

    # Check cycl_only
    if [ "$cycl_only_done" = false ]; then
        check_and_rsync "cycl_only" \
            "$SCC_BASE/cycl_only_combine_results.txt" \
            "cycl_only_done"
    fi

    # All done?
    if [ "$env_cycl_done" = true ] && [ "$env_cov_done" = true ] && [ "$cycl_only_done" = true ]; then
        echo ""
        echo "=== All 3 combines complete at $(date) ==="
        break
    fi

    sleep "$POLL_INTERVAL"
done

# ── Local processing pipeline ──

echo ""
echo "=== Running local processing pipeline ==="
cd "$PROJECT_ROOT/analysis/model_analysis"

# Step 1: Recompute chain drops on newly combined files
echo "[$(date +%H:%M)] Step 1: Recomputing chain drops..."
Rscript recompute_chain_drops.R 2>&1 | tail -10

# Step 2: Re-summarize all env_cycl models (with corrected covariate key)
echo ""
echo "[$(date +%H:%M)] Step 2: Re-summarizing env_cycl models..."
for f in "$PROJECT_ROOT/$LOCAL_BASE/env_cycl/samples_env_cycl_"*".rds"; do
    Rscript -e "
        source('../../source.R')
        tryCatch(
            summarize_beta_model('$f', save_summary=TRUE, overwrite=TRUE),
            error = function(e) cat('ERROR:', basename('$f'), e\$message, '\n')
        )
    " 2>&1 | grep -E "^Saved|^ERROR" || true
done

# Step 3: Combine summaries
echo ""
echo "[$(date +%H:%M)] Step 3: Combining summaries (03b)..."
Rscript 03b_combine_summaries.r 2>&1 | tail -5

# Step 4: Tidy effect sizes
echo ""
echo "[$(date +%H:%M)] Step 4: Tidying effect sizes (04)..."
Rscript 04_tidyEffectSizes.r 2>&1 | tail -5

# Step 5: Assign phenophases
echo ""
echo "[$(date +%H:%M)] Step 5: Assigning phenophases (09)..."
cd "$PROJECT_ROOT"
Rscript analysis/model_analysis/09_assignPeakPhenophase.r 2>&1 | tail -5

# Step 6: Run key figure scripts
echo ""
echo "[$(date +%H:%M)] Step 6: Regenerating figures..."
mkdir -p analysis/create_figs/logs
for script in \
    analysis/create_figs/eff_size.r \
    analysis/create_figs/fig_rank_effectsize.r \
    analysis/create_figs/fig_spatial_vs_amplitude.r \
    analysis/create_figs/fig_peak_phenophase.r \
    analysis/create_figs/fig_phylo_contribution.r \
    analysis/create_figs/fig_patchiness_predictability.r; do
    name=$(basename "$script" .r)
    timeout 300 Rscript "$script" > "analysis/create_figs/logs/${name}.log" 2>&1
    rc=$?
    [ $rc -eq 0 ] && echo "  OK: $name" || echo "  FAIL: $name (exit $rc)"
done

# Step 7: Verify manuscript stats
echo ""
echo "[$(date +%H:%M)] Step 7: Verifying manuscript statistics..."
Rscript manuscript/verify_manuscript_stats.R 2>&1 | grep -E "^(MATCHED|MISMATCHED|Done|  Matched|  Mismatch)"

echo ""
echo "=== Pipeline complete at $(date) ==="
