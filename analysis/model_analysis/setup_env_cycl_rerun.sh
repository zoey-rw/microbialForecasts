#!/bin/bash
# Setup for env_cycl rerun on SCC.
# Run locally before qsub submission.
#
# 1. Generates warm-start inits for poorly converged taxa
# 2. Syncs taxa list, warm-start files, and updated R scripts to SCC
# 3. Prints the qsub command to run

set -e

PROJECT_ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$PROJECT_ROOT"

SCC_USER="zrwerbin"
SCC_HOST="scc2.bu.edu"
SCC_PROJECT="/projectnb/dietzelab/zrwerbin/microbialForecasts"

# Step 1: Generate warm-start files if not already done
TAXA_FILE="data/summary/env_cycl_rerun_taxa.txt"
if [ ! -f "$TAXA_FILE" ]; then
    echo "Generating rerun taxa list..."
    cd analysis/model_analysis
    Rscript create_env_cycl_warmstart.R
    cd "$PROJECT_ROOT"
fi

N_TAXA=$(wc -l < "$TAXA_FILE" | tr -d ' ')
N_TASKS=$((N_TAXA * 4))
echo "Taxa to re-run: $N_TAXA"
echo "Total tasks (4 chains each): $N_TASKS"

# Step 2: Sync to SCC
echo ""
echo "Syncing to SCC..."

# Taxa list
rsync -av "$TAXA_FILE" "${SCC_USER}@${SCC_HOST}:${SCC_PROJECT}/data/summary/"

# Warm-start files
echo "Syncing warm-start files..."
rsync -av --include="*/" --include="warmstart_inits.rds" --exclude="*" \
    "data/model_outputs/cloglog_beta_driver_uncertainty/env_cycl/" \
    "${SCC_USER}@${SCC_HOST}:${SCC_PROJECT}/data/model_outputs/cloglog_beta_driver_uncertainty/env_cycl/"

# Updated R scripts
echo "Syncing updated scripts..."
rsync -av \
    "analysis/model_analysis/01_fitModels.R" \
    "analysis/model_analysis/submit_env_cycl_rerun.qsub" \
    "analysis/model_analysis/combine_single_taxon.R" \
    "analysis/model_analysis/create_env_cycl_warmstart.R" \
    "${SCC_USER}@${SCC_HOST}:${SCC_PROJECT}/analysis/model_analysis/"

# Updated package
echo "Syncing R package..."
rsync -av --delete \
    "microbialForecast/R/" \
    "${SCC_USER}@${SCC_HOST}:${SCC_PROJECT}/microbialForecast/R/"

# Create output directory on SCC
ssh "${SCC_USER}@${SCC_HOST}" "mkdir -p ${SCC_PROJECT}/data/model_outputs/cloglog_beta_env_cycl_rerun/logs"

echo ""
echo "=== Ready to submit ==="
echo "SSH to SCC and run:"
echo "  ssh ${SCC_USER}@${SCC_HOST}"
echo "  cd ${SCC_PROJECT}/analysis/model_analysis"
echo "  R CMD INSTALL ../../microbialForecast --no-docs --no-test-load"
echo "  qsub -t 1-${N_TASKS} submit_env_cycl_rerun.qsub"
echo ""
echo "Monitor with:"
echo "  qstat -u ${SCC_USER}"
echo "  tail -f ${SCC_PROJECT}/data/model_outputs/cloglog_beta_env_cycl_rerun/logs/*.log"
