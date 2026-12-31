#!/bin/bash
# Run from the project root regardless of where this script is invoked.
# This script lives in scripts/, so the project root is its parent directory.
cd "$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)" || exit 1

# Discover figure scripts (create_figs only; excludes subdirectories)
# Include both .r and .R so all scripts run regardless of filename case
# Scripts in SKIP_SCRIPTS are not re-run; their existing outputs in figures/ are kept.
SKIP_SCRIPTS=(
  "analysis/create_figs/fig_compare_CLR_betareg.r"
)
scripts=( $(find analysis/create_figs -maxdepth 1 \( -name "*.r" -o -name "*.R" \) | sort) )

# Create log file (logs live alongside the figure scripts they describe)
log_file="analysis/create_figs/logs/figure_generation_$(date +%Y%m%d_%H%M%S).log"
mkdir -p analysis/create_figs/logs
echo "Figure generation log: $log_file" | tee "$log_file"

success_count=0
failed_count=0
skipped_count=0

# Use timeout where available (it is not installed by default on macOS)
limit=()
if command -v timeout >/dev/null 2>&1; then limit=(timeout 600); fi

# Run each script with timeout
for script in "${scripts[@]}"; do
  # Honor SKIP_SCRIPTS list
  skip=false
  for s in "${SKIP_SCRIPTS[@]}"; do
    if [ "$script" = "$s" ]; then skip=true; break; fi
  done
  if [ "$skip" = true ]; then
    echo "SKIPPED: $script (in SKIP_SCRIPTS)" | tee -a "$log_file"
    ((skipped_count++))
    continue
  fi
  if [ -f "$script" ]; then
    echo "==========================================" | tee -a "$log_file"
    echo "Running: $script" | tee -a "$log_file"
    echo "==========================================" | tee -a "$log_file"

    # Use timeout to prevent freezing (10 minutes per script)
    "${limit[@]}" Rscript "$script" >> "$log_file" 2>&1
    exit_code=$?

    if [ $exit_code -eq 0 ]; then
      echo "SUCCESS: $script" | tee -a "$log_file"
      ((success_count++))
    elif [ $exit_code -eq 124 ]; then
      echo "TIMEOUT: $script (exceeded 10 minutes)" | tee -a "$log_file"
      ((failed_count++))
    else
      echo "FAILED: $script (exit code: $exit_code)" | tee -a "$log_file"
      ((failed_count++))
    fi
    echo "" | tee -a "$log_file"
  else
    echo "NOT FOUND: $script" | tee -a "$log_file"
    ((skipped_count++))
  fi
done

echo "==========================================" | tee -a "$log_file"
echo "Summary:" | tee -a "$log_file"
echo "  Successful: $success_count" | tee -a "$log_file"
echo "  Failed: $failed_count" | tee -a "$log_file"
echo "  Skipped: $skipped_count" | tee -a "$log_file"
echo "==========================================" | tee -a "$log_file"

# Report failure to the caller (e.g. Docker or CI) if any script failed
[ "$failed_count" -eq 0 ]
