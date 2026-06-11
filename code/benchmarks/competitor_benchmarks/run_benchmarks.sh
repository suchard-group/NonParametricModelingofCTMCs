#!/usr/bin/env bash
# run_benchmarks.sh
#
# Runs all (N, K, regime, backend) benchmark combinations one at a time,
# appending each result to a single CSV immediately after it completes.
# Safe to interrupt and re-run: --skip-if-done skips rows already present.
#
# Backends:
#   torchtree: both reversible and nonreversible regimes
#   treeflow: both reversible and nonreversible regimes
#   phylograd: reversible regime only
#
# Loop order: K, N, regime, backend
#   Running small K first gives fast feedback before tackling the slow K=128 cells.
#
# Usage:
#   bash run_benchmarks.sh                   # default settings
#   WARMUP=5 REPEATS=10 bash run_benchmarks.sh   # quick test run

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BENCHMARK="$SCRIPT_DIR/benchmark_single_run.py"
RESULTS_DIR="${RESULTS_DIR:-$(cd "${SCRIPT_DIR}/.." && pwd)/results}"
OUTPUT="${OUTPUT:-$RESULTS_DIR/python_benchmarks.csv}"

# Python environment with numpy, torch, torchtree, treeflow/tensorflow, and
# phylo_grad. The benchmark scripts also prepend .deps/ when it exists.
PYTHON="${PYTHON:-python3}"

# Tunable parameters
WARMUP="${WARMUP:-200}"
REPEATS="${REPEATS:-200}"
SEED="${SEED:-20260508}"
THREADS="${THREADS:-1}"
BACKENDS="${BACKENDS:-torchtree treeflow phylograd}"

# Sweep grid
Ks=(8 16 32 64 128 256)
Ns=(100 1000 10000)
REGIMES=(reversible nonreversible)

# Run grid
echo "Output CSV : $OUTPUT"
echo "Warmup     : $WARMUP"
echo "Repeats    : $REPEATS"
echo "Seed       : $SEED"
echo "Threads    : $THREADS"
echo "------------------------------------------------------------"

mkdir -p "$RESULTS_DIR"

total=0
for K in "${Ks[@]}"; do
  for N in "${Ns[@]}"; do
    for REGIME in "${REGIMES[@]}"; do
      for BACKEND in $BACKENDS; do
        if [ "$BACKEND" = "phylograd" ] && [ "$REGIME" != "reversible" ]; then
          continue
        fi
        echo ">>> $BACKEND  regime=$REGIME  N=$N  K=$K"
        "$PYTHON" "$BENCHMARK" \
          --tips    "$N"       \
          --states  "$K"       \
          --regime  "$REGIME"  \
          --backend "$BACKEND"  \
          --warmup  "$WARMUP"  \
          --repeats "$REPEATS" \
          --seed    "$SEED"    \
          --threads "$THREADS" \
          --output  "$OUTPUT"  \
          --skip-if-done
        total=$((total + 1))
      done
    done
  done
done

echo "------------------------------------------------------------"
echo "Done. $total benchmark cells processed."
echo "Results in: $OUTPUT"
