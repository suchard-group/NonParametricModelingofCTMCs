#!/usr/bin/env bash
set -euo pipefail

# Rebuild the generated BEAST timing XML grid from the Python benchmark
# generator. The generated_xml/ directory is ignored by git.

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BENCHMARK_DIR="$(cd "${SCRIPT_DIR}/../competitor_benchmarks" && pwd)"
GENERATOR="${BENCHMARK_DIR}/generate_beast_xmls.py"

PYTHON="${PYTHON:-python3}"
OUT_DIR="${OUT_DIR:-${SCRIPT_DIR}/generated_xml}"
SEED="${SEED:-20260508}"
WARMUP="${WARMUP:-200}"
ITERATIONS="${ITERATIONS:-200}"
TIPS="${TIPS:-100 1000 10000}"
STATES="${STATES:-8 16 32 64 128 256}"
REGIMES="${REGIMES:-reversible nonreversible}"

mkdir -p "${OUT_DIR}"

echo "Writing BEAST XMLs to: ${OUT_DIR}"
echo "Seed: ${SEED}"
echo "Tips: ${TIPS}"
echo "States: ${STATES}"
echo "Regimes: ${REGIMES}"
echo "Warmup/iterations: ${WARMUP}/${ITERATIONS}"
echo ""

for variant in spectral spectralStandardApprox; do
  echo "=== ${variant} ==="
  "${PYTHON}" "${GENERATOR}" \
    --out-dir "${OUT_DIR}" \
    --seed "${SEED}" \
    --warmup "${WARMUP}" \
    --iterations "${ITERATIONS}" \
    --tips ${TIPS} \
    --states ${STATES} \
    --regimes ${REGIMES} \
    --variant "${variant}"
  echo ""
done

echo "Generated $(find "${OUT_DIR}" -maxdepth 1 -type f -name '*.xml' | wc -l | tr -d ' ') XML files."
