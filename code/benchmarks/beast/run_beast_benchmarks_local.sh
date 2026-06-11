#!/usr/bin/env bash
set -euo pipefail

# Run generated BEAST timing XMLs on a local machine.
#
# Required:
#   BEAST_JAR=/path/to/beast.jar
#
# Optional:
#   BEAGLE_LIB=/path/to/beagle/lib
#   XML_DIR, XML_GLOB, RESULTS_DIR, WARMUP, ITERATIONS, SEED, THREADS, JAVA

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

JAVA="${JAVA:-java}"
BEAST_JAR="${BEAST_JAR:?Set BEAST_JAR=/path/to/beast.jar}"
BEAGLE_LIB="${BEAGLE_LIB:-}"
XML_DIR="${XML_DIR:-${SCRIPT_DIR}/generated_xml}"
XML_GLOB="${XML_GLOB:-timingGradientBenchmark*.xml}"
RESULTS_DIR="${RESULTS_DIR:-${SCRIPT_DIR}/../results/beast_local_$(date +%Y%m%d_%H%M%S)}"
WARMUP="${WARMUP:-200}"
ITERATIONS="${ITERATIONS:-200}"
SEED="${SEED:-20260508}"
THREADS="${THREADS:-1}"

export OMP_NUM_THREADS="${THREADS}"
export MKL_NUM_THREADS="${THREADS}"
export OPENBLAS_NUM_THREADS="${THREADS}"

mkdir -p "${RESULTS_DIR}"

shopt -s nullglob
xml_files=("${XML_DIR}"/${XML_GLOB})
shopt -u nullglob

if [[ "${#xml_files[@]}" -eq 0 ]]; then
  echo "No XML files matched ${XML_DIR}/${XML_GLOB}" >&2
  echo "Generate them first with: bash code/benchmarks/beast/generate_all_xmls.sh" >&2
  exit 4
fi

echo "BEAST JAR  : ${BEAST_JAR}"
echo "BEAGLE lib : ${BEAGLE_LIB:-<not set>}"
echo "XML dir    : ${XML_DIR}"
echo "XML glob   : ${XML_GLOB}"
echo "Results dir: ${RESULTS_DIR}"
echo "Warmup/iter: ${WARMUP}/${ITERATIONS}"
echo "Seed       : ${SEED}"
echo "Threads    : ${THREADS}"
echo ""

java_args=()
beast_args=()
if [[ -n "${BEAGLE_LIB}" ]]; then
  export LD_LIBRARY_PATH="${BEAGLE_LIB}:${LD_LIBRARY_PATH:-}"
  export DYLD_LIBRARY_PATH="${BEAGLE_LIB}:${DYLD_LIBRARY_PATH:-}"
  java_args+=("-Djava.library.path=${BEAGLE_LIB}")
  beast_args+=("-beagle_SSE" "-beagle_threads" "${THREADS}")
fi

task_id=1
for xml_file in "${xml_files[@]}"; do
  xml_name="$(basename "${xml_file}")"
  task_dir="${RESULTS_DIR}/task_${task_id}"
  patched_xml="${task_dir}/${xml_name}"
  output_file="${task_dir}/beast_output.txt"
  mkdir -p "${task_dir}"

  {
    echo "Started: $(date)"
    echo "Host: $(hostname)"
    echo "XML: ${xml_name}"
    echo "Source XML: ${xml_file}"
    echo "BEAST JAR: ${BEAST_JAR}"
    echo "BEAGLE lib: ${BEAGLE_LIB:-<not set>}"
    echo "Warmup: ${WARMUP}  Iterations: ${ITERATIONS}"
  } | tee "${task_dir}/task.log"

  sed -e "s/warmup=\"[0-9]*\"/warmup=\"${WARMUP}\"/g" \
      -e "s/iterations=\"[0-9]*\"/iterations=\"${ITERATIONS}\"/g" \
      "${xml_file}" > "${patched_xml}"

  "${JAVA}" "${java_args[@]}" \
    -jar "${BEAST_JAR}" \
    "${beast_args[@]}" \
    -seed "${SEED}" \
    -overwrite \
    "${patched_xml}" 2>&1 | tee "${output_file}"

  echo "Finished: $(date)" | tee -a "${task_dir}/task.log"
  task_id=$((task_id + 1))
done

echo ""
echo "Completed $((task_id - 1)) BEAST XML runs."
echo "Parse with:"
echo "  python3 ${SCRIPT_DIR}/parse_beast_results.py --results-dir ${RESULTS_DIR} --output ${RESULTS_DIR}/beast_benchmark_results.csv"
