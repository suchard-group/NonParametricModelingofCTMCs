#!/usr/bin/env bash
set -euo pipefail

# Run one GP simulation XML on a local machine.
#
# Required:
#   BEAST_JAR=/path/to/beast.jar
#
# Optional:
#   BEAGLE_LIB=/path/to/beagle/lib
#   SEED, THREADS, JAVA

JAVA="${JAVA:-java}"
BEAST_JAR="${BEAST_JAR:?Set BEAST_JAR=/path/to/beast.jar}"
BEAGLE_LIB="${BEAGLE_LIB:-}"
SEED="${SEED:-20260508}"
THREADS="${THREADS:-1}"
XML="${1:?Usage: run_simulation_GP.sh <xml-file>}"

export OMP_NUM_THREADS="${THREADS}"
export MKL_NUM_THREADS="${THREADS}"
export OPENBLAS_NUM_THREADS="${THREADS}"

java_args=()
beast_args=()
if [[ -n "${BEAGLE_LIB}" ]]; then
  export LD_LIBRARY_PATH="${BEAGLE_LIB}:${LD_LIBRARY_PATH:-}"
  export DYLD_LIBRARY_PATH="${BEAGLE_LIB}:${DYLD_LIBRARY_PATH:-}"
  java_args+=("-Djava.library.path=${BEAGLE_LIB}")
  beast_args+=("-beagle_order" "0")
fi

echo "Started:  $(date)"
echo "Host:     $(hostname)"
echo "XML:      ${XML}"
echo "BEAST JAR: ${BEAST_JAR}"
echo "BEAGLE:   ${BEAGLE_LIB:-<not set>}"
echo "Seed:     ${SEED}"
echo "Threads:  ${THREADS}"

"${JAVA}" "${java_args[@]}" \
  -jar "${BEAST_JAR}" \
  "${beast_args[@]}" \
  -seed "${SEED}" \
  -overwrite \
  "${XML}"

echo "Finished: $(date)"
