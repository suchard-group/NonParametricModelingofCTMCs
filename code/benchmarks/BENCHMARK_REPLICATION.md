# Benchmark Replication Protocol

This document describes the local replication procedure for the timing
benchmark and simulation analyses in the nonparametric CTMC paper. The commands
below assume execution from the repository root unless another working
directory is specified.

Benchmark measurements and MCMC output are generated artifacts. Timing CSVs,
task logs, MCMC logs, generated XML grids, dependency trees, and parsed result
files are excluded by `code/benchmarks/.gitignore`. The default output location
used by the commands below is `code/benchmarks/results`; an external results
directory may also be used by setting `NPCTMC_BENCHMARK_RESULTS_DIR` when
rendering figures.

Cluster submission scripts are outside the public replication protocol.

## Directory Map

| Path | Contents |
| --- | --- |
| `competitor_benchmarks/` | Python benchmark driver for torchtree, treeflow, and PhyloGrad. |
| `beast/` | BEAST XML generator, local BEAST runner, example XMLs, and result parser. |
| `simulation_gp/` | BEAST XML inputs, local simulation runner, and diagnostic summarizer. |
| `results/` | Generated output directory; excluded from version control. |

## Benchmark Conditions

The benchmark section of the paper reports wall-clock time for one
tree-likelihood gradient evaluation under the following conditions.

| Quantity | Value |
| --- | --- |
| Seed | `20260508` |
| Tip counts | `100`, `1000`, `10000` |
| State counts | `8`, `16`, `32`, `64`, `128`, `256` |
| CTMC regimes | reversible and nonreversible rate matrices |
| Threads | one CPU thread |
| Competitor implementations | torchtree, treeflow, PhyloGrad |
| PhyloGrad scope | reversible models |
| Standard timing protocol | `200` warm-up gradient evaluations and `200` timed evaluations |

For configurations whose median runtime exceeded 100 seconds, the number of
warm-up and timed evaluations was reduced to keep the benchmark feasible. The
same scripts support these reduced runs through the `WARMUP`, `REPEATS`, and
`ITERATIONS` environment variables.

## Python Competitor Benchmarks

The competitor benchmark requires `numpy`, `torch`, `torchtree`, `tensorflow`,
`treeflow`, and `phylo_grad`. If
`code/benchmarks/competitor_benchmarks/.deps` exists, it is prepended to
`PYTHONPATH`; this directory is excluded from version control.

Single-cell run:

```bash
mkdir -p code/benchmarks/results
python3 code/benchmarks/competitor_benchmarks/benchmark_single_run.py \
  --tips 100 \
  --states 8 \
  --regime reversible \
  --backend torchtree \
  --warmup 200 \
  --repeats 200 \
  --threads 1 \
  --output code/benchmarks/results/python_benchmarks.csv \
  --skip-if-done
```

Full-grid run:

```bash
mkdir -p code/benchmarks/results
RESULTS_DIR="$(pwd)/code/benchmarks/results" \
bash code/benchmarks/competitor_benchmarks/run_benchmarks.sh
```

The full-grid script runs torchtree and treeflow for both CTMC regimes and
PhyloGrad for the reversible regime. The generated output is:

```text
code/benchmarks/results/python_benchmarks.csv
```

PhyloGrad Python bindings may need to be rebuilt if the installed package does
not expose all state dimensions used in the paper. The required dimensions are
`K = 8, 16, 32, 64, 128, 256`. A local installation in the active environment or
in the excluded `.deps` directory is sufficient.

## BEAST Gradient Benchmarks

The full BEAST XML grid is generated rather than committed. Two small XML files
are included as examples:

```text
code/benchmarks/beast/examples/timingGradientBenchmarkN100K8Rev.xml
code/benchmarks/beast/examples/timingGradientBenchmarkN100K8Rev_spectralStandardApprox.xml
```

Generate the exact and approximate spectral XML grid:

```bash
PYTHON=/path/to/python \
bash code/benchmarks/beast/generate_all_xmls.sh
```

The default grid contains 72 XML files in the excluded directory
`code/benchmarks/beast/generated_xml`: 3 tip counts, 6 state counts, 2 CTMC
regimes, and 2 BEAST variants.

```text
spectral                 exact spectral gradient
spectralStandardApprox   approximate spectral gradient
```

Local BEAST execution requires a BEAST jar. A BEAGLE library path is optional.

```bash
export BEAST_JAR=/path/to/beast.jar
export BEAGLE_LIB=/path/to/beagle/lib
```

Exact spectral run:

```bash
RESULTS_DIR="$(pwd)/code/benchmarks/results/beast_exact_run" \
XML_GLOB="timingGradientBenchmarkN*K*Rev.xml" \
WARMUP=200 \
ITERATIONS=200 \
bash code/benchmarks/beast/run_beast_benchmarks_local.sh
```

The `*Rev.xml` pattern matches both exact `Rev.xml` and `NonRev.xml` files and
excludes `_spectralStandardApprox.xml` files.

Parse exact spectral results:

```bash
python3 code/benchmarks/beast/parse_beast_results.py \
  --results-dir code/benchmarks/results/beast_exact_run \
  --output      code/benchmarks/results/beast_exact.csv
```

Approximate spectral run:

```bash
RESULTS_DIR="$(pwd)/code/benchmarks/results/beast_approx_run" \
XML_GLOB="timingGradientBenchmark*_spectralStandardApprox.xml" \
WARMUP=200 \
ITERATIONS=200 \
bash code/benchmarks/beast/run_beast_benchmarks_local.sh
```

Parse approximate spectral results:

```bash
python3 code/benchmarks/beast/parse_beast_results.py \
  --results-dir code/benchmarks/results/beast_approx_run \
  --output      code/benchmarks/results/beast_spectralStandardApprox.csv
```

## GP Simulation Runs

The GP simulation and exact/approximate diagnostic comparison use the following
XML files:

```text
simulation_GP_approximate.xml   approximate gradient
simulation_GP_exact.xml         exact gradient
```

Exact-gradient chain:

```bash
mkdir -p code/benchmarks/results/simulationGP_exact
(
  cd code/benchmarks/results/simulationGP_exact
  BEAST_JAR=/path/to/beast.jar \
  BEAGLE_LIB=/path/to/beagle/lib \
  bash ../../simulation_gp/run_simulation_GP.sh \
    ../../simulation_gp/simulation_GP_exact.xml
)
```

Approximate-gradient chain:

```bash
mkdir -p code/benchmarks/results/simulationGP_approximate
(
  cd code/benchmarks/results/simulationGP_approximate
  BEAST_JAR=/path/to/beast.jar \
  BEAGLE_LIB=/path/to/beagle/lib \
  bash ../../simulation_gp/run_simulation_GP.sh \
    ../../simulation_gp/simulation_GP_approximate.xml
)
```

Both XML files use `chainLength="100000000"` and `logEvery="100"`. The local run
script sets `-seed 20260508`.

After both logs have been generated, summarize the diagnostic quantities from
the repository root:

```bash
Rscript code/benchmarks/simulation_gp/summarize_simulation_diagnostics.R \
  --exact  code/benchmarks/results/simulationGP_exact/simulation_GP_exact.log \
  --approx code/benchmarks/results/simulationGP_approximate/simulation_GP_approximate.log \
  --output code/benchmarks/results/simulation_gp_diagnostics.csv
```

The diagnostic script discards the first 10 percent of each chain, computes ESS
with `coda::effectiveSize`, and summarizes the GP length-scale parameter. The
output CSV is generated data and is excluded from version control.

## Benchmark Figure

The Quarto figure script expects the following regenerated CSV files in
`code/benchmarks/results` by default:

```text
beast_exact.csv
beast_spectralStandardApprox.csv
python_benchmarks.csv
```

Render the figure:

```bash
NPCTMC_BENCHMARK_RESULTS_DIR="$(pwd)/code/benchmarks/results" \
quarto render code/R_code/R_Figures/benchmarksFigures.qmd
```

If the CSV files are stored outside the repository, set
`NPCTMC_BENCHMARK_RESULTS_DIR` to that external directory.
