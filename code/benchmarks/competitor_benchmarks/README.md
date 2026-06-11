# Competitor Benchmarks

This directory contains the Python driver used to time the competitor
implementations in the gradient benchmark. Each run measures one CTMC
tree-likelihood gradient evaluation for a fixed `(N, K, backend, regime)` cell.

## Benchmark Grid

The paper uses the following grid:

- tip counts `N = 100, 1000, 10000`
- state counts `K = 8, 16, 32, 64, 128, 256`
- reversible and nonreversible CTMC rate matrices
- one CPU thread
- seed `20260508`
- 200 warm-up gradient evaluations followed by 200 timed evaluations for cells
  with median runtimes below 100 seconds

For slower cells, the number of evaluations may be reduced through the `WARMUP`
and `REPEATS` environment variables.

## Backends

- `torchtree`: PyTorch autodifferentiation through `TreeLikelihoodModel` and
  `GeneralNonSymmetricSubstitutionModel`.
- `treeflow`: TensorFlow autodifferentiation using batch matrix exponentials and
  the rescaled pruning implementation in `benchmark_single_run.py`.
- `phylograd`: PhyloGrad analytical reverse-mode gradients for reversible
  models.

PhyloGrad is restricted to the reversible panels because the implementation
assumes a reversible parametrization.

## Data Generation

The Python benchmark and BEAST XML generator use the same deterministic data
construction:

1. Generate a fixed binary tree with seed `20260508`.
2. Draw branch lengths and tip states from the same seed.
3. Build either a symmetric reversible rate matrix or a general asymmetric
   nonreversible rate matrix.
4. Normalize the rate matrix so the mean substitution rate under uniform
   stationary frequencies is one.

The same tree, branch lengths, tip states, and rate matrix are therefore used
for every implementation within a given `(N, K, regime)` cell.

## Single-Cell Run

```bash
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

The output CSV is generated benchmark data and is excluded from version control.

## Full-Grid Run

```bash
mkdir -p code/benchmarks/results
RESULTS_DIR="$(pwd)/code/benchmarks/results" \
bash code/benchmarks/competitor_benchmarks/run_benchmarks.sh
```

The full-grid run writes:

```text
code/benchmarks/results/python_benchmarks.csv
```

## Dependencies

The benchmark requires `numpy`, `torch`, `torchtree`, `tensorflow`, `treeflow`,
and `phylo_grad`. If `code/benchmarks/competitor_benchmarks/.deps` exists, it is
prepended to `PYTHONPATH`; this directory is excluded from version control.

PhyloGrad Python bindings may need to be rebuilt if the installed package does
not expose all state dimensions used in the paper. The required dimensions are
`K = 8, 16, 32, 64, 128, 256`.
