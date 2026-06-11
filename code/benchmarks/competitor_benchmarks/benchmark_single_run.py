#!/usr/bin/env python3
"""Run a single (N, K, backend, regime) gradient benchmark and append to CSV.

The script is called in a loop by run_benchmarks.sh, with one benchmark
combination per invocation. Results are written to the output CSV immediately
after each run, so an interrupted benchmark campaign loses at most the single
in-flight measurement.

Regimes
-------
reversible    Symmetric Q (Q_ij = Q_ji), uniform stationary distribution.
              All eigenvalues are real. Backends: torchtree, treeflow, phylograd.
nonreversible General asymmetric Q.  Typically has complex eigenvalues.
              Backends: torchtree and treeflow (phylograd requires reversibility).

Usage example
-------------
    python3 benchmark_single_run.py \
        --tips 1000 --states 32 \
        --regime reversible --backend torchtree \
        --warmup 200 --repeats 200 \
        --output gradient_benchmarks_by_N.csv --skip-if-done
"""

from __future__ import annotations

import argparse
import csv
import math
import os
import platform
import statistics
import string
import sys
import time
from pathlib import Path
from dataclasses import dataclass
from typing import Callable

import numpy as np

# Add local .deps folder to path (contains torchtree, torch, phylo_grad, etc.)
_LOCAL_DEPS = Path(__file__).resolve().parent / ".deps"
if _LOCAL_DEPS.exists():
    sys.path.insert(0, str(_LOCAL_DEPS))


# Tree helpers shared with the BEAST XML generator

@dataclass(frozen=True)
class FixedTree:
    children: tuple[tuple[int, int], ...]
    branch_lengths: tuple[float, ...]
    root: int
    tip_count: int

    @property
    def node_count(self) -> int:
        return self.root + 1


def make_balanced_random_tree(tip_count: int, seed: int) -> FixedTree:
    rng = np.random.default_rng(seed)
    active = list(range(tip_count))
    children: list[tuple[int, int]] = []
    branch_lengths = [0.0] * (2 * tip_count - 1)
    next_node = tip_count
    while len(active) > 1:
        rng.shuffle(active)
        next_active: list[int] = []
        for offset in range(0, len(active) - 1, 2):
            left, right = active[offset], active[offset + 1]
            parent = next_node
            next_node += 1
            children.append((left, right))
            branch_lengths[left]  = float(rng.gamma(shape=2.0, scale=0.05) + 0.01)
            branch_lengths[right] = float(rng.gamma(shape=2.0, scale=0.05) + 0.01)
            next_active.append(parent)
        if len(active) % 2:
            next_active.append(active[-1])
        active = next_active
    return FixedTree(
        children=tuple(children),
        branch_lengths=tuple(branch_lengths),
        root=active[0],
        tip_count=tip_count,
    )


def tree_to_newick(tree: FixedTree) -> str:
    child_map = {
        tree.tip_count + i: ch for i, ch in enumerate(tree.children)
    }
    def visit(node: int) -> str:
        if node < tree.tip_count:
            label = f"t{node}"
        else:
            left, right = child_map[node]
            label = f"({visit(left)},{visit(right)})"
        if node == tree.root:
            return label
        return f"{label}:{tree.branch_lengths[node]:.17g}"
    return visit(tree.root) + ";"


def general_state_codes(state_count: int) -> tuple[str, ...]:
    alphabet = string.ascii_letters + string.digits + "!$%&*+-.<=>?@[]^_{}~"
    if state_count <= len(alphabet):
        return tuple(alphabet[:state_count])
    return tuple(chr(0xE000 + idx) for idx in range(state_count))


def make_tip_states(tip_count: int, state_count: int, seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed + 10_000 + state_count)
    return rng.integers(0, state_count, size=tip_count, dtype=np.int64)


def summarize(times: list[float]) -> dict[str, float]:
    return {
        "mean_seconds":   statistics.fmean(times),
        "median_seconds": statistics.median(times),
        "min_seconds":    min(times),
        "max_seconds":    max(times),
        "sd_seconds":     statistics.stdev(times) if len(times) > 1 else 0.0,
    }


# Q-matrix construction

def _raw_params(state_count: int, seed: int) -> np.ndarray:
    """K*(K-1) unconstrained log-rate parameters, shared across regimes."""
    rng = np.random.default_rng(seed + state_count)
    return rng.normal(loc=-2.0, scale=0.25,
                      size=state_count * (state_count - 1)).astype(np.float64)


def make_nonreversible_q(params: np.ndarray, K: int) -> np.ndarray:
    """General asymmetric Q from K*(K-1) unconstrained log-rate params.

    Returns the normalized Q matrix (mean substitution rate = 1 under uniform pi).
    Eigenvalues are typically complex.
    """
    Q = np.zeros((K, K), dtype=np.float64)
    mask = ~np.eye(K, dtype=bool)
    Q[mask] = np.exp(params)
    Q -= np.diag(Q.sum(axis=1))
    Q /= -np.trace(Q) / K
    return Q


def make_reversible_q(params: np.ndarray, K: int) -> np.ndarray:
    """Symmetric Q (reversible, uniform stationary) from the first K*(K-1)/2
    unconstrained log-rate params (upper triangle only).

    By construction Q_ij = Q_ji, so all eigenvalues are real.
    """
    upper = np.triu_indices(K, k=1)
    n_upper = len(upper[0])
    Q = np.zeros((K, K), dtype=np.float64)
    Q[upper] = np.exp(params[:n_upper])
    Q += Q.T          # mirror upper triangle into lower triangle
    Q -= np.diag(Q.sum(axis=1))
    Q /= -np.trace(Q) / K
    return Q


def q_eigenvalue_summary(Q: np.ndarray) -> str:
    eigs = np.linalg.eigvals(Q)
    n_complex = int(np.sum(np.abs(eigs.imag) > 1e-9))
    return f"{len(eigs) - n_complex} real, {n_complex} complex"


# Torchtree runner

def _q_to_torchtree_rates(Q_norm: np.ndarray, K: int) -> np.ndarray:
    """Convert normalized Q to torchtree exchangeabilities (upper then lower)."""
    upper = np.triu_indices(K, k=1)
    return np.concatenate((Q_norm[upper], Q_norm[(upper[1], upper[0])])) * K


def run_torchtree(
    tree: FixedTree,
    tip_states_np: np.ndarray,
    Q_norm: np.ndarray,
    state_count: int,
    regime: str,
    warmup: int,
    repeats: int,
    threads: int,
    progress: bool = False,
) -> dict[str, object]:
    import torch
    import torchtree
    from torchtree.core.parameter import Parameter
    from torchtree.evolution.alignment import Alignment, Sequence
    from torchtree.evolution.datatype import GeneralDataType
    from torchtree.evolution.site_model import ConstantSiteModel
    from torchtree.evolution.site_pattern import SitePattern
    from torchtree.evolution.substitution_model.general import GeneralNonSymmetricSubstitutionModel
    from torchtree.evolution.taxa import Taxa, Taxon
    from torchtree.evolution.tree_likelihood import TreeLikelihoodModel
    from torchtree.evolution.tree_model import UnRootedTreeModel

    torch.set_num_threads(threads)
    torch.set_default_dtype(torch.float64)

    taxa = Taxa("taxa", [Taxon(f"t{i}", {}) for i in range(tree.tip_count)])
    data_type = GeneralDataType("states", general_state_codes(state_count))
    sequences = [
        Sequence(f"t{i}", data_type.states[int(tip_states_np[i])])
        for i in range(tree.tip_count)
    ]
    alignment = Alignment("alignment", sequences, taxa, data_type)
    site_pattern = SitePattern("patterns", alignment)

    branch_lengths_param = Parameter(
        "branch_lengths",
        torch.zeros(tree.root, dtype=torch.float64),
    )
    tree_model = UnRootedTreeModel.from_json(
        {"id": "tree", "newick": tree_to_newick(tree),
         "taxa": "taxa", "branch_lengths": "branch_lengths"},
        {"taxa": taxa, "branch_lengths": branch_lengths_param},
    )
    bls = torch.zeros(tree.root, dtype=torch.float64)
    for node in tree_model.tree.postorder_node_iter():
        if node.parent_node is not None:
            bls[node.index] = float(node.edge_length)
    branch_lengths_param.tensor = bls

    initial_rates = torch.tensor(
        _q_to_torchtree_rates(Q_norm, state_count), dtype=torch.float64
    )
    mapping    = Parameter(None, torch.arange(initial_rates.numel(), dtype=torch.long))
    frequencies = Parameter(
        "frequencies",
        torch.full((state_count,), 1.0 / state_count, dtype=torch.float64),
    )
    rates = Parameter("rates", initial_rates.clone().detach().requires_grad_(True))
    subst_model = GeneralNonSymmetricSubstitutionModel(
        "general_non_symmetric", data_type, mapping, rates, frequencies, False
    )
    likelihood = TreeLikelihoodModel(
        "tree_likelihood", site_pattern, tree_model,
        subst_model, ConstantSiteModel("constant"), use_tip_states=True,
    )

    def value_and_grad() -> tuple[float, float]:
        rates.tensor = initial_rates.clone().detach().requires_grad_(True)
        likelihood.lp_needs_update = True
        likelihood.rescale = False
        val = likelihood()
        val.backward()
        return val.item(), torch.linalg.vector_norm(rates.tensor.grad).item()

    for i in range(warmup):
        if progress:
            print(f"[warmup {i + 1}/{warmup}] start", flush=True)
        t0 = time.perf_counter()
        value_and_grad()
        if progress:
            print(f"[warmup {i + 1}/{warmup}] done in {time.perf_counter() - t0:.3f}s", flush=True)
    times, value, grad_norm = [], math.nan, math.nan
    for i in range(repeats):
        if progress:
            print(f"[iter {i + 1}/{repeats}] start", flush=True)
        t0 = time.perf_counter()
        value, grad_norm = value_and_grad()
        elapsed = time.perf_counter() - t0
        times.append(elapsed)
        if progress:
            print(f"[iter {i + 1}/{repeats}] done in {elapsed:.3f}s", flush=True)

    n_params = (state_count * (state_count - 1) // 2
                if regime == "reversible"
                else state_count * (state_count - 1))
    out = summarize(times)
    out.update({
        "backend":        f"torchtree-{regime}",
        "library":        f"torchtree {getattr(torchtree, '__version__', '?')} / torch {torch.__version__}",
        "q_regime":       regime,
        "tip_count":      tree.tip_count,
        "state_count":    state_count,
        "parameters":     n_params,
        "log_likelihood": value,
        "gradient_norm":  grad_norm,
    })
    return out


# PhyloGrad runner

def run_phylograd(
    tree: FixedTree,
    tip_states_np: np.ndarray,
    Q_norm: np.ndarray,
    state_count: int,
    warmup: int,
    repeats: int,
    threads: int,
) -> dict[str, object]:
    """PhyloGrad always uses the reversible (S, sqrt_pi) model.
    Q_norm must be symmetric (reversible regime).
    """
    import phylo_grad

    os.environ["RAYON_NUM_THREADS"] = str(threads)

    parent_list = np.full(tree.node_count, -1, dtype=np.int32)
    for i, (left, right) in enumerate(tree.children):
        node = tree.tip_count + i
        parent_list[left] = node
        parent_list[right] = node
    branch_lengths = np.asarray(tree.branch_lengths, dtype=np.float64)

    leaf_pl = np.zeros((1, tree.tip_count, state_count), dtype=np.float64)
    leaf_pl[0, np.arange(tree.tip_count), tip_states_np] = 1.0
    phylo_tree = phylo_grad.FelsensteinTree(parent_list, branch_lengths, leaf_pl)

    upper = np.triu_indices(state_count, k=1)
    S = np.zeros((state_count, state_count), dtype=np.float64)
    S[upper] = Q_norm[upper]
    S += S.T
    sqrt_pi = np.full((state_count,), 1.0 / math.sqrt(state_count), dtype=np.float64)
    s_batch    = S[None, :, :]
    sqrt_batch = sqrt_pi[None, :]

    def value_and_grad() -> tuple[float, float]:
        result   = phylo_tree.calculate_gradients(s_batch, sqrt_batch)
        grad_s   = np.asarray(result["grad_s"],    dtype=np.float64)
        grad_pi  = np.asarray(result["grad_sqrt_pi"], dtype=np.float64)
        grad_norm = float(np.sqrt((grad_s**2).sum() + (grad_pi**2).sum()))
        return float(np.asarray(result["log_likelihood"]).sum()), grad_norm

    for _ in range(warmup):
        value_and_grad()
    times, value, grad_norm = [], math.nan, math.nan
    for _ in range(repeats):
        t0 = time.perf_counter()
        value, grad_norm = value_and_grad()
        times.append(time.perf_counter() - t0)

    n_params = state_count * (state_count - 1) // 2 + state_count
    out = summarize(times)
    out.update({
        "backend":        "phylograd-reversible",
        "library":        "phylo_grad 2.3.0",
        "q_regime":       "reversible",
        "tip_count":      tree.tip_count,
        "state_count":    state_count,
        "parameters":     n_params,
        "log_likelihood": value,
        "gradient_norm":  grad_norm,
    })
    return out


# Treeflow runner

def run_treeflow(
    tree: FixedTree,
    tip_states_np: np.ndarray,
    Q_norm: np.ndarray,
    state_count: int,
    regime: str,
    warmup: int,
    repeats: int,
    threads: int,
) -> dict[str, object]:
    """TensorFlow/treeflow backend: batch expm over all branches + rescaled
    Felsenstein pruning. The timed computation uses the same normalized Q as
    the other methods for the requested regime. Gradients are taken with
    respect to a full off-diagonal log-rate vector, so the reversible row is a
    timing comparator rather than a reduced-parameter reversible model.
    """
    import tensorflow as tf
    import treeflow

    tf.config.threading.set_intra_op_parallelism_threads(threads)
    tf.config.threading.set_inter_op_parallelism_threads(1)

    branch_lengths = tf.constant(tree.branch_lengths[: tree.root], dtype=tf.float64)
    tip_states     = tf.constant(tip_states_np, dtype=tf.int32)
    frequencies    = tf.fill((state_count,), tf.constant(1.0 / state_count, dtype=tf.float64))
    offdiag_mask   = tf.constant(~np.eye(state_count, dtype=bool))
    params0        = tf.constant(_q_to_log_offdiag_params(Q_norm), dtype=tf.float64)

    children   = tree.children
    tip_count  = tree.tip_count
    node_count = tree.node_count
    root       = tree.root

    @tf.function
    def value_and_grad(p: "tf.Tensor") -> "tuple[tf.Tensor, tf.Tensor]":
        with tf.GradientTape() as tape:
            tape.watch(p)
            rates = tf.exp(p)
            q = tf.tensor_scatter_nd_update(
                tf.zeros((state_count, state_count), dtype=tf.float64),
                tf.where(offdiag_mask), rates,
            )
            q = q + tf.linalg.diag(-tf.reduce_sum(q, axis=1))
            mean_rate = -tf.reduce_mean(tf.linalg.diag_part(q))
            q = q / mean_rate
            transition_probs = tf.linalg.expm(
                branch_lengths[:, tf.newaxis, tf.newaxis] * q[tf.newaxis, :, :]
            )
            partials: list = [None] * node_count
            for tip in range(tip_count):
                partials[tip] = tf.one_hot(tip_states[tip], state_count, dtype=tf.float64)
            log_scale = tf.constant(0.0, dtype=tf.float64)
            for internal_offset, (left, right) in enumerate(children):
                node    = tip_count + internal_offset
                left_p  = tf.linalg.matvec(transition_probs[left],  partials[left])
                right_p = tf.linalg.matvec(transition_probs[right], partials[right])
                partial = left_p * right_p
                scale   = tf.maximum(tf.reduce_sum(partial),
                                     tf.constant(1e-300, dtype=tf.float64))
                partials[node] = partial / scale
                log_scale      = log_scale + tf.math.log(scale)
            root_like = tf.maximum(
                tf.tensordot(frequencies, partials[root], axes=1),
                tf.constant(1e-300, dtype=tf.float64),
            )
            log_likelihood = tf.math.log(root_like) + log_scale
        grad = tape.gradient(log_likelihood, p)
        return log_likelihood, tf.linalg.global_norm([grad])

    for _ in range(warmup):
        value_and_grad(params0)
    times: list[float] = []
    value = grad_norm = math.nan
    for _ in range(repeats):
        t0 = time.perf_counter()
        v, g = value_and_grad(params0)
        value     = float(v.numpy())
        grad_norm = float(g.numpy())
        times.append(time.perf_counter() - t0)

    n_params = state_count * (state_count - 1)
    out = summarize(times)
    out.update({
        "backend":        "treeflow",
        "library":        f"treeflow {getattr(treeflow, '__version__', '?')} / tensorflow {tf.__version__}",
        "q_regime":       regime,
        "tip_count":      tree.tip_count,
        "state_count":    state_count,
        "parameters":     n_params,
        "log_likelihood": value,
        "gradient_norm":  grad_norm,
    })
    return out


# CSV helpers

FIELDNAMES = [
    "backend", "library", "q_regime",
    "tip_count", "state_count", "parameters",
    "mean_seconds", "median_seconds", "min_seconds", "max_seconds", "sd_seconds",
    "log_likelihood", "gradient_norm",
]


def already_done(output: Path, backend: str, regime: str,
                 tip_count: int, state_count: int) -> bool:
    """Return True if this exact (backend, regime, N, K) row is in the CSV."""
    if not output.exists():
        return False
    with output.open(newline="") as f:
        for row in csv.DictReader(f):
            if (row.get("backend")     == backend
                    and row.get("q_regime")  == regime
                    and row.get("tip_count") == str(tip_count)
                    and row.get("state_count") == str(state_count)):
                return True
    return False


def append_row(output: Path, row: dict[str, object]) -> None:
    write_header = not output.exists()
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("a", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=FIELDNAMES)
        if write_header:
            writer.writeheader()
        writer.writerow({k: row[k] for k in FIELDNAMES})


def _q_to_log_offdiag_params(Q_norm: np.ndarray) -> np.ndarray:
    """Return log off-diagonal entries in row-major order."""
    mask = ~np.eye(Q_norm.shape[0], dtype=bool)
    return np.log(Q_norm[mask]).astype(np.float64)


# Main

def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--tips",    type=int, required=True,
                        help="Number of leaf nodes (N)")
    parser.add_argument("--states",  type=int, required=True,
                        help="Number of CTMC states (K)")
    parser.add_argument("--regime",  choices=["reversible", "nonreversible"], required=True,
                        help="Q-matrix eigenvalue regime")
    parser.add_argument("--backend", choices=["torchtree", "phylograd", "treeflow"], required=True)
    parser.add_argument("--warmup",  type=int, default=200)
    parser.add_argument("--repeats", type=int, default=200)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--seed",    type=int, default=20260508)
    parser.add_argument("--progress", action="store_true",
                        help="Print per-iteration progress for supported backends")
    parser.add_argument("--output",  type=Path,
                        default=Path(__file__).parent / "gradient_benchmarks_by_N.csv")
    parser.add_argument("--skip-if-done", action="store_true",
                        help="Skip if this (backend, regime, N, K) row already exists in output CSV")
    args = parser.parse_args()

    # Guard: phylograd only works with reversible regime
    if args.backend == "phylograd" and args.regime != "reversible":
        print(f"[skip] phylograd requires reversible regime; got '{args.regime}'")
        sys.exit(0)

    if args.backend == "torchtree":
        backend_tag = f"torchtree-{args.regime}"
    elif args.backend == "phylograd":
        backend_tag = "phylograd-reversible"
    else:
        backend_tag = "treeflow"

    if args.skip_if_done and already_done(
            args.output, backend_tag, args.regime, args.tips, args.states):
        print(f"[skip] already done: {backend_tag}  N={args.tips}  K={args.states}")
        sys.exit(0)

    print(f"[run]  backend={args.backend}  regime={args.regime}  "
          f"N={args.tips}  K={args.states}  "
          f"warmup={args.warmup}  repeats={args.repeats}")

    tree      = make_balanced_random_tree(args.tips, args.seed)
    tip_states = make_tip_states(args.tips, args.states, args.seed)
    params    = _raw_params(args.states, args.seed)

    if args.regime == "reversible":
        Q_norm = make_reversible_q(params, args.states)
    else:
        Q_norm = make_nonreversible_q(params, args.states)

    print(f"       eigenvalues: {q_eigenvalue_summary(Q_norm)}")

    if args.backend == "torchtree":
        result = run_torchtree(
            tree, tip_states, Q_norm, args.states, args.regime,
            args.warmup, args.repeats, args.threads, args.progress,
        )
    elif args.backend == "phylograd":
        result = run_phylograd(
            tree, tip_states, Q_norm, args.states,
            args.warmup, args.repeats, args.threads,
        )
    else:
        result = run_treeflow(
            tree, tip_states, Q_norm, args.states, args.regime,
            args.warmup, args.repeats, args.threads,
        )

    append_row(args.output, result)
    median_ms = result["median_seconds"] * 1000
    print(f"       median = {median_ms:.3f} ms; saved to {args.output}")


if __name__ == "__main__":
    main()
