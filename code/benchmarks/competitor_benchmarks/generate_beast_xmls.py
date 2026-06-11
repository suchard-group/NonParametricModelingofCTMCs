#!/usr/bin/env python3
"""Generate BEAST XML benchmark files.

Reproduces the exact same tree, tip states, and Q matrix used in the Python
benchmarks (benchmark_single_run.py, seed=20260508) and wraps them in BEAST XML
files that exercise the exact or approximate CTMC rate-gradient operators via
benchmarkGradient.

For the exact spectral variant, one XML is written per (N, K, regime):
  timingGradientBenchmarkN{N}K{K}{Rev|NonRev}.xml

The approximate variant adds a suffix:
  timingGradientBenchmarkN{N}K{K}{Rev|NonRev}_spectralStandardApprox.xml

Usage:
    python3 generate_beast_xmls.py [--out-dir <path>]
"""

from __future__ import annotations

import argparse
import math
import string
import textwrap
from dataclasses import dataclass
from pathlib import Path
from typing import Sequence

import numpy as np


# Tree helpers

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
    child_map = {tree.tip_count + i: ch for i, ch in enumerate(tree.children)}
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


# Q-matrix construction

def _raw_params(state_count: int, seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed + state_count)
    return rng.normal(loc=-2.0, scale=0.25,
                      size=state_count * (state_count - 1)).astype(np.float64)


def make_nonreversible_logratesvec(params: np.ndarray, K: int) -> np.ndarray:
    """Return K*(K-1) log-rates in row-major off-diagonal order (BEAST convention).

    logRates[k] = params[k] because params is already the log of the off-diagonal
    Q entries before normalization, laid out in the same row-major order that
    BEAST's logRateSubstitutionModel expects.
    """
    return params.copy()


def make_reversible_logratesvec(params: np.ndarray, K: int) -> np.ndarray:
    """Return K*(K-1) log-rates for a symmetric Q in row-major off-diagonal order.

    For the reversible (symmetric) regime, make_reversible_q uses only the first
    K*(K-1)/2 params (upper triangle), mirroring them to the lower triangle.
    Here we expand that back to the full K*(K-1) vector expected by BEAST's
    logRateSubstitutionModel, setting logRate[i,j] = logRate[j,i] = params[m]
    where m is the upper-triangle index for (min(i,j), max(i,j)).
    """
    upper_rows, upper_cols = np.triu_indices(K, k=1)
    upper_to_m = {}
    for m, (r, c) in enumerate(zip(upper_rows.tolist(), upper_cols.tolist())):
        upper_to_m[(r, c)] = m

    log_rates = np.empty(K * (K - 1), dtype=np.float64)
    idx = 0
    for i in range(K):
        for j in range(K):
            if i == j:
                continue
            r, c = (i, j) if i < j else (j, i)
            log_rates[idx] = params[upper_to_m[(r, c)]]
            idx += 1
    return log_rates


# XML emission

_XML_HEADER = """\
<?xml version="1.0" encoding="utf-8"?>
<!--
    BEAST benchmark XML: N={N} tips, K={K} states, {regime_label} Q.
    Tree and parameters match the Python benchmark in
    code/benchmarks/competitor_benchmarks/benchmark_single_run.py
    (seed={seed}).

    Parametrization: logRateSubstitutionModel with normalize="true",
    scaleRatesByFrequencies="false", uniform root frequencies (1/{K}).
    logRates are the {n_params} unconstrained log off-diagonal rate parameters
    in row-major order.  For the reversible regime, logRate[i,j] = logRate[j,i].
-->
<beast>
"""

_TAXA_BLOCK = """\
    <taxa id="taxa">
{taxon_lines}
    </taxa>
"""

_DATATYPE_BLOCK = """\
    <generalDataType id="loc.dataType">
{state_lines}
    </generalDataType>
"""

_PATTERNS_BLOCK = """\
    <attributePatterns id="loc.pattern" attribute="loc">
        <taxa idref="taxa"/>
        <generalDataType idref="loc.dataType"/>
    </attributePatterns>
"""

_TREE_BLOCK = """\
    <newick id="startingTree" usingHeights="false" usingDates="false">
        {newick}
    </newick>

    <treeModel id="treeModel" fixHeights="true">
        <tree idref="startingTree"/>
        <rootHeight>
            <parameter id="treeModel.rootHeight"/>
        </rootHeight>
        <nodeHeights internalNodes="true">
            <parameter id="treeModel.internalNodeHeights"/>
        </nodeHeights>
        <nodeHeights internalNodes="true" rootNode="true">
            <parameter id="treeModel.allInternalNodeHeights"/>
        </nodeHeights>
    </treeModel>
"""

_MODEL_BLOCK = """\
    <strictClockBranchRates id="loc.branchRates">
        <rate>
            <parameter id="loc.clock.rate" value="1.0" lower="0.0"/>
        </rate>
    </strictClockBranchRates>

    <logRateSubstitutionModel id="loc.model" normalize="true" scaleRatesByFrequencies="false">
        <generalDataType idref="loc.dataType"/>
        <rootFrequencies>
            <frequencyModel id="loc.frequencyModel" normalize="true">
                <generalDataType idref="loc.dataType"/>
                <frequencies>
                    <parameter id="loc.frequencies" dimension="{K}"
                               value="{freq_str}"/>
                </frequencies>
            </frequencyModel>
        </rootFrequencies>
        <logRates>
            <parameter id="loc.logRates" dimension="{n_params}"
                       value="{logratesStr}"/>
        </logRates>
    </logRateSubstitutionModel>

    <siteModel id="loc.siteModel">
        <substitutionModel>
            <logRateSubstitutionModel idref="loc.model"/>
        </substitutionModel>
    </siteModel>
"""

_LIKELIHOOD_BLOCK = """\
    <treeDataLikelihood id="treeLikelihood" useAmbiguities="true"
                        usePreOrder="true" branchInfinitesimalDerivative="true"
                        phyloGeoFast="true" phyloGeoFastRepresentation="spectralRotated"
                        scalingScheme="never" delayScaling="false">
        <patterns idref="loc.pattern"/>
        <treeModel idref="treeModel"/>
        <siteModel idref="loc.siteModel"/>
        <strictClockBranchRates idref="loc.branchRates"/>
    </treeDataLikelihood>

    <exactLogCtmcRateGradient id="spectralExactGradient" traitName="loc">
        <treeDataLikelihood idref="treeLikelihood"/>
        <logRateSubstitutionModel idref="loc.model"/>
    </exactLogCtmcRateGradient>
"""

_REPORT_BLOCK = """\
    <report>
        <benchmarkGradient warmup="{warmup}" iterations="{iterations}" dirty="true">
            <exactLogCtmcRateGradient idref="spectralExactGradient"/>
            <treeDataLikelihood idref="treeLikelihood"/>
        </benchmarkGradient>
    </report>
"""

_LIKELIHOOD_BLOCK_SPECTRAL_STANDARD_APPROX = """\
    <treeDataLikelihood id="treeLikelihood" useAmbiguities="true"
                        usePreOrder="true" branchInfinitesimalDerivative="true"
                        phyloGeoFast="true" phyloGeoFastRepresentation="spectralStandard"
                        scalingScheme="never" delayScaling="false">
        <patterns idref="loc.pattern"/>
        <treeModel idref="treeModel"/>
        <siteModel idref="loc.siteModel"/>
        <strictClockBranchRates idref="loc.branchRates"/>
    </treeDataLikelihood>

    <approximateLogCtmcRateGradient id="spectralApproxGradient" traitName="loc" mode="approximate">
        <treeDataLikelihood idref="treeLikelihood"/>
        <logRateSubstitutionModel idref="loc.model"/>
    </approximateLogCtmcRateGradient>
"""

_REPORT_BLOCK_APPROX = """\
    <report>
        <benchmarkGradient warmup="{warmup}" iterations="{iterations}" dirty="true">
            <approximateLogCtmcRateGradient idref="spectralApproxGradient"/>
            <treeDataLikelihood idref="treeLikelihood"/>
        </benchmarkGradient>
    </report>
"""

_XML_FOOTER = "</beast>\n"


def _wrap_values(values: np.ndarray, per_line: int = 8, indent: int = 36) -> str:
    """Format a float array as a multi-line string for XML value attributes."""
    tokens = [f"{v:.7g}" for v in values]
    lines = [" ".join(tokens[i:i+per_line]) for i in range(0, len(tokens), per_line)]
    pad = " " * indent
    return ("\n" + pad).join(lines)


def generate_xml(
    N: int,
    K: int,
    regime: str,
    seed: int,
    warmup: int = 200,
    iterations: int = 200,
    variant: str = "spectral",
) -> str:
    codes = general_state_codes(K)
    tip_states = make_tip_states(N, K, seed)
    params = _raw_params(K, seed)

    if regime == "reversible":
        log_rates = make_reversible_logratesvec(params, K)
        n_params = K * (K - 1)
        regime_label = "reversible (symmetric)"
    else:
        log_rates = make_nonreversible_logratesvec(params, K)
        n_params = K * (K - 1)
        regime_label = "non-reversible (asymmetric)"

    tree = make_balanced_random_tree(N, seed)
    newick = tree_to_newick(tree)

    freq_val = 1.0 / K
    freq_str = " ".join([f"{freq_val:.17g}"] * K)
    logratesStr = _wrap_values(log_rates)
    uniform_freq = f"{freq_val:.17g}"

    # Taxa block
    taxon_lines = "\n".join(
        f'        <taxon id="t{i}">\n'
        f'            <attr name="loc">{codes[int(tip_states[i])]}</attr>\n'
        f'        </taxon>'
        for i in range(N)
    )

    # Data type block
    state_lines = "\n".join(
        f'        <state code="{c}"/>' for c in codes
    )

    # Assemble
    xml = _XML_HEADER.format(
        N=N, K=K, regime_label=regime_label, seed=seed, n_params=n_params
    )
    xml += _TAXA_BLOCK.format(taxon_lines=taxon_lines)
    xml += _DATATYPE_BLOCK.format(state_lines=state_lines)
    xml += _PATTERNS_BLOCK
    xml += _TREE_BLOCK.format(newick=newick)
    xml += _MODEL_BLOCK.format(
        K=K,
        freq_str=freq_str,
        n_params=n_params,
        logratesStr=logratesStr,
    )
    if variant == "spectralStandardApprox":
        xml += _LIKELIHOOD_BLOCK_SPECTRAL_STANDARD_APPROX
        xml += _REPORT_BLOCK_APPROX.format(warmup=warmup, iterations=iterations)
    else:
        xml += _LIKELIHOOD_BLOCK
        xml += _REPORT_BLOCK.format(warmup=warmup, iterations=iterations)
    xml += _XML_FOOTER
    return xml


# Entry point

DEFAULT_OUT = (
    Path(__file__).resolve().parents[1]
    / "beast" / "generated_xml"
)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT,
                        help="Directory to write XML files into")
    parser.add_argument("--seed", type=int, default=20260508)
    parser.add_argument(
        "--tips", type=int, nargs="+", default=[100, 1000, 10000],
        help="Tip counts to generate",
    )
    parser.add_argument(
        "--states", type=int, nargs="+", default=[8, 16, 32, 64, 128, 256],
        help="State counts to generate",
    )
    parser.add_argument(
        "--regimes", nargs="+", choices=["reversible", "nonreversible"],
        default=None,
        help="Regimes to generate",
    )
    parser.add_argument(
        "--variant",
        choices=["spectral", "spectralStandardApprox"],
        default="spectral",
        help="XML variant to generate",
    )
    parser.add_argument("--warmup", type=int, default=200)
    parser.add_argument("--iterations", type=int, default=200)
    args = parser.parse_args()

    if args.regimes is None:
        args.regimes = ["reversible", "nonreversible"]

    args.out_dir.mkdir(parents=True, exist_ok=True)

    count = 0
    for N in args.tips:
        for K in args.states:
            for regime in args.regimes:
                suffix = "Rev" if regime == "reversible" else "NonRev"
                variant_suffix = {
                    "spectral": "",
                    "spectralStandardApprox": "_spectralStandardApprox",
                }[args.variant]
                fname = f"timingGradientBenchmarkN{N}K{K}{suffix}{variant_suffix}.xml"
                out_path = args.out_dir / fname

                print(f"  generating {fname} ...", end=" ", flush=True)
                xml = generate_xml(
                    N,
                    K,
                    regime,
                    seed=args.seed,
                    warmup=args.warmup,
                    iterations=args.iterations,
                    variant=args.variant,
                )
                out_path.write_text(xml, encoding="utf-8")
                print("done")
                count += 1

    print(f"\n{count} XMLs written to {args.out_dir}")


if __name__ == "__main__":
    main()
