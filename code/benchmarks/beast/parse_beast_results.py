#!/usr/bin/env python3
"""Parse BEAST benchmarkGradient output from beast_output.txt files.

Scans each task_*/beast_output.txt under --results-dir, extracts timing
statistics for each benchmarkGradient block, and writes a CSV.

Output columns:
  xml_name, N, K, regime, benchmark_type,
  mean_ms, sd_ms, min_ms, p50_ms, p95_ms, max_ms, iterations
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
from pathlib import Path


# Filename parser

_FNAME_RE = re.compile(
    r"timingGradientBenchmarkN(\d+)K(\d+)(Rev|NonRev)(_spectralStandardApprox)?\.xml"
)

_VARIANT_MAP = {
    "_spectralStandardApprox": "spectralStandardApprox",
    None: "spectral",
}


def parse_xml_name(xml_name: str) -> tuple[int, int, str, str]:
    m = _FNAME_RE.match(xml_name)
    if not m:
        raise ValueError(f"Cannot parse xml name: {xml_name}")
    N, K, rev_suffix = int(m.group(1)), int(m.group(2)), m.group(3)
    regime = "reversible" if rev_suffix == "Rev" else "nonreversible"
    variant = _VARIANT_MAP[m.group(4)]
    return N, K, regime, variant


# BEAST output parser

# Matches lines like:
#   mean = 0.011 ms   or   mean: 0.011 ms   or   Mean: 0.011 ms
_STAT_RE = re.compile(
    r"(?i)\b(mean|sd|stderr|min|max|p50|median|p95)\b\s*[=:]\s*([\d.eE+\-]+)\s*ms"
)

# Matches the benchmark header line, e.g.:
#   Benchmark Gradient: running 200 warmup ...
#   benchmarkGradient: count = 200 ...
#   Timing 200 iterations
_HEADER_RE = re.compile(
    r"(?i)GradientBenchmark\s*\(.*dirty\s*=\s*(false|true)"
)

# Matches dirty benchmark indicator
_DIRTY_RE = re.compile(r"(?i)dirty\s*=\s*true|dirty\s+benchmark|dirty")

# Matches iteration count: "count = 200" or "200 iterations"
_COUNT_RE = re.compile(r"(?:count\s*[=:]\s*|^|,\s*)(\d+)\s*(?:iterations?|evals?)?", re.IGNORECASE)


def parse_beast_output(text: str) -> list[dict]:
    """Extract one dict per benchmarkGradient block found in BEAST stdout."""
    results = []
    lines = text.splitlines()

    i = 0
    block_count = 0
    while i < len(lines):
        line = lines[i]
        if _HEADER_RE.search(line):
            block_count += 1
            is_dirty = bool(re.search(r"dirty\s*=\s*true", line, re.IGNORECASE))
            stats: dict[str, float] = {}
            iterations = None

            # Try to get iteration count from header line
            m = re.search(r"(\d+)\s*(?:iterations?|evals?)", line, re.IGNORECASE)
            if m:
                iterations = int(m.group(1))

            # Scan the next ~20 lines for stat values
            j = i + 1
            while j < min(i + 30, len(lines)):
                l = lines[j]
                if not l.strip():
                    j += 1
                    continue
                # Stop if we hit another benchmark block header
                if _HEADER_RE.search(l) and j > i + 2:
                    break

                for sm in _STAT_RE.finditer(l):
                    key = sm.group(1).lower()
                    val = float(sm.group(2))
                    # Normalise key names
                    if key in ("stderr",):
                        key = "sd"
                    if key in ("median",):
                        key = "p50"
                    stats[key] = val

                if iterations is None:
                    cm = re.search(r"(?:count|iterations)\s*[=:]\s*(\d+)", l, re.IGNORECASE)
                    if cm:
                        iterations = int(cm.group(1))
                j += 1

            if stats:
                results.append({
                    "benchmark_type": "dirty" if is_dirty else "clean",
                    "mean_ms":  stats.get("mean"),
                    "sd_ms":    stats.get("sd"),
                    "min_ms":   stats.get("min"),
                    "p50_ms":   stats.get("p50"),
                    "p95_ms":   stats.get("p95"),
                    "max_ms":   stats.get("max"),
                    "iterations": iterations,
                })
            i = j
        else:
            i += 1

    return results


# Main

def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--results-dir", required=True, type=Path,
                        help="Directory containing task_*/beast_output.txt files")
    parser.add_argument("--output", required=True, type=Path,
                        help="Output CSV path")
    args = parser.parse_args()

    task_dirs = sorted(args.results_dir.glob("task_*"))
    if not task_dirs:
        print(f"No task_* directories found under {args.results_dir}", file=sys.stderr)
        sys.exit(1)

    rows = []
    missing = 0
    parse_errors = 0

    for task_dir in task_dirs:
        log = task_dir / "task.log"
        output_file = task_dir / "beast_output.txt"

        if not output_file.exists():
            print(f"  MISSING: {task_dir.name}/beast_output.txt", file=sys.stderr)
            missing += 1
            continue

        # Get xml_name from task.log
        xml_name = None
        if log.exists():
            for line in log.read_text().splitlines():
                if line.startswith("XML:"):
                    xml_name = line.split(":", 1)[1].strip()
                    break
        if xml_name is None:
            # Fallback: infer from task dir index and tasks.tsv
            print(f"  WARNING: cannot find xml_name in {task_dir.name}/task.log", file=sys.stderr)
            parse_errors += 1
            continue

        try:
            N, K, regime, variant = parse_xml_name(xml_name)
        except ValueError as e:
            print(f"  WARNING: {e}", file=sys.stderr)
            parse_errors += 1
            continue

        text = output_file.read_text(errors="replace")
        blocks = parse_beast_output(text)

        if not blocks:
            print(f"  WARNING: no benchmarkGradient output found in {task_dir.name}", file=sys.stderr)
            parse_errors += 1
            continue

        for block in blocks:
            rows.append({
                "xml_name": xml_name,
                "N": N,
                "K": K,
                "regime": regime,
                "variant": variant,
                **block,
            })

    if not rows:
        print("No results parsed.", file=sys.stderr)
        sys.exit(1)

    fieldnames = [
        "xml_name", "N", "K", "regime", "variant", "benchmark_type",
        "mean_ms", "sd_ms", "min_ms", "p50_ms", "p95_ms", "max_ms", "iterations",
    ]
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    print(f"Wrote {len(rows)} rows from {len(task_dirs) - missing} tasks to {args.output}")
    if missing:
        print(f"  {missing} tasks had no output file")
    if parse_errors:
        print(f"  {parse_errors} tasks had parse issues")


if __name__ == "__main__":
    main()
