#!/usr/bin/env python3
"""Compare identical FloatMP benchmark binaries in alternating process order."""
import argparse
import csv
import math
import os
from pathlib import Path
import re
import statistics
import subprocess

BITS = (53, 128, 256, 1024)
OPERATIONS = 62
ITERATIONS = 256
SAMPLES = 7
WARMUPS = 2
# Ariadne Logging prefixes multiline report rows with a middle dot.
# Accept the unadorned table too, without relaxing any row checks.
ROW = re.compile(
    r"^\s*(?:(?:\d+)?\||\u00b7)?\s*([a-z][a-z0-9_]*)\s+(\d+)\s+"
    r"(\d+(?:\.\d+)?)\s+(\d+(?:\.\d+)?)\s+(\d+)\s*$")


def parse_report(report):
    rows = {}
    for line in report.splitlines():
        match = ROW.fullmatch(line)
        if not match:
            continue
        operation, bits, median, mad, count = match.groups()
        key = (int(bits), operation)
        if key in rows or int(count) != SAMPLES:
            raise ValueError(f"duplicate or incomplete sample row: {line}")
        median, mad = float(median), float(mad)
        if not math.isfinite(median) or median <= 0 or not math.isfinite(mad) or mad < 0:
            raise ValueError(f"invalid timing: {line}")
        rows[key] = (median, mad)
    if set(bits for bits, _ in rows) != set(BITS) or any(
            sum(b == bits for b, _ in rows) != OPERATIONS for bits in BITS):
        raise ValueError(f"expected {OPERATIONS} rows at each of {BITS}; got {len(rows)} rows")
    if any({op for b, op in rows if b == bits} != {op for b, op in rows if b == BITS[0]}
           for bits in BITS):
        raise ValueError("operation sets differ across precisions")
    return rows


def run_pair(baseline, candidate, output):
    output.mkdir(parents=True, exist_ok=True)
    args = ["--iterations", str(ITERATIONS), "--samples", str(SAMPLES),
            "--bits", ",".join(map(str, BITS)), "--warmups", str(WARMUPS),
            "--summary", "median,mad,count", "--scheduler", "immediate",
            "--theme", "none"]
    runs = {"baseline": [], "candidate": []}
    for label, executable in [("baseline", baseline), ("candidate", candidate),
                              ("candidate", candidate), ("baseline", baseline)]:
        path = output / f"{label}-{len(runs[label]) + 1}.log"
        with path.open("w", encoding="utf-8") as log:
            subprocess.run([str(executable.resolve()), *args], stdout=log,
                           stderr=subprocess.STDOUT, check=True, timeout=900)
        raw = path.read_text(encoding="utf-8")
        try:
            runs[label].append(parse_report(raw))
        except ValueError:
            # Surface the actual report in the job log if its format changes.
            print(f"Cannot parse {path.name}; last 30 lines:", flush=True)
            print("\n".join(raw.splitlines()[-30:]), flush=True)
            raise
    keys = set(runs["baseline"][0])
    if any(set(run) != keys for group in runs.values() for run in group):
        raise ValueError("benchmark workloads differ")
    return runs


def report(runs, output):
    rows = []
    for bits, operation in sorted(runs["baseline"][0]):
        base = [run[bits, operation] for run in runs["baseline"]]
        current = [run[bits, operation] for run in runs["candidate"]]
        a, b = [v[0] for v in base], [v[0] for v in current]
        ratios = [b[i] / a[i] for i in range(2)]
        # A screening flag, not a significance test or an automatic failure.
        flagged = all(r > 1.20 and b[i] - a[i] > 50 and
                      b[i] - a[i] > 2 * max(base[i][1], current[i][1])
                      for i, r in enumerate(ratios))
        rows.append((bits, operation, a[0], base[0][1], b[0], current[0][1],
                     a[1], base[1][1], b[1], current[1][1],
                     statistics.median(a), statistics.median(b), *ratios, flagged))
    with (output / "comparison.tsv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(("bits", "operation", "baseline1_ns", "baseline1_mad_ns",
                         "candidate1_ns", "candidate1_mad_ns", "baseline2_ns",
                         "baseline2_mad_ns", "candidate2_ns", "candidate2_mad_ns",
                         "baseline_ns", "candidate_ns", "ratio1", "ratio2", "screen_flag"))
        writer.writerows(rows)
    lines = ["# FloatMP revision comparison", "",
             "Same-runner ABBA process order; 2 warmups, 7 samples, 256 operations per sample.",
             "Ratios are candidate/baseline (above 1 is slower). Sums are unweighted sums of medians, not application runtimes.", "",
             "| Bits | Baseline sum (ns) | Candidate sum (ns) | Ratio | Flags |",
             "|---:|---:|---:|---:|---:|"]
    notices = []
    for bits in BITS:
        group = [r for r in rows if r[0] == bits]
        a = sum(r[10] for r in group)
        b = sum(r[11] for r in group)
        flags = sum(r[14] for r in group)
        lines.append(f"| {bits} | {a:.3f} | {b:.3f} | {b/a:.4f} | {flags} |")
        notices.append(f"p={bits}: baseline={a:.3f} ns, candidate={b:.3f} ns, ratio={b/a:.4f}, flags={flags}")
    lines += ["", "## Repeated slowdown screening flags", "",
              "Both comparisons must exceed 20%, 50 ns and twice the larger within-run MAD. Review flags on an otherwise idle machine before declaring regressions.", "",
              "| Bits | Operation | Baseline (ns) | Candidate (ns) | Ratio 1 | Ratio 2 |",
              "|---:|---|---:|---:|---:|---:|"]
    for r in rows:
        if r[14]:
            lines.append(f"| {r[0]} | {r[1]} | {r[10]:.3f} | {r[11]:.3f} | {r[12]:.4f} | {r[13]:.4f} |")
            notices.append(f"flag p={r[0]} {r[1]}: {r[12]:.3f}x, {r[13]:.3f}x")
    lines += ["", "Ordinary shared workload only; extreme-exponent resource behavior and newly added mixed/large-degree paths are not timed separately.", ""]
    summary = "\n".join(lines)
    (output / "summary.md").write_text(summary, encoding="utf-8")
    print(summary)
    if os.environ.get("GITHUB_STEP_SUMMARY"):
        with open(os.environ["GITHUB_STEP_SUMMARY"], "a", encoding="utf-8") as handle:
            handle.write(summary)
        for notice in notices[:20]:
            print(f"::notice title=FloatMP performance::{notice}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    report(run_pair(args.baseline, args.candidate, args.output), args.output)


if __name__ == "__main__":
    main()
