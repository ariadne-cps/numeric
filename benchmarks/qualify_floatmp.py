#!/usr/bin/env python3
"""Local-only, cumulative FloatMP qualification using the existing CSV batteries.

Run from Numeric with Python 3. No downstream checkout, timed CI, formatting,
or modification of the caller's working tree. New worktrees remain available
for inspecting and reproducing any measured regression.
"""
import argparse
import csv
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import platform
import shutil
import statistics
import subprocess
import sys
import zipfile

REVISIONS = {
    "A": "b7613d28f660bf4acba76bb9ee6c259932ff03e1",  # pre-N1
    "B": "bea15fb434c9f40f4a473c616eeeffbab3cf0332",  # pre-N5b
    "C": "198fdf0a3f2d94d5275bf716b9e128dc7e5cfecd",  # N7a.1
}
# name, bits, iterations, samples, rows per precision (None for variable)
SUITES = (
    ("integration_workload", "53,64,65,128,256,257,512", 20000, 15, 25),
    ("import", "2,24,52,53,54,64,65,128,256,257,512", 2000, 11, None),
    ("integer_import", "2,24,32,53,63,64,65,128,256,257,512", 2000, 11, None),
    ("mixed_compare", "2,24,52,53,54,64,65,128,256,257,512", 2000, 11, None),
    ("exact_compare", "2,24,53,64,65,128,256,257,512", 2000, 11, 1040),
    ("mixed_arithmetic", "2,24,53,64,65,128,256,257,512", 2000, 11, None),
    ("lifecycle", "53,64,65,127,128,129,256,257,512,1024", 10000, 15, 443),
    ("trigonometric", "53,65,128,256,1024", 10, 7, 96),
)
WARMUPS = 2
STATS = ("median_ns", "mad_ns", "min_ns", "max_ns")
META = ("iterations", "samples", "warmups", "sizeof_float", "sizeof_bounds")


def command(args, cwd=None):
    return subprocess.check_output(args, cwd=cwd, text=True).strip()


def logged(args, path):
    with path.open("w", encoding="utf-8") as out:
        subprocess.run(args, stdout=out, stderr=subprocess.STDOUT, check=True)


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def read_rows(path, suite):
    name, bits, iterations, samples, count = suite
    widths = set(map(int, bits.split(",")))
    rows = {}
    previous = []
    with path.open(newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        fields = reader.fieldnames or []
        required = {"bits", "iterations", "samples", "warmups", *STATS}
        if len(set(fields)) != len(fields) or not required.issubset(fields):
            raise ValueError(f"{path}: invalid CSV header")
        dimensions = [x for x in fields if x not in STATS and x not in META]
        for row in reader:
            if None in row or any(v is None or v == "" for v in row.values()):
                raise ValueError(f"{path}: malformed row")
            if tuple(int(row[x]) for x in META[:3]) != (iterations, samples, WARMUPS):
                raise ValueError(f"{path}: wrong measurement parameters")
            median, mad, low, high = (float(row[x]) for x in STATS)
            if (not all(math.isfinite(x) for x in (median, mad, low, high))
                    or not 0 < low <= median <= high or mad < 0):
                raise ValueError(f"{path}: invalid statistics")
            # The pinned pre-fix exact-compare executable writes a generic
            # Rational control immediately after its three typed comparisons.
            # Recover its origin from that explicit sequence, not from a
            # duplicate ordinal or from timing values. Keep all measurements.
            if name == "exact_compare" and row["source"] == "rational_control":
                if (len(previous) != 3
                        or row["direction"] != "cmp_mp_first"
                        or [p["direction"] for p in previous] !=
                           ["cmp_mp_first", "cmp_exact_first", "lt_mp_first"]
                        or any(p["bits"] != row["bits"] or
                               p["input_class"] != row["input_class"]
                               for p in previous)
                        or len({p["source"] for p in previous}) != 1
                        or previous[0]["source"] not in
                           {"signed", "unsigned", "integer", "exact_double"}):
                    raise ValueError(f"{path}: ambiguous Rational control provenance")
                row["source"] = "rational_control_" + previous[0]["source"]
            previous = (previous + [row])[-3:]
            key = tuple((x, row[x]) for x in dimensions)
            if key in rows:
                raise ValueError(f"{path}: duplicate configuration {key}")
            rows[key] = row
    if not rows or {int(x["bits"]) for x in rows.values()} != widths:
        raise ValueError(f"{path}: incomplete precision set")
    if count is not None:
        expected = count * (len(widths) + (name == "integration_workload"))
        if len(rows) != expected:
            raise ValueError(f"{path}: expected {expected} rows, got {len(rows)}")
    if name == "integration_workload":
        for backend, width in [("dp", 53)] + [("mp", w) for w in widths]:
            if sum(x["backend"] == backend and int(x["bits"]) == width
                   for x in rows.values()) != count:
                raise ValueError(f"{path}: incomplete backend/precision group")
    elif count is not None:
        for width in widths:
            if sum(int(x["bits"]) == width for x in rows.values()) != count:
                raise ValueError(f"{path}: incomplete precision group")
    return rows


def compare(runs, left, right, suite, writer):
    order = list(runs[left][0])
    if any(list(run) != order for group in runs.values() for run in group):
        raise ValueError(f"{suite}: configuration mismatch")
    ratios = []
    wins = losses = 0
    for key in order:
        a = [float(run[key]["median_ns"]) for run in runs[left]]
        b = [float(run[key]["median_ns"]) for run in runs[right]]
        old, new = statistics.mean(a), statistics.mean(b)
        ratio = new / old
        win, loss = max(b) < min(a), min(b) > max(a)
        ratios.append(ratio)
        wins += win
        losses += loss
        writer.writerow((suite, left, right, json.dumps(dict(key)), *a, *b,
                         old, new, ratio, 1 / ratio, int(win), int(loss)))
    print(f"{suite} {right}/{left}: {len(ratios)} rows, "
          f"median time change {(statistics.median(ratios)-1)*100:+.2f}%, "
          f"strict wins/losses {wins}/{losses}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True,
                        help="Directory for worktrees, logs and results")
    parser.add_argument("--resume", action="store_true",
                        help="Reuse verified builds and completed suites; restart incomplete suites")
    parser.add_argument("--jobs", type=int, default=8)
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    root = Path(command(["git", "rev-parse", "--show-toplevel"]))
    out = args.output.resolve()
    # Do not place generated files in the caller's tracked working tree.
    if out == root or root in out.parents:
        parser.error("Choose an output directory outside the Numeric checkout")
    data = out / "measurements"
    trees = {k: out / k for k in REVISIONS}
    targets = ["benchmark_floatmp_" + suite[0] for suite in SUITES]
    completed = {}
    if args.resume:
        # The original identity is immutable evidence for the existing runs.
        identities = json.loads((data / "identity.json").read_text())
        if (identities["revisions"] != REVISIONS
                or identities["warmups"] != WARMUPS
                or [x[:4] for x in identities["suites"]] !=
                   [list(x[:4]) for x in SUITES]
                or identities["platform"] != platform.platform()
                or identities["machine"] != platform.machine()):
            raise RuntimeError("Resume identity or measurement settings differ")
        binaries = {}
        for key, tree in trees.items():
            if command(["git", "rev-parse", "HEAD"], tree) != REVISIONS[key]:
                raise RuntimeError(f"Unexpected checkout for {key}")
            if command(["git", "status", "--short"], tree) != identities["builds"][key]["git_status"]:
                raise RuntimeError(f"Worktree status changed: {key}")
            if any(digest(tree / "benchmarks" / p) != sha
                   for p, sha in identities["benchmark_sources"].items()):
                raise RuntimeError(f"Benchmark source changed: {key}")
            chosen = ["benchmark_floatmp_lifecycle"] if key == "B" else targets
            binaries[key] = {t: tree / "build-release" / "benchmarks" / t for t in chosen}
            for target, exe in binaries[key].items():
                if digest(exe) != identities["builds"][key]["executables"][target]:
                    raise RuntimeError(f"Executable changed: {exe}")
        # A reported suite must also have every raw run and a matching
        # complete report. A partially reported suite is not a checkpoint.
        reported = Counter()
        report_path = data / "per_class.csv"
        if report_path.exists():
            with report_path.open(newline="", encoding="utf-8") as report:
                for row in csv.DictReader(report):
                    reported[(row["suite"], row["old_variant"], row["new_variant"])] += 1
        for suite in SUITES:
            name = suite[0]
            count = reported[(name, "A", "C")]
            if not count:
                continue
            order = "ABCCBA" if name == "lifecycle" else "ACCA"
            runs = {k: [] for k in dict.fromkeys(order)}
            try:
                for key in order:
                    index = len(runs[key]) + 1
                    runs[key].append(read_rows(data / f"{name}_{key}_{index}.csv", suite))
            except (OSError, ValueError):
                continue
            keys = list(runs["A"][0])
            if (count != len(keys)
                    or any(list(run) != keys for group in runs.values() for run in group)
                    or (name == "lifecycle" and reported[(name, "B", "C")] != len(keys))):
                continue
            completed[name] = runs
        print(f"Verified existing builds; reusing {len(completed)} completed suites", flush=True)
    else:
        out.mkdir(parents=True, exist_ok=False)
        data.mkdir()
        for key, sha in REVISIONS.items():
            subprocess.run(["git", "-C", str(root), "worktree", "add",
                            "--detach", str(trees[key]), sha], check=True)
            if command(["git", "rev-parse", "HEAD"], trees[key]) != sha:
                raise RuntimeError(f"Unexpected checkout for {key}")
        # Identical benchmark translation units and registration for all
        # comparisons. Only the detached baseline benchmark files are overlaid.
        source = trees["C"] / "benchmarks"
        files = sorted([*source.glob("*.cpp"), *source.glob("*.hpp"),
                        source / "CMakeLists.txt"])
        for key in ("A", "B"):
            for path in files:
                shutil.copyfile(path, trees[key] / "benchmarks" / path.name)
        source_hashes = {p.name: digest(p) for p in files}
        for tree in trees.values():
            if any(digest(tree / "benchmarks" / p) != sha
                   for p, sha in source_hashes.items()):
                raise RuntimeError("Benchmark source mismatch")
        identities = {"platform": platform.platform(), "machine": platform.machine(),
                      "python": sys.version, "benchmark_sources": source_hashes,
                      "revisions": REVISIONS, "warmups": WARMUPS, "suites": SUITES,
                      "builds": {}}
        binaries = {}
        for key, tree in trees.items():
            build = tree / "build-release"
            chosen = ["benchmark_floatmp_lifecycle"] if key == "B" else targets
            logged(["cmake", "-S", str(tree), "-B", str(build),
                    "-DCMAKE_BUILD_TYPE=Release", "-DBUILD_PYTHON_BINDINGS=OFF"],
                   out / f"configure_{key}.log")
            logged(["cmake", "--build", str(build), "--target", *chosen,
                    "--parallel", str(args.jobs)], out / f"build_{key}.log")
            cache = (build / "CMakeCache.txt").read_text().splitlines()
            settings = {line.split(":", 1)[0]: line.split("=", 1)[1]
                        for line in cache if "=" in line and ":" in line
                        and line.split(":", 1)[0] in {
                            "CMAKE_CXX_COMPILER", "CMAKE_CXX_FLAGS",
                            "CMAKE_CXX_FLAGS_RELEASE", "CMAKE_BUILD_TYPE",
                            "CMAKE_OSX_ARCHITECTURES", "CMAKE_GENERATOR"}}
            compiler = settings.get("CMAKE_CXX_COMPILER")
            if not compiler or settings.get("CMAKE_BUILD_TYPE") != "Release":
                raise RuntimeError(f"Unverified Release configuration for {key}")
            binaries[key] = {t: build / "benchmarks" / t for t in chosen}
            identities["builds"][key] = {
                "settings": settings, "compiler_version": command([compiler, "--version"]),
                "executables": {t: digest(p) for t, p in binaries[key].items()},
                "git_status": command(["git", "status", "--short"], tree),
            }
        for key in ("B", "C"):
            for field in ("settings", "compiler_version"):
                if identities["builds"][key][field] != identities["builds"]["A"][field]:
                    raise RuntimeError(f"Build configuration differs: A and {key} ({field})")
        (data / "identity.json").write_text(json.dumps(identities, indent=2) + "\n")
    with (data / "per_class.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(("suite", "old_variant", "new_variant", "dimensions",
                         "old_1_ns", "old_2_ns", "new_1_ns", "new_2_ns",
                         "old_ns", "new_ns", "time_ratio", "speedup",
                         "strict_win", "strict_loss"))
        for suite in SUITES:
            name, bits, iterations, samples, _ = suite
            target = "benchmark_floatmp_" + name
            order = "ABCCBA" if name == "lifecycle" else "ACCA"
            if name in completed:
                print(f"Reusing {name}", flush=True)
                runs = completed[name]
                compare(runs, "A", "C", name, writer)
                if name == "lifecycle":
                    compare(runs, "B", "C", name, writer)
                f.flush()
                continue
            if args.resume:
                # Preserve interrupted measurements but restart the entire
                # suite, keeping the new alternating sequence contiguous.
                partial = [p for p in data.iterdir()
                           if any(p.name.startswith(f"{name}_{key}_")
                                  for key in dict.fromkeys(order))]
                if partial:
                    attempt = 1
                    archive = out / "interrupted" / f"{name}_{attempt}"
                    while archive.exists():
                        attempt += 1
                        archive = out / "interrupted" / f"{name}_{attempt}"
                    archive.mkdir(parents=True)
                    for path in partial:
                        shutil.move(str(path), str(archive / path.name))
            runs = {k: [] for k in dict.fromkeys(order)}
            for key in order:
                index = len(runs[key]) + 1
                exe = binaries[key][target]
                if digest(exe) != identities["builds"][key]["executables"][target]:
                    raise RuntimeError(f"Executable changed: {exe}")
                stem = f"{name}_{key}_{index}"
                path = data / (stem + ".csv")
                print(f"Running {stem}", flush=True)
                with path.open("w", encoding="utf-8") as stdout, (
                        data / (stem + ".stderr.log")).open("w", encoding="utf-8") as stderr:
                    subprocess.run([str(exe), "--bits", bits, "--iterations",
                                    str(iterations), "--samples", str(samples),
                                    "--warmups", str(WARMUPS)], stdout=stdout,
                                   stderr=stderr, check=True)
                runs[key].append(read_rows(path, suite))
            compare(runs, "A", "C", name, writer)
            if name == "lifecycle":
                compare(runs, "B", "C", name, writer)
            f.flush()
    with zipfile.ZipFile(out / "n7b_results.zip", "w", zipfile.ZIP_DEFLATED) as archive:
        for path in sorted(data.iterdir()):
            archive.write(path, path.name)
    print(f"Results: {out / 'n7b_results.zip'}", flush=True)


if __name__ == "__main__":
    main()
