"""Experiment runner: reads -> unitigs -> evaluation, one results.csv row per run.

Pipeline for each grid row:

    simulate (or load) reads -> count_kmers -> filter_counts
        -> both_strands (canonical mode) -> compact_unitigs -> evaluate

No graph object is needed: ``compact_unitigs`` builds its own adjacency from
the k-mer dict. Each row is written as soon as it finishes, and rows already in
the CSV (same parameters and same simulator) are skipped, so a crash or Ctrl-C
only loses the run in progress.

Grid rows are dicts; missing keys come from DEFAULTS. A row may also give
``ref`` (reference path, else REFS[region]) or ``reads`` (an instructor read
set, in which case nothing is simulated).

Usage:
    python -m experiments.runner --quick                  # synthetic refs and simulated reads
    python -m experiments.runner                          # every grid, real data -> results.csv
    python -m experiments.runner -e coverage error_rate   # some grids only
    python -m experiments.runner --ref normal=data/ref.fa --ref repeat=data/rep.fa
"""

import argparse
import csv
import importlib.util
import os
import random
import sys
import time

from assembler.evaluate import evaluate
from assembler.io import read_reads, read_reference
from assembler.kmers import both_strands, count_kmers, filter_counts
from assembler.unitigs import compact_unitigs
from experiments import dataset, person_a, person_c

# Use B's simulator once it is in the repo; until then, the stub.
if importlib.util.find_spec("assembler.simulate") is not None:
    from assembler.simulate import simulate_reads
    SIMULATOR = "sim"
else:
    from experiments.stub_simulate import simulate_reads
    SIMULATOR = "stub"

DEFAULTS = dict(experiment="adhoc", region="normal", k=31, coverage=20, read_len=100,
                error_rate=0.0, min_count=1, canonical=True, seed=1)

PARAM_COLS = ["experiment", "region", "k", "coverage", "read_len", "error_rate",
              "min_count", "canonical", "seed", "simulator"]
RESULT_COLS = ["n_reads", "n_contigs", "total_len", "longest", "n50", "l50",
               "pct_recovered", "pct_kmer_recovered", "n_unplaced", "unplaced_len", "seconds"]
COLUMNS = PARAM_COLS + RESULT_COLS

REFS = dict(dataset.REFS)  # region -> reference path; override with --ref

GRIDS = {"coverage": person_c.COVERAGE_GRID,
         "error_rate": person_a.ERROR_GRID,
         "repeat": person_a.REPEAT_GRID}
# TODO(B): add the k sweep, e.g. GRIDS["k"] = person_b.K_GRID

def quick_grid(grid) -> list:
    """The --quick version of ``grid``: seed 1 only, and no ``reads``/``ref``
    paths, so every row simulates from the synthetic references instead of
    loading instructor files that don't match them."""
    return [{k: v for k, v in row.items() if k not in ("reads", "ref")}
            for row in grid if row.get("seed", 1) == 1]

def synthetic_refs(length=5000, repeat_len=45, copies=4, seed=0) -> dict:
    """Stand-in references for --quick: ``{"normal": ..., "repeat": ...}``.

    "repeat" is random sequence with one ``repeat_len``-bp segment pasted in
    ``copies`` times. 45 bp sits between k=31 and k=55, so k=31 should break
    at the repeats and k=55 should resolve them.
    """
    rng = random.Random(seed)

    def rand(n):
        return "".join(rng.choice("ACGT") for _ in range(n))

    normal = rand(length)
    rep = rand(repeat_len)
    gap = (length - copies * repeat_len) // (copies + 1)
    repeat = "".join(rand(gap) + rep for _ in range(copies)) + rand(gap)
    return {"normal": normal, "repeat": repeat}


class RefCache:
    """Loads each reference file once. With ``synthetic``, ignores files entirely."""

    def __init__(self, refs, synthetic=None):
        self.refs, self.synthetic, self._cache = refs, synthetic or {}, {}

    def get(self, row) -> str:
        if self.synthetic:
            return self.synthetic[row["region"]]
        path = row.get("ref") or self.refs.get(row["region"])
        if not path:
            raise ValueError(f"no reference for region {row['region']!r}; pass --ref")
        if path not in self._cache:
            if not os.path.exists(path):
                raise FileNotFoundError(f"reference not found: {path} (pass --ref REGION=PATH)")
            self._cache[path] = read_reference(path)
        return self._cache[path]


def run_one(row, reference) -> dict:
    """Assemble one configuration and return its result columns."""
    t0 = time.perf_counter()
    k, canon = int(row["k"]), bool(row["canonical"])
    if row.get("reads"):
        reads = read_reads(row["reads"])
    else:
        reads = simulate_reads(reference, row["coverage"], int(row["read_len"]),
                               row["error_rate"], row["seed"], both_strands=canon)
    counts = filter_counts(count_kmers(reads, k, canonical=canon), int(row["min_count"]))
    edges = both_strands(counts) if canon else counts
    contigs = compact_unitigs(edges, dedupe_revcomp=canon)
    stats = evaluate(contigs, reference)
    stats["n_reads"] = len(reads)
    stats["seconds"] = round(time.perf_counter() - t0, 3)
    return stats


def _norm(value):
    """CSV cells come back as strings, so compare 0, 0.0 and "0.0" the same way."""
    s = str(value)
    if s in ("True", "False"):
        return s
    try:
        return format(float(s), "g")
    except ValueError:
        return s


def row_key(params) -> tuple:
    return tuple(_norm(params.get(c, "")) for c in PARAM_COLS)


def full_params(row) -> dict:
    """``row`` with DEFAULTS filled in and the simulator tag added."""
    params = {**DEFAULTS, **row}
    params["simulator"] = "instructor" if params.get("reads") else SIMULATOR
    return params


def existing_keys(path) -> set:
    if not os.path.exists(path) or os.path.getsize(path) == 0:
        return set()
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh)
        if reader.fieldnames != COLUMNS:
            sys.exit(f"{path} has different columns than this runner writes. "
                     f"Move or delete it, then rerun.")
        return {row_key(r) for r in reader}


def run_grid(grid, out_csv, refcache, verbose=True) -> tuple:
    """Run every row not already in ``out_csv``.

    Returns ``(n_run, n_skipped, failures)``. A failing row is reported and
    skipped; the rest of the grid still runs.
    """
    done = existing_keys(out_csv)
    new_file = not os.path.exists(out_csv) or os.path.getsize(out_csv) == 0
    n_run = n_skipped = 0
    failures = []
    with open(out_csv, "a", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=COLUMNS, extrasaction="ignore")
        if new_file:
            writer.writeheader()
        for i, row in enumerate(grid, start=1):
            params = full_params(row)
            key = row_key(params)
            if key in done:
                n_skipped += 1
                continue
            label = ", ".join(f"{c}={params[c]}" for c in PARAM_COLS[:-1])
            try:
                stats = run_one(params, refcache.get(params))
            except Exception as exc:
                failures.append((label, f"{type(exc).__name__}: {exc}"))
                if verbose:
                    print(f"[{i}/{len(grid)}] FAILED {label}: {exc}")
                continue
            writer.writerow({**params, **stats})
            fh.flush()  # so a crash mid-grid keeps every finished row
            done.add(key)
            n_run += 1
            if verbose:
                print(f"[{i}/{len(grid)}] {label} -> contigs={stats['n_contigs']} "
                      f"N50={stats['n50']} recovered={stats['pct_recovered']}% "
                      f"({stats['seconds']}s)")
    return n_run, n_skipped, failures


def main(argv=None):
    parser = argparse.ArgumentParser(prog="python -m experiments.runner")
    parser.add_argument("-e", "--experiments", nargs="+", choices=sorted(GRIDS),
                        default=sorted(GRIDS), help="which grids to run (default: all)")
    parser.add_argument("--out", help="CSV path (default results.csv, "
                                      "or results_quick.csv with --quick)")
    parser.add_argument("--ref", action="append", default=[], metavar="REGION=PATH",
                        help="reference FASTA for a region; repeatable")
    parser.add_argument("--quick", action="store_true",
                        help="synthetic 5 kb references and seed 1 only, for testing")
    args = parser.parse_args(argv)

    refs = dict(REFS)
    for item in args.ref:
        region, sep, path = item.partition("=")
        if not sep:
            parser.error(f"--ref expects REGION=PATH, got {item!r}")
        refs[region] = path

    grid = [row for name in args.experiments for row in GRIDS[name]]
    if args.quick:
        grid = quick_grid(grid)
        refcache = RefCache(refs, synthetic=synthetic_refs())
    else:
        refcache = RefCache(refs)
    out = args.out or ("results_quick.csv" if args.quick else "results.csv")

    if SIMULATOR == "stub" and any(not row.get("reads") for row in grid):
        print("NOTE: rows without a reads file are simulated with the stub simulator "
              "and tagged simulator=stub.\n")
    n_run, n_skipped, failures = run_grid(grid, out, refcache)
    print(f"\n{n_run} run, {n_skipped} already in {out}, {len(failures)} failed")
    for label, err in failures:
        print(f"  FAILED {label}\n    {err}")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())