"""Person A experiments: parameter grids for C's runner, and figures from its CSV.

Nothing here runs the pipeline. ERROR_GRID and REPEAT_GRID are lists of dicts
for C's runner; the ``plot`` subcommand reads the runner's results.csv.

Assumed results.csv columns (one row per run):
    experiment, region, error_rate, min_count, k, coverage, seed,
    n_contigs, total_len, longest, n50, pct_recovered

Usage:
    python -m experiments.person_a plot --csv results.csv --outdir figures
"""


import argparse
import csv
import os
import sys
from collections import defaultdict

from experiments.dataset import ERROR_RATES, REFS, dataset_row

K, COVERAGE = 31, 20

# Every row loads an instructor read set (data/reads/) instead of simulating.
# At a fixed coverage the dataset's error rates share the same read positions,
# so only the errors change between rows.
ERROR_GRID = [dataset_row("normal", COVERAGE, e, experiment="error_rate", k=K,
                          min_count=m, canonical=True)
              for e in ERROR_RATES for m in (1, 3)]

REGIONS = dict(REFS)  # "normal" and "repeat" -> instructor reference FASTAs

# The repeat-rich reference has an exact 700 bp repeat, longer than the 100 bp
# reads, so no k up to the read length can span it: raising k only resolves
# repeats SHORTER than k. Both k values should break at the repeat; comparing
# them shows that more k doesn't help here.
REPEAT_GRID = [dataset_row(r, COVERAGE, 0.0, experiment="repeat", ref=REGIONS[r], k=k,
                           min_count=1, canonical=True)
               for r in REGIONS for k in (31, 55)]

METRICS = {"n50": "N50 (bp)", "n_contigs": "Number of contigs",
           "pct_recovered": "% of reference recovered"}

# Categorical slots 1 and 2 of the validated reference palette (blue, orange).
_COLORS = {1: "#257de0", 3: "#f47230"}
_TEXT, _GRID = "#3d3d3d", "#e5e5e5"


def _num(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def _mean(values):
    vals = [v for v in values if v is not None]
    return sum(vals) / len(vals) if vals else None


def _pyplot():
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        sys.exit("matplotlib is required for plotting: pip install matplotlib")
    return plt


def _style(ax):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(_GRID)
    ax.tick_params(colors=_TEXT, labelsize=9)
    ax.grid(axis="y", color=_GRID, linewidth=0.8)
    ax.set_axisbelow(True)


def read_rows(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def error_rate_series(rows, metric):
    """{min_count: [(error_rate, mean metric over seeds), ...]} sorted by error rate."""
    groups = defaultdict(list)
    for row in rows:
        if row.get("experiment") != "error_rate":
            continue
        e, m = _num(row.get("error_rate")), _num(row.get("min_count"))
        if e is None or m is None:
            continue
        groups[(int(m), e)].append(_num(row.get(metric)))
    series = defaultdict(list)
    for (m, e), vals in sorted(groups.items()):
        avg = _mean(vals)
        if avg is not None:
            series[m].append((e, avg))
    return dict(series)


def plot_error_rate(rows, outdir, metric="n50"):
    """Metric vs. error rate, one line per min_count. Returns the PNG path or None."""
    if metric not in METRICS:
        raise ValueError(f"metric must be one of {sorted(METRICS)}")
    series = error_rate_series(rows, metric)
    if not series:
        print(f"no error_rate rows with '{metric}'; skipping error_rate_{metric}.png")
        return None

    plt = _pyplot()
    fig, ax = plt.subplots(figsize=(6, 4))
    styles = {1: dict(linestyle="--", marker="o", label="no filter (min_count=1)"),
              3: dict(linestyle="-", marker="s", label="filter (min_count=3)")}
    for m in sorted(series):
        xs = [e * 100 for e, _ in series[m]]
        ys = [v for _, v in series[m]]
        style = styles.get(m, dict(linestyle=":", marker="^", label=f"min_count={m}"))
        ax.plot(xs, ys, linewidth=2, markersize=8, color=_COLORS.get(m, "#00b894"),
                markeredgecolor="white", markeredgewidth=1.5, **style)
    ax.set_xlabel("Read error rate (%)", color=_TEXT)
    ax.set_ylabel(METRICS[metric], color=_TEXT)
    ax.set_title(f"{METRICS[metric]} vs. error rate (mean of seeds)", color=_TEXT, fontsize=11)
    _style(ax)
    ax.legend(frameon=False, labelcolor=_TEXT, fontsize=9)
    fig.tight_layout()
    os.makedirs(outdir, exist_ok=True)
    path = os.path.join(outdir, f"error_rate_{metric}.png")
    fig.savefig(path, dpi=200)
    plt.close(fig)
    return path


def repeat_table(rows):
    """Mean n_contigs, n50 and pct_recovered per (region, k), sorted by region then k."""
    groups = defaultdict(list)
    for row in rows:
        if row.get("experiment") != "repeat":
            continue
        k = _num(row.get("k"))
        if k is None:
            continue
        groups[(row.get("region", ""), int(k))].append(row)
    table = []
    for (region, k), grp in sorted(groups.items()):
        entry = dict(region=region, k=k, n_runs=len(grp))
        for col in ("n_contigs", "n50", "pct_recovered"):
            entry[col] = _mean(_num(r.get(col)) for r in grp)
        table.append(entry)
    return table


def plot_repeat(rows, outdir):
    """Three bar panels (Contigs, N50, % recovered), one bar per region/k."""
    table = repeat_table(rows)
    if not table:
        print("no repeat rows; skipping repeat_vs_normal.png")
        return None

    plt = _pyplot()
    labels = [f"{t['region']}\nk={t['k']}" for t in table]
    regions = sorted({t["region"] for t in table})
    palette = ["#257de0", "#f47230", "#00b894", "#f2a600"]
    colors = [palette[regions.index(t["region"]) % len(palette)] for t in table]

    fig, axes = plt.subplots(1, 3, figsize=(11, 3.8))
    panels = [("n_contigs", "Contigs"), ("n50", "N50 (bp)"), ("pct_recovered", "% recovered")]
    for ax, (col, title) in zip(axes, panels):
        vals = [t[col] if t[col] is not None else 0 for t in table]
        bars = ax.bar(range(len(table)), vals, color=colors, width=0.7,
                      edgecolor="white", linewidth=2)
        ax.bar_label(bars, labels=[f"{v:,.0f}" if v >= 100 else f"{v:.1f}" for v in vals],
                     fontsize=8, color=_TEXT, padding=2)
        ax.set_xticks(range(len(table)), labels)
        ax.set_title(title, color=_TEXT, fontsize=11)
        _style(ax)
    fig.suptitle("Repeat region vs. normal region (mean of seeds)", color=_TEXT, fontsize=12)
    fig.tight_layout()
    os.makedirs(outdir, exist_ok=True)
    path = os.path.join(outdir, "repeat_vs_normal.png")
    fig.savefig(path, dpi=200)
    plt.close(fig)
    return path


def _print_repeat_table(table):
    if not table:
        print("repeat table: no repeat rows in CSV")
        return
    print(f"{'region':<10}{'k':>4}{'runs':>6}{'contigs':>10}{'N50':>10}{'% recov':>10}")
    for t in table:
        cells = [f"{t[c]:.1f}" if t[c] is not None else "-"
                 for c in ("n_contigs", "n50", "pct_recovered")]
        print(f"{t['region']:<10}{t['k']:>4}{t['n_runs']:>6}" + "".join(f"{c:>10}" for c in cells))


def main(argv=None):
    parser = argparse.ArgumentParser(prog="python -m experiments.person_a")
    sub = parser.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("plot", help="draw figures from the runner's results.csv")
    p.add_argument("--csv", default="results.csv")
    p.add_argument("--outdir", default="figures")
    args = parser.parse_args(argv)

    if not os.path.exists(args.csv):
        sys.exit(f"{args.csv} not found. Run C's experiment runner first "
                 f"(it writes results.csv); no figures were drawn.")
    rows = read_rows(args.csv)
    # n50 is the main metric; % recovered is k-mer based and stays near 100%
    # even when the assembly fragments (see PERSON_A_NOTES.md).
    for metric in ("n50", "n_contigs", "pct_recovered"):
        path = plot_error_rate(rows, args.outdir, metric)
        if path:
            print(f"wrote {path}")
    path = plot_repeat(rows, args.outdir)
    if path:
        print(f"wrote {path}")
    _print_repeat_table(repeat_table(rows))


if __name__ == "__main__":
    main()
