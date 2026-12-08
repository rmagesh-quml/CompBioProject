"""Person C experiments: the coverage grid for the runner, and its figure from the CSV.

Nothing here runs the pipeline. COVERAGE_GRID is a list of dicts for the
runner; the ``plot`` subcommand reads the runner's results.csv. Plot styling
is shared with person_a.py so all the figures match.

Usage:
    python -m experiments.person_c plot --csv results.csv --outdir figures
"""

import argparse
import os
import sys
from collections import defaultdict

from experiments.dataset import COVERAGES, READ_LEN, dataset_row
# Reuse A's helpers so every figure has the same fonts, colors and axes.
from experiments.person_a import _GRID, _TEXT, _mean, _num, _pyplot, _style, read_rows

K = 31

# One instructor read set per coverage, error-free and unfiltered, so coverage
# is the only thing that changes. The dataset's coverage sets are nested.
COVERAGE_GRID = [dataset_row("normal", c, 0.0, experiment="coverage", k=K, min_count=1,
                             canonical=True)
                 for c in COVERAGES]

_BLUE, _ORANGE = "#257de0", "#f47230"  # same palette slots as person_a.py


def kmer_coverage(coverage, read_len=READ_LEN, k=K) -> float:
    """C_k = C * (L - k + 1) / L: the coverage the de Bruijn graph actually sees."""
    return coverage * (read_len - k + 1) / read_len


def coverage_table(rows) -> list:
    """n_contigs, n50 and pct_recovered per coverage, sorted by coverage.

    Values are means if a coverage has more than one row.
    """
    groups = defaultdict(list)
    for row in rows:
        if row.get("experiment") != "coverage":
            continue
        c = _num(row.get("coverage"))
        if c is not None:
            groups[c].append(row)
    table = []
    for c, grp in sorted(groups.items()):
        entry = dict(coverage=c, n_runs=len(grp),
                     k=int(_num(grp[0].get("k")) or K),
                     read_len=int(_num(grp[0].get("read_len")) or READ_LEN))
        for col in ("n_contigs", "n50", "pct_recovered"):
            entry[col] = _mean(_num(r.get(col)) for r in grp)
        entry["kmer_cov"] = kmer_coverage(c, entry["read_len"], entry["k"])
        table.append(entry)
    return table


def plot_coverage(rows, outdir):
    """Contigs (left axis) and % recovered (right axis) vs. coverage. Returns the PNG path or None."""
    table = [t for t in coverage_table(rows) if t["n_contigs"] is not None]
    if not table:
        print("no coverage rows; skipping coverage.png")
        return None

    plt = _pyplot()
    xs = [t["coverage"] for t in table]
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.plot(xs, [t["n_contigs"] for t in table], color=_BLUE, linewidth=2, marker="o",
            markersize=8, markeredgecolor="white", markeredgewidth=1.5, label="contigs")
    ax.set_xscale("log", base=2)  # 5, 10, 20, 40 come out evenly spaced
    ax.set_xticks(xs, [f"{x:g}x" for x in xs])
    ax.minorticks_off()
    ax.set_xlabel("Sequencing coverage", color=_TEXT)
    ax.set_ylabel("Number of contigs", color=_BLUE)
    ax.yaxis.get_major_locator().set_params(integer=True)  # no "2.5 contigs" ticks
    _style(ax)

    ax2 = ax.twinx()
    ax2.plot(xs, [t["pct_recovered"] for t in table], color=_ORANGE, linewidth=2,
             linestyle="--", marker="s", markersize=8, markeredgecolor="white",
             markeredgewidth=1.5, label="% recovered")
    ax2.set_ylabel("% of reference recovered", color=_ORANGE)
    # Don't let matplotlib zoom in to e.g. 99.0-99.9, which makes tiny changes look huge.
    lowest = min(t["pct_recovered"] for t in table if t["pct_recovered"] is not None)
    ax2.set_ylim(min(90, int(lowest) - 1), 100.5)
    for side in ("top", "left"):
        ax2.spines[side].set_visible(False)
    ax2.spines["right"].set_color(_GRID)
    ax2.tick_params(colors=_TEXT, labelsize=9)

    lines = ax.get_lines() + ax2.get_lines()
    ax.legend(lines, [ln.get_label() for ln in lines], frameon=False,
              labelcolor=_TEXT, fontsize=9, loc="center right")
    ax.set_title(f"Contigs and recovery vs. coverage (k={table[0]['k']})", color=_TEXT, fontsize=11)
    fig.tight_layout()
    os.makedirs(outdir, exist_ok=True)
    path = os.path.join(outdir, "coverage.png")
    fig.savefig(path, dpi=200)
    plt.close(fig)
    return path


def _print_coverage_table(table):
    if not table:
        print("coverage table: no coverage rows in CSV")
        return
    print(f"{'cov':>5}{'k-mer cov':>11}{'runs':>6}{'contigs':>10}{'N50':>10}{'% recov':>10}")
    for t in table:
        cells = [f"{t[c]:.1f}" if t[c] is not None else "-"
                 for c in ("n_contigs", "n50", "pct_recovered")]
        print(f"{t['coverage']:>5g}{t['kmer_cov']:>11.1f}{t['n_runs']:>6}"
              + "".join(f"{c:>10}" for c in cells))


def main(argv=None):
    parser = argparse.ArgumentParser(prog="python -m experiments.person_c")
    sub = parser.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("plot", help="draw the coverage figure from the runner's results.csv")
    p.add_argument("--csv", default="results.csv")
    p.add_argument("--outdir", default="figures")
    args = parser.parse_args(argv)

    if not os.path.exists(args.csv):
        sys.exit(f"{args.csv} not found. Run the experiment runner first "
                 f"(python -m experiments.runner); no figures were drawn.")
    rows = read_rows(args.csv)
    path = plot_coverage(rows, args.outdir)
    if path:
        print(f"wrote {path}")
    _print_coverage_table(coverage_table(rows))


if __name__ == "__main__":
    main()