import csv

import pytest

from experiments import runner
from experiments.person_c import (
    COVERAGE_GRID,
    coverage_table,
    kmer_coverage,
    main,
    plot_coverage,
)


def fake_row(coverage, n_contigs, pct, n50=1000, experiment="coverage"):
    return dict(experiment=experiment, coverage=str(coverage), k="31", read_len="100",
                n_contigs=str(n_contigs), n50=str(n50), pct_recovered=str(pct))


ROWS = [fake_row(5, 12, 95.0), fake_row(5, 8, 97.0),  # two seeds at 5x
        fake_row(20, 1, 99.9),
        fake_row(10, 3, 99.0),
        fake_row(20, 999, 0.0, experiment="error_rate")]  # other experiment, ignored


def test_kmer_coverage_formula():
    assert kmer_coverage(10, read_len=100, k=31) == pytest.approx(7.0)
    assert kmer_coverage(20, read_len=100, k=1) == 20


def test_grid_shape():
    # One instructor read set per coverage.
    assert [r["coverage"] for r in COVERAGE_GRID] == [5, 10, 20, 40]
    assert all(r["error_rate"] == 0 and r["min_count"] == 1 for r in COVERAGE_GRID)
    assert COVERAGE_GRID[2]["reads"] == "data/reads/standard_cov20_err0p0.fastq"
    assert runner.GRIDS["coverage"] is COVERAGE_GRID


def test_table_averages_seeds_and_sorts():
    table = coverage_table(ROWS)
    assert [t["coverage"] for t in table] == [5, 10, 20]
    five = table[0]
    assert five["n_runs"] == 2 and five["n_contigs"] == 10 and five["pct_recovered"] == 96
    assert five["kmer_cov"] == pytest.approx(3.5)


def test_table_ignores_other_experiments():
    assert coverage_table([fake_row(20, 1, 99, experiment="repeat")]) == []


def test_plot_writes_png(tmp_path):
    path = plot_coverage(ROWS, tmp_path / "figs")
    assert path.endswith("coverage.png")
    with open(path, "rb") as fh:
        assert fh.read(8) == b"\x89PNG\r\n\x1a\n"


def test_plot_no_rows(tmp_path, capsys):
    assert plot_coverage([], tmp_path) is None
    assert "skipping" in capsys.readouterr().out


def test_main_from_csv(tmp_path, capsys):
    path = tmp_path / "results.csv"
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(ROWS[0]))
        writer.writeheader()
        writer.writerows(ROWS)
    main(["plot", "--csv", str(path), "--outdir", str(tmp_path / "figs")])
    printed = capsys.readouterr().out
    assert "wrote" in printed and "k-mer cov" in printed
    assert (tmp_path / "figs" / "coverage.png").exists()


def test_main_missing_csv(tmp_path):
    with pytest.raises(SystemExit):
        main(["plot", "--csv", str(tmp_path / "nope.csv")])