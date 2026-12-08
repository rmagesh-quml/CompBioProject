import csv

import pytest

from assembler.io import write_fasta
from experiments import runner
from experiments.stub_simulate import simulate_reads

SYN = runner.synthetic_refs()


def read_csv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def test_stub_read_count_and_seed():
    reads = simulate_reads(SYN["normal"], 10, 100, 0.0, seed=1)
    assert len(reads) == 500  # 10 * 5000 / 100
    assert all(r in SYN["normal"] for r in reads)
    assert simulate_reads(SYN["normal"], 10, 100, 0.0, seed=1) == reads


def test_stub_errors_and_strands():
    noisy = simulate_reads(SYN["normal"], 10, 100, 0.02, seed=1)
    # At 2% per base, P(a 100 bp read has no error) is about 13%.
    assert sum(r not in SYN["normal"] for r in noisy) > 300
    mixed = simulate_reads(SYN["normal"], 10, 100, 0.0, seed=1, both_strands=True)
    assert 150 < sum(r not in SYN["normal"] for r in mixed) < 350


def test_stub_read_longer_than_ref():
    with pytest.raises(ValueError):
        simulate_reads("ACGT", 10, 100, 0.0, seed=1)


def test_synthetic_refs():
    assert len(SYN["normal"]) == len(SYN["repeat"]) == 5000
    assert SYN["normal"] != SYN["repeat"]


def test_norm_matches_csv_strings():
    assert runner._norm(0) == runner._norm(0.0) == runner._norm("0.0")
    assert runner._norm(0.005) == runner._norm("0.005")
    assert runner._norm(True) == runner._norm("True")


def test_end_to_end_and_skip(tmp_path):
    out = tmp_path / "res.csv"
    cache = runner.RefCache({}, synthetic=SYN)
    grid = [dict(experiment="t", region="normal", coverage=40, error_rate=0.0),
            dict(experiment="t", region="repeat", k=31, coverage=40),
            dict(experiment="t", region="repeat", k=55, coverage=40)]
    assert runner.run_grid(grid, out, cache, verbose=False) == (3, 0, [])

    rows = read_csv(out)
    assert list(rows[0]) == runner.COLUMNS
    normal, rep31, rep55 = rows
    # Not exactly 100: bases at the reference ends are only covered by reads
    # starting at exactly that spot, so a few edge bases go missing.
    assert int(normal["n_contigs"]) == 1 and float(normal["pct_recovered"]) > 99
    # The 45 bp repeat breaks k=31 into pieces; k=55 spans it.
    assert int(rep31["n_contigs"]) > 1
    assert int(rep55["n_contigs"]) == 1

    # Rerun skips everything, even with 0 written instead of 0.0.
    grid[0]["error_rate"] = 0
    assert runner.run_grid(grid, out, cache, verbose=False) == (0, 3, [])
    assert len(read_csv(out)) == 3


def test_filter_fixes_errors(tmp_path):
    out = tmp_path / "res.csv"
    cache = runner.RefCache({}, synthetic=SYN)
    grid = [dict(region="normal", error_rate=0.01, min_count=m) for m in (1, 3)]
    runner.run_grid(grid, out, cache, verbose=False)
    unfiltered, filtered = read_csv(out)
    assert int(unfiltered["n_contigs"]) > 100
    assert int(filtered["n_contigs"]) < 10
    assert int(filtered["n50"]) > 10 * int(unfiltered["n50"])


def test_reference_from_file(tmp_path):
    ref_path = tmp_path / "ref.fa"
    write_fasta(ref_path, [SYN["normal"]])
    cache = runner.RefCache({"normal": str(ref_path)})
    n_run, _, failures = runner.run_grid([dict(region="normal")], tmp_path / "r.csv",
                                         cache, verbose=False)
    assert (n_run, failures) == (1, [])


def test_instructor_reads_skip_simulation(tmp_path):
    reads_path = tmp_path / "reads.fa"
    write_fasta(reads_path, simulate_reads(SYN["normal"], 30, 100, 0.0, seed=5))
    cache = runner.RefCache({}, synthetic=SYN)
    runner.run_grid([dict(region="normal", reads=str(reads_path))], tmp_path / "r.csv",
                    cache, verbose=False)
    (row,) = read_csv(tmp_path / "r.csv")
    assert row["simulator"] == "instructor" and int(row["n_reads"]) == 1500


def test_missing_reference_reported(tmp_path):
    cache = runner.RefCache({"normal": str(tmp_path / "nope.fa")})
    n_run, _, failures = runner.run_grid([dict(region="normal")], tmp_path / "r.csv",
                                         cache, verbose=False)
    assert n_run == 0 and "reference not found" in failures[0][1]


def test_wrong_csv_columns_rejected(tmp_path):
    out = tmp_path / "old.csv"
    out.write_text("a,b\n1,2\n")
    with pytest.raises(SystemExit):
        runner.run_grid([dict(region="normal")], out, runner.RefCache({}, synthetic=SYN),
                        verbose=False)


def test_quick_grid_drops_dataset_paths():
    grid = [dict(region="normal", reads="data/reads/x.fastq", ref="data/r.fa", k=31),
            dict(region="normal", seed=2)]
    assert runner.quick_grid(grid) == [dict(region="normal", k=31)]


def test_refs_point_at_dataset():
    assert runner.REFS["normal"] == "data/reference_standard.fasta"
    assert runner.REFS["repeat"] == "data/reference_repeat_rich.fasta"