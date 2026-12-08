import os

import pytest

from experiments.dataset import COVERAGES, ERROR_RATES, REFS, dataset_row, reads_path

HAVE_DATA = os.path.isdir("data/reads")


def test_file_name_spelling():
    assert reads_path("normal", 20, 0.01) == "data/reads/standard_cov20_err0p01.fastq"
    assert reads_path("repeat", 5, 0.0) == "data/reads/repeat_cov5_err0p0.fastq"
    assert reads_path("normal", 40, 0.005) == "data/reads/standard_cov40_err0p005.fastq"
    # 0 and 0.0 name the same file.
    assert reads_path("normal", 10, 0) == reads_path("normal", 10, 0.0)


@pytest.mark.parametrize("args", [("standard", 20, 0.0), ("normal", 15, 0.0),
                                  ("normal", 20, 0.03)])
def test_settings_not_in_dataset_rejected(args):
    with pytest.raises(ValueError):
        reads_path(*args)


def test_dataset_row():
    row = dataset_row("repeat", 20, 0.02, k=31, min_count=3)
    assert row["reads"] == "data/reads/repeat_cov20_err0p02.fastq"
    assert row["coverage"] == 20 and row["error_rate"] == 0.02 and row["read_len"] == 100
    assert row["k"] == 31 and row["min_count"] == 3


@pytest.mark.skipif(not HAVE_DATA, reason="dataset not unzipped into data/")
def test_every_file_exists():
    for region in ("normal", "repeat"):
        assert os.path.exists(REFS[region])
        for c in COVERAGES:
            for e in ERROR_RATES:
                assert os.path.exists(reads_path(region, c, e)), reads_path(region, c, e)