"""Paths into the instructor dataset in data/, shared by every experiment grid.

The dataset has one FASTQ read set per (reference, coverage, error rate):
2 references x 4 coverages x 4 error rates = 32 files, named like
``reads/standard_cov20_err0p01.fastq``. Reads are 100 bp and all come from the
forward strand. Coverage sets are nested (5x reads are a subset of 10x, etc.)
and every error rate at a given coverage uses the same read positions, so each
sweep changes one factor at a time. See data/STUDENT_README.txt.
"""

DATA_DIR = "data"
READ_LEN = 100
COVERAGES = (5, 10, 20, 40)
ERROR_RATES = (0.0, 0.005, 0.01, 0.02)

# Our region names -> the dataset's file-name prefixes.
_PREFIX = {"normal": "standard", "repeat": "repeat"}

REFS = {"normal": f"{DATA_DIR}/reference_standard.fasta",
        "repeat": f"{DATA_DIR}/reference_repeat_rich.fasta"}


def _err_tag(error_rate):
    """0.005 -> "0p005", 0 -> "0p0": how the file names spell error rates."""
    return repr(float(error_rate)).replace(".", "p")


def reads_path(region, coverage, error_rate) -> str:
    """Path to the read set for ``region`` at this coverage and error rate."""
    if region not in _PREFIX:
        raise ValueError(f"region must be one of {sorted(_PREFIX)}, got {region!r}")
    if coverage not in COVERAGES:
        raise ValueError(f"the dataset only has coverages {COVERAGES}, got {coverage!r}")
    if error_rate not in ERROR_RATES:
        raise ValueError(f"the dataset only has error rates {ERROR_RATES}, got {error_rate!r}")
    return f"{DATA_DIR}/reads/{_PREFIX[region]}_cov{int(coverage)}_err{_err_tag(error_rate)}.fastq"


def dataset_row(region, coverage, error_rate, **params) -> dict:
    """A runner grid row that uses the dataset's read set for these settings.

    ``coverage`` and ``error_rate`` stay in the row so they still show up as
    results.csv columns; ``reads`` tells the runner to load the file instead of
    simulating. Extra keys (k, min_count, experiment, ...) pass straight through.
    """
    return dict(region=region, coverage=coverage, error_rate=error_rate, read_len=READ_LEN,
                reads=reads_path(region, coverage, error_rate), **params)