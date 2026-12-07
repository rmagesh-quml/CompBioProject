import random

import pytest

from assembler.kmers import (
    both_strands,
    canonical,
    count_kmers,
    filter_counts,
    iter_kmers,
    revcomp,
)

TOY_READS = ["ATGCG", "TGCGT", "GCGTA", "CGTAC"]
TOY_COUNTS = {"ATG": 1, "TGC": 2, "GCG": 3, "CGT": 3, "GTA": 2, "TAC": 1}


def rand_seq(n, seed):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def test_revcomp():
    assert revcomp("ATGC") == "GCAT"
    s = rand_seq(100, 1)
    assert revcomp(revcomp(s)) == s
    assert revcomp("ACNGT") == "ACNGT"


def test_toy_exact_counts():
    assert dict(count_kmers(TOY_READS, 3)) == TOY_COUNTS


def test_iter_kmers():
    assert list(iter_kmers("ATGCG", 3)) == ["ATG", "TGC", "GCG"]


def test_n_handling():
    assert list(iter_kmers("ACGNTTA", 3)) == ["ACG", "TTA"]
    assert len(count_kmers(["NNNNN"], 3)) == 0


def test_lowercase_same_as_uppercase():
    s = rand_seq(150, 2)
    assert count_kmers([s.lower()], 7) == count_kmers([s], 7)


def test_canonical_symmetry():
    read = rand_seq(200, 3)
    fwd = count_kmers([read], 21, canonical=True)
    rev = count_kmers([revcomp(read)], 21, canonical=True)
    assert fwd == rev
    assert all(km == canonical(km) for km in fwd)


def test_canonical_even_k_rejected():
    with pytest.raises(ValueError, match="odd"):
        count_kmers(["ACGTACGT"], 4, canonical=True)
    # Even k is fine without canonical mode.
    assert dict(count_kmers(["ACGTA"], 4)) == {"ACGT": 1, "CGTA": 1}


@pytest.mark.parametrize("bad_k", [1, 0, -3, 2.0, "3", True])
def test_invalid_k(bad_k):
    with pytest.raises(ValueError):
        count_kmers(["ACGTACGT"], bad_k)


def test_min_count_filter_removes_errors():
    k = 5
    genome = rand_seq(60, 4)
    pos = 30
    sub = "A" if genome[pos] != "A" else "C"
    bad = genome[:pos] + sub + genome[pos + 1:]
    counts = count_kmers([genome] * 5 + [bad], k)

    true_kmers = set(iter_kmers(genome, k))
    error_kmers = set(iter_kmers(bad, k)) - true_kmers
    assert error_kmers
    assert all(counts[km] == 1 for km in error_kmers)

    filtered = filter_counts(counts, 2)
    assert not (error_kmers & filtered.keys())
    assert true_kmers <= filtered.keys()


def test_filter_counts_min_one_is_copy():
    counts = count_kmers(TOY_READS, 3)
    out = filter_counts(counts, 1)
    assert out == TOY_COUNTS and type(out) is dict


def test_both_strands():
    assert both_strands({"AAC": 2}) == {"AAC": 2, "GTT": 2}
    # Present keys are added to.
    assert both_strands({"AAC": 2, "GTT": 3}) == {"AAC": 5, "GTT": 5}
