import random

import pytest

from assembler.evaluate import (
    evaluate,
    kmer_recovery,
    n50_l50,
    placement_recovery,
)
from assembler.kmers import revcomp
from assembler.unitigs import compact_unitigs

TOY_REF = "ATGCGTAC"
TOY_COUNTS = {"ATG": 1, "TGC": 2, "GCG": 3, "CGT": 3, "GTA": 2, "TAC": 1}


def rand_seq(n, seed):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


REF = rand_seq(1000, 7)


def test_n50_notes_example():
    assert n50_l50([80, 70, 50, 40, 30, 20]) == (70, 2)


def test_n50_edge_cases():
    assert n50_l50([20, 80, 30, 70, 40, 50]) == (70, 2)
    assert n50_l50([100]) == (100, 1)
    assert n50_l50([]) == (0, 0)
    # Exactly half: 50 + 50 reaches 100 of 200 on the second contig.
    assert n50_l50([50, 50, 50, 50]) == (50, 2)


def test_toy_end_to_end():
    stats = evaluate(compact_unitigs(TOY_COUNTS), TOY_REF, k=3)
    assert stats["n_contigs"] == 1 and stats["n50"] == 8
    assert stats["pct_recovered"] == 100 and stats["pct_kmer_recovered"] == 100


def test_reference_as_one_contig():
    stats = evaluate([REF], REF)
    assert stats["pct_recovered"] == 100 and stats["pct_kmer_recovered"] == 100
    assert stats["n_contigs"] == 1 and stats["n50"] == 1000 and stats["l50"] == 1
    assert stats["n_unplaced"] == 0


def test_half_reference():
    frac, n_unplaced, _ = placement_recovery([REF[:500]], REF)
    assert frac == 0.5 and n_unplaced == 0
    assert kmer_recovery([REF[:500]], REF) == pytest.approx(0.5, abs=0.05)


def test_random_contig_adds_nothing():
    junk = rand_seq(300, 99)
    stats = evaluate([REF[:500], junk], REF)
    assert stats["pct_recovered"] == 50
    assert stats["n_unplaced"] == 1 and stats["unplaced_len"] == 300
    assert stats["pct_kmer_recovered"] == evaluate([REF[:500]], REF)["pct_kmer_recovered"]


def test_revcomp_contig_counts():
    stats = evaluate([revcomp(REF)], REF)
    assert stats["pct_recovered"] == 100 and stats["pct_kmer_recovered"] == 100


def test_overlaps_not_double_counted():
    frac, _, _ = placement_recovery([REF[:600], REF[400:]], REF)
    assert frac == 1.0


def test_error_contig_unplaced():
    pos = 250
    bad = REF[:pos] + ("A" if REF[pos] != "A" else "C") + REF[pos + 1:500]
    frac, n_unplaced, _ = placement_recovery([bad], REF)
    assert frac == 0 and n_unplaced == 1


def test_collapsed_repeat_placed_once():
    r = rand_seq(40, 3)
    ref = rand_seq(100, 4) + r + rand_seq(100, 5) + r + rand_seq(100, 6)
    frac, _, _ = placement_recovery([r], ref)
    assert frac == pytest.approx(40 / len(ref))


def test_empty_assembly():
    stats = evaluate([], REF)
    assert stats["n_contigs"] == 0 and stats["longest"] == 0 and stats["n50"] == 0
    assert stats["pct_recovered"] == 0 and stats["pct_kmer_recovered"] == 0


def test_lowercase_same_as_uppercase():
    assert evaluate([REF.lower()], REF) == evaluate([REF], REF)