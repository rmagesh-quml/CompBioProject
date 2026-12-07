import random
from collections import Counter

from assembler.kmers import both_strands, count_kmers, iter_kmers, revcomp
from assembler.unitigs import compact_unitigs, compact_unitigs_with_info

TOY_COUNTS = {"ATG": 1, "TGC": 2, "GCG": 3, "CGT": 3, "GTA": 2, "TAC": 1}


def rand_seq(n, seed):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def kmer_occurrences(seqs, k):
    """How many times each k-mer appears across the given unitigs."""
    occ = Counter()
    for s in seqs:
        occ.update(s[i:i + k] for i in range(len(s) - k + 1))
    return occ


def test_toy():
    assert compact_unitigs(TOY_COUNTS) == ["ATGCGTAC"]


def test_linear_genome():
    g = rand_seq(2000, 10)
    assert compact_unitigs(set(iter_kmers(g, 31))) == [g]


def test_repeat_longer_than_k():
    k, j = 11, 10
    X = list(rand_seq(120, 21))
    Y = list(rand_seq(120, 22))
    Z = list(rand_seq(120, 23))
    R = rand_seq(25, 24)
    X[-1], Y[-1], Y[0], Z[0] = "A", "C", "G", "T"
    X, Y, Z = "".join(X), "".join(Y), "".join(Z)
    genome = X + R + Y + R + Z

    unitigs = compact_unitigs(set(iter_kmers(genome, k)))
    expected = {X + R[:j], R, R[-j:] + Y + R[:j], R[-j:] + Z}
    assert len(unitigs) == 4
    assert set(unitigs) == expected

    occ = kmer_occurrences(unitigs, k)
    assert set(occ) == set(iter_kmers(genome, k))
    assert all(c == 1 for c in occ.values())


def test_circular_sequence():
    k = 15
    s = rand_seq(300, 30)
    info = compact_unitigs_with_info(set(iter_kmers(s + s[:k - 1], k)))
    assert len(info) == 1
    seq, is_cycle = info[0]
    assert is_cycle
    assert len(seq) == len(s) + k - 1
    assert seq[:len(s)] in s + s
    assert seq[:k - 1] == seq[-(k - 1):]


def test_cycle_plus_linear():
    k = 15
    lin = rand_seq(400, 40)
    s = rand_seq(200, 41)
    edges = set(iter_kmers(lin, k)) | set(iter_kmers(s + s[:k - 1], k))
    info = compact_unitigs_with_info(edges)
    assert sorted(flag for _, flag in info) == [False, True]
    assert [seq for seq, flag in info if not flag] == [lin]


def test_self_loop_alone():
    assert compact_unitigs(set(iter_kmers("AAAAAA", 3))) == ["AAA"]


def test_self_loop_on_branch_node():
    assert sorted(compact_unitigs(set(iter_kmers("CAAAAG", 3)))) == ["AAA", "AAG", "CAA"]


def test_bubble_every_edge_once():
    edges = set(iter_kmers("GACGTAG", 3)) | set(iter_kmers("GACCTAG", 3))
    unitigs = compact_unitigs(edges)
    occ = kmer_occurrences(unitigs, 3)
    assert set(occ) == edges
    assert all(c == 1 for c in occ.values())


def test_canonical_dedupe():
    g = rand_seq(500, 50)
    counts = count_kmers([g, revcomp(g)], 21, canonical=True)
    edges = both_strands(counts)
    assert len(compact_unitigs(edges)) == 2
    deduped = compact_unitigs(edges, dedupe_revcomp=True)
    assert len(deduped) == 1
    assert deduped[0] in (g, revcomp(g))


def test_min_len():
    edges = set(iter_kmers("GACGTAG", 3)) | set(iter_kmers("GACCTAG", 3))
    assert compact_unitigs(edges, min_len=4) == ["ACCTA", "ACGTA"]


def test_count_dict_accepted():
    assert compact_unitigs({"ATG": 5, "TGC": 1}) == ["ATGC"]


def test_empty():
    assert compact_unitigs({}) == []
    assert compact_unitigs([]) == []
    assert compact_unitigs_with_info(set()) == []


def test_scale_no_recursion():
    g = rand_seq(200_000, 60)
    assert compact_unitigs(set(iter_kmers(g, 31))) == [g]
