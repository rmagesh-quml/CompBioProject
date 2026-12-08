import random

from assembler.graph import build_graph
from assembler.simulate import simulate
from assembler.euler import find_start, all_connected, eulerian_path
from assembler.kmers import count_kmers


TOY_READS = ["ATGCG", "TGCGT", "GCGTA", "CGTAC"]


def test_build_graph():
    g = build_graph({"ACG": 3, "CGT": 2, "GTC": 4})
    assert g["out"] == {"AC": [("CG", 3)], "CG": [("GT", 2)], "GT": [("TC", 4)]}
    assert g["in_deg"]["AC"] == 0 and g["out_deg"]["AC"] == 1
    assert g["in_deg"]["TC"] == 1 and g["out_deg"]["TC"] == 0


def test_simulate():
    ref = "".join(random.Random(0).choice("ACGT") for _ in range(1000))
    reads = simulate(ref, 10, 100, 0, seed=1)
    assert len(reads) == 100
    assert all(r in ref for r in reads)
    assert reads == simulate(ref, 10, 100, 0, seed=1)
    assert any(r not in ref for r in simulate(ref, 10, 100, 0.02, seed=1))


def test_toy_eulerian_path():
    g = build_graph(count_kmers(TOY_READS, 3))
    assert find_start(g) == "AT"
    assert all_connected(g, "AT")
    assert eulerian_path(g) == "ATGCGTAC"


def test_disconnected_graph():
    g = build_graph({"ATG": 1, "TGC": 1, "CCA": 1, "CAC": 1})
    assert eulerian_path(g) is None


def test_error_bubble():
    g = build_graph(count_kmers(TOY_READS + ["TGAGT"], 3))
    assert eulerian_path(g) is None
