import random
import sys
import types

import pytest

from assembler.cli import assemble, main
from assembler.io import read_fasta, write_fasta
from assembler.kmers import revcomp

TOY_READS = ["ATGCG", "TGCGT", "GCGTA", "CGTAC"]


def rand_seq(n, seed):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def tile(genome, read_len, step):
    """Error-free reads every ``step`` bases, always including the last window."""
    starts = list(range(0, len(genome) - read_len, step)) + [len(genome) - read_len]
    return [genome[i:i + read_len] for i in starts]


@pytest.fixture
def toy_files(tmp_path):
    reads, ref = tmp_path / "reads.fa", tmp_path / "ref.fa"
    write_fasta(reads, TOY_READS, prefix="read")
    write_fasta(ref, ["ATGCGTAC"], prefix="ref")
    return reads, ref


@pytest.fixture
def fake_b(monkeypatch):
    """Stand-ins for B's graph.py and euler.py. Set ``fake_b.path`` to what
    eulerian_path should return (None means no Eulerian path)."""
    state = types.SimpleNamespace(path="ATGCGTAC", graph_input=None)
    graph = types.ModuleType("assembler.graph")
    euler = types.ModuleType("assembler.euler")

    def build_graph(counts):
        state.graph_input = counts
        return {"fake": True}

    graph.build_graph = build_graph
    euler.eulerian_path = lambda g: state.path
    monkeypatch.setitem(sys.modules, "assembler.graph", graph)
    monkeypatch.setitem(sys.modules, "assembler.euler", euler)
    return state


def test_toy_unitig():
    contigs, info = assemble(TOY_READS, 3)
    assert contigs == ["ATGCGTAC"]
    assert info == dict(n_kmers=6, n_kmers_kept=6, mode="unitig")


def test_toy_cli_writes_fasta_and_stats(toy_files, tmp_path, capsys):
    reads, ref = toy_files
    out = tmp_path / "contigs.fasta"
    assert main(["--reads", str(reads), "--ref", str(ref), "--k", "3", "--out", str(out)]) == 0
    assert read_fasta(out) == [("contig_1", "ATGCGTAC")]
    printed = capsys.readouterr().out
    assert "contigs        1 written" in printed
    assert "% recovered (exact)   100.0" in printed


def test_no_ref_no_stats(toy_files, tmp_path, capsys):
    reads, _ = toy_files
    main(["--reads", str(reads), "--k", "3", "--out", str(tmp_path / "c.fa")])
    assert "evaluation" not in capsys.readouterr().out


def test_canonical_both_strands():
    g = rand_seq(600, 1)
    reads = tile(g, 100, 20)
    reads = [r if i % 2 else revcomp(r) for i, r in enumerate(reads)]
    contigs, _ = assemble(reads, 31, canonical=True)
    assert len(contigs) == 1 and contigs[0] in (g, revcomp(g))


def test_min_count_filters():
    g = rand_seq(400, 2)
    # Two copies of every read, so only the error k-mers are seen just once.
    reads = tile(g, 100, 10) * 2
    bad = list(reads[5])
    bad[50] = "A" if bad[50] != "A" else "C"
    reads.append("".join(bad))
    assert len(assemble(reads, 21)[0]) > 1
    contigs, info = assemble(reads, 21, min_count=2)
    assert contigs == [g] and info["n_kmers_kept"] < info["n_kmers"]


def test_min_len():
    contigs, _ = assemble(TOY_READS, 3, min_len=9)
    assert contigs == []


def test_euler_without_b_code(monkeypatch):
    monkeypatch.setitem(sys.modules, "assembler.graph", None)  # import fails
    with pytest.raises((RuntimeError, ModuleNotFoundError, ImportError)):
        assemble(TOY_READS, 3, mode="euler")


def test_euler_uses_b_code(fake_b):
    contigs, info = assemble(TOY_READS, 3, mode="euler")
    assert contigs == ["ATGCGTAC"] and info["mode"] == "euler"
    assert fake_b.graph_input == {"ATG": 1, "TGC": 2, "GCG": 3, "CGT": 3, "GTA": 2, "TAC": 1}


def test_euler_falls_back_to_unitigs(fake_b, toy_files, tmp_path, capsys):
    fake_b.path = None
    contigs, info = assemble(TOY_READS, 3, mode="euler")
    assert contigs == ["ATGCGTAC"] and info["mode"] == "unitig"
    reads, _ = toy_files
    main(["--reads", str(reads), "--k", "3", "--mode", "euler", "--out", str(tmp_path / "c.fa")])
    assert "euler -> unitig" in capsys.readouterr().out


def test_euler_with_canonical_rejected(toy_files):
    reads, _ = toy_files
    with pytest.raises(SystemExit) as exc:
        main(["--reads", str(reads), "--k", "3", "--mode", "euler", "--canonical"])
    assert exc.value.code == 2


def test_bad_k_is_clean_error(toy_files, capsys):
    reads, _ = toy_files
    with pytest.raises(SystemExit) as exc:
        main(["--reads", str(reads), "--k", "4", "--canonical"])
    assert exc.value.code == 2 and "odd" in capsys.readouterr().err