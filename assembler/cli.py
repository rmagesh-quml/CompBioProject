"""Command-line assembler: reads in, contigs out, stats if a reference is given.

Usage:
    python -m assembler.cli --reads reads.fq --k 31 --min-count 3 --canonical
    python -m assembler.cli --reads reads.fq --ref ref.fa --out contigs.fasta
    python -m assembler.cli --reads examples/toy_reads.fa --ref examples/toy_ref.fa --k 3 --mode euler

Modes:
    unitig (default)  maximal non-branching paths; works on any data.
    euler             one Eulerian path through the graph (B's code). Only
                      meant for clean, single-strand data; if no Eulerian path
                      exists, falls back to unitigs.
"""

import argparse
import importlib
import sys

from assembler.evaluate import evaluate
from assembler.io import read_reads, read_reference, write_fasta
from assembler.kmers import both_strands, count_kmers, filter_counts
from assembler.unitigs import compact_unitigs


def _load_euler():
    """B's ``(build_graph, eulerian_path)``, or None if they are not in the repo yet."""
    try:
        graph = importlib.import_module("assembler.graph")
        euler = importlib.import_module("assembler.euler")
    except ModuleNotFoundError as exc:
        if exc.name in ("assembler.graph", "assembler.euler"):
            return None
        raise  # a real import error inside B's code; don't hide it
    return graph.build_graph, euler.eulerian_path


def assemble(reads, k, min_count=1, canonical=False, mode="unitig", min_len=0) -> tuple:
    """Return ``(contigs, info)``.

    ``info`` holds the k-mer counts before and after filtering and the mode
    actually used ("euler", or "unitig" when euler fell back).
    """
    counts = count_kmers(reads, k, canonical=canonical)
    filtered = filter_counts(counts, min_count)
    info = dict(n_kmers=len(counts), n_kmers_kept=len(filtered), mode=mode)

    if mode == "euler":
        funcs = _load_euler()
        if funcs is None:
            raise RuntimeError("--mode euler needs assembler/graph.py and assembler/euler.py "
                               "(B's code), which are not in the repo yet. Use --mode unitig.")
        build_graph, eulerian_path = funcs
        path = eulerian_path(build_graph(filtered))
        if path is not None:
            return [path], info
        info["mode"] = "unitig"  # no Eulerian path exists; report unitigs instead

    edges = both_strands(filtered) if canonical else filtered
    return compact_unitigs(edges, dedupe_revcomp=canonical, min_len=min_len), info


def _print_stats(stats):
    rows = [("contigs", stats["n_contigs"]), ("total length", stats["total_len"]),
            ("longest", stats["longest"]), ("N50 / L50", f"{stats['n50']} / {stats['l50']}"),
            ("% recovered (exact)", stats["pct_recovered"]),
            ("% recovered (k-mers)", stats["pct_kmer_recovered"]),
            ("unplaced contigs", f"{stats['n_unplaced']} ({stats['unplaced_len']} bp)")]
    print("\nevaluation against the reference:")
    for name, value in rows:
        print(f"  {name:<22}{value}")


def main(argv=None):
    parser = argparse.ArgumentParser(prog="python -m assembler.cli",
                                     description="Mini de Bruijn graph genome assembler.")
    parser.add_argument("--reads", required=True, help="reads as FASTA or FASTQ (.gz ok)")
    parser.add_argument("--ref", help="reference FASTA; if given, print evaluation stats")
    parser.add_argument("--k", type=int, default=31, help="k-mer size (default 31)")
    parser.add_argument("--min-count", type=int, default=1,
                        help="drop k-mers seen fewer times than this (default 1 = no filter)")
    parser.add_argument("--canonical", action="store_true",
                        help="reads come from both strands; needs odd k")
    parser.add_argument("--mode", choices=["unitig", "euler"], default="unitig")
    parser.add_argument("--min-len", type=int, default=0,
                        help="drop contigs shorter than this (unitig mode only)")
    parser.add_argument("--out", default="contigs.fasta", help="output FASTA (default contigs.fasta)")
    args = parser.parse_args(argv)

    if args.mode == "euler" and args.canonical:
        # Edges for both strands make two mirror-image components, so no single
        # Eulerian path can exist.
        parser.error("--mode euler needs single-strand reads; drop --canonical")

    reads = read_reads(args.reads)
    if not reads:
        parser.error(f"{args.reads} has no reads")
    try:
        contigs, info = assemble(reads, args.k, args.min_count, args.canonical,
                                 args.mode, args.min_len)
    except (ValueError, RuntimeError) as exc:
        parser.exit(2, f"error: {exc}\n")

    write_fasta(args.out, contigs)
    print(f"reads          {len(reads)}")
    print(f"k-mers         {info['n_kmers']} distinct, {info['n_kmers_kept']} kept "
          f"(min_count={args.min_count})")
    if args.mode == "euler" and info["mode"] == "unitig":
        print("mode           euler -> unitig (no Eulerian path in this graph)")
    else:
        print(f"mode           {info['mode']}")
    print(f"contigs        {len(contigs)} written to {args.out}")

    if args.ref:
        reference = read_reference(args.ref)
        # Evaluation k-mers can't be longer than the reference (matters for the toy).
        _print_stats(evaluate(contigs, reference, k=min(31, len(reference))))
    return 0


if __name__ == "__main__":
    sys.exit(main())