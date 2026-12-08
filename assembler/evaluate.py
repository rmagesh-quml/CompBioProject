"""Assembly evaluation: contig stats, N50/L50 and % of the reference recovered.

Two versions of "% recovered" are reported until the instructor confirms which
one the spec means:

* exact placement (``pct_recovered``, the stricter one): a contig counts only
  if it or its reverse complement occurs verbatim in the reference. Covered
  bases are marked and divided by the reference length. A contig that occurs
  more than once (a collapsed repeat) is placed at its first occurrence only,
  since the assembly holds just one copy of it.
* k-mer containment (``pct_kmer_recovered``): the fraction of the reference's
  canonical k-mers found in some contig. It stays near 100% even when the
  assembly is fragmented, so use N50 and contig counts for contiguity.

Contigs that occur nowhere in the reference (usually spelled out of error
k-mers) are counted as unplaced.
"""

from assembler.kmers import canonical, iter_kmers, revcomp

EVAL_K = 31


def n50_l50(lengths) -> tuple:
    """Return ``(N50, L50)``, or ``(0, 0)`` for an empty assembly.

    Sort longest first and add lengths until the running total reaches half
    the total length. N50 is the length of the contig reached; L50 is how many
    contigs it took.
    """
    lengths = sorted((n for n in lengths if n > 0), reverse=True)
    half = sum(lengths) / 2
    running = 0
    for i, n in enumerate(lengths, start=1):
        running += n
        if running >= half:
            return n, i
    return 0, 0


def placement_recovery(contigs, reference) -> tuple:
    """Return ``(fraction_covered, n_unplaced, unplaced_len)``."""
    ref = reference.upper()
    if not ref:
        raise ValueError("reference is empty")
    covered = bytearray(len(ref))
    n_unplaced = unplaced_len = 0
    for contig in contigs:
        c = contig.upper()
        pos = ref.find(c)
        if pos < 0:
            pos = ref.find(revcomp(c))
        if pos < 0:
            n_unplaced += 1
            unplaced_len += len(c)
            continue
        covered[pos:pos + len(c)] = b"\x01" * len(c)
    return covered.count(1) / len(ref), n_unplaced, unplaced_len


def kmer_recovery(contigs, reference, k=EVAL_K) -> float:
    """Fraction of the reference's distinct canonical k-mers found in ``contigs``."""
    ref_kmers = {canonical(km) for km in iter_kmers(reference, k)}
    if not ref_kmers:
        raise ValueError(f"reference has no {k}-mers (is it shorter than k?)")
    found = set()
    for contig in contigs:
        found.update(canonical(km) for km in iter_kmers(contig, k))
    return len(ref_kmers & found) / len(ref_kmers)


def evaluate(contigs, reference, k=EVAL_K) -> dict:
    """All assembly stats for one run, keyed by results.csv column. Percentages are 0-100."""
    lengths = [len(c) for c in contigs]
    n50, l50 = n50_l50(lengths)
    placed, n_unplaced, unplaced_len = placement_recovery(contigs, reference)
    return {
        "n_contigs": len(contigs),
        "total_len": sum(lengths),
        "longest": max(lengths, default=0),
        "n50": n50,
        "l50": l50,
        "pct_recovered": round(100 * placed, 3),
        "pct_kmer_recovered": round(100 * kmer_recovery(contigs, reference, k), 3),
        "n_unplaced": n_unplaced,
        "unplaced_len": unplaced_len,
    }