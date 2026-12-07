"""K-mer utilities: reverse complement, canonical k-mers, counting and filtering.

Written from scratch (no assembler libraries), per the course rules.
"""

from collections import Counter

_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(s: str) -> str:
    """Reverse complement of ``s``. N stays N; case is preserved."""
    return s.translate(_COMP)[::-1]


def canonical(kmer: str) -> str:
    """The lexicographically smaller of ``kmer`` and its reverse complement."""
    return min(kmer, revcomp(kmer))


# count_kmers has a parameter named ``canonical`` that shadows the function.
_canonical = canonical


def iter_kmers(seq: str, k: int):
    """Yield every length-k window of ``seq`` (uppercased).

    K-mers containing N are skipped: the sequence is split on "N" and each
    piece is windowed separately, so no k-mer spans an N.
    """
    for piece in seq.upper().split("N"):
        for i in range(len(piece) - k + 1):
            yield piece[i:i + k]


def _check_k(k, canonical_mode):
    if isinstance(k, bool) or not isinstance(k, int) or k < 2:
        raise ValueError(f"k must be an integer >= 2, got {k!r}")
    if canonical_mode and k % 2 == 0:
        raise ValueError(
            f"k={k} is even, but canonical mode needs an odd k so that no k-mer "
            f"can equal its own reverse complement (e.g. ACGT). "
            f"Use k={k - 1} or k={k + 1}."
        )


def count_kmers(reads, k, canonical=False) -> Counter:
    """Count k-mers over all reads.

    With ``canonical=True`` each k-mer is stored as ``canonical(kmer)``, and k
    must be odd. Even k is allowed when ``canonical=False``.
    """
    _check_k(k, canonical)
    counts = Counter()
    if canonical:
        for read in reads:
            counts.update(_canonical(km) for km in iter_kmers(read, k))
    else:
        for read in reads:
            counts.update(iter_kmers(read, k))
    return counts


def filter_counts(counts, min_count) -> dict:
    """Keep only k-mers seen at least ``min_count`` times."""
    if min_count <= 1:
        return dict(counts)
    return {km: c for km, c in counts.items() if c >= min_count}


def both_strands(counts) -> dict:
    """Expand counts so every k-mer and its reverse complement are present.

    Each gets the k-mer's count; if a key is already present the count is
    added. In canonical mode this dict is what goes into the graph (edges for
    both orientations).
    """
    out = {}
    for km, c in counts.items():
        out[km] = out.get(km, 0) + c
        rc = revcomp(km)
        if rc != km:
            out[rc] = out.get(rc, 0) + c
    return out
