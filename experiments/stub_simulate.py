"""TEMPORARY stand-in for B's read simulator. Delete once assembler/simulate.py exists.

The runner switches to B's version automatically, as long as it has this
signature:

    simulate_reads(reference, coverage, read_len, error_rate, seed,
                   both_strands=False) -> list[str]

Rows made with this stub are tagged ``simulator=stub`` in results.csv, so they
never get mixed up with real results.
"""
# TODO(B): confirm the signature above matches assembler/simulate.py

import random

_SUBS = {b: [x for x in "ACGT" if x != b] for b in "ACGT"}
_COMP = str.maketrans("ACGT", "TGCA")


def simulate_reads(reference, coverage, read_len, error_rate, seed, both_strands=False) -> list:
    """Reads at uniform random positions, N = coverage * G / read_len.

    Each base is swapped for a different random base with probability
    ``error_rate``. With ``both_strands=True`` about half the reads are
    reverse-complemented.
    """
    rng = random.Random(seed)
    g = len(reference)
    if read_len > g:
        raise ValueError(f"read_len={read_len} is longer than the reference ({g} bp)")
    n_reads = max(1, round(coverage * g / read_len))
    reads = []
    for _ in range(n_reads):
        start = rng.randrange(g - read_len + 1)
        read = list(reference[start:start + read_len])
        if error_rate > 0:
            for i, b in enumerate(read):
                if b in _SUBS and rng.random() < error_rate:  # N is never mutated
                    read[i] = rng.choice(_SUBS[b])
        read = "".join(read)
        if both_strands and rng.random() < 0.5:
            read = read.translate(_COMP)[::-1]
        reads.append(read)
    return reads