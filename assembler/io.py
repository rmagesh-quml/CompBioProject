"""FASTA/FASTQ reading and FASTA writing.

Written by hand (no Biopython) so the repo has no extra dependencies. Every
sequence is uppercased. Ns are kept: ``count_kmers`` already skips k-mers that
contain N.
"""

import gzip


def _open(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def read_fasta(path) -> list:
    """Return ``(name, sequence)`` pairs. Multi-line sequences are joined."""
    records, name, chunks = [], None, []
    with _open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(chunks).upper()))
                fields = line[1:].split()
                name, chunks = (fields[0] if fields else ""), []
            elif name is None:
                raise ValueError(f"{path}: sequence before the first '>' header")
            else:
                chunks.append(line)
    if name is not None:
        records.append((name, "".join(chunks).upper()))
    return records


def read_fastq(path) -> list:
    """Return ``(name, sequence)`` pairs. Quality lines are ignored."""
    with _open(path) as fh:
        lines = [ln.rstrip("\n") for ln in fh if ln.strip()]
    if len(lines) % 4:
        raise ValueError(f"{path}: FASTQ line count is not a multiple of 4")
    records = []
    for i in range(0, len(lines), 4):
        header, seq, plus = lines[i], lines[i + 1], lines[i + 2]
        if not header.startswith("@") or not plus.startswith("+"):
            raise ValueError(f"{path}: malformed FASTQ record at line {i + 1}")
        records.append((header[1:].split()[0], seq.strip().upper()))
    return records


def read_sequences(path) -> list:
    """FASTA or FASTQ, picked by the first non-blank character (``>`` or ``@``)."""
    with _open(path) as fh:
        first = next((ln for ln in fh if ln.strip()), "")
    if first.startswith(">"):
        return read_fasta(path)
    if first.startswith("@"):
        return read_fastq(path)
    raise ValueError(f"{path}: not FASTA ('>') or FASTQ ('@')")


def read_reads(path) -> list:
    """Just the read sequences."""
    return [seq for _, seq in read_sequences(path)]


def read_reference(path) -> str:
    """One reference sequence.

    Multi-record files are joined with N, so no k-mer spans two records.
    """
    records = read_sequences(path)
    if not records:
        raise ValueError(f"{path}: no sequences")
    return "N".join(seq for _, seq in records)


def write_fasta(path, seqs, prefix="contig", width=80):
    """Write ``seqs`` as ``>contig_1 len=...`` records, wrapped at ``width``."""
    with open(path, "w") as fh:
        for i, s in enumerate(seqs, start=1):
            fh.write(f">{prefix}_{i} len={len(s)}\n")
            for j in range(0, len(s), width):
                fh.write(s[j:j + width] + "\n")