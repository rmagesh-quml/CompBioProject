# Mini Genome Assembler

Tommy Dalessio, Rohan Magesh, Siddhesh Bapat

A de Bruijn graph genome assembler written from scratch in Python. It builds
contigs (or an Eulerian path on clean data) from short reads and scores them
against the known reference.

## Setup

Python 3.10+. From the repository root:

```bash
pip install matplotlib networkx pytest
```

## Run the assembler

Toy example from the project description (should print 1 contig, 100% recovered):

```bash
python -m assembler.cli --reads examples/toy_reads.fa --ref examples/toy_ref.fa --k 3
```

Instructor data (20x coverage, 1% error, with the k-mer filter):

```bash
python -m assembler.cli --reads data/reads/standard_cov20_err0p01.fastq --ref data/reference_standard.fasta --k 31 --min-count 3
```

Contigs are written to `contigs.fasta`. Other options: `--mode euler` (Eulerian path),
`--out FILE`. Run with `--help` for the full list.

## Reproduce the experiments and figures

```bash
python -m experiments.runner           # all experiments -> results.csv (~10 seconds)
python -m experiments.person_c plot    # coverage figure
python -m experiments.person_a plot    # error-rate and repeat figures
python -m experiments.subgraph         # subgraph figure
```

Figures are saved in `figures/`. The k-mer size figure is `k_sweep.png` in the repository root.

## Tests

```bash
python -m pytest -q
```
