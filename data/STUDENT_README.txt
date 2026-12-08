CS 3824 — Project 2: Build a Mini Genome Assembler

FILES
-----
toy_reference.fasta / toy_reads.fastq
    Tiny hand-checkable example.

reference_standard.fasta
    20,000-bp controlled teaching reference.

reference_repeat_rich.fasta
    20,700-bp reference containing an inserted exact 700-bp repeat.

reads/
    32 FASTQ datasets:
      2 references x 4 coverages (5x,10x,20x,40x) x 4 substitution-error rates
      (0%,0.5%,1%,2%).

dataset_manifest.tsv
    Exact metadata for every read set.

EXPERIMENTAL DESIGN
-------------------
For each reference, the 5x reads are a subset of 10x, which are a subset of 20x,
which are a subset of 40x. At any fixed coverage, the 0%, 0.5%, 1%, and 2%
datasets use exactly the same underlying read locations. Thus coverage and error
can be varied one factor at a time.

IMPORTANT DE BRUIJN-GRAPH NOTE
-------------------------------
Store each distinct k-mer/topological edge together with its occurrence COUNT.
Use the counts for abundance/error filtering. For contig construction, operate
on the graph topology (distinct k-mers/edges) rather than traversing every
coverage observation as a separate edge.

For the toy reads with k=3, the distinct k-mers are:
ATG, TGC, GCG, CGT, GTA, TAC
and the distinct-edge path spells ATGCGTAC.

Use the supplied references only for post-assembly evaluation, not to assemble.
