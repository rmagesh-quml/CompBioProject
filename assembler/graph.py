from collections import defaultdict


def build_graph(counts):
    out = defaultdict(list)
    in_deg = defaultdict(int)
    out_deg = defaultdict(int)

    for kmer, c in counts.items():
        prefix = kmer[:-1]
        suffix = kmer[1:]
        out[prefix].append((suffix, c))
        out_deg[prefix] += 1
        in_deg[suffix] += 1
        if prefix not in in_deg:
            in_deg[prefix] = 0
        if suffix not in out_deg:
            out_deg[suffix] = 0

    return {"out": dict(out), "in_deg": dict(in_deg), "out_deg": dict(out_deg)}
