"""Compact a de Bruijn graph into unitigs (maximal non-branching paths).

Graph model: each k-mer is an edge from node ``km[:-1]`` to node ``km[1:]``.
An edge is fully determined by its k-mer, so there are no parallel edges.
Topology (in/out degree) ignores counts.

This module builds its own adjacency from the edge set, so it does not import
the graph module; pass it the graph's ``{kmer: count}`` dict (e.g. ``graph.edges``)
or any set/list of k-mers.

The algorithm is iterative (no recursion) and tracks used EDGES rather than
visited nodes, because branch nodes legitimately appear in several unitigs.
"""

from collections import defaultdict

from assembler.kmers import revcomp


def _adjacency(edges):
    """Return (sorted kmers, out_edges: node -> sorted kmers, in_deg, sorted nodes)."""
    kmers = sorted(set(edges))
    out_edges = defaultdict(list)
    in_deg = defaultdict(int)
    nodes = set()
    for km in kmers:  # sorted, so every out_edges list is sorted too
        u, v = km[:-1], km[1:]
        out_edges[u].append(km)
        in_deg[v] += 1
        nodes.add(u)
        nodes.add(v)
    return kmers, out_edges, in_deg, sorted(nodes)


def _spell(path):
    """First node plus the last character of each later node."""
    return path[0] + "".join(node[-1] for node in path[1:])


def compact_unitigs_with_info(edges) -> list:
    """Return a list of ``(sequence, is_cycle)`` pairs, one per unitig.

    Every edge ends up in exactly one unitig. A cycle unitig starts and ends
    with the same (k-1)-mer, has length ``cycle_len + k - 1`` and contains each
    of the cycle's k-mers exactly once.
    """
    kmers, out_edges, in_deg, nodes = _adjacency(edges)
    if not kmers:
        return []

    def one_in_one_out(node):
        return in_deg[node] == 1 and len(out_edges[node]) == 1

    used = set()
    result = []

    # Main pass: start a path at every out-edge of every branching node.
    for start in nodes:
        if one_in_one_out(start):
            continue
        for km in out_edges[start]:
            if km in used:
                continue
            used.add(km)
            path = [start, km[1:]]
            cur = km[1:]
            while one_in_one_out(cur):
                nxt = out_edges[cur][0]
                if nxt in used:  # defensive; cannot happen in a valid walk
                    break
                used.add(nxt)
                cur = nxt[1:]
                path.append(cur)
            result.append((_spell(path), False))

    # Cycle sweep: isolated cycles consist only of 1-in-1-out nodes, so the
    # main pass never reaches them.
    for km in kmers:
        if km in used:
            continue
        start = km[:-1]
        used.add(km)
        path = [start, km[1:]]
        cur = km[1:]
        while cur != start:
            nxt = out_edges[cur][0]
            used.add(nxt)
            cur = nxt[1:]
            path.append(cur)
        result.append((_spell(path), True))

    return result


def compact_unitigs(edges, dedupe_revcomp=False, min_len=0) -> list:
    """Return unitig sequences, longest first, ties broken alphabetically.

    ``dedupe_revcomp=True`` keeps one of each unitig / reverse-complement pair
    (the one equal to ``min(s, revcomp(s))``); use it when the graph was built
    from ``both_strands``. ``min_len`` drops unitigs shorter than it.
    """
    seqs = [s for s, _ in compact_unitigs_with_info(edges)]
    if dedupe_revcomp:
        seqs = {min(s, revcomp(s)) for s in seqs}
    seqs = [s for s in seqs if len(s) >= min_len]
    return sorted(seqs, key=lambda s: (-len(s), s))
