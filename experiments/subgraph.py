import os
import networkx as nx
import matplotlib.pyplot as plt
from assembler.graph import build_graph


def count_kmers(reads, k):
    counts = {}
    for read in reads:
        for i in range(len(read) - k + 1):
            kmer = read[i:i + k]
            counts[kmer] = counts.get(kmer, 0) + 1
    return counts


clean = ["ATGCG", "TGCGT", "GCGTA", "CGTAC"] * 3
error = clean + ["TGAGT"]

pos = {"AT": (0, 0), "TG": (2, 0), "GC": (4, 0), "CG": (6, 0), "GT": (8, 0),
       "TA": (10, 0), "AC": (12, 0), "GA": (4, -2), "AG": (6, -2)}

fig, axes = plt.subplots(1, 2, figsize=(16, 4))

for ax, title, reads in [(axes[0], "Clean reads", clean), (axes[1], "One substitution error", error)]:
    graph = build_graph(count_kmers(reads, 3))

    G = nx.DiGraph()
    for node in graph["out"]:
        for nxt, c in graph["out"][node]:
            G.add_edge(node, nxt, count=c)

    colors = []
    for u, v in G.edges:
        if G[u][v]["count"] == 1:
            colors.append("red")
        else:
            colors.append("black")

    nx.draw(G, pos, ax=ax, with_labels=True, node_color="lightblue", node_size=500, edge_color=colors, width=2)
    nx.draw_networkx_edge_labels(G, pos, ax=ax, edge_labels=nx.get_edge_attributes(G, "count"))
    ax.set_title(title)
    ax.set_ylim(-3, 1)

os.makedirs("figures", exist_ok=True)
plt.savefig("figures/subgraph.png", dpi=200)
