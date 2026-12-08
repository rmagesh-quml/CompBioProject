def find_start(graph):
    start, end = None, None
    for node in graph["in_deg"]:
        diff = graph["out_deg"][node] - graph["in_deg"][node]
        if diff == 1:
            if start is not None:
                return None
            start = node
        elif diff == -1:
            if end is not None:
                return None
            end = node
        elif diff != 0:
            return None

    if start is None:
        for node in graph["out"]:
            start = node
            break
    return start


def all_connected(graph, start):
    seen = {start}
    stack = [start]
    while stack:
        node = stack.pop()
        for nxt, _ in graph["out"].get(node, []):
            if nxt not in seen:
                seen.add(nxt)
                stack.append(nxt)

    for node in graph["in_deg"]:
        if (graph["in_deg"][node] > 0 or graph["out_deg"][node] > 0) and node not in seen:
            return False
    return True


def eulerian_path(graph):
    start = find_start(graph)
    if start is None or not all_connected(graph, start):
        return None

    adj = {}
    for node in graph["out"]:
        adj[node] = []
        for nxt, count in graph["out"][node]:
            adj[node].append(nxt)

    stack = [start]
    path = []
    while stack:
        node = stack[-1]
        if adj.get(node):
            nxt = adj[node].pop()
            stack.append(nxt)
        else:
            path.append(stack.pop())

    path.reverse()
    seq = path[0]
    for node in path[1:]:
        seq += node[-1]
    return seq
