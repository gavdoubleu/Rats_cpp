import numpy as np


def random_sparse_graph(n_nodes, avg_degree=3, seed=42):
    """Generate a connected undirected random graph with ~avg_degree edges per node."""
    rng = np.random.default_rng(seed)
    adj = [set() for _ in range(n_nodes)]

    # Ensure connectivity via a random spanning tree
    nodes = list(range(n_nodes))
    rng.shuffle(nodes)
    for new_node_pos in range(1, n_nodes):
        parent_node = nodes[int(rng.integers(0, new_node_pos))]
        adj[nodes[new_node_pos]].add(parent_node)
        adj[parent_node].add(nodes[new_node_pos])

    # Add random extra edges until target average degree is approximately met
    target_edges = int(avg_degree * n_nodes / 2)
    current_edges = sum(len(a) for a in adj) // 2
    attempts = 0
    while current_edges < target_edges and attempts < 10_000:
        source_node = int(rng.integers(0, n_nodes))
        target_node = int(rng.integers(0, n_nodes))
        if source_node != target_node and target_node not in adj[source_node]:
            adj[source_node].add(target_node)
            adj[target_node].add(source_node)
            current_edges += 1
        attempts += 1

    return adj
