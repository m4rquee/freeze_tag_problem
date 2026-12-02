import networkx as nx


def compact_time_bounds(weights, upper):
    """Find lower bounds and candidate arcs for each possible first child."""
    n = len(weights)
    nonroots = range(1, n)
    graph = nx.DiGraph()
    graph.add_nodes_from(nonroots)
    graph.add_weighted_edges_from((u, v, weights[u][v]) for u in nonroots for v in nonroots if u != v)
    min_travel = min((w for _, _, w in graph.edges(data='weight')), default=0)
    min_extra_hops = max(0, (n - 1).bit_length() - 1)

    bounds = {}
    makespan_bounds = {}
    for first in nonroots:
        arrival = weights[0][first]
        growth_bound = arrival + min_travel * min_extra_hops
        if growth_bound > upper: continue
        distances = nx.single_source_dijkstra_path_length(graph, first, cutoff=upper - arrival)
        if len(distances) != n - 1: continue
        bounds[first] = [0] + [arrival + distances[v] for v in nonroots]
        makespan_bounds[first] = max(growth_bound, max(bounds[first]))

    arcs = [(0, first) for first in bounds]
    if bounds:
        for u in nonroots:
            # When v is the first child it already has the source as its parent.
            earliest, first = min((times[u], r) for r, times in bounds.items())
            earliest_other = min((times[u] for r, times in bounds.items() if r != first), default=upper + 1)
            for v in nonroots:
                if u == v: continue
                arrival = (earliest_other if v == first else earliest) + weights[u][v]
                if arrival <= upper:
                    arcs.append((u, v))

    return bounds, makespan_bounds, arcs


def compact_degree_bounds(weights, upper, degrees):
    """Bound activation times when the root can have multiple children or some nodes are leaves."""
    n = len(weights)
    graph = nx.DiGraph()
    graph.add_nodes_from(range(n))
    graph.add_weighted_edges_from((u, v, weights[u][v]) for u in range(n) if degrees[u] > 0
                                  for v in range(1, n) if u != v and weights[u][v] <= upper)
    distances = nx.single_source_dijkstra_path_length(graph, 0, cutoff=upper)
    if len(distances) != n:
        return None, []
    arcs = [(u, v) for u, v in graph.edges if distances[u] + weights[u][v] <= upper]
    return [distances[v] for v in range(n)], arcs


def filter_parent_arcs(n, arcs, degrees=None):
    """Keep the arcs that can participate in a full parent assignment."""
    if n == 1:
        return []
    if degrees is None:
        degrees = [1] + [2] * (n - 1)

    source, sink, nonroots = 2 * n, 2 * n + 1, 2 * n + 2
    graph = nx.DiGraph()
    graph.add_edge(source, 0, capacity=degrees[0])
    # Covering all n - 1 children must use at least one of the source's slots.
    graph.add_edge(source, nonroots, capacity=n - 2)
    graph.add_edges_from((nonroots, u, {'capacity': degrees[u]}) for u in range(1, n))
    graph.add_edges_from((n + v, sink, {'capacity': 1}) for v in range(1, n))
    graph.add_edges_from((u, n + v, {'capacity': 1}) for u, v in arcs)
    residual = nx.algorithms.flow.preflow_push(graph, source, sink)
    if residual.graph['flow_value'] < n - 1:
        return None

    # An unused arc can enter another maximum flow exactly when it lies on a residual cycle.
    available = nx.DiGraph()
    available.add_nodes_from(residual)
    available.add_edges_from((u, v) for u, v, edge in residual.edges(data=True)
                             if edge['flow'] < edge['capacity'])
    component = {v: i for i, group in enumerate(nx.strongly_connected_components(available)) for v in group}
    return [(u, v) for u, v in arcs if residual[u][n + v]['flow'] > 0 or component[u] == component[n + v]]
