from itertools import product

import networkx as nx


def partitions(n, l):
    """
    Generates all integer partitions of n with size at most l.
    Each partition is a list of integers in non-increasing order.
    """
    if n <= 0: return
    a = [0] * (n + 1)
    k = 1
    a[1] = n
    while k != 0:
        x = a[k - 1] + 1
        y = a[k] - 1
        k -= 1
        while x <= y:
            a[k] = x
            y -= x
            k += 1
        a[k] = x + y
        if k >= l: continue
        yield a[:k + 1] + [0] * (l - k - 1)


def _relabel_to_range(G):
    """Relabel nodes to 0..n-1 deterministically."""
    mapping = {old: i for i, old in enumerate(sorted(G.nodes()))}
    H = nx.relabel_nodes(G, mapping)
    H.graph['root'] = mapping[G.graph['root']]
    return H


def _copy_with_offset(G, offset):
    """Copy graph and shift node labels by offset."""
    mapping = {n: n + offset for n in G.nodes()}
    H = nx.relabel_nodes(G, mapping, copy=True)
    H.graph['root'] = mapping[G.graph['root']]
    return H


def generate_trees(n, count, degree=2, skip=True):
    """
    Generate ordered unlabeled rooted trees of max out-degree d with n nodes.
    """
    if n < 1: raise ValueError('n must be >= 1')

    memo = {0: [None], 1: [nx.empty_graph(1, create_using=nx.DiGraph)]}
    memo[1][0].graph['root'] = 0

    def ordered(k):
        """Generate ordered unlabeled rooted binary trees with k nodes."""
        if k in memo:
            yield from memo[k]
            return

        sizes = partitions(k - 1, degree)
        trees = []
        count[k] = 0

        for size in sizes:
            sub_trees = [ordered(s) for s in size]
            for children in product(*sub_trees):
                G = nx.empty_graph(1, create_using=nx.DiGraph)
                next_id = 1
                for child in children:
                    if child is None: break
                    H = _copy_with_offset(child, next_id)
                    next_id += H.number_of_nodes()
                    G.update(H)
                    G.add_edge(0, H.graph['root'])
                G = _relabel_to_range(G)
                G.graph['root'] = 0
                trees.append(G)
        memo[k] = trees
        count[k] = len(trees)
        print(f'Generated {count[k]} trees of size {k}')
        yield from trees

    ret = []
    for tree in ordered(n):
        if not skip or any(tree.out_degree(v) == degree for v in tree.nodes()):
            ret.append(tree)
    count[0] = len(ret)
    print(f'\nKept {len(ret)} instances;')
    return ret
