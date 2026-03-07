import networkx as nx
import networkx.algorithms.isomorphism as iso


def _single_node_tree():
    G = nx.DiGraph()
    G.add_node(0)
    G.graph['root'] = 0
    return G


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


def remove_mirror(tree_list):
    seen = set()
    for T in tree_list:
        for S in seen:
            isomorphism = iso.rooted_tree_isomorphism(S, S.graph['root'], T, T.graph['root'])
            if isomorphism: continue
        seen.add(T)
        yield T


def generate_unlabeled_binary_trees(n):
    """
    Generator for unlabeled rooted binary trees with n nodes.

    Parameters
    ----------
    n : int
        Number of nodes (>=1)

    Yields
    ------
    networkx.DiGraph
    """
    if n < 1: raise ValueError('n must be >= 1')

    memo = {}

    def gen_ordered(k):
        """Generate ordered binary trees with k nodes."""
        if k in memo:
            for g in memo[k]:
                yield g
            return

        trees = []
        if k == 1:
            trees.append(_single_node_tree())
        else:
            for left_size in range(k):
                right_size = k - 1 - left_size
                if right_size < left_size: break

                left_trees = [None] if left_size == 0 else list(gen_ordered(left_size))
                right_trees = [None] if right_size == 0 else list(gen_ordered(right_size))

                for L in left_trees:
                    for R in right_trees:
                        G = nx.DiGraph()
                        G.add_node(0)
                        next_id = 1

                        if L is not None:
                            Lc = _copy_with_offset(L, next_id)
                            next_id += len(L.nodes())
                            G.update(Lc)
                            G.add_edge(0, Lc.graph['root'])

                        if R is not None:
                            Rc = _copy_with_offset(R, next_id)
                            next_id += len(R.nodes())
                            G.update(Rc)
                            G.add_edge(0, Rc.graph['root'])

                        G.graph['root'] = 0
                        G = _relabel_to_range(G)
                        trees.append(G)

        memo[k] = trees  # list(remove_mirror(trees))
        print(f'Generated {len(trees)} trees of size {k}')
        yield from trees

    ret = []
    for tree in gen_ordered(n):
        if tree.degree(0) == 1: continue
        ret.append(tree)
    print(f'\nSolving {len(ret)} instances:')
    return ret
