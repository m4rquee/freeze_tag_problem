from itertools import product
from random import Random
import unittest

import networkx as nx
from ortools.sat.python import cp_model

from src.cp.solving.ftp_compact import filter_parent_arcs
from src.cp.solving.solvers import solve_ftp_compact
from src.cp.utils.metric_space import L2Norm
from src.cp.utils.utils import greedy_solution


def parent_assignments(n, arcs):
    for assignment in product(*([u for u, child in arcs if child == v] for v in range(1, n))):
        if assignment.count(0) != 1 or any(assignment.count(u) > 2 for u in range(1, n)):
            continue
        yield list(zip(assignment, range(1, n)))


def tree_times(n, arcs, dist):
    tree = nx.DiGraph()
    tree.add_nodes_from(range(n))
    tree.add_weighted_edges_from((u, v, dist(u, v)) for u, v in arcs)
    return nx.single_source_dijkstra_path_length(tree, 0)


def exhaustive_optimum(n, dist):
    if n == 1:
        return 0
    arcs = [(u, v) for u in range(n) for v in range(1, n) if u != v]
    schedules = (tree_times(n, edges, dist) for edges in parent_assignments(n, arcs))
    return min(max(times.values()) for times in schedules if len(times) == n)


class CompactFreezeTagTests(unittest.TestCase):
    def test_parent_filter_matches_exhaustive_support(self):
        rng = Random(81)
        cases = [(4, [(0, 1), (2, 1), (1, 2), (1, 3)]),
                 (5, [(0, 1), (1, 2), (1, 3), (1, 4)])]
        for n in range(2, 7):
            for _ in range(10):
                cases.append((n, [(u, v) for u in range(n) for v in range(1, n)
                                  if u != v and rng.random() < 0.55]))

        for n, arcs in cases:
            with self.subTest(n=n, arcs=arcs):
                support = {edge for assignment in parent_assignments(n, arcs) for edge in assignment}
                filtered = filter_parent_arcs(n, arcs)
                if support:
                    self.assertEqual(set(filtered), support)
                else:
                    self.assertIsNone(filtered)

    def test_compact_optima_and_too_short_horizons(self):
        rng = Random(73)
        spaces = [L2Norm([(0, 0)]), L2Norm([(0, 0)] * 5),
                  L2Norm([(0, 0), (0, 0), (0.019, 0), (0.038, 0), (0.06, 0)])]
        for n in range(2, 7):
            for _ in range(5):
                spaces.append(L2Norm([(rng.randrange(8), rng.randrange(8)) for _ in range(n)], delta=0.5))

        for space in spaces:
            n = space.n
            greedy, upper = greedy_solution(0, space)
            optimum = exhaustive_optimum(n, space)
            for cuts in (False, True):
                with self.subTest(coords=space.coords, cuts=cuts):
                    result = solve_ftp_compact(list(space), space, 10, 0, upper, init_sol=greedy,
                                               extended_cuts=cuts)
                    self.assertEqual(result.status, cp_model.OPTIMAL)
                    self.assertEqual(result.solver.Value(result.depth), optimum)
                    edges = [(u, v) for u in space for v in range(1, n) if result.solver.Value(result.x_e[u][v])]
                    self.assertEqual(len(edges), n - 1)
                    self.assertEqual(sum(u == 0 for u, _ in edges), n > 1)
                    self.assertTrue(all(sum(u == v for u, _ in edges) <= 2 for v in range(1, n)))
                    times = tree_times(n, edges, space)
                    self.assertEqual(times, {v: result.solver.Value(result.d_v[v]) for v in space})
                    self.assertEqual(max(times.values()), optimum)
            if optimum > 0:
                with self.subTest(coords=space.coords, upper=optimum - 1):
                    result = solve_ftp_compact(list(space), space, 10, 0, optimum - 1)
                    self.assertEqual(result.status, cp_model.INFEASIBLE)

    def test_rejects_disconnected_zero_length_cycle(self):
        space = L2Norm([(0, 0)] * 5)
        result = solve_ftp_compact(list(space), space, 10, 0, 0, extended_cuts=False)
        self.assertEqual(result.status, cp_model.OPTIMAL)
        for u, v in ((0, 1), (2, 3), (3, 4), (4, 2)):
            result.model.Add(result.x_e[u][v] == 1)
        self.assertEqual(result.solver.Solve(result.model), cp_model.INFEASIBLE)


if __name__ == '__main__':
    unittest.main()
