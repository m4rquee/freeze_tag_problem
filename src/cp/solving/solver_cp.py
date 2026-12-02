from matplotlib import pyplot as plt
from ortools.sat.python import cp_model

from src.cp.utils.instance import *
from src.cp.utils.cli import read_arguments
from src.cp.utils.plotting import plot_solution
from src.cp.solving.solvers import get_solution, solve_ftp
from scripts.bin_tree_gen import generate_trees


def run(space, log=True, index=None):
    source = 0
    sol_edges, UB = greedy_solution(source, space)
    source_radius = radius(source, space)

    min_edge = min_dist(space)
    LB = max(source_radius, min_edge * ceil(log2(space.n)))
    if log:
        # Print instance info:
        print('Freeze-Tag instance information:')
        print(f'\tTime limit = {MAX_TIME}s')
        print('\tNumber of nodes =', space.n)
        print('\tSource =', source)
        print(f'\tSource radius = {DELTA * source_radius:.2f}')
        print(f'\tGreedy bound = {DELTA * UB:.2f}')
        print(f'\tLower bound = {DELTA * LB:.2f}')
        print(f'\tInitial gap = {100 * (UB - LB) / LB:.2f}%')

    # FTP solving:
    names = list(space)
    bdmhst = solve_ftp(names, space, MAX_TIME, LB, UB, log, sol_edges)

    if bdmhst.status == cp_model.FEASIBLE or bdmhst.status == cp_model.OPTIMAL:
        return get_solution(space, bdmhst, log, DELTA * source_radius, index)
    else:
        print('No solution found.')


if __name__ == '__main__':
    # Setup:
    MAX_TIME, TYPE = read_arguments(int, str)
    instance, *args = TYPE.split('-')
    diff = 0
    if instance == 'all':
        n = int(args[0])
        d = int(args[1]) if len(args) > 1 else 2
        count = {}
        trees = generate_trees(n, count, d, True)
        to_print = 3
        for i, tree in enumerate(trees, start=1):
            if i % 100 != 0: continue
            space = GraphDist()
            space.init_from_graph(tree)
            solution, worked, curr_diff = run(space, False, f'{i}')
            diff = max(diff, curr_diff)
            percentage = i / count[0]
            if i % 100 == 0: print(f'Solved {i} instances. {percentage * 100:.2f}% done...', end='\r', flush=True)
            if not worked and to_print:
                to_print -= 1
                plot_solution('dot', space, solution, None, None, f'out{d}/err-tree-{n}-{i}.png')
                plt.close()
            if diff == 6:
                plot_solution('dot', space, solution, None, None, f'out{d}/diff-tree-{n}-{i}.png')
                plt.close()
                break
        print('\nMax diff:', diff)
    else:
        space = get_instance(TYPE)
        solution = run(space)
        plot_solution('dot', space, solution, None, None, True)
