import argparse

from ortools.sat.python import cp_model

from src.cp.utils.utils import *
from src.cp.utils.plotting import plot_solution
from src.cp.utils.instance import read_tsplib_2d_graph
from src.cp.solving.solvers import Solution, gap_percentage, solve_bdmhst_compact, solve_ftp_inner

# Setup:
parser = argparse.ArgumentParser(description='Solve freeze-tag on a square grid with compact CP-SAT.')
parser.add_argument('seconds', type=int, help='CP-SAT search time limit')
parser.add_argument('grid_size', type=int, help='Number of cells per side, e.g. 4 for a 4 by 4 grid')
args = parser.parse_args()
if args.grid_size < 1:
    parser.error('grid_size must be positive')

MAX_TIME = args.seconds
grid_size = args.grid_size
TOTAL_TIME = MAX_TIME
space, factor = read_tsplib_2d_graph(grid_size)
to_orig = space.delta / factor
source = 0

# Print instance info:
print('Freeze-Tag instance information:')
print(f'\tTime limit = {MAX_TIME}s')
print(f'\tGrid size = {grid_size} x {grid_size}')
print('\tNumber of nodes =', space.n)
print('\tSource =', source)

# Upper level discretized BDMHST solving:
d_names, d_coords, d_degrees, grid_map = discretize(space.coords, grid_size)
d_n = len(d_names)
d_space = space[d_names]
d_sol_edges, d_UB = greedy_solution(source, d_space, degrees=d_degrees)

# Print upper level instance info:
print('Upper level discretized BDMHST information:')
print('\tNumber of nodes =', d_n)
print('\tModel = compact CP-SAT')

d_bdmhst = solve_bdmhst_compact(d_names, d_space, d_degrees, MAX_TIME, 0, d_UB, True, d_sol_edges)

if d_bdmhst.status != cp_model.FEASIBLE and d_bdmhst.status != cp_model.OPTIMAL:
    exit('Could not find any solution to the upper level discretization!')

# Upper level discretized BDMHST solution:
print('Upper level discretized BDMHST solution:')
d_depth = d_bdmhst.solver.Value(d_bdmhst.depth)
print(f'  number of nodes: {d_n}')
print(f'  solution height: {to_orig * d_depth:.2f}')

d_sol_edges = []
for u in range(d_n):
    for v in range(1, d_n):
        if u == v: continue
        if d_bdmhst.solver.Value(d_bdmhst.x_e[u][v]):
            d_sol_edges.append((d_names[u], d_names[v]))
d_tree = nx.DiGraph()
d_tree.add_nodes_from(d_names)
d_tree.add_edges_from(d_sol_edges)
d_hop_depth = calc_depth(source, d_tree)
print(f'  hop depth      : {d_hop_depth}\n')

# Inner FTPs solving:
MAX_TIME -= d_bdmhst.solver.WallTime()
sol_edges = []
_, MAX_TIME = solve_ftp_inner(sol_edges, d_tree, source, space, grid_map, MAX_TIME, compact=True)
print(f'Finished solving all inner cell problems with {MAX_TIME:.1f}s out of {TOTAL_TIME:.1f}s remaining...')
tree = nx.DiGraph(sol_edges)  # full solution tree
tree.add_node(source)

makespan = calc_height(source, tree, space)
hop_depth = calc_depth(source, tree)
source_radius = radius(source, space)
biggest_cell = max_cluster_radius(space, d_names, grid_map)
d_lb = d_depth - d_hop_depth * biggest_cell  # todo: only count the cells that were actually expanded
# The discretized tree height is an estimate, so use a separate lower bound for the gap.
lb = max(source_radius - (space.n - 2), min_dist(space) * ceil(log2(space.n))) if space.n > 1 else 0

# Final solution:
_, UB = greedy_solution(source, space)
print('\nFreeze-Tag solution:')
print(f'  number of nodes  : {space.n}')
print(f'  solution makespan: {to_orig * makespan:.2f}')
print(f'  source radius    : {to_orig * source_radius:.2f}')
print(f'  d_lower estimate : {to_orig * d_lb:.2f}')
print(f'  gap              : {gap_percentage(makespan, lb):.2f}%')
print(f'  greedy gap       : {gap_percentage(UB, lb):.2f}%')
print(f'  hop depth        : {hop_depth}')
print(f'  time to solve    : {TOTAL_TIME - MAX_TIME:.2f}s')

# Solution plotting:
node_colors = ['black' if source != node else 'red' for node in tree.nodes]
d_node_colors = ['white' if source != node else 'red' for node in d_names]

upper_solution = Solution(d_tree, d_node_colors)
solution = Solution(tree, node_colors)
plot_solution('dot', space, solution, upper_solution, grid_size)
