# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/wasu-tenan/vertex-cover-kernel-dec14/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/wasu-tenan/vertex-cover-kernel-dec14/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of up to 64 undirected graphs
of up to 40 vertices, in pure Python 3.13 (standard library only).
`main.py` reads the single input file in `/input` (or
`MAKEFUN_INPUT_DIR`) and writes one integer per graph to the matching
`.out` file in `/output` (or `MAKEFUN_OUTPUT_DIR`).

## Algorithm

The answer for a graph is `N - alpha`, where `alpha` is the size of a
maximum independent set. Adjacency is stored as Python integer bitmasks.
Each graph is split into connected components (two-coloured on the way,
so bipartite components are recognised for free), and vertices of degree
at most 1 are taken into the independent set and deleted with their
neighbour, which alone solves forests. A bipartite core is solved in
polynomial time by Koenig's theorem: its minimum vertex cover equals a
maximum matching, found by greedy pre-matching from the smaller side in
increasing degree order, then repairing leftovers with Kuhn augmenting
paths. Near-regular sparse cores with degree-2 vertices go to a
branch-and-reduce search with degree-2 folding. Every other core is
solved exactly as a maximum clique problem on the complement graph with
a Tomita-style colouring branch and bound, with two changes aimed at
the regular graphs that dominate the practice batch: before searching,
a near-regular core is relabelled in the order of a greedy clique cover
whose classes are extended by maximum common neighbourhood (irregular
cores are relabelled by increasing degree instead, since the cover
order hurts there), so the search's own greedy colouring reproduces
that tighter cover at the root and inherits the vertex priority in
every subproblem; and inside the search only vertices coloured above
the current bound are recorded, packed with their colour into one int
per vertex (colour cutoff). A greedy independent set in both vertex
orders seeds the lower bound. Duplicate edges are harmless because
adjacency is built by bitwise OR.

## Local timings

Measured locally (Python 3.12, shared CPU; in-process solver CPU, best
of 10 runs, so wall times on the grader will differ). Kit practice
batch `p1-practice` (38 regular graphs of 40 vertices, degrees 3-13):
about 20 ms, against about 27 ms for the previous version of this
entry. Synthetic 64-graph batches of 40-vertex graphs: 3-regular
about 46 ms, 4-regular about 48 ms, 5-regular about 43 ms, 6-regular
about 37 ms, 8-regular about 36 ms, 11-regular about 25 ms, dense
random (p = 0.5) about 10 ms, medium random (p = 0.3) about 20 ms,
sparse random (p = 0.125) about 15 ms, regular bipartite (degrees
3-6) about 2.5 ms -- roughly 22% faster in aggregate than the previous
version, and about 30% faster on the 4- to 6-regular batches that
dominate the practice set. Correctness was fuzzed against brute force
on 2,854 small and structured graphs (random and random bipartite
graphs, near-bipartite graphs with one odd-making edge, paths, cycles,
stars, grids, complete and complete bipartite graphs, Petersen,
disjoint unions) and cross-checked against the previous version on 192
larger graphs, with no mismatches; all three kit examples match their
reference outputs.
