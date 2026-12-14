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
Each graph is split into connected components, and vertices of degree at
most 1 are taken into the independent set and deleted with their
neighbour (some maximum independent set contains such a vertex), which
alone solves forests. A bipartite core (grids, even cycles, complete
bipartite and regular bipartite graphs survive the leaf reduction) is
solved in polynomial time by Koenig's theorem: its minimum vertex cover
equals a maximum matching, found by two-colouring the core with bitmask
frontier expansion, greedily pre-matching from the smaller side in
increasing degree order, then repairing leftovers with Kuhn augmenting
paths; a same-side neighbour proves an odd cycle early, so
non-bipartite cores fall through almost for free. Each remaining core
is solved exactly as a maximum
clique problem on the complement graph with a Tomita-style branch and
bound: a greedy colouring of the complement (a partition of the core
into cliques of the original graph) bounds the search, vertices are
branched on in reverse colour order, and a greedy independent set seeds
the lower bound. When degrees vary widely the core is first relabelled
in increasing degree order, which tightens the colouring on irregular
graphs; on very sparse cores the degree-at-most-1 reduction also runs
inside the search. Near-regular cores of average degree at most 3.5 go
to a branch-and-reduce search instead, with degree-2 folding (a
degree-2 vertex and its two neighbours are replaced by one vertex, or
removed outright when they form a triangle), which is strong exactly
where the colouring bound is weak. Duplicate edges are harmless because
adjacency is built by bitwise OR.

## Local timings

Measured locally (Python 3.12, shared CPU; wall times include
interpreter start and CPU throttling, so they overstate grader CPU).
Kit public examples, in-process solver CPU: `ex1-brief` about 0.1 ms,
`ex2-edges` about 5-9 ms, `p1-practice` about 60-75 ms. Synthetic
64-graph batches of 40-vertex graphs, wall time over 3 runs each:
8-regular 279-299 ms, 4-regular 198-222 ms, 3-regular 187-197 ms,
dense random (p = 0.5) 108-170 ms, medium random (p = 0.3) 117-121 ms,
sparse random (mean degree 5) 94-112 ms -- all well under the 1.9 s
per-test cap. Bipartite 64-graph batches of 40-vertex graphs, in-process
CPU per batch: complete bipartite K20,20 about 6-10 ms, 3- and
4-regular bipartite about 9 ms, random bipartite (p = 0.25) about
9-13 ms, 5x8 grids about 10 ms -- the Koenig path makes the whole
bipartite class polynomial (cubic bipartite batches took about
53-77 ms through the folding search before). Correctness was fuzzed
against brute force on 2,681 small and structured graphs (random and
random bipartite graphs, near-bipartite graphs with one odd-making
edge, paths, cycles, stars, grids, complete and complete bipartite
graphs, Petersen, disjoint unions) with no mismatches, and all three
kit examples match their reference outputs.
