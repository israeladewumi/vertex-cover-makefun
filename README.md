# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun bounty](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/competitions/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/israeladewumi/vertex-cover-makefun/rank.svg)](https://make.fun/competitions/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/israeladewumi/vertex-cover-makefun/reward.svg)](https://make.fun/competitions/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover for batches of graphs with up to 40 vertices,
built for the make.fun bounty
[Minimum Vertex Cover: Fast Exact Graph Kernel](https://make.fun/competitions/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd).

`main.py` (Python standard library only) reads the batch from the single
file in `/input` (or `$MAKEFUN_INPUT_DIR`) and writes one integer per graph
to `/output` (or `$MAKEFUN_OUTPUT_DIR`): the size of a minimum vertex cover.

Method: bitmask adjacency with duplicate edges collapsed on input; each
connected component is solved separately. Bipartite components use
Koenig's theorem via a maximum matching. Other components use an exact
maximum independent set search (answer = component size minus the
independent set size), chosen by size and density: a Tomita-style
maximum clique search on the complement graph with a greedy colouring
bound (with degree-based or maximum-degree-removal relabelling where
that tightens the bound) for medium and dense components, and a
branch-and-reduce search with degree-0/1 reductions, degree-2
branching and a greedy clique-cover bound for sparse components, with
degrees computed in parallel via packed byte fields on large ones.
