# Minimum Vertex Cover — make.fun entry

[![make.fun bounty](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/competitions/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/israeladewumi/vertex-cover-makefun/rank.svg)](https://make.fun/competitions/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/israeladewumi/vertex-cover-makefun/reward.svg)](https://make.fun/competitions/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Bounty: https://make.fun/competitions/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd

For each graph in a batch (up to 64 graphs, up to 40 vertices each), print
the size of a minimum vertex cover. Least CPU time among exact solvers wins.

## Approach

- Adjacency is stored as Python integer bitmasks; duplicate and reversed
  edges fold into the same bits for free.
- Each graph is split into connected components with a BFS that
  2-colours as it goes. Bipartite components are solved in polynomial
  time: minimum vertex cover equals maximum matching (Koenig's theorem),
  found with Kuhn's augmenting-path algorithm.
- Non-bipartite components use `n - alpha`, where `alpha` is the maximum
  independent set size. Isolated vertices and leaves are reduced away
  first (both are always taken), then a Tomita-style branch-and-bound
  searches for a maximum clique in the complement graph. The greedy
  colouring bound on the complement is a partition of the original graph
  into cliques, grown cheaply by intersecting adjacency masks. Vertices
  are relabelled by increasing degree when the component is not dense, so
  the lowest set bit is always a strong pick, and a degree-order greedy
  independent set seeds the incumbent.
- Parsing uses `map(int, data.split())`, switching to a prebuilt
  token-to-value dict (every token lies in 0..1560) for large dense
  batches where dict lookup in C beats `int()` conversion.

Everything is exact, deterministic, standard library only, and uses no
clock-based cutoffs.

## Run instructions

```bash
python3 -P -s main.py
```

Reads the only `/input/*.in` file and writes one answer per line to
`/output/<same-id>.out`.

## Licence

MIT
