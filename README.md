# Minimum Vertex Cover: Leaf-Strip + König + BBMC Kernel

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/renprayoga/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/renprayoga/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of up to 64 undirected
graphs with at most 40 vertices each, in pure Python (standard library
only). The program reads the batch from `/input/<id>.in` and writes one
integer per graph to `/output/<id>.out`.

## How it works

Minimum vertex cover = N − maximum independent set, and adjacency is
kept as Python-int bitmasks throughout. Per graph:

- **Bipartite graphs** (forests, grids, crowns, complete bipartite, …)
  are solved exactly by König's theorem: the answer is the size of a
  maximum matching, found with Kuhn augmenting paths after a bitmask
  two-colouring check that exits as soon as a conflict appears.
- **Sparse graphs with leaves** are kernelised first: a leaf always
  belongs to some maximum independent set, so degree ≤ 1 vertices are
  stripped (taking the leaf, removing its neighbour) until only a
  core remains. Remaining components are solved apart — bipartite
  cores again by König, small cores by a bounded search tree that
  branches include/exclude on a maximum-degree vertex.
- **Everything else** (dense and regular graphs) goes to BBMC: a
  bitmask branch-and-bound maximum-clique search on the complement
  graph, bounded by a greedy colouring whose colour classes are
  bitmasks, and seeded with a greedy minimum-degree independent set
  so the bound prunes from the first node.

Duplicate or reversed edge lines collapse naturally in the bitmasks,
isolated vertices never enter a cover, and every answer is exact —
no greedy or heuristic result is ever returned.
