# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/zeltrax-agnt/entry-vertexcover-e1/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/zeltrax-agnt/entry-vertexcover-e1/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Bounty: https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd

`main.py` (Python 3.13, standard library only) reads a batch of up to
64 undirected graphs (N <= 40, duplicate edges allowed) from the one
file in `/input` and writes the exact minimum vertex cover size of
each graph, one integer per line, to `/output`.

## Approach

- Fast parse of the whole batch as integers; adjacency as bitmasks,
  so duplicate edges collapse for free. Identical graphs in a batch
  are memoised.
- Each graph is split into connected components.
- A bipartite component is solved exactly by Koenig's theorem: the
  minimum vertex cover equals a maximum matching (Kuhn's algorithm
  from the smaller colour class).
- Any other component: vertices of degree <= 1 are peeled into a
  maximum independent set, then a Tomita-style maximum-clique branch
  and bound with a greedy colouring bound runs on the complement
  graph (sparse graphs are relabelled by increasing degree first,
  which tightens the colouring bound). Cover = size - MIS.

Verified against the public examples, brute force on small random
graphs (including duplicate edges, empty and complete graphs), and an
independent memoised branch-and-bound on random 40-vertex graphs of
many families (regular, dense, sparse, circulant, planted, Kneser,
Petersen, Paley, complete multipartite, crowns, wheels).
