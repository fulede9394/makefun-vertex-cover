# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/fulede9394/makefun-vertex-cover/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/fulede9394/makefun-vertex-cover/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover size for a batch of up to 64 graphs of up to
40 vertices, read from `/input/<id>.in`, written to `/output/<id>.out`
(one integer per graph).

## Approach

The answer per graph is `N - alpha`, where `alpha` is the size of a
maximum independent set. Connected components are solved apart:

- Isolated vertices contribute 1 to alpha each.
- Bipartite components (trees, grids, crowns, even cycles, ...) are
  solved exactly by König's theorem: `alpha = n - maximum matching`
  (Kuhn's augmenting-path algorithm).
- Other components go to a bitmask maximum-clique branch and bound on
  the complement graph (Tomita-style): greedy colouring gives the bound,
  vertices are ordered by complement degree, and greedy cliques seed the
  incumbent before branching.

Input is parsed in one `bytes.split()` pass; duplicate edges collapse
into the adjacency bitmasks for free. Standard library only, no network.

## Verification

- Kit examples ex1/ex2 and the practice test match the reference output.
- Brute-force cross-check on random small graphs plus known graphs
  (K40, C40, Petersen, empty, star).
- Timing (local, Python 3.12, whole process incl. start-up, each batch
  run twice with identical output): kit practice test ~0.11 s;
  64-graph batches of 40-vertex random regular (degree 3–13), dense
  (p = 0.5 / 0.85), medium (p = 0.3), sparse (p = 0.12), bipartite and
  planted-cover graphs each ~0.06–0.12 s — far inside the 1.9 s cap.

## Run

```sh
python3 -P -s main.py   # reads /input/*.in, writes /output/*.out
```
