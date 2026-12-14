# Minimum Vertex Cover: Fast Exact Graph Kernel

Exact minimum vertex cover sizes for batches of up to 64 undirected
graphs (N <= 40), in pure Python 3 standard library.

[![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?ref=h379tqrk)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/karmilanerila/minimum-vertex-cover-fast-exact/rank.svg)](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?ref=h379tqrk)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/karmilanerila/minimum-vertex-cover-fast-exact/reward.svg)](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?ref=h379tqrk)

## Approach

The cover size is `N - alpha`, where `alpha` is the independence
number. The solver works on bitmask adjacency throughout:

- Reductions first: isolated and leaf vertices are forced into some
  maximum independent set, a degree-2 vertex in a triangle is forced,
  and any other degree-2 vertex is folded into its two neighbours.
- The surviving graph (minimum degree at least three) is split into
  connected components.
- Sparse components are checked for bipartiteness with a bitmask
  frontier expansion and finished exactly by Koenig's theorem
  (maximum matching via augmenting paths).
- Remaining components are solved as a maximum clique in the
  complement graph: Tomita-style branch and bound with greedy
  colouring bounds over integer bitmasks, seeded by a
  minimum-degree greedy independent set that usually already hits
  the optimum.

Input is read from the single `.in` file in `MAKEFUN_INPUT_DIR`
(falling back to `/input`), and answers are written one integer per
line to the matching `.out` file in `MAKEFUN_OUTPUT_DIR`
(falling back to `/output`).

## License

MIT. See [LICENSE](LICENSE).

Built for [make.fun](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?ref=h379tqrk).
