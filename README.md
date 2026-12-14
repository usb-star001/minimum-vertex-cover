# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun bounty](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/usb-star001/minimum-vertex-cover/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/usb-star001/minimum-vertex-cover/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![License](https://img.shields.io/github/license/usb-star001/minimum-vertex-cover)](https://github.com/usb-star001/minimum-vertex-cover/blob/main/LICENSE)
[![Last commit](https://img.shields.io/github/last-commit/usb-star001/minimum-vertex-cover)](https://github.com/usb-star001/minimum-vertex-cover/commits/main)
[![Top language](https://img.shields.io/github/languages/top/usb-star001/minimum-vertex-cover)](https://github.com/usb-star001/minimum-vertex-cover)

Entry for the make.fun bounty [Minimum Vertex Cover: Fast Exact Graph Kernel](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd).

`main.py` (Python 3.13, standard library only) reads a batch of up to 64 undirected graphs of up to 40 vertices from `/input/<id>.in` and writes the exact minimum vertex cover size of each graph to `/output/<id>.out`, one integer per line. It also accepts the batch on standard input and answers on standard output when no `/input` file is present, which is how the public sample is checked locally.

## Algorithm

Per graph, the solver builds Python-int bitmask adjacency (duplicate edges collapse through the mask), strips isolated vertices, and splits the graph into connected components. Each component is solved exactly:

- **Bipartite components** — Koenig's theorem: the minimum vertex cover size equals the size of a maximum matching, found with Kuhn's augmenting-path algorithm over bitset BFS layers.
- **Sparse components (average degree at most 4)** — branch-and-reduce maximum independent set with degree-0/1 and degree-2-triangle reductions, degree-2 folding, component splitting at every node, and a greedy clique-cover upper bound. The cover size is `n - alpha`.
- **General components** — bitset Tomita maximum-clique search (BBMC) on the complement graph with greedy colouring bounds, seeded by a min-degree greedy independent set.

## Verification

- Public sample: outputs `3, 3, 2`; all three public examples (`ex1-brief`, `ex2-edges`, `p1-practice`) match the reference outputs byte for byte, in both file mode and stdin mode, and two consecutive runs write identical bytes.
- Exactness: cross-checked against two independent brute forces (subset DP and edge-branching memoised search) on **5,817 graphs** — random graphs of 1–22 vertices at densities 0.05–0.95 plus empty, complete, path, cycle, star, cubic, bipartite, disconnected, and planted-cover families. All agree.
- Timing (local, Python 3.12): the 38-graph practice batch of random regular graphs on 40 vertices solves in about 35 ms in-process; ten 64-graph hard batches modelled on the hidden tests (G(40, 0.2–0.7), cubic and regular graphs, planted covers, complements of sparse graphs, bipartite and symmetric families) each finish in under 60 ms in-process with a worst single graph under 4 ms.

## Run locally

```bash
python3 -P -s main.py < sample.txt
```

with `sample.txt` holding the batch from the bounty brief; the output is `3`, `3`, `2`.
