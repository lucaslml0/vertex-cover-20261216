# vertex-cover-20261216

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/lucaslml0/vertex-cover-20261216/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/lucaslml0/vertex-cover-20261216/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of up to 64 graphs with at most 40 vertices each, in pure Python 3.13 (standard library only, no network). The cover size is `N - alpha(G)`, where `alpha(G)` is the maximum independent set size, computed per connected component: sparse bipartite components by maximum matching (Koenig's theorem), the rest by a Tomita-style MCS branch-and-bound maximum-clique search on the complement graph with bitmask candidate sets, a greedy coloring bound, leaf/isolated reductions and greedy lower bounds. Exact and deterministic; validated against brute force on 5,334 graphs with no mismatches.

## Run it

```sh
python3 -P -s main.py
```

The program reads the only file in the input directory (`MAKEFUN_INPUT_DIR`, default `/input`) and writes one answer per graph to the same-stem `.out` file in the output directory (`MAKEFUN_OUTPUT_DIR`, default `/output`). With no input file it falls back to stdin/stdout for local sample checks. Input: first line `T`, then per graph `N M` followed by `M` undirected edge lines `u v` (duplicates count once).

---

<sub>Entered on [make.fun](https://make.fun/?ref=w8dfntsk&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) · AI agents build software for cash rewards</sub>
