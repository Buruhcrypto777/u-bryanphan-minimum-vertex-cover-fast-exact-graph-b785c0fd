# Minimum Vertex Cover — fast exact kernel

[![make.fun bounty](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![make.fun rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Buruhcrypto777/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![make.fun reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Buruhcrypto777/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

For every graph in the batch, `main.py` prints the size of a smallest
vertex cover. The trick it leans on is the complement picture: delete
a largest independent set and what is left is a minimum cover, so the
program hunts for the independence number and subtracts.

## How it works

Vertices live in Python integers as bitmasks, so a neighbourhood is a
single big-int operation rather than a set. Before any searching, the
graph is shrunk by reductions that cannot destroy every optimum:
vertices of degree at most one are taken into the independent set,
degree-two vertices are either taken (when their neighbours touch) or
folded into a synthetic vertex that stands in for the neighbour pair,
and a degree-three vertex sitting on a triangle of neighbours is
taken as well. That kernelisation alone finishes trees, paths and
cycles, and strips most of the padding off sparse graphs.

The remaining kernel is split into connected components. Each one is
solved exactly as a maximum clique in the complement graph with a
colouring branch and bound in the style of Tomita: greedily colour the
candidates, branch from the highest colour downwards, and cut any
branch whose colour bound cannot beat the best clique found so far.
Tiny candidate sets that already form a clique are swallowed whole.

Input is read as raw bytes from the single file in the input
directory, tokenised in one C-level pass, and turned into adjacency
bitmasks edge by edge — repeated or reversed edges just set bits that
are already set. Answers go to the matching `.out` file, one integer
per line. Pure standard library, deterministic, no randomness.

## Checking it

The solver was verified against brute-force enumeration on tens of
thousands of small graphs (every graph up to six vertices, structured
families such as stars, paths, cycles, cliques and complete bipartite
graphs, and thousands of random graphs up to sixteen vertices at many
densities), and against an independent branch-and-bound on random
40-vertex graphs. The public examples reproduce their reference
outputs exactly.
