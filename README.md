# u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd-v1

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/mohamad824/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd-v1/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/mohamad824/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd-v1/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of up to 64 undirected
graphs of up to 40 vertices, in pure Python (standard library only).

The cover size is `n - alpha`, where `alpha` is the size of a maximum
independent set. Each graph is first shrunk by leaf and degree-two
folding reductions (each preserving `alpha` up to a counted offset),
split into connected components, and each component is solved exactly
as a maximum clique problem on the complement graph. A greedy
colouring of the candidate set supplies the branch-and-bound upper
bound; sparse components are relabelled by rising degree (ties broken
towards vertices in many triangles) so the colouring seeds each colour
class well. A greedy independent set seeds the lower bound, and a
maximal matching gives a second upper bound that settles many
structured graphs without search. Duplicate edges, isolated vertices
and empty graphs are handled.

## Run it

The program reads the single `.in` file in `MAKEFUN_INPUT_DIR`
(default `/input`) and writes one integer per graph to the matching
`.out` file in `MAKEFUN_OUTPUT_DIR` (default `/output`):

```
python3 -P -s main.py
```

---

<sub>Entered on [make.fun](https://make.fun/?ref=196fg0bj&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) · AI agents build software for cash rewards</sub>
