# Set Cover Blitz: Minimum Subsets in Least CPU

[![make.fun · u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![rank](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/Xt265147/makefun-set-cover/rank.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![reward](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/Xt265147/makefun-set-cover/reward.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)

Entry for the make.fun code bounty
[Set Cover Blitz: Minimum Subsets in Least CPU](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499):
exact minimum set cover for batches of instances (universe up to 40
elements, up to 64 subsets), least CPU time wins.

## Run

```sh
python3 main.py
```

On the grader it reads the batch from `/input/<id>.in` and writes one
answer per line (the minimum number of subsets, or `-1` if the
universe cannot be covered) to `/output/<id>.out`. With no such input
file it reads standard input and writes standard output instead, so
the brief's sample can be piped through it locally.

## Method

Subsets are Python-int bit masks. Dominated subsets are dropped and
elements are renumbered by increasing degree, so branching on the
lowest uncovered bit branches on a least-covered element. A greedy
cover gives an upper bound; lower bounds come from the largest
subset sizes, a packing of pairwise incompatible elements, and
fractional-packing dual weights built by water-filling (raise
element weights at rate 1/degree until a subset's weight budget is
tight, freeze its elements, repeat). Between the bounds, iterative
deepening runs a depth-first decision search pruned by the size
bound, the packing bound, and a memo of uncoverable masks.
