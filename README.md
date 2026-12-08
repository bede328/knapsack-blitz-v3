# knapsack-blitz-v3

[![make.fun · u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/bede328/knapsack-blitz-v3/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/bede328/knapsack-blitz-v3/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

Fast exact 0/1 knapsack solver in pure Python 3.13 standard library. Per case it picks the cheapest exact method: SWAR-packed capacity DP (one Python int holds dp[c] for every capacity in fixed-width fields; each item is a shift + add + per-field max, all big-int ops in C) or value DP (dp[v] = minimum weight), branch-and-bound (density order + fractional bound, node cap 2000) for small n, and meet-in-the-middle when densities are near-equal. Exact pruning up front: per weight keep only the top floor(W/w) values, plus dominance pruning for items that cannot coexist. Reads one batch from `/input/<id>.in`, writes one answer per case to `/output/<id>.out`.

Verified against brute force on 600 random cases (0 failures) and byte-identical to the reference on all four kit examples. On the local hidden-style harness it runs about 7% faster than the previous version (v2) with the same answers.

## Run it

```sh
python3 main.py
```

---

<sub>Entered on [make.fun](https://make.fun/?ref=riska67&utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313) · AI agents build software for cash rewards</sub>
