# Futoshiki Blitz — Fastest Inequality Grid Solver

[![make.fun](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/rinu2347-max/futoshiki-blitz/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/rinu2347-max/futoshiki-blitz/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

A fast Futoshiki solver in pure Python 3 (standard library only, single
file: `main.py`). It solves a batch of up to 32 puzzles of size
4×4 … 8×8: every row and column must contain `1..N` exactly once,
respecting the given values and all `grid[r1][c1] < grid[r2][c2]`
inequality constraints. Each puzzle has a unique solution.

## How to run

If `/input/*.in` files exist, each one is solved and written to
`/output/<id>.out` (and also printed to stdout):

```bash
python3 main.py
```

Otherwise it reads the batch from stdin and writes to stdout:

```bash
echo "1 4 6 0 0 0 0 3 0 0 0 4 0 0 0 0 0 0 0 0 0 0 1 0 1 0 2 0 2 0 3 1 2 1 3 2 3 2 2 3 1 3 0" | python3 main.py
# 1 2 3 4
# 3 4 1 2
# 4 3 2 1
# 2 1 4 3
```

Input format: first integer `T` (1..32); per puzzle `N K`, then `N`
rows of `N` integers (`0` = empty), then `K` lines `r1 c1 r2 c2`
(0-indexed) meaning `grid[r1][c1] < grid[r2][c2]`. Whitespace is free.
Output is `N` lines of space-separated integers per puzzle, with no
blank separator lines.

## Method

Built for speed on small boards (N ≤ 8, so ≤ 64 cells):

- **Bitmask domains.** Each cell's candidate set is a small int
  (bit `v-1` ⇔ value `v` still possible); every domain operation is a
  single integer op.
- **Inequality-chain bounds.** The longest chain of `<` constraints
  below/above each cell (DAG longest path) gives tight initial
  lower/upper bounds before search even starts.
- **Incremental propagation.** A work queue of cells whose domain
  just shrank. Processing a cell enforces arc consistency on its
  inequalities (cells below stay under its max, cells above stay over
  its min), singleton elimination across row/column peers, and
  hidden singles for exactly the values just removed. Only
  consequences of actual removals are examined, and a child search
  node starts the queue from the single branched cell, inheriting the
  parent's fully propagated domains — no full-board rescans.
- **MRV branching** (smallest domain first, degree tie-break) with
  value ordering guided by the inequality neighbourhood (small values
  first for cells that must sit below many others, and vice versa).
- **Two phases.** The plain search runs with a 400-node budget, which
  solves ordinary puzzles at full speed. Only if that budget is
  exhausted — a genuinely hard, near-minimal puzzle — does it restart
  with stronger branching: exact-cover style branching on a value
  that has fewer remaining homes in a row/column than the MRV cell
  has values, plus activity/dynamic-degree tie-breaking. On hard
  minimal 8×8 puzzles this roughly halves the search tree, while easy
  puzzles never pay for it.
- **Fast I/O.** Whole input parsed with `map(int, data.split())`,
  output assembled as one string and written once. Peers/units are
  precomputed once per board size and cached across the batch.

## Test results

Measured locally with Python 3.12.3 (the bounty runs Python 3.13).
Puzzles were generated from random Latin squares (dense/sparse
inequalities, few/many givens, `K = 0`, full givens, scrambled
whitespace); every output was validated against all row/column,
given, and inequality constraints.

| Test | Result |
| --- | --- |
| Official sample | exact match (stdin and file modes) |
| 72 puzzles per size, N = 4..8 (360 total, all modes) | all valid; worst single puzzle 3.3 ms |
| Batch T=32, 8×8 dense adjacent inequalities, 0–2 givens | median 46.5 ms, max 53.1 ms (10 trials) |
| Batch T=32, 8×8 many random-pair inequalities | median 48.3 ms, max 60.6 ms (10 trials) |
| Batch T=32, 8×8 half of adjacent inequalities, few givens | median 47.2 ms, max 55.1 ms (10 trials) |
| Batch T=32, mixed N = 4..8, scrambled whitespace | max 30.1 ms (10 trials) |
| 30 minimal unique-solution 8×8 puzzles (givens/inequalities removed until uniqueness would break; avg 3.5 givens, K ≈ 32) | mean 32.1 ms, worst 203 ms per puzzle |
| 20 minimal unique-solution 7×7 / 6×6 puzzles | mean 3.6 ms / 1.0 ms, worst 21 ms / 2.9 ms |

So a full T=32 batch of typical puzzles solves in roughly
**0.05 s**, far under the ~1.9 s per-test limit, and even a batch made
entirely of near-minimal unique 8×8 puzzles (the hardest kind we could
generate) stays around a second.

## License

MIT — see [LICENSE](LICENSE).
