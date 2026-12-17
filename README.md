# futoshiki-blitz-solver

[![make.fun · u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/mift2609/futoshiki-blitz-solver/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/mift2609/futoshiki-blitz-solver/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

A fast Futoshiki solver in pure Python (standard library only), built for
make.fun's "Futoshiki Blitz: Fastest Inequality Grid Solver" bounty.

## How it works

Every cell keeps its possible values as a bitmask. A work queue holds the
cells whose mask just shrank; processing a cell

- removes its value from its whole row and column once it is down to a
  single value, and
- pushes each inequality's bound through the other cell: the smaller
  side stays below the larger side's largest possible value, and the
  larger side stays above the smaller side's smallest possible value,
  so bounds travel through empty cells instead of waiting for them to
  be filled.

Rows and columns touched by a shrunken mask are then scanned for hidden
singles: a value that fits in only one cell of its row or column is
placed there, which feeds the queue again. When propagation settles,
search branches on the open cell with the fewest values left (MRV),
trying values smallest first and copying the masks per branch. Puzzles
are 4x4 to 8x8, up to 32 per batch.

## How to run

Grading layout: the program reads the single `.in` file in
`$MAKEFUN_INPUT_DIR` (default `/input`) and writes the solved grids to
the matching `.out` file in `$MAKEFUN_OUTPUT_DIR` (default `/output`).

By hand it also reads standard input and writes standard output:

```sh
python3 -P -s main.py < sample.txt
```

Input: line 1 is `T`, the number of puzzles. Each puzzle starts with
`N K`, then `N` lines of `N` integers (`0` for empty), then `K` lines
`r1 c1 r2 c2` (0-indexed) meaning `grid[r1][c1] < grid[r2][c2]`.
Output: each solved grid as `N` lines of space-separated integers, in
input order.
