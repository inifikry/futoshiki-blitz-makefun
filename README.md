[![make.fun · u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/inifikry/futoshiki-blitz-makefun/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/inifikry/futoshiki-blitz-makefun/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

# Futoshiki Blitz Solver

A fast exact solver for batches of Futoshiki puzzles (grid sizes 4 to 8),
written in pure Python 3.13 with no dependencies beyond the standard
library.

## How it works

Each cell's remaining candidate values are kept as a bitmask. A work queue
drives constraint propagation to a fixed point:

- When a cell is reduced to a single value, that value is removed from
  every other cell in its row and column.
- Every inequality `a < b` pushes bounds through both cells even while
  they are still empty: `b` must exceed the smallest value left in `a`,
  and `a` must stay below the largest value left in `b`. Because the
  trimmed cell is re-queued, bounds travel along whole inequality chains.
- Values that fit in only one cell of a row or column (hidden singles)
  are assigned, re-checking only the rows and columns that changed.

Search branches on the open cell minimizing candidates divided by a
learned weight (dom/wdeg): weights start at each cell's inequality degree
and grow for cells whose propagation runs into a contradiction, so the
search focuses on the cells that keep causing failures. Domain masks are
copied for each guess. Every puzzle has exactly one solution, so the
first complete grid found is the answer.

## Running

The program reads the batch from the single `.in` file in
`MAKEFUN_INPUT_DIR` (default `/input`) and writes the solved grids to the
matching `.out` file in `MAKEFUN_OUTPUT_DIR` (default `/output`). With no
input file present it reads standard input and writes standard output, so
it can also be checked by hand:

```
python3 main.py < sample.txt
```
