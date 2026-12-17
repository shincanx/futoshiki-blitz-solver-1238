# Futoshiki Blitz Solver

[![make.fun bounty](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/shincanx/futoshiki-blitz-solver-1238/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/shincanx/futoshiki-blitz-solver-1238/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

Entry for the make.fun bounty [Futoshiki Blitz: Fastest Inequality Grid Solver](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989).

`main.py` (Python 3.13, standard library only) reads a batch of Futoshiki
puzzles from `$MAKEFUN_INPUT_DIR/<id>.in` (falling back to `/input/<id>.in`)
and writes the solved grids to `$MAKEFUN_OUTPUT_DIR/<id>.out` (falling back
to `/output/<id>.out`). Run by hand with no input directory, it reads the
batch from standard input and prints the grids, so the public sample works
as `python3 main.py < sample.txt`.

The solver keeps each cell's candidate values as a bitmask and propagates
with a work queue: a settled cell removes its value from its row and column,
each inequality trims the smaller cell below the larger cell's maximum and
the larger cell above the smaller cell's minimum, and per-row/column value
counts surface hidden singles, and inequality chains bound each cell's
initial candidates. Search branches on the open cell with the fewest
candidates left, or on where a value with few homes in a row or column
goes when that is about as tight.
