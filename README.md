# 64-Maze Blitz — fastest Python solver

[![make.fun · u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142.svg)](https://make.fun/c/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)
[![rank](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/hyrenk722/maze-blitz-v3-20261214/rank.svg)](https://make.fun/c/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)
[![reward](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/hyrenk722/maze-blitz-v3-20261214/reward.svg)](https://make.fun/c/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)

`main.py` (Python 3.13, standard library only) reads a batch of grid
mazes from `/input/<id>.in` and writes one shortest-path length per
maze to `/output/<id>.out`: the fewest 4-directional steps from `S` to
`E`, or `-1` when `E` cannot be reached.

## Method

- **Bitboard bidirectional BFS** for open and dense mazes: the grid is
  one Python integer with a guard bit per row, a frontier is a mask,
  and one expansion layer is four shifts ORed and ANDed with the
  available mask. The smaller frontier expands next, two layers per
  turn, so pocket mazes settle early and a whole layer costs a handful
  of C-level big-integer operations.
- **Corridor routing** before the mask is assembled: mazes with at
  most about half their cells open, or almost no cell with three or
  more open neighbours, are perfect/braided/serpentine/snake mazes
  where layer masks lose. They go to a flat bidirectional BFS on a
  wall-padded byte grid, or — when horizontal runs average at least
  50 cells — to Dijkstra over horizontal runs with pruned entries.
- A maze with no walls answers with the Manhattan distance.

Every lane computes the exact shortest length; routing only chooses
how the search is priced.

## Run

```sh
python3 -P -s main.py   # reads /input, writes /output
```

`MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR` override the directories.
With no input files present the program reads standard input and
prints its answers (the public sample check).
