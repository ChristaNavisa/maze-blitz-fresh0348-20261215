# 64-Maze Blitz — Bitboard / Corridor-Token Solver

[![make.fun](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142.svg)](https://make.fun/c/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)

Exact shortest paths for a batch of mazes, in one Python file.

Three engines, picked per maze by the junction fraction of its open
cells (computed with big-integer bitboard masks):

- Open mazes: bidirectional BFS where each frontier is one big integer
  over a wall-padded grid, expanded by four shifts, alternating sides.
- Junction-poor mazes: flat-grid BFS where visited cells are walled off
  in place, a lone frontier cell walks its corridor instead of paying a
  frontier level per step, and long straight runs are jumped at C speed,
  stopping at the first side opening.
- Near-junction-free corridor mazes (serpentine, spiral): Dijkstra over
  junction tokens pre-marked from the bitboard mask; each token walks
  its forced corridors, so a long single path costs a handful of tokens
  instead of one BFS level per cell.

Reads the batch from `/input/<id>.in`, writes one answer per maze
(fewest steps, or -1) to `/output/<id>.out`.
