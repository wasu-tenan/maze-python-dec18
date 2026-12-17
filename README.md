# Maze Python — fastest shortest-path solver

[![make.fun · u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)
[![rank](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/wasu-tenan/maze-python-dec18/rank.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)
[![reward](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/wasu-tenan/maze-python-dec18/reward.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)

A Python 3.13 program for the make.fun bounty
[Fastest Python 3.13 Maze Shortest-Path Solver](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447).
It reads every maze in `/input/<id>.in` (mazes separated by one blank
line) and writes one answer per maze to `/output/<id>.out`: the number of
moves in a shortest S-to-E path, or -1 when the exit cannot be reached.

## How it works

No single search wins on every maze shape, so `main.py` picks an exact
search per maze by size and wall density:

- **Bucket-queue A\*** with a Manhattan heuristic walks almost straight
  to the exit on open grids, pillar lattices, random walls and looped
  mazes. Since a step toward the exit keeps `f = g + h` unchanged and a
  step away raises it by 2, two bucket indices replace a heap.
- **Heap A\*** handles sparse mazes built from long straight walls
  (rooms with doors, a wall line with one gap, a walled rectangle with
  one door), where depth-first tie-breaking would explore whole rooms.
- **Bit-parallel BFS** packs the grid into one Python int, one bit per
  cell, and expands a frontier with four shifts and an AND in C. It
  wins on small mazes and as the fallback when A\* is misled.
- **Bidirectional BFS** over a flat bytearray, expanding the smaller
  frontier, wins on perfect mazes and long corridors whose paths run to
  tens of thousands of moves, and proves "no path" fast when one side
  is sealed into a small region.

Caps on the A\* searches only decide when to hand over to the next exact
search; they never change an answer.

## Run

The grader runs `python3 -P -s main.py` with the test mounted at
`/input` and `/output` (locally, `MAKEFUN_INPUT_DIR` and
`MAKEFUN_OUTPUT_DIR` can point elsewhere). Standard library only.
