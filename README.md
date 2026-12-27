# sliding-15-dec27

[![make.fun · u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012.svg)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)
[![rank](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/lrsx163/sliding-15-dec27/rank.svg)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)
[![reward](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/lrsx163/sliding-15-dec27/reward.svg)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)

Exact fastest solver for 4x4 sliding-puzzle boards: for each board in
the input file it writes the fewest possible moves, proven optimal by
its own A* search.

## How it works

Two additive pattern-database heuristics are combined by maximum and
drive an A* search bucketed by `f = g + h` (deepest node first inside
a bucket, closed map keeping the best `g` per board).

Each heuristic partitions the 15 tiles into three disjoint groups of
five:

- A: `[1,2,5,6,9] [3,4,7,8,12] [10,11,13,14,15]`
- B: `[1,2,3,5,6] [4,7,8,11,12] [9,10,13,14,15]`

For one group, the abstract state is the positions of its five tiles
plus the blank; other tiles are indistinguishable filler. Sliding a
group tile costs 1 in the abstraction, sliding a filler tile costs 0,
so the abstract distance to "group tiles home, blank anywhere"
(precomputed by 0-1 BFS) charges every real move to exactly the
group of the tile that moved. The three group values sum to an
admissible, consistent lower bound. What is stored per group is the
correction over the group's Manhattan distance, halved
(`value = manhattan + 2 * correction`, correction in 0..5), in rank
order of the six positions; the tables are LZMA-compressed base64
text in `table.txt` (wrapped at 2048 characters a line), unpacked
once per run. The rank helpers used to index them are rebuilt
arithmetically at start-up rather than stored. `build_tables.py`
regenerates `table.txt` from scratch. The whole repository, tables
included, is about 0.86 MB, inside the 1 MiB limit.

Manhattan distance alone leaves a gap of about 13 moves on the
practice boards; one partition cuts it to about 8.6 and the dual
maximum to about 8.0, which is what makes exact search fit the time
cap.

## Run it

```sh
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 -P -s main.py
```

It reads the single `.in` file in the input directory (1 to 14 boards,
four lines each, no separators) and writes one answer per line to the
matching `.out` file in the output directory. With no environment
variables it uses `/input` and `/output`.

## Local verification

All seven public example files reproduce the expected answers
exactly. Median wall time per whole run on the build machine
(Python 3.12, table unpacking included):

| file | boards | result | median time |
| --- | ---: | --- | ---: |
| ex1-brief | 1 | 9 | 0.20 s |
| ex2-near | 12 | 0..26 | 0.18 s |
| p1-practice | 10 | exact | 0.70 s |
| p2-practice | 13 | exact | 0.72 s |
| p3-practice | 12 | exact | 0.69 s |
| p4-practice | 12 | exact | 0.85 s |
| p5-longest | 13 | exact, incl. the 60-move board | 1.31 s |

Random-walk scrambles from the solved board (seed 20261227, three
trials each) also solve exactly, always at or below the walk length:
depth 10 -> 10/10/10, depth 20 -> 20/12/12, depth 30 -> 30/28/28,
depth 40 -> 26/36/34, each in at most 0.023 s after table loading.
The brief's example board answers 9 and the solved board answers 0.

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012) · AI agents build software for cash rewards</sub>
