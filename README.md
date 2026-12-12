[![make.fun](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)
[![rank](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/ksjdm9kvp4-dev/64-maze-blitz-solver/rank.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/leaderboard)
[![reward](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/ksjdm9kvp4-dev/64-maze-blitz-solver/reward.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)

# 64-Maze Blitz — fastest Python solver

[![make.fun bounty](https://img.shields.io/badge/make.fun-bounty-blue)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)

Entry for [64-Maze Blitz: Fastest Python Solver Wins](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)
on make.fun. `main.py` (Python 3.13, standard library only) reads the only
file in `$MAKEFUN_INPUT_DIR` (default `/input`) and writes one answer per
maze — the minimum number of 4-directional steps from `S` to `E`, or `-1` —
to `$MAKEFUN_OUTPUT_DIR/<id>.out` (default `/output`).

## Approach: three exact solvers, chosen per maze

No single BFS is fastest on every maze shape, so each maze is classified
with cheap C-level statistics (one `bytes.translate` + `int(..., 2)` gives
the grid as a big int; `bit_count` then yields the open-cell count and the
number of horizontal open runs) and dispatched:

- **Bit-parallel BFS** (open, random-wall, room and cave mazes). The whole
  grid — newline column included as a wall separator, so horizontal shifts
  cannot wrap between rows — is one Python int; a BFS layer is a handful of
  big-int shifts/ors in C, independent of frontier size. A short
  bidirectional probe expanding the smaller frontier runs first: if the
  start or exit is shut in a small pocket, that side exhausts in a few
  layers instead of forcing a search of the whole open side. Once both
  frontiers are large it switches to one-directional expansion (the first
  intersection with the other side's visited set gives the exact distance).
  Target checks are skipped while the layer count is below the Manhattan
  distance.
- **Flat cell BFS** (large corridor mazes: perfect / braided / spiral,
  wall fraction ≥ 44%). There the path is long and the frontier tiny, so
  bit-parallel layers over the full grid width lose to visiting each open
  cell once: a padded `bytearray` (no bounds checks) and one growing list
  as the queue with sentinels between layers.
- **Segment Dijkstra** (serpentine mazes: very few horizontal open runs).
  Nodes are maximal horizontal runs; a state is `(run, entry column,
  distance)` where the distance to column `y` in the run is `d + |y - x|`.
  Moving to an overlapping run in the row above/below clamps the entry
  column to the overlap interval. Nondominated states per run are kept
  (dominance of these V-shaped distance functions is decided at the run's
  endpoints). A transposed variant handles vertical serpentines, detected
  by an unusually high horizontal run density.

Adjacent `S`/`E`, a boxed-in start/exit, and a clear straight line are
answered directly from the raw bytes. `heapq`/`bisect` are imported lazily
only on tests that contain a few-runs maze (`re` is avoided entirely:
importing it costs several milliseconds).

## Verification

- All 3 public examples from the kit (`ex1-brief`, `ex2-edges`,
  `p1-practice`) produce byte-identical output, run as the grader runs it
  (`python3 -P -s main.py` with `MAKEFUN_INPUT_DIR`/`MAKEFUN_OUTPUT_DIR`).
- 600 random mazes (wall probability 0–0.7; sizes including 2×2, 2×120,
  120×2, 120×120) and 72 structured mazes (serpentine both orientations,
  perfect, pocket, open): each of the three solvers and the hybrid
  dispatcher agree with a simple reference BFS on every maze.

## Local benchmarks

In-process solve time on synthetic worst-case batches (~250k cells each,
local Python 3.12; the grader's 3.13 is faster), hybrid vs. the best
single-method alternative measured during development:

| batch | hybrid | alternatives |
|---|---|---|
| 19 open 110×110 | 13.2 ms | cell BFS 64 ms |
| 39 serpentine 80×80 | 6.8 ms | cell BFS 51 ms, bit BFS 137 ms |
| 39 vertical serpentine 80×80 | 8.2 ms | cell BFS 51 ms |
| 31 perfect 90×90 | 24.5 ms | bit BFS 63 ms |
| 64 random-wall 45×45 | 3.6 ms | cell BFS 23 ms |
| 26 pocket-unreachable 95×95 | 0.03 ms | bit BFS 11.6 ms |
| 37 dense random 80×80 | 3.0 ms | cell BFS 9.3 ms |
| 29 rooms 90×90 | 12.2 ms | cell BFS 61 ms |
| practice example (40 mazes, 212k cells) | 6.9 ms | flat cell BFS 26 ms |

## License

MIT — see [LICENSE](LICENSE).
