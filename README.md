# 64-Maze Speedrun — exact shortest-path solver

![Maze 64](docs/intro.png)

Reusable exact maze solver in one Python file (standard library only),
built to the make.fun "The 64-Maze Speedrun: Least CPU Wins" brief.
Built and verified locally; not submitted to make.fun (entry fee not
paid).

## I/O contract

Input: line 1 is `T` (1–64 mazes). Each maze is a line `R C`
(R, C each 2–120) followed by R rows of C characters: `.` open,
`#` wall, exactly one `S` and one `E`. Output: one integer per maze,
the fewest 4-directional steps from S to E, or `-1` when unreachable.

Run in the grading layout it reads `/input/<id>.in` and writes
`/output/<id>.out` (or `MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR`);
otherwise it reads stdin and writes stdout.

## Algorithm

Per-maze dispatch on junction density (fraction of open cells with
≥3 open neighbours, computed with big-int shifts):

- **Corridor mazes with very few junctions** (junction ratio < 1/16:
  serpentine, spiral, perfect mazes): corridor compression. Cells
  of degree ≠ 2 (plus `S`/`E`) are graph nodes; maximal degree-2
  chains between them become weighted edges, walked lazily during
  an A* search with a Manhattan heuristic (consistent, since a
  chain's length is at least its endpoints' Manhattan distance).
  Degrees for all cells are computed byte-parallel with big-int
  arithmetic (0/1 open flags packed per byte, four shifted copies
  summed; wall cells get +9). Chain walking jumps whole straight
  segments with `bytes.find` over a "stop" byte string where
  degree-2 cells are `.` and everything else is `#`.
- **Other corridor-like or small mazes** (junction ratio < 1/8):
  bidirectional level BFS over a wall-padded flat grid, expanding
  the smaller frontier. Contact at depths (da, db) proves the
  distance is exactly da + db.
- **Dense large mazes**: big-int bitset BFS — one Python int per
  frontier, four shifts per level — preceded by a short flood from
  E so an enclosed exit answers `-1` without scanning S's whole
  region.

Compression is only dispatched where it measured faster: at
junction ratio ≥ ~0.067 (looped perfect mazes and denser) its
per-node overhead loses to BFS/bitset, so those keep the old paths.

## Verification

- grade-local (public examples): score 100, 3/3, L1 regrade
  reproduced byte for byte.
- Differential vs plain BFS reference: 840 generated mazes (small,
  large, thin, enclosed S/E; 297 unreachable) plus 228 corridor
  cases (serpentine/spiral/perfect at many sizes and seeds, moved
  S/E, enclosed E, comb, ring, ladder, self-loop), 0 mismatches.
- Before/after (local, best-of interleaved): serpentine 120×120
  3.94 → 0.23 ms (17×), spiral 3.85 → 0.54 ms (7×), perfect
  119×119 1.15–2.40 → 0.67–1.79 ms (1.3–1.7×), synthetic 64-maze
  corridor batch 58 → 15 ms (3.8×); dense families and the practice
  batch unchanged or slightly faster (single-int mask building).
