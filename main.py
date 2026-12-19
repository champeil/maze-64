"""Exact maze shortest-path solver (batch of up to 64 mazes).

Built locally for reuse following the make.fun brief "The 64-Maze
Speedrun: Least CPU Wins"; not submitted to the competition.

Input:  T, then per maze "R C" and R rows of C chars (. # S E).
Output: one integer per maze: fewest steps S->E (4-directional), -1 if
unreachable.  Reads /input/<id>.in and writes /output/<id>.out when
run in the grading layout; otherwise stdin -> stdout.

Method, dispatched per maze on junction density (fraction of open
cells with >= 3 open neighbours, computed with big-int shifts):
  * corridor mazes with very few junctions (serpentine / spiral /
    perfect): corridor compression.  Cells of degree != 2 (plus S and
    E) are graph nodes; maximal degree-2 chains between them become
    weighted edges, walked lazily during an A* search (Manhattan
    heuristic, consistent since a chain's length is at least the
    Manhattan distance of its endpoints).  Chain walking jumps whole
    straight segments with bytes.find over a "stop" byte string in
    which degree-2 cells are '.' and everything else is '#'.
  * other corridor-like or small mazes: bidirectional level BFS over
    a wall-padded flat grid, expanding the smaller frontier; contact
    at depths (da, db) proves distance da + db exactly.
  * dense large mazes: big-int bitset BFS (one Python int per
    frontier, shifts for the four neighbours), with a short flood
    from E first so an enclosed exit answers -1 without scanning
    S's whole region.
"""

import heapq
import os
import sys

# '#' -> 3 (wall), everything else -> 0, for the marks bytearray.
_WALL_TABLE = bytes(3 if i == 35 else 0 for i in range(256))
# '#' -> '0', everything else -> '1', for int(grid, 2) bitmask building.
_BIT_TABLE = bytes(48 if i == 35 else 49 for i in range(256))
# '#' -> 0, everything else -> 1, for byte-parallel degree counting.
_OPEN_TABLE = bytes(0 if i == 35 else 1 for i in range(256))
# degree 2 -> '.', any other degree -> '#' (stop bytes for find jumps).
_STOP_TABLE = bytes(46 if i == 2 else 35 for i in range(256))
# Cache of int.from_bytes(b'\x01' * N) per padded-grid size.
_ONES = {}


def _padded(R, C, rows):
    W = C + 2
    wall = b'#' * W
    return W, wall + b''.join([b'#' + r + b'#' for r in rows]) + wall


def _bidir(W, grid):
    """Bidirectional level BFS on a wall-padded grid."""
    marks = bytearray(grid.translate(_WALL_TABLE))
    s = grid.index(83)  # 'S'
    e = grid.index(69)  # 'E'
    marks[s] = 1
    marks[e] = 2
    fa = [s]
    fb = [e]
    da = db = 0
    while fa and fb:
        if len(fa) <= len(fb):
            da += 1
            own, other, frontier = 1, 2, fa
        else:
            db += 1
            own, other, frontier = 2, 1, fb
        nxt = []
        ap = nxt.append
        mk = marks
        for idx in frontier:
            nb = idx - 1
            m = mk[nb]
            if m == 0:
                mk[nb] = own
                ap(nb)
            elif m == other:
                return da + db
            nb = idx + 1
            m = mk[nb]
            if m == 0:
                mk[nb] = own
                ap(nb)
            elif m == other:
                return da + db
            nb = idx - W
            m = mk[nb]
            if m == 0:
                mk[nb] = own
                ap(nb)
            elif m == other:
                return da + db
            nb = idx + W
            m = mk[nb]
            if m == 0:
                mk[nb] = own
                ap(nb)
            elif m == other:
                return da + db
        if own == 1:
            fa = nxt
        else:
            fb = nxt
    return -1


def _compress(W, grid):
    """Corridor compression + A* over junction nodes.

    Degree of every cell is computed byte-parallel: open flags are
    0/1 bytes packed in a big int, the four shifted copies align each
    neighbour's flag onto the cell, and their sum is the degree
    (byte sums stay <= 13, so no inter-byte carries; wall cells get
    +9 so degree >= 9 means wall, S/E are bumped to 8 to force them
    to be nodes).  Wall padding keeps shift wrap-around flags zero
    wherever they could matter.
    """
    N = len(grid)
    x = int.from_bytes(grid.translate(_OPEN_TABLE), 'big')
    ones = _ONES.get(N)
    if ones is None:
        ones = int.from_bytes(b'\x01' * N, 'big')
        _ONES[N] = ones
    deg = bytearray(((x >> 8) + (x << 8) + (x >> (8 * W)) + (x << (8 * W))
                     + (ones - x) * 9).to_bytes(N, 'big'))
    s = grid.index(83)
    e = grid.index(69)
    deg[s] = 8
    deg[e] = 8
    stop = bytes(deg).translate(_STOP_TABLE)
    sfind = stop.find
    srfind = stop.rfind
    er, ec = divmod(e, W)
    sr, sc = divmod(s, W)
    dist = {s: 0}
    done = bytearray(N)  # per node: bitmask of directions already walked
    heap = [(abs(sr - er) + abs(sc - ec), 0, s, sr, sc)]
    push = heapq.heappush
    pop = heapq.heappop
    while heap:
        _f, du, u, ur, uc = pop(heap)
        if du != dist.get(u):
            continue
        if u == e:
            return du
        done_u = done[u]
        for d, dr, dc in ((0, -1, 0), (1, 1, 0), (2, 0, -1), (3, 0, 1)):
            if done_u >> d & 1:
                continue
            v = u + dr * W + dc
            if deg[v] >= 9:  # wall
                done_u |= 1 << d
                continue
            # Walk the degree-2 chain starting at v, jumping straight
            # segments: find() lands on the first stop cell ahead,
            # which is either the end node or the wall past a turn.
            steps = 1
            cur = v
            r = ur + dr
            c = uc + dc
            cd = d
            cdr, cdc = dr, dc
            while deg[cur] == 2:
                if cdc == 1:
                    p = sfind(35, cur + 1, (r + 1) * W)
                    if deg[p] < 9:
                        steps += p - cur
                        c += p - cur
                        cur = p
                        break
                    land = p - 1
                    steps += land - cur
                    c += land - cur
                    cur = land
                    if deg[cur - W] < 9:
                        cd, cdr, cdc = 0, -1, 0
                    else:
                        cd, cdr, cdc = 1, 1, 0
                elif cdc == -1:
                    p = srfind(35, r * W, cur)
                    if deg[p] < 9:
                        steps += cur - p
                        c -= cur - p
                        cur = p
                        break
                    land = p + 1
                    steps += cur - land
                    c -= cur - land
                    cur = land
                    if deg[cur - W] < 9:
                        cd, cdr, cdc = 0, -1, 0
                    else:
                        cd, cdr, cdc = 1, 1, 0
                elif cdr == 1:
                    prow = stop[c::W].find(35, r + 1)
                    p = prow * W + c
                    if deg[p] < 9:
                        steps += prow - r
                        cur = p
                        r = prow
                        break
                    landr = prow - 1
                    steps += landr - r
                    cur = landr * W + c
                    r = landr
                    if deg[cur - 1] < 9:
                        cd, cdr, cdc = 2, 0, -1
                    else:
                        cd, cdr, cdc = 3, 0, 1
                else:
                    prow = stop[c::W].rfind(35, 0, r)
                    p = prow * W + c
                    if deg[p] < 9:
                        steps += r - prow
                        cur = p
                        r = prow
                        break
                    landr = prow + 1
                    steps += r - landr
                    cur = landr * W + c
                    r = landr
                    if deg[cur - 1] < 9:
                        cd, cdr, cdc = 2, 0, -1
                    else:
                        cd, cdr, cdc = 3, 0, 1
            done_u |= 1 << d
            done[cur] |= 1 << (cd ^ 1)  # reverse direction at far end
            if cur != u:
                nd = du + steps
                if nd < dist.get(cur, 1 << 60):
                    dist[cur] = nd
                    push(heap, (nd + abs(r - er) + abs(c - ec), nd, cur, r, c))
        done[u] = done_u
    return -1


def _bitset(W, open_mask, s_bit, e_bit):
    """Big-int bitset BFS from S, after a short flood from E.

    Bit layout: cell idx of the padded grid is bit (N-1-idx), so the
    four neighbours are shifts by +-1 and +-W; wall padding is 0 bits
    in the mask, so shifts never wrap into another row's open cells.
    """
    # Flood from E for a few levels: catches an enclosed exit (answer
    # -1) and a very close start (exact distance) cheaply.
    frontier = e_bit
    seen = e_bit
    for dist in range(1, 13):
        frontier = ((frontier << 1) | (frontier >> 1)
                    | (frontier << W) | (frontier >> W)) & open_mask & ~seen
        if not frontier:
            return -1
        if frontier & s_bit:
            return dist
        seen |= frontier
        if frontier.bit_count() > 4096:
            break
    # Main BFS from S over the not-yet-visited open cells.
    remaining = open_mask & ~s_bit
    frontier = s_bit
    dist = 0
    while frontier:
        if frontier & e_bit:
            return dist
        dist += 1
        frontier = ((frontier << 1) | (frontier >> 1)
                    | (frontier << W) | (frontier >> W)) & remaining
        remaining ^= frontier
    return -1


def solve_one(R, C, rows):
    W, grid = _padded(R, C, rows)
    if R * C < 256:
        return _bidir(W, grid)
    open_mask = int(grid.translate(_BIT_TABLE), 2)
    # Junction ratio: fraction of open cells with >= 3 open neighbours.
    # Serpentine/spiral/perfect mazes sit below ~0.05, dense mazes
    # above ~0.25; bitset BFS pays per level, list BFS per cell, and
    # corridor compression pays per junction/segment.
    L = open_mask << 1
    Rr = open_mask >> 1
    U = open_mask << W
    D = open_mask >> W
    junc = open_mask & ((L & Rr & U) | (L & Rr & D)
                        | (L & U & D) | (Rr & U & D))
    nj = junc.bit_count()
    no = open_mask.bit_count()
    if nj * 8 >= no:
        N = len(grid)
        s_bit = 1 << (N - 1 - grid.index(83))
        e_bit = 1 << (N - 1 - grid.index(69))
        return _bitset(W, open_mask, s_bit, e_bit)
    if nj * 16 < no:
        return _compress(W, grid)
    return _bidir(W, grid)


def solve_batch(data):
    lines = data.split(b'\n')
    t = int(lines[0])
    out = []
    pos = 1
    for _ in range(t):
        header = lines[pos].split()
        pos += 1
        R = int(header[0])
        C = int(header[1])
        rows = lines[pos:pos + R]
        pos += R
        out.append(str(solve_one(R, C, rows)))
    return ('\n'.join(out) + '\n').encode()


def main():
    in_dir = os.environ.get('MAKEFUN_INPUT_DIR') or '/input'
    out_dir = os.environ.get('MAKEFUN_OUTPUT_DIR') or '/output'
    if os.path.isdir(in_dir):
        names = [n for n in os.listdir(in_dir) if n.endswith('.in')]
        if names:
            name = names[0]
            with open(os.path.join(in_dir, name), 'rb') as f:
                data = f.read()
            os.makedirs(out_dir, exist_ok=True)
            with open(os.path.join(out_dir, name[:-3] + '.out'), 'wb') as f:
                f.write(solve_batch(data))
            return
    data = sys.stdin.buffer.read()
    if data.strip():
        sys.stdout.buffer.write(solve_batch(data))


if __name__ == '__main__':
    main()
