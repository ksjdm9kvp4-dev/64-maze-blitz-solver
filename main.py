# SPDX-License-Identifier: MIT
"""Fastest exact maze solver: hybrid bit-parallel / cell / segment BFS.

Reads the only file in $MAKEFUN_INPUT_DIR (default /input) and writes
answers to $MAKEFUN_OUTPUT_DIR/<id>.out (default /output).

Three exact solvers, chosen per maze by cheap C-level statistics
(wall count and horizontal open-run count, both from one bytes.translate):

* Bit-parallel BFS (open / random / room / cave mazes): the whole grid,
  newline column included as a wall separator, is one Python int.
  One BFS layer is a handful of big-int shifts/ors in C, independent of
  frontier size.  A short bidirectional probe (expanding the smaller
  frontier) first detects a start/exit shut in a small pocket, which
  would otherwise force exploring the whole open side; once both
  frontiers are large it switches to one-directional expansion.
* Flat cell BFS (corridor mazes: perfect / braided / spiral, wall
  fraction >= 44%): there the path is long and the frontier tiny, so
  bit-parallel layers over the full grid width lose to visiting each
  open cell once in Python over a flat padded bytearray.
* Segment Dijkstra (serpentine mazes: very few horizontal open runs):
  nodes are maximal horizontal runs; a state is (run, entry column,
  distance) with distance to column y in the run = d + |y - x|.
  Moving to an overlapping run in the row above/below clamps the entry
  column to the overlap interval.  Nondominated states per run are
  kept (dominance of such V-shaped distance functions is decided at
  the run's endpoints).  A transposed variant handles vertical
  serpentines, detected by an unusually high horizontal run density.
"""
import os

# '.'/'S'/'E' -> '1', everything else ('#', '\n') -> '0'
TRANS = bytes(49 if i in (46, 83, 69) else 48 for i in range(256))
# '#'/'\n' -> 1 (blocked), else 0
BLOCK = bytes(1 if i in (35, 10) else 0 for i in range(256))

def solve_bit(R, C, seg, openm, s, e):
    """Bit-parallel BFS with a bidirectional pocket probe.

    openm is the grid as one int (see solve_one).  Bit position of
    cell i is n-1-i; neighbours are +-1 and +-W in index space, hence
    the same shifts in bit space.  The newline column is a 0 bit, so
    horizontal shifts cannot wrap between rows.
    """
    W = C + 1
    n = len(seg)
    fa = 1 << (n - 1 - s)
    fb = 1 << (n - 1 - e)
    va = fa
    vb = fb
    remaining = openm ^ fa ^ fb
    sr, sc = divmod(s, W)
    er, ec = divmod(e, W)
    manh = abs(sr - er) + abs(sc - ec)
    da = db = 0
    ca = cb = 1
    # Probe: expand the smaller frontier.  A pocket side exhausts in a
    # few layers; two large frontiers mean an open maze, switch below.
    # First intersection of an expansion with the other side's visited
    # set gives the exact distance da+db: if the meeting cell were
    # closer to the other end than db, its predecessor on a shortest
    # path from this end would already have met that visited set.
    while fa and fb:
        if ca > 24 and cb > 24:
            break
        if ca <= cb:
            da += 1
            exp = (fa << 1) | (fa >> 1) | (fa << W) | (fa >> W)
            if da + db >= manh and exp & vb:
                return da + db
            fa = exp & remaining
            remaining ^= fa
            va |= fa
            ca = fa.bit_count()
        else:
            db += 1
            exp = (fb << 1) | (fb >> 1) | (fb << W) | (fb >> W)
            if da + db >= manh and exp & va:
                return da + db
            fb = exp & remaining
            remaining ^= fb
            vb |= fb
            cb = fb.bit_count()
    if not fa or not fb:
        return -1
    # One-directional from S; vb is the target region, and by the same
    # first-intersection argument the answer is d + db when hit.
    frontier = fa
    d = da
    while frontier:
        d += 1
        exp = (frontier << 1) | (frontier >> 1) | (frontier << W) | (frontier >> W)
        if d + db >= manh and exp & vb:
            return d + db
        frontier = exp & remaining
        remaining ^= frontier
    return -1


def solve_cell(R, C, seg, s, e):
    """Flat BFS over a padded bytearray.

    One growing list as the queue, with 0 sentinels between layers
    (index 0 is wall padding, never enqueued as a cell); iterating
    the list visits cells appended during the iteration.  Two
    sentinels in a row mean a layer added nothing: unreachable.
    """
    W = C + 1
    s += W
    e += W
    vis = bytearray(b'\x01' * W)
    vis += seg.translate(BLOCK)
    vis += b'\x01' * W
    vis[s] = 1
    q = [s, 0]
    append = q.append
    d = 1
    for x in q:
        if x == 0:
            d += 1
            append(0)
            if q[-2] == 0:
                return -1
            continue
        nb = x - 1
        if not vis[nb]:
            if nb == e:
                return d
            vis[nb] = 1
            append(nb)
        nb = x + 1
        if not vis[nb]:
            if nb == e:
                return d
            vis[nb] = 1
            append(nb)
        nb = x - W
        if not vis[nb]:
            if nb == e:
                return d
            vis[nb] = 1
            append(nb)
        nb = x + W
        if not vis[nb]:
            if nb == e:
                return d
            vis[nb] = 1
            append(nb)
    return -1


def solve_seg(R, C, seg, u, s, e):
    """Dijkstra over maximal horizontal open runs (few-runs mazes).

    u is seg translated to b'0'/b'1'; runs are maximal b'1' spans.
    """
    # Lazy imports: heapq/bisect are only paid for on tests that
    # actually contain a few-runs maze.  (No re: importing it costs
    # several ms, more than the find loop below.)
    from bisect import bisect_left
    from heapq import heappop, heappush

    W = C + 1
    sr, sc = divmod(s, W)
    er, ec = divmod(e, W)
    c1s = []
    c2s = []
    rws = []
    row_start = [0] * (R + 1)
    next_row = 1
    pos = 0
    while True:
        a = u.find(b'1', pos)
        if a < 0:
            break
        b = u.find(b'0', a)
        if b < 0:
            b = len(u)
        r, c1 = divmod(a, W)
        while next_row <= r:
            row_start[next_row] = len(c1s)
            next_row += 1
        c1s.append(c1)
        c2s.append(c1 + (b - a) - 1)
        rws.append(r)
        pos = b
    while next_row <= R:
        row_start[next_row] = len(c1s)
        next_row += 1
    srun = bisect_left(c2s, sc, row_start[sr], row_start[sr + 1])
    erun = bisect_left(c2s, ec, row_start[er], row_start[er + 1])
    if srun == erun:
        return abs(sc - ec)
    states = [[] for _ in range(len(c1s))]
    states[srun].append((0, sc))
    heap = [(0, srun, 0, sc)]
    best = 1 << 30
    while heap:
        pri, idx, d, x = heappop(heap)
        if pri >= best:
            break
        c1 = c1s[idx]
        c2 = c2s[idx]
        dominated = False
        for d2, x2 in states[idx]:
            if (d2 != d or x2 != x) and d2 + abs(c1 - x2) <= d + abs(c1 - x) \
                    and d2 + abs(c2 - x2) <= d + abs(c2 - x):
                dominated = True
                break
        if dominated:
            continue
        r = rws[idx]
        for nr in (r - 1, r + 1):
            if nr < 0 or nr >= R:
                continue
            j = bisect_left(c2s, c1, row_start[nr], row_start[nr + 1])
            end = row_start[nr + 1]
            while j < end:
                nc1 = c1s[j]
                if nc1 > c2:
                    break
                nc2 = c2s[j]
                a = c1 if c1 > nc1 else nc1
                b = c2 if c2 < nc2 else nc2
                if x < a:
                    nd = d + 1 + a - x
                    nx = a
                elif x > b:
                    nd = d + 1 + x - b
                    nx = b
                else:
                    nd = d + 1
                    nx = x
                dom = False
                for d2, x2 in states[j]:
                    if d2 + abs(nc1 - x2) <= nd + abs(nc1 - nx) \
                            and d2 + abs(nc2 - x2) <= nd + abs(nc2 - nx):
                        dom = True
                        break
                if not dom:
                    states[j] = [(d2, x2) for d2, x2 in states[j]
                                 if not (nd + abs(nc1 - nx) <= d2 + abs(nc1 - x2)
                                         and nd + abs(nc2 - nx) <= d2 + abs(nc2 - x2))]
                    states[j].append((nd, nx))
                    heappush(heap, (nd, j, nd, nx))
                    if j == erun:
                        cand = nd + abs(ec - nx)
                        if cand < best:
                            best = cand
                j += 1
    return best if best < (1 << 30) else -1


def solve_one(R, C, seg):
    W = C + 1
    s = seg.find(b'S')
    e = seg.find(b'E')
    sr, sc = divmod(s, W)
    er, ec = divmod(e, W)
    manh = abs(sr - er) + abs(sc - ec)
    if manh == 1:
        return 1
    # Boxed-in start or exit, and a clear straight line, are decided
    # from the raw bytes without building any solver structure.
    for r, c, i in ((sr, sc, s), (er, ec, e)):
        if (c == 0 or seg[i - 1] == 35) and (c == C - 1 or seg[i + 1] == 35) \
                and (r == 0 or seg[i - W] == 35) and (r == R - 1 or seg[i + W] == 35):
            return -1
    if sr == er:
        lo, hi = (s, e) if s < e else (e, s)
        if seg[lo:hi].count(35) == 0:
            return manh
    elif sc == ec:
        lo, hi = (s, e) if s < e else (e, s)
        if seg[lo:hi:W].count(35) == 0:
            return manh
    cells = R * C
    # One translate + int conversion gives the bit-parallel grid and,
    # via bit_count, the open-cell count and the number of horizontal
    # open runs (a run starts where a cell is open and its left
    # neighbour, one bit higher, is not).
    u = seg.translate(TRANS)
    openm = int(u, 2)
    walls = cells - openm.bit_count()
    corridor = walls * 100 >= 44 * cells
    if cells >= 1000:
        runs = (openm & ~(openm >> 1)).bit_count()
        # Segment Dijkstra beats cell BFS at a much higher run density
        # than it beats bit-parallel BFS, hence two thresholds.
        if runs * (16 if corridor else 48) < cells:
            return solve_seg(R, C, seg, u, s, e)
        if runs * 100 > 32 * cells and walls * 100 >= 30 * cells and cells >= 4000:
            # Possibly a vertical serpentine: check transposed runs.
            tseg = b'\n'.join(seg[c:R * W:W] for c in range(C)) + b'\n'
            tu = tseg.translate(TRANS)
            topen = int(tu, 2)
            truns = (topen & ~(topen >> 1)).bit_count()
            if truns * 16 < cells:
                return solve_seg(C, R, tseg, tu,
                                 tseg.find(b'S'), tseg.find(b'E'))
    if corridor and cells > 4000:
        return solve_cell(R, C, seg, s, e)
    return solve_bit(R, C, seg, openm, s, e)


def main():
    inp = os.environ.get('MAKEFUN_INPUT_DIR') or '/input'
    out = os.environ.get('MAKEFUN_OUTPUT_DIR') or '/output'
    names = os.listdir(inp)
    name = names[0]
    if len(names) > 1:
        for cand in sorted(names):
            if cand.endswith('.in'):
                name = cand
                break
    with open(os.path.join(inp, name), 'rb') as f:
        data = f.read()
    pos = data.find(b'\n') + 1
    t = int(data[:pos - 1])
    answers = []
    append = answers.append
    for _ in range(t):
        e = data.find(b'\n', pos)
        line = data[pos:e]
        sp = line.find(b' ')
        R = int(line[:sp])
        C = int(line[sp + 1:])
        pos = e + 1
        n = R * (C + 1)
        append(str(solve_one(R, C, data[pos:pos + n])))
        pos += n
    base = name[:-3] if name.endswith('.in') else name
    with open(os.path.join(out, base + '.out'), 'w') as f:
        f.write('\n'.join(answers) + '\n')


if __name__ == '__main__':
    main()
