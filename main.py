#!/usr/bin/env python3
"""64-Maze Blitz solver: bidirectional bitboard BFS with a flat-BFS lane.

Reads every .in file in the input directory (MAKEFUN_INPUT_DIR, default
/input) and writes the matching .out file in the output directory
(MAKEFUN_OUTPUT_DIR, default /output, created when missing, never
removed). When no input files are present it falls back to reading
standard input and printing the answers, which is what the public sample
check does; in grading standard input is closed, so that path stays idle.

Each input file holds a batch of mazes: line 1 is T, then per maze a line
"R C" followed by R lines of C characters ('.' open, '#' wall, 'S' start,
'E' exit). The answer per maze is the fewest 4-directional steps from S
to E, or -1 when E cannot be reached.

Method
------
The grid becomes one Python integer used as a bit mask. Each row takes
C+1 bits: C cell bits plus one guard bit that is always zero, so a shift
left or right from an edge cell lands on the guard bit and dies instead
of wrapping into the neighbouring row. Inside a row the leftmost column
holds the highest bit, which is exactly the order int(row, 2) produces.

Search is breadth-first from both ends at once. A frontier is a mask;
one expansion step is four shifts ORed together and ANDed with the mask
of cells still available to that side, so a whole layer of the search
costs a handful of big-integer operations executed in C rather than one
Python step per cell. The side whose frontier holds fewer cells expands
next, which also settles unreachable mazes early: a start or exit shut
inside a small walled pocket exhausts its side in a few layers while the
other side barely moves. Each turn expands two layers (the grid is
bipartite, so two steps return to the starting colour), checking after
each layer whether the new cells touch the other side's visited mask;
the first touch gives the exact shortest length, because any cell of
the other side's visited mask that a fresh cell can touch sits in that
side's outermost layer. The visited mask of a side is the complement of
its available mask inside the open mask, so it is materialised only on
the turns where the other side expands.

Narrow corridors are the one shape where layer masks gain little: the
frontier stays a cell or two wide for thousands of layers, so corridor
mazes are recognised before the mask is even assembled and routed to
lanes priced by cells or by runs instead of by layers. The recognition
uses the row bits: at most about half the cells open, or almost no
cell with three or more open neighbours (perfect, braided, serpentine
and snake mazes all sit far below every other family on that count).
A maze with no walls at all answers with the Manhattan distance.

The flat lane keeps one wall-padded byte grid whose cell values double
as the visited marks of both sides (1 wall, 0 open, 2 reached from S,
3 reached from E), so each neighbour costs a single lookup and no
distance arrays are needed: a fresh cell that touches the other side's
mark touches its outermost layer, and the two current depths sum to
the answer. The run lane, used when horizontal runs average at least
50 cells, runs Dijkstra over maximal horizontal runs: a state is an
entry (a run, a column in it, the exact distance there), neighbours
gain the entry at the overlap column nearest the current column, and
entries another entry reaches no later are pruned, so a snake corridor
costs a few dozen heap steps instead of thousands of layers. A
bitboard search whose frontiers stay tiny for many turns in a row
restarts on the corridor lanes as a safety net, unless most of the
maze is already explored. Small mazes go straight to the flat lane,
where mask building would dominate. Every lane is exact; the routing
only chooses how the same shortest length is priced.
"""

import os
import sys
from heapq import heappop, heappush

# Row translation for mask building: '#' becomes '0', every other byte '1'.
_TAB_BITS = bytes([48 if i == 35 else 49 for i in range(256)])
# Row translation for the flat grid: '#' becomes 1 (wall), the rest 0.
_TAB_WALL = bytes([1 if i == 35 else 0 for i in range(256)])

# Mazes at or below this many cells use the flat lane directly.
_FLAT_CELLS = 400
# Corridor switch: both frontiers at most this wide for this many turns
# in a row means the search is crawling along corridors, where the
# layer-priced bitboard loses to cell- or run-priced lanes. A brief
# narrow passage (a door, a trap mouth) resets the streak instead of
# triggering a switch the bitboard would have won.
_SWITCH_FRONTIER = 8
_SWITCH_STREAK = 10
# At the switch, runs averaging at least this many cells take the run
# lane; shorter runs (spirals, perfect mazes) take the flat lane.
_RUN_MIN_AVG = 50


def solve_flat(rows, height, width, sr, sc, er, ec):
    """Bidirectional BFS on a wall-padded flat grid. Exact, cell-priced."""
    stride = width + 2
    grid = bytearray(b"\x01" * ((height + 2) * stride))
    tab = _TAB_WALL
    for r in range(height):
        base = (r + 1) * stride + 1
        grid[base:base + width] = rows[r].translate(tab)
    start = (sr + 1) * stride + sc + 1
    goal = (er + 1) * stride + ec + 1
    if start == goal:
        return 0
    grid[start] = 2
    grid[goal] = 3
    front_a = [start]
    front_b = [goal]
    depth_a = 0
    depth_b = 0
    g = grid
    while front_a and front_b:
        if len(front_a) <= len(front_b):
            depth_a += 1
            nxt = []
            append = nxt.append
            for cell in front_a:
                n = cell - stride
                v = g[n]
                if v == 0:
                    g[n] = 2
                    append(n)
                elif v == 3:
                    return depth_a + depth_b
                n = cell + stride
                v = g[n]
                if v == 0:
                    g[n] = 2
                    append(n)
                elif v == 3:
                    return depth_a + depth_b
                n = cell - 1
                v = g[n]
                if v == 0:
                    g[n] = 2
                    append(n)
                elif v == 3:
                    return depth_a + depth_b
                n = cell + 1
                v = g[n]
                if v == 0:
                    g[n] = 2
                    append(n)
                elif v == 3:
                    return depth_a + depth_b
            front_a = nxt
        else:
            depth_b += 1
            nxt = []
            append = nxt.append
            for cell in front_b:
                n = cell - stride
                v = g[n]
                if v == 0:
                    g[n] = 3
                    append(n)
                elif v == 2:
                    return depth_b + depth_a
                n = cell + stride
                v = g[n]
                if v == 0:
                    g[n] = 3
                    append(n)
                elif v == 2:
                    return depth_b + depth_a
                n = cell - 1
                v = g[n]
                if v == 0:
                    g[n] = 3
                    append(n)
                elif v == 2:
                    return depth_b + depth_a
                n = cell + 1
                v = g[n]
                if v == 0:
                    g[n] = 3
                    append(n)
                elif v == 2:
                    return depth_b + depth_a
            front_b = nxt
    return -1


def solve_runs(rows, height, width, sr, sc, er, ec):
    """Dijkstra over horizontal runs. Exact; priced by runs, not cells.

    A run is a maximal horizontal open segment. Travelling inside a run
    costs the horizontal distance, and runs in neighbouring rows connect
    where their columns overlap, at cost 1 plus the horizontal travel to
    the crossing column. A state is an entry: a run, a column in it, and
    the exact distance at which that column is reached. From an entry
    (run A, column x, distance d) each overlapping run B below or above
    gains the entry at the overlap column nearest x, with distance
    d + 1 + |x - that column|; that entry dominates every other column
    the same walk could cross at, so one generated entry per neighbour
    suffices. Entries of a run that another entry reaches no later
    (d' + |x - x'| <= d) are pruned, which keeps each run's entry set
    down to its distance valleys. Heap order by distance makes the
    first surviving pop of an entry final, and the search stops once
    the heap minimum cannot beat the best distance found at E's column.
    """
    tab = _TAB_BITS
    runs_by_row = []
    neighbours = []
    start_run = -1
    goal_run = -1
    for r in range(height):
        b = int(rows[r].translate(tab), 2)
        row_runs = []
        while b:
            low = b & -b
            s = low.bit_length() - 1
            t = b >> s
            runlen = ((t + 1) & ~t).bit_length() - 1
            c1 = width - 1 - s
            c0 = c1 - runlen + 1
            rid = len(neighbours)
            neighbours.append([])
            row_runs.append((c0, c1, rid))
            if r == sr and c0 <= sc <= c1:
                start_run = rid
            if r == er and c0 <= ec <= c1:
                goal_run = rid
            b &= ~(((1 << runlen) - 1) << s)
        row_runs.reverse()
        runs_by_row.append(row_runs)
    for r in range(height - 1):
        upper = runs_by_row[r]
        lower = runs_by_row[r + 1]
        i = 0
        j = 0
        while i < len(upper) and j < len(lower):
            a0, a1, aid = upper[i]
            b0, b1, bid = lower[j]
            lo = a0 if a0 > b0 else b0
            hi = a1 if a1 < b1 else b1
            if lo <= hi:
                neighbours[aid].append((bid, lo, hi))
                neighbours[bid].append((aid, lo, hi))
            if a1 < b1:
                i += 1
            elif b1 < a1:
                j += 1
            else:
                i += 1
                j += 1
    entries = [[] for _ in range(len(neighbours))]
    entries[start_run].append((sc, 0))
    heap = [(0, start_run, sc)]
    best = -1
    while heap:
        d, run, x = heappop(heap)
        if best >= 0 and d >= best:
            break
        if (x, d) not in entries[run]:
            continue
        if run == goal_run:
            cand = d + abs(ec - x)
            if best < 0 or cand < best:
                best = cand
            continue
        for nb, lo, hi in neighbours[run]:
            x2 = lo if x < lo else hi if x > hi else x
            d2 = d + 1 + abs(x - x2)
            if best >= 0 and d2 >= best:
                continue
            kept = entries[nb]
            dominated = False
            for x3, d3 in kept:
                if d3 + abs(x2 - x3) <= d2:
                    dominated = True
                    break
            if dominated:
                continue
            entries[nb] = [(x3, d3) for x3, d3 in kept
                           if d2 + abs(x3 - x2) > d3]
            entries[nb].append((x2, d2))
            heappush(heap, (d2, nb, x2))
            if nb == goal_run:
                cand = d2 + abs(ec - x2)
                if best < 0 or cand < best:
                    best = cand
    return best


def solve_corridor(rows, height, width, sr, sc, er, ec):
    """Pick the corridor lane by mean run length, then solve exactly."""
    tab = _TAB_BITS
    nruns = 0
    open_cells = 0
    for r in range(height):
        t = rows[r].translate(tab)
        open_cells += t.count(b"1")
        nruns += t.count(b"01") + (1 if t[:1] == b"1" else 0)
    if open_cells >= _RUN_MIN_AVG * nruns:
        return solve_runs(rows, height, width, sr, sc, er, ec)
    return solve_flat(rows, height, width, sr, sc, er, ec)


def solve_bits(rows, height, width, sr, sc, er, ec):
    """Bidirectional bitboard BFS, two layers per turn, exact."""
    stride = width + 1
    tab = _TAB_BITS
    rowbits = []
    append_bit = rowbits.append
    open_cells = 0
    for r in range(height):
        b = int(rows[r].translate(tab), 2)
        append_bit(b)
        open_cells += b.bit_count()
    # Corridor mazes (perfect, serpentine, snake) have almost no cell
    # with three or more open neighbours; every other family has many.
    # The fraction is computed on the row bits before the full mask is
    # assembled, so corridor mazes never pay for mask assembly or for
    # bitboard layers they would lose. The scan stops as soon as the
    # fraction is known to pass the threshold.
    if open_cells == height * width:
        return abs(sr - er) + abs(sc - ec)
    deg3 = 0
    nruns = 0
    corridor = open_cells * 4 <= height * width * 3
    if open_cells * 25 <= height * width * 13:
        # At most about half the cells open: only corridor families
        # (perfect, braided, serpentine, snake) live down here, so the
        # degree scan can be skipped and only the run count is needed.
        for b in rowbits:
            nruns += (b & ~(b >> 1)).bit_count()
    elif corridor:
        for r in range(height):
            b = rowbits[r]
            nruns += (b & ~(b >> 1)).bit_count()
            m1 = (b << 1) & b
            m2 = (b >> 1) & b
            m3 = rowbits[r - 1] & b if r > 0 else 0
            m4 = rowbits[r + 1] & b if r + 1 < height else 0
            a = m1 ^ m2
            c = m3 ^ m4
            hi = (m1 & m2) | (m3 & m4) | (a & c)
            deg3 += (hi & ((a ^ c) | (m1 & m2 & m3 & m4))).bit_count()
            if deg3 * 20 > open_cells * 3:
                corridor = False
                break
    if corridor:
        if open_cells >= _RUN_MIN_AVG * nruns:
            return solve_runs(rows, height, width, sr, sc, er, ec)
        return solve_flat(rows, height, width, sr, sc, er, ec)
    open_mask = 0
    shift = 0
    for b in rowbits:
        open_mask |= b << shift
        shift += stride
    start_bit = 1 << (sr * stride + (width - 1 - sc))
    goal_bit = 1 << (er * stride + (width - 1 - ec))
    if start_bit == goal_bit:
        return 0
    front_a = start_bit
    front_b = goal_bit
    avail_a = open_mask ^ start_bit
    avail_b = open_mask ^ goal_bit
    depth_a = 0
    depth_b = 0
    count_a = 1
    count_b = 1
    streak = 0
    sw_frontier = _SWITCH_FRONTIER
    sw_streak = _SWITCH_STREAK
    while True:
        if count_a <= count_b:
            seen_b = open_mask ^ avail_b
            mid = ((front_a << 1) | (front_a >> 1)
                   | (front_a << stride) | (front_a >> stride)) & avail_a
            if mid & seen_b:
                return depth_a + 1 + depth_b
            if not mid:
                return -1
            avail_a ^= mid
            new = ((mid << 1) | (mid >> 1)
                   | (mid << stride) | (mid >> stride)) & avail_a
            if new & seen_b:
                return depth_a + 2 + depth_b
            if not new:
                return -1
            avail_a ^= new
            front_a = new
            depth_a += 2
            count_a = new.bit_count()
        else:
            seen_a = open_mask ^ avail_a
            mid = ((front_b << 1) | (front_b >> 1)
                   | (front_b << stride) | (front_b >> stride)) & avail_b
            if mid & seen_a:
                return depth_b + 1 + depth_a
            if not mid:
                return -1
            avail_b ^= mid
            new = ((mid << 1) | (mid >> 1)
                   | (mid << stride) | (mid >> stride)) & avail_b
            if new & seen_a:
                return depth_b + 2 + depth_a
            if not new:
                return -1
            avail_b ^= new
            front_b = new
            depth_b += 2
            count_b = new.bit_count()
        if count_a <= sw_frontier and count_b <= sw_frontier:
            streak += 1
            if streak >= sw_streak:
                visited = (2 * open_cells
                           - avail_a.bit_count() - avail_b.bit_count())
                if visited * 5 >= open_cells * 3:
                    # Most of the maze is already explored; finishing on
                    # masks beats restarting on another lane.
                    streak = -1000000000
                else:
                    return solve_corridor(rows, height, width,
                                          sr, sc, er, ec)
        else:
            streak = 0


def solve(data):
    """Solve one whole batch given as bytes; return the output text."""
    toks = data.split()
    if not toks:
        return ""
    total = int(toks[0])
    pos = 1
    answers = []
    append = answers.append
    for _ in range(total):
        height = int(toks[pos])
        width = int(toks[pos + 1])
        pos += 2
        rows = toks[pos:pos + height]
        pos += height
        joined = b"".join(rows)
        si = joined.find(b"S")
        ei = joined.find(b"E")
        if si < 0 or ei < 0:
            sr = -1
            er = -1
        else:
            sr, sc = divmod(si, width)
            er, ec = divmod(ei, width)
        if sr < 0 or er < 0:
            append("-1")
        elif height * width <= _FLAT_CELLS:
            append(str(solve_flat(rows, height, width, sr, sc, er, ec)))
        else:
            append(str(solve_bits(rows, height, width, sr, sc, er, ec)))
    return "\n".join(answers) + "\n"


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = []
    if os.path.isdir(in_dir):
        names = sorted(n for n in os.listdir(in_dir) if n.endswith(".in"))
    if names:
        os.makedirs(out_dir, exist_ok=True)
        for name in names:
            with open(os.path.join(in_dir, name), "rb") as fh:
                result = solve(fh.read())
            with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
                fh.write(result)
    else:
        data = sys.stdin.buffer.read()
        if data.strip():
            sys.stdout.write(solve(data))


if __name__ == "__main__":
    main()
