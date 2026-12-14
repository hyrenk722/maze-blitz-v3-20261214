#!/usr/bin/env python3
"""64-Maze Blitz solver, first version: plain breadth-first search.

Reads every .in file in the input directory (MAKEFUN_INPUT_DIR, default
/input) and writes the matching .out file in the output directory
(MAKEFUN_OUTPUT_DIR, default /output). When no input files are present it
falls back to reading standard input and printing the answers, which is
what the public sample check does.

Each input file holds a batch of mazes: line 1 is T, then per maze a line
"R C" followed by R lines of C characters ('.' open, '#' wall, 'S' start,
'E' exit). The answer per maze is the fewest 4-directional steps from S
to E, or -1 when E cannot be reached.
"""

import os
import sys
from collections import deque


def solve_one(rows, height, width, start, goal):
    """Shortest path length in one maze, or -1. Plain layered BFS."""
    if start == goal:
        return 0
    dist = [[-1] * width for _ in range(height)]
    sr, sc = start
    er, ec = goal
    dist[sr][sc] = 0
    queue = deque()
    queue.append((sr, sc))
    while queue:
        r, c = queue.popleft()
        d = dist[r][c] + 1
        if r > 0 and rows[r - 1][c] != 35 and dist[r - 1][c] < 0:
            if r - 1 == er and c == ec:
                return d
            dist[r - 1][c] = d
            queue.append((r - 1, c))
        if r + 1 < height and rows[r + 1][c] != 35 and dist[r + 1][c] < 0:
            if r + 1 == er and c == ec:
                return d
            dist[r + 1][c] = d
            queue.append((r + 1, c))
        if c > 0 and rows[r][c - 1] != 35 and dist[r][c - 1] < 0:
            if r == er and c - 1 == ec:
                return d
            dist[r][c - 1] = d
            queue.append((r, c - 1))
        if c + 1 < width and rows[r][c + 1] != 35 and dist[r][c + 1] < 0:
            if r == er and c + 1 == ec:
                return d
            dist[r][c + 1] = d
            queue.append((r, c + 1))
    return -1


def solve(data):
    """Solve one whole batch given as bytes; return the output text."""
    toks = data.split()
    if not toks:
        return ""
    total = int(toks[0])
    pos = 1
    answers = []
    for _ in range(total):
        height = int(toks[pos])
        width = int(toks[pos + 1])
        pos += 2
        rows = toks[pos:pos + height]
        pos += height
        start = None
        goal = None
        for r in range(height):
            i = rows[r].find(b"S")
            if i >= 0:
                start = (r, i)
            j = rows[r].find(b"E")
            if j >= 0:
                goal = (r, j)
        if start is None or goal is None:
            answers.append("-1")
        else:
            answers.append(str(solve_one(rows, height, width, start, goal)))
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
