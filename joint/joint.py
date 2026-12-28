#!/usr/bin/env python3
"""The zipper joint: two pieces, k holes, 2k+1 slides. Sliding only, no turning.

    python3 joint.py            table for blocks 4 to 10 wide
    python3 joint.py 6 3        draw one and list its slides (this is the one in the print files)
"""
import sys
from collections import deque

STEPS = [(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)]

def build(n, k):
    """n x n x 3 block. Floor, then a middle layer with a diagonal wall, then a lid."""
    A, B = set(), set()
    for y in range(n):
        for x in range(n):
            A.add((x, y, 0))
            if x == y - 1 and y >= n - k: pass                        # the k holes
            elif x > y or (x < y - 1 and y >= n - k): B.add((x, y, 1))
            else: A.add((x, y, 1))
            (B if x == n - 1 or y == n - 1 else A).add((x, y, 2))
    return A, B

def slides(A, B, size):
    """Fewest straight slides that take B out of A, as the list of stops. None if it can't be done."""
    start = (0, 0, 0); came = {start: None}; queue = deque([start])
    while queue:
        here = queue.popleft()
        for step in STEPS:
            there = here
            while True:
                there = tuple(a + b for a, b in zip(there, step))
                if any(abs(t) >= s for t, s in zip(there, size)):
                    path = [there]
                    while here is not None: path.append(here); here = came[here]
                    return path[::-1]
                if any(tuple(b + t for b, t in zip(cell, there)) in A for cell in B): break
                if there not in came: came[there] = here; queue.append(there)
    return None

if __name__ == "__main__":
    if len(sys.argv) == 3:
        n, k = map(int, sys.argv[1:]); A, B = build(n, k)
        for y in reversed(range(n)):
            print("   ".join("".join("A" if (x,y,z) in A else "B" if (x,y,z) in B else "." for x in range(n)) for z in range(3)))
        path = slides(A, B, (n, n, 3)); print(len(path) - 1, "slides:", path)
    else:
        for n in range(4, 11):
            print(f"{n} wide:", ", ".join(f"{k} holes {len(slides(*build(n, k), (n, n, 3))) - 1}" for k in range(1, n - 2)))
