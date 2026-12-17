"""Futoshiki Blitz solver.

Reads a batch of Futoshiki puzzles from the single .in file in
$MAKEFUN_INPUT_DIR (default /input) and writes the solved grids to the
matching .out file in $MAKEFUN_OUTPUT_DIR (default /output). With no
input file present it reads standard input and writes standard output,
so the brief's sample command works by hand.

Method: every cell keeps its possible values as a bitmask (bit v set =
value v still possible). A work queue holds the cells whose mask just
shrank; processing a cell removes its value from its row and column
when it is down to one value, and pushes each inequality's bound
through the other cell (the smaller side stays below the larger side's
largest value, the larger side stays above the smaller side's smallest
value), so bounds travel through empty cells. When propagation settles,
search branches on the open cell with the fewest values left (MRV),
trying its values smallest first, copying the masks per branch.
"""

import os
import sys

_PEERS = {}
_UNITS = {}


def peers_for(n):
    peers = _PEERS.get(n)
    if peers is None:
        peers = []
        for r in range(n):
            for c in range(n):
                cell_peers = [r * n + cc for cc in range(n) if cc != c]
                cell_peers += [rr * n + c for rr in range(n) if rr != r]
                peers.append(tuple(cell_peers))
        peers = tuple(peers)
        _PEERS[n] = peers
    return peers


def units_for(n):
    units = _UNITS.get(n)
    if units is None:
        units = [tuple(r * n + c for c in range(n)) for r in range(n)]
        units += [tuple(r * n + c for r in range(n)) for c in range(n)]
        units = tuple(units)
        _UNITS[n] = units
    return units


def propagate_queue(dom, queue, peers, less, greater, changed):
    """Queue-driven shrinking; appends every shrunken cell to changed."""
    in_queue = bytearray(len(dom))
    for i in queue:
        in_queue[i] = 1
    while queue:
        i = queue.pop()
        in_queue[i] = 0
        d = dom[i]
        if d & (d - 1) == 0:
            # One value left: it leaves the whole row and column.
            for p in peers[i]:
                pd = dom[p]
                if pd & d:
                    nd = pd & ~d
                    if not nd:
                        return False
                    dom[p] = nd
                    changed.append(p)
                    if not in_queue[p]:
                        in_queue[p] = 1
                        queue.append(p)
        if greater[i] or less[i]:
            lo = (d & -d).bit_length() - 1
            hi = d.bit_length() - 1
            # i < b: b must stay above i's smallest possible value.
            keep_above = ~((1 << (lo + 1)) - 1)
            for b in greater[i]:
                bd = dom[b]
                nd = bd & keep_above
                if nd != bd:
                    if not nd:
                        return False
                    dom[b] = nd
                    changed.append(b)
                    if not in_queue[b]:
                        in_queue[b] = 1
                        queue.append(b)
            # c < i: c must stay below i's largest possible value.
            keep_below = (1 << hi) - 1
            for c in less[i]:
                cd = dom[c]
                nd = cd & keep_below
                if nd != cd:
                    if not nd:
                        return False
                    dom[c] = nd
                    changed.append(c)
                    if not in_queue[c]:
                        in_queue[c] = 1
                        queue.append(c)
    return True


def propagate(dom, queue, peers, less, greater, units, n):
    """Shrink masks to a fixed point; False on contradiction.

    Alternates the work queue with hidden-single scans of just the rows
    and columns a shrunken mask touches: a value that fits in one cell
    of its row or column is placed there and feeds the queue again.
    """
    changed = list(queue)
    if not propagate_queue(dom, queue, peers, less, greater, changed):
        return False
    while True:
        dirty = set()
        for i in changed:
            dirty.add(i // n)
            dirty.add(n + i % n)
        assign = []
        for u in dirty:
            counts = [0] * (n + 1)
            where = [-1] * (n + 1)
            for i in units[u]:
                d = dom[i]
                while d:
                    bit = d & -d
                    d ^= bit
                    v = bit.bit_length() - 1
                    counts[v] += 1
                    where[v] = i
            for v in range(1, n + 1):
                cv = counts[v]
                if cv == 0:
                    return False
                if cv == 1:
                    i = where[v]
                    if dom[i] != (1 << v):
                        assign.append((i, 1 << v))
        if not assign:
            return True
        queue = []
        changed = []
        for i, bit in assign:
            if not dom[i] & bit:
                return False
            if dom[i] != bit:
                dom[i] = bit
                queue.append(i)
                changed.append(i)
        if not queue:
            return True
        if not propagate_queue(dom, queue, peers, less, greater, changed):
            return False


def search(dom, peers, less, greater, units, n):
    best = -1
    best_count = 99
    best_mask = 0
    for i, d in enumerate(dom):
        count = d.bit_count()
        if 1 < count < best_count:
            best = i
            best_count = count
            best_mask = d
            if count == 2:
                break
    if best < 0:
        return dom
    mask = best_mask
    while mask:
        bit = mask & -mask
        mask ^= bit
        branch = dom[:]
        branch[best] = bit
        if propagate(branch, [best], peers, less, greater, units, n):
            solved = search(branch, peers, less, greater, units, n)
            if solved is not None:
                return solved
    return None


def solve_batch(nums):
    out_lines = []
    pos = 1
    for _ in range(nums[0]):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        m = n * n
        full = (1 << (n + 1)) - 2  # bits 1..n
        dom = [full] * m
        queue = []
        for i in range(m):
            v = nums[pos + i]
            if v:
                dom[i] = 1 << v
                queue.append(i)
        pos += m
        less = [[] for _ in range(m)]
        greater = [[] for _ in range(m)]
        seen = bytearray(m)
        for i in queue:
            seen[i] = 1
        for _ in range(k):
            a = nums[pos] * n + nums[pos + 1]
            b = nums[pos + 2] * n + nums[pos + 3]
            pos += 4
            greater[a].append(b)
            less[b].append(a)
            if not seen[a]:
                seen[a] = 1
                queue.append(a)
            if not seen[b]:
                seen[b] = 1
                queue.append(b)
        peers = peers_for(n)
        units = units_for(n)
        if not propagate(dom, queue, peers, less, greater, units, n):
            raise ValueError("puzzle has no solution")
        solved = search(dom, peers, less, greater, units, n)
        if solved is None:
            raise ValueError("puzzle has no solution")
        for r in range(n):
            row = solved[r * n:(r + 1) * n]
            out_lines.append(" ".join(str(d.bit_length() - 1) for d in row))
    return "\n".join(out_lines) + "\n"


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    try:
        for entry in os.listdir(in_dir):
            if entry.endswith(".in"):
                name = entry
                break
    except OSError:
        name = None
    if name is None:
        data = sys.stdin.buffer.read()
        if data.strip():
            sys.stdout.write(solve_batch(list(map(int, data.split()))))
        return
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    result = solve_batch(list(map(int, data.split())))
    out_path = os.path.join(out_dir, name[:-3] + ".out")
    try:
        fh = open(out_path, "w")
    except OSError:
        os.makedirs(out_dir, exist_ok=True)
        fh = open(out_path, "w")
    with fh:
        fh.write(result)
    os.chmod(out_path, 0o644)


if __name__ == "__main__":
    main()
