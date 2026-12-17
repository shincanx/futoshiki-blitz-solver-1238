import os
import sys

# Geometry per grid size, built on first use: peers (same row or
# column), row/column cell lists, and per-cell count offsets.
GEOM = {}


def geom(n):
    got = GEOM.get(n)
    if got is None:
        rows = [tuple(r * n + c for c in range(n)) for r in range(n)]
        cols = [tuple(r * n + c for r in range(n)) for c in range(n)]
        peers = []
        for r in range(n):
            for c in range(n):
                peers.append(tuple(
                    [r * n + k for k in range(n) if k != c] +
                    [k * n + c for k in range(n) if k != r]))
        info = [(i // n * n, i % n * n, rows[i // n], cols[i % n])
                for i in range(n * n)]
        got = GEOM[n] = (rows, cols, peers, info)
    return got

DIGITS = "12345678"
# Lookup tables over domain masks (values are bits 0..7).
BITIDX = [0] * 256
for _v in range(8):
    BITIDX[1 << _v] = _v
LOWKEEP = [0] * 256   # keep values above the mask's minimum
HIKEEP = [0] * 256    # keep values below the mask's maximum
for _d in range(1, 256):
    LOWKEEP[_d] = ~((_d & -_d) * 2 - 1)
    HIKEEP[_d] = (1 << (_d.bit_length() - 1)) - 1


def solve(n, grid, ineq):
    """grid: list of n*n ints (0 empty). ineq: list of (smaller, larger)
    cell indices. Returns list of n*n solved values."""
    m = n * n
    full = (1 << n) - 1
    rows, cols, peers, info = geom(n)
    succ = [[] for _ in range(m)]   # succ[i]: cells that must exceed i
    pred = [[] for _ in range(m)]   # pred[i]: cells that must be below i
    for a, b in ineq:
        succ[a].append(b)
        pred[b].append(a)
    deg = [len(succ[i]) + len(pred[i]) for i in range(m)]

    def propagate(dom, rc, cc, pending):
        """Apply pending (cell, newdomain) shrinks, then propagate to a
        fixed point: singleton peer elimination, inequality bound
        trimming, and hidden singles in rows/columns (rc/cc count, per
        row/column and value, how many cells can still take it).
        Returns False on contradiction."""
        stack = []
        inq = bytearray(m)

        def shrink(i, nd):
            d = dom[i]
            if nd == d:
                return True
            if nd == 0:
                return False
            removed = d & ~nd
            dom[i] = nd
            # Only a shrink that moves a bound (or settles the cell) can
            # force anything through peers/inequalities; a middle value
            # vanishing matters only via the hidden-single counts below.
            if not inq[i] and (nd & (nd - 1) == 0 or
                               (d & -d) != (nd & -nd) or
                               d.bit_length() != nd.bit_length()):
                inq[i] = 1
                stack.append(i)
            rb, cb, rowcells, colcells = info[i]
            while removed:
                b = removed & -removed
                removed ^= b
                v = BITIDX[b]
                k = rc[rb + v] - 1
                rc[rb + v] = k
                if k == 0:
                    return False
                if k == 1:
                    for q in rowcells:
                        if dom[q] & b:
                            if dom[q] != b and not shrink(q, b):
                                return False
                            break
                k = cc[cb + v] - 1
                cc[cb + v] = k
                if k == 0:
                    return False
                if k == 1:
                    for q in colcells:
                        if dom[q] & b:
                            if dom[q] != b and not shrink(q, b):
                                return False
                            break
            return True

        for i, nd in pending:
            if not shrink(i, nd & dom[i]):
                return False
        while stack:
            i = stack.pop()
            inq[i] = 0
            d = dom[i]
            if d & (d - 1) == 0:
                for p in peers[i]:
                    if dom[p] & d:
                        if not shrink(p, dom[p] & ~d):
                            return False
            # i smaller than succ: succ value > min(i)
            keep = LOWKEEP[d]
            for j in succ[i]:
                if dom[j] & ~keep:
                    if not shrink(j, dom[j] & keep):
                        return False
            # i larger than pred: pred value < max(i)
            keep = HIKEEP[d]
            for j in pred[i]:
                if dom[j] & ~keep:
                    if not shrink(j, dom[j] & keep):
                        return False
        return True

    def search(dom, rc, cc, pending):
        if not propagate(dom, rc, cc, pending):
            return None
        # Branch on the open cell with fewest candidates (ties: most
        # inequality neighbours first) -- unless some value has about
        # as few homes in a row or column, in which case branching on
        # where that value goes prunes harder.
        best = -1
        best_key = 999
        best_cnt = 99
        for i in range(m):
            cnt = dom[i].bit_count()
            if cnt > 1:
                key = cnt * 16 - deg[i]
                if key < best_key:
                    best_key = key
                    best = i
                    best_cnt = cnt
        if best < 0:
            return dom
        punit = None
        pbit = 0
        pk = best_cnt + 1
        for idx in range(m):
            k = rc[idx]
            if 1 < k <= pk:
                pk = k
                punit = rows[idx // n]
                pbit = 1 << (idx % n)
            k = cc[idx]
            if 1 < k <= pk:
                pk = k
                punit = cols[idx // n]
                pbit = 1 << (idx % n)
        if punit is not None:
            for q in punit:
                if dom[q] & pbit and dom[q] != pbit:
                    got = search(dom[:], rc[:], cc[:], ((q, pbit),))
                    if got is not None:
                        return got
            return None
        d = dom[best]
        while d:
            b = d & -d
            d ^= b
            got = search(dom[:], rc[:], cc[:], ((best, b),))
            if got is not None:
                return got
        return None

    # Inequality chains bound each cell before search starts: a cell
    # above a chain of L smaller cells is at least L+1, and dually at
    # most n-L below a chain of L larger cells (longest paths in the
    # inequality DAG, found by topological order).
    lo = [1] * m
    hi = [n] * m
    indeg = [len(pred[i]) for i in range(m)]
    topo = [i for i in range(m) if indeg[i] == 0]
    for i in topo:
        for j in succ[i]:
            if lo[j] < lo[i] + 1:
                lo[j] = lo[i] + 1
            indeg[j] -= 1
            if indeg[j] == 0:
                topo.append(j)
    for i in reversed(topo):
        for j in pred[i]:
            if hi[j] > hi[i] - 1:
                hi[j] = hi[i] - 1
    dom = [full] * m
    rc = [n] * m
    cc = [n] * m
    pending = [(i, ((1 << hi[i]) - 1) & ~((1 << (lo[i] - 1)) - 1))
               for i in range(m) if lo[i] > 1 or hi[i] < n]
    pending += [(i, 1 << (grid[i] - 1)) for i in range(m) if grid[i]]
    solved = search(dom, rc, cc, pending)
    return [d.bit_length() for d in solved]


def run(data):
    nums = list(map(int, data.split()))
    pos = 1
    out = []
    for _ in range(nums[0]):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        m = n * n
        grid = nums[pos:pos + m]
        pos += m
        ineq = []
        for _ in range(k):
            r1, c1, r2, c2 = nums[pos:pos + 4]
            pos += 4
            ineq.append((r1 * n + c1, r2 * n + c2))
        vals = solve(n, grid, ineq)
        for r in range(n):
            out.append(" ".join(DIGITS[vals[r * n + c] - 1]
                                 for c in range(n)))
    return "\n".join(out) + "\n"


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    try:
        names = [f for f in os.listdir(in_dir) if f.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = sorted(names)[0]
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
        result = run(data)
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output", os.path.basename(name[:-3] + ".out")), "w") as fh:
            fh.write(result)
    else:
        sys.stdout.write(run(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
