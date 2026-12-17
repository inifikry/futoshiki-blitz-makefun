import os
import sys

CACHE = {}
STR = ("", "1", "2", "3", "4", "5", "6", "7", "8")


def setup_for(n):
    """Per-size tables: row/column peers, units, and bound masks."""
    got = CACHE.get(n)
    if got is None:
        peers = [tuple([r * n + k for k in range(n) if k != c] +
                       [k * n + c for k in range(n) if k != r])
                 for r in range(n) for c in range(n)]
        units = [tuple(r * n + c for c in range(n)) for r in range(n)] + \
                [tuple(r * n + c for r in range(n)) for c in range(n)]
        unit_mask = [(1 << (i // n)) | (1 << (n + i % n))
                     for i in range(n * n)]
        full = (1 << n) - 1
        above = [full & ~((1 << v) - 1) for v in range(n + 2)]
        below = [(1 << (v - 1)) - 1 if v else 0 for v in range(n + 2)]
        got = (peers, units, unit_mask, above, below)
        CACHE[n] = got
    return got


def solve(n, givens, ineq):
    """givens: list of N*N ints (0 = empty). ineq: list of (a, b) cell
    indices meaning value[a] < value[b]. Returns the list of values."""
    m = n * n
    full = (1 << n) - 1
    peers, units, unit_mask, above_m, below_m = setup_for(n)
    up = [[] for _ in range(m)]    # up[i]: cells that must exceed i
    down = [[] for _ in range(m)]  # down[i]: cells that must be below i
    for a, b in ineq:
        up[a].append(b)
        down[b].append(a)
    # Branching weights (dom/wdeg): start at the inequality degree and
    # grow for cells whose propagation runs into a contradiction, so
    # search focuses on the cells that keep causing failures.
    weights = [len(up[i]) + len(down[i]) for i in range(m)]

    dom0 = [full] * m
    stack0 = []
    seen = bytearray(m)
    for i, g in enumerate(givens):
        if g:
            dom0[i] = 1 << (g - 1)
            if not seen[i]:
                seen[i] = 1
                stack0.append(i)
    for a, b in ineq:
        if not seen[a]:
            seen[a] = 1
            stack0.append(a)
        if not seen[b]:
            seen[b] = 1
            stack0.append(b)

    def propagate(dom, stack):
        """Queue-driven propagation. Returns a mask of the rows/columns
        whose cells shrank, or -1 on contradiction."""
        inq = bytearray(m)
        for i in stack:
            inq[i] = 1
        dirty = 0
        while stack:
            i = stack.pop()
            inq[i] = 0
            d = dom[i]
            if d & (d - 1) == 0:
                # Singleton: remove its value from row and column peers.
                nd = ~d
                for p in peers[i]:
                    dp = dom[p]
                    if dp & d:
                        dp &= nd
                        if not dp:
                            weights[i] += 1
                            return -1
                        dom[p] = dp
                        dirty |= unit_mask[p]
                        if not inq[p]:
                            inq[p] = 1
                            stack.append(p)
            if up[i] or down[i]:
                # Inequality bounds through this cell, even while empty:
                # cells above i must exceed min(i); cells below i must
                # stay under max(i). Re-queueing trimmed cells carries
                # the bounds along whole inequality chains.
                lo = (d & -d).bit_length()
                if lo > 1:
                    above = above_m[lo]
                    for j in up[i]:
                        dj = dom[j]
                        if dj & ~above:
                            dj &= above
                            if not dj:
                                weights[i] += 1
                                return -1
                            dom[j] = dj
                            dirty |= unit_mask[j]
                            if not inq[j]:
                                inq[j] = 1
                                stack.append(j)
                hi = d.bit_length()
                if hi < n:
                    below = below_m[hi]
                    for j in down[i]:
                        dj = dom[j]
                        if dj & ~below:
                            dj &= below
                            if not dj:
                                weights[i] += 1
                                return -1
                            dom[j] = dj
                            dirty |= unit_mask[j]
                            if not inq[j]:
                                inq[j] = 1
                                stack.append(j)
        return dirty

    def hidden_singles(dom, dirty):
        """Assign values that fit in only one cell of a changed row or
        column. Returns the changed cells, or None on contradiction."""
        changed = []
        while dirty:
            low = dirty & -dirty
            dirty ^= low
            unit = units[low.bit_length() - 1]
            once = twice = 0
            for i in unit:
                d = dom[i]
                twice |= once & d
                once |= d
            if once != full:
                return None
            singles = once & ~twice
            while singles:
                bit = singles & -singles
                singles ^= bit
                for i in unit:
                    if dom[i] & bit:
                        if dom[i] != bit:
                            dom[i] = bit
                            changed.append(i)
                        break
        return changed

    def search(dom, stack, dirty):
        while True:
            got = propagate(dom, stack)
            if got < 0:
                return None
            dirty |= got
            changed = hidden_singles(dom, dirty)
            if changed is None:
                return None
            if not changed:
                break
            dirty = 0
            for i in changed:
                dirty |= unit_mask[i]
            stack = changed
        # Branch on the open cell minimizing candidates / weight.
        best = -1
        best_key = 99.0
        for i, d in enumerate(dom):
            if d & (d - 1):
                key = d.bit_count() / (weights[i] + 0.5)
                if key < best_key:
                    best = i
                    best_key = key
        if best < 0:
            return dom
        d = dom[best]
        while d:
            bit = d & -d
            d ^= bit
            child = dom[:]
            child[best] = bit
            got = search(child, [best], unit_mask[best])
            if got is not None:
                return got
        return None

    dom = search(dom0, stack0, (1 << (2 * n)) - 1)
    return [d.bit_length() for d in dom]


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    try:
        for fn in sorted(os.listdir(in_dir)):
            if fn.endswith(".in"):
                name = fn
                break
    except OSError:
        pass
    if name is not None:
        with open(os.path.join(in_dir, name), "rb") as f:
            data = f.read()
    else:
        data = sys.stdin.buffer.read()

    nums = list(map(int, data.split()))
    pos = 1
    out_lines = []
    for _ in range(nums[0]):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        m = n * n
        givens = nums[pos:pos + m]
        pos += m
        ineq = []
        for _ in range(k):
            r1, c1, r2, c2 = nums[pos:pos + 4]
            pos += 4
            ineq.append((r1 * n + c1, r2 * n + c2))
        sol = solve(n, givens, ineq)
        for r in range(n):
            out_lines.append(" ".join(STR[v] for v in sol[r * n:(r + 1) * n]))
    text = "\n".join(out_lines) + "\n"

    if name is not None:
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as f:
            f.write(text)
    else:
        sys.stdout.write(text)


main()
