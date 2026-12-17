#!/usr/bin/env python3
"""Futoshiki Blitz solver.

Reads a batch of Futoshiki puzzles and outputs the solved grids.

Strategy (built for speed on N=4..8, T<=32):
  * Domain of every cell is a small int bitmask (bit v-1 set <=> value
    v still possible), so domain operations are single integer ops.
  * Initial bounds come from the longest inequality chain through each
    cell in the constraint DAG (a cell with a chain of L smaller cells
    below it is at least L+1, symmetrically from above).
  * Propagation is incremental: a work queue of cells whose domain
    just shrank. Processing a cell enforces
      - arc consistency on its inequalities (cells below it must stay
        under its max, cells above it must stay over its min),
      - singleton elimination across its row/column peers,
      - hidden singles for exactly the values just removed from it
        (a value left with one home in a row/column is forced there).
    Only consequences of actual removals are ever examined, and a
    child search node starts the queue from the single branched cell,
    inheriting the parent's fully propagated domains.
  * Branching picks the unresolved cell with the smallest domain
    (MRV), tie-broken by degree, and tries values in the direction
    its inequality neighbourhood suggests (small first when it must
    sit below many cells, large first when above many).
  * Two phases: the plain search runs with a node budget, which
    solves ordinary puzzles at full speed. Only if the budget is
    exhausted (a genuinely hard, near-minimal puzzle) does it restart
    with stronger branching -- exact-cover style branching on a
    value that has fewer homes in a row/column than the MRV cell has
    values, plus dynamic-degree/activity tie-breaking -- which cuts
    the search tree roughly in half on such puzzles.
  * Peers/units are precomputed once per board size and cached across
    the puzzles of a batch.
"""

import os
import sys
from glob import glob

# Cache: N -> (units, peers, cell_units, unit_masks)
_STRUCT_CACHE = {}


def _structures(n):
    """Rows+columns (units), peer lists, each cell's two units, and
    a bitmask of cells per unit."""
    hit = _STRUCT_CACHE.get(n)
    if hit is not None:
        return hit
    units = []
    for r in range(n):
        units.append(tuple(r * n + c for c in range(n)))
    for c in range(n):
        units.append(tuple(r * n + c for r in range(n)))
    units = tuple(units)
    peers = []
    cell_units = []
    for r in range(n):
        for c in range(n):
            p = [r * n + cc for cc in range(n) if cc != c]
            p += [rr * n + c for rr in range(n) if rr != r]
            peers.append(tuple(p))
            cell_units.append((units[r], units[n + c]))
    unit_masks = tuple(sum(1 << c for c in u) for u in units)
    hit = (units, tuple(peers), tuple(cell_units), unit_masks)
    _STRUCT_CACHE[n] = hit
    return hit


def _propagate(dom, n, peers, cell_units, greater, smaller,
               stack, pending, inqueue):
    """Run the removal queue to a fixpoint. False on contradiction.

    ``pending[c]`` is the mask of values removed from cell c that have
    not been processed yet; ``stack`` holds the cells to process.
    """
    while stack:
        c = stack.pop()
        inqueue[c] = 0
        removed = pending[c]
        pending[c] = 0
        d = dom[c]
        if not d:
            return False

        # Arc consistency: cells above c must exceed min(c);
        # cells below c must stay under max(c).
        low = d & -d
        drop = low | (low - 1)          # values <= min(c)
        for b in greater[c]:
            db = dom[b]
            rem = db & drop
            if rem:
                nb = db ^ rem
                if not nb:
                    return False
                dom[b] = nb
                pending[b] |= rem
                if not inqueue[b]:
                    inqueue[b] = 1
                    stack.append(b)
        keep = (1 << (d.bit_length() - 1)) - 1   # values < max(c)
        for a in smaller[c]:
            da = dom[a]
            rem = da & ~keep
            if rem:
                na = da ^ rem
                if not na:
                    return False
                dom[a] = na
                pending[a] |= rem
                if not inqueue[a]:
                    inqueue[a] = 1
                    stack.append(a)

        # Singleton elimination across row/column peers.
        if d & (d - 1) == 0:
            for p in peers[c]:
                dp = dom[p]
                if dp & d:
                    if dp == d:
                        return False
                    dom[p] = dp ^ d
                    pending[p] |= d
                    if not inqueue[p]:
                        inqueue[p] = 1
                        stack.append(p)

        # Hidden singles for the values just removed from c: if such a
        # value has exactly one remaining home in c's row or column,
        # force it there; if it has none, contradiction.
        if removed:
            for unit in cell_units[c]:
                if removed & (removed - 1) == 0:
                    # Fast path: a single removed value.
                    cnt = 0
                    where = -1
                    for c2 in unit:
                        if dom[c2] & removed:
                            cnt += 1
                            where = c2
                            if cnt > 1:
                                break
                    if cnt == 0:
                        return False
                    if cnt == 1 and dom[where] != removed:
                        rem = dom[where] ^ removed
                        dom[where] = removed
                        pending[where] |= rem
                        if not inqueue[where]:
                            inqueue[where] = 1
                            stack.append(where)
                else:
                    counts = [0] * n
                    where = [0] * n
                    for c2 in unit:
                        present = dom[c2] & removed
                        while present:
                            bit = present & -present
                            v = bit.bit_length() - 1
                            counts[v] += 1
                            where[v] = c2
                            present ^= bit
                    m = removed
                    while m:
                        bit = m & -m
                        v = bit.bit_length() - 1
                        cnt = counts[v]
                        if cnt == 0:
                            return False
                        if cnt == 1:
                            w = where[v]
                            if dom[w] != bit:
                                rem = dom[w] ^ bit
                                dom[w] = bit
                                pending[w] |= rem
                                if not inqueue[w]:
                                    inqueue[w] = 1
                                    stack.append(w)
                        m ^= bit
    return True


def _search(dom, ctx, init_cell, init_removed, state):
    """Propagate + branch. Returns solved domains or None.

    ``init_cell`` is the cell whose domain just shrank relative to an
    already-propagated parent (-1 at the root: process every cell).
    ``state`` is [nodes_used, node_limit, aborted, hard_phase].
    """
    (n, peers, cell_units, unit_masks, greater, smaller, degree,
     out_deg, in_deg, neighbor_mask, activity) = ctx
    state[0] += 1
    if state[0] > state[1]:
        state[2] = True
        return None
    cells = n * n
    if init_cell < 0:
        full = (1 << n) - 1
        pending = [full ^ d for d in dom]
        # Singletons last so they are popped (processed) first.
        stack = [c for c in range(cells) if dom[c] & (dom[c] - 1)]
        stack += [c for c in range(cells) if not dom[c] & (dom[c] - 1)]
        inqueue = bytearray(b"\x01" * cells)
    else:
        pending = [0] * cells
        pending[init_cell] = init_removed
        stack = [init_cell]
        inqueue = bytearray(cells)
        inqueue[init_cell] = 1
    if not _propagate(dom, n, peers, cell_units, greater, smaller,
                      stack, pending, inqueue):
        return None

    # MRV: unresolved cell with smallest domain.
    best_size = n + 1
    cand = []
    for c, d in enumerate(dom):
        size = d.bit_count()
        if 1 < size < best_size:
            best_size = size
            cand = [c]
        elif size == best_size and size > 1:
            cand.append(c)
    if not cand:
        return dom  # every cell is a singleton: solved

    if state[3]:
        # Hard phase: exact-cover branching. If some value has fewer
        # remaining homes in a row/column than the MRV cell has
        # values, branch on placing that value instead.
        val_masks = [0] * n
        for c, d in enumerate(dom):
            m = d
            while m:
                bit = m & -m
                val_masks[bit.bit_length() - 1] |= 1 << c
                m ^= bit
        best_cnt = n + 1
        best_homes = 0
        best_bit = 0
        for um in unit_masks:
            for v in range(n):
                homes = val_masks[v] & um
                cnt = homes.bit_count()
                if 1 < cnt < best_cnt:
                    best_cnt = cnt
                    best_homes = homes
                    best_bit = 1 << v
                    if cnt == 2:
                        break
            if best_cnt == 2:
                break
        if best_cnt < best_size:
            m = best_homes
            while m:
                bit = m & -m
                home = bit.bit_length() - 1
                m ^= bit
                child = dom[:]
                child[home] = best_bit
                solved = _search(child, ctx, home,
                                 dom[home] ^ best_bit, state)
                if solved is not None or state[2]:
                    return solved
                activity[home] += 1
            return None
        # Cell branching with activity, then dynamic degree, tie-break.
        unresolved = 0
        for c, d in enumerate(dom):
            if d & (d - 1):
                unresolved |= 1 << c
        best = max(cand, key=lambda c: (
            activity[c],
            (neighbor_mask[c] & unresolved).bit_count()))
    else:
        best = max(cand, key=degree.__getitem__)

    d = dom[best]
    bits = []
    while d:
        bit = d & -d
        bits.append(bit)
        d ^= bit
    # Value ordering: a cell that must sit below many others probably
    # takes a small value, and vice versa.
    if in_deg[best] > out_deg[best]:
        bits.reverse()

    for bit in bits:
        child = dom[:]
        child[best] = bit
        solved = _search(child, ctx, best, dom[best] ^ bit, state)
        if solved is not None or state[2]:
            return solved
        activity[best] += 1
    return None


def solve_one(n, givens, ineq_raw):
    """Solve one puzzle. givens: flat list of n*n ints (0 = empty).
    ineq_raw: iterable of (a, b) flat cell indices with grid[a] < grid[b].
    Returns flat list of solved values."""
    units, peers, cell_units, unit_masks = _structures(n)
    cells = n * n
    full = (1 << n) - 1

    # Dedupe inequalities; build adjacency + degrees.
    greater = [[] for _ in range(cells)]   # a -> cells that must exceed a
    smaller = [[] for _ in range(cells)]   # b -> cells that must be below b
    indeg = [0] * cells
    for a, b in dict.fromkeys(ineq_raw):
        greater[a].append(b)
        smaller[b].append(a)
        indeg[b] += 1
    out_deg = [len(g) for g in greater]
    in_deg = [len(s) for s in smaller]
    degree = [len(peers[c]) + out_deg[c] + in_deg[c] for c in range(cells)]
    greater = [tuple(g) for g in greater]
    smaller = [tuple(s) for s in smaller]

    # Longest inequality chain below / above each cell (DAG longest
    # path via Kahn topological order). Gives tight initial bounds:
    # lo = chain_below + 1, hi = n - chain_above.
    below = [0] * cells
    above = [0] * cells
    if indeg and any(indeg):
        deg = indeg[:]
        stack = [c for c in range(cells) if deg[c] == 0]
        topo = []
        while stack:
            c = stack.pop()
            topo.append(c)
            bc = below[c] + 1
            for b in greater[c]:
                if below[b] < bc:
                    below[b] = bc
                deg[b] -= 1
                if deg[b] == 0:
                    stack.append(b)
        # If the graph somehow had a cycle, topo is short; bounds from
        # the processed prefix are still sound, and propagation/search
        # will settle the rest (the brief guarantees a unique solution,
        # so this cannot happen on valid tests).
        for c in reversed(topo):
            ac = above[c] + 1
            for a in smaller[c]:
                if above[a] < ac:
                    above[a] = ac

    dom = [0] * cells
    for c in range(cells):
        g = givens[c]
        if g:
            dom[c] = 1 << (g - 1)
        else:
            lo = below[c]          # values <= lo are impossible
            hi = n - above[c]      # values > hi are impossible
            dom[c] = full & ~((1 << lo) - 1) & ((1 << hi) - 1)

    neighbor_mask = []
    for c in range(cells):
        m = 0
        for p in peers[c]:
            m |= 1 << p
        for p in greater[c]:
            m |= 1 << p
        for p in smaller[c]:
            m |= 1 << p
        neighbor_mask.append(m)
    activity = [0] * cells
    ctx = (n, peers, cell_units, unit_masks, greater, smaller, degree,
           out_deg, in_deg, neighbor_mask, activity)
    # Phase 1: plain MRV search with a node budget (fast path).
    state = [0, 400, False, False]
    solved = _search(dom[:], ctx, -1, 0, state)
    if solved is None and state[2]:
        # Phase 2: hard puzzle -- restart with exact-cover branching.
        activity = [0] * cells
        ctx = (n, peers, cell_units, unit_masks, greater, smaller,
               degree, out_deg, in_deg, neighbor_mask, activity)
        state = [0, 1 << 62, False, True]
        solved = _search(dom[:], ctx, -1, 0, state)
    if solved is None:
        # The brief guarantees a unique solution; this is only a
        # defensive fallback so output shape stays valid.
        return givens[:]
    return [d.bit_length() for d in solved]


def solve_batch(data):
    """Parse one input blob (bytes) and return the output text."""
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    pos = 0
    t = nums[pos]
    pos += 1
    out_lines = []
    for _ in range(t):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        cells = n * n
        givens = nums[pos:pos + cells]
        pos += cells
        ineq = []
        append = ineq.append
        for _ in range(k):
            r1 = nums[pos]
            c1 = nums[pos + 1]
            r2 = nums[pos + 2]
            c2 = nums[pos + 3]
            pos += 4
            append((r1 * n + c1, r2 * n + c2))
        grid = solve_one(n, givens, ineq)
        for r in range(n):
            base = r * n
            out_lines.append(" ".join(map(str, grid[base:base + n])))
    return "\n".join(out_lines) + ("\n" if out_lines else "")


def main():
    inputs = sorted(glob("/input/*.in"))
    if inputs:
        os.makedirs("/output", exist_ok=True)
        chunks = []
        for path in inputs:
            with open(path, "rb") as fh:
                text = solve_batch(fh.read())
            name = os.path.basename(path)
            out_path = os.path.join("/output", name[:-3] + ".out")
            with open(out_path, "w") as fh:
                fh.write(text)
            chunks.append(text)
        sys.stdout.write("".join(chunks))
    else:
        data = sys.stdin.buffer.read()
        if data.split():
            sys.stdout.write(solve_batch(data))


if __name__ == "__main__":
    main()
