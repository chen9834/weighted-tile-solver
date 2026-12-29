"""Exact weighted 4x4 rotate-and-flip solver. Python 3.13, standard library.

The internal board is the input XOR a checkerboard. Each move then just
permutes four bits. Run one A* from the target with reversed arc prices.
A secondary additive pattern database is built and consulted only on demand.
"""
import gc
import math
from operator import itemgetter
import os
import sys


FIRST = itemgetter(0)
INF = 2000
_ROT = None
_G_ARR = None
_ASTAR_BKTS = None
_PDB_BKTS = None
_UNIT = None


def _init_tables():
    """Price-independent byte permutations and the two half-board projections."""
    global _ROT, _HIGH, _MIDDLE, _REV, _TOP, _BOTTOM, _TRANS, _SWAP
    global _G_ARR, _ASTAR_BKTS, _PDB_BKTS
    if _ROT is not None:
        return
    rot = []
    for j in range(3):
        a, b = 1 << j, 2 << j
        c, d = a << 4, b << 4
        keep = 255 ^ (a | b | c | d)
        cw = [(x & keep) | ((x & a) << 1) | ((x & b) << 4)
              | ((x & d) >> 1) | ((x & c) >> 4) for x in range(256)]
        ccw = [0] * 256
        for x, y in enumerate(cw):
            ccw[y] = x
        rot.extend((cw, ccw))
    _ROT = rot
    _HIGH = [[x << 8 for x in t] for t in rot]
    _MIDDLE = [[x << 4 for x in t] for t in rot]
    _REV = [rot[m ^ 1] for m in range(6)]

    # Exactly one unknown bit enters each half across the seam. Inverting
    # the move with the other row all zero or all one covers both choices.
    _TOP, _BOTTOM = [], []
    for rev in _REV:
        top, bottom = [], []
        for x in range(256):
            hi, lo = x & 240, x & 15
            a = (rev[hi >> 4] & 15) << 4
            b = (rev[(hi >> 4) | 240] & 15) << 4
            top.append((lo | a, lo | b))
            bottom.append((hi | (rev[lo << 4] >> 4),
                           hi | (rev[(lo << 4) | 15] >> 4)))
        _TOP.append(top)
        _BOTTOM.append(bottom)

    # Transpose exchanges clockwise and counterclockwise.
    _TRANS = [sum(((x >> j) & 1) << ((j % 4) * 4 + j // 4)
                  for j in range(8)) for x in range(256)]
    _SWAP = [2 * (3 * col + row) + (turn ^ 1)
             for row in range(3) for col in range(3) for turn in range(2)]
    _G_ARR = [INF] * 65536
    _PDB_BKTS = [[] for _ in range(INF)]
    _ASTAR_BKTS = [[] for _ in range(1601)]


def _pdb(goal, start, inside, seam):
    """Reverse Dial on the 256 patterns, clipped at the distance of start."""
    if goal == start:
        return [0] * 256
    inside.sort(key=FIRST)
    seam.sort(key=FIRST)
    dist = [INF] * 256
    dist[goal] = 0
    buckets = _PDB_BKTS
    buckets[0].append(goal)
    d = 0
    for layer in buckets:
        if layer:
            limit = dist[start] - d
            if limit <= 0:
                break
            # Appends at cost zero are consumed by this same list iterator.
            for u in layer:
                if dist[u] != d:
                    continue
                for cost, prev in inside:
                    if cost >= limit:
                        break
                    v = prev[u]
                    nd = d + cost
                    if nd < dist[v]:
                        dist[v] = nd
                        buckets[nd].append(v)
                for cost, prev in seam:
                    if cost >= limit:
                        break
                    v, w = prev[u]
                    nd = d + cost
                    if nd < dist[v]:
                        dist[v] = nd
                        buckets[nd].append(v)
                    if nd < dist[w]:
                        dist[w] = nd
                        buckets[nd].append(w)
            layer.clear()
        d += 1

    # Last expanded layer was at most d-1. No edge costs more than 100.
    for layer in buckets[d:d + 100]:
        if layer:
            layer.clear()
    bound = dist[start]
    return [x if x < bound else bound for x in dist]


def _init_unit():
    global _UNIT
    masks = []
    for group in (_REV, _TOP, _BOTTOM):
        col = []
        for u in range(256):
            m = 0
            for tab in group:
                if group is _REV:
                    m |= 1 << tab[u]
                else:
                    v, w = tab[u]
                    m |= (1 << v) | (1 << w)
            col.append(m)
        masks.append(col)
    _UNIT = masks


def _unit_pdb(goal, start, seam, both=True):
    """Double the unit prices. Split 1+1 or charge 2 to the unsolved half."""
    if start == goal:
        return [0] * 256
    inside = _UNIT[0]
    current = 1 << goal
    target = 1 << start
    later = seen = 0
    dist = [0] * 256
    d = 0
    while not current & target:
        seen |= current
        one, two = later, 0
        while current:
            bit = current & -current
            current ^= bit
            u = bit.bit_length() - 1
            dist[u] = d
            if both:
                one |= seam[u]
            else:
                two |= seam[u]
            two |= inside[u]
        current, later = one & ~seen, two
        d += 1
    return [v if v or i == goal else d for i, v in enumerate(dist)]


def _pair(s, g, w, mode, unit):
    x, y = s & 255, s >> 8
    a, b = g & 255, g >> 8
    if unit:
        if _UNIT is None:
            _init_unit()
        return _unit_pdb(a, x, _UNIT[1], y != b), _unit_pdb(b, y, _UNIT[2], x != a)
    both = x != a and y != b
    if x == a:
        t, den = 0, 1
    elif y == b:
        t, den = 1, 1
    else:
        t = min(w[:6])
        h = min(w[12:])
        # Three different admissible splits. They need not be optimal.
        if mode == 2:
            t, h = min(w[2:4]), min(w[14:16])
        elif mode == 1:
            t += sorted(min(w[j], w[j + 1]) for j in (0, 2, 4))[1]
            h += sorted(min(w[j], w[j + 1]) for j in (12, 14, 16))[1]
        else:
            t += 3
            h += 3
        den = t + h

    ti, bi, ts, bs = [], [], [], []
    for j in range(6):
        c = w[j]
        if c < 3 * w[j ^ 1]:
            ti.append((c, _REV[j]))
        c = w[j + 12]
        if c < 3 * w[(j + 12) ^ 1]:
            bi.append((c, _REV[j]))
        c = w[j + 6]
        if c < 3 * w[(j + 6) ^ 1]:
            share = c * t // den
            if both and c > 1 and not share:
                share = 1
            ts.append((share, _TOP[j]))
            bs.append((c - share, _BOTTOM[j]))
    return _pdb(a, x, ti, ts), _pdb(b, y, bi, bs)


def _orient(s, g, w):
    """Choose a first cut. This score is never used for pruning."""
    tr = _TRANS
    st = tr[s & 255] | (tr[s >> 8] << 2)
    gt = tr[g & 255] | (tr[g >> 8] << 2)
    diff, dt = s ^ g, st ^ gt
    row_done = diff < 256 or not diff & 255
    col_done = dt < 256 or not dt & 255
    if row_done != col_done:
        swap = col_done
    else:
        row = (abs((s & 15).bit_count() - (g & 15).bit_count()) * min(w[:6])
               + 2 * abs((s & 255).bit_count() - (g & 255).bit_count()) * min(w[6:12])
               + abs((s >> 12).bit_count() - (g >> 12).bit_count()) * min(w[12:]))
        col = (abs((st & 15).bit_count() - (gt & 15).bit_count())
               * min(w[0], w[1], w[6], w[7], w[12], w[13])
               + 2 * abs((st & 255).bit_count() - (gt & 255).bit_count())
               * min(w[2], w[3], w[8], w[9], w[14], w[15])
               + abs((st >> 12).bit_count() - (gt >> 12).bit_count())
               * min(w[4], w[5], w[10], w[11], w[16], w[17]))
        swap = col > row
    if swap:
        return st, gt, [w[j] for j in _SWAP], s, g
    return s, g, w, st, gt


def search(s, g, w, sec_thresh=64, extra_thresh=256):
    """Inputs here have already been XORed with the checkerboard."""
    if s == g:
        return 0
    if s.bit_count() != g.bit_count():
        return -1
    _init_tables()
    factor = math.gcd(*w)
    unit = max(w) == factor
    if unit:
        w = [2] * 18
        best = 33
    else:
        if factor > 1:
            w = [x // factor for x in w]
        best = 1600 // factor + 1

    # A reversed path costs exactly the same after exchanging inverse prices.
    s, g, w, st, gt = _orient(g, s, [w[j ^ 1] for j in range(18)])
    top, bottom = _pair(s, g, w, 0, unit)
    low, high, middle = [], [], []
    for j in range(6):
        cost = w[j]
        if cost < 3 * w[j ^ 1]:
            low.append((cost, _ROT[j]))
        cost = w[j + 12]
        if cost < 3 * w[(j + 12) ^ 1]:
            high.append((cost, _HIGH[j]))
        cost = w[j + 6]
        if cost < 3 * w[(j + 6) ^ 1]:
            middle.append((cost, _MIDDLE[j]))

    tr = _TRANS
    dist = _G_ARR
    buckets = _ASTAR_BKTS
    f = top[s & 255] + bottom[s >> 8]
    end = f
    buckets[f].append(s)
    dist[s] = 0
    touched = [s]
    expanded = 0
    left = extra_top = None
    while f < best:
        stack = buckets[f]
        while stack:
            u = stack.pop()
            d = dist[u]
            if d < 0:
                continue
            x = u & 255
            y = u >> 8

            # Delayed evaluation. Only a state about to close pays for the
            # second estimate. Never re-key the entire pending frontier.
            if expanded >= sec_thresh:
                if left is None:
                    left, right = _pair(st, gt, [w[j] for j in _SWAP], 1, unit)
                ut = tr[x] | (tr[y] << 2)
                refined = d + left[ut & 255] + right[ut >> 8]
                if expanded >= extra_thresh and not unit:
                    if extra_top is None:
                        extra_top, extra_bottom = _pair(s, g, w, 2, False)
                    alt = d + extra_top[x] + extra_bottom[y]
                    if alt > refined:
                        refined = alt
                if refined > f:
                    if refined < best:
                        buckets[refined].append(u)
                        if refined > end:
                            end = refined
                    continue

            expanded += 1
            dist[u] = -1
            prefix = u & 65280
            base = d + bottom[y]
            for cost, tab in low:
                vx = tab[x]
                v = prefix | vx
                old = dist[v]
                nd = d + cost
                if nd < old:
                    nf = base + cost + top[vx]
                    if nf < best:
                        if v == g:
                            best = nd
                            if best <= f:
                                break
                        else:
                            if old == INF:
                                touched.append(v)
                            dist[v] = nd
                            buckets[f if nf < f else nf].append(v)
                            if nf > end:
                                end = nf
            if best <= f:
                break

            base = d + top[x]
            for cost, tab in high:
                v = x | tab[y]
                old = dist[v]
                nd = d + cost
                if nd < old:
                    nf = base + cost + bottom[v >> 8]
                    if nf < best:
                        if v == g:
                            best = nd
                            if best <= f:
                                break
                        else:
                            if old == INF:
                                touched.append(v)
                            dist[v] = nd
                            buckets[f if nf < f else nf].append(v)
                            if nf > end:
                                end = nf
            if best <= f:
                break

            mid, rim = (u >> 4) & 255, u & 0xF00F
            for cost, tab in middle:
                v = rim | tab[mid]
                old = dist[v]
                nd = d + cost
                if nd < old:
                    nf = nd + top[v & 255] + bottom[v >> 8]
                    if nf < best:
                        if v == g:
                            best = nd
                            if best <= f:
                                break
                        else:
                            if old == INF:
                                touched.append(v)
                            dist[v] = nd
                            buckets[f if nf < f else nf].append(v)
                            if nf > end:
                                end = nf
            if best <= f:
                break
        if best <= f:
            break
        f += 1

    for x in touched:
        dist[x] = INF
    for stack in buckets[f:end + 1]:
        if stack:
            stack.clear()
    if unit:
        return (best // 2) * factor
    return best * factor


def solve_text(text):
    tokens = text.split()
    if not tokens:
        return ""
    out = []
    for j in range(1, 20 * int(tokens[0]) + 1, 20):
        s = int(tokens[j][::-1], 2) ^ 0x5A5A
        g = int(tokens[j + 1][::-1], 2) ^ 0x5A5A
        if s == g:
            out.append("0")
        elif s.bit_count() != g.bit_count():
            out.append("-1")
        else:
            out.append(str(search(s, g, list(map(int, tokens[j + 2:j + 20])))))
    return "\n".join(out) + "\n"


def main():
    gc.disable()
    names = []
    if os.path.isdir("/input"):
        names = sorted(n for n in os.listdir("/input") if n.endswith(".in"))
    if not names:
        sys.stdout.write(solve_text(sys.stdin.buffer.read()))
        return
    os.makedirs("/output", exist_ok=True)
    for name in names:
        with open("/input/" + name, "rb") as src:
            result = solve_text(src.read())
        with open("/output/" + name[:-3] + ".out", "w") as dest:
            dest.write(result)


if __name__ == "__main__":
    main()
