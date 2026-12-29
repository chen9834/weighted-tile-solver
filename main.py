"""Exact minimum-cost solver for the weighted 4x4 rotate-and-flip puzzle.

1. XOR with the checkerboard turns every move into a pure permutation of the
   16 bits. The number of set bits is then invariant, so a search never has
   more than C(16,8) = 12870 states, and unequal counts mean -1.
2. A move priced at least three times its inverse is dropped (three inverse
   turns give the same board and cost no more).
3. Bidirectional search by increasing cost. All states at the same cost form
   one layer; a move is applied to a whole layer at once, only when its price
   is reached, using operator.itemgetter and set operations (C speed).
4. Edges that join the two sides without a shared state are collected by a
   final sweep over the moves already queued on the forward side.
"""
import gc
import os
import sys
from operator import itemgetter

INF = 1 << 30
RING = 127  # ring buffer mask; every price is at most 100 < 128


IDS = list(range(65536))
BLOCKS = (0, 1, 2, 4, 5, 6, 8, 9, 10)
TURNS = (((0, 1), (1, 5), (5, 4), (4, 0)),   # clockwise
         ((0, 4), (4, 5), (5, 1), (1, 0)))  # anticlockwise


def build_table(i):
    """State -> state after move i (in xored form), built when first needed.

    A move only permutes bits a, a+1, a+4, a+5, so the table is the identity
    with whole slices moved. All tables share the int objects in IDS.
    """
    a = BLOCKS[i >> 1]
    stride = 64 << a
    width = 1 << a
    images = []  # images[v] = where the six bits starting at bit a go from v
    for old in range(64):
        new = old & 0b001100  # bits a+2 and a+3 are not in the block
        for src, dst in TURNS[i & 1]:
            new |= ((old >> src) & 1) << dst
        images.append(new << a)
    if width >= 16:  # long blocks: append them in order, writing each entry once
        table = []
        for high in range(0, 65536, stride):
            for y in images:
                table += IDS[high + y:high + y + width]
    else:  # short blocks: fill by long strided slices instead
        table = [None] * 65536
        for old, y in enumerate(images):
            x = old << a
            for low in range(width):
                table[x + low::stride] = IDS[y + low::stride]
    return table


def search(s, g, w, tables, ring_f, ring_b):
    """Cheapest cost from state s to state g (s != g, known to be reachable)."""
    moves_f = []
    moves_b = []
    for i in range(18):
        price = w[i]
        if price >= 3 * w[i ^ 1]:
            continue  # dominated by three turns the other way
        tab = tables[i]
        if tab is None:
            tab = tables[i] = build_table(i)
        inv = tables[i ^ 1]
        if inv is None:
            inv = tables[i ^ 1] = build_table(i ^ 1)
        moves_f.append((price, tab))
        moves_b.append((price, inv))  # walk the edge backwards
    for bucket in ring_f:
        bucket.clear()
    for bucket in ring_b:
        bucket.clear()

    seen_f = {s}
    seen_b = {g}
    layers_f = [(0, {s})]
    layers_b = [(0, {g})]
    getter = itemgetter(s, s)
    for price, tab in moves_f:
        ring_f[price].append((getter, tab))
    getter = itemgetter(g, g)
    for price, tab in moves_b:
        ring_b[price].append((getter, tab))

    best = INF
    df = db = 0  # every state within this cost of its end has been found
    while df + db + 1 < best:
        forward = len(layers_f[-1][1]) <= len(layers_b[-1][1])
        if forward:
            df += 1
            dist, ring, moves = df, ring_f, moves_f
            seen, other_seen, other_layers = seen_f, seen_b, layers_b
        else:
            db += 1
            dist, ring, moves = db, ring_b, moves_b
            seen, other_seen, other_layers = seen_b, seen_f, layers_f
        bucket = ring[dist & RING]
        if not bucket:
            continue
        found = set()
        add = found.update
        for getter, tab in bucket:
            add(getter(tab))
        bucket.clear()
        new = found.difference(seen)
        if not new:
            continue
        seen |= new
        (layers_f if forward else layers_b).append((dist, new))
        if not new.isdisjoint(other_seen):
            for d2, layer in other_layers:
                if dist + d2 >= best:
                    break
                if not new.isdisjoint(layer):
                    best = dist + d2
                    break
        getter = itemgetter(*new) if len(new) > 1 else itemgetter(*new, *new)
        for price, tab in moves:
            ring[(dist + price) & RING].append((getter, tab))

    # Final sweep: forward edges not yet applied (cost above df) that land in
    # the backward set. Any path cheaper than `best` crosses one of these or
    # passes through a state both sides already hold.
    dist = df + 1
    last = df + 100
    while dist < best and dist <= last:
        for getter, tab in ring_f[dist & RING]:
            image = getter(tab)
            if not seen_b.isdisjoint(image):
                hit = seen_b.intersection(image)
                for d2, layer in layers_b:
                    if dist + d2 >= best:
                        break
                    if not hit.isdisjoint(layer):
                        best = dist + d2
                        break
        dist += 1
    return best


def solve_text(text):
    toks = text.split()
    if not toks:
        return ""
    ring_f = [[] for _ in range(RING + 1)]
    ring_b = [[] for _ in range(RING + 1)]
    tables = [None] * 18
    out = []
    for pos in range(1, 1 + 20 * int(toks[0]), 20):
        # bit i = cell i; 0x5A5A is the checkerboard
        s = int(toks[pos][::-1], 2) ^ 0x5A5A
        g = int(toks[pos + 1][::-1], 2) ^ 0x5A5A
        if s.bit_count() != g.bit_count():
            out.append("-1")
        elif s == g:
            out.append("0")
        else:
            w = list(map(int, toks[pos + 2:pos + 20]))
            out.append(str(search(s, g, w, tables, ring_f, ring_b)))
    return "\n".join(out) + "\n"


def main():
    gc.disable()  # no reference cycles are created
    names = []
    if os.path.isdir("/input"):
        names = [n for n in os.listdir("/input") if n.endswith(".in")]
    if not names:  # local testing only
        sys.stdout.write(solve_text(sys.stdin.read()))
        return
    for name in names:
        with open("/input/" + name) as f:
            result = solve_text(f.read())
        os.makedirs("/output", exist_ok=True)
        with open("/output/" + name[:-3] + ".out", "w") as f:
            f.write(result)
    os._exit(0)  # output is closed; skip freeing the tables


if __name__ == "__main__":
    main()
