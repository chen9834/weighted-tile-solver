import os
import sys
from array import array

CHECK = 0x5A5A

# Moves: nine 2x2 blocks, clockwise then counter-clockwise.
# After xoring a board with the checkerboard pattern, the flip part of a
# move disappears and every move is a pure permutation of the 16 bits.
MOVES = []
for _r in range(3):
    for _c in range(3):
        _a = _r * 4 + _c
        _b = _a + 1
        _d = _a + 4
        _e = _a + 5
        MOVES.append(((_a, _b), (_b, _e), (_e, _d), (_d, _a)))
        MOVES.append(((_a, _d), (_d, _e), (_e, _b), (_b, _a)))


def build_tables():
    """TABLES[i][state] = state after move i, for all 65536 states."""
    or_tables = {}

    def or_table(c):
        t = or_tables.get(c)
        if t is None:
            t = bytes(x | c for x in range(256))
            or_tables[c] = t
        return t

    tables = []
    for mv in MOVES:
        src_mask = 0
        for s, _d in mv:
            src_mask |= 1 << s
        lo = []
        hi = []
        for x in range(256):
            v = x & ~(src_mask & 255)
            for s, d in mv:
                if s < 8 and (x >> s) & 1:
                    v |= 1 << d
            lo.append(v)
            v = (x << 8) & ~src_mask
            for s, d in mv:
                if s >= 8 and (x >> (s - 8)) & 1:
                    v |= 1 << d
            hi.append(v)
        lo_low = bytes(v & 255 for v in lo)
        lo_high = bytes(v >> 8 for v in lo)
        low = bytearray()
        high = bytearray()
        for h in range(256):
            low += lo_low.translate(or_table(hi[h] & 255))
            high += lo_high.translate(or_table(hi[h] >> 8))
        buf = bytearray(131072)
        buf[0::2] = low
        buf[1::2] = high
        tables.append(array("H", bytes(buf)))
    return tables


TABLES = build_tables()
DIST_F = [-1] * 65536
DIST_B = [-1] * 65536
POP = [bin(i).count("1") for i in range(256)]


def solve_one(s, g, w):
    if s == g:
        return 0
    if POP[s & 255] + POP[s >> 8] != POP[g & 255] + POP[g >> 8]:
        return -1
    dist_f = DIST_F
    dist_b = DIST_B
    vis_f = [s]
    vis_b = [g]
    dist_f[s] = 0
    dist_b[g] = 0
    buck_f = [[] for _ in range(64)]
    buck_b = [[] for _ in range(64)]
    buck_f[0] = [s]
    buck_b[0] = [g]
    order = sorted(range(18), key=w.__getitem__)
    moves_f = [(w[i], TABLES[i]) for i in order]
    moves_b = [(w[i], TABLES[i ^ 1]) for i in order]
    cur_f = 0
    cur_b = 0
    best = 1 << 30
    while True:
        while cur_f < len(buck_f) and not buck_f[cur_f]:
            cur_f += 1
        while cur_b < len(buck_b) and not buck_b[cur_b]:
            cur_b += 1
        if cur_f >= len(buck_f) or cur_b >= len(buck_b):
            break
        if cur_f + cur_b >= best:
            break
        if cur_f <= cur_b:
            bucket = buck_f[cur_f]
            buck_f[cur_f] = []
            for u in bucket:
                if dist_f[u] != cur_f:
                    continue
                db = dist_b[u]
                if db >= 0 and cur_f + db < best:
                    best = cur_f + db
                for wi, tab in moves_f:
                    nd = cur_f + wi
                    if nd >= best:
                        break
                    v = tab[u]
                    if v == u:
                        continue
                    dv = dist_f[v]
                    if dv < 0 or nd < dv:
                        if dv < 0:
                            vis_f.append(v)
                        dist_f[v] = nd
                        if nd >= len(buck_f):
                            buck_f.extend([[] for _ in range(nd - len(buck_f) + 256)])
                        buck_f[nd].append(v)
                        db = dist_b[v]
                        if db >= 0 and nd + db < best:
                            best = nd + db
        else:
            bucket = buck_b[cur_b]
            buck_b[cur_b] = []
            for u in bucket:
                if dist_b[u] != cur_b:
                    continue
                df = dist_f[u]
                if df >= 0 and cur_b + df < best:
                    best = cur_b + df
                for wi, tab in moves_b:
                    nd = cur_b + wi
                    if nd >= best:
                        break
                    v = tab[u]
                    if v == u:
                        continue
                    dv = dist_b[v]
                    if dv < 0 or nd < dv:
                        if dv < 0:
                            vis_b.append(v)
                        dist_b[v] = nd
                        if nd >= len(buck_b):
                            buck_b.extend([[] for _ in range(nd - len(buck_b) + 256)])
                        buck_b[nd].append(v)
                        df = dist_f[v]
                        if df >= 0 and nd + df < best:
                            best = nd + df
    for v in vis_f:
        dist_f[v] = -1
    for v in vis_b:
        dist_b[v] = -1
    return best if best < (1 << 29) else -1


def solve_text(text):
    toks = text.split()
    if not toks:
        return ""
    t = int(toks[0])
    idx = 1
    out = []
    for _ in range(t):
        ss = toks[idx]
        gs = toks[idx + 1]
        idx += 2
        w = [int(x) for x in toks[idx:idx + 18]]
        idx += 18
        s = int(ss[::-1], 2) ^ CHECK
        g = int(gs[::-1], 2) ^ CHECK
        out.append(str(solve_one(s, g, w)))
    return "\n".join(out) + "\n"


def main():
    if os.path.isdir("/input"):
        names = [n for n in os.listdir("/input") if n.endswith(".in")]
        if names:
            os.makedirs("/output", exist_ok=True)
            for name in names:
                with open(os.path.join("/input", name)) as f:
                    result = solve_text(f.read())
                out_name = name[:-3] + ".out"
                with open(os.path.join("/output", out_name), "w") as f:
                    f.write(result)
            return
    sys.stdout.write(solve_text(sys.stdin.read()))


if __name__ == "__main__":
    main()
