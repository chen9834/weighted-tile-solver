"""Exact minimum-cost solver for the weighted 4x4 rotate-and-flip puzzle.

Method
------
XOR with the checkerboard pattern turns every move into a pure permutation
of the 16 bits (the flip part cancels), so the popcount is invariant:
unequal popcounts answer -1 and equal boards answer 0.  The remaining
cases are solved by a single-direction A* search that runs backwards from
the target board to the start board; an arc that applies permutation ``i``
in this reverse search corresponds to forward move ``i ^ 1`` and is priced
``w[i ^ 1]``.  A move priced at least three times its inverse is dropped,
since three inverse turns reach the same board for no more money.

The heuristic is an additive pattern database (PDB) pair.  The board is
split into two 8-bit halves; only one pair is built to start, in the
orientation (top/bottom or left/right) with the larger popcount-
imbalance lower bound (an imbalance of k forces at least k seam moves),
transposing the board when that is the left/right split.  A move inside
one half charges
its full price to that half's PDB.  A seam move of price ``c`` crossing
the split charges integer shares to the two halves that sum to ``c``, so
the two PDB distances sum to an admissible, consistent heuristic without
any cost scaling.  The shares are asymmetric: they are split in the
ratio of the two halves' cheapest internal moves (the half whose
internal moves are dearer leans more on seam moves, so it is charged
more of each seam price), clamped to ``[1, c - 1]`` for ``c >= 2``.
When one half already matches the target at the root, that half is
charged a zero seam share and the other half the full seam price instead
(still a lossless split).  Prices are first divided by their gcd.

Extra PDB pairs are built lazily, only for hard cases: a left/right
(transposed) pair once 96 nodes have been expanded, and a pair with an
extreme seam split (full/zero) once 320 nodes have been expanded.  Extra
pairs are evaluated lazily too: a queued node keeps the primary
heuristic as its bucket key and is only re-estimated, and possibly
re-queued, when it is about to be closed.  Distances live in a flat
65536-entry array.  Both the PDB builds and the A* frontier use Dial
bucket arrays scanned by a monotone cursor; entries are popped LIFO
within a bucket, and a neighbour whose f equals the current bucket is
pushed straight onto the current stack (zero-slack dive), which dives
along f-plateaus instead of sweeping them breadth-first.
"""
import gc
import math
import os
import sys
from operator import itemgetter

INF = 1 << 28
BLOCKS = (0, 1, 2, 4, 5, 6, 8, 9, 10)  # top-left cell of each 2x2 block
HALVES = (tuple(range(8)), tuple(range(8, 16)))  # top, bottom
# Internal / seam move indices for a top/bottom split.  Left/right pairs
# are built in transposed coordinates, where they are top/bottom pairs.
INTERNAL = (tuple(range(6)), tuple(range(12, 18)))
SEAM = tuple(range(6, 12))
LR_AT = 96        # expansions before building the left/right pair
EXTREME_AT = 320  # expansions before building an extreme-split pair
MORE_AT = 768     # expansions before building the remaining extreme pairs


def _perm(i):
    """src -> dst bit permutation of move i (even clockwise, odd anti)."""
    a = BLOCKS[i >> 1]
    cells = (a, a + 1, a + 5, a + 4)  # TL, TR, BR, BL around the block
    p = list(range(16))
    step = 1 if i & 1 == 0 else -1
    for k in range(4):
        p[cells[k]] = cells[(k + step) % 4]
    return p


PERMS = [_perm(i) for i in range(18)]
INV_PERMS = [[p.index(c) for c in range(16)] for p in PERMS]

# Masks over the 256 abstract states, for bitset PDB builds: BIT_MASK[q]
# holds the states whose bit q is set, FOLD_MASK[q] those with bit q
# clear.  A set of abstract states is a 256-bit integer; applying an
# abstract edge to a whole set permutes the eight index dimensions
# (folding the dropped dimension of a seam edge first).
_ALL256 = (1 << 256) - 1
BIT_MASK = []
for _q in range(8):
    _block = ((1 << (1 << _q)) - 1) << (1 << _q)
    _m = _block
    _period = 1 << (_q + 1)
    while _period < 256:
        _m |= _m << _period
        _period <<= 1
    BIT_MASK.append(_m & _ALL256)
FOLD_MASK = [_ALL256 ^ m for m in BIT_MASK]


def _xform(src, const_val):
    """Bitset image descriptor for one abstract edge.

    src[p] is the input bit feeding output bit p, or -1 for the constant
    incoming bit of a seam edge (const_val 0/1, or 2 for the union of
    both incoming values).  Returns (fold, swaps, const_pos, const_val):
    fold is the dropped input dimension to OR-fold first (-1 if none),
    swaps is a tuple of (shift, mask) dimension swaps realising the
    input->output dimension permutation.
    """
    pi = [None] * 8  # input dimension -> output dimension
    fold = -1
    const_pos = -1
    for p, q in enumerate(src):
        if q >= 0:
            pi[q] = p
        else:
            const_pos = p
    for q in range(8):
        if pi[q] is None:
            fold = q
            pi[q] = const_pos
    swaps = []
    pi = pi[:]
    for q in range(8):
        while pi[q] != q:
            j = pi[q]
            a, b = (q, j) if q < j else (j, q)
            swaps.append(((1 << b) - (1 << a),
                          BIT_MASK[a] & FOLD_MASK[b]))
            pi[q], pi[j] = pi[j], pi[q]
    return fold, tuple(swaps), const_pos, const_val


def _byte_table(dst_of_src):
    """Table over one byte: OR of 1<<dst for each set src bit (dst -1: none)."""
    lo = [0] * 16
    hi = [0] * 16
    for n in range(16):
        a = b = 0
        for bit in range(4):
            if (n >> bit) & 1 and dst_of_src[bit] >= 0:
                a |= 1 << dst_of_src[bit]
            if (n >> bit) & 1 and dst_of_src[bit + 4] >= 0:
                b |= 1 << dst_of_src[bit + 4]
        lo[n] = a
        hi[n] = b
    return [lo[v & 15] | hi[v >> 4] for v in range(256)]


# Move application: y = LO[i][x & 255] | HI[i][x >> 8].
LO = [_byte_table(PERMS[i][:8]) for i in range(18)]
HI = [_byte_table(PERMS[i][8:]) for i in range(18)]


def _abstract(half_bits):
    """Abstract transitions of one 8-bit half.

    Returns (neighbours, edge_info, xforms): neighbours[u] is the tuple
    of abstract states reachable from u, one per edge; edge_info[k] =
    (move, is_seam); xforms[k] is the bitset image descriptor of edge k
    (for the first edge of a seam pair, the union descriptor covering
    both incoming values, since the pair always shares one cost).  A
    seam move has one incoming bit from the other half, so it
    contributes two edges (incoming 0 and incoming 1).  Moves not
    touching the half are omitted.
    """
    local = {b: k for k, b in enumerate(half_bits)}
    tables = []
    info = []
    xforms = []
    for i in range(18):
        p = PERMS[i]
        inmask = 0
        for src in range(16):
            if src not in local and p[src] in local:
                inmask |= 1 << local[p[src]]
        if not inmask and all(p[b] == b for b in half_bits):
            continue
        dst = [local[p[b]] if p[b] in local else -1 for b in half_bits]
        base = _byte_table(dst)
        # Input bit feeding each output bit (inverse permutation).
        src_bits = [local[INV_PERMS[i][cell]]
                    if INV_PERMS[i][cell] in local else -1
                    for cell in half_bits]
        tables.append(base)
        info.append((i, 1 if inmask else 0))
        xforms.append(_xform(src_bits, 2 if inmask else 0))
        if inmask:
            tables.append([v | inmask for v in base])
            info.append((i, 1))
            xforms.append(_xform(src_bits, 1))
    neighbours = list(zip(*tables))
    return neighbours, info, xforms


NBR = []
EDGE_INFO = []
EDGE_XFORM = []
for _half in HALVES[:2]:  # top and bottom halves only (see INTERNAL)
    _nbr, _info, _xf = _abstract(_half)
    NBR.append(_nbr)
    EDGE_INFO.append(_info)
    EDGE_XFORM.append(_xf)

# Board transpose (swap rows/columns): turns a left/right split into a
# top/bottom split.  A move on block (r, c) becomes the opposite-direction
# move on block (c, r), so prices permute accordingly.
_TDST = [(b % 4) * 4 + b // 4 for b in range(16)]
TX_LO = _byte_table(_TDST[:8])
TX_HI = _byte_table(_TDST[8:])
_BLOCK_INDEX = {a: i for i, a in enumerate(BLOCKS)}
TRANSPOSE_W = [0] * 18
for _i in range(18):
    _r, _c = divmod(BLOCKS[_i >> 1], 4)
    TRANSPOSE_W[_BLOCK_INDEX[_c * 4 + _r] * 2 + (1 - (_i & 1))] = _i

DIST = [INF] * 65536
EVAL = bytearray(65536)  # stage at which a state's heuristic was checked
# Dial bucket arrays, reused across builds/cases and cleared via touched
# lists.  PDB builds run inside the A* search, so the two need separate
# arrays.  They grow on demand if a cost ever exceeds their length.
PDB_BUCKETS = [[] for _ in range(2048)]
BIT_BUCKETS = [0] * 2048  # bitset Dial buckets (256-bit state masks)
A_BUCKETS = [[] for _ in range(4096)]
BITSET_DISTINCT = 2  # use bitset PDB builds at most this many edge costs
_CAP_TABLES = {}  # cap -> bytes.translate table mapping sentinel 255 to cap
_IDENT_HEAD = bytes(range(255))


def _image(mask, xf):
    """Image of a set of abstract states under one abstract edge."""
    fold, swaps, const_pos, const_val = xf
    if fold >= 0:
        m = FOLD_MASK[fold]
        mask = (mask & m) | ((mask >> (1 << fold)) & m)
    for shift, m in swaps:
        t = ((mask >> shift) ^ mask) & m
        mask ^= t ^ (t << shift)
    if const_val == 1:
        mask <<= 1 << const_pos
    elif const_val == 2:  # union over both incoming values
        mask |= mask << (1 << const_pos)
    return mask


def build_pdb_bitset(half, goal_u, root_u, ec, bound):
    """build_pdb via 256-bit state masks, for clustered edge costs.

    Whole Dial layers are mapped through each cost group's edges with
    bigint dimension permutations instead of per-state Python loops.
    Seam pairs share a cost and are mapped once through their union
    descriptor.  Semantics (bound, cap) match build_pdb exactly.
    """
    info = EDGE_INFO[half]
    xforms = EDGE_XFORM[half]
    groups = []  # (cost, [xform, ...]) in increasing cost order
    for c, k in ec:
        if info[k][1] and k % 2 == 1 and info[k - 1] == info[k]:
            continue  # second seam edge: covered by the union descriptor
        if groups and groups[-1][0] == c:
            groups[-1][1].append(xforms[k])
        else:
            groups.append((c, [xforms[k]]))
    dist = [INF] * 256
    buckets = BIT_BUCKETS
    blen = len(buckets)
    touched = [0]
    buckets[0] = 1 << goal_u
    visited = 0
    root_bit = (1 << root_u) if root_u >= 0 else 0
    cap = None
    max_nd = 0
    d = 0
    while d < bound and d <= max_nd:
        while True:  # zero-cost groups can refill this bucket
            layer = buckets[d] & ~visited
            if not layer:
                break
            if layer & root_bit:
                cap = d
                break
            visited |= layer
            m = layer
            while m:
                lsb = m & -m
                dist[lsb.bit_length() - 1] = d
                m ^= lsb
            for c, xfs in groups:
                nd = d + c
                if nd >= bound:
                    break
                img = 0
                for xf in xfs:
                    img |= _image(layer, xf)
                img &= ~visited
                if img:
                    if nd >= blen:
                        buckets.extend([0] * (nd - blen + 1024))
                        blen = len(buckets)
                    if not buckets[nd]:
                        touched.append(nd)
                    buckets[nd] |= img
                    if nd > max_nd:
                        max_nd = nd
                    if img & root_bit:
                        bound = nd
        if cap is not None:
            break
        d += 1
    for t in touched:
        buckets[t] = 0
    if cap is None and bound < INF:
        cap = bound
    if cap is not None:
        dist = [x if x < cap else cap for x in dist]
    return dist


def build_pdb(half, goal_u, root_u, ec, bound=INF):
    """PDB distances to goal_u for one half.

    Dial Dijkstra over the reversed abstract graph: traversing
    permutation j here undoes an abstract arc priced by move j, so the
    edge cost ec[k] is the full price inside the half or the seam share
    for a seam move.  ec is sorted by cost.  The search stops once
    root_u is finalised, or once the cursor reaches the bound (the
    tentative root distance, tightened whenever root_u is touched, and
    never above any caller-supplied cap); unfinalised states are capped
    at that distance, which stays admissible and consistent for any
    cap.  A relaxation landing at or beyond the bound can neither
    finalise a state below the cap nor improve the bound, so the sorted
    edge loop breaks there.  root_u < 0 builds up to the bound only
    (the full table when bound is INF).  Clustered edge costs (few
    distinct values, hence few fat Dial layers) switch to the bitset
    build; dispersed costs keep this per-state bucket Dial.
    """
    if len({c for c, _k in ec}) <= BITSET_DISTINCT:
        return build_pdb_bitset(half, goal_u, root_u, ec, bound)
    nbr = NBR[half]
    dist = [INF] * 256
    dist[goal_u] = 0
    # Finalised distances also go into a bytearray (255 = unfinalised):
    # capping then is a C-speed translate instead of a 256-element list
    # comprehension, when the cap fits in a byte.
    final = bytearray([255]) * 256 if root_u >= 0 else None
    buckets = PDB_BUCKETS
    blen = len(buckets)
    touched = [0]
    touched_append = touched.append
    buckets[0].append(goal_u)
    cap = None
    max_nd = 0
    d = 0
    while d < bound and d <= max_nd:
        layer = buckets[d]
        if layer:
            pop = layer.pop
            layer_append = layer.append
            while layer:
                u = pop()
                if dist[u] != d:
                    continue
                if final is not None and d < 256:
                    final[u] = d
                if u == root_u:
                    cap = d
                    break
                row = nbr[u]
                for c, k in ec:
                    nd = d + c
                    if nd >= bound:
                        break
                    v = row[k]
                    if nd < dist[v]:
                        dist[v] = nd
                        if v == root_u:
                            bound = nd
                        if nd == d:  # zero-cost edge: dive in this bucket
                            layer_append(v)
                        else:
                            if nd >= blen:
                                buckets.extend(
                                    [] for _ in range(nd - blen + 1024))
                                blen = len(buckets)
                            b = buckets[nd]
                            if not b:
                                touched_append(nd)
                            b.append(v)
                            if nd > max_nd:
                                max_nd = nd
            if cap is not None:
                break
        d += 1
    for t in touched:
        if buckets[t]:
            buckets[t].clear()
    if cap is None and bound < INF:
        cap = bound
    if cap is not None:
        if final is not None and cap <= 255:
            table = _CAP_TABLES.get(cap)
            if table is None:
                table = _CAP_TABLES[cap] = _IDENT_HEAD + bytes((cap,))
            return final.translate(table)
        dist = [x if x < cap else cap for x in dist]
    return dist


def _edges(half, w, share, dom):
    """Sorted (cost, edge) list for one half, dominated moves dropped.

    share[j] is this half's seam share of move j; internal moves charge
    their full price.
    """
    ec = [(share[j] if seam else w[j], k)
          for k, (j, seam) in enumerate(EDGE_INFO[half]) if not dom[j]]
    ec.sort()
    return ec


def build_pair(kind, s, g, w, dom, extreme=None, upper=INF):
    """One additive PDB pair over the top/bottom halves of s/g.

    kind is only an evaluation tag: 0 evaluates on the board as-is, 1 on
    its transpose (so a left/right pair is built by transposing s, g and
    w first, turning it into a top/bottom pair).  extreme=None splits
    each seam price asymmetrically by the halves' cheapest internal
    moves (a solved half takes a zero share); extreme=0/1 gives the
    full seam price to half 0/1 and zero to the other.  upper, when
    finite, is an upper bound on the answer: each half's cap is at most
    upper minus the other half's root distance, so the harder-looking
    half is built first and the second build is truncated at the
    remaining allowance.
    """
    goal_a, goal_b = s & 255, s >> 8
    root_a, root_b = g & 255, g >> 8
    share_a = [0] * 18
    share_b = [0] * 18
    seam = SEAM
    if extreme is not None or root_a == goal_a or root_b == goal_b:
        full_a = extreme == 0 or (extreme is None and root_b == goal_b)
        for j in seam:
            if full_a:
                share_a[j] = w[j]
            else:
                share_b[j] = w[j]
    else:
        int_a, int_b = INTERNAL
        m_a = min(w[j] for j in int_a if not dom[j])
        m_b = min(w[j] for j in int_b if not dom[j])
        tot = m_a + m_b
        for j in seam:
            c = w[j]
            if c == 1:
                a = 1 if m_a >= m_b else 0
            else:
                a = (c * m_a + tot // 2) // tot
                if a < 1:
                    a = 1
                elif a >= c:
                    a = c - 1
            share_a[j] = a
            share_b[j] = c - a
    # A solved half is built up to the bound only: capping at its root
    # distance 0 would erase the penalty for disturbing it.
    halves = [(0, goal_a, root_a, share_a),
              (1, goal_b, root_b, share_b)]
    if extreme is not None:
        order = (extreme, 1 - extreme)  # full-share half first
    elif (root_b ^ goal_b).bit_count() > (root_a ^ goal_a).bit_count():
        order = (1, 0)
    else:
        order = (0, 1)
    pdb = [None, None]
    bound = upper
    for idx in order:
        half, goal_u, root_u, share = halves[idx]
        pdb[idx] = build_pdb(half, goal_u,
                             -1 if root_u == goal_u else root_u,
                             _edges(half, w, share, dom), bound)
        if bound < INF:
            bound -= pdb[idx][root_u]
    return pdb[0], pdb[1], kind


def solve_case(s, g, w):
    """Minimum cost from s to g (s != g, equal popcounts), exact."""
    scale = math.gcd(*w)
    if scale > 1:
        w = [v // scale for v in w]
    # Pick the first split orientation by a popcount-imbalance lower
    # bound: a seam move changes a half's popcount by at most one, so
    # an imbalance of k between the halves forces at least k seam moves
    # at the cheapest seam price.  A small term for the weaker half's
    # mismatch (which bounds the pair's strength) breaks near-ties.
    # Transposing the board turns a left/right split into top/bottom.
    x = s ^ g
    imb_tb = abs((s & 255).bit_count() - (g & 255).bit_count())
    imb_lr = abs((s & 0x3333).bit_count() - (g & 0x3333).bit_count())
    score_tb = (imb_tb * min(w[6:12])
                + 3 * min((x & 255).bit_count(), (x >> 8).bit_count()))
    score_lr = (imb_lr * min(w[j] for j in (2, 3, 8, 9, 14, 15))
                + 3 * min((x & 0x3333).bit_count(),
                          (x & 0xCCCC).bit_count()))
    if score_lr > score_tb:
        s = TX_LO[s & 255] | TX_HI[s >> 8]
        g = TX_LO[g & 255] | TX_HI[g >> 8]
        w = [w[TRANSPOSE_W[i]] for i in range(18)]
    dom = [w[j] >= 3 * w[j ^ 1] for j in range(18)]
    # Reverse arcs, cheapest first so the upper bound can cut the loop.
    moves = [(w[i ^ 1], LO[i], HI[i]) for i in range(18) if not dom[i ^ 1]]
    moves.sort(key=itemgetter(0))

    primary = build_pair(0, s, g, w, dom)
    pdb_a, pdb_b = primary[0], primary[1]
    extra = []
    stage = 0

    dist = DIST
    evals = EVAL
    inf = INF
    tx_lo, tx_hi = TX_LO, TX_HI
    touched = [g]
    touch = touched.append
    dist[g] = 0
    transposed = None  # (s, g, w, dom) in transposed coordinates, lazy
    buckets = A_BUCKETS
    blen = len(buckets)
    h0 = pdb_a[g & 255] + pdb_b[g >> 8]
    buckets[h0].append(g)  # packed (g << 16 | state) entries
    btouched = [h0]
    btouched_append = btouched.append
    max_f = h0
    evaluated = []
    evaluated_append = evaluated.append
    upper = INF  # tentative goal cost; arcs that cannot beat it are cut
    expansions = 0
    next_at = LR_AT
    extreme_first = 0
    answer = -1
    f = h0
    while f <= max_f:
        layer = buckets[f]
        if not layer:
            f += 1
            continue
        pop = layer.pop
        push = layer.append
        while layer:
            e = pop()
            x = e & 65535
            gx = e >> 16
            if gx != dist[x]:
                continue
            if x == s:
                answer = gx * scale
                layer = None
                break
            if stage and evals[x] < stage:
                # Lazy re-estimation with the extra pairs, only now that
                # this node is about to be closed.
                hmax = f - gx
                lo = x & 255
                hi = x >> 8
                tx = -1
                for pa, pb, kind in extra:
                    if kind == 0:
                        hv = pa[lo] + pb[hi]
                    else:
                        if tx < 0:  # transpose once for all LR pairs
                            tx = tx_lo[lo] | tx_hi[hi]
                        hv = pa[tx & 255] + pb[tx >> 8]
                    if hv > hmax:
                        hmax = hv
                if not evals[x]:
                    evaluated_append(x)
                evals[x] = stage
                nf = gx + hmax
                if nf > f:
                    if nf < upper:
                        if nf >= blen:
                            buckets.extend([] for _ in range(nf - blen + 1024))
                            blen = len(buckets)
                        b = buckets[nf]
                        if not b:
                            btouched_append(nf)
                        b.append(e)
                        if nf > max_f:
                            max_f = nf
                    continue
            expansions += 1
            if expansions == next_at:
                if transposed is None:
                    transposed = (TX_LO[s & 255] | TX_HI[s >> 8],
                                  TX_LO[g & 255] | TX_HI[g >> 8],
                                  [w[TRANSPOSE_W[i]] for i in range(18)],
                                  [dom[TRANSPOSE_W[i]] for i in range(18)])
                s_t, g_t, w_t, dom_t = transposed
                if stage == 0:
                    extra.append(build_pair(1, s_t, g_t, w_t, dom_t,
                                            upper=upper))
                    stage = 1
                    next_at = EXTREME_AT
                elif stage == 1:
                    # Extreme split favouring the half that looks harder.
                    extreme_first = (0 if pdb_a[g & 255] >= pdb_b[g >> 8]
                                     else 1)
                    extra.append(build_pair(0, s, g, w, dom,
                                            extreme_first, upper))
                    stage = 2
                    next_at = MORE_AT
                elif stage == 2:
                    extra.append(build_pair(0, s, g, w, dom,
                                            1 - extreme_first, upper))
                    extra.append(build_pair(1, s_t, g_t, w_t, dom_t, 0,
                                            upper))
                    extra.append(build_pair(1, s_t, g_t, w_t, dom_t, 1,
                                            upper))
                    stage = 3
                    next_at = -1
            lo = x & 255
            hi = x >> 8
            for c, lot, hit in moves:
                nd = gx + c
                if nd >= upper:
                    break
                y = lot[lo] | hit[hi]
                dy = dist[y]
                if nd < dy:
                    if dy == inf:
                        touch(y)
                    dist[y] = nd
                    if y == s:
                        upper = nd
                    nf = nd + pdb_a[y & 255] + pdb_b[y >> 8]
                    if nf <= f:
                        # Zero-slack dive.  nf < f can happen when x was
                        # re-queued at f by a stronger extra pair; f is
                        # still a lower bound on y's true f by consistency.
                        push((nd << 16) | y)
                    elif nf < upper or y == s:
                        if nf >= blen:
                            buckets.extend([] for _ in range(nf - blen + 1024))
                            blen = len(buckets)
                        b = buckets[nf]
                        if not b:
                            btouched_append(nf)
                        b.append((nd << 16) | y)
                        if nf > max_f:
                            max_f = nf
        if layer is None:
            break
        f += 1
    for t in btouched:
        if buckets[t]:
            buckets[t].clear()
    for t in touched:
        dist[t] = inf
    for t in evaluated:
        evals[t] = 0
    return answer


def solve_text(text):
    # The solver creates no reference cycles; keep the cyclic collector
    # out of the hot loops, restoring the caller's setting afterwards.
    if gc.isenabled():
        gc.disable()
        try:
            return _solve_text(text)
        finally:
            gc.enable()
    return _solve_text(text)


def _solve_text(text):
    toks = text.split()
    if not toks:
        return ""
    out = []
    for pos in range(1, 1 + 20 * int(toks[0]), 20):
        # bit i = cell i (row-major); 0x5A5A is the checkerboard pattern
        s = int(toks[pos][::-1], 2) ^ 0x5A5A
        g = int(toks[pos + 1][::-1], 2) ^ 0x5A5A
        if s.bit_count() != g.bit_count():
            out.append("-1")
        elif s == g:
            out.append("0")
        else:
            w = list(map(int, toks[pos + 2:pos + 20]))
            out.append(str(solve_case(s, g, w)))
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
        with open("/input/" + name) as fh:
            result = solve_text(fh.read())
        os.makedirs("/output", exist_ok=True)
        with open("/output/" + name[:-3] + ".out", "w") as fh:
            fh.write(result)
    os._exit(0)  # output is closed; skip freeing the tables


if __name__ == "__main__":
    main()
