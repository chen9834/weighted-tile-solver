# Implementation notes

## Representation

- Bit `i` is cell `i` in row-major order. Boards are XORed with the
  checkerboard `0x5A5A`; in that form every move is a pure permutation of
  the 16 bits and popcount is invariant.
- Move application uses byte tables: `y = LO[i][x & 255] | HI[i][x >> 8]`.
  States are plain ints; `g` values live in a flat 65536-entry list
  reused across cases and reset via a touched list.
- Only top/bottom halves have precomputed abstract transitions
  (neighbour tuples per abstract state): internal moves are
  deterministic, seam moves have one incoming bit from the other half
  and contribute two edges (incoming 0 and 1). Left/right pairs are
  built and evaluated in transposed coordinates, where they are
  top/bottom pairs; evaluating several left/right pairs transposes the
  board once and reuses it.

## Search

- Reverse A* from target `g` to start `s`. Arc `i` (permutation `i`)
  costs `w[i ^ 1]` in gcd-scaled units (no doubling). Arcs with
  `w[i ^ 1] >= 3 * w[i]` are dropped (three inverse turns are no dearer).
- Frontier: preallocated Dial bucket array scanned by a monotone cursor
  over `f`; entries are packed `(g << 16) | state` and popped LIFO
  within a bucket. A neighbour with `f` at or below the current bucket
  is pushed straight onto the current stack (zero-slack dive), which
  dives along f-plateaus instead of sweeping them breadth-first; LIFO
  tie-breaking is essential on plateau-heavy cases.
- A tentative goal cost `upper` cuts arcs that cannot beat it; moves are
  sorted by price so the neighbour loop can break early. `upper` also
  truncates extra PDB pair builds (below).
- `EVAL` records the stage at which a state's heuristic was last
  re-estimated with the extra pairs.

## Pattern databases

- `build_pdb` runs Dial Dijkstra over the reversed abstract graph from
  the goal half. Traversing permutation `j` there undoes an abstract
  arc priced by move `j`, so the edge cost is the seam share of `w[j]`
  (full price for internal moves) — getting this direction wrong
  overestimates and breaks exactness (caught against the official
  files during development).
- Seam shares are integers summing to the seam price `c`, split in the
  ratio of the halves' cheapest internal moves and clamped to
  `[1, c-1]` (`c = 1` goes to the dearer-internal half). A half already
  matching at the root takes share 0, the other the full price, and is
  built up to the bound only (capping at root distance 0 would erase
  the penalty for disturbing it). Share-ratio variants (equal, mean,
  harmonic/geometric mean, Hamming-weighted, exponent ≠ 1, clamp 0/2)
  were swept; cheapest-internal ratio with rounding was best.
- The build stops when the root half is finalised or the cursor reaches
  the bound (tentative root distance, tightened when the root is
  touched, never above a caller-supplied cap); unfinalised states are
  capped at that distance, admissible and consistent for any cap.
  Edges are sorted by cost and the relaxation loop breaks once
  `d + c >= bound` (such a relaxation can neither finalise a state
  below the cap nor improve the bound). Zero-cost edges dive in the
  current bucket. When the cap fits in a byte, capping is a
  `bytes.translate` over a finalised-distance bytearray (sentinel 255).
- Clustered edge costs (≤ 2 distinct values, hence few fat Dial layers)
  switch to a bitset build: a layer is a 256-bit mask, mapped through
  each cost group's edges by bigint dimension permutations (fold the
  dropped seam dimension, swap dimensions, set/duplicate the constant
  incoming dimension; seam pairs share a cost and map once through
  their union descriptor). Image descriptors were verified against the
  neighbour tables for every half/edge, and bitset PDBs against the
  scalar build on random weights. Distinct-cost thresholds 3–6 and
  always-bitset were slower on dispersed prices (many thin layers).
- First orientation: only one pair is built to start, in the orientation
  with the larger popcount-imbalance lower bound
  `imbalance * cheapest seam price + 3 * weaker-half mismatch`
  (prices gcd-scaled first, so the score is scale-invariant). This was
  worth roughly 10 ms over the earlier weaker-half-Hamming choice.
- Lazy stages (thresholds swept on the official corpus): transposed
  pair at 96 expansions, extreme-split pair (direction favouring the
  harder-looking half) at 320, remaining extreme pairs at 768. Extra
  pairs are built harder-half-first and truncated by the remaining
  `upper` allowance, and evaluated only when a node is about to be
  closed; if the re-estimate raises `f`, the node is re-queued.
  Neighbour bucket keys are clamped to at least the current bucket
  `f`, because a re-queued node's neighbours can have primary estimates
  below the current bucket and would otherwise be lost.

## Measurements (sandbox)

Warm `solve_text` medians, four official files: ex1-brief ~0.24 ms,
ex2-edges ~17–18 ms, p1-practice ~40–41 ms, p2-practice ~47 ms; total
~104–107 ms depending on sandbox load (best observed bench sum
103.9 ms), down from ~135 ms before this optimisation round, against a
target of 90 ms — **not reached**. Cold single process for all four
files ~121–123 ms median including ~17 ms import (mostly source
compile). Baseline warm total was ~546 ms.

Where the time goes (official corpus, per pass): 314 PDB builds
(~280 primary halves + extra pairs for hard cases) at ~175 µs average
is roughly 55 ms, a little over half the total; scalar builds finalise
~115 abstract states with ~1.3k relaxations each in pure Python loops.
The A* search expands ~7.7k nodes with ~45k pushes and ~110k neighbour
iterations, roughly 45 ms including per-case setup. Parsing is ~0.5 ms.

Things tried that did not help (measured, then reverted): building only
the harder half first and the full pair lazily (heuristic too weak,
expansions explode: ~180 ms); single-half extra PDBs; PDB cap
truncation at any fraction/multiple of cheap lower bounds or the other
half's cap (expansions explode); earlier/later lazy thresholds beyond
the swept optimum; gap-triggered lazy builds; extreme-before-transposed
stage order; push-time extra-pair evaluation; FIFO buckets; reversed
dive order; cost-partitioned TB+LR sum instead of max; black/white and
diagonal-quadrant partitions (much weaker); simultaneous two-half PDB
builds; unrolled/generated relax loops; seam-pair-batched relaxations;
candidate-mask relaxations; combined 65536-entry move tables (warm gain
~2–6 ms but 3–27 ms construction, a cold loss); greedy/A* pre-passes
for an initial PDB bound (bound quality or cost insufficient).

## Correctness checks

- Official four files: byte-exact diff (`bench.py`).
- 512 random cases (uniform / high-contrast / all-100 / cheap, 128
  each, seed 20261230) match `baseline_main.py` exactly
  (`crosscheck.py`).
- Bitset image descriptors verified against neighbour tables for all
  halves/edges; bitset PDBs equal scalar PDBs on 300 random
  weight/share/bound trials; scalar PDBs equal brute-force Dijkstra
  with cap on 500 random trials.
