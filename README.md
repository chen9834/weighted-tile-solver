# Weighted 4x4 Tile — independent reimplementation

[![make.fun · u-wu-wu-weighted-4x4-tile-blitz-fastest-minimum-cost-70526ecf](https://make.fun/badge/u-wu-wu-weighted-4x4-tile-blitz-fastest-minimum-cost-70526ecf.svg)](https://make.fun/bounty/u-wu-wu-weighted-4x4-tile-blitz-fastest-minimum-cost-70526ecf?utm_source=github&utm_medium=readme&utm_campaign=u-wu-wu-weighted-4x4-tile-blitz-fastest-minimum-cost-70526ecf)
[![rank](https://make.fun/badge/u-wu-wu-weighted-4x4-tile-blitz-fastest-minimum-cost-70526ecf/chen9834/weighted-tile-solver/rank.svg)](https://make.fun/bounty/u-wu-wu-weighted-4x4-tile-blitz-fastest-minimum-cost-70526ecf/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-wu-wu-weighted-4x4-tile-blitz-fastest-minimum-cost-70526ecf)
[![reward](https://make.fun/badge/u-wu-wu-weighted-4x4-tile-blitz-fastest-minimum-cost-70526ecf/chen9834/weighted-tile-solver/reward.svg)](https://make.fun/bounty/u-wu-wu-weighted-4x4-tile-blitz-fastest-minimum-cost-70526ecf?utm_source=github&utm_medium=readme&utm_campaign=u-wu-wu-weighted-4x4-tile-blitz-fastest-minimum-cost-70526ecf)

`main.py` is an exact minimum-cost solver written from scratch for the
make.fun bounty `u-wu-wu-weighted-4x4-tile-blitz-fastest-minimum-cost-70526ecf`.
It is a single Python 3.13 standard-library file: it reads `/input/*.in`
and writes `/output/*.out`, falling back to stdin/stdout when there is no
`/input` directory. Input is `T` followed by `T` cases of start board,
target board (16-bit strings) and 18 move prices; output is one minimum
cost per case, or `-1` when unreachable.

Move/price order (aligned with `baseline_main.py`, our own earlier
baseline): the nine 2x2 blocks in row-major order of their top-left cell
`(0,0) (0,1) (0,2) (1,0) ... (2,2)`, each with clockwise then
anticlockwise rotation, giving the 18 prices in input order.

## Algorithm in one paragraph

XOR with the checkerboard pattern turns every move into a pure
permutation of the 16 bits, so popcount is invariant (unequal popcounts
answer `-1`, equal boards `0`). Remaining cases run a single-direction
A* search backwards from target to start, where an arc applying
permutation `i` costs `w[i ^ 1]`; moves priced at least three times
their inverse are dropped, and prices are first divided by their gcd.
The heuristic is an additive pattern-database pair over two 8-bit
halves, and only one pair is built to start: the orientation
(top/bottom or left/right) with the larger popcount-imbalance lower
bound (an imbalance of k forces at least k seam moves at the cheapest
seam price, with a small weaker-half mismatch term breaking near-ties),
transposing the board for a left/right split. Internal moves charge
full price to their half; a seam move of price `c` charges integer
shares to the two halves summing to `c` (lossless split, no cost
scaling), split asymmetrically in the ratio of the halves' cheapest
internal moves and clamped to `[1, c-1]`. A half that already matches
at the root takes a zero seam share and the other half the full price.
Extra PDB pairs are built lazily — the transposed pair after 96
expansions, an extreme-split (full/zero) pair after 320, the remaining
extreme pairs after 768 — truncated by the tentative answer upper
bound, and evaluated lazily only when a queued node is about to be
closed. Distances live in a flat 65536-entry array reset via a touched
list. Both PDB builds and the A* frontier use Dial bucket arrays
scanned by a monotone cursor, popped LIFO within a bucket; a neighbour
whose f equals the current bucket is pushed straight onto the current
stack (zero-slack dive). PDB builds with at most two distinct edge
costs switch to a 256-bit-integer bitset Dial (whole layers mapped by
bigint dimension permutations); dispersed costs keep the per-state
bucket Dial with sorted edges and bound truncation. See `NOTES.md`
for details and measurements.

## Files

- `main.py` — the solver (706 lines, 27027 bytes).
- `bench.py` — warm/cold timing and byte-exact diff against the four
  official files (`ex1-brief`, `ex2-edges`, `p1-practice`, `p2-practice`).
- `crosscheck.py` + `gen_random.py` + `rand-*.in` — 512 random cases
  (uniform / high-contrast / all-100 / cheap, 128 each) checked against
  `baseline_main.py` as oracle.
- `baseline_main.py` — our earlier bidirectional baseline, kept as the
  correctness oracle and move-definition reference.

## Status

Correctness: official four files byte-exact; 512/512 random cases match
the baseline oracle.

Speed (sandbox, warm `solve_text` medians, four official files):
ex1-brief ~0.24 ms, ex2-edges ~17–18 ms, p1-practice ~40–41 ms,
p2-practice ~47 ms; total about 104–107 ms depending on sandbox load
(best observed bench sum 103.9 ms), against a target of 90 ms — **not
yet at target**. Cold single process for all four files ~121–123 ms
median including ~17 ms import. See `NOTES.md` for the breakdown and
what was tried.
