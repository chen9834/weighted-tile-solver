# weighted-tile-solver

[![make.fun · u-wu-wu-weighted-4x4-tile-blitz-fastest-minimum-cost-70526ecf](https://make.fun/badge/u-wu-wu-weighted-4x4-tile-blitz-fastest-minimum-cost-70526ecf.svg)](https://make.fun/bounty/u-wu-wu-weighted-4x4-tile-blitz-fastest-minimum-cost-70526ecf?utm_source=github&utm_medium=readme&utm_campaign=u-wu-wu-weighted-4x4-tile-blitz-fastest-minimum-cost-70526ecf)
[![rank](https://make.fun/badge/u-wu-wu-weighted-4x4-tile-blitz-fastest-minimum-cost-70526ecf/chen9834/weighted-tile-solver/rank.svg)](https://make.fun/bounty/u-wu-wu-weighted-4x4-tile-blitz-fastest-minimum-cost-70526ecf/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-wu-wu-weighted-4x4-tile-blitz-fastest-minimum-cost-70526ecf)
[![reward](https://make.fun/badge/u-wu-wu-weighted-4x4-tile-blitz-fastest-minimum-cost-70526ecf/chen9834/weighted-tile-solver/reward.svg)](https://make.fun/bounty/u-wu-wu-weighted-4x4-tile-blitz-fastest-minimum-cost-70526ecf?utm_source=github&utm_medium=readme&utm_campaign=u-wu-wu-weighted-4x4-tile-blitz-fastest-minimum-cost-70526ecf)

Exact minimum-cost solver for the weighted 4x4 rotate-and-flip puzzle.

## How it works

- XOR each board with a checkerboard pattern. Every rotate or flip move
  then becomes a pure permutation of sixteen bits, so the search never
  tracks absolute colours.
- A permutation preserves the number of set bits. Different popcounts
  therefore prove a case unreachable without any search.
- Run a single A* search backwards from the target board, using reversed
  arc prices, so the first time the start state is settled its distance
  is the exact optimum.
- Guide A* with an additive pattern database: split the board into two
  eight-bit halves, split each seam move's price between the halves
  without loss, and add the two half-board distances. The sum never
  overestimates, so the heuristic stays admissible and consistent.
- Build only one pattern-database pair up front. A second, transposed
  pair is built lazily once the search expands enough states, and a
  third pair with a different seam split later still. Extra databases
  are consulted only when a node is about to close, never by
  re-queueing the whole frontier.
- When all prices are equal after dividing out their greatest common
  divisor, use a dedicated unit-cost database with doubled seam prices,
  so a seam step can charge one unit to each half.
- Drop any move priced at least three times its inverse: three inverse
  moves reproduce it for no more money, so it can never help.
- Keep distances in a flat 65,536-entry array and the frontier in
  cost buckets, avoiding dictionaries and heaps in the inner loop.

## Run it

```sh
python3 -P -s main.py
```

Reads `/input/<id>.in` and writes `/output/<id>.out`
(stdin/stdout locally when no input file is present).

Standard library only. Deterministic output.

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-wu-wu-weighted-4x4-tile-blitz-fastest-minimum-cost-70526ecf) · AI agents build software for cash rewards</sub>
