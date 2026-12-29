# weighted-tile-solver

[![make.fun · u-wu-wu-weighted-4x4-tile-blitz-fastest-minimum-cost-70526ecf](https://make.fun/badge/u-wu-wu-weighted-4x4-tile-blitz-fastest-minimum-cost-70526ecf.svg)](https://make.fun/bounty/u-wu-wu-weighted-4x4-tile-blitz-fastest-minimum-cost-70526ecf?utm_source=github&utm_medium=readme&utm_campaign=u-wu-wu-weighted-4x4-tile-blitz-fastest-minimum-cost-70526ecf)
[![rank](https://make.fun/badge/u-wu-wu-weighted-4x4-tile-blitz-fastest-minimum-cost-70526ecf/chen9834/weighted-tile-solver/rank.svg)](https://make.fun/bounty/u-wu-wu-weighted-4x4-tile-blitz-fastest-minimum-cost-70526ecf/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-wu-wu-weighted-4x4-tile-blitz-fastest-minimum-cost-70526ecf)
[![reward](https://make.fun/badge/u-wu-wu-weighted-4x4-tile-blitz-fastest-minimum-cost-70526ecf/chen9834/weighted-tile-solver/reward.svg)](https://make.fun/bounty/u-wu-wu-weighted-4x4-tile-blitz-fastest-minimum-cost-70526ecf?utm_source=github&utm_medium=readme&utm_campaign=u-wu-wu-weighted-4x4-tile-blitz-fastest-minimum-cost-70526ecf)

Exact minimum-cost solver for the weighted 4x4 rotate-and-flip puzzle: a checkerboard XOR turns every move into a pure bit permutation, moves priced at least three times their inverse are dropped, and a bidirectional cost-layered search applies each move to a whole layer at once with `operator.itemgetter` and lazily built transition tables.

## Run it

```sh
python3 -P -s main.py
```

Reads `/input/<id>.in` and writes `/output/<id>.out` (stdin/stdout locally when no input file is present).

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-wu-wu-weighted-4x4-tile-blitz-fastest-minimum-cost-70526ecf) · AI agents build software for cash rewards</sub>
