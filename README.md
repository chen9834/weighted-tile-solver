# Weighted 4x4 Tile Solver

Exact minimum-cost solver: checkerboard gauge transform turns each rotate-and-flip move into a pure bit permutation, then bidirectional Dial Dijkstra over the 16-bit state space.

Run: reads /input/<id>.in and writes /output/<id>.out (or stdin/stdout).
