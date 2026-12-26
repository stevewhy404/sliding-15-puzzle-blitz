# Sliding 15-Puzzle Blitz

[![Competition](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012.svg)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)
[![Rank](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/stevewhy404/sliding-15-puzzle-blitz/rank.svg)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)
[![Reward](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/stevewhy404/sliding-15-puzzle-blitz/reward.svg)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)

An exact solver for the 4x4 sliding 15-puzzle in pure Python
(standard library only), built for the make.fun bounty above.

Each test file holds several boards back to back, four lines of four
integers per board. The program writes one line per board: the fewest
single-tile slides that solve it.

The search is A* guided by additive (disjoint) pattern databases.
The 15 tiles are split into three groups of five in four different
ways. For one group, a precomputed table gives the fewest moves of
that group's own tiles that bring them home, the blank passing
through other tiles for free; the three groups of a split share no
tile, so their table values add up to a lower bound on the moves
still needed, and the largest bound over the four splits is the
heuristic. It never overshoots, so the first solution A* reaches is
proven shortest. Groups whose goal shapes are congruent under a
board symmetry share one stored table, so four tables in
`tables.txt` (lzma-deflated, base64 text) serve all twelve groups.
