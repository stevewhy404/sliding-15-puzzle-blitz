"""Sliding 15-Puzzle Blitz: exact fastest solver.

Method: A* search guided by additive (disjoint) pattern databases.

The 15 tiles are divided into three groups of five in four different
ways (partitions).  For one group, a precomputed table gives, for every
placement of the group's five tiles and the blank, the fewest moves of
that group's own tiles that bring those tiles home, where the blank may
pass through other tiles for free.  In any real solution the moves of a
group's tiles are at least that number, and the groups of a partition
share no tile, so the three table values of a partition add up to a
lower bound on the number of moves still needed.  The heuristic is the
largest of the four partitions' bounds, hence admissible, and A* with
it returns the exact minimum number of slides.

Each table is stored as the excess over the group's Manhattan distance,
halved (the excess is always even), one nibble per blank cell, indexed
by the base-16 code of the five tile positions.  Groups whose goal
shapes are congruent under a board symmetry share one stored table;
the four stored shapes serve all twelve groups.  The tables were
worked out beforehand by 0-1 BFS on each group's abstract state space
and are kept, deflated with lzma and written as base64, in tables.txt.

Input: the single file in /input, holding 1 to 14 boards back to back,
four lines of four integers each.  Output: one line per board in
/output, the fewest moves that solve it.
"""

import base64
import lzma
import os
import sys

# ---------------------------------------------------------------- tables

def _load_tables():
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, "tables.txt"), "rb") as fh:
        raw = lzma.decompress(base64.b64decode(fh.read()))
    view = memoryview(raw).cast("Q")
    size = 1 << 20
    return [view[i * size:(i + 1) * size] for i in range(4)]


TAB = _load_tables()  # shapes A, B, F, H (see PARTS below)

# ------------------------------------------------------------- partitions
# A group is (tiles in shape order, shape index, cell map).  The map sends
# a board cell to the corresponding cell of the stored shape, so the
# group's table lookup uses mapped tile positions and mapped blank.

def _ident(c):
    return c


def _flipv(c):
    r, co = divmod(c, 4)
    return (3 - r) * 4 + co


def _transp(c):
    r, co = divmod(c, 4)
    return co * 4 + r


def _flipv_transp(c):
    return _flipv(_transp(c))


def _rot180(c):
    r, co = divmod(c, 4)
    return (3 - r) * 4 + (3 - co)


def _compose(f, g):
    return lambda c: f(g(c))


def _transp_tile(t):
    return _transp(t - 1) + 1


_QUAD = [([1, 2, 5, 6, 3], 0, _ident),
         ([4, 7, 8, 11, 12], 1, _ident),
         ([13, 14, 9, 10, 15], 0, _flipv)]
_QUADT = [([1, 5, 2, 6, 9], 0, _transp),
          ([13, 10, 14, 11, 15], 1, _transp),
          ([4, 8, 3, 7, 12], 0, _flipv_transp)]
_CLASSIC = [([1, 2, 3, 4, 7], 2, _ident),
            ([13, 10, 9, 6, 5], 1, _rot180),
            ([8, 11, 12, 14, 15], 3, _ident)]
_CLASSICT = [([_transp_tile(t) for t in tiles], shape, _compose(mp, _transp))
             for tiles, shape, mp in _CLASSIC]

PARTS = [[(tuple(tiles), shape, tuple(mp(c) for c in range(16)))
          for tiles, shape, mp in part]
         for part in (_QUAD, _QUADT, _CLASSIC, _CLASSICT)]

NBR = []
for _c in range(16):
    _r, _co = divmod(_c, 4)
    _nb = []
    if _r > 0:
        _nb.append(_c - 4)
    if _r < 3:
        _nb.append(_c + 4)
    if _co > 0:
        _nb.append(_c - 1)
    if _co < 3:
        _nb.append(_c + 1)
    NBR.append(tuple((x, 4 * x) for x in _nb))

MAND = [[0] * 16 for _ in range(16)]
for _t in range(1, 16):
    for _c in range(16):
        MAND[_t][_c] = abs(_c // 4 - (_t - 1) // 4) + abs(_c % 4 - (_t - 1) % 4)

GOAL = sum((i + 1) << (4 * i) for i in range(15))

# Per-move constants, indexed by (blank * 16 + neighbour) * 16 + tile:
# for each partition, how the moved tile's group code changes, where that
# code lives in the packed node, which table to read, and where the
# group's excess and the partition sum live in the packed node; then the
# Manhattan delta and the two state nibbles the move swaps.
INFO = [None] * 4096
for _blank in range(16):
    for _nb in range(16):
        for _tile in range(1, 16):
            _vals = []
            for _pi, _part in enumerate(PARTS):
                for _gi, (_tiles, _shape, _mp) in enumerate(_part):
                    if _tile in _tiles:
                        _slot = _tiles.index(_tile)
                        _vals += [(_mp[_blank] - _mp[_nb]) << (4 * _slot),
                                  20 * (_pi * 3 + _gi), TAB[_shape],
                                  4 * _mp[_nb], 3 * (_pi * 3 + _gi), 5 * _pi]
            _vals += [MAND[_tile][_blank] - MAND[_tile][_nb],
                      _tile << (4 * _blank), _tile << (4 * _nb)]
            INFO[(_blank * 16 + _nb) * 16 + _tile] = tuple(_vals)


# ----------------------------------------------------------------- solver

def solve(board):
    """Fewest slides that solve one board (a list of 16 ints)."""
    state = 0
    pos = [0] * 16
    for i, t in enumerate(board):
        state |= t << (4 * i)
        pos[t] = i
    blank = pos[0]
    man = 0
    for t in range(1, 16):
        man += MAND[t][pos[t]]

    # Packed node fields: group codes (20 bits each, 12 groups),
    # group excesses (3 bits each), partition excess sums (5 bits each).
    codes = 0
    extras = 0
    sums = 0
    for pi, part in enumerate(PARTS):
        for gi, (tiles, shape, mp) in enumerate(part):
            code = 0
            for i, t in enumerate(tiles):
                code |= mp[pos[t]] << (4 * i)
            codes |= code << (20 * (pi * 3 + gi))
            e = (TAB[shape][code] >> (4 * mp[blank])) & 15
            extras |= e << (3 * (pi * 3 + gi))
            sums += e << (5 * pi)
    h = man + 2 * max(sums & 31, (sums >> 5) & 31,
                      (sums >> 10) & 31, sums >> 15)
    if h == 0:
        return 0

    # Bucket queue by (f, -g): key = f * 128 - g, deepest first in a layer.
    buckets = [[] for _ in range(16384)]
    cur = h * 128
    packed = blank | (blank << 4) | (man << 8) | (extras << 14) | (sums << 50)
    buckets[cur].append((0, state, codes, packed))
    closed = {state: 0}
    cget = closed.get
    info = INFO
    nbr = NBR
    goal = GOAL

    while True:
        while cur < 16384 and not buckets[cur]:
            cur += 1
        if cur >= 16384:
            break
        g, state, codes, packed = buckets[cur].pop()
        if g > cget(state, 999):
            continue
        if state == goal:
            return g
        blank = packed & 15
        prev = (packed >> 4) & 15
        man = (packed >> 8) & 63
        extras = (packed >> 14) & 0xFFFFFFFFF
        sums = packed >> 50
        ng = g + 1
        base = blank * 256
        for nb, sh in nbr[blank]:
            if nb == prev:
                continue
            tile = (state >> sh) & 15
            (delta0, csh0, tab0, bsh0, esh0, ssh0,
             delta1, csh1, tab1, bsh1, esh1, ssh1,
             delta2, csh2, tab2, bsh2, esh2, ssh2,
             delta3, csh3, tab3, bsh3, esh3, ssh3,
             dman, at_blank, at_nb) = info[base + nb * 16 + tile]
            nstate = state ^ at_blank ^ at_nb
            if cget(nstate, 999) <= ng:
                continue
            closed[nstate] = ng
            e0 = (tab0[((codes >> csh0) & 0xFFFFF) + delta0] >> bsh0) & 15
            e1 = (tab1[((codes >> csh1) & 0xFFFFF) + delta1] >> bsh1) & 15
            e2 = (tab2[((codes >> csh2) & 0xFFFFF) + delta2] >> bsh2) & 15
            e3 = (tab3[((codes >> csh3) & 0xFFFFF) + delta3] >> bsh3) & 15
            ncodes = (codes + (delta0 << csh0) + (delta1 << csh1)
                      + (delta2 << csh2) + (delta3 << csh3))
            nex = extras
            nsums = sums
            d = e0 - ((nex >> esh0) & 7)
            nex += d << esh0
            nsums += d << ssh0
            d = e1 - ((nex >> esh1) & 7)
            nex += d << esh1
            nsums += d << ssh1
            d = e2 - ((nex >> esh2) & 7)
            nex += d << esh2
            nsums += d << ssh2
            d = e3 - ((nex >> esh3) & 7)
            nex += d << esh3
            nsums += d << ssh3
            nman = man + dman
            m = nsums & 31
            x = (nsums >> 5) & 31
            if x > m:
                m = x
            x = (nsums >> 10) & 31
            if x > m:
                m = x
            x = nsums >> 15
            if x > m:
                m = x
            key = (ng + nman + 2 * m) * 128 - ng
            npacked = (nb | (blank << 4) | (nman << 8)
                       | (nex << 14) | (nsums << 50))
            buckets[key].append((ng, nstate, ncodes, npacked))
            if key < cur:
                cur = key
    return -1  # unreachable on a solvable board


def main():
    in_dir = "/input"
    names = []
    if os.path.isdir(in_dir):
        names = sorted(n for n in os.listdir(in_dir) if n.endswith(".in"))
    if names:
        name = names[0]
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
        out_path = os.path.join("/output", os.path.splitext(name)[0] + ".out")
    else:
        data = sys.stdin.buffer.read()
        out_path = None
    nums = list(map(int, data.split()))
    answers = [str(solve(nums[i:i + 16]))
               for i in range(0, len(nums) - 15, 16)]
    text = "\n".join(answers) + ("\n" if answers else "")
    if out_path is None:
        sys.stdout.write(text)
    else:
        os.makedirs("/output", exist_ok=True)
        with open(out_path, "w") as fh:
            fh.write(text)


if __name__ == "__main__":
    main()
