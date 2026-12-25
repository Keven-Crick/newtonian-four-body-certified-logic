# Copyright (c) 2026 Keven Crick
# SPDX-License-Identifier: Apache-2.0
"""Exact starts of the write. h = old + 2 new. Old bit: 0 counter-clockwise, 1 clockwise. New bit: the writer as given or its mirror image in y."""
from fractions import Fraction as F


def start(A, h, back=0, side_only=False, far=0):
    """18 rationals: positions, then velocities, of the pair 0, 1 and the writer 2. back: writer moved back along its straight line by this time"""
    d, v, w = F(A["pair_half_distance"]), F(A["pair_speed"]), {k: F(x) for k, x in A["writer"].items()}; s = 1 if h & 1 == 0 else -1; m = 1 if h >> 1 & 1 == A["writer_as_given_writes"] else -1
    x, y = w["x"] - back * w["vx"], w["y"] - back * w["vy"]
    return [-d, F(0), F(0), d, F(0), F(0), x + far, m * y, F(0), F(0), -s * v, F(0), F(0), s * v, F(0), w["vx"], w["vy"] * (1 if side_only else m), F(0)]


def ports(S):
    """the old bit moves only the velocities of the pair, the new bit only the writer, each by the same rule whatever the other bit is"""
    for i, allowed in ((0, {10, 13}), (1, {7, 16})):
        d = [tuple(q - p for p, q in zip(S[h], S[h | 1 << i])) for h in range(4) if not h >> i & 1]
        if d[0] != d[1]:
            return "bit %d acts differently for the two values of the other bit" % i
        if {k for k, x in enumerate(d[0]) if x} != allowed:
            return "bit %d does not act on its own bodies only" % i
    return "independent"
