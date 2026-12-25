# Copyright (c) 2026 Keven Crick
# SPDX-License-Identifier: Apache-2.0
"""Exact starts of the gate that writes. h = a + 2 b + 4 old. Input a is a kick on body P (2), input b a kick on body Q (3), both at t = 0.
old: sense of rotation of the pair 0, 1 (0 counter-clockwise, 1 clockwise). The bit written is NOR(a, b): 1 means clockwise."""
from fractions import Fraction as F

WANT = lambda h: int(h & 3 == 0)


def start(A, h, off=()):
    """24 rationals: positions, then velocities, of the bodies 0, 1, P, Q"""
    d, v = F(A["pair_half_distance"]), F(A["pair_speed"]); P, Q, ka, kb = ([F(x) for x in A[k]] for k in ("P", "Q", "kick_a_on_P", "kick_b_on_Q")); s = -1 if h >> 2 & 1 else 1; a = int(h & 1 and "a" not in off); b = int(h >> 1 & 1 and "b" not in off); o = F(0)
    return [-d, o, o, d, o, o, P[0], P[1], o, Q[0], Q[1], o, o, -s * v, o, o, s * v, o, P[2] + a * ka[0], P[3] + a * ka[1], o, Q[2] + b * kb[0], Q[3] + b * kb[1], o]


def ports(S):
    """each bit changes only the velocity of its own bodies, by the same amount whatever the other bits are"""
    for i, allowed in ((0, {18, 19}), (1, {21, 22}), (2, {13, 16})):
        d = [tuple(q - p for p, q in zip(S[h], S[h | 1 << i])) for h in range(8) if not h >> i & 1]
        if len(set(d)) != 1:
            return "bit %d acts differently for different other bits" % i
        if {k for k, x in enumerate(d[0]) if x} != allowed:
            return "bit %d does not act on its own bodies only" % i
    return "independent"
