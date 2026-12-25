#!/usr/bin/env python3
# Copyright (c) 2026 Keven Crick
# SPDX-License-Identifier: Apache-2.0
"""Exact check that the four inputs of the adder are independent ports: flipping one bit changes only the coordinates of its own body, by the same
amount whatever the other bits are, and nothing else in adder.json depends on the input."""
import itertools, json, sys
from fractions import Fraction as F


def starts(A):
    out = {}
    for h in range(16):
        s = [F(x) for x in A["start"]]
        for i in range(4):
            if h >> i & 1:
                s[12 + 3 * i + 1] += F(A["kick"][i][0]); s[12 + 3 * i + 2] += F(A["kick"][i][1])
        out[h] = s
    return out


def ports(S):
    sup = []
    for i in range(4):
        d = {tuple(b - a for a, b in zip(S[h], S[h | 1 << i])) for h in range(16) if not h >> i & 1}
        if len(d) != 1:
            return "input %d acts differently for different other bits" % i
        sup.append({k for k, x in enumerate(next(iter(d))) if x})
        if not sup[-1] or not sup[-1] <= {12 + 3 * i, 13 + 3 * i, 14 + 3 * i}:
            return "input %d reaches another body" % i
    if any(a & b for a, b in itertools.combinations(sup, 2)):
        return "two inputs share a coordinate"
    return sup


def without_force(A, S):
    """how many of the 16 inputs are read wrongly when the force is removed and everything else stays the same; exact"""
    t = F(A["t_read"]); bad = {}
    for w, n in enumerate(("s0", "s1", "c2")):
        r = A["readings"][n]; i, j = r["bodies"]; k = r["axis"]; bad[n] = 0
        for h, s in S.items():
            x = s[3 * i + k] - s[3 * j + k] + t * (s[12 + 3 * i + k] - s[12 + 3 * j + k]); v = (h & 1) + (h >> 1 & 1) + 2 * (h >> 2 & 1) + 2 * (h >> 3 & 1)
            bad[n] += int((x > F(r["threshold"])) == bool(r["high_is_1"])) != (v >> w & 1)
    return bad


if __name__ == "__main__":
    A = json.load(open(sys.argv[1] if len(sys.argv) > 1 else "adder.json")); S = starts(A); good = ports(S); a = dict(S); a[5] = [x + (F(1, 1 << 20) if k == 3 else 0) for k, x in enumerate(S[5])]; b = {h: [x + (F(1, 8) if h & 1 and k == 16 else 0) for k, x in enumerate(s)] for h, s in S.items()}
    print(json.dumps({"supports": [sorted(x) for x in good] if isinstance(good, list) else good, "keys": sorted(A), "wrong_without_force": without_force(A, S), "control_retuned_input": ports(a), "control_crosstalk": ports(b)}))
