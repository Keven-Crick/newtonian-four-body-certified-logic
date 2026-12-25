#!/usr/bin/env python3
# Copyright (c) 2026 Keven Crick
# SPDX-License-Identifier: Apache-2.0
"""Second integrator for the frozen adder: classical Runge-Kutta of order 4 with steps tied to the closest pair, plain Python. Shares no code with the
search or the prover. Prints the distance of every reading from its threshold for all 16 inputs."""
import json, math, sys
from fractions import Fraction as F

A = json.load(open("adder.json")); C = float(sys.argv[1]) if len(sys.argv) > 1 else 0.02


def acc(q):
    a = [0.0] * 12; m = 1e9
    for i in range(4):
        for j in range(i + 1, 4):
            d = [q[3 * j + k] - q[3 * i + k] for k in range(3)]; r2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2]; r = math.sqrt(r2); f = 1 / (r2 * r); m = min(m, r)
            for k in range(3):
                a[3 * i + k] += f * d[k]; a[3 * j + k] -= f * d[k]
    return a, m


def run(h):
    s = [float(F(x)) for x in A["start"]]; q, v = s[:12], s[12:]
    for i in range(4):
        if h >> i & 1:
            v[3 * i + 1] += float(F(A["kick"][i][0])); v[3 * i + 2] += float(F(A["kick"][i][1]))
    t, T, dm, n = 0.0, float(F(A["t_read"])), 1e9, 0
    while t < T:
        a1, m = acc(q); dm = min(dm, m); h_ = min(C * min(1.0, m ** 1.5), T - t, 0.03)
        q2 = [x + h_ / 2 * y for x, y in zip(q, v)]; v2 = [x + h_ / 2 * y for x, y in zip(v, a1)]; a2, _ = acc(q2)
        q3 = [x + h_ / 2 * y for x, y in zip(q, v2)]; v3 = [x + h_ / 2 * y for x, y in zip(v, a2)]; a3, _ = acc(q3)
        q4 = [x + h_ * y for x, y in zip(q, v3)]; v4 = [x + h_ * y for x, y in zip(v, a3)]; a4, _ = acc(q4)
        q = [x + h_ / 6 * (a + 2 * b + 2 * c + d) for x, a, b, c, d in zip(q, v, v2, v3, v4)]; v = [x + h_ / 6 * (a + 2 * b + 2 * c + d) for x, a, b, c, d in zip(v, a1, a2, a3, a4)]; t += h_; n += 1
    return q, dm, n


R = {n: {0: [], 1: []} for n in A["readings"]}; dm = 1e9; rows = []
for h in range(16):
    q, m, n = run(h); dm = min(dm, m); s = (h & 1) + 2 * (h >> 2 & 1) + (h >> 1 & 1) + 2 * (h >> 3 & 1); row = []
    for w, name in enumerate(("s0", "s1", "c2")):
        r = A["readings"][name]; i, j = r["bodies"]; x = q[3 * i + r["axis"]] - q[3 * j + r["axis"]]; R[name][s >> w & 1].append(x); row.append(round(x - float(F(r["threshold"])), 4))
    rows.append(((h & 1) + 2 * (h >> 2 & 1), (h >> 1 & 1) + 2 * (h >> 3 & 1), s, row, n))
for r in rows:
    print("%d + %d = %d   distance from the thresholds of s0, s1, c2: %s   (%d steps)" % r)
ok = True
for n, d in R.items():
    hi = min(d[1]) > max(d[0]); lo = min(d[0]) > max(d[1]); t = float(F(A["readings"][n]["threshold"])); side = int(hi) == A["readings"][n]["high_is_1"]; g = (min(d[1]) - max(d[0])) if hi else (min(d[0]) - max(d[1])); good = (hi or lo) and side and all((x > t) == bool(hi) for x in d[1]) and all((x > t) != bool(hi) for x in d[0]); ok = ok and good; print(n, "gap %.4f" % g, "correct" if good else "WRONG")
print("all correct:", ok, "closest approach %.4f" % dm)
