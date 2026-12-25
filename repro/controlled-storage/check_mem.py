#!/usr/bin/env python3
# Copyright (c) 2026 Keven Crick
# SPDX-License-Identifier: Apache-2.0
"""Second integrator for the memory (Runge-Kutta of order 4, plain Python): heights of the probes over the pair at given times, all 8 histories."""
import json, math, sys
from fractions import Fraction as F

A = json.load(open("apparatus.json")); M = [1.0, 1.0] + [float(F(A["probe_mass"]))] * 3; W = [float(F(t)) for t in A["t_write"]]; K = [float(F(x)) for x in A["kick"]]; TR = [float(F(t)) for t in sys.argv[1].split(",")]


def acc(q):
    a = [0.0] * 15; m = 1e9
    for i in range(5):
        for j in range(i + 1, 5):
            d = [q[3 * j + k] - q[3 * i + k] for k in range(3)]; r2 = sum(x * x for x in d); r = math.sqrt(r2); f = 1 / (r2 * r); m = min(m, r)
            for k in range(3):
                a[3 * i + k] += M[j] * f * d[k]; a[3 * j + k] -= M[i] * f * d[k]
    return a, m


def step(q, v, h):
    ax = lambda x, c, y: [p + c * s for p, s in zip(x, y)]
    a1, _ = acc(q); v2 = ax(v, h / 2, a1); a2, _ = acc(ax(q, h / 2, v)); v3 = ax(v, h / 2, a2); a3, _ = acc(ax(q, h / 2, v2)); v4 = ax(v, h, a3); a4, _ = acc(ax(q, h, v3))
    return [x + h / 6 * (a + 2 * b + 2 * c + d) for x, a, b, c, d in zip(q, v, v2, v3, v4)], [x + h / 6 * (a + 2 * b + 2 * c + d) for x, a, b, c, d in zip(v, a1, a2, a3, a4)]


out = {j: {0: [], 1: []} for j in range(3)}
for h in range(8):
    s = [float(F(x)) for x in A["start"][h & 1]]; q, v = s[:15], s[15:]; cur = -1 if h & 1 else 1; t = 0.0; row = []
    for T, what, j in sorted([(x, 0, i) for i, x in enumerate(TR)] + [(x, 1, i) for i, x in enumerate(W)]):
        n = max(1, math.ceil((T - t) / 0.01))
        for _ in range(n):
            q, v = step(q, v, (T - t) / n)
        t = T
        if what == 0:
            y = q[3 * (2 + j) + 1] - (q[1] + q[4]) / 2; out[j][int(cur < 0)].append(y); row.append(("read", j, int(cur < 0), round(y, 3)))
        elif h >> (1 + j) & 1:
            c = A["side"] * cur
            for i, z in ((1, -1), (0, 1)):
                v[3 * i] += z * c * K[0]; v[3 * i + 1] += z * c * K[1]
            cur = -cur; row.append(("flip", round(t, 2)))
    print(h, row)
for j in range(3):
    print("reading", j, "time %.4f" % TR[j], "bit 0 in [%.3f, %.3f]" % (min(out[j][0]), max(out[j][0])), "bit 1 in [%.3f, %.3f]" % (min(out[j][1]), max(out[j][1])))
