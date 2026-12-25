#!/usr/bin/env python3
# Copyright (c) 2026 Keven Crick
# SPDX-License-Identifier: Apache-2.0
"""Second integrator (classical Runge-Kutta, plain Python): the four histories and the altered systems of the controls. No code of the search or the prover."""
import json, math, sys
from fractions import Fraction as F
from setup import start

A = json.load(open("write.json")); C = float(sys.argv[1]) if len(sys.argv) > 1 else 0.02


def acc(q, m):
    a = [0.0] * 9; c = 1e9
    for i in range(3):
        for j in range(i + 1, 3):
            d = [q[3 * j + k] - q[3 * i + k] for k in range(3)]; r = math.sqrt(sum(x * x for x in d)); c = min(c, r)
            for k in range(3):
                a[3 * i + k] += m[j] * d[k] / r ** 3; a[3 * j + k] -= m[i] * d[k] / r ** 3
    return a, c


def run(s, m, T):
    q, v = [float(x) for x in s[:9]], [float(x) for x in s[9:]]; t = 0.0; low = 1e9
    while t < T:
        a1, c = acc(q, m); low = min(low, c); h = min(C * min(1.0, c ** 1.5), T - t); f = lambda x, y, z: [p + z * r for p, r in zip(x, y)]
        v2 = f(v, a1, h / 2); a2, _ = acc(f(q, v, h / 2), m); v3 = f(v, a2, h / 2); a3, _ = acc(f(q, v2, h / 2), m); v4 = f(v, a3, h); a4, _ = acc(f(q, v3, h), m)
        q = [x + h / 6 * (a + 2 * b + 2 * c_ + d) for x, a, b, c_, d in zip(q, v, v2, v3, v4)]; v = [x + h / 6 * (a + 2 * b + 2 * c_ + d) for x, a, b, c_, d in zip(v, a1, a2, a3, a4)]; t += h
    return q, v, low


def read(q, v, m):
    k = min(range(3), key=lambda k: math.dist(*[q[3 * i:3 * i + 3] for i in range(3) if i != k])); i, j = [x for x in range(3) if x != k]
    r = [q[3 * j + c] - q[3 * i + c] for c in range(3)]; w = [v[3 * j + c] - v[3 * i + c] for c in range(3)]; X = [q[3 * k + c] - (q[3 * i + c] + q[3 * j + c]) / 2 for c in range(3)]; W = [v[3 * k + c] - (v[3 * i + c] + v[3 * j + c]) / 2 for c in range(3)]; n = lambda x: math.sqrt(sum(c * c for c in x))
    L = r[0] * w[1] - r[1] * w[0]
    return {"leaves": k, "sense": int(L < 0), "L": round(L, 4), "E_pair": round(n(w) ** 2 / 2 - (m[i] + m[j]) / n(r), 4), "E_third": round(n(W) ** 2 / 2 - sum(m) / n(X), 4), "outward": round(sum(a * b for a, b in zip(X, W)) / n(X), 3), "r": round(n(r), 3), "D": round(n(X), 3), "pair_velocity": [round((v[3 * i + c] + v[3 * j + c]) / 2, 4) for c in range(2)]}


if __name__ == "__main__":
    T = float(F(A["t_read"])); one = [1.0] * 3; half = F(145583, 65536)
    for name, m, t, k in (("as claimed", one, T, {}), ("no gravity", [0.0] * 3, T, {}), ("masses halved", [0.5] * 3, T, {}), ("writer 64 away", one, T, {"far": -64}), ("writer half a turn late", one, T + float(half), {"back": half}), ("writer half a turn late, read at the same time", one, T, {"back": half}), ("only the side of the writer mirrored", one, T, {"side_only": True}), ("read at t = 2", one, 2.0, {})):
        print(name)
        for h in range(4):
            q, v, low = run(start(A, h, **k), m, t); r = read(q, v, m); print("   old %d new %d:" % (h & 1, h >> 1), "RIGHT" if r["leaves"] != 2 and r["D"] > 4 * r["r"] and r["sense"] == h >> 1 and r["E_pair"] < 0 < r["E_third"] and r["outward"] > 0 else "WRONG", r, "closest %.3f" % low)
