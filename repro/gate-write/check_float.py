#!/usr/bin/env python3
# Copyright (c) 2026 Keven Crick
# SPDX-License-Identifier: Apache-2.0
"""Second integrator (Runge-Kutta, plain Python) for the gate that writes. cut: pairs of bodies that do not attract each other."""
import json, math, sys
from fractions import Fraction as F
from setup import WANT, start

A = json.load(open("gate.json"))


def acc(q, m, cut):
    a = [0.0] * 12; c = 1e9
    for i in range(4):
        for j in range(i + 1, 4):
            if (i, j) in cut:
                continue
            d = [q[3 * j + k] - q[3 * i + k] for k in range(3)]; r = math.sqrt(sum(x * x for x in d)); c = min(c, r)
            for k in range(3):
                a[3 * i + k] += m * d[k] / r ** 3; a[3 * j + k] -= m * d[k] / r ** 3
    return a, c


def orbit(s, times, m=1.0, cut=(), C=0.02):
    q, v = [float(x) for x in s[:12]], [float(x) for x in s[12:]]; t = 0.0; f = lambda x, y, z: [p + z * r for p, r in zip(x, y)]; low = 1e9
    for T in times:
        while t < T:
            a1, c = acc(q, m, cut); low = min(low, c); h = min(C * min(1.0, c ** 1.5), T - t, 0.05); v2 = f(v, a1, h / 2); a2, _ = acc(f(q, v, h / 2), m, cut); v3 = f(v, a2, h / 2); a3, _ = acc(f(q, v2, h / 2), m, cut); v4 = f(v, a3, h); a4, _ = acc(f(q, v3, h), m, cut)
            q = [x + h / 6 * (a + 2 * b + 2 * c_ + d) for x, a, b, c_, d in zip(q, v, v2, v3, v4)]; v = [x + h / 6 * (a + 2 * b + 2 * c_ + d) for x, a, b, c_, d in zip(v, a1, a2, a3, a4)]; t += h
        yield T, q, v, low


def read(q, v, m=1.0):
    d = lambda i, j: math.dist(q[3 * i:3 * i + 3], q[3 * j:3 * j + 3]); i, j = min(((i, j) for i in range(4) for j in range(i + 1, 4)), key=lambda x: d(*x)); r = [q[3 * j + c] - q[3 * i + c] for c in range(3)]; w = [v[3 * j + c] - v[3 * i + c] for c in range(3)]; R = math.hypot(*r); E = sum(x * x for x in w) / 2 - 2 * m / R; L = r[0] * w[1] - r[1] * w[0]; o = []
    for k in range(4):
        if k not in (i, j):
            X = [q[3 * k + c] - (q[3 * i + c] + q[3 * j + c]) / 2 for c in range(3)]; V = [v[3 * k + c] - (v[3 * i + c] + v[3 * j + c]) / 2 for c in range(3)]; D = math.hypot(*X); o.append((k, D / R, sum(a * b for a, b in zip(X, V)) / D, sum(x * x for x in V) / 2 - 4 * m / D))
    K, M = [k for k in range(4) if k not in (i, j)]; O = sum((v[3 * K + c] - v[3 * M + c]) ** 2 for c in range(3)) / 2 - 2 * m / d(K, M)
    return {"pair": (i, j), "sense": int(L < 0), "L": L, "E": E, "e": math.sqrt(max(0, 1 + E * L * L / (2 * m * m))) if m else 9, "r": R, "others": o, "O": O}


def right(z, want):
    return z["pair"][1] == 2 and z["pair"][0] < 2 and z["E"] < 0 and z["sense"] == want and z["O"] > 0 and all(x[1] > 4 and x[2] > 0 and x[3] > 0 for x in z["others"])


if __name__ == "__main__":
    T = float(F(A["t_read"])); one = lambda h, **k: read(*list(orbit(start(A, h, k.pop("off", ())), [T], **k))[0][1:3], k.get("m", 1.0))
    for n, k in (("as claimed", {}), ("no gravity", {"m": 0.0}), ("P and Q do not attract each other", {"cut": ((2, 3),)}), ("input a disconnected", {"off": ("a",)}), ("input b disconnected", {"off": ("b",)}), ("masses halved", {"m": 0.5})):
        z = [one(h, **dict(k)) for h in range(8)]; print(n, "right:", [int(right(x, WANT(h))) for h, x in enumerate(z)])
        for h, x in enumerate(z):
            print("   a %d b %d old %d  pair %s L %.3f E %.3f e %.3f r %.3f others %s" % (h & 1, h >> 1 & 1, h >> 2, x["pair"], x["L"], x["E"], x["e"], x["r"], [(k, round(p, 1), round(u, 2), round(w, 2)) for k, p, u, w in x["others"]]))
