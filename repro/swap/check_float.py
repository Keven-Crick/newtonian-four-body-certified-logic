#!/usr/bin/env python3
# Copyright (c) 2026 Keven Crick
# SPDX-License-Identifier: Apache-2.0
"""Second integrator (Runge-Kutta, plain Python) for the SWAP: pair bit and flying bit for the four cases and for altered systems."""
import json, math
from fractions import Fraction as F
from setup import start

A = json.load(open("write.json"))


def acc(q, m):
    a = [0.0] * 9; c = 1e9
    for i in range(3):
        for j in range(i + 1, 3):
            d = [q[3 * j + k] - q[3 * i + k] for k in range(3)]; r = math.sqrt(sum(x * x for x in d)); c = min(c, r)
            for k in range(3):
                a[3 * i + k] += m * d[k] / r ** 3; a[3 * j + k] -= m * d[k] / r ** 3
    return a, c


def orbit(s, times, m=1.0, C=0.02):
    q, v = [float(x) for x in s[:9]], [float(x) for x in s[9:]]; t = 0.0; f = lambda x, y, z: [p + z * r for p, r in zip(x, y)]; low = 1e9
    for T in times:
        while t < T:
            a1, c = acc(q, m); low = min(low, c); h = min(C * min(1.0, c ** 1.5), T - t); v2 = f(v, a1, h / 2); a2, _ = acc(f(q, v, h / 2), m); v3 = f(v, a2, h / 2); a3, _ = acc(f(q, v2, h / 2), m); v4 = f(v, a3, h); a4, _ = acc(f(q, v3, h), m)
            q = [x + h / 6 * (a + 2 * b + 2 * c_ + d) for x, a, b, c_, d in zip(q, v, v2, v3, v4)]; v = [x + h / 6 * (a + 2 * b + 2 * c_ + d) for x, a, b, c_, d in zip(v, a1, a2, a3, a4)]; t += h
        yield T, q, v, low


def read(q, v, m=1.0):
    k = min(range(3), key=lambda k: math.dist(*[q[3 * i:3 * i + 3] for i in range(3) if i != k])); i, j = [x for x in range(3) if x != k]; r = [q[3 * j + c] - q[3 * i + c] for c in range(3)]; w = [v[3 * j + c] - v[3 * i + c] for c in range(3)]; X = [q[3 * k + c] - (q[3 * i + c] + q[3 * j + c]) / 2 for c in range(3)]; V = [v[3 * k + c] - (v[3 * i + c] + v[3 * j + c]) / 2 for c in range(3)]; R, D = math.hypot(*r), math.hypot(*X); E = sum(x * x for x in w) / 2 - 2 * m / R; L = r[0] * w[1] - r[1] * w[0]; M = X[0] * V[1] - X[1] * V[0]
    return {"free": k, "L_pair": L, "L_free": M, "E": E, "e": math.sqrt(max(0, 1 + E * L * L / 2)) if m == 1 else -1, "r": R, "D": D, "out": sum(a * b for a, b in zip(X, V)) / D, "G": sum(x * x for x in V) / 2 - 3 * m / D}


def right(z, h):
    return z["E"] < 0 and z["D"] > 4 * z["r"] and z["out"] > 0 and z["G"] > 0 and int(z["L_pair"] < 0) == h >> 1 and int(z["L_free"] < 0) == h & 1


if __name__ == "__main__":
    T = float(F(A["t_read"])); H = F(145583, 65536)
    for n, m, t, k in (("as claimed", 1.0, [T], {}), ("as claimed, late", 1.0, [80.0], {}), ("no gravity", 0.0, [T], {}), ("flying body 50 later", 1.0, [T], {"back": 50}), ("masses halved", 0.5, [T], {}), ("half a turn late", 1.0, [T], {"back": H}), ("only the side mirrored", 1.0, [T], {"side_only": True}), ("read at t = 2", 1.0, [2.0], {})):
        print(n)
        for h in range(4):
            for _, q, v, low in orbit(start(A, h, **k), t, m):
                z = read(q, v, m); print("   old %d new %d %s free %d  L_pair %.3f L_free %.3f  E %.3f e %.3f r %.2f D %.2f out %.2f closest %.3f" % (h & 1, h >> 1, "RIGHT" if right(z, h) else "wrong", z["free"], z["L_pair"], z["L_free"], z["E"], z["e"], z["r"], z["D"], z["out"], low))
