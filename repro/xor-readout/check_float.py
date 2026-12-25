#!/usr/bin/env python3
# Copyright (c) 2026 Keven Crick
# SPDX-License-Identifier: Apache-2.0
"""Second integrator (Runge-Kutta, plain Python) for the XOR readout: eccentricity and |L_z| of the pair at many times, for the four histories and for altered systems."""
import json, math, sys
from fractions import Fraction as F
from setup import start

A = json.load(open("write.json"))


def acc(q, m):
    a = [0.0] * 9; c = 1e9
    for i in range(3):
        for j in range(i + 1, 3):
            d = [q[3 * j + k] - q[3 * i + k] for k in range(3)]; r = math.sqrt(sum(x * x for x in d)); c = min(c, r)
            for k in range(3):
                a[3 * i + k] += m[j] * d[k] / r ** 3; a[3 * j + k] -= m[i] * d[k] / r ** 3
    return a, c


def orbit(s, m, times, C=0.02):
    q, v = [float(x) for x in s[:9]], [float(x) for x in s[9:]]; t = 0.0; f = lambda x, y, z: [p + z * r for p, r in zip(x, y)]
    for T in times:
        while t < T:
            a1, c = acc(q, m); h = min(C * min(1.0, c ** 1.5), T - t); v2 = f(v, a1, h / 2); a2, _ = acc(f(q, v, h / 2), m); v3 = f(v, a2, h / 2); a3, _ = acc(f(q, v2, h / 2), m); v4 = f(v, a3, h); a4, _ = acc(f(q, v3, h), m)
            q = [x + h / 6 * (a + 2 * b + 2 * c_ + d) for x, a, b, c_, d in zip(q, v, v2, v3, v4)]; v = [x + h / 6 * (a + 2 * b + 2 * c_ + d) for x, a, b, c_, d in zip(v, a1, a2, a3, a4)]; t += h
        yield T, q, v


def elements(q, v, m):
    k = min(range(3), key=lambda k: math.dist(*[q[3 * i:3 * i + 3] for i in range(3) if i != k])); i, j = [x for x in range(3) if x != k]; M = m[i] + m[j]
    r = [q[3 * j + c] - q[3 * i + c] for c in range(3)]; w = [v[3 * j + c] - v[3 * i + c] for c in range(3)]; X = [q[3 * k + c] - (q[3 * i + c] + q[3 * j + c]) / 2 for c in range(3)]; V = [v[3 * k + c] - (v[3 * i + c] + v[3 * j + c]) / 2 for c in range(3)]
    E = sum(x * x for x in w) / 2 - M / math.hypot(*r); L = r[0] * w[1] - r[1] * w[0]; e2 = 1 + 2 * E * L * L / M ** 2 if M else float("inf"); D = math.hypot(*X); return {"e": math.sqrt(max(0, e2)), "L": L, "E": E, "D": D, "out": sum(a * b for a, b in zip(X, V)) / D, "r": math.hypot(*r), "leaves": k}


if __name__ == "__main__":
    T0 = float(F(A["t_read"])); grid = [T0 + 0.05 * i for i in range(int((60 - T0) / 0.05))]
    for name, m, k, G in (("as claimed", [1.0] * 3, {}, grid), ("no gravity", [0.0] * 3, {}, [T0]), ("masses halved", [0.5] * 3, {}, [T0]), ("writer half a turn late", [1.0] * 3, {"back": F(145583, 65536)}, [T0, 20.0])):
        print(name)
        for h in range(4):
            R = [(t, elements(q, v, m)) for t, q, v in orbit(start(A, h, **k), m, G)]; x = [z for _, z in R]
            print("   old %d new %d xor %d  e %.4f to %.4f  |L_z| %.4f to %.4f  E %.4f to %.4f  D %.2f to %.2f  at t = 107/8: r %.3f leaves %d" % (h & 1, h >> 1, (h ^ h >> 1) & 1, min(z["e"] for z in x), max(z["e"] for z in x), min(abs(z["L"]) for z in x), max(abs(z["L"]) for z in x), min(z["E"] for z in x), max(z["E"] for z in x), x[0]["D"], x[-1]["D"], x[0]["r"], x[0]["leaves"]))
