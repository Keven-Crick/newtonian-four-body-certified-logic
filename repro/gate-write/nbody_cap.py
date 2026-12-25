#!/usr/bin/env python3
# Copyright (c) 2026 Keven Crick
# SPDX-License-Identifier: Apache-2.0
"""Outward-rounded flow of a ball of starts of the Newtonian N-body problem (G = 1), integers over 2^128, standard library only.
Extension of the three-body prover of gp41-gates-cap-r2 to N bodies with dyadic masses and to exact velocity kicks."""
from fractions import Fraction
from math import isqrt, sqrt
from operator import mul, sub

B = 128
S = 1 << B
HALF = 1 << (B - 1)
HB = 24            # time steps and Cauchy radii are integers over 2^24
K = 20             # Taylor order
KEEP = 160         # error generators kept after a compression
N = 4              # bodies
PAIRS = tuple((i, j) for i in range(N) for j in range(i + 1, N))
NP = len(PAIRS)
N3, N6 = 3 * N, 6 * N
FREE = N6 - 6      # columns of the derivative: bodies 1 to N - 1
MS = 40            # masses are integers over 2^40


def mm(w, x):
    """mass (integer over 2^MS) times midpoint or radius"""
    return (w * x + (1 << (MS - 1))) >> MS


class CertError(ArithmeticError):
    pass


def need(ok, msg):
    if not ok:
        raise CertError(msg)


def fx(q):
    """Exact-or-outward ball of a rational."""
    q = Fraction(q)
    m = (q.numerator * S) // q.denominator
    return (m, 0 if m * q.denominator == q.numerator * S else 1)


def bmul(x, y):
    return ((x[0] * y[0] + HALF) >> B, ((abs(x[0]) * y[1] + abs(y[0]) * x[1] + x[1] * y[1]) >> B) + 2)


def badd(x, y):
    return (x[0] + y[0], x[1] + y[1])


def bsub(x, y):
    return (x[0] - y[0], x[1] + y[1])


def binv(x):
    lo, hi = x[0] - x[1], x[0] + x[1]
    need(lo > 0, "division_by_ball_touching_zero")
    a, b = (S * S) // hi, (S * S) // lo + 1
    return ((a + b) >> 1, ((b - a + 1) >> 1) + 1)


def bsqrt(x):
    lo, hi = x[0] - x[1], x[0] + x[1]
    need(lo > 0, "square_root_of_ball_touching_zero")
    a, b = isqrt(lo << B), isqrt(hi << B) + 1
    return ((a + b) >> 1, ((b - a + 1) >> 1) + 1)


def lo(x):
    return x[0] - x[1]


def hi(x):
    return x[0] + x[1]


def flt(n):
    """Integer over 2^128 as a float, for reports and step guesses only."""
    return float(Fraction(n, S))


class Ser:
    """Taylor coefficients (in units of the step) as balls: m midpoint, r radius, n = |m|, a = |m| + r."""
    __slots__ = ("m", "r", "n", "a")

    def __init__(self):
        self.m, self.r, self.n, self.a = [], [], [], []

    def put(self, m, r):
        self.m.append(m)
        self.r.append(r)
        q = abs(m)
        self.n.append(q)
        self.a.append(q + r)


def conv(x, y, n):
    """Coefficient n of x*y at scale 2^(2B), as (midpoint, radius)."""
    return (sum(map(mul, x.m, y.m[n::-1])),
            sum(map(mul, x.a, y.r[n::-1])) + sum(map(mul, x.r, y.n[n::-1])))


def rnd(m2, r2):
    return (m2 + HALF) >> B, (r2 >> B) + 2


def scale(m, r, num, den):
    """Ball times num/den, num >= 0, den > 0."""
    return (m * num + (den >> 1)) // den, (r * num) // den + 2


def force(d, s, c, is0, n, extra=()):
    """Extend s = d.d and c = s^(-3/2) (and, for each (series, w) in extra, s^(-w/2)) to order n; return the pair force c d."""
    m2 = r2 = 0
    for k in range(3):
        x = conv(d[k], d[k], n)
        m2 += x[0]
        r2 += x[1]
    s.put(*rnd(m2, r2))
    if n == 0:
        s0 = (s.m[0], s.r[0])
        need(s0[0] > s0[1], "bodies_may_collide")
        is0.append(binv(s0))
        c.put(*bmul(bsqrt(s0), bmul(is0[0], is0[0])))
        for ser, _w in extra:
            ser.put(*bmul((c.m[0], c.r[0]), is0[0]))
    else:
        for ser, w in ((c, 3), *extra):
            # n s0 y_n = -sum_{j>=1} ((n-j) + w j/2) s_j y_{n-j}
            wt = [2 * (n - jj) + w * jj for jj in range(1, n + 1)]
            ym, yr, yn = ser.m[n - 1::-1], ser.r[n - 1::-1], ser.n[n - 1::-1]
            m2 = -sum(map(mul, wt, map(mul, s.m[1:], ym)))
            r2 = sum(map(mul, wt, map(mul, s.a[1:], yr))) + sum(map(mul, wt, map(mul, s.r[1:], yn)))
            y = bmul(rnd(m2, r2), is0[0])
            ser.put(*scale(y[0], y[1], 1, 2 * n))
    return [rnd(*conv(c, d[k], n)) for k in range(3)]


def jet(state, coup, H):
    """Taylor coefficients (positions, velocities) of the flow from 6N balls, step H/2^HB.

    coup[i] is the mass of body i over 2^MS."""
    q = [[Ser() for _ in range(3)] for _ in range(N)]
    v = [[Ser() for _ in range(3)] for _ in range(N)]
    for i in range(N):
        for k in range(3):
            q[i][k].put(*state[3 * i + k])
            v[i][k].put(*state[N3 + 3 * i + k])
    d = [[Ser() for _ in range(3)] for _ in PAIRS]
    s, c, is0 = [Ser() for _ in PAIRS], [Ser() for _ in PAIRS], [[] for _ in PAIRS]
    for n in range(K + 1):
        am = [[0] * 3 for _ in range(N)]
        ar = [[0] * 3 for _ in range(N)]
        for p, (i, j) in enumerate(PAIRS):
            for k in range(3):
                d[p][k].put(q[j][k].m[n] - q[i][k].m[n], q[j][k].r[n] + q[i][k].r[n])
            for k, (fm, fr) in enumerate(force(d[p], s[p], c[p], is0[p], n)):
                am[i][k] += mm(coup[j], fm)
                am[j][k] -= mm(coup[i], fm)
                ar[i][k] += mm(coup[j], fr) + 2
                ar[j][k] += mm(coup[i], fr) + 2
        for i in range(N):
            for k in range(3):
                q[i][k].put(*scale(v[i][k].m[n], v[i][k].r[n], H, (n + 1) << HB))
                v[i][k].put(*scale(am[i][k], ar[i][k], H, (n + 1) << HB))
    return q, v


def jet_derivative(rel, coup, H):
    """Taylor coefficients of the derivative of the flow, over a whole box, with respect to the positions and velocities of
    bodies 1 to N - 1 (body 0 follows from translation invariance).

    The force derivative depends only on the separations, so the box is given by its pair separations and pair velocities rel[p]."""
    d = [[Ser() for _ in range(3)] for _ in PAIRS]
    w = [[Ser() for _ in range(3)] for _ in PAIRS]
    for p in range(NP):
        for k in range(3):
            d[p][k].put(*rel[p][k])
            w[p][k].put(*rel[p][3 + k])
    s, c, e5, is0 = [Ser() for _ in PAIRS], [Ser() for _ in PAIRS], [Ser() for _ in PAIRS], [[] for _ in PAIRS]
    dd = [[[None] * 3 for _ in range(3)] for _ in PAIRS]
    hs = [[[None] * 3 for _ in range(3)] for _ in PAIRS]
    for p in range(NP):
        for k in range(3):
            for l in range(k, 3):
                hs[p][k][l] = hs[p][l][k] = Ser()
                dd[p][k][l] = dd[p][l][k] = Ser()
    dq = [[[Ser() for _ in range(3)] for _ in range(N)] for _ in range(FREE)]
    dv = [[[Ser() for _ in range(3)] for _ in range(N)] for _ in range(FREE)]
    dD = [[[Ser() for _ in range(3)] for _ in PAIRS] for _ in range(FREE)]
    for col in range(FREE):
        for i in range(N):
            for k in range(3):
                dq[col][i][k].put(S if col == 3 * (i - 1) + k and i else 0, 0)
                dv[col][i][k].put(S if col == FREE // 2 + 3 * (i - 1) + k and i else 0, 0)
    for n in range(K + 1):
        f = [force(d[p], s[p], c[p], is0[p], n, ((e5[p], 5),)) for p in range(NP)]
        am_, ar_ = [[0] * 3 for _ in range(N)], [[0] * 3 for _ in range(N)]
        for p, (i, j) in enumerate(PAIRS):
            for k in range(3):
                fm, fr = f[p][k]
                am_[i][k] += mm(coup[j], fm)
                am_[j][k] -= mm(coup[i], fm)
                ar_[i][k] += mm(coup[j], fr) + 2
                ar_[j][k] += mm(coup[i], fr) + 2
        for p, (i, j) in enumerate(PAIRS):
            for k in range(3):
                am, ar = am_[j][k] - am_[i][k], ar_[j][k] + ar_[i][k]
                d[p][k].put(*scale(w[p][k].m[n], w[p][k].r[n], H, (n + 1) << HB))
                w[p][k].put(*scale(am, ar, H, (n + 1) << HB))
        for p in range(NP):
            for k in range(3):
                for l in range(k, 3):
                    dd[p][k][l].put(*rnd(*conv(d[p][k], d[p][l], n)))
                    hm, hr = rnd(*conv(e5[p], dd[p][k][l], n))
                    hm, hr = -3 * hm, 3 * hr
                    if k == l:
                        hm, hr = hm + c[p].m[n], hr + c[p].r[n]
                    hs[p][k][l].put(hm, hr)
        for col in range(FREE):
            bm = [[0] * 3 for _ in range(N)]
            br = [[0] * 3 for _ in range(N)]
            Q, V, DD = dq[col], dv[col], dD[col]
            for p, (i, j) in enumerate(PAIRS):
                for k in range(3):
                    DD[p][k].put(Q[j][k].m[n] - Q[i][k].m[n], Q[j][k].r[n] + Q[i][k].r[n])
                for k in range(3):
                    m2 = r2 = 0
                    for l in range(3):
                        x = conv(hs[p][k][l], DD[p][l], n)
                        m2 += x[0]
                        r2 += x[1]
                    fm, fr = rnd(m2, r2)
                    bm[i][k] += mm(coup[j], fm)
                    bm[j][k] -= mm(coup[i], fm)
                    br[i][k] += mm(coup[j], fr) + 2
                    br[j][k] += mm(coup[i], fr) + 2
            for i in range(N):
                for k in range(3):
                    Q[i][k].put(*scale(V[i][k].m[n], V[i][k].r[n], H, (n + 1) << HB))
                    V[i][k].put(*scale(bm[i][k], br[i][k], H, (n + 1) << HB))
    return dq, dv


def total(ser):
    return sum(ser.m[:K + 1]), sum(ser.r[:K + 1])


def up_exp(x):
    """Integer upper bound of exp(x) at scale 2^B for 0 <= x < 16: (1 - x/64)^-64."""
    need(0 <= x < 16 * S, "exponent_out_of_range")
    y = (S * S) // (S - x // 64 - 1) + 1
    for _ in range(6):
        y = (y * y >> B) + 1
    return y


def disc(state, rel, coup):
    """Complex time disc |t| <= R/2^HB on which every solution from the box exists; returns R and sup bounds.

    With |q_i(t) - q_i(0)| <= al (centre-of-mass frame), a pair at distance r0 obeys |d.d| >= r0^2 - 4 r0 al - 4 al^2 and
    |d| <= r0 + 2 al.  A bounds the acceleration under that assumption.
    If V R + A R^2/2 <= al, the solution cannot leave that region along any ray before |t| = R, so it continues analytically to the disc.
    Both force bounds decrease in r0 for r0 >= 6.4 al, so the smallest separation in the box, used here, covers the whole box.
    Velocities may be taken relative to their mean: a uniform motion changes no separation and no Taylor term of order two or more."""
    vc = []
    for k in range(3):
        m = r = 0
        for i in range(2):                                   # frame of the first two bodies, any constant velocity will do
            m += state[N3 + 3 * i + k][0]
        vc.append((m // 2, 0))
    V = 0
    for i in range(N):
        t = 0
        for k in range(3):
            w = bsub(state[N3 + 3 * i + k], vc[k])
            t += (abs(w[0]) + w[1]) ** 2
        V = max(V, isqrt(t) + 1)
    rl = []
    for p in range(NP):
        t = 0
        for k in range(3):
            w = rel[p][k]
            t += max(0, abs(w[0]) - w[1]) ** 2
        rl.append(isqrt(t))
    rm = min(rl)
    need(rm > S >> 10, "bodies_may_collide")
    best = None
    for f in (4, 5, 6, 7, 8, 9, 10):
        al = rm * f // 64
        fp, kp = [], []
        for r0 in rl:
            sl = (r0 * r0 - 4 * r0 * al - 4 * al * al) >> B
            dh = r0 + 2 * al + 1
            c3 = binv((sl, 0))
            c3 = hi(bmul(bmul(c3, c3), bsqrt((sl, 0))))          # sl^(-3/2)
            fp.append((dh * c3 >> B) + 1)
            kp.append(c3 + ((3 * dh * dh >> B) + 1) * hi(bmul((c3, 0), binv((sl, 0)))) // S + 2)
        A = L = 0
        for i in range(N):
            o = [(p, coup[PAIRS[p][0] + PAIRS[p][1] - i]) for p in range(NP) if i in PAIRS[p]]
            A = max(A, sum(mm(w, fp[p]) + 1 for p, w in o))
            L = max(L, sum(2 * mm(w, kp[p]) + 2 for p, w in o))
        fv, fa, fal = flt(V), flt(A), flt(al)
        g = (2 * fal) / (fv + sqrt(fv * fv + 2 * fa * fal)) if fv + fa > 0 else 1.0
        R = int(min(g, 4.0) * 0.999999 * (1 << HB))
        need(R > 64, "time_disc_too_small")
        ok = (V * R >> HB) + 1 + (A * R * R >> (2 * HB + 1)) + 1 <= al
        if ok and (best is None or R > best[0]):
            best = (R, al, A, L)
    need(best is not None, "no_time_disc")
    return best


def tails(H, dsc):
    """Bounds of the Taylor tails beyond order K of positions, velocities and of the derivative columns."""
    R, al, A, L = dsc
    need(3 * H < R, "step_exceeds_time_disc")
    f = Fraction(H, R) ** (K + 1) / (1 - Fraction(H, R))

    def cut(x):
        return int(x * f) + 1
    RS = R << (B - HB)
    sq = isqrt(L << B) + 1
    E = up_exp((RS * sq >> B) + 1)
    RE = (RS * E >> B) + 1
    LRE = (L * RE >> B) + 1
    return cut(al), cut((A * RS >> B) + 1), (cut(E), cut(RE), cut(LRE), cut(E))   # q, v, (dq/q0, dq/v0, dv/q0, dv/v0)


def matmul_mid(A, M):
    cols = list(zip(*M))
    return [[(sum(map(mul, row, c)) + HALF) >> B for c in cols] for row in A]


def absum(row):
    return sum(map(abs, row))


def hulls(c, Z):
    """Outer boxes of c + Z w, |w_j| <= 1: the state, and separately the pair separations and pair velocities."""
    box = [(m, absum(row)) for m, row in zip(c, Z)]
    rel = []
    for i, j in PAIRS:
        r = []
        for a, b in ((3 * i, 3 * j), (N3 + 3 * i, N3 + 3 * j)):
            for k in range(3):
                r.append((c[b + k] - c[a + k], sum(map(abs, map(sub, Z[b + k], Z[a + k])))))
        rel.append(r)
    return box, rel


def compress(Z, keep):
    """Replace the shortest generators beyond the first N6 by one box, so that at most keep of them remain."""
    cols = list(zip(*Z))
    rest = sorted(range(N6, len(cols)), key=lambda q: (sum(map(abs, cols[q])), q))
    drop = rest[:max(0, len(rest) - keep)]
    if not drop:
        return Z
    kept = set(range(len(cols))) - set(drop)
    rad = [sum(abs(row[q]) for q in drop) for row in Z]
    return [[x for q, x in enumerate(row) if q in kept] + [rad[r] if r == q else 0 for q in range(N6)] for r, row in enumerate(Z)]


def flow_box(x0, mass, delta, stops, kicks=(), theta=6, damage=None, progress=None):
    """Enclose x(t) for every start x0 + xi, |xi|_inf <= delta, at each stop (integers over 2^HB).

    kicks: (time, vector of 6N dyadic rationals) added to the state at that time, the same for every start of the ball.
    The set is c + Z w with |w_j| <= 1 and exact integers c, Z; the first 6N columns carry the initial ball, the others the
    accumulated error. By the mean value theorem a step maps the deviation y = Z w to J y with J in the enclosure of the
    derivative over the box, and J y = (common shift by y_0) + sum of J_i (y_i - y_0), so only relative deviations meet the
    uncertain part of J."""
    need(len(x0) == N6 and len(mass) == N and all(w >= 0 for w in mass) and delta >= 0, "bad_arguments")
    need(all(t >= 0 for t in list(stops) + [t for t, _ in kicks]), "bad_arguments")
    c = [fx(z)[0] for z in x0]
    for z, m in zip(x0, c):
        need(Fraction(m, S) == Fraction(z), "start_not_dyadic")
    Z = [[delta if i == j else 0 for j in range(N6)] for i in range(N6)]
    t = nst = 0
    out = []
    kicks = dict(kicks)
    for T in sorted(set(stops) | set(kicks)):
        while t < T:
            box, rel = hulls(c, Z)
            dsc = disc(box, rel, mass)
            H = min(max(1, dsc[0] // theta), T - t)
            tq, tv, tm = tails(H, dsc)
            q, v = jet([(m, 0) for m in c], mass, H)
            cn, err = [], []
            for blk, tl in ((q, tq), (v, tv)):
                for i in range(N):
                    for k in range(3):
                        m, r = total(blk[i][k])
                        cn.append(m)
                        err.append(r + tl)
            dq, dv = jet_derivative(rel, mass, H)
            Jm = [[0] * N6 for _ in range(N6)]
            Jr = [[0] * FREE for _ in range(N6)]
            half = FREE // 2
            for col in range(FREE):
                full = col + 3 if col < half else col + 6
                for b, (blk, off) in enumerate(((dq, 0), (dv, N3))):
                    tl = tm[2 * b + (col >= half)]
                    for i in range(N):
                        for k in range(3):
                            m, r = total(blk[col][i][k])
                            Jm[off + 3 * i + k][full], Jr[off + 3 * i + k][col] = m, r + tl
            for i in range(N):
                for k in range(3):
                    for l in range(3):
                        un = S if k == l else 0
                        for off, a0, b0 in ((0, un, un * H >> HB), (N3, 0, un)):
                            row = Jm[off + 3 * i + k]
                            row[l] = a0 - sum(row[3 * b + l] for b in range(1, N))
                            row[N3 + l] = b0 - sum(row[N3 + 3 * b + l] for b in range(1, N))
            if damage:
                damage(nst, Jm)
            slack = len(Z[0]) + 1                            # rounding of each entry of Jm Z is below one unit
            rr = [rel[p][k][1] for p in range(N - 1) for k in range(3)] + [rel[p][3 + k][1] for p in range(N - 1) for k in range(3)]
            z = [err[i] + (sum(map(mul, Jr[i], rr)) >> B) + 1 + slack for i in range(N6)]
            Z = [row + [z[r] if r == q0 else 0 for q0 in range(N6)] for r, row in enumerate(matmul_mid(Jm, Z))]
            if len(Z[0]) > N6 + KEEP + N6 * 4:
                Z = compress(Z, KEEP)
            c = cn
            t += H
            nst += 1
            if progress:
                progress(t, nst, Z)
        if T in kicks:
            for i, z in enumerate(kicks[T]):
                e = fx(z)
                need(e[1] == 0, "kick_not_dyadic")
                c[i] += e[0]
        box, rel = hulls(c, Z)
        dsc = disc(box, rel, mass)
        if T in stops:
            out.append({"t": T, "kicks": list(kicks), "c": c[:], "Z": Z, "rad": [b[1] for b in box], "rel": rel, "steps": nst, "acc": dsc[2], "R": dsc[0]})
    return out


def reading(rec, row, eta):
    """Enclosure of an integer linear form in the state at every time within eta/2^HB of the stop, for the whole box."""
    m = sum(a * x for a, x in zip(row, rec["c"]))
    r = sum(abs(sum(a * rec["Z"][i][j] for i, a in enumerate(row) if a)) for j in range(len(rec["Z"][0]))) + 1
    need(0 <= eta < rec["R"], "window_exceeds_time_disc")
    need(all(abs(t - rec["t"]) > eta for t in rec["kicks"]), "kick_inside_the_window")
    sp = 0
    for i, a in enumerate(row):
        if a:
            need(i < N3, "readings_use_positions_only")
            sp += abs(a) * (abs(rec["c"][N3 + i]) + rec["rad"][N3 + i] + (rec["acc"] * eta >> HB) + 1)
    return m, r + (sp * eta >> HB) + 1
