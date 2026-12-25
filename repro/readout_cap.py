#!/usr/bin/env python3
# Copyright (c) 2026 Keven Crick
# SPDX-License-Identifier: Apache-2.0
"""Interval proof: the orbit of the pair left by the write of grav-autonomous-write-r1 shows old XOR new, at every time t >= 107/8.

For each history h = old + 2 new and every start within 2^-bits in 18 coordinates, for ALL t >= 107/8:
  - the two closest bodies stay the same two and stay bound, the third body leaves for ever;
  - eccentricity e > 77/200 if old XOR new = 1, and e < 77/200 if it is 0;
  - |L_z| < 247/200 if old XOR new = 1, and |L_z| > 247/200 if it is 0;
  - the sign of L_z shows the new bit.
e and L_z are the osculating elements of the closest two bodies. They do not use labels or the phase. The enclosures come from
write_cap.py and nbody_cap.py of the sealed package; LEMMA.md bounds the drift after them. If old XOR new = 1 the lemma covers all times from 107/8
on. If it is 0 it covers 107/8 to 59/4, and with a second enclosure all times from 59/4 on. Everything here is exact rational
arithmetic with outward rounding.      mode=histories h=<list> bits=<b>     mode=controls bits=<b>"""
import hashlib, json, platform, sys, time
from fractions import Fraction as F
from math import isqrt
from pathlib import Path

sys.dont_write_bytecode = True
a = dict(x.split("=", 1) for x in sys.argv[1:]); src = Path(a.get("inputs", "inputs")); sys.path.insert(0, str(src))
import write_cap as wc

nc, A = wc.nc, wc.A; wc.ETA = "0"                              # enclosures at the stop itself; the lemma covers the time after it
T1, T2 = F(A["t_read"]), F(59, 4); E_CUT, L_CUT = F(77, 200), F(247, 200); Q = 1 << 60
TRUTH = lambda h: (h ^ h >> 1) & 1
need = nc.need
lo, hi = (lambda x: F(x[0] - x[1], nc.S)), (lambda x: F(x[0] + x[1], nc.S))
down, up = (lambda x: F(x.numerator * Q // x.denominator, Q)), (lambda x: F(-(-x.numerator * Q // x.denominator), Q))


def sq_lo(x):
    need(x >= 0, "negative_square_root"); return F(isqrt(x.numerator * Q * Q // x.denominator), Q)


def sq_hi(x):
    return sq_lo(x) + F(2, Q)


def elements(rec, mass):
    """rational bounds of the elements of the closest two bodies at the stop"""
    c = rec["c"]; k = min(range(3), key=lambda q: sum((c[3 * i + n] - c[3 * j + n]) ** 2 for n in range(3) for i, j in [[x for x in range(3) if x != q]])); i, j = [x for x in range(3) if x != k]; need(len(set(mass)) == 1, "unequal_masses")
    M = F(mass[i] + mass[j], 1 << nc.MS); r = [wc.form(rec, {3 * j + q: 1, 3 * i + q: -1}) for q in range(3)]; v = [wc.form(rec, {9 + 3 * j + q: 1, 9 + 3 * i + q: -1}) for q in range(3)]
    X = [wc.form(rec, {3 * k + q: 1, 3 * i + q: F(-1, 2), 3 * j + q: F(-1, 2)}) for q in range(3)]; V = [wc.form(rec, {9 + 3 * k + q: 1, 9 + 3 * i + q: F(-1, 2), 9 + 3 * j + q: F(-1, 2)}) for q in range(3)]
    L = [nc.bsub(nc.bmul(r[(q + 1) % 3], v[(q + 2) % 3]), nc.bmul(r[(q + 2) % 3], v[(q + 1) % 3])) for q in range(3)]; r2, X2, v2, L2, U = wc.dot(r, r), wc.dot(X, X), wc.dot(v, v), wc.dot(L, L), wc.dot(X, V); need(lo(r2) > 0 and lo(X2) > 0, "bodies_may_collide")
    E = (down(lo(v2) / 2 - M / sq_lo(lo(r2))), up(hi(v2) / 2 - M / sq_hi(hi(r2)))); need(E[1] < 0, "pair_not_bound"); need(lo(X2) > 16 * hi(r2), "third_body_not_far"); Lz = (lo(L[2]), hi(L[2])); need(Lz[0] * Lz[1] > 0, "sense_not_separated")
    D = (sq_lo(lo(X2)), sq_hi(hi(X2))); return {"free": k, "E": E, "Labs": (sq_lo(max(F(0), lo(L2))), sq_hi(hi(L2))), "Lz": tuple(sorted((abs(Lz[0]), abs(Lz[1])))), "clockwise": int(Lz[1] < 0), "D": D, "speed": lo(U) / D[1] if lo(U) > 0 else lo(U) / D[0]}


def ecc2(E, L):
    """range of 1 + E L^2 / 2 for E in [E0, E1] < 0 and L in [L0, L1] > 0"""
    return 1 + E[0] * L[1] ** 2 / 2, 1 + E[1] * L[0] ** 2 / 2


def separate(e2, Lz, bit, cut_e, cut_l, wrong, wide):
    need(not (e2[1] < cut_e ** 2 if bit else e2[0] > cut_e ** 2), wrong + ":e"); need(not (Lz[0] > cut_l if bit else Lz[1] < cut_l), wrong + ":L")
    need(e2[0] > cut_e ** 2 if bit else e2[1] < cut_e ** 2, wide + ":e"); need(Lz[1] < cut_l if bit else Lz[0] > cut_l, wide + ":L")


def drift(o, H):
    """LEMMA.md: bounds (dE, dL) of the change of E and of the vector L on [T, T + H]; H None: for ever"""
    E1, L1, D1, s1 = o["E"][1], o["Labs"][0], o["D"][0], o["speed"]; need(s1 > 0, "third_body_not_leaving"); need(E1 < 0 and L1 > 0 and D1 > 0 and (H is None or H >= 0), "lemma_not_applicable"); eta, l = -E1 * F(15, 16), L1 * F(15, 16)

    def J(eta, l):
        R = 2 / eta; b = D1 - R / 2; need(b > 0, "lemma_not_applicable"); w = s1 * s1 / 2 - 3 / b; need(w > 0, "lemma_not_applicable"); s = sq_lo(2 * w); need(s > 0, "lemma_not_applicable"); return R, up(R / s * (1 / b ** 2 - (1 / (b + s * H) ** 2 if H is not None else 0)))
    for _ in range(12):                                         # any eta and l may be tried; the strict inequalities below decide
        R, j = J(eta, l); eta, l = down(-E1 - 4 * j / l - F(1, 1 << 20)), down(L1 - R * j - F(1, 1 << 20)); need(eta > 0 and l > 0, "lemma_not_applicable")
    R, j = J(eta, l); dE, dL = up(4 * j / l), up(R * j); need(E1 + dE < -eta and L1 - dL > l, "lemma_not_applicable"); need(D1 > 4 * R, "third_body_not_far")
    return dE, dL


def later(o, H, scale=1):
    dE, dL = (x * scale for x in drift(o, H)); E, L, Lz = o["E"], o["Labs"], o["Lz"]; W = (E[0] - dE, E[1] + dE), (L[0] - dL, L[1] + dL), (Lz[0] - dL, Lz[1] + dL); need(W[0][1] < 0 and W[1][0] > 0 and W[2][0] > 0, "drift_too_large"); return W


def history(h, b, bit=None, mass=wc.ONE, cut_e=E_CUT, cut_l=L_CUT, t1=T1, t2=T2, **k):
    """t2 None: one enclosure, the lemma for ever"""
    bit = TRUTH(h) if bit is None else bit; out = []; rec = nc.flow_box(wc.setup.start(A, h, **k), mass, nc.S >> b if b is not None else 0, [wc.tk(t) for t in (t1, t2) if t is not None], theta=wc.THETA, damage=wc.guard, progress=wc.progress)
    for r, H in zip(rec, (t2 - t1, None) if t2 is not None else (None,)):
        o = elements(r, mass); need(list(mass) == wc.ONE, "lemma_needs_unit_masses"); separate(ecc2(o["E"], o["Labs"]), o["Lz"], bit, cut_e, cut_l, "xor_wrong", "readout_not_separated"); need(o["clockwise"] == h >> 1, "sense_wrong"); need(not out or o["free"] == out[0][0]["free"], "another_body_free")
        W = later(o, H); e2 = ecc2(W[0], W[1]); separate(e2, W[2], bit, cut_e, cut_l, "xor_wrong_later", "drift_too_large"); out.append((o, W, e2))
    return out


def show(out):
    f = lambda x: [round(float(y), 5) for y in x]; s = lambda x: [round(float(max(y, 0)) ** .5, 5) for y in x]
    return {n: {"free_body": o["free"], "clockwise": o["clockwise"], "e_at_start": s(ecc2(o["E"], o["Labs"])), "e_whole_time": s(e2), "Lz_at_start": f(o["Lz"]), "Lz_whole_time": f(W[2]), "E_whole_time": f(W[0]), "D_at_start": f(o["D"])} for n, (o, W, e2) in zip(("from 107/8 to 59/4", "from 59/4 on") if len(out) == 2 else ("from 107/8 on",), out)}


def bound_holds(scale):
    """the change of E and |L| between the two stops, computed for the centre start, respects the bound of the lemma times scale. For scale 1 the
    largest change that the enclosures allow has to respect it, for the control the smallest one has to exceed it"""
    m = 0
    for h in (0, 1):
        r = nc.flow_box(wc.setup.start(A, h), wc.ONE, 0, [wc.tk(T1), wc.tk(T2)], theta=wc.THETA, damage=wc.guard); o, p = (elements(x, wc.ONE) for x in r); dE, dL = (x * scale for x in drift(o, T2 - T1))
        for q, d in (("E", dE), ("Labs", dL)):
            least = max(F(0), p[q][0] - o[q][1], o[q][0] - p[q][1]); most = max(p[q][1] - o[q][0], o[q][1] - p[q][0]); need(least <= d, "drift_exceeds_the_bound"); need(scale != 1 or most <= d, "calibration_not_decided"); m = max(m, float(most / d))
    return round(m, 5)


def controls(b):
    """the controls that fail at the reading time itself use the enclosure at 107/8 only"""
    c = {}; no = lambda S, cfg=A: wc.no_controller(cfg, S); S = {q: wc.setup.start(A, q) for q in range(4)}; T = {q: list(s) for q, s in S.items()}; T[1][6] += F(1, 1 << 20)

    def ctl(n, f, w):
        c[n] = wc.reject(f, w); print(n, c[n], round(time.monotonic() - wc.T0, 1), flush=True)
    rep = {"observed_share_of_the_drift_bound": bound_holds(1)}; print(rep, flush=True)
    ctl("drift_bound_100_times_smaller", lambda: bound_holds(F(1, 100)), "drift_exceeds_the_bound"); ctl("xnor_claimed", lambda: history(0, b, t2=None, bit=1), "xor_wrong:e"); ctl("eccentricity_shows_the_old_bit", lambda: history(3, b, t2=None, bit=1), "xor_wrong:e"); ctl("eccentricity_shows_the_new_bit", lambda: history(1, b, t2=None, bit=0), "xor_wrong:e")
    ctl("eccentricity_cut_too_low", lambda: history(0, b, t2=None, cut_e=F(1, 4)), "xor_wrong:e"); ctl("eccentricity_cut_too_high", lambda: history(1, b, t2=None, cut_e=F(11, 20)), "xor_wrong:e"); ctl("momentum_cut_too_high", lambda: history(0, b, t2=None, cut_l=F(27, 20)), "xor_wrong:L"); ctl("momentum_cut_too_low", lambda: history(1, b, t2=None, cut_l=F(11, 10)), "xor_wrong:L")
    ctl("gravity_off", lambda: history(0, b, t2=None, mass=[0] * 3), "pair_not_bound"); ctl("masses_halved", lambda: history(1, b, t2=None, mass=[1 << nc.MS - 1] * 3), "pair_not_bound"); ctl("writer_half_a_turn_late", lambda: history(1, b, t2=None, back=F(145583, 65536)), "xor_wrong:e"); ctl("read_before_the_encounter", lambda: history(1, b, t1=F(1, 2), t2=F(1)), "xor_wrong:e"); ctl("lemma_while_the_third_body_comes_in", lambda: history(0, b, t1=F(1, 2), t2=F(1)), "third_body_not_leaving")
    ctl("writer_retuned_to_the_old_bit", lambda: no(T), "ports:bit 0 acts differently"); ctl("kick_added_to_the_setup", lambda: no(S, {**A, "kick": ["5", "1/2"]}), "setup_has_other_entries")
    return c, rep


def main():
    res = {"isa": platform.machine(), "mode": a["mode"], "arguments": {k: v for k, v in a.items() if k in ("h", "bits", "theta")}, "write_sha256": hashlib.sha256((src / "write.json").read_bytes()).hexdigest()}; ok = False; b = int(a["bits"])
    try:
        wc.no_controller(A, {h: wc.setup.start(A, h) for h in range(4)})
        if a["mode"] == "controls":
            c, rep = controls(b); res.update(controls=c, calibration=rep, controls_rejected=[sum(v["rejected"] for v in c.values()), len(c)]); ok = len(c) == 15 and all(v["rejected"] for v in c.values()); dg = [[k, v] for k, v in sorted(c.items())]
        else:
            need(a["mode"] == "histories", "bad_arguments"); res["ball_log2"] = -b; res["histories"] = {}; dg = []; bad = 0
            for h in map(int, a["h"].split(",")):
                wc.LOG.clear()
                try:
                    o = history(h, b, t2=None if TRUTH(h) else T2); r = show(o); dg.append([h, [[str(x) for x in (*W[0], *W[1], *W[2], *e2)] for _, W, e2 in o]]); r["old_xor_new"] = TRUTH(h)
                except nc.CertError as e:
                    r = {"refused": str(e)}; bad += 1; dg.append([h, str(e)])
                r["growth"] = wc.LOG[-1:]; res["histories"][str(h)] = r; print(h, r, round(time.monotonic() - wc.T0, 1), flush=True)
            ok = not bad and len(dg) > 0
        res["cross_isa_digest"] = hashlib.sha256(json.dumps(dg).encode()).hexdigest()
    except (nc.CertError, wc.Budget) as e:
        res["error"] = str(e)
    res.update(wall_s=round(time.monotonic() - wc.T0, 1), status="COMPLETE", complete=ok, verdict="PASS" if ok else "FAIL"); Path(a.get("out", "result.json")).write_text(json.dumps(res) + "\n"); print(json.dumps(res)[:1500])
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
