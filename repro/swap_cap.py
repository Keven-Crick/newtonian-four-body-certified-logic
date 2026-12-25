#!/usr/bin/env python3
# Copyright (c) 2026 Keven Crick
# SPDX-License-Identifier: Apache-2.0
"""Interval proof: a pair and a flying body exchange their bits, (old, new) -> (new, old), with the same encoding before and after.

Three masses 1, G = 1, no kicks. Pair bit: 0 if L_z of the relative motion is positive, 1 if negative. Flying bit: 0 if M_z, the angular momentum of the
flying body about the centre of the pair, is positive, 1 if negative. h = old + 2 new. Proved for each h and every start within 2^-bits in 18
coordinates:
  at t = 0:            the pair has bit old, the flying body has bit new and is coming in;
  at every t >= 14:    the closest two bodies stay the same and stay bound, the third leaves for ever, the pair has bit new and the third body has bit old;
  no two bodies ever collide.
The enclosure comes from write_cap.py and nbody_cap.py, the step to all later times from LEMMA.md. The total angular momentum L/2 + 2 M/3 (about the
common centre of mass) is conserved, so the change of M, that of the free body, is -3/4 times the change of L.
mode=cases h=<list> bits=<b>     mode=controls bits=<b> part=<1|2>"""
import hashlib, json, platform, sys, time
from fractions import Fraction as F
from pathlib import Path

sys.dont_write_bytecode = True
a = dict(x.split("=", 1) for x in sys.argv[1:]); src = Path(a.get("inputs", "inputs")); sys.path.insert(0, str(src))
import readout_cap as rc

wc, nc, A = rc.wc, rc.nc, rc.A; need, lo, hi = rc.need, rc.lo, rc.hi


def free_body(rec, k):
    """angular momentum of body k about the centre of the two others, and X.V"""
    i, j = [x for x in range(3) if x != k]; w = lambda o: [wc.form(rec, {o + 3 * k + q: 1, o + 3 * i + q: F(-1, 2), o + 3 * j + q: F(-1, 2)}) for q in range(3)]; X, V = w(0), w(9); return nc.bsub(nc.bmul(X[0], V[1]), nc.bmul(X[1], V[0])), wc.dot(X, V)


def drift_for_ever(o):
    """LEMMA.md for an infinite time span: bounds of the change of E and of the vector L of the pair. As drift() in readout_cap.py, but the last condition is
    the one this statement needs: the closest two bodies stay the same. |r| <= R and the third body is at least D1 - R/2 away from each of them, and D grows"""
    E1, L1, D1, s1 = o["E"][1], o["Labs"][0], o["D"][0], o["speed"]; need(s1 > 0, "third_body_not_leaving"); need(E1 < 0 and L1 > 0 and D1 > 0, "lemma_not_applicable"); eta, l = -E1 * F(15, 16), L1 * F(15, 16)

    def J(eta):
        R = 2 / eta; c = D1 - R / 2; need(c > 0, "lemma_not_applicable"); w = s1 * s1 / 2 - 3 / c; need(w > 0, "lemma_not_applicable"); s = rc.sq_lo(2 * w); need(s > 0, "lemma_not_applicable"); return R, rc.up(R / s / c ** 2)
    for _ in range(12):
        R, j = J(eta); eta, l = rc.down(-E1 - 4 * j / l - F(1, 1 << 20)), rc.down(L1 - R * j - F(1, 1 << 20)); need(eta > 0 and l > 0, "lemma_not_applicable")
    R, j = J(eta); dE, dL = rc.up(4 * j / l), rc.up(R * j); need(E1 + dE < -eta and L1 - dL > l, "lemma_not_applicable"); need(D1 - R / 2 > R, "another_pair_may_get_closer"); return dE, dL


def bit(x, name, want):
    """0 if the interval is positive, 1 if negative"""
    need(x[0] * x[1] > 0, name + "_not_separated"); need(int(x[1] < 0) == want, name + "_wrong")


def before(rec, old, new):
    d = rec["rel"][0]; L = nc.bsub(nc.bmul(d[0], d[4]), nc.bmul(d[1], d[3])); M, U = free_body(rec, 2); bit((lo(L), hi(L)), "pair_bit_before", old); bit((lo(M), hi(M)), "flying_bit_before", new); need(hi(U) < 0, "flying_body_not_coming_in"); return [float(lo(M)), float(hi(M))]


def after(rec, mass, pair, free):
    """the bits at the stop, then at all later times"""
    o = rc.elements(rec, mass); need(list(mass) == wc.ONE, "lemma_needs_unit_masses"); s = -1 if o["clockwise"] else 1; L = (o["Lz"][0], o["Lz"][1]) if s > 0 else (-o["Lz"][1], -o["Lz"][0]); m, _ = free_body(rec, o["free"]); M = (lo(m), hi(m))
    bit(L, "pair_bit", pair); bit(M, "free_bit", free); dE, dL = drift_for_ever(o); W = (o["E"][0] - dE, o["E"][1] + dE); need(W[1] < 0, "drift_too_large"); L2, M2 = (L[0] - dL, L[1] + dL), (M[0] - dL * F(3, 4), M[1] + dL * F(3, 4)); bit(L2, "pair_bit_later", pair); bit(M2, "free_bit_later", free)
    return {"free_body": o["free"], "L_pair": L, "L_free": M, "E": o["E"], "D": o["D"], "L_pair_for_ever": L2, "L_free_for_ever": M2, "E_for_ever": W}


def case(h, b, mass=wc.ONE, pair=None, free=None, t=None, **k):
    old, new = h & 1, h >> 1; r0, r1 = nc.flow_box(wc.setup.start(A, h, **k), mass, nc.S >> b if b is not None else 0, [0, wc.tk(t or A["t_read"])], theta=wc.THETA, damage=wc.guard, progress=wc.progress); m = before(r0, old, new)
    return {"L_flying_before": m, **after(r1, mass, new if pair is None else pair, old if free is None else free)}


def conserved(b):
    """L/2 + 2 M/3 is the same before and after, within the enclosures of a single run"""
    w = 0
    for h in (0, 1):
        r0, r1 = nc.flow_box(wc.setup.start(A, h), wc.ONE, 0, [0, wc.tk(A["t_read"])], theta=wc.THETA, damage=wc.guard); v = []
        for r, k in ((r0, 2), (r1, rc.elements(r1, wc.ONE)["free"])):
            i, j = [x for x in range(3) if x != k]; q = [wc.form(r, {3 * j + n: 1, 3 * i + n: -1}) for n in range(2)]; p = [wc.form(r, {9 + 3 * j + n: 1, 9 + 3 * i + n: -1}) for n in range(2)]; L = nc.bsub(nc.bmul(q[0], p[1]), nc.bmul(q[1], p[0])); M = free_body(r, k)[0]; v.append((lo(L) / 2 + 2 * lo(M) / 3, hi(L) / 2 + 2 * hi(M) / 3))
        need(v[0][0] <= v[1][1] and v[1][0] <= v[0][1], "angular_momentum_not_conserved"); w = max(w, float(v[1][1] - v[1][0]))
    return w


def controls(b, part):
    if part == 1:                                              # the prover, nine controls of write_cap.py on the starts of this package
        c, rep = wc.controls(b, 1); rep["width_of_the_conserved_angular_momentum"] = conserved(b); return c, rep
    c = {}

    def ctl(n, f, w):
        c[n] = wc.reject(f, w); print(n, c[n], round(time.monotonic() - wc.T0, 1), flush=True)
    ctl("nothing_is_exchanged", lambda: case(1, b, pair=1, free=0), "pair_bit_wrong"); ctl("only_a_copy", lambda: case(1, b, free=0), "free_bit_wrong"); ctl("free_body_shows_xor", lambda: case(3, b, free=0), "free_bit_wrong"); ctl("free_body_shows_not_old", lambda: case(0, b, free=1), "free_bit_wrong")
    ctl("gravity_off", lambda: case(1, b, mass=[0] * 3), "pair_not_bound"); ctl("masses_halved", lambda: case(1, b, mass=[1 << nc.MS - 1] * 3), "pair_not_bound"); ctl("flying_body_50_later", lambda: case(1, b, back=50), "pair_bit_wrong"); ctl("only_the_side_mirrored", lambda: case(2, b, side_only=True), "pair_bit_wrong"); ctl("read_before_the_encounter", lambda: case(1, b, t="1"), "pair_bit_wrong"); ctl("lemma_while_the_body_comes_in", lambda: case(0, b, t="1/2"), "third_body_not_leaving")
    ctl("bits_before_are_exchanged", lambda: before(nc.flow_box(wc.setup.start(A, 1), wc.ONE, nc.S >> b, [0], theta=wc.THETA)[0], 0, 1), "pair_bit_before_wrong")
    return c, {}


def show(r):
    return {k: (v if not isinstance(v, tuple) else [round(float(x), 5) for x in v]) for k, v in r.items()}


def main():
    res = {"isa": platform.machine(), "mode": a["mode"], "arguments": {k: v for k, v in a.items() if k in ("h", "bits", "part", "theta")}, "setup_sha256": hashlib.sha256((src / "write.json").read_bytes()).hexdigest()}; ok = False; b = int(a["bits"])
    try:
        wc.no_controller(A, {h: wc.setup.start(A, h) for h in range(4)}); res["independent_ports_and_no_controller"] = True
        if a["mode"] == "controls":
            part = int(a["part"]); need(part in (1, 2), "bad_arguments"); c, rep = controls(b, part); res.update(controls=c, calibration=rep, controls_rejected=[sum(v["rejected"] for v in c.values()), len(c)]); ok = len(c) == {1: 9, 2: 11}[part] and all(v["rejected"] for v in c.values()); dg = [[k, v] for k, v in sorted(c.items())]
        else:
            need(a["mode"] == "cases", "bad_arguments"); res["ball_log2"] = -b; res["cases"] = {}; dg = []; bad = 0
            for h in map(int, a["h"].split(",")):
                wc.LOG.clear()
                try:
                    r = case(h, b); dg.append([h, [str(x) for k, v in sorted(r.items()) if isinstance(v, tuple) for x in v]]); r = show(r)
                except nc.CertError as e:
                    r = {"refused": str(e)}; bad += 1; dg.append([h, str(e)])
                r["growth"] = wc.LOG[-2:]; res["cases"][str(h)] = r; print(h, r, round(time.monotonic() - wc.T0, 1), flush=True)
            ok = not bad and len(dg) > 0
        res["cross_isa_digest"] = hashlib.sha256(json.dumps(dg).encode()).hexdigest()
    except (nc.CertError, wc.Budget) as e:
        res["error"] = str(e)
    res.update(wall_s=round(time.monotonic() - wc.T0, 1), status="COMPLETE", complete=ok, verdict="PASS" if ok else "FAIL"); Path(a.get("out", "result.json")).write_text(json.dumps(res) + "\n"); print(json.dumps(res)[:1500])
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
