#!/usr/bin/env python3
# Copyright (c) 2026 Keven Crick
# SPDX-License-Identifier: Apache-2.0
"""Interval proof: four equal Newtonian masses add two two-bit numbers in one uninterrupted motion.

a1a0 + b1b0 = c2 s1 s0. Each input bit is a velocity kick at time 0 on its own body. After that nothing acts but gravity between all four
bodies: no reset, no relay of the carry. At one time three differences of coordinates are compared with fixed thresholds.
mode=inputs h=<list> bits=<b>: the inputs h = a0 + 2 b0 + 4 a1 + 8 b1, every start within 2^-b in all 24 coordinates.   mode=controls bits=<b>"""
import hashlib, json, platform, sys, time
from fractions import Fraction as F
from pathlib import Path

sys.dont_write_bytecode = True
a = dict(x.split("=", 1) for x in sys.argv[1:]); src = Path(a.get("inputs", "inputs")); sys.path.insert(0, str(src))
import nbody_cap as nc
import ports

T0 = time.monotonic(); BUDGET = float(a.get("budget_s", "1700")); A = json.loads((src / "adder.json").read_text()); THETA = int(a.get("theta", "5"))
ONE = [1 << nc.MS] * 4; ETA = "1/1024"


def tk(t):
    """time as an integer over 2^HB; refused if it is not on that grid"""
    q = F(t) * (1 << nc.HB)
    nc.need(q.denominator == 1, "time_not_on_grid")
    return int(q)


class Budget(RuntimeError):
    pass


def guard(*_):
    if time.monotonic() - T0 > BUDGET:
        raise Budget("time budget")


def want(h, n):
    s = (h & 1) + 2 * (h >> 2 & 1) + (h >> 1 & 1) + 2 * (h >> 3 & 1); return s >> ("s0", "s1", "c2").index(n) & 1


def start(h, off=(), shift=None, relabel=None):
    s = [F(x) for x in A["start"]]
    for i in range(4):
        if h >> i & 1 and i not in off:
            s[nc.N3 + 3 * i + 1] += F(A["kick"][i][0]); s[nc.N3 + 3 * i + 2] += F(A["kick"][i][1])
    if shift:
        s[shift[0]] += shift[1]
    return s


def read(rec, h, names=("s0", "s1", "c2"), thr=None, table=want):
    out = {}
    for n in names:
        r = A["readings"][n]; i, j = r["bodies"]; row = [0] * nc.N6; row[3 * i + r["axis"]] = 1; row[3 * j + r["axis"]] = -1; m, w = nc.reading(rec, row, tk(ETA)); th = nc.fx(F(thr[n]) if thr else F(r["threshold"])); d, w = m - th[0], w + th[1]; bit = int((d > 0) == (r["high_is_1"]))
        nc.need(abs(d) > w, "reading_not_separated:%s:%.3g<=%.3g" % (n, abs(nc.flt(d)), nc.flt(w))); nc.need(bit == table(h, n), "reading_wrong:%s:%d" % (n, h)); out[n] = {"bit": bit, "value": nc.flt(m), "radius": nc.flt(w), "margin": nc.flt(abs(d) - w), "exact": [m, w]}
    return out


def run(h, b, mass=ONE, t=None, theta=None, damage=guard, **k):
    nc.need(0 <= h < 16 and (b is None or 0 <= b <= nc.B), "bad_arguments")
    return nc.flow_box(start(h, **k), mass, nc.S >> b if b is not None else 0, [tk(t or A["t_read"])], theta=theta or THETA, damage=damage)[0]


def invariants(z0, z1):
    def f(z):
        e = (0, 0); L = [(0, 0)] * 3
        for i in range(4):
            for k in range(3):
                q = nc.bmul(z[12 + 3 * i + k], z[12 + 3 * i + k]); e = nc.badd(e, (q[0] // 2, q[1] // 2 + 1)); u, v = (k + 1) % 3, (k + 2) % 3
                L[k] = nc.badd(L[k], nc.bsub(nc.bmul(z[3 * i + u], z[12 + 3 * i + v]), nc.bmul(z[3 * i + v], z[12 + 3 * i + u])))
        for i, j in nc.PAIRS:
            s = (0, 0)
            for k in range(3):
                d = nc.bsub(z[3 * j + k], z[3 * i + k]); s = nc.badd(s, nc.bmul(d, d))
            e = nc.bsub(e, nc.binv(nc.bsqrt(s)))
        return [e] + L
    w = 0
    for n, p, q in zip(("energy", "Lx", "Ly", "Lz"), f(z0), f(z1)):
        nc.need(abs(p[0] - q[0]) <= p[1] + q[1], "invariant_changed:" + n); nc.need(q[1] < nc.S >> 16, "invariant_too_wide:" + n); w = max(w, nc.flt(q[1]))
    return w


def port_check(S):
    """every input changes only its own body, always by the same amount"""
    p = ports.ports(S)
    nc.need(isinstance(p, list), "ports:" + str(p))


def reject(fn, *w):
    try:
        fn()
    except nc.CertError as e:
        return {"rejected": str(e).startswith(w), "reason": str(e)[:140]}
    return {"rejected": False, "reason": "accepted"}


def controls(b):
    c, rep = {}, {}; H = 3; part = int(a.get("part", "0")); short = "8"      # input 3 is 1 + 1: s0 and s1 differ
    nc.need(part in (0, 1, 2), "bad_arguments")

    def ctl(n, f, *w, p=1):
        if part in (0, p):
            c[n] = reject(f, *w); print(n, c[n], round(time.monotonic() - T0, 1), flush=True)
    if part in (0, 1):
        z0 = [nc.fx(x) for x in start(H)]; pt = run(H, None); z1 = list(zip(pt["c"], pt["rad"])); rep["invariant_width"] = invariants(z0, z1); whole = run(H, b, t=short); full = run(H, b)

        def inside(pat, scale=1, box=whole, t=short):
            """a start on a corner of the ball, integrated on its own, lies strictly inside the enclosure of the whole ball"""
            x = [v + scale * F(1, 1 << b) * (1 if pat >> i & 1 else -1) for i, v in enumerate(start(H))]; o = nc.flow_box(x, ONE, 0, [tk(t)], theta=THETA, damage=guard)[0]
            nc.need(all(abs(p - q) + s <= r for p, q, r, s in zip(o["c"], box["c"], box["rad"], o["rad"])), "start_outside_enclosure"); return round(max(abs(p - q) / r for p, q, r in zip(o["c"], box["c"], box["rad"])), 4)
        rep["corner_share"] = [inside(p, box=full, t=A["t_read"]) for p in (0x5A3C96, 0xA3C55A)]; print(rep, flush=True)
        ctl("shifted_state_breaks_an_invariant", lambda: invariants(z0, [(m + (nc.S >> 8 if i == 13 else 0), r) for i, (m, r) in enumerate(z1)]), "invariant_changed"); ctl("start_far_outside_ball", lambda: inside(0x5A3C96, 60), "start_outside_enclosure")

        def bend(k, J):
            guard()
            for i in range(nc.N6):
                J[i][5] = J[i][5] * 7 // 8; J[i][16] = J[i][16] * 7 // 8
        bad = run(H, b, t=short, damage=bend); ctl("damaged_derivative_loses_a_start", lambda: inside(0x5A3C96, box=bad), "start_outside_enclosure")
        ctl("start_not_dyadic", lambda: run(H, b, t=short, shift=(0, F(1, 3))), "start_not_dyadic"); ctl("step_beyond_time_disc", lambda: run(H, b, t=short, theta=2), "step_exceeds_time_disc"); ctl("ball_too_large", lambda: read(run(H, 2), H), "bodies_may_collide", "time_disc_too_small", "no_time_disc", "reading_not_separated")
        ctl("sum_bits_exchanged", lambda: read(pt, H, table=lambda h, n: want(h, {"s0": "s1", "s1": "s0", "c2": "c2"}[n])), "reading_wrong")
    S = {h: start(h) for h in range(16)}
    ctl("one_input_retuned", lambda: port_check({**S, 5: start(5, shift=(3, F(1, 1 << 20)))}), "ports:"); ctl("input_reaches_another_body", lambda: port_check({h: start(h, shift=(16, F(h & 1, 8))) for h in range(16)}), "ports:")
    # physics: without the pull that computes, or without the carry, the sum must come out wrong for at least one input

    def some_input(**k):
        for h in (0, 1, 2, 3, 5, 7, 10, 15):
            read(run(h, 40, **k), h)
    ctl("gravity_off", lambda: some_input(mass=[0] * 4), "reading_wrong", "bodies_may_collide", p=2); ctl("masses_halved", lambda: some_input(mass=[1 << nc.MS - 1] * 4), "reading_wrong", "bodies_may_collide", p=2)
    ctl("input_a0_disconnected", lambda: some_input(off=(0,)), "reading_wrong", p=2); ctl("input_b0_disconnected", lambda: some_input(off=(1,)), "reading_wrong", p=2); ctl("input_a1_disconnected", lambda: some_input(off=(2,)), "reading_wrong", p=2); ctl("input_b1_disconnected", lambda: some_input(off=(3,)), "reading_wrong", p=2)
    ctl("addition_without_carry", lambda: [read(run(h, 40), h, table=lambda q, n: ((q ^ q >> 1) & 1, (q >> 2 ^ q >> 3) & 1, (q >> 2 & q >> 3) & 1)[("s0", "s1", "c2").index(n)]) for h in (0, 3)], "reading_wrong:s1:3", p=2)
    return c, rep


def main():
    res = {"isa": platform.machine(), "mode": a["mode"], "arguments": {k: v for k, v in a.items() if k in ("h", "bits", "part", "theta")}, "adder_sha256": hashlib.sha256((src / "adder.json").read_bytes()).hexdigest()}; ok = False; b = int(a["bits"]); dg = None
    try:
        port_check({h: start(h) for h in range(16)}); res["independent_input_ports"] = True
        if a["mode"] == "controls":
            c, rep = controls(b); res.update(controls=c, calibration=rep, controls_rejected=[sum(v["rejected"] for v in c.values()), len(c)]); ok = len(c) == {0: 16, 1: 9, 2: 7}[int(a.get("part", "0"))] and all(v["rejected"] for v in c.values()); dg = [[k, v["rejected"]] for k, v in sorted(c.items())]
        else:
            res["ball_log2"] = -b; res["inputs"] = {}; dg = []; fail = 0
            for h in map(int, a["h"].split(",")):
                try:
                    o = run(h, b); r = read(o, h); dg.append([h, [r[n].pop("exact") for n in ("s0", "s1", "c2")]]); r["steps"] = o["steps"]
                except nc.CertError as e:
                    r = {"refused": str(e)}; fail += 1
                res["inputs"][str(h)] = r; print(h, r, round(time.monotonic() - T0, 1), flush=True)
            ok = not fail
        res["cross_isa_digest"] = hashlib.sha256(json.dumps(dg).encode()).hexdigest()
    except Exception as e:
        res["reason"] = "%s: %s" % (type(e).__name__, str(e)[:500])
    res.update(wall_s=round(time.monotonic() - T0, 1), status="COMPLETE", complete=ok, verdict="PASS" if ok else ("INCONCLUSIVE" if "Budget" in res.get("reason", "") else "FAIL")); Path(a.get("out", "result.json")).write_text(json.dumps(res) + "\n")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
