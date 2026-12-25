#!/usr/bin/env python3
# Copyright (c) 2026 Keven Crick
# SPDX-License-Identifier: Apache-2.0
"""Interval proof for a gravitational memory of one bit: read, write, read, write, read.

Bit = sense of rotation of two unit masses about each other. Three light probes pass one after the other; the height of probe j over the
centre of the pair at time t_read[j] is above zero for bit 1 and below zero for bit 0. After readings 0 and 1 the bit is flipped or left.
A flip is a velocity kick +-kick on the two bodies of the pair. Its sign follows from the bit just read, so it is applied by an outside
controller; gravity does not compute it. No probe and no body is reset or retuned.
mode=history h=<0..7> (h = bit + 2 flip1 + 4 flip2) bits=<b>: ball of radius 2^-b in all 30 coordinates.   mode=controls"""
import hashlib, json, platform, sys, time
from fractions import Fraction as F
from pathlib import Path

sys.dont_write_bytecode = True
a = dict(x.split("=", 1) for x in sys.argv[1:]); src = Path(a.get("inputs", "inputs")); sys.path.insert(0, str(src))
import nbody_cap as nc

T0 = time.monotonic(); BUDGET = float(a.get("budget_s", "1700")); A = json.loads((src / "apparatus.json").read_text())
tk = lambda t: int(F(t) * (1 << nc.HB)); PM = F(A["probe_mass"]); MASS = [1 << nc.MS] * 2 + [int(PM * (1 << nc.MS))] * 3; ETA = "1/1024"


class Budget(RuntimeError):
    pass


def guard(*_):
    if time.monotonic() - T0 > BUDGET:
        raise Budget("time budget")


def kick(cur, scale=1):
    v = [F(0)] * nc.N6; s = A["side"] * cur * scale
    for i, z in ((1, -1), (0, 1)):
        v[nc.N3 + 3 * i] = z * s * F(A["kick"][0]); v[nc.N3 + 3 * i + 1] = z * s * F(A["kick"][1])
    return v


def plan(h, scale=1):
    """bits before each reading and the kicks"""
    cur = -1 if h & 1 else 1; bits = [cur]; ks = []
    for j in range(2):
        if h >> (1 + j) & 1:
            ks.append((tk(A["t_write"][j]), kick(cur, scale))); cur = -cur
        bits.append(cur)
    return bits, ks


def row(j):
    r = [0] * nc.N6; r[3 * (2 + j) + 1] = 2; r[1] = r[4] = -1
    return r


def spin(rec):
    """enclosure of the angular momentum of the relative motion of the pair"""
    d = rec["rel"][0]; return nc.bsub(nc.bmul(d[0], d[4]), nc.bmul(d[1], d[3]))


def check(rec, j, cur):
    m, r = nc.reading(rec, row(j), tk(ETA)); L = spin(rec)
    nc.need(abs(m) > r, "reading_not_separated:%d:%.4g<=%.4g" % (j, abs(nc.flt(m)), nc.flt(r))); nc.need((m > 0) == (cur < 0), "reading_wrong:%d" % j)
    nc.need(abs(L[0]) > L[1] and (L[0] > 0) == (cur > 0), "stored_bit_wrong:%d" % j)
    return {"bit": int(cur < 0), "height": nc.flt(m) / 2, "radius": nc.flt(r) / 2, "spin": nc.flt(L[0]), "spin_radius": nc.flt(L[1]), "exact": [m, r, *L], "steps": rec["steps"]}


LOG = []


def progress(t, n, Z):
    """one line per unit of time: largest radius of the ball part and of the error part"""
    if t >> nc.HB > (LOG[-1][0] if LOG else -1):
        LOG.append([t >> nc.HB, n, *(float("%.3g" % nc.flt(max(sum(map(abs, r[a:b])) for r in Z))) for a, b in ((0, nc.N6), (nc.N6, None)))]); print(LOG[-1], round(time.monotonic() - T0, 1), flush=True)


def history(h, b, reads=3, scale=1, ks=None, mass=MASS, start=None, theta=int(a.get("theta", "4")), times=None):
    nc.need(all(F(r) + F(ETA) < F(w) for r, w in zip(times or A["t_read"], A["t_write"])), "flip_before_its_reading")
    bits, k = plan(h, scale); k = k if ks is None else ks; st = [F(x) for x in (start or A["start"][h & 1])]; stops = [tk(t) for t in A["t_read"][:reads]]
    out = nc.flow_box(st, mass, nc.S >> b, stops, [q for q in k if q[0] < stops[-1]], theta=theta, damage=guard, progress=progress)
    return [check(o, j, bits[j]) for j, o in enumerate(out)], out


def reject(fn, *want):
    try:
        fn()
    except nc.CertError as e:
        return {"rejected": str(e).startswith(want), "reason": str(e)[:120]}
    return {"rejected": False, "reason": "accepted"}


def controls():
    c = {}; st = [F(x) for x in A["start"][0]]; short = [tk("9/2")]; b = 24; rep = {}

    part = int(a.get("part", "0"))                           # 0: all, 1: calibration and short controls, 2 to 5: controls with readings

    def ctl(n, f, *w, p=1):
        if part not in (0, p):
            return
        c[n] = reject(f, *w); print(n, c[n], round(time.monotonic() - T0, 1), flush=True)
    # calibration: conserved quantities of the five-body run and starts on corners of the ball
    if part > 1:
        short = [1]                                         # nothing of the calibration is used in these parts
    whole = nc.flow_box(st, MASS, nc.S >> b, short, theta=4, damage=guard)[0]; point = nc.flow_box(st, MASS, 0, short, theta=4, damage=guard)[0]
    ms = [(F(1)), F(1), PM, PM, PM]

    def energy(z):
        e = (0, 0)
        for i in range(5):
            for k in range(3):
                q = nc.bmul(z[nc.N3 + 3 * i + k], z[nc.N3 + 3 * i + k]); e = nc.badd(e, nc.bmul(nc.fx(ms[i] / 2), q))
        for i, j in nc.PAIRS:
            s = (0, 0)
            for k in range(3):
                d = nc.bsub(z[3 * j + k], z[3 * i + k]); s = nc.badd(s, nc.bmul(d, d))
            e = nc.bsub(e, nc.bmul(nc.fx(ms[i] * ms[j]), nc.binv(nc.bsqrt(s))))
        return e

    def lz(z):
        e = (0, 0)
        for i in range(5):
            q = nc.bsub(nc.bmul(z[3 * i], z[nc.N3 + 3 * i + 1]), nc.bmul(z[3 * i + 1], z[nc.N3 + 3 * i])); e = nc.badd(e, nc.bmul(nc.fx(ms[i]), q))
        return e

    def conserved(z1, tag):
        for n, f in (("energy", energy), ("Lz", lz)):
            u, v = f([nc.fx(x) for x in st]), f(z1); nc.need(abs(u[0] - v[0]) <= u[1] + v[1], "invariant_changed:" + n); nc.need(v[1] < nc.S >> 24, "invariant_too_wide"); rep[tag + n] = nc.flt(v[1])
    z1 = list(zip(point["c"], point["rad"])); conserved(z1, "") if part < 2 else None

    def inside(pat, scale=1, box=whole):
        x = [v + scale * F(1, 1 << b) * (1 if pat >> i & 1 else -1) for i, v in enumerate(st)]; o = nc.flow_box(x, MASS, 0, short, theta=4, damage=guard)[0]
        nc.need(all(abs(p - q) <= r + s for p, q, r, s in zip(o["c"], box["c"], box["rad"], o["rad"])), "start_outside_enclosure"); return max(abs(p - q) / r for p, q, r in zip(o["c"], box["c"], box["rad"]))
    if part < 2:
        rep["corner_share"] = [round(inside(p), 4) for p in (0x2A5C3A5C, 0x15A3C5A3)]; print(rep, flush=True)
    ctl("state_shifted_breaks_energy", lambda: conserved([(m + (nc.S >> 12 if i == 16 else 0), r) for i, (m, r) in enumerate(z1)], "x"), "invariant_changed")
    ctl("start_far_outside_ball", lambda: inside(0x2A5C3A5C, 60), "start_outside_enclosure")

    def bend(k, J):
        guard()
        for i in range(nc.N6):
            J[i][4] = J[i][4] * 7 // 8
            J[i][19] = J[i][19] * 7 // 8
    bad = whole if part > 1 else nc.flow_box(st, MASS, nc.S >> b, short, theta=4, damage=bend)[0]
    ctl("damaged_derivative_loses_a_start", lambda: inside(0x2A5C3A5C, box=bad), "start_outside_enclosure")
    ctl("ball_too_large", lambda: history(0, 3, 1), "bodies_may_collide", "time_disc_too_small", "reading_not_separated")
    ctl("start_not_dyadic", lambda: history(0, 20, 1, start=[F(1, 3)] + A["start"][0][1:]), "start_not_dyadic")
    ctl("bodies_start_together", lambda: history(0, 20, 1, start=A["start"][0][:3] * 2 + A["start"][0][6:]), "bodies_may_collide")
    ctl("flip_before_its_reading", lambda: history(0, 20, 1, times=["56489/4096", "92885/4096", "129281/4096"]), "flip_before_its_reading")
    ctl("step_beyond_time_disc", lambda: history(0, 20, 1, theta=2), "step_exceeds_time_disc")
    ctl("gravity_off", lambda: history(0, 30, 1, mass=[0] * 5), "reading_wrong", "stored_bit_wrong", "bodies_may_collide", "reading_not_separated", p=2)
    ctl("pair_of_double_mass_misreads_bit_0", lambda: history(0, 30, 1, mass=[1 << nc.MS + 1] * 2 + MASS[2:]), "reading_wrong", "stored_bit_wrong", "bodies_may_collide", p=2)
    ctl("other_bit_stored", lambda: history(1, 30, 1, start=A["start"][0]), "reading_wrong", p=2)
    ctl("flip_left_out", lambda: history(2, 30, 2, ks=[]), "reading_wrong:1", p=3)
    ctl("flip_with_wrong_sign", lambda: history(2, 30, 2, scale=-1), "reading_wrong", "stored_bit_wrong", "bodies_may_collide", p=4)
    ctl("flip_at_half_strength", lambda: history(2, 30, 2, scale=F(1, 2)), "reading_wrong", "stored_bit_wrong", "bodies_may_collide", p=5)
    return c, rep


def main():
    res = {"isa": platform.machine(), "mode": a["mode"], "apparatus_sha256": hashlib.sha256((src / "apparatus.json").read_bytes()).hexdigest()}; ok = False
    try:
        if a["mode"] == "controls":
            c, rep = controls(); res.update(controls=c, calibration=rep, controls_rejected=[sum(v["rejected"] for v in c.values()), len(c)]); ok = all(v["rejected"] for v in c.values()); dg = [[k, v["rejected"]] for k, v in sorted(c.items())]
        else:
            h, b = int(a["h"]), int(a["bits"]); r, _ = history(h, b); dg = [h, b, [x.pop("exact") for x in r]]
            res.update(history=h, ball_log2=-b, stored=h & 1, flips=[h >> 1 & 1, h >> 2 & 1], readings=r, reading_window="+-" + ETA); ok = True
        res["cross_isa_digest"] = hashlib.sha256(json.dumps(dg).encode()).hexdigest()
    except Exception as e:
        res["reason"] = "%s: %s" % (type(e).__name__, str(e)[:500])
    if a["mode"] == "history":
        res["growth_log"] = LOG
    res.update(wall_s=round(time.monotonic() - T0, 1), status="COMPLETE", complete=ok, verdict="PASS" if ok else ("INCONCLUSIVE" if "Budget" in res.get("reason", "") else "FAIL"))
    Path(a.get("out", "result.json")).write_text(json.dumps(res) + "\n"); print(json.dumps(res)[:3000])
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
