#!/usr/bin/env python3
# Copyright (c) 2026 Keven Crick
# SPDX-License-Identifier: Apache-2.0
"""Interval proof: a third body writes a bit into a gravitating pair without any controller.

The bit is the sense of rotation of a bound pair. A writer comes in; its start carries the new bit. After t = 0 nothing acts but gravity.
Proved for each history h = old + 2 new and every start within 2^-bits in all 18 coordinates, throughout +-1/1024 around the reading time:
  - the two closest bodies are the writer and one body of the old pair, their distance is below a quarter of the distance to the third body;
  - their Kepler energy is negative, so they are bound to each other at that time;
  - their angular momentum about z has the sign of the NEW bit;
  - the third body moves away and its Kepler energy relative to the pair is positive;
  - no two bodies have collided before.
mode=histories h=<list> bits=<b>     mode=controls bits=<b> part=<1|2>"""
import hashlib, json, math, platform, sys, time
from fractions import Fraction as F
from pathlib import Path

sys.dont_write_bytecode = True
a = dict(x.split("=", 1) for x in sys.argv[1:]); src = Path(a.get("inputs", "inputs")); sys.path.insert(0, str(src))
import nbody_cap as nc
import setup

T0 = time.monotonic(); BUDGET = float(a.get("budget_s", "1700")); A = json.loads((src / "write.json").read_text()); THETA = int(a.get("theta", "5")); ONE = [1 << nc.MS] * 3; ETA = "1/1024"; LOG = []
KEYS = {"pair_half_distance", "pair_speed", "writer", "writer_as_given_writes", "t_read"}


def tk(t):
    q = F(t) * (1 << nc.HB); nc.need(q.denominator == 1, "time_not_on_grid"); return int(q)


class Budget(RuntimeError):
    pass


def guard(*_):
    if time.monotonic() - T0 > BUDGET:
        raise Budget("time budget")


def progress(t, n, Z):
    if t >> nc.HB > (LOG[-1][0] if LOG and LOG[-1][1] <= n else -1):
        LOG.append([t >> nc.HB, n, *(float("%.3g" % nc.flt(max(sum(map(abs, r[p:q])) for r in Z))) for p, q in ((0, nc.N6), (nc.N6, None)))])


def form(rec, w):
    """enclosure of a rational linear form {coordinate: weight} for the ball, throughout the window around the stop"""
    e = tk(ETA); nc.need(0 <= e < rec["R"], "window_exceeds_time_disc"); nc.need(all(abs(t - rec["t"]) > e for t in rec["kicks"]), "kick_inside_the_window"); nc.need(all(0 <= i < nc.N6 for i in w), "bad_arguments"); D = math.lcm(*(F(x).denominator for x in w.values()))
    W = {i: int(F(x) * D) for i, x in w.items()}; nc.need(all(F(W[i], D) == F(x) for i, x in w.items()), "bad_arguments")
    m = sum(x * rec["c"][i] for i, x in W.items()); r = sum(abs(sum(x * rec["Z"][i][j] for i, x in W.items())) for j in range(len(rec["Z"][0]))) + 1
    for i, x in W.items():                                     # drift of a position by at most (|v| + acc e) e, of a velocity by at most acc e
        k = i if i >= nc.N3 else i + nc.N3; dv = (rec["acc"] * e >> nc.HB) + 1; r += abs(x) * (dv if i >= nc.N3 else ((abs(rec["c"][k]) + rec["rad"][k] + dv) * e >> nc.HB) + 1)
    return (m // D, r // D + 2)


def dot(u, v):
    s = (0, 0)
    for p, q in zip(u, v):
        s = nc.badd(s, nc.bmul(p, q))
    return s


def half(x):
    return (x[0] // 2, x[1] // 2 + 1)


def pos(x, msg):
    nc.need(x[0] > x[1], msg)


def check(rec, mass, sense, leaves=None):
    """all statements for one history. The two masses of the new pair are equal, so its centre is the mean. The sense and the binding are tested
    before the distances, so that a control is refused for the statement it is about"""
    c = rec["c"]; d2 = lambda i, j: sum((c[3 * i + k] - c[3 * j + k]) ** 2 for k in range(3)); k = min(range(3), key=lambda q: d2(*[x for x in range(3) if x != q])); i, j = [x for x in range(3) if x != k]; nc.need(mass[i] == mass[j], "unequal_pair_masses")
    r = [form(rec, {3 * j + q: 1, 3 * i + q: -1}) for q in range(3)]; v = [form(rec, {9 + 3 * j + q: 1, 9 + 3 * i + q: -1}) for q in range(3)]
    X = [form(rec, {3 * k + q: 1, 3 * i + q: F(-1, 2), 3 * j + q: F(-1, 2)}) for q in range(3)]; V = [form(rec, {9 + 3 * k + q: 1, 9 + 3 * i + q: F(-1, 2), 9 + 3 * j + q: F(-1, 2)}) for q in range(3)]
    r2, X2 = dot(r, r), dot(X, X); L = nc.bsub(nc.bmul(r[0], v[1]), nc.bmul(r[1], v[0])); mu = lambda *b: sum(mass[q] for q in b); inv = lambda s: nc.binv(nc.bsqrt(s)); tm = lambda m, x: (nc.mm(m, x[0]), nc.mm(m, x[1]) + 1)
    nc.need(abs(L[0]) > L[1], "sense_not_separated"); nc.need((L[0] < 0) == bool(sense), "sense_wrong"); E = nc.bsub(half(dot(v, v)), tm(mu(i, j), inv(r2))); pos((-E[0], E[1]), "pair_not_bound")
    U = dot(X, V); pos(U, "third_body_not_leaving"); G = nc.bsub(half(dot(V, V)), tm(mu(0, 1, 2), inv(X2))); pos(G, "third_body_not_unbound"); nc.need(k != 2, "writer_left"); pos(nc.bsub(X2, (16 * r2[0], 16 * r2[1])), "third_body_not_far"); nc.need(leaves is None or k == leaves, "another_body_left")
    f = lambda x: [nc.flt(x[0]), nc.flt(x[1])]
    return {"leaves": k, "sense": int(L[0] < 0), "L_z": f(L), "E_pair": f(E), "E_third": f(G), "distance2_pair": f(r2), "distance2_third": f(X2), "steps": rec["steps"], "exact": [k, *L, *E, *G, *U, *r2, *X2]}


def run(h, b, mass=ONE, t=None, theta=None, damage=guard, x=None, **k):
    nc.need(0 <= h < 4 and (b is None or 0 <= b <= nc.B), "bad_arguments")
    return nc.flow_box(x or setup.start(A, h, **k), mass, nc.S >> b if b is not None else 0, [tk(t or A["t_read"])], theta=theta or THETA, damage=damage, progress=progress)[0]


def history(h, b, sense=None, mass=ONE, leaves=None, **k):
    return check(run(h, b, mass, **k), mass, h >> 1 & 1 if sense is None else sense, leaves)


def no_controller(cfg, S):
    """the file holds a start and a reading time and nothing else, and each bit acts on its own bodies only, whatever the other bit is"""
    nc.need(set(cfg) == KEYS and set(cfg["writer"]) == {"x", "y", "vx", "vy"}, "setup_has_other_entries"); p = setup.ports(S); nc.need(p == "independent", "ports:" + p)


def invariants(z0, z1):
    def f(z):
        e = (0, 0); L = [(0, 0)] * 3
        for i in range(3):
            for k in range(3):
                e = nc.badd(e, half(nc.bmul(z[9 + 3 * i + k], z[9 + 3 * i + k]))); u, v = (k + 1) % 3, (k + 2) % 3; L[k] = nc.badd(L[k], nc.bsub(nc.bmul(z[3 * i + u], z[9 + 3 * i + v]), nc.bmul(z[3 * i + v], z[9 + 3 * i + u])))
        for i, j in nc.PAIRS:
            d = [nc.bsub(z[3 * j + k], z[3 * i + k]) for k in range(3)]; e = nc.bsub(e, nc.binv(nc.bsqrt(dot(d, d))))
        return [e] + L
    w = 0
    for n, p, q in zip(("energy", "Lx", "Ly", "Lz"), f(z0), f(z1)):
        nc.need(abs(p[0] - q[0]) <= p[1] + q[1], "invariant_changed:" + n); nc.need(q[1] < nc.S >> 16, "invariant_too_wide:" + n); w = max(w, nc.flt(q[1]))
    return w


def reject(fn, *w):
    try:
        fn()
    except nc.CertError as e:
        return {"rejected": str(e).startswith(w), "reason": str(e)[:140]}
    return {"rejected": False, "reason": "accepted"}


def controls(b, part):
    c, rep = {}, {}

    def ctl(n, f, *w):
        c[n] = reject(f, *w); print(n, c[n], round(time.monotonic() - T0, 1), flush=True)
    if part == 1:                                              # the prover
        h = 1; short = "5"; z0 = [nc.fx(x) for x in setup.start(A, h)]; pt = run(h, None); z1 = list(zip(pt["c"], pt["rad"])); rep["invariant_width"] = invariants(z0, z1); whole = run(h, b); early = run(h, b, t=short)

        def inside(pat, scale=1, box=early, t=short):
            x = [v + scale * F(1, 1 << b) * (1 if pat >> i & 1 else -1) for i, v in enumerate(setup.start(A, h))]; o = run(h, None, t=t, x=x); s = [F(abs(p - q) + s, r) for p, q, r, s in zip(o["c"], box["c"], box["rad"], o["rad"])]; nc.need(max(s) < 1, "start_outside_enclosure"); return round(float(max(s)), 4)
        rep["corner_share"] = [inside(p, box=whole, t=A["t_read"]) for p in (0x15A3C, 0x2A5C3)]; print(rep, flush=True)
        ctl("shifted_state_breaks_an_invariant", lambda: invariants(z0, [(m + (nc.S >> 8 if i == 10 else 0), r) for i, (m, r) in enumerate(z1)]), "invariant_changed"); ctl("start_far_outside_ball", lambda: inside(0x15A3C, 60), "start_outside_enclosure")

        def bend(k, J):
            guard()
            for i in range(nc.N6):
                J[i][4] = J[i][4] * 7 // 8; J[i][13] = J[i][13] * 7 // 8
        bad = run(h, b, t=short, damage=bend); ctl("damaged_derivative_loses_a_start", lambda: inside(0x15A3C, box=bad), "start_outside_enclosure")
        ctl("start_not_dyadic", lambda: run(h, b, x=[F(1, 3)] + setup.start(A, h)[1:]), "start_not_dyadic"); ctl("step_beyond_time_disc", lambda: run(h, b, t=short, theta=2), "step_exceeds_time_disc"); ctl("ball_too_large", lambda: history(h, 2), "bodies_may_collide")
        S = {q: setup.start(A, q) for q in range(4)}; T = {q: list(s) for q, s in S.items()}; T[1][6] += F(1, 1 << 20); ctl("writer_retuned_to_the_old_bit", lambda: no_controller(A, T), "ports:bit 0 acts differently")
        T2 = {q: list(s) for q, s in S.items()}
        for q in (2, 3):
            T2[q][9] += F(1, 1 << 20)
        ctl("new_bit_touches_the_pair", lambda: no_controller(A, T2), "ports:bit 1 does not act on its own bodies only"); ctl("kick_added_to_the_setup", lambda: no_controller({**A, "kick": ["5", "1/2"]}, S), "setup_has_other_entries")
    else:                                                      # the physics; each statement is false for the history named here (check_float.py)
        n = b
        ctl("gravity_off", lambda: history(1, n, mass=[0] * 3), "pair_not_bound"); ctl("writer_64_away", lambda: history(1, n, far=-64), "sense_wrong"); ctl("writer_64_away_old_equals_new", lambda: history(0, n, far=-64), "third_body_not_leaving"); ctl("masses_halved", lambda: history(1, n, mass=[1 << nc.MS - 1] * 3), "sense_wrong"); ctl("masses_halved_old_equals_new", lambda: history(0, n, mass=[1 << nc.MS - 1] * 3), "writer_left")
        ctl("old_bit_survives", lambda: history(1, n, sense=1), "sense_wrong"); ctl("other_new_bit_written", lambda: history(3, n, sense=0), "sense_wrong"); ctl("writer_half_a_turn_late", lambda: history(1, n, back=F(145583, 65536)), "sense_wrong"); ctl("only_the_side_of_the_writer_mirrored", lambda: history(1, n, side_only=True), "sense_wrong"); ctl("read_before_the_encounter", lambda: history(1, n, t="2"), "sense_wrong"); ctl("same_body_leaves_for_both_old_bits", lambda: [history(q, n, leaves=1) for q in (0, 1)], "another_body_left")
    return c, rep


def main():
    res = {"isa": platform.machine(), "mode": a["mode"], "arguments": {k: v for k, v in a.items() if k in ("h", "bits", "part", "theta")}, "write_sha256": hashlib.sha256((src / "write.json").read_bytes()).hexdigest()}; ok = False; b = int(a["bits"])
    try:
        no_controller(A, {h: setup.start(A, h) for h in range(4)}); res["independent_ports_and_no_controller"] = True
        if a["mode"] == "controls":
            part = int(a["part"]); nc.need(part in (1, 2), "bad_arguments"); c, rep = controls(b, part); res.update(controls=c, calibration=rep, controls_rejected=[sum(v["rejected"] for v in c.values()), len(c)]); ok = len(c) == {1: 9, 2: 11}[part] and all(v["rejected"] for v in c.values()); dg = [[k, v] for k, v in sorted(c.items())]
        else:
            nc.need(a["mode"] == "histories", "bad_arguments"); res["ball_log2"] = -b; res["histories"] = {}; dg = []; bad = 0
            for h in map(int, a["h"].split(",")):
                LOG.clear()
                try:
                    r = history(h, b); dg.append([h, r.pop("exact")])
                except nc.CertError as e:
                    r = {"refused": str(e)}; bad += 1; dg.append([h, str(e)])
                r["growth"] = LOG[-1:]; res["histories"][str(h)] = r; print(h, r, round(time.monotonic() - T0, 1), flush=True)
            ok = not bad and len(dg) > 0
        res["cross_isa_digest"] = hashlib.sha256(json.dumps(dg).encode()).hexdigest()
    except (nc.CertError, Budget) as e:
        res["error"] = str(e)
    res.update(wall_s=round(time.monotonic() - T0, 1), status="COMPLETE", complete=ok, verdict="PASS" if ok else "FAIL"); Path(a.get("out", "result.json")).write_text(json.dumps(res) + "\n"); print(json.dumps(res)[:1500])
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
