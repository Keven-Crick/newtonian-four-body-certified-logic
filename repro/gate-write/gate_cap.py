#!/usr/bin/env python3
# Copyright (c) 2026 Keven Crick
# SPDX-License-Identifier: Apache-2.0
"""Interval proof: the output of a gravitational NOR gate writes itself into a pair, with no controller.

Four masses 1. Bodies 0, 1: a pair that holds the old bit in its sense of rotation. Input a is a kick on body P (2), input b a kick on body Q (3),
both at t = 0. After that only gravity acts. h = a + 2 b + 4 old. Proved for each h and every start within 2^-bits in all 24 coordinates:
  gate, at t = 11/4:  P and Q move apart, both are more than 2 away from the bodies of the pair,
                      and y of P is below 39/128 if NOR(a, b) = 1 and above it if NOR(a, b) = 0;
  write, throughout +-1/1024 around t = 19:  the closest two bodies are P and one old body, bound to each other, their L_z has the sign of NOR(a, b)
                      (1: clockwise); the two other bodies are more than four times as far from its centre as its bodies are from each other, and
                      they move away from it; the Kepler energy of each relative to the pair is positive with all four masses counted, and
                      so is the Kepler energy of the two relative to each other;
  no two bodies have collided before.
mode=cases h=<list> bits=<b>     mode=controls bits=<b> part=<1|2>"""
import hashlib, json, math, platform, sys, time
from fractions import Fraction as F
from pathlib import Path

sys.dont_write_bytecode = True
a = dict(x.split("=", 1) for x in sys.argv[1:]); src = Path(a.get("inputs", "inputs")); sys.path.insert(0, str(src))
import nbody_cap as nc
import setup

T0 = time.monotonic(); BUDGET = float(a.get("budget_s", "7000")); A = json.loads((src / "gate.json").read_text()); THETA = int(a.get("theta", "5")); N = nc.N; ONE = [1 << nc.MS] * N; ETA = "1/1024"; LOG = []
KEYS = {"pair_half_distance", "pair_speed", "P", "Q", "kick_a_on_P", "kick_b_on_Q", "t_gate", "gate_cut_on_y_of_P", "t_read"}; need = nc.need


def tk(t):
    q = F(t) * (1 << nc.HB); need(q.denominator == 1, "time_not_on_grid"); return int(q)


class Budget(RuntimeError):
    pass


def guard(*_):
    if time.monotonic() - T0 > BUDGET:
        raise Budget("time budget")


def progress(t, n, Z):
    if t >> nc.HB > (LOG[-1][0] if LOG and LOG[-1][1] <= n else -1):
        LOG.append([t >> nc.HB, n, *(float("%.3g" % nc.flt(max(sum(map(abs, r[p:q])) for r in Z))) for p, q in ((0, nc.N6), (nc.N6, None)))])


def form(rec, w, eta):
    """enclosure of a rational linear form {coordinate: weight} for the ball, throughout +-eta around the stop"""
    e = tk(eta); need(0 <= e < rec["R"], "window_exceeds_time_disc"); need(all(abs(t - rec["t"]) > e for t in rec["kicks"]), "kick_inside_the_window"); need(all(0 <= i < nc.N6 for i in w), "bad_arguments"); D = math.lcm(*(F(x).denominator for x in w.values())); W = {i: int(F(x) * D) for i, x in w.items()}; need(all(F(W[i], D) == F(x) for i, x in w.items()), "bad_arguments")
    m = sum(x * rec["c"][i] for i, x in W.items()); r = sum(abs(sum(x * rec["Z"][i][j] for i, x in W.items())) for j in range(len(rec["Z"][0]))) + 1
    for i, x in W.items():
        k = i if i >= nc.N3 else i + nc.N3; dv = (rec["acc"] * e >> nc.HB) + 1; r += abs(x) * (dv if i >= nc.N3 else ((abs(rec["c"][k]) + rec["rad"][k] + dv) * e >> nc.HB) + 1)
    return (m // D, r // D + 2)


def dot(u, v):
    s = (0, 0)
    for p, q in zip(u, v):
        s = nc.badd(s, nc.bmul(p, q))
    return s


half = lambda x: (x[0] // 2, x[1] // 2 + 1)
out = lambda x: [nc.flt(x[0]), nc.flt(x[1])]


def pos(x, msg):
    need(x[0] > x[1], msg)


def rel(rec, i, j, eta):
    """position and velocity of body j relative to body i"""
    return [form(rec, {3 * j + q: 1, 3 * i + q: -1}, eta) for q in range(3)], [form(rec, {nc.N3 + 3 * j + q: 1, nc.N3 + 3 * i + q: -1}, eta) for q in range(3)]


def gate(rec, bit, cut):
    y = form(rec, {7: 1}, "0"); c = nc.fx(cut); d = (y[0] - c[0], y[1] + c[1]); need(abs(d[0]) > d[1], "gate_output_not_separated"); need((d[0] < 0) == bool(bit), "gate_output_wrong")
    X, V = rel(rec, 2, 3, "0"); pos(dot(X, V), "P_and_Q_not_apart_yet"); least = None
    for i in (0, 1):
        for j in (2, 3):
            d2 = dot(*[rel(rec, i, j, "0")[0]] * 2); pos(nc.bsub(d2, (4 * nc.S, 0)), "pair_already_reached"); least = d2 if least is None or d2[0] < least[0] else least
    return {"y_of_P": out(y), "margin": nc.flt(abs(d[0]) - d[1]), "least_distance2_to_the_pair": out(least), "exact": [*y, *least]}


def write(rec, mass, bit):
    """all masses are equal, so the centre of the pair is the mean"""
    need(len(set(mass)) == 1, "unequal_masses"); c = rec["c"]; d2 = lambda x: sum((c[3 * x[0] + k] - c[3 * x[1] + k]) ** 2 for k in range(3)); i, j = min(nc.PAIRS, key=d2); r, v = rel(rec, i, j, ETA); r2 = dot(r, r); L = nc.bsub(nc.bmul(r[0], v[1]), nc.bmul(r[1], v[0])); pull = lambda n, s: (lambda x: (nc.mm(n * mass[0], x[0]), nc.mm(n * mass[0], x[1]) + 1))(nc.binv(nc.bsqrt(s)))
    need(abs(L[0]) > L[1], "sense_not_separated"); need((L[0] < 0) == bool(bit), "sense_wrong"); E = nc.bsub(half(dot(v, v)), pull(2, r2)); pos((-E[0], E[1]), "pair_not_bound"); need(i < 2 and j == 2, "P_not_in_the_pair"); far = []; K, M = [k for k in range(N) if k not in (i, j)]; x, y = rel(rec, K, M, ETA); O = nc.bsub(half(dot(y, y)), pull(2, dot(x, x)))
    for k in range(N):
        if k not in (i, j):
            w = lambda o: [form(rec, {o + 3 * k + q: 1, o + 3 * i + q: F(-1, 2), o + 3 * j + q: F(-1, 2)}, ETA) for q in range(3)]; X, V = w(0), w(nc.N3); X2 = dot(X, X); pos(dot(X, V), "other_body_not_leaving"); G = nc.bsub(half(dot(V, V)), pull(4, X2)); pos(G, "other_body_not_unbound"); pos(nc.bsub(X2, (16 * r2[0], 16 * r2[1])), "other_body_not_far"); far.append((k, X2, G))
    pos(O, "other_bodies_bound_to_each_other")
    for p in nc.PAIRS:                                         # the pair is the closest one of all six
        if p != (i, j):
            s = dot(*[rel(rec, *p, ETA)[0]] * 2); pos(nc.bsub(s, r2), "another_pair_closer")
    return {"pair": [i, j], "clockwise": int(L[0] < 0), "L_z": out(L), "E_pair": out(E), "distance2_pair": out(r2), "others": [[k, out(x), out(g)] for k, x, g in far], "energy_of_the_others": out(O), "exact": [i, *L, *E, *r2, *(z for _, x, g in far for z in (*x, *g)), *O]}


def flow(h, b, stops, mass=ONE, theta=None, damage=guard, x=None, **k):
    need(0 <= h < 8 and (b is None or 0 <= b <= nc.B), "bad_arguments"); return nc.flow_box(x or setup.start(A, h, **k), mass, nc.S >> b if b is not None else 0, [tk(t) for t in stops], theta=theta or THETA, damage=damage, progress=progress)


def gate_only(h, b, bit=None, cut=None, mass=ONE, t=None, **k):
    return gate(flow(h, b, [t or A["t_gate"]], mass, **k)[0], setup.WANT(h) if bit is None else bit, F(cut or A["gate_cut_on_y_of_P"]))


def write_only(h, b, bit=None, mass=ONE, t=None, **k):
    return write(flow(h, b, [t or A["t_read"]], mass, **k)[0], mass, setup.WANT(h) if bit is None else bit)


def case(h, b):
    g, w = flow(h, b, [A["t_gate"], A["t_read"]]); g = gate(g, setup.WANT(h), F(A["gate_cut_on_y_of_P"])); s = w["steps"]; w = write(w, ONE, setup.WANT(h)); return {"gate": g, "write": w, "steps": s}


def by_hand(b, body1=(20, 0, 2, 0), Q=(-20, 0, -2, 0)):
    """write() at t = 0 for a state made by hand: body 0 and P at distance 1 on a counter-clockwise bound orbit, body 1 and Q as given (x, y, vx, vy).
    With the default values every condition holds"""
    z = F(0); h, v = F(1, 2), F(45, 64); u, w = [F(x) for x in body1], [F(x) for x in Q]
    return write(flow(1, b, ["0"], x=[-h, z, z, u[0], u[1], z, h, z, z, w[0], w[1], z, z, -v, z, u[2], u[3], z, z, v, z, w[2], w[3], z])[0], ONE, 0)


def no_controller(cfg, S):
    need(set(cfg) == KEYS and len(cfg["P"]) == len(cfg["Q"]) == 4 and len(cfg["kick_a_on_P"]) == len(cfg["kick_b_on_Q"]) == 2, "setup_has_other_entries"); p = setup.ports(S); need(p == "independent", "ports:" + p)


def invariants(z0, z1):
    def f(z):
        e = (0, 0); L = [(0, 0)] * 3
        for i in range(N):
            for k in range(3):
                e = nc.badd(e, half(nc.bmul(z[nc.N3 + 3 * i + k], z[nc.N3 + 3 * i + k]))); u, v = (k + 1) % 3, (k + 2) % 3; L[k] = nc.badd(L[k], nc.bsub(nc.bmul(z[3 * i + u], z[nc.N3 + 3 * i + v]), nc.bmul(z[3 * i + v], z[nc.N3 + 3 * i + u])))
        for i, j in nc.PAIRS:
            d = [nc.bsub(z[3 * j + k], z[3 * i + k]) for k in range(3)]; e = nc.bsub(e, nc.binv(nc.bsqrt(dot(d, d))))
        return [e] + L
    w = 0
    for n, p, q in zip(("energy", "Lx", "Ly", "Lz"), f(z0), f(z1)):
        need(abs(p[0] - q[0]) <= p[1] + q[1], "invariant_changed:" + n); need(q[1] < nc.S >> 12, "invariant_too_wide:" + n); w = max(w, nc.flt(q[1]))
    return w


def reject(fn, w):
    try:
        fn()
    except nc.CertError as e:
        return {"rejected": str(e).startswith(w), "reason": str(e)[:140]}
    return {"rejected": False, "reason": "accepted"}


def controls(b, part):
    c, rep = {}, {}

    def ctl(n, f, w):
        c[n] = reject(f, w); print(n, c[n], round(time.monotonic() - T0, 1), flush=True)
    if part == 1:                                              # the prover
        h = 1; short = A["t_gate"]; z0 = [nc.fx(x) for x in setup.start(A, h)]; early, whole = flow(h, b, [short, A["t_read"]]); pt = flow(h, None, [A["t_read"]])[0]; z1 = list(zip(pt["c"], pt["rad"])); rep["invariant_width"] = invariants(z0, z1)

        def inside(pat, scale=1, box=early, t=short):
            x = [v + scale * F(1, 1 << b) * (1 if pat >> i & 1 else -1) for i, v in enumerate(setup.start(A, h))]; o = flow(h, None, [t], x=x)[0]; s = max(F(abs(p - q) + s, r) for p, q, r, s in zip(o["c"], box["c"], box["rad"], o["rad"])); need(s < 1, "start_outside_enclosure"); return round(float(s), 4)
        rep["corner_share"] = [inside(p, box=whole, t=A["t_read"]) for p in (0x5A3C96, 0xA3C55A)]; print(rep, flush=True)
        ctl("shifted_state_breaks_an_invariant", lambda: invariants(z0, [(m + (nc.S >> 6 if i == 13 else 0), r) for i, (m, r) in enumerate(z1)]), "invariant_changed"); ctl("start_far_outside_ball", lambda: inside(0x5A3C96, 60), "start_outside_enclosure")

        def bend(k, J):
            guard()
            for i in range(nc.N6):
                J[i][4] = J[i][4] * 7 // 8; J[i][16] = J[i][16] * 7 // 8
        bad = flow(h, b, [short], damage=bend)[0]; ctl("damaged_derivative_loses_a_start", lambda: inside(0x5A3C96, box=bad), "start_outside_enclosure")
        ctl("start_not_dyadic", lambda: flow(h, b, [short], x=[F(1, 3)] + setup.start(A, h)[1:]), "start_not_dyadic"); ctl("step_beyond_time_disc", lambda: flow(h, b, [short], theta=2), "step_exceeds_time_disc"); ctl("ball_too_large", lambda: write_only(h, 2), "bodies_may_collide")
        S = {q: setup.start(A, q) for q in range(8)}; T = {q: list(s) for q, s in S.items()}; T[5][6] += F(1, 1 << 20); ctl("P_retuned_to_the_old_bit", lambda: no_controller(A, T), "ports:bit 0 acts differently"); T2 = {q: list(s) for q, s in S.items()}
        for q in (2, 3, 6, 7):
            T2[q][18] += F(1, 1 << 20)
        ctl("input_b_touches_P", lambda: no_controller(A, T2), "ports:bit 1 does not act on its own bodies only"); ctl("kick_added_to_the_setup", lambda: no_controller({**A, "kick": ["5", "1/2"]}, S), "setup_has_other_entries")
    else:                                                      # gate and write; each statement is false for the case named here
        by_hand(b); rep["state_made_by_hand"] = "accepted"       # the four states below differ from it in one property
        ctl("other_body_comes_back", lambda: by_hand(b, body1=(20, 0, -3, 0)), "other_body_not_leaving"); ctl("other_body_too_slow", lambda: by_hand(b, body1=(20, 0, F(1, 4), 0)), "other_body_not_unbound"); ctl("others_bound_to_each_other", lambda: by_hand(b, Q=(20, 6, 2, 0)), "other_bodies_bound_to_each_other")
        ctl("others_closer_within_the_window", lambda: by_hand(b, Q=(20, 1 + F(1, 1024), 2, 3)), "another_pair_closer")      # they part at speed 3, so 1/1024 before the reading they were closer than the pair
        ctl("input_a_disconnected", lambda: gate_only(1, b, off=("a",)), "gate_output_wrong"); ctl("input_b_disconnected", lambda: gate_only(2, b, off=("b",)), "gate_output_wrong"); ctl("Q_does_not_attract", lambda: gate_only(0, b, mass=[1 << nc.MS] * 3 + [0]), "gate_output_wrong"); ctl("gravity_off", lambda: write_only(1, b, mass=[0] * 4), "pair_not_bound")
        ctl("output_is_nand", lambda: gate_only(1, b, bit=1), "gate_output_wrong"); ctl("output_is_not_a", lambda: gate_only(2, b, bit=1), "gate_output_wrong"); ctl("output_is_not_b", lambda: gate_only(1, b, bit=1, cut="7/20"), "gate_output_wrong"); ctl("cut_too_low", lambda: gate_only(0, b, cut="1/4"), "gate_output_wrong"); ctl("cut_too_high", lambda: gate_only(2, b, cut="7/20"), "gate_output_wrong")
        ctl("gate_read_before_P_and_Q_have_met", lambda: gate_only(1, b, t="3/2"), "P_and_Q_not_apart_yet"); ctl("gate_read_when_P_is_at_the_pair", lambda: gate_only(3, b, t="13/4"), "pair_already_reached"); ctl("pair_read_before_P_joins_it", lambda: write_only(4, b, t="3"), "P_not_in_the_pair"); ctl("pair_read_before_the_others_are_far", lambda: write_only(2, b, t="14"), "other_body_not_far"); ctl("old_bit_survives", lambda: write_only(0, b, bit=0), "sense_wrong"); ctl("opposite_bit_written", lambda: write_only(7, b, bit=1), "sense_wrong"); ctl("pair_read_before_the_write", lambda: write_only(0, b, t="3"), "sense_wrong")
    return c, rep


def main():
    res = {"isa": platform.machine(), "mode": a["mode"], "arguments": {k: v for k, v in a.items() if k in ("h", "bits", "part", "theta")}, "gate_sha256": hashlib.sha256((src / "gate.json").read_bytes()).hexdigest()}; ok = False; b = int(a["bits"])
    try:
        no_controller(A, {h: setup.start(A, h) for h in range(8)}); res["independent_ports_and_no_controller"] = True
        if a["mode"] == "controls":
            part = int(a["part"]); need(part in (1, 2), "bad_arguments"); c, rep = controls(b, part); res.update(controls=c, calibration=rep, controls_rejected=[sum(v["rejected"] for v in c.values()), len(c)]); ok = len(c) == {1: 9, 2: 20}[part] and all(v["rejected"] for v in c.values()); dg = [[k, v] for k, v in sorted(c.items())]
        else:
            need(a["mode"] == "cases", "bad_arguments"); res["ball_log2"] = -b; res["cases"] = {}; dg = []; bad = 0
            for h in map(int, a["h"].split(",")):
                LOG.clear()
                try:
                    r = case(h, b); dg.append([h, r["gate"].pop("exact"), r["write"].pop("exact")])
                except nc.CertError as e:
                    r = {"refused": str(e)}; bad += 1; dg.append([h, str(e)])
                r["nor"] = setup.WANT(h); r["growth"] = LOG[-3:]; res["cases"][str(h)] = r; print(h, r, round(time.monotonic() - T0, 1), flush=True)
            ok = not bad and len(dg) > 0
        res["cross_isa_digest"] = hashlib.sha256(json.dumps(dg).encode()).hexdigest()
    except (nc.CertError, Budget) as e:
        res["error"] = str(e)
    res.update(wall_s=round(time.monotonic() - T0, 1), status="COMPLETE", complete=ok, verdict="PASS" if ok else "FAIL"); Path(a.get("out", "result.json")).write_text(json.dumps(res) + "\n"); print(json.dumps(res)[:1500])
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
