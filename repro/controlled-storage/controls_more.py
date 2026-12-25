#!/usr/bin/env python3
# Copyright (c) 2026 Keven Crick
# SPDX-License-Identifier: Apache-2.0
"""Checks added after the referee report. mem_cap.py stays as it was when the eight histories were proved.

mode=preflight  exact check of the arguments that the prover does not check itself
mode=corners    two starts on corners of the ball of 2^-30 lie strictly inside its enclosure at the time of reading 0
mode=double     a pair of twice the mass reads bit 0 wrongly (ball 2^-44, only a wrong reading counts)
mode=quarter    a flip at a quarter of its strength does not reverse the pair, so reading 1 is wrong
mode=half       a flip at half strength stops both bodies of the pair. They fall onto each other after pi/4, at t = 11.893. In mem_cap.py this
                control was listed with other reasons than the one the prover gives, so its control check ended with FAIL."""
import json, platform, sys, time
from fractions import Fraction as F
from pathlib import Path

import importlib.util
sys.dont_write_bytecode = True
a = dict(x.split("=", 1) for x in sys.argv[1:]); src = Path(a.get("inputs", "inputs")); spec = importlib.util.spec_from_file_location("mem_cap", src / "mem_cap.py"); mc = importlib.util.module_from_spec(spec); spec.loader.exec_module(mc)
CASES = {"quarter": (F(1, 4), ("reading_wrong:1",)), "half": (F(1, 2), ("time_disc_too_small", "bodies_may_collide"))}


def preflight():
    A, nc = mc.A, mc.nc; eta = F(mc.ETA); r = [F(t) for t in A["t_read"]]; w = [F(t) for t in A["t_write"]]; grid = 1 << nc.HB
    return {"lengths": len(mc.MASS) == nc.N == 5 and all(len(s) == nc.N6 for s in A["start"]) and len(r) == 3 and len(w) == 2,
            "times_and_window_on_the_grid": all((t * grid).denominator == 1 for t in r + w + [eta]), "masses_exact_and_positive": all(m > 0 for m in mc.MASS) and [F(m, 1 << nc.MS) for m in mc.MASS] == [1, 1] + [F(A["probe_mass"])] * 3,
            "start_and_kick_exact": all((F(x) * nc.S).denominator == 1 for s in A["start"] for x in s) and all((F(x) * nc.S).denominator == 1 for x in A["kick"]),
            "order_with_windows": 0 < r[0] - eta and all(r[i] + eta < w[i] and w[i] < r[i + 1] - eta for i in (0, 1)), "bits_differ_only_in_the_velocities_of_the_pair": [k for k in range(30) if A["start"][0][k] != A["start"][1][k]] == [15, 16, 18, 19] and all(F(A["start"][0][k]) == -F(A["start"][1][k]) for k in (15, 16, 18, 19))}


def corners():
    nc = mc.nc; st = [F(x) for x in mc.A["start"][0]]; T = [mc.tk(mc.A["t_read"][0])]; box = nc.flow_box(st, mc.MASS, nc.S >> 30, T, theta=5)[0]; out = []
    for pat in (0x2A5C3A5C, 0x15A3C5A3):
        o = nc.flow_box([v + F(1 if pat >> i & 1 else -1, 1 << 30) for i, v in enumerate(st)], mc.MASS, 0, T, theta=5)[0]; out.append(max(F(abs(p - q) + s, r) for p, q, r, s in zip(o["c"], box["c"], box["rad"], o["rad"])))
    return out


def main():
    t = time.monotonic(); m = a["mode"]; res = {"isa": platform.machine(), "mode": m}
    if m == "preflight":
        res["checks"] = preflight(); ok = all(res["checks"].values())
    elif m == "corners":
        s = corners(); res["largest_used_share_of_the_enclosure"] = [round(float(x), 4) for x in s]; ok = all(x <= 1 for x in s)
    else:
        if m == "double":
            r = mc.reject(lambda: mc.history(0, 44, 1, mass=[1 << mc.nc.MS + 1] * 2 + mc.MASS[2:], theta=5), "reading_wrong:0")
        else:
            s, want = CASES[m]; r = mc.reject(lambda: mc.history(2, 30, 2, scale=s), *want)
        ok = r["rejected"] and (m != "half" or bool(mc.LOG) and mc.LOG[-1][0] == 11)      # half: refused in the unit of time in which the bodies meet
        res.update(control=r, last_whole_time_reached=mc.LOG[-1] if mc.LOG else None)
    res.update(wall_s=round(time.monotonic() - t, 1), status="COMPLETE", complete=bool(ok), verdict="PASS" if ok else "FAIL")
    Path(a.get("out", "result.json")).write_text(json.dumps(res) + "\n"); print(json.dumps(res))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
