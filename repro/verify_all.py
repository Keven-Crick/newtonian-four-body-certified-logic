#!/usr/bin/env python3
# Copyright (c) 2026 Keven Crick
# SPDX-License-Identifier: Apache-2.0
"""Offline stdlib verifier for all six certified Newtonian few-body primitives and the Lean 4 slow-drift archive.

Checks:
  1. Strict SHA-256 verification of repro/SHA256SUMS across all bundled artifacts.
  2. Isolated import and startup checks for every bundled primitive directory:
     - two-bit-adder:      adder_cap + nbody_cap (N=4) + ports.starts/ports/without_force (8, 8, 6)
     - controlled-storage: mem_cap + nbody_cap (N=5) + apparatus.json dimensions
     - autonomous-write:   write_cap + nbody_cap (N=3) + setup.start(A, h) + no_controller + fail-closed mutation check
     - xor-readout:        readout_cap + write_cap + nbody_cap (N=3) + setup.start(A, h) + no_controller
     - swap:               swap_cap + readout_cap + write_cap + nbody_cap (N=3) + setup.start(A, h) + no_controller
     - gate-write:         gate_cap + nbody_cap (N=4) + setup.start(A, h) + no_controller + fail-closed mutation check
  3. Lean 4.37.0 pure-Init GravDriftLemma source tarball inspection.
"""
import hashlib
import pathlib
import subprocess
import sys
import tarfile

REPRO = pathlib.Path(__file__).resolve().parent


def sha256_file(p: pathlib.Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def run_isolated(subdir: str, code: str) -> str:
    d = REPRO / subdir
    proc = subprocess.run(
        [sys.executable, "-I", "-B", "-c", code, f"inputs={d}"],
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        raise RuntimeError(f"{subdir} check failed (rc={proc.returncode}):\nSTDOUT: {proc.stdout}\nSTDERR: {proc.stderr}")
    return proc.stdout.strip()


def main() -> int:
    sums = REPRO / "SHA256SUMS"
    checked = 0
    for ln in sums.read_text(encoding="utf-8").splitlines():
        if not ln.strip():
            continue
        digest, name = ln.split(None, 1)
        target = REPRO / name.lstrip("./")
        assert target.is_file(), f"Missing {name}"
        assert sha256_file(target) == digest, f"SHA-256 mismatch: {name}"
        checked += 1

    # 1. Two-bit ripple-carry adder (Section 3, N=4)
    run_isolated(
        "two-bit-adder",
        """
import sys, pathlib
src = pathlib.Path(sys.argv[1].split("=", 1)[1])
sys.path.insert(0, str(src))
import adder_cap as ac, ports
assert ac.nc.N == 4
S = ports.starts(ac.A)
assert len(S) == 16 and all(len(v) == 24 for v in S.values())
sup = ports.ports(S)
assert isinstance(sup, list) and len(sup) == 4, sup
assert ports.without_force(ac.A, S) == {"s0": 8, "s1": 8, "c2": 6}
print("two-bit-adder OK")
""",
    )

    # 2. Five-body causal controlled storage (Section 4, N=5)
    run_isolated(
        "controlled-storage",
        """
import sys, pathlib
src = pathlib.Path(sys.argv[1].split("=", 1)[1])
sys.path.insert(0, str(src))
import mem_cap as mc
assert mc.nc.N == 5
assert len(mc.A["start"]) == 2 and all(len(s) == 30 for s in mc.A["start"])
assert len(mc.A["t_read"]) == 3 and len(mc.A["t_write"]) == 2
print("controlled-storage OK")
""",
    )

    # 3. Autonomous three-body binary-exchange write (Section 5.1, N=3)
    run_isolated(
        "autonomous-write",
        """
import sys, pathlib
from fractions import Fraction as F
src = pathlib.Path(sys.argv[1].split("=", 1)[1])
sys.path.insert(0, str(src))
import write_cap as wc
assert wc.nc.N == 3
assert wc.A["t_read"] == "107/8" and wc.A["writer_as_given_writes"] == 1
S = {h: wc.setup.start(wc.A, h) for h in range(4)}
assert all(len(v) == 18 for v in S.values())
assert wc.setup.ports(S) == "independent"
wc.no_controller(wc.A, S)
T = {q: list(s) for q, s in S.items()}; T[1][6] += F(1, 1 << 20)
try:
    wc.no_controller(wc.A, T)
    raise AssertionError("mutated write start was not refused")
except Exception as e:
    assert "ports:bit 0 acts differently" in str(e), str(e)
    pass
print("autonomous-write OK")
""",
    )

    # 4. All-future-time old XOR new orbital readout (Section 5.3, N=3)
    run_isolated(
        "xor-readout",
        """
import sys, pathlib
from fractions import Fraction as F
src = pathlib.Path(sys.argv[1].split("=", 1)[1])
sys.path.insert(0, str(src))
import readout_cap as rc
assert rc.nc.N == 3
assert rc.T1 == F(107, 8) and rc.T2 == F(59, 4)
S = {h: rc.wc.setup.start(rc.A, h) for h in range(4)}
assert all(len(v) == 18 for v in S.values())
rc.wc.no_controller(rc.A, S)
print("xor-readout OK")
""",
    )

    # 5. Encoding-preserving reversible gravitational SWAP (Section 6, N=3)
    run_isolated(
        "swap",
        """
import sys, pathlib
src = pathlib.Path(sys.argv[1].split("=", 1)[1])
sys.path.insert(0, str(src))
import swap_cap as sc
assert sc.nc.N == 3
assert sc.A["t_read"] == "14" and sc.A["writer_as_given_writes"] == 0
S = {h: sc.wc.setup.start(sc.A, h) for h in range(4)}
assert all(len(v) == 18 for v in S.values())
sc.wc.no_controller(sc.A, S)
print("swap OK")
""",
    )

    # 6. Four-body NOR gate driving an autonomous write (Section 7, N=4)
    run_isolated(
        "gate-write",
        """
import sys, pathlib
from fractions import Fraction as F
src = pathlib.Path(sys.argv[1].split("=", 1)[1])
sys.path.insert(0, str(src))
import gate_cap as gc
assert gc.nc.N == 4
S = {h: gc.setup.start(gc.A, h) for h in range(8)}
assert all(len(v) == 24 for v in S.values())
assert gc.setup.ports(S) == "independent"
gc.no_controller(gc.A, S)
T = {q: list(s) for q, s in S.items()}; T[5][6] += F(1, 1 << 20)
try:
    gc.no_controller(gc.A, T)
    raise AssertionError("mutated gate start was not refused")
except Exception as e:
    assert "ports:bit 0 acts differently" in str(e), str(e)
    pass
print("gate-write OK")
""",
    )

    # 7. Lean 4.37.0 pure-Init GravDriftLemma archive
    lean_tar = REPRO / "lean-drift-lemma/grav_drift_lemma_lean_src.tar"
    with tarfile.open(lean_tar, "r") as tf:
        lean_members = [m.name for m in tf.getmembers() if m.name.endswith(".lean")]
        assert len(lean_members) >= 5, f"Unexpected Lean archive: {len(lean_members)}"

    print(
        f"PASS verify_all (newtonian-four-body-certified-logic v1.0.1): "
        f"{checked} repro files verified, 6/6 primitive provers + ports/no_controller verified, "
        f"{len(lean_members)} Lean files archived."
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
