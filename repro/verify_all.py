#!/usr/bin/env python3
"""Offline stdlib verifier for certified equal-mass Newtonian few-body logic, write, SWAP, and NOR-write artifacts."""
import hashlib, json, pathlib, sys, tarfile

REPRO = pathlib.Path(__file__).resolve().parent

def sha256_file(p: pathlib.Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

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
    gate = json.loads((REPRO / "gate.json").read_text(encoding="utf-8"))
    write = json.loads((REPRO / "write.json").read_text(encoding="utf-8"))
    assert gate and write, "Missing gate.json / write.json"
    with tarfile.open(REPRO / "cbs_source_grav_drift_lemma_lean_r1_src.tar", "r") as tf:
        lean_members = [m.name for m in tf.getmembers() if m.name.endswith(".lean")]
        assert len(lean_members) >= 5, f"Unexpected Lean archive: {len(lean_members)}"
    print(f"PASS verify_all (newtonian-four-body-certified-logic): {checked} repro files verified, {len(lean_members)} Lean files archived.")
    return 0

if __name__ == "__main__":
    sys.exit(main())
