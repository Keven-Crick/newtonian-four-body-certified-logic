<!-- Copyright (c) 2026 Keven Crick -->
<!-- SPDX-License-Identifier: Apache-2.0 -->
# Rigorously Certified Logic, Storage, `SWAP`, and `NOR`-Driven Binary-Exchange Writes in Equal-Mass Newtonian Four-Body Dynamics

- **Author:** Keven Crick (`Independent Researcher`, `kevencrick@icloud.com`, ORCID `0009-0005-1705-5205`)
- **Version:** `1.0.1` (December 25, 2026) · **DOI:** [`10.5281/zenodo.25632513`](https://doi.org/10.5281/zenodo.25632513) (Concept DOI [`10.5281/zenodo.25632101`](https://doi.org/10.5281/zenodo.25632101)) · **License:** `Apache-2.0`
- **Contribution Badge:** `Rediscovery + Extension` (autonomous exchange writes, all-future-time `XOR`/`SWAP`, and `NOR`-into-write built on classical binary--single scattering, reversible logic, and Standish--Marchal escape theory); `Original Discovery` (concrete equal-mass open-ball certified trajectories for two-bit ripple-carry addition, causal light-probe storage, and multi-alphabet symbolic-orbit storage); `Formalization + Independent Verification` (pure-`Init` Lean `4.37.0` ordered-field companion to the slow-drift lemma)
- **Compounding Leverage:** Provides a unified, zero-dependency $128$-bit fixed-point order-$20$ interval-ODE certification framework (reproduced bit-identically across `x86_64` and `aarch64`) together with a machine-checked ordered-field slow-drift lemma, turning finite-time few-body enclosures into permanent all-future-time orbital guarantees.

## Overview

This manuscript bundle (`main.tex`, `references.bib`, `main.pdf`, `18` pages) rigorously certifies six dynamical primitives for logic, storage, state exchange, and gate-driven writing in the classical Newtonian $N$-body problem ($G = 1$, $N \in \{3, 4, 5\}$) without hard walls, external potentials, or phase-space contraction:

| Primitive | $N$ | Dim | Cases | Certified $\ell_\infty$ ball | Horizon | Fail-closed NCs | Verification scope |
|---|---:|---:|---:|---|---|---:|---|
| Two-bit ripple-carry adder | 4 | 24 | 16 | $2^{-16}$ | $t = 19603/512 \pm 2^{-10}$ | 16/16 | Dual-ISA (`x86_64 == aarch64`) |
| Causal controlled storage | 5 | 30 | 8 | $2^{-30}$ | $t \in \{11, 159/8, 63/2\} \pm 2^{-10}$ | 14/14 (+1 no-verdict) | Dual-ISA (`x86_64 == aarch64`) |
| Autonomous binary-exchange write | 3 | 18 | 4 | $2^{-25}$ | $t = 107/8 \pm 2^{-10}$ | 20/20 | Dual-ISA (`x86_64 == aarch64`) |
| All-future-time `XOR` orbital readout | 3 | 18 | 4 | $2^{-26}$ | $\forall\, t \ge 107/8$ | 15/15 | Dual-ISA + 242 Lean `4.37.0` thms |
| Encoding-preserving reversible `SWAP` | 3 | 18 | 4 | $2^{-26}$ | $\forall\, t \ge 14$ | 20/20 | Dual-ISA (`x86_64 == aarch64`) |
| Four-body `NOR` gate driving a write | 4 | 24 | 8 | $2^{-28}$ | $t = 11/4$; $19 \pm 2^{-10}$ | 29/29 | Dual-ISA (`x86_64 == aarch64`) |
| Companion multi-alphabet ASCII orbits | 3 | 12 | 3 | $2^{-301}$ to $2^{-193}$ | $t \in [401, 535]$ | 42/42 (+ joins) | `x86_64` zero-shared-code checker |

## Relation to Prior Art and Explicit Scope Limits

- **Prior art:** Explicitly credits Ilan Doron-Arad and Elchanan Mossel (2026, `arXiv:2612.22767`), who establish asymptotic PSPACE-hardness of the planar three-body problem (in Lean) via mutual deflections with exact rational inputs, alongside Fredkin & Toffoli (1982), Moore (1990), Svozil (2007), Aharonov et al. (1996), Landauer (1961), Bennett (1973), Heggie (1975), Hut & Bahcall (1983), Standish (1971), Marchal (1974), Nedialkov, Jackson & Corliss (1999), and Girard (2005).
- **What is not claimed:** No general circuit composability, signal standardization, or arbitrary-depth scaling law is established. The `NOR` gate outputs are unstandardized (three distinct `output = 0` phase-space states of carrier $P$), `NOR` is a threshold function with the sharp binary decision occurring during the exchange, and the four-body `NOR`-into-write theorem certifies instantaneous two-body unboundness at $t = 19$ rather than all-future-time escape. All constructions are single-use, tuned to the initial binary phase, and exclude mass perturbations. The pure-`Init` Lean `4.37.0` companion verifies all $242$ ordered-field algebraic and bootstrap steps while isolating five real-analysis/ODE hypotheses `(H1)--(H5)` explicitly.

## Contents

- `latex/main.tex` — Standalone LaTeX manuscript source with vector TikZ/`pgfplots` figures and exact dyadic parameter tables.
- `latex/references.bib` — Complete BibTeX bibliography ($26$ cited primary references with verified DOIs and arXiv IDs).
- `latex/main.pdf` — Compiled `18`-page manuscript (`0` LaTeX warnings, `0` overfull/underfull boxes, `0` Type-3 fonts, `0` embedded raster images).
- `repro/two-bit-adder/` — Four-body two-bit ripple-carry adder prover (`adder_cap.py`, `nbody_cap.py`, `ports.py`, `adder.json`, `check_float.py`).
- `repro/controlled-storage/` — Five-body causal controlled storage prover (`mem_cap.py`, `nbody_cap.py`, `apparatus.json`, `check_mem.py`, `controls_more.py`).
- `repro/autonomous-write/` — Three-body autonomous binary-exchange write prover (`write_cap.py`, `nbody_cap.py`, `setup.py`, `write.json`, `check_float.py`).
- `repro/xor-readout/` — All-future-time `old XOR new` orbital readout prover (`readout_cap.py`, `write_cap.py`, `nbody_cap.py`, `setup.py`, `write.json`, `check_float.py`).
- `repro/swap/` — Encoding-preserving reversible gravitational `SWAP` prover (`swap_cap.py`, `readout_cap.py`, `write_cap.py`, `nbody_cap.py`, `setup.py`, `write.json`, `check_float.py`).
- `repro/gate-write/` — Four-body `NOR` gate driving an autonomous write prover (`gate_cap.py`, `nbody_cap.py`, `setup.py`, `gate.json`, `check_float.py`).
- `repro/lean-drift-lemma/grav_drift_lemma_lean_src.tar` — Pure-`Init` Lean `4.37.0` ordered-field companion (`GravDriftLemma`, `242` theorems).
- `repro/verify_all.py` & `repro/SHA256SUMS` — Offline stdlib verifier checking `SHA256SUMS`, isolated startup/port-independence/`no_controller` checks across all `6` primitives, and the Lean archive.
- `LICENSE`, `.zenodo.json`, `CITATION.cff`, `SHA256SUMS` — Apache-2.0 license, archival/citation metadata, and strict SHA-256 manifest.
