# PC-1237 — Off-Mass-Shell 3D Nonlocal Permittivities in Metals

Independent partial result for [PC-1237 · First-principles QED or kinetic-theory derivation of off-mass-shell 3D nonlocal permittivities in metals](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1237), extending the accepted partial result in GitHub issue `#7591` (Yixiong Chen / `Schuture`, accepted 2026-12-26).

## Contents

- `proof.md` — Full proofs, derivations, numerical tables, and verbatim 5-paper errata audit (Theorems 1–4), citing `arXiv:2207.03810` (`EPL 139, 66001, 2022`) for the known plasma-limit collapse of the KM oscillating-dipole field over copper and `arXiv:2003.06619` (`Phys. Rev. Research 3, 023076, 2021`, Eq. (4)) for the Fermi-liquid dynamical shear viscosity.
- `verify.py` — Self-contained symbolic (`sympy 1.14.0`), arbitrary-precision (`python-flint 0.9.0` 80-dps Arb, `mpmath 1.4.1` 60-dps), and numerical (`numpy 2.5.4`, `scipy 1.18.1`) verifier emitting canonical `SUMMARY_JSON`, including exact symbolic ($\ell_{\max}=4$) and numerical ($\ell_{\max}=12$) Boltzmann–Landau matrix solves for nonzero $(F_0^s, F_1^s)$, true Thomas–Fermi ($k_{\mathrm{TF}} = \sqrt{3}\omega_p/v_F$) screening checks, the Drude positive-$\operatorname{Im} B_x^{(r)}$ counterexample (`50 Hz, h = 10 mm, x = 100 mm`), the `arXiv:2207.03810` spot-check, and consistency checks on `results_heavy.json`.
- `verify.sh` — Deterministic runner (`PYTHONDONTWRITEBYTECODE=1`, single-threaded BLAS/OMP).
- `compute_heavy.py` — Standalone script (Slurm-executed on 1 CPU core, ~65 s) reproducing the 150-point Cu oscillating-dipole scan, the full Matsubara-summed Au–Au Casimir pressure tables and tail-share percentages (bare and 5-oscillator passive Lorentz core), the degree-13 Au-scale core instability sweep, the finite-$T$ (3+1)D Dirac Landau-level check, and the real-space KM vs. true Thomas–Fermi screening / dressed-bubble checks.
- `results_heavy.json` — Output produced by `compute_heavy.py` (`elapsed_s` records wall-clock runtime; all numerical fields regenerate deterministically).
- `tamper_test.py` — 25/25 adversarial tamper suite asserting exact expected failure substrings (including dropping `1 + F_1^s/3` factors in Theorem 1(b) and equating `b_n` to `k_TF`).
- `data/certificates.json` — Exact rational and certified interval/numerical certificates verified by `verify.py`.
- `summary.json` — Canonical machine-readable summary extracted from `check_output.txt`.
- `check_output.txt` — Golden stdout of `bash verify.sh` (byte-identical across double-run and fresh remote clean clone).
- `trace/events.jsonl` — Redacted timestamped `pc-trace/1` session trajectory.
- `log.md` — Chronological development and self-correction log.
- `manifest.json` — `pc-manifest/1` SHA-256 and byte-size inventory.

## Reproducing

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
PYTHONDONTWRITEBYTECODE=1 python3 -B tamper_test.py
PYTHONDONTWRITEBYTECODE=1 python3 -B compute_heavy.py
```

## License

Text and data: CC BY 4.0. Code: Apache-2.0.
