# PC-1237 — Off-Mass-Shell 3D Nonlocal Permittivities in Metals

Independent partial result for [PC-1237 · First-principles QED or kinetic-theory derivation of off-mass-shell 3D nonlocal permittivities in metals](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1237), extending the accepted partial result in GitHub issue `#7591` (Yixiong Chen / `Schuture`, accepted 2026-12-26).

## Contents

- `proof.md` — Full proofs, derivations, numerical tables, and verbatim 5-paper errata audit (Theorems 1–4).
- `verify.py` — Self-contained symbolic (`sympy 1.14.0`), arbitrary-precision (`python-flint 0.9.0` 80-dps Arb, `mpmath 1.4.1` 60-dps), and numerical (`numpy 2.5.4`, `scipy 1.18.1`) verifier emitting canonical `SUMMARY_JSON`.
- `verify.sh` — Deterministic runner (`PYTHONDONTWRITEBYTECODE=1`, single-threaded BLAS/OMP).
- `tamper_test.py` — 20/20 adversarial tamper suite asserting exact expected failure substrings.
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
```

## License

Text and data: CC BY 4.0. Code: Apache-2.0.
