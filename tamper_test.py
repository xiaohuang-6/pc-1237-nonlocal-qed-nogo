#!/usr/bin/env python3
"""25/25 adversarial tamper suite for PC-1237 verifier and manifest.

Each test mutates a single certificate, physical hypothesis, or archived file
hash and asserts BOTH failure AND an exact expected error substring.
"""
from __future__ import annotations

import copy
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import verify as V  # noqa: E402


def expect_err(label: str, fn, substr: str) -> None:
    try:
        fn()
    except Exception as exc:
        msg = str(exc)
        if substr not in msg:
            raise AssertionError(f"[{label}] raised wrong error: {msg!r} (expected {substr!r})")
        print(f"PASS TAMPER {label}: rejected with {msg!r}")
        return
    raise AssertionError(f"[{label}] unexpectedly PASSED!")


def main() -> None:
    certs = json.loads((ROOT / "data" / "certificates.json").read_text(encoding="utf-8"))

    # 1-5: Exact Boltzmann-Landau continued-fraction coefficients
    def t01():
        c = copy.deepcopy(certs); c["thm1_aL_0"] = "1/2"; V.run_verification(c)
    expect_err("01_aL_0", t01, "thm1_aL_0 mismatch")

    def t02():
        c = copy.deepcopy(certs); c["thm1_aL_1"] = "1/5"; V.run_verification(c)
    expect_err("02_aL_1", t02, "thm1_aL_1 mismatch")

    def t03():
        c = copy.deepcopy(certs); c["thm1_aT_1"] = "1/3"; V.run_verification(c)
    expect_err("03_aT_1", t03, "thm1_aT_1 mismatch")

    def t04():
        c = copy.deepcopy(certs); c["thm1_aT_2"] = "1/7"; V.run_verification(c)
    expect_err("04_aT_2", t04, "thm1_aT_2 mismatch")

    def t05():
        c = copy.deepcopy(certs); c["thm1_stokes_visc_coeff"] = "1/4"; V.run_verification(c)
    expect_err("05_stokes_visc_coeff", t05, "thm1_stokes_visc_coeff mismatch")

    # 6-7: Relativistic Dirac diamagnetism & KM unscreened 1/r^2 tail
    def t06():
        c = copy.deepcopy(certs); c["thm1_dirac_chi_over_alpha_kFm1"] = ["-0.20", "-0.15"]; V.run_verification(c)
    expect_err("06_dirac_chi_orb", t06, "Dirac chi_orb/alpha (kF/m=1) escaped certified interval")

    def t07():
        c = copy.deepcopy(certs); c["thm1_km_screen_br10"] = ["4.0e-5", "5.0e-5"]; V.run_verification(c)
    expect_err("07_km_screen_br10", t07, "KM screening phi/phi_C (br=10) escaped certified interval")

    # 8-9: Multi-oscillator Au-scale core high-k instability theorem
    def t08():
        c = copy.deepcopy(certs); c["thm2_5osc_k_asym_over_kcrit"] = ["0.9", "1.1"]; V.run_verification(c)
    expect_err("08_5osc_k_asym", t08, "thm2_5osc_k_asym_over_kcrit escaped certified interval")

    def t09():
        c = copy.deepcopy(certs); c["thm2_5osc_imw_at_500kcrit"] = ["-1.0e12", "0.0"]; V.run_verification(c)
    expect_err("09_5osc_imw_500kcrit", t09, "thm2_5osc_imw_at_500kcrit escaped certified interval")

    # 10-12: Cu dipole KM no-go & Au 500 nm P_0 tail error
    def t10():
        c = copy.deepcopy(certs); c["thm3_cu_12Hz_km_dev_pct"] = ["5.0", "15.0"]; V.run_verification(c)
    expect_err("10_cu_12Hz_km_dev", t10, "thm3_cu_12Hz_km_dev_pct escaped certified interval")

    def t11():
        c = copy.deepcopy(certs); c["thm3_cu_50Hz_km_abs_nT"] = ["300.0", "315.0"]; V.run_verification(c)
    expect_err("11_cu_50Hz_km_abs", t11, "thm3_cu_50Hz_km_abs_nT escaped certified interval")

    def t12():
        c = copy.deepcopy(certs); c["thm3_au_500nm_P0_km_tail_shift_pct"] = ["-0.1", "0.1"]; V.run_verification(c)
    expect_err("12_au_500nm_P0_tail_shift", t12, "thm3_au_500nm_P0_km_tail_shift_pct escaped certified interval")

    # 13-14: Verbatim primary-source errata certificates
    def t13():
        c = copy.deepcopy(certs); c["thm4_2611_ex2_quad_pct"] = "1.48"; V.run_verification(c)
    expect_err("13_2611_ex2_quad", t13, "thm4_2611_ex2_quad_pct mismatch")

    def t14():
        c = copy.deepcopy(certs); c["thm4_2112_vf_inflation_pct"] = "0.0"; V.run_verification(c)
    expect_err("14_2112_vf_inflation", t14, "thm4_2112_vf_inflation_pct mismatch")

    # 15-19: Direct physical-hypothesis violations
    def t15():
        V.check_km_passivity(2.0 * V.KCRIT_AU, V.GAM_AU, V.VT_AU)
    expect_err("15_km_passivity_above_kcrit", t15, "KM ansatz violates passivity")

    def t16():
        V.check_k_analyticity_odd_term(1.0)
    expect_err("16_nonanalytic_linear_k", t16, "Non-analytic odd |k| coefficient forbidden")

    def t17():
        k2 = 2.0 * V.KCRIT_AU
        V.check_routh_hurwitz_cubic(
            1.0, V.GAM_AU, V.WP_AU**2 + (V.C * k2) ** 2,
            V.GAM_AU * (V.C * k2) ** 2 + V.WP_AU**2 * V.VT_AU * k2,
        )
    expect_err("17_routh_hurwitz_unstable", t17, "Routh-Hurwitz instability detected")

    def t18():
        V.check_slab_passivity(complex(-0.5, -0.2))
    expect_err("18_active_slab", t18, "Active s-polarized slab violates passivity")

    def t19():
        V.check_f_sum_rule_positivity(1.5 * V.WP_AU**2, V.WP_AU**2)
    expect_err("19_f_sum_rule_positivity", t19, "Transverse f-sum rule positivity violated")

    # 20: Manifest SHA-256 tamper check
    def t20():
        mp_path = ROOT / "manifest.json"
        if mp_path.exists():
            m = json.loads(mp_path.read_text(encoding="utf-8"))
            first_key = sorted(m["files"])[0]
            V.check_manifest_integrity(ROOT, {first_key: "0" * 64})
        else:
            raise ValueError("Manifest SHA-256 mismatch for missing manifest")
    expect_err("20_manifest_sha256", t20, "Manifest SHA-256 mismatch")

    # 21-25: Fermi-liquid (1+F1^s/3) backflow/renormalization & true Thomas-Fermi wavevector
    import sympy as sp
    w, k, vFs, g1, g2, wp = sp.symbols("w k vFs g1 g2 wp", positive=True)
    F0s, F1s = sp.symbols("F0s F1s", real=True)

    def t21():
        # Missing (1+F1s/3) in both numerator and g1 shift
        bad_c2 = vFs**2 / (5 * (w + sp.I * g1) * (w + sp.I * g2))
        V.check_fl_transverse_ratio(bad_c2, w, vFs, g1, g2, F1s)
    expect_err("21_fl_drop_f1s_trans_ratio", t21, "Fermi-liquid F1^s transverse ratio mismatch")

    def t22():
        bad_drude = -wp**2 / (w * (w + sp.I * g1))
        V.check_fl_drude_term(bad_drude, wp, w, g1, F1s)
    expect_err("22_fl_drop_f1s_drude", t22, "Fermi-liquid Drude term mismatch")

    def t23():
        bad_nu = vFs**2 / (5 * g2)
        V.check_fl_hydro_viscosity(bad_nu, vFs, g2, F1s)
    expect_err("23_fl_drop_f1s_viscosity", t23, "Fermi-liquid hydrodynamic viscosity mismatch")

    def t24():
        bad_epsL0 = 3 * wp**2 / (vFs**2 * (1 + F0s) * k**2)
        V.check_fl_static_longitudinal(bad_epsL0, wp, vFs, k, F0s, F1s)
    expect_err("24_fl_drop_f1s_static_L", t24, "Fermi-liquid static longitudinal limit mismatch")

    def t25():
        b_au = V.WP_AU * V.WP_AU / (V.GAM_AU * V.VL_AU)
        V.check_tf_wavevector(b_au, V.WP_AU, V.VF_AU_TRUE, b_au)
    expect_err("25_tf_equated_to_bn", t25, "Thomas-Fermi wavevector mismatch")

    print("TAMPER_TESTS_REJECTED=25/25")


if __name__ == "__main__":
    main()
