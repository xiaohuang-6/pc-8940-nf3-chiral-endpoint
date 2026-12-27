#!/usr/bin/env python3
"""Schema/invariant validator (--validate-only) and 18 adversarial tamper tests for PC-008940."""
import copy
import json
import math
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "data")


def load_all():
    with open(os.path.join(DATA, "chiral_proofs_results.json"), encoding="utf-8") as f:
        proofs = json.load(f)
    with open(os.path.join(DATA, "arb_columbia_certifications.json"), encoding="utf-8") as f:
        arb_c = json.load(f)
    with open(os.path.join(DATA, "continuum_fss_results.json"), encoding="utf-8") as f:
        fss = json.load(f)
    with open(os.path.join(DATA, "errata_ledger.json"), encoding="utf-8") as f:
        err = json.load(f)
    return proofs, arb_c, fss, err


def validate(proofs, arb_c, fss, err):
    assert proofs["problem"] == "PC-008940"
    assert proofs["theorem_1_ising_binder_mixing"]["hyperscaling_identities_verified"] is True
    assert proofs["theorem_1_ising_binder_mixing"]["bimodal_B4_min_at_half"] == 1
    assert proofs["theorem_1_ising_binder_mixing"]["bimodal_d2B4_dp2_at_half"] == 32
    assert proofs["theorem_2_tricritical_phi6"]["V4_at_critical_endpoint"] == "12*u_n"
    assert proofs["theorem_2_tricritical_phi6"]["r_c_over_r_1st"] == "12/5"
    assert proofs["theorem_2_tricritical_phi6"]["gmor_am_pi_exponent"] == "4/5"
    assert proofs["theorem_2_tricritical_phi6"]["upper_critical_dim_tricritical"] == 3
    assert proofs["theorem_3_pisarski_wilczek_thooft"]["wick_contractions_verified_Nf"] == [2, 3]
    assert abs(proofs["theorem_3_pisarski_wilczek_thooft"]["nf_star_positive_roots"][0] - math.sqrt(3.0)) < 1e-12
    assert proofs["theorem_3_pisarski_wilczek_thooft"]["disc_at_Nf2"] == -4608.0
    assert proofs["theorem_3_pisarski_wilczek_thooft"]["disc_at_Nf3"] == -27648.0
    assert proofs["theorem_4_fejos_2201_audit"]["O18_Wetterich_d3_exact_match"] is True
    assert proofs["theorem_4_fejos_2201_audit"]["c_L_Litim_d3"] == "1/(6*pi**2)"
    assert proofs["theorem_4_fejos_2201_audit"]["k_g_norm"] == "1"
    assert proofs["theorem_4_fejos_2201_audit"]["k_l_norm"] == "1"

    assert arb_c["problem"] == "PC-008940"
    assert arb_c["precision_dps"] == 80
    assert abs(arb_c["ising_1004_4486"]["K_E_exact"]["float"] - (-1.3964)) < 1e-6
    assert abs(arb_c["ising_1004_4486"]["y_t_minus_y_h"]["float"] - (-0.8946137587)) < 1e-6
    assert abs(arb_c["ising_1004_4486"]["one_minus_inv_delta"]["float"] - 0.7912315938) < 1e-6
    assert abs(arb_c["ising_1004_4486"]["bootstrap_y_t_minus_y_h"]["float"] - (-0.8944761)) < 1e-6
    assert abs(arb_c["ising_1004_4486"]["note_2001_04398_K_E_typo_diff"] - 0.0274) < 1e-6
    assert abs(arb_c["wilson_1411_2001"]["1411_7461_m_phys_MeV"] - 303.6138) < 1e-2
    assert abs(arb_c["wilson_1411_2001"]["1411_7461_ratio_sym_exact"] - 0.739016) < 1e-4
    assert all(r["z_ratio_diff"] < 0.25 for r in arb_c["wilson_1411_2001"]["2001_04398_tab_lattice_checks"])
    assert arb_c["wilson_1411_2001"]["2001_04398_B_correction_severity"][-1]["abs_B_Ns_corr"] > 0.43
    assert arb_c["staggered_2107_2512"]["2107_wilson_Nt8_12_scaling_test"]["chi2_per_dof_inv_Nt"] > 100.0
    assert arb_c["staggered_2107_2512"]["2512_polynomial_fits"]["Nf_4"]["NLO_NNLO"]["scale_factor"] < 0.25
    assert arb_c["fejos_2201_07909"]["repaired_g2_sq"]["max_diff_from_pub_5"] < 2e-4
    assert arb_c["fejos_2201_07909"]["printed_g2"]["max_diff_from_pub_5"] > 2e-3
    assert arb_c["fejos_2201_07909"]["repaired_g2_sq"]["newton_res9_norm"] < 1e-70
    assert abs(arb_c["pisarski_wilczek_nf_star"]["Nf_star"]["float"] - math.sqrt(3.0)) < 1e-12
    assert 0.98 < arb_c["mdwf_gmor_2606_28086"]["ratio_B0_Nt6_over_Nt12"] < 1.01

    assert fss["problem"] == "PC-008940"
    a2a_812 = {r["model"]: r for r in fss["wilson_clover_continuum"]["apples_to_apples_am_ps"]["Nt8_12"]}
    assert a2a_812["H0_tric_LO"]["bic_weight"] > 0.75
    assert a2a_812["H1_cont_Oa2"]["bic_weight"] < 0.01
    inv = fss["staggered_tricritical"]["mui_cutoff_inversion"]
    assert len(inv) == 11
    assert all(r["diff"] > 0 for r in inv if r["Nt"] == 4)
    assert all(r["diff"] < 0 for r in inv if r["Nt"] in (6, 8))
    assert fss["staggered_tricritical"]["global_mui0_2107"]["poly_6p"]["physical_pos_slope_Nf3"] is False
    assert fss["staggered_tricritical"]["global_mui0_2512_upd"]["poly_6p"]["physical_pos_slope_Nf3"] is False
    cb = fss["fss_binder_diagnostics"]["crossing_bias_Nt12_B_minus7p4"]
    assert abs(cb["omit_B_mean_bias_betaE"]) > 0.008
    assert cb["omit_B_rms_betaE"] > 5.0 * cb["include_B_rms_betaE"]
    assert cb["exact_pair_16_24_dbeta"] > 0.01
    assert -0.45 < cb["exact_pair_16_24_K"] < -0.30
    assert len(fss["cross_action_compilation"]) == 14

    assert err["problem"] == "PC-008940"
    assert len(err["errata"]) == 14
    assert len(err["verified_consistent_audits"]) == 6
    assert sum(1 for e in err["errata"] if e["severity"] == "major") == 3


def tamper_cases(proofs, arb_c, fss, err):
    def mutate(obj, fn):
        c = copy.deepcopy(obj)
        fn(c)
        return c

    cases = [
        ("T01_wrong_problem_id", lambda: validate(mutate(proofs, lambda d: d.__setitem__("problem", "PC-0")), arb_c, fss, err)),
        ("T02_bimodal_B4_min_corrupt", lambda: validate(mutate(proofs, lambda d: d["theorem_1_ising_binder_mixing"].__setitem__("bimodal_B4_min_at_half", 3)), arb_c, fss, err)),
        ("T03_tricritical_V4_18un_slip", lambda: validate(mutate(proofs, lambda d: d["theorem_2_tricritical_phi6"].__setitem__("V4_at_critical_endpoint", "18*u_n")), arb_c, fss, err)),
        ("T04_PW_Nf_star_wrong", lambda: validate(mutate(proofs, lambda d: d["theorem_3_pisarski_wilczek_thooft"].__setitem__("nf_star_positive_roots", [2.5])), arb_c, fss, err)),
        ("T05_PW_disc_Nf3_sign_flip", lambda: validate(mutate(proofs, lambda d: d["theorem_3_pisarski_wilczek_thooft"].__setitem__("disc_at_Nf3", 27648.0)), arb_c, fss, err)),
        ("T06_fejos_O18_match_false", lambda: validate(mutate(proofs, lambda d: d["theorem_4_fejos_2201_audit"].__setitem__("O18_Wetterich_d3_exact_match", False)), arb_c, fss, err)),
        ("T07_fejos_cL_wrong", lambda: validate(mutate(proofs, lambda d: d["theorem_4_fejos_2201_audit"].__setitem__("c_L_Litim_d3", "1/(3*pi**2)")), arb_c, fss, err)),
        ("T08_arb_precision_downgrade", lambda: validate(proofs, mutate(arb_c, lambda d: d.__setitem__("precision_dps", 16)), fss, err)),
        ("T09_KE_typo_masked", lambda: validate(proofs, mutate(arb_c, lambda d: d["ising_1004_4486"]["K_E_exact"].__setitem__("float", -1.369)), fss, err)),
        ("T10_one_minus_inv_delta_slip", lambda: validate(proofs, mutate(arb_c, lambda d: d["ising_1004_4486"]["one_minus_inv_delta"].__setitem__("float", 0.80585)), fss, err)),
        ("T11_wilson_B_corr_understated", lambda: validate(proofs, mutate(arb_c, lambda d: d["wilson_1411_2001"]["2001_04398_B_correction_severity"][-1].__setitem__("abs_B_Ns_corr", 0.05)), fss, err)),
        ("T12_fejos_repaired_worse", lambda: validate(proofs, mutate(arb_c, lambda d: d["fejos_2201_07909"]["repaired_g2_sq"].__setitem__("max_diff_from_pub_5", 0.01)), fss, err)),
        ("T13_fejos_newton_unconverged", lambda: validate(proofs, mutate(arb_c, lambda d: d["fejos_2201_07909"]["repaired_g2_sq"].__setitem__("newton_res9_norm", 1e-4)), fss, err)),
        ("T14_wilson_BIC_winner_flipped", lambda: validate(proofs, arb_c, mutate(fss, lambda d: [r.__setitem__("bic_weight", 0.1) for r in d["wilson_clover_continuum"]["apples_to_apples_am_ps"]["Nt8_12"] if r["model"] == "H0_tric_LO"]), err)),
        ("T15_mui_inversion_erased", lambda: validate(proofs, arb_c, mutate(fss, lambda d: d["staggered_tricritical"]["mui_cutoff_inversion"][0].__setitem__("diff", -0.001)), err)),
        ("T16_poly_neg_slope_hidden", lambda: validate(proofs, arb_c, mutate(fss, lambda d: d["staggered_tricritical"]["global_mui0_2107"]["poly_6p"].__setitem__("physical_pos_slope_Nf3", True)), err)),
        ("T17_crossing_bias_hidden", lambda: validate(proofs, arb_c, mutate(fss, lambda d: d["fss_binder_diagnostics"]["crossing_bias_Nt12_B_minus7p4"].__setitem__("omit_B_mean_bias_betaE", 0.0)), err)),
        ("T18_errata_major_dropped", lambda: validate(proofs, arb_c, fss, mutate(err, lambda d: d["errata"][0].__setitem__("severity", "minor")))),
    ]
    return cases


def main():
    proofs, arb_c, fss, err = load_all()
    validate(proofs, arb_c, fss, err)
    if "--validate-only" in sys.argv:
        print("SCHEMA_AND_INVARIANTS_VALIDATED=OK")
        return 0
    cases = tamper_cases(proofs, arb_c, fss, err)
    rejected = 0
    for name, fn in cases:
        try:
            fn()
            print(f"FAIL_NOT_REJECTED: {name}")
        except AssertionError:
            rejected += 1
    print(f"TAMPER_TESTS_REJECTED={rejected}/{len(cases)}")
    if rejected != len(cases):
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
