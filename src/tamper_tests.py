#!/usr/bin/env python3
"""Schema/invariant validator (--validate-only) and 28 adversarial tamper tests for PC-008940."""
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
    with open(os.path.join(ROOT, "proof.md"), encoding="utf-8") as f:
        proof_md = f.read()
    with open(os.path.join(ROOT, "README.md"), encoding="utf-8") as f:
        readme_md = f.read()
    return proofs, arb_c, fss, err, proof_md, readme_md


def validate(proofs, arb_c, fss, err, proof_md, readme_md):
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
    bayes_rows = {r["model"]: r for r in fss["wilson_clover_continuum"]["sqt0_m_constrained_bayes"]}
    assert len(bayes_rows) == 9
    for name, r in bayes_rows.items():
        if r["a0_z_score"] < -2.0:
            assert r["valid_bound"] is False, f"{name} must not be marked valid_bound"
            assert r["withdrawn_bound_artifact"] is True, f"{name} must be marked withdrawn_bound_artifact"
            assert r["physical_m95_MeV"] is None, f"{name} must have null physical_m95_MeV"
            assert r["status"].startswith("withdrawn_negative_intercept"), f"{name} bad status"
        if r["dof"] > 0 and r["chi2_per_dof"] > 3.0:
            assert r["valid_bound"] is False, f"{name} poor fit must not be marked valid_bound"
            assert r["physical_m95_MeV"] is None, f"{name} poor fit must have null physical_m95_MeV"
    for wname in ("O_a1_Nt6_12", "O_a1_Nt8_12", "O_a1a2_Nt6_12"):
        assert bayes_rows[wname]["a0_z_score"] < -7.0
        assert bayes_rows[wname]["valid_bound"] is False
        assert bayes_rows[wname]["physical_m95_MeV"] is None
    assert bayes_rows["O_a1_Nt6_12"]["chi2"] > 35.0
    assert bayes_rows["O_a2_Nt10_12"]["status"] == "dof0_untested_positive_interp"
    assert bayes_rows["O_a2_Nt10_12"]["physical_m95_MeV"] is None
    assert 120.0 < bayes_rows["O_a2_Nt10_12"]["conditional_dof0_m95_MeV"] < 130.0

    a2a_612 = {r["model"]: r for r in fss["wilson_clover_continuum"]["apples_to_apples_am_ps"]["Nt6_12"]}
    a2a_812 = {r["model"]: r for r in fss["wilson_clover_continuum"]["apples_to_apples_am_ps"]["Nt8_12"]}
    assert len(a2a_612) == 7
    assert len(a2a_812) == 5
    assert a2a_612["H0_tric_LO"]["chi2"] > 27.0
    assert a2a_612["H0_tric_LO"]["dof"] == 2
    assert a2a_612["H0_tric_LO"]["bic_weight"] < 1e-5
    assert a2a_612["H0_tric_LO"]["model_rejected"] is True
    assert 0.80 < a2a_812["H0_tric_LO"]["bic_weight"] < 0.82
    assert a2a_812["H1_cont_Oa2"]["bic_weight"] < 0.01
    assert 0.0 < a2a_812["H1_cont_Oa1"]["m_over_T_cont"] < 0.05
    assert 0.09 < a2a_812["H1_cont_Oa1"]["p0_se"] < 0.11

    inv = fss["staggered_tricritical"]["mui_cutoff_inversion"]
    assert len(inv) == 11
    assert all(r["diff"] > 0 for r in inv if r["Nt"] == 4)
    assert all(r["diff"] < 0 for r in inv if r["Nt"] in (6, 8))
    for gkey in ("global_mui0_2107", "global_mui0_2512_upd", "global_mui027_2512"):
        g = fss["staggered_tricritical"][gkey]
        for mkey in ("poly_6p", "tric_6p", "tric_5p"):
            assert g[mkey]["chi2_per_dof"] > 3.0, f"{gkey}.{mkey} expected chi2/dof > 3"
            assert g[mkey]["strongly_rejected"] is True, f"{gkey}.{mkey} must be strongly_rejected"
    assert fss["staggered_tricritical"]["global_mui0_2107"]["poly_6p"]["physical_pos_slope_Nf3"] is False
    assert fss["staggered_tricritical"]["global_mui0_2512_upd"]["poly_6p"]["physical_pos_slope_Nf3"] is False

    cb = fss["fss_binder_diagnostics"]["crossing_bias_Nt12_B_minus7p4"]
    assert cb["source_retains_B_on_Ns_24_28_32"] is True
    assert cb["omit_B_bias_applies_to_2001_04398"] is False
    assert 1.0 < cb["exact_pair_24_32_sigma"] < 1.2
    assert 2.7 < cb["exact_pair_16_24_sigma"] < 2.9
    assert abs(cb["omit_B_mean_bias_betaE"]) > 0.008
    assert cb["omit_B_rms_betaE"] > 5.0 * cb["include_B_rms_betaE"]
    assert cb["exact_pair_16_24_dbeta"] > 0.01
    assert -0.45 < cb["exact_pair_16_24_K"] < -0.30
    assert len(fss["cross_action_compilation"]) == 14

    assert err["problem"] == "PC-008940"
    assert len(err["errata"]) == 13
    assert all(e["id"] != "E9" for e in err["errata"]), "E9 must not appear as active erratum"
    assert len(err["verified_consistent_audits"]) == 6
    assert sum(1 for e in err["errata"] if e["severity"] == "major") == 3

    # Documentation regression guards (Rev. 1 comment 8117158904 & Rev. 2 comment 8121792338)
    for tok in (
        "27.708", "838.137", "91.102", "0.021(98)", "112.5", "236.3", "146.1",
        "hep-ph/9311350", "Gavin, Gocksch", "results.tex", "already reported by",
        "N_s = 24, 28, 32", "1.11",
    ):
        assert tok in proof_md, f"proof.md missing required audit token {tok}"
    for forbidden in (
        "favor vanishing $m_c$",
        "favor vanishing m_c",
        "confirming finite-$N_t$ termination",
        "confirm termination of the first-order region",
        "yield 95% credible upper bounds of $1.99",
        "95% upper bounds give $4.7",
        "1.99\\,\\mathrm{MeV}",
        "4.67\\,\\mathrm{MeV}",
        "16.85\\,\\mathrm{MeV}",
        "threatens the Wilson-clover",
        "14 verbatim primary-source errata",
        "14 verbatim errata",
        "`E1`–`E14`",
        "`E4`–`E9`",
        "2.8` times the quoted",
    ):
        assert forbidden not in proof_md, f"proof.md contains withdrawn overclaim: {forbidden}"
        assert forbidden not in readme_md, f"README.md contains withdrawn overclaim: {forbidden}"


def tamper_cases(proofs, arb_c, fss, err, proof_md, readme_md):
    def mutate(obj, fn):
        c = copy.deepcopy(obj)
        fn(c)
        return c

    cases = [
        ("T01_wrong_problem_id", lambda: validate(mutate(proofs, lambda d: d.__setitem__("problem", "PC-0")), arb_c, fss, err, proof_md, readme_md)),
        ("T02_bimodal_B4_min_corrupt", lambda: validate(mutate(proofs, lambda d: d["theorem_1_ising_binder_mixing"].__setitem__("bimodal_B4_min_at_half", 3)), arb_c, fss, err, proof_md, readme_md)),
        ("T03_tricritical_V4_18un_slip", lambda: validate(mutate(proofs, lambda d: d["theorem_2_tricritical_phi6"].__setitem__("V4_at_critical_endpoint", "18*u_n")), arb_c, fss, err, proof_md, readme_md)),
        ("T04_PW_Nf_star_wrong", lambda: validate(mutate(proofs, lambda d: d["theorem_3_pisarski_wilczek_thooft"].__setitem__("nf_star_positive_roots", [2.5])), arb_c, fss, err, proof_md, readme_md)),
        ("T05_PW_disc_Nf3_sign_flip", lambda: validate(mutate(proofs, lambda d: d["theorem_3_pisarski_wilczek_thooft"].__setitem__("disc_at_Nf3", 27648.0)), arb_c, fss, err, proof_md, readme_md)),
        ("T06_fejos_O18_match_false", lambda: validate(mutate(proofs, lambda d: d["theorem_4_fejos_2201_audit"].__setitem__("O18_Wetterich_d3_exact_match", False)), arb_c, fss, err, proof_md, readme_md)),
        ("T07_fejos_cL_wrong", lambda: validate(mutate(proofs, lambda d: d["theorem_4_fejos_2201_audit"].__setitem__("c_L_Litim_d3", "1/(3*pi**2)")), arb_c, fss, err, proof_md, readme_md)),
        ("T08_arb_precision_downgrade", lambda: validate(proofs, mutate(arb_c, lambda d: d.__setitem__("precision_dps", 16)), fss, err, proof_md, readme_md)),
        ("T09_KE_typo_masked", lambda: validate(proofs, mutate(arb_c, lambda d: d["ising_1004_4486"]["K_E_exact"].__setitem__("float", -1.369)), fss, err, proof_md, readme_md)),
        ("T10_one_minus_inv_delta_slip", lambda: validate(proofs, mutate(arb_c, lambda d: d["ising_1004_4486"]["one_minus_inv_delta"].__setitem__("float", 0.80585)), fss, err, proof_md, readme_md)),
        ("T11_wilson_B_corr_understated", lambda: validate(proofs, mutate(arb_c, lambda d: d["wilson_1411_2001"]["2001_04398_B_correction_severity"][-1].__setitem__("abs_B_Ns_corr", 0.05)), fss, err, proof_md, readme_md)),
        ("T12_fejos_repaired_worse", lambda: validate(proofs, mutate(arb_c, lambda d: d["fejos_2201_07909"]["repaired_g2_sq"].__setitem__("max_diff_from_pub_5", 0.01)), fss, err, proof_md, readme_md)),
        ("T13_fejos_newton_unconverged", lambda: validate(proofs, mutate(arb_c, lambda d: d["fejos_2201_07909"]["repaired_g2_sq"].__setitem__("newton_res9_norm", 1e-4)), fss, err, proof_md, readme_md)),
        ("T14_wilson_BIC_winner_flipped", lambda: validate(proofs, arb_c, mutate(fss, lambda d: [r.__setitem__("bic_weight", 0.1) for r in d["wilson_clover_continuum"]["apples_to_apples_am_ps"]["Nt8_12"] if r["model"] == "H0_tric_LO"]), err, proof_md, readme_md)),
        ("T15_mui_inversion_erased", lambda: validate(proofs, arb_c, mutate(fss, lambda d: d["staggered_tricritical"]["mui_cutoff_inversion"][0].__setitem__("diff", -0.001)), err, proof_md, readme_md)),
        ("T16_poly_neg_slope_hidden", lambda: validate(proofs, arb_c, mutate(fss, lambda d: d["staggered_tricritical"]["global_mui0_2107"]["poly_6p"].__setitem__("physical_pos_slope_Nf3", True)), err, proof_md, readme_md)),
        ("T17_crossing_bias_hidden", lambda: validate(proofs, arb_c, mutate(fss, lambda d: d["fss_binder_diagnostics"]["crossing_bias_Nt12_B_minus7p4"].__setitem__("omit_B_mean_bias_betaE", 0.0)), err, proof_md, readme_md)),
        ("T18_errata_major_dropped", lambda: validate(proofs, arb_c, fss, mutate(err, lambda d: d["errata"][0].__setitem__("severity", "minor")), proof_md, readme_md)),
        ("T19_withdrawn_bound_reinstated", lambda: validate(proofs, arb_c, mutate(fss, lambda d: [r.update({"valid_bound": True, "physical_m95_MeV": 4.67}) for r in d["wilson_clover_continuum"]["sqt0_m_constrained_bayes"] if r["model"] == "O_a1_Nt8_12"]), err, proof_md, readme_md)),
        ("T20_bad_tric_LO_Nt6_12_hidden", lambda: validate(proofs, arb_c, mutate(fss, lambda d: [r.__setitem__("bic_weight", 0.5) for r in d["wilson_clover_continuum"]["apples_to_apples_am_ps"]["Nt6_12"] if r["model"] == "H0_tric_LO"]), err, proof_md, readme_md)),
        ("T21_global_poly_2107_rej_hidden", lambda: validate(proofs, arb_c, mutate(fss, lambda d: d["staggered_tricritical"]["global_mui0_2107"]["poly_6p"].__setitem__("strongly_rejected", False)), err, proof_md, readme_md)),
        ("T22_global_poly_2512_rej_hidden", lambda: validate(proofs, arb_c, mutate(fss, lambda d: d["staggered_tricritical"]["global_mui0_2512_upd"]["poly_6p"].__setitem__("strongly_rejected", False)), err, proof_md, readme_md)),
        ("T23_proof_md_missing_Nt6_12_tric_LO", lambda: validate(proofs, arb_c, fss, err, proof_md.replace("27.708", "0.000"), readme_md)),
        ("T24_proof_md_overclaim_reintroduced", lambda: validate(proofs, arb_c, fss, err, proof_md + "\nWilson-clover sequences favor vanishing $m_c$.\n", readme_md)),
        ("T25_E9_reinstated", lambda: validate(proofs, arb_c, fss, mutate(err, lambda d: d["errata"].append({"id": "E9", "severity": "moderate", "arxiv": "2001.04398", "file": "cepnf3_NT12.tex", "line": 476, "category": "x", "verbatim_excerpt": "x" * 10, "correction": "x" * 20})), proof_md, readme_md)),
        ("T26_2001_omit_B_bias_misapplied", lambda: validate(proofs, arb_c, mutate(fss, lambda d: d["fss_binder_diagnostics"]["crossing_bias_Nt12_B_minus7p4"].__setitem__("omit_B_bias_applies_to_2001_04398", True)), err, proof_md, readme_md)),
        ("T27_missing_GGP_1993_citation", lambda: validate(proofs, arb_c, fss, err, proof_md.replace("hep-ph/9311350", "removed"), readme_md)),
        ("T28_missing_2512_attribution", lambda: validate(proofs, arb_c, fss, err, proof_md.replace("already reported by", "first discovered by"), readme_md)),
    ]
    return cases


def main():
    proofs, arb_c, fss, err, proof_md, readme_md = load_all()
    validate(proofs, arb_c, fss, err, proof_md, readme_md)
    if "--validate-only" in sys.argv:
        print("SCHEMA_AND_INVARIANTS_VALIDATED=OK")
        return 0
    cases = tamper_cases(proofs, arb_c, fss, err, proof_md, readme_md)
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
