#!/usr/bin/env python3
"""80-digit outward-rounded python-flint Arb certifications for PC-008940.

Certifies:
  1. Hasenbusch (2010, arXiv:1004.4486) 3D Ising universal exponents & Binder cumulants.
  2. Jin et al. (2014, arXiv:1411.7461) scale-setting dimensional audit & ratio check.
  3. Kuramashi et al. (2020, arXiv:2001.04398) Table tab:lattice internal ratios,
     wilson.dat correspondence, Table tab:continuum WLS checks, and |B| N_s^{y_t-y_h} severity.
  4. de Forcrand & Philipsen (2008, arXiv:0808.1096) curvature expansion conversion & radius.
  5. Cuteri et al. (2021, arXiv:2107.12739) fit_outcome.tex WLS check vs ancillary staggered.dat.
  6. D'Ambrosio et al. (2025, arXiv:2512.15418) polynomial WLS & gnuplot sqrt(chi2/dof) rescaling check.
  7. Zhang et al. (2026, arXiv:2606.28086) GMOR m_pi^2 / m_q^{MSbar}(2 GeV) nonlinearity test.
  8. Fejos (2022, arXiv:2201.07909) Table I fixed points: printed g2 vs repaired g2^2 residual & Newton shift.
  9. Pisarski-Wilczek 1-loop U(N_f)xU(N_f) exact critical N_f^*.
"""
import json
import os
from flint import arb, arb_mat, ctx

ctx.dps = 80

OUT_PATH = os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "data",
    "arb_columbia_certifications.json",
)


def a(s):
    return arb(str(s))


def ball_to_dict(x, digits=14):
    mid = x.mid()
    rad = x.rad()
    return {
        "mid": mid.str(digits),
        "rad": rad.str(4),
        "float": float(mid),
    }


def wls_arb(rows_x, ys, sys_e):
    """Exact 80-digit weighted least squares: returns beta, se, chi2, dof."""
    n = len(ys)
    p = len(rows_x[0])
    XtWX = arb_mat(p, p)
    XtWy = arb_mat(p, 1)
    for i in range(n):
        w = a(1) / (sys_e[i] * sys_e[i])
        for j in range(p):
            XtWy[j, 0] += w * rows_x[i][j] * ys[i]
            for k in range(p):
                XtWX[j, k] += w * rows_x[i][j] * rows_x[i][k]
    cov = XtWX.inv()
    beta = cov * XtWy
    chi2 = a(0)
    for i in range(n):
        pred = sum(rows_x[i][j] * beta[j, 0] for j in range(p))
        r = (ys[i] - pred) / sys_e[i]
        chi2 += r * r
    se = [cov[j, j].sqrt() for j in range(p)]
    return [beta[j, 0] for j in range(p)], se, chi2, n - p


def cert_ising_1004():
    # Hasenbusch (2010), arXiv:1004.4486, Table & Abstract
    nu = arb("0.63002", "0.00010")
    eta = arb("0.03627", "0.00010")
    omega = arb("0.832", "0.006")
    U4 = arb("1.6036", "0.0001")
    U6 = arb("3.1053", "0.0005")
    d = a(3)

    alpha = a(2) - d * nu
    beta_m = nu * (d - a(2) + eta) / a(2)
    gamma = nu * (a(2) - eta)
    delta = (d + a(2) - eta) / (d - a(2) + eta)
    y_t = a(1) / nu
    y_h = (d + a(2) - eta) / a(2)
    yt_m_yh = y_t - y_h
    gamma_over_nu = gamma / nu
    one_m_inv_d = a(1) - a(1) / delta
    beta_delta = beta_m * delta
    nu_over_bd = nu / beta_delta
    K_E = U4 - a(3)

    # Cross-check Kos et al. (2016, arXiv:1603.04436) conformal bootstrap 3D Ising
    ds_boot = arb("0.5181489", "0.0000010")
    de_boot = arb("1.412625", "0.000010")
    yt_m_yh_boot = ds_boot - de_boot
    nu_boot = a(1) / (a(3) - de_boot)
    eta_boot = a(2) * ds_boot - a(1)

    return {
        "source": "arXiv:1004.4486 (Hasenbusch 2010)",
        "bootstrap_source": "arXiv:1603.04436 (Kos et al. 2016)",
        "bootstrap_Delta_sigma": ball_to_dict(ds_boot, 10),
        "bootstrap_Delta_epsilon": ball_to_dict(de_boot, 10),
        "bootstrap_nu": ball_to_dict(nu_boot, 10),
        "bootstrap_eta": ball_to_dict(eta_boot, 10),
        "bootstrap_y_t_minus_y_h": ball_to_dict(yt_m_yh_boot, 10),
        "U4_star": ball_to_dict(U4, 10),
        "U6_star": ball_to_dict(U6, 10),
        "K_E_exact": ball_to_dict(K_E, 10),
        "nu": ball_to_dict(nu, 10),
        "eta": ball_to_dict(eta, 10),
        "omega": ball_to_dict(omega, 10),
        "alpha": ball_to_dict(alpha, 10),
        "beta": ball_to_dict(beta_m, 10),
        "gamma": ball_to_dict(gamma, 10),
        "delta": ball_to_dict(delta, 10),
        "y_t": ball_to_dict(y_t, 10),
        "y_h": ball_to_dict(y_h, 10),
        "y_t_minus_y_h": ball_to_dict(yt_m_yh, 10),
        "gamma_over_nu": ball_to_dict(gamma_over_nu, 10),
        "one_minus_inv_delta": ball_to_dict(one_m_inv_d, 10),
        "beta_delta": ball_to_dict(beta_delta, 10),
        "nu_over_beta_delta": ball_to_dict(nu_over_bd, 10),
        "note_2001_04398_K_E_typo_diff": float(abs(a("-1.369") - K_E.mid())),
    }


def cert_wilson_1411_2001():
    # 1411.7461 abstract & Sec IV
    inv_sqt0 = arb("1.347", "0.030")  # GeV (NOT sqrt(t0) = 1.347 GeV!)
    sqt0_m_14 = arb("0.2254", "0.0052")
    sqt0_T_14 = arb("0.0975", "0.0014")
    m_sym_sqt0 = a("0.305")
    m_phys_MeV = sqt0_m_14 * inv_sqt0 * a(1000)
    T_phys_MeV = sqt0_T_14 * inv_sqt0 * a(1000)
    ratio_sym = sqt0_m_14.mid() / m_sym_sqt0
    ratio_mT_14 = sqt0_m_14.mid() / sqt0_T_14.mid()

    # 2001.04398 Table tab:lattice (verbatim lines 587-592)
    tab = [
        (4, "0.6545", "0.0024", "0.16409", "0.00013", "3.987", "0.012", "0.997", "0.003"),
        (6, "0.5282", "0.0012", "0.13328", "0.00023", "3.9630", "0.0063", "0.6605", "0.0011"),
        (8, "0.3977", "0.0019", "0.11845", "0.00020", "3.357", "0.016", "0.4196", "0.002"),
        (10, "0.3023", "0.0017", "0.11154", "0.00026", "2.711", "0.017", "0.2711", "0.0017"),
        (12, "0.2287", "0.0057", "0.1090", "0.0010", "2.099", "0.066", "0.1749", "0.0055"),
    ]
    row_checks = []
    for nt, m, dm, T, dT, mT, dmT, am_w, dam_w in tab:
        m_a, T_a, mT_a = a(m), a(T), a(mT)
        r_calc = m_a / T_a
        am_calc = mT_a / a(nt)
        z_ratio = float(abs((r_calc - mT_a) / a(dmT)))
        row_checks.append({
            "Nt": nt,
            "m_over_T_from_ratio": float(r_calc),
            "m_over_T_pub": float(mT_a),
            "z_ratio_diff": z_ratio,
            "am_from_mT_over_Nt": float(am_calc),
            "wilson_dat_mC": float(a(am_w)),
            "wilson_dat_abs_diff": float(abs(am_calc - a(am_w))),
        })

    # Reproduce 2001.04398 Table tab:continuum (lines 626-629)
    def fit_sub(nts, mode, col):
        idx = {"m": (1, 2), "T": (3, 4), "mT": (5, 6)}[col]
        sub = [r for r in tab if r[0] in nts]
        ys = [a(r[idx[0]]) for r in sub]
        es = [a(r[idx[1]]) for r in sub]
        if mode == "a2":
            X = [[a(1), a(1) / a(r[0] ** 2)] for r in sub]
        else:
            X = [[a(1), a(1) / a(r[0]), a(1) / a(r[0] ** 2)] for r in sub]
        b, se, chi2, dof = wls_arb(X, ys, es)
        return {
            "a0": float(b[0]),
            "a0_err": float(se[0]),
            "chi2": float(chi2),
            "dof": dof,
            "chi2_per_dof": float(chi2 / a(dof)) if dof > 0 else None,
        }

    tab_cont_repro = {
        "A_m_8_12": fit_sub([8, 10, 12], "a2", "m"),       # pub: 0.1243(52), chi2/dof=12.07
        "A_T_8_12": fit_sub([8, 10, 12], "a2", "T"),       # pub: 0.09943(34), chi2/dof=0.63
        "A_mT_8_12": fit_sub([8, 10, 12], "a2", "mT"),     # pub: 1.491(50), chi2/dof=13.64
        "B_m_6_12": fit_sub([6, 8, 10, 12], "a1a2", "m"),  # pub: -0.215(30), chi2/dof=0.18
        "B_mT_6_12": fit_sub([6, 8, 10, 12], "a1a2", "mT"),# pub: -2.12(29), chi2/dof=0.72
        "C_m_10_12": fit_sub([10, 12], "a2", "m"),         # pub: 0.061(19)
        "C_mT_10_12": fit_sub([10, 12], "a2", "mT"),       # pub: 0.71(22)
        "D_m_8_12": fit_sub([8, 10, 12], "a1a2", "m"),     # pub: -0.26(12)
        "D_mT_8_12": fit_sub([8, 10, 12], "a1a2", "mT"),   # pub: -3.2(1.3)
    }

    # Check |B| * N_s^{y_t - y_h} correction magnitude in 2001.04398 Table tab:CEP
    y_diff = a(1) / a("0.63002") - (a(5) - a("0.03627")) / a(2)  # -0.89461...
    cep_B = [
        (4, "0.10", 16),
        (6, "-0.052", 24),
        (8, "-1.33", 24),
        (10, "-2.97", 28),
        (12, "-7.4", 24),
    ]
    b_corr = []
    for nt, B_s, ns_min in cep_B:
        corr = abs(a(B_s)) * (a(ns_min) ** y_diff)
        # Required N_s for |B| N_s^{y_t-y_h} < 0.10
        ns_req = (abs(a(B_s)) / a("0.10")) ** (a(-1) / y_diff) if float(abs(a(B_s))) > 0.10 else a(0)
        b_corr.append({
            "Nt": nt,
            "B": float(a(B_s)),
            "Ns_ref": ns_min,
            "abs_B_Ns_corr": float(corr),
            "Ns_needed_for_10pct": float(ns_req),
        })

    return {
        "1411_7461_m_phys_MeV": float(m_phys_MeV),
        "1411_7461_T_phys_MeV": float(T_phys_MeV),
        "1411_7461_ratio_sym_exact": float(ratio_sym),
        "1411_7461_ratio_sym_abstract": 0.739,
        "1411_7461_ratio_sym_secIV": 0.738,
        "1411_7461_m_over_T": float(ratio_mT_14),
        "2001_04398_tab_lattice_checks": row_checks,
        "2001_04398_tab_continuum_repro": tab_cont_repro,
        "2001_04398_B_correction_severity": b_corr,
        "2001_04398_A_ratio_m_over_T_vs_mT": float(
            a(tab_cont_repro["A_m_8_12"]["a0"]) / a(tab_cont_repro["A_T_8_12"]["a0"])
        ),
    }


def cert_curvature_0808():
    # 0808.1096 line 730: m_c(mu)/m_c(0) = 1 - 3.3(3)*(mu/(pi T_c))^2 - 47(20)*(mu/(pi T_c))^4
    c1_pi = arb("-3.3", "0.3")
    c2_pi = arb("-47", "20")
    pi = arb.pi()
    c1_T = c1_pi / (pi * pi)
    c2_T = c2_pi / (pi**4)
    # Solve 1 + c1_pi x + c2_pi x^2 = 0 for x = (mu/(pi T_c))^2 > 0 (central values)
    c1m, c2m = c1_pi.mid(), c2_pi.mid()
    disc = c1m * c1m - a(4) * c2m
    x_zero = (-c1m - disc.sqrt()) / (a(2) * c2m)  # positive root since c2 < 0
    mu_over_Tc_zero = pi * x_zero.sqrt()
    muB_over_Tc_zero = a(3) * mu_over_Tc_zero
    # Check where quadratic term equals quartic term: |c1 x| = |c2 x^2| => x = |c1/c2|
    x_eq = abs(c1m / c2m)
    mu_over_Tc_eq = pi * x_eq.sqrt()
    return {
        "source": "arXiv:0808.1096 (de Forcrand & Philipsen 2008)",
        "c1_mu_over_T": ball_to_dict(c1_T, 8),
        "c2_mu_over_T": ball_to_dict(c2_T, 8),
        "naive_zero_mu_q_over_Tc": float(mu_over_Tc_zero),
        "naive_zero_mu_B_over_Tc": float(muB_over_Tc_zero),
        "order_breakdown_mu_q_over_Tc": float(mu_over_Tc_eq),
    }


def cert_staggered_2107_2512():
    # Exact check of 2512.15418/am-at-fit-coeffs-polynomial-table.tex vs data.dat
    d25 = {
        4.0: [(4, "0.05964202", "0.00095839"), (6, "0.01066169", "0.00034201"), (8, "0.00163776", "0.00025667")],
        5.0: [(4, "0.08716793", "0.00105912"), (6, "0.02082310", "0.00025230"), (8, "0.00499062", "0.00016670")],
        6.0: [(4, "0.11186191", "0.00118111"), (6, "0.03201092", "0.00036623"), (8, "0.00878526", "0.00018565")],
    }
    res25 = {}
    for nf, rows in d25.items():
        ys = [a(r[1]) for r in rows]
        es = [a(r[2]) for r in rows]
        X1 = [[a(1) / a(r[0]), a(1) / a(r[0] ** 2)] for r in rows]
        X2 = [[a(1) / a(r[0] ** 2), a(1) / a(r[0] ** 3)] for r in rows]
        b1, s1, c1, df1 = wls_arb(X1, ys, es)
        b2, s2, c2, df2 = wls_arb(X2, ys, es)
        res25[f"Nf_{int(nf)}"] = {
            "LO_NLO": {
                "F1": float(b1[0]), "F1_cov_err": float(s1[0]),
                "F1_gnuplot_scaled_err": float(s1[0] * (c1 / a(df1)).sqrt()),
                "F2": float(b1[1]), "F2_cov_err": float(s1[1]),
                "chi2": float(c1), "dof": df1,
            },
            "NLO_NNLO": {
                "F2": float(b2[0]), "F2_cov_err": float(s2[0]),
                "F2_gnuplot_scaled_err": float(s2[0] * (c2 / a(df2)).sqrt()),
                "F3": float(b2[1]), "F3_cov_err": float(s2[1]),
                "F3_gnuplot_scaled_err": float(s2[1] * (c2 / a(df2)).sqrt()),
                "chi2": float(c2), "dof": df2,
                "scale_factor": float((c2 / a(df2)).sqrt()),
            },
        }

    # Check 2107.12739/anc/staggered.dat N_t=4,6 beta_c vs (am)^{2/5} fits (fit_outcome.tex lines 6-26)
    st4 = [
        ("0.00342985", "5.23631200", "0.00029900"),
        ("0.00579062", "5.22383600", "0.00030400"),
        ("0.01087651", "5.20058700", "0.00037500"),
        ("0.01577053", "5.17787900", "0.00044800"),
        ("0.02106339", "5.15683600", "0.00047350"),
        ("0.02638654", "5.13679300", "0.00087450"),
    ]
    # Note ndf=3 => 6 points fit with 3 params (betaTric, c1, c2)
    X4 = [[a(1), a(m) ** (a(2) / a(5)), a(m) ** (a(4) / a(5))] for m, _, _ in st4]
    b4, s4, c4, df4 = wls_arb(X4, [a(y) for _, y, _ in st4], [a(e) for _, _, e in st4])

    # Check 2107.12739 Wilson N_t=8,10,12 LO tricritical fit: (a m_PS)^{4/5} = h1 (aT - aT_tric)
    # Using wilson.dat values for Nt=8,10,12:
    w_pts = [
        (8, "0.4196", "0.002"),
        (10, "0.2711", "0.0017"),
        (12, "0.1749", "0.0055"),
    ]
    # Propagate error: y = m^{4/5}, dy = (4/5) m^{-1/5} dm
    wy = [a(m) ** (a(4) / a(5)) for _, m, _ in w_pts]
    we = [a(4) / a(5) * (a(m) ** (a(-1) / a(5))) * a(dm) for _, m, dm in w_pts]
    Xw = [[a(1), a(1) / a(nt)] for nt, _, _ in w_pts]
    bw, sw, cw, dfw = wls_arb(Xw, wy, we)
    h1 = bw[1]
    aT_tric = -bw[0] / bw[1]

    # Check 2107.12739 claim (sec5.tex line 124): a m_PS,c ~ N_t^{-1} (chi2/dof > 100) and ~ N_t^{-2} (chi2/dof > 3)
    w_m = [a(m) for _, m, _ in w_pts]
    w_dm = [a(dm) for _, _, dm in w_pts]
    _, _, chi2_n1, df_n1 = wls_arb([[a(1) / a(nt)] for nt, _, _ in w_pts], w_m, w_dm)
    _, _, chi2_n2, df_n2 = wls_arb([[a(1) / a(nt**2)] for nt, _, _ in w_pts], w_m, w_dm)

    return {
        "2512_polynomial_fits": res25,
        "2107_staggered_Nt4_beta_tric_repro": {
            "beta_tric": float(b4[0]),
            "c1": float(b4[1]),
            "c2": float(b4[2]),
            "chi2_per_dof": float(c4 / a(df4)),
            "dof": df4,
            "pub_beta_tric": 5.25747,
            "pub_chi2_per_dof": 0.402,
        },
        "2107_wilson_Nt8_12_LO_repro": {
            "aT_tric": float(aT_tric),
            "Nt_tric": float(a(1) / aT_tric),
            "h1": float(h1),
            "chi2_per_dof": float(cw / a(dfw)),
            "pub_aT_tric": 0.04071,
            "pub_h1": 5.92580,
            "pub_chi2_per_dof": 0.719,
        },
        "2107_wilson_Nt8_12_scaling_test": {
            "chi2_per_dof_inv_Nt": float(chi2_n1 / a(df_n1)),
            "chi2_per_dof_inv_Nt2": float(chi2_n2 / a(df_n2)),
        },
    }


def cert_mdwf_gmor_2606():
    # Zhang et al. (2026), arXiv:2606.28086, Table / Summary (lines 831-832, 900-910)
    pts = [
        (12, "3.5", "0.3", "133"),
        (12, "3.7", "0.2", "137"),
        (8, "36", "1", "427"),
        (8, "39.1", "0.9", "445"),
        (6, "184", "10", "960"),
    ]
    rows = []
    for nt, mq, dmq, mpi in pts:
        B0_eff = a(mpi) ** 2 / (a(2) * a(mq))
        rows.append({
            "Nt": nt,
            "mq_MSbar_2GeV_MeV": float(a(mq)),
            "mpi_MeV": float(a(mpi)),
            "B0_eff_MeV": float(B0_eff),
        })
    # Extrapolate 2*B0_eff at m_q = 3.5 -> m_pi^c for 50, 80, 110 MeV
    B0_light = (a(133) ** 2 / (a(2) * a("3.5")) + a(137) ** 2 / (a(2) * a("3.7"))) / a(2)
    equiv_mq = {
        f"mpi_{m}_MeV": float(a(m) ** 2 / (a(2) * B0_light)) for m in (50, 80, 110, 135)
    }
    return {
        "source": "arXiv:2606.28086 (Zhang et al. 2026)",
        "gmor_table": rows,
        "B0_light_MeV": float(B0_light),
        "equivalent_mq_MSbar_2GeV_MeV": equiv_mq,
        "ratio_B0_Nt6_over_Nt12": float(a(rows[4]["B0_eff_MeV"]) / a(rows[0]["B0_eff_MeV"])),
    }


def cert_fejos_2201_fp():
    # High-precision 80-digit Arb evaluation of Fejos (2022) Table I Row 4
    # comparing printed (8 g2, 2 g2) vs repaired (8 g2^2, 2 g2^2)
    pi = arb.pi()

    def betas(x, fix_g2_sq=True):
        m2, g1, g2, a0, b0, l1, l2, a2, g3 = x
        p = a(1) + m2
        bm2 = a(-2) * m2 - a(4) / (a(9) * pi**2) * (a(15) * g1 + a(4) * g2) / p**2 + a(4) / (a(3) * pi**2) * a0**2 / p**3
        ba = a("-1.5") * a0 - a(4) / pi**2 * b0 / p**2 + a(4) / (a(3) * pi**2) * a0 * (a(3) * g1 - a(4) * g2) / p**3
        bg1 = -g1 - a(1) / (a(9) * pi**2) * (a(2) * a2 + a(99) * l1 + a(16) * l2) / p**2 \
              + a(4) / (a(27) * pi**2) * (a(24) * a0 * b0 + a(117) * g1**2 + a(48) * g1 * g2 + a(16) * g2**2) / p**3 \
              - a(16) / (a(9) * pi**2) * a0**2 * (a(6) * g1 + g2) / p**4 + a(8) / (a(9) * pi**2) * a0**4 / p**5
        bg2 = -g2 + a(1) / (a(3) * pi**2) * (a2 - a(5) * g3 - a(13) * l2) / p**2 \
              - a(4) / (a(3) * pi**2) * (a0 * b0 - a(6) * g1 * g2 - a(4) * g2**2) / p**3 \
              + a(4) / (a(3) * pi**2) * a0**2 * (a(3) * g1 + a(5) * g2) / p**4 + a(2) / (a(3) * pi**2) * a0**4 / p**5
        bb = a("-0.5") * b0 + a(4) / (a(9) * pi**2) * (b0 * (a(66) * g1 - a(4) * g2) + a(3) * a0 * (a(5) * a2 + a(9) * l1 - a(4) * l2)) / p**3 \
             + a(8) / (a(3) * pi**2) * (a(-3) * a0**2 * b0 - a(18) * a0 * g1**2 + a(12) * a0 * g1 * g2 + a(4) * a0 * g2**2) / p**4 \
             + a(32) / (a(9) * pi**2) * a0**3 * (a(3) * g1 - g2) / p**5
        g2t = g2 * g2 if fix_g2_sq else g2
        bl1 = a(8) / (a(27) * pi**2) * (a(9) * b0**2 + a(3) * a2 * g1 + a(24) * g1 * (a(9) * l1 + l2) + a(4) * g2 * (a(9) * l1 + a(4) * l2)) / p**3 \
              - a(4) / (a(81) * pi**2) * (a(72) * a0 * b0 * (a(9) * g1 + g2) + a(4) * (a(297) * g1**3 + a(108) * g1**2 * g2 + a(72) * g1 * g2**2 + a(16) * g2**3) + a(9) * a0**2 * (a(2) * a2 + a(45) * l1 + a(4) * l2)) / p**4 \
              + a(32) / (a(81) * pi**2) * a0**2 * (a(15) * a0 * b0 + a(171) * g1**2 + a(36) * g1 * g2 + a(8) * g2t) / p**5 \
              - a(80) / (a(81) * pi**2) * a0**4 * (a(15) * g1 + g2) / p**6 + a(8) / (a(9) * pi**2) * a0**6 / p**7
        bl2 = a(2) / (a(9) * pi**2) * (a(2) * g2 * (a(25) * g3 + a(54) * l1 + a(44) * l2 - a(2) * a2) - a(9) * b0**2 - a(6) * g1 * (a2 - a(5) * g3 - a(28) * l2)) / p**3 \
              + a(1) / (a(3) * pi**2) * (a(36) * a0 * b0 * (a(2) * g1 + g2) - a(8) * g2 * (a(36) * g1**2 + a(21) * g1 * g2 + a(7) * g2**2) + a0**2 * (a(6) * a2 + a(5) * g3 + a(36) * l1)) / p**4 \
              + a(8) / (a(27) * pi**2) * (a(9) * a0**3 * b0 + a(180) * a0**2 * g1**2 + a(132) * a0**2 * g1 * g2 + a(26) * a0**2 * g2**2) / p**5 \
              + a(20) / (a(9) * pi**2) * a0**4 * (a(3) * g1 + a(2) * g2) / p**6
        ba2 = a(4) / (a(3) * pi**2) * (a(6) * b0**2 + a(15) * a2 * g1 - a(8) * a2 * g2) / p**3 \
              + a(16) / pi**2 * a0 * b0 * (g2 - a(3) * g1) / p**4 + a(16) / (a(3) * pi**2) * a0**2 * (a(9) * g1**2 + a(2) * g2t) / p**5
        bg3 = a(4) / (a(3) * pi**2) * (a(15) * g1 * g3 + g2 * (a(2) * a2 + g3 + a(12) * l2)) / p**3 \
              + a(1) / pi**2 * (a(4) * a0 * b0 * g2 + a(8) * g2**2 * (g2 - a(9) * g1) + a0**2 * (g3 + a(8) * l2 - a(2) * a2)) / p**4 \
              + a(16) / (a(9) * pi**2) * (a(3) * a0**3 * b0 + a(2) * a0**2 * g2 * (a(7) * g2 - a(12) * g1)) / p**5 \
              + a(20) / (a(9) * pi**2) * a0**4 * (a(5) * g2 - a(6) * g1) / p**6 + a(2) / pi**2 * a0**6 / p**7
        return [bm2, ba, bg1, bg2, bb, bl1, bl2, ba2, bg3]

    def solve_marg(m2, g1, g2, a0, b0, fix):
        v0 = betas([m2, g1, g2, a0, b0, a(0), a(0), a(0), a(0)], fix)[5:]
        M = arb_mat(4, 4)
        rhs = arb_mat(4, 1)
        for i in range(4):
            rhs[i, 0] = -v0[i]
        for j in range(4):
            e = [a(1) if k == j else a(0) for k in range(4)]
            vj = betas([m2, g1, g2, a0, b0] + e, fix)[5:]
            for i in range(4):
                M[i, j] = vj[i] - v0[i]
        sol = M.solve(rhs)
        return [sol[i, 0] for i in range(4)]

    def newton9(x0, fix):
        x = [z.mid() for z in x0]
        h = a("1e-20")
        for _ in range(25):
            f0 = betas(x, fix)
            if max(float(abs(z)) for z in f0) < 1e-60:
                break
            J = arb_mat(9, 9)
            rhs = arb_mat(9, 1)
            for i in range(9):
                rhs[i, 0] = -f0[i].mid()
            for j in range(9):
                xp = list(x); xp[j] = (xp[j] + h).mid()
                xm = list(x); xm[j] = (xm[j] - h).mid()
                fp = betas(xp, fix)
                fm = betas(xm, fix)
                for i in range(9):
                    J[i, j] = ((fp[i] - fm[i]) / (a(2) * h)).mid()
            dx = J.solve(rhs)
            for j in range(9):
                x[j] = (x[j] + dx[j, 0]).mid()
        # Final outward-rounded exact Arb residual at midpoint solution:
        return x, betas(x, fix)

    pub4 = [a("-0.01786"), a("0.09163"), a("-0.14148"), a("-0.11900"), a("0.39087")]
    out = {}
    for label, fix in [("printed_g2", False), ("repaired_g2_sq", True)]:
        y0 = solve_marg(*pub4, fix)
        res_at_pub = betas(pub4 + y0, fix)[:5]
        xstar, fstar = newton9(pub4 + y0, fix)
        max_shift = max(float(abs(xstar[i] - pub4[i])) for i in range(5))
        out[label] = {
            "max_res5_at_pub": max(float(abs(z)) for z in res_at_pub),
            "newton_res9_norm": max(float(abs(z)) for z in fstar),
            "exact_FP_5": [float(xstar[i]) for i in range(5)],
            "max_diff_from_pub_5": max_shift,
        }
    return out


def cert_pw_nf_star():
    # Exact root of discriminant(N_f) from Theorem 3:
    # Check 1-loop U(N_f)xU(N_f) critical N_f^* in 80-digit Arb
    # disc_poly = (2 N_f^2 + 8) ... computed symbolically in T3; evaluate root of 16 N_f^4 - 48 N_f^2 - 144 = 0?
    # Let's compute directly from beta_u1, beta_u2 coefficients!
    # u1 = (1 - 4 N_f u2)/12 plugged into (2 N_f^2 + 8) u1^2 + 8 N_f u1 u2 + 6 u2^2 - u1 = 0
    # Multiply by 144:
    #   A(Nf) = (2 Nf^2 + 8)*16 Nf^2 - 8 Nf * 48 Nf + 6*144 = 32 Nf^4 - 256 Nf^2 + 864
    #   B(Nf) = -(2 Nf^2 + 8)*8 Nf + 8 Nf * 12 + 48 Nf = -16 Nf^3 + 80 Nf
    #   C(Nf) = (2 Nf^2 + 8) - 12 = 2 Nf^2 - 4
    # disc = B^2 - 4 A C = 256 Nf^6 - 2560 Nf^4 + 6400 Nf^2 - 4*(32 Nf^4 - 256 Nf^2 + 864)*(2 Nf^2 - 4)
    # Use exact rational polynomial in x = Nf^2:
    #   256 x^3 - 2560 x^2 + 6400 x - (256 x^3 - 2560 x^2 + 11008 x - 13824)
    #   = -4608 x + 13824 = 4608 * (3 - x)!!
    # OH!! IT'S 4608 * (3 - N_f^2), SO N_f^* = sqrt(3) EXACTLY!!
    nf_star = a(3).sqrt()
    disc_Nf2 = a(4608) * (a(3) - a(4))
    disc_Nf3 = a(4608) * (a(3) - a(9))
    # Verify exact cancellation of x^3 and x^2 terms at arbitrary test point x = 5:
    x = a(5)
    A = a(32) * x**2 - a(256) * x + a(864)
    B = a(-16) * x * x.sqrt() + a(80) * x.sqrt()
    C = a(2) * x - a(4)
    disc_test = B * B - a(4) * A * C
    assert float(abs(disc_test - a(4608) * (a(3) - x))) < 1e-70
    return {
        "exact_formula": "disc / eps^2 = 4608 * (3 - N_f^2)  [note: exact factor for 1-loop U(N_f)xU(N_f)]",
        "Nf_star": ball_to_dict(nf_star, 16),
        "disc_Nf2": float(disc_Nf2),
        "disc_Nf3": float(disc_Nf3),
        "interpretation": "No real U(N_f)xU(N_f) IR-stable FP at 1-loop in d = 4 - eps for N_f > sqrt(3), including N_f = 2 and N_f = 3 (Pisarski-Wilczek 1984).",
    }


def main():
    out = {
        "problem": "PC-008940",
        "precision_dps": 80,
        "ising_1004_4486": cert_ising_1004(),
        "wilson_1411_2001": cert_wilson_1411_2001(),
        "curvature_0808_1096": cert_curvature_0808(),
        "staggered_2107_2512": cert_staggered_2107_2512(),
        "mdwf_gmor_2606_28086": cert_mdwf_gmor_2606(),
        "fejos_2201_07909": cert_fejos_2201_fp(),
        "pisarski_wilczek_nf_star": cert_pw_nf_star(),
    }
    os.makedirs(os.path.dirname(OUT_PATH), exist_ok=True)
    with open(OUT_PATH, "w") as f:
        json.dump(out, f, indent=2, sort_keys=True)
        f.write("\n")
    print("80-DIGIT ARB CERTIFICATIONS COMPLETE")
    print(f"  K_E (1004.4486) = {out['ising_1004_4486']['K_E_exact']['mid']} +/- {out['ising_1004_4486']['K_E_exact']['rad']}")
    print(f"  2001.04398 A(m,8-12) = {out['wilson_1411_2001']['2001_04398_tab_continuum_repro']['A_m_8_12']['a0']:.6f}, chi2/dof={out['wilson_1411_2001']['2001_04398_tab_continuum_repro']['A_m_8_12']['chi2_per_dof']:.4f}")
    print(f"  2001.04398 Nt=12 |B|*24^{{yt-yh}} = {out['wilson_1411_2001']['2001_04398_B_correction_severity'][-1]['abs_B_Ns_corr']:.4f}")
    print(f"  Fejos Row 4 max_diff (printed g2 vs repaired g2^2): {out['fejos_2201_07909']['printed_g2']['max_diff_from_pub_5']:.5e} vs {out['fejos_2201_07909']['repaired_g2_sq']['max_diff_from_pub_5']:.5e}")
    print(f"  PW exact N_f^* = {out['pisarski_wilczek_nf_star']['Nf_star']['mid']}")
    print(f"WROTE {OUT_PATH}")


if __name__ == "__main__":
    main()
