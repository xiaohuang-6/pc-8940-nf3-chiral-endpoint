# PC-008940: Continuum endpoint mass of a first-order region in three-flavor QCD

Partial-result direct-physics contribution advancing [PC-008940](https://openrsi.foundation/openrsi-physics/#commons/p/PC-008940) (`nuclear` / `hot-and-dense-qcd-matter`, `partially_resolved`, `E3`, `research_frontier`).

No synthetic toy-script audit is performed, and no third-party arXiv tarballs or `.tex` source files are redistributed.

## Summary of Certified Results

1. **Exact SymPy Theorems (`src/chiral_endpoint_proofs.py` -> `data/chiral_proofs_results.json`):**
   - **Theorem 1:** 3D Ising $Z_2$ hyperscaling ($1 - 1/\delta = 2(2-\eta)/(d+2-\eta)$, $\gamma/(\beta\delta) = 1 - 1/\delta$), exact bimodal Binder cumulant $B_4(p) = (-3p^2 + 3p - 1)/[p(p-1)]$ (unique minimum $1$ at $p = 1/2$, $B_4''(1/2) = 32$), KLS field-mixing $\mathcal{O}(L^{y_t - y_h})$ correction, and finite-size pairwise kurtosis crossing shifts ($\delta\beta_{\rm cross} \sim L^{-y_h}$, $K_{\rm cross} - K_E$).
   - **Theorem 2:** Mean-field $\phi^6$ tricritical scaling ($\phi_c^2 = 3u_n/(10w)$, $r_c = 9u_n^2/(20w) = \frac{12}{5} r_{\rm 1st}$, $h_c = \frac{3\sqrt{30}}{125} u_n^{5/2}/w^{3/2}$, $V^{(4)}(\phi_c) = 12 u_n > 0$), GMOR map $(a m_\pi^c)^{4/5} \propto aT - aT_{\rm tric}$, $d_u^{\rm tric}=3$ logarithmic caveat, and Roberge-Weiss evenness of $m_c(\mu)$.
   - **Theorem 3:** Explicit $N_f = 2, 3$ complex matrix Wick contractions deriving Pisarski-Wilczek 1-loop $d = 4 - \epsilon$ $U(N_f)_L \times U(N_f)_R$ $\beta$-functions identically, proving exact discriminant $\Delta/\epsilon^2 = 4608(3 - N_f^2)$ (critical $N_f^* = \sqrt{3}$; no real IR-stable FP for $N_f = 2, 3$), Heisenberg instability $\lambda_2$-eigenvalue $\epsilon(2 - N_f^2)/(N_f^2 + 4) < 0$, and symbolic verification of the cubic 't Hooft $N_f = 3$ mean-field scaling ($m_q^c \propto c^3/\lambda^2 \Rightarrow m_\pi^c \propto c^{3/2}/\lambda$, Gavin, Gocksch & Pisarski 1993, `arXiv:hep-ph/9311350`, *Phys. Rev. D* 49, R3079).
   - **Theorem 4:** Exact $O(18)$ Litim-regulated $d=3$ Wetterich LPA check matching Fejős (2022, `2201.07909`) uniquely to $c_L = 1/(6\pi^2)$, $k_g = k_l = 1$ across 5 monomial coefficients, plus loop-diagram vertex-degree proof catching two missing `^2` exponents (`E1`, `E2`).

2. **80-Digit Outward-Rounded Arb Certifications (`src/arb_columbia_certify.py` -> `data/arb_columbia_certifications.json`):**
   - Hasenbusch (`1004.4486`) & conformal bootstrap (`1603.04436`) 3D Ising constants ($K_E = -1.3964(1)$, $y_t - y_h = -0.89461(30)$ vs $-0.894476(11)$, $1 - 1/\delta = 0.79123(2)$).
   - Exact reproductions and consistency audits of `1411.7461`, `2001.04398` (`tab:lattice`, `tab:continuum`, `wilson.dat`, and $|B| N_s^{y_t - y_h} = 0.431$ at $N_t = 12, N_s = 24$), `0808.1096` curvature conversion, `2107.12739`, `2512.15418` gnuplot downward error rescaling ($4.16\times$), `2606.28086` GMOR $\overline{\mathrm{MS}}(2\,\mathrm{GeV})$ calibration ($B_0^{\rm eff} \approx 2532\,\mathrm{MeV}$), and `2201.07909` Table I Row 4 Newton check ($22.6\times$ closer after fixing `E1`+`E2`).

3. **Zero-Dependency ISO C++17 Multi-Action Continuum/FSS Engine (`src/continuum_fss_solver.cpp` -> `data/continuum_fss_results.json`):**
   - Complete Wilson-clover `wilson.dat` BIC comparison across all 5 $N_t = 8\text{--}12$ and all 7 $N_t = 6\text{--}12$ models (inconclusive between $m_c = 0$ and small positive $m_c$: `H0_tric_LO` has weight `0.810` on $N_t = 8\text{--}12$ but fails on $N_t = 6\text{--}12$ with $\chi^2 = 27.708 / 2\,\mathrm{dof}$, weight $1.13\times 10^{-6}$; `H1_cont_Oa1` gives $m/T = 0.021(98)$ on $N_t = 8\text{--}12$). Negative-intercept truncated-at-zero 95% upper bounds from the initial release are **withdrawn** as model-failure artifacts (`physical_m95_MeV: null`).
   - Standard staggered `2107.12739` / `2512.15418` fixed-$N_f$ and global $(N_f, aT)$ model comparisons (all global polynomial and tricritical surfaces strongly rejected, $\chi^2/\mathrm{dof} = 3.32\text{--}211.2$, so `poly_6p` slopes are not evidence of finite-$N_t$ termination), $d=3$ log-correction sensitivity, and matched-point $z$-score significance estimates (`+3.08` to `+3.98` $\sigma$ at $N_t = 4$; `-0.41` to `-18.08` $\sigma$ at $N_t = 6, 8$, 6 of 8 exceeding $2\sigma$) for the $N_t = 4$ vs $6, 8$ imaginary-$\mu$ reversal already reported by `arXiv:2512.15418` as cutoff/density mixing.
   - Finite-volume 3D Ising kurtosis crossing-bias sensitivity simulator (noting `|B| N_s^{y_t - y_h} = 0.431` at $N_s = 24$ as a caveat while respecting that `arXiv:2001.04398` fits $N_s = 24, 28, 32$ and retains $B$; omitted-$B$ `(24, 32)` shift is `1.11`$\sigma_{\beta_E}$) and MDWF susceptibility scaling power benchmark.
   - 14-row cross-action synthesis table spanning standard/p4/stout/HISQ staggered, Wilson-clover, Möbius DWF, FRG, and SI-CJT LSM.

4. **13 Verbatim Primary-Source Errata & 6 Consistent Audits (`data/errata_ledger.json`, `src/literature_audit.py`):**
   - 3 major (`E1`, `E2` `2201.07909`; `E3` `2401.06130`), 5 moderate (`E4`–`E8`), and 5 minor (`E10`–`E14`). Former `E9` (`2001.04398` `B = -7.4`) was removed in Revision 2 as a caveat rather than an erratum.

## Verification

```bash
./verify.sh
```

Verifies `ERRATA_LEDGER_VALIDATED=13/13`, schema/quantitative invariants (including withdrawn-bound, rejected-fit, `E9`-removal, and literature-attribution guards), `PYC_COUNT=0`, `LEAK_HITS=0`, full C++17 rebuild and byte-identical replay (`CPP_REPLAY_BYTE_IDENTICAL=OK`), and `TAMPER_TESTS_REJECTED=28/28`.

## Licensing

- Source code (`src/*`, `verify.sh`): Apache-2.0 (`LICENSE`).
- Prose, proofs, tables, and JSON artifacts: CC BY 4.0 (`LICENSE-PROSE`).

## Contributor

Xiao Huang | Duke University | [ORCID 0000-0002-8680-7029](https://orcid.org/0000-0002-8680-7029) | `xiaohuang-6` | solver
