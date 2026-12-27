# PC-008940: Continuum Endpoint Mass of a First-Order Region in Three-Flavor QCD

**Classification:** Partial result (direct physics; no synthetic toy-script audit).  
**Author:** Xiao Huang, Duke University ([ORCID 0000-0002-8680-7029](https://orcid.org/0000-0002-8680-7029)).

## 1. Scope and Bottom-Line Conclusion

For three degenerate flavors ($m_u = m_d = m_s = m$) of thermal $\mathrm{SU}(3)$ QCD at zero chemical potentials ($\mu_B = \mu_Q = \mu_S = 0$), the problem asks for the infinite-volume continuum critical endpoint mass $m_c$ (or corresponding zero-temperature pseudoscalar meson mass $m_\pi^c$ / $m_{\mathrm{PS,E}}$) separating a putative chiral first-order region from the smooth crossover regime via a 3D Ising $Z_2$ critical point.

Whether $m_c > 0$ survives in the continuum limit remains **open**. Combining exact symbolic proofs, 80-digit outward-rounded Arb certifications, multi-action Bayesian/BIC continuum and tricritical analyses, finite-volume Binder cumulant diagnostics, and 13 verbatim primary-source errata across 30 opened open-access arXiv sources, this work establishes four quantitative conclusions:

1. **Wilson-clover continuum extrapolations remain inconclusive between $m_c = 0$ and small positive $m_c$:** On `wilson.dat` (`arXiv:2001.04398`, `2107.12739`), leading-order tricritical scaling `H0_tric_LO` ($m_c = 0$, $N_t^{\mathrm{tric}} = 24.56$) carries BIC weight `0.810` on the 3-point range $N_t \in \{8, 10, 12\}$ ($\chi^2 = 0.721$, $\mathrm{dof} = 1$), **but** the same model is strongly disfavored on $N_t \in \{6, 8, 10, 12\}$ ($\chi^2 = 27.708$, $\mathrm{dof} = 2$, $\chi^2/\mathrm{dof} = 13.85$, BIC weight $1.13 \times 10^{-6}$). On $N_t = 8\text{--}12$, the linear finite-mass fit `H1_cont_Oa1` gives $m/T = 0.021(98)$ ($\chi^2 = 6.259$, $\mathrm{dof} = 1$), compatible with both zero and a small positive mass. All earlier truncated-at-zero ($a_0 \ge 0$) 95% upper bounds from negative-intercept fits ($z = -7.0$ to $-8.6$, including one with $\chi^2 = 36.15$ for $\mathrm{dof} = 2$) are **withdrawn** as model-failure artifacts; see Section 4.1 for full diagnostics and comparison with the conservative published bound $m_{\mathrm{PS,E}} \lesssim 110\,\mathrm{MeV}$ (`arXiv:2001.04398`).
2. **Large finite-volume correction caveat at Wilson-clover $N_t=12$ (not a bias in `2001.04398`'s $\beta_E$):** At $N_s = 24$, the fitted correction term $|B| N_s^{y_t - y_h} = 7.4 \times 24^{-0.8946} = 0.431$ (`43.1%`) is large and warrants noting as an asymptotic-scaling caveat. However, `arXiv:2001.04398` determines $\beta_E = 1.8105(40)$ from $N_s = 24, 28, 32$ (excluding $N_s = 16, 20$) and **retains** the $B$ term in its fit ansatz, so the bias from omitting $B$ (`-0.00974` in synthetic WLS trials) does **not** apply to its quoted $\beta_E$; within the fitted range, the omitted-$B$ `(24, 32)` pairwise shift is `+0.00444` (`1.11` times $\sigma_{\beta_E} = 0.0040$), whereas the larger `+0.01121` (`2.80`$\sigma$) diagnostic uses the excluded $N_s = 16$ volume.
3. **Standard staggered imaginary-$\mu$ sign reversal significance estimates, while global surface fits are strongly rejected:** The reversal between $N_t = 4$ and $N_t \in \{6, 8\}$ in which first-order region is wider at $\mu_i > 0$ is **already reported by `arXiv:2512.15418`** (`results.tex` lines 92–98) as clear evidence for mixing of cutoff and finite-density effects. Adding matched-point significance estimates between `arXiv:2512.15418` ($\mu_i = 0.27\pi T$) and updated $\mu_i = 0$ data (`data_mui0.dat`), all 3 matched $N_t = 4$ points are wider at $\mu_i > 0$ (`+3.08` to `+3.98` $\sigma$), while all 8 matched $N_t = 6, 8$ differences are negative (`-0.41` to `-18.08` $\sigma$, with 6 of 8 exceeding $2\sigma$). In global 6-parameter $(N_f, aT)$ fits, **every** tested polynomial and tricritical surface is strongly rejected by the data (`poly_6p`: $\chi^2 = 112.5/15\,\mathrm{dof}$ and $236.3/17\,\mathrm{dof}$ at $\mu_i = 0$, $56.4/17\,\mathrm{dof}$ at $\mu_i = 0.27\pi T$; `tric_6p`: $\chi^2 = 1623.9/15$, $1641.2/17$, and $163.2/17$), so the negative $N_f = 3$ slopes of `poly_6p` cannot be taken as evidence for finite-$N_t$ termination.
4. **Scheme conversion and primary-source hygiene matter:** Across Möbius domain-wall ensembles (`arXiv:2606.28086`), $B_0^{\mathrm{eff}} = m_\pi^2 / (2 m_q^{\overline{\mathrm{MS}}(2\,\mathrm{GeV})}) \approx 2532\,\mathrm{MeV}$ stays flat to `<1%` up to $m_\pi = 960\,\mathrm{MeV}$, mapping $m_\pi^c = 50, 80, 110, 135\,\mathrm{MeV}$ to $m_q^{\overline{\mathrm{MS}}}(2\,\mathrm{GeV}) = 0.494, 1.264, 2.390, 3.599\,\mathrm{MeV}$. We also document 13 verbatim errata (`E1`–`E8`, `E10`–`E14`; 3 major, 5 moderate, 5 minor; former `E9` removed in Rev. 2 as a caveat rather than a misprint/misstatement), including two missing `^2` exponents in `arXiv:2201.07909` that shift Row 4 of Table I by `22.6x`.

## 2. Exact Symbolic Theorems (`src/chiral_endpoint_proofs.py`)

All four theorem groups are verified identically in SymPy (`data/chiral_proofs_results.json`).

### Theorem 1: 3D Ising $Z_2$ Hyperscaling, Bimodal $B_4$, Field Mixing, and Crossing Bias

With RG eigenvalues $y_t = 1/\nu$ and $y_h = (d + 2 - \eta)/2$, exact hyperscaling gives:
$$\alpha = 2 - d\nu, \qquad \beta = \frac{\nu(d - 2 + \eta)}{2}, \qquad \gamma = \nu(2 - \eta), \qquad \delta = \frac{d + 2 - \eta}{d - 2 + \eta},$$
$$\frac{\gamma}{\nu} = 2 - \eta, \qquad y_t - y_h = \frac{2 - \nu(d + 2 - \eta)}{2\nu}, \qquad 1 - \frac{1}{\delta} = \frac{2(2 - \eta)}{d + 2 - \eta} = \frac{\gamma}{\beta\delta}.$$

For an asymmetric two-state coexistence distribution ($+1$ with probability $p$, $-1$ with probability $1 - p$), the fourth-order Binder cumulant obeys
$$B_4(p) = \frac{\langle (\delta M)^4 \rangle}{\langle (\delta M)^2 \rangle^2} = \frac{-3p^2 + 3p - 1}{p(p - 1)} = \frac{1}{p(1 - p)} - 3,$$
which achieves its unique global minimum $B_4(1/2) = 1$ with curvature $B_4''(1/2) = 32$.

For a Karsch–Laermann–Schmidt mixed observable $M(x) = \bar\psi\psi + x E$ with energy-like relative contamination $\epsilon \propto L^{y_t - y_h}$ at criticality,
$$B_4 = \frac{M_4}{M_2^2}\left[1 + (a_4 - 2a_2)\epsilon + \mathcal{O}(\epsilon^2)\right],$$
motivating the corrected excess-kurtosis ansatz $K(L, \delta\beta) = [K_E + A L^{1/\nu}\delta\beta](1 + B L^{-\rho})$ with $\rho = y_h - y_t > 0$. Expanding the pairwise intersection $K(L_1, \delta\beta^*) = K(L_2, \delta\beta^*)$ to $\mathcal{O}(B)$ yields:
$$\delta\beta^* = -\frac{B K_E (L_1^{-\rho} - L_2^{-\rho})}{A (L_1^{1/\nu} - L_2^{1/\nu})}, \qquad K^* - K_E = \frac{B K_E (L_1^{1/\nu} L_2^{-\rho} - L_2^{1/\nu} L_1^{-\rho})}{L_1^{1/\nu} - L_2^{1/\nu}}.$$
At fixed aspect ratio $L_2 = \lambda L_1$, $\delta\beta^* \propto L_1^{-(1/\nu + \rho)} = L_1^{-y_h}$, while for $K_E < 0$, $B < 0$, and $L_2 > L_1$, the kurtosis crossing shifts strictly upward ($K^* > K_E$, toward the crossover value $K = 0$). Finally, under linear field mixing $\tau = t + B_{\mathrm{mix}} h$, the scaling variable ratio $z_{\mathrm{mix}} = -B_{\mathrm{mix}} h^{1 - 1/(\beta\delta)}$ vanishes as $h \to 0$ (since $\beta\delta > 1$), fixing the crossover scale $h^* \sim |B_{\mathrm{mix}}|^{-\beta\delta/(\beta\delta - 1)}$ separating $\chi_{\max} \sim h^{1/\delta - 1}$ from thermal $|t|^{-\gamma}$ behavior.

### Theorem 2: Mean-Field $\phi^6$ Tricritical Scaling and Continuum Dichotomy

For $V(\phi) = \frac{1}{2} r \phi^2 + \frac{1}{4} u \phi^4 + \frac{1}{6} w \phi^6 - h\phi$ with $w > 0$ and $u = -u_n < 0$:
- First-order coexistence at $h = 0$ lies at $r_{\mathrm{1st}} = \frac{3u_n^2}{16w}$, $\phi_{\mathrm{1st}}^2 = \frac{3u_n}{4w}$, with jump $\Delta\phi = \sqrt{3u_n/w}$.
- The $Z_2$ critical endpoints ($V' = V'' = V''' = 0$) lie at:
  $$\phi_c = \frac{\sqrt{30}}{10}\sqrt{\frac{u_n}{w}}, \qquad r_c = \frac{9u_n^2}{20w} = \frac{12}{5} r_{\mathrm{1st}}, \qquad h_c = \pm \frac{3\sqrt{30}}{125}\frac{u_n^{5/2}}{w^{3/2}}, \qquad V^{(4)}(\phi_c) = 12 u_n > 0.$$
- With mean-field tricritical exponents $\beta_t = 1/4$, $\delta_t = 5$, $\phi_t = 1/2$, we have $\beta_t\delta_t/\phi_t = 5/2$, so $|u_c| \propto |h|^{2/5}$. Under LO GMOR ($m_\pi^2 = 2 B_0 m_q$), $(a m_\pi^c)^{4/5} = H_1(aT - aT_{\mathrm{tric}}) + H_2(aT - aT_{\mathrm{tric}})^2 + \cdots$, yielding $a m_\pi^c \propto (aT - aT_{\mathrm{tric}})^{5/4}$ if $m_c^{\mathrm{cont}} = 0$ at finite $aT_{\mathrm{tric}} = 1/N_t^{\mathrm{tric}} > 0$, versus $a m_\pi^c = (m_\pi^c / T_c) aT + \mathcal{O}((aT)^2)$ if $m_c^{\mathrm{cont}} > 0$. Because $d_u^{\mathrm{tric}} = 3$ is the upper critical dimension, multiplicative logarithmic corrections modify pure power laws near $aT_{\mathrm{tric}}$.
- Implicit differentiation of $B_4(\delta m, \mu^2) = B_4^*$ gives the exact charge-conjugation / Roberge–Weiss even expansion $\delta m_c(\mu) = c_1 \mu^2 + c_2 \mu^4 + \mathcal{O}(\mu^6)$ with $c_1 = -b_{01}/b_{10}$ and $c_2 = (-b_{01}^2 b_{20} + b_{01} b_{10} b_{11} - b_{02} b_{10}^2)/b_{10}^3$.

### Theorem 3: Pisarski–Wilczek One-Loop $U(N_f)_L \times U(N_f)_R$ RG and Cubic 't Hooft Scaling

Computing the explicit real Hessian trace $\mathrm{Tr}(M^2)$ of $V_4 = g_1[\mathrm{Tr}(\Phi^\dagger\Phi)]^2 + g_2\mathrm{Tr}[(\Phi^\dagger\Phi)^2]$ directly from all $2N_f^2$ real components for $N_f = 2$ (8 fields) and $N_f = 3$ (18 fields) verifies the one-loop $d = 4 - \epsilon$ $\beta$-functions (in $u_i = g_i / (2\pi^2)$):
$$\beta_{u_1} = -\epsilon u_1 + (2N_f^2 + 8)u_1^2 + 8N_f u_1 u_2 + 6u_2^2, \qquad \beta_{u_2} = -\epsilon u_2 + 12 u_1 u_2 + 4N_f u_2^2.$$
Eliminating $u_1 = (\epsilon - 4N_f u_2)/12$ yields a quadratic in $u_2$ with exact discriminant:
$$\frac{\Delta(N_f)}{\epsilon^2} = 4608(3 - N_f^2).$$
Hence real non-Heisenberg fixed points vanish identically above $N_f^* = \sqrt{3} \approx 1.73205$ ($\Delta(2) = -4608 < 0$, $\Delta(3) = -27648 < 0$), while the $O(2N_f^2)$ Heisenberg fixed point ($u_2 = 0$) is unstable along $u_2$ with eigenvalue $\epsilon(2 - N_f^2)/(N_f^2 + 4) < 0$ for both $N_f = 2$ and $N_f = 3$.

Adding the cubic Kobayashi–Maskawa–'t Hooft term $-c(\det\Phi + \det\Phi^\dagger)$ along the $N_f = 3$ symmetric ray $\Phi = \phi I_3$, $V(\phi) = 3m^2\phi^2 - 2c\phi^3 + 3\lambda_{\mathrm{eff}}\phi^4 - 6h\phi$ ($\lambda_{\mathrm{eff}} = 3\lambda_1 + \lambda_2 > 0$), gives:
- First-order transition at $h = 0$: $m_1^2 = c^2/(9\lambda_{\mathrm{eff}})$, $\phi_1 = c/(3\lambda_{\mathrm{eff}})$.
- $Z_2$ critical endpoint: $\phi_{\mathrm{cep}} = c/(6\lambda_{\mathrm{eff}})$, $m_{\mathrm{cep}}^2 = c^2/(6\lambda_{\mathrm{eff}})$, $h_{\mathrm{cep}} = c^3/(108\lambda_{\mathrm{eff}}^2)$, with $V^{(4)}(\phi_{\mathrm{cep}}) = 72\lambda_{\mathrm{eff}} > 0$.

Thus $m_q^c \propto c^3 / \lambda_{\mathrm{eff}}^2$ and, by GMOR, $m_\pi^c \propto c^{3/2} / \lambda_{\mathrm{eff}}$ in the simple cubic+quartic mean-field truncation. This reproduces the classical $N_f = 3$ mean-field cubic-determinant critical endpoint scaling already derived by Gavin, Gocksch & Pisarski (1993, `arXiv:hep-ph/9311350`, *Phys. Rev. D* 49, R3079 (1994), Sec. II, Eq. `e15`: $h_0^{\mathrm{crit}} = c^3/(27 g_1^2)$, $\mu_{\mathrm{crit}}^2 = c^2/(3 g_1)$ under the normalization $\Sigma_0 = \sqrt{6}\phi$, $g_1 = \lambda_{\mathrm{eff}}/3$, $c_{\mathrm{GGP}} = c/\sqrt{6}$, $h_0 = \sqrt{6}h$; compare fractional/higher determinant analyses in `arXiv:2610.00472`).

### Theorem 4: Structural Audit of Fejős (2022, `arXiv:2201.07909`) $d=3$ FRG Flows

Expanding the exact $O(18)$ Litim-regulated $d = 3$ Wetterich flow $k\partial_k U(\rho) = c_L[(17)/(1+U') + 1/(1+U'+2\rho U'')]$ for $U = m^2\rho + k_g g_1\rho^2 + k_l l_1\rho^3$ and fixing the exact loop factor $c_L = 1/(6\pi^2)$ (matching `2201.07909` Eq. `Eq:flow`) yields $k_g = k_l = 1$ uniquely and matches all five $O(18)$ monomial coefficients in $\beta_{m^2}$, $\beta_{g_1}$, and $\beta_{\lambda_1}$ identically (three overdetermined checks).

For any marginal 6-point 1-loop diagram, the vertex-degree sum obeys $\sum_i (v_i - 2) = 6$, assigning $\deg(a)=1$, $\deg(g_{1,2})=2$, $\deg(b)=3$, $\deg(\lambda_{1,2}, a_2, g_3)=4$. The printed terms $\bar a_k^2 (8\bar g_{2,k})$ in $\beta_{\lambda_1}$ (line 149) and $\bar a_k^2 (2\bar g_{2,k})$ in $\beta_{a_2}$ (line 153) have total degree $4 \ne 6$, proving both are missing their `^2` exponent (`E1`, `E2`).

## 3. 80-Digit Outward-Rounded Arb Certifications (`src/arb_columbia_certify.py`)

Key certified values (`data/arb_columbia_certifications.json`, `ctx.dps = 80`):

- **3D Ising exponents:** From Hasenbusch (`1004.4486`), $U_4^* = 1.6036(1)$, $U_6^* = 3.1053(5)$, $K_E = -1.3964(1)$, $\nu = 0.63002(10)$, $\eta = 0.03627(10)$, $\omega = 0.832(6)$, $\alpha = 0.10994(30)$, $\beta = 0.326435(83)$, $\gamma = 1.23719(26)$, $\delta = 4.79000(56)$, $y_t = 1.58725(25)$, $y_h = 2.481865(50)$, $y_t - y_h = -0.89461(30)$, $\gamma/\nu = 1.96373(72)$, $1 - 1/\delta = 0.791232(24)$, $\beta\delta = 1.56362(58)$. Cross-check against Kos et al. (`1603.04436`) conformal bootstrap $(\Delta_\sigma, \Delta_\epsilon) = (0.5181489(10), 1.412625(10))$ gives $\nu = 0.629971(4)$, $\eta = 0.0362978(20)$, $y_t - y_h = -0.894476(11)$ (consistent within $0.46\sigma$).
- **Wilson-clover (`1411.7461`, `2001.04398`):** Using $1/\sqrt{t_0} = 1.347(30)\,\mathrm{GeV}$, `1411.7461` gives $m_{\mathrm{PS,E}} = 303.6\,\mathrm{MeV}$, $T_{\mathrm{E}} = 131.3\,\mathrm{MeV}$, and $m_{\mathrm{PS,E}}/m_{\mathrm{PS}}^{\mathrm{phys,sym}} = 0.2254/0.305 = 0.73902$ (abstract `0.739` exact; Sec. IV `0.738`, `E13`). All 5 rows of `2001.04398` Table `tab:lattice` satisfy $(\sqrt{t_0} m_{\mathrm{PS,E}})/(\sqrt{t_0} T_{\mathrm{E}}) = m_{\mathrm{PS,E}}/T_{\mathrm{E}}$ within `0.14 sigma` and match `2107.12739/anc/wilson.dat` as $(m_{\mathrm{PS,E}}/T_{\mathrm{E}})/N_t$. Exact WLS reproduction of `2001.04398` Table `tab:continuum`: Fit A gives $\sqrt{t_0} m_{\mathrm{PS,E}} = 0.12415(524)$ ($\chi^2/\mathrm{dof} = 11.73$ vs pub `12.07`), Fit B gives $-0.2161(307)$ ($\chi^2/\mathrm{dof} = 0.160$ vs `0.18`), Fit C gives $0.0614(191)$, and Fit D gives $-0.259(112)$ (small diffs reflect rounding of published `tab:lattice` inputs).
- **Correction-amplitude severity (`2001.04398` Table `tab:CEP`):** $|B| N_s^{y_t - y_h}$ grows from `0.0084` ($N_t=4, N_s=16$) and `0.0030` ($N_t=6, N_s=24$) to `0.0775` ($N_t=8, N_s=24$), `0.1507` ($N_t=10, N_s=28$), and **`0.4310`** ($N_t=12, N_s=24$), requiring $N_s \gtrsim 122.9$ for $\le 10\%$ correction if $B = -7.4$ persists.
- **Curvature expansion (`0808.1096`):** $m_c(\mu)/m_c(0) = 1 - 3.3(3)(\mu/\pi T_c)^2 - 47(20)(\mu/\pi T_c)^4$ converts to $c_1^{(\mu/T)} = -0.3344(304)$ and $c_2^{(\mu/T)} = -0.4825(2053)$, with order breakdown ($|c_1 x| = |c_2 x^2|$) at $\mu_q / T_c = 0.832$ and naive zero at $\mu_B / T_c = 3.195$.
- **Staggered & Wilson fits (`2107.12739`, `2512.15418`):** Reproduces `2107.12739` Wilson $N_t=8\text{--}12$ LO tricritical fit to 5 digits ($aT_{\mathrm{tric}} = 0.040710$, $N_t^{\mathrm{tric}} = 24.56$, $h_1 = 5.92580$, $\chi^2/\mathrm{dof} = 0.7188$), confirms $a m_{\mathrm{PS,c}} \propto N_t^{-1}$ ($\chi^2/\mathrm{dof} = 484.1 > 100$) and $\propto N_t^{-2}$ ($\chi^2/\mathrm{dof} = 3.15 > 3$), and detects exact downward gnuplot error rescaling $\sqrt{\chi^2/\mathrm{dof}} = 0.24041$ on `2512.15418` $N_f=4$ NLO+NNLO (`F_2 = -0.7486(324)` vs printed `-0.749(8)`, `E8`).
- **Fejős (`2201.07909`) Table I Row 4 Newton check:** Printed `8 g_2, 2 g_2` yields `max|res_5| = 8.98e-3` and exact Newton fixed-point shift `max_diff = 3.048e-3` (`res_9 = 3.69e-82`); repaired `8 g_2^2, 2 g_2^2` drops `max|res_5|` to `1.00e-3` and `max_diff` to **`1.352e-4`** (`22.6x` closer, `res_9 = 6.90e-80`).
- **MDWF GMOR calibration (`2606.28086`):** $B_0^{\mathrm{eff}} = m_\pi^2/(2 m_q^{\overline{\mathrm{MS}}(2\,\mathrm{GeV})})$ spans `2527.0` ($m_\pi = 133\,\mathrm{MeV}$), `2536.4` ($137$), `2532.3` ($427$), `2532.3` ($445$), and `2504.3 MeV` ($960\,\mathrm{MeV}$, ratio `0.9910`). Light-mass average $B_0^{\mathrm{light}} = 2531.7\,\mathrm{MeV}$ maps $m_\pi^c = 50, 80, 110, 135\,\mathrm{MeV}$ to $m_q^{\overline{\mathrm{MS}}}(2\,\mathrm{GeV}) = 0.494, 1.264, 2.390, 3.599\,\mathrm{MeV}$.

## 4. Multi-Action Continuum/Tricritical Inference and FSS Diagnostics (`src/continuum_fss_solver.cpp`)

### 4.1 Wilson-Clover Complete BIC Model Comparison (`wilson.dat`) and Withdrawn Bounds

All 12 fits computed in `continuum_fss_solver.cpp` (5 on $N_t = 8\text{--}12$ and all 7 on $N_t = 6\text{--}12$) are reported below without omission:

| Range | Model | Hyp. | $k$ | $\mathrm{dof}$ | $\chi^2$ | $\chi^2/\mathrm{dof}$ | BIC | Weight | Key Parameter |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| $N_t=8\text{--}12$ | `H0_tric_LO` | $m_c=0$ | 2 | 1 | 0.721 | 0.721 | 2.919 | 0.810 | $N_t^{\mathrm{tric}} = 24.56$ |
| $N_t=8\text{--}12$ | `H0_pure_aT2` | $m_c=0$ | 1 | 2 | 6.307 | 3.154 | 7.406 | 0.086 | $c_2 = 26.92$ (rej.) |
| $N_t=8\text{--}12$ | `H_free_power` | free | 2 | 1 | 6.204 | 6.204 | 8.401 | 0.052 | $p = 1.989$ (rej.) |
| $N_t=8\text{--}12$ | `H1_cont_Oa1` | $m_c>0$ | 2 | 1 | 6.259 | 6.259 | 8.457 | 0.051 | $m/T = 0.021(98)$ (rej.) |
| $N_t=8\text{--}12$ | `H1_cont_Oa2` | $m_c>0$ | 2 | 1 | 13.346 | 13.346 | 15.543 | 0.00147 | $m/T = 1.487(51)$ (rej.) |
| $N_t=6\text{--}12$ | `H0_tric_NLO` | $m_c=0$ | 3 | 1 | 0.011 | 0.011 | 4.170 | 0.583 | $N_t^{\mathrm{tric}} = 21.32$ |
| $N_t=6\text{--}12$ | `H1_cont_Oa1a2` | $m_c>0$ | 3 | 1 | 0.678 | 0.678 | 4.837 | 0.417 | $m/T = -2.126(289)$ (unphys.) |
| $N_t=6\text{--}12$ | `H0_tric_LO` | $m_c=0$ | 2 | 2 | 27.708 | 13.854 | 30.481 | $1.13\times10^{-6}$ | $N_t^{\mathrm{tric}} = 28.56$ (rej.) |
| $N_t=6\text{--}12$ | `H_free_power` | free | 2 | 2 | 91.102 | 45.551 | 93.875 | $1.93\times10^{-20}$ | $p = 1.705$ (rej.) |
| $N_t=6\text{--}12$ | `H1_cont_Oa1` | $m_c>0$ | 2 | 2 | 117.662 | 58.831 | 120.435 | $3.30\times10^{-26}$ | $m/T = 0.976(36)$ (rej.) |
| $N_t=6\text{--}12$ | `H1_cont_Oa2` | $m_c>0$ | 2 | 2 | 221.127 | 110.564 | 223.900 | $1.13\times10^{-48}$ | $m/T = 2.155(22)$ (rej.) |
| $N_t=6\text{--}12$ | `H0_pure_aT2` | $m_c=0$ | 1 | 3 | 838.137 | 279.379 | 839.523 | $2.35\times10^{-182}$ | $c_2 = 24.19$ (rej.) |

These comparisons **do not** establish that Wilson-clover data prefer $m_c = 0$ over a small positive endpoint mass:
- Although `H0_tric_LO` carries BIC weight `0.810` on the 3-point range $N_t = 8\text{--}12$ ($\mathrm{dof} = 1$), the **exact same** leading-order tricritical model fails sharply on $N_t = 6\text{--}12$ ($\chi^2 = 27.708$, $\mathrm{dof} = 2$, BIC weight $1.13\times10^{-6}$).
- On $N_t = 6\text{--}12$, the only models with acceptable $\chi^2/\mathrm{dof}$ are 3-parameter fits with $\mathrm{dof} = 1$ (`H0_tric_NLO` and the unphysical negative-intercept `H1_cont_Oa1a2`), on a coupling range where `arXiv:2001.04398` notes $c_{\mathrm{sw}}$ lies outside its nonperturbative interpolation window ($\beta \ge 1.90$).
- On $N_t = 8\text{--}12$, the linear finite-mass fit `H1_cont_Oa1` yields $m/T = 0.021(98)$ ($\chi^2 = 6.259$, $\mathrm{dof} = 1$), compatible with both zero and a small positive mass.

**Withdrawal of truncated-at-zero ($a_0 \ge 0$) upper bounds on $\sqrt{t_0} m_{\mathrm{PS,E}}$:** All previously reported 95% credible upper bounds from negative-intercept fits (`O_a1_Nt6_12`, `O_a1_Nt8_12`, `O_a1a2_Nt6_12`) are **withdrawn** and set to `physical_m95_MeV: null` in `data/continuum_fss_results.json`. Truncating a Gaussian likelihood tail at zero when the unconstrained intercept sits $2.3$ to $27.7\,\sigma$ below zero produces a tiny quantile driven by model failure and tail steepness rather than by a physical constraint on $m_c$. For reference, applying the same quadratic form to $N_t = 8\text{--}12$ ($\mathrm{dof} = 0$, $a_0 = -0.259(112)$, $z = -2.31$) shifts the truncated-at-zero diagnostic quantile to `146.1 MeV`, and `arXiv:2001.04398` conservatively quotes $m_{\mathrm{PS,E}} \lesssim 110\,\mathrm{MeV}$ ($\sqrt{t_0} m_{\mathrm{PS,E}} \lesssim 0.08$, taken from the largest continuum value among fits B–D despite negative extrapolations in B and D).

| Model | $n, k, \mathrm{dof}$ | $\chi^2$ ($\chi^2/\mathrm{dof}$) | Unconstrained $a_0$ | $z = a_0/\mathrm{SE}$ | Physical 95% bound status |
| --- | --- | --- | --- | --- | --- |
| `O_a2_Nt6_12` | 4, 2, 2 | 169.78 (84.89) | $+0.1832(23)$ | $+78.5$ | Rejected ($\chi^2/\mathrm{dof} \gg 1$) |
| `O_a2_Nt8_12` | 3, 2, 1 | 11.73 (11.73) | $+0.1242(52)$ | $+23.7$ | Rejected ($\chi^2/\mathrm{dof} = 11.73$) |
| `O_a2_Nt10_12` | 2, 2, 0 | 0 (—) | $+0.0614(191)$ | $+3.22$ | Exact $\mathrm{dof}=0$ interp. (cond. `125.1 MeV`, $P(\le 110)=0.855$; form untested) |
| `O_a1_Nt6_12` | 4, 2, 2 | 36.15 (18.07) | $-0.0333(41)$ | $-8.14$ | **Withdrawn** (neg. intercept & $\chi^2/\mathrm{dof} = 18.07$) |
| `O_a1_Nt8_12` | 3, 2, 1 | 2.37 (2.37) | $-0.0873(102)$ | $-8.60$ | **Withdrawn** (neg. intercept, $-8.60\sigma$) |
| `O_a1_Nt10_12` | 2, 2, 0 | 0 (—) | $-0.1393(352)$ | $-3.95$ | **Withdrawn** (neg. intercept, $\mathrm{dof}=0$) |
| `O_a1a2_Nt4_12` | 5, 3, 2 | 1.13 (0.56) | $-0.2451(88)$ | $-27.7$ | **Withdrawn** (neg. intercept, $-27.7\sigma$) |
| `O_a1a2_Nt6_12` | 4, 3, 1 | 0.16 (0.16) | $-0.2161(307)$ | $-7.03$ | **Withdrawn** (neg. intercept, $-7.03\sigma$) |
| `O_a1a2_Nt8_12` | 3, 3, 0 | 0 (—) | $-0.2593(1121)$ | $-2.31$ | **Withdrawn** (neg. intercept, $\mathrm{dof}=0$; trunc. diag. `146.1 MeV`) |

### 4.2 Standard Staggered Tricritical Surfaces & $\mu_i$ Cutoff Inversion

- **Fixed-$N_f$ sensitivity:** On `2512.15418` ($\mu_i = 0.27\pi T$), 2-parameter pure LO tricritical scaling (`T1_LO`) fits $N_f = 4$ ($\chi^2 = 0.816$, $aT_{\mathrm{tric}} = 0.0839$) and has lower $\chi^2$ than both polynomials at $N_f = 5$ (though all three $\mathrm{dof} = 1$ fits are rejected: $\chi^2 = 18.8$ vs `31.2`, `63.1`), while `P1` fits $N_f = 6$ ($\chi^2 = 1.87$) where $am = 0.112$ leaves the asymptotic tricritical region. Adding a $d=3$ logarithmic factor $|\ln(aT - aT_{\mathrm{tric}})|^{-1/2}$ shifts $aT_{\mathrm{tric}}$ downward by `0.0095`–`0.0350`, quantifying the systematic uncertainty of ignoring marginal logs at $d_u^{\mathrm{tric}} = 3$.
- **Global $(N_f, aT)$ surfaces (all strongly rejected):** Across all 21 (`staggered.dat`) or 23 (`data_mui0.dat`) $\mu_i = 0$ rows and all 23 (`data.dat`) $\mu_i = 0.27\pi T$ rows, **every** tested 5- and 6-parameter global surface is strongly rejected by the data:
  - `global_mui0_2107`: `poly_6p` gives $\chi^2 = 112.5/15\,\mathrm{dof}$ ($\chi^2/\mathrm{dof} = 7.50$, $f_0 = -0.4794(117)$); `tric_6p` gives $1623.9/15$ ($108.3$); `tric_5p` gives $3379.5/16$ ($211.2$).
  - `global_mui0_2512_upd`: `poly_6p` gives $\chi^2 = 236.3/17\,\mathrm{dof}$ ($\chi^2/\mathrm{dof} = 13.90$, $f_0 = -0.4210(104)$); `tric_6p` gives $1641.2/17$ ($96.5$); `tric_5p` gives $3424.3/18$ ($190.2$).
  - `global_mui027_2512`: `poly_6p` gives $\chi^2 = 56.4/17\,\mathrm{dof}$ ($\chi^2/\mathrm{dof} = 3.32$, $f_0 = +0.0012(145)$); `tric_6p` gives $163.2/17$ ($9.60$); `tric_5p` gives $792.9/18$ ($44.0$).
  Accordingly, we make **no** claim that the negative $N_f = 3$ slopes of `poly_6p` (or the large $\Delta\mathrm{BIC}$ between rejected models) establish termination of the first-order region at finite $N_t$.
- **Cutoff/density $\mu_i$ sign reversal (attribution + significance):** The reversal between $N_t = 4$ and $N_t \in \{6, 8\}$ in which first-order region is wider at $\mu_i > 0$ is **already reported by** D'Ambrosio, Fromm, Kaiser & Philipsen (`arXiv:2512.15418`, `results.tex` lines 92–98) as mixing of cutoff and finite-density effects. Comparing matched $(N_f, N_t)$ points between `data.dat` ($\mu_i = 0.27\pi T$) and `data_mui0.dat` ($\mu_i = 0$) adds the pairwise $z$-score significance estimates: all 3 $N_t=4$ points are wider at $\mu_i > 0$ (`+3.08` to `+3.98` $\sigma$), while all 8 $N_t=6, 8$ differences are negative (`-0.87`, `-5.85`, `-8.66`, `-14.17`, `-18.08` $\sigma$ at $N_t=6$; `-0.41`, `-5.22`, `-2.13` $\sigma$ at $N_t=8$, with 6 of 8 exceeding $2\sigma$).

### 4.3 Finite-Volume $B_4$/Kurtosis Crossing Bias & MDWF Power Test

- Fitting $|B(N_t)| = c N_t^{p_B}$ on Wilson-clover $N_t = 8, 10, 12$ gives $p_B = 3.81(56)$ ($\chi^2 = 0.512$). If this growth persists, keeping $|B| N_s^{y_t - y_h} \le 0.10$ requires $N_s \gtrsim 191, 337, 871$ at $N_t = 14, 16, 20$ (aspect ratios $13.6, 21.1, 43.6$).
- At Wilson-clover $N_t = 12$ ($\beta_E = 1.8105(40)$, $A = 0.41$, $B = -7.4$), the fitted correction $|B| N_s^{y_t - y_h} = 0.431$ at $N_s = 24$ is large and should be noted as a caveat on asymptotic scaling. However, `arXiv:2001.04398` (`cepnf3_NT12.tex` lines 192–193, 418–436) determines the critical point from $N_s = 24, 28, 32$ (excluding $N_s = 16, 20$) and **retains** the $B$ term in its fit, so omitting-$B$ bias does **not** apply to its quoted $\beta_E$. For sensitivity illustration only, exact omitted-$B$ pairwise crossings lie at $\delta\beta = +0.00444$ (`1.11`$\sigma_{\beta_E}$), $K = -0.6339$ for the fitted pair `(24, 32)`, versus $\delta\beta = +0.01121$ (`2.80`$\sigma_{\beta_E}$), $K = -0.3888$ for `(16, 24)` (which uses excluded $N_s = 16$). Across 4,000 deterministic synthetic WLS trials ($N_s \in \{24, 28, 32\}$, $\sigma_K = 0.08$), retaining $B$ yields mean bias `-2.87e-5` (`RMS = 0.00114`), whereas erroneously omitting $B$ would induce mean bias `-0.00974` (`RMS = 0.00977`, `8.5x` larger).
- For a synthetic broad crossover $1 - e^{-N_s/\xi_{\mathrm{lat}}}$ with $\xi_{\mathrm{lat}} = 28$ ($50$), apparent effective susceptibility exponents on $N_s = 16\text{--}48$ are suppressed to $b_{\mathrm{eff}} = 0.576$ ($0.740$), well below $Z_2$ (`1.964`) and first-order (`3.0`), illustrating why volumes comparable to or exceeding $\xi_{\mathrm{lat}}$ (e.g., $N_s \ge 64$ in `2606.28086`) are required to probe a very weak transition.

### 4.4 Cross-Action Compilation (14 Verbatim-Sourced Entries)

| Action | $N_t$ | Source | Type | $m_\pi^c$ / $m_{\mathrm{PS,E}}$ [MeV] | $T_{\mathrm{E}}$ or $T_c$ [MeV] |
| --- | --- | --- | --- | --- | --- |
| Standard staggered (Wilson) | 4 | `hep-lat/0107020` | measurement | `290(20)` | — |
| p4 staggered (Wilson) | 4 | `hep-lat/0107020` | measurement | `192(25)` | — |
| p4 staggered (Symanzik) | 4 | `hep-lat/0309116` | measurement | `67(18)` | — |
| Stout staggered (2+1f traj.) | 4, 6 | `0710.0998` | upper bound | `~50` ($m_0/m_{\mathrm{phys}} \le 0.12$) | — |
| HISQ (Symanzik) | 6 | `1701.03548` | upper bound | `<=50` ($B=0$ scaling) | — |
| HISQ (Symanzik) | 8 | `2111.12599` | upper bound | `<80` | `98(+3/-6)` [$O(2)$] |
| Wilson-clover (Iwasaki) | 6, 8 | `1411.7461` | cont. (superseded) | `304(7)(14)(7)` | `131(2)(1)(3)` |
| Wilson-clover (Iwasaki) | 8, 10 | `1706.01178` | bound (superseded) | `<170` | `~134` |
| Wilson-clover (Iwasaki) | 8, 10, 12 | `2001.04398` | upper bound | `<=110` | `134(3)` |
| Standard staggered (tricrit.) | 4, 6, 8 | `2107.12739` | tricrit. zero | `0` (cond.) | — |
| Standard staggered ($\mu_i=0.27\pi T$) | 4, 6, 8 | `2512.15418` | tricrit. zero | `0` (cond.) | — |
| Möbius DWF ($a=0.1361\,\mathrm{fm}$) | 6, 8, 12 | `2606.28086` | fixed-$a$ $T$ scan | `<=137` ($m_q \le 3.7\,\mathrm{MeV}$) | `121(2)` [$N_t=12$] |
| FRG quark-meson | cont. | `1712.07961` / `2401.06130` | model | `~17` (MFT: `86–150`) | — |
| SI-CJT linear sigma model | cont. | `2508.02257` | model | `~52.4` | `~51.7` |

## 5. Verbatim Primary-Source Errata Ledger (`data/errata_ledger.json`)

13 verified findings (`E1`–`E8`, `E10`–`E14`; 3 major, 5 moderate, 5 minor) plus 6 consistent audits (`OK1`–`OK6`), validated by `src/literature_audit.py`. Former entry `E9` (`2001.04398` `B = -7.4`) was removed in Revision 2 because it records a large finite-volume correction caveat rather than a misprint or misstatement in the source (retained in Section 4.3).

| ID | Sev. | arXiv | Location | Summary |
| --- | --- | --- | --- | --- |
| `E1` | major | `2201.07909` | `chiralRG.tex:149` | Missing `^2` in `8 g_2` (degree $4 \ne 6$) in $\beta_{\lambda_1}$ |
| `E2` | major | `2201.07909` | `chiralRG.tex:153` | Missing `^2` in `2 g_2` (degree $4 \ne 6$) in $\beta_{a_2}$ |
| `E3` | major | `2401.06130` | `chiral.tex:421` | Conflates `2111.12599` $T_c < 90\,\mathrm{MeV}$ with $m_\pi^{\mathrm{crit}} < 80\,\mathrm{MeV}$ |
| `E4` | moderate | `2401.06130` | `chiral.tex:415` | Unqualified "no simulation of lattice QCD has ever found..." |
| `E5` | moderate | `2401.06130` | `chiral.tex:420` | Quotes `2001.04398` as `<100 MeV` instead of `<=110 MeV` |
| `E6` | moderate | `2001.04398` | `cepnf3_NT12.tex:434` | Digit transposition `K_E = -1.369` (vs `-1.396` at line 448) |
| `E7` | moderate | `1411.7461` | `cepnf3clv.tex:403` | Dimensionally inverted `sqrt(t_0) = 1.347(30) GeV` (vs `1/sqrt(t_0)`) |
| `E8` | moderate | `2512.15418` | `am-at-fit-coeffs-polynomial-table.tex:6` | Gnuplot downward rescaling `0.2404x` shrinks errors `4.16x` |
| `E10` | minor | `1701.03548` | `hisq3f.tex:888` | Sign flip `1/delta - 1` vs `-1/delta + 1` at line 889 |
| `E11` | minor | `1701.03548` | `hisq3f.tex:854` | Omits "inverse" before "peak heights" |
| `E12` | minor | `1701.03548` | `hisq3f.tex:169` | Cites `0710.0998` `(2+1)f` trajectory as $N_f=3$ |
| `E13` | minor | `1411.7461` | `cepnf3clv.tex:413` | `0.738` vs abstract `0.739` (`0.2254/0.305 = 0.73902`) |
| `E14` | minor | `2512.15418` | `anc/data_mui0.dat:27` | Undocumented `N_t=8` updates vs `2107.12739/anc/staggered.dat` |

Consistent audits (`OK1`–`OK6`): `hep-lat/0107020` ($B_4 = 1.604$), `1004.4486` (Ising exponents), `2001.04398` (`tab:lattice` & `wilson.dat`), `2107.12739` (`fit_outcome.tex`), `2606.28086` (unbiased $\binom{10}{4}$ noise estimator), and `2609.21907` (Ding 2026 review bounds and caveats).

## 6. Limitations and Open Gap

PC-008940 remains **open**. Resolving whether $m_c = 0$ or $0 < m_\pi^c \lesssim 50\,\mathrm{MeV}$ in the infinite-volume continuum theory requires: (i) chiral-fermion (domain-wall or overlap) finite-temperature simulations at multiple lattice spacings ($a \lesssim 0.10\,\mathrm{fm}$, $N_t \ge 14\text{--}20$) at fixed $T_c \sim 90\text{--}120\,\mathrm{MeV}$ with $N_s \ge 64$, (ii) control of non-perturbative $U(1)_A$ anomaly strength near $T_c$ (see `arXiv:2609.21907`, `2610.00472`), and (iii) unrooted continuum limits avoiding staggered rooting assumptions and large $O(a)$ Wilson corrections.
