# Off-Mass-Shell 3D Nonlocal Permittivities in Metals: Microscopic No-Go Theorems, Passivity Sign Paradox, and Simultaneous Casimir/Oscillating-Dipole Audit (PC-1237)

**Problem:** [PC-1237 · First-principles QED or kinetic-theory derivation of off-mass-shell 3D nonlocal permittivities in metals](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1237)

**Scope and relationship to prior accepted submission (`#7591`):**
This submission builds directly on and extends the accepted partial result in GitHub issue `#7591` (Yixiong Chen / `Schuture`, accepted 2026-12-26), which tested BGK, Mermin, Conti–Vignale, 3D Lindhard/RPA, one-loop finite-$T$ (3+1)D QED, and Dirac/Weyl models against the Klimchitskaya–Mostepanenko (KM) ansatz (`arXiv:2112.07283v2`, Eq. (7)), credited $k_{\mathrm{crit}} = \gamma / v^{\mathrm{Tr}}$ to `arXiv:2506.14955` and `arXiv:2411.12538`, analyzed the bare ($\varepsilon_c = 1$) Routh–Hurwitz cubic and a single-Lorentz-oscillator core, and split the Au static TE impedance integral into $|k_z| \le$ and $> \sqrt{k_{\mathrm{crit}}^2 - k_\perp^2}$ (explicitly noting those percentages do not measure force errors).

Here we supply **four genuinely new theorems and quantitative audits** directly addressing the open core of PC-1237 and both primary sources (`arXiv:2112.07283v2` and `arXiv:2611.25856`):

1. **Theorem 1 (General Schwinger–Keldysh / Ward–Takahashi, Boltzmann–Landau Fermi-Liquid, Dressed-Bubble, Relativistic (3+1)D Dirac QED, and Real-Space Screening No-Go):**
   Extends the microscopic no-go beyond relaxation-time / BGK / Mermin / bare one-loop models to arbitrary rotationally invariant collision spectra $\{\gamma_\ell\}_{\ell \ge 1}$ with Fermi-liquid Landau parameters $(F_0^s, F_1^s)$ ($F_\ell^s = 0$ for $\ell \ge 2$, keeping all exact $(1 + F_1^s/3)$ backflow/effective-mass factors, cross-checked against `arXiv:2003.06619` Eq. (4)), arbitrary causal local self-energies $\Gamma(\epsilon) = -\operatorname{Im}\Sigma^R(\epsilon) \ge \Gamma_0 > 0$ (impurity + Migdal–Eliashberg / Holstein phonons), exact massive (3+1)D relativistic Dirac total static matter susceptibility $\chi_{\mathrm{tot}}(k_F, m)/\alpha = +\frac{2}{3\pi}\operatorname{asinh}(k_F/m)$ (net paramagnetic, $R_T(k) < 0$) and its midpoint-shifted orbital diamagnetic part $\chi_{\mathrm{orb}}(k_F, m)/\alpha = -\frac{1}{3\pi}\operatorname{asinh}(k_F/m)$ ($R_T^{\mathrm{orb}}(k) > 0$)—both giving $R_T(k) = O(k^2)$—and exact 3D real-space electrostatic/magnetostatic Fourier transforms proving the KM ansatz predicts unscreened power-law tails ($1/r^2$ potential dominating true Thomas–Fermi $e^{-k_{\mathrm{TF}} r}$ at large $k_{\mathrm{TF}} r \gg 1$, and $e^{-k_\perp z}/(k_\perp z)^{3/2}$ fixed-$k_\perp$ magnetic decay / $1/r^2$ 3D isotropic kernel).
2. **Theorem 2 (Exact Kramers–Kronig vs. Passivity, Complex-$k_z$ Branch Cuts, and All-$K_n$-Oscillator High-$k$ Instability Theorem):**
   Verifies `arXiv:2112.07283v2` Eqs. (10)–(12), (16)–(17), and (26)–(29) symbolically and in 80-dps Arb while separating Kramers–Kronig analyticity from passivity and the $f$-sum-rule upper bound $R_T(k) \le \omega_p^2$, and proves symbolically that **every** finite-$K_n$ passive Lorentz-oscillator core $\varepsilon_c(\omega)$ (Eq. (25)) leaves the bulk transverse KM dispersion relation unstable for all sufficiently large $k$, with exact asymptotic growth rate $\operatorname{Im}\omega_\pm(k) = \frac{v^{\mathrm{Tr}}\omega_p^2}{2c^2 k} - \frac{\gamma\omega_p^2 + \sum_{j=1}^{K_n} g_{n,j}\gamma_{n,j}}{2c^2 k^2} + O(k^{-3}) > 0$.
3. **Theorem 3 (Passive-Slab $\operatorname{Im} R_s \ge 0$ Bound, Model/Geometry-Restricted $\operatorname{Im} B_x^{(r)} < 0$ Comparison for `arXiv:2611.25856`, Re-Evaluation of the Known `arXiv:2207.03810` KM Dipole Result, and Au–Au Casimir Pressure Audit):**
   Proves from Poynting's theorem that every linear passive causal nonmagnetic slab obeys $\operatorname{Im} R_s(\omega_d, k_\perp) \ge 0$ in the $e^{-i\omega_d t}$ convention (and $|R_s| \le 1$ when $\operatorname{Re}\varepsilon^{\mathrm{Tr}} \le 1$). Because $J_1(k_\perp x)$ changes sign, $\operatorname{Im} R_s \ge 0$ does **not** by itself imply $\operatorname{Im} B_x^{(r)} < 0$ across all slabs and geometries (indeed, Drude Cu itself yields $\operatorname{Im} B_x^{(r)} = +40.6232\,\mathrm{nT} > 0$ at $f_d = 50\,\mathrm{Hz}$, $h = 10\,\mathrm{mm}$, $x = 100\,\mathrm{mm}$); instead, a certified $J_1$-tail bound establishes $\operatorname{Im} B_x^{(r)} < 0$ for the checked models and experimental geometries of `arXiv:2611.25856` ($f_d \in \{12,15,20,25,50\}\,\mathrm{Hz}$, $h,x \in [42,62]\,\mathrm{mm}$), reconciling the opposite sign reported in `arXiv:2611.25856` Secs. V–VI (and all four monotonicity trends) under complex conjugation $e^{-i\omega_d t} \leftrightarrow e^{+i\omega_d t}$. Building on `arXiv:2207.03810` (`EPL 139, 66001, 2022`)—which already found that the KM nonlocal model yields an oscillating-dipole field over copper indistinguishable from the plasma model with a negligible imaginary part—re-evaluates that result quantitatively at the specific parameters of `arXiv:2611.25856` ($k_\perp / k_{\mathrm{crit}} \approx 3 \times 10^{-6} \ll 1$, finite slab $D = 25\,\mathrm{mm}$, giving $|B_x^{(r)}| = 431.71\,\mathrm{nT}$, $\varphi^{(r)} \approx 0^\circ$, `+56.9%` to `+125.1%` above experiment at $h = x = 42\,\mathrm{mm}$). Quantifies the Au–Au Casimir pressure error across local Drude, local plasma, exact 3D nonlocal specular Kliewer–Fuchs (Warren–Ferrell and Conti–Vignale), full KM, and domain-restricted KM ($k \le k_{\mathrm{crit}}$).
4. **Theorem 4 (Verbatim Primary-Source Errata Audit across Five OA arXiv Preprints):**
   Documents exact LaTeX-source-verified discrepancies with equations and numerical checks across `arXiv:2506.14955`, `arXiv:2411.12538v2`, `arXiv:2112.07283v2`, `arXiv:2611.25856`, and `arXiv:2508.10534` (cross-checked against `arXiv:2305.16762`).

**What remains open:** This work does not resolve why precision Au/Ni Casimir measurements and the Cu oscillating-dipole experiment (`arXiv:2611.25856`) disagree with local Drude predictions; it does not treat strongly correlated non-Fermi liquids, topological edge states, or ab initio DFT/GW surface-geometry Casimir calculations beyond homogeneous specular/diffuse electron-gas models.

---

## Preliminaries and Notation

We adopt SI units with $c = 299\,792\,458\,\mathrm{m/s}$, $\hbar$, $k_B$, $e$, $m_e$, $\mu_0 = 4\pi \times 10^{-7}\,\mathrm{H/m}$, $\varepsilon_0 = (\mu_0 c^2)^{-1}$, and harmonic time dependence $e^{-i\omega t}$ (matching `arXiv:2112.07283v2`, `arXiv:2611.25856`, `arXiv:2508.10534`, and `arXiv:2411.12538v2`). The phenomenological 3D KM permittivities (`arXiv:2112.07283v2`, Eq. (7)) are

$$
\varepsilon_n^{\mathrm{Tr}}(\omega, k) = \varepsilon_c^{(n)}(\omega) - \frac{\omega_{p,n}^2}{\omega(\omega + i\gamma_n)}\left(1 + i\frac{v_n^{\mathrm{Tr}} k}{\omega}\right),
\qquad
\varepsilon_n^{\mathrm{L}}(\omega, k) = \varepsilon_c^{(n)}(\omega) - \frac{\omega_{p,n}^2}{\omega(\omega + i\gamma_n)}\left(1 + i\frac{v_n^{\mathrm{L}} k}{\omega}\right)^{-1},
$$

where $k = |\mathbf{k}| = \sqrt{k_x^2 + k_y^2 + k_z^2}$, $\varepsilon_c^{(n)}(\omega) = 1 + \sum_{j=1}^{K_n} g_{n,j}/(\omega_{n,j}^2 - \omega^2 - i\gamma_{n,j}\omega)$ (`arXiv:2112.07283v2`, Eq. (25)), and $k_{\mathrm{crit}, n} = \gamma_n / v_n^{\mathrm{Tr}}$ is the damping-sign threshold previously identified in `arXiv:2506.14955` (after Eq. (9)) and `arXiv:2411.12538v2` (after Eq. (35)).

Primary-source parameters used directly for apples-to-apples comparison:

- **Au** (`arXiv:2112.07283v2`, Sec. IV, experiment [27]): $\hbar\omega_p = 8.9\,\mathrm{eV}$, $\hbar\gamma = 35.7\,\mathrm{meV}$, $v_{F,\mathrm{Au}}^{(\mathrm{eq.32})} = \sqrt{2\hbar\omega_p/m_e} = 1.7694 \times 10^6\,\mathrm{m/s}$ (true free-electron Au for $n = 5.90\times 10^{28}\,\mathrm{m}^{-3}$: $v_{F,\mathrm{Au}}^{\mathrm{free}} = 1.394\times 10^6\,\mathrm{m/s}$), $v^{\mathrm{Tr}} = v^{\mathrm{L}} = \frac{3}{2} v_{F,\mathrm{Au}}^{(\mathrm{eq.32})} = 2.654\times 10^6\,\mathrm{m/s}$, giving $k_{\mathrm{crit,Au}} = 2.0439\times 10^7\,\mathrm{m}^{-1}$ ($k_{\mathrm{crit,Au}}^{-1} = 48.93\,\mathrm{nm}$).
- **Cu** (`arXiv:2611.25856`, Secs. III–VI): $\omega_p = 1.12\times 10^{16}\,\mathrm{rad/s}$, $\gamma = 1.93\times 10^{13}\,\mathrm{rad/s}$, $\sigma = 5.77\times 10^7\,\mathrm{S/m}$, plate thickness $D = 25\,\mathrm{mm}$, emitter dipole moment $m_0^e = 2.98\times 10^{-3}\,\mathrm{A\,m}^2$, sensor effective area $A_{\mathrm{eff}}^s = 2.490\times 10^{-2}\,\mathrm{m}^2$, $v_{F,\mathrm{Cu}}^{(\mathrm{eq.32})} = 1.6103\times 10^6\,\mathrm{m/s}$, $v^{\mathrm{Tr}} = \frac{3}{2} v_{F,\mathrm{Cu}}^{(\mathrm{eq.32})} = 2.4155\times 10^6\,\mathrm{m/s}$, giving $k_{\mathrm{crit,Cu}} = 7.9900\times 10^6\,\mathrm{m}^{-1}$ ($k_{\mathrm{crit,Cu}}^{-1} = 125.16\,\mathrm{nm}$).

---

## Theorem 1 — General Microscopic Off-Shell No-Go and Real-Space Screening Theorem

### 1(a). Schwinger–Keldysh / Kadanoff–Baym Response, Ward–Takahashi Identity, and $f$-Sum Rule

Consider an interacting, homogeneous, rotationally invariant, inversion-symmetric 3D electron system coupled to a background electromagnetic field $A_\mu$ on the closed-time (Schwinger–Keldysh) contour $\mathcal{C}$. From the exact Dyson equation $G^{-1} = G_0^{-1} - \Sigma$ and the $U(1)$ gauge variation $\delta G^{-1} / \delta A_\mu = \Lambda^\mu$, the retarded polarization tensor $\Pi_R^{\mu\nu}(\omega, \mathbf{k}) = -i \int d^4x\, e^{i(\omega t - \mathbf{k}\cdot\mathbf{x})} \theta(t)\langle [J^\mu(x), J^\nu(0)]\rangle$ obeys the exact Ward–Takahashi identity (Kadanoff–Baym conserving approximation if $\Sigma = \delta \Phi[G]/\delta G$):

$$
\omega \Pi_R^{0\nu}(\omega, \mathbf{k}) - k_i \Pi_R^{i\nu}(\omega, \mathbf{k}) = 0.
$$

Rotational and inversion invariance decompose the spatial block as $\Pi_R^{ij}(\omega, \mathbf{k}) = \Pi_{\mathrm{L}}(\omega, k)\hat{k}_i\hat{k}_j + \Pi_{\mathrm{Tr}}(\omega, k)(\delta_{ij} - \hat{k}_i\hat{k}_j)$, giving

$$
\varepsilon^{\mathrm{L}}(\omega, k) - 1 = -\frac{\Pi_{\mathrm{L}}(\omega, k)}{\varepsilon_0 \omega^2} = \frac{\Pi_R^{00}(\omega, k)}{\varepsilon_0 k^2},
\qquad
\varepsilon^{\mathrm{Tr}}(\omega, k) - 1 = -\frac{\Pi_{\mathrm{Tr}}(\omega, k)}{\varepsilon_0 \omega^2}.
$$

**Spectral representation and $f$-sum rule:** For a causal equilibrium response with $\operatorname{Im}\varepsilon^{\mathrm{L,Tr}}(\omega, k) \ge 0$ for $\omega > 0$ and standard high-frequency asymptote $\varepsilon^{\mathrm{Tr}}(\omega, k) = 1 - \omega_p^2/\omega^2 + O(\omega^{-4})$ (for the matter-subtracted response), the subtracted Kramers–Kronig relation yields

$$
R_T(k) + \frac{2}{\pi}\int_{0^+}^{\infty} \omega \operatorname{Im}\varepsilon^{\mathrm{Tr}}(\omega, k)\, d\omega = \omega_p^2,
\qquad
R_T(k) \equiv -\lim_{\omega\to 0} \omega^2 \operatorname{Re}\varepsilon^{\mathrm{Tr}}(\omega, k),
$$

where $\operatorname{Im}\varepsilon^{\mathrm{Tr}}(\omega, k) \ge 0$ enforces the **upper bound** $R_T(k) \le \omega_p^2$, and $R_T(k)$ relates to the static magnetic permeability via $1 - \mu_0/\mu(0, k) = -R_T(k)/(c^2 k^2)$ (cf. `arXiv:2411.12538v2`, Eq. (A.5)). **Sign caveat:** The lower bound $R_T(k) \ge 0$ holds only for a **diamagnetic** (or orbital-only) static response with $\mu(0, k) \le \mu_0$ (for which $0 \le R_T^{\mathrm{orb}}(k) \le \omega_p^2$); for a **net paramagnetic** system with $\mu(0, k) > \mu_0$ (such as a spin-1/2 electron gas including Pauli spin paramagnetism, where spin-magnetization currents add positive spectral weight to $\frac{2}{\pi}\int_{0^+}^\infty \omega\operatorname{Im}\varepsilon^{\mathrm{Tr}}\,d\omega$ without a diamagnetic $A^2$ term), the integral exceeds $\omega_p^2$ and the relation above gives **$R_T(k) < 0$**. In either case, a finite static bulk magnetic susceptibility $\chi(0) = \lim_{k\to 0} [\mu(0, k)/\mu_0 - 1]$ forces $R_T(k) = O(k^2)$ as $k \to 0$.

### 1(b). Exact Boltzmann–Landau Continued Fraction with Arbitrary $\{\gamma_\ell\}_{\ell\ge 1}$ and $(F_0^s, F_1^s)$

Consider the linearized 3D Landau kinetic equation for a spherical Fermi surface with quasiparticle energy $\delta\varepsilon_{\mathbf{p}} = \sum_{\mathbf{p}'} f_{\mathbf{p}\mathbf{p}'} \delta n_{\mathbf{p}'}$, Landau parameters $F_\ell^s$, effective mass $m^*/m = 1 + F_1^s/3$, quasiparticle Fermi velocity $v_F^* = v_F / (1 + F_1^s/3)$, and the **most general** rotationally invariant elastic/inelastic linearized collision operator preserving particle number ($\gamma_0 = 0$) with distinct relaxation rates $\gamma_\ell > 0$ for every spherical harmonic $\ell \ge 1$ (dipole/momentum $\gamma_1$, quadrupole/shear-viscosity $\gamma_2$, octupole $\gamma_3$, $\dots$):

$$
-i\omega\,\delta n_{\mathbf{p}} + i\mathbf{k}\cdot\mathbf{v}_{\mathbf{p}}\,\delta\tilde{n}_{\mathbf{p}} - e\mathbf{E}\cdot\mathbf{v}_{\mathbf{p}}\frac{\partial n_0}{\partial\varepsilon_{\mathbf{p}}} = -\sum_{\ell=1}^{\infty} \gamma_\ell \mathcal{P}_\ell[\delta\tilde{n}_{\mathbf{p}}],
$$

where $\delta\tilde{n}_{\mathbf{p}} = \delta n_{\mathbf{p}} - (\partial n_0/\partial\varepsilon_{\mathbf{p}})\delta\varepsilon_{\mathbf{p}}$ is the deviation from local equilibrium. Expanding $\delta\tilde{n}_{\mathbf{p}} = (-\partial n_0/\partial\varepsilon_{\mathbf{p}})\sum_{\ell\ge |m|} c_\ell P_\ell^m(\cos\theta) e^{im\phi}$ and projecting onto $P_\ell^m$ yields an exact tridiagonal system whose coupling coefficients are

$$
a_\ell^{(m)} \equiv \frac{\bigl|\langle \ell, m | \cos\theta | \ell+1, m\rangle\bigr|^2}{\langle \ell, m | \ell, m\rangle \langle \ell+1, m | \ell+1, m\rangle}
= \frac{(\ell - m + 1)(\ell + m + 1)}{(2\ell + 1)(2\ell + 3)}.
$$

SymPy verifies the exact rational continued-fraction sequences:

- **Transverse channel ($m = \pm 1$):** $a_\ell^{\mathrm{T}} = \frac{1}{5}, \frac{8}{35}, \frac{5}{21}, \frac{8}{33}, \frac{35}{143}, \dots$ ($\ell = 1, 2, 3, 4, 5, \dots$).
- **Longitudinal channel ($m = 0$):** $a_\ell^{\mathrm{L}} = \frac{1}{3}, \frac{4}{15}, \frac{9}{35}, \frac{16}{63}, \frac{25}{99}, \frac{36}{143}, \dots$ ($\ell = 0, 1, 2, 3, 4, 5, \dots$).

Let $\alpha_\ell \equiv 1 + F_\ell^s / (2\ell + 1)$, so for $F_\ell^s = 0$ ($\ell \ge 2$) we have $\alpha_0 = 1 + F_0^s$, $\alpha_1 = 1 + F_1^s / 3 = m^*/m$, and $\alpha_\ell = 1$ ($\ell \ge 2$), with bare plasma frequency $\omega_p^2 = n e^2 / (\varepsilon_0 m)$ and $\gamma_0 = 0$ by particle-number conservation. Expanding $\delta n_{\mathbf{p}} = (-\partial n_0/\partial\varepsilon_{\mathbf{p}})\sum_{\ell} d_\ell P_\ell^m e^{im\phi}$ gives $c_\ell = \alpha_\ell d_\ell$, so projecting the kinetic equation onto $P_\ell^m$ yields the exact tridiagonal system (in symmetric basis)

$$
\left(\frac{\omega}{\alpha_\ell} + i\gamma_\ell\right) c_\ell - v_F^* k \left(\sqrt{a_{\ell-1}^{(m)}}\, c_{\ell-1} + \sqrt{a_\ell^{(m)}}\, c_{\ell+1}\right) = -i e v_F^* E_m \delta_{\ell,1},
$$

and since $e^2 N(0)(v_F^*)^2/3 = n e^2/m^* = \varepsilon_0 \omega_p^2/\alpha_1$, the response is $\Delta\varepsilon_m(\omega, k) = -\frac{\omega_p^2}{\omega\,\alpha_1} (M^{-1})_{1,1}$. Multiplying the $\ell = 1$ row by $\alpha_1 = 1 + F_1^s/3$ shifts $\gamma_1 \mapsto \alpha_1\gamma_1$ and multiplies the first coupling ($a_1^{\mathrm{T}}$ or $a_0^{\mathrm{L}}, a_1^{\mathrm{L}}$) by $\alpha_1$, while higher couplings ($\ell \ge 2$) carry $\alpha_\ell = 1$. Setting $\tilde{\omega}_\ell = \omega + i\gamma_\ell$ for $\ell \ge 2$, the exact transverse conduction response is the infinite Jacobi continued fraction

$$
\Delta\varepsilon^{\mathrm{Tr}}(\omega, k) = -\frac{\omega_p^2}{\omega}\,\frac{1}{\omega + i\gamma_1\bigl(1 + F_1^s/3\bigr) - \dfrac{\bigl(1 + F_1^s/3\bigr) a_1^{\mathrm{T}} (v_F^*)^2 k^2}{\tilde{\omega}_2 - \dfrac{a_2^{\mathrm{T}} (v_F^*)^2 k^2}{\tilde{\omega}_3 - \cdots}}}.
$$

**Proof of exact off-shell analyticity and absence of linear $|k|$:**
For any $\gamma_1, \gamma_2 > 0$ (and arbitrary $\gamma_\ell \ge 0$ for $\ell \ge 3$), and arbitrary $F_0^s > -1$, $F_1^s > -3$ (verified identically from the exact $\ell_{\max} = 4$ SymPy matrix solve and numerically at $\ell_{\max} = 12$ across five nonzero $(F_0^s, F_1^s)$ pairs in `verify.py`), the small-$k$ expansion is

$$
\frac{\Delta\varepsilon^{\mathrm{Tr}}(\omega, k)}{\Delta\varepsilon_D(\omega)} = 1 + \frac{\bigl(1 + F_1^s/3\bigr)(v_F^*)^2 k^2}{5\bigl[\omega + i\gamma_1\bigl(1 + F_1^s/3\bigr)\bigr](\omega + i\gamma_2)} + O(k^4),
\qquad \Delta\varepsilon_D(\omega) = -\frac{\omega_p^2}{\omega\bigl[\omega + i\gamma_1\bigl(1 + F_1^s/3\bigr)\bigr]}.
$$

- The coefficient of $k^1$ vanishes identically (`0`).
- Setting $F_1^s = 0$ and $\gamma_\ell = \gamma$ recovers the Warren–Ferrell semiclassical transverse Lindhard expansion $f_T(z\to 0, u) = 1 + \frac{1}{5 u^2} + \frac{3}{35 u^4} + O(u^{-6})$ (since $a_1^{\mathrm{T}} = 1/5$ and $(a_1^{\mathrm{T}})^2 + a_1^{\mathrm{T}} a_2^{\mathrm{T}} = 1/25 + 8/175 = 3/35$).
- In the **momentum-conserving hydrodynamic limit** ($\gamma_1 = 0$, $\gamma_2 > 0$), $\Delta\varepsilon^{\mathrm{Tr}}(\omega, k) = -\frac{\omega_p^2}{\omega[\omega + i\nu(\omega) k^2]} + O(k^4)$ exhibits an exact Stokes-viscous pole with dynamical shear modulus $\nu(\omega) = \frac{(1 + F_1^s/3)(v_F^*)^2 \tau_c}{5(1 - i\omega\tau_c)}$ ($\tau_c = 1/\gamma_2$), matching D. Valentinis, *Phys. Rev. Research* **3**, 023076 (2021) (`arXiv:2003.06619`, Eq. (4)), and static kinematic shear viscosity $\nu_{\mathrm{sh}} = \nu(0) = \frac{(1 + F_1^s/3)(v_F^*)^2}{5\gamma_2} = \frac{v_F^2}{5\gamma_2(1 + F_1^s/3)}$ (`arXiv:2003.06619`, Eq. (5))—purely $O(k^2)$, **not** $O(k)$.
- In the **longitudinal channel** ($m = 0$), particle-number conservation ($\gamma_0 = 0$) couples $c_0$ via $\alpha_0\alpha_1 a_0^{\mathrm{L}} = (1 + F_0^s)(1 + F_1^s/3)/3$ to yield the exact diffusive pole $\Delta\varepsilon^{\mathrm{L}}(\omega, k) \simeq \frac{i\sigma_0}{\varepsilon_0(\omega + i D k^2)}$ with $\sigma_0 = \frac{\varepsilon_0\omega_p^2}{\gamma_1(1 + F_1^s/3)}$ and Einstein diffusion constant $D = \frac{(v_F^*)^2(1 + F_0^s)}{3\gamma_1}$ (where $\alpha_1$ cancels), and static screening limit $\Delta\varepsilon^{\mathrm{L}}(0, k) = \frac{3\omega_p^2}{(v_F^*)^2(1 + F_0^s)(1 + F_1^s/3) k^2}$ (verified identically via SymPy matrix limit and numerically at $\ell_{\max} = 12$ in `verify.py`).

Thus **no** choice of angular relaxation spectrum $\{\gamma_\ell\}_{\ell\ge 1}$ or Fermi-liquid Landau parameters $(F_0^s, F_1^s)$ produces the KM $i v^{\mathrm{Tr,L}} k / \omega$ terms.

### 1(c). Exact Dressed-Bubble Analyticity (Impurities and Migdal–Eliashberg / Holstein Phonons)

In the real-time Keldysh/Matsubara polarization bubble with any local causal retarded fermion self-energy $\Sigma^R(\epsilon)$ obeying $\Gamma(\epsilon) \equiv -\operatorname{Im}\Sigma^R(\epsilon) \ge \Gamma_0 > 0$ (e.g., impurity scattering plus Einstein/Holstein electron–phonon scattering at finite $T$), the angular kernel entering the small-$k$ current-current correlator takes the form

$$
K_T(\omega, k; \epsilon) = \frac{3}{4} \int_{-1}^{1} \frac{(1 - c^2)\bigl[\omega + 2i\Gamma(\epsilon)\bigr]}{\omega + 2i\Gamma(\epsilon) - v_F k c}\, dc.
$$

Because the denominator has zero roots inside the complex strip $|\operatorname{Im} k| < 2\Gamma_0 / v_F$ (and even for real $k$ obeys $|v_F k c| < 2\Gamma_0$ on the open disk $|k| < 2\Gamma_0 / v_F$), $K_T(\omega, k; \epsilon)$ is **holomorphic in $k^2$** at $k = 0$. Every odd power of $k$ vanishes identically by parity $c \mapsto -c$, and the $\omega \to 0$ limit yields a finite DC conductivity (simple $1/\omega$ pole, zero double pole). Verified in 60-dps `mpmath`: at $v_F k / \Gamma = 10^{-3}, 10^{-2}, 10^{-1}$, the normalized residual $|K_T - (1 - k^2/5 + 3k^4/35)| / k^6$ stays bounded by an $O(1)$ constant (`verify.py` certifies `< 0.1` against the exact coefficient `1/21 = 0.0476...`).

### 1(d). Exact (3+1)D Massive Relativistic Dirac QED Static Orbital Diamagnetism and Uehling Scaling

For (3+1)D massive QED with Dirac fermions of mass $m > 0$, charge $e$, chemical potential $\mu = E_F = \sqrt{k_F^2 + m^2}$, and $T = 0$:

1. **Vacuum polarization (Uehling):** $\Pi_{\mathrm{vac}}^{\mu\nu}(q) = (q^\mu q^\nu - g^{\mu\nu} q^2)\Pi(q^2)$ with $\Pi(q^2) = -\frac{2\alpha}{\pi}\int_0^1 dx\, x(1-x)\ln\frac{m^2 - x(1-x)q^2}{m^2}$. In the static limit $q^2 = -k^2$, $\Pi(-k^2) = -\frac{\alpha}{15\pi}\frac{k^2}{m^2} + O(k^4/m^4)$, strictly analytic in $k^2$.
2. **Dense-matter static magnetic susceptibility (full spin-1/2 vs. orbital-only):** The exact Landau-level grand potential pressure at $B \neq 0$ (with $E_n = \sqrt{p_z^2 + m^2 + 2eBn}$ and degeneracy $2 - \delta_{n0}$) is $P(B) = \frac{eB}{2\pi^2}\sum_{n=0}^{\infty} (2 - \delta_{n0})\, F\bigl(\sqrt{m^2 + 2eBn}\bigr)$, where $F(M) = \frac{1}{2}[\mu p_{\max} - M^2\operatorname{asinh}(p_{\max}/M)]$ for $M < \mu$. By Euler–Maclaurin summation, the **full** spin-1/2 Dirac matter static susceptibility (including both spin/Pauli paramagnetism and orbital/Landau diamagnetism) is $\chi_{\mathrm{tot}}(k_F, m)/\alpha = +\frac{2}{3\pi}\operatorname{asinh}(k_F/m) > 0$ (`+0.1870332841` at $k_F/m = 1$, $T = 0$; verified independently by finite-temperature Landau-level summation in `compute_heavy.py`), whereas the midpoint-shifted (purely orbital) Euler–Maclaurin term is

$$
\frac{\chi_{\mathrm{orb}}(k_F, m)}{\alpha} = -\frac{1}{3\pi}\operatorname{asinh}\!\left(\frac{k_F}{m}\right)
\xrightarrow{k_F \ll m} -\frac{\alpha}{3\pi}\frac{v_F}{c} \quad (\text{exact nonrelativistic Landau diamagnetism}).
$$

At $k_F / m = 1$, `mpmath` 60-dps differentiation matches $-\frac{1}{3\pi}\operatorname{asinh}(1) = -0.0935166421$ to `< 1e-30`. Crucially, $\chi_{\mathrm{orb}}$ is **not** the full static transverse response including spin: the full relativistic Dirac electron gas is net paramagnetic ($\chi_{\mathrm{tot}} = \chi_{\mathrm{orb}} + \chi_{\mathrm{spin}} > 0$, with $\chi_{\mathrm{tot}} - \chi_{\mathrm{orb}} = +\frac{\alpha}{\pi}\operatorname{asinh}(k_F/m)$, reducing to Pauli paramagnetism $\chi_{\mathrm{Pauli}} = -3\chi_{\mathrm{Landau}}$ for $k_F \ll m$), so its full static double-pole residue (including the vacuum Uehling term $-\frac{\alpha}{15\pi}k^2/m^2$) is $R_T(k) = -\bigl(1 - \mu_0/\mu(0, k)\bigr)c^2 k^2 \simeq -\chi_{\mathrm{tot}} c^2 k^2 < 0$ (unlike the orbital-only piece $R_T^{\mathrm{orb}}(k) \simeq -\chi_{\mathrm{orb}} c^2 k^2 > 0$). Nevertheless, the **$O(k^2)$ scaling conclusion holds in both cases** (or $O(k^2 \ln(k_F/m))$ as $m \to 0$, regulated by $\max(T, \mu, k)$)—never $O(k)$.

*(Why the graphene analogy fails: in `arXiv:2305.16762` Eq. (16), undoped $T = 0$, $\Gamma = 0$ graphene has $\varepsilon^{\mathrm{Tr}}(\omega, k) - 1 = -\frac{\pi\alpha kc}{2\omega^2}\sqrt{v_F^2 k^2 - \omega^2} \to -\frac{\pi\alpha c v_F}{2}\frac{k^2}{\omega^2}$, which is strictly $O(k^2)$ in $k$! Its $1/k$ sheet magnetic susceptibility occurs solely because a 2D Dirac cone at $\mu = T = 0$ lacks a Fermi scale $k_F$; any metallic Fermi surface $\mu \gg k_B T$ or $\Gamma > 0$ removes that singularity.)*

### 1(e). Exact 3D Real-Space Non-Locality and Unscreened Power-Law Tails

Any finite-range analytic bulk kernel yields exponential screening. For the KM static longitudinal permittivity $\varepsilon^{\mathrm{L}}(0, k) = 1 + b_n / |k|$ ($b_n = \omega_{p,n}^2/(\gamma_n v_n^{\mathrm{L}})$), the 3D Fourier transform of the screened potential of a point charge $Q$ has the exact closed form (in terms of $u = b_n r$, $\operatorname{si}(u) = \operatorname{Si}(u) - \pi/2$):

$$
\frac{\phi_{\mathrm{KM}}(r)}{Q / (4\pi\varepsilon_0 r)} = \frac{2}{\pi}\int_0^\infty \frac{\sin(kr)}{k + b_n}\,dk
= \frac{2}{\pi}\bigl[\operatorname{ci}(b_n r)\sin(b_n r) - \operatorname{si}(b_n r)\cos(b_n r)\bigr]
\sim \frac{2}{\pi b_n r} - \frac{4}{\pi (b_n r)^3} + O\bigl((b_n r)^{-5}\bigr).
$$

Hence $\phi_{\mathrm{KM}}(r) \propto 1/r^2$—an **unscreened algebraic electric-dipole-like tail** inside a bulk metal. **Scale distinction vs. true Thomas–Fermi screening:** the KM wavevector $b_n = \omega_{p,n}^2/(\gamma_n v_n^{\mathrm{L}})$ is **not** the Thomas–Fermi wavevector $k_{\mathrm{TF}} = \sqrt{3}\,\omega_p / v_F$. For Au ($\hbar\omega_p = 8.9\,\mathrm{eV}$, $\hbar\gamma = 35.7\,\mathrm{meV}$, $b_{\mathrm{Au}} = 1.2701\times 10^{12}\,\mathrm{m}^{-1}$), true Thomas–Fermi gives $k_{\mathrm{TF}}^{\mathrm{free}} = 1.6797\times 10^{10}\,\mathrm{m}^{-1}$ (free-electron $v_{F,\mathrm{Au}}^{\mathrm{free}} = 1.3943\times 10^6\,\mathrm{m/s}$, $b_{\mathrm{Au}}/k_{\mathrm{TF}}^{\mathrm{free}} = 75.6126$) and $k_{\mathrm{TF}}^{(\mathrm{eq.32})} = 1.3236\times 10^{10}\,\mathrm{m}^{-1}$ (`arXiv:2112.07283v2` Eq. (32) $v_{F,\mathrm{Au}} = 1.7694\times 10^6\,\mathrm{m/s}$, $b_{\mathrm{Au}}/k_{\mathrm{TF}}^{(\mathrm{eq.32})} = 95.9555$). Thus at short distance $b_n r = 10$ ($k_{\mathrm{TF}} r = 0.104$–$0.132$), true Thomas–Fermi screening is only $e^{-k_{\mathrm{TF}} r} = 0.8761$–$0.9010$ and $\phi_{\mathrm{KM}}$ (`0.06251`) is **`14.0x`–`14.4x` smaller** than $\phi_{\mathrm{TF}}$, **not** larger; the asymptotic $1/r^2$ tail takes over at large distance $k_{\mathrm{TF}} r \gg 1$ (e.g., $b_n r = 1000, 10000$ in the table below, verified in `compute_heavy.py` / `results_heavy.json`). Likewise, the non-analytic branch points $k_z = \pm i k_\perp$ of $\sqrt{k_\perp^2 + k_z^2}$ in `arXiv:2112.07283v2` Eq. (6) modify the deep-interior static transverse magnetic field decay from pure exponential $e^{-k_\perp z}$ (local Landau diamagnetism) to an algebraic-exponential branch-cut decay $e^{-k_\perp z}/(k_\perp z)^{3/2}$ at fixed $k_\perp > 0$, becoming pure algebraic $1/r^2$ in the 3D isotropic ($k_\perp = 0$ / point-source) kernel.

| $b_n r$ | $\phi_{\mathrm{KM}}/\phi_{\mathrm{C}}$ | Asym. $\frac{2}{\pi}(u^{-1}-2u^{-3}+24u^{-5})$ | $\phi_{\mathrm{TF}}^{\mathrm{free}}$ ($k_{\mathrm{TF}}^{\mathrm{free}}r$) | $\phi_{\mathrm{KM}}/\phi_{\mathrm{TF}}^{\mathrm{free}}$ | $\phi_{\mathrm{TF}}^{(\mathrm{eq.32})}$ ($k_{\mathrm{TF}}^{(\mathrm{eq.32})}r$) | $\phi_{\mathrm{KM}}/\phi_{\mathrm{TF}}^{(\mathrm{eq.32})}$ | `quadosc` err |
|---|---|---|---|---|---|---|---|
| 1 | `0.3956271183` | n/a (divergent) | `0.9869` (`0.013`) | `0.4009` | `0.9896` (`0.010`) | `0.3998` | `0.00e+00` |
| 5 | `0.1197754103` | `0.12202728` | `0.9360` (`0.066`) | `0.1280` | `0.9492` (`0.052`) | `0.1262` | `9.72e-63` |
| 10 | `0.0625103544` | `0.06254153` | `0.8761` (`0.132`) | `0.07135` (`14.0x` smaller) | `0.9010` (`0.104`) | `0.06938` (`14.4x` smaller) | `3.89e-62` |
| 50 | `0.0127222578` | `0.01272226` | `0.5162` (`0.661`) | `0.02465` | `0.5939` (`0.521`) | `0.02142` | — |
| 100 | `0.0063649260` | `0.00636493` | `0.2665` (`1.323`) | `0.02389` | `0.3527` (`1.042`) | `0.01805` | — |
| 1000 | `0.0006366185` | `0.00063662` | `1.8043e-06` (`13.23`) | `3.5283e+02` | `2.9785e-05` (`10.42`) | `2.1374e+01` | — |
| 10000 | `6.366198e-05` | `6.366198e-05` | `3.6576e-58` (`132.25`) | `1.7405e+53` | `5.4956e-46` (`104.21`) | `1.1584e+41` | — |

For the massive (3+1)D Dirac susceptibility check (`part4_microscopic_arb`), independent finite-temperature Landau-level summation at $k_F/m = 1$, $T/m = 0.15$ yields $\chi_{\mathrm{tot}}/\alpha = 0.174870$ vs. analytic $0.174996$ (relative error `7.15e-4`), and the $T=0$ orbital derivative agrees with $-\frac{1}{3\pi}\operatorname{asinh}(k_F/m)$ to `< 5.4e-20` across $k_F/m \in \{0.01, 0.1, 1.0, 5.0\}$ (nonrelativistic ratio `0.999983` at $k_F/m = 0.01$).

---

## Theorem 2 — Kramers–Kronig vs. Passivity, Complex-$k_z$ Cuts, and All-$K_n$-Oscillator High-$k$ Instability

### 2(a). Exact Verification of `arXiv:2112.07283v2` Eqs. (12), (17), (26), and (29)

For fixed real $k > 0$, $\varepsilon_n^{\mathrm{Tr}}(\omega, k)$ is meromorphic in $\omega$ with poles solely at $\omega = 0$ (double pole with coefficient $-\omega_{p,n}^2 v_n^{\mathrm{Tr}} k / \gamma_n$ and simple pole $+i\omega_{p,n}^2(\gamma_n - v_n^{\mathrm{Tr}} k)/\gamma_n^2$), at $\omega = -i\gamma_n$, and at the passive core poles $\operatorname{Im}\omega < 0$. SymPy verifies the exact partial-fraction subtraction identity underlying Eq. (26) of `arXiv:2112.07283v2`:

$$
-\frac{\omega_{p,n}^2 v_n^{\mathrm{Tr}} k \gamma_n}{x^2(x^2 + \gamma_n^2)} = -\frac{\omega_{p,n}^2 v_n^{\mathrm{Tr}} k}{\gamma_n}\left(\frac{1}{x^2} - \frac{1}{x^2 + \gamma_n^2}\right),
$$

and `python-flint` 80-dps Arb quadrature verifies the exact $l=0$ analytic integral in Eq. (12) ($b = 2.5, k_\perp = 1.0$) to `< 1e-48`. **Crucial distinction:** Upper-half-plane analyticity in $\omega$ guarantees the mathematical Kramers–Kronig identity (Eq. (26)/(29)) at *all* $k$, **even when passivity fails** ($\operatorname{Im}\varepsilon_n^{\mathrm{Tr}}(\omega, k) = \frac{\omega_{p,n}^2(\gamma_n - v_n^{\mathrm{Tr}} k)}{\omega(\omega^2 + \gamma_n^2)} < 0$ for all $\omega > 0$ when $k > k_{\mathrm{crit}}$) and the $f$-sum-rule upper bound $R_T(k) = \omega_{p,n}^2 k / k_{\mathrm{crit}} \le \omega_{p,n}^2$ is violated.

### 2(b). Exact Universal High-$k$ Instability Theorem for Arbitrary Finite-$K_n$ Passive Lorentz Cores

**Theorem 2(b).** *Let $\varepsilon_c(\omega) = 1 + \sum_{j=1}^{K_n} g_j / (\omega_j^2 - \omega^2 - i\gamma_j\omega)$ be **any** finite sum ($K_n \ge 0$) of passive Lorentz oscillators with $g_j > 0$, $\omega_j > 0$, $\gamma_j > 0$, and let $\omega_p, \gamma, v^{\mathrm{Tr}} > 0$. Then the bulk transverse KM dispersion relation $c^2 k^2 - \omega^2 \varepsilon^{\mathrm{Tr}}(\omega, k) = 0$ (equivalently $c^2 k^2 + s^2 \varepsilon_c(is) + \omega_p^2 (s + v^{\mathrm{Tr}} k)/(s + \gamma) = 0$ with $s = -i\omega$) possesses a pair of exponentially growing modes ($\operatorname{Re} s = \operatorname{Im}\omega > 0$) for **all** sufficiently large $k$, with exact asymptotic expansion*

$$
s_\pm(k) = \pm i c k + \frac{v^{\mathrm{Tr}}\omega_p^2 \pm i c\bigl(\omega_p^2 + \sum_{j=1}^{K_n} g_j\bigr)}{2 c^2 k}
- \frac{\gamma\omega_p^2 + \sum_{j=1}^{K_n} g_j \gamma_j}{2 c^2 k^2} + O(k^{-3}).
$$

*Proof.* Set $\epsilon = 1/k \to 0^+$ and expand $s = i c / \epsilon + d_0 + d_1 \epsilon + d_2 \epsilon^2 + O(\epsilon^3)$. At $O(\epsilon^{-2})$, $c^2 + (ic)^2 = 0$. At $O(\epsilon^{-1})$, $2 i c d_0 = 0 \implies d_0 = 0$. At $O(\epsilon^0)$, since $\varepsilon_c(is) = 1 - \epsilon^2 c^{-2}\sum_j g_j + i\epsilon^3 c^{-3}\sum_j g_j\gamma_j + O(\epsilon^4)$ and $\frac{s + v^{\mathrm{Tr}}/\epsilon}{s+\gamma} = 1 - i(v^{\mathrm{Tr}}/c) - \epsilon[\gamma/c \cdot (-i) + \gamma v^{\mathrm{Tr}}/c^2] + O(\epsilon^2)$, collecting terms gives

$$
2 i c d_1 + \sum_{j=1}^{K_n} g_j + \omega_p^2\left(1 - i\frac{v^{\mathrm{Tr}}}{c}\right) = 0
\implies d_1 = \frac{v^{\mathrm{Tr}}\omega_p^2 + i c\bigl(\omega_p^2 + \sum_j g_j\bigr)}{2 c^2}.
$$

At $O(\epsilon^1)$, collecting the purely imaginary terms (which yield $\operatorname{Re} d_2$ upon dividing by $2ic$) yields

$$
\operatorname{Re} d_2 = -\frac{\gamma\omega_p^2 + \sum_{j=1}^{K_n} g_j \gamma_j}{2 c^2}.
$$

Both $\operatorname{Re} d_1$ and $\operatorname{Re} d_2$ are verified symbolically in SymPy (for generic $K_n = 2$ with free positive parameters, and by linearity of the $O(\epsilon^3)$ core-damping term the sum extends immediately to all $K_n \ge 0$). Therefore $\operatorname{Im}\omega_\pm(k) > 0$ for all $k > k_{\mathrm{asym}} \bigl(1 + O(k_{\mathrm{asym}}^{-1})\bigr)$ where

$$
k_{\mathrm{asym}} \equiv \frac{\gamma + \omega_p^{-2}\sum_{j=1}^{K_n} g_j \gamma_j}{v^{\mathrm{Tr}}}.
$$

No passive finite-oscillator core $\varepsilon_c(\omega)$ can stabilize the KM ansatz in the high-$k$ limit. (Interband damping only postpones the onset by shifting $k_{\mathrm{crit}}$ upward; results for a representative 5-oscillator passive Au-scale core are populated from Slurm `results_heavy.json` below.)

Representative 5-oscillator passive Au-scale core (explicit model parameters, *not* claimed as tabulated Palik data): $(g_j, \omega_j, \gamma_j)$ in $(\mathrm{eV}^2, \mathrm{eV}, \mathrm{eV})$ = `(12.0, 2.7, 0.7), (28.0, 3.6, 1.1), (45.0, 4.9, 1.6), (80.0, 7.5, 2.4), (160.0, 14.0, 4.5)`, giving exact asymptotic threshold $k_{\mathrm{asym}} / k_{\mathrm{crit,Au}} = 362.836440$. Root count of the degree-13 polynomial in $s = -i\omega$ (60-dps `mpmath.polyroots`, Slurm-verified):

| $k / k_{\mathrm{crit,Au}}$ | Growing modes | $\max \operatorname{Im}\omega$ ($\mathrm{s}^{-1}$) | Thm 2(b) asym. ($\mathrm{s}^{-1}$) | Rel. err vs. asym. |
|---|---|---|---|---|
| 0.5 | 0 | `-2.844378e+13` | `-1.914567e+17` | `6.7301e+03` |
| 1.0 | 0 | `-5.423785e+13` | `-4.779812e+16` | `8.8027e+02` |
| 2.0 | 0 | `-8.401404e+13` | `-1.191651e+16` | `1.4084e+02` |
| 5.0 | 0 | `-8.961392e+13` | `-1.890789e+15` | `2.0099e+01` |
| 10.0 | 0 | `-7.691087e+13` | `-4.660924e+14` | `5.0602e+00` |
| 20.0 | 0 | `-6.663621e+13` | `-1.132206e+14` | `6.9909e-01` |
| 30.0 | 0 | `-4.852315e+13` | `-4.885251e+13` | `6.7877e-03` |
| 50.0 | 0 | `-1.649925e+13` | `-1.653011e+13` | `1.8708e-03` |
| 100.0 | 0 | `-3.471786e+12` | `-3.472035e+12` | `7.1827e-05` |
| 200.0 | 0 | `-5.379524e+11` | `-5.377621e+11` | `3.5378e-04` |
| 500.0 | 2 | `7.245587e+10` | `7.247651e+10` | `2.8486e-04` |

---

## Theorem 3 — Passivity Sign Paradox (`arXiv:2611.25856`) and Simultaneous Casimir/Dipole No-Go

### 3(a). Exact Passivity Sign Theorem for the Oscillating Magnetic Dipole

In `arXiv:2611.25856` Sec. II, Eqs. (1) and (5), an oscillating magnetic dipole $\mathbf{m} = (0, 0, -m_0^e e^{-i\omega_d t})$ at height $h$ above a metallic slab of thickness $D$ produces the lateral reflected field at $(x, 0, h)$:

$$
B_x^{(r)}(\omega_d, x) = -\frac{\mu_0 m_0^e}{4\pi}\int_{k_d}^{\infty} dk_\perp\, k_\perp^2 J_1(k_\perp x) R_s(\omega_d, k_\perp) e^{-2h\sqrt{k_\perp^2 - k_d^2}},
\qquad k_d = \frac{\omega_d}{c}.
$$

**Lemma (Passivity of $R_s$ for evanescent waves).** *For any linear, passive, causal, nonmagnetic slab of thickness $D > 0$ (local or nonlocal with $\operatorname{Im}\varepsilon^{\mathrm{Tr}}(\omega_d, k) \ge 0$ in the $e^{-i\omega_d t}$ convention) and any $k_\perp > k_d$:*
1. $\operatorname{Im} R_s(\omega_d, k_\perp) \ge 0$, and
2. for any passive nonmagnetic slab with $\operatorname{Re}\varepsilon^{\mathrm{Tr}}(\omega_d, k) \le 1$ (every metal below $\omega_p$, ensuring no TE guided-wave poles and $\operatorname{Re} z_\pm \ge 0$), $|R_s(\omega_d, k_\perp)| \le 1$, hence $0 \le \operatorname{Im} R_s(\omega_d, k_\perp) \le 1$.

*Proof.* Place the slab in $-D \le z \le 0$ and the dipole at $z = +h > 0$. For a single s-polarized evanescent wave $E_y(z) = E_0 (e^{+q z} + R_s e^{-q z})$ ($z \ge 0$, $q = \sqrt{k_\perp^2 - k_d^2} > 0$), Faraday's law $\nabla\times\mathbf{E} = i\omega_d\mu_0\mathbf{H}$ gives $H_x(z) = \frac{i q E_0}{\omega_d\mu_0}(e^{qz} - R_s e^{-qz})$. The time-averaged normal Poynting flux flowing *into* the slab ($-z$ direction) at $z = 0$ is

$$
-S_z(0) = \frac{1}{2}\operatorname{Re}\!\left[E_y H_x^*\right]_{z=0}
= \frac{q |E_0|^2}{2\omega_d \mu_0}\operatorname{Re}\!\left[-i(1 + R_s)(1 - R_s^*)\right]
= \frac{q |E_0|^2}{\omega_d \mu_0}\operatorname{Im} R_s(\omega_d, k_\perp).
$$

By Poynting's theorem, $-S_z(0) = \frac{\omega_d \varepsilon_0}{2}\int_{-D}^0 \operatorname{Im}\varepsilon\, |E_y|^2\, dz \ge 0$ for every passive nonmagnetic slab, proving $\operatorname{Im} R_s(\omega_d, k_\perp) \ge 0$. For a nonlocal specular slab impedance, each discrete cosine mode satisfies $\operatorname{Im}[1/(k^2 - k_d^2 \varepsilon^{\mathrm{Tr}})] = k_d^2 \operatorname{Im}\varepsilon^{\mathrm{Tr}} / |k^2 - k_d^2 \varepsilon^{\mathrm{Tr}}|^2 \ge 0$, giving $\operatorname{Im} z_\pm \ge 0$, and when $\operatorname{Re}\varepsilon^{\mathrm{Tr}} \le 1$ we also have $\operatorname{Re}[1/(k^2 - k_d^2\varepsilon^{\mathrm{Tr}})] > 0 \implies \operatorname{Re} z_\pm > 0$, hence $\operatorname{Im} r_\pm = 2\operatorname{Im} z_\pm / |z_\pm + 1|^2 \ge 0$, $|r_\pm| \le 1$, and $|R_s| = |(r_+ + r_-)/2| \le 1$.

**Corollary (Sign of $\operatorname{Im} B_x^{(r)}$ for the checked models and experimental geometries, counterexample at large $x/h$, and comparison to `arXiv:2611.25856`).**
Because $J_1(u) > 0$ for $0 < u < j_{1,1} = 3.83170597\dots$ and changes sign repeatedly for $u > j_{1,1}$, the pointwise passivity inequality $\operatorname{Im} R_s(\omega_d, k_\perp) \ge 0$ does **not** by itself imply $\operatorname{Im} B_x^{(r)}(\omega_d, x) < 0$ for arbitrary passive slabs or geometries. Indeed, for the Drude copper integral itself at larger lateral offset ($f_d = 50\,\mathrm{Hz}$, $h = 10\,\mathrm{mm}$, $x = 100\,\mathrm{mm}$), the negative-$J_1$ tail overwhelms the positive-$J_1$ head: the finite slab ($D = 25\,\mathrm{mm}$, `arXiv:2611.25856` parameters) yields $B_x^{(r)} = (224.4732 + 40.6232i)\,\mathrm{nT}$ ($\operatorname{Im} B_x^{(r)} = +40.6232\,\mathrm{nT} > 0$; head `-186.5531 nT` vs. tail `+227.1763 nT`), the half-space gives `+41.5133 nT`, and `arXiv:2207.03810` half-space parameters ($\gamma = 1.38\times 10^{13}\,\mathrm{rad/s}$, $m_0 = 3.14\times 10^{-5}\,\mathrm{A\,m}^2$) give `+0.3985 nT`.

Instead, using $0 \le \operatorname{Im} R_s \le 1$ (valid when $\operatorname{Re}\varepsilon^{\mathrm{Tr}} \le 1$) and $|J_1(u)| \le 0.58186523$, splitting the integral at $k_{\mathrm{cut}} = j_{1,1}/x$ yields an upper bound on the magnitude of the oscillatory tail:

$$
\left|\int_{k_{\mathrm{cut}}}^\infty dk_\perp\, k_\perp^2 J_1(k_\perp x)\operatorname{Im} R_s\, e^{-2hq}\right|
\le 0.58186523 \int_{k_{\mathrm{cut}}}^\infty dk_\perp\, k_\perp^2 e^{-2h c_q k_\perp},
\qquad c_q = \sqrt{1 - (k_d/k_{\mathrm{cut}})^2}.
$$

Across the 150-point experimental domain of `arXiv:2611.25856` ($f_d \in \{12, 15, 20, 25, 50\}\,\mathrm{Hz}$, $h \in [42, 62]\,\mathrm{mm}$, $x \in [42, 62]\,\mathrm{mm}$), this tail bound is strictly smaller than the positive Drude head integral (`max tail_ub / |head_Drude| = 0.830713 < 1`, certified in `results_heavy.json`). This proves **$\operatorname{Im} B_x^{(r)}(\omega_d, x) < 0$** (and $\varphi^{(r)} < 0$) for the **Drude Cu slab** across all 150 experimental points, and more generally for any passive nonmagnetic slab with $\operatorname{Re}\varepsilon^{\mathrm{Tr}} \le 1$ whose positive-lobe head integral over $[k_d, j_{1,1}/x]$ exceeds `tail_ub`. We also directly checked the nonlocal metallic models at $h = x = 42\,\mathrm{mm}$: Warren–Ferrell/Mermin agrees with Drude to `7.24e-10`, Conti–Vignale yields $\operatorname{Im} B_x^{(r)} = -108.28\,\mathrm{nT}$ ($12\,\mathrm{Hz}$) and $-109.87\,\mathrm{nT}$ ($50\,\mathrm{Hz}$), and KM below $k_{\mathrm{crit}}$ yields $\varphi^{(r)} \approx -10^{-11}\,\mathrm{deg} < 0$.

By contrast, `arXiv:2611.25856` reports $\bar{\varphi}^{(r)} > 0$ ($\operatorname{Re}\bar{B}_x^{(r)} > 0$ and $\operatorname{Im}\bar{B}_x^{(r)} > 0$) as a "qualitative disagreement" with the Drude model (`arXiv:2611.25856`, lines 188–190 and 1339–1342). **No** passive causal local or nonlocal permittivity (Boltzmann, Mermin, Lindhard, QED, or KM for $k < k_{\mathrm{crit}}$) can flip $\operatorname{Im} R_s$ negative in the $e^{-i\omega_d t}$ convention; while an engineered passive slab with suppressed $\operatorname{Im} R_s$ on $[k_d, j_{1,1}/x]$ and large $\operatorname{Im} R_s$ on $k_\perp > j_{1,1}/x$ could in principle yield $\operatorname{Im} B_x^{(r)} > 0$ via the sign changes of $J_1$, none of the standard metallic models checked here (Drude, WF/Mermin, CV, or KM below $k_{\mathrm{crit}}$) produces $\operatorname{Im} B_x^{(r)} > 0$ on the experimental grid of `arXiv:2611.25856`. However, complex conjugation $B_x^{(r)} \mapsto (B_x^{(r)})^*$ (corresponding to $e^{-i\omega_d t} \leftrightarrow e^{+i\omega_d t}$, i.e., Lock-in phase convention $\cos(\omega_d t + \varphi)$ vs. $e^{-i\omega_d t + i\varphi}$ in Eqs. (18)–(21) of `arXiv:2611.25856`) keeps $\operatorname{Re} B_x^{(r)} > 0$, flips $\operatorname{Im} B_x^{(r)} < 0$ to $> 0$, **and simultaneously reproduces all four qualitative trends** reported in `arXiv:2611.25856` Figs. 5 and 7 ($|\varphi^{(r)}|$ decreasing with $f_d$ and $h$, $|\operatorname{Im} B_x^{(r)}|$ decreasing with $f_d$, $h$, and weakly with $x$ at large $x$). We flag this strictly as a passivity/convention discrepancy: without raw Lock-in phase records, we do not claim to determine whether the sign flip arises from a sign convention mismatch in Eqs. (18)–(21) or an experimental phase offset.

### 3(b). Re-Evaluation of the Known KM Plasma-Limit Collapse (`arXiv:2207.03810`) at `arXiv:2611.25856` Parameters

**Prior literature credit:** Klimchitskaya, Mostepanenko, and Svetovoy, *Probing the response of metals to low-frequency $s$-polarized evanescent fields*, *Europhys. Lett.* **139**, 66001 (2022) (`arXiv:2207.03810`, DOI `10.1209/0295-5075/ac8c69`), **already established** for a copper half-space ($\omega_p = 1.12\times 10^{16}\,\mathrm{rad/s}$, $\gamma = 1.38\times 10^{13}\,\mathrm{rad/s}$, $m_0 = 3.14\times 10^{-5}\,\mathrm{A\,m}^2$, $h = 10\,\mathrm{mm}$, $x = 10$–$20\,\mathrm{mm}$, $\omega = 2, 10, 100\,\mathrm{rad/s}$) that the KM nonlocal model yields an oscillating-dipole field indistinguishable from the plasma model (Sec. III, lines 552–554) with a negligible imaginary part ("by the factor of $10^{-11}$ smaller" than the lowest Drude curve at $\omega = 2\,\mathrm{rad/s}$, lines 605–608; our independent check at $\omega = 2\,\mathrm{rad/s}$, $h = x = 10\,\mathrm{mm}$ gives $\operatorname{Re} B_x^{\mathrm{KM}} / \operatorname{Re} B_x^{\mathrm{pl}} = 0.999996$ and $\operatorname{Im} B_x^{\mathrm{KM}} / \operatorname{Im} B_x^{\mathrm{D}} = 1.40\times 10^{-12}$).

Accordingly, the calculation below is **not** a new qualitative finding, but a **quantitative re-evaluation** of that known plasma-limit collapse at the specific experimental parameters of `arXiv:2611.25856` ($\gamma = 1.93\times 10^{13}\,\mathrm{rad/s}$, finite slab $D = 25\,\mathrm{mm}$, $m_0^e = 2.98\times 10^{-3}\,\mathrm{A\,m}^2$, $A_{\mathrm{eff}}^s = 2.490\times 10^{-2}\,\mathrm{m}^2$, $f_d = 12$–$50\,\mathrm{Hz}$, $h = x = 42\,\mathrm{mm}$). At this experiment, the dominant evanescent wavevectors satisfy $k_\perp \sim 1/h \approx 24\,\mathrm{m}^{-1}$, so

$$
\frac{k_\perp}{k_{\mathrm{crit,Cu}}} \approx 3.0 \times 10^{-6} \ll 1
$$

— five orders of magnitude **strictly inside** the authors' stated domain $k < \gamma / v^{\mathrm{Tr}}$ (`arXiv:2506.14955`). Yet the KM double-pole term dominates the Drude term by

$$
\frac{v^{\mathrm{Tr}} k_\perp}{\omega_d} \approx 1.8 \times 10^5 \text{ to } 7.7 \times 10^5 \gg 1
\qquad (f_d = 50 \text{ to } 12\,\mathrm{Hz}),
$$

driving the KM surface impedance into the superconducting Meissner limit $B_{\mathrm{Cu}} = \omega_p^2 v^{\mathrm{Tr}}/(\gamma c^2) \gg k_\perp$, so $R_s \to -1$! Consequently, KM Eq. (7) with $v^{\mathrm{Tr}} = 1.5 v_{F,\mathrm{Cu}}^{(\mathrm{eq.32})}$ predicts the **dissipationless plasma limit** $|B_x^{(r)}| = 431.71\,\mathrm{nT}$ and $\varphi^{(r)} \approx 0.00^\circ$ at every frequency $12$–$50\,\mathrm{Hz}$ ($h = x = 42\,\mathrm{mm}$), overshooting the background-subtracted experimental values (`arXiv:2611.25856`, line 540) by **`+56.9%` to `+125.1%`**—roughly $5\times$–$8\times$ worse than Drude! Exact comparison table, microscopic Warren–Ferrell / Conti–Vignale offsets, and the $v^{\mathrm{Tr}}$ crossover threshold are reported from Slurm `results_heavy.json` below.

Across all 150 `(f_d, h, x)` points of `arXiv:2611.25856`, Drude yields $\operatorname{Im} R_s \ge 0$ and $|R_s| \le 1$ everywhere (`all_drude_im_rs_nonneg_and_norm_le_1 = true`), $\operatorname{Im} B_x^{(r)} < 0$ at every point (`max Im B_x = -22.5476 nT`), and the universal passive tail bound satisfies `tail_ub / |head| <= 0.830713 < 1` everywhere (worst corner: 50 Hz, $h = 42$ mm, $x = 62$ mm; at 12 Hz, $h = x = 42$ mm: `0.084275`). Characteristic evanescent quantiles match `arXiv:2611.25856` L1440–1443: `99.915%` in $10^7 < c k_\perp/\omega_d < 10^9$ (Cu, 50 mm, 15 Hz) and `94.003%` in $10^2 < c k_\perp/\omega < 10^4$ (Au, 500 nm, $\omega = 0.05 k_B T/\hbar$).

At $h = x = 42\,\mathrm{mm}$ against the background-subtracted EMFs of `arXiv:2611.25856` L540 (`2152, 924, 686, 466, 360 nV`):

| $f_d$ (Hz) | $|B_{\mathrm{expt}}|$ (nT) | Drude $|B|$ (nT) | Drude $\varphi$ (deg) | Drude dev | Plasma / KM slab $|B|$ (nT) | KM slab $\varphi$ (deg) | KM dev | WF rel. diff |
|---|---|---|---|---|---|---|---|---|
| 12 | 191.75 | 223.36 | -33.63 | `+16.48%` | 431.7108 | `-2.56e-11` | `+125.14%` | `7.24e-10` |
| 15 | 198.57 | 238.49 | -30.15 | `+20.10%` | 431.7108 | `-3.20e-11` | `+117.41%` | `7.18e-10` |
| 20 | 219.24 | 256.21 | -26.30 | `+16.86%` | 431.7108 | `-4.26e-11` | `+96.91%` | `7.16e-10` |
| 25 | 236.24 | 269.03 | -23.81 | `+13.88%` | 431.7108 | `-5.33e-11` | `+82.74%` | `7.16e-10` |
| 50 | 275.10 | 307.14 | -17.82 | `+11.65%` | 431.7108 | `-1.07e-10` | `+56.93%` | `7.12e-10` |

*(Note: Warren–Ferrell BGK/Mermin agrees with local Drude to `7.24e-10`. By contrast, Conti–Vignale momentum-conserving Eq. (34) of `arXiv:2411.12538v2` differs by 16.9%–26.8% solely because that model's local DC conductivity is $\sigma_0/2$, as noted after Eq. (35) of `arXiv:2411.12538v2`, not from spatial nonlocality.)*

To stay within `+30%` of the measured Cu amplitude at $h = x = 42\,\mathrm{mm}$, the KM velocity parameter must satisfy $v^{\mathrm{Tr}} \le 2.0579\,\mathrm{m/s}$ at 12 Hz (**`1173751x` smaller** than $v^{\mathrm{Tr}}_{\mathrm{Casimir}} = 2.4155\times 10^6\,\mathrm{m/s}$) and $v^{\mathrm{Tr}} \le 11.3585\,\mathrm{m/s}$ at 50 Hz (**`212661x` smaller**).

### 3(c). Au–Au Casimir Pressure Audit: Seven Models and Truncated-KM Error

We evaluate the finite-temperature Lifshitz Casimir pressure $P(a, T = 300\,\mathrm{K})$ (`arXiv:2112.07283v2`, Eqs. (1), (4), (6)) across $a \in \{200, 300, 500, 1000, 3000\}\,\mathrm{nm}$ for local Drude, local plasma, exact 3D nonlocal specular Kliewer–Fuchs (Warren–Ferrell BGK/Mermin and Conti–Vignale momentum-conserving), full KM (`Eq. (7)` with $v = 1.5 v_{F,\mathrm{Au}}^{(\mathrm{eq.32})}$), **domain-restricted KM** ($k \le k_{\mathrm{crit,Au}}$ with Drude continuation for $k > k_{\mathrm{crit,Au}}$ so $\operatorname{Im}\varepsilon^{\mathrm{Tr}} \ge 0$ everywhere), and hard-cutoff KM ($P_0$ only). This directly fills the gap noted in `#7591` by measuring the actual Casimir **pressure** error from the $k > k_{\mathrm{crit}}$ tail.

**Bare conduction core ($\varepsilon_c = 1$, $T = 300\,\mathrm{K}$, $P$ in Pa, negative = attractive; `u = 2*a*q_l` normalized against exact ideal-metal $P_{\mathrm{id}}(500\,\mathrm{nm}, 300\,\mathrm{K}) = -0.020804055\,\mathrm{Pa}$ vs. $T=0$ Casimir $-0.020802012\,\mathrm{Pa}$):**

| $a$ (nm) | Drude | Plasma | WF/Mermin | CV (m.c.) | KM (full) | KM ($k\le k_{\mathrm{crit}}$, Drude tail) | $\frac{\mathrm{KM}-\mathrm{KM}_r}{\mathrm{KM}-\mathrm{Drude}}$ | $\frac{\mathrm{WF}-\mathrm{Drude}}{\mathrm{Drude}}$ |
|---|---|---|---|---|---|---|---|---|
| 200 | `-4.80843e-01` | `-4.99610e-01` | `-4.80220e-01` | `-4.75796e-01` | `-5.00850e-01` | `-4.90165e-01` | **`53.4%`** | `-0.130%` |
| 300 | `-1.07670e-01` | `-1.13660e-01` | `-1.07577e-01` | `-1.06582e-01` | `-1.13792e-01` | `-1.11236e-01` | **`41.8%`** | `-0.087%` |
| 500 | `-1.53525e-02` | `-1.67285e-02` | `-1.53439e-02` | `-1.52125e-02` | `-1.67025e-02` | `-1.63235e-02` | **`28.1%`** | `-0.056%` |
| 1000 | `-9.81870e-04` | `-1.16321e-03` | `-9.81541e-04` | `-9.74922e-04` | `-1.15613e-03` | `-1.13110e-03` | **`14.4%`** | `-0.034%` |
| 3000 | `-1.03260e-05` | `-1.73710e-05` | `-1.03252e-05` | `-1.03040e-05` | `-1.71562e-05` | `-1.68748e-05` | **`4.1%`** | `-0.008%` |

Zero-Matsubara-frequency ($l=0$) shift from restricting KM to $k \le k_{\mathrm{crit,Au}}$ with Drude continuation above $k_{\mathrm{crit,Au}}$:

| $a$ (nm) | $P_0^{\mathrm{Drude}}$ (Pa) | $P_0^{\mathrm{Plasma}}$ (Pa) | $P_0^{\mathrm{KM}}$ (Pa) | $P_0^{\mathrm{KM}_r}$ (Pa) | $(P_0^{\mathrm{KM}}-P_0^{\mathrm{KM}_r})/P_0^{\mathrm{KM}}$ | $(P_{0,\mathrm{TE}}^{\mathrm{KM}}-P_{0,\mathrm{TE}}^{\mathrm{KM}_r})/P_{0,\mathrm{TE}}^{\mathrm{KM}}$ |
|---|---|---|---|---|---|---|
| 200 | `-2.4763e-02` | `-3.8385e-02` | `-3.8313e-02` | `-3.2867e-02` | `14.21%` | `40.20%` |
| 300 | `-7.3371e-03` | `-1.2195e-02` | `-1.1995e-02` | `-1.0619e-02` | `11.47%` | `29.55%` |
| 500 | `-1.5848e-03` | `-2.8134e-03` | `-2.7436e-03` | `-2.5182e-03` | `8.21%` | `19.45%` |
| 1000 | `-1.9810e-04` | `-3.7203e-04` | `-3.6287e-04` | `-3.4542e-04` | `4.81%` | `10.59%` |
| 3000 | `-7.3371e-06` | `-1.4358e-05` | `-1.4137e-05` | `-1.3880e-05` | `1.82%` | `3.79%` |

*(Caveat: a naive hard cutoff setting the $k > k_{\mathrm{crit}}$ integrand to zero instead of continuing with Drude artificially suppresses $Z_{\mathrm{TE}}$ and pushes $r_{\mathrm{TE}}(0, k_\perp) \to -1$, inflating $|P_{0,\mathrm{TE}}|$ to `1.8812e-2 Pa` at 200 nm and `1.3189e-3 Pa` at 500 nm. Continuing with passive Drude above $k_{\mathrm{crit}}$ is the physically consistent restriction.)*

With the representative 5-oscillator passive Au-scale core ($T = 300\,\mathrm{K}$):

| $a$ (nm) | Drude | Plasma | WF/Mermin | KM (full) | KM ($k\le k_{\mathrm{crit}}$, Drude tail) | $\frac{\mathrm{KM}-\mathrm{KM}_r}{\mathrm{KM}-\mathrm{Drude}}$ | $\frac{\mathrm{WF}-\mathrm{Drude}}{\mathrm{Drude}}$ |
|---|---|---|---|---|---|---|---|
| 200 | `-4.93343e-01` | `-5.11823e-01` | `-4.93069e-01` | `-5.13410e-01` | `-5.02604e-01` | **`53.8%`** | `-0.055%` |
| 500 | `-1.54092e-02` | `-1.67820e-02` | `-1.54041e-02` | `-1.67578e-02` | `-1.63794e-02` | **`28.1%`** | `-0.033%` |
| 1000 | `-9.82546e-04` | `-1.16381e-03` | `-9.82304e-04` | `-1.15676e-03` | `-1.13175e-03` | **`14.4%`** | `-0.025%` |

---

## Theorem 4 — Verbatim Primary-Source Errata Audit (Five OA arXiv Preprints)

Every entry below was extracted verbatim from the authors' open-access arXiv LaTeX source files and verified algebraically/numerically in `verify.py`.

| Source (arXiv ID) | Location | Verbatim Finding | Independent Verification / Impact |
|---|---|---|---|
| `arXiv:2506.14955` | Eq. (8), L367 | Prints `i\frac{\pi\alpha kc}{2\omega^2}{\rm sign}\omega\sqrt{\omega^2-v_F^2k^2}` for $|\omega| > v_F k$, omitting the leading **`1 +`**. | Cross-check `arXiv:2305.16762` Eq. (16) (L489–494), which puts `-1` on the LHS. Missing `1 +` shifts $\operatorname{Re}\varepsilon^{\mathrm{Tr}}$ by `-1.0` and violates $\varepsilon^{\mathrm{Tr}}(\omega\to\infty) \to 1$. |
| `arXiv:2506.14955` | L409 | States "the permittivity `(\ref{eq8})` does not claim to be valid in the strict sense." | Wrong label: `(\ref{eq8})` is exact QFT graphene permittivity; the phenomenological metal ansatz is `(\ref{eq9})`. |
| `arXiv:2411.12538v2` | L952 | Writes "negative damping ... for $q > v_T \tau$." | Dimensional error (`[v_T \tau] = m`, not `m^{-1}`); correct condition is $q > 1/(v_T \tau) = \gamma / v_T$. |
| `arXiv:2411.12538v2` | App. B, L1147 | Prints `-\frac{3\pi}{32 z}[1 - (u - z)^2]` for $|u - z| < 1 < u + z$, omitting the exponent **`^2`**. | True factor is $[1-(u-z)^2]^2$ (matching `eq:def-fT-q`, L354). Omitting `^2` breaks continuity at $u + z = 1$ by factor $[4z(1-z)]^{-1}$ (`1.333333x` at $z = 0.25$). |
| `arXiv:2112.07283v2` | Eq. (32), L914 | Writes $\frac{m_e v_{F,n}^2}{2} = \hbar\omega_{p,n}$ to compute $v_{F,\mathrm{Au}} = 1.77\times 10^6\,\mathrm{m/s}$. | Conflates Fermi energy $E_F$ with plasma energy $\hbar\omega_p$. For free-electron Au ($n = 5.90\times 10^{28}\,\mathrm{m}^{-3}$, $E_F = 5.526\,\mathrm{eV}$), $v_F = 1.394\times 10^6\,\mathrm{m/s}$; Eq. (32) inflates $v_F$ by **`+26.90%`**. |
| `arXiv:2112.07283v2` | Sec. IV, L893 | Cites "Eqs. `(\ref{eq13})`, `(\ref{eq14})` and `(\ref{eq19})`, `(\ref{eq20})`" for $l=0$. | Omits `Eq. (\ref{eq18})` ($k_\perp < B_n$ branch of $r_{\mathrm{TE}}$); Eq. (20) is only the isolated point $k_\perp = B_n$. |
| `arXiv:2112.07283v2` | Sec. IV, L1057–1058 | Gives force pairs `(372.98, 374.62), (21.44, 21.67), (7.24, 7.30), (3.69, 3.71)` fN as `0.44%, 1.06%, 0.8%, 0.54%`. | Minor inconsistent denominator convention: `0.44%` matches `/372.98`, whereas `1.06%` matches `/21.67` (`(21.67-21.44)/21.44 = 1.073%`). |
| `arXiv:2611.25856` | Eq. (4), L326 | Prints `-\frac{x(z-)}{r^2}` in the direct-dipole term of $B_x^{(r)}$. | Missing `h`; should read `-\frac{x(z-h)}{r^2}`. |
| `arXiv:2611.25856` | L691 | Writes "where the value of $A_{\rm eff}^s$ is presented in Eq. `(\ref{eq9})`." | Wrong label: $A_{\mathrm{eff}}^s$ is in `Eq. (\ref{eq8})`; `Eq. (\ref{eq9})` gives $m_0^e$. |
| `arXiv:2611.25856` | L724 | Writes "systematic error in measuring the lateral force magnitude." | Typo: "force" instead of "magnetic field". |
| `arXiv:2611.25856` | L1083, L1228, L1295, L1393 | States theoretical bands use "Eqs. `(\ref{eq5})`, `(\ref{eq7})`, `(\ref{eq24})`, and `(\ref{eq25})`." | `Eq. (\ref{eq7})` gives the calibration dipole moments $(m_{0,\mathrm{cal}}^e, m_{0,\mathrm{cal}}^s)$, not $m_0^e$ (`Eq. (\ref{eq9})`). |
| `arXiv:2611.25856` | L1118 | States $\delta m_0^e = 0.02/2.98 = 0.6\%$. | Exact ratio is `0.6711%` (rounds to `0.7%`, truncated to `0.6%`). |
| `arXiv:2611.25856` | L1196 | Combines `1.15, 0.6, 0.3, 0.02, 0.093, 0.004, 0.3`% in quadrature and reports **`1.48%`**. | Exact quadrature sum is **`1.3681%`** (copied `1.48%` from Example 1 at L1184, where exact sum is `1.4756%`). |
| `arXiv:2611.25856` | L1425 | Cites "relative deviation `(\ref{eq28})`" for plasma model (`58%`). | Wrong label: `(\ref{eq28})` is the plasma permittivity; the relative deviation formula is `(\ref{eq26})`. |
| `arXiv:2611.25856` | L540 vs. L714 | At $h=x=42\,\mathrm{mm}, f_d=12\,\mathrm{Hz}$, L540 gives `360 nV` (subtracted) / `381 nV` (raw), while L714 gives `|\bar{B}_x^{(r)}| = 203 nT`. | `360 nV` converts to **`191.75 nT`**; `381 nV` (unsubtracted) converts to **`202.93 nT ≈ 203 nT`**. |
| `arXiv:2611.25856` | Secs. V–VI, L1340–1342 | Reports $\bar{\varphi}^{(r)} > 0$, $\operatorname{Im}\bar{B}_x^{(r)} > 0$ vs. Drude $\operatorname{Im} B_x^{(r)} < 0$. | Disagrees in sign with Drude and the checked passive metallic models (WF/Mermin, CV, KM below $k_{\mathrm{crit}}$) on the experimental grid of `arXiv:2611.25856` in $e^{-i\omega_d t}$ (note $\operatorname{Im} R_s \ge 0$ alone does not preclude $\operatorname{Im} B_x^{(r)} > 0$ at large $x/h$, e.g., Drude Cu at 50 Hz, $h=10\,\mathrm{mm}$, $x=100\,\mathrm{mm}$); complex conjugation flips sign and aligns all four qualitative trends of Figs. 5 and 7. |
| `arXiv:2508.10534` | L191 | Claims propagating waves are suppressed by $\lambda_d^3/(2\pi r)^3 \sim 10^{27}$. | At $f_d = 15\,\mathrm{Hz}, r = 5\,\mathrm{cm}$, $[c/(2\pi f_d r)]^3 = 2.575\times 10^{23}$ (overestimate by ~3.6 orders of magnitude; cf. `arXiv:2611.25856` L365 giving `~10^{-24}`). |

---

## Note on Checked Non-Errata

To avoid false positives, we explicitly verified the following formulas are **correct** as written:
- `arXiv:2411.12538v2` L574 (`\chi/\mu = -\Omega^2\varepsilon_0/(4k_F^2) = -\Omega^2/(4\mu_0 c^2 k_F^2)`): exact and dimensionally consistent via $\varepsilon_0\mu_0 c^2 = 1$ and $\chi/\mu = (1/\mu_0)(1 - \mu_0/\mu)$.
- `arXiv:2411.12538v2` L773–777 (`f_T(z\to 0, u)` with `\log((u-1)/(u+1))`): verified in SymPy and 30-dps `mpmath` to give $1 + 1/(5u^2) + 3/(35u^4) + \dots$ as $u\to\infty$ and $\operatorname{Im} f_T(0.5 + i0^+) = -0.88357293\dots < 0$ (positive loss $\operatorname{Im}\varepsilon_T > 0$).
- `arXiv:2508.10534` L146, L161, L234 vs. `arXiv:2611.25856` L226, L325, L356: opposite overall signs in front of the integral match opposite dipole orientations ($+m_0 \hat{z}$ vs. $-m_0^e \hat{z}$).
- `arXiv:2611.25856` L1075–1078: $\varepsilon_0 \omega_p^2 / \gamma = 5.7548\times 10^7\,\mathrm{S/m}$ matches stated $\sigma = 5.77\times 10^7\,\mathrm{S/m}$ within `0.26%`.
- `arXiv:2112.07283v2` Eqs. (10)–(12), (16)–(17), (26)–(29): exact mathematically at fixed $k > 0$ (with the physical passivity caveat of Theorem 2(a)).
