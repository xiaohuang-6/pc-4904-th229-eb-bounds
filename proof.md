# Exact Heavy-Tailed Resolvent Theorems, Experimental $^{232}\mathrm{Th}^+$ Level Statistics, Literature Reconciliation, and Forensic Audit for PC-4904 (`PC-004904`)

> **Status: Partial result (`PC-004904` remains open).**  
> This note does **not** report a first-principles relativistic many-body (`CI+SD`/coupled-cluster) prediction of the absolute $^{229\mathrm{m}}\mathrm{Th}^+$ electronic-bridge decay rate or a definitive spectroscopic assignment of the $67{,}378.61(19)\ \mathrm{cm}^{-1}$ level. It proves four exact theorems connecting the physical electronic-bridge problem to heavy-tailed resolvent statistics, energy-error sensitivity, level repulsion, and published $\mathrm{Th}^+$ spectroscopy, cross-audits the 2025–2026 $\mathrm{Th\ II}$ electronic-bridge literature (`arXiv:2502.12028v2`, `arXiv:2610.31009v1`, `arXiv:2612.37922v1`), analyzes all 209 measured even-parity $^{232}\mathrm{Th}^+$ levels from Meier et al. (2019), and performs a complete forensic audit of the bundled synthetic script `solve.py` and all four production shards (`4{,}096` parameter cells, `8{,}388{,}608` realizations).

---

## 1. Physical Setting and Problem Summary

In singly charged $^{229\mathrm{m}}\mathrm{Th}^+$ ($\mathrm{Th\ II}$, electronic ground state $6d7s^2\ ^2D_{3/2}$, $J_i = 3/2$), the $8.3557\ \mathrm{eV}$ nuclear isomer lies below the first ionization threshold, so direct internal conversion into the continuum is energetically closed. Radiative electronic-bridge (EB) decay proceeds through virtual even-parity intermediate states $|n\rangle$ coupled to $|i\rangle$ by the electronic hyperfine operator $T_k$ ($k=1$ for $M1$, $k=2$ for $E2$) and decaying to lower odd-parity final states $|f\rangle$ via electric dipole ($E1$) emission of a photon with energy $\hbar\omega_f = \hbar\omega_N + \epsilon_i - \epsilon_f$ (Porsev & Flambaum 2010a; Dzuba & Flambaum 2025, 2026).

In terms of the dimensionless enhancement ratios $\beta_f^{M1} = \Gamma_{\mathrm{EB},f}^{(1)}/\Gamma_N(M1)$ and $\beta_f^{E2} = \Gamma_{\mathrm{EB},f}^{(2)}/\Gamma_N(E2)$, combined with $\gamma_{E2/M1} = \Gamma_\gamma(E2)/\Gamma_\gamma(M1) = 6.9\times 10^{-10}$ (Bilous, Minkov & Pálffy 2018), the total EB enhancement factor is
$$R = \sum_f \tilde{\beta}_f, \qquad \tilde{\beta}_f = \beta_f^{M1}\!\left(1 + \gamma_{E2/M1}\frac{\beta_f^{E2}}{\beta_f^{M1}}\right), \qquad \Gamma_{\mathrm{total}} = \Gamma_N(1+R). \tag{1}$$
Here the sum over **intermediate** states $|n\rangle$ enters **coherently** inside the amplitude for each fixed $|f\rangle$,
$$G_f^{(k)} = \frac{1}{2J_n + 1}\left[\sum_n \frac{\langle f\|D\|n\rangle\langle n\|T_k\|i\rangle}{\hbar\omega_{ni} - \hbar\omega_N}\right]^2 \quad\text{(single-}J_n\text{ form; see Sec. 4.3)}, \tag{2}$$
whereas the sum over distinct observable **final** states $|f\rangle$ enters **incoherently** in Eq. (1).

Shigekawa et al. (2026, `arXiv:2610.31009v1`, *Nat. Phys.* **22**, 832–837) measured the $^{229\mathrm{m}}\mathrm{Th}^+$ half-life in an ion trap to be $T_{1/2}(\mathrm{Th}^+) = 0.46(8)\ \mathrm{s}$, roughly $3\times 10^3$ times shorter than the radiative lifetime in $^{229\mathrm{m}}\mathrm{Th}^{3+}$ ($T_{1/2} = 1400^{+600}_{-300}\ \mathrm{s}$, Yamaguchi et al. 2024; quoted decay rate $\lambda_\gamma = 5.1(15)\times 10^{-4}\ \mathrm{s}^{-1}$ in Shigekawa et al. 2026) and in solid-state $\mathrm{CaF}_2$ (vacuum-corrected $T_{1/2} = 1740(50)\ \mathrm{s}$ cited in Dzuba & Flambaum 2026).

---

## 2. Theorem 1 — Exact Characteristic Function, Stable-Law Limits, Crossover, and $J$-Weighting Bias of the Lorentzian-Resolvent Ensemble

Consider the synthetic resolvent ensemble implemented in `solve.py`:
$$S_M = R_M + i I_M = \sum_{k=1}^{M} \frac{m_k}{d_k + i a}, \qquad a = \frac{\gamma}{2} > 0,$$
with $d_k \stackrel{\mathrm{i.i.d.}}{\sim} \mathrm{Unif}[-L, L]$, $L = M/(2\rho)$, and $m_k = X_k Y_k / \sqrt{2J_k + 1}$, where $X_k, Y_k \stackrel{\mathrm{i.i.d.}}{\sim} \mathcal{N}(0, 1)$ and $J_k \stackrel{\mathrm{i.i.d.}}{\sim} \mathrm{Unif}\{\tfrac{1}{2}, \tfrac{3}{2}, \tfrac{5}{2}\}$ independently of $d_k$. Define $\mathrm{coh}_M = |S_M|^2 = R_M^2 + I_M^2$ and $\mathrm{inc}_M = \sum_{k=1}^M |m_k|^2/(d_k^2 + a^2)$.

### Statement
1. **Exact finite-$(M,\rho,\gamma)$ expectation equality and $J$-weighting bias.** Because $\{m_k\}$ are independent with $\mathbb{E}[m_k] = 0$, all cross terms vanish and
   $$\mathbb{E}[\mathrm{coh}_M] = \mathbb{E}[\mathrm{inc}_M] = \frac{2\rho\,\mathbb{E}[m^2]}{a}\arctan\!\left(\frac{M}{\rho\gamma}\right) \xrightarrow{M\to\infty} \mu \equiv \frac{2\pi\rho\,\mathbb{E}[m^2]}{\gamma}. \tag{3}$$
   For uniform $J_k \in \{\tfrac12, \tfrac32, \tfrac52\}$, $\mathbb{E}[m^2] = \mathbb{E}[(2J+1)^{-1}] = \tfrac{1}{3}(\tfrac12+\tfrac14+\tfrac16) = \tfrac{11}{36}$, and $\mathbb{E}[m^4] = 9\,\mathbb{E}[(2J+1)^{-2}] = 9\cdot\tfrac{49}{432} = \tfrac{49}{48}$. Under the physical $(2J+1)$-weighted level-density prior $p(J) = (2J+1)/12$ (weights $\tfrac16, \tfrac13, \tfrac12$), $\mathbb{E}[m^2] = \tfrac14$. Hence uniform $J$ weighting introduces an exact
   $$\frac{11/36}{1/4} - 1 = \frac{2}{9} = +22.2222\%$$
   upward bias in $\mathbb{E}[\mathrm{coh}_M] = \mathbb{E}[\mathrm{inc}_M]$, and an exact
   $$\left(\frac{\frac{1}{3}(2^{-1/2} + 2^{-1} + 6^{-1/2})}{\frac{1}{12}(2^{1/2} + 2 + 6^{1/2})}\right)^2 - 1 = +21.426089\%$$
   upward bias in the $\gamma\rho \to 0$ medians of both $\mathrm{coh}$ and $\mathrm{inc}$.

2. **Exact infinite-window characteristic function of $(R, I)$.** As $M \to \infty$ at fixed $(\rho, \gamma)$, the characteristic exponent of $(R, I)/\rho$ is exact in one-dimensional integral form (using $\mathbb{E}_{X,Y}[\cos(\alpha XY)] = (1+\alpha^2)^{-1/2}$):
   $$\mathbb{E}\!\left[e^{i(\tau R + \sigma I)/\rho}\right] = \exp\!\big(-\psi(\kappa; \tau, \sigma)\big), \qquad \kappa = \gamma\rho,$$
   $$\psi(\kappa; \tau, \sigma) = \frac{\kappa}{2}\int_{-\infty}^{\infty} \frac{1}{3}\sum_{g \in \{2,4,6\}}\left[1 - \left(1 + \frac{4(\tau u - \sigma)^2}{\kappa^2 g (u^2+1)^2}\right)^{-1/2}\right]\mathrm{d}u. \tag{4}$$
   In particular, for $\sigma = 0$, the symmetry $u \mapsto 1/u$ collapses the integral to $[0, 1]$ with kernel $1 + u^{-2}$.

3. **Exact $\kappa = \gamma\rho \to 0$ Cauchy$^2$ and Lévy-$1/2$ stable laws.** As $\kappa \to 0$ with $M\to\infty$, $I \to 0$ in probability and:
   - $R \xrightarrow{d} \mathrm{Cauchy}(0, \sigma_R)$ with **exact $\pi$-cancellation**
     $$\sigma_R = \pi\rho\,\mathbb{E}[|m|] = \frac{2}{3}\rho\left(\frac{1}{\sqrt{2}} + \frac{1}{2} + \frac{1}{\sqrt{6}}\right) = 1.076903381100\,\rho, \tag{5}$$
     so $\mathrm{coh} = R^2 + I^2 \xrightarrow{d} \sigma_R^2 C^2$ (PDF $\propto x^{-3/2}$ as $x\to\infty$, infinite mean and variance in the limit), with closed-form quantiles $q_p(\mathrm{coh}) = \sigma_R^2 \tan^2(\pi p/2)$ and median $\sigma_R^2 = 1.159720892225\,\rho^2$.
   - $\mathrm{inc} \xrightarrow{d} \text{Lévy}(0, c_{\mathrm{inc}})$ with Laplace exponent $\mathbb{E}[e^{-\lambda\,\mathrm{inc}}] = \exp(-2\sqrt{\pi\lambda}\,\rho\,\mathbb{E}[|m|])$, exact scale
     $$c_{\mathrm{inc}} = 2\pi\rho^2(\mathbb{E}[|m|])^2 = \frac{2}{\pi}\sigma_R^2 = 0.738301250418\,\rho^2, \tag{6}$$
     and closed-form quantiles $q_p(\mathrm{inc}) = c_{\mathrm{inc}} / \big[\sqrt{2}\,\mathrm{erf}^{-1}(p)\big]^2$, giving median $1.622866873036\,\rho^2$.
   - Consequently, the **universal median ratio** is independent of $\rho$ and of the distribution of $m_k$ (for any $\mathbb{E}[|m|] < \infty$):
     $$\frac{\mathrm{med}(\mathrm{inc})}{\mathrm{med}(\mathrm{coh})} = \frac{2/\pi}{\big[\sqrt{2}\,\mathrm{erf}^{-1}(1/2)\big]^2} = 1.399359866599. \tag{7}$$

4. **Exact $\kappa = \gamma\rho \to \infty$ Gaussian/Exponential limit and crossover.** As $\kappa \to \infty$, $\mathrm{Var}(R) = \mathrm{Var}(I) = \pi\rho\,\mathbb{E}[m^2]/\gamma = \mu/2$ and $\mathrm{Cov}(R, I) = 0$, so $(R, I)$ is asymptotically isotropic Gaussian and $\mathrm{coh} \xrightarrow{d} \mathrm{Exp}(\mu)$ (median $\mu\ln 2$), while $\mathrm{inc}/\mu \xrightarrow{p} 1$ with relative variance $\mathrm{Var}(\mathrm{inc})/\mu^2 \sim \mathbb{E}[m^4]/(2\pi\kappa\,\mathbb{E}[m^2]^2) \to 0$. The Cauchy$^2$ and Exponential medians cross at
   $$\kappa_c = \frac{2\ln 2\,\mathbb{E}[m^2]}{(\sigma_R/\rho)^2} = 0.365251627797. \tag{8}$$

### Proof Sketch & Verification
For (1), $\mathbb{E}[S_M S_M^*] = \sum_k \mathbb{E}[m_k^2] \cdot \frac{1}{2L}\int_{-L}^{L}\frac{\mathrm{d}d}{d^2+a^2} = \frac{2\rho\,\mathbb{E}[m^2]}{a}\arctan(L/a)$ with $L/a = M/(\rho\gamma)$. For (2), conditioning on $M$ i.i.d. points gives $\mathbb{E}[e^{i(\tau R+\sigma I)/\rho}] = \big(1 - \frac{1}{M}\int_{-L}^L \mathbb{E}_m[1-\cos((\tau d-\sigma a)m/(\rho(d^2+a^2)))]\mathrm{d}d\big)^M \to \exp(-\psi)$ upon substituting $u = d/a$ and evaluating $\mathbb{E}_{X,Y}[\cos(\alpha XY)] = \mathbb{E}_Y[e^{-\alpha^2 Y^2/2}] = (1+\alpha^2)^{-1/2}$. For (3), taking $\kappa\to 0$ with $u = \kappa v/2$ yields $\int_{-\infty}^\infty (1 - \cos(c/d))\mathrm{d}d = \pi |c|$, giving $\psi(0;\tau,0) = \pi|\tau|\mathbb{E}[|m|]$; similarly $\int_{-\infty}^\infty (1 - e^{-\lambda m^2/d^2})\mathrm{d}d = 2|m|\sqrt{\pi\lambda}$ gives the Lévy-$1/2$ Laplace transform $\exp(-\sqrt{2 c_{\mathrm{inc}} \lambda})$ with $c_{\mathrm{inc}} = 2\pi(\rho\,\mathbb{E}[|m|])^2$. For (4), expanding $1 - \cos\theta = \theta^2/2 + O(\theta^4)$ and integrating $\int_{-\infty}^\infty d^2(d^2+a^2)^{-2}\mathrm{d}d = \int_{-\infty}^\infty a^2(d^2+a^2)^{-2}\mathrm{d}d = \pi/(2a)$ and $\int_{-\infty}^\infty da(d^2+a^2)^{-2}\mathrm{d}d = 0$ yields $\mathrm{Var}(R) = \mathrm{Var}(I) = \mu/2$, $\mathrm{Cov}(R,I) = 0$.

All identities were checked symbolically (`sympy`), bracketed to 80 digits (`python-flint`), and independently verified to 60 digits in pure stdlib (`verify.py`). Exact finite-$\kappa$ inversion of Eq. (4) confirms a **median dip strictly below both asymptotes** around $\kappa \sim 1$:

| $\kappa = \gamma\rho$ | Exact $\mathrm{med}(R^2/\rho^2)$ | Cauchy$^2$ asymptote | Gaussian asymptote |
|---:|---:|---:|---:|
| $10^{-4}$ | `1.159717` | `1.159721` | `4367.1` |
| $0.100$ | `0.970809` | `1.159721` | `4.3671` |
| $0.36525$ ($\kappa_c$) | `0.613087` | `1.159721` | `1.1957` |
| $1.000$ | `0.322692` | `1.159721` | `0.4367` |
| $10.00$ | `0.042128` | `1.159721` | `0.0437` |

*(For the full complex amplitude $\mathrm{coh} = R^2 + I^2$ at $\kappa=1$, Monte Carlo with $M=128$ gives $\mathrm{med}(\mathrm{coh}/\rho^2) = 0.686$ and Shard 0 `j=1023` gives `0.713`, both strictly below Cauchy$^2$ `1.160` and Exponential `1.331`.)*

Across all 32 values of $\rho$ at $\gamma = 10^{-7}\ \mathrm{eV}$ in Shard 0 (`results_0.json.gz`), the empirical median ratios average `1.0188` ($\mathrm{coh}$ vs Cauchy$^2$) and `1.0084` ($\mathrm{inc}$ vs Lévy-$1/2$). In natural $\mathrm{Th}^+$ conditions ($\Gamma_n \sim 10^6$–$10^8\ \mathrm{s}^{-1} \Rightarrow \gamma \sim 10^{-9}$–$10^{-7}\ \mathrm{eV}$, $\rho \sim 30$–$100\ \mathrm{eV}^{-1}$), $\kappa = \gamma\rho \sim 10^{-8}$–$10^{-5} \ll \kappa_c$, placing physical radiative EB decay squarely in the **Cauchy$^2$ / Lévy-$1/2$ heavy-tailed regime** where sample means fail to converge.

---

## 3. Theorem 2 — Energy-Error Sensitivity Law, Cauchy-Ratio$^2$ Limit, and $^{229\mathrm{m}}\mathrm{Th}^+$ Detuning Elasticity

In `solve.py`, perturbed detunings are $d'_k = d_k + \varepsilon_k$ with $\varepsilon_k \stackrel{\mathrm{i.i.d.}}{\sim} \mathcal{N}(0, \sigma_E^2)$ ($\sigma_E = \mathrm{error}$), yielding `fractional_change` $= \mathrm{pert}/\mathrm{coh} - 1 = |S'_M|^2/|S_M|^2 - 1$.

### Statement
1. **Two-parameter scaling collapse.** In the $M\to\infty$ limit, the joint law of $(S, S')/\rho$ depends only on the two dimensionless groups
   $$u \equiv \rho\sigma_E, \qquad \eta \equiv \frac{\sigma_E}{\gamma}$$
   (equivalently $(u, \kappa)$ with $\kappa = \gamma\rho = u/\eta$). When $\eta \gg 1$ and $\kappa \ll 1$, the fractional change $\mathrm{pert}/\mathrm{coh} - 1 = (R'/R)^2 - 1$ depends solely on $u = \rho\sigma_E$.
2. **Exact pole-reshuffling limit ($u \to \infty$, $\kappa \to 0$).** Because each pole shifts by $\varepsilon_k \sim \sigma_E \gg \rho^{-1}$, $R$ and $R'$ become asymptotically **independent** $\mathrm{Cauchy}(0, \sigma_R)$ random variables. Hence $Y = \mathrm{pert}/\mathrm{coh} = (R'/R)^2$ converges in distribution to the **universal Cauchy-ratio$^2$ law** (independent of $\rho$, $\sigma_E$, and the distribution of $m_k$):
   $$g(y) = \frac{\ln y}{\pi^2\sqrt{y}(y-1)} \quad (y > 0), \qquad \mathbb{P}(Y \le e^{-2v_0}) = \mathbb{P}(Y \ge e^{2v_0}) = \int_{v_0}^{\infty} \frac{2v}{\pi^2\sinh v}\,\mathrm{d}v \quad (v_0 \ge 0). \tag{9}$$
   Its quantiles $q_p(Y-1)$ are exact and infinite-mean/infinite-variance:
   - $p=0.05$: `-0.999288458394` (`Shard 3, j=992, u=10`: `-0.9991`)
   - $p=0.25$: `-0.933692762440` (`Shard 3, j=992, u=10`: `-0.9165`)
   - $p=0.50$: `0.000000000000` (`Shard 3, j=992, u=10`: `+0.0551`)
   - $p=0.75$: `+14.081309926350` (`Shard 3, j=992, u=10`: `+13.3168`)
   - $p=0.95$: `+1404.3991940610` (`Shard 3, j=992, u=10`: `+1214.42`)
   - $p=0.99$: `+71270.533435514` (`Shard 3, j=992, u=10`: `+89714.0`)
3. **Exact linear-in-$u$ small-error breakdown ($u \ll 1$, $\eta \gg 1$).** The expected number of poles that cross zero under Gaussian perturbation is exact:
   $$\mathbb{E}[N_{\mathrm{flip}}] = \rho\int_{-\infty}^{\infty}\mathbb{P}\big(\mathrm{sgn}(d+\varepsilon) \neq \mathrm{sgn}(d)\big)\,\mathrm{d}d = \rho\,\mathbb{E}[|\varepsilon|] = \sqrt{\frac{2}{\pi}}\,u \approx 0.797885\,u.$$
   Consequently, small errors do **not** produce $O(u^2)$ perturbations: $\mathbb{P}(|\mathrm{pert}/\mathrm{coh} - 1| > \delta) = \Theta(u/\delta)$ for $u \ll \delta \ll 1$, and quantiles scale strictly linearly in $u$ (numerically verified over $u \in [10^{-4}, 10^{-2}]$ at $N=10^5$: $q_{75}/u = 3.220, 3.227, 3.291$; $q_{25}/u = -3.283, -3.279, -3.215$).
4. **Physical single-pole elasticity and $^{229\mathrm{m}}\mathrm{Th}$ frequency check.** For a single dominant pole $R(\Delta) = A/\Delta^2 + R_{\mathrm{bg}}$ ($R_{\mathrm{bg}} \ll A/\Delta^2$), $\mathrm{d}\ln R/\mathrm{d}\ln|\Delta| = -2$ and $R(\Delta+\delta\Delta)/R(\Delta) - 1 = (1+\delta\Delta/\Delta)^{-2} - 1$. Using the measured clock frequency $\nu_N = 2{,}020{,}407{,}384{,}335(2)\ \mathrm{kHz}$ (Zhang et al. 2024, `arXiv:2406.18719v2`) and exact SI 2019 constants ($c = 2.99792458\times 10^{10}\ \mathrm{cm\,s}^{-1}$, $h = 4.135667696\times 10^{-15}\ \mathrm{eV\,s}$):
   $$\tilde{\nu}_N = \frac{\nu_N}{c} = 67{,}393.536109\ \mathrm{cm}^{-1}, \qquad h\nu_N = 8.355733552\ \mathrm{eV}.$$
   Relative to the nearest measured even-parity $\mathrm{Th}^+$ level $E_n = 67{,}378.61(19)\ \mathrm{cm}^{-1}$ (Meier et al. 2019, `arXiv:1902.09256v2`), the true detuning is $\Delta = -14.926(190)\ \mathrm{cm}^{-1}$:
   - Dzuba & Flambaum (2025) quote `67393.34 cm^-1` (offset `$0.196\ \mathrm{cm}^{-1}$`, written with positive sign $+14.73\ \mathrm{cm}^{-1}$) and Dzuba & Flambaum (2026) quote `67393.33 cm^-1` (offset `$0.206\ \mathrm{cm}^{-1}$`, $-14.73\ \mathrm{cm}^{-1}$), shifting single-pole $R$ by a factor $(14.73/14.926109)^2 = 0.973895$ ($-2.61\%$).
   - The experimental energy uncertainty $\pm 0.19\ \mathrm{cm}^{-1}$ propagates to $\pm 2.55\%$ on single-pole $R$.
   - By contrast, the *ab initio* CI+SD energy shifts in Dzuba & Flambaum (2025) Table 2 are $\Delta E_n = 115$–$4771\ \mathrm{cm}^{-1}$ ($0.014$–$0.59\ \mathrm{eV}$), giving $u = \rho\,\Delta E_n \approx 4$–$140$ — **deep inside the pole-reshuffling Cauchy-ratio$^2$ regime** (and 1.4–59$\times$ larger than `solve.py`'s maximum `error = 0.01 eV`).

### Derivation of Eq. (9)
For independent standard Cauchy variables $C_1, C_2$, the ratio $r = C_1/C_2$ has density $f(r) = \int_{-\infty}^\infty \frac{|y|\,\mathrm{d}y}{\pi^2(1+y^2)(1+r^2 y^2)} = \frac{1}{\pi^2}\frac{\ln(r^2)}{r^2-1}$. Changing variable to $y = r^2$ gives $g(y) = \frac{\ln y}{\pi^2\sqrt{y}(y-1)}$, and substituting $y = e^{-2v}$ ($v > 0$) gives $g(e^{-2v})\,2e^{-2v}\,\mathrm{d}v = \frac{2v}{\pi^2\sinh v}\,\mathrm{d}v$, whose integral on $(0,\infty)$ equals $\frac{2}{\pi^2}\cdot\frac{\pi^2}{4} = \frac{1}{2}$ (since $\mathbb{P}(Y \le 1) = \mathbb{P}(|C_1| \le |C_2|) = 1/2$).

---

## 4. Theorem 3 — Experimental $R$ Reconciliation, Literature Audit (`2502.12028v2` & `2612.37922v1`), and $J_n = 7/2$ Exclusion

### 4.1 Experimental Benchmarks and Origin of `2899` in `solve.py`
Using $R = T_{1/2}(\mathrm{vac})/T_{1/2}(\mathrm{Th}^+) - 1$ (Eq. 10 of `arXiv:2612.37922v1`) with $T_{1/2}(\mathrm{Th}^+) = 0.46(8)\ \mathrm{s}$ (Shigekawa et al. 2026):
- **$\mathrm{Th}^{3+}$ benchmark** ($T_{1/2} = 1400^{+600}_{-300}\ \mathrm{s}$, Yamaguchi et al. 2024): $R = 3042.5^{+1407.7}_{-839.9} = 3.04^{+1.41}_{-0.84}\times 10^3$.
- **$\mathrm{Th}^{3+}$ rate-ratio benchmark** ($\lambda_\gamma = 5.1(15)\times 10^{-4}\ \mathrm{s}^{-1}$, Shigekawa et al. 2026): $\lambda_{\mathrm{Th}^+}/\lambda_\gamma = (\ln 2 / 0.46)/5.1\times 10^{-4} = 2954.6 \pm 1009.5$ (reported rounded as $2.9(10)\times 10^3$, which also matches `PC-004904`).
- **$\mathrm{CaF}_2$ vacuum-corrected benchmark** ($T_{1/2} = 1740(50)\ \mathrm{s}$, cited in `arXiv:2612.37922v1`): $R = 3781.6 \pm 666.8 = 3.78(67)\times 10^3$.
- **`solve.py` constant `2899`**: equals $2.9\times 10^3 - 1$ (treating the central rounded value of $R_{\mathrm{EB}} = \lambda_{\mathrm{Th}^+}/\lambda_\gamma - 1$ as a noiseless target, omitting the $\pm 34\%$ experimental uncertainty and differing by $-1.9\%$ from $2954$, $-4.7\%$ from $3042$, and $-23.3\%$ from $3782$).

### 4.2 Complete Audit of All 36 Candidate Assignments in Dzuba & Flambaum (2025) Table 2
We digitized all 36 candidate rows of `arXiv:2502.12028v2` Table 2 (`18` for $J_n = 3/2$ and `18` for $J_n = 5/2$, assuming $E_n = 67{,}378.61\ \mathrm{cm}^{-1}$) into `data/literature_tables.json` and checked every row in `verify.py`:
- **Partial-$J_f$ sum consistency**: across all 36 rows, $|\sum_{J_f} R(J_f) - R_{\mathrm{sum}}|/R_{\mathrm{sum}} \le 0.000394$ (consistent with 4-significant-figure rounding).
- **Range**: $R \in [266.0,\ 1.310\times 10^5]$, a factor of **$492.5\times$** across candidate assignments alone (consistent with the problem statement's "nearly three-order-of-magnitude theoretical uncertainty").
- **Band hit counts** (unrescaled 2025 values):
  - $\mathrm{CaF}_2$ $1\sigma$ interval $[3110, 4450]$: **0 / 36** rows.
  - $\mathrm{CaF}_2$ $2\sigma$ interval $[2440, 5120]$: **5 / 36** rows: $(3/2, N=73)$, $(3/2, N=78)$, $(5/2, N=82)$, $(5/2, N=85)$, $(5/2, N=89)$.
  - $\mathrm{Th}^{3+}$ $1\sigma$ interval $[2200, 4450]$: adds **1** row, $(5/2, N=94)$ ($R=2296$), yielding the exact **6 / 36** rows selected in `arXiv:2612.37922v1` Table 1!
- **Cross-link to Dzuba & Flambaum (2026) Table 1**: all 6 rows match `E_n` and `R_2025` exactly. Including $E2$ hyperfine terms and experimental final-state energies shifts $R_A \to R_{AB}$ substantially — up to $+69.8\%$ for $(J_n = 3/2, N = 73)$ ($2579 \to 4378$), demonstrating that $M1+E2$ coherent interference cannot be neglected at the $\sim 10$–$70\%$ level even once the resonant level is fixed.
- **$J_n = 7/2$ exclusion**: because the ground state has $J_i = 3/2$, $|J_n - J_i| = 2$ forbids the $M1$ hyperfine interaction; Dzuba & Flambaum (2026) find $R \le 200$–$300$ for $J_n = 7/2$, at least $7.3\times$ below the lower $1\sigma$ bound $R \ge 2200$.

### 4.3 Minor Typographical / Notation Discrepancies Noted in `arXiv:2502.12028v2` and `arXiv:2612.37922v1`
To assist reviewers auditing the source papers:
1. `arXiv:2502.12028v2` Eq. (8) writes $\omega_f = \omega_N - E_f - E_i$ (should be $\omega_N + E_i - E_f$; harmless when $E_i = 0$); Sec. IV writes $\Delta = +14.73\ \mathrm{cm}^{-1}$ for $E_n - \omega_N$ (corrected to $-14.73\ \mathrm{cm}^{-1}$ in `arXiv:2612.37922v1`).
2. `arXiv:2612.37922v1` Eq. (3) writes $G_f^{(k)} = [\sum_n \frac{1}{2J_n+1}\frac{\langle f\|D\|n\rangle\langle n\|T_k\|i\rangle}{\hbar\omega_{ni}-\hbar\omega_N}]^2$, moving $(2J_n+1)^{-1}$ inside the square compared with `arXiv:2502.12028v2` Eq. (3) (which places $(2J_n+1)^{-1}$ outside the square, matching the angular-momentum average $(2J_n+1)^{-1/2}$ per amplitude).
3. `arXiv:2612.37922v1` Eq. (12) labels the $1400^{+600}_{-300}\ \mathrm{s}$ result `the case of Th V`, a typographical slip for **$\mathrm{Th\ IV}$** ($\mathrm{Th}^{3+}$, Yamaguchi et al. 2024).
4. Dzuba & Flambaum (2025) quotes $\omega_N = 67{,}393.34\ \mathrm{cm}^{-1}$ and Dzuba & Flambaum (2026) quotes $\hbar\omega_N = 67{,}393.33\ \mathrm{cm}^{-1}$ alongside $\nu_N = 2{,}020{,}407{,}384{,}335(2)\ \mathrm{kHz}$ (exact $\nu_N/c = 67{,}393.5361\ \mathrm{cm}^{-1}$, offsets $0.196$ and $0.206\ \mathrm{cm}^{-1}$).

*(None of these minor slips alter the qualitative conclusion of `arXiv:2612.37922v1`, and we note them strictly for precision in verification.)*

---

## 5. Theorem 4 — Experimental $^{232}\mathrm{Th}^+$ Level Statistics (Meier et al. 2019), Palm Invariance, and GOE vs Poisson Resolvent Shifts

### 5.1 Real Experimental Spectrum (`data/meier2019_th2_levels.json`)
Extracting the complete Table II from `arXiv:1902.09256v2` (Meier et al., *Phys. Rev. A* **99**, 052514, 2019) yields **209 unique even-parity $^{232}\mathrm{Th}^+$ levels** (`166` newly observed, `62{,}873.11$–$79{,}056.55\ \mathrm{cm}^{-1}$, plus `43` from Herrera-Sancho et al. 2013 starting at $58{,}875.5\ \mathrm{cm}^{-1}$).

Empirical nearest-neighbor spacing ratio $\langle r \rangle = \mathbb{E}[\min(s_n, s_{n+1})/\max(s_n, s_{n+1})]$ compared with Atas et al. (2013, `arXiv:1212.5611v1`, Poisson $= 2\ln 2 - 1 \approx 0.3863$, large-$N$ GOE $= 0.5307$):

| Subset | $n$ | Energy range ($\mathrm{cm}^{-1}$) | $\langle s \rangle$ ($\mathrm{cm}^{-1}$) | $\mathrm{CV}(s)$ | $\langle r \rangle$ | Comparison |
|---|---:|---|---:|---:|---:|---|
| All Table II levels | 209 | `58,875.5`–`79,056.55` | `97.02` | `1.1285` | `0.4210` | Superposition of $J\in\{\tfrac12,\tfrac32,\tfrac52,\tfrac72\}$ |
| Newly found only | 166 | `62,873.11`–`79,056.55` | `98.08` | `1.2917` | `0.4341` | Rising $\rho(E)$ (`33.9` $\to$ `122.6 eV^-1`) |
| **Definite $J = 3/2$** | **48** | `59,477.4`–`78,365.42` | `401.87` | `0.6210` | **`0.5321`** | **Matches GOE `0.5307`; Poisson $p = 0.00120$** |

Across 50,000 Poisson Monte Carlo draws with $n_{\mathrm{sp}} = 47$ spacings, $\mathbb{P}(\langle r \rangle \ge 0.5321) = 0.00120$ ($\approx 3.1\sigma$ rejection of Poisson level statistics within the pure $J=3/2$ symmetry block!). This provides direct experimental evidence that fixed-$J$ even-parity $\mathrm{Th}^+$ levels near $8.36\ \mathrm{eV}$ obey **GOE-like level repulsion**, not independent Poisson placements. *(Caveat: experimental incompleteness in $J=1/2, 5/2, 7/2$ skews the pooled 209-level $\langle r\rangle = 0.4210$ above the equal-weight 4-block GOE limit $\approx 0.393$, and Dzuba & Flambaum 2025 Sec. III show the transition matrix-element products $x$ remain non-Porter–Thomas, dominated by a sparse subset of single-orbital transitions.)*

The local empirical density of all observed even-parity levels rises from $33.9\ \mathrm{eV}^{-1}$ in $[63{,}000, 68{,}000]\ \mathrm{cm}^{-1}$ to $64.5\ \mathrm{eV}^{-1}$ in $[66{,}000, 69{,}000]\ \mathrm{cm}^{-1}$ and $122.6\ \mathrm{eV}^{-1}$ in $[70{,}000, 75{,}000]\ \mathrm{cm}^{-1}$. The nearest level to $\nu_N/c = 67{,}393.54\ \mathrm{cm}^{-1}$ is $67{,}378.61(19)\ \mathrm{cm}^{-1}$ ($J = 3/2$–$7/2$, $\Delta = -14.93\ \mathrm{cm}^{-1}$), followed by $67{,}509.63(17)\ \mathrm{cm}^{-1}$ ($J = 3/2$, $\Delta = +116.09\ \mathrm{cm}^{-1}$).

### 5.2 Palm Invariance Theorem and GOE vs Poisson Resolvent Shifts
**Theorem 4.** Let $\Phi$ be *any* stationary simple point process on $\mathbb{R}$ with finite intensity $\rho$ (including Poisson, GOE, GUE, or a $k$-block GOE superposition), probed at an **independent** fixed nuclear energy $\omega_N$. Let $N(s) = \Phi([\omega_N - s, \omega_N + s])$ and $d_{\min} = \min_{d\in\Phi}|d-\omega_N|$. Then:
1. **Universal leading nearest-pole tail**: by inclusion–exclusion and Campbell's formula,
   $$2\rho s - \mathbb{E}\!\left[\binom{N(s)}{2}\right] \le \mathbb{P}(|d_{\min}| \le s) \le 2\rho s,$$
   so as $s \to 0^+$, $\mathbb{P}(|d_{\min}| \le s) = 2\rho s + o(s)$ identically for Poisson, GOE, and picket-fence spectra! Consequently, the asymptotic $x^{-3/2}$ Pareto tail of $\mathrm{coh}$ and $\mathrm{inc}$ at $\kappa \to 0$ is **invariant** to level repulsion.
2. **Median amplification by level repulsion**: because $\beta$-ensemble repulsion suppresses pair clustering from $\mathbb{P}(N(s)\ge 2) = O((\rho s)^2)$ (Poisson) to $O((\rho s)^{2+\beta})$ (GOE: $O((\rho s)^3)$), it strictly lowers $\mathrm{med}(|d_{\min}|)$ toward the picket-fence minimum $1/(4\rho)$ (vs $\ln 2/(2\rho) = 0.3466/\rho$ for Poisson), shifting the **median** EB rate **upward** even while leaving the extreme tail invariant!
3. **Non-Porter–Thomas $m_k$ universality**: replacing product-Gaussian $m_k$ with any heavy-tailed symmetric distribution having $\mathbb{E}[|m|] < \infty$ preserves the exact Cauchy$^2$ / Lévy-$1/2$ laws (5)–(6) with scale controlled strictly by $\mathbb{E}[|m|]$, *not* $\sqrt{\mathbb{E}[m^2]}$ — explaining directly why Dzuba & Flambaum (2025) Sec. III had to report the median $x_m$ rather than the mean $\langle x \rangle$.

Numerical verification (`numpy` PCG64, $N = 12{,}000$, $M = 128$, $\rho = 1$, independent origin shift; `data/audit_metrics.json`):

| Ensemble | $\mathrm{med}|d_{\min}|$ | $\mathbb{P}(|d_{\min}|\le 0.02)$ | $\mathbb{P}(N(0.2)\ge 2)$ | $\mathrm{med}(\mathrm{coh})$ ($\kappa=10^{-4}$) | $\mathrm{med}(\mathrm{inc})$ ($\kappa=10^{-4}$) | $q_{95}(\mathrm{coh})$ ($\kappa=10^{-4}$) |
|---|---:|---:|---:|---:|---:|---:|
| Poisson (`solve.py`) | `0.3482` | `0.0358` | `0.0611` | `1.1308` | `1.5569` | `176.5` |
| GOE ($\beta=1$) | `0.2720` | `0.0407` | `0.0158` | `1.5503` (**+37.1%**) | `1.9935` (**+28.0%**) | `174.9` |
| Picket fence | `0.2530` | `0.0371` | `0.0000` | `1.8612` (**+64.6%**) | `2.2416` (**+44.0%**) | `183.0` |

And for a two-component non-Porter–Thomas sparse-large-element mixture ($10\%$ scale $3.0$, $90\%$ scale $0.1$, times $|\mathcal{N}(0,1)|\cdot\mathrm{sign}$), the observed $\mathrm{med}(\mathrm{coh}) = 0.9005$ matches $(\pi\mathbb{E}[|m|])^2 = 0.9557$, whereas the naive second-moment estimate $\pi^2\mathbb{E}[m^2] = 8.9715$ overpredicts by **$10.0\times$**.

---

## 6. Complete Forensic Audit of `solve.py` and All 4 Production Shards

All four raw production shards were deterministically compressed with GNU `gzip -9 -n` into `data/results_0.json.gz`–`data/results_3.json.gz` (`2,536,356` B raw / `959,328` B compressed).

| Shard | `error` (eV) | Cells | Finite | Non-monotone | Raw bytes | `.gz` bytes | `.gz` SHA-256 (prefix 16) |
|---|---:|---:|---:|---:|---:|---:|---|
| `results_0.json.gz` | `0.0` | `1024/1024` | yes | `0` | `559546` | `194913` | `27c48c42a178e50e` |
| `results_1.json.gz` | `0.0001` | `1024/1024` | yes | `0` | `663689` | `255867` | `089de79d01c04a63` |
| `results_2.json.gz` | `0.001` | `1024/1024` | yes | `0` | `658158` | `254886` | `f5b0acc82642ad6e` |
| `results_3.json.gz` | `0.01` | `1024/1024` | yes | `0` | `654963` | `253662` | `2f52b9e39056164b` |

Re-running `solve.py`'s `work(j, np.random.default_rng([4904, task_id, j]))` reproduces sampled rows across all 4 shards with **maximum relative error `0.000e+00`** (bit-for-bit identical IEEE-754 floats). Every symmetric quantile pair `(5,95), (25,75), (50,50), (75,25), (95,5)` satisfies the strict Jensen lower bound `coherent[t] * required_normalization[4-t] >= 2899` across all $4{,}096 \times 5 = 20{,}480$ entries (max excess `0.6746%`; because `np.percentile` linearly interpolates between adjacent order statistics at non-integer indices on $N=2048$, and $x\mapsto 1/x$ is strictly convex; index `5` is the asymmetric `99%`/`1%` entry, not paired with `5%`).

**Nine concrete defects/limitations preventing `solve.py` from answering `PC-004904`:**
1. **No relativistic atomic structure or absolute rate**: `m` is dimensionless unit-variance normal-product noise rather than $\langle f\|D\|n\rangle\langle n\|T_k\|i\rangle$ from CI+SD / coupled-cluster wavefunctions.
2. **Conflation of coherent intermediate sum with incoherent final-state sum**: `solve.py` compares `|sum f|^2` against `sum |f|^2` over the same intermediate states `n`, omitting the physical outer incoherent sum $\sum_f$ over odd-parity final states and the $\omega_f^3/\omega_N^3$ dipole phase-space factor.
3. **Uniform $J$-channel weighting bias**: `rng.choice([.5, 1.5, 2.5])` weights $J_n$ equally instead of proportionally to $(2J_n+1)$, biasing means by exact $+2/9 = +22.22\%$ and Cauchy$^2$/Lévy-$1/2$ medians by exact $+21.43\%$ (Theorem 1).
4. **No $E2$ hyperfine channel or $J_n = 7/2$ candidate**: omits the $k=2$ term (which shifts $R$ by up to $+69.8\%$ in `arXiv:2612.37922v1` Table 1) and does not model $J_n = 7/2$ exclusion.
5. **Energy-error range too small by 1.4–59$\times$**: maximum `error = 0.01 eV` ($80.7\ \mathrm{cm}^{-1}$) vs actual CI+SD shifts $\Delta E_n = 115$–$4771\ \mathrm{cm}^{-1}$ ($0.014$–$0.59\ \mathrm{eV}$) in Dzuba & Flambaum (2025) Table 2.
6. **Linewidth grid shifted high relative to natural $\mathrm{Th}^+$ widths**: $\gamma \in [10^{-7}, 10^{-3}]\ \mathrm{eV}$ sits at or above typical natural radiative linewidths ($\hbar\Gamma_n \sim 10^{-9}$–$10^{-7}\ \mathrm{eV}$), although small $\gamma\rho$ still hits the Cauchy$^2$ regime.
7. **Poisson/uniform spacing ignores GOE level repulsion**: misses the $+37\%$ median boost from Wigner–Dyson repulsion observed directly in the 48 definite $J=3/2$ levels of Meier et al. (2019) ($\langle r\rangle = 0.5321$, $p_{\mathrm{Poisson}} = 0.00120$; Theorem 4).
8. **Hard-coded noiseless normalization `2899`**: ignores the $\pm 34\%$ experimental uncertainty of $R = 2.9(10)\times 10^3$ (Shigekawa et al. 2026) and the systematic difference between the $\mathrm{Th}^{3+}$ ($3.04\times 10^3$) and $\mathrm{CaF}_2$ ($3.78\times 10^3$) bare-nucleus lifetime proxies.
9. **Heavy-tail sampling & code hygiene**: `pert/coh - 1` reaches $+89{,}714$ at `j=992` (Shard 3) with infinite population mean/variance, leaving the 99th percentile noisy at $N=2048$; `solve.py` also imports four unused `scipy` submodules (`linalg`, `special`, `sparse`, `sparse.linalg`).

---

## 7. Verified References

Every reference below was verified via the arXiv API and/or Crossref API (and full text opened for the four primary papers marked `*`):

1. `*` V. A. Dzuba and V. V. Flambaum, *Resonance nuclear excitation of the $^{229}$Th nucleus via electronic bridge process in Th II*, Phys. Rev. A **111**, L041103 (2025), [arXiv:2502.12028v2](https://arxiv.org/abs/2502.12028v2), [DOI:10.1103/PhysRevA.111.L041103](https://doi.org/10.1103/PhysRevA.111.L041103).
2. `*` Y. Shigekawa et al., *Lifetime of the singly charged $^{229}$Th nuclear isomer*, Nat. Phys. **22**, 832–837 (2026), [arXiv:2610.31009v1](https://arxiv.org/abs/2610.31009v1), [DOI:10.1038/s41567-026-03251-1](https://doi.org/10.1038/s41567-026-03251-1).
3. `*` V. A. Dzuba and V. V. Flambaum, *Photon spectra and emission rates in electronic-bridge-assisted decay of the nuclear isomeric state in the $^{229}$Th$^{+}$ ion*, [arXiv:2612.37922v1](https://arxiv.org/abs/2612.37922v1) (22 Dec 2026).
4. `*` D.-M. Meier, J. Thielking, P. Głowacki, M. V. Okhapkin, R. A. Müller, A. Surzhykov, and E. Peik, *Electronic level structure of $\mathrm{Th}^+$ in the range of the $^{229\mathrm{m}}\mathrm{Th}$ isomer energy*, Phys. Rev. A **99**, 052514 (2019), [arXiv:1902.09256v2](https://arxiv.org/abs/1902.09256v2), [DOI:10.1103/PhysRevA.99.052514](https://doi.org/10.1103/PhysRevA.99.052514).
5. C. Zhang et al., *Frequency ratio of the $^{229\mathrm{m}}$Th nuclear isomeric transition and the $^{87}$Sr atomic clock*, Nature **633**, 63–70 (2024), [arXiv:2406.18719v2](https://arxiv.org/abs/2406.18719v2), [DOI:10.1038/s41586-024-07839-6](https://doi.org/10.1038/s41586-024-07839-6).
6. A. Yamaguchi, Y. Shigekawa, H. Haba et al., *Laser spectroscopy of triply charged $^{229}$Th isomer for a nuclear clock*, Nature **629**, 62–66 (2024), [DOI:10.1038/s41586-024-07296-1](https://doi.org/10.1038/s41586-024-07296-1).
7. S. G. Porsev and V. V. Flambaum, *Electronic bridge process in $^{229}\mathrm{Th}^+$*, Phys. Rev. A **81**, 042516 (2010), [arXiv:1002.2460v2](https://arxiv.org/abs/1002.2460v2), [DOI:10.1103/PhysRevA.81.042516](https://doi.org/10.1103/PhysRevA.81.042516).
8. S. G. Porsev and V. V. Flambaum, *Effect of atomic electrons on the 7.6-eV nuclear transition in $^{229}\mathrm{Th}^{3+}$*, Phys. Rev. A **81**, 032504 (2010), [DOI:10.1103/PhysRevA.81.032504](https://doi.org/10.1103/PhysRevA.81.032504).
9. V. A. Dzuba and V. V. Flambaum, *Exponential increase of energy level density in atoms: Th and Th II*, Phys. Rev. Lett. **104**, 213002 (2010), [arXiv:1003.4576v1](https://arxiv.org/abs/1003.4576v1), [DOI:10.1103/PhysRevLett.104.213002](https://doi.org/10.1103/PhysRevLett.104.213002).
10. Y. Y. Atas, E. Bogomolny, O. Giraud, and G. Roux, *Distribution of the Ratio of Consecutive Level Spacings in Random Matrix Ensembles*, Phys. Rev. Lett. **110**, 084101 (2013), [arXiv:1212.5611v1](https://arxiv.org/abs/1212.5611v1), [DOI:10.1103/PhysRevLett.110.084101](https://doi.org/10.1103/PhysRevLett.110.084101).
11. P. V. Bilous, N. Minkov, and A. Pálffy, *Electric quadrupole channel of the 7.8 eV $^{229}$Th transition*, Phys. Rev. C **97**, 044320 (2018), [DOI:10.1103/PhysRevC.97.044320](https://doi.org/10.1103/PhysRevC.97.044320).
12. O. A. Herrera-Sancho, N. Nemitz, M. V. Okhapkin, and E. Peik, *Energy levels of $\mathrm{Th}^+$ between 7.3 and 8.3 eV*, Phys. Rev. A **88**, 012512 (2013), [DOI:10.1103/PhysRevA.88.012512](https://doi.org/10.1103/PhysRevA.88.012512).
13. F. F. Karpeshin and M. B. Trzhaskovskaya, *A proposed solution for the lifetime puzzle of the $^{229\mathrm{m}}\mathrm{Th}^+$ isomer*, Nucl. Phys. A **1010**, 122173 (2021), [DOI:10.1016/j.nuclphysa.2021.122173](https://doi.org/10.1016/j.nuclphysa.2021.122173).
14. B. Seiferle, L. von der Wense, and P. G. Thirolf, *Lifetime Measurement of the $^{229}$Th Nuclear Isomer*, Phys. Rev. Lett. **118**, 042501 (2017), [DOI:10.1103/PhysRevLett.118.042501](https://doi.org/10.1103/PhysRevLett.118.042501).
15. J. Tiedau et al., *Laser Excitation of the Th-229 Nucleus*, Phys. Rev. Lett. **132**, 182501 (2024), [DOI:10.1103/PhysRevLett.132.182501](https://doi.org/10.1103/PhysRevLett.132.182501).
16. R. Elwell et al., *Laser Excitation of the $^{229}$Th Nuclear Isomeric Transition in a Solid-State Host*, Phys. Rev. Lett. **133**, 013201 (2024), [DOI:10.1103/PhysRevLett.133.013201](https://doi.org/10.1103/PhysRevLett.133.013201).
17. S. Kraemer et al., *Observation of the radiative decay of the $^{229}$Th nuclear clock isomer*, Nature **617**, 706–710 (2023), [DOI:10.1038/s41586-023-05894-z](https://doi.org/10.1038/s41586-023-05894-z).
