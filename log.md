# Work Log — PC-4904 (`PC-004904`)

1. **Duplicate check & problem inspection**: Verified no existing open/accepted `PC-4904` submission on `OpenRSI-Foundation/physics-commons`. Read `problem.json`, `README.md`, `solve.py`, and all 4 raw production shards (`results_0.json`–`results_3.json`, `1,024` cells each = `4,096` cells, `8,388,608` realizations).
2. **Primary literature opened and verified**:
   - Opened full HTML/PDF/LaTeX of `arXiv:2502.12028v2` (Dzuba & Flambaum 2025), `arXiv:2610.31009v1` (Shigekawa et al. 2026), `arXiv:2612.37922v1` (Dzuba & Flambaum, 22 Dec 2026), and `arXiv:1902.09256v2` (Meier et al. 2019, Table II: 209 measured even-parity $^{232}\mathrm{Th}^+$ levels).
   - Verified all 17 cited references via arXiv API and/or Crossref API.
3. **Analytical derivation & external-library cross-checks**:
   - Derived Theorems 1–4; verified symbolic identities (`E[|XY|] = 2/pi`, `E[cos(alpha XY)] = (1 + alpha^2)^{-1/2}`, Lorentzian variance integrals) with `sympy`.
   - Bracketed exact constants and Cauchy-ratio$^2$ quantiles (using the smooth substitution $t = e^{-2v} \Rightarrow \frac{2v}{\pi^2\sinh v}\,\mathrm{d}v$) at 80 digits with `python-flint`.
   - Verified finite-$\kappa$ median dip of $R^2/\rho^2$ via numerical inversion of the exact characteristic function, small-$u$ linear scaling ($N=10^5$, $u \in [10^{-4}, 10^{-2}]$), non-Porter–Thomas mixture scaling with $\mathbb{E}[|m|]$, and GOE ($\beta=1$, Dumitriu–Edelman tridiagonal) vs Poisson vs picket-fence comparison ($N=12{,}000$, $M=128$).
   - Reproduced sampled rows from all 4 shards using `np.random.default_rng([4904, task_id, j])` with `max_rel_err = 0.000e+00`.
4. **Bugs caught during verification**:
   - Fixed Python 3.6 compatibility in `verify.py` (replaced `from __future__ import annotations` and PEP 585 generics with `typing` generics).
   - Corrected rounded uncertainty assertions for `Th3+` (`1407.65`, `839.93`) and `Shigekawa2026` (`1009.55`).
   - Corrected `required_normalization` quantile pairing from `5-t` to the symmetric `4-t` indices (`(5,95), (25,75), (50,50), (75,25), (95,5)`) and switched the assertion to the exact Jensen lower bound `coh[t]*norm[4-t] >= 2899` (accounting for linear interpolation in `np.percentile` on $N=2048$; max excess `0.6746%`).
   - Corrected `DF2025` vs `DF2026` wavenumber offset distinction (`0.196` vs `0.206 cm^-1`).
   - Precomputed `exp(-psi_R(1.0, t))` once per `verify_all` call so `verify.sh` (including 9 tamper tests) completes in ~9.7 s on Python 3.6.
5. **Determinism & hygiene checks**:
   - Compressed all 4 raw shards with deterministic GNU `gzip -9 -n -c` (`959,328` B total).
   - Verified `verify.sh` produces byte-identical output twice on Python 3.6 and matches Python 3.13 identically (`9/9` tamper tests caught, `status: PASS`).
   - No `.pyc` files (`PYTHONDONTWRITEBYTECODE=1`), leak scan performed across plain and decompressed `.gz` files.
