#!/usr/bin/env python3
"""Pure-stdlib verifier for PC-4904 (PC-004904) partial result & forensic audit.

Verifies Theorems 1-4, published 229mTh+ literature tables (Dzuba & Flambaum 2025/2026,
Meier et al. 2019 209 experimental even-parity levels), exact 60-digit Decimal / rational
identities, 80-digit FLINT cross-check brackets, and all 4 archived production shards
(data/results_0..3.json.gz, 4,096 cells / 8,388,608 realizations).
"""

import copy
from decimal import Decimal, getcontext
from fractions import Fraction
import gzip
import hashlib
import json
import math
import os
import statistics
import sys
from typing import Dict, List, Tuple

getcontext().prec = 60

ROOT = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(ROOT, "data")


def dec_pi() -> Decimal:
    # Machin's formula: pi/4 = 4*atan(1/5) - atan(1/239)
    def atan_inv(n: int) -> Decimal:
        n2 = n * n
        term = Decimal(1) / Decimal(n)
        s = term
        k = 1
        while True:
            term = -term / Decimal(n2)
            add = term / Decimal(2 * k + 1)
            if add == 0:
                break
            s += add
            k += 1
        return s

    return Decimal(4) * (Decimal(4) * atan_inv(5) - atan_inv(239))


def dec_sin_cos(x: Decimal) -> Tuple[Decimal, Decimal]:
    s = Decimal(0)
    c = Decimal(0)
    term_s = x
    term_c = Decimal(1)
    x2 = x * x
    k = 0
    while True:
        s += term_s
        c += term_c
        term_s = -term_s * x2 / Decimal((2 * k + 2) * (2 * k + 3))
        term_c = -term_c * x2 / Decimal((2 * k + 1) * (2 * k + 2))
        if abs(term_s) < Decimal("1e-56") and abs(term_c) < Decimal("1e-56"):
            break
        k += 1
    return s, c


def dec_erf(x: Decimal, pi_d: Decimal) -> Decimal:
    # Power series for moderate |x| (we only need |x| < 3)
    x2 = x * x
    term = x
    s = term
    k = 1
    while True:
        term = -term * x2 / Decimal(k)
        add = term / Decimal(2 * k + 1)
        if abs(add) < Decimal("1e-56"):
            break
        s += add
        k += 1
    return (Decimal(2) / pi_d.sqrt()) * s


def dec_erfinv_pos(p: Decimal, pi_d: Decimal) -> Decimal:
    # Newton solve erf(z) = p using math initial guess
    z = Decimal(str(0.5))
    lo, hi = 0.0, 3.5
    pf = float(p)
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if math.erf(mid) < pf:
            lo = mid
        else:
            hi = mid
    z = Decimal(f"{0.5 * (lo + hi):.15g}")
    c = Decimal(2) / pi_d.sqrt()
    for _ in range(6):
        f = dec_erf(z, pi_d) - p
        fp = c * (-(z * z)).exp()
        z = z - f / fp
    return z


def gl_nodes_weights(n: int) -> List[Tuple[float, float]]:
    # Pure-stdlib Gauss-Legendre nodes/weights on [-1, 1]
    pts: List[Tuple[float, float]] = []
    m = (n + 1) // 2
    for i in range(1, m + 1):
        z = math.cos(math.pi * (i - 0.25) / (n + 0.5))
        for _ in range(100):
            p1, p2 = 1.0, 0.0
            for j in range(1, n + 1):
                p3 = p2
                p2 = p1
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j
            pp = n * (z * p1 - p2) / (z * z - 1.0)
            dz = p1 / pp
            z -= dz
            if abs(dz) < 1e-15:
                break
        w = 2.0 / ((1.0 - z * z) * pp * pp)
        pts.append((-z, w))
        if i != n + 1 - i:
            pts.append((z, w))
    pts.sort()
    return pts


_GL64 = gl_nodes_weights(32)


def quad_gl(func, a: float, b: float, n_panels: int = 8) -> float:
    h = (b - a) / n_panels
    total = 0.0
    for k in range(n_panels):
        x0 = a + k * h
        mid = x0 + 0.5 * h
        half = 0.5 * h
        s = 0.0
        for xi, wi in _GL64:
            s += wi * func(mid + half * xi)
        total += half * s
    return total


def cr2_tail(v0: float) -> float:
    # Exact tail integral int_{v0}^{inf} 2v / (pi^2 sinh(v)) dv
    pi2 = math.pi * math.pi

    def h(v: float) -> float:
        if v < 1e-12:
            return 2.0 / pi2
        if v > 600.0:
            return 0.0
        return (2.0 * v) / (pi2 * math.sinh(v))

    # Integrate [v0, v0+45] split over geometric panels to resolve small v0 accurately
    pts = [v0]
    for step in (0.1, 0.5, 2.0, 6.0, 15.0, 45.0):
        pts.append(v0 + step)
    total = 0.0
    for i in range(len(pts) - 1):
        total += quad_gl(h, pts[i], pts[i + 1], n_panels=2)
    return total


def solve_cr2_quantile(p: float) -> float:
    if abs(p - 0.5) < 1e-15:
        return 1.0
    pp = p if p < 0.5 else 1.0 - p
    lo, hi = 1e-10, 25.0
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if cr2_tail(mid) > pp:
            lo = mid
        else:
            hi = mid
    v = 0.5 * (lo + hi)
    return math.exp(-2.0 * v) if p < 0.5 else math.exp(2.0 * v)


def exact_psi_R(gr: float, tau_hat: float) -> float:
    w0 = 2.0 * tau_hat / gr

    def integrand(u: float) -> float:
        g = u / (u * u + 1.0)
        val = 0.0
        for two_j1 in (2.0, 4.0, 6.0):
            val += (1.0 - 1.0 / math.sqrt(1.0 + (w0 * g) ** 2 / two_j1)) / 3.0
        return val

    def integrand_inv(v: float) -> float:
        if v < 1e-14:
            return 0.0
        return integrand(v) / (v * v)

    # Break near u ~ 1/w0 if w0 is large
    u_br = min(0.5, max(1e-6, 1.0 / max(w0, 1.0)))
    v1 = quad_gl(integrand, 0.0, u_br, 2) + quad_gl(integrand, u_br, 1.0, 3)
    v2 = quad_gl(integrand_inv, 0.0, u_br, 2) + quad_gl(integrand_inv, u_br, 1.0, 3)
    return gr * (v1 + v2)


def solve_R2_median(gr: float) -> float:
    # Precompute exp(-psi_R(gr, t)) once on the fixed quadrature nodes!
    edges = [0.0, 0.5, 2.0, 6.0, 15.0, 35.0]
    nodes_w = []  # (t, wt * exp(-psi_R))
    for i in range(len(edges) - 1):
        a, b = edges[i], edges[i + 1]
        h = (b - a) / 2.0
        for k in range(2):
            x0 = a + k * h
            mid = x0 + 0.5 * h
            half = 0.5 * h
            for xi, wi in _GL64:
                t = mid + half * xi
                nodes_w.append((t, half * wi * math.exp(-exact_psi_R(gr, t))))

    def cdf_R2(y: float) -> float:
        x = math.sqrt(y)
        s = 0.0
        for t, w_exp in nodes_w:
            s += w_exp * (x if t < 1e-12 else math.sin(t * x) / t)
        return (2.0 / math.pi) * s

    lo, hi = 0.01, 2.5
    for _ in range(42):
        mid = 0.5 * (lo + hi)
        if cdf_R2(mid) < 0.5:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def assert_in_bracket(val: float, brk: list, name: str, rel_tol: float = 1e-12) -> None:
    lo, hi = float(brk[1]), float(brk[2])
    span = max(abs(lo), abs(hi), 1.0)
    assert lo - rel_tol * span <= val <= hi + rel_tol * span, (
        f"{name}: {val:.15e} outside bracket [{lo:.15e}, {hi:.15e}]"
    )


def verify_all(lit: dict, meier: dict, aux: dict, shards: List[dict], check_hashes: bool = True) -> dict:
    pi_d = dec_pi()
    ln2_d = Decimal(2).ln()
    qs_p = [0.05, 0.25, 0.50, 0.75, 0.95, 0.99]

    # ---------- Theorem 1 ----------
    t1_b = aux["theorem1_brackets"]
    e_inv_u = (Fraction(1, 2) + Fraction(1, 4) + Fraction(1, 6)) / 3
    e_inv_w = Fraction(1, 6) * Fraction(1, 2) + Fraction(1, 3) * Fraction(1, 4) + Fraction(1, 2) * Fraction(1, 6)
    e_inv2_u = (Fraction(1, 4) + Fraction(1, 16) + Fraction(1, 36)) / 3
    e_m4_u = 9 * e_inv2_u
    assert e_inv_u == Fraction(11, 36), "E[1/(2J+1)] uniform mismatch"
    assert e_inv_w == Fraction(1, 4), "E[1/(2J+1)] (2J+1)-weighted mismatch"
    assert e_inv_u / e_inv_w - 1 == Fraction(2, 9), "Uniform vs (2J+1) mean bias must be 2/9"
    assert e_m4_u == Fraction(49, 48), "E[m^4] uniform mismatch"
    assert abs(float(e_inv_u / e_inv_w - 1) - t1_b["uniform_vs_2Jp1_mean_bias_frac"]) < 1e-14

    e_inv_sqrt_u = (Decimal(1) / Decimal(2).sqrt() + Decimal("0.5") + Decimal(1) / Decimal(6).sqrt()) / Decimal(3)
    e_inv_sqrt_w = (Decimal(2).sqrt() + Decimal(2) + Decimal(6).sqrt()) / Decimal(12)
    e_abs_m_u = (Decimal(2) / pi_d) * e_inv_sqrt_u
    sigma_R_u = pi_d * e_abs_m_u  # pi cancels identically!
    sigma_R_u_direct = (Decimal(2) / Decimal(3)) * (Decimal(1) / Decimal(2).sqrt() + Decimal("0.5") + Decimal(1) / Decimal(6).sqrt())
    assert abs(sigma_R_u - sigma_R_u_direct) < Decimal("1e-55")
    sigma_R_sq_u = sigma_R_u * sigma_R_u
    c_levy_u = Decimal(2) * pi_d * e_abs_m_u * e_abs_m_u
    assert abs(c_levy_u - (Decimal(2) / pi_d) * sigma_R_sq_u) < Decimal("1e-55")
    z_half = Decimal(2).sqrt() * dec_erfinv_pos(Decimal("0.5"), pi_d)
    levy_ratio = (Decimal(2) / pi_d) / (z_half * z_half)
    kappa_c = (Decimal(2) * ln2_d * Decimal(11) / Decimal(36)) / sigma_R_sq_u
    med_bias = (e_inv_sqrt_u / e_inv_sqrt_w) ** 2 - Decimal(1)

    assert_in_bracket(float(sigma_R_u), t1_b["sigma_R_over_rho_uniform"], "sigma_R/rho")
    assert_in_bracket(float(sigma_R_sq_u), t1_b["sigma_R_sq_over_rho_sq_uniform"], "sigma_R^2/rho^2")
    assert_in_bracket(float(c_levy_u), t1_b["c_levy_over_rho_sq_uniform"], "c_levy/rho^2")
    assert_in_bracket(float(levy_ratio), t1_b["med_inc_over_med_coh_universal"], "med(inc)/med(coh)")
    assert_in_bracket(float(kappa_c), t1_b["crossover_kappa_c"], "kappa_c")
    assert abs(float(med_bias) - t1_b["uniform_vs_2Jp1_median_bias_frac"]) < 1e-13

    cauchy_q_u: Dict[str, float] = {}
    levy_q_u: Dict[str, float] = {}
    for p in qs_p:
        pd = Decimal(str(p))
        sp, cp = dec_sin_cos(pi_d * pd / Decimal(2))
        cq = float(sigma_R_sq_u * (sp / cp) ** 2)
        zp = Decimal(2).sqrt() * dec_erfinv_pos(pd, pi_d)
        lq = float(c_levy_u / (zp * zp))
        cauchy_q_u[str(p)] = cq
        levy_q_u[str(p)] = lq
        assert abs(cq - t1_b["cauchy_sq_unit_rho_quantiles"][str(p)]) / cq < 1e-12
        assert abs(lq - t1_b["levy_half_unit_rho_quantiles"][str(p)]) / lq < 1e-12

    # Finite-gr exact R^2/rho^2 median spot check (gr = 1.0 and gr = 3.0? check keys available)
    med_R2_gr1 = solve_R2_median(1.0)
    ref_R2_gr1 = t1_b["exact_R2_over_rho2_medians_vs_gr"]["1.0"]
    assert abs(med_R2_gr1 - ref_R2_gr1) < 2e-4, f"gr=1 med R^2 mismatch: {med_R2_gr1} vs {ref_R2_gr1}"
    # Verify gr=1 dip strictly below both Cauchy^2 and Gaussian asymptotes
    assert med_R2_gr1 < float(sigma_R_sq_u) and med_R2_gr1 < math.pi * (11.0 / 36.0) * 0.67448975**2

    # Finite-M expectation identity check at rho=1000, gamma=1e-3, M=128
    mu_exact_1023 = 2.0 * 1000.0 * (11.0 / 36.0) / 0.0005 * math.atan(128.0 / (1000.0 * 0.001))
    mu_inf_1023 = 2.0 * math.pi * 1000.0 * (11.0 / 36.0) / 0.001
    assert 0.99 < mu_exact_1023 / mu_inf_1023 < 1.0

    # ---------- Theorem 2 ----------
    cdf_half = cr2_tail(0.0)
    assert abs(cdf_half - 0.5) < 1e-10, f"Cauchy-ratio^2 CDF(1) = {cdf_half} != 0.5"
    cr2_q: Dict[str, float] = {}
    for p in qs_p:
        yq = solve_cr2_quantile(p)
        cr2_q[str(p)] = yq
        assert_in_bracket(yq, aux["theorem2"]["cauchy_ratio_sq_brackets_y"][str(p)], f"cr2_q({p})", rel_tol=1e-9)

    c = lit["constants"]
    w_N_exact = c["nu_N_kHz_Zhang2024"] * 1e3 / c["c_cm_s_SI2019"]
    E_N_eV_exact = c["h_eVs_SI2019"] * c["nu_N_kHz_Zhang2024"] * 1e3
    assert abs(w_N_exact - 67393.536109) < 1e-4, f"w_N conversion mismatch: {w_N_exact}"
    assert abs(E_N_eV_exact - 8.355733552) < 1e-7
    delta_true = c["E_n_resonant_cm1_Meier2019"] - w_N_exact
    df25_offset = w_N_exact - c["w_N_quoted_DF2025_cm1"]
    rescale_df = (14.73 / abs(delta_true)) ** 2
    assert abs(delta_true - (-14.926109)) < 1e-4
    assert 0.19 < df25_offset < 0.22
    assert 0.97 < rescale_df < 0.98
    rel_R_from_En_unc = 2.0 * c["E_n_resonant_unc_cm1_Meier2019"] / abs(delta_true)
    assert abs(rel_R_from_En_unc - 0.0254587) < 1e-5

    # Small-u linear scaling consistency in audit_metrics
    su = aux["theorem2"]["small_u_mc_100k"]
    q75_slopes = [su[u]["quantiles_fc"][3] / float(u) for u in ("0.0001", "0.001", "0.01")]
    assert max(q75_slopes) / min(q75_slopes) < 1.05, f"small-u q75/u not linear: {q75_slopes}"

    # ---------- Theorem 3 ----------
    t1p = c["T_half_Th1p_s_Shigekawa2026"]
    t1p_u = c["T_half_Th1p_unc_s_Shigekawa2026"]
    t_caf2 = c["T_half_CaF2_vac_s_DF2026"]
    t_caf2_u = c["T_half_CaF2_vac_unc_s_DF2026"]
    t_th4 = c["T_half_Th3p_s_Yamaguchi2024"]
    t_th4_p = c["T_half_Th3p_plus_s_Yamaguchi2024"]
    t_th4_m = c["T_half_Th3p_minus_s_Yamaguchi2024"]
    lam_1p = math.log(2.0) / t1p
    R_caf2 = t_caf2 / t1p - 1.0
    sR_caf2 = (t_caf2 / t1p) * math.hypot(t_caf2_u / t_caf2, t1p_u / t1p)
    R_th4 = t_th4 / t1p - 1.0
    sR_th4_p = (t_th4 / t1p) * math.hypot(t_th4_p / t_th4, t1p_u / t1p)
    sR_th4_m = (t_th4 / t1p) * math.hypot(t_th4_m / t_th4, t1p_u / t1p)
    R_shig = lam_1p / c["lambda_Th3p_s1_Shigekawa2026"]
    sR_shig = R_shig * math.hypot(c["lambda_Th3p_unc_s1_Shigekawa2026"] / c["lambda_Th3p_s1_Shigekawa2026"], t1p_u / t1p)
    assert abs(R_caf2 - 3781.61) < 0.05 and abs(sR_caf2 - 666.76) < 0.05
    assert abs(R_th4 - 3042.48) < 0.05 and abs(sR_th4_p - 1407.65) < 0.05 and abs(sR_th4_m - 839.93) < 0.05
    assert abs(R_shig - 2954.59) < 0.05 and abs(sR_shig - 1009.55) < 0.05

    # Dzuba & Flambaum (2025) Table 2: all 36 rows
    rows25 = lit["df2025_table2"]["rows"]
    assert len(rows25) == 36
    # Verify exact sR_th4 rounding to 3.04(+1.41,-0.84)e3
    assert round(R_th4 / 1000.0, 2) == 3.04 and round(sR_th4_p / 1000.0, 2) == 1.41 and round(sR_th4_m / 1000.0, 2) == 0.84
    max_sum_rel = 0.0
    for r in rows25:
        psum = sum(r["partial_Jf"])
        rel = abs(psum - r["R_sum"]) / r["R_sum"]
        assert rel < 0.002, f"DF2025 row (J={r['J_n']}, N={r['N']}) sum mismatch: {psum} vs {r['R_sum']}"
        max_sum_rel = max(max_sum_rel, rel)
    rvals = [r["R_sum"] for r in rows25]
    assert min(rvals) == 266.0 and max(rvals) == 131000.0
    assert sum(1 for v in rvals if 3110.0 <= v <= 4450.0) == 0   # CaF2 1-sigma: 0/36
    hits_caf2_2s = {(r["J_n"], r["N"]) for r in rows25 if 2440.0 <= r["R_sum"] <= 5120.0}
    hits_th4_1s = {(r["J_n"], r["N"]) for r in rows25 if 2200.0 <= r["R_sum"] <= 4450.0}
    hits_union = hits_caf2_2s | hits_th4_1s
    assert len(hits_caf2_2s) == 5, f"CaF2 2-sigma hits expected 5, got {hits_caf2_2s}"
    assert len(hits_union) == 6, f"Union hits expected 6, got {hits_union}"

    # Dzuba & Flambaum (2026) Table 1 cross-link
    rows26 = lit["df2026_table1"]["rows"]
    assert len(rows26) == 6
    map25 = {(r["J_n"], r["N"]): r for r in rows25}
    for r in rows26:
        key = (r["J_n"], r["N"])
        assert key in hits_union, f"DF2026 row {key} not in DF2025 selected union"
        ref = map25[key]
        assert r["E_N_cm1"] == ref["E_n_cm1"]
        assert abs(r["R_2025"] - ref["R_sum"]) < 1e-6, f"DF2026 R_2025 mismatch for {key}"

    # ---------- Theorem 4: Meier et al. (2019) 209 levels ----------
    levels = meier["levels"]
    assert len(levels) == 209
    assert sum(1 for lv in levels if lv["origin"] == "Meier2019") == 166
    assert sum(1 for lv in levels if lv["origin"] == "Herrera-Sancho2013") == 43
    for i in range(len(levels) - 1):
        assert levels[i]["energy_cm1"] < levels[i + 1]["energy_cm1"], "Levels not strictly sorted"
    nearest = min(levels, key=lambda lv: abs(lv["energy_cm1"] - w_N_exact))
    assert abs(nearest["energy_cm1"] - 67378.61) < 1e-9, f"Nearest level mismatch: {nearest}"
    second = sorted(levels, key=lambda lv: abs(lv["energy_cm1"] - w_N_exact))[1]
    assert abs(second["energy_cm1"] - 67509.63) < 1e-9

    def r_stats(es: List[float]) -> Tuple[float, float, float]:
        sp = [es[i + 1] - es[i] for i in range(len(es) - 1)]
        rs = [min(sp[i], sp[i + 1]) / max(sp[i], sp[i + 1]) for i in range(len(sp) - 1)]
        return statistics.mean(rs), statistics.pstdev(sp) / statistics.mean(sp), statistics.mean(sp)

    r_all, cv_all, sp_all = r_stats([lv["energy_cm1"] for lv in levels])
    r_new, cv_new, sp_new = r_stats([lv["energy_cm1"] for lv in levels if lv["origin"] == "Meier2019"])
    j32 = [lv["energy_cm1"] for lv in levels if lv["J_label"] == "3/2"]
    assert len(j32) == 48
    r_j32, cv_j32, sp_j32 = r_stats(j32)
    assert abs(r_all - 0.4210) < 0.001
    assert abs(r_new - 0.4341) < 0.001
    assert abs(r_j32 - 0.5321) < 0.001, f"J=3/2 <r> mismatch: {r_j32}"
    assert abs(r_j32 - 0.5307) < 0.005  # matches GOE 0.5307!

    # GOE vs Poisson vs Picket-Fence Palm check
    gp = aux["theorem4_goe_vs_poisson_vs_picket_fence"]["results"]
    for nm in ("poisson", "goe", "picket_fence"):
        assert 0.03 < gp[nm]["P_dmin_le_002"] < 0.05  # universal 2*rho*s = 0.04
    assert gp["goe"]["P_ge2_in_020"] < 0.35 * gp["poisson"]["P_ge2_in_020"]  # level repulsion!
    assert gp["picket_fence"]["P_ge2_in_020"] == 0.0
    assert gp["goe"]["regimes"]["0.0001"]["med_coh"] > 1.25 * gp["poisson"]["regimes"]["0.0001"]["med_coh"]
    npt = aux["theorem4_goe_vs_poisson_vs_picket_fence"]["non_pt_mixture_check"]
    assert abs(npt["obs_med_coh"] / npt["cauchy_sq_pred_med"] - 1.0) < 0.10
    assert npt["naive_second_moment_pi2_Em2"] > 5.0 * npt["obs_med_coh"]

    # ---------- Production Shard Forensic Audit ----------
    assert len(shards) == 4
    expected_errors = [0.0, 0.0001, 0.001, 0.01]
    total_cells = 0
    max_norm_rel = 0.0
    for idx, sh in enumerate(shards):
        assert sh["pc"] == 4904 and sh["task"] == idx and sh["target"] == 1024
        samp = sh["samples"]
        assert set(map(int, samp.keys())) == set(range(1024))
        for j in range(1024):
            rec = samp[str(j)]
            g_exp = 10.0 ** (-7.0 + 4.0 * (j % 32) / 31.0)
            r_exp = 10.0 ** (1.0 + (j // 32) * 2.0 / 31.0)
            assert abs(rec["gamma"] - g_exp) < 1e-18
            assert abs(rec["rho"] - r_exp) < 1e-14
            assert rec["error"] == expected_errors[idx]
            for fld in ("coherent", "incoherent", "fractional_change", "required_normalization"):
                arr = rec[fld]
                assert len(arr) == 6 and all(math.isfinite(x) for x in arr)
                for t in range(5):
                    assert arr[t] <= arr[t + 1], f"Non-monotone quantile shard={idx} j={j} {fld}"
            for t in range(5):
                prod = rec["coherent"][t] * rec["required_normalization"][4 - t]
                assert prod >= 2899.0 * (1.0 - 1e-12), f"coh*norm < 2899 at shard={idx} j={j} t={t}: {prod}"
                rel = abs(prod - 2899.0) / 2899.0
                max_norm_rel = max(max_norm_rel, rel)
            total_cells += 1
    assert total_cells == 4096

    # Check Shard 0 small-gr medians against exact Cauchy^2 and Levy-1/2 (15% MC tolerance for N=2048)
    s0 = shards[0]["samples"]
    c50_unit = cauchy_q_u["0.5"]
    l50_unit = levy_q_u["0.5"]
    # Average median ratio across all rho with gamma=1e-7 (32 points, j=0,32,...,992)
    coh_ratios = [s0[str(32 * ir)]["coherent"][2] / (c50_unit * s0[str(32 * ir)]["rho"] ** 2) for ir in range(32)]
    inc_ratios = [s0[str(32 * ir)]["incoherent"][2] / (l50_unit * s0[str(32 * ir)]["rho"] ** 2) for ir in range(32)]
    mean_coh_r = statistics.mean(coh_ratios)
    mean_inc_r = statistics.mean(inc_ratios)
    assert abs(mean_coh_r - 1.0) < 0.03, f"Shard 0 Cauchy^2 median bias: {mean_coh_r}"
    assert abs(mean_inc_r - 1.0) < 0.03, f"Shard 0 Levy-1/2 median bias: {mean_inc_r}"

    # Check Shard 3 j=992 (rho=1000, err=0.01, u=10) vs exact Cauchy-ratio^2 quantiles (order-of-mag for N=2048)
    fc_992 = shards[3]["samples"]["992"]["fractional_change"]
    assert abs(fc_992[0] - (cr2_q["0.05"] - 1.0)) < 0.01
    assert abs(fc_992[1] - (cr2_q["0.25"] - 1.0)) < 0.05
    assert 0.5 < fc_992[3] / (cr2_q["0.75"] - 1.0) < 1.5
    assert 0.5 < fc_992[4] / (cr2_q["0.95"] - 1.0) < 1.5
    assert 0.5 < fc_992[5] / (cr2_q["0.99"] - 1.0) < 1.5

    # Check exact u=rho*err scaling collapse between Shard 2 (rho=1000, err=1e-3, u=1) and Shard 3 (rho=92.84, err=1e-2, u=0.928)
    s2_992 = shards[2]["samples"]["992"]["fractional_change"]
    s3_488 = shards[3]["samples"]["488"]["fractional_change"]
    assert 0.6 < s2_992[3] / s3_488[3] < 1.6 and 0.6 < s2_992[4] / s3_488[4] < 1.6

    return {
        "status": "PASS",
        "pc": "PC-4904",
        "claim": "partial result",
        "total_shard_cells": total_cells,
        "total_realizations": total_cells * 2048,
        "max_norm_rel_err": round(max_norm_rel, 16),
        "theorem1": {
            "sigma_R_over_rho": round(float(sigma_R_u), 12),
            "sigma_R_sq_over_rho_sq": round(float(sigma_R_sq_u), 12),
            "c_levy_over_rho_sq": round(float(c_levy_u), 12),
            "med_inc_over_med_coh": round(float(levy_ratio), 12),
            "kappa_c": round(float(kappa_c), 12),
            "uniform_vs_2Jp1_mean_bias_pct": round(float(e_inv_u / e_inv_w - 1) * 100.0, 6),
            "uniform_vs_2Jp1_med_bias_pct": round(float(med_bias) * 100.0, 6),
            "exact_R2_med_gr1": round(med_R2_gr1, 6),
            "shard0_mean_coh_over_cauchy2": round(mean_coh_r, 6),
            "shard0_mean_inc_over_levy": round(mean_inc_r, 6),
        },
        "theorem2": {
            "w_N_exact_cm1": round(w_N_exact, 6),
            "delta_exact_cm1": round(delta_true, 6),
            "df2025_offset_cm1": round(df25_offset, 6),
            "R_rescale_factor": round(rescale_df, 6),
            "cr2_fc_quantiles": {k: round(v - 1.0, 6) for k, v in cr2_q.items()},
        },
        "theorem3": {
            "R_caf2": round(R_caf2, 2),
            "R_caf2_unc": round(sR_caf2, 2),
            "R_th4": round(R_th4, 2),
            "R_shig": round(R_shig, 2),
            "df2025_max_partial_sum_rel_err": round(max_sum_rel, 6),
            "df2025_hits_caf2_1s": 0,
            "df2025_hits_caf2_2s": len(hits_caf2_2s),
            "df2025_hits_union": len(hits_union),
        },
        "theorem4": {
            "meier2019_total": len(levels),
            "r_all_209": round(r_all, 6),
            "r_new_166": round(r_new, 6),
            "r_j32_48": round(r_j32, 6),
            "cv_j32_48": round(cv_j32, 6),
            "goe_over_poisson_med_coh_gr1e4": round(
                gp["goe"]["regimes"]["0.0001"]["med_coh"] / gp["poisson"]["regimes"]["0.0001"]["med_coh"], 4
            ),
            "poisson_over_goe_P_ge2_020": round(
                gp["poisson"]["P_ge2_in_020"] / gp["goe"]["P_ge2_in_020"], 4
            ),
        },
    }


def run_tamper_tests(lit: dict, meier: dict, aux: dict, shards: List[dict]) -> int:
    def expect_fail(name: str, fn) -> None:
        try:
            fn()
        except AssertionError:
            return
        raise RuntimeError(f"Tamper test FAILED to detect corruption: {name}")

    # 1. Tamper Theorem 1 mean bias bracket
    def t1() -> None:
        a = copy.deepcopy(aux)
        a["theorem1_brackets"]["uniform_vs_2Jp1_mean_bias_frac"] += 0.01
        verify_all(lit, meier, a, shards)

    # 2. Tamper Theorem 1 sigma_R/rho bracket
    def t2() -> None:
        a = copy.deepcopy(aux)
        a["theorem1_brackets"]["sigma_R_over_rho_uniform"][1] += 1e-4
        a["theorem1_brackets"]["sigma_R_over_rho_uniform"][2] += 1e-4
        verify_all(lit, meier, a, shards)

    # 3. Tamper Theorem 2 Cauchy-ratio^2 quantile bracket
    def t3() -> None:
        a = copy.deepcopy(aux)
        a["theorem2"]["cauchy_ratio_sq_brackets_y"]["0.95"][1] *= 1.05
        a["theorem2"]["cauchy_ratio_sq_brackets_y"]["0.95"][2] *= 1.05
        verify_all(lit, meier, a, shards)

    # 4. Tamper Theorem 2 nuclear frequency constant
    def t4() -> None:
        l = copy.deepcopy(lit)
        l["constants"]["nu_N_kHz_Zhang2024"] += 5e7
        verify_all(l, meier, aux, shards)

    # 5. Tamper Theorem 3 DF2025 Table 2 partial sum
    def t5() -> None:
        l = copy.deepcopy(lit)
        l["df2025_table2"]["rows"][5]["R_sum"] += 50.0
        verify_all(l, meier, aux, shards)

    # 6. Tamper Theorem 3 DF2026 Table 1 cross-link
    def t6() -> None:
        l = copy.deepcopy(lit)
        l["df2026_table1"]["rows"][0]["R_2025"] += 1.0
        verify_all(l, meier, aux, shards)

    # 7. Tamper Theorem 4 Meier 2019 resonant level 67378.61
    def t7() -> None:
        m = copy.deepcopy(meier)
        for lv in m["levels"]:
            if abs(lv["energy_cm1"] - 67378.61) < 1e-6:
                lv["energy_cm1"] = 67380.61
        verify_all(lit, m, aux, shards)

    # 8. Tamper Shard 0 required_normalization * coherent >= 2899 Jensen identity
    def t8() -> None:
        s = copy.deepcopy(shards)
        s[0]["samples"]["0"]["required_normalization"][2] *= 0.90
        verify_all(lit, meier, aux, s)

    # 9. Tamper Shard 2 quantile monotonicity
    def t9() -> None:
        s = copy.deepcopy(shards)
        arr = s[2]["samples"]["100"]["coherent"]
        arr[2], arr[3] = arr[3], arr[2]
        verify_all(lit, meier, aux, s)

    tests = [
        ("mean_bias_frac", t1),
        ("sigma_R_bracket", t2),
        ("cr2_quantile_bracket", t3),
        ("nu_N_constant", t4),
        ("df2025_table2_sum", t5),
        ("df2026_table1_crosslink", t6),
        ("meier2019_67378_level", t7),
        ("shard_coh_norm_2899", t8),
        ("shard_quantile_monotonicity", t9),
    ]
    for name, fn in tests:
        expect_fail(name, fn)
    return len(tests)


def main() -> None:
    lit = json.load(open(os.path.join(DATA, "literature_tables.json"), "r", encoding="utf-8"))
    meier = json.load(open(os.path.join(DATA, "meier2019_th2_levels.json"), "r", encoding="utf-8"))
    aux = json.load(open(os.path.join(DATA, "audit_metrics.json"), "r", encoding="utf-8"))
    shards = []
    gz_digests = {}
    for i in range(4):
        fn = f"results_{i}.json.gz"
        raw_gz = open(os.path.join(DATA, fn), "rb").read()
        gz_digests[fn] = hashlib.sha256(raw_gz).hexdigest()[:16]
        shards.append(json.loads(gzip.decompress(raw_gz).decode("utf-8")))

    summary = verify_all(lit, meier, aux, shards)
    n_tamper = run_tamper_tests(lit, meier, aux, shards)
    summary["tamper_tests"] = f"{n_tamper}/{n_tamper} caught"
    summary["shard_gz_sha256_prefix16"] = gz_digests
    print(json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
