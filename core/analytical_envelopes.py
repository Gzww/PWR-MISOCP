"""Closed-form analytical envelopes for peer-review verification of Section 3:
- Lemma 1 (Eqs. 13-15): Consecutive-contingency buffer debt recursion & 3-line affine projection;
- Section 3.2 (Eqs. 16-17): Fenchel dual multi-rate delayed-ramp peak deficit & delay shift;
- Theorem 1 (Eqs. 18-21): Concave Stage-II withdrawal ceiling & fixed-exit self-pinching;
- Section 3.4 (Eq. 22): Optimal-ray 3D perspective cone for integer-hydro water-hammer energy.
"""
from __future__ import annotations

import math
from typing import Sequence


def simulate_debt_recursion(
    impulses: Sequence[float],
    net_windows: Sequence[float],
    terminal_window_b: float,
    p_rec: float,
    loss_factor_k: float = 1.10,
) -> tuple[list[float], float]:
    """Exact nonlinear recursion Eq. (13): returns (post-burst debts [E_1..E_N], residual after window b)."""
    if not impulses:
        return [], 0.0
    debts = [float(impulses[0])]
    for m in range(1, len(impulses)):
        e_next = max(debts[-1] - (net_windows[m - 1] / loss_factor_k) * p_rec, 0.0) + float(impulses[m])
        debts.append(e_next)
    residual = max(debts[-1] - (terminal_window_b / loss_factor_k) * p_rec, 0.0)
    return debts, residual


def lemma1_min_recharge_power(
    impulse_mws: float,
    capacity_mws: float,
    n_bursts: int,
    net_window_a_s: float,
    terminal_window_b_s: float,
    loss_factor_k: float = 1.10,
) -> float:
    """Closed-form dimension-free 3-line affine lower bound Eq. (14) for N >= 2 equal bursts."""
    if n_bursts == 1:
        return loss_factor_k * impulse_mws / terminal_window_b_s
    f1 = impulse_mws / terminal_window_b_s
    f2 = (n_bursts * impulse_mws - capacity_mws) / ((n_bursts - 1) * net_window_a_s)
    f3 = (n_bursts * impulse_mws) / ((n_bursts - 1) * net_window_a_s + terminal_window_b_s)
    return loss_factor_k * max(f1, f2, f3)


def lemma1_min_fault_gap(
    impulse_mws: float,
    capacity_mws: float,
    p_rec_mw: float,
    n_bursts: int,
    deadtime_d_s: float,
    terminal_window_b_s: float,
    loss_factor_k: float = 1.10,
) -> float:
    """Closed-form minimum survivable inter-fault interval Eq. (15)."""
    t_cap = loss_factor_k * (n_bursts * impulse_mws - capacity_mws) / p_rec_mw
    t_clr = loss_factor_k * n_bursts * impulse_mws / p_rec_mw - terminal_window_b_s
    return deadtime_d_s + max(0.0, t_cap, t_clr) / (n_bursts - 1)


def delayed_ramp_supremum(
    disturbance_mw: float,
    services: Sequence[tuple[float, float, float]],
) -> tuple[float, float]:
    """Exact supremum Phi(D) = sup_{xi>0}[D*xi - sum_s r_s G_s(xi - d_s)] and maximizer xi*."""
    if disturbance_mw <= 0.0:
        return 0.0, 0.0
    total_cap = sum(r for r, _, _ in services)
    if total_cap + 1e-12 < disturbance_mw:
        return math.inf, math.inf
    knots = sorted({0.0, *(pt for _, d, t in services for pt in (d, d + t))})
    for left, right in zip(knots, knots[1:]):
        saturated = [s for s in services if s[1] + s[2] <= left + 1e-12]
        ramping = [s for s in services if s[1] <= left + 1e-12 and left < s[1] + s[2] - 1e-12]
        slope = sum(r / t for r, _, t in ramping)
        if slope <= 0.0:
            continue
        rem = disturbance_mw - sum(r for r, _, _ in saturated) + sum(r * d / t for r, d, t in ramping)
        xi_star = rem / slope
        if left - 1e-9 <= xi_star <= right + 1e-9:
            xi_clamped = min(max(xi_star, left), right)
            deficit = xi_clamped * disturbance_mw
            for r, d, t in services:
                u = max(0.0, xi_clamped - d)
                g_val = (0.5 * u * u / t) if u <= t else (0.5 * t + (u - t))
                deficit -= r * g_val
            return xi_clamped, deficit
    raise RuntimeError('Failed to bracket supremum interval.')


def theorem1_pmax_closed_form(
    impulse_mws: float,
    a0_budget_mws: float,
    d_mw: float,
    r1_mw: float,
    t1_s: float,
    r2_mw: float,
    t2_s: float,
    delay_u_s: float,
    t_wash_s: float,
) -> tuple[float, float, float]:
    """Closed-form Stage-II concave withdrawal ceiling p_max(I) and derivative dp_max/dI (Eqs. 18 & 20)."""
    phi_d = d_mw * delay_u_s + 0.5 * r1_mw * t1_s + (t2_s / (2.0 * r2_mw)) * (d_mw - r1_mw) ** 2
    eta = (t2_s / r2_mw) * (d_mw - r1_mw) + delay_u_s - t_wash_s
    g0 = (r2_mw * eta) / t2_s
    a_i = a0_budget_mws + impulse_mws
    if a_i < phi_d - 1e-12:
        return -math.inf, math.nan, phi_d
    rad = max(0.0, g0 * g0 + (2.0 * r2_mw / t2_s) * max(0.0, a_i - phi_d))
    p_unclamped = math.sqrt(rad) - g0
    cap_rem = r1_mw + r2_mw - d_mw
    p_max = min(cap_rem, p_unclamped)
    dp_di = 0.0 if p_unclamped >= cap_rem else 1.0 / math.sqrt(eta * eta + (2.0 * t2_s / r2_mw) * max(0.0, a_i - phi_d))
    return p_max, dp_di, phi_d


def yang_secondary_minimum(
    j: float, d_coef: float, g_coef: float, tau: float, window_s: float = 30.0
) -> tuple[float, float]:
    """Exact analytical real branches (delta > 0 and delta < 0) of 2nd-order secondary response."""
    sigma = (j + d_coef * tau) / (2.0 * j * tau)
    delta = ((d_coef * tau - j) ** 2 - 4.0 * j * tau * g_coef) / (2.0 * j * tau) ** 2
    eq = -1.0 / (d_coef + g_coef)
    a_c = -eq
    b_c = ((j - d_coef * tau - 2.0 * tau * g_coef) / (d_coef + g_coef)) / (2.0 * j * tau)
    u_c = b_c - sigma * a_c
    v_c = a_c * delta - sigma * b_c
    cand_t = [0.0, window_s]
    w = math.sqrt(abs(delta))
    if delta > 0.0:
        resp = lambda t: eq + 0.5 * ((a_c + b_c / w) * math.exp((w - sigma) * t) + (a_c - b_c / w) * math.exp((-w - sigma) * t))
        if v_c != 0.0 and abs(u_c * w) < abs(v_c):
            cand_t.append(math.atanh(-u_c * w / v_c) / w)
    else:
        resp = lambda t: eq + math.exp(-sigma * t) * (a_c * math.cos(w * t) + b_c * math.sin(w * t) / w)
        ang = math.atan2(-u_c * w, v_c) % math.pi
        cand_t.extend([ang / w, (ang + math.pi) / w])
    return min((resp(t), t) for t in cand_t if 0.0 <= t <= window_s)


def water_hammer_perspective_upper_bound(
    r_pfr_mw: float,
    q_tot_pu: float,
    n_online: int,
    beta_ray: float,
) -> float:
    """Optimal-ray 3D rotated-SOC upper bound omega >= R * Q / n (Eq. 22)."""
    if n_online <= 0:
        if abs(r_pfr_mw) > 1e-12 or abs(q_tot_pu) > 1e-12:
            return math.inf
        return 0.0
    lhs = math.sqrt(beta_ray) * r_pfr_mw + q_tot_pu / math.sqrt(beta_ray)
    return (lhs * lhs) / (4.0 * n_online)
