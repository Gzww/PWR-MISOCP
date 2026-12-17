#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""One-click mathematical and numerical verification suite for peer reviewers.

Runs in < 3 seconds using only standard scientific Python (numpy, scipy, pandas),
requiring zero commercial MIP solver licenses.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import expm
from scipy.optimize import minimize_scalar

from core.analytical_envelopes import (
    delayed_ramp_supremum,
    lemma1_min_fault_gap,
    lemma1_min_recharge_power,
    simulate_debt_recursion,
    theorem1_pmax_closed_form,
    water_hammer_perspective_upper_bound,
    yang_secondary_minimum,
)

ROOT = Path(__file__).resolve().parent


def verify_lemma1() -> None:
    rng = np.random.default_rng(20261217)
    max_err = 0.0
    for n_bursts in (2, 3, 5, 10):
        for _ in range(50):
            cap = float(rng.uniform(400.0, 1600.0))
            imp = float(rng.uniform(0.35 * cap, 0.98 * cap))
            gap = float(rng.uniform(45.0, 120.0))
            dead = 30.0
            a_win = gap - dead
            b_win = 270.0
            k_loss = 1.10
            p_closed = lemma1_min_recharge_power(imp, cap, n_bursts, a_win, b_win, k_loss)
            # Bisection on exact max-clipped recursion Eq. (13)
            lo, hi = 0.0, 5.0 * p_closed + 10.0
            for _ in range(70):
                mid = 0.5 * (lo + hi)
                debts, res = simulate_debt_recursion([imp] * n_bursts, [a_win] * (n_bursts - 1), b_win, mid, k_loss)
                if max(debts) <= cap + 1e-12 and res <= 1e-12:
                    hi = mid
                else:
                    lo = mid
            max_err = max(max_err, abs(hi - p_closed))
            g_min = lemma1_min_fault_gap(imp, cap, p_closed + 2.0, n_bursts, dead, b_win, k_loss)
            debts_g, res_g = simulate_debt_recursion(
                [imp] * n_bursts, [g_min - dead] * (n_bursts - 1), b_win, p_closed + 2.0, k_loss
            )
            assert max(debts_g) <= cap + 1e-9 and res_g <= 1e-9
    assert max_err < 1e-10, f'Lemma 1 mismatch: {max_err}'
    print(f'[PASS] Lemma 1 (Eqs. 13-15): 200 multi-burst cases verified (max error = {max_err:.2e} MW).')


def verify_section3_2_and_literature() -> None:
    # 1. Exact delay-shift identity Eq. (17)
    services_0 = [(45.0, 0.0, 1.0), (410.0, 0.0, 6.0), (120.0, 0.0, 10.0)]
    u = 0.30
    d_mw = 360.0
    _, phi_0 = delayed_ramp_supremum(d_mw, services_0)
    _, phi_u = delayed_ramp_supremum(d_mw, [(r, u, t) for r, _, t in services_0])
    shift_err = abs(phi_u - (phi_0 + d_mw * u))
    assert shift_err < 1e-12

    # 2. Badesa et al., IEEE TPWRS 2020, 4-service benchmark point & Fenchel Dual Rotated-SOC Eq. (16)
    badesa_services = [(200.0, 0.0, 3.0), (980.0, 0.0, 10.0), (500.0, 0.5, 5.0), (600.0, 1.0, 8.0)]
    t_star, e_def = delayed_ramp_supremum(1800.0, badesa_services)
    nadir_hz = e_def * 50.0 / (2.0 * 180000.0)
    # Active interval [5.5, 9.0] s: services 1 & 3 saturated (200+500=700 MW), services 2 & 4 ramping
    slope = 980.0 / 10.0 + 600.0 / 8.0
    need = 1800.0 - (200.0 + 500.0) + 600.0 * 1.0 / 8.0
    t_ref = need / slope
    e_ref = (
        need ** 2 / (2.0 * slope)
        + 200.0 * (0.0 + 3.0 / 2.0)
        + 500.0 * (0.5 + 5.0 / 2.0)
        - 600.0 * (1.0 ** 2) / (2.0 * 8.0)
    )
    # Verify Fenchel dual rotated-SOC Eq. (16) optimal allocation x_s = min(r_s, max(0, r_s*(t_star - d_s)/T_s))
    x_opt = [min(r, max(0.0, r * (t_star - d) / t)) for r, d, t in badesa_services]
    y_opt = [(x * x / r) for x, (r, _, _) in zip(x_opt, badesa_services)]
    soc_dual_val = sum(d * x + 0.5 * t * y for (_, d, t), x, y in zip(badesa_services, x_opt, y_opt))
    badesa_err = max(abs(nadir_hz - e_ref * 50.0 / 360000.0), abs(soc_dual_val - e_def))
    assert abs(t_star - t_ref) < 1e-12 and abs(sum(x_opt) - 1800.0) < 1e-11 and badesa_err < 1e-11

    # 3. Yang et al., Energies 2025, 2nd-order secondary-dip analytical branches vs matrix exponential
    yang_point_err = 0.0
    for j, d_coef, g_coef in [(13.94, 11.46, 12.36), (19.91, 17.19, 18.54), (12.6, 17.93, -3.1)]:
        tau = 5.0
        val_closed, t_closed = yang_secondary_minimum(j, d_coef, g_coef, tau, 30.0)
        m_mat = np.array([[-d_coef / j, -1.0 / j, -1.0 / j], [g_coef / tau, -1.0 / tau, 0.0], [0.0, 0.0, 0.0]])
        f_expm = lambda s: float(expm(m_mat * s)[0, 2])
        yang_point_err = max(yang_point_err, abs(val_closed - f_expm(t_closed)))
        opt = minimize_scalar(f_expm, method='bounded', bounds=(max(0.0, t_closed - 1.0), min(30.0, t_closed + 1.0)))
        assert abs(val_closed - opt.fun) < 1e-9
    assert yang_point_err < 3e-15
    print(f'[PASS] Section 3.2 (Eqs. 16-17): delay-shift err = {shift_err:.2e}; Badesa err = {badesa_err:.2e}; Yang err = {yang_point_err:.2e}.')


def verify_theorem1_and_perspective_cone() -> None:
    d_mw, r1, t1, r2, t2, u, tw = 360.0, 40.0, 1.0, 420.0, 6.0, 0.30, 3.0
    a0 = 2.0 * 10500.0 * 0.50 / 50.0 - 100.0
    max_p_err = 0.0
    max_dp_err = 0.0
    for imp in (760.0, 820.0, 900.0, 1020.0):
        p_closed, dp_closed, _ = theorem1_pmax_closed_form(imp, a0, d_mw, r1, t1, r2, t2, u, tw)
        lo, hi = 0.0, r1 + r2 - d_mw
        if delayed_ramp_supremum(d_mw + hi, [(r1, u, t1), (r2, u, t2)])[1] <= a0 + imp + tw * hi:
            p_num = hi
        else:
            for _ in range(75):
                mid = 0.5 * (lo + hi)
                if delayed_ramp_supremum(d_mw + mid, [(r1, u, t1), (r2, u, t2)])[1] <= a0 + imp + tw * mid:
                    lo = mid
                else:
                    hi = mid
            p_num = lo
        max_p_err = max(max_p_err, abs(p_closed - p_num))
        if p_closed < r1 + r2 - d_mw - 1e-4:
            xi2_star, _ = delayed_ramp_supremum(d_mw + p_closed, [(r1, u, t1), (r2, u, t2)])
            max_dp_err = max(max_dp_err, abs(dp_closed - 1.0 / (xi2_star - tw)))
    assert max_p_err < 1e-11 and max_dp_err < 1e-12

    # Eq. (22) water-hammer perspective cone zero gap on nominal ray Q = beta * R
    beta = 0.78 / 12.0
    r_val, n_on = 54.0, 4
    q_ray = beta * r_val
    omega_ray = water_hammer_perspective_upper_bound(r_val, q_ray, n_on, beta)
    ray_gap = abs(omega_ray - (r_val * q_ray) / n_on)
    omega_off = water_hammer_perspective_upper_bound(r_val, 1.25 * q_ray, n_on, beta)
    assert ray_gap < 1e-14 and omega_off >= (r_val * 1.25 * q_ray) / n_on
    print(f'[PASS] Theorem 1 & Eq. (22): p_max err = {max_p_err:.2e}, dp/dI err = {max_dp_err:.2e}, ray gap = {ray_gap:.2e}.')


def verify_tables_and_waveforms() -> None:
    cfg = json.loads((ROOT / 'config' / 'testbed_params.json').read_text(encoding='utf-8'))
    assert cfg['frequency_and_strength_limits']['df_max_uf_hz'] == 0.50

    t1 = pd.read_csv(ROOT / 'data' / 'tables' / 'table1_four_day_benchmark.csv')
    pwr1 = t1[t1['model_id'] == 'PWR-MISOCP'].iloc[0]
    assert pwr1['screening_total_viol_pct'] == 0.0 and pwr1['midday_73bus_dae_pass'] == '8/8'

    t3 = pd.read_csv(ROOT / 'data' / 'tables' / 'table3_global_boundary_sweep.csv')
    sp = t3[t3['case'] == 'spring_18_20']
    c_pa_600 = float(sp[(sp['dp_uf_mw'] == 600.0) & (sp['method'] == 'PWR-MISOCP')]['total_cost_usd'].iloc[0])
    c_fx_600 = float(sp[(sp['dp_uf_mw'] == 600.0) & (sp['method'] == 'Fixed-Exit')]['total_cost_usd'].iloc[0])
    cliff_pct = 100.0 * (c_fx_600 - c_pa_600) / c_pa_600
    excl_pts = sp[(sp['dp_uf_mw'].isin([615.0, 630.0, 640.0])) & (sp['method'] == 'PWR-MISOCP')]
    fx_infeas = sp[(sp['dp_uf_mw'].isin([615.0, 630.0, 640.0])) & (sp['method'] == 'Fixed-Exit')]
    assert abs(cliff_pct - 45.32) < 0.05
    assert bool(excl_pts['solver_feasible'].all()) and (not bool(fx_infeas['solver_feasible'].any()))

    f6 = pd.read_csv(ROOT / 'data' / 'dae_waveforms' / 'fig6_summer_0601_of_450mw_coi.csv')
    f10 = pd.read_csv(ROOT / 'data' / 'dae_waveforms' / 'fig10_spring_0310_uf_600_640mw_coi.csv')
    max_of_no_screen = float(f6['no_early_of_screen_hz'].max())
    max_of_pwr = float(f6['locked_450mw_pwr_misocp_hz'].max())
    min_uf_640 = float(f10['pwr_misocp_640mw_frontier_hz'].min())
    assert max_of_no_screen > 0.75 and max_of_pwr <= 0.50 and min_uf_640 >= -0.50
    print(
        f'[PASS] Tables 1-3 & 73-Bus 90-s Waveforms: 600-MW cost cliff = +{cliff_pct:.2f}%, '
        f'+40-MW exclusive frontier [615, 640] MW verified, max OF = +{max_of_pwr:.3f} Hz, '
        f'640-MW UF nadir = {min_uf_640:.4f} Hz (all within +-0.50 Hz).'
    )


def main() -> None:
    print('=== PWR-MISOCP Peer-Review Verification Suite ===')
    verify_lemma1()
    verify_section3_2_and_literature()
    verify_theorem1_and_perspective_cone()
    verify_tables_and_waveforms()
    print('=== ALL PEER-REVIEW CHECKS PASSED ===')


if __name__ == '__main__':
    main()
