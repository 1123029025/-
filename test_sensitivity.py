#!/usr/bin/env python3
"""轻量自检：解析公式对称性与 Rs-only 仿真一致性。"""

from __future__ import annotations

import numpy as np

from flux_observers import VoltageModelObserver, vm_flux_error_rs_only
from pmsm_model import PmsmParams, steady_state_current_voltage


def test_rs_only_odd_symmetry() -> None:
    """Δψ(ΔR) 应对 ΔR 呈奇对称。"""
    e_pos = vm_flux_error_rs_only(0.05, 0.0, 8.0, 120.0, 8.0)
    e_neg = vm_flux_error_rs_only(-0.05, 0.0, 8.0, 120.0, 8.0)
    assert abs(e_pos + e_neg) < 1e-12


def test_sensitivity_decreases_with_speed() -> None:
    e_low = abs(vm_flux_error_rs_only(0.05, 0.0, 8.0, 50.0, 8.0))
    e_high = abs(vm_flux_error_rs_only(0.05, 0.0, 8.0, 500.0, 8.0))
    assert e_low > 5.0 * e_high


def test_sim_matches_analytical_rs_only() -> None:
    params = PmsmParams(Rs=0.5, Ls=8e-3, psi_f=0.12, p=4)
    omega_e = 100.0
    omega_c = 8.0
    dt = 1.0 / 20_000.0
    t = np.arange(0.0, 0.35, dt)
    theta = (omega_e * t) % (2.0 * np.pi)
    ia, ib, ua, ub, pa, pb = steady_state_current_voltage(params, omega_e, 0.0, 8.0, theta)

    def run(rs_hat: float) -> tuple[np.ndarray, np.ndarray]:
        vm = VoltageModelObserver(rs_hat, omega_c)
        vm.reset(pa[0], pb[0])
        ea = np.zeros_like(t)
        eb = np.zeros_like(t)
        for k in range(len(t)):
            s = vm.step(ua[k], ub[k], ia[k], ib[k], dt)
            ea[k], eb[k] = s.psi_alpha, s.psi_beta
        return ea, eb

    dRs = 0.1 * params.Rs
    ea1, eb1 = run(params.Rs + dRs)
    ea0, eb0 = run(params.Rs)
    i0 = len(t) // 2
    sim = float(np.sqrt(np.mean((ea1[i0:] - ea0[i0:]) ** 2 + (eb1[i0:] - eb0[i0:]) ** 2)))
    ana = abs(vm_flux_error_rs_only(dRs, 0.0, 8.0, omega_e, omega_c))
    rel = abs(sim - ana) / ana
    assert rel < 0.02, f"rel diff {rel*100:.2f}% too large"


if __name__ == "__main__":
    test_rs_only_odd_symmetry()
    test_sensitivity_decreases_with_speed()
    test_sim_matches_analytical_rs_only()
    print("All tests passed.")
