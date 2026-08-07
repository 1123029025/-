#!/usr/bin/env python3
"""
永磁同步电机磁链观测器 — 定子电阻敏感性分析

输出：
  1) 解析灵敏度曲线 |Δψ_Rs|/ψ vs 转速、ΔRs
  2) 时域仿真：VM / CM / Hybrid 在 Rs 失配下的磁链误差
  3) 转子/磁链角度误差对比
  4) 二维热图：相对误差随 (转速, ΔRs%) 变化
  5) 解析 vs 仿真交叉验证（仅 Rs 失配分量）

运行：
  python3 rs_sensitivity_analysis.py
"""

from __future__ import annotations

import os
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from flux_observers import (
    CurrentModelObserver,
    HybridGopinathObserver,
    VoltageModelObserver,
    angle_error_rad,
    vm_flux_error_rs_only,
    vm_flux_error_vs_true,
    vm_relative_sensitivity,
)
from pmsm_model import PmsmParams, steady_state_current_voltage

# ---------------------------------------------------------------------------
# 全局设置
# ---------------------------------------------------------------------------
plt.rcParams.update(
    {
        "font.sans-serif": ["DejaVu Sans", "Arial", "SimHei", "Noto Sans CJK SC"],
        "axes.unicode_minus": False,
        "figure.dpi": 140,
        "savefig.dpi": 160,
        "axes.grid": True,
        "grid.alpha": 0.3,
    }
)

OUT_DIR = Path(os.environ.get("ARTIFACT_DIR", "/opt/cursor/artifacts"))
OUT_DIR.mkdir(parents=True, exist_ok=True)
FIG_DIR = Path("figures")
FIG_DIR.mkdir(parents=True, exist_ok=True)

PARAMS = PmsmParams(Rs=0.50, Ls=8.0e-3, psi_f=0.12, p=4)
ID_REF = 0.0
IQ_REF = 8.0          # [A]
OMEGA_C = 8.0         # [rad/s] 低通截止（替代积分）
OMEGA_T = 100.0       # [rad/s] 混合观测器切换点
FS = 20_000.0         # 采样频率 [Hz]
T_SIM = 0.40          # 单次仿真时长 [s]


def savefig(fig: plt.Figure, name: str) -> Path:
    """同时保存到仓库 figures/ 与 artifacts。"""
    p1 = FIG_DIR / name
    p2 = OUT_DIR / name
    fig.savefig(p1, bbox_inches="tight")
    fig.savefig(p2, bbox_inches="tight")
    print(f"[saved] {p1}  |  {p2}")
    return p1


def psi_base() -> float:
    """归一化基准：稳态定子磁链幅值。"""
    return float(np.hypot(PARAMS.Ls * ID_REF + PARAMS.psi_f, PARAMS.Ls * IQ_REF))


# ===========================================================================
# 1. 解析灵敏度
# ===========================================================================

def analyze_analytical() -> dict:
    """基于稳态相量模型的解析灵敏度（仅 Rs 失配分量）。"""
    Is = abs(complex(ID_REF, IQ_REF))
    psi_nom = PARAMS.psi_f
    psi_s = psi_base()

    omega_e = np.linspace(20.0, 800.0, 400)
    delta_ratios = [0.05, 0.10, 0.20]

    # --- 1a: |Δψ_Rs|/ψ_f vs 电角速度 ---
    fig, ax = plt.subplots(figsize=(8.5, 5.0))
    for dr in delta_ratios:
        dRs = dr * PARAMS.Rs
        err = np.array(
            [
                abs(vm_flux_error_rs_only(dRs, ID_REF, IQ_REF, w, OMEGA_C))
                for w in omega_e
            ]
        )
        ax.plot(omega_e, 100.0 * err / psi_nom, label=rf"$\Delta R_s/R_s$ = {dr*100:.0f}%")

    err0 = np.array(
        [abs(vm_flux_error_rs_only(0.10 * PARAMS.Rs, ID_REF, IQ_REF, w, 0.0)) for w in omega_e]
    )
    ax.plot(omega_e, 100.0 * err0 / psi_nom, "k--", lw=1.2, label=r"pure int., $\Delta R_s=10\%$")

    ax.set_xlabel(r"Electrical speed $\omega_e$ [rad/s]")
    ax.set_ylabel(r"Rs-induced relative error $|\Delta\psi_{R_s}|/\psi_f$ [%]")
    ax.set_title("Voltage-Model: Analytical Stator-Resistance Sensitivity")
    ax.legend()
    savefig(fig, "01_analytical_error_vs_speed.png")
    plt.close(fig)

    # --- 1b: 灵敏度函数 ---
    S = np.array([vm_relative_sensitivity(Is, w, psi_nom, OMEGA_C) for w in omega_e])
    S0 = np.array([vm_relative_sensitivity(Is, w, psi_nom, 0.0) for w in omega_e])
    fig, ax = plt.subplots(figsize=(8.5, 5.0))
    ax.semilogy(omega_e, S, "b-", lw=2.0, label=rf"$\omega_c$ = {OMEGA_C:.0f} rad/s")
    ax.semilogy(omega_e, S0, "k--", lw=1.2, label=r"$\omega_c$ = 0 (pure integrator)")
    ax.set_xlabel(r"Electrical speed $\omega_e$ [rad/s]")
    ax.set_ylabel(r"Sensitivity $S=|\partial\psi/\partial R_s|/\psi_f$ [1/$\Omega$]")
    ax.set_title("Flux Sensitivity Function w.r.t. Stator Resistance")
    ax.legend()
    savefig(fig, "02_sensitivity_function.png")
    plt.close(fig)

    # --- 1c: 热图 ---
    rpm = np.linspace(100.0, 3000.0, 80)
    drs_pct = np.linspace(-30.0, 30.0, 81)
    RPM, DRS = np.meshgrid(rpm, drs_pct)
    omega_mesh = RPM * (2.0 * np.pi / 60.0) * PARAMS.p
    err_map = np.zeros_like(RPM)
    for i in range(DRS.shape[0]):
        for j in range(DRS.shape[1]):
            dRs = (DRS[i, j] / 100.0) * PARAMS.Rs
            err_map[i, j] = abs(
                vm_flux_error_rs_only(dRs, ID_REF, IQ_REF, omega_mesh[i, j], OMEGA_C)
            )
    rel_map = 100.0 * err_map / psi_nom

    fig, ax = plt.subplots(figsize=(8.8, 5.4))
    cf = ax.contourf(RPM, DRS, rel_map, levels=20, cmap="magma")
    cs = ax.contour(RPM, DRS, rel_map, levels=[1, 2, 5, 10, 20], colors="w", linewidths=0.8)
    ax.clabel(cs, fmt="%g%%", inline=True, fontsize=8)
    fig.colorbar(cf, ax=ax, label=r"$|\Delta\psi_{R_s}|/\psi_f$ [%]")
    ax.set_xlabel("Mechanical speed [rpm]")
    ax.set_ylabel(r"$\Delta R_s / R_s$ [%]")
    ax.set_title("VM Rs-Induced Flux Error Heatmap")
    savefig(fig, "03_error_heatmap.png")
    plt.close(fig)

    # --- 1d: 总误差（含低通偏差）vs 纯 Rs 误差 ---
    fig, ax = plt.subplots(figsize=(8.5, 5.0))
    dRs = 0.10 * PARAMS.Rs
    total = np.array(
        [abs(vm_flux_error_vs_true(PARAMS, dRs, ID_REF, IQ_REF, w, OMEGA_C)) for w in omega_e]
    )
    rs_only = np.array(
        [abs(vm_flux_error_rs_only(dRs, ID_REF, IQ_REF, w, OMEGA_C)) for w in omega_e]
    )
    struct = np.array(
        [abs(vm_flux_error_vs_true(PARAMS, 0.0, ID_REF, IQ_REF, w, OMEGA_C)) for w in omega_e]
    )
    ax.plot(omega_e, 100.0 * total / psi_s, label=r"total $|\hat\psi-\psi|$")
    ax.plot(omega_e, 100.0 * rs_only / psi_s, label=r"Rs-only $|\Delta\psi_{R_s}|$")
    ax.plot(omega_e, 100.0 * struct / psi_s, "k--", label=r"LPF bias ($\Delta R_s=0$)")
    ax.set_xlabel(r"Electrical speed $\omega_e$ [rad/s]")
    ax.set_ylabel(r"Relative error / $|\psi_s|$ [%]")
    ax.set_title(r"Error Decomposition at $\Delta R_s/R_s=10\%$")
    ax.legend()
    savefig(fig, "03b_error_decomposition.png")
    plt.close(fig)

    return {
        "Is": Is,
        "psi_s": psi_s,
        "err_10pct_at_100rad": abs(vm_flux_error_rs_only(0.1 * PARAMS.Rs, ID_REF, IQ_REF, 100.0, OMEGA_C))
        / psi_nom
        * 100.0,
        "err_10pct_at_500rad": abs(vm_flux_error_rs_only(0.1 * PARAMS.Rs, ID_REF, IQ_REF, 500.0, OMEGA_C))
        / psi_nom
        * 100.0,
    }


# ===========================================================================
# 2. 时域仿真
# ===========================================================================

def _run_vm_series(
    u_a: np.ndarray,
    u_b: np.ndarray,
    i_a: np.ndarray,
    i_b: np.ndarray,
    psi0_a: float,
    psi0_b: float,
    rs_hat: float,
    dt: float,
) -> tuple[np.ndarray, np.ndarray]:
    vm = VoltageModelObserver(rs_hat, OMEGA_C)
    vm.reset(psi0_a, psi0_b)
    n = len(u_a)
    ea = np.zeros(n)
    eb = np.zeros(n)
    for k in range(n):
        s = vm.step(u_a[k], u_b[k], i_a[k], i_b[k], dt)
        ea[k], eb[k] = s.psi_alpha, s.psi_beta
    return ea, eb


def simulate_observers(omega_e: float, rs_hat: float) -> dict:
    """在稳态正弦激励下，对比 VM / CM / Hybrid。"""
    dt = 1.0 / FS
    t = np.arange(0.0, T_SIM, dt)
    theta = (omega_e * t) % (2.0 * np.pi)

    i_a, i_b, u_a, u_b, psi_a, psi_b = steady_state_current_voltage(
        PARAMS, omega_e, ID_REF, IQ_REF, theta
    )

    cm = CurrentModelObserver(PARAMS.Ls, PARAMS.psi_f)
    hy = HybridGopinathObserver(
        PmsmParams(Rs=rs_hat, Ls=PARAMS.Ls, psi_f=PARAMS.psi_f, p=PARAMS.p),
        omega_c=OMEGA_C,
        omega_t=OMEGA_T,
        n=4,
    )
    cm.reset(psi_a[0], psi_b[0])
    hy.reset(psi_a[0], psi_b[0])

    # 双 VM：错误 Rs 与正确 Rs，用于剥离 Rs 失配分量
    vm_a, vm_b = _run_vm_series(u_a, u_b, i_a, i_b, psi_a[0], psi_b[0], rs_hat, dt)
    vm_ref_a, vm_ref_b = _run_vm_series(u_a, u_b, i_a, i_b, psi_a[0], psi_b[0], PARAMS.Rs, dt)

    n = len(t)
    est = {
        "vm_a": vm_a,
        "vm_b": vm_b,
        "vm_ref_a": vm_ref_a,
        "vm_ref_b": vm_ref_b,
        "cm_a": np.zeros(n),
        "cm_b": np.zeros(n),
        "hy_a": np.zeros(n),
        "hy_b": np.zeros(n),
        "w": np.zeros(n),
    }

    for k in range(n):
        s_cm = cm.step(i_a[k], i_b[k], theta[k])
        s_hy = hy.step(u_a[k], u_b[k], i_a[k], i_b[k], theta[k], omega_e, dt)
        est["cm_a"][k], est["cm_b"][k] = s_cm.psi_alpha, s_cm.psi_beta
        est["hy_a"][k], est["hy_b"][k] = s_hy.psi_alpha, s_hy.psi_beta
        est["w"][k] = hy.weight

    i0 = n // 2
    psi_mag_true = float(np.mean(np.hypot(psi_a[i0:], psi_b[i0:])))

    def metrics(ea, eb, ref_a, ref_b):
        err = np.hypot(ea[i0:] - ref_a[i0:], eb[i0:] - ref_b[i0:])
        ang_est = np.arctan2(eb[i0:], ea[i0:])
        ang_ref = np.arctan2(ref_b[i0:], ref_a[i0:])
        ang_err = np.array([angle_error_rad(a, b) for a, b in zip(ang_est, ang_ref)])
        return {
            "rms_mag_err": float(np.sqrt(np.mean(err**2))),
            "rel_rms_pct": float(100.0 * np.sqrt(np.mean(err**2)) / psi_mag_true),
            "ang_rms_deg": float(np.rad2deg(np.sqrt(np.mean(ang_err**2)))),
            "peak_mag_err": float(np.max(err)),
        }

    # Rs-only：错误 VM 相对正确 VM
    rs_only_err = np.hypot(vm_a[i0:] - vm_ref_a[i0:], vm_b[i0:] - vm_ref_b[i0:])
    rs_only_rms = float(np.sqrt(np.mean(rs_only_err**2)))

    return {
        "t": t,
        "theta": theta,
        "psi_a": psi_a,
        "psi_b": psi_b,
        "est": est,
        "metrics": {
            "VM": metrics(vm_a, vm_b, psi_a, psi_b),
            "CM": metrics(est["cm_a"], est["cm_b"], psi_a, psi_b),
            "Hybrid": metrics(est["hy_a"], est["hy_b"], psi_a, psi_b),
        },
        "rs_only_rms": rs_only_rms,
        "rs_only_rel_pct": 100.0 * rs_only_rms / psi_mag_true,
        "omega_e": omega_e,
        "rs_hat": rs_hat,
        "weight_ss": float(np.mean(est["w"][i0:])),
        "psi_mag_true": psi_mag_true,
    }


def analyze_time_domain() -> list[dict]:
    """多转速 × 多 Rs 失配的时域对比。"""
    cases = [
        (60.0, 1.10 * PARAMS.Rs),
        (60.0, 1.20 * PARAMS.Rs),
        (300.0, 1.10 * PARAMS.Rs),
        (600.0, 1.10 * PARAMS.Rs),
    ]
    results = [simulate_observers(w, r) for w, r in cases]

    # --- 典型时域波形：低速 +20% ---
    r = results[1]
    t = r["t"]
    fig, axes = plt.subplots(3, 1, figsize=(9.5, 8.5), sharex=True)

    axes[0].plot(t, r["psi_a"], "k-", lw=1.5, label=r"$\psi_\alpha$ true")
    axes[0].plot(t, r["est"]["vm_a"], "r--", lw=1.2, label="VM")
    axes[0].plot(t, r["est"]["cm_a"], "g-.", lw=1.2, label="CM")
    axes[0].plot(t, r["est"]["hy_a"], "b:", lw=1.4, label="Hybrid")
    axes[0].set_ylabel(r"$\psi_\alpha$ [Wb]")
    axes[0].set_title(
        rf"Time-domain flux @ $\omega_e$={r['omega_e']:.0f} rad/s, "
        rf"$\hat{{R}}_s/R_s$={r['rs_hat']/PARAMS.Rs:.2f}"
    )
    axes[0].legend(ncol=4, fontsize=9)

    e_vm = np.hypot(r["est"]["vm_a"] - r["psi_a"], r["est"]["vm_b"] - r["psi_b"])
    e_cm = np.hypot(r["est"]["cm_a"] - r["psi_a"], r["est"]["cm_b"] - r["psi_b"])
    e_hy = np.hypot(r["est"]["hy_a"] - r["psi_a"], r["est"]["hy_b"] - r["psi_b"])
    e_rs = np.hypot(
        r["est"]["vm_a"] - r["est"]["vm_ref_a"],
        r["est"]["vm_b"] - r["est"]["vm_ref_b"],
    )
    axes[1].plot(t, e_vm, "r-", label="VM vs true")
    axes[1].plot(t, e_cm, "g-", label="CM vs true")
    axes[1].plot(t, e_hy, "b-", label="Hybrid vs true")
    axes[1].plot(t, e_rs, "m--", label="VM Rs-only")
    axes[1].set_ylabel(r"$|\Delta\psi|$ [Wb]")
    axes[1].legend(ncol=4, fontsize=8)

    axes[2].plot(t, r["est"]["w"], "m-", lw=1.5)
    axes[2].set_ylabel("Hybrid weight W")
    axes[2].set_xlabel("Time [s]")
    axes[2].set_ylim(-0.05, 1.05)
    fig.tight_layout()
    savefig(fig, "04_time_domain_low_speed.png")
    plt.close(fig)

    # --- 指标柱状图 ---
    labels = [
        rf"$\omega$={r['omega_e']:.0f}"
        + "\n"
        + rf"$\Delta R$={(r['rs_hat']/PARAMS.Rs-1)*100:.0f}%"
        for r in results
    ]
    x = np.arange(len(results))
    width = 0.25

    fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.6))
    for ax, key, ylabel, title in [
        (axes[0], "rel_rms_pct", r"RMS $|\Delta\psi|/|\psi_s|$ [%]", "Flux Magnitude Error vs True"),
        (axes[1], "ang_rms_deg", "RMS angle error [deg]", "Flux Angle Error vs True"),
    ]:
        ax.bar(x - width, [r["metrics"]["VM"][key] for r in results], width, label="VM", color="#d62728")
        ax.bar(x, [r["metrics"]["CM"][key] for r in results], width, label="CM", color="#2ca02c")
        ax.bar(
            x + width,
            [r["metrics"]["Hybrid"][key] for r in results],
            width,
            label="Hybrid",
            color="#1f77b4",
        )
        ax.set_xticks(x)
        ax.set_xticklabels(labels, fontsize=8)
        ax.set_ylabel(ylabel)
        ax.set_title(title)
        ax.legend(fontsize=9)
    fig.suptitle("Observer Comparison under Stator Resistance Mismatch", y=1.02)
    fig.tight_layout()
    savefig(fig, "05_observer_comparison_bars.png")
    plt.close(fig)

    return results


# ===========================================================================
# 3. 扫描
# ===========================================================================

def analyze_sweeps() -> None:
    delta_list = np.linspace(-0.30, 0.30, 25)
    speeds = [50.0, 100.0, 200.0, 400.0, 800.0]
    psi_nom = PARAMS.psi_f

    fig, ax = plt.subplots(figsize=(8.5, 5.0))
    for w in speeds:
        rel = []
        for dr in delta_list:
            dRs = PARAMS.Rs * dr
            err = abs(vm_flux_error_rs_only(dRs, ID_REF, IQ_REF, w, OMEGA_C))
            rel.append(100.0 * err / psi_nom)
        ax.plot(delta_list * 100.0, rel, lw=1.8, label=rf"$\omega_e$={w:.0f} rad/s")
    ax.set_xlabel(r"$\Delta R_s / R_s$ [%]")
    ax.set_ylabel(r"$|\Delta\psi_{R_s}|/\psi_f$ [%]")
    ax.set_title("VM Rs-Induced Flux Error vs Rs Mismatch")
    ax.legend(fontsize=9)
    savefig(fig, "06_error_vs_deltaRs.png")
    plt.close(fig)

    # 角度误差近似：|Δψ_Rs|/|ψ_s| → rad
    fig, ax = plt.subplots(figsize=(8.5, 5.0))
    omega_e = np.linspace(30.0, 800.0, 200)
    psi_s = psi_base()
    for dr in [0.05, 0.10, 0.20]:
        ang = [
            np.rad2deg(abs(vm_flux_error_rs_only(dr * PARAMS.Rs, ID_REF, IQ_REF, w, OMEGA_C)) / psi_s)
            for w in omega_e
        ]
        ax.plot(omega_e, ang, lw=1.8, label=rf"$\Delta R_s/R_s$={dr*100:.0f}%")
    ax.set_xlabel(r"Electrical speed $\omega_e$ [rad/s]")
    ax.set_ylabel(r"Approx. angle error $|\Delta\psi_{R_s}|/|\psi_s|$ [deg]")
    ax.set_title("Approximate Flux-Angle Error due to Rs Mismatch (VM)")
    ax.legend()
    savefig(fig, "07_angle_error_vs_speed.png")
    plt.close(fig)


# ===========================================================================
# 4. 交叉验证（Rs-only）
# ===========================================================================

def cross_validate() -> dict:
    """对比时域 Rs-only RMS 与解析 |Δψ_Rs|。"""
    rows = []
    for omega_e in [80.0, 200.0, 500.0]:
        for dr in [0.05, 0.10, 0.20]:
            rs_hat = PARAMS.Rs * (1.0 + dr)
            sim = simulate_observers(omega_e, rs_hat)
            ana = abs(vm_flux_error_rs_only(rs_hat - PARAMS.Rs, ID_REF, IQ_REF, omega_e, OMEGA_C))
            rows.append(
                {
                    "omega_e": omega_e,
                    "dr_pct": dr * 100.0,
                    "sim_rms": sim["rs_only_rms"],
                    "analytical": ana,
                    "rel_diff_pct": 100.0
                    * abs(sim["rs_only_rms"] - ana)
                    / max(ana, 1e-12),
                }
            )

    fig, ax = plt.subplots(figsize=(6.5, 6.0))
    sim_v = [r["sim_rms"] for r in rows]
    ana_v = [r["analytical"] for r in rows]
    ax.plot(ana_v, sim_v, "o", ms=8, color="#1f77b4")
    lim_max = max(max(sim_v), max(ana_v)) * 1.1
    lim = [0.0, lim_max]
    ax.plot(lim, lim, "k--", lw=1.0, label="y = x")
    ax.set_xlim(lim)
    ax.set_ylim(lim)
    ax.set_xlabel(r"Analytical $|\Delta\psi_{R_s}|$ [Wb]")
    ax.set_ylabel(r"Simulated VM Rs-only RMS [Wb]")
    ax.set_title("Analytical vs Simulation (Rs-induced component)")
    ax.set_aspect("equal")
    ax.legend()
    for r in rows:
        ax.annotate(
            rf"{r['omega_e']:.0f},{r['dr_pct']:.0f}%",
            (r["analytical"], r["sim_rms"]),
            textcoords="offset points",
            xytext=(4, 4),
            fontsize=7,
        )
    savefig(fig, "08_analytical_vs_sim.png")
    plt.close(fig)
    return {"rows": rows, "max_rel_diff_pct": max(r["rel_diff_pct"] for r in rows)}


# ===========================================================================
# main
# ===========================================================================

def main() -> None:
    print("=" * 64)
    print("PMSM Flux Observer — Stator Resistance Sensitivity Analysis")
    print("=" * 64)
    print(
        f"Params: Rs={PARAMS.Rs} Ω, Ls={PARAMS.Ls*1e3:.2f} mH, "
        f"ψf={PARAMS.psi_f} Wb, p={PARAMS.p}"
    )
    print(f"Operating point: id={ID_REF} A, iq={IQ_REF} A, ωc={OMEGA_C} rad/s")
    print(f"|ψ_s| = {psi_base():.4f} Wb")

    s1 = analyze_analytical()
    print(
        f"[analytical Rs-only] |Δψ|/ψf @ ΔRs=10%: "
        f"{s1['err_10pct_at_100rad']:.2f}% (100 rad/s), "
        f"{s1['err_10pct_at_500rad']:.2f}% (500 rad/s)"
    )

    results = analyze_time_domain()
    print("[time-domain metrics]")
    for r in results:
        m = r["metrics"]
        print(
            f"  ωe={r['omega_e']:6.1f}, Rs_hat/Rs={r['rs_hat']/PARAMS.Rs:.2f} | "
            f"VM={m['VM']['rel_rms_pct']:6.2f}%, "
            f"CM={m['CM']['rel_rms_pct']:6.2f}%, "
            f"Hybrid={m['Hybrid']['rel_rms_pct']:6.2f}%, "
            f"VM_Rs-only={r['rs_only_rel_pct']:6.2f}% "
            f"(W={r['weight_ss']:.2f})"
        )

    analyze_sweeps()
    cv = cross_validate()
    print(f"[cross-check Rs-only] max |sim-ana|/ana = {cv['max_rel_diff_pct']:.2f}%")

    report = FIG_DIR / "summary.txt"
    with report.open("w", encoding="utf-8") as f:
        f.write("PMSM Flux Observer Rs Sensitivity — Summary\n")
        f.write("=" * 48 + "\n")
        f.write(
            f"Rs={PARAMS.Rs} Ohm, Ls={PARAMS.Ls} H, psi_f={PARAMS.psi_f} Wb, "
            f"id={ID_REF} A, iq={IQ_REF} A, omega_c={OMEGA_C}\n"
        )
        f.write(f"|psi_s| = {psi_base():.6f} Wb\n\n")
        f.write("Analytical Rs-only |dpsi|/psi_f for dRs/Rs=10%:\n")
        f.write(f"  @100 rad/s : {s1['err_10pct_at_100rad']:.3f} %\n")
        f.write(f"  @500 rad/s : {s1['err_10pct_at_500rad']:.3f} %\n\n")
        f.write("Time-domain relative RMS flux error (vs true psi):\n")
        for r in results:
            m = r["metrics"]
            f.write(
                f"  we={r['omega_e']:.1f}, Rs_hat/Rs={r['rs_hat']/PARAMS.Rs:.2f}: "
                f"VM={m['VM']['rel_rms_pct']:.3f}%, "
                f"CM={m['CM']['rel_rms_pct']:.3f}%, "
                f"Hybrid={m['Hybrid']['rel_rms_pct']:.3f}%, "
                f"VM_Rs-only={r['rs_only_rel_pct']:.3f}%\n"
            )
        f.write(
            f"\nAnalytical vs sim (Rs-only) max relative difference: "
            f"{cv['max_rel_diff_pct']:.3f}%\n"
        )
        f.write("\nPer-case cross-check:\n")
        for row in cv["rows"]:
            f.write(
                f"  we={row['omega_e']:.1f}, dRs={row['dr_pct']:.0f}%: "
                f"ana={row['analytical']:.6f}, sim={row['sim_rms']:.6f}, "
                f"diff={row['rel_diff_pct']:.3f}%\n"
            )
    print(f"[saved] {report}")
    print("Done.")


if __name__ == "__main__":
    main()
