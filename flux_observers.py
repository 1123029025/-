"""
PMSM 定子磁链观测器

实现三类常用观测器，用于定子电阻敏感性对比：
  1. 电压模型 (Voltage Model, VM)          — 一阶低通替代纯积分
  2. 电流模型 (Current Model, CM)          — 依赖电感与 ψ_f，不直接依赖 Rs
  3. Gopinath 混合观测器 (Hybrid)          — 低速 CM + 高速 VM 平滑切换
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from pmsm_model import PmsmParams, inv_park, park


@dataclass
class ObserverState:
    psi_alpha: float = 0.0
    psi_beta: float = 0.0


class VoltageModelObserver:
    """
    电压模型磁链观测器（低通替代纯积分，抑制直流漂移）。

    连续时间：
        dψ̂/dt = u − R̂_s·i − ω_c·ψ̂
        ψ̂(s) = (u − R̂_s·i) / (s + ω_c)

    离散化采用零阶保持精确映射：
        ψ[k+1] = a·ψ[k] + b·e[k]
        a = exp(−ω_c·dt),  b = (1−a)/ω_c   (ω_c>0)
        a = 1,             b = dt          (ω_c=0, 纯积分)
    """

    def __init__(self, Rs_hat: float, omega_c: float = 5.0):
        self.Rs_hat = Rs_hat
        self.omega_c = float(omega_c)
        self.state = ObserverState()

    def reset(self, psi_alpha: float = 0.0, psi_beta: float = 0.0) -> None:
        self.state = ObserverState(psi_alpha, psi_beta)

    def step(
        self,
        u_alpha: float,
        u_beta: float,
        i_alpha: float,
        i_beta: float,
        dt: float,
    ) -> ObserverState:
        e_alpha = u_alpha - self.Rs_hat * i_alpha
        e_beta = u_beta - self.Rs_hat * i_beta
        if self.omega_c > 0.0:
            a = float(np.exp(-self.omega_c * dt))
            b = (1.0 - a) / self.omega_c
        else:
            a = 1.0
            b = dt
        self.state.psi_alpha = a * self.state.psi_alpha + b * e_alpha
        self.state.psi_beta = a * self.state.psi_beta + b * e_beta
        return self.state


class CurrentModelObserver:
    """
    电流模型磁链观测器（SPMSM）：

        ψ_d = L̂_s·i_d + ψ̂_f
        ψ_q = L̂_s·i_q
        ψ_αβ = InvPark(ψ_dq, θ_e)

    不显式使用 Rs，但对 L、ψ_f 与转子位置敏感。
    """

    def __init__(self, Ls_hat: float, psi_f_hat: float):
        self.Ls_hat = Ls_hat
        self.psi_f_hat = psi_f_hat
        self.state = ObserverState()

    def reset(self, psi_alpha: float = 0.0, psi_beta: float = 0.0) -> None:
        self.state = ObserverState(psi_alpha, psi_beta)

    def step(
        self,
        i_alpha: float,
        i_beta: float,
        theta_e: float,
    ) -> ObserverState:
        id_, iq_ = park(i_alpha, i_beta, theta_e)
        psi_d = self.Ls_hat * id_ + self.psi_f_hat
        psi_q = self.Ls_hat * iq_
        self.state.psi_alpha, self.state.psi_beta = inv_park(psi_d, psi_q, theta_e)
        return self.state


class HybridGopinathObserver:
    """
    Gopinath 混合磁链观测器：

        ψ̂ = W(ω)·ψ_VM + (1 − W(ω))·ψ_CM

    权重（随电角速度平滑过渡）：
        W(ω) = |ω_e|^n / (|ω_e|^n + ω_t^n)

    高速偏 VM（对 Rs 敏感），低速偏 CM（对 Rs 不敏感）。
    """

    def __init__(
        self,
        params_hat: PmsmParams,
        omega_c: float = 5.0,
        omega_t: float = 80.0,
        n: int = 4,
    ):
        self.vm = VoltageModelObserver(params_hat.Rs, omega_c)
        self.cm = CurrentModelObserver(params_hat.Ls, params_hat.psi_f)
        self.omega_t = omega_t
        self.n = n
        self.state = ObserverState()
        self.weight = 0.0

    def reset(self, psi_alpha: float = 0.0, psi_beta: float = 0.0) -> None:
        self.vm.reset(psi_alpha, psi_beta)
        self.cm.reset(psi_alpha, psi_beta)
        self.state = ObserverState(psi_alpha, psi_beta)
        self.weight = 0.0

    def step(
        self,
        u_alpha: float,
        u_beta: float,
        i_alpha: float,
        i_beta: float,
        theta_e: float,
        omega_e: float,
        dt: float,
    ) -> ObserverState:
        psi_vm = self.vm.step(u_alpha, u_beta, i_alpha, i_beta, dt)
        psi_cm = self.cm.step(i_alpha, i_beta, theta_e)

        aw = abs(omega_e) ** self.n
        at = self.omega_t ** self.n
        self.weight = aw / (aw + at) if (aw + at) > 0.0 else 0.0

        self.state.psi_alpha = self.weight * psi_vm.psi_alpha + (1.0 - self.weight) * psi_cm.psi_alpha
        self.state.psi_beta = self.weight * psi_vm.psi_beta + (1.0 - self.weight) * psi_cm.psi_beta
        return self.state


def flux_magnitude_angle(psi_alpha: float, psi_beta: float) -> tuple[float, float]:
    """返回磁链幅值与相角。"""
    mag = float(np.hypot(psi_alpha, psi_beta))
    ang = float(np.arctan2(psi_beta, psi_alpha))
    return mag, ang


def angle_error_rad(est: float, ref: float) -> float:
    """将角度误差折到 (−π, π]。"""
    err = (est - ref + np.pi) % (2.0 * np.pi) - np.pi
    return float(err)


# ---------------------------------------------------------------------------
# 解析灵敏度（稳态相量，同步旋转坐标系）
# ---------------------------------------------------------------------------

def sync_current_flux(params: PmsmParams, id_ref: float, iq_ref: float) -> tuple[complex, complex]:
    """同步坐标系下电流、定子磁链相量。"""
    i_dq = complex(id_ref, iq_ref)
    psi_dq = complex(params.Ls * id_ref + params.psi_f, params.Ls * iq_ref)
    return i_dq, psi_dq


def vm_flux_error_vs_true(
    params: PmsmParams,
    delta_Rs: float,
    id_ref: float,
    iq_ref: float,
    omega_e: float,
    omega_c: float,
) -> complex:
    """
    电压模型相对真实定子磁链的稳态误差（同步系相量）。

    连续时间结论：
        Δψ = ψ̂ − ψ = −(ΔR_s·i + ω_c·ψ) / (jω_e + ω_c)

    其中 ΔR_s = R̂_s − R_s。第二项 ω_c·ψ 是低通替代积分的结构性偏差，
    即使 Rs 完全匹配也存在。
    """
    i_dq, psi_dq = sync_current_flux(params, id_ref, iq_ref)
    return -(delta_Rs * i_dq + omega_c * psi_dq) / (1j * omega_e + omega_c)


def vm_flux_error_rs_only(
    delta_Rs: float,
    id_ref: float,
    iq_ref: float,
    omega_e: float,
    omega_c: float,
) -> complex:
    """
    仅由定子电阻失配引起的磁链误差（剥离低通结构性偏差）：

        Δψ_Rs = ψ̂(R̂_s) − ψ̂(R_s) = −ΔR_s·i / (jω_e + ω_c)
    """
    i_dq = complex(id_ref, iq_ref)
    return -delta_Rs * i_dq / (1j * omega_e + omega_c)


def vm_relative_sensitivity(
    Is: float,
    omega_e: float,
    psi_nom: float,
    omega_c: float = 0.0,
) -> float:
    """
    电阻灵敏度幅值指标：

        S = |∂ψ/∂R_s| / ψ_nom = |I| / (|jω_e + ω_c| · ψ_nom)   [1/Ω]

    乘以 ΔR_s 即得 |Δψ_Rs|/ψ_nom。
    """
    denom = abs(1j * omega_e + omega_c) * psi_nom
    return Is / denom if denom > 0.0 else np.inf
