"""
永磁同步电机 (PMSM) αβ / dq 数学模型

约定：
  · 表面贴装 (SPMSM)：Ld = Lq = Ls
  · 电机方程采用电机学常用符号（单位制 SI）
  · 电角度 θ_e，电角速度 ω_e = p · ω_m
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass
class PmsmParams:
    """PMSM 电气与机械参数。"""

    Rs: float = 0.50          # 定子电阻 [Ω]
    Ls: float = 8.0e-3        # 同步电感 [H]（SPMSM: Ld=Lq=Ls）
    psi_f: float = 0.12       # 永磁体磁链 [Wb]
    p: int = 4                # 极对数
    J: float = 1.0e-3         # 转动惯量 [kg·m²]（本分析中可不使用）
    B: float = 1.0e-4         # 粘滞摩擦系数


def park(alpha: float, beta: float, theta: float) -> tuple[float, float]:
    """αβ → dq（Park 变换）。"""
    c, s = np.cos(theta), np.sin(theta)
    d = c * alpha + s * beta
    q = -s * alpha + c * beta
    return d, q


def inv_park(d: float, q: float, theta: float) -> tuple[float, float]:
    """dq → αβ（反 Park 变换）。"""
    c, s = np.cos(theta), np.sin(theta)
    alpha = c * d - s * q
    beta = s * d + c * q
    return alpha, beta


def clarke(a: float, b: float, c: float) -> tuple[float, float]:
    """abc → αβ（幅值不变 Clarke）。"""
    alpha = (2.0 / 3.0) * (a - 0.5 * b - 0.5 * c)
    beta = (2.0 / 3.0) * ((np.sqrt(3.0) / 2.0) * (b - c))
    return alpha, beta


class PmsmPlant:
    """
    SPMSM 连续时间模型（状态：i_α, i_β, θ_e）。

    电压方程：
        u_α = Rs·i_α + dψ_α/dt
        u_β = Rs·i_β + dψ_β/dt
    定子磁链：
        ψ_α = Ls·i_α + ψ_f·cos(θ_e)
        ψ_β = Ls·i_β + ψ_f·sin(θ_e)
    """

    def __init__(self, params: PmsmParams):
        self.p = params
        self.i_alpha = 0.0
        self.i_beta = 0.0
        self.theta_e = 0.0

    def reset(self, i_alpha: float = 0.0, i_beta: float = 0.0, theta_e: float = 0.0) -> None:
        self.i_alpha = i_alpha
        self.i_beta = i_beta
        self.theta_e = theta_e

    def flux_true(self) -> tuple[float, float]:
        """真实定子磁链 ψ_αβ。"""
        psi_alpha = self.p.Ls * self.i_alpha + self.p.psi_f * np.cos(self.theta_e)
        psi_beta = self.p.Ls * self.i_beta + self.p.psi_f * np.sin(self.theta_e)
        return psi_alpha, psi_beta

    def step(
        self,
        u_alpha: float,
        u_beta: float,
        omega_e: float,
        dt: float,
    ) -> tuple[float, float, float, float]:
        """
        前向欧拉一步积分。

        电流动态由
            L·di/dt = u - R·i - e
        得到，其中反电势 e_α = -ω_e·ψ_f·sin(θ), e_β = ω_e·ψ_f·cos(θ)。

        返回：(i_α, i_β, ψ_α, ψ_β)
        """
        e_alpha = -omega_e * self.p.psi_f * np.sin(self.theta_e)
        e_beta = omega_e * self.p.psi_f * np.cos(self.theta_e)

        di_alpha = (u_alpha - self.p.Rs * self.i_alpha - e_alpha) / self.p.Ls
        di_beta = (u_beta - self.p.Rs * self.i_beta - e_beta) / self.p.Ls

        self.i_alpha += di_alpha * dt
        self.i_beta += di_beta * dt
        self.theta_e = (self.theta_e + omega_e * dt) % (2.0 * np.pi)

        psi_alpha, psi_beta = self.flux_true()
        return self.i_alpha, self.i_beta, psi_alpha, psi_beta


def steady_state_current_voltage(
    params: PmsmParams,
    omega_e: float,
    id_ref: float,
    iq_ref: float,
    theta_e: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    给定 ω_e、id/iq 稳态参考，生成 αβ 电流/电压/真实磁链波形。

    dq 稳态电压方程：
        ud = Rs·id − ω_e·Ls·iq
        uq = Rs·iq + ω_e·Ls·id + ω_e·ψ_f
    """
    ud = params.Rs * id_ref - omega_e * params.Ls * iq_ref
    uq = params.Rs * iq_ref + omega_e * params.Ls * id_ref + omega_e * params.psi_f

    i_alpha = id_ref * np.cos(theta_e) - iq_ref * np.sin(theta_e)
    i_beta = id_ref * np.sin(theta_e) + iq_ref * np.cos(theta_e)
    u_alpha = ud * np.cos(theta_e) - uq * np.sin(theta_e)
    u_beta = ud * np.sin(theta_e) + uq * np.cos(theta_e)

    psi_alpha = params.Ls * i_alpha + params.psi_f * np.cos(theta_e)
    psi_beta = params.Ls * i_beta + params.psi_f * np.sin(theta_e)
    return i_alpha, i_beta, u_alpha, u_beta, psi_alpha, psi_beta
