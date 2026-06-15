/**
 * @file    psi_pm_ident.c
 * @brief   永磁体磁链辨识算法实现
 *
 * 状态机流程：
 *
 *   INIT
 *    │  初始化 psi_pm、beta、T_max
 *    ▼
 *   CALC_IDQ ◄─────────────────────────────────────┐
 *    │  id = −Is·sin(β)，iq = Is·cos(β)            │
 *    ▼                                              │（beta < π/2）
 *   LOOKUP_LDQ                                      │
 *    │  双线性插值查 Ld、Lq 表                       │
 *    ▼                                              │
 *   CALC_TE                                         │
 *    │  Te = 1.5·p·[ψ_PM·iq + (Ld−Lq)·id·iq]       │
 *    ▼                                              │
 *   UPDATE_TMAX                                     │
 *    │  若 Te > T_max，更新 T_max 与 beta_mtpa       │
 *    ▼                                              │
 *   STEP_BETA ──────────────────────────────────────┘
 *    │  beta += beta_step
 *    │  beta ≥ π/2 时进入判决
 *    ▼
 *   CHECK_TMAX
 *    ├── T_max ≥ T_rated ──► DONE
 *    └── T_max < T_rated ──► STEP_PSIPM
 *                                │  psi_pm += psi_pm_step
 *                                │  重置 beta、T_max，回到 CALC_IDQ
 *                                └── psi_pm > psi_pm_max ──► ERROR
 */

#include "psi_pm_ident.h"
#include <math.h>   /* sinf, cosf — 目标平台如有 CMSIS DSP 可替换为 arm_sin_f32 */

/* ====================================================================
 *  内部辅助：Ld/Lq 双线性插值查表
 *
 *  查表结果写入 self->Internal.Ld / Lq。
 *  插值中间索引和权重复用 Internal 中的 idx_*/w_* 字段，
 *  函数体内无独立局部变量。
 *
 *  边界处理：
 *    · id/iq 超出表格范围时权重夹紧至 [0,1]（零阶外推）
 * ==================================================================== */
static void LdqTable_Lookup(PsiPmIdent_t *self)
{
    const LdqTable_t      *tbl  = self->In.ldq_table;
    PsiPmIdent_Internal_t *intl = &self->Internal;

    /* ---------- 查找 id 方向区间下界（升序轴）---------- */
    intl->idx_id_lo = 0U;
    while ((intl->idx_id_lo < (uint8_t)(tbl->id_size - 1U)) &&
           (tbl->id_axis[intl->idx_id_lo + 1U] <= intl->id))
    {
        intl->idx_id_lo++;
    }
    intl->idx_id_hi = intl->idx_id_lo + 1U;

    /* 防止上界越界（id 超出表格最大值时钳位至最后一段）*/
    if (intl->idx_id_hi >= tbl->id_size)
    {
        intl->idx_id_hi = (uint8_t)(tbl->id_size - 1U);
        intl->idx_id_lo = (uint8_t)(tbl->id_size - 2U);
    }

    /* ---------- 查找 iq 方向区间下界（升序轴）---------- */
    intl->idx_iq_lo = 0U;
    while ((intl->idx_iq_lo < (uint8_t)(tbl->iq_size - 1U)) &&
           (tbl->iq_axis[intl->idx_iq_lo + 1U] <= intl->iq))
    {
        intl->idx_iq_lo++;
    }
    intl->idx_iq_hi = intl->idx_iq_lo + 1U;

    if (intl->idx_iq_hi >= tbl->iq_size)
    {
        intl->idx_iq_hi = (uint8_t)(tbl->iq_size - 1U);
        intl->idx_iq_lo = (uint8_t)(tbl->iq_size - 2U);
    }

    /* ---------- 计算插值权重 ---------- */
    intl->w_id = (intl->id - tbl->id_axis[intl->idx_id_lo]) /
                 (tbl->id_axis[intl->idx_id_hi] - tbl->id_axis[intl->idx_id_lo]);

    intl->w_iq = (intl->iq - tbl->iq_axis[intl->idx_iq_lo]) /
                 (tbl->iq_axis[intl->idx_iq_hi] - tbl->iq_axis[intl->idx_iq_lo]);

    /* 夹紧至 [0, 1]，覆盖超范围情形 */
    if (intl->w_id < 0.0f) { intl->w_id = 0.0f; }
    if (intl->w_id > 1.0f) { intl->w_id = 1.0f; }
    if (intl->w_iq < 0.0f) { intl->w_iq = 0.0f; }
    if (intl->w_iq > 1.0f) { intl->w_iq = 1.0f; }

    /* ---------- 双线性插值求 Ld ----------
     *  (id_lo, iq_lo)──(id_hi, iq_lo)
     *       │                  │
     *  (id_lo, iq_hi)──(id_hi, iq_hi)
     */
    intl->Ld =
        tbl->Ld_tbl[intl->idx_id_lo][intl->idx_iq_lo] * (1.0f - intl->w_id) * (1.0f - intl->w_iq)
      + tbl->Ld_tbl[intl->idx_id_hi][intl->idx_iq_lo] *         intl->w_id  * (1.0f - intl->w_iq)
      + tbl->Ld_tbl[intl->idx_id_lo][intl->idx_iq_hi] * (1.0f - intl->w_id) *         intl->w_iq
      + tbl->Ld_tbl[intl->idx_id_hi][intl->idx_iq_hi] *         intl->w_id  *         intl->w_iq;

    /* ---------- 双线性插值求 Lq ---------- */
    intl->Lq =
        tbl->Lq_tbl[intl->idx_id_lo][intl->idx_iq_lo] * (1.0f - intl->w_id) * (1.0f - intl->w_iq)
      + tbl->Lq_tbl[intl->idx_id_hi][intl->idx_iq_lo] *         intl->w_id  * (1.0f - intl->w_iq)
      + tbl->Lq_tbl[intl->idx_id_lo][intl->idx_iq_hi] * (1.0f - intl->w_id) *         intl->w_iq
      + tbl->Lq_tbl[intl->idx_id_hi][intl->idx_iq_hi] *         intl->w_id  *         intl->w_iq;
}

/* ====================================================================
 *  PsiPmIdent_Init
 * ==================================================================== */
void PsiPmIdent_Init(PsiPmIdent_t *self)
{
    self->Internal.state     = PSIPM_STATE_INIT;
    self->Out.psi_pm_rated   = 0.0f;
    self->Out.beta_mtpa      = 0.0f;
    self->Out.T_max_rated    = 0.0f;
    self->Out.done           = 0U;
    self->Out.error          = 0U;
}

/* ====================================================================
 *  PsiPmIdent_Run
 *
 *  每调度周期调用一次，FSM 前进一步（非阻塞）。
 *  函数体内不声明任何局部变量，所有状态量均存放于 self->Internal。
 * ==================================================================== */
void PsiPmIdent_Run(PsiPmIdent_t *self)
{
    switch (self->Internal.state)
    {
        /* ============================================================
         * 步骤 1 — INIT
         *   加载外层初始值，复位内层扫描变量
         * ============================================================ */
        case PSIPM_STATE_INIT:
            self->Internal.psi_pm    = self->In.psi_pm_start;
            self->Internal.beta      = 0.0f;
            self->Internal.T_max     = 0.0f;
            self->Internal.beta_mtpa = 0.0f;
            self->Internal.state     = PSIPM_STATE_CALC_IDQ;
            break;

        /* ============================================================
         * 步骤 2 — CALC_IDQ
         *   将电流超前角 β 分解为 d/q 轴电流分量：
         *     id = −Is · sin(β)   （β > 0 时 id < 0，向弱磁方向）
         *     iq =  Is · cos(β)
         * ============================================================ */
        case PSIPM_STATE_CALC_IDQ:
            self->Internal.id = -(self->In.Is_rated) * sinf(self->Internal.beta);
            self->Internal.iq =   self->In.Is_rated  * cosf(self->Internal.beta);
            self->Internal.state = PSIPM_STATE_LOOKUP_LDQ;
            break;

        /* ============================================================
         * 步骤 3 — LOOKUP_LDQ
         *   根据当前 id、iq，从二维表中双线性插值获取 Ld、Lq
         * ============================================================ */
        case PSIPM_STATE_LOOKUP_LDQ:
            LdqTable_Lookup(self);
            self->Internal.state = PSIPM_STATE_CALC_TE;
            break;

        /* ============================================================
         * 步骤 4 — CALC_TE
         *   计算当前工作点电磁转矩：
         *     Te = (3/2) · p · [ ψ_PM·iq + (Ld − Lq)·id·iq ]
         *          └── 永磁转矩 ──┘  └─────── 磁阻转矩 ────────┘
         * ============================================================ */
        case PSIPM_STATE_CALC_TE:
            self->Internal.Te =
                1.5f * self->In.p *
                (  self->Internal.psi_pm * self->Internal.iq
                 + (self->Internal.Ld - self->Internal.Lq)
                   * self->Internal.id * self->Internal.iq);
            self->Internal.state = PSIPM_STATE_UPDATE_TMAX;
            break;

        /* ============================================================
         * 步骤 5 — UPDATE_TMAX
         *   若当前转矩超过已记录峰值，则更新 T_max 和 MTPA 角
         * ============================================================ */
        case PSIPM_STATE_UPDATE_TMAX:
            if (self->Internal.Te > self->Internal.T_max)
            {
                self->Internal.T_max     = self->Internal.Te;
                self->Internal.beta_mtpa = self->Internal.beta;
            }
            self->Internal.state = PSIPM_STATE_STEP_BETA;
            break;

        /* ============================================================
         * 步骤 6 — STEP_BETA
         *   电流角递增；
         *   β < π/2 → 返回 CALC_IDQ 继续内层扫描
         *   β ≥ π/2 → 内层结束，进入转矩判决
         * ============================================================ */
        case PSIPM_STATE_STEP_BETA:
            self->Internal.beta += self->In.beta_step;
            if (self->Internal.beta < PSIPM_HALF_PI)
            {
                self->Internal.state = PSIPM_STATE_CALC_IDQ;
            }
            else
            {
                self->Internal.state = PSIPM_STATE_CHECK_TMAX;
            }
            break;

        /* ============================================================
         * 步骤 7 — CHECK_TMAX
         *   判断当前 ψ_PM 下的最大转矩是否达到额定值：
         *     T_max ≥ T_rated → 找到目标 ψ_PM，转 DONE
         *     T_max < T_rated → ψ_PM 偏小，转 STEP_PSIPM 递增
         * ============================================================ */
        case PSIPM_STATE_CHECK_TMAX:
            if (self->Internal.T_max >= self->In.T_rated)
            {
                self->Internal.state = PSIPM_STATE_DONE;
            }
            else
            {
                self->Internal.state = PSIPM_STATE_STEP_PSIPM;
            }
            break;

        /* ============================================================
         * 步骤 8 — STEP_PSIPM
         *   外层递增 ψ_PM；重置内层 beta 和 T_max，重新扫描角度；
         *   若 ψ_PM 超出搜索上限，转 ERROR
         * ============================================================ */
        case PSIPM_STATE_STEP_PSIPM:
            self->Internal.psi_pm += self->In.psi_pm_step;
            if (self->Internal.psi_pm > self->In.psi_pm_max)
            {
                self->Internal.state = PSIPM_STATE_ERROR;
            }
            else
            {
                self->Internal.beta      = 0.0f;
                self->Internal.T_max     = 0.0f;
                self->Internal.beta_mtpa = 0.0f;
                self->Internal.state     = PSIPM_STATE_CALC_IDQ;
            }
            break;

        /* ============================================================
         * 步骤 9 — DONE
         *   将内层辨识结果写入输出结构，置完成标志
         * ============================================================ */
        case PSIPM_STATE_DONE:
            self->Out.psi_pm_rated = self->Internal.psi_pm;
            self->Out.beta_mtpa    = self->Internal.beta_mtpa;
            self->Out.T_max_rated  = self->Internal.T_max;
            self->Out.done         = 1U;
            self->Internal.state   = PSIPM_STATE_IDLE;
            break;

        /* ============================================================
         * 步骤 10 — ERROR
         *   ψ_PM 超搜索上限仍未满足条件，置错误标志
         * ============================================================ */
        case PSIPM_STATE_ERROR:
            self->Out.error      = 1U;
            self->Internal.state = PSIPM_STATE_IDLE;
            break;

        /* ============================================================
         * IDLE 及未知状态：保持静止
         * ============================================================ */
        case PSIPM_STATE_IDLE:
        default:
            break;
    }
}
