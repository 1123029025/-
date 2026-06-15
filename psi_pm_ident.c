/**
 * @file    psi_pm_ident.c
 * @brief   永磁体磁链辨识算法实现
 *
 * 状态机流程：
 *
 *   INIT
 *    │  输入校验（NULL、量程、正负）→ 失败则直接转 ERROR
 *    │  通过后初始化 psi_pm、beta、T_max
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
 *  内部索引和权重复用 Internal 中的 idx_xx/w_xx 字段（无持久意义，
 *  仅作本次调用的工作区）。
 *
 *  边界处理：
 *    · id/iq 值落在轴范围以外时权重夹紧至 [0, 1]（边界处保持外推）
 *    · 相邻断点相同（span = 0）时取下界值，避免 0/0 = NaN 传播
 *    · idx_hi 越界（值超过表格最大断点）时回退至最后一段
 *
 *  前提：调用前 INIT 已验证 id_size >= 2, iq_size >= 2，
 *        此处仍保留防御性检查以应对异常调用路径。
 * ==================================================================== */
static void LdqTable_Lookup(PsiPmIdent_t *self)
{
    const LdqTable_t      *tbl  = self->In.ldq_table;
    PsiPmIdent_Internal_t *intl = &self->Internal;
    float                  span;          /* 区间宽度，用于防除零           */
    float                  ld_at_iq_lo;   /* 在 iq_lo 行沿 id 插值的 Ld 中间值 */
    float                  ld_at_iq_hi;   /* 在 iq_hi 行沿 id 插值的 Ld 中间值 */
    float                  lq_at_iq_lo;
    float                  lq_at_iq_hi;

    /* ---------- 防御性尺寸保护 ---------- */
    if ((tbl->id_size < 2U) || (tbl->iq_size < 2U))
    {
        intl->Ld = 0.0f;
        intl->Lq = 0.0f;
        return;
    }

    /* ---------- 查找 id 方向区间下界 ----------
     *  循环条件写为 (idx_id_lo + 1U < id_size) 而非 (idx_id_lo < id_size - 1U)，
     *  避免 id_size 为 uint8_t 时 0U - 1U 产生无符号下溢（= 255）。
     */
    intl->idx_id_lo = 0U;
    while (((uint8_t)(intl->idx_id_lo + 1U) < tbl->id_size) &&
           (tbl->id_axis[intl->idx_id_lo + 1U] <= intl->id))
    {
        intl->idx_id_lo++;
    }
    intl->idx_id_hi = intl->idx_id_lo + 1U;

    /* 当 id 落在或超出最后断点时，回退至最后一段（越界保护）*/
    if (intl->idx_id_hi >= tbl->id_size)
    {
        intl->idx_id_hi = (uint8_t)(tbl->id_size - 1U);
        intl->idx_id_lo = (uint8_t)(tbl->id_size - 2U);
    }

    /* ---------- 查找 iq 方向区间下界 ---------- */
    intl->idx_iq_lo = 0U;
    while (((uint8_t)(intl->idx_iq_lo + 1U) < tbl->iq_size) &&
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

    /* ---------- id 方向插值权重（防除零：span=0 时取下界）---------- */
    span = tbl->id_axis[intl->idx_id_hi] - tbl->id_axis[intl->idx_id_lo];
    if (span > 0.0f)
    {
        intl->w_id = (intl->id - tbl->id_axis[intl->idx_id_lo]) / span;
        if (intl->w_id < 0.0f) { intl->w_id = 0.0f; }
        if (intl->w_id > 1.0f) { intl->w_id = 1.0f; }
    }
    else
    {
        intl->w_id = 0.0f;
    }

    /* ---------- iq 方向插值权重（防除零）---------- */
    span = tbl->iq_axis[intl->idx_iq_hi] - tbl->iq_axis[intl->idx_iq_lo];
    if (span > 0.0f)
    {
        intl->w_iq = (intl->iq - tbl->iq_axis[intl->idx_iq_lo]) / span;
        if (intl->w_iq < 0.0f) { intl->w_iq = 0.0f; }
        if (intl->w_iq > 1.0f) { intl->w_iq = 1.0f; }
    }
    else
    {
        intl->w_iq = 0.0f;
    }

    /* ---------- 嵌套双线性插值 ----------
     *  先沿 id 轴对 iq_lo 和 iq_hi 两行各做一次线性插值，
     *  再沿 iq 轴对两个中间结果做一次线性插值。
     *
     *  图示（● 为断点，★ 为查询点）：
     *
     *    iq_hi  Ld[id_lo][iq_hi] ──── ld_at_iq_hi ──── Ld[id_hi][iq_hi]
     *                                        │
     *                                       ★  (id, iq)
     *                                        │
     *    iq_lo  Ld[id_lo][iq_lo] ──── ld_at_iq_lo ──── Ld[id_hi][iq_lo]
     *                    id_lo                              id_hi
     */
    ld_at_iq_lo = tbl->Ld_tbl[intl->idx_id_lo][intl->idx_iq_lo] * (1.0f - intl->w_id)
                + tbl->Ld_tbl[intl->idx_id_hi][intl->idx_iq_lo] *          intl->w_id;

    ld_at_iq_hi = tbl->Ld_tbl[intl->idx_id_lo][intl->idx_iq_hi] * (1.0f - intl->w_id)
                + tbl->Ld_tbl[intl->idx_id_hi][intl->idx_iq_hi] *          intl->w_id;

    intl->Ld = ld_at_iq_lo * (1.0f - intl->w_iq) + ld_at_iq_hi * intl->w_iq;

    lq_at_iq_lo = tbl->Lq_tbl[intl->idx_id_lo][intl->idx_iq_lo] * (1.0f - intl->w_id)
                + tbl->Lq_tbl[intl->idx_id_hi][intl->idx_iq_lo] *          intl->w_id;

    lq_at_iq_hi = tbl->Lq_tbl[intl->idx_id_lo][intl->idx_iq_hi] * (1.0f - intl->w_id)
                + tbl->Lq_tbl[intl->idx_id_hi][intl->idx_iq_hi] *          intl->w_id;

    intl->Lq = lq_at_iq_lo * (1.0f - intl->w_iq) + lq_at_iq_hi * intl->w_iq;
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
         *   输入参数合法性检查；任一条件不满足直接转 ERROR。
         *   通过后加载外层初始值，复位内层扫描变量。
         * ============================================================ */
        case PSIPM_STATE_INIT:
            if (   (self->In.ldq_table               == (const LdqTable_t *)0)
                || (self->In.ldq_table->id_size        < 2U)
                || (self->In.ldq_table->iq_size        < 2U)
                || (self->In.Is_rated                 <= 0.0f)
                || (self->In.T_rated                  <= 0.0f)
                || (self->In.p                        <  1.0f)
                || (self->In.psi_pm_step              <= 0.0f)
                || (self->In.beta_step                <= 0.0f)
                || (self->In.psi_pm_start             >= self->In.psi_pm_max))
            {
                self->Internal.state = PSIPM_STATE_ERROR;
                break;
            }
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
