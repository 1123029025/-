/**
 * @file    psi_pm_ident.h
 * @brief   永磁体磁链辨识算法 — 状态机头文件
 *
 * 算法原理：
 *   固定额定电流幅值 Is_rated，以永磁体磁链 ψ_PM 为外层变量递增扫描；
 *   内层扫描电流矢量超前角 β（0 → π/2），通过查 Ld/Lq 二维表计算电磁
 *   转矩，取该 ψ_PM 下的最大转矩（MTPA 点）与额定转矩比较；当
 *   T_max ≥ T_rated 时，当前 ψ_PM 即为额定反电势对应的永磁体磁链。
 *
 * 实现约定：
 *   · 算法主体采用 switch-case 状态机，无 for 循环
 *   · PsiPmIdent_Run() 函数体内不声明任何局部变量
 *   · 全部中间量集中定义在 Internal 子结构中
 *   · 电感通过 id/iq 双线性插值查表获得
 *
 * 调用方式（非阻塞，每调度周期推进一步）：
 *   PsiPmIdent_Init(&inst);
 *   while (!inst.Out.done && !inst.Out.error)
 *       PsiPmIdent_Run(&inst);
 */

#ifndef PSI_PM_IDENT_H
#define PSI_PM_IDENT_H

#include <stdint.h>

/* ====================================================================
 *  编译期常量
 * ==================================================================== */
/** Ld/Lq 查表在 id 方向的最大断点数 */
#define LDQ_TABLE_ID_SIZE_MAX   (16U)
/** Ld/Lq 查表在 iq 方向的最大断点数 */
#define LDQ_TABLE_IQ_SIZE_MAX   (16U)
/** π/2，电流超前角扫描上限 [rad] */
#define PSIPM_HALF_PI           (1.5707963f)

/* ====================================================================
 *  FSM 状态枚举
 *  每个枚举值对应 switch-case 中的一个独立步骤
 * ==================================================================== */
typedef enum
{
    PSIPM_STATE_IDLE         = 0U,  /**< 空闲，等待下次触发               */
    PSIPM_STATE_INIT         = 1U,  /**< 步骤 1：初始化内部变量            */
    PSIPM_STATE_CALC_IDQ     = 2U,  /**< 步骤 2：由 β 计算 id、iq          */
    PSIPM_STATE_LOOKUP_LDQ   = 3U,  /**< 步骤 3：查 Ld/Lq 表              */
    PSIPM_STATE_CALC_TE      = 4U,  /**< 步骤 4：计算电磁转矩              */
    PSIPM_STATE_UPDATE_TMAX  = 5U,  /**< 步骤 5：更新内层峰值转矩          */
    PSIPM_STATE_STEP_BETA    = 6U,  /**< 步骤 6：递增 β，判断内层是否结束 */
    PSIPM_STATE_CHECK_TMAX   = 7U,  /**< 步骤 7：比较 T_max 与 T_rated     */
    PSIPM_STATE_STEP_PSIPM   = 8U,  /**< 步骤 8：递增 ψ_PM，重置内层      */
    PSIPM_STATE_DONE         = 9U,  /**< 步骤 9：辨识完成，输出结果        */
    PSIPM_STATE_ERROR        = 10U  /**< 步骤 10：错误，ψ_PM 超搜索上限   */
} PsiPmIdentState_t;

/* ====================================================================
 *  Ld/Lq 二维查表
 *
 *  id_axis[]：d 轴电流断点，升序排列，取值范围 (−Is_max, 0] [A]
 *  iq_axis[]：q 轴电流断点，升序排列，取值范围 [0, Is_max)  [A]
 *  查表时使用双线性插值，超出范围的值将被夹紧至边界。
 *  要求：id_size ≥ 2，iq_size ≥ 2
 * ==================================================================== */
typedef struct
{
    uint8_t id_size;                                                     /**< id 轴有效断点数 */
    uint8_t iq_size;                                                     /**< iq 轴有效断点数 */
    float   id_axis[LDQ_TABLE_ID_SIZE_MAX];                              /**< id 断点 [A]     */
    float   iq_axis[LDQ_TABLE_IQ_SIZE_MAX];                              /**< iq 断点 [A]     */
    float   Ld_tbl[LDQ_TABLE_ID_SIZE_MAX][LDQ_TABLE_IQ_SIZE_MAX];        /**< Ld 值 [H]       */
    float   Lq_tbl[LDQ_TABLE_ID_SIZE_MAX][LDQ_TABLE_IQ_SIZE_MAX];        /**< Lq 值 [H]       */
} LdqTable_t;

/* ====================================================================
 *  输入子结构
 * ==================================================================== */
typedef struct
{
    float             Is_rated;      /**< 额定电流幅值            [A]     */
    float             T_rated;       /**< 额定转矩                [N·m]   */
    float             p;             /**< 极对数                  [-]     */
    float             psi_pm_start;  /**< ψ_PM 扫描起始值         [Wb]    */
    float             psi_pm_step;   /**< ψ_PM 每步递增量         [Wb]    */
    float             psi_pm_max;    /**< ψ_PM 搜索上限           [Wb]    */
    float             beta_step;     /**< 电流角扫描步长          [rad]   */
    const LdqTable_t *ldq_table;     /**< Ld/Lq 查表指针（只读）          */
} PsiPmIdent_In_t;

/* ====================================================================
 *  内部（状态）子结构
 *  所有算法中间变量均定义于此，PsiPmIdent_Run() 函数体内不额外声明
 * ==================================================================== */
typedef struct
{
    PsiPmIdentState_t state;         /**< 当前 FSM 状态                   */

    /* 外层扫描 */
    float             psi_pm;        /**< 当前测试 ψ_PM           [Wb]    */

    /* 内层扫描 */
    float             beta;          /**< 当前测试电流超前角      [rad]   */

    /* 由 beta 分解得到的电流分量 */
    float             id;            /**< d 轴电流                [A]     */
    float             iq;            /**< q 轴电流                [A]     */

    /* 由查表得到的电感 */
    float             Ld;            /**< d 轴电感                [H]     */
    float             Lq;            /**< q 轴电感                [H]     */

    /* 转矩计算与跟踪 */
    float             Te;            /**< 当前工作点电磁转矩      [N·m]   */
    float             T_max;         /**< 当前 ψ_PM 下的最大转矩  [N·m]   */
    float             beta_mtpa;     /**< 最大转矩对应的电流角    [rad]   */

    /* 双线性插值工作区（替代 LdqTable_Lookup 内的局部变量）*/
    uint8_t           idx_id_lo;     /**< id 轴下界索引                   */
    uint8_t           idx_id_hi;     /**< id 轴上界索引                   */
    uint8_t           idx_iq_lo;     /**< iq 轴下界索引                   */
    uint8_t           idx_iq_hi;     /**< iq 轴上界索引                   */
    float             w_id;          /**< id 方向插值权重 ∈ [0,1]         */
    float             w_iq;          /**< iq 方向插值权重 ∈ [0,1]         */
} PsiPmIdent_Internal_t;

/* ====================================================================
 *  输出子结构
 * ==================================================================== */
typedef struct
{
    float   psi_pm_rated;  /**< 辨识所得额定永磁体磁链      [Wb]          */
    float   beta_mtpa;     /**< 额定 ψ_PM 下的 MTPA 角      [rad]         */
    float   T_max_rated;   /**< 额定 ψ_PM 下的最大转矩      [N·m]         */
    uint8_t done;          /**< 完成标志：1 = 辨识成功，0 = 运行中        */
    uint8_t error;         /**< 错误标志：1 = ψ_PM 超上限仍未满足条件     */
} PsiPmIdent_Out_t;

/* ====================================================================
 *  顶层句柄结构（输入 / 内部 / 输出 三大块）
 * ==================================================================== */
typedef struct
{
    PsiPmIdent_In_t       In;        /**< 外部输入参数                    */
    PsiPmIdent_Internal_t Internal;  /**< 内部状态（调用者不应直接读写）  */
    PsiPmIdent_Out_t      Out;       /**< 辨识结果输出                    */
} PsiPmIdent_t;

/* ====================================================================
 *  公开接口
 * ==================================================================== */

/**
 * @brief  复位辨识器：清零输出，将 FSM 置于 INIT 状态
 * @param  self  辨识器句柄指针
 * @note   调用前须先填好 self->In 的全部字段
 */
void PsiPmIdent_Init(PsiPmIdent_t *self);

/**
 * @brief  驱动 FSM 推进一步（非阻塞）
 * @param  self  辨识器句柄指针
 * @note   需在调度循环中周期调用，直至 Out.done == 1 或 Out.error == 1
 */
void PsiPmIdent_Run(PsiPmIdent_t *self);

#endif /* PSI_PM_IDENT_H */
