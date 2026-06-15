# 永磁同步电机额定永磁体磁链辨识

## 算法原理

额定反电势对应的永磁体磁链 ψ_PM 定义为：在额定速度下产生额定反电势的永磁磁通与定子绕组的链接量。同一个 ψ_PM 在转矩方程中也是唯一的"源"项：

```
Te = (3/2) · p · [ ψ_PM · iq  +  (Ld − Lq) · id · iq ]
      └─────永磁转矩──────┘   └────────磁阻转矩──────────┘
```

辨识思路：**固定额定电流幅值 Is_rated，以 ψ_PM 为外层变量递增扫描；内层扫描电流超前角 β（0 → π/2），通过 Ld/Lq 查表计算转矩，取 MTPA 峰值；当峰值转矩 ≥ 额定转矩时，当前 ψ_PM 即为所求。**

收敛性保证：由包络定理可证 dT_max/dψ_PM > 0（严格单调递增），因此解唯一且算法必然收敛。

## 文件说明

| 文件 | 说明 |
|------|------|
| `psi_pm_ident.h` | 类型定义、结构体声明、FSM 枚举、接口声明 |
| `psi_pm_ident.c` | 状态机实现、Ld/Lq 双线性插值查表辅助函数 |

## 实现约定

- 算法主体：**switch-case 状态机，无 for 循环**，每次调用推进一步（非阻塞）
- `PsiPmIdent_Run()` 函数体内**不声明任何局部变量**，全部中间量定义在 `Internal` 子结构
- 结构体分三块：`In`（输入）、`Internal`（内部状态，调用者不应直接读写）、`Out`（输出）
- 电感通过 id/iq **二维双线性插值查表**获取，支持 IPM 磁饱和特性

## 状态机步骤

```
INIT → CALC_IDQ → LOOKUP_LDQ → CALC_TE → UPDATE_TMAX → STEP_BETA
                  ▲                                          │
                  └──────── beta < π/2 ──────────────────────┘
                                                             │ beta ≥ π/2
                                                        CHECK_TMAX
                                                        ├── T_max ≥ T_rated → DONE
                                                        └── T_max < T_rated → STEP_PSIPM
                                                                                    │
                                                             ┌──────────────────────┘
                                                             ├── psi_pm ≤ psi_pm_max → CALC_IDQ
                                                             └── psi_pm > psi_pm_max → ERROR
```

## 使用示例

```c
#include "psi_pm_ident.h"

/* 全局实例（嵌入式通常放静态存储区）*/
static PsiPmIdent_t g_ident;

/* Ld/Lq 查表（由有限元或实测数据填入）*/
static const LdqTable_t g_ldq = {
    .id_size = 4,
    .iq_size = 4,
    .id_axis = { -10.0f, -6.67f, -3.33f,  0.0f },
    .iq_axis = {   0.0f,  3.33f,  6.67f, 10.0f },
    .Ld_tbl  = { /* ... 各工作点 Ld 值 [H] ... */ },
    .Lq_tbl  = { /* ... 各工作点 Lq 值 [H] ... */ },
};

void App_IdentInit(void)
{
    g_ident.In.Is_rated     = 10.0f;    /* 额定电流幅值 [A]       */
    g_ident.In.T_rated      =  5.0f;    /* 额定转矩    [N·m]      */
    g_ident.In.p            =  3.0f;    /* 极对数                 */
    g_ident.In.psi_pm_start =  0.001f;  /* ψ_PM 搜索起点 [Wb]     */
    g_ident.In.psi_pm_step  =  0.0005f; /* ψ_PM 步长     [Wb]     */
    g_ident.In.psi_pm_max   =  0.5f;    /* ψ_PM 搜索上限 [Wb]     */
    g_ident.In.beta_step    =  0.01745f;/* 电流角步长 ≈ 1° [rad]  */
    g_ident.In.ldq_table    = &g_ldq;

    PsiPmIdent_Init(&g_ident);
}

/* 在调度任务或 while(1) 中周期调用 */
void App_IdentRun(void)
{
    if (g_ident.Out.done || g_ident.Out.error)
    {
        return;
    }
    PsiPmIdent_Run(&g_ident);
}

/* 辨识完成后读取结果 */
void App_IdentReadResult(float *psi_pm_out, float *beta_mtpa_out)
{
    if (g_ident.Out.done)
    {
        *psi_pm_out   = g_ident.Out.psi_pm_rated;
        *beta_mtpa_out = g_ident.Out.beta_mtpa;
    }
}
```

## 参数选取建议

| 参数 | 典型值 | 说明 |
|------|--------|------|
| `psi_pm_start` | 0.001 Wb | 从极小值开始，保证不漏解 |
| `psi_pm_step` | 0.0005 ~ 0.001 Wb | 精度与速度的折衷，越小精度越高 |
| `beta_step` | π/180 ≈ 0.01745 rad（1°）| 角度分辨率，IPM 建议 ≤ 1° |
| `psi_pm_max` | 电机反电势常数上限 × 1.5 | 留足裕量，防止 ERROR |

## 注意事项

1. **SPM 电机**（Ld ≈ Lq）：MTPA 角恒为 0°，内层扫描等价于直接用 Te = 1.5·p·ψ_PM·Is 求解，可适当加大 `beta_step` 以提高速度。
2. **IPM 电机**：磁阻转矩使 MTPA 角 > 0°，需要足够小的 `beta_step` 以准确定位峰值。
3. **磁饱和**：Ld/Lq 随 id、iq 变化时，查表法自动处理非线性，无需修改状态机逻辑。
4. **运行时机**：此算法为离线辨识（上电自整定），不适合在闭环控制实时路径中运行。
