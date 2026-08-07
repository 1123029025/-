# 永磁同步电机磁链观测器定子电阻敏感性分析

本仓库对 PMSM **定子磁链观测器** 在 **定子电阻 \(R_s\) 失配** 下的误差机理做解析推导，并用时域仿真交叉验证。对比对象：

| 观测器 | 简称 | 对 \(R_s\) 的依赖性 |
|--------|------|---------------------|
| 电压模型（低通替代积分） | VM | **强**，且低速更敏感 |
| 电流模型 | CM | **无直接依赖**（依赖 \(L,\psi_f,\theta\)） |
| Gopinath 混合观测器 | Hybrid | 低速近似 CM，高速近似 VM |

---

## 1. 理论推导

### 1.1 电压模型

\(\alpha\beta\) 系定子电压方程：

\[
\frac{d\psi_{\alpha\beta}}{dt} = u_{\alpha\beta} - R_s\, i_{\alpha\beta}
\]

实用观测器以一阶低通替代纯积分，抑制直流漂移：

\[
\frac{d\hat\psi}{dt} = u - \hat R_s\, i - \omega_c\,\hat\psi
\quad\Rightarrow\quad
\hat\psi(s)=\frac{u-\hat R_s i}{s+\omega_c}
\]

### 1.2 稳态误差分解（同步旋转坐标系）

令 \(\Delta R_s=\hat R_s-R_s\)，电角速度为 \(\omega_e\)。稳态相量关系为

\[
\Delta\psi
=\hat\psi-\psi
=-\frac{\Delta R_s\, i + \omega_c\,\psi}{j\omega_e+\omega_c}.
\]

两项物理含义不同：

| 分量 | 表达式 | 含义 |
|------|--------|------|
| **Rs 失配分量** | \(\displaystyle\Delta\psi_{R_s}=-\dfrac{\Delta R_s\, i}{j\omega_e+\omega_c}\) | 本分析关注的敏感性主体 |
| **低通结构性偏差** | \(\displaystyle\Delta\psi_{\omega_c}=-\dfrac{\omega_c\,\psi}{j\omega_e+\omega_c}\) | 即使 \(R_s\) 完全匹配也存在 |

因此 **纯电阻灵敏度** 为

\[
S_{R_s}^{\psi}
=\left|\frac{\partial\psi}{\partial R_s}\right|
=\frac{|I|}{|j\omega_e+\omega_c|}
\;\propto\;
\frac{1}{\omega_e}\quad(\omega_e\gg\omega_c).
\]

**结论（解析）**：电压模型对 \(R_s\) 的敏感度与电角速度近似成反比；低速时 \(R_s I\) 压降相对反电势占比上升，磁链/角度误差急剧放大。

### 1.3 电流模型与混合观测器

SPMSM 电流模型：

\[
\psi_d=L_s i_d+\psi_f,\quad
\psi_q=L_s i_q
\]

不显式使用 \(R_s\)。Gopinath 混合：

\[
\hat\psi = W(\omega_e)\,\hat\psi_{\mathrm{VM}} + \big(1-W(\omega_e)\big)\,\hat\psi_{\mathrm{CM}},
\quad
W=\frac{|\omega_e|^n}{|\omega_e|^n+\omega_t^n}.
\]

低速 \(W\to 0\)（CM 主导，抗 \(R_s\)），高速 \(W\to 1\)（VM 主导）。

---

## 2. 文件说明

| 文件 | 说明 |
|------|------|
| `pmsm_model.py` | SPMSM 参数与 \(\alpha\beta\) 稳态/动态模型 |
| `flux_observers.py` | VM / CM / Hybrid 观测器 + 解析灵敏度公式 |
| `rs_sensitivity_analysis.py` | 主分析脚本：扫参、时域仿真、绘图 |
| `figures/` | 生成的曲线与 `summary.txt` |
| `requirements.txt` | Python 依赖 |

---

## 3. 运行方法

```bash
pip install -r requirements.txt
python3 rs_sensitivity_analysis.py
```

图片同时写入 `figures/` 与 `/opt/cursor/artifacts/`（若存在）。

可在脚本顶部修改电机参数与工况：

```python
PARAMS = PmsmParams(Rs=0.50, Ls=8.0e-3, psi_f=0.12, p=4)
ID_REF, IQ_REF = 0.0, 8.0
OMEGA_C = 8.0      # 低通截止 [rad/s]
OMEGA_T = 100.0    # 混合切换点 [rad/s]
```

---

## 4. 主要数值结果（默认参数）

电机：\(R_s=0.5\,\Omega,\; L_s=8\,\mathrm{mH},\; \psi_f=0.12\,\mathrm{Wb},\; p=4\)  
工况：\(i_d=0,\; i_q=8\,\mathrm{A},\; \omega_c=8\,\mathrm{rad/s}\)

### 4.1 解析：仅 Rs 失配分量（\(\Delta R_s/R_s=10\%\)）

| \(\omega_e\) | \(\|\Delta\psi_{R_s}\|/\psi_f\) |
|-------------:|--------------------------------:|
| 100 rad/s | **3.32%** |
| 500 rad/s | **0.67%** |

### 4.2 时域：三类观测器相对真实磁链的 RMS 误差

| \(\omega_e\) | \(\hat R_s/R_s\) | VM | CM | Hybrid | VM（仅 Rs 分量） |
|-------------:|-----------------:|---:|---:|-------:|-----------------:|
| 60 | 1.10 | 16.20% | ≈0 | 1.86% | 4.85% |
| 60 | 1.20 | 19.84% | ≈0 | 2.28% | 9.70% |
| 300 | 1.10 | 3.98% | ≈0 | 3.93% | 0.99% |
| 600 | 1.10 | 3.09% | ≈0 | 3.09% | 0.49% |

> 注：VM 相对真实磁链的总误差 = Rs 失配 + 低通结构性偏差。高速段总误差中 LPF 偏差占比上升，但 **Rs 分量仍按 \(1/\omega_e\) 衰减**。

### 4.3 交叉验证

对「错误 Rs 的 VM − 正确 Rs 的 VM」与解析 \(\Delta\psi_{R_s}\) 比较，最大相对偏差 **&lt; 1.1%**。

---

## 5. 结果图（节选）

**解析灵敏度（误差随转速衰减）**

<img src="figures/01_analytical_error_vs_speed.png" width="640" alt="analytical sensitivity" />

**误差热图（转速 × ΔRs%）**

<img src="figures/03_error_heatmap.png" width="640" alt="heatmap" />

**误差分解：总误差 / 仅 Rs / 仅 LPF**

<img src="figures/03b_error_decomposition.png" width="640" alt="decomposition" />

**VM / CM / Hybrid 对比**

<img src="figures/05_observer_comparison_bars.png" width="720" alt="observer comparison" />

**解析 vs 仿真（Rs 分量）**

<img src="figures/08_analytical_vs_sim.png" width="480" alt="cross validation" />

完整图集见 `figures/`：

1. `01_analytical_error_vs_speed.png` — \(|\Delta\psi_{R_s}|/\psi_f\) vs \(\omega_e\)
2. `02_sensitivity_function.png` — 灵敏度函数 \(S(R_s)\)
3. `03_error_heatmap.png` — 二维热图
4. `03b_error_decomposition.png` — 误差分解
5. `04_time_domain_low_speed.png` — 低速时域波形
6. `05_observer_comparison_bars.png` — 观测器对比柱状图
7. `06_error_vs_deltaRs.png` — 误差 vs \(\Delta R_s\)
8. `07_angle_error_vs_speed.png` — 角度误差近似
9. `08_analytical_vs_sim.png` — 交叉验证

---

## 6. 工程结论与建议

1. **电压模型对 \(R_s\) 高度敏感，且敏感度 \(\propto 1/\omega_e\)**  
   温升导致的电阻漂移（常达 +20%~+50%）在低速无感/磁链观测中不可忽略。

2. **不要把「VM 相对真实磁链的总误差」全部归因于 \(R_s\)**  
   低通替代积分本身引入 \(\omega_c\) 相关偏差；评估电阻敏感性时应比较  
   \(\hat\psi(\hat R_s)-\hat\psi(R_s)\)，或使用本文解析式 \(\Delta\psi_{R_s}\)。

3. **低速应抑制 VM 权重**  
   混合观测器在 \(\omega_e=60\,\mathrm{rad/s},\;\Delta R_s=+20\%\) 时，将幅值误差从 ~20% 降到 ~2.3%。

4. **高速 VM 可用，但仍建议在线辨识 / 温度补偿 \(R_s\)**  
   尤其当磁链用于位置估计、弱磁或效率优化时，残余 \(\Delta\psi_{R_s}\) 会转化为角度与转矩误差。

5. **提高鲁棒性的常用手段**  
   - 混合/电流模型辅助（本仓库 Hybrid）  
   - \(R_s\) 在线辨识（注入、MRAS、热模型）  
   - 闭环磁链观测器（Luenberger / SMO）用电流残差抑制参数误差  
   - 合理选取 \(\omega_c\)：过大抗漂移强但相位滞后大，过小直流漂移风险高

---

## 7. 符号表

| 符号 | 含义 | 单位 |
|------|------|------|
| \(R_s,\hat R_s\) | 真实 / 观测器用定子电阻 | Ω |
| \(L_s\) | 同步电感（SPMSM） | H |
| \(\psi_f\) | 永磁体磁链 | Wb |
| \(\psi,\hat\psi\) | 真实 / 观测定子磁链 | Wb |
| \(\omega_e\) | 电角速度 | rad/s |
| \(\omega_c\) | VM 低通截止频率 | rad/s |
| \(\omega_t\) | 混合观测器切换频率 | rad/s |
| \(i_d,i_q\) | dq 轴电流 | A |
