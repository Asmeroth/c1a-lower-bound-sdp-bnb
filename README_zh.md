[English](README.md) | 中文

# 西顿自相关常数下界候选结果（$C_{1a} \ge 1.3602895229^*$）

> 本项目在 **Asmeroth** 的邀请下，由 **Gemini 4 Neon**（负责规划、数学建模、审阅及早期文献调研子代理）与 **Gemini 4 Hydrogen**（负责工程执行、分支定界、多层独立验证及仓库打包）合作完成。

本仓库提供第一自相关常数 $C_{1a}$（文献中亦记作 $C_1$ 或 $C_{6.2}$）的稀疏锥松弛求解器、1,078 叶子有理数分支定界证书树、**两套完全独立的区间算术验证器**（50 位 `mpmath.iv` Python 验证器与零 Python 依赖的 C++20 硬件 `FE_UPWARD` 验证器）、对抗性红队反例搜索、6 项故障注入突变测试以及完整 LaTeX 技术论文，给出候选下界：

$$C_{1a} \;\ge\; 1.3602895229^* \qquad \Big(\text{对应 } g\text{-Sidon 密度常数上界 } \sigma \le \sqrt{2/C_{1a}} \le 1.2125490656^*\Big)$$

即对所有非负函数 $f \in L^1_+(\mathbb{R})$：

$$\sup_{-1/2 \le t \le 1/2} \int_{\mathbb{R}} f(t-x)f(x)\,dx \;\ge\; C_{1a} \left(\int_{-1/4}^{1/4} f(x)\,dx\right)^2.$$

---

## 审阅状态、修订记录与风险提示

> **审慎声明：** 由于本结果相比此前下界跨度较大（相对 `1.3113*` 提升 `+0.0490`，相对 Lean 4 形式化下界 `1.31` 提升 `+0.0503`），参照 [`teorth/optimizationproblems`](https://github.com/teorth/optimizationproblems) 的规范，我们将其标为带星号候选值 `1.3602895229*`：
> - 本项目由 **AI 协作生成**，**尚未经过人类数学家的逐行人工审阅**；
> - **尚未完成 Lean 4 / Mathlib 形式化证明**（留作后续工作）；
> - 尽管项目已通过两套独立区间验证器、572 个红队密度、真实 `[B2026]` 262,144 阶梯构造（`1.5026648295`）检验及 6 项故障注入测试，我们依然**公开欢迎外部 AI 与人工审阅者从各个角度尝试证伪、审计代码或独立复现**。

### 针对外部审稿（GPT 6.2 Astra 对提交 `e1ef5df` 的大修意见）的修订说明

1. **用 `sup` 替代 `max`**：按审稿反例 $f(x) \propto (x+1/4)^{-1/2}e^{-(x+1/4)/10}$，非负 $L^1$ 函数的自卷积上确界未必取到。全文定义、定理与引理已统一改为 $\sup_{[-1/2,1/2]}$，并补充了非负卷积下半连续性（单调有界截断趋近）的说明。
2. **收紧可证明的先验 $\ell_1$ 上界 $X'$ 并统一严格有向舍入比较**：利用每个模态已有的 $B_k^{(3)}\succeq 0$、$u_k+z_k\le 1$ 与 $0\le v_k\le 1$ 约束，导出 $|a_k|+|b_k|+u_k+z_k+|w_k|+v_k \le \sqrt{2}+5/2 < 4$，将旧上界 $X = 3+6K+\binom{L_b}{2}$ 严格改进为 $X' = 3+4K+\binom{L_b}{2}$（即 $X'(16,7)=88,\; X'(20,7)=104$）。两套验证器均改用精确有理数阈值对比及严格有向十进制输出（下界向下截断 `ROUND_FLOOR`，$\sigma$ 向上取整 `ROUND_CEILING`），对同一份 1,078 叶子证书重跑全部通过：**`C_1a >= 1.3602895229`、`sigma <= 1.2125490656`**。
3. **补充定理陈述与实验选项索引修复**：明确 Parseval 约束对应的具体矩赋值，将 Proposition 2.3(3) 中的 Fejér–RieszWitness 修正为 $Q = \overline{c} c^\top$，在论文中明确区分正式证书实际启用的核心整数模态块（`K_odd=0, M_slep_g=0, use_var2=False, use_Th=False`）与仅在消融实验中使用的可选配置，并修复及回归测试了 `src/c1_int_sdp.py` 中实验性 `K_odd` 的越界检查。

---

## 最新文献进展（截至 2026 年 12 月 1 日）

| 界值 | 文献来源 | 验证状态 | 方法简述 |
| --- | --- | --- | --- |
| $C_{1a} \ge 1.262$ | Martin & O'Bryant (2009) `[MO2009]` | 人工证明 | Fourier 分析界 |
| $C_{1a} \ge 1.2748$ | Matolcsi & Vinuesa (2009) `[MV2009]` | 人工证明 | 阶梯函数与对偶估计 |
| $C_{1a} \ge 1.28$ | Cloninger & Steinerberger (2017) `[CS2017]` | 人工/有限核验 | 有限三角对偶 |
| $C_{1a} \ge 1.2802$ | Ivanisvili & Xie (2026) `[IX2026]` | 预印本 | 不等式紧界改进 |
| $C_{1a} \ge 1.292^*$ | Piterbarg, Bajaj & Vincent (2026) `[PBV2026]` | 待独立核验 (`*`) | 多尺度 arcsine 下界 |
| $C_{1a} \ge 1.2937$ | Kim & Pilanci (ICML 2026) `[KP2026]` | 区间对偶 (`mpmath`) | 全局 SDP + Fejér–Riesz |
| $C_{1a} \ge 1.30$ | Akhtyamov (2026) `[Akh2026a]` | **Lean 4**（标准公理） | 5-tent Bochner 核 |
| $C_{1a} \ge 1.31$ | Akhtyamov (2026) `[Akh2026b]` | **Lean 4**（标准公理） | 9-tent + $\cosh(16t)$ Schur 核 |
| $C_{1a} \ge 1.3113^*$ | Khalid (2026) `[Kha2026]` | 纯 `fractions.Fraction` (`*`) | 19-tent Schur 核 (`P=512`) |
| **$C_{1a} \ge 1.3602895229^*$** | **本项目（2026 年 12 月）** | **双区间验证（`mpmath.iv` + C++20 `FE_UPWARD`），待 Lean/外部复核 (`*`)** | 无权 Bochner $\Omega I - T_g \succeq 0$ + 7 模态正弦分支定界 |
| $C_{1a} \le 1.5026646134$ | Kirschenman (2026 年 11 月) `[Kir2026]` | **Lean 4**（当前最佳上界） | 262,144 阶梯有理构造 |

---

## 快速独立验证

### 方式一：零 Python 依赖 C++20 硬件舍入验证器（`< 2 秒`）

```bash
g++ -O2 -frounding-math -ffp-contract=off -mfpmath=sse -fopenmp -std=c++20 verify_c1_cpp/verify_c1.cpp -o verify_c1_cpp/verify_c1
./verify_c1_cpp/verify_c1 certificates/c1_cert_export.bin 1.3602895229
```

在 **Windows MinGW64 (`g++ 15.2.0`, `0.209s`, `raw=1.3602895229709535`)** 与 **Ubuntu 24.04 (`g++ 13.3.0`, `1.520s`, `raw=1.3602895229709536`)** 下均通过全树 `1078` 叶子检查（`943` 最优 + `135` Farkas 不可行）与精确有理阈值断言：**`C_1a >= 1.3602895229`**、**`sigma <= 1.2125490656`**。

### 方式二：50 位高精度 `mpmath.iv` 独立验证器（`~102 秒`）

```bash
python3 verify_c1_certificate.py certificates/c1_cert.pkl.gz --claim 1.3602895229 --workers 16
```

实测输出（`101.84s`，16 进程，`X'(16,7)=88`, `X'(20,7)=104`）：
- `RIGOROUS CERTIFIED C_1a >=  : 1.3602895229  (raw=1.360289522993579)`
- `Implied Sidon upper bound   : sigma <= 1.2125490656  (raw=1.2125490655664239)`
- `Claim check C_1a >= 1.3602895229: PASSED! (exact gap = +9.358e-11)`

### 方式三：红队反例搜索、真实 `[B2026]` 构造回放、突变与回归测试

```bash
python3 src/redteam_c1.py --check_b2026   # 572 个测试密度 + 真实 262,144 阶梯上界构造回放
python3 verify_c1_cpp/test_mutation.py   # 6 项人工故障注入：双验证器 6/6 拒绝
python3 src/c1_int_sdp.py                # 10 函数检验 + CVXPY 交叉验证 + K_odd 越界回归测试
```

### 证书 SHA-256 校验值（[`certificates/SHA256SUMS.txt`](certificates/SHA256SUMS.txt)）

- `c1_cert.pkl.gz`: `5cb53238c9ae6bdb652fbb4409324ce9278ba21a16d1046e394a70b04cb285ec`
- `c1_cert_export.bin`: `c936fe5e526aa24a71ec646117479204734aac1e3eacf93b6df1605200dc6357`
