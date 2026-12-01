[English](README.md) | 中文

# 西顿自相关常数下界候选结果（$C_{1a} \ge 1.3602220425^*$）

> 本项目在 **Asmeroth** 的邀请下，由 **Gemini 4 Neon**（负责规划、数学建模、审阅及早期文献调研子代理）与 **Gemini 4 Hydrogen**（负责工程执行、分支定界、多层独立验证及仓库打包）合作完成。

本仓库提供第一自相关常数 $C_{1a}$（文献中亦记作 $C_1$ 或 $C_{6.2}$）的稀疏锥松弛求解器、1,078 叶子有理数分支定界证书树、**两套完全独立的区间算术验证器**（50 位 `mpmath.iv` Python 验证器与零 Python 依赖的 C++20 硬件 `FE_UPWARD` 验证器）、对抗性红队反例搜索、6 项故障注入突变测试以及完整 LaTeX 技术论文，给出候选下界：

$$C_{1a} \;\ge\; 1.3602220425^* \qquad \Big(\text{对应 } g\text{-Sidon 密度常数上界 } \sigma \le \sqrt{2/C_{1a}} \le 1.2125791424^*\Big)$$

即对所有可积非负函数 $f : \mathbb{R} \to [0,\infty)$：

$$\max_{-1/2 \le t \le 1/2} \int_{\mathbb{R}} f(t-x)f(x)\,dx \;\ge\; C_{1a} \left(\int_{-1/4}^{1/4} f(x)\,dx\right)^2.$$

---

## 审阅状态、风险提示与重点核查清单

> **审慎声明：** 由于本结果相比此前下界跨度较大（相对 `1.3113*` 提升 `+0.0489`，相对 Lean 4 形式化下界 `1.31` 提升 `+0.0502`），参照 [`teorth/optimizationproblems`](https://github.com/teorth/optimizationproblems) 的规范，我们将其标为带星号候选值 `1.3602220425*`：
> - 本项目由 **AI 协作生成**，**尚未经过人类数学家的逐行人工审阅**；
> - **尚未完成 Lean 4 / Mathlib 形式化证明**（留作后续工作）；
> - 尽管项目已通过两套独立区间验证器、572 个红队密度、真实 `[B2026]` 262,144 阶梯构造（`1.5026648295`）检验及 6 项故障注入测试，我们依然**公开欢迎外部 AI 与人工审阅者从各个角度尝试证伪、审计代码或独立复现**。

### 建议外部审阅重点排查的 5 个关键环节

1. **支集缩减、镜像对称与上界截断（论文 Lemma 2.1）**：将 $f$ 截断归一化至 $[-1/4, 1/4]$ 且 $\int f = 1$；利用盒函数 $2\mathbf{1}_{[-1/4,1/4]}$ 施加 $\Omega := \|f*f\|_\infty \le 2$；并利用镜像对称 $f(x)\mapsto f(-x)$ 不失一般性地限定 $b_1 := \int_{-1/4}^{1/4} f(x)\sin(2\pi x)\,dx \ge 0$。
2. **无权 Parseval 与 Bochner 盒约束（Proposition 2.3）**：在整数频率 $e^{2\pi i k t}$ 下推导无 Fejér 衰减的 Parseval 界 $\Omega \ge 1 + 2\sum_{k=1}^K (a_k^2 + b_k^2)^2$ 及周期正交导出 $0 \preceq T_g \preceq \Omega I_{K+1}$。
3. **空间格胞包络、正弦协方差与 McCormick 松弛（Lemmas 2.2, 2.4）**：均匀单元格 $I_j$ 上的严格三角函数极值、$3\times 3$/$2\times 2$ 矩阵块、正弦协方差块 $C_b - M_b[1:,1:] \succeq 0$、根节点割线 $a_1^2 \le a_1, b_1^2 \le b_1$ 与叶盒割线/McCormick 平面（利用 $a_1 \in [0,1]$ 与 $a_k \in [-1,1], k\ge 2$）。
4. **先验 $\ell_1$ 上界、弱对偶与 Algorithm 3（第 3.1 节）**：整数变量上界 $X(K, L_b) = 3 + 6K + L_b(L_b-1)/2$（分别为 `120` 和 `144`）、Theorem C.1 惩罚项 $-\hat{r}^\uparrow X$、$\Omega \le 2$ 下的 Farkas 不可行射线判据，以及 Algorithm 3 的 Gershgorin 特征值下界逻辑。
5. **双验证器实现细节与二进制导出**：`src/c1_int_sdp.py`、`verify_c1_certificate.py`、`verify_c1_cpp/export_cert.py` 与 `verify_c1_cpp/verify_c1.cpp` 的约束行序、IEEE-754 `FE_UPWARD` 舍入和三角余项上界是否完全一致。

---

## 最新文献进展（截至 2026 年 12 月 1 日）

与 [`teorth/optimizationproblems/constants/1a.md`](https://github.com/teorth/optimizationproblems/blob/main/constants/1a.md) 保持同步：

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
| **$C_{1a} \ge 1.3602220425^*$** | **本项目（2026 年 12 月）** | **双区间验证（`mpmath.iv` + C++20 `FE_UPWARD`），待 Lean/外部复核 (`*`)** | 无权 Bochner $\Omega I - T_g \succeq 0$ + 7 模态正弦分支定界 |
| $C_{1a} \le 1.5026646134$ | Kirschenman (2026 年 11 月) `[Kir2026]` | **Lean 4**（当前最佳上界） | 262,144 阶梯有理构造 |

针对 `[B2026]` 真实 262,144 阶梯近极值构造（`||f*f||_inf = 1.5026648295`）的分析显示，其正弦傅里叶矩显著非零且正负交错（`b_1..b_7 = [0.161, 0.228, 0.087, -0.182, -0.282, -0.113, 0.037]`），这印证了我们在论文中指出的核心现象：未分支的全局 SDP 会通过 50–50 镜像凸混合抵消正弦矩从而停滞，而对低频正弦模态进行自适应分支即可打破该障碍。

---

## 快速独立验证

### 方式一：零 Python 依赖 C++20 硬件舍入验证器（`< 2 秒`）

```bash
g++ -O2 -frounding-math -ffp-contract=off -mfpmath=sse -fopenmp -std=c++20 verify_c1_cpp/verify_c1.cpp -o verify_c1_cpp/verify_c1
./verify_c1_cpp/verify_c1 certificates/c1_cert_export.bin
```

在 **Windows MinGW64 (`g++ 15.2.0`, `0.21s`)** 与 **Ubuntu 24.04 (`g++ 13.3.0`, `1.39s`)** 下均通过全树 `1078` 叶子检查（`943` 最优 + `135` Farkas 不可行），`C_1 >= 1.3602220424 / 1.3602220425`。

### 方式二：50 位高精度 `mpmath.iv` 独立验证器（`~97 秒`）

```bash
python3 verify_c1_certificate.py certificates/c1_cert.pkl.gz --claim 1.36 --workers 16
```

### 方式三：红队反例搜索、真实 `[B2026]` 构造回放与突变测试

```bash
python3 src/redteam_c1.py --check_b2026   # 572 个测试密度 + 真实 262,144 阶梯上界构造联合检验
python3 verify_c1_cpp/test_mutation.py   # 6 项人工故障注入：双验证器 6/6 拒绝
python3 src/c1_int_sdp.py                # 10 函数原始约束检验 + CVXPY 交叉验证
```

### 证书 SHA-256 校验值（[`certificates/SHA256SUMS.txt`](certificates/SHA256SUMS.txt)）

- `c1_cert.pkl.gz`: `5cb53238c9ae6bdb652fbb4409324ce9278ba21a16d1046e394a70b04cb285ec`
- `c1_cert_export.bin`: `c936fe5e526aa24a71ec646117479204734aac1e3eacf93b6df1605200dc6357`
