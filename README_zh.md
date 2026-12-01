[English](README.md) | 中文

# 西顿自相关常数下界候选结果（$C_{1a} \ge 1.36028952297^*$）

> 本项目在 **Asmeroth** 的邀请下，由 **Gemini 4 Neon**（负责规划、数学建模、审阅及早期文献调研子代理）与 **Gemini 4 Hydrogen**（负责工程执行、分支定界、多层独立验证及仓库打包）合作完成。

本仓库提供第一自相关常数 $C_{1a}$（文献中亦记作 $C_1$ 或 $C_{6.2}$）的稀疏锥松弛求解器、1,078 叶子有理数分支定界证书树、**两套完全独立的区间算术验证器**（在 `python -O` 下依然有效的 50 位 `mpmath.iv` 验证器与零 Python 依赖的 C++20 硬件 `FE_UPWARD` 验证器）、对抗性红队反例搜索、8 项故障注入突变测试以及完整 LaTeX 技术论文，给出候选下界：

$$C_{1a} \;\ge\; 1.36028952297^* \qquad \Big(\text{对应 } g\text{-Sidon 密度常数上界 } \sigma \le \sqrt{2/C_{1a}} \le 1.2125490656^*\Big)$$

即对所有满足 $\int_{-1/4}^{1/4} f > 0$ 的可测非负函数 $f : \mathbb{R} \to [0,\infty)$（在 $[0,\infty]$ 上取值）：

$$\sup_{-1/2 \le t \le 1/2} \int_{\mathbb{R}} f(t-x)f(x)\,dx \;\ge\; C_{1a} \left(\int_{-1/4}^{1/4} f(x)\,dx\right)^2.$$

（注：$1.36028952297 \cdot (1.2125490656)^2 > 2$，因此正文报告的 11 位十进制下界本身即可直接推出 $\sigma \le 1.2125490656^*$。）

---

## 审阅状态、修订记录与风险提示

> **审慎声明：** 由于本结果相比此前下界跨度较大（相对 `1.3113*` 提升 `+0.0490`，相对 Lean 4 形式化下界 `1.31` 提升 `+0.0503`），参照 [`teorth/optimizationproblems`](https://github.com/teorth/optimizationproblems) 的规范，我们将其标为带星号候选值 `1.36028952297*`：
> - 本项目由 **AI 协作生成**，**尚未经过人类数学家的逐行人工审阅**；
> - **尚未完成 Lean 4 / Mathlib 形式化证明**（留作后续工作）；
> - 尽管项目已通过两套独立区间验证器（含 `python -O` 模式）、572 个红队密度、真实 `[B2026]` 262,144 阶梯构造（`1.5026648295`）检验及 8 项故障注入测试，我们依然**公开欢迎外部 AI 与人工审阅者从各个角度尝试证伪、审计代码或独立复现**。

### 针对三轮外部审稿（GPT 6.2 Astra 对 `e1ef5df`、`fbbc7ae`、`d646322` 的审查）的修订汇总

在不修改底层 1,078 叶子证书文件的前提下，我们逐一落实了三轮审稿意见：
1. **第一轮修订（`e1ef5df`）**：将全局极值由 `max` 改为 `sup` 并补充下半连续性说明；改用严格可证的先验 $\ell_1$ 上界 $X' = 3+4K+\binom{L_b}{2} \in \{88,104\}$ 并实施精确有理数阈值对比及严格有向十进制输出；区分正式证书启用的核心块（`K_odd=0, M_slep_g=0, use_var2=False, use_Th=False`）与消融实验可选块；修复实验性 `K_odd` 越界索引。
2. **第二轮修订（`fbbc7ae`）**：撤回与根约束 $0 \le z_1 \le b_1$ 不相容的“等权镜像混合”根解阐释，改为准确陈述数值发现（根节点低频正弦存在较大秩-1 方差间隙 $z_k - b_k^2 > 0$，经 7 模态分支切面后大幅收紧）；严格区分窗口 $L^\infty([-1/2,1/2])$ 与支撑截断后的全轴 $L^\infty(\mathbb{R})$；消除 Proposition 2.3 中 $w_k$ 的符号重载（Fejér 权重改记为 $\lambda_k$）；补全 $\int_{-1/4}^{1/4} f = +\infty$ 的 Tonelli 情形证明；主定理展示 11 位向下截断下界 `1.36028952297*` 并统一校对文献表中所有 $\sigma$ 上界的向上取整；在两套验证器中显式校验 $2L_b \le K$ 与 `branch_k` 互异前提；将 `verify_c1_certificate.py` 中所有 `assert` 替换为自定义异常 `VerificationError`，确保 `python -O` 优化模式下全部验收条件依然生效。
3. **第三轮修订（`d646322`）**：删除偶对称限制实验（`1.836259`）的不当因果推断（并指出偶函数受柯西–施瓦茨限制最小值为 $2$，而非对称密度可达到 $16/9 < 2$）；将 `rotated second-order cone` 准确更正为标准洛伦兹二阶锥，并明确 $M_{b,jk}$ 在松弛模型中为受 McCormick 约束的独立松弛决策变量；为 C++20 验证器补全 `read_exact` 实际读取字节数检查与尾部冗余字节检查，在 `verify_c1_certificate.py` 强制 `gzip` 读至 EOF 以触发 CRC32 校验，并在突变套件中新增截断末字节回归测试（`M8`）。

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
| **$C_{1a} \ge 1.36028952297^*$** | **本项目（2026 年 12 月）** | **双区间验证（`mpmath.iv` + C++20 `FE_UPWARD`），待 Lean/外部复核 (`*`)** | 无权 Bochner $\Omega I - T_g \succeq 0$ + 7 模态正弦分支定界 |
| $C_{1a} \le 1.5026646134$ | Kirschenman (2026 年 11 月) `[Kir2026]` | **Lean 4**（当前最佳上界） | 262,144 阶梯有理构造 |

---

## 快速独立验证

### 方式一：零 Python 依赖 C++20 硬件舍入验证器（`< 3 秒`）

```bash
g++ -O2 -frounding-math -ffp-contract=off -mfpmath=sse -fopenmp -std=c++20 verify_c1_cpp/verify_c1.cpp -o verify_c1_cpp/verify_c1
./verify_c1_cpp/verify_c1 certificates/c1_cert_export.bin 1.36028952297
```

在 **Windows MinGW64 (`g++ 15.2.0`, `0.287s`, `raw=1.3602895229709535`)** 与 **Ubuntu 24.04 (`g++ 13.3.0`, `2.055s`, `raw=1.3602895229709536`)** 下均通过全树 `1078` 叶子检查与精确有理阈值断言：**`C_1a >= 1.36028952297`**、**`sigma <= 1.2125490656`**。

### 方式二：50 位高精度 `mpmath.iv` 独立验证器（支持 `python -O`，`~121 秒`）

```bash
python3 -O verify_c1_certificate.py certificates/c1_cert.pkl.gz --claim 1.36028952297 --workers 16
```

实测输出（`120.89s`，`python -O`，16 进程）：
- `RIGOROUS CERTIFIED C_1a >=  : 1.36028952299  (raw=1.360289522993579)`
- `Implied Sidon upper bound   : sigma <= 1.2125490656  (raw=1.2125490655664239)`
- `Claim check C_1a >= 1.36028952297: PASSED! (exact gap = +2.358e-11)`

### 方式三：红队反例搜索、真实 `[B2026]` 构造回放、8 项突变与回归测试

```bash
python3 src/redteam_c1.py --check_b2026     # 572 个测试密度 + 真实 262,144 阶梯上界构造回放
python3 -O verify_c1_cpp/test_mutation.py  # 8 项人工故障注入（含越界 L_b 与末字节截断）：-O 下双验证器 8/8 拒绝
python3 src/c1_int_sdp.py                  # 10 函数检验 + CVXPY 交叉验证 + K_odd 越界回归测试
```

### 证书 SHA-256 校验值（[`certificates/SHA256SUMS.txt`](certificates/SHA256SUMS.txt)）

- `c1_cert.pkl.gz`: `5cb53238c9ae6bdb652fbb4409324ce9278ba21a16d1046e394a70b04cb285ec`
- `c1_cert_export.bin`: `c936fe5e526aa24a71ec646117479204734aac1e3eacf93b6df1605200dc6357`
