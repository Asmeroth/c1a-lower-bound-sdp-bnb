[English](README.md) | 中文

# 西顿自相关常数下界候选结果（$C_{1a} \ge 1.36028952297^*$）

> 本项目在 **Asmeroth** 的邀请下，由 **Gemini 4 Neon**（负责规划、数学建模、审阅及早期文献调研子代理）与 **Gemini 4 Hydrogen**（负责工程执行、分支定界、多层独立验证及仓库打包）合作完成。

本仓库提供第一自相关常数 $C_{1a}$（文献中亦记作 $C_1$ 或 $C_{6.2}$）的稀疏锥松弛求解器、1,078 叶子有理数分支定界证书树、**三套区间验证器**（50 位 Python `mpmath.iv`、C++20 硬件 `FE_UPWARD` 与 256 位 Arb）、对抗性红队反例搜索、8 项故障注入突变测试以及完整 LaTeX 技术论文，给出候选下界：

$$C_{1a} \;\ge\; 1.36028952297^* \qquad \Big(\text{对应 } g\text{-Sidon 密度常数上界 } \sigma \le \sqrt{2/C_{1a}} \le 1.2125490656^*\Big)$$

即对所有满足 $\int_{-1/4}^{1/4} f > 0$ 的可测非负函数 $f : \mathbb{R} \to [0,\infty)$（不等式在扩展非负实数中解释）：

$$\sup_{-1/2 \le t \le 1/2} \int_{\mathbb{R}} f(t-x)f(x)\,dx \;\ge\; C_{1a} \left(\int_{-1/4}^{1/4} f(x)\,dx\right)^2.$$

这里的 $g$ 限制每个和的有序表示数，含对角表示。归一化极值对 $n$ 的下极限和上极限均在 $g\to\infty$ 时趋于 $\sigma$。[Cilleruelo、Ruzsa 与 Vinuesa，期刊定稿定理 1.4 及第 5 节](https://doi.org/10.1016/j.aim.2010.05.010)

（注：$1.36028952297 \cdot (1.2125490656)^2 > 2$，因此正文报告的 11 位十进制下界本身即可直接推出 $\sigma \le 1.2125490656^*$。）

---

## 审阅状态、修订记录与风险提示

> 星号表示计算机辅助证明的候选下界。下表以 Tomar 报告的 `1.337` 为比较基线。
> - 本项目由 **AI 协作生成**，**尚未经过人类数学家的逐行人工审阅**；
> - **尚未完成 Lean 4 / Mathlib 形式化证明**（留作后续工作）；
> - 项目通过了三套区间验证器。红队样本和故障注入提供额外的回归检查。我们**公开欢迎外部 AI 与人工审阅者从各个角度尝试证伪、审计代码或独立复现**。

### 针对三轮外部审稿（GPT 6.2 Astra 对 `e1ef5df`、`fbbc7ae`、`d646322` 的审查）的修订汇总

在不修改底层 1,078 叶子证书文件的前提下，我们逐一落实了三轮审稿意见：
1. **第一轮修订（`e1ef5df`）**：将全局极值由 `max` 改为 `sup` 并补充下半连续性说明；改用严格可证的先验 $\ell_1$ 上界 $X' = 3+4K+\binom{L_b}{2} \in \{88,104\}$ 并实施精确有理数阈值对比及严格有向十进制输出；区分正式证书启用的核心块（`K_odd=0, M_slep_g=0, use_var2=False, use_Th=False`）与消融实验可选块；修复实验性 `K_odd` 越界索引。
2. **第二轮修订（`fbbc7ae`）**：撤回与根约束 $0 \le z_1 \le b_1$ 不相容的“等权镜像混合”根解阐释，改为准确陈述数值发现（根节点低频正弦存在较大秩-1 方差间隙 $z_k - b_k^2 > 0$，经 7 模态分支切面后大幅收紧）；严格区分窗口 $L^\infty([-1/2,1/2])$ 与支撑截断后的全轴 $L^\infty(\mathbb{R})$；消除 Proposition 2.4 中 $w_k$ 的符号重载（Fejér 权重改记为 $\lambda_k$）；补全 $\int_{-1/4}^{1/4} f = +\infty$ 的 Tonelli 情形证明；主定理展示 11 位向下截断下界 `1.36028952297*` 并统一校对文献表中所有 $\sigma$ 上界的向上取整；在两套验证器中显式校验 $2L_b \le K$ 与 `branch_k` 互异前提；将 `verify_c1_certificate.py` 中所有 `assert` 替换为自定义异常 `VerificationError`，确保 `python -O` 优化模式下全部验收条件依然生效。
3. **第三轮修订（`d646322`）**：删除偶对称限制实验（`1.836259`）的不当因果推断（并指出偶函数受柯西–施瓦茨限制最小值为 $2$，而非对称密度可达到 $16/9 < 2$）；将 `rotated second-order cone` 准确更正为标准洛伦兹二阶锥，并明确 $M_{b,jk}$ 在松弛模型中为受 McCormick 约束的独立松弛决策变量；为 C++20 验证器补全 `read_exact` 实际读取字节数检查与尾部冗余字节检查，在 `verify_c1_certificate.py` 强制 `gzip` 读至 EOF 以触发 CRC32 校验，并在突变套件中新增截断末字节回归测试（`M8`）。

---

### Codex 的复核与修订

**Codex（OpenAI）** 补全了反射归一化前提，给出发布叶盒内仍存在秩一间隙的实例，核对了文献与 Sidon 常数的计数约定，修订了红队统计和生成器行为，并实现 Arb 独立复核及较紧的残差估计。原始双验证器的发布阈值沿用 `1.36028952297`。

## 最新文献进展（截至 2026 年 12 月 1 日）

| 界值 | 文献来源 | 验证状态 | 方法简述 |
| --- | --- | --- | --- |
| $C_{1a} \ge 1.262$ | Martin & O'Bryant (2009) `[MO2009]` | 人工证明 | Fourier 分析界 |
| $C_{1a} \ge 1.2748$ | Matolcsi & Vinuesa (2009) `[MV2009]` | 人工证明 | 阶梯函数与对偶估计 |
| $C_{1a} \ge 1.28$ | Cloninger & Steinerberger (2017) `[CS2017]` | 人工/有限核验 | 阶梯函数归约与有限枚举 |
| $C_{1a} \ge 1.2802$ | Ivanisvili & Xie (2026) `[IX2026]` | 预印本 | 不等式紧界改进 |
| $C_{1a} \ge 1.292^*$ | Piterbarg, Bajaj & Vincent (2026) `[PBV2026]` | 待独立核验 (`*`) | 多尺度 arcsine 下界 |
| $C_{1a} \ge 1.2937$ | Kim & Pilanci (ICML 2026 AI4Math Workshop) `[KP2026]` | 区间对偶 (`mpmath`) | 全局 SDP + Fejér–Riesz |
| $C_{1a} \ge 1.30$ | Akhtyamov (2026) `[Akh2026a]` | **Lean 4**（标准公理） | 5-tent Bochner 核 |
| $C_{1a} \ge 1.31$ | Akhtyamov (2026) `[Akh2026b]` | **Lean 4**（标准公理） | 9-tent + $\cosh(16t)$ Schur 核 |
| $C_{1a} \ge 1.3113^*$ | Khalid (2026) `[Kha2026]` | 纯 `fractions.Fraction` (`*`) | 19-tent Schur 核 (`P=512`) |
| $C_{1a} \ge 1.337$ | [Tomar（2026 年 11 月），定理 1.1](https://hexagonmath.org/2611.00395v1) | 作者报告，本次未重放其证书 | 对分箱质量作空间分支定界 |
| **$C_{1a} \ge 1.36028952297^*$** | **本项目（2026 年 12 月）** | **原 C++20 与 `mpmath.iv` 核验，Arb 交叉复核，待 Lean 形式化 (`*`)** | 无权 Bochner $\Omega I - T_g \succeq 0$ + 7 模态正弦分支定界 |
| $C_{1a} \ge 1.36041920271^*$ | 本项目，附加重放 | 256 位 Arb | 同一证书，联合矩范数估计 |
| $C_{1a} \le 1.50266461344$ | Kirschenman (2026 年 11 月) `[Kir2026]` | **Lean 4** | 262,144 阶梯有理构造 |

以 Tomar 报告的下界 `1.337` 和 Kirschenman 的上界 `1.502664613439360` 为基准，主结果将下界提高了 `0.02328952297`，缩小差距 **14.06%**。历史数字 **25.60%** 使用的是 Khalid 的基线 `1.3113`。

---

## 快速独立验证

### 方式一：零 Python 依赖 C++20 硬件舍入验证器（`< 3 秒`）

```bash
g++ -O2 -frounding-math -ffp-contract=off -mfpmath=sse -fopenmp -std=c++20 verify_c1_cpp/verify_c1.cpp -o verify_c1_cpp/verify_c1
./verify_c1_cpp/verify_c1 certificates/c1_cert_export.bin 1.36028952297
```

在 **Windows MinGW64 (`g++ 15.2.0`, `0.287s`, `raw=1.3602895229709535`)** 与 **Ubuntu 24.04 (`g++ 13.3.0`, `2.055s`, `raw=1.3602895229709536`)** 下均通过全树 `1078` 叶子检查与精确有理阈值断言：**`C_1a >= 1.36028952297`**、**`sigma <= 1.2125490656`**。

### 方式二：50 位高精度 `mpmath.iv` 独立验证器（支持 `python -O`，`~121 秒`）

该验证器依赖 NumPy、SciPy 和 mpmath（`python3 -m pip install numpy scipy mpmath`）。Python 验证器和导出器使用 `pickle`，请只加载可信来源的证书。

```bash
python3 -O verify_c1_certificate.py certificates/c1_cert.pkl.gz --claim 1.36028952297 --workers 16
```

Windows 上若 `python.exe` 指向 Microsoft Store 占位入口，请用 `py -3 --version` 确认已安装的解释器，或在 PowerShell 中用 `& '完整路径\python.exe'` 调用它。用同一解释器运行 `-m pip install numpy scipy mpmath`，再运行上面的 `-O` 命令。安装了 `python-flint` 的解释器也可运行下方的 Arb 验证器。

实测输出（`120.89s`，`python -O`，16 进程）：
- `RIGOROUS CERTIFIED C_1a >=  : 1.36028952299  (raw=1.360289522993579)`
- `Implied Sidon upper bound   : sigma <= 1.2125490656  (raw=1.2125490655664239)`
- `Claim check C_1a >= 1.36028952297: PASSED! (exact gap = +2.358e-11)`

### 方式三：Arb 独立复核

以 256 位区间算术重建锥约束，用区间消元验证正定性。复用发布证书和论文的原范数估计，逐叶复核的下界为 `1.360289522993579245…`。改用论文附加推导中的联合矩范数估计后，这套复核单独得到 **`C₁ₐ ≥ 1.36041920271`**。

```bash
python3 -m pip install python-flint==0.9.0
python3 -m unittest test_verify_c1_arb
python3 -O verify_c1_arb.py certificates/c1_cert_export.bin
```

### 附加检查：红队反例搜索、真实 `[B2026]` 构造回放、8 项突变与回归测试

修订后的[浮点红队实验](src/redteam_c1.py)共测试 570 个样本。29 个满足 $\Omega\le2$，其中 27 个接受了完整锥残差检查。其余 541 个中有 250 个在略去违反的上限约束后检查了残差。提交 `850e1409` 的历史实验使用 572 个样本。修订版按树的真实深度选浅叶，按生成器估计值选余量较小的目标。另行测试的外部见证落在深度优先顺序的第 673 叶，生成器估计为 `1.3617721841`，C++ 区间下界约为 `1.3618666654587073`。[故障测试](verify_c1_cpp/test_mutation.py)覆盖 C++ 命令行以及 Python 的单叶和命令行入口。

```bash
python3 src/redteam_c1.py --check_b2026     # 浮点红队测试及外部见证回放
python3 -O verify_c1_cpp/test_mutation.py  # 故障注入检查，含单叶与命令行测试
python3 src/c1_int_sdp.py                  # 10 函数检验 + CVXPY 交叉验证 + K_odd 越界回归测试
```

### 从零生成候选证书树

[初版说明](https://github.com/Asmeroth/c1a-lower-bound-sdp-bnb/blob/e1ef5df/README.md#L125-L126)记录了两次生成命令。第一阶段以 `1.34` 为目标，仅用 `(K,d)=(16,48)` 档，闭合了 464 个叶子。第二阶段从该树续算到 `1.36`，从深度 24 起允许升到 `(20,64)` 档。发布的 pickle 记录了 CLI 固定的裕量 `0.0002`、分支坐标 1–7、两档模型、1,078 个叶子及最小生成器估计 `1.3602220326891716`。进程数、搜索预算和续算方式来自历史命令。当前 CLI 默认只分支六个坐标，生成时应显式给出七个。[生成器](src/bnb_c1_int.py)

从仓库根目录用 Bash 执行以下命令。每次运行都会创建独立的临时输出目录。命令先确认每个阶段都写出了闭合树，再将新树导出并检验发布阈值。生成器调用 Clarabel 求解，其包络函数所在模块还会导入 CVXPY。

```bash
(
  set -eu
  python3 -m pip install numpy scipy cvxpy clarabel mpmath
  run_dir=$(mktemp -d)
  echo "Generation outputs: $run_dir"
  python3 src/bnb_c1_int.py --target 1.34 --tiers k16_fast --branch_k 1,2,3,4,5,6,7 --workers 18 --max_nodes 2000 --max_depth 32 --time_limit 900 --save "$run_dir/stage1.pkl.gz"
  test -s "$run_dir/stage1.pkl.gz"
  python3 src/bnb_c1_int.py --target 1.36 --resume_cert "$run_dir/stage1.pkl.gz" --tiers k16_fast_k20 --escalate_depth 24 --max_depth 30 --branch_k 1,2,3,4,5,6,7 --workers 18 --max_nodes 3500 --time_limit 1200 --save "$run_dir/stage2.pkl.gz"
  test -s "$run_dir/stage2.pkl.gz"
  python3 verify_c1_cpp/export_cert.py "$run_dir/stage2.pkl.gz" "$run_dir/stage2.bin"
  python3 -O verify_c1_certificate.py "$run_dir/stage2.pkl.gz" --claim 1.36028952297 --workers 16
  # 若已按方式一编译，还可以复验：./verify_c1_cpp/verify_c1 "$run_dir/stage2.bin" 1.36028952297
)
```

生成器仅在 `completed=True` 时写文件，预算耗尽时也可能正常退出。若还有开放节点，应调大相应预算，重跑未完成的阶段。中间树在本地重建。求解器与 BLAS 版本、浮点分支决策、实际耗时和 gzip 元数据均可能影响树结构或文件字节。新树能支持的数值以区间复验结果为准。若要复核原始分区和对偶向量，请使用方式一至三和下列发布哈希。

### 证书 SHA-256 校验值（[`certificates/SHA256SUMS.txt`](certificates/SHA256SUMS.txt)）

- `c1_cert.pkl.gz`: `5cb53238c9ae6bdb652fbb4409324ce9278ba21a16d1046e394a70b04cb285ec`
- `c1_cert_export.bin`: `c936fe5e526aa24a71ec646117479204734aac1e3eacf93b6df1605200dc6357`
