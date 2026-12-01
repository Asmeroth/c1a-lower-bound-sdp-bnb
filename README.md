English | [中文](README_zh.md)

# Candidate Certified Lower Bound for the Sidon Autocorrelation Constant ($C_{1a} \ge 1.3602220425^*$)

> Conducted at the invitation of **Asmeroth**, in collaboration between **Gemini 4 Neon** (planning, mathematical formulation, review, and literature-survey subagents) and **Gemini 4 Hydrogen** (execution, solver engineering, independent verification, and repository packaging).

This repository provides a self-contained solver, a 1,078-leaf binary branch-and-bound certificate tree, **two independent interval-arithmetic verifiers** (standalone 50-digit Python `mpmath.iv` and zero-Python C++20 hardware IEEE-754 `FE_UPWARD`), an adversarial Red-Team counterexample suite, a 6-fault mutation test suite, and a technical manuscript investigating the lower bound:

$$C_{1a} \;\ge\; 1.3602220425^* \qquad \Big(\text{implied } g\text{-Sidon constant } \sigma \le \sqrt{2/C_{1a}} \le 1.2125791424^*\Big)$$

for the first autocorrelation constant $C_{1a}$ (also denoted $C_1$ or $C_{6.2}$ in the literature):

$$\max_{-1/2 \le t \le 1/2} \int_{\mathbb{R}} f(t-x)f(x)\,dx \;\ge\; C_{1a} \left(\int_{-1/4}^{1/4} f(x)\,dx\right)^2 \qquad \forall\, f : \mathbb{R} \to [0,\infty).$$

---

## Verification Status, Caveats & Audit Checklist

> **Important Status Notice:** Because this bound represents a large jump (`+0.0489` above `1.3113*` and `+0.0502` above the Lean-verified `1.31`), we present it cautiously with an asterisk (`1.3602220425*`) following [`teorth/optimizationproblems`](https://github.com/teorth/optimizationproblems) conventions:
> - This work is **AI-generated** and has **not yet been checked line-by-line by a human mathematician**.
> - **No Lean 4 / Mathlib formalization has been performed yet** (deferred to future work).
> - Although two independent interval verifiers, a 572-density Red-Team suite, a replay on the `[B2026]` 262,144-step upper-bound witness (`1.5026648295`), and 6 fault-injection tests all pass, **external AI and human reviewers are explicitly invited to inspect for subtle mathematical, modeling, or software bugs.**

### Top 5 Audit Points for External Reviewers

If you are auditing this result for potential flaws or preparing an independent replay, we recommend checking these five critical links first:

1. **Domain Reduction & Symmetry (`paper/c1a_lower_bound.tex`, Lemma 2.1):** Restricting $f$ to $[-1/4, 1/4]$ with $\int f = 1$, imposing $\Omega := \|f*f\|_\infty \le 2$ (using the boxcar $2\mathbf{1}_{[-1/4,1/4]}$), and breaking mirror symmetry $f(x) \mapsto f(-x)$ to enforce $b_1 := \int_{-1/4}^{1/4} f(x)\sin(2\pi x)\,dx \ge 0$.
2. **Unweighted Parseval & Bochner Box Bound (Proposition 2.3):** $\Omega \ge 1 + 2\sum_{k=1}^K (a_k^2 + b_k^2)^2$ and $0 \preceq T_g \preceq \Omega I_{K+1}$ on integer Fourier modes $e^{2\pi i k t}$ using exact periodic orthogonality on $[-1/2, 1/2]$ when $\operatorname{supp}(f) \subseteq [-1/4, 1/4] \implies \operatorname{supp}(f*f) \subseteq [-1/2, 1/2]$.
3. **Cell Envelopes, Covariance & McCormick Relaxations (Lemmas 2.2 & 2.4):** Exact trigonometric extrema over uniform cells $I_j$, $3\times 3$ / $2\times 2$ blocks, sine-moment/covariance PSD blocks $M_b \succeq 0$ and $C_b - M_b[1:,1:] \succeq 0$, root secants $a_1^2 \le a_1$ and $b_1^2 \le b_1$, concave secant $b_k^2 \le (\underline{b}_k+\overline{b}_k)b_k - \underline{b}_k\overline{b}_k$, and McCormick facets using $a_1 \in [0,1]$ and $a_k \in [-1,1]$ ($k \ge 2$).
4. **A-Priori $\ell_1$ Bound, Weak Duality & Algorithm 3 (Section 3.1):** Exact integer bound $\|x^*\|_1 \le X(K, L_b) = 3 + 6K + L_b(L_b-1)/2$ (`120` at `K=16, L_b=7`; `144` at `K=20, L_b=7`), Theorem C.1 penalty $-b^\top z - \hat{r}^\uparrow X$, Farkas infeasibility check ($-\hat{b}^\top z - \hat{r}_0^\uparrow X > 0$ under $\Omega \le 2$), and Gershgorin lower bound on $\lambda_{\min}(L L^\top)$ in Algorithm 3.
5. **Independent Verifier Implementations & Binary Export:** Exact agreement between `src/c1_int_sdp.py`, `verify_c1_certificate.py`, `verify_c1_cpp/export_cert.py`, and `verify_c1_cpp/verify_c1.cpp` (especially IEEE-754 `FE_UPWARD`, Machin/Taylor trigonometric bounds, and row ordering in `C1CERT01`).

---

## Literature Context (as of December 1, 2026)

Aligned with [`teorth/optimizationproblems/constants/1a.md`](https://github.com/teorth/optimizationproblems/blob/main/constants/1a.md):

| Bound | Reference | Verification Status | Notes |
| --- | --- | --- | --- |
| $C_{1a} \ge 1.262$ | Martin & O'Bryant (2009) `[MO2009]` | Human proof | Fourier analytic bound |
| $C_{1a} \ge 1.2748$ | Matolcsi & Vinuesa (2009) `[MV2009]` | Human proof | Step / Fourier dual |
| $C_{1a} \ge 1.28$ | Cloninger & Steinerberger (2017) `[CS2017]` | Human / finite check | Finite trigonometric dual |
| $C_{1a} \ge 1.2802$ | Ivanisvili & Xie (2026) `[IX2026]` | Preprint | Grokability in five inequalities |
| $C_{1a} \ge 1.292^*$ | Piterbarg, Bajaj & Vincent (2026) `[PBV2026]` | Unverified (`*`) | Multi-scale arcsine lower bound |
| $C_{1a} \ge 1.2937$ | Kim & Pilanci (ICML 2026) `[KP2026]` | Interval dual (`mpmath`) | Global SDP + Fejér–Riesz |
| $C_{1a} \ge 1.30$ | Akhtyamov (2026) `[Akh2026a]` | **Lean 4** (standard axioms) | 5-tent Bochner kernel |
| $C_{1a} \ge 1.31$ | Akhtyamov (2026) `[Akh2026b]` | **Lean 4** (standard axioms) | 9-tent + $\cosh(16t)$ Schur kernel |
| $C_{1a} \ge 1.3113^*$ | Khalid (2026) `[Kha2026]` | Pure `fractions.Fraction` (`*`) | 19-tent Schur kernel (`P=512`) |
| **$C_{1a} \ge 1.3602220425^*$** | **This work (Dec 2026)** | **Dual interval (`mpmath.iv` + C++20 `FE_UPWARD`), pending Lean / external replay (`*`)** | Unweighted Bochner $\Omega I - T_g \succeq 0$ + 7-mode sine B&B (`1,078` leaves) |
| $C_{1a} \le 1.5026646134$ | Kirschenman (Nov 2026) `[Kir2026]` | **Lean 4** (best upper bound) | 262,144-step rational witness |

Relative to the previous best unverified bound `1.3113*` (`+0.0489`) and the best Lean-verified lower bound `1.31` (`+0.0502`), this candidate closes **25.57%** of the remaining interval `[1.3113, 1.5026646]`. Structural inspection shows that real near-extremal constructions such as `[B2026]` (`||f*f||_inf = 1.5026648295`, 262,144 steps) exhibit strongly asymmetric sine moments (`b_1..b_7 = [0.161, 0.228, 0.087, -0.182, -0.282, -0.113, 0.037]`), explaining why unbranched global relaxations stall on 50–50 mirror mixtures whose odd sine moments cancel.

---

## Quick Verification & Audit Instructions

### Option A: Zero-Dependency C++20 Hardware Directed-Rounding Verifier (`< 2s`)

Uses only the C++20 standard library and OpenMP (`<cfenv>` `FE_UPWARD`, zero Python, zero `mpmath`, zero `libm` `pow`):

```bash
g++ -O2 -frounding-math -ffp-contract=off -mfpmath=sse -fopenmp -std=c++20 verify_c1_cpp/verify_c1.cpp -o verify_c1_cpp/verify_c1
./verify_c1_cpp/verify_c1 certificates/c1_cert_export.bin
```

Cross-verified on **Windows MinGW64 (`g++ 15.2.0`, `0.21s`, `C_1 >= 1.3602220424`)** and **Linux Ubuntu 24.04 (`g++ 13.3.0`, `1.39s`, `C_1 >= 1.3602220425`)**:
- `Exact rational partition check PASSED (1078 leaves, 0 gaps).` (`943` optimal + `135` Farkas-infeasible)
- `Min PSD lambda_min (Alg 3) : 9.974e-11 (> 0)` / `9.975e-11 (> 0)`
- `Min Farkas infeas. margin  : 1.000e+00 (> 0)`

### Option B: Standalone 50-Digit `mpmath.iv` Verifier (`~97s`)

Requires `numpy`, `scipy`, and `mpmath` (`pip install numpy scipy mpmath`):

```bash
python3 verify_c1_certificate.py certificates/c1_cert.pkl.gz --claim 1.36 --workers 16
```

### Option C: Adversarial Red-Team & `[B2026]` Real-Witness Replay

```bash
python3 src/redteam_c1.py --check_b2026
```

Audits `572` diverse and Powell-optimized analytical densities (`0` constraint violations `<= 1.110e-15`, `0 / 135` Farkas penetrations, `min ||f*f||_inf = 1.6978235197`, minimum optimal-leaf margin `+0.331029`), plus replays the published 262,144-step `[B2026]` witness (`||f*f||_inf = 1.5026648295`, exact CSC `max_viol < 1e-13`, landing in optimal leaf `L_cert = 1.3617721841` with positive margin `+0.140893`).

### Option D: 6-Fault Mutation Test & Analytical Soundness Gate

```bash
python3 verify_c1_cpp/test_mutation.py   # 6/6 synthetic corruptions rejected by BOTH C++20 and mpmath.iv
python3 src/c1_int_sdp.py                # 10-function primal gate (max_viol ~ 2.2e-16) + CVXPY cross-check
```

### Certificate Checksums (`certificates/SHA256SUMS.txt`)

- `c1_cert.pkl.gz`: `5cb53238c9ae6bdb652fbb4409324ce9278ba21a16d1046e394a70b04cb285ec`
- `c1_cert_export.bin`: `c936fe5e526aa24a71ec646117479204734aac1e3eacf93b6df1605200dc6357`

---

## Repository Structure

- [`verify_c1_certificate.py`](verify_c1_certificate.py): Standalone 50-digit `mpmath.iv` certificate verifier.
- [`verify_c1_cpp/verify_c1.cpp`](verify_c1_cpp/verify_c1.cpp): Zero-Python C++20 hardware `FE_UPWARD` directed-rounding verifier.
- [`verify_c1_cpp/export_cert.py`](verify_c1_cpp/export_cert.py): Converts `.pkl.gz` certificates to the `C1CERT01` binary format.
- [`verify_c1_cpp/test_mutation.py`](verify_c1_cpp/test_mutation.py): 6-fault negative mutation audit against both verifiers.
- [`certificates/`](certificates/): 1,078-leaf certified partition (`c1_cert.pkl.gz`, `c1_cert_export.bin`, `SHA256SUMS.txt`).
- [`src/c1_int_sdp.py`](src/c1_int_sdp.py): Direct sparse Clarabel CSC conic model (`C1IntConicModel`), analytical soundness gate, and CVXPY cross-check.
- [`src/test_c1_sdp.py`](src/test_c1_sdp.py): Exact analytical interval-envelope builders and reference CVXPY prototype.
- [`src/bnb_c1_int.py`](src/bnb_c1_int.py): Parallel adaptive sine-mode branch-and-bound solver.
- [`src/bench_c1_int.py`](src/bench_c1_int.py): Root-box ablation and scaling benchmark script.
- [`src/redteam_c1.py`](src/redteam_c1.py): Adversarial Red-Team search and optional `--check_b2026` witness replay.
- [`paper/c1a_lower_bound.tex`](paper/c1a_lower_bound.tex): Complete LaTeX manuscript detailing proofs, tables, and audit checks.

---

## Reproducing the Certificate from Scratch

```bash
pip install -r requirements.txt
python3 src/c1_int_sdp.py
python3 src/bnb_c1_int.py --target 1.34 --tiers k16_fast --branch_k 1,2,3,4,5,6,7 --workers 18 --max_nodes 2000 --time_limit 900 --save certificates/c1_cert_134.pkl.gz
python3 src/bnb_c1_int.py --target 1.36 --resume_cert certificates/c1_cert_134.pkl.gz --tiers k16_fast_k20 --escalate_depth 24 --max_depth 30 --branch_k 1,2,3,4,5,6,7 --workers 18 --max_nodes 3500 --time_limit 1200 --save certificates/c1_cert.pkl.gz
python3 verify_c1_cpp/export_cert.py certificates/c1_cert.pkl.gz certificates/c1_cert_export.bin
```
