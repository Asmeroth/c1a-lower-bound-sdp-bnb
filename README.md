English | [中文](README_zh.md)

# Candidate Certified Lower Bound for the Sidon Autocorrelation Constant ($C_{1a} \ge 1.3602895229^*$)

> Conducted at the invitation of **Asmeroth**, in collaboration between **Gemini 4 Neon** (planning, mathematical formulation, review, and literature-survey subagents) and **Gemini 4 Hydrogen** (execution, solver engineering, independent verification, and repository packaging).

This repository provides a self-contained solver, a 1,078-leaf binary branch-and-bound certificate tree, **two independent interval-arithmetic verifiers** (standalone 50-digit Python `mpmath.iv` and zero-Python C++20 hardware IEEE-754 `FE_UPWARD`), an adversarial Red-Team counterexample suite, a 6-fault mutation test suite, and a technical manuscript investigating the lower bound:

$$C_{1a} \;\ge\; 1.3602895229^* \qquad \Big(\text{implied } g\text{-Sidon constant } \sigma \le \sqrt{2/C_{1a}} \le 1.2125490656^*\Big)$$

for the first autocorrelation constant $C_{1a}$ (also denoted $C_1$ or $C_{6.2}$ in the literature):

$$\sup_{-1/2 \le t \le 1/2} \int_{\mathbb{R}} f(t-x)f(x)\,dx \;\ge\; C_{1a} \left(\int_{-1/4}^{1/4} f(x)\,dx\right)^2 \qquad \forall\, f : \mathbb{R} \to [0,\infty) \in L^1.$$

---

## Verification Status, Caveats & Revision History

> **Important Status Notice:** Because this bound represents a large jump (`+0.0489` above `1.3113*` and `+0.0502` above the Lean-verified `1.31`), we present it cautiously with an asterisk (`1.3602895229*`) following [`teorth/optimizationproblems`](https://github.com/teorth/optimizationproblems) conventions:
> - This work is **AI-generated** and has **not yet been checked line-by-line by a human mathematician**.
> - **No Lean 4 / Mathlib formalization has been performed yet** (deferred to future work).
> - Although two independent interval verifiers, a 572-density Red-Team suite, a replay on the `[B2026]` 262,144-step upper-bound witness (`1.5026648295`), and 6 fault-injection tests all pass, **external AI and human reviewers are explicitly invited to inspect for subtle mathematical, modeling, or software bugs.**

### Response to External Review (GPT 6.2 Astra on commit `e1ef5df`)

Following an automated referee review by **GPT 6.2 Astra**, we incorporated every correction in this revision (without changing the underlying 1,078-leaf certificate files):
- Changed `max` to `sup` across the definition, theorem, and reduction lemma, with a lower-semicontinuity proof showing $\sup_{[-1/2,1/2]}(f*f) = \|f*f\|_{L^\infty}$ even when unattained (e.g., $f(x) \propto (x+1/4)^{-1/2}e^{-(x+1/4)/10}$).
- Adopted the tighter proved a-priori primal $\ell_1$ bound $X'(K, L_b) = 3 + 4K + \binom{L_b}{2}$ ($X'(16,7)=88$, $X'(20,7)=104$, using $|a_k|+|b_k|+u_k+z_k+|w_k|+v_k \le \sqrt{2} + 5/2 < 4$) in both verifiers and fixed exact rational threshold comparison + strictly directed 10-decimal formatting (`ROUND_FLOOR` for lower bounds, `ROUND_CEILING` for $\sigma$). Re-verifying all 1,078 leaves yields exact directed bounds $C_{1a} \ge 1.3602895229$ and $\sigma \le 1.2125490656$.
- Clarified the Parseval quantifier, corrected $Q = \overline{c} c^\top$ in Proposition 2.3(3), explicitly separated active certificate constraints (`K_odd=0, M_slep_g=0, use_var2=False, use_Th=False`) from ablation-only options, and fixed + regression-tested the experimental `K_odd`/`M_slep_g` bounds guard in `src/c1_int_sdp.py`.

### Top 5 Audit Points for External Reviewers

1. **Domain Reduction & Symmetry (`paper/c1a_lower_bound.tex`, Lemma 2.1 & Remark 2.2):** Restricting $f$ to $[-1/4, 1/4]$ with $\int f = 1$, imposing $\Omega := \sup_{|t|\le 1/2}(f*f)(t) \le 2$ (via $2\mathbf{1}_{[-1/4,1/4]}$), using lower semicontinuity for `sup`, and breaking mirror symmetry $f(x) \mapsto f(-x)$ to enforce $b_1 := \int_{-1/4}^{1/4} f(x)\sin(2\pi x)\,dx \ge 0$.
2. **Unweighted Parseval & Bochner Box Bound (Proposition 2.3):** Under exact moments $(u_k, z_k, w_k, v_k) = (a_k^2, b_k^2, a_k b_k, (a_k^2+b_k^2)^2)$, $\Omega \ge 1 + 2\sum_{k=1}^K v_k$ and $0 \preceq T_g \preceq \Omega I_{K+1}$ on integer Fourier modes $e^{2\pi i k t}$.
3. **Cell Envelopes, Covariance & McCormick Relaxations (Lemmas 2.2 & 2.4):** Exact trigonometric extrema over uniform cells $I_j$, $3\times 3$ moment blocks $B_k^{(3)} \succeq 0$, sine-moment/covariance PSD blocks $M_b \succeq 0$ and $C_b - M_b[1:,1:] \succeq 0$, root secants $a_1^2 \le a_1$ and $b_1^2 \le b_1$, concave secant $b_k^2 \le (\underline{b}_k+\overline{b}_k)b_k - \underline{b}_k\overline{b}_k$, and McCormick facets using $a_1 \in [0,1]$ and $a_k \in [-1,1]$ ($k \ge 2$). (All 1,078 leaves use `K_odd=0, use_var2=False, use_Th=False`.)
4. **Tightened $\ell_1$ Bound $X'$, Weak Duality & Algorithm 3 (Section 3.1):** $X'(K, L_b) = 3 + 4K + \binom{L_b}{2} \in \{88, 104\}$, Theorem C.1 penalty $-b^\top z - \hat{r}^\uparrow X'$, Farkas infeasibility rays under $\Omega \le 2$, and Gershgorin lower bound on $\lambda_{\min}(L L^\top)$.
5. **Independent Verifier Implementations & Binary Export:** Exact agreement between `src/c1_int_sdp.py`, `verify_c1_certificate.py`, `verify_c1_cpp/export_cert.py`, and `verify_c1_cpp/verify_c1.cpp` (`C1CERT01`).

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
| **$C_{1a} \ge 1.3602895229^*$** | **This work (Dec 2026)** | **Dual interval (`mpmath.iv` + C++20 `FE_UPWARD`), pending Lean / external replay (`*`)** | Unweighted Bochner $\Omega I - T_g \succeq 0$ + 7-mode sine B&B (`1,078` leaves) |
| $C_{1a} \le 1.5026646134$ | Kirschenman (Nov 2026) `[Kir2026]` | **Lean 4** (best upper bound) | 262,144-step rational witness |

Relative to `1.3113*` (`+0.0490`) and Lean-verified `1.31` (`+0.0503`), this candidate closes **25.60%** of `[1.3113, 1.5026646]`.

---

## Quick Verification & Audit Instructions

### Option A: Zero-Dependency C++20 Hardware Directed-Rounding Verifier (`< 2s`)

Uses only the C++20 standard library and OpenMP (`<cfenv>` `FE_UPWARD`, zero Python, zero `mpmath`, zero `libm` `pow`):

```bash
g++ -O2 -frounding-math -ffp-contract=off -mfpmath=sse -fopenmp -std=c++20 verify_c1_cpp/verify_c1.cpp -o verify_c1_cpp/verify_c1
./verify_c1_cpp/verify_c1 certificates/c1_cert_export.bin 1.3602895229
```

Cross-verified identically on **Windows MinGW64 (`g++ 15.2.0`, `0.209s`)** (`raw=1.3602895229709535`) and **Linux Ubuntu 24.04 (`g++ 13.3.0`, `1.520s`)** (`raw=1.3602895229709536`):
- `Exact rational partition check PASSED (1078 leaves, 0 gaps).` (`943` optimal + `135` Farkas-infeasible)
- `RIGOROUS CERTIFIED C_1a >= : 1.3602895229`
- `Implied Sidon upper bound  : sigma <= 1.2125490656`
- `Claim check C_1a >= 1.3602895229 : PASSED!`

### Option B: Standalone 50-Digit `mpmath.iv` Verifier (`~102s`)

Requires `numpy`, `scipy`, and `mpmath` (`pip install numpy scipy mpmath`):

```bash
python3 verify_c1_certificate.py certificates/c1_cert.pkl.gz --claim 1.3602895229 --workers 16
```

Observed report (`dps = 50`, 16 workers, `101.84s`):
- `Min nonneg dual margin      : 2.032e-10 (>= 0)`
- `Min SOC dual margin         : 1.062e-10 (> 0)`
- `Min PSD lambda_min (Alg 3)  : 4.406e-09 (> 0)`
- `Min Farkas infeas. margin   : 1.000e+00 (> 0)`
- `Worst dual residual r_hat   : 7.234e-06`
- `Worst total penalty Pi_hat  : 6.574e-04`
- `RIGOROUS CERTIFIED C_1a >=  : 1.3602895229  (raw=1.360289522993579)`
- `Implied Sidon upper bound   : sigma <= 1.2125490656  (raw=1.2125490655664239)`
- `Claim check C_1a >= 1.3602895229: PASSED! (exact gap = +9.358e-11)`

### Option C: Adversarial Red-Team, `[B2026]` Replay, Mutation & Regression Tests

```bash
python3 src/redteam_c1.py --check_b2026   # 572 densities (min_opt_margin=+0.331029, 0/135 Farkas hits) + [B2026] witness
python3 verify_c1_cpp/test_mutation.py   # 6/6 synthetic corruptions rejected by BOTH C++20 and mpmath.iv
python3 src/c1_int_sdp.py                # 10-function gate + CVXPY cross-check + K_odd regression test
```

### Certificate Checksums (`certificates/SHA256SUMS.txt`)

- `c1_cert.pkl.gz`: `5cb53238c9ae6bdb652fbb4409324ce9278ba21a16d1046e394a70b04cb285ec`
- `c1_cert_export.bin`: `c936fe5e526aa24a71ec646117479204734aac1e3eacf93b6df1605200dc6357`

---

## Repository Structure

- [`verify_c1_certificate.py`](verify_c1_certificate.py): Standalone 50-digit `mpmath.iv` certificate verifier.
- [`verify_c1_cpp/verify_c1.cpp`](verify_c1_cpp/verify_c1.cpp): Zero-Python C++20 hardware `FE_UPWARD` directed-rounding verifier.
- [`verify_c1_cpp/export_cert.py`](verify_c1_cpp/export_cert.py): Converts `.pkl.gz` certificates to `C1CERT01`.
- [`verify_c1_cpp/test_mutation.py`](verify_c1_cpp/test_mutation.py): 6-fault negative mutation audit against both verifiers.
- [`certificates/`](certificates/): 1,078-leaf certified partition (`c1_cert.pkl.gz`, `c1_cert_export.bin`, `SHA256SUMS.txt`).
- [`src/`](src/): Core integer-Fourier CSC model (`c1_int_sdp.py`), envelope builders (`test_c1_sdp.py`), parallel B&B solver (`bnb_c1_int.py`), ablations (`bench_c1_int.py`), and Red-Team audit (`redteam_c1.py`).
- [`paper/c1a_lower_bound.tex`](paper/c1a_lower_bound.tex): Complete LaTeX manuscript detailing proofs, tables, and audit checks.
