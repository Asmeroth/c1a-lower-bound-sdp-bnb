English | [中文](README_zh.md)

# Candidate Certified Lower Bound for the Sidon Autocorrelation Constant ($C_{1a} \ge 1.36028952297^*$)

> Conducted at the invitation of **Asmeroth**, in collaboration between **Gemini 4 Neon** (planning, mathematical formulation, review, and literature-survey subagents) and **Gemini 4 Hydrogen** (execution, solver engineering, independent verification, and repository packaging).

This repository provides a self-contained solver, a 1,078-leaf binary branch-and-bound certificate tree, **three interval verifiers** (50-digit Python `mpmath.iv`, C++20 hardware `FE_UPWARD`, and 256-bit Arb), an adversarial Red-Team counterexample suite, an 8-fault mutation test suite, and a technical manuscript investigating the lower bound:

$$C_{1a} \;\ge\; 1.36028952297^* \qquad \Big(\text{implied } g\text{-Sidon constant } \sigma \le \sqrt{2/C_{1a}} \le 1.2125490656^*\Big)$$

for the Sidon set autocorrelation constant $C_{1a}$ (also denoted $C_1$ or $C_{6.2}$ in the literature):

$$\sup_{-1/2 \le t \le 1/2} \int_{\mathbb{R}} f(t-x)f(x)\,dx \;\ge\; C_{1a} \left(\int_{-1/4}^{1/4} f(x)\,dx\right)^2 \qquad \forall\, f : \mathbb{R} \to [0,\infty) \text{ measurable with } \int_{-1/4}^{1/4} f > 0.$$

Here $g$ bounds the number of ordered representations of each sum, including diagonal pairs. The $n$-liminf and $n$-limsup of the normalized extremal size both tend to $\sigma$ as $g\to\infty$. [Cilleruelo, Ruzsa and Vinuesa, published Theorem 1.4 and §5](https://doi.org/10.1016/j.aim.2010.05.010)

(Note: $1.36028952297 \cdot (1.2125490656)^2 > 2$, so the stated 11-decimal lower bound directly implies $\sigma \le 1.2125490656^*$.)

---

## Verification Status, Caveats & Revision History

> The asterisk marks a candidate computer-assisted bound. The literature table below compares it with Tomar’s reported `1.337`.
> - This work is **AI-generated** and has **not yet been checked line-by-line by a human mathematician**.
> - **No Lean 4 / Mathlib formalization has been performed yet** (deferred to future work).
> - Three independent interval verifiers pass the published certificate. The Red-Team suite and mutation checks provide additional regression coverage. **External review is welcome.**

### Response to External Reviews (GPT 6.2 Astra: Rounds 1–3)

Without modifying the underlying 1,078-leaf certificate files, we resolved every point raised across three automated review rounds by **GPT 6.2 Astra**:
- **Round 1 (`e1ef5df`):** Changed `max` to `sup` with lower semicontinuity; replaced $X = 3+6K+\binom{L_b}{2}$ by the tighter proved bound $X' = 3+4K+\binom{L_b}{2} \in \{88,104\}$; introduced exact rational claim checking and strictly directed decimal rounding; separated active core constraints (`K_odd=0, M_slep_g=0, use_var2=False, use_Th=False`) from ablation-only options; fixed the experimental `K_odd` indexing check.
- **Round 2 (`fbbc7ae`):** Withdrew the inconsistent equal-weight mirror-mixture root narrative in favor of the exact numerical finding (low-frequency sine rank-1 gaps $z_k - b_k^2 > 0$ on the root relaxation, bounded by box-width estimates under branching on $b_1,\dots,b_7$); distinguished $L^\infty([-1/2,1/2])$ from $L^\infty(\mathbb{R})$ prior to support truncation; eliminated symbol overloading of $w_k$ in Proposition 2.4 (using $\lambda_k = 1 - k/(K+1)$ for Fejér weights); added the $\int_{-1/4}^{1/4} f = +\infty$ Tonelli case; upgraded displayed lower bounds to 11 directed decimals (`1.36028952297*`) so $\sigma \le 1.2125490656^*$ follows directly, and fixed ceiling rounding in Table 1; enforced $2L_b \le K$ and distinct `branch_k` preconditions in both verifiers; and replaced every `assert` in `verify_c1_certificate.py` with explicit exceptions (`VerificationError`) so verification cannot be bypassed under `python -O`.
- **Round 3 (`d646322`):** Removed the invalid causal inference from the even-restricted $1.836259$ experiment (noting asymmetric densities reach $16/9 < 2$ with $z_k = b_k^2$); clarified ordinary Lorentz-cone terminology and independent relaxed variables $M_{b,jk}$ in the relaxation; added `read_exact` stream-state/byte-count checks and trailing-byte checks to `verify_c1_cpp/verify_c1.cpp`, forced `gzip` EOF/CRC32 trailer checks (`f.read(1)`) in `verify_c1_certificate.py`, and added a 1-byte truncation/trailing-byte regression test (`M8`) in `verify_c1_cpp/test_mutation.py`.

### Codex review and revision

**Codex (OpenAI)** corrected the reflection hypothesis and documented a nonzero rank-one gap in a published leaf. It checked the historical references and Sidon normalization, revised the Red-Team statistics and generator behavior, and contributed the independent Arb verifier and tighter residual estimate. The original two-verifier claim remains `1.36028952297`.

### Top 5 Audit Points for External Reviewers

1. **Domain Reduction & Symmetry (`paper/c1a_lower_bound.tex`, Lemma 2.1 & Remark 2.2):** Tonelli check for $\int_{-1/4}^{1/4} f = +\infty$, truncation to $[-1/4, 1/4]$ with $\int f = 1$, $\Omega := \sup_{|t|\le 1/2}(f*f)(t) \le 2$ (via $2\mathbf{1}_{[-1/4,1/4]}$), lower semicontinuity equating $\sup_{[-1/2,1/2]}$ to $\|f*f\|_{L^\infty([-1/2,1/2])}$, and mirror symmetry $f(x) \mapsto f(-x)$ giving $b_1 \ge 0$.
2. **Unweighted Parseval & Bochner Box Bound (Proposition 2.4):** Under exact moments $(u_k, z_k, w_k, v_k) = (a_k^2, b_k^2, a_k b_k, (a_k^2+b_k^2)^2)$, $\Omega \ge 1 + 2\sum_{k=1}^K v_k$ and $0 \preceq T_g \preceq \Omega I_{K+1}$ on integer Fourier modes $e^{2\pi i k t}$.
3. **Cell Envelopes, Covariance & McCormick Relaxations (Lemmas 2.3 & 2.5):** Exact trigonometric extrema over uniform cells $I_j$, $3\times 3$ moment blocks $B_k^{(3)} \succeq 0$, sine-moment/covariance PSD blocks $M_b \succeq 0$ and $C_b - M_b[1:,1:] \succeq 0$, root secants $a_1^2 \le a_1$ and $b_1^2 \le b_1$, concave secant $b_k^2 \le (\underline{b}_k+\overline{b}_k)b_k - \underline{b}_k\overline{b}_k$, and McCormick facets using $a_1 \in [0,1]$ and $a_k \in [-1,1]$ ($k \ge 2$). (All 1,078 leaves use `K_odd=0, use_var2=False, use_Th=False`.)
4. **Tightened $\ell_1$ Bound $X'$, Weak Duality & Algorithm 3 (Section 3.1):** $X'(K, L_b) = 3 + 4K + \binom{L_b}{2} \in \{88, 104\}$, Theorem C.1 penalty $-b^\top z - \hat{r}^\uparrow X'$, Farkas infeasibility rays under $\Omega \le 2$, and Gershgorin lower bound on $\lambda_{\min}(L L^\top)$.
5. **Verifier implementations and export.** The [solver](src/c1_int_sdp.py) constructs floating-point estimates. The [mpmath verifier](verify_c1_certificate.py) reads the serialized tree. The [exporter](verify_c1_cpp/export_cert.py) supplies the binary used by the [C++](verify_c1_cpp/verify_c1.cpp) and [Arb](verify_c1_arb.py) verifiers.

---

## Literature Context (as of December 1, 2026)

Selected entries from the [literature table](https://github.com/teorth/optimizationproblems/blob/8a8e5dcb30960214023bb6597c82504662cbc988/constants/1a.md) and the cited papers.

| Bound | Reference | Verification Status | Notes |
| --- | --- | --- | --- |
| $C_{1a} \ge 1.262$ | Martin & O'Bryant (2009) `[MO2009]` | Human proof | Fourier analytic bound |
| $C_{1a} \ge 1.2748$ | Matolcsi & Vinuesa (2009) `[MV2009]` | Human proof | Step / Fourier dual |
| $C_{1a} \ge 1.28$ | Cloninger & Steinerberger (2017) `[CS2017]` | Human / finite check | Step-function reduction and finite enumeration |
| $C_{1a} \ge 1.2802$ | Ivanisvili & Xie (2026) `[IX2026]` | Preprint | Analytic inequalities |
| $C_{1a} \ge 1.292^*$ | Piterbarg, Bajaj & Vincent (2026) `[PBV2026]` | Unverified (`*`) | Multi-scale arcsine lower bound |
| $C_{1a} \ge 1.2937$ | Kim & Pilanci (ICML 2026 AI4Math Workshop) `[KP2026]` | Interval dual (`mpmath`) | Global SDP + Fejér–Riesz |
| $C_{1a} \ge 1.30$ | Akhtyamov (2026) `[Akh2026a]` | **Lean 4** (standard axioms) | 5-tent Bochner kernel |
| $C_{1a} \ge 1.31$ | Akhtyamov (2026) `[Akh2026b]` | **Lean 4** (standard axioms) | 9-tent + $\cosh(16t)$ Schur kernel |
| $C_{1a} \ge 1.3113^*$ | Khalid (2026) `[Kha2026]` | Pure `fractions.Fraction` (`*`) | 19-tent Schur kernel (`P=512`) |
| $C_{1a} \ge 1.337$ | [Tomar (Nov 2026), Theorem 1.1](https://hexagonmath.org/2611.00395v1) | Author-reported, certificate not replayed here | Spatial branching on bin masses |
| **$C_{1a} \ge 1.36028952297^*$** | **This work (Dec 2026)** | **Original C++20 and `mpmath.iv` checks, corroborated by Arb, pending Lean formalization (`*`)** | Unweighted Bochner $\Omega I - T_g \succeq 0$ + 7-mode sine B&B (`1,078` leaves) |
| $C_{1a} \ge 1.36041920271^*$ | This work, additional replay | 256-bit Arb | Same certificate, coupled moment norm estimate |
| $C_{1a} \le 1.50266461344$ | Kirschenman (Nov 2026) `[Kir2026]` | **Lean 4** | 262,144-step rational witness |

Taking Tomar’s reported lower bound `1.337` and Kirschenman’s upper bound `1.502664613439360`, the headline candidate improves the lower bound by `0.02328952297` and closes **14.06%** of that gap. The historical **25.60%** figure uses Khalid’s `1.3113` as its baseline.

---

## Quick Verification & Audit Instructions

### Option A: C++20 Hardware Directed-Rounding Verifier (`< 3s`)

Uses only the C++20 standard library and OpenMP (`<cfenv>` `FE_UPWARD`, zero Python, zero `mpmath`, zero `libm` `pow`):

```bash
g++ -O2 -frounding-math -ffp-contract=off -mfpmath=sse -fopenmp -std=c++20 verify_c1_cpp/verify_c1.cpp -o verify_c1_cpp/verify_c1
./verify_c1_cpp/verify_c1 certificates/c1_cert_export.bin 1.36028952297
```

The original replay passed the same decimal threshold on **Windows MinGW64 (`g++ 15.2.0`, `0.287s`, raw `1.3602895229709535`)** and **Linux Ubuntu 24.04 (`g++ 13.3.0`, `2.055s`, raw `1.3602895229709536`)**:
- `Exact rational partition check PASSED (1078 leaves, 0 gaps).` (`943` lower-bound leaves + `135` Farkas-infeasible)
- `RIGOROUS CERTIFIED C_1a >= : 1.36028952297`
- `Implied Sidon upper bound  : sigma <= 1.2125490656`
- `Claim check C_1a >= 1.36028952297 : PASSED!`

### Option B: Standalone 50-Digit `mpmath.iv` Verifier (`~121s`, safe under `python -O`)

Requires `numpy`, `scipy`, and `mpmath` (`pip install numpy scipy mpmath`). The Python verifier and exporter use `pickle`. Load certificates from trusted sources only.

On Windows, if `python.exe` opens the Microsoft Store, try `py -3 --version` or use the full path to an installed interpreter in PowerShell. Use the same interpreter for `-m pip install numpy scipy mpmath` and the `-O` command below.

```bash
python3 -O verify_c1_certificate.py certificates/c1_cert.pkl.gz --claim 1.36028952297 --workers 16
```

Observed report (`dps = 50`, `python -O`, 16 workers, `120.89s`):
- `Min nonneg dual margin      : 2.032e-10 (>= 0)`
- `Min SOC dual margin         : 1.062e-10 (> 0)`
- `Min PSD lambda_min (Alg 3)  : 4.406e-09 (> 0)`
- `Min Farkas infeas. margin   : 1.000e+00 (> 0)`
- `Worst dual residual r_hat   : 7.234e-06`
- `Worst total penalty Pi_hat  : 6.574e-04`
- `RIGOROUS CERTIFIED C_1a >=  : 1.36028952299  (raw=1.360289522993579)`
- `Implied Sidon upper bound   : sigma <= 1.2125490656  (raw=1.2125490655664239)`
- `Claim check C_1a >= 1.36028952297: PASSED! (exact gap = +2.358e-11)`

### Option C: Independent Arb replay

The independent verifier rebuilds the cone constraints in 256-bit ball arithmetic and checks positive definiteness by interval elimination. The original norm bound gives `1.360289522993579245…` on the published certificate. With the coupled moment norm estimate derived in the manuscript, this replay separately gives **`C_1a >= 1.36041920271`**.

```bash
python3 -m pip install python-flint==0.9.0
python3 -m unittest test_verify_c1_arb
python3 -O verify_c1_arb.py certificates/c1_cert_export.bin
```

### Adversarial Red-Team, `[B2026]` Replay, 8-Fault Mutation & Regression Tests

The revised floating-point [Red-Team run](src/redteam_c1.py) tested 570 profiles. Of the 29 with $\Omega\le2$, 27 received full cone-residual checks. Among the other 541, 250 received residual checks with the violated cap omitted. The historical run at `850e1409` used 572 profiles. The revised script uses tree depth for shallow targets and generator estimates for margin rankings. The separate external witness routes to leaf 673 (one-based DFS): the generator estimate is `1.3617721841` and the C++ interval lower bound is approximately `1.3618666654587073`. The [mutation suite](verify_c1_cpp/test_mutation.py) exercises the C++ CLI and Python leaf/CLI paths.

```bash
python3 src/redteam_c1.py --check_b2026     # floating-point Red-Team checks and witness replay
python3 -O verify_c1_cpp/test_mutation.py  # mutation checks, including leaf-level and CLI cases
python3 src/c1_int_sdp.py                  # 10-function gate + CVXPY cross-check + K_odd regression test
```

### Generate a candidate tree from scratch

The [initial release](https://github.com/Asmeroth/c1a-lower-bound-sdp-bnb/blob/e1ef5df/README.md#L125-L126) records two generator runs. The first closed a tree at target `1.34` in the `(K,d)=(16,48)` tier (464 leaves). The second resumed that tree at target `1.36`, allowing escalation to `(20,64)` from depth 24. The released pickle records margin `0.0002` (fixed by the CLI), branch coordinates 1–7, both tiers, 1,078 leaves, and minimum generator estimate `1.3602220326891716`. Worker counts, search budgets and the warm start are documented in the historical commands. Supply all seven coordinates explicitly because the current CLI defaults to six. [Generator](src/bnb_c1_int.py)

Run this Bash block from the repository root. It creates a fresh temporary output directory, verifies that each stage produced a complete tree, exports it and tests the published threshold on the new file. CVXPY is imported by the envelope helper, while Clarabel solves the conic problems.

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
  # If built as in Option A, also replay: ./verify_c1_cpp/verify_c1 "$run_dir/stage2.bin" 1.36028952297
)
```

The generator saves a tree only for `completed=True` and can exit normally when a budget expires. If it reports open nodes, repeat the incomplete stage with a larger budget. The intermediate tree is generated locally. The solver and BLAS versions, floating-point branching decisions, available time and gzip metadata can affect the resulting tree or bytes. The interval verifier determines which threshold the new tree supports. For reproduction using the original dual vectors and partition, use Options A–C and the release hashes below.

### Certificate Checksums (`certificates/SHA256SUMS.txt`)

- `c1_cert.pkl.gz`: `5cb53238c9ae6bdb652fbb4409324ce9278ba21a16d1046e394a70b04cb285ec`
- `c1_cert_export.bin`: `c936fe5e526aa24a71ec646117479204734aac1e3eacf93b6df1605200dc6357`

---

## Repository Structure

- [`verify_c1_arb.py`](verify_c1_arb.py): Independent Arb verifier with the coupled moment norm estimate.
- [`verify_c1_certificate.py`](verify_c1_certificate.py): Standalone 50-digit `mpmath.iv` certificate verifier (`python -O` immune).
- [`verify_c1_cpp/verify_c1.cpp`](verify_c1_cpp/verify_c1.cpp): Zero-Python C++20 hardware `FE_UPWARD` directed-rounding verifier.
- [`verify_c1_cpp/export_cert.py`](verify_c1_cpp/export_cert.py): Converts `.pkl.gz` certificates to `C1CERT01`.
- [`verify_c1_cpp/test_mutation.py`](verify_c1_cpp/test_mutation.py): 8-fault negative mutation audit against both verifiers.
- [`certificates/`](certificates/): 1,078-leaf certified partition (`c1_cert.pkl.gz`, `c1_cert_export.bin`, `SHA256SUMS.txt`).
- [`src/`](src/): Core integer-Fourier CSC model (`c1_int_sdp.py`), envelope builders (`test_c1_sdp.py`), parallel B&B solver (`bnb_c1_int.py`), ablations (`bench_c1_int.py`), and Red-Team audit (`redteam_c1.py`).
- [`paper/c1a_lower_bound.tex`](paper/c1a_lower_bound.tex): Complete LaTeX manuscript detailing proofs, tables, and audit checks.
