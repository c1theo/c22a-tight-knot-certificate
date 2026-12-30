# [RETRACTED] Certified Uniform Lower Bound $C_{22a} \ge \frac{3069}{500} = 6.138$

> **RETRACTED (30 Dec 2026):** This claimed lower bound ($C_{22a} \ge 3069/500 = 6.138$, previously merged in `teorth/optimizationproblems` PR `#1529` as `[Col2026-22a]`) is **invalid** and has been retracted following [teorth/optimizationproblems#1641](https://github.com/teorth/optimizationproblems/issues/1641) (reported by Andrew Adams Schoen).
>
> **Root cause:** Both `verify_c22a_v1.py` (`v1_build_W_exact`, lines 861-885) and `verify_c22a_v2.py` (`q2_build_W_table`, lines 925-951) inherited the `[Tir2026-22a-v3]` tube-transform coefficient bug: they projected $(1 - u^2)^n$ onto $P_{2\ell}(u)$ instead of projecting $q_n(u) = (1 - u^2)^n + 2nu \int_0^u (1 - t^2)^{n-1}\,dt$ onto $P_\ell(2u^2 - 1)$. Under the corrected expansion (which yields $W_{0,0} = 1$, $W_{0,1} = -3/4$, $W_{1,1} = -1/4$ and satisfies the closed-circle check at $u = 0$), the certificate `cert_c22a_col2026.json` ($M_s = 251/50$, $a = 6359/10000$, $c_{1,\mathrm{sub}} = 471/500$, $c_{2,\mathrm{sub}} = 0$) fails immediately:
> - At $k = 1$: $w_0(1) \approx 0.822101$, $\alpha(1) \approx 0.880101$, $\hat{h}(1) \approx 4.951261$; constant-mode $\mathrm{LHS} \approx 9.994431 < 11.401176 \approx \mathrm{RHS}$ (margin $-1.406746$); full $D_{\mathrm{eff}}(1) \approx 0.652442$, $\mathrm{LHS} \approx 9.648274 < 11.401176$ (margin $-1.752903$).
> - Across $k \in (0, k_0)$ ($k_0 \approx 3.932113$): $F(k)$ turns negative by $k \approx 0.0006$ and $D_{\mathrm{eff}}(k)$ turns negative by $k \approx 2.2881$.
>
> All original files and commit `34333b2` are preserved unmodified below as a transparent audit record. Thank you to Andrew Adams Schoen and Terence Tao for catching and flagging this error.

---

## Original README (Archived for Audit Transparency)

## Theorem

Under the unit tube-radius convention for ropelength $\operatorname{Rop}(K)$ (entry `22a` of `teorth/optimizationproblems`, following `[CKS2002]` and `[VK2026]`), every nontrivial knot or finite link $K$ with minimal crossing number $C(K)$ satisfies

$$\operatorname{Rop}(K) \ge \frac{3069}{500}\,C(K)^{3/4} = 6.138\,C(K)^{3/4}.$$

This improves the live uniform lower bound $C_{22a} \ge \frac{766}{125} = 6.128$ (`[Tir2026-22a-v3]`, certified `6.128546`) by $+\frac{1}{100} = +0.010$ without external small-crossing ropelength bounds beyond classical Fary-Milnor / Fenchel ($L \ge 4\pi$).

## Mathematical Mechanism of Improvement

Within the exact 3D Fourier flat-tube / Sherman-Morrison / multi-scale Gaussian convolution virial / moving-average Fary-Milnor framework of `[VK2026]`, `[Tir2026-22a-v2]`, and `[Tir2026-22a-v3]`, a single-package certificate valid for all $R = (3L/4)^{1/3} \ge R_{\min}$ yields a uniform crossing-number upper bound

$$4\pi\,C(K) \le g(R) := M R^4 + b R^3 + t R^2 - d + e \exp(-4 s_2 R^2),$$

and hence a uniform ropelength-to-crossing ratio

$$\frac{L}{C(K)^{3/4}} \ge \frac{4}{3}\left(\frac{4\pi}{g(R)/R^4}\right)^{3/4} \qquad \forall R \ge R_{\mathrm{cut3}},$$

combined with short-radius exclusion ($C(K) \ge 3 \implies R > R_{\mathrm{cut3}}$ via $g(R_{\mathrm{cut3}}) < 12\pi$) and the $C(K) = 2$ Hopf-link check $(4\pi)^4 > (3069/500)^4 \cdot 8$.

Four coupled upgrades produce the $+0.010$ uniform advance from $6.128$ to $6.138$:

1. **Pure single-term flat-top subtraction kernel ($c_{2,\mathrm{sub}} = 0$):** Eliminates the secondary Gaussian subtraction kernel completely ($c_{2,\mathrm{sub}} = 0$, $e = 0$, $\phi_{\mathrm{mid}} = 1$), reducing the uniform crossing bound to the pure quartic $g(R) = M R^4 + b R^3 + t R^2 - d$ with zero exponential residual.
2. **Lowered curvature cutoff and collapsed cubic slope ($M_s = \frac{251}{50} = 5.02$, $a = \frac{6359}{10000}$, $c_{1,\mathrm{sub}} = \frac{471}{500} = 0.942$, $\alpha_{\mathrm{th}} = \frac{11}{50} = 0.22$):** Lowers $M_s$ from $5.3$ to $5.02$, cuts the cubic boundary coefficient $b = \frac{16}{9\pi^2}(M_s - H)$ by $25\times$ (from $0.00772$ down to $0.00030$), and reduces $D_{\mathrm{bdry}}$ from $0.1805$ to $0.1617$, certified over all $k > 0$ via exact Legendre-Bessel series ($N_W = 28$ in V1, $N_W = 30$ in V2, $k_0 < 9/2$, $t_{\max} = 81/16$, $K_{\mathrm{tail}} = 12$).
3. **Jointly optimized 18-scale $L=1$ and 5-scale $L=2$ Gaussian convolution virial:** Replaces the legacy 14+3 virial of `v2`/`v3` ($m_{00} \le 1.641070$, asymptotic limit $\approx 6.1376$) with a cutting-plane optimized 18-scale $L=1$ (scales in $[1/40, 16]$) and 5-scale positive $L=2$ (scales in $[1/50, 1/4]$) virial achieving $m_{00} \le 1.638822$ (asymptotic limit $\approx 6.143945$, surpassing `[VK2026]`'s asymptotic constant $6.1410$), with certified $P_{\mathrm{mon}}(u) > 0$ on $[0, \infty)$, adaptive $n_2 \le 0.06335$, $E_{\mathrm{ball}, k^2} \le 0.08584$, and full Riesz admissibility $K_R'(s) < 0$ for all $s > 0$ and $R \ge R_{\min} = 211/100$ (including exact 4-IBP tail on $[50, \infty)$).
4. **Tighter monotone self-tube discretization and short-radius cutoff ($R_{\min} = \frac{211}{100}$, $R_{\mathrm{cut3}} = \frac{23}{10}$):** Refines the monotone 2D Fary-Milnor self-tube lower bound to $120 \times 180 \times 120$ in V1 ($C_{\mathrm{FM}}(251/50) \ge 1.052332$, max excess fraction $\le 0.1065$) and an independent $128 \times 192 \times 128$ grid in V2 ($C_{\mathrm{FM}}(251/50) \ge 1.054991$, max excess fraction $\le 0.1059$), lifting $d = 4\pi C_{\mathrm{FM}} + \dots$ from $12.63$ to $13.23+$ and raising short-radius exclusion to $R_{\mathrm{cut3}} = 23/10$ ($g(23/10) \le 34.4 < 12\pi \approx 37.699$).

## Independent Dual Zero-Float Verification

All claims are independently certified by two algorithmically orthogonal, pure-stdlib, zero-float, zero-`ast.Div` (`/`), zero-`assert` Python 3 verifiers executed under `python3 -B -O -I -S`:

- **`verify_c22a_v1.py` (Verifier V1):** `fractions.Fraction` exact rationals, `128`-bit binary fixed-point outward-rounded interval arithmetic (`256`-bit for oscillatory moments), Newton-Raphson `v1_isqrt`, Machin $\pi$, `120x180x120` Module 1 grid (`48`-bit exact monotone threshold walk), `math` strictly banned.
- **`verify_c22a_v2.py` (Verifier V2):** Raw `(num, den)` integer rational pairs (`fractions`, `ast`, `re`, `math` ALL strictly banned), `144`-bit binary fixed-point intervals (`272`-bit for oscillatory moments), binary-search `q2_isqrt`, Stormer 4-term $\pi$, exact 3-term $\ln 2$, independent `128x192x128` Module 1 grid (`52`-bit exact monotone threshold walk), zero shared top-level helper names with V1 outside `main`.

### Reproducibility Commands

```bash
# 1. Static AST audit (0 floats, 0 ast.Div, 0 assert, banned imports, 0 shared helpers)
python3 -B audit_verifiers_ast.py

# 2. Dual independent zero-float verification of WR certificate (C_22a >= 3069/500 = 6.138)
python3 -B -O -I -S verify_c22a_v1.py --cert cert_c22a_col2026.json
python3 -B -O -I -S verify_c22a_v2.py --cert cert_c22a_col2026.json

# 3. Positive control: unmodified [Tir2026-22a-v3] certificate (C_22a >= 766/125 = 6.128)
python3 -B -O -I -S verify_c22a_v1.py --cert cert_c22a_posctrl_tir2026.json
python3 -B -O -I -S verify_c22a_v2.py --cert cert_c22a_posctrl_tir2026.json

# 4. 80-digit mpmath theorem cross-check + 100-digit elementary/boundary enclosure audit
python3 -B crosscheck_mpmath_80.py

# 5. 20/20 hostile negative controls rejected on exact intended branches by BOTH V1 and V2
python3 -B test_negative_controls.py
```

### Verified Results Summary

- **AST Audit:** PASS (`verify_c22a_v1.py`: 67 defs, `math` banned; `verify_c22a_v2.py`: 79 defs, `fractions`/`ast`/`re`/`math` banned; `0` floats, `0` `ast.Div`, `0` `assert`, `0` shared helpers outside `main`).
- **WR Certificate (`cert_c22a_col2026.json`, $C_{22a} \ge 3069/500 = 6.138$):**
  - V1 (`-B -O -I -S`, `290.6s`): PASS, `C_FM(251/50) >= 1.052332`, `max_frac <= 0.1065`, `m00 <= 1.638822`, `n2 <= 0.06335`, `ex_k2 <= 0.08584`, certified `min_ratio >= 6.138036 > 6.138`.
  - V2 (`-B -O -I -S`, `314.7s`): PASS, `C_FM(251/50) >= 1.054991`, `max_frac <= 0.1059`, `m00 <= 1.638822`, `n2 <= 0.06335`, `ex_k2 <= 0.08584`, certified `min_ratio >= 6.138063 > 6.138`.
- **Positive Control (`cert_c22a_posctrl_tir2026.json`, unmodified `[Tir2026-22a-v3]` $C_{22a} \ge 766/125 = 6.128$):**
  - V1 (`-B -O -I -S`, `94.9s`): PASS, `C_FM(53/10) >= 1.048203`, `max_frac <= 0.1124`, `m00 <= 1.641070`, `min_ratio >= 6.129050`.
  - V2 (`-B -O -I -S`, `121.8s`): PASS, `C_FM(53/10) >= 1.050877`, `max_frac <= 0.1118`, `m00 <= 1.641070`, `min_ratio >= 6.129061`.
- **80/100-Digit `mpmath` Cross-Check:** PASS (`0` elementary/boundary/straddling-power/directional-rounding enclosure violations at 100 digits across V1 and V2; 80-digit full theorem parity `min_ratio = 6.138408`, `asymp = 6.143945`, `m00 = 1.63882191005`).
- **Negative Controls:** `20/20` hostile mutations rejected on exact intended branches by BOTH V1 and V2 under `-B -O -I -S`.

## Files & SHA-256 Manifest

All files below use LF (`\n`, `CR=0`) line endings:

- `cert_c22a_col2026.json` (`2,145 B`, SHA-256 `4b1c832827413d28050d1d8e8b0ab2db9ebb0e47f2f205aebe5b53b2004ca72f`): Exact rational WR certificate ($C_{22a} \ge 3069/500 = 6.138$).
- `cert_c22a_posctrl_tir2026.json` (`818 B`, SHA-256 `2b56459385bf11f6e957fb4cb74ca76d6dd02844522dc1e2fdbb596ad3f695c9`): Unmodified `[Tir2026-22a-v3]` positive control ($C_{22a} \ge 766/125 = 6.128$).
- `verify_c22a_v1.py` (`81,910 B`, SHA-256 `b769bf67b4a49ab412d44d05833d0ef2f888bc8154825332f00129da09238747`): Independent 128-bit binary fixed-point zero-float verifier V1 (`math` banned).
- `verify_c22a_v2.py` (`82,327 B`, SHA-256 `920fc0b74b9a67283b84b1d3b849b8fc75329133cb9d1072745de3d2b6431ed4`): Orthogonal 144-bit binary fixed-point zero-float verifier V2 (`fractions`/`ast`/`re`/`math` banned).
- `audit_verifiers_ast.py` (`3,335 B`, SHA-256 `973bc9511a2a54678036346ae02d00de87558bd23887aaf043e730e6467bf30e`): Static AST zero-float / zero-`ast.Div` / zero-`assert` / zero-shared-helper auditor.
- `crosscheck_mpmath_80.py` (`14,614 B`, SHA-256 `ff8cd6be9677a41c27602008922114d3e485491f3ed26d4505ae5b7a2ec87a91`): 100-digit elementary/boundary enclosure audit + 80-digit theorem cross-check.
- `test_negative_controls.py` (`9,464 B`, SHA-256 `6e90af163176e9e589586a4d70b9f9c11029a11360f6c894bb30fc5526b7666c`): 20/20 hostile negative-control suite against both V1 and V2 under `-B -O -I -S`.

## Attribution & AI Disclosure

Built directly on the exact Fourier flat-tube, Sherman-Morrison zonal transfer, multi-scale Gaussian convolution virial, and moving-average Fary-Milnor/Fenchel framework of `[CKS2002]`, `[VK2026]` (A. Varlamov and A. R. Klotz), and `[Tir2026-22a-v2]` / `[Tir2026-22a-v3]` (N. Tiruviluamala).

Prepared by Theo Coleman (BespokeWorks AI Ltd, `https://bespokeworks.ai`) with AI assistance for parameter optimization, dual zero-float verifier engineering, and verification automation under direct human review. Unrefereed; third-party independent replay is welcome.
