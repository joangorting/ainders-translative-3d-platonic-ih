# Exact $\mathbb{Q}(\sqrt{5})$ 3D Translative Polytope Packing Upper Bounds (`D1 v2.0.0-RC1`, 22 December 2026)

Self-contained, computer-assisted companion release to `D1 v1.0.0` (`doi:10.5281/zenodo.25494357`, `aiXiv:2612.08218`), establishing degree-34 ($d = 17$) exact $\mathbb{Q}(\sqrt{5})$ Cohn–Elkies translative packing upper bounds for the two icosahedral ($I_h$) Platonic solids—completing exact Cohn–Elkies translative upper bounds for **all four non-tiling Platonic solids** (alongside the trivial cube tiling, $\delta_T = 1$):

| Platonic Solid $K$ | Symmetry | Optimal Lattice $\delta_L(K)$ | Prior Transl. UB (Dostert / Pütz) | **Certified $\delta_T(K)$** | Drop vs. Prior Transl. | Gap Closed |
|---|---|---:|---:|---:|---:|---:|
| Cube | $O_h$ | `1` | `1` (tiling) | **`1`** | — | `100%` |
| Regular Tetrahedron ($T$) | $T_d$ ($O_h$ diff.) | `18/49 ≈ 0.367346939` | `0.368333384` (Pütz / Dostert 2017*) | **`0.367565074`** (`D1 v1`) | `-0.000768310` | `77.89%` |
| Regular Octahedron ($K_{\mathrm{oct}}$) | $O_h$ | `18/19 ≈ 0.947368421` | `0.972912750` (Dostert 2017) | **`0.950481232`** (`D1 v1`) | `-0.022431518` | `87.81%` |
| **Regular Dodecahedron ($K_{\mathrm{dod}}$)** | **$I_h$** | **`(5+√5)/8 ≈ 0.904508497`** | `0.918311372` (Pütz / Dostert 2017†) | **`0.916947660`** | **`-0.001363712`** | **`9.88%`** |
| **Regular Icosahedron ($K_{\mathrm{ico}}$)** | **$I_h$** | **`≈ 0.836357445`** (Betke–Henk) | `0.879603500` (Pütz / Dostert 2017†) | **`0.876596307`** | **`-0.003007193`** | **`6.95%`** |

*(† Neither $K_{\mathrm{dod}}$ nor $K_{\mathrm{ico}}$ was treated in Dostert–Guzmán–de Oliveira Filho–Vallentin (2017, DCG 58). The sharpest prior translative bounds are Pütz's 2016 Master's thesis results reported in Maria Dostert's 2017 PhD dissertation (`kups.ub.uni-koeln.de/7706/`, Table 3.3, p. 87: `0.918311372` with $\alpha=1.0001$ for $K_{\mathrm{dod}}$, `0.879603500` with $\alpha=1.0003$ for $K_{\mathrm{ico}}$). Against the sharpest prior publicly archived congruent $\mathrm{SE}(3)$ upper bounds (`doi:10.5281/zenodo.25448104`: `0.936902555`; `doi:10.5281/zenodo.25340470`: `0.893429405`, sitting $10^{-5}$ below the elementary inscribed-sphere bound `0.893439343`), Theorem 1.1 drops $K_{\mathrm{dod}}$ by `-0.019954895` (`61.60%` of gap) and $K_{\mathrm{ico}}$ by `-0.016833098` (`29.49%` of gap). \*Against the peer-reviewed DCG 2017 tetrahedron bound `0.374568355`, `D1 v1` drops by `-0.007003281` and closes `96.98%` of the gap.)*

## Verification Architecture

1. **Zero-Dependency Exact $\mathbb{Q}(\sqrt{5})$ Verifier (`verify_exact_ih.py`, Python stdlib ONLY):**
   - Rejects Python `-O`/`-OO` and duplicate JSON keys (`object_pairs_hook`), pins release metadata (`d=17`, `deg=34`, `DEN=10^16`, and exact 9-digit ceilings `0.916947660` / `0.876596307`).
   - Enforces strict canonical ASCII C++17 header grammar (rejecting non-ASCII/non-printable bytes, `/*`, injected macros, octal term indices, and unordered intervals), exact $\mathbb{Q}(\sqrt{5})$ outward binary64 enclosures on all `1,140` terms and all `12` geometry constants, exact dyadic binary64 recurrence arrays, and byte-for-byte parity with `gen_ih_headers.py`.
   - Reconstructs the 60-element rotation group $I \subset \mathrm{SO}(3,\mathbb{Q}(\sqrt{5}))$, all 5 real irreps (`A, T1, T2, G, H`) with diagonal rational Schur metrics $\Lambda_\pi$, the degree-17 Cauchy harmonic basis of $\operatorname{Harm}_l(\mathbb{R}^3)$, validates exact rational invertibility of `T_q_harm`, and verifies exact generator equivariance on `{C, D2, R}` for every harmonic copy.
   - Certifies ALL `30` PSD blocks per body (`884` pivots per body) by **BOTH** exact-$\mathbb{Q}$ shifted Cholesky + strictly diagonally-dominant remainder (`max_bits = 144 <= 500`, `Gersh_min >= +1.93e-8`) **AND** full exact-$\mathbb{Q}$ `LDL^T > 0` (`L D L^T == M`, `min_pivot >= +4.88e-8`).
   - Independently reconstructs $P(z)$ in $\pi$-free exact $\mathbb{Q}(\sqrt{5})$ Fourier algebra, verifies exact $I_h$ invariance, verifies the exact $\mathbb{Q}(\sqrt{5})$ degree-weighted radial monomial tail-SOS identity ($c_\beta \ge 0$ via exact integer squares $A^2$ vs $5 B^2$ on all `1,140` monomials), verifies the exact even-Hermite round-trip, and verifies Machin's $\pi^{3/2}$ lower bound, positive $\sqrt{5}$ bracket, exact volumes, $R_{\mathrm{tail}}^2 > R_{\mathrm{poly}}^2$, and exact $\mathbb{Q}(\sqrt{5})$ strict negativity at critical vertices, edge midpoints, and face centers.
2. **Independent $58^3$ (`195,112`-node) Real-Axis Gauss–Hermite Quadrature Cross-Check (`verify_quadrature_ih.py`):**
   - Evaluates the continuous 3D inverse Fourier integral directly from `W_int` using full complex exponentials $e^{2i z\cdot w}$ (assuming neither analytical Fourier formulas nor even parity), verifying `min(g_hat_grid) >= -1e-10`, `max|Im| < 1e-11`, and `max|f_quad - f_cert| < 1e-10`.
3. **Standalone Zero-FMA Hardware `FE_UPWARD` C++17 Single-Facet 3D Certifier (`certify_ih_3d.cpp`):**
   - Compiles with `-O3 -std=c++17 -Wall -Wextra -Werror -frounding-math -ffp-contract=off -pthread` with **zero warnings** (mechanically enforced via `-Werror`) and **zero FMA instructions** under BOTH Apple Clang 17.0.0 and GNU GCC 15.2.0 (audited by `audit_fma.py`).
   - Validates ALL 12 $\mathbb{Q}(\sqrt{5})$ geometry intervals directly against exact integers (`5`, `20`, `45`, `CERT_S_NUM`, `CERT_S_DEN`, `CERT_R2_TAIL_NUM`, `CERT_R2_TAIL_DEN`, plus exact integer $R_{\mathrm{tail}}^2 > R_{\mathrm{poly}}^2$) under `FE_UPWARD`, enforces per-thread `gradual_underflow_ok()` (`DAZ`/`FTZ` rejection), evaluates factored 3D TM2 + weighted tangent-Lagrange relaxation on the single-facet 1/120 $H_3$ Weyl chamber (zero body inflation, $\alpha = 1$), and enforces exact `__int128` coverage accounting (`tree_ok=1`) with FIPS-180-4 SHA-256 provenance.
   - Verified with external `#include` soundness harnesses (`test_soundness_ih.cpp`, testing production `leaf_ub_accepts`, `25,600` random TM2 points, and deterministic + random coverage on both root and depth-4 subdivided partitions), `48` targeted adversarial negative controls on `arm64` (`test_negative_controls_ih.py`; `x86_64` skips only the AArch64-specific `fcmla.2d` check), and **exact 53-bit IEEE-754 hex-float (`worst_ub_hex`) + leaf/depth/mass parity across Apple Clang 17.0.0 and GNU GCC 15.2.0**. Perturbed runs (`--facet-scale != 1` or `--coeff-shift != 0`) emit `DIAGNOSTIC` instead of `PASS`.

## Quick Verification Commands

```bash
# Full verification (exact Q(sqrt(5)) + 58^3 quadrature + fresh C++17 builds + zero-FMA + soundness + live replay + archived parity + negative controls)
make DEG_HALF=17 SYM_PY=/path/to/python_with_numpy verify-all

# Dual-compiler GNU GCC 15 verification against Clang-archived logs (exact replay parity!)
make DEG_HALF=17 CXX=g++-15 SYM_PY=/path/to/python_with_numpy verify-all

# Deterministic PDF reproduction (2/2 bit-exact SHA-256, 0 warnings)
make paper

# Complete manifest + full suite
make DEG_HALF=17 SYM_PY=/path/to/python_with_numpy verify-release
```

## Layout

- `certs/`: Exact $\mathbb{Q}(\sqrt{5})$ JSON certificates (`cert_*_ih_d17.json`) and canonical ASCII C++17 headers (`cert_*_ih_d17.h`).
- `logs/`: Archived production C++17 3D B&B logs (`cert_*_ih_d17.log`), Apple Clang 17 and GNU GCC 15.2.0 FMA disassembly/symbol audits (`FMA_*_ih_d17_*.log`), `58^3` Gauss–Hermite quadrature log (`quadrature_58cubed.log`), and dual-compiler `verify_all` transcripts (`verify_all_clang17.log`, `verify_all_gcc15.log`).
- `paper/`: Self-contained deterministic Tectonic LaTeX manuscript (`translative_3d_ih_v2.tex`) and compiled PDF (`translative_3d_ih_v2.pdf`).
- `LICENSE`: MIT License.
- `SHA256SUMS.txt`: Complete cryptographic manifest of every file in the RC1 bundle.

## AI-Assisted Research & Verification Disclosure

This work was conducted by **Anders Houlberg** (Research Lead, Ainders Math Lab, Copenhagen, Denmark) using Ainders Math Lab's AI-assisted mathematical research and formal-verification workflow, covering literature analysis, search-heuristic engineering, formalization, code synthesis, and independent multi-model adversarial review. Every mathematical claim and certificate in this repository is independently machine-checked by formal proof kernels and/or deterministic external verifiers, and the human author takes full responsibility for the release.
