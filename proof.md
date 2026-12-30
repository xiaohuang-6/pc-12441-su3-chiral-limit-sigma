# Complete Derivations, Certified Tables, and Audit — `PC-12441`

This document accompanies `README.md` and records the complete analytical derivations, 80-dps `python-flint` Arb certified numerical tables, independent ISO C++17 cross-checks, primary-source audit findings, and honest limitations for **PC-12441** (*The $f_0(500)$ scattering pole in the three-flavor chiral limit of QCD*). All numbers below are copied directly from committed JSON outputs verified by `./verify.sh`.

## 1. Exact Status and Relation to Prior Work

Problem `PC-12441` (`PC-012441`) asks whether the scalar-isoscalar $f_0(500)/\sigma$ pole in QCD stays broad at nonzero complex energy or moves to the origin as a massless/light dilaton in the three-flavor chiral limit ($m_u = m_d = m_s = 0$). That nonperturbative question remains strictly **open**.

Accepted submission **Issue `#8095`** (2026-12-27) solved the one-loop $SU(3)$ IAM chiral-limit benchmark and flagged two-loop $SU(3)$ unitarization, chiral-limit $SU(3)$ dispersive equations, NLO dilaton-ChPT, and lattice data near the chiral limit as open gaps. Our own earlier accepted submission `#11155` (`PC-15338`) treated the distinct finite-$m_\pi$ $SU(2)$ trajectory. Here we independently reproduce `#8095` to all six printed digits and advance directly into each gap `#8095` listed.

## 2. Theorem 1 — Exact $\mathcal{O}(p^6)$ Massless $SU(n_f)$ Amplitudes (`results_t1.json`)

Using the exact $n_f$-flavor meson-meson scattering decomposition of Bijnens & Lu (`arXiv:1102.0172v1`, Secs. 3–4 and App. A.1/B.1/D) in terms of the two invariant functions $B(s,t,u)$ and $C(s,t,u)$, we project onto all seven $SU(n_f)$ scattering channels (`I`, `S`, `A`, `SA`, `AS`, `SS`, `AA`; at $n_f = 3$ these correspond to $\mathbf{1}, \mathbf{8}_s, \mathbf{8}_a, \mathbf{10}, \overline{\mathbf{10}}, \mathbf{27}$, with $\mathbf{AA}$ absent at $n_f = 3$).

Key closed-form LO partial waves (prefactor $s/(\pi F_0^2)$):

- Singlet `I` ($l=0$): $t_2^I(s) = \frac{n_f s}{32\pi F_0^2}$ (`n*s/(32*pi)`).
- Symmetric octet `S` ($l=0$): $t_2^S(s) = \frac{n_f s}{64\pi F_0^2}$ (`n*s/(64*pi)`).
- Antisymmetric octet `A` ($l=1$): $t_2^A(s) = \frac{n_f s}{192\pi F_0^2}$ (`n*s/(192*pi)`).
- Exotic `SA = AS` ($l=1$, $\mathbf{10}+\overline{\mathbf{10}}$): $t_2^{SA}(s) \equiv 0$.
- Symmetric exotic `SS` ($l=0$, $\mathbf{27}$): $t_2^{SS}(s) = -\frac{s}{32\pi F_0^2}$ (`-s/(32*pi)`).

All `38/38` symbolic checks in `scripts/t1_nnlo_sun_algebra.py` pass to exact SymPy `0`:

1. **Exact IR mass-log cancellation:** In $B_4, C_4, B_6, C_6$, all $\ln^2(M^2/\mu^2)$ and $\ln(M^2/\mu^2)$ divergences cancel identically for arbitrary $n_f$ and $L_0^r, L_1^r, L_2^r, L_3$, proving finite massless scattering amplitudes at $\mathcal{O}(p^6)$.
2. **Exact crossing symmetry & `AS = SA`:** Verified symbolically for $B_4, C_4, B_6, C_6$.
3. **Exact 1L & 2L perturbative unitarity:** $\operatorname{Im} t_4^R = (t_2^R)^2$ and $\operatorname{Im} t_6^R = 2 t_2^R \operatorname{Re} t_4^R$ hold identically for general $n_f$ across all six distinct channels (`I, S, A, SA, SS, AA`), as does exact 2L IAM elastic unitarity $\operatorname{Im}(1/t_{\mathrm{IAM}}^{(2)}) = -1$ on the upper physical rim.
4. **Exact $SU(3)$ Cayley-Hamilton invariance:** Shifting $(L_0^r, L_1^r, L_2^r, L_3) \mapsto (L_0^r + \delta, L_1^r - \frac{1}{2}\delta, L_2^r - \delta, L_3 + 2\delta)$ leaves all five physical $SU(3)$ amplitudes invariant at $\mathcal{O}(p^4)$ and $\mathcal{O}(p^6)$. Shifting $K_4, K_6$ into the BCE99 basis $C_1 = K_1 + 2K_4 + \frac{2}{3}K_6$, $C_2 = K_2 - \frac{1}{2}K_4$, $C_3 = K_3 + K_4 - \frac{2}{3}K_6$, $C_4 = K_5 + K_6$ leaves all five physical channels invariant; at $K_4 = K_6 = 0$:
   $$g_5 = C_1 - 8C_3 - 4C_4, \qquad g_6 = 3C_1 - 4C_4, \qquad d_5 = -16C_2, \qquad d_6 = 0.$$
5. **Exact $n_f = 2$ match:** Reduces identically to Gasser–Leutwyler (1984), BCEGS97 (`hep-ph/9707291`), and BCE99 Eq. (5.3) (`r_5 = -8C_1 - 16C_2 + 10C_3 + 14C_4`, `r_6 = 6C_3 + 2C_4`).
6. **Exact $SU(3)$ double-logarithm coefficients** (in $t_6^R$ prefactor $s^3/(\pi (16\pi^2)^2 F_0^6)$, writing $l_s = \ln(-s/\mu^2)$, $l_m = \ln(s/\mu^2)$):
   - Singlet $\mathbf{1}$: $l_s^2 \to \frac{75}{256}$, $l_s l_m \to 0$, $l_m^2 \to 0$.
   - Octet $\mathbf{8}_s$: $l_s^2 \to \frac{15}{512}$, $l_s l_m \to 0$, $l_m^2 \to -\frac{15}{2048}$.
7. **Exact BCE99 RG invariance & 2L Sheet-V rim adjacency:** Exact cancellation against BCE99 Table 3 & Table 4 beta functions; exact `arXiv:2606.14634v1` Eqs. (A7)–(A8) projector orthogonality match; exact limit $D_{\mathrm{IAM}}^{(2)}(E \to 0) = 1$.

## 3. Theorem 2 — Certified 80-dps Two-Loop $SU(3)$ IAM Poles (`results_t2.json`)

The 2-loop IAM denominator in the massless limit is
$$D_{\mathrm{IAM}}^{(2)}(E) = 1 - \frac{t_4}{t_2} + \left(\frac{t_4}{t_2}\right)^2 - \frac{t_6}{t_2} - 2i\varepsilon_{\mathrm{sheet}}\, t_2,$$
with $\varepsilon_{\mathrm{sheet}} = 1$ on Sheet V (all three two-meson cuts $\pi\pi, K\bar K, \eta\eta$ crossed simultaneously) and $0$ on Sheet I. Every pole below is certified by the complex Krawczyk interval operator in 80-dps `python-flint 0.9.0` Arb arithmetic (`contraction_sup < 1`, final radius $< 10^{-40}\,\mathrm{MeV}$), with exact integer-power multiplication `ipow` avoiding `arb(0, r)**k = NaN`.

### 3.1 Independent Reproduction of `#8095` (`GNP02`, $F_0 = 80\,\mathrm{MeV}$)

Using `hep-ph/0109056v2` Table II ($L_1^r = 0.56, L_2^r = 1.21, L_3 = -2.79 \times 10^{-3}$, $\mu = 0.77\,\mathrm{GeV}$):
- Sheet V singlet $\mathbf{1}$: `312.018065 - 144.723175i MeV` (`|g|^2 = 75630.1 MeV^2`; `#8095`: `312.018 - 144.723i`)
- Sheet V octet $\mathbf{8}_s$: `421.511819 - 324.901836i MeV` (`#8095`: `421.512 - 324.902i`)
- Coupled $3\times 3$ label II ($\pi\pi$ cut only, orthogonal `O_SU3` basis $\mathbf{1}, \mathbf{8}_s, \mathbf{27}$): `414.996616 - 217.989383i MeV` (`#8095`: `414.997 - 217.989i`)
- 2L ($C_i^r = 0$) Sheet V singlet $\mathbf{1}$: `303.993779 - 164.608589i MeV` (`|g|^2 = 76105.3 MeV^2`).

### 3.2 Complete 12-LEC Atlas at $F_0 = 80\,\mathrm{MeV}$ (and Native $F_0$ for BE14)

| LEC Set | $F_0$ [MeV] | 1L $\mathbf{1}$ [MeV] | 2L ($C=0$) $\mathbf{1}$ [MeV] | 1L $\mathbf{8}_s$ [MeV] | 2L ($C=0$) $\mathbf{8}_s$ [MeV] |
|---|---:|---:|---:|---:|---:|
| `BE14_NLO_p4` | 80 | `309.653 - 126.881i` | `302.304 - 150.631i` | `418.199 - 329.256i` | `424.932 - 338.843i` |
| `BE14_NNLO` | 80 | `309.727 - 173.288i` | `301.117 - 186.185i` | `386.178 - 360.932i` | `386.357 - 356.945i` |
| `BE14_free` | 80 | `311.416 - 163.029i` | `300.954 - 179.570i` | `387.140 - 360.184i` | `375.036 - 354.275i` |
| `GL85` | 80 | `306.582 - 184.913i` | `303.069 - 192.583i` | `365.685 - 374.718i` | `378.245 - 365.199i` |
| `GNP02_ChPT` | 80 | `308.653 - 177.850i` | `304.283 - 187.773i` | `398.026 - 350.975i` | `426.984 - 351.008i` |
| `GNP02_Kl4_Op4` | 80 | `312.029 - 155.596i` | `307.098 - 170.711i` | `419.958 - 326.979i` | `448.895 - 328.427i` |
| `GNP02_Kl4_Op6` | 80 | `311.161 - 165.050i` | `301.373 - 180.751i` | `394.623 - 354.010i` | `389.964 - 352.872i` |
| `GNP02_fit` | 80 | `312.018 - 144.723i` | `303.994 - 164.609i` | `421.512 - 324.902i` | `431.519 - 332.285i` |
| `NP10_BDM04_RS` | 80 | `311.901 - 157.791i` | `307.880 - 171.457i` | `372.895 - 370.301i` | `371.432 - 361.846i` |
| `NP10_FitI` | 80 | `312.014 - 144.636i` | `304.850 - 163.579i` | `382.626 - 363.607i` | `370.876 - 357.220i` |
| `NP10_FitII` | 80 | `312.117 - 147.253i` | `303.799 - 166.622i` | `404.863 - 344.391i` | `402.258 - 348.684i` |
| `NP10_IAMIII` | 80 | `312.147 - 148.730i` | `304.834 - 167.065i` | `414.955 - 333.265i` | `425.208 - 339.667i` |

Native-$F_0$ BE14 highlights:
- `BE14_NNLO` ($F_0 = 71\,\mathrm{MeV}$, Table 4 $C_i^r$): 1L `I = 276.556 - 143.081i` (`|g|^2 = 63366.7 MeV^2`), 2L ($C=0$) `I = 268.672 - 157.188i`, 2L ($C_i^r$) `I = 271.810 - 156.406i` (`|g|^2 = 65314.7 MeV^2`), 2L ($C_i^r$) `8_s = 557.453 - 264.524i`, 2L ($C_i^r$) `8_a = 435.008 - 34.999i`, 1L label II `357.956 - 219.162i`, 2L label II `368.456 - 221.190i MeV`.
- `BE14_NLO_p4` ($F_0 = 81\,\mathrm{MeV}$): 1L `I = 313.759 - 129.587i`, 2L ($C=0$) `I = 306.196 - 153.362i`, 1L II `437.565 - 207.625i`, 2L II `399.935 - 226.246i MeV`.
- `BE14_free` ($F_0 = 64\,\mathrm{MeV}$): 1L `I = 249.410 - 112.764i`, 2L ($C=0$) `I = 241.462 - 130.641i`, 1L II `337.415 - 179.264i`, 2L II `305.561 - 194.930i MeV`.

### 3.3 Sensitivity Audits ($C_i^r$ Hypercube, $L_i^r \pm 1\sigma$, $F_0$, $\mu$ RG)

- **16-corner $C_{1..4}^r \in \{\pm 20\}\times 10^{-6}$ hypercube (BE14, $F_0 = 71\,\mathrm{MeV}$):**
  - Singlet $\mathbf{1}$: $\mathrm{Re} \in [214.731, 308.238]\,\mathrm{MeV}$, $\mathrm{Im} \in [-159.033, -65.882]\,\mathrm{MeV}$ (`16/16` corners certified).
  - Octet $\mathbf{8}_s$: $\mathrm{Re} \in [255.385, 553.558]\,\mathrm{MeV}$, $\mathrm{Im} \in [-379.801, -60.350]\,\mathrm{MeV}$.
  - Vector $\mathbf{8}_a$: $\mathrm{Re} \in [328.747, 503.989]\,\mathrm{MeV}$, $\mathrm{Im} \in [-220.225, -13.368]\,\mathrm{MeV}$.
- **$L_i^r \pm 1\sigma$ (BE14, $F_0 = 71\,\mathrm{MeV}$, full $C_i^r$):** $L_1 \pm 1\sigma$: `271.05 - 160.06i` / `272.21 - 152.81i`; $L_2 \pm 1\sigma$: `271.38 - 157.66i` / `272.20 - 155.15i`; $L_3 \pm 1\sigma$: `271.01 - 161.07i` / `272.02 - 151.86i MeV`.
- **$F_0$ scan (BE14, full $C_i^r$):** from $F_0 = 60.0\,\mathrm{MeV}$ (`234.01 - 108.38i` 1L; `229.94 - 122.43i` 2L) to $92.2\,\mathrm{MeV}$ (`352.33 - 216.06i` 1L; `347.83 - 227.06i` 2L).
- **Exact RG invariance ($\mu = 0.550, 0.770, 1.000, 1.200\,\mathrm{GeV}$):** perturbative `t4_err <= 9.13e-80`, `t6_err <= 1.68e-79`; chiral-limit 1L and 2L IAM poles remain invariant at `276.56 - 143.08i` and `271.81 - 156.41i MeV`.

### 3.4 Certified Origin Disks, 8-Sheet Windings, Rim Adjacency, and Ghost Audit

- **Polar-ball pole-free origin disks** (covering $10^{-12}\,\mathrm{GeV} \le |E| \le R$, $\arg E \in [-\pi/2, 0]$, including real and imaginary axes):
  - `BE14_F71_2L_C`: `R_V = 223.78 MeV`, `R_all8 = 197.50 MeV`.
  - `GNP02_F80_2L_C0`: `R_V = 245.70 MeV`, `R_all8 = 217.90 MeV`.
  - `GNP02_F80_1L`: `R_V = 250.00 MeV`, `R_all8 = 232.08 MeV`.
- **2L Sheet-V rim adjacency** ($\delta = 10^{-10}\,\mathrm{GeV}^2$, BE14 $F_0 = 71\,\mathrm{MeV}$): `E = 300 MeV` (`V: 2.55e-09`, min other `0.209`), `400 MeV` (`V: 3.33e-09`, min other `0.635`), `500 MeV` (`V: 4.92e-09`, min other `1.796`).
- **8-sheet winding counts:**
  - `GNP02_F80_1L` in $[1, 1200] \times [-700, -1]\,\mathrm{MeV}$: `{'I': 0, 'II': 1, 'III': 2, 'IV': 1, 'V': 2, 'VI': 1, 'VII': 0, 'VIII': 1}`.
  - `BE14_F71_2L_C` in $[1, 1000] \times [-600, -1]\,\mathrm{MeV}$: `{'I': 3, 'II': 3, 'III': 2, 'IV': 3, 'V': 3, 'VI': 2, 'VII': 2, 'VIII': 1}`.
- **Sheet-I causality / ghost-pole audit (crucial limitation of standard 2L IAM):**
  - 1L `GNP02` has **`0`** UHP poles (and `0` LHP poles) on Sheet I in both $\mathbf{1}$ and $\mathbf{8}_s$.
  - Standard 2L IAM `BE14` (without mIAM subtraction, cf. `arXiv:0712.2763`) develops conjugate spurious Sheet-I poles at $|E| \ge 469.28\,\mathrm{MeV}$:
    - $\mathbf{1}$: `101.733 ± 609.394i` (`|E| = 617.83 MeV`, res `1.06e-78`) and `963.742 ± 470.663i MeV` (`|E| = 1072.53 MeV`, res `4.38e-53`).
    - $\mathbf{8}_s$: `2.032 ± 571.391i MeV` (`|E| = 571.39 MeV`, res `1.30e-79`).
    - $\mathbf{27}$: `10.160 ± 469.173i` (`|E| = 469.28 MeV`, res `2.76e-59`) and `1097.792 ± 129.661i MeV` (`|E| = 1105.42 MeV`, res `5.74e-78`).
  - Exactly three LHP poles fall inside $[1, 1000]\times[-600, -1]\,\mathrm{MeV}$ (`963.7 - 470.7i`, `2.0 - 571.4i`, `10.2 - 469.2i`), accounting identically for `I: 3`, and exactly one UHP pole each falls in $[1, 1000]\times[1, 600]\,\mathrm{MeV}$ for $\mathbf{1}$ and $\mathbf{8}_s$. All lie well outside `R_all8 = 197.50 MeV` and well away from the physical Sheet-V $\sigma$ at `271.81 - 156.41i MeV`.

### 3.5 Large-$n_f$ Conformal-Window Trajectory (Fixed $F_0 = 71\,\mathrm{MeV}$, BE14)

| $n_f$ | 1L BE14 [MeV] ($\Gamma/m$) | 2L BE14 $C_i^r$ [MeV] ($\Gamma/m$) | 1L pure loop ($L_i^r = 0$) [MeV] ($\Gamma/m$) |
|---:|---:|---:|---:|
| 2 | `329.27 - 211.44i` (`1.284`) | `351.22 - 216.08i` (`1.230`) | `339.24 - 167.13i` (`0.985`) |
| 3 | `276.56 - 143.08i` (`1.035`) | `271.81 - 156.41i` (`1.151`) | `275.99 - 119.09i` (`0.863`) |
| 4 | `238.43 - 99.66i` (`0.836`) | `231.31 - 119.30i` (`1.032`) | `236.97 - 93.29i` (`0.787`) |
| 5 | `209.09 - 74.82i` (`0.716`) | `203.13 - 97.42i` (`0.959`) | `209.97 - 77.13i` (`0.735`) |
| 6 | `186.83 - 59.74i` (`0.639`) | `182.40 - 83.34i` (`0.914`) | `189.94 - 66.05i` (`0.695`) |
| 8 | `156.04 - 42.94i` (`0.550`) | `153.97 - 66.25i` (`0.861`) | `161.82 - 51.77i` (`0.640`) |
| 10 | `135.82 - 33.95i` (`0.500`) | `135.20 - 56.09i` (`0.830`) | `142.73 - 42.92i` (`0.601`) |
| 12 | `121.42 - 28.35i` (`0.467`) | `121.73 - 49.23i` (`0.809`) | `128.75 - 36.88i` (`0.573`) |

Thus the BE14 columns drop from `329.27 -> 121.42 MeV` (1L BE14, $\Gamma/m$: `1.284 -> 0.467`) and `351.22 -> 121.73 MeV` (2L BE14 $C_i^r$, $\Gamma/m$: `1.230 -> 0.809`), while pure one-loop chiral loops ($L_i^r = 0$, no LECs) independently drop from `339.24 -> 128.75 MeV` ($\Gamma/m$: `0.985 -> 0.573`). Both establish a non-dilaton baseline when interpreting lattice spectroscopy such as LatKMI (`arXiv:2505.08658v2`, Fig. 18, visually inspected: at $N_f = 4$, $M_\sigma \approx 0.30 > M_\pi \approx 0.20$; at $N_f = 8$, $M_\sigma \approx M_\pi \approx 0.12\text{–}0.13$ at $a m_f = 0.012$).

## 4. Theorem 3 — Crossing, Roy-Type Dispersion, Positivity, and Dilaton-ChPT (`results_t3.json`)

### 4.1 Exact $SU(3)$ Crossing Matrices

In the physical basis $(\mathbf{1}, \mathbf{8}_s, \mathbf{8}_a, \mathbf{10}+\overline{\mathbf{10}}, \mathbf{27})$ with dimensions $(1, 8, 8, 20, 27)$, explicit Gell-Mann projector contraction yields
$$C_{st} = \begin{pmatrix} 1/8 & 1 & 1 & 5/2 & 27/8 \\ 1/8 & -3/10 & 1/2 & -1 & 27/40 \\ 1/8 & 1/2 & 1/2 & 0 & -9/8 \\ 1/8 & -2/5 & 0 & 1/2 & -9/40 \\ 1/8 & 1/5 & -1/3 & -1/6 & 7/40 \end{pmatrix},$$
satisfying $C_{st}^2 = I$, $C_{su} = P C_{st} P$ ($P = \mathrm{diag}(+1,+1,-1,-1,+1)$), row sums $[8,0,0,0,0]$ for $C_{st}$ and $[1,1,1,1,1]$ for $C_{su}$, $\dim_i C_{st}^{ij} = \dim_j C_{st}^{ji}$, column $0 = [1/8]^5$, and exact LO mapping $C_{st} T_2(s,t,u) = T_2(t,s,u)$.

### 4.2 Forward Positivity Bounds ($t=0, u=-s$, $L_0^r = 0$)

Tree-level $c_2 = \frac{1}{2}\partial_s^2 T|_{t=0, u=-s}$ evaluates to:
- $\pi^0\pi^0$: $8(2L_1^r + 2L_2^r + L_3)$
- $\pi^+\pi^+ = \mathbf{27}$: $4(2L_1^r + 3L_2^r + L_3)$
- $\pi^+\pi^0$: $8L_2^r$
- $\mathbf{1}$: $\frac{4}{3}(54L_1^r + 33L_2^r + 23L_3)$
- $\mathbf{8}_s$: $\frac{2}{3}(12L_1^r + 18L_2^r + 11L_3)$

All `7` NLO/IAM fits (`BE14_NLO_p4`, `GNP02_Kl4_Op4`, `GNP02_fit`, `NP10_BDM04_RS`, `NP10_FitI`, `NP10_FitII`, `NP10_IAMIII`) satisfy `pi0pi0, 27, pi+pi0 > 0`. The `5` NNLO/GL85 fits (`BE14_NNLO`, `BE14_free`, `GL85`, `GNP02_ChPT`, `GNP02_Kl4_Op6`) give `pi0pi0 <= 0` (`-3.12, -2.72, -3.20, 0.00, -1.92` $\times 10^{-3}$), illustrating why massless IR chiral logs must be regulated at Euclidean $s = i s_0$ before applying forward positivity to finite-mass NNLO LECs.

### 4.3 Exact Dispersive Identities, $S+P$ Roy-Type Derivation, and Iterated Continuation

Using 110-dps 64-point Gauss-Legendre quadrature across 8 geometric panels on $[0, \Lambda^2]$ (with the exact LHC sign $+ds'/((s'+S)(s'+S_0))$ under $u' = -s'$ and exact circle remainder, zero sign hedging):
- **Exact 1L Roy-type identity** ($\Lambda^2 = 100\,\mathrm{GeV}^2$, $S = (0.30-0.15i)^2$, $S_0 = 0.25i\,\mathrm{GeV}^2$): error **`1.653e-59`** (Arb) and **`1.648e-17`** (ISO C++17).
- **Exact 2L double-log dispersive identity** ($\Lambda^2 = 10^6\,\mathrm{GeV}^2$): relative error **`8.496e-07`**.

**Exact derivation of the massless $SU(3)$ $S+P$ Roy-type equations.** *(Correcting round-1 review point 1: the earlier prototype multiplied the LHC integral $\operatorname{Im} I_0/s'^2$ by $S^2/\pi$ instead of $S/\pi$, omitted the exact $S+P$ projection kernels, omitted Sokhotski–Plemelj subtraction above threshold, and called un-iterated IAM-driven results "self-consistent".)*

In the exact three-flavor chiral limit ($s + t + u = 0$), the partial-wave convention of `t1`/`t2` is $t_l^R(s) = \frac{1}{64\pi}\int_{-1}^{1} P_l(x) T^R(s,t,u)\,dx$, i.e. $T^R(s,t,u) = 32\pi \sum_l (2l+1) t_l^R(s) P_l(x)$ with $t = -\frac{s}{2}(1-x)$ and $u = -\frac{s}{2}(1+x)$. Starting from the twice-subtracted fixed-$t$ dispersion relation
$$\mathbf{T}(s,t,u) = \mathbf{c}(t) + (s-u)\mathbf{d}(t) + \frac{1}{\pi}\int_0^\infty \frac{ds'}{s'^2}\left[\frac{s^2}{s'-s} I + \frac{u^2}{s'-u} C_{su}\right]\operatorname{Im}\mathbf{T}(s',t),$$
enforcing $s \leftrightarrow u$ crossing fixes $\mathbf{c}(t) = P_+ \mathbf{c}(t)$, $\mathbf{d}(t) = P_- \mathbf{d}(t)$ ($P_\pm = (I \pm C_{su})/2$), and enforcing $\mathbf{T}(0,t,-t) = C_{st}\mathbf{T}(t,0,-t)$ with $\mathbf{T}(0,0,0) = 0$ eliminates $\mathbf{c}(t), \mathbf{d}(t)$ in favor of $\mathbf{T}'(0,0)$ and $\operatorname{Im}\mathbf{T}(s',0)$. Using the exact group-theory identities $C_{su}C_{st} = C_{st}P$, $C_{st}C_{su} = C_{su}P$, and $C_{su}C_{st}C_{su} = P$ (all verified symbolically across all $5\times 5$ entries in `scripts/t3_chiral_dispersion_and_dilaton.py`), the $1/(s'+t)$ residue cancels identically across all 25 entries, the subtraction polynomial reproduces $\mathbf{T}_2(s,t,u)$ identically, and the $S$-wave ($l'=0$, $P=+1$) plus $P$-wave ($l'=1$, $P=-1$) truncation simplifies identically to the manifestly $s \leftrightarrow t \leftrightarrow u$ crossing-symmetric form:
$$\mathbf{T}(s,t,u) = \mathbf{T}_2(s,t,u) + \frac{32\pi}{\pi}\int_0^\infty \frac{ds'}{s'^2}\left\{\left[\frac{s^2}{s'-s}I + \frac{t^2}{s'-t}C_{st} + \frac{u^2}{s'-u}C_{su}\right]\operatorname{Im}\mathbf{t}_0(s') + 3\left[\frac{s(t-u)}{s'-s}I + \frac{t(s-u)}{s'-t}C_{st} + \frac{u(t-s)}{s'-u}C_{su}\right]\operatorname{Im}\mathbf{t}_1(s')\right\}.$$

Projecting onto $l \in \{0, 1\}$ with $t = -S v$, $u = -S(1-v)$, $x = 1 - 2v$, $\frac{1}{2}dx = dv$, and $z = s'/S$, the factor $32\pi/(64\pi) = \frac{1}{2}$ yields the dimensionally balanced partial-wave Roy equation (every term dimensionless since $S\,ds'/s'^2 \sim [1]$):
$$t_l^R(S) = t_{2,l}^R(S) + b_{\mathrm{sub}}^R S^2 + \frac{S}{\pi}\int_0^{\Lambda^2} \frac{ds'}{s'^2}\left[\frac{S}{s'-S}\operatorname{Im} t_l^R(s') + 2\sum_{R'} C_{st}^{RR'} k_{l,l'}(s'/S)\operatorname{Im} t_{l'}^{R'}(s')\right],$$
where $l' = 0$ for $R' \in \{\mathbf{1}, \mathbf{8}_s, \mathbf{27}\}$ and $l' = 1$ for $R' \in \{\mathbf{8}_a, \mathbf{10}+\overline{\mathbf{10}}\}$. The $t$- and $u$-channel projections satisfy $u/t = (-1)^{l+l'}$, matching $C_{su}^{RR'}/C_{st}^{RR'} = (-1)^{l+l'}$ so they add constructively to $2C_{st}^{RR'}$ in all four blocks. With $L = \ln(1 + 1/z)$, polynomial division gives the exact elementary LHC kernels:
$$k_{00}(z) = L z^2 - z + \tfrac{1}{2}, \qquad k_{01}(z) = L(3z^2 + 6z) - 3z - \tfrac{9}{2},$$
$$k_{10}(z) = L(2z^3 + z^2) - 2z^2 - \tfrac{1}{6}, \qquad k_{11}(z) = L(6z^3 + 15z^2 + 6z) - 6z^2 - 12z - \tfrac{1}{2},$$
all superconvergent as $O(1/z)$ with exact leading coefficients `(1/3, -2, -1/6, +1/2)` (making the integrand $O(S^2/s'^3)$). Because exact 1-loop $SU(3)$ ChPT has only $S$- and $P$-wave imaginary parts, the 5-channel system reproduces $t_4^R(S)/S^2 - t_4^R(S_0)/S_0^2$ at $\Lambda^2 = 10^6\,\mathrm{GeV}^2$ across **all five channels** to relative error `I: 7.96e-08`, `S: 8.52e-08`, `A: 9.97e-08`, `SA: 5.27e-75`, `SS: 1.47e-08` (Arb) and `max_rel = 9.972e-08` (independent ISO C++17).

**Single-pass IAM-driven $S+P$ Roy-type continuation** (`iterated = false`, `self_consistent = false`; BE14, $F_0 = 71\,\mathrm{MeV}$, matched at $S_M = -(0.20\,\mathrm{GeV})^2$; above-threshold values evaluated via exact Sokhotski–Plemelj principal-value subtraction so $\operatorname{Im} t_{\mathrm{Roy}} = \operatorname{Im} t_{\mathrm{IAM}}$ identically):

| Input | $\Lambda$ [GeV] | $b_{\mathrm{sub}}^{\mathbf{1}}$ [GeV$^{-4}$] | Pole [MeV] (matched $b$) | Pole [MeV] ($b = 0$) | IAM vs Roy $\mathbf{1}$ (`250/350/450`) | Unitarity deficit $\mathbf{1}$ (`250/350/450`) |
|---|---:|---:|---:|---:|---:|---:|
| 1L IAM | 1.2 | `3.621` | `278.14 - 144.44i` | `295.64 - 151.38i` | `0.01% / 0.16% / 0.34%` | `0.0001 / 0.0011 / 0.0010` |
| 1L IAM | 1.5 | `3.535` | `278.14 - 144.44i` | `295.09 - 151.19i` | `0.01% / 0.16% / 0.34%` | `0.0001 / 0.0011 / 0.0010` |
| 1L IAM | 2.0 | `3.480` | `278.14 - 144.44i` | `294.74 - 151.08i` | `0.01% / 0.16% / 0.34%` | `0.0001 / 0.0011 / 0.0010` |
| 2L IAM | 1.2 | `14.237` | `261.71 - 140.04i` | `338.68 - 168.82i` | `4.06% / 12.03% / 34.55%` | `0.0196 / 0.1017 / 0.2878` |
| 2L IAM | 1.5 | `14.196` | `261.71 - 140.05i` | `337.93 - 168.89i` | `4.06% / 12.02% / 34.54%` | `0.0196 / 0.1017 / 0.2877` |
| 2L IAM | 2.0 | `14.192` | `261.71 - 140.05i` | `337.86 - 168.89i` | `4.06% / 12.02% / 34.54%` | `0.0196 / 0.1017 / 0.2877` |

At $\Lambda = 1.5\,\mathrm{GeV}$, the above-threshold IAM-vs-Roy relative mismatches (`250/350/450 MeV`) in the remaining active channels are: 1L `S: 0.74%/2.26%/5.99%`, `A: 3.04%/6.50%/8.99%`, `SS: 20.46%/54.42%/113.81%`; 2L `S: 3.85%/9.09%/17.98%`, `A: 4.32%/6.01%/5.54%`, `SS: 11.14%/32.12%/72.05%`. The much larger 2L singlet mismatch (`4.1%`–`34.5%`, $b_{\mathrm{sub}}^{\mathbf{1}} = 14.20\,\mathrm{GeV}^{-4}$) directly reflects the violation of analyticity by the standard 2L IAM Sheet-I ghost poles at $|E| \ge 469.28\,\mathrm{MeV}$.

**Iterated self-consistent 5-channel $S+P$ Roy + elastic-unitarity solution** (`iterated = true`, `self_consistent = true`): To impose self-consistency directly, we parameterize $g_R(s) = \sin^2\delta_R(s)/s^2$ on Chebyshev–Lobatto nodes on $[0, E_m^2]$ with exact $C^0$ boundary pins $g_R(0) = (c_{2,R})^2$ and $g_R(E_m^2) = g_R^{\mathrm{IAM}}(E_m^2)$ (eliminating the logarithmic endpoint cusp), keep the UV tail $s' > E_m^2$ fixed to IAM input, and solve $\operatorname{Re} t_R^{\mathrm{Roy}}[\sin^2\delta](s_i) = \frac{1}{2}\sin 2\delta_R(s_i)$ across all 5 $SU(3)$ channels simultaneously via damped Newton / Levenberg–Marquardt (matching at $E_m = 0.40\,\mathrm{GeV}$ stays strictly below the 2L Sheet-I ghost poles):

| UV tail | $\Lambda$ [GeV] | $E_m$ [GeV] | $M_{\mathrm{lo}}$ | Iter | $\|F\|_\infty$ | $b_{\mathrm{sub}}^{\mathbf{1}}$ [GeV$^{-4}$] | Sheet-V Pole [MeV] | Max off-grid def. (`250/350`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1L IAM | 1.2 | 0.40 | 12 | 4 | `2.70e-13` | `4.711` | `277.57 - 140.88i` | `8.4e-5 / 5.8e-4` |
| 1L IAM | 1.5 | 0.40 | 12 | 4 | `2.70e-13` | `4.623` | `277.57 - 140.87i` | `8.4e-5 / 5.8e-4` |
| 1L IAM | 2.0 | 0.40 | 12 | 4 | `2.71e-13` | `4.569` | `277.57 - 140.88i` | `8.4e-5 / 5.8e-4` |
| 2L IAM | 1.2 | 0.40 | 12 | 4 | `7.22e-16` | `10.591` | `271.38 - 136.03i` | `7.6e-5 / 5.2e-4` |
| 2L IAM | 1.5 | 0.40 | 12 | 4 | `2.22e-16` | `10.551` | `271.38 - 136.03i` | `7.6e-5 / 5.2e-4` |
| 2L IAM | 2.0 | 0.40 | 12 | 4 | `3.89e-16` | `10.547` | `271.38 - 136.03i` | `7.6e-5 / 5.2e-4` |
| 1L IAM (sys) | 1.5 | 0.40 | 10 | 4 | `6.86e-14` | `4.488` | `278.00 - 140.73i` | `1.7e-4 / 1.0e-3` |
| 2L IAM (sys) | 1.5 | 0.40 | 10 | 4 | `5.00e-16` | `10.484` | `271.54 - 136.03i` | `1.5e-4 / 9.0e-4` |
| 1L IAM (sys) | 1.5 | 0.45 | 10 | 5 | `4.44e-16` | `4.342` | `279.46 - 139.89i` | `1.2e-4 / 6.0e-4` |
| 2L IAM (sys) | 1.5 | 0.45 | 10 | 5 | `4.73e-13` | `10.396` | `273.64 - 133.32i` | `2.9e-4 / 2.1e-3` |

Notice the dramatic consistency improvement: iterating shifts the 2L pole from `261.71 - 140.05i` (single-pass) back to **`271.38 - 136.03i MeV`** (matching 2L IAM mass `271.81 MeV` to `0.4 MeV`), is cutoff-invariant to `< 0.01 MeV` across $\Lambda = 1.2\text{–}2.0\,\mathrm{GeV}$, shifts by `<= 0.43 MeV` between $M_{\mathrm{lo}} = 10$ and $12$, and shifts by `<= 2.3 MeV` in $\mathrm{Re}$ / `<= 2.7 MeV` in $\mathrm{Im}$ when moving $E_m = 0.40 \to 0.45\,\mathrm{GeV}$. Maximum phase shifts vs IAM at $E_m = 0.40\,\mathrm{GeV}$ remain small (`1L`: `I=0.013, S=0.014, A=0.019, SA=0.018, SS=0.185 rad`; `2L`: `I=0.073, S=0.032, A=0.011, SA=0.012, SS=0.098 rad`).

*Honest caveat:* This is a truncated $S+P$ massless $SU(3)$ twice-subtracted Roy-type system (no $D$-wave or $4\pi/6\pi$ inelastic/Regge tails) with UV input $s' > E_m^2$ held fixed to IAM, not full coupled-channel Roy–Steiner equations with experimental/lattice high-energy input.

### 4.4 LO + NLO Dilaton-ChPT ($\text{dChPT}$) & `2512.12315v2` Audit

Writing $r = F_0/F_D$, the exact massless $SU(n_f)$ LO slopes (in units of $s/(16\pi F_0^2)$) are:
- Singlet $\mathbf{1}$: $\frac{n_f}{2} - \frac{n_f^2 - 2}{2} r^2$ (`nf=2`: $1 - r^2$; `nf=3`: $\frac{3}{2} - \frac{7}{2} r^2$, sign flip at $F_D/F_0 = \sqrt{7/3} \approx 1.527525$).
- Octet $\mathbf{8}_s$: $\frac{n_f}{4} + \frac{1}{2} r^2$ (strictly positive).
- Vector $\mathbf{8}_a$: $\frac{n_f}{12} - \frac{1}{6} r^2$ (`nf=3`: $\frac{1}{4} - \frac{1}{6} r^2$, sign flip at $F_D/F_0 = \sqrt{2/3} \approx 0.8165$).
- Exotic $\mathbf{27}$ (`SS`): $-\frac{1}{2} + \frac{1}{2} r^2$ (sign flip at $F_D/F_0 = 1$, attractive for $F_D < F_0$).

In the canonical radial coordinate $\chi = F_D e^{\sigma/F_D}$, $e^{2\sigma/F_D}[(\partial\sigma)^2/2 + (F_0^2/4)\mathrm{Tr}(\partial U^\dagger \partial U)] = (\partial\chi)^2/2 + (F_0^2/(4F_D^2))\chi^2\mathrm{Tr}(\partial U^\dagger \partial U)$, proving tree-level $\pi\pi \to DD$ vanishes identically at $\mathcal{O}(p^2)$ (and $SU(2)$ at $F_D = F_0$ is free $\mathbb{R}^4$). Forward positivity of massive dilaton exchange is verified symbolically: $\frac{1}{2}\partial_s^2 [g(s)^2/(m_D^2 - s)] = (m_D^2 + (1-\gamma_*)M_0^2)^2 / [F_D^2 (m_D^2 - s)^3] > 0$ for $s < m_D^2$.

Recomputing `arXiv:2512.12315v2` Table 2 gives $\chi^2/6 = 0.6638$ (vs printed `0.66`), Eq. (4.1) linear extrapolation `m_sigma(450) = 857.66 MeV` (vs printed `857(16)`), and Zwicky Eq. (7.3)–(7.4) physical width $\Gamma(\sigma\to\pi\pi) = 282.12\,\mathrm{MeV}$ ($\gamma_* = 0$) down to $188.73\,\mathrm{MeV}$ ($\gamma_* = 2.0$).

## 5. Primary-Source Audit & HPC Pivot Forensic Audit (`audit_report.json`, `hpc_pivot_audit.json`)

- **Dynamic audit (`11` `checked_by_calculation`, zero hardcoded `verified`/`confirmed` booleans, `3` flagged):**
  - `AUD-01`–`AUD-04` (unflagged): `#8095` reproduction (`rel_diff <= 1e-6`).
  - `AUD-05`–`AUD-06` (unflagged): `2512.12315v2` Table 2 $\chi^2/6 = 0.6638$ and Eq. (4.1) `857.66 MeV`.
  - **`AUD-07` (flagged, `rel_diff = 0.6693`):** `2512.12315v2` Eq. (5.1) prints $D^{\eta_b}(0) \sim -1500$ vs $D^{\eta_c}(0) \sim -50$ (ratio `30`), whereas $(m_{\eta_b}/m_{\eta_c})^2 = 9.92$ (`m_sigma = 441 MeV` gives `-605.6` / `-61.0`; `m_sigma = 500 MeV` gives `-471.1` / `-47.5`).
  - **`AUD-08` (flagged, `rel_diff = 0.9962`):** `2312.13761v3` Table 1 prints $\Gamma_{\phi(1020)} = 0.016\,\mathrm{MeV}$ vs PDG total width `4.249 MeV`.
  - `AUD-09` (unflagged): `1102.0172v1` exact checks pass `38/38` (minor printed typo `p i^2` noted in intermediate `k_5`, p. 58, which drops out).
  - **`AUD-10` (flagged, `rel_diff = 2.448`):** `2512.12315v2` Table 2 `N(450)` gluon residue central value `2.00` exceeds dilaton prediction `0.58` by `3.448x` (pull `1.643` due to large fit error).
  - `AUD-11` (unflagged): `2606.14634v1` Eqs. (A7)–(A8) projector orthogonality match.
- **`25` `manual_reading_only` entries:** SHA-256 and byte sizes indexed for all 25 opened arXiv PDFs (kept strictly outside git; zero PDFs redistributed).
- **Read-only HPC pivot audit:** `48,000` rows (`1,200` 40-step trajectories across 4 shards, max unitarity error `3.509e-12`, `93.08%` of `a=0` rows carry a root with $|E| < 0.25$ around the bare toy pole $m=0.2$), honestly classified as `synthetic_toy_benchmark_no_qcd_input`.

## 6. Independent Cross-Check & Tamper Verification

Zero-dependency ISO C++17 (`g++ -std=c++17 -O2 -Wall -Wextra -Werror cpp/crosscheck.cpp`) independently parses `data/results_t1.json` and `data/results_t2.json`, re-evaluates 16 Sheet-V / label-II / large-$n_f$ poles, exact 2L unitarity, 64-point composite Gauss-Legendre 1L dispersive identity (exact sign), the 5-channel massless $SU(3)$ $S+P$ Roy kernel verification on exact 1L ChPT ($\Lambda^2 = 10^6\,\mathrm{GeV}^2$), and dChPT critical ratio:
- `max_pole_diff_MeV = 3.533e-14`
- `max_2L_unit_err = 3.578e-17`
- `gl64_disp_err = 1.648e-17`
- `sp_roy_5ch_rel = 9.972e-08`
- `dchpt_crit_err = 2.168e-19`

All `34/34` adversarial tamper tests (`tests/tamper_suite.py`) reject mutations across T1–T4 (including `S+P` Roy residue/ratio/self-consistency guards), manifest SHA-256 tampering, `python3 -O`, and `PYTHONOPTIMIZE=1`.
