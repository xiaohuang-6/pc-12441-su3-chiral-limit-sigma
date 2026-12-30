# PC-12441: Two-Loop SU(3) Chiral-Limit Scattering Poles, Dispersive Continuation, Dilaton-ChPT, and Primary-Source Audit

[![License](https://img.shields.io/badge/code-Apache--2.0-blue.svg)](LICENSE)
[![Data/Text](https://img.shields.io/badge/text%2Fdata-CC--BY--4.0-green.svg)](LICENSE)

This repository contains a fully reproducible, **partial result** for Physics Commons problem **`PC-12441` (`PC-012441`)**: *The $f_0(500)$ scattering pole in the three-flavor chiral limit of QCD*.

> **Honest scope:** Whether the true nonperturbative $f_0(500)/\sigma$ pole in the exact three-flavor massless chiral limit of QCD ($m_u = m_d = m_s = 0$) stays massive and broad or approaches the origin as a massless/light dilaton remains strictly **open**. Nothing here claims a nonperturbative proof in full QCD.

## Relation to Prior Accepted Work (`#8095`)

Accepted submission **Issue `#8095`** (2026-12-27, one-loop $SU(3)$ IAM chiral-limit poles) independently established the one-loop benchmark and explicitly left open: *"two-loop SU(3) unitarization, chiral-limit SU(3) dispersive equations, NLO dilaton-ChPT and lattice data near this limit are also missing."*

We first **independently reproduce all six printed `#8095` digits** using `GNP02` (`hep-ph/0109056v2` Table II: $L_1^r = 0.56, L_2^r = 1.21, L_3 = -2.79 \times 10^{-3}$, $\mu = 770\,\mathrm{MeV}$, $F_0 = 80\,\mathrm{MeV}$):

| Benchmark (`GNP02`, $F_0 = 80\,\mathrm{MeV}$, 1L IAM) | Issue `#8095` [MeV] | This work (80-dps Arb) [MeV] | ISO C++17 diff [MeV] |
|---|---:|---:|---:|
| Sheet V singlet $\mathbf{1}$ | `312.018 - 144.723i` | `312.018065 - 144.723175i` | `2.248e-14` |
| Sheet V octet $\mathbf{8}_s$ | `421.512 - 324.902i` | `421.511819 - 324.901836i` | `2.406e-15` |
| Label II ($\pi\pi$ cut only, $3\times 3$) | `414.997 - 217.989i` | `414.996616 - 217.989383i` | `1.483e-14` |

We then deliver genuinely new certified results targeting the exact gaps left open by `#8095`.

## Headline Results

1. **T1 — Exact $\mathcal{O}(p^6)$ massless $SU(n_f)$ / $SU(3)$ scattering algebra (`scripts/t1_nnlo_sun_algebra.py`, `data/results_t1.json`):** `38/38` exact SymPy proofs from Bijnens & Lu (`arXiv:1102.0172v1`) and BCE99 (`hep-ph/9907333v1`), including exact $M^2$-log cancellation, exact 1L and 2L unitarity across all 7 irreps (`I, S, A, SA=AS, SS, AA`), exact $SU(3)$ Cayley-Hamilton invariance under $L_0^r$ and $K_4, K_6 \to C_1\text{–}C_4$, exact $n_f = 2$ reduction to GL84/BCEGS97/BCE99 Eq. (5.3), exact BCE99 Table 3/4 RG invariance, unique 2L Sheet-V rim adjacency, exact `arXiv:2606.14634v1` Eqs. (A7)–(A8) projector match, and exact $SU(3)$ double-log coefficients: singlet `ls^2 = 75/256` (`ls*lm = 0`, `lm^2 = 0`), octet `ls^2 = 15/512` (`lm^2 = -15/2048`).
2. **T2 — First 80-dps `python-flint` Arb Krawczyk-certified 2-loop $SU(3)$ IAM poles & global audits (`scripts/t2_arb_twoloop_poles.py`, `data/results_t2.json`):**
   - **BE14 NNLO** (`arXiv:1405.6488`, $F_0 = 71\,\mathrm{MeV}$, $\mu = 0.77\,\mathrm{GeV}$, Table 4 $C_{1..4}^r = (12, 3.0, 4.0, 15)\times 10^{-6}$): singlet $\mathbf{1}$ moves from **`276.556 - 143.081i MeV`** (1L) to **`268.672 - 157.188i MeV`** (2L, $C_i^r=0$) to **`271.810 - 156.406i MeV`** (2L, full $C_i^r$, Krawczyk certified). By contrast, octet $\mathbf{8}_s$ shifts `352.64 - 312.05i` $\to$ `557.453 - 264.524i MeV` and vector $\mathbf{8}_a$ shifts to `435.008 - 34.999i MeV`.
   - **12 PDF-verified LEC sets at $F_0 = 80\,\mathrm{MeV}$:** 1L singlet $\mathrm{Re}\,\sqrt{s_p} \in [306.582, 312.147]\,\mathrm{MeV}$, $\mathrm{Im}\,\sqrt{s_p} \in [-184.913, -126.881]\,\mathrm{MeV}$; 2L ($C_i^r = 0$) singlet $\mathrm{Re}\,\sqrt{s_p} \in [300.954, 307.880]\,\mathrm{MeV}$, $\mathrm{Im}\,\sqrt{s_p} \in [-192.583, -150.631]\,\mathrm{MeV}$.
   - **16-corner $C_{1..4}^r \in \{\pm 20\}\times 10^{-6}$ hypercube (BE14, $F_0 = 71\,\mathrm{MeV}$):** singlet $\mathbf{1}$ stays strictly bounded in $\mathrm{Re} \in [214.731, 308.238]\,\mathrm{MeV}$, $\mathrm{Im} \in [-159.033, -65.882]\,\mathrm{MeV}$.
   - **Exact RG invariance ($\mu = 0.55, 0.77, 1.00, 1.20\,\mathrm{GeV}$):** perturbative `t4_err <= 9.13e-80`, `t6_err <= 1.68e-79`, and the chiral-limit IAM poles are invariant across $\mu$.
   - **Certified polar-ball pole-free origin disks (BE14 2L, $F_0 = 71\,\mathrm{MeV}$):** `R_V = 223.78 MeV` (singlet Sheet V), `R_all8 = 197.50 MeV` (all 8 sheets of the coupled $3\times 3$ system).
   - **8-sheet winding counts & honest Sheet-I ghost-pole audit:** 1L `GNP02` has `0` Sheet-I ghost poles (UHP and LHP). Standard 2L IAM (without mIAM subtraction, cf. `arXiv:0712.2763`) develops far-away conjugate Sheet-I poles at $|E| \ge 469.28\,\mathrm{MeV}$ (`I: 101.7±609.4i, 963.7±470.7i`; `8s: 2.0±571.4i`; `27: 10.2±469.2i, 1097.8±129.7i`), matching the exact `3x3` LHP winding count (`I: 3` inside $[1,1000]\times[-600,-1]\,\mathrm{MeV}$) while staying far from `R_all8 = 197.50 MeV` and the physical Sheet-V $\sigma$.
   - **Large-$n_f$ conformal-window trajectory ($F_0 = 71\,\mathrm{MeV}$, $n_f = 2\to 12$):** with BE14 LECs (`proof.md` §3.5), $m_\sigma$ drops monotonically (`329.27 -> 121.42 MeV` 1L BE14, $\Gamma_\sigma/m_\sigma$: `1.284 -> 0.467`; `351.22 -> 121.73 MeV` 2L BE14 with Table 4 $C_i^r$, $\Gamma_\sigma/m_\sigma$: `1.230 -> 0.809`). Pure one-loop chiral loops ($L_i^r = 0$, zero LECs) likewise drop monotonically and narrow from `339.24 - 167.13i MeV` (`0.985`) at $n_f = 2$ to `128.75 - 36.88i MeV` (`0.573`) at $n_f = 12$, providing a non-dilaton null baseline for interpreting LatKMI `arXiv:2505.08658v2`.
3. **T3 — Exact $SU(3)$ crossing matrices, Roy-type dispersion relations, positivity bounds, and LO+NLO dChPT (`scripts/t3_chiral_dispersion_and_dilaton.py`, `data/results_t3.json`):**
   - Exact $C_{st}^2 = I$, $C_{su} = P C_{st} P$, row sums `[8,0,0,0,0]` ($C_{st}$) and `[1,1,1,1,1]` ($C_{su}$), LO mapping exact.
   - Exact 1L Roy-type dispersive identity (with UV remainder, zero `min` hedge): **`1.653e-59`** (Arb) / **`1.648e-17`** (C++17). Exact 2L double-log dispersive relative error at $\Lambda^2 = 10^6\,\mathrm{GeV}^2$: **`8.496e-07`**.
   - Exact twice-subtracted massless $SU(3)$ $S+P$ Roy derivation (`proof.md` §4.3; exact `S/pi` dimensional balance, four closed-form LHC kernels $k_{00}, k_{01}, k_{10}, k_{11}$ with $u/t = (-1)^{l+l'}$, exact $1/(s'+t)$ residue cancellation, verified on exact 1L ChPT across all 5 channels at $\Lambda^2 = 10^6\,\mathrm{GeV}^2$ to `max_rel = 9.972e-08` in both Arb and ISO C++17):
     - **Exact twice-subtracted ($b_{\mathrm{sub}} \equiv 0$, zero fitted constants, $\|N\mathbf{b}\|_2 = 0$; BE14, $F_0 = 71\,\mathrm{MeV}$):** single-pass IAM-driven (`iterated=false`, NOT self-consistent) gives **1L `295.09 - 151.19i MeV`** and **2L `337.93 - 168.89i MeV`** (`Lambda = 1.5 GeV`); iterated 5-channel self-consistent `S+P` Roy + elastic unitarity (`iterated=true`, $C^0$-matched at $E_m = 0.40\,\mathrm{GeV}$, $M_{\mathrm{lo}} = 12$, $|F|_\infty \le 6.11\times 10^{-16}$) gives **1L `289.08 - 166.80i MeV`** and **2L `297.17 - 232.06i MeV`**.
     - **Subtraction-scheme & crossing-symmetry audit (round-2 update):** unconstrained 5-parameter IAM-fitted $b_{\mathrm{sub}}^R$ poles (`indep5`) are **withdrawn** because they violate the two exact $SU(3)$ crossing constraints ($b_1 - 5b_{8_s} - 4b_{8_a} + 20b_{10} = 0$, $-b_1 - 4b_{8_s} - 16b_{8_a} + 9b_{27} = 0$; $\|N\mathbf{b}\|_2 = 6.0\text{–}65.4\,\mathrm{GeV}^{-4}$). Restricting to the exact rank-3 crossing-symmetric $\mathcal{O}(p^4)$ counterterm `cs3` (`fitted_to_IAM=true`, `independent_of_IAM=false`, $\|N\mathbf{b}\|_2 \le 3.5\times 10^{-14}$) across $E_M = 0.10\text{–}0.30\,\mathrm{GeV}$ yields broad uncertainty envelopes (**1L:** `Re [268.78, 289.08]`, `Im [-166.80, -129.48]i`; **2L:** `Re [259.26, 297.17]`, `Im [-232.06, -119.70]i MeV`, incl. $b_{\mathrm{sub}}=0$); no independent agreement with the exact IAM pole coordinate is claimed.
   - Exact $SU(3)$ LO dChPT slopes (`1: 3/2 - (7/2)(F_0/F_D)^2`, sign flip at $F_D/F_0 = \sqrt{7/3} \approx 1.5275$; `27: -1/2 + (1/2)(F_0/F_D)^2`, sign flip at $F_D/F_0 = 1$), canonical radial redefinition $\chi = F_D e^{\sigma/F_D}$ showing tree-level $\pi\pi \to DD$ vanishes at $\mathcal{O}(p^2)$, and forward positivity bounds (`pi0pi0: 8(2L1+2L2+L3)`, `27: 4(2L1+3L2+L3)`, `pi+pi0: 8L2`).
4. **T4 — Dynamic primary-source PDF audit & read-only HPC toy audit (`scripts/t4_audit_and_forensics.py`, `data/audit_report.json`, `data/hpc_pivot_audit.json`):**
   - `11` `checked_by_calculation` entries (zero hardcoded `verified`/`confirmed` booleans), **`3` programmatically flagged** (`2512.12315v2` Eq. (5.1) `-1500/-50` ratio `30` vs `9.92`; `2512.12315v2` Table 2 `N(450)` `3.45x` central overshoot; `2312.13761v3` Table 1 $\Gamma_{\phi(1020)} = 0.016\,\mathrm{MeV}$ vs PDG `4.249 MeV`), and `25` `manual_reading_only` SHA-256-indexed primary PDFs (zero PDFs redistributed).
   - Forensic audit of `48,000` rows (`1,200` trajectories) in the pre-existing HPC pivot K-matrix run confirms unitarity error `<= 3.51e-12`, honestly classified as `synthetic_toy_benchmark_no_qcd_input`.

## Figures

| 1L vs 2L IAM & Roy-type poles | Large-$n_f$ conformal-window trend | dChPT sign flips & $F_0$ dependence |
|---|---|---|
| ![1L vs 2L poles](figures/fig1_su3_1l_2l_poles.png) | ![Large nf trend](figures/fig2_large_nf_conformal_trend.png) | ![dChPT and F0](figures/fig3_dispersion_dchpt_bounds.png) |

## Verification & Reproduction

Run the full offline verification suite (refuses `python3 -O` and `PYTHONOPTIMIZE=1` with exit code `2`):

```bash
./verify.sh
```

`verify.sh` checks: SHA-256 `manifest.json` integrity, `T1` (`38/38` SymPy checks), `T2` (80-dps Arb Krawczyk certificates, polar-ball origin disks, 8-sheet windings, ghost audit, RG/hypercube/$n_f$ scans), `T3` (crossing matrices, exact 1L/2L dispersive identities, exact 5-ch `S+P` Roy derivation + single-pass & iterated self-consistent continuation, dChPT), `T4` (offline audit invariants), zero-warning ISO C++17 (`g++ -std=c++17 -O2 -Wall -Wextra -Werror cpp/crosscheck.cpp`: `max_pole_diff_MeV=3.533e-14`, `max_2L_unit_err=3.578e-17`, `gl64_disp_err=1.648e-17`, `sp_roy_5ch_rel=9.972e-08`, `dchpt_crit_err=2.168e-19`), `38/38` adversarial tamper tests, post-run manifest stability, and hygiene (`PYC_COUNT=0`, `FORBIDDEN_THIRD_PARTY_FILES=0`, `LEAK_HITS=0`, balanced Markdown math).

## Repository Layout

- `scripts/t1_nnlo_sun_algebra.py` — Exact SymPy $\mathcal{O}(p^6)$ $SU(n_f)$ scattering amplitudes & unitarity/RG/CH proofs
- `scripts/t2_arb_twoloop_poles.py` — 80-dps Arb Krawczyk pole certificates, origin disks, windings, ghost audit, $C_i^r$/$L_i^r$/$F_0$/$\mu$/$n_f$ scans
- `scripts/t3_chiral_dispersion_and_dilaton.py` — $SU(3)$ crossing matrices, positivity bounds, Roy-type continuation, LO+NLO dChPT
- `scripts/t4_audit_and_forensics.py` — Dynamic primary-source audit & HPC pivot forensic audit
- `scripts/make_figures.py` — Deterministic figure generator (`figures/fig{1,2,3}_*.png`)
- `scripts/build_manifest.py` — SHA-256 manifest builder & verifier
- `scripts/check_hygiene.py` — Leak, forbidden-file, `.pyc`, and Markdown math/header validator
- `cpp/crosscheck.cpp` — Zero-dependency ISO C++17 independent cross-checker
- `tests/tamper_suite.py` — 38 adversarial math/physics/schema/manifest/`-O` tamper tests
- `data/` — Certified JSON outputs (`results_t{1,2,3}.json`, `audit_report.json`, `hpc_pivot_audit.json`)
- `proof.md` — Complete mathematical derivations, full tables, and honest limitations
- `log.md`, `trace/events.jsonl` — Chronological bug-catch log and redacted `pc-trace/1` provenance log
- `manifest.json`, `verify.sh`, `LICENSE`
