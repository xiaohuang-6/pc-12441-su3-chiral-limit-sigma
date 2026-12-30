#!/usr/bin/env python3
"""Generate deterministic publication-quality figures for PC-12441."""
from __future__ import annotations

import json
import math
import os
import sys
from pathlib import Path

if not __debug__:
    print("ERROR: Optimized Python (-O / PYTHONOPTIMIZE) is refused.", file=sys.stderr)
    sys.exit(2)

os.environ.setdefault("MPLBACKEND", "Agg")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
FIG_DIR = ROOT / "figures"
FIG_DIR.mkdir(exist_ok=True)


def save_det(fig, path: Path) -> None:
    fig.savefig(path, dpi=180, bbox_inches="tight",
                metadata={"Software": "", "Creation Time": ""})
    plt.close(fig)


def main() -> None:
    t2 = json.loads((ROOT / "data" / "results_t2.json").read_text())
    t3 = json.loads((ROOT / "data" / "results_t3.json").read_text())

    plt.rcParams.update({
        "font.size": 10, "axes.grid": True, "grid.alpha": 0.25,
        "axes.spines.top": False, "axes.spines.right": False,
    })

    # Fig 1: 1-loop vs 2-loop SU(3) chiral-limit poles (Sheet V singlet 1, octet 8_s, vector 8_a, label II)
    fig, ax = plt.subplots(figsize=(7.6, 5.2))
    # All 12 LEC sets at F0 = 80 MeV
    i1x = [v["at_F80"]["1L_I"]["re_MeV"] for v in t2["lec_scan"].values()]
    i1y = [v["at_F80"]["1L_I"]["im_MeV"] for v in t2["lec_scan"].values()]
    i2x = [v["at_F80"]["2L_C0_I"]["re_MeV"] for v in t2["lec_scan"].values()]
    i2y = [v["at_F80"]["2L_C0_I"]["im_MeV"] for v in t2["lec_scan"].values()]
    ax.scatter(i1x, i1y, marker="o", s=38, alpha=0.75, color="#1f77b4", label="1L IAM singlet 1 (12 LECs, $F_0=80$ MeV)")
    ax.scatter(i2x, i2y, marker="s", s=38, alpha=0.75, color="#d62728", label="2L IAM singlet 1 ($C_i^r=0$, 12 LECs, $F_0=80$ MeV)")

    # C_i^r hypercube corners around BE14 (F0=71 MeV)
    cx = [c["re"] for c in t2["C_hypercube_20e6_BE14_F71"]["corners_I"]]
    cy = [c["im"] for c in t2["C_hypercube_20e6_BE14_F71"]["corners_I"]]
    ax.scatter(cx, cy, marker="x", s=34, color="#9467bd", alpha=0.85,
               label=r"BE14 2L corners $C_{1..4}^r \in \{\pm 20\}\times 10^{-6}$ ($F_0=71$ MeV)")

    # Highlight BE14 native F0=71 MeV (1L, 2L C=0, 2L C!=0) and GNP02 F0=80 MeV (Sheet V vs label II)
    be = t2["lec_scan"]["BE14_NNLO"]["at_native"]
    gnp = t2["lec_scan"]["GNP02_fit"]["at_F80"]
    ax.scatter([be["1L_I"]["re_MeV"]], [be["1L_I"]["im_MeV"]], marker="*", s=180, color="#1f77b4", edgecolor="k", zorder=6)
    ax.scatter([be["2L_C_I"]["re_MeV"]], [be["2L_C_I"]["im_MeV"]], marker="*", s=190, color="#d62728", edgecolor="k", zorder=6,
               label=f"BE14 2L ($C_i^r$ Table 4): {be['2L_C_I']['re_MeV']:.1f}{be['2L_C_I']['im_MeV']:+.1f}i MeV")
    ax.scatter([gnp["1L_I"]["re_MeV"]], [gnp["1L_I"]["im_MeV"]], marker="D", s=65, color="#2ca02c", edgecolor="k", zorder=6,
               label=f"GNP02 1L V (#8095): {gnp['1L_I']['re_MeV']:.1f}{gnp['1L_I']['im_MeV']:+.1f}i MeV")
    ax.scatter([gnp["1L_labelII"]["re_MeV"]], [gnp["1L_labelII"]["im_MeV"]], marker="^", s=70, color="#ff7f0e", edgecolor="k", zorder=6,
               label=f"GNP02 1L II ($\\pi\\pi$ only): {gnp['1L_labelII']['re_MeV']:.1f}{gnp['1L_labelII']['im_MeV']:+.1f}i MeV")
    ax.scatter([400.0], [-250.0], marker="P", s=95, color="#8c564b", edgecolor="k", zorder=6,
               label="Oller-Oset (1999) N/D approx.: ~400-250i MeV")

    # Add exact twice-subtracted (b_sub=0) iterated S+P Roy poles & cs3 S_M-scan uncertainty curves
    for r in t3["dispersion_roy_type"]["iterated_exact_twice_subtracted_b0"]:
        if abs(r["Lambda_GeV"] - 1.5) < 1e-6:
            lbl = f"Iterated S+P Roy {r['order']}L ($b_{{\\mathrm{{sub}}}}=0$): {r['re_MeV']:.1f}{r['im_MeV']:+.1f}i MeV"
            ax.scatter([r["re_MeV"]], [r["im_MeV"]], marker="v", s=92,
                       color="#17becf" if r["order"] == 1 else "#e377c2", edgecolor="k", zorder=6, label=lbl)
    for ord_, col, lbl_s in [(1, "#17becf", r"1L cs3 ($S_M$ fit scan)"), (2, "#e377c2", r"2L cs3 ($S_M$ fit scan)")]:
        pts_cs = [r for r in t3["dispersion_roy_type"]["iterated_cs3_IAM_fitted_SM_scan"] if r["order"] == ord_]
        ax.plot([r["re_MeV"] for r in pts_cs], [r["im_MeV"] for r in pts_cs],
                marker=".", ls="-", lw=1.5, color=col, alpha=0.85, zorder=5, label=lbl_s)

    # Certified all-8-sheet pole-free disk for BE14 2L
    R8 = t2["origin_disks"]["BE14_F71_2L_C"]["all_8_sheets_pole_free_R_MeV"]
    th = [math.radians(-90 + 90 * k / 120) for k in range(121)]
    ax.plot([R8 * math.cos(t) for t in th], [R8 * math.sin(t) for t in th],
            ls="--", lw=1.4, color="gray", label=f"2L all-8-sheet pole-free disk ($R={R8:.1f}$ MeV)")

    ax.set_xlim(0, 480)
    ax.set_ylim(-330, 5)
    ax.set_xlabel(r"$\mathrm{Re}\,\sqrt{s_p} = m_\sigma$ [MeV]")
    ax.set_ylabel(r"$\mathrm{Im}\,\sqrt{s_p} = -\Gamma_\sigma/2$ [MeV]")
    ax.set_title(r"PC-12441: Three-flavor chiral-limit $f_0(500)$ poles (1L vs 2L IAM & Roy-type)")
    ax.legend(fontsize=7.6, loc="lower left", framealpha=0.92)
    save_det(fig, FIG_DIR / "fig1_su3_1l_2l_poles.png")

    # Fig 2: Large-n_f conformal-window trajectory (fixed F0 = 71 MeV, BE14)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 4.0))
    rows = t2["large_nf_trajectory_F71"]
    nfs = [r["nf"] for r in rows]
    m1 = [r["1L_BE14"]["re_MeV"] for r in rows]
    m2 = [r["2L_BE14_C"]["re_MeV"] for r in rows]
    g1 = [r["1L_BE14"]["Gamma_over_m"] for r in rows]
    g2 = [r["2L_BE14_C"]["Gamma_over_m"] for r in rows]
    ml0 = [r["1L_L0_pure_loop"]["re_MeV"] for r in rows]
    gl0 = [r["1L_L0_pure_loop"]["Gamma_over_m"] for r in rows]

    ax1.plot(nfs, m1, "o-", color="#1f77b4", label="1L IAM (BE14)")
    ax1.plot(nfs, m2, "s-", color="#d62728", label=r"2L IAM (BE14, $C_i^r$)")
    ax1.plot(nfs, ml0, "^--", color="#2ca02c", label=r"1L IAM (pure loop, $L_i^r=0$)")
    ax1.axvline(3, ls=":", color="gray", lw=1.0)
    ax1.set_xlabel(r"Number of massless flavors $n_f$")
    ax1.set_ylabel(r"Singlet pole mass $m_\sigma$ [MeV] ($F_0 = 71$ MeV)")
    ax1.set_title(r"Mass drop with $n_f$ (no explicit dilaton)")
    ax1.legend(fontsize=8.2)

    ax2.plot(nfs, g1, "o-", color="#1f77b4", label="1L IAM (BE14)")
    ax2.plot(nfs, g2, "s-", color="#d62728", label=r"2L IAM (BE14, $C_i^r$)")
    ax2.plot(nfs, gl0, "^--", color="#2ca02c", label=r"1L IAM (pure loop, $L_i^r=0$)")
    ax2.axvline(3, ls=":", color="gray", lw=1.0)
    ax2.set_xlabel(r"Number of massless flavors $n_f$")
    ax2.set_ylabel(r"Width-to-mass ratio $\Gamma_\sigma / m_\sigma$")
    ax2.set_title(r"Chiral-loop narrowing vs $n_f$")
    ax2.legend(fontsize=8.2)
    fig.suptitle(r"PC-12441: $SU(n_f)$ chiral-limit singlet pole trajectory (fixed $F_0=71$ MeV)", y=1.02)
    save_det(fig, FIG_DIR / "fig2_large_nf_conformal_trend.png")

    # Fig 3: dChPT SU(3) LO slope sign-flip & F_D/F_0 dichotomy + F_0 sensitivity
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 4.0))
    rs = [0.7 + 2.8 * k / 200.0 for k in range(201)]
    c1 = [1.5 - 3.5 / (x * x) for x in rs]
    c8 = [0.75 + 0.5 / (x * x) for x in rs]
    c27 = [-0.5 + 0.5 / (x * x) for x in rs]
    ax1.plot(rs, c1, color="#d62728", lw=2.0, label=r"Singlet $\mathbf{1}$: $\frac{3}{2} - \frac{7}{2}(F_0/F_D)^2$")
    ax1.plot(rs, c8, color="#1f77b4", lw=1.8, label=r"Octet $\mathbf{8}_s$: $\frac{3}{4} + \frac{1}{2}(F_0/F_D)^2$")
    ax1.plot(rs, c27, color="#2ca02c", lw=1.8, label=r"Exotic $\mathbf{27}$: $-\frac{1}{2} + \frac{1}{2}(F_0/F_D)^2$")
    ax1.axhline(0, color="k", lw=0.9)
    ax1.axvline(math.sqrt(7.0 / 3.0), ls="--", color="#d62728", lw=1.1, label=r"$\mathbf{1}$ sign flip: $\sqrt{7/3}\approx 1.528$")
    ax1.axvline(1.0, ls=":", color="#2ca02c", lw=1.2, label=r"$\mathbf{27}$ sign flip: $F_D/F_0=1$")
    ax1.set_ylim(-5.5, 2.5)
    ax1.set_xlabel(r"$F_D / F_0$")
    ax1.set_ylabel(r"LO $S$-wave slope coeff. [$s/(16\pi F_0^2)$]")
    ax1.set_title(r"$SU(3)$ massless dChPT slope sign flips")
    ax1.legend(fontsize=7.6, loc="lower right")

    fscan = t2["F0_scan_BE14"]
    f0s = [r["F0_MeV"] for r in fscan]
    ax2.plot(f0s, [r["p1_re"] for r in fscan], "o-", color="#1f77b4", label=r"1L $m_\sigma$")
    ax2.plot(f0s, [r["p2_re"] for r in fscan], "s-", color="#d62728", label=r"2L $m_\sigma$ ($C_i^r$)")
    ax2.plot(f0s, [-r["p1_im"] for r in fscan], "o--", color="#1f77b4", alpha=0.7, label=r"1L $\Gamma_\sigma/2$")
    ax2.plot(f0s, [-r["p2_im"] for r in fscan], "s--", color="#d62728", alpha=0.7, label=r"2L $\Gamma_\sigma/2$ ($C_i^r$)")
    ax2.set_xlabel(r"Chiral-limit decay constant $F_0$ [MeV]")
    ax2.set_ylabel(r"Pole coordinate [MeV]")
    ax2.set_title(r"BE14 $F_0$ dependence (1L vs 2L IAM)")
    ax2.legend(fontsize=8.2)
    fig.suptitle(r"PC-12441: Dilaton-ChPT vs ChPT chiral-limit diagnostics", y=1.02)
    save_det(fig, FIG_DIR / "fig3_dispersion_dchpt_bounds.png")
    print("FIGURES_OK=3")


if __name__ == "__main__":
    main()
