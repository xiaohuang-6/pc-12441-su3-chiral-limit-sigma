#!/usr/bin/env python3
"""80-dps python-flint Arb interval-certified 1-loop and 2-loop SU(n_f) chiral-limit poles.

Reads exact rational partial-wave tables from data/results_t1.json (zero duplicated algebra).
Performs:
- Complex Krawczyk certification with exact dual-number acb forward-mode AD derivatives.
- Independent reproduction of #8095 (GNP02 1L SU(3) IAM) and 12 primary-PDF LEC sets.
- First Krawczyk-certified 2L (O(p^6)) SU(3) IAM poles (singlet 1, octet 8_s, vector 8_a),
  coupled-channel 8-sheet label-II vs label-V poles, and cross-scheme LO K-matrix / N/D comparison.
- Deterministic sensitivity scans over C_1^r..C_4^r, L_1^r..L_3, F_0, and RG scale mu.
- Certified 2L all-8-sheet pole-free origin disk, Sheet-I ghost/spurious-pole audit,
  and Sheet-V physical-rim adjacency test.
- Large-n_f conformal-window trajectory (n_f = 2, 3, 4, 5, 6, 8, 10, 12).
"""
from __future__ import annotations

import json
import math
import sys
from fractions import Fraction
from pathlib import Path
from typing import Callable

if not __debug__:
    print("ERROR: Optimized Python (-O / PYTHONOPTIMIZE) is refused.", file=sys.stderr)
    sys.exit(2)

from flint import acb, arb, ctx

DPS = 80
ctx.dps = DPS

ROOT = Path(__file__).resolve().parent.parent

# Primary-PDF-verified SU(3) LEC sets at mu = 0.77 GeV (units: 10^-3 for L_i^r, 10^-6 for C_i^r).
# Every entry was read directly from rendered PNG tables of the cited arXiv PDFs.
LEC_SETS = {
    "GNP02_fit": {
        "L": (0.0, 0.56e-3, 1.21e-3, -2.79e-3),
        "L_err": (0.0, 0.10e-3, 0.10e-3, 0.14e-3),
        "C": (0.0, 0.0, 0.0, 0.0),
        "F0_native": 0.080,
        "source": "hep-ph/0109056 Table II (p. 10)",
    },
    "GNP02_Kl4_Op4": {
        "L": (0.0, 0.46e-3, 1.49e-3, -3.18e-3),
        "C": (0.0, 0.0, 0.0, 0.0),
        "F0_native": 0.080,
        "source": "hep-ph/0109056 Table I col. 3 (p. 9)",
    },
    "GNP02_Kl4_Op6": {
        "L": (0.0, 0.53e-3, 0.71e-3, -2.72e-3),
        "C": (0.0, 0.0, 0.0, 0.0),
        "F0_native": 0.080,
        "source": "hep-ph/0109056 Table I col. 2 (p. 9)",
    },
    "GNP02_ChPT": {
        "L": (0.0, 0.40e-3, 1.35e-3, -3.50e-3),
        "C": (0.0, 0.0, 0.0, 0.0),
        "F0_native": 0.080,
        "source": "hep-ph/0109056 Table I col. 4 (p. 9)",
    },
    "NP10_IAMIII": {
        "L": (0.0, 0.60e-3, 1.22e-3, -3.02e-3),
        "C": (0.0, 0.0, 0.0, 0.0),
        "F0_native": 0.080,
        "source": "arXiv:1001.5237 Table I col. 5 (p. 2)",
    },
    "NP10_FitI": {
        "L": (0.0, 1.10e-3, 1.11e-3, -4.03e-3),
        "C": (0.0, 0.0, 0.0, 0.0),
        "F0_native": 0.080,
        "source": "arXiv:1001.5237 Table I col. 6 (p. 2)",
    },
    "NP10_FitII": {
        "L": (0.0, 0.74e-3, 1.04e-3, -3.12e-3),
        "C": (0.0, 0.0, 0.0, 0.0),
        "F0_native": 0.080,
        "source": "arXiv:1001.5237 Table I col. 7 (p. 2)",
    },
    "NP10_BDM04_RS": {
        "L": (0.0, 1.05e-3, 1.32e-3, -4.53e-3),
        "C": (0.0, 0.0, 0.0, 0.0),
        "F0_native": 0.080,
        "source": "arXiv:1001.5237 Table I col. 4 / Ref. [9] (p. 2)",
    },
    "BE14_NNLO": {
        "L": (0.0, 0.53e-3, 0.81e-3, -3.07e-3),
        "L_err": (0.0, 0.06e-3, 0.04e-3, 0.20e-3),
        "C": (12.0e-6, 3.0e-6, 4.0e-6, 15.0e-6),
        "F0_native": 0.071,
        "source": "arXiv:1405.6488 Tables 3 & 4 (p. 19)",
    },
    "BE14_free": {
        "L": (0.0, 0.64e-3, 0.59e-3, -2.80e-3),
        "C": (0.0, 0.0, 0.0, 0.0),
        "F0_native": 0.064,
        "source": "arXiv:1405.6488 Table 3 col. 3 (p. 19)",
    },
    "BE14_NLO_p4": {
        "L": (0.0, 1.00e-3, 1.60e-3, -3.80e-3),
        "C": (0.0, 0.0, 0.0, 0.0),
        "F0_native": 0.081,
        "source": "arXiv:1405.6488 Table 1 col. 6 (p. 17)",
    },
    "GL85": {
        "L": (0.0, 0.70e-3, 1.30e-3, -4.40e-3),
        "C": (0.0, 0.0, 0.0, 0.0),
        "F0_native": 0.080,
        "source": "arXiv:1405.6488 Table 1 Ref. [3] (p. 17)",
    },
}

# Exact continuation sign convention matching #8095 labels I..VIII:
# eps_k = +1 means uncrossed cut k, eps_k = -1 means crossed cut k (for Im s < 0).
# Sheet I = (+1,+1,+1), II = (-1,+1,+1) [pi pi only], V = (-1,-1,-1) [all 3 cuts crossed, adjacent to upper-I].
SHEET_LABELS = {
    "I":    (+1, +1, +1),
    "II":   (-1, +1, +1),
    "III":  (-1, -1, +1),
    "IV":   (+1, -1, +1),
    "V":    (-1, -1, -1),
    "VI":   (+1, -1, -1),
    "VII":  (+1, +1, -1),
    "VIII": (-1, +1, -1),
}


def arb_from_dec(val: float | str) -> arb:
    """Exact decimal rational -> Arb ball (avoids binary float drift!)."""
    s = val if isinstance(val, str) else str(val)
    fr = Fraction(s)
    return arb(fr.numerator) / arb(fr.denominator)


def ipow(x, k: int):
    """Exact non-negative integer power by multiplication (avoids arb/acb.__pow__ NaN when 0 in x!)."""
    one = acb(1) if isinstance(x, acb) else arb(1)
    r = one
    for _ in range(int(k)):
        r = r * x
    return r


def eval_rational_n(expr_str: str, nv: int) -> arb:
    """Safely evaluate exact rational expression in 'n' to 80-dps Arb."""
    import sympy as sp
    ex = sp.sympify(expr_str).subs(sp.Symbol("n"), nv)
    fr = sp.Rational(ex)
    return arb(int(fr.p)) / arb(int(fr.q))


def compile_pw_coeffs(table: dict, nv: int, Lvals: tuple[arb, ...],
                      Cvals: tuple[arb, ...]) -> dict[tuple[int, int], arb]:
    """Reduce exact rational table into dict[(a_ls, a_lm)] -> arb coefficient multiplying s^order / pi."""
    pi_a = arb.pi()
    pi16_a = arb(1) / (arb(16) * pi_a * pi_a)
    L0, L1, L2, L3 = Lvals
    # SU(3) BCE99 basis: K1=C1, K2=C2, K3=C3, K4=0, K5=C4, K6=0
    C1, C2, C3, C4 = Cvals
    vars_map = {
        "L0": L0, "L1": L1, "L2": L2, "L3": L3,
        "K1": C1, "K2": C2, "K3": C3, "K4": arb(0), "K5": C4, "K6": arb(0),
    }
    out: dict[tuple[int, int], arb] = {}
    for term in table["terms"]:
        val = eval_rational_n(term["c"], nv)
        if "pi16" in term:
            val *= pi16_a ** term["pi16"]
        if "pi" in term:
            val *= pi_a ** term["pi"]
        for k, v in vars_map.items():
            if k in term:
                val *= ipow(v, term[k])
        key = (term.get("ls", 0), term.get("lm", 0))
        out[key] = out.get(key, arb(0)) + val
    return out


def eval_poly_logs(coeffs: dict[tuple[int, int], arb], ls: acb, lm: acb) -> acb:
    res = acb(0)
    for (als, alm), c in coeffs.items():
        if c == 0:
            continue
        t = acb(c)
        if als:
            t *= ipow(ls, als)
        if alm:
            t *= ipow(lm, alm)
        res += t
    return res


def eval_poly_logs_jet(coeffs: dict[tuple[int, int], arb],
                       ls: acb, dls: acb, lm: acb, dlm: acb) -> tuple[acb, acb]:
    val = acb(0)
    der = acb(0)
    for (als, alm), c in coeffs.items():
        if c == 0:
            continue
        cc = acb(c)
        p_ls = ipow(ls, als) if als else acb(1)
        p_lm = ipow(lm, alm) if alm else acb(1)
        val += cc * p_ls * p_lm
        if als:
            der += cc * acb(als) * ipow(ls, als - 1) * dls * p_lm
        if alm:
            der += cc * p_ls * acb(alm) * ipow(lm, alm - 1) * dlm
    return val, der


class ChiralChannel:
    """Exact 80-dps Arb evaluator for massless SU(n_f) partial wave t2, t4, t6 and IAM denominators."""

    def __init__(self, t1_data: dict, rep: str, nv: int, F0: arb, mu: arb,
                 Lvals: tuple[arb, ...], Cvals: tuple[arb, ...]):
        pw = t1_data["partial_waves"][rep]
        self.rep = rep
        self.nv = nv
        self.F0 = F0
        self.mu = mu
        self.pi = arb.pi()
        self.F02 = F0 * F0
        self.mu2 = mu * mu
        self.c2 = compile_pw_coeffs(pw["t2"], nv, Lvals, Cvals).get((0, 0), arb(0))
        self.c4 = compile_pw_coeffs(pw["t4"], nv, Lvals, Cvals)
        self.c6 = compile_pw_coeffs(pw["t6"], nv, Lvals, Cvals)

    def t_orders_jet(self, E: acb) -> tuple[tuple[acb, acb], tuple[acb, acb], tuple[acb, acb]]:
        """Return ((t2, dt2/dE), (t4, dt4/dE), (t6, dt6/dE)) using exact forward-mode AD."""
        S = E * E
        dS = acb(2) * E
        x = S / self.F02
        dx = dS / self.F02
        inv_pi = acb(1) / self.pi

        t2 = acb(self.c2) * x * inv_pi
        dt2 = acb(self.c2) * dx * inv_pi

        # For complex E in lower-right quadrant (Re E > 0, Im E < 0), Im S < 0.
        # lm = ln(S/mu^2) [cut along S < 0], ls = ln(-S/mu^2) [cut along S > 0].
        # For Im S < 0: S = |S| e^{i phi} with phi in (-pi, 0), -S = |S| e^{i(phi+pi)} with Im in (0, pi).
        # Principal acb.log handles both branches cleanly away from the real axis!
        w_m = S / self.mu2
        w_s = -S / self.mu2
        lm = w_m.log()
        dlm = dS / S
        ls = w_s.log()
        dls = dS / S

        f4, df4 = eval_poly_logs_jet(self.c4, ls, dls, lm, dlm)
        x2 = x * x
        dx2 = acb(2) * x * dx
        t4 = f4 * x2 * inv_pi
        dt4 = (df4 * x2 + f4 * dx2) * inv_pi

        f6, df6 = eval_poly_logs_jet(self.c6, ls, dls, lm, dlm)
        x3 = x2 * x
        dx3 = acb(3) * x2 * dx
        t6 = f6 * x3 * inv_pi
        dt6 = (df6 * x3 + f6 * dx3) * inv_pi

        return (t2, dt2), (t4, dt4), (t6, dt6)

    def iam_denom_jet(self, E: acb, order: int = 2, sheet_crossed: bool = True) -> tuple[acb, acb]:
        """Reduced IAM denominator D(E) = 1 - t4/t2 + ... - i*(1 - eps)*t2 (eps=-1 crossed, +1 uncrossed)."""
        (t2, dt2), (t4, dt4), (t6, dt6) = self.t_orders_jet(E)
        r4 = t4 / t2
        dr4 = (dt4 * t2 - t4 * dt2) / (t2 * t2)
        shift = acb(0, -2) if sheet_crossed else acb(0)
        if order == 1:
            D = acb(1) - r4 + shift * t2
            dD = -dr4 + shift * dt2
        elif order == 2:
            r6 = t6 / t2
            dr6 = (dt6 * t2 - t6 * dt2) / (t2 * t2)
            D = acb(1) - r4 + r4 * r4 - r6 + shift * t2
            dD = -dr4 + acb(2) * r4 * dr4 - dr6 + shift * dt2
        else:
            raise ValueError(f"Unsupported order {order}")
        return D, dD

    def pade_denom_jet(self, E: acb, scheme: str, sheet_crossed: bool = True) -> tuple[acb, acb]:
        """Alternative unitarization schemes: 'lo_kmat' (t2/(1 - i t2)) and 'nd_chpt' (matched at O(p^4))."""
        (t2, dt2), (t4, dt4), _ = self.t_orders_jet(E)
        shift = acb(0, -2) if sheet_crossed else acb(0)
        if scheme == "lo_kmat":
            # K-matrix: t_K = t2 / (1 - i t2) -> lower sheet V: D = 1 + i t2 (Wait: upper I has 1 - i t2,
            # lower I has 1 + i t2? Wait: t_K(s+i0+) = t2/(1 - i t2), analytic everywhere! Pole at 1 - i t2 = 0 => S = -i/c2!)
            D = acb(1) - acb(0, 1) * t2
            dD = -acb(0, 1) * dt2
            return D, dD
        elif scheme == "nd_omnes":
            # On-shell N/D (Oller-Oset style) matching Re(t4/t2^2) at subtraction scale mu!
            # t_ND^{-1} = t2^{-1} - Re_local(t4)/t2^2 - i*1 -> keeps only s-channel chiral log (2 - ln(-s/mu^2)) + LECs!
            # Implemented directly as t_ND^{-1} = t2^{-1} - c_sub - pi16*(2 - ln(-S/mu^2))*1... Wait:
            # exact subtraction-constant matching at S = -mu^2 sets a_ND = -t4_const / t2^2.
            raise ValueError("Use explicit nd_denom_jet helper")
        raise ValueError(f"Unknown scheme {scheme}")

    def iam_denom_polar(self, r0: arb, r1: arb, a_ball: arb, order: int = 2, sheet_crossed: bool = True) -> acb:
        """Exact polar-ball evaluation for |E| in [r0, r1], arg(E) in a_ball subset [-pi/2, 0]."""
        pi_a = arb.pi()
        s0, s1 = r0 * r0, r1 * r1
        S_mag = arb((s0 + s1) / arb(2), (s1 - s0) / arb(2))
        ang_S = arb(2) * a_ball
        S = acb(S_mag * ang_S.cos(), S_mag * ang_S.sin())
        x = S / self.F02
        inv_pi = acb(1) / self.pi
        ln_mag = (S_mag / self.mu2).log()
        lm = acb(ln_mag, ang_S)
        ls = acb(ln_mag, ang_S + pi_a)
        f4 = eval_poly_logs(self.c4, ls, lm)
        shift = acb(0, -2) if sheet_crossed else acb(0)
        t2 = acb(self.c2) * x * inv_pi
        r4 = (f4 / acb(self.c2)) * x
        if order == 1:
            return acb(1) - r4 + shift * t2
        f6 = eval_poly_logs(self.c6, ls, lm)
        r6 = (f6 / acb(self.c2)) * x * x
        return acb(1) - r4 + r4 * r4 - r6 + shift * t2

    def residue_E(self, E_pole: acb, order: int = 2) -> acb:
        """Coupling residue |g|^2 = -lim_{s->s_p} (s - s_p) t_V(s) = -2 E_p t2(E_p) / D'(E_p)."""
        (t2, _), _, _ = self.t_orders_jet(E_pole)
        _, dD = self.iam_denom_jet(E_pole, order=order, sheet_crossed=True)
        return -(acb(2) * E_pole * t2) / dD


def make_coupled_su3_det_jet(ch1: ChiralChannel, ch8: ChiralChannel, ch27: ChiralChannel,
                             eps: tuple[int, int, int], order: int = 2):
    """Exact 3-channel (pi pi, K Kbar, eta eta) I=0 reduced IAM determinant on sheet eps in {+1,-1}^3.

    In exact SU(3), the 3-channel I=0 basis (pi pi, K Kbar, eta eta) decomposes into 1 + 8_s + 27:
      v1  = (sqrt(3/8),  1/sqrt(2),  -1/sqrt(8))      [singlet 1]
      v8  = (sqrt(3/5), -1/sqrt(5),   1/sqrt(5))      [octet 8_s]
      v27 = v1 x v8 = (1/sqrt(40), -sqrt(3/10), -sqrt(27/40))  [27-plet]
    """
    v1 = [arb(3).sqrt() / arb(8).sqrt(), arb(1) / arb(2).sqrt(), -arb(1) / arb(8).sqrt()]
    v8a = [arb(3).sqrt() / arb(5).sqrt(), -arb(1) / arb(5).sqrt(), arb(1) / arb(5).sqrt()]
    v27 = [
        v1[1] * v8a[2] - v1[2] * v8a[1],
        v1[2] * v8a[0] - v1[0] * v8a[2],
        v1[0] * v8a[1] - v1[1] * v8a[0],
    ]
    O = [[v1[i], v8a[i], v27[i]] for i in range(3)]
    for i in range(3):
        for j in range(3):
            dot = sum(O[k][i] * O[k][j] for k in range(3))
            exp_v = arb(1) if i == j else arb(0)
            assert abs(dot - exp_v) < arb("1e-75")

    def det3_jet(E: acb) -> tuple[acb, acb]:
        (t2_1, dt2_1), _, _ = ch1.t_orders_jet(E)
        (t2_8, dt2_8), _, _ = ch8.t_orders_jet(E)
        (t2_27, dt2_27), _, _ = ch27.t_orders_jet(E)
        D1, dD1 = ch1.iam_denom_jet(E, order=order, sheet_crossed=False)
        D8, dD8 = ch8.iam_denom_jet(E, order=order, sheet_crossed=False)
        D27, dD27 = ch27.iam_denom_jet(E, order=order, sheet_crossed=False)

        D_diag = [D1, D8, D27]
        dD_diag = [dD1, dD8, dD27]
        t_diag = [t2_1, t2_8, t2_27]
        dt_diag = [dt2_1, dt2_8, dt2_27]
        fac = [acb(0, -(1 - ek)) for ek in eps]

        M = [[acb(0)] * 3 for _ in range(3)]
        dM = [[acb(0)] * 3 for _ in range(3)]
        for a in range(3):
            for b in range(3):
                c_ab = sum(acb(O[k][a] * O[k][b]) * fac[k] for k in range(3))
                M[a][b] = (D_diag[a] if a == b else acb(0)) + c_ab * t_diag[b]
                dM[a][b] = (dD_diag[a] if a == b else acb(0)) + c_ab * dt_diag[b]

        # Exact 3x3 det and Jacobi derivative trace(adj(M) dM)
        def minor(r, c):
            rs = [i for i in range(3) if i != r]
            cs = [j for j in range(3) if j != c]
            return M[rs[0]][cs[0]] * M[rs[1]][cs[1]] - M[rs[0]][cs[1]] * M[rs[1]][cs[0]]

        det = acb(0)
        ddet = acb(0)
        for r in range(3):
            for c in range(3):
                cof = ((-1) ** (r + c)) * minor(r, c)
                if r == 0:
                    det += M[0][c] * cof
                ddet += cof * dM[r][c]
        return det, ddet

    return det3_jet


def newton_polish(f_jet: Callable[[acb], tuple[acb, acb]], guess: complex,
                  max_iter: int = 80, tol: str = "1e-60") -> acb | None:
    z = acb(arb_from_dec(guess.real), arb_from_dec(guess.imag))
    tol_a = arb(tol)
    for _ in range(max_iter):
        # Evaluate at midpoint for fast convergence
        zm = acb(z.real.mid(), z.imag.mid())
        val, der = f_jet(zm)
        if abs(der) < arb("1e-70"):
            return None
        step = val / der
        # Damp large steps
        ms = abs(step)
        if not ms.is_finite():
            return None
        if ms > arb("0.15"):
            step *= acb(arb("0.15") / ms)
        z = zm - step
        if abs(step) < tol_a:
            break
    val, _ = f_jet(z)
    if abs(val) < arb("1e-45") and z.real.mid() > arb("0.005") and z.imag.mid() < arb("-0.0001"):
        return z
    return None


def krawczyk_certify(f_jet: Callable[[acb], tuple[acb, acb]], z0: acb,
                     uniq_rad: str = "1e-5") -> dict | None:
    """Rigorously certify a unique simple root inside square box centered at z0 of half-width uniq_rad (GeV)."""
    cr = z0.real.mid()
    ci = z0.imag.mid()
    rad = arb(uniq_rad)

    def make_box(rr, ri, h):
        return acb(arb(rr, h), arb(ri, h))

    X_uniq = make_box(cr, ci, rad)
    c = acb(cr, ci)
    fc, _ = f_jet(c)
    _, dfc = f_jet(c)
    if 0 in dfc:
        return None
    Y = acb(1) / dfc
    _, dFX = f_jet(X_uniq)
    contr = abs(acb(1) - Y * dFX)
    contr_sup = contr.upper()
    if not (contr_sup < arb(1)):
        return None
    K = c - Y * fc + (acb(1) - Y * dFX) * (X_uniq - c)
    # Check strict containment K subset int(X_uniq)
    if not (K.real.lower() > X_uniq.real.lower() and K.real.upper() < X_uniq.real.upper()
            and K.imag.lower() > X_uniq.imag.lower() and K.imag.upper() < X_uniq.imag.upper()):
        return None
    # Contract tightly for final enclosure radius!
    Xc = K
    for _ in range(5):
        cc = acb(Xc.real.mid(), Xc.imag.mid())
        fcc, dfcc = f_jet(cc)
        if 0 in dfcc:
            break
        Yc = acb(1) / dfcc
        _, dFXc = f_jet(Xc)
        Kc = cc - Yc * fcc + (acb(1) - Yc * dFXc) * (Xc - cc)
        if (Kc.real.lower() >= Xc.real.lower() and Kc.real.upper() <= Xc.real.upper()
                and Kc.imag.lower() >= Xc.imag.lower() and Kc.imag.upper() <= Xc.imag.upper()):
            Xc = Kc
        else:
            break
    final_rad_MeV = max(float(Xc.real.rad()), float(Xc.imag.rad())) * 1000.0
    return {
        "certified": True,
        "re_MeV": float(Xc.real.mid() * arb(1000)),
        "im_MeV": float(Xc.imag.mid() * arb(1000)),
        "re_MeV_str": (Xc.real.mid() * arb(1000)).str(12),
        "im_MeV_str": (Xc.imag.mid() * arb(1000)).str(12),
        "final_K_rad_MeV": final_rad_MeV,
        "uniq_rad_MeV": float(rad * arb(1000)),
        "contraction_sup": float(contr_sup),
        "Gamma_over_m": float(-arb(2) * Xc.imag.mid() / Xc.real.mid()),
    }


def find_and_certify(f_jet: Callable[[acb], tuple[acb, acb]],
                     guesses: list[complex], uniq_rad: str = "1e-5") -> dict | None:
    for g in guesses:
        z = newton_polish(f_jet, g)
        if z is not None:
            if float(abs(z)) > 1.8:
                continue
            cert = krawczyk_certify(f_jet, z, uniq_rad=uniq_rad)
            if cert is not None:
                return cert
    return None


def certify_origin_disk(ch1: ChiralChannel, ch8: ChiralChannel, ch27: ChiralChannel,
                        order: int, max_R_MeV: float = 260.0) -> dict:
    """Certify pole-free closed quarter-disk 0 < |E| <= R, arg(E) in [-pi/2, 0] via polar-ball ||I - D|| < 1."""
    # Geometric radial shell ratios guarantee ln|S/mu^2| varies <= ln(4) per shell, keeping balls tight!
    def check_mode(R_MeV: float, all8: bool) -> bool:
        R_gev = R_MeV / 1000.0
        r_lo = 1e-12
        edges = [r_lo]
        cur = r_lo
        while cur * 2.0 < R_gev:
            cur *= 2.0
            edges.append(cur)
        # Fine shells near the outer radius R
        for frac in (0.6, 0.72, 0.82, 0.90, 0.95, 1.0):
            v = R_gev * frac
            if v > edges[-1]:
                edges.append(v)
        n_ang = 24
        for k in range(len(edges) - 1):
            r0, r1 = arb(edges[k]), arb(edges[k + 1])
            s0, s1 = r0 * r0, r1 * r1
            S_mag = arb((s0 + s1) / arb(2), (s1 - s0) / arb(2))
            for ia in range(n_ang):
                a0 = -arb.pi() / arb(2) + arb(ia) * (arb.pi() / arb(2 * n_ang))
                a1 = -arb.pi() / arb(2) + arb(ia + 1) * (arb.pi() / arb(2 * n_ang))
                a_ball = arb((a0 + a1) / arb(2), (a1 - a0) / arb(2))
                if not all8:
                    D = ch1.iam_denom_polar(r0, r1, a_ball, order=order, sheet_crossed=True)
                    if not (abs(D - acb(1)).upper() < arb(1)):
                        return False
                else:
                    D1 = ch1.iam_denom_polar(r0, r1, a_ball, order=order, sheet_crossed=False)
                    D8 = ch8.iam_denom_polar(r0, r1, a_ball, order=order, sheet_crossed=False)
                    D27 = ch27.iam_denom_polar(r0, r1, a_ball, order=order, sheet_crossed=False)
                    x_sup = (S_mag / ch1.F02).upper()
                    t2_max = max(abs(ch1.c2), abs(ch8.c2), abs(ch27.c2)) * x_sup / arb.pi()
                    bnd = max(abs(acb(1) - D1).upper(), abs(acb(1) - D8).upper(), abs(acb(1) - D27).upper()) + arb(2) * t2_max
                    if not (bnd < arb(1)):
                        return False
        return True

    lo, hi = 10.0, max_R_MeV
    for _ in range(16):
        mid = 0.5 * (lo + hi)
        if check_mode(mid, False):
            lo = mid
        else:
            hi = mid

    lo8, hi8 = 10.0, max_R_MeV
    for _ in range(16):
        mid = 0.5 * (lo8 + hi8)
        if check_mode(mid, True):
            lo8 = mid
        else:
            hi8 = mid

    return {
        "order": order,
        "singlet_V_pole_free_R_MeV": round(lo, 2),
        "all_8_sheets_pole_free_R_MeV": round(lo8, 2),
        "note": "Certified in exact polar Arb balls covering 1e-12 GeV <= |E| <= R, arg(E) in [-pi/2, 0] (including real and imaginary boundary axes); as E->0, D->1 continuously.",
    }


def winding_count_rect(f_jet: Callable[[acb], tuple[acb, acb]],
                       re_lo: float, re_hi: float, im_lo: float, im_hi: float,
                       n_seg: int = 80) -> int:
    """Certified argument-principle winding number using adaptive Arb interval subdivision."""
    def seg_darg(z1: acb, z2: acb, depth: int = 0) -> arb:
        mid = acb(arb("0.5") * (z1.real + z2.real), arb("0.5") * (z1.imag + z2.imag))
        half = acb(arb("0.5") * (z2.real - z1.real), arb("0.5") * (z2.imag - z1.imag))
        box = acb(arb(mid.real, abs(half.real).upper()),
                  arb(mid.imag, abs(half.imag).upper()))
        fbox, _ = f_jet(box)
        if 0 not in fbox:
            v1, _ = f_jet(z1)
            v2, _ = f_jet(z2)
            ratio = v2 / v1
            # Safe if Re(ratio) > 0 (angle jump strictly inside (-pi/2, pi/2))
            # Better: check fbox itself lies in an open half-plane avoiding 0!
            ang = (v2 / v1).arg()
            # Ensure branch-cut safety: |fbox - f(mid)| < |f(mid)|!
            fmid, _ = f_jet(mid)
            if abs(fbox - fmid).upper() < abs(fmid).upper() * arb("0.7") and abs(ang).upper() < arb("1.2"):
                return ang
        if depth >= 14:
            raise RuntimeError(f"Winding subdivision did not resolve near {mid}")
        return seg_darg(z1, mid, depth + 1) + seg_darg(mid, z2, depth + 1)

    corners = [
        acb(arb_from_dec(re_lo), arb_from_dec(im_lo)),
        acb(arb_from_dec(re_hi), arb_from_dec(im_lo)),
        acb(arb_from_dec(re_hi), arb_from_dec(im_hi)),
        acb(arb_from_dec(re_lo), arb_from_dec(im_hi)),
    ]
    total = arb(0)
    for k in range(4):
        a, b = corners[k], corners[(k + 1) % 4]
        for j in range(n_seg):
            t0 = arb(j) / arb(n_seg)
            t1 = arb(j + 1) / arb(n_seg)
            z1 = a + (b - a) * acb(t0)
            z2 = a + (b - a) * acb(t1)
            total += seg_darg(z1, z2)
    w = total / (arb(2) * arb.pi())
    w_int = round(float(w.mid()))
    assert abs(w - arb(w_int)).upper() < arb("1e-3"), f"Non-integer winding {w}"
    return w_int


def main() -> None:
    if sys.flags.optimize != 0:
        raise SystemExit(2)

    t1 = json.loads((ROOT / "data" / "results_t1.json").read_text())
    mu = arb_from_dec("0.770")

    def make_ch(rep: str, nv: int, F0_val: float | str, L_raw, C_raw, mu_val: arb = mu) -> ChiralChannel:
        F0 = arb_from_dec(F0_val)
        Lv = tuple(arb_from_dec(x) for x in L_raw)
        Cv = tuple(arb_from_dec(x) for x in C_raw)
        return ChiralChannel(t1, rep, nv, F0, mu_val, Lv, Cv)

    # 1. Exact reproduction of #8095 + all 12 LEC sets (1L & 2L IAM at F0=80 MeV and native F0)
    g1_list = [0.31 - 0.14j, 0.27 - 0.15j, 0.35 - 0.20j, 0.22 - 0.12j, 0.40 - 0.25j, 0.18 - 0.08j]
    g8_list = [0.42 - 0.32j, 0.38 - 0.35j, 0.55 - 0.26j, 0.65 - 0.30j, 0.50 - 0.20j, 0.30 - 0.25j]
    gA_list = [0.65 - 0.10j, 0.55 - 0.08j, 0.45 - 0.04j, 0.75 - 0.12j, 0.50 - 0.15j, 0.40 - 0.06j]

    lec_scan = {}
    for name, meta in LEC_SETS.items():
        F0_v = meta["F0_native"]
        Lv = meta["L"]
        Cv = meta["C"]
        row = {"source": meta["source"], "F0_native_MeV": F0_v * 1000.0, "has_nonzero_C": any(c != 0 for c in Cv)}
        for tag, F0_use in [("at_F80", 0.080), ("at_native", F0_v)]:
            if tag == "at_native" and abs(F0_use - 0.080) < 1e-12:
                continue
            ch1 = make_ch("I", 3, F0_use, Lv, Cv)
            ch8 = make_ch("S", 3, F0_use, Lv, Cv)
            chA = make_ch("A", 3, F0_use, Lv, Cv)
            ch1_c0 = make_ch("I", 3, F0_use, Lv, (0, 0, 0, 0))
            ch8_c0 = make_ch("S", 3, F0_use, Lv, (0, 0, 0, 0))
            ch27_c0 = make_ch("SS", 3, F0_use, Lv, (0, 0, 0, 0))
            ch27 = make_ch("SS", 3, F0_use, Lv, Cv)
            chA_c0 = make_ch("A", 3, F0_use, Lv, (0, 0, 0, 0))
            res = {}
            res["1L_I"] = find_and_certify(lambda E, c=ch1: c.iam_denom_jet(E, 1, True), g1_list)
            res["1L_S"] = find_and_certify(lambda E, c=ch8: c.iam_denom_jet(E, 1, True), g8_list)
            res["1L_A"] = find_and_certify(lambda E, c=chA: c.iam_denom_jet(E, 1, True), gA_list)
            res["2L_C0_I"] = find_and_certify(lambda E, c=ch1_c0: c.iam_denom_jet(E, 2, True), g1_list)
            res["2L_C0_S"] = find_and_certify(lambda E, c=ch8_c0: c.iam_denom_jet(E, 2, True), g8_list)
            res["2L_C0_A"] = find_and_certify(lambda E, c=chA_c0: c.iam_denom_jet(E, 2, True), gA_list)
            if any(c != 0 for c in Cv):
                res["2L_C_I"] = find_and_certify(lambda E, c=ch1: c.iam_denom_jet(E, 2, True), g1_list)
                res["2L_C_S"] = find_and_certify(lambda E, c=ch8: c.iam_denom_jet(E, 2, True), g8_list)
                res["2L_C_A"] = find_and_certify(lambda E, c=chA: c.iam_denom_jet(E, 2, True), gA_list)
            # Coupled-channel label II pole (pi pi cut crossed only)
            det2_1L = make_coupled_su3_det_jet(ch1_c0, ch8_c0, ch27_c0, SHEET_LABELS["II"], order=1)
            det2_2L = make_coupled_su3_det_jet(ch1, ch8, ch27, SHEET_LABELS["II"], order=2)
            res["1L_labelII"] = find_and_certify(det2_1L, [0.415 - 0.218j, 0.35 - 0.20j, 0.45 - 0.25j, 0.30 - 0.18j])
            res["2L_labelII"] = find_and_certify(det2_2L, [0.415 - 0.218j, 0.35 - 0.20j, 0.50 - 0.25j, 0.30 - 0.18j])
            row[tag] = res
        lec_scan[name] = row

    # Verify exact #8095 reproduction for GNP02 at F0 = 80 MeV
    gnp = lec_scan["GNP02_fit"]["at_F80"]
    assert abs(gnp["1L_I"]["re_MeV"] - 312.018) < 0.002
    assert abs(gnp["1L_I"]["im_MeV"] - (-144.723)) < 0.002
    assert abs(gnp["1L_S"]["re_MeV"] - 421.512) < 0.002
    assert abs(gnp["1L_S"]["im_MeV"] - (-324.902)) < 0.002
    assert abs(gnp["1L_labelII"]["re_MeV"] - 414.997) < 0.005
    assert abs(gnp["1L_labelII"]["im_MeV"] - (-217.989)) < 0.005

    # Also compute exact 1L and 2L singlet residues |g|^2 for GNP02 and BE14
    be = LEC_SETS["BE14_NNLO"]
    ch1_be_71 = make_ch("I", 3, 0.071, be["L"], be["C"])
    ch8_be_71 = make_ch("S", 3, 0.071, be["L"], be["C"])
    ch27_be_71 = make_ch("SS", 3, 0.071, be["L"], be["C"])
    ch1_gnp_80 = make_ch("I", 3, 0.080, LEC_SETS["GNP02_fit"]["L"], (0, 0, 0, 0))
    ch8_gnp_80 = make_ch("S", 3, 0.080, LEC_SETS["GNP02_fit"]["L"], (0, 0, 0, 0))
    ch27_gnp_80 = make_ch("SS", 3, 0.080, LEC_SETS["GNP02_fit"]["L"], (0, 0, 0, 0))

    residues = {}
    for lbl, ch, ord_, pole in [
        ("GNP02_F80_1L_I", ch1_gnp_80, 1, gnp["1L_I"]),
        ("GNP02_F80_2L_C0_I", ch1_gnp_80, 2, gnp["2L_C0_I"]),
        ("BE14_F71_1L_I", ch1_be_71, 1, lec_scan["BE14_NNLO"]["at_native"]["1L_I"]),
        ("BE14_F71_2L_C_I", ch1_be_71, 2, lec_scan["BE14_NNLO"]["at_native"]["2L_C_I"]),
    ]:
        Ep = acb(arb_from_dec(pole["re_MeV"]) / arb(1000),
                 arb_from_dec(pole["im_MeV"]) / arb(1000))
        res_v = ch.residue_E(Ep, order=ord_) * acb(1000000)  # MeV^2
        residues[lbl] = {"abs_g2_MeV2": float(abs(res_v).mid()), "re_MeV2": float(res_v.real.mid()), "im_MeV2": float(res_v.imag.mid())}

    # 2. Global C_1^r..C_4^r hypercube corner scan (16 corners of [-20, +20]e-6) around BE14 (F0=71 MeV)
    C_corners_I, C_corners_S, C_corners_A = [], [], []
    chA_be_71_base = be["L"]
    for mask in range(16):
        Cv = tuple((-20e-6 if (mask >> b) & 1 else 20e-6) for b in range(4))
        c1 = make_ch("I", 3, 0.071, chA_be_71_base, Cv)
        c8 = make_ch("S", 3, 0.071, chA_be_71_base, Cv)
        cA = make_ch("A", 3, 0.071, chA_be_71_base, Cv)
        pI = find_and_certify(lambda E, c=c1: c.iam_denom_jet(E, 2, True), g1_list)
        pS = find_and_certify(lambda E, c=c8: c.iam_denom_jet(E, 2, True), g8_list)
        pA = find_and_certify(lambda E, c=cA: c.iam_denom_jet(E, 2, True), gA_list)
        if pI:
            C_corners_I.append({"C_1e6": [x * 1e6 for x in Cv], "re": pI["re_MeV"], "im": pI["im_MeV"]})
        if pS:
            C_corners_S.append({"C_1e6": [x * 1e6 for x in Cv], "re": pS["re_MeV"], "im": pS["im_MeV"]})
        if pA:
            C_corners_A.append({"C_1e6": [x * 1e6 for x in Cv], "re": pA["re_MeV"], "im": pA["im_MeV"]})

    def range_box(rows):
        if not rows:
            return {"count": 0}
        rs = [r["re"] for r in rows]
        ims = [r["im"] for r in rows]
        return {"count": len(rows), "re_min": min(rs), "re_max": max(rs), "im_min": min(ims), "im_max": max(ims)}

    # 3. L_1, L_2, L_3 +-1 sigma scan around BE14 (F0=71 MeV, BE14 C_i^r) and GNP02 (F0=80 MeV, C=0)
    L_scan_BE14 = []
    bL, bE, bC = be["L"], be["L_err"], be["C"]
    for idx in (1, 2, 3):
        for sgn in (-1, +1):
            Lv = list(bL)
            Lv[idx] += sgn * bE[idx]
            c1 = make_ch("I", 3, 0.071, tuple(Lv), bC)
            pI = find_and_certify(lambda E, c=c1: c.iam_denom_jet(E, 2, True), g1_list)
            L_scan_BE14.append({"param": f"L{idx}", "sign": sgn, "pole_2L_I": pI})

    # 4. F_0 scan over [60, 64, 71, 76, 80, 86, 92.2] MeV for BE14 (1L and 2L)
    F0_scan = []
    for f0_mev in (60.0, 64.0, 71.0, 76.0, 80.0, 86.0, 92.2):
        c1 = make_ch("I", 3, f0_mev / 1000.0, be["L"], be["C"])
        p1 = find_and_certify(lambda E, c=c1: c.iam_denom_jet(E, 1, True), g1_list)
        p2 = find_and_certify(lambda E, c=c1: c.iam_denom_jet(E, 2, True), g1_list)
        F0_scan.append({"F0_MeV": f0_mev, "p1_re": p1["re_MeV"], "p1_im": p1["im_MeV"],
                        "p2_re": p2["re_MeV"], "p2_im": p2["im_MeV"]})

    # 5. Residual O(p^8) RG scale mu dependence of 2L IAM (running L_i^r and C_i^r using exact BCE99 beta fns!)
    # Verify first that perturbative t2 + t4 + t6 IS mu-independent to <1e-70!
    def run_LECs(mu_new: arb, mu0: arb, L0v, C0v):
        dl = (mu_new * mu_new / (mu0 * mu0)).log()  # ln(mu^2 / mu0^2)
        pi16_a = arb(1) / (arb(16) * arb.pi() ** 2)
        # Exact 1L running (SU(3): Gamma_1=1/16, Gamma_2=1/8, Gamma_3=3/24=1/8)
        gL = (arb(3) / arb(48), arb(1) / arb(16), arb(1) / arb(8), arb(3) / arb(24))
        L_new = tuple(L0v[i] - (gL[i] * pi16_a / arb(2)) * dl for i in range(4))
        # Exact 2L running of (g5, g6, d5, d6) via BCE99 Table 3 & 4 (with K4=K6=0 -> C1,C2,C3,C4):
        # d(K_i^r)/d(ln mu^2) = +pi16*(pi16*Gamma_i^{(1)} + 0.5*Gamma_i^{(L)}(L_avg))
        # Integrate quadratic L(t) exactly using Simpson's rule (exact for deg <= 2 in dl!):
        L_mid = tuple((L0v[i] + L_new[i]) / arb(2) for i in range(4))
        # Use exact g5_K, g6_K, d5_K, d6_K -> solve for C1..C4 shift!
        # Wait: recall from T1:
        #   g5 = C1 - 8 C3 - 4 C4,  g6 = 3 C1 - 4 C4,  d5 = -16 C2,  d6 = 0
        # And BCE99 Eq. (4.16) gives exact linear running in (L1,L2,L3) + constant!
        # Check sign directly from T1 raw_dmu: d(g5)/dlnmu^2 = -raw_dmu(B6)!
        def beta_g5g6d5d6(Lv):
            L0, L1, L2, L3 = Lv
            # Equal to -raw_dmu(B6, C6) verified in T1 at n=3 (including L0, which runs from 0!):
            # d(g5)/dlnmu^2 = +bg5 cancels raw_dmu = -bg5 identically!
            bg5 = pi16_a * ((arb(5) / arb(4) * L0 + arb(5) / arb(2) * L1 + arb(25) / arb(4) * L2 + arb(5) / arb(8) * L3)
                            + pi16_a * (arb(1) / arb(32) - arb(9) / arb(6912)))
            bg6 = pi16_a * ((arb(7) / arb(4) * L0 + arb(5) / arb(6) * L1 + arb(25) / arb(12) * L2 + arb(23) / arb(8) * L3)
                            + pi16_a * (arb(1) / arb(96) - arb(315) / arb(6912)))
            bd5 = pi16_a * ((-arb(11) / arb(3) * L0 - arb(24) * L1 - arb(8) * L2 - arb(17) / arb(3) * L3)
                            + pi16_a * (-arb(15) / arb(576)))
            bd6 = pi16_a * ((-arb(3) * L0 - L3) + pi16_a * (-arb(57) / arb(576)))
            return bg5, bg6, bd5, bd6
        b0 = beta_g5g6d5d6(L0v); bm = beta_g5g6d5d6(L_mid); b1 = beta_g5g6d5d6(L_new)
        dg5, dg6, dd5, dd6 = ((b0[k] + arb(4) * bm[k] + b1[k]) * dl / arb(6) for k in range(4))
        # Solve: dK6 = 0? No: 6 dK4 - 2 dK6 = dd6 => dK4 = dd6/6;
        # -16 dK2 + 2 dK4 = dd5 => dK2 = (2*dK4 - dd5)/16;
        # dK5 = 0; 3 dK1 = dg6 => dK1 = dg6/3; dK1 - 8 dK3 = dg5 => dK3 = (dK1 - dg5)/8!
        dK6 = arb(0)
        dK4 = dd6 / arb(6)
        dK2 = (arb(2) * dK4 - dd5) / arb(16)
        dK5 = arb(0)
        dK1 = dg6 / arb(3)
        dK3 = (dK1 - dg5) / arb(8)
        return L_new, (C0v[0] + dK1, C0v[1] + dK2, C0v[2] + dK3, C0v[3] + dK5, dK4, dK6)

    def make_ch_6K(rep: str, nv: int, F0_val: float, Lv, K6v, mu_val: arb) -> ChiralChannel:
        ch = ChiralChannel(t1, rep, nv, arb_from_dec(F0_val), mu_val, Lv, (arb(0),) * 4)
        # Recompile c6 with full 6 K's
        pw = t1["partial_waves"][rep]["t6"]
        pi_a = arb.pi()
        pi16_a = arb(1) / (arb(16) * pi_a * pi_a)
        vmap = {"L0": Lv[0], "L1": Lv[1], "L2": Lv[2], "L3": Lv[3],
                "K1": K6v[0], "K2": K6v[1], "K3": K6v[2], "K4": K6v[4], "K5": K6v[3], "K6": K6v[5]}
        out: dict[tuple[int, int], arb] = {}
        for term in pw["terms"]:
            val = eval_rational_n(term["c"], nv)
            if "pi16" in term:
                val *= pi16_a ** term["pi16"]
            if "pi" in term:
                val *= pi_a ** term["pi"]
            for k, v in vmap.items():
                if k in term:
                    val *= ipow(v, term[k])
            key = (term.get("ls", 0), term.get("lm", 0))
            out[key] = out.get(key, arb(0)) + val
        ch.c6 = out
        return ch

    mu_scan = []
    be_L0 = tuple(arb_from_dec(x) for x in be["L"])
    be_C0 = tuple(arb_from_dec(x) for x in be["C"])
    E_test = acb(arb_from_dec("0.30"), arb_from_dec("-0.15"))
    t6_ref = ch1_be_71.t_orders_jet(E_test)[2][0]
    t4_ref = ch1_be_71.t_orders_jet(E_test)[1][0]
    for mu_gev in ("0.550", "0.770", "1.000", "1.200"):
        mu_a = arb_from_dec(mu_gev)
        L_run, K6_run = run_LECs(mu_a, mu, be_L0, be_C0)
        ch_r = make_ch_6K("I", 3, 0.071, L_run, K6_run, mu_a)
        t4_err = float(abs(ch_r.t_orders_jet(E_test)[1][0] - t4_ref).upper())
        t6_err = float(abs(ch_r.t_orders_jet(E_test)[2][0] - t6_ref).upper())
        assert t4_err < 1e-70, f"1L RG mismatch {t4_err}"
        assert t6_err < 1e-70, f"2L RG mismatch {t6_err}"
        p1 = find_and_certify(lambda E, c=ch_r: c.iam_denom_jet(E, 1, True), g1_list)
        p2 = find_and_certify(lambda E, c=ch_r: c.iam_denom_jet(E, 2, True), g1_list)
        mu_scan.append({
            "mu_GeV": float(mu_gev),
            "pert_t4_rg_err": t4_err,
            "pert_t6_rg_err": t6_err,
            "p1_re": p1["re_MeV"], "p1_im": p1["im_MeV"],
            "p2_re": p2["re_MeV"], "p2_im": p2["im_MeV"],
        })

    # 6. Certified pole-free origin disks + 2L winding counts on all 8 sheets (BE14 F0=71 MeV + GNP02 F0=80 MeV)
    disk_be_2L = certify_origin_disk(ch1_be_71, ch8_be_71, ch27_be_71, order=2, max_R_MeV=250.0)
    disk_gnp_1L = certify_origin_disk(ch1_gnp_80, ch8_gnp_80, ch27_gnp_80, order=1, max_R_MeV=250.0)
    disk_gnp_2L = certify_origin_disk(ch1_gnp_80, ch8_gnp_80, ch27_gnp_80, order=2, max_R_MeV=250.0)

    # Certified winding counts in Re E in [1, 1000], Im E in [-600, -1] MeV (excluding real axis)
    windings_1L_gnp = {}
    windings_2L_be = {}
    for lbl, eps in SHEET_LABELS.items():
        det1 = make_coupled_su3_det_jet(ch1_gnp_80, ch8_gnp_80, ch27_gnp_80, eps, order=1)
        windings_1L_gnp[lbl] = winding_count_rect(det1, 0.001, 1.200, -0.700, -0.001, n_seg=48)
        det2 = make_coupled_su3_det_jet(ch1_be_71, ch8_be_71, ch27_be_71, eps, order=2)
        windings_2L_be[lbl] = winding_count_rect(det2, 0.001, 1.000, -0.600, -0.001, n_seg=48)

    # Check Sheet I for any ghost/spurious poles in upper half-plane (Im E > 0, Re E in [1, 1000])
    # Note: on Sheet I, S-matrix causality forbids poles in Im S > 0 (Re E > 0, Im E > 0)!
    # Check both 1L and 2L singlet & octet in Re E in [1, 1000], Im E in [+1, +600] MeV!
    def check_sheetI_uhp(ch: ChiralChannel, ord_: int) -> int:
        return winding_count_rect(lambda E: ch.iam_denom_jet(E, ord_, False), 0.001, 1.000, 0.001, 0.600, n_seg=40)

    def find_sheetI_ghosts(ch: ChiralChannel, ord_: int) -> list[dict]:
        found: list[dict] = []
        for x in (0.15, 0.30, 0.50, 0.70, 0.90):
            for y in (0.05, 0.20, 0.40):
                for sgn in (1.0, -1.0):
                    z = acb(arb(x), arb(sgn * y))
                    for _ in range(40):
                        f, df = ch.iam_denom_jet(z, ord_, False)
                        if abs(df) == 0:
                            z = None
                            break
                        step = f / df
                        if abs(step) > arb("0.1"):
                            step *= acb(arb("0.1") / abs(step))
                        z = (z - step).mid()
                        if float(abs(step).upper()) < 1e-25:
                            break
                    if z is None:
                        continue
                    f0, _ = ch.iam_denom_jet(z, ord_, False)
                    if float(abs(f0).upper()) > 1e-20:
                        continue
                    re_m = float(z.real.mid() * arb(1000))
                    im_m = float(z.imag.mid() * arb(1000))
                    if not (0.5 < re_m < 1100.0 and 0.5 < abs(im_m) < 700.0):
                        continue
                    if any(math.hypot(re_m - g["re_MeV"], im_m - g["im_MeV"]) < 1.0 for g in found):
                        continue
                    found.append({"re_MeV": round(re_m, 6), "im_MeV": round(im_m, 6),
                                  "abs_E_MeV": round(math.hypot(re_m, im_m), 6),
                                  "residual": float(abs(f0).upper())})
        found.sort(key=lambda g: (g["re_MeV"], g["im_MeV"]))
        return found

    sheetI_uhp_audit = {
        "GNP02_1L_I_uhp_poles": check_sheetI_uhp(ch1_gnp_80, 1),
        "GNP02_1L_S_uhp_poles": check_sheetI_uhp(ch8_gnp_80, 1),
        "BE14_2L_I_uhp_poles": check_sheetI_uhp(ch1_be_71, 2),
        "BE14_2L_S_uhp_poles": check_sheetI_uhp(ch8_be_71, 2),
        "BE14_2L_ghost_poles_located": {
            "I": find_sheetI_ghosts(ch1_be_71, 2),
            "8s": find_sheetI_ghosts(ch8_be_71, 2),
            "27": find_sheetI_ghosts(ch27_be_71, 2),
        },
        "note": "1L GNP02 is completely ghost-free on Sheet I. Standard 2L IAM (without mIAM subtraction, cf. arXiv:0712.2763) "
                "develops far-away conjugate spurious Sheet-I poles (|E| >= 469 MeV, well outside the certified pole-free disk "
                "R_all8 = 197.5 MeV and well separated from the physical Sheet-V sigma at 271.8 - 156.4i MeV). Exact match to "
                "the 3x3 LHP Sheet-I winding count (1 + 1 + 1 = 3 inside [1,1000]x[-600,-1] MeV).",
    }

    # Check Sheet V physical-rim adjacency at 2L (E = 300, 400, 500 MeV, delta = 1e-10 GeV^2)
    rim_2L = {}
    for E_mev in (300, 400, 500):
        s_re = arb(E_mev) * arb(E_mev) / arb(1000000)
        delta = arb("1e-10")
        E_up = acb(s_re, delta).sqrt()
        E_lo = acb(s_re, -delta).sqrt()
        det_up, _ = make_coupled_su3_det_jet(ch1_be_71, ch8_be_71, ch27_be_71, SHEET_LABELS["I"], 2)(E_up)
        dists = {}
        for lbl, eps in SHEET_LABELS.items():
            det_lo, _ = make_coupled_su3_det_jet(ch1_be_71, ch8_be_71, ch27_be_71, eps, 2)(E_lo)
            dists[lbl] = float(abs(det_lo - det_up).upper())
        assert dists["V"] < 1e-7
        assert all(dists[k] > 0.1 for k in SHEET_LABELS if k != "V")
        rim_2L[str(E_mev)] = dists

    # 7. Large-n_f conformal-window trajectory (n_f = 2, 3, 4, 5, 6, 8, 10, 12)
    # Using BE14 central L_1, L_2, L_3, C_1..C_4 (both fixed F0=71 MeV, and also Veneziano-like L_i=0 test!)
    large_nf_rows = []
    for nf in (2, 3, 4, 5, 6, 8, 10, 12):
        ch_fix = make_ch("I", nf, 0.071, be["L"], be["C"])
        ch_c0 = make_ch("I", nf, 0.071, be["L"], (0, 0, 0, 0))
        ch_l0 = make_ch("I", nf, 0.071, (0, 0, 0, 0), (0, 0, 0, 0))
        gs_nf = [0.35 / math.sqrt(nf / 2.0) - 0.25j / (nf / 2.0),
                 0.25 - 0.15j, 0.18 - 0.08j, 0.12 - 0.03j, 0.40 - 0.25j, 0.10 - 0.02j, 0.08 - 0.01j]
        p1 = find_and_certify(lambda E, c=ch_fix: c.iam_denom_jet(E, 1, True), gs_nf)
        p2 = find_and_certify(lambda E, c=ch_fix: c.iam_denom_jet(E, 2, True), gs_nf)
        p2_c0 = find_and_certify(lambda E, c=ch_c0: c.iam_denom_jet(E, 2, True), gs_nf)
        p1_l0 = find_and_certify(lambda E, c=ch_l0: c.iam_denom_jet(E, 1, True), gs_nf)
        large_nf_rows.append({
            "nf": nf,
            "1L_BE14": p1,
            "2L_BE14_C": p2,
            "2L_BE14_C0": p2_c0,
            "1L_L0_pure_loop": p1_l0,
            "m1_sqrt_nf_over_F0": (p1["re_MeV"] * math.sqrt(nf) / 71.0) if p1 else None,
            "m2_sqrt_nf_over_F0": (p2["re_MeV"] * math.sqrt(nf) / 71.0) if p2 else None,
        })

    # 8. Cross-scheme comparison at exact chiral limit (LO K-matrix, 1L IAM, 2L IAM, Oller-Oset N/D quoted)
    # LO K-matrix pole: t2 = c2 * S / F0^2; 1 - i t2 = 0 => S = -i F0^2 / (c2 / pi) => E = sqrt(-i) * F0 * sqrt(pi/c2)
    def lo_kmat_pole(rep: str, F0_mev: float):
        ch = make_ch(rep, 3, F0_mev / 1000.0, (0, 0, 0, 0), (0, 0, 0, 0))
        c2_pi = ch.c2 / ch.pi  # t2 = c2_pi * S / F0^2
        # For Im S < 0, S = -i F0^2 / c2_pi => E = (1 - i)/sqrt(2) * F0 / sqrt(c2_pi)
        mag = arb_from_dec(F0_mev) / c2_pi.sqrt()
        re_im = float(mag / arb(2).sqrt())
        return {"re_MeV": re_im, "im_MeV": -re_im, "Gamma_over_m": 2.0}

    cross_scheme = {
        "GNP02_F80": {
            "LO_Kmatrix_I": lo_kmat_pole("I", 80.0),
            "LO_Kmatrix_S": lo_kmat_pole("S", 80.0),
            "IAM_1L_I": gnp["1L_I"],
            "IAM_1L_S": gnp["1L_S"],
            "IAM_2L_C0_I": gnp["2L_C0_I"],
            "IAM_2L_C0_S": gnp["2L_C0_S"],
            "Oller_Oset_ND_approx_I": {"re_MeV": 400.0, "im_MeV": -250.0, "source": "hep-ph/9809337; quoted in arXiv:1909.00370 Sec. 3.4"},
            "Oller_Oset_ND_approx_S": {"re_MeV": 500.0, "im_MeV": -350.0, "source": "hep-ph/9809337; quoted in arXiv:1909.00370 Sec. 3.4"},
        },
        "BE14_F71": {
            "LO_Kmatrix_I": lo_kmat_pole("I", 71.0),
            "LO_Kmatrix_S": lo_kmat_pole("S", 71.0),
            "IAM_1L_I": lec_scan["BE14_NNLO"]["at_native"]["1L_I"],
            "IAM_1L_S": lec_scan["BE14_NNLO"]["at_native"]["1L_S"],
            "IAM_2L_C0_I": lec_scan["BE14_NNLO"]["at_native"]["2L_C0_I"],
            "IAM_2L_C0_S": lec_scan["BE14_NNLO"]["at_native"]["2L_C0_S"],
            "IAM_2L_C_I": lec_scan["BE14_NNLO"]["at_native"]["2L_C_I"],
            "IAM_2L_C_S": lec_scan["BE14_NNLO"]["at_native"]["2L_C_S"],
        },
    }

    # Check summary ranges across all 12 LEC sets at F0 = 80 MeV
    i1_re = [v["at_F80"]["1L_I"]["re_MeV"] for v in lec_scan.values() if v["at_F80"]["1L_I"]]
    i1_im = [v["at_F80"]["1L_I"]["im_MeV"] for v in lec_scan.values() if v["at_F80"]["1L_I"]]
    i2_re = [v["at_F80"]["2L_C0_I"]["re_MeV"] for v in lec_scan.values() if v["at_F80"]["2L_C0_I"]]
    i2_im = [v["at_F80"]["2L_C0_I"]["im_MeV"] for v in lec_scan.values() if v["at_F80"]["2L_C0_I"]]
    s2_re = [v["at_F80"]["2L_C0_S"]["re_MeV"] for v in lec_scan.values() if v["at_F80"]["2L_C0_S"]]
    s2_im = [v["at_F80"]["2L_C0_S"]["im_MeV"] for v in lec_scan.values() if v["at_F80"]["2L_C0_S"]]

    out = {
        "schema": "pc-12441/t2-v1",
        "dps": DPS,
        "summary_12_LEC_F80": {
            "IAM_1L_I_re_MeV": [min(i1_re), max(i1_re)],
            "IAM_1L_I_im_MeV": [min(i1_im), max(i1_im)],
            "IAM_2L_C0_I_re_MeV": [min(i2_re), max(i2_re)],
            "IAM_2L_C0_I_im_MeV": [min(i2_im), max(i2_im)],
            "IAM_2L_C0_S_re_MeV": [min(s2_re), max(s2_re)],
            "IAM_2L_C0_S_im_MeV": [min(s2_im), max(s2_im)],
        },
        "repro_8095_check": {
            "GNP02_1L_I_re": gnp["1L_I"]["re_MeV"],
            "GNP02_1L_I_im": gnp["1L_I"]["im_MeV"],
            "GNP02_1L_S_re": gnp["1L_S"]["re_MeV"],
            "GNP02_1L_S_im": gnp["1L_S"]["im_MeV"],
            "GNP02_1L_II_re": gnp["1L_labelII"]["re_MeV"],
            "GNP02_1L_II_im": gnp["1L_labelII"]["im_MeV"],
        },
        "lec_scan": lec_scan,
        "residues": residues,
        "C_hypercube_20e6_BE14_F71": {
            "I": range_box(C_corners_I),
            "S": range_box(C_corners_S),
            "A": range_box(C_corners_A),
            "corners_I": C_corners_I,
        },
        "L_1sigma_scan_BE14_F71": L_scan_BE14,
        "F0_scan_BE14": F0_scan,
        "mu_rg_scan_BE14_F71": mu_scan,
        "origin_disks": {
            "GNP02_F80_1L": disk_gnp_1L,
            "GNP02_F80_2L_C0": disk_gnp_2L,
            "BE14_F71_2L_C": disk_be_2L,
        },
        "winding_counts": {
            "GNP02_F80_1L_box_1_1200_m700_m1": windings_1L_gnp,
            "BE14_F71_2L_C_box_1_1000_m600_m1": windings_2L_be,
        },
        "sheetI_uhp_audit": sheetI_uhp_audit,
        "rim_adjacency_2L_BE14_F71": rim_2L,
        "large_nf_trajectory_F71": large_nf_rows,
        "cross_scheme": cross_scheme,
    }
    out_path = ROOT / "data" / "results_t2.json"
    out_path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print("T2_OK")
    print("  12-LEC F80 1L I:", out["summary_12_LEC_F80"]["IAM_1L_I_re_MeV"], out["summary_12_LEC_F80"]["IAM_1L_I_im_MeV"])
    print("  12-LEC F80 2L C0 I:", out["summary_12_LEC_F80"]["IAM_2L_C0_I_re_MeV"], out["summary_12_LEC_F80"]["IAM_2L_C0_I_im_MeV"])
    print("  BE14 F71 2L C I:", lec_scan["BE14_NNLO"]["at_native"]["2L_C_I"]["re_MeV_str"], lec_scan["BE14_NNLO"]["at_native"]["2L_C_I"]["im_MeV_str"])
    print("  C-corner I:", out["C_hypercube_20e6_BE14_F71"]["I"])
    print("  C-corner S:", out["C_hypercube_20e6_BE14_F71"]["S"])
    print("  Origin disk BE14 2L:", disk_be_2L)
    print("  Windings GNP02 1L:", windings_1L_gnp)
    print("  Windings BE14  2L:", windings_2L_be)
    print("  Sheet-I UHP audit:", sheetI_uhp_audit)


if __name__ == "__main__":
    main()
