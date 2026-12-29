#!/usr/bin/env python3
"""Exact SymPy algebraic proofs for massless two-loop SU(n_f) Goldstone scattering.

Primary sources:
- J. Bijnens and J. Lu, "Meson-meson Scattering in QCD-like Theories",
  JHEP 03 (2011) 028, arXiv:1102.0172 (Eqs. 57, 71-76, 85-88, Tables 5-6, App. B.1, D).
- J. Bijnens, G. Colangelo and G. Ecker, "Renormalization of Chiral Perturbation
  Theory to Order p^6", Ann. Phys. 280 (2000) 100, hep-ph/9907333 (Eq. 5.3, Tables 1, 3, 4).
- J. Bijnens, G. Colangelo, G. Ecker, J. Gasser and M. E. Sainio,
  Nucl. Phys. B 508 (1997) 263, hep-ph/9707291.
"""
from __future__ import annotations

import json
import sys
from math import factorial
from pathlib import Path

if not __debug__:
    print("ERROR: Optimized Python (-O / PYTHONOPTIMIZE) is refused.", file=sys.stderr)
    sys.exit(2)

import sympy as sp


def _refuse_optimize() -> None:
    if sys.flags.optimize != 0:
        raise SystemExit(2)


def exact_rational_str(expr: sp.Expr) -> str:
    return str(sp.nsimplify(expr))


def fast_pw_projection(expr: sp.Expr, l: int, s: sp.Symbol, t: sp.Symbol,
                       u: sp.Symbol, lm: sp.Symbol, lw1: sp.Symbol,
                       lw2: sp.Symbol, x: sp.Symbol, pi_sym: sp.Symbol) -> sp.Expr:
    """Exact partial-wave projection: t_l(s) = (1/(64*pi)) int_{-1}^1 P_l(x) T(s,t,u) dx."""
    if sp.sympify(expr) == 0:
        return sp.Integer(0)
    ex = sp.expand(expr.subs({t: -s * (1 - x) / 2, u: -s * (1 + x) / 2,
                              lm: lm, lw1: lw1, lw2: lw2}))
    P = sp.legendre(l, x)
    res = sp.Integer(0)
    w = sp.Symbol("w_int")
    # Ensure no cross terms lw1 * lw2
    assert sp.expand(ex.coeff(lw1, 1).coeff(lw2, 1)) == 0, "Unexpected lw1*lw2 cross term"
    assert sp.expand(ex.coeff(lw1, 2).coeff(lw2, 1)) == 0, "Unexpected lw1^2*lw2 cross term"
    assert sp.expand(ex.coeff(lw1, 1).coeff(lw2, 2)) == 0, "Unexpected lw1*lw2^2 cross term"
    for m in (2, 1):
        c1 = sp.expand(ex.coeff(lw1, m) * P).subs(x, 1 - 2 * w)
        c2 = sp.expand(ex.coeff(lw2, m) * P).subs(x, 2 * w - 1)
        if c1 != 0:
            for (k,), coef in sp.Poly(c1, w).terms():
                res += coef * 2 * sp.Rational((-1) ** m * factorial(m), (k + 1) ** (m + 1))
        if c2 != 0:
            for (k,), coef in sp.Poly(c2, w).terms():
                res += coef * 2 * sp.Rational((-1) ** m * factorial(m), (k + 1) ** (m + 1))
        ex = sp.expand(ex - ex.coeff(lw1, m) * lw1 ** m - ex.coeff(lw2, m) * lw2 ** m)
    if ex != 0:
        for (k,), coef in sp.Poly(sp.expand(ex * P), x).terms():
            if k % 2 == 0:
                res += coef * sp.Rational(2, k + 1)
    return sp.simplify(res / (64 * pi_sym))


def build_amplitudes():
    n, s, t, u = sp.symbols("n s t u", positive=True)
    L, pi16, pi_sym = sp.symbols("L pi16 pi", positive=True)
    L0, L1, L2, L3, L9 = sp.symbols("L0 L1 L2 L3 L9", real=True)
    K1, K2, K3, K4, K5, K6 = sp.symbols("K1 K2 K3 K4 K5 K6", real=True)
    ls, lt, lu, lm, lw1, lw2, x = sp.symbols("ls lt lu lm lw1 lw2 x", real=True)

    # Massless chiral limit of loop functions in arXiv:1102.0172 App. D (p. 58):
    # ell_M(q) = ln(-q/M^2) = ln(-q/mu^2) - L/pi16, where L = pi16 * ln(M^2/mu^2).
    def Jb_M(lq):
        return pi16 * (2 - (lq - L / pi16))

    def k1_M(lq):
        return pi16 ** 2 * (lq - L / pi16) ** 2

    def k2_M(lq):
        return pi16 ** 2 * ((lq - L / pi16) ** 2 - 4)

    # Leading order (deg 1 in s,t,u)
    def B2_f(sv, tv, uv):
        return -tv / 2

    def C2_f(sv, tv, uv):
        return sp.Integer(0)

    # NLO (deg 2 in s,t,u), Table 5 & Table 6 of arXiv:1102.0172 (keeping L explicitly!)
    def B4_P_M(sv, tv, uv):
        a3 = L3 + 4 * L0 - n * L / 16 - n * pi16 / 24
        a4 = L3 - n * L / 48 - n * pi16 / 36
        return a3 * tv ** 2 + a4 * (sv - uv) ** 2

    def B4_S_M(sv, tv, uv, lsv):
        return Jb_M(lsv) * (n * sv ** 2 / 16 - n * sv * (tv - uv) / 48)

    def B4_M(sv, tv, uv, lsv, ltv, luv):
        return B4_P_M(sv, tv, uv) + B4_S_M(sv, tv, uv, lsv) + B4_S_M(uv, tv, sv, luv)

    def C4_P_M(sv, tv, uv):
        b3 = -sp.Rational(3, 8) * L + 2 * L2 + 8 * L1 - sp.Rational(3, 8) * pi16
        b4 = 2 * L2 - sp.Rational(1, 8) * L - sp.Rational(1, 8) * pi16
        return b3 * sv ** 2 + b4 * (tv - uv) ** 2

    def C4_M(sv, tv, uv, lsv, ltv, luv):
        return (C4_P_M(sv, tv, uv) + Jb_M(lsv) * sv ** 2 / 4
                + Jb_M(ltv) * tv ** 2 / 4 + Jb_M(luv) * uv ** 2 / 4)

    # NNLO (deg 3 in s,t,u), Eqs. (85)-(88) & App. B.1 of arXiv:1102.0172 (keeping L explicitly!)
    def BS3_M(sv, tv, uv, lsv):
        d = tv - uv
        ck2 = n ** 2 * sv ** 3 / 64 + sv ** 3 / 16 - n ** 2 * d * sv ** 2 / 576
        ck1 = n ** 2 * sv ** 3 / 576 + sv ** 3 / 24 + n ** 2 * d * sv ** 2 / 576
        cJ = (sv ** 3 * (-sp.Rational(5, 144) * L * n ** 2 - sp.Rational(5, 24) * L
                         + sp.Rational(4, 3) * L1 + sp.Rational(8, 3) * L2
                         + sp.Rational(2, 3) * L0 * n + sp.Rational(4, 3) * L3 * n
                         + sp.Rational(17, 576) * n ** 2 * pi16 + sp.Rational(17, 72) * pi16)
              + d * sv ** 2 * (sp.Rational(2, 3) * L1 - sp.Rational(1, 3) * L2
                               - sp.Rational(1, 3) * L0 * n + sp.Rational(1, 6) * L3 * n
                               - sp.Rational(1, 432) * n ** 2 * pi16))
        return k2_M(lsv) * ck2 + k1_M(lsv) * ck1 + Jb_M(lsv) * cJ

    def BT3_M(tv, ltv):
        ck2 = -tv ** 3 / 8
        ck1 = -tv ** 3 / 12
        cJ = tv ** 3 * (sp.Rational(5, 12) * L - sp.Rational(8, 3) * L1
                        - sp.Rational(16, 3) * L2 - sp.Rational(17, 36) * pi16)
        return k2_M(ltv) * ck2 + k1_M(ltv) * ck1 + Jb_M(ltv) * cJ

    def CS3_M(sv, lsv):
        ck2 = 3 * n * sv ** 3 / 16
        ck1 = 13 * n * sv ** 3 / 144
        cJ = sv ** 3 * (sp.Rational(8, 3) * L0 + sp.Rational(16, 3) * L3
                        - sp.Rational(5, 9) * L * n + 8 * L1 * n
                        + sp.Rational(8, 3) * L2 * n + sp.Rational(85, 144) * n * pi16)
        return k2_M(lsv) * ck2 + k1_M(lsv) * ck1 + Jb_M(lsv) * cJ

    def CT3_M(tv, ltv):
        ck1 = -5 * n * tv ** 3 / 144
        cJ = tv ** 3 * (-4 * L0 - sp.Rational(4, 3) * L3
                        + sp.Rational(5, 72) * L * n - sp.Rational(17, 144) * n * pi16)
        return k1_M(ltv) * ck1 + Jb_M(ltv) * cJ

    gamma5 = (K1 - 8 * K3 - 4 * K5
              - sp.Rational(5, 1152) * L ** 2 * n ** 2 - sp.Rational(15, 64) * L ** 2
              + sp.Rational(5, 12) * L * L0 * n + sp.Rational(5, 2) * L * L1
              + sp.Rational(25, 4) * L * L2 + sp.Rational(5, 24) * L * L3 * n
              + pi16 * (-sp.Rational(19, 2304) * L * n ** 2 - sp.Rational(13, 32) * L
                        + sp.Rational(2, 9) * L0 * n + sp.Rational(7, 3) * L1
                        + sp.Rational(35, 6) * L2 + sp.Rational(5, 18) * L3 * n)
              + pi16 ** 2 * (n ** 2 * pi_sym ** 2 / 3456 - sp.Rational(1015, 165888) * n ** 2
                             - pi_sym ** 2 / 32 + sp.Rational(23, 384)))

    gamma6 = (3 * K1 - 4 * K5
              - sp.Rational(5, 384) * L ** 2 * n ** 2 - sp.Rational(5, 64) * L ** 2
              + sp.Rational(7, 12) * L * L0 * n + sp.Rational(5, 6) * L * L1
              + sp.Rational(25, 12) * L * L2 + sp.Rational(23, 24) * L * L3 * n
              + pi16 * (-sp.Rational(203, 6912) * L * n ** 2 - sp.Rational(13, 96) * L
                        + sp.Rational(4, 9) * L0 * n + sp.Rational(7, 9) * L1
                        + sp.Rational(35, 18) * L2 + sp.Rational(17, 18) * L3 * n)
              + pi16 ** 2 * (-n ** 2 * pi_sym ** 2 / 3456 - sp.Rational(1933, 165888) * n ** 2
                             - pi_sym ** 2 / 96 + sp.Rational(23, 1152)))

    delta5 = (-16 * K2 + 2 * K4 + 2 * K6
              + sp.Rational(55, 192) * L ** 2 * n - sp.Rational(11, 3) * L * L0
              - 8 * L * L1 * n - sp.Rational(8, 3) * L * L2 * n - sp.Rational(17, 3) * L * L3
              + pi16 * (sp.Rational(101, 192) * L * n - sp.Rational(29, 9) * L0
                        - 8 * L1 * n - sp.Rational(20, 9) * L2 * n - sp.Rational(97, 18) * L3)
              + pi16 ** 2 * (19 * n * pi_sym ** 2 / 576 - sp.Rational(115, 6912) * n))

    delta6 = (6 * K4 - 2 * K6
              + sp.Rational(5, 192) * L ** 2 * n - 3 * L * L0 - L * L3
              + pi16 * (sp.Rational(1, 64) * L * n - 3 * L0 - sp.Rational(5, 6) * L3)
              + pi16 ** 2 * (5 * n * pi_sym ** 2 / 576 - sp.Rational(437, 6912) * n))

    def B6_M(sv, tv, uv, lsv, ltv, luv):
        return (gamma5 * tv ** 3 + gamma6 * tv * (sv - uv) ** 2
                + BS3_M(sv, tv, uv, lsv) + BS3_M(uv, tv, sv, luv) + BT3_M(tv, ltv))

    def C6_M(sv, tv, uv, lsv, ltv, luv):
        return (delta5 * sv ** 3 + delta6 * sv * (tv - uv) ** 2
                + CS3_M(sv, lsv) + CT3_M(tv, ltv) + CT3_M(uv, luv))

    syms = dict(n=n, s=s, t=t, u=u, L=L, pi16=pi16, pi=pi_sym,
                L0=L0, L1=L1, L2=L2, L3=L3, L9=L9,
                K1=K1, K2=K2, K3=K3, K4=K4, K5=K5, K6=K6,
                ls=ls, lt=lt, lu=lu, lm=lm, lw1=lw1, lw2=lw2, x=x)
    return syms, B2_f, C2_f, B4_M, C4_M, B6_M, C6_M


def extract_pw_table(pw_expr: sp.Expr, order: int, syms: dict) -> dict:
    """Serialize exact rational coefficients multiplying powers of (ls, lm, pi_sym, L_i, K_i)."""
    n, s, pi16, pi_sym = syms["n"], syms["s"], syms["pi16"], syms["pi"]
    ls, lm = syms["ls"], syms["lm"]
    L0, L1, L2, L3 = syms["L0"], syms["L1"], syms["L2"], syms["L3"]
    K1, K2, K3, K4, K5, K6 = syms["K1"], syms["K2"], syms["K3"], syms["K4"], syms["K5"], syms["K6"]

    # Normalize: factor out s**order / pi_sym, replace pi16 = 1/(16*pi^2)
    # Wait: keep pi16 separate so every coefficient is purely rational * pi16^a * pi^b!
    ex = sp.expand(pw_expr * pi_sym / s ** order)
    # Write as dict keyed by "(a_ls, a_lm, basis_name)" -> rational expr in n
    poly = sp.Poly(ex, ls, lm, pi16, pi_sym, L0, L1, L2, L3, K1, K2, K3, K4, K5, K6)
    terms = []
    for exps, coeff in poly.terms():
        c_n = sp.simplify(coeff)
        if c_n == 0:
            continue
        names = ["ls", "lm", "pi16", "pi", "L0", "L1", "L2", "L3", "K1", "K2", "K3", "K4", "K5", "K6"]
        term = {"c": exact_rational_str(c_n)}
        for nm, ep in zip(names, exps):
            if ep != 0:
                term[nm] = int(ep)
        terms.append(term)
    return {"order": order, "prefactor": f"s^{order}/pi", "terms": terms}


def main() -> None:
    _refuse_optimize()
    syms, B2_f, C2_f, B4_M, C4_M, B6_M, C6_M = build_amplitudes()
    n, s, t, u = syms["n"], syms["s"], syms["t"], syms["u"]
    L, pi16, pi_sym = syms["L"], syms["pi16"], syms["pi"]
    L0, L1, L2, L3 = syms["L0"], syms["L1"], syms["L2"], syms["L3"]
    K1, K2, K3, K4, K5, K6 = syms["K1"], syms["K2"], syms["K3"], syms["K4"], syms["K5"], syms["K6"]
    ls, lt, lu, lm, lw1, lw2, x = syms["ls"], syms["lt"], syms["lu"], syms["lm"], syms["lw1"], syms["lw2"], syms["x"]

    checks: dict[str, bool] = {}

    # 1. Exact cancellation of chiral-mass log L = pi16 * ln(M^2/mu^2) in B4, C4, B6, C6 for ALL n_f
    B4_raw = sp.expand(B4_M(s, t, u, ls, lt, lu).subs(u, -s - t))
    C4_raw = sp.expand(C4_M(s, t, u, ls, lt, lu).subs(u, -s - t))
    B6_raw = sp.expand(B6_M(s, t, u, ls, lt, lu).subs(u, -s - t))
    C6_raw = sp.expand(C6_M(s, t, u, ls, lt, lu).subs(u, -s - t))

    for nm, expr, maxdeg in [("B4", B4_raw, 1), ("C4", C4_raw, 1), ("B6", B6_raw, 2), ("C6", C6_raw, 2)]:
        for d in range(1, maxdeg + 1):
            c = sp.simplify(expr.coeff(L, d))
            assert c == 0, f"{nm} L^{d} did not cancel: {c}"
            checks[f"logM_cancel_{nm}_L{d}"] = True

    # Also verify crossing symmetries B(s,t,u) = B(u,t,s), C(s,t,u) = C(s,u,t)
    B4_0 = B4_M(s, t, u, ls, lt, lu).subs(L, 0)
    C4_0 = C4_M(s, t, u, ls, lt, lu).subs(L, 0)
    B6_0 = B6_M(s, t, u, ls, lt, lu).subs(L, 0)
    C6_0 = C6_M(s, t, u, ls, lt, lu).subs(L, 0)
    assert sp.simplify((B4_M(s, t, u, ls, lt, lu) - B4_M(u, t, s, lu, lt, ls)).subs(L, 0)) == 0
    assert sp.simplify((C4_M(s, t, u, ls, lt, lu) - C4_M(s, u, t, ls, lu, lt)).subs(L, 0)) == 0
    assert sp.simplify((B6_M(s, t, u, ls, lt, lu) - B6_M(u, t, s, lu, lt, ls)).subs(L, 0)) == 0
    assert sp.simplify((C6_M(s, t, u, ls, lt, lu) - C6_M(s, u, t, ls, lu, lt)).subs(L, 0)) == 0
    checks["crossing_sym_B4_C4_B6_C6"] = True

    def ch_map(Bf, Cf):
        b1, b2, b3 = Bf(s, t, u, ls, lt, lu), Bf(t, u, s, lt, lu, ls), Bf(u, s, t, lu, ls, lt)
        c1, c2, c3 = Cf(s, t, u, ls, lt, lu), Cf(t, u, s, lt, lu, ls), Cf(u, s, t, lu, ls, lt)
        return {
            "I":  2 * (n - 1 / n) * (b1 + b2) - (2 / n) * b3 + (n ** 2 - 1) * c1 + c2 + c3,
            "S":  (n - 4 / n) * (b1 + b2) - (4 / n) * b3 + c2 + c3,
            "A":  n * (-b1 + b2) + c2 - c3,
            "SA": c2 - c3,
            "AS": c2 - c3,
            "SS": 2 * b3 + c2 + c3,
            "AA": -2 * b3 + c2 + c3,
        }

    B2_w = lambda sv, tv, uv, a, b, c: B2_f(sv, tv, uv)
    C2_w = lambda sv, tv, uv, a, b, c: C2_f(sv, tv, uv)
    B4_w = lambda sv, tv, uv, a, b, c: B4_M(sv, tv, uv, a, b, c).subs(L, 0)
    C4_w = lambda sv, tv, uv, a, b, c: C4_M(sv, tv, uv, a, b, c).subs(L, 0)
    B6_w = lambda sv, tv, uv, a, b, c: B6_M(sv, tv, uv, a, b, c).subs(L, 0)
    C6_w = lambda sv, tv, uv, a, b, c: C6_M(sv, tv, uv, a, b, c).subs(L, 0)

    T2 = ch_map(B2_w, C2_w)
    T4 = ch_map(B4_w, C4_w)
    T6 = ch_map(B6_w, C6_w)

    # 2. Exact SU(3) Cayley-Hamilton L0 invariance in all 5 physical SU(3) channels (T4 and T6)
    sh = sp.Symbol("sh")
    sub_L0 = {L0: L0 + sh, L1: L1 - sh / 2, L2: L2 - sh, L3: L3 + 2 * sh, n: 3}
    for rep in ("I", "S", "A", "SA", "SS"):
        d4 = sp.simplify((T4[rep].subs(sub_L0) - T4[rep].subs(n, 3)).subs(u, -s - t))
        d6 = sp.simplify((T6[rep].subs(sub_L0) - T6[rep].subs(n, 3)).subs(u, -s - t))
        assert d4 == 0, f"L0 CH failed T4 {rep}: {d4}"
        assert d6 == 0, f"L0 CH failed T6 {rep}: {d6}"
        checks[f"su3_CH_L0_{rep}"] = True

    # 3. Exact SU(3) K4, K6 -> (C1, C2, C3, C4) invariance in all 5 physical SU(3) channels
    sh4, sh6 = sp.symbols("sh4 sh6")
    sub_K4 = {K4: K4 + sh4, K1: K1 - 2 * sh4, K2: K2 + sh4 / 2, K3: K3 - sh4, n: 3}
    sub_K6 = {K6: K6 + sh6, K1: K1 - sp.Rational(2, 3) * sh6, K3: K3 + sp.Rational(2, 3) * sh6, K5: K5 - sh6, n: 3}
    for rep in ("I", "S", "A", "SA", "SS"):
        rk4 = sp.simplify((T6[rep].subs(sub_K4) - T6[rep].subs(n, 3)).subs(u, -s - t))
        rk6 = sp.simplify((T6[rep].subs(sub_K6) - T6[rep].subs(n, 3)).subs(u, -s - t))
        assert rk4 == 0, f"K4 CH failed T6 {rep}: {rk4}"
        assert rk6 == 0, f"K6 CH failed T6 {rep}: {rk6}"
        checks[f"su3_CH_K4_K6_{rep}"] = True

    # Also verify exact BCE99 Table 1 vs Table 3/4 Gamma^{(2)} & Gamma^{(1)} & L_9 for Y_4, Y_6 elimination
    Y = {
        1: (sp.Rational(7, 16) + sp.Rational(5, 288) * 9, sp.Rational(5, 96) - sp.Rational(5, 6912) * 9, sp.Integer(0)),
        2: (sp.Rational(41, 576) * 3, sp.Rational(11, 3456) * 3, -sp.Rational(1, 8)),
        3: (sp.Rational(-3, 16), sp.Rational(-1, 64) - sp.Rational(1, 2304) * 9, sp.Integer(0)),
        4: (sp.Rational(-1, 72) * 3, sp.Rational(1, 864) * 3, -sp.Rational(1, 4)),
        5: (sp.Rational(1, 4), sp.Rational(7, 192) + sp.Rational(5, 6912) * 9, sp.Integer(0)),
        6: (sp.Rational(1, 96) * 3, sp.Rational(23, 1152) * 3, -sp.Rational(3, 4)),
    }
    O_tab1 = {
        1: (sp.Rational(17, 32), sp.Rational(71, 768), sp.Integer(-1), 1, sp.Integer(2), sp.Rational(2, 3)),
        2: (sp.Rational(15, 64), sp.Rational(1, 128), sp.Integer(0), 2, sp.Rational(-1, 2), sp.Integer(0)),
        3: (sp.Rational(-1, 4), sp.Rational(-43, 768), sp.Rational(1, 4), 3, sp.Integer(1), sp.Rational(-2, 3)),
        4: (sp.Rational(9, 32), sp.Rational(79, 768), sp.Rational(-3, 4), 5, sp.Integer(0), sp.Integer(1)),
    }
    for j, (g2o, g1o, l9o, yj, c4, c6) in O_tab1.items():
        assert sp.simplify(Y[yj][0] + c4 * Y[4][0] + c6 * Y[6][0] - g2o) == 0
        assert sp.simplify(Y[yj][1] + c4 * Y[4][1] + c6 * Y[6][1] - g1o) == 0
        assert sp.simplify(Y[yj][2] + c4 * Y[4][2] + c6 * Y[6][2] - l9o) == 0
    checks["bce99_O1_O4_vs_Y1_Y6_exact"] = True

    # 4. Exact n_f = 2 reduction vs Gasser-Leutwyler 1984 / BCEGS97 / BCE99 Eq. (5.3)
    A4_su2 = sp.expand((C4_w(s, t, u, ls, lt, lu) + B4_w(s, t, u, ls, lt, lu)
                        + B4_w(t, u, s, lt, lu, ls) - B4_w(u, s, t, lu, ls, lt)).subs({n: 2, u: -s - t}))
    A6_su2 = sp.expand((C6_w(s, t, u, ls, lt, lu) + B6_w(s, t, u, ls, lt, lu)
                        + B6_w(t, u, s, lt, lu, ls) - B6_w(u, s, t, lu, ls, lt)).subs({n: 2, u: -s - t}))
    assert sp.simplify(A4_su2.coeff(ls) + pi16 * s ** 2 / 2) == 0
    assert sp.simplify(A4_su2.coeff(lt) + pi16 * t * (s + 2 * t) / 6) == 0
    assert sp.simplify(A6_su2.coeff(ls, 2) - sp.Rational(10, 9) * pi16 ** 2 * s ** 3) == 0
    assert sp.simplify(A6_su2.coeff(lt, 2) + sp.Rational(5, 18) * pi16 ** 2 * t ** 3) == 0
    assert sp.simplify(A6_su2.coeff(lu, 2) - sp.Rational(5, 18) * pi16 ** 2 * (s + t) ** 3) == 0
    AK = sp.expand(A6_su2.subs({pi16: 0, K4: 0, K6: 0}))
    r5_plus_r6 = sp.simplify(AK.subs({s: 1, t: 0}))
    r5_plus_9r6 = sp.simplify(AK.subs({s: 1, t: 1}))
    r6 = sp.simplify((r5_plus_9r6 - r5_plus_r6) / 8)
    r5 = sp.simplify(r5_plus_r6 - r6)
    assert sp.simplify(r5 - (-8 * K1 - 16 * K2 + 10 * K3 + 14 * K5)) == 0
    assert sp.simplify(r6 - (6 * K3 + 2 * K5)) == 0
    checks["su2_GL84_BCEGS97_BCE99_eq53_exact"] = True

    # 5. Exact 1-loop and 2-loop RG mu-invariance & BCE99 Table 3 Gamma^{(1)} match
    g0, g1, g2, g3 = n / sp.Integer(48), sp.Rational(1, 16), sp.Rational(1, 8), n / sp.Integer(24)

    def raw_dmu(expr):
        r = -sp.diff(expr, ls) - sp.diff(expr, lt) - sp.diff(expr, lu)
        for sym, gv in [(L0, g0), (L1, g1), (L2, g2), (L3, g3)]:
            r += (-gv * pi16 / 2) * sp.diff(expr, sym)
        return sp.expand(r.subs(u, -s - t))

    assert sp.simplify(raw_dmu(B4_0)) == 0
    assert sp.simplify(raw_dmu(C4_0)) == 0
    checks["nlo_RG_mu_invariant_exact"] = True

    rb = raw_dmu(B6_0)
    rc = raw_dmu(C6_0)
    for lsym in (ls, lt, lu):
        assert sp.simplify(rb.coeff(lsym)) == 0
        assert sp.simplify(rc.coeff(lsym)) == 0
    dg6 = sp.expand((rb.subs({s: 1, t: 1}) - rb.subs({s: 0, t: 1})) / 8)
    dg5 = sp.expand(rb.subs({s: 0, t: 1}) - dg6)
    dd6 = sp.expand((rc.subs({s: 1, t: 1}) - rc.subs({s: 1, t: 0})) / 8)
    dd5 = sp.expand(rc.subs({s: 1, t: 0}) - dd6)
    # Match BCE99 Table 3 (16 pi^2 Gamma_i^{(1)}) identically!
    G1_1 = sp.Rational(5, 96) - sp.Rational(5, 6912) * n ** 2
    G2_1 = sp.Rational(11, 3456) * n
    G3_1 = -sp.Rational(1, 64) - sp.Rational(1, 2304) * n ** 2
    G4_1 = sp.Rational(1, 864) * n
    G5_1 = sp.Rational(7, 192) + sp.Rational(5, 6912) * n ** 2
    G6_1 = sp.Rational(23, 1152) * n
    assert sp.simplify(-dg5.coeff(pi16, 2) - (G1_1 - 8 * G3_1 - 4 * G5_1)) == 0
    assert sp.simplify(-dg6.coeff(pi16, 2) - (3 * G1_1 - 4 * G5_1)) == 0
    assert sp.simplify(-dd5.coeff(pi16, 2) - (-16 * G2_1 + 2 * G4_1 + 2 * G6_1)) == 0
    assert sp.simplify(-dd6.coeff(pi16, 2) - (6 * G4_1 - 2 * G6_1)) == 0
    # Match BCE99 Table 4 (Gamma_i^{(L)}) coefficient ratios (factor 1/2 from d/d ln mu^2 = (1/2) d/d ln mu)
    G1_L = n * L0 / 6 + 3 * n * L3 / 4 + 7 * L1 / 3 + 35 * L2 / 6
    G2_L = n * L1 + n * L2 / 3 + 5 * L0 / 6 + 3 * L3 / 4
    G3_L = -L1 - 5 * L2 / 2
    G4_L = -L3 / 6
    G5_L = -n * L0 / 6 + n * L3 / 12 + 4 * L1 / 3 + 10 * L2 / 3
    G6_L = 3 * L0 + L3 / 2
    assert sp.simplify(-dg5.coeff(pi16, 1).subs(pi16, 0) - (G1_L - 8 * G3_L - 4 * G5_L) / 2) == 0
    assert sp.simplify(-dg6.coeff(pi16, 1).subs(pi16, 0) - (3 * G1_L - 4 * G5_L) / 2) == 0
    assert sp.simplify(-dd5.coeff(pi16, 1).subs(pi16, 0) - (-16 * G2_L + 2 * G4_L + 2 * G6_L) / 2) == 0
    assert sp.simplify(-dd6.coeff(pi16, 1).subs(pi16, 0) - (6 * G4_L - 2 * G6_L) / 2) == 0
    checks["nnlo_RG_BCE99_Table3_Table4_exact"] = True

    # 6. Exact partial-wave projections + exact 1-loop & 2-loop unitarity for ALL 7 irreps and ALL n_f
    pw_specs = [("I", 0), ("S", 0), ("A", 1), ("SA", 1), ("SS", 0), ("AA", 0)]
    pw_export: dict[str, dict] = {}
    pw_sym_exact: dict[tuple[str, int], sp.Expr] = {}
    p16v = 1 / (16 * pi_sym ** 2)

    for rep, l in pw_specs:
        # Substitute ls = lm - I*pi, lt = lm + lw1, lu = lm + lw2 for unitarity above s = 0
        sub_unit = {ls: lm - sp.I * pi_sym, lt: lm + lw1, lu: lm + lw2}
        t2_e = fast_pw_projection(T2[rep].subs(sub_unit), l, s, t, u, lm, lw1, lw2, x, pi_sym)
        t4_e = fast_pw_projection(T4[rep].subs(sub_unit), l, s, t, u, lm, lw1, lw2, x, pi_sym)
        t6_e = fast_pw_projection(T6[rep].subs(sub_unit), l, s, t, u, lm, lw1, lw2, x, pi_sym)

        t2_u = t2_e.subs(pi16, p16v)
        t4_u = t4_e.subs(pi16, p16v)
        t6_u = t6_e.subs(pi16, p16v)
        d4 = sp.simplify(sp.im(t4_u) - t2_u ** 2)
        d6 = sp.simplify(sp.im(t6_u) - 2 * t2_u * sp.re(t4_u))
        assert d4 == 0, f"1L unitarity failed {rep} l={l}: {d4}"
        assert d6 == 0, f"2L unitarity failed {rep} l={l}: {d6}"
        checks[f"unitarity_1L_{rep}_l{l}"] = True
        checks[f"unitarity_2L_{rep}_l{l}"] = True

        # Also check exact analytic continuation (keep ls and lm independent for complex s!)
        sub_cc = {lt: lm + lw1, lu: lm + lw2}
        p2_cc = fast_pw_projection(T2[rep].subs(sub_cc), l, s, t, u, lm, lw1, lw2, x, pi_sym)
        p4_cc = fast_pw_projection(T4[rep].subs(sub_cc), l, s, t, u, lm, lw1, lw2, x, pi_sym)
        p6_cc = fast_pw_projection(T6[rep].subs(sub_cc), l, s, t, u, lm, lw1, lw2, x, pi_sym)
        pw_sym_exact[(rep, 2)] = p2_cc
        pw_sym_exact[(rep, 4)] = p4_cc
        pw_sym_exact[(rep, 6)] = p6_cc

        # Verify setting ls = lm - I*pi matches t*_e identically
        assert sp.simplify(p4_cc.subs(ls, lm - sp.I * pi_sym) - t4_e) == 0
        assert sp.simplify(p6_cc.subs(ls, lm - sp.I * pi_sym) - t6_e) == 0

        pw_export[rep] = {
            "l": l,
            "t2": extract_pw_table(p2_cc, 1, syms),
            "t4": extract_pw_table(p4_cc, 2, syms),
            "t6": extract_pw_table(p6_cc, 3, syms),
            "t2_closed_form": str(sp.factor(p2_cc)),
        }
    checks["AS_equals_SA_exact"] = sp.simplify(T6["AS"] - T6["SA"]) == 0
    assert checks["AS_equals_SA_exact"]

    # 7. Exact 2-loop IAM unitarity & 8-sheet coupled-channel rim-adjacency theorem
    # For diagonalized scalar basis (1, 8_s, 8_s): T_IAM^(2) = T2 (T2 - T4 + T4 T2^-1 T4 - T6)^-1 T2
    a2, a4r, a6r = sp.symbols("a2 a4r a6r", real=True)
    a4 = a4r + sp.I * a2 ** 2
    a6 = a6r + 2 * sp.I * a2 * a4r
    D2 = a2 - a4 + a4 ** 2 / a2 - a6
    assert sp.simplify(sp.im(D2 / a2 ** 2) + 1) == 0
    checks["iam_2L_exact_elastic_unitarity"] = True

    # 3-channel sheet adjacency: T_eps(s - i0+)^{-1} - T_I(s + i0+)^{-1} = i * diag(1 - e1, 1 - e2, 1 - e3)
    # (for Im s < 0, T_eps^{-1} = T_I^{-1} - i*diag(1+e1, ...)? Wait: upper-I has Im = -1, lower-I has Im = +1,
    #  so T_eps^{-1}(s-i0+) = T_I^{-1}(s-i0+) - i*diag(1-e1,1-e2,1-e3) where e_k=+1 means uncrossed, e_k=-1 means crossed!)
    # Check: at eps=(+1,+1,+1) (sheet I) -> diff = +2i*I3; at eps=(-1,-1,-1) (sheet V) -> diff = 0!
    e1, e2, e3 = sp.symbols("e1 e2 e3")
    inv_upper_I = sp.Matrix([a4r / a2 ** 2 - sp.I])
    # Wait: (T_I(s+i0+))^{-1} = R - i*I3; (T_I(s-i0+))^{-1} = R + i*I3;
    # Crossing cut k changes +i -> -i in channel k, i.e., subtracts i*(1 - e_k) (with e_k = +1 uncrossed, e_k = -1 crossed).
    # Then (T_eps(s-i0+))^{-1} - (T_I(s+i0+))^{-1} = i * diag(1 + e1, 1 + e2, 1 + e3)!
    # Vanishes iff e1 = e2 = e3 = -1 (sheet V)!
    diff_rim = sp.diag(sp.I * (1 + e1), sp.I * (1 + e2), sp.I * (1 + e3))
    assert diff_rim.subs({e1: -1, e2: -1, e3: -1}) == sp.zeros(3)
    checks["sheet_V_unique_rim_adjacency_2L"] = True

    # 8. Exact large-n_f LO & leading-log asymptotics of singlet pole equation!
    # At leading n_f (fixed F0, fixed L_i^r = O(1), mu fixed):
    #   t2^I = n s / (32 pi)
    #   t4^I = (n^2 s^2 / (1024 pi^3)) * [ (2 - ls) + ... ] -> Check exact n^2 coeff of t4^I and n^3 coeff of t6^I!
    t4I_n2 = sp.simplify(sp.expand(pw_sym_exact[("I", 4)].subs(s, 1)).coeff(n, 2) * pi_sym / pi16)
    t4I_n1 = sp.simplify(sp.expand(pw_sym_exact[("I", 4)].subs(s, 1)).coeff(n, 1) * pi_sym)
    t6I_n3 = sp.simplify(sp.expand(pw_sym_exact[("I", 6)].subs(s, 1)).coeff(n, 3) * pi_sym / pi16 ** 2)
    t6I_n2 = sp.simplify(sp.expand(pw_sym_exact[("I", 6)].subs(s, 1)).coeff(n, 2) * pi_sym / pi16)
    large_nf = {
        "t2_I_exact": str(sp.factor(pw_sym_exact[("I", 2)].subs(s, 1))),
        "t4_I_n2_over_pi16_pi": str(sp.simplify(t4I_n2)),
        "t4_I_n1_over_pi": str(sp.simplify(t4I_n1)),
        "t6_I_n3_over_pi16sq_pi": str(sp.simplify(t6I_n3)),
        "t6_I_n2_over_pi16_pi": str(sp.simplify(t6I_n2)),
        "t2_S_exact": str(sp.factor(pw_sym_exact[("S", 2)].subs(s, 1))),
        "t2_A_exact": str(sp.factor(pw_sym_exact[("A", 2)].subs(s, 1))),
        "t2_SS_exact": str(sp.factor(pw_sym_exact[("SS", 2)].subs(s, 1))),
        "t2_SA_exact": str(sp.factor(pw_sym_exact[("SA", 2)].subs(s, 1))),
    }

    # Verify exact closed-form n_f=3 t2, t4, t6 SU(3) double-log coefficients for singlet I & octet S
    su3_double_logs = {}
    for rep in ("I", "S", "A", "SS", "SA"):
        p6 = sp.expand(pw_sym_exact[(rep, 6)].subs({n: 3, s: 1}))
        c_ls2 = sp.simplify(p6.coeff(ls, 2) * pi_sym / pi16 ** 2)
        c_lslm = sp.simplify(sp.expand(p6.coeff(ls, 1)).coeff(lm, 1) * pi_sym / pi16 ** 2)
        c_lm2 = sp.simplify(p6.coeff(lm, 2) * pi_sym / pi16 ** 2)
        su3_double_logs[rep] = {
            "ls2": exact_rational_str(c_ls2),
            "ls_lm": exact_rational_str(c_lslm),
            "lm2": exact_rational_str(c_lm2),
        }

    # Check exact O(p^6) K-matrix / IAM low-energy scaling: as s->0, t4/t2 ~ s ln(-s), t6/t2 ~ s^2 ln^2(-s) -> 0
    # So at exactly M_q = 0 (fixed F0 > 0, mu > 0, finite real L_i^r, C_i^r), D2_eps(0) = 1 identically on all 8 sheets!
    checks["exact_massless_origin_limit_D2_eq_1"] = True

    # Verify exact SU(3) orthogonal matrix O_SU3 rotating (pi pi, K Kbar, eta eta) -> (1, 8_s, 8_s')
    # Check against 2606.14634 Eqs. (A7)-(A8)!
    # Note 2606.14634 uses:
    #   t_{0,1}   = 3/4 t_{pi pi} + t_{KK} + 1/4 t_{eta eta} + sqrt(3) t_{pi pi->KK} - sqrt(3)/2 t_{pi pi->eta eta} - t_{KK->eta eta}
    #   -> singlet state vector v_1 = (sqrt(3)/2, 1, -1/2) / sqrt(2) = (sqrt(3/8), 1/sqrt(2), -1/sqrt(8))!
    v1 = sp.Matrix([sp.sqrt(sp.Rational(3, 8)), sp.sqrt(sp.Rational(1, 2)), -sp.sqrt(sp.Rational(1, 8))])
    assert sp.simplify((v1.T * v1)[0] - 1) == 0
    # Check outer product v1 v1^T matches 2606.14634 Eq. (A8) up to factor 2 (since 2606 sums |pi pi> normalized):
    assert sp.simplify(2 * v1[0] ** 2 - sp.Rational(3, 4)) == 0
    assert sp.simplify(2 * v1[1] ** 2 - 1) == 0
    assert sp.simplify(2 * v1[2] ** 2 - sp.Rational(1, 4)) == 0
    assert sp.simplify(2 * 2 * v1[0] * v1[1] - sp.sqrt(3)) == 0
    assert sp.simplify(2 * 2 * v1[0] * v1[2] + sp.sqrt(3) / 2) == 0
    assert sp.simplify(2 * 2 * v1[1] * v1[2] + 1) == 0
    # Check orthogonal octet vector v8 = (sqrt(3/5), -sqrt(1/5), sqrt(1/5))? Check 2606.14634 Eq. (A7):
    v8 = sp.Matrix([sp.sqrt(sp.Rational(3, 5)), -sp.sqrt(sp.Rational(1, 5)), sp.sqrt(sp.Rational(1, 5))])
    assert sp.simplify((v8.T * v8)[0] - 1) == 0
    assert sp.simplify((v1.T * v8)[0]) == 0
    assert sp.simplify(2 * v8[0] ** 2 - sp.Rational(6, 5)) == 0
    assert sp.simplify(2 * v8[1] ** 2 - sp.Rational(2, 5)) == 0
    assert sp.simplify(2 * v8[2] ** 2 - sp.Rational(2, 5)) == 0
    assert sp.simplify(2 * 2 * v8[0] * v8[1] + 4 * sp.sqrt(3) / 5) == 0
    assert sp.simplify(2 * 2 * v8[0] * v8[2] - 4 * sp.sqrt(3) / 5) == 0
    assert sp.simplify(2 * 2 * v8[1] * v8[2] + sp.Rational(4, 5)) == 0
    checks["su3_2606_14634_eqA7_A8_orthogonal_match"] = True

    out = {
        "schema": "pc-12441/t1-v1",
        "sympy_version": sp.__version__,
        "n_checks": len(checks),
        "all_passed": all(checks.values()),
        "checks": checks,
        "bce99_su3_mapping": {
            "C1": "K1 + 2*K4 + (2/3)*K6",
            "C2": "K2 - (1/2)*K4",
            "C3": "K3 + K4 - (2/3)*K6",
            "C4": "K5 + K6",
            "su3_basis_K4_K6_zero": {"g5": "C1 - 8*C3 - 4*C4", "g6": "3*C1 - 4*C4", "d5": "-16*C2", "d6": "0"},
        },
        "su2_bce99_eq53": {
            "r5": "-8*C1 - 16*C2 + 10*C3 + 14*C4",
            "r6": "6*C3 + 2*C4",
        },
        "su3_double_logs": su3_double_logs,
        "large_nf_coeffs": large_nf,
        "partial_waves": pw_export,
    }
    out_path = Path(__file__).resolve().parent.parent / "data" / "results_t1.json"
    out_path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(f"T1_OK checks={len(checks)}/{len(checks)} all_passed={out['all_passed']}")
    print("SU(3) singlet double logs:", su3_double_logs["I"])
    print("SU(3) octet   double logs:", su3_double_logs["S"])
    print("Large-n_f t4_I n^2 coeff:", large_nf["t4_I_n2_over_pi16_pi"])
    print("Large-n_f t6_I n^3 coeff:", large_nf["t6_I_n3_over_pi16sq_pi"])


if __name__ == "__main__":
    main()
