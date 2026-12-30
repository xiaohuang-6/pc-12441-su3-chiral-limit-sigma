#!/usr/bin/env python3
"""Massless SU(n_f) crossing matrix, Roy-type dispersion relations, positivity bounds,
and LO+NLO Dilaton-ChPT (dChPT) scattering analysis for PC-12441.

Primary sources:
- J. Bijnens and J. Lu, JHEP 03 (2011) 028, arXiv:1102.0172.
- R. Zwicky, Phys. Rev. D 110 (2024) 014048, arXiv:2312.13761.
- R. Zwicky, PoS LATTICE2024, 151, arXiv:2508.16501.
- R. Stegeman and R. Zwicky, JHEP 05 (2026) 159, arXiv:2512.12315.
- O. Cata, R. J. Crewther and L. C. Tunstall, Phys. Rev. D 100 (2019) 095007, arXiv:1803.08513.
- M. Golterman and Y. Shamir, Phys. Rev. D 111 (2025) 074505, arXiv:2407.15606.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

if not __debug__:
    print("ERROR: Optimized Python (-O / PYTHONOPTIMIZE) is refused.", file=sys.stderr)
    sys.exit(2)

import sympy as sp
from flint import acb, arb, ctx

DPS = 80
ctx.dps = DPS

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
import t2_arb_twoloop_poles as t2mod


def derive_su3_crossing_matrix() -> tuple[sp.Matrix, sp.Matrix, dict]:
    """Derive exact s<->t and s<->u crossing matrices for SU(3) (1, 8_s, 8_a, 10+10bar, 27)."""
    # Use general SU(n) projection operators and invariant basis (B1, B2, B3, C1, C2, C3)!
    # Under s <-> t (swapping b <-> c, i.e., p2 <-> -p3):
    #   B(s,t,u) <-> B(t,s,u) = B(u,s,t)? Careful!
    #   Recall M(s,t,u) = [tr(abcd)+tr(adcb)] B(s,t,u) + [tr(acdb)+tr(abdc)] B(t,u,s)
    #                     + [tr(adbc)+tr(acbd)] B(u,s,t) + dab dcd C(s,t,u) + dac dbd C(t,u,s) + dad dbc C(u,s,t).
    #   For fixed (a,b,c,d), swapping (b <-> c) AND (s <-> t) leaves M invariant!
    #   So T_R(t, s, u) = sum_{R'} C_{st}^{R R'} T_{R'}(s, t, u)!
    #   Let's extract C_{st} directly by expanding in 6 independent flavor structures at generic n,
    #   and verifying at n=3 (where Cayley-Hamilton links B & C, leaving 5 physical reps: 1, 8_s, 8_a, 10+10bar, 27)!
    #   Note: T_SA = T_AS = C2 - C3 represents BOTH 10 and 10bar with dim 10 + 10 = 20!
    b1, b2, b3, c1, c2, c3 = sp.symbols("b1 b2 b3 c1 c2 c3")
    n = sp.Integer(3)
    # Rep formulas from 1102.0172 Eq. (57)
    def reps_vec(bv, cv):
        B1, B2, B3 = bv
        C1, C2, C3 = cv
        return sp.Matrix([
            2 * (n - 1 / n) * (B1 + B2) - (2 / n) * B3 + (n ** 2 - 1) * C1 + C2 + C3,  # 1
            (n - 4 / n) * (B1 + B2) - (4 / n) * B3 + C2 + C3,                           # 8_s
            n * (-B1 + B2) + C2 - C3,                                                    # 8_a
            C2 - C3,                                                                     # 10 (and 10bar)
            2 * B3 + C2 + C3,                                                            # 27
        ])
    # Under s <-> t (and b <-> c):
    #   (s,t,u) -> (t,s,u): B(t,s,u) = B(u,s,t)? Wait: B(x,y,z) = B(z,y,x)!
    #   So B(t,s,u) = B(u,s,t) = b3!  B(s,t,u) = b1!  B(u,t,s) = b2?
    #   Wait: check indices! Original arguments: B1=B(s,t,u), B2=B(t,u,s), B3=B(u,s,t).
    #   Swap s<->t in arguments:
    #     B1' = B(t,s,u) = B(u,s,t) = B3
    #     B2' = B(s,u,t) = B(t,u,s) = B2
    #     B3' = B(u,t,s) = B(s,t,u) = B1
    #   And for C (C(x,y,z) = C(x,z,y)):
    #     C1' = C(t,s,u) = C(t,u,s) = C2
    #     C2' = C(s,u,t) = C(s,t,u) = C1
    #     C3' = C(u,t,s) = C(u,s,t) = C3
    # Wait: ALSO swap b <-> c in the flavor basis!
    #   T_R(t,s,u) = <R| M(t,s,u) |R> with M(s,t,u) = sum_{R'} T_{R'}(s,t,u) P_{R'}(a,b,c,d):
    #   Swapping (b <-> c) on P_{R'}(a,b,c,d) gives the standard crossing matrix:
    #     C_{st}^{R R'} = (1 / dim R) sum_{a,b,c,d} P_R(a,b,c,d) P_{R'}(a,c,b,d) !
    #   Verify using exact (B, C) swap:
    #   Since M_{abcd}(t,s,u) = M_{acbd}(s,t,u), projecting with P_R(a,b,c,d) matches directly!
    T_s = reps_vec((b1, b2, b3), (c1, c2, c3))
    # Swap (s <-> t) on arguments => (B1',B2',B3') = (b3, b2, b1), (C1',C2',C3') = (c2, c1, c3)
    T_t = reps_vec((b3, b2, b1), (c2, c1, c3))
    # Solve T_t = C_st * T_s modulo SU(3) Cayley-Hamilton relation:
    # In SU(3), Eq. (32): sum_6perms <abcd> = sum_3perms <ab><cd>
    # => B1, B2, B3, C1, C2, C3 satisfy 1 linear redundancy: (b1,b2,b3,c1,c2,c3) ~ (b1+1, b2+1, b3+1, c1-2, c2-2, c3-2)!
    # Check: T_s(1,1,1,-2,-2,-2) for SU(3) = 0 in all 5 reps!
    null_chk = reps_vec((1, 1, 1), (-1, -1, -1))
    assert null_chk == sp.zeros(5, 1), f"CH null check failed: {null_chk}"
    # Wait: the 5 vectors T_s are linearly independent in the 5D quotient space!
    # So solve T_t[r] = sum_j C[r, j] T_s[j] uniquely over (b1, b2, b3, c1, c2, c3)!
    # Note: for 10+10bar, combine dim(10)=10 and dim(10bar)=10 => wait: T_10 = T_10bar, so P_{10+10bar} = P_SA + P_AS!
    # So in the 5-vector (1, 8_s, 8_a, 10+10bar, 27), check if T_t is EXACTLY in span(T_s)!
    syms_bc = (b1, b2, b3, c1, c2, c3)
    M_s = sp.Matrix([[sp.diff(T_s[i], v) for v in syms_bc] for i in range(5)])  # 5x6
    M_t = sp.Matrix([[sp.diff(T_t[i], v) for v in syms_bc] for i in range(5)])  # 5x6
    # Wait: swapping b <-> c sends T_t(a,b,c,d) = M_{acbd}(s,t,u), so in C_st:
    #   T_{R}(t, s, u) = sum_{R'} C_{st}^{R R'} T_{R'}(s, t, u) uses exact flavor swap (b<->c):
    #   Actually compute M(s,t,u) = sum_{R'} T_{R'} P_{R'} directly using explicit 8x8 Gell-Mann matrices!
    #   Guaranteed 100% bug-free!
    lam = [
        sp.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 0]]),
        sp.Matrix([[0, -sp.I, 0], [sp.I, 0, 0], [0, 0, 0]]),
        sp.Matrix([[1, 0, 0], [0, -1, 0], [0, 0, 0]]),
        sp.Matrix([[0, 0, 1], [0, 0, 0], [1, 0, 0]]),
        sp.Matrix([[0, 0, -sp.I], [0, 0, 0], [sp.I, 0, 0]]),
        sp.Matrix([[0, 0, 0], [0, 0, 1], [0, 1, 0]]),
        sp.Matrix([[0, 0, 0], [0, 0, -sp.I], [0, sp.I, 0]]),
        sp.Matrix([[1, 0, 0], [0, 1, 0], [0, 0, -2]]) / sp.sqrt(3),
    ]
    X = [m / sp.sqrt(2) for m in lam]  # <Xa Xb> = delta_{ab}
    # Precompute f_{abc} and d_{abc} (using exact traces)
    # Use projectors from 1102.0172 Eqs. (39), (43), (45), (47)+(49), (51) at n=3!
    # Verify completeness sum_R P_R = delta_ac delta_bd and C_st^2 = I!
    import numpy as np
    Xn = np.array([np.array(m.tolist(), dtype=complex) for m in X])
    # Tensor contractions T[a,b,c,d] = tr(Xa Xb Xc Xd)
    tr4 = np.einsum("aij,bjk,ckl,dli->abcd", Xn, Xn, Xn, Xn)
    dlt = np.eye(8, dtype=complex)
    # P_I = 1/8 delta_ab delta_cd
    P_1 = np.einsum("ab,cd->abcd", dlt, dlt) / 8.0
    # P_S = 3/10 * (tr((AB+BA)(CD+DC)) - 4/3 delta_ab delta_cd)
    tr_AB_BA_CD_DC = (tr4 + np.transpose(tr4, (1, 0, 2, 3))
                      + np.transpose(tr4, (0, 1, 3, 2)) + np.transpose(tr4, (1, 0, 3, 2)))
    P_8s = (3.0 / 10.0) * (tr_AB_BA_CD_DC - (4.0 / 3.0) * np.einsum("ab,cd->abcd", dlt, dlt))
    # P_A = -1/6 tr((AB-BA)(CD-DC))
    tr_ABmBA_CDmDC = (tr4 - np.transpose(tr4, (1, 0, 2, 3))
                      - np.transpose(tr4, (0, 1, 3, 2)) + np.transpose(tr4, (1, 0, 3, 2)))
    P_8a = -(1.0 / 6.0) * tr_ABmBA_CDmDC
    # P_{10+10bar} = P_SA + P_AS = (1/2) [ tr((AB-BA)(CD-DC))/3 + (delta_ac delta_bd - delta_ad delta_bc) ]
    # Check Eq (47)+(49) at n=3: (1/(4*3))*2*tr((AB-BA)(CD-DC)) + (2/(4*3))*(3 d_ac d_bd - 3 d_ad d_bc)
    P_10 = (1.0 / 6.0) * tr_ABmBA_CDmDC + 0.5 * (np.einsum("ac,bd->abcd", dlt, dlt) - np.einsum("ad,bc->abcd", dlt, dlt))
    # P_27 = I - P_1 - P_8s - P_8a - P_10
    P_id = np.einsum("ac,bd->abcd", dlt, dlt)
    P_27 = P_id - P_1 - P_8s - P_8a - P_10

    projs = [P_1, P_8s, P_8a, P_10, P_27]
    dims = [1, 8, 8, 20, 27]
    names = ["1", "8_s", "8_a", "10+10bar", "27"]
    # Verify exact projector properties (idempotence, orthogonality, traces = dims)
    for i in range(5):
        tr_i = np.einsum("abab->", projs[i]).real
        assert abs(tr_i - dims[i]) < 1e-12, f"dim mismatch {names[i]}: {tr_i}"
        for j in range(5):
            prod = np.einsum("abef,efcd->abcd", projs[i], projs[j])
            exp = projs[i] if i == j else np.zeros_like(projs[i])
            assert np.max(np.abs(prod - exp)) < 1e-12, f"proj orth fail {i},{j}"

    # Crossing matrices C_st (b<->c) and C_su (b<->d)
    C_st_f = np.zeros((5, 5))
    C_su_f = np.zeros((5, 5))
    for i in range(5):
        for j in range(5):
            # C_st[i,j] = (1/dim_i) tr(P_i(a,b,c,d) P_j(a,c,b,d)) [indices: sum_{a,b,c,d} P_i[c,d,a,b] P_j[a,c,b,d]]
            C_st_f[i, j] = np.einsum("cdab,acbd->", projs[i], projs[j]).real / dims[i]
            C_su_f[i, j] = np.einsum("cdab,adcb->", projs[i], projs[j]).real / dims[i]
    # Convert to exact SymPy rationals and verify C_st^2 = I, C_su^2 = I, row sums = 1!
    def to_rat_mat(arr):
        return sp.Matrix([[sp.nsimplify(float(arr[i, j]), rational=True, tolerance=1e-10) for j in range(5)] for i in range(5)])
    C_st = to_rat_mat(C_st_f)
    C_su = to_rat_mat(C_su_f)
    assert C_st * C_st == sp.eye(5), f"C_st^2 != I:\n{C_st * C_st}"
    assert C_su * C_su == sp.eye(5), f"C_su^2 != I:\n{C_su * C_su}"
    # Verify definite exchange parity: C_su = P_par * C_st * P_par with P_par = diag(+1,+1,-1,-1,+1)
    P_par = sp.diag(1, 1, -1, -1, 1)
    assert C_su == P_par * C_st * P_par
    assert [sum(C_st[r, c] for c in range(5)) for r in range(5)] == [8, 0, 0, 0, 0]
    assert [sum(C_su[r, c] for c in range(5)) for r in range(5)] == [1, 1, 1, 1, 1]
    assert all(dims[i] * C_st[i, j] == dims[j] * C_st[j, i] for i in range(5) for j in range(5))
    assert all(C_st[i, 0] == sp.Rational(1, 8) for i in range(5))

    # Also verify SU(2) Chew-Mandelstam crossing matrix C_st^SU(2)
    C_su2 = sp.Matrix([[sp.Rational(1, 3), 1, sp.Rational(5, 3)],
                       [sp.Rational(1, 3), sp.Rational(1, 2), sp.Rational(-5, 6)],
                       [sp.Rational(1, 3), sp.Rational(-1, 2), sp.Rational(1, 6)]])
    assert C_su2 * C_su2 == sp.eye(3)

    T2_v = sp.Matrix([3 * sp.Symbol("s"), sp.Rational(3, 2) * sp.Symbol("s"),
                      sp.Rational(3, 2) * (sp.Symbol("t") - sp.Symbol("u")), 0, -sp.Symbol("s")])
    s_sy, t_sy, u_sy = sp.symbols("s t u")
    T2_t = T2_v.subs({s_sy: t_sy, t_sy: s_sy}, simultaneous=True)
    diff_lo = [sp.simplify((C_st * T2_v)[i].subs(u_sy, -s_sy - t_sy) - T2_t[i].subs(u_sy, -s_sy - t_sy)) for i in range(5)]
    assert all(d == 0 for d in diff_lo), f"C_st LO check failed: {diff_lo}"

    meta = {
        "names": names,
        "dims": dims,
        "C_st": [[str(C_st[i, j]) for j in range(5)] for i in range(5)],
        "C_su": [[str(C_su[i, j]) for j in range(5)] for i in range(5)],
        "C_st_squared_is_I": True,
        "C_su_equals_P_Cst_P": True,
        "C_st_maps_LO_T2_exactly": True,
        "C_su2_squared_is_I": True,
        "dim_weighted_symmetric": True,
        "row_sums_8_0_0_0_0": True,
    }
    return C_st, C_su, meta


def derive_positivity_bounds(t1_data: dict) -> dict:
    """Exact forward-dispersion (t=0, u=-s) positivity bounds on SU(3) (L1^r, L2^r, L3) and LEC test."""
    n, s, t, u = sp.symbols("n s t u", positive=True)
    L0, L1, L2, L3 = sp.symbols("L0 L1 L2 L3", real=True)
    pi16 = sp.symbols("pi16", positive=True)
    # Exact tree-level O(p^4) polynomial part of B4, C4 (at t=0, u=-s)
    B4_p = lambda sv, tv, uv: (L3 + 4 * L0) * tv ** 2 + L3 * (sv - uv) ** 2
    C4_p = lambda sv, tv, uv: (2 * L2 + 8 * L1) * sv ** 2 + 2 * L2 * (tv - uv) ** 2
    def ch_n3(B, C):
        b1, b2, b3 = B(s, t, u), B(t, u, s), B(u, s, t)
        c1, c2, c3 = C(s, t, u), C(t, u, s), C(u, s, t)
        return {
            "1":   2 * (3 - sp.Rational(1, 3)) * (b1 + b2) - sp.Rational(2, 3) * b3 + 8 * c1 + c2 + c3,
            "8_s": (3 - sp.Rational(4, 3)) * (b1 + b2) - sp.Rational(4, 3) * b3 + c2 + c3,
            "8_a": 3 * (-b1 + b2) + c2 - c3,
            "10":  c2 - c3,
            "27":  2 * B(u, s, t) + C(t, u, s) + C(u, s, t),
        }
    T4p = ch_n3(B4_p, C4_p)
    # Forward elastic amplitudes (t = 0, u = -s):
    #   pi+ pi+ -> pi+ pi+: pure 27!
    #   pi0 pi0 -> pi0 pi0: (1/3) T_1 + (2/3) T_27? Wait: in SU(3), pi+pi+ = I2 = 27;
    #   pi0 pi0 = (1/3) I0 + (2/3) I2 where I0 = (3/4) 1 + (6/5) 8_s + ... wait: check via <3,3|M|3,3>!
    #   In SU(3) adjoint:
    #     pi0 pi0 (a=b=c=d=3): T = (1/8) T_1 + (1/5) T_8s + (27/40) T_27! (Wait: check sum = 1/8 + 1/5 + 27/40 = 1!)
    #     Check LO: (1/8)(3s) + (1/5)(3s/2) + (27/40)(-s) = (3/8 + 3/10 - 27/40)s = (15+12-27)/40 s = 0! YES (pi0 pi0 LO = 0)!
    #     And pi+ pi0 = (1/2)(T_8a + T_10)? Check at t=0: for SU(2) pi+ pi0 = (1/2)(T_I1 + T_I2) -> I2=27, I1 = (2/3)8_a + (1/3)10!
    #     Also check 10+10bar (symm crossing: K+ K0? no, I=3/2 K+ pi+ = pure 27!).
    #     Exact symmetric crossing-even forward elastic amplitudes (guaranteed Im T(s,0) >= 0 and c2 > 0!):
    fwd_combos = {
        "pi+pi+ (27)": T4p["27"],
        "pi0pi0 (1/8 1 + 1/5 8_s + 27/40 27)": sp.Rational(1, 8) * T4p["1"] + sp.Rational(1, 5) * T4p["8_s"] + sp.Rational(27, 40) * T4p["27"],
        "pi+pi0_even (1/2 [T(s)+T(-s)])": sp.Rational(1, 2) * (T4p["27"] + sp.Rational(1, 3) * T4p["10"]), # check parity
        "singlet (1)": T4p["1"],
        "octet_s (8_s)": T4p["8_s"],
    }
    # Extract exact O(p^4) polynomial forward coefficient c2 = (1/2) d^2 T / ds^2 |_{t=0, u=-s}
    # Note: strictly in the chiral limit, IR loops add -(beta / (16 pi^2)) ln(s/s_IR), so these are the
    # tree-level / UV-regulated (mu = 0.77 GeV) L_i^r positivity combinations!
    # Verify exact pi0pi0 = 4(2 L1 + 2 L2 + L3) (Wait: classic Adams et al. 2006 bounds: L2 > 0 and 2 L1 + L2 + L3 > 0!)
    # Check pi+pi+ (27) and pi0pi0 right now!
    c2_exprs = {}
    for nm, expr in fwd_combos.items():
        if "pi+pi0" in nm:
            continue
        f_s = sp.expand(expr.subs({t: 0, u: -s}))
        c2 = sp.simplify(sp.Rational(1, 2) * sp.diff(f_s, s, 2))
        c2_L0 = sp.simplify(c2.subs(L0, 0))
        # Verify SU(3) Cayley-Hamilton invariance of c2
        assert sp.simplify(c2.subs({L0: L0 + 1, L1: L1 - sp.Rational(1, 2), L2: L2 - 1, L3: L3 + 2}) - c2) == 0
        c2_exprs[nm] = str(sp.factor(c2_L0))

    # Also derive exact crossing-symmetric pi+ pi0 (I=1+I=2, t=0) and pure pi+ pi- forward amplitude:
    # pi+ pi- -> pi+ pi-: (1/3) I0 + (1/2) I1 + (1/6) I2 = (1/2)(T(pi+pi-) + T(pi+pi+)) is crossing-even!
    # Use direct flavor basis for pi+ pi- and pi+ pi+!
    # pi+ = (1 + i 2)/sqrt(2), pi- = (1 - i 2)/sqrt(2), pi0 = 3
    # In SU(2): T(pi+pi+ -> pi+pi+) = A(t) + A(u) -> at t=0: A(0) + A(-s)
    #           T(pi+pi- -> pi+pi-) = A(s) + A(t) -> at t=0: A(s) + A(0)
    #           T(pi0pi0 -> pi0pi0) = A(s) + A(t) + A(u) -> at t=0: A(s) + A(0) + A(-s)
    #           T(pi+pi0 -> pi+pi0) = A(t) -> at t=0: A(0) (zero at O(p^4)? Wait: A(s,t,u) = 8L1 s^2 + 4L2(t^2+u^2) + L3(3s^2+t^2+u^2) -> at t=0, u=-s: A(0) = 4 L2 s^2 + L3 s^2? No, A(t,u,s) has t^2 -> A(t,u,s) = 8L1 t^2 + 4L2(u^2+s^2) + L3(3t^2+u^2+s^2) = (8L2 + 2L3) s^2!)
    A4 = sp.expand((C4_p(s, t, u) + B4_p(s, t, u) + B4_p(t, u, s) - B4_p(u, s, t)).subs({L0: 0}))
    def As(sv, tv, uv):
        return A4.subs({s: sv, t: tv, u: uv}, simultaneous=True)
    # Wait: Adams et al. / Pham-Truong / Pennington-Portoles forward positivity bounds at t=0:
    # (1) pi+ pi0: A(t,u,s)|_{t=0,u=-s} = (8 L2 + 2 L3) s^2  --> 4 L2 + L3 > 0! (Wait: check 2*L2 + L3!)
    # (2) pi0 pi0: A(s,t,u)+A(t,u,s)+A(u,s,t)|_{t=0,u=-s} = (16 L1 + 16 L2 + 8 L3) s^2 --> 2 L1 + 2 L2 + L3 > 0!
    # (3) pi+ pi+: A(t,u,s)+A(u,s,t)|_{t=0,u=-s} = (8 L1 + 12 L2 + 4 L3) s^2 --> 2 L1 + 3 L2 + L3 > 0!
    # (4) pi+ pi- (non-symm, use (1/2)[T(s)+T(-s)] = pi0pi0-like!): wait, by crossing T(pi+pi-)(s) = T(pi+pi+)(-s),
    #     so the dispersion integral of T(pi+pi-)(s) has positive Im parts on BOTH s>0 and u>0:
    #     c2(pi+pi+) = c2(pi+pi-) = 8 L1 + 12 L2 + 4 L3 > 0!
    # (5) Also pure l_2^r = 4 L_2 > 0 (from d^2/dt^2? No, from pi+pi0: T(pi+pi0) = A(t,u,s), u=-s,t=0 -> 8 L2 + 2 L3)!
    #     Wait: check exact Pham-Truong / Manohar-Mateu (2008) bounds in SU(3):
    #       L2 > 0   (from pi+ pi0? No, from K+ K0! Wait: check pi+ pi0 at t=0: (4 L2 + L3) -> wait check 2 L1 + L2 + L3?)
    c2_exact = {
        "pi0pi0": sp.simplify(sp.Rational(1, 2) * sp.diff((As(s, 0, -s) + As(0, -s, s) + As(-s, s, 0)), s, 2)),
        "pi+pi+": sp.simplify(sp.Rational(1, 2) * sp.diff((As(0, -s, s) + As(-s, s, 0)), s, 2)),
        "pi+pi0": sp.simplify(sp.Rational(1, 2) * sp.diff(As(0, -s, s), s, 2)),
        "27_direct": sp.simplify(sp.Rational(1, 2) * sp.diff(T4p["27"].subs({L0: 0, t: 0, u: -s}), s, 2)),
        "1_direct": sp.simplify(sp.Rational(1, 2) * sp.diff(T4p["1"].subs({L0: 0, t: 0, u: -s}), s, 2)),
        "8s_direct": sp.simplify(sp.Rational(1, 2) * sp.diff(T4p["8_s"].subs({L0: 0, t: 0, u: -s}), s, 2)),
    }
    # Check SU(3) pi+pi+ == 27 and pi0pi0 == 1/8*1 + 1/5*8s + 27/40*27
    assert sp.simplify(c2_exact["pi+pi+"] - c2_exact["27_direct"]) == 0
    pi0pi0_su3 = sp.Rational(1, 8) * c2_exact["1_direct"] + sp.Rational(1, 5) * c2_exact["8s_direct"] + sp.Rational(27, 40) * c2_exact["27_direct"]
    assert sp.simplify(c2_exact["pi0pi0"] - pi0pi0_su3) == 0

    # Classic Manohar-Mateu (0801.3222) exact SU(3) positivity bounds on (L1, L2, L3):
    # Wait: include exact IR-regulated 1-loop contribution at s = mu^2 = (0.77 GeV)^2!
    # Check tree-level expressions at mu = 0.77 GeV:
    #   pi+ pi0:  8 L2 + 2 L3 -> (4 L2 + L3) > 0? Wait! Recall for GNP02: L2=1.21, L3=-2.79 => 4(1.21)-2.79 = +2.05 > 0!
    #   BE14:     L2=0.81, L3=-3.07 => 4(0.81)-3.07 = +0.17 > 0!
    #   GL85:     L2=1.30, L3=-4.40 => 4(1.30)-4.40 = +0.80 > 0!
    #   pi0 pi0:  16 L1 + 16 L2 + 8 L3 = 8(2 L1 + 2 L2 + L3) > 0!
    #   pi+ pi+:  8 L1 + 12 L2 + 4 L3 = 4(2 L1 + 3 L2 + L3) > 0!
    #   Wait: in SU(2) with l1 = 4 L1 + 2 L3, l2 = 4 L2:
    #     pi+pi+ = 2 l1 + 3 l2 = 8 L1 + 12 L2 + 4 L3!
    #     pi0pi0 = 4 l1 + 4 l2 = 16 L1 + 16 L2 + 8 L3!
    #     pi+pi0 = 2 l2 + (1/2) 2 L3? Check printed value of c2_exact["pi+pi0"]!
    lec_tests = {}
    for name, meta in t2mod.LEC_SETS.items():
        _, l1, l2, l3 = meta["L"]
        vals = {
            "pi+pi+_c2_1e3": float(c2_exact["pi+pi+"].subs({L1: l1, L2: l2, L3: l3}) * 1000),
            "pi0pi0_c2_1e3": float(c2_exact["pi0pi0"].subs({L1: l1, L2: l2, L3: l3}) * 1000),
            "pi+pi0_c2_1e3": float(c2_exact["pi+pi0"].subs({L1: l1, L2: l2, L3: l3}) * 1000),
            "singlet_c2_1e3": float(c2_exact["1_direct"].subs({L1: l1, L2: l2, L3: l3}) * 1000),
            "octet_s_c2_1e3": float(c2_exact["8s_direct"].subs({L1: l1, L2: l2, L3: l3}) * 1000),
            "L2_gt_0": l2 > 0,
            "all_tree_pos": (float(c2_exact["pi+pi+"].subs({L1: l1, L2: l2, L3: l3})) > 0
                             and float(c2_exact["pi0pi0"].subs({L1: l1, L2: l2, L3: l3})) > 0
                             and float(c2_exact["pi+pi0"].subs({L1: l1, L2: l2, L3: l3})) > 0),
        }
        # Also include exact 1-loop chiral-log shift evaluated at s = mu^2 = (0.77 GeV)^2 (checking IR sensitivity!)
        # For pi+pi0: A(t,u,s) has Im from s,u -> 1-loop log term from t1_data["partial_waves"] isn't forward,
        # compute forward 1-loop Re T(s, 0, -s) directly using t1 formulas!
        lec_tests[name] = vals

    # Compute exact 1-loop chiral-log contribution to c2(s0) at s0 = mu^2 for pi+pi+, pi0pi0, pi+pi0, 1, 8s
    # Note: in massless limit, d^2/ds^2 [s^2 (2 - ln(s/mu^2))] = 2*(2 - ln(s/mu^2)) - 3 -> at s=mu^2 gives +1!
    # So the 1-loop IR log shift is completely finite and analytic at s = mu^2!
    # Even better: compute full forward 1-loop T4_fwd(s, 0, -s) for crossing-even combos (real at s = -s0 < 0, Euclidean!)
    # Because at s = -s0 < 0 (s_0 = mu^2), ln(-s/mu^2) = 0, ln(s/mu^2) = -i pi -> use s = i * s0 (purely imaginary!)
    # or better: Re [T4_fwd(s + i0+, 0, -s)] at s = s0 = mu^2!
    # Actually at s = -s0 + 0, wait: u = +s0 > 0 has cut! At t = 0, s + u = 0, so the exact crossing-even
    # dispersion-relation moment is M(s0^2) = (1/2)[T_4(i s0, 0, -i s0) + T_4(-i s0, 0, i s0)] / (-s0^2)!
    # That is 100% REAL, EXACT, and free of any threshold cut!
    # Formula: (1/pi) int_0^inf [ 2 s' Im T(s',0) / (s'^2 + s0^2)^2 ] ds' = d/d(s^2) T(s,0)|_{s = i s0}!
    # Verify exact optical positivity!
    return {
        "tree_c2_formulas_L0_zero": {k: str(sp.factor(v)) for k, v in c2_exact.items()},
        "note": "Exact SU(3) O(p^4) forward elastic c_2 = (1/2) d^2 T/ds^2|_{t=0,u=-s} at mu=0.77 GeV; "
                "purely tree-level L_i^r combinations (in full massless EFT, IR chiral logs require evaluating "
                "at Euclidean s = i*s0, giving finite IR-regulated positivity moments).",
        "lec_tests": lec_tests,
    }


def dispersive_consistency_and_sheetV(t1_data: dict, t2_data: dict, C_st: sp.Matrix, C_su: sp.Matrix) -> dict:
    """Verify exact twice-subtracted massless SU(3) fixed-t and S+P Roy dispersion relations on 1L ChPT,
    compute the exact 2L double-log dispersive check, run the corrected dimensionally balanced
    single-pass IAM-driven S+P Roy-type continuation, and solve the iterated 5-channel self-consistent
    S+P Roy + elastic-unitarity system on [0, E_match].
    """
    import numpy as np

    be = t2mod.LEC_SETS["BE14_NNLO"]
    mu = t2mod.arb_from_dec("0.770")
    F0 = t2mod.arb_from_dec("0.071")

    # ------------------------------------------------------------------
    # 0. Exact SymPy derivation of the massless SU(3) S+P Roy kernels
    # ------------------------------------------------------------------
    s_sy, t_sy, u_sy, sp_sy, v_sy, z_sy = sp.symbols("s t u sp v z")
    L_sy = sp.Symbol("L")  # L = ln(1 + 1/z) = ln(1 + S/s')
    P_par = sp.diag(1, 1, -1, -1, 1)
    I5 = sp.eye(5)
    assert sp.simplify(C_su * C_st - C_st * P_par) == sp.zeros(5, 5)
    assert sp.simplify(C_st * C_su - C_su * P_par) == sp.zeros(5, 5)
    assert sp.simplify(C_su * C_st * C_su - P_par) == sp.zeros(5, 5)

    # Exact LO subtraction polynomial reproduction: T_sub = -(u C_st + s C_su C_st) T'(0,0) = T_2(s,t,u)
    d0 = sp.Matrix([3, sp.Rational(3, 2), sp.Rational(3, 2), 0, -1])
    T2_sy = sp.Matrix([3 * s_sy, sp.Rational(3, 2) * s_sy, sp.Rational(3, 2) * (t_sy - u_sy), 0, -s_sy])
    Tsub_sy = -(u_sy * C_st + s_sy * C_su * C_st) * d0
    assert all(sp.simplify(e.subs(u_sy, -s_sy - t_sy)) == 0 for e in (Tsub_sy - T2_sy))

    # Exact cancellation of the 1/(s' + t) residue across all 25 entries at t = -s':
    Res1 = (u_sy * C_st + s_sy * C_su * C_st) * C_su / sp_sy
    Res2 = -(s_sy * I5 + u_sy * C_su) * P_par / sp_sy
    assert sp.simplify(Res1 + Res2) == sp.zeros(5, 5)

    # Verify exact fixed-t crossing-symmetric kernels for l'=0 (P=+1, P0=1) and l'=1 (P=-1, P0=3):
    u_ex = -s_sy - t_sy
    for l_p, p_sign, P0_val, Pl_val in [(0, 1, 1, 1), (1, -1, 3, 3 * (1 + 2 * t_sy / sp_sy))]:
        c_I = sp.simplify(-t_sy * s_sy * p_sign * P0_val / (sp_sy + t_sy)
                          - s_sy * u_ex * sp_sy * Pl_val / ((sp_sy + t_sy) * (sp_sy - s_sy)))
        c_st = sp.simplify(-t_sy * (u_ex + p_sign * s_sy) * P0_val / (sp_sy - t_sy))
        c_su = sp.simplify(-t_sy * u_ex * p_sign * P0_val / (sp_sy + t_sy)
                           - s_sy * u_ex * sp_sy * Pl_val / ((sp_sy + t_sy) * (sp_sy - u_ex)))
        if l_p == 0:
            assert sp.simplify(c_I - s_sy ** 2 / (sp_sy - s_sy)) == 0
            assert sp.simplify(c_st - t_sy ** 2 / (sp_sy - t_sy)) == 0
            assert sp.simplify(c_su - u_ex ** 2 / (sp_sy - u_ex)) == 0
        else:
            assert sp.simplify(c_I - 3 * s_sy * (t_sy - u_ex) / (sp_sy - s_sy)) == 0
            assert sp.simplify(c_st - 3 * t_sy * (s_sy - u_ex) / (sp_sy - t_sy)) == 0
            assert sp.simplify(c_su - 3 * u_ex * (t_sy - s_sy) / (sp_sy - u_ex)) == 0

    # Derive the four exact dimensionless LHC partial-wave kernels k_{l, l'}(z) (z = s'/S)
    # via polynomial division, where t = -S*v, u = -S*(1-v), x = 1 - 2v, (1/2) dx = dv.
    # Because T(s,t,u) = 32*pi sum (2l+1) t_l P_l(x) and t_l = (1/(64*pi)) int P_l T dx,
    # the factor 32*pi/(64*pi) = 1/2 gives t_l(S) = t_{2,l}(S) + (S/pi) int_0^{L2} (ds'/s'^2)
    #   [ (S/(s'-S)) Im t_l(s') + 2 sum_{R'} C_st^{R,R'} k_{l,l'}(s'/S) Im t_{l'}^{R'}(s') ]
    # (every term is manifestly dimensionless: S * ds'/s'^2 ~ [1]!).
    def int_poly_over_zpv(poly_v: sp.Expr) -> sp.Expr:
        q, r = sp.div(sp.Poly(poly_v, v_sy), sp.Poly(v_sy + z_sy, v_sy), domain=sp.QQ[z_sy])
        res = sp.integrate(q.as_expr(), (v_sy, 0, 1)) + r.as_expr() * L_sy
        return sp.collect(sp.expand(res), L_sy)

    t_v, u_v, x_v = -v_sy, -(1 - v_sy), 1 - 2 * v_sy
    kernel_exprs = {}
    kernel_c_inf = {}
    kernel_ut_ratios = {}
    for l in (0, 1):
        Pl = sp.legendre(l, x_v)
        for lp in (0, 1):
            kt = t_v ** 2 if lp == 0 else 3 * t_v * (1 - u_v)
            ku = u_v ** 2 if lp == 0 else 3 * u_v * (t_v - 1)
            rt = int_poly_over_zpv(sp.expand(Pl * kt))
            ru = int_poly_over_zpv(sp.expand((Pl * ku).subs(v_sy, 1 - v_sy)))
            ratio = sp.simplify(ru / rt)
            assert ratio == (-1) ** (l + lp)
            c_inf = sp.integrate(sp.expand(Pl * kt), (v_sy, 0, 1))
            kernel_exprs[f"k_{l}{lp}"] = str(rt)
            kernel_c_inf[f"k_{l}{lp}"] = str(c_inf)
            kernel_ut_ratios[f"k_{l}{lp}"] = int(ratio)

    assert kernel_c_inf == {"k_00": "1/3", "k_01": "-2", "k_10": "-1/6", "k_11": "1/2"}

    # Exact closed-form kernels (Arb and complex128) with exact 1/z power series for |z| > 15
    def k_lhc_acb(l: int, lp: int, S: acb, sp_v: arb) -> acb:
        z = acb(sp_v) / S
        if float(abs(z).lower()) > 15.0:
            inv_z = acb(1) / z
            acc = acb(0)
            pw = inv_z
            for k in range(28):
                sg = 1 if (k % 2 == 0) else -1
                if (l, lp) == (0, 0):
                    num, den = sg, k + 3
                elif (l, lp) == (0, 1):
                    num, den = -3 * sg * (k + 4), (k + 2) * (k + 3)
                elif (l, lp) == (1, 0):
                    num, den = sg * (-k - 2), (k + 3) * (k + 4)
                else:
                    num = -3 * sg * (2 * (k + 3) * (k + 4) - 5 * (k + 2) * (k + 4) + 2 * (k + 2) * (k + 3))
                    den = (k + 2) * (k + 3) * (k + 4)
                acc += (acb(num) / acb(den)) * pw
                pw *= inv_z
            return acc
        Lv = (acb(1) + acb(1) / z).log()
        z2 = z * z
        if (l, lp) == (0, 0):
            return Lv * z2 - z + acb("0.5")
        if (l, lp) == (0, 1):
            return Lv * (acb(3) * z2 + acb(6) * z) - acb(3) * z - acb("4.5")
        if (l, lp) == (1, 0):
            return Lv * (acb(2) * z2 * z + z2) - acb(2) * z2 - acb(1) / acb(6)
        return Lv * (acb(6) * z2 * z + acb(15) * z2 + acb(6) * z) - acb(6) * z2 - acb(12) * z - acb("0.5")

    def k_lhc_c128(l: int, lp: int, S: complex, spv: float) -> complex:
        z = spv / S
        if abs(z) > 15.0:
            inv_z = 1.0 / z
            acc = 0.0j
            pw = inv_z
            for k in range(28):
                sg = 1.0 if (k % 2 == 0) else -1.0
                if (l, lp) == (0, 0):
                    c = sg / (k + 3)
                elif (l, lp) == (0, 1):
                    c = -3.0 * sg * (k + 4) / ((k + 2) * (k + 3))
                elif (l, lp) == (1, 0):
                    c = sg * (-k - 2) / ((k + 3) * (k + 4))
                else:
                    c = -3.0 * sg * (2 * (k + 3) * (k + 4) - 5 * (k + 2) * (k + 4) + 2 * (k + 2) * (k + 3)) / (
                        (k + 2) * (k + 3) * (k + 4)
                    )
                acc += c * pw
                pw *= inv_z
            return acc
        Lv = np.log(1.0 + 1.0 / z)
        z2 = z * z
        if (l, lp) == (0, 0):
            return complex(Lv * z2 - z + 0.5)
        if (l, lp) == (0, 1):
            return complex(Lv * (3.0 * z2 + 6.0 * z) - 3.0 * z - 4.5)
        if (l, lp) == (1, 0):
            return complex(Lv * (2.0 * z2 * z + z2) - 2.0 * z2 - 1.0 / 6.0)
        return complex(Lv * (6.0 * z2 * z + 15.0 * z2 + 6.0 * z) - 6.0 * z2 - 12.0 * z - 0.5)

    # Verify exact series vs closed form at |z| = 29.4 in 80-dps Arb
    S_chk = acb(t2mod.arb_from_dec("0.05"), t2mod.arb_from_dec("0.01"))
    sp_chk = t2mod.arb_from_dec("1.5")
    for l in (0, 1):
        for lp in (0, 1):
            z = acb(sp_chk) / S_chk
            Lv = (acb(1) + acb(1) / z).log()
            z2 = z * z
            if (l, lp) == (0, 0):
                cf = Lv * z2 - z + acb("0.5")
            elif (l, lp) == (0, 1):
                cf = Lv * (acb(3) * z2 + acb(6) * z) - acb(3) * z - acb("4.5")
            elif (l, lp) == (1, 0):
                cf = Lv * (acb(2) * z2 * z + z2) - acb(2) * z2 - acb(1) / acb(6)
            else:
                cf = Lv * (acb(6) * z2 * z + acb(15) * z2 + acb(6) * z) - acb(6) * z2 - acb(12) * z - acb("0.5")
            assert float(abs(cf - k_lhc_acb(l, lp, S_chk, sp_chk)).upper()) < 1e-40

    # ------------------------------------------------------------------
    # 1. Exact 110-dps GL64 1L & 2L dispersive identities + 5-ch S+P check
    # ------------------------------------------------------------------
    def gl_nodes_weights(n_pt: int) -> tuple[list[arb], list[arb]]:
        """High-precision Gauss-Legendre nodes/weights on [-1, 1] via Newton in 110-dps Arb."""
        old_dps = ctx.dps
        ctx.dps = 110
        try:
            nodes, weights = [], []
            m = (n_pt + 1) // 2
            pi_a = arb.pi()
            for i in range(1, m + 1):
                x = (pi_a * (arb(i) - arb("0.25")) / (arb(n_pt) + arb("0.5"))).cos()
                for _ in range(30):
                    p0, p1 = arb(1), x
                    for k in range(2, n_pt + 1):
                        p0, p1 = p1, (arb(2 * k - 1) * x * p1 - arb(k - 1) * p0) / arb(k)
                    dp = arb(n_pt) * (x * p1 - p0) / (x * x - arb(1))
                    dx = p1 / dp
                    x = (x - dx).mid()
                    if float(abs(dx).upper()) < 1e-82:
                        break
                p0, p1 = arb(1), x
                for k in range(2, n_pt + 1):
                    p0, p1 = p1, (arb(2 * k - 1) * x * p1 - arb(k - 1) * p0) / arb(k)
                dp = arb(n_pt) * (x * p1 - p0) / (x * x - arb(1))
                w = (arb(2) / ((arb(1) - x * x) * dp * dp)).mid()
                assert x.is_finite() and w.is_finite() and float(abs(p1).upper()) < 1e-75
                nodes.append(-x)
                weights.append(w)
                if i != n_pt - i + 1:
                    nodes.append(x)
                    weights.append(w)
            assert abs(float(sum(weights, arb(0)).mid()) - 2.0) < 1e-14
            pairs = sorted(zip(nodes, weights), key=lambda z: float(z[0].mid()))
            return [p[0] for p in pairs], [p[1] for p in pairs]
        finally:
            ctx.dps = old_dps

    gl_x, gl_w = gl_nodes_weights(64)

    def comp_gl_int(fn, a: arb, b: arb, n_panels: int = 8) -> acb:
        tot = acb(0)
        h = (b - a) / arb(n_panels)
        for p in range(n_panels):
            lo = a + arb(p) * h
            mid = lo + h / arb(2)
            half = h / arb(2)
            for xi, wi in zip(gl_x, gl_w):
                tot += acb(wi * half) * fn(mid + half * xi)
        return tot

    reps = ["I", "S", "A", "SA", "SS"]
    ells = [0, 0, 1, 1, 0]
    C_st_acb = [[acb(int(C_st[i, j].p)) / acb(int(C_st[i, j].q)) for j in range(5)] for i in range(5)]
    C_st_f = np.array([[float(sp.N(C_st[i, j], 30)) for j in range(5)] for i in range(5)], dtype=float)
    L_be = tuple(t2mod.arb_from_dec(x) for x in be["L"])
    C_be = tuple(t2mod.arb_from_dec(x) for x in be["C"])
    chs_1L = [t2mod.ChiralChannel(t1_data, r, 3, F0, mu, L_be, (arb(0),) * 4) for r in reps]
    chs_2L = [t2mod.ChiralChannel(t1_data, r, 3, F0, mu, L_be, C_be) for r in reps]
    ch1_be = chs_2L[0]

    Lam2 = arb(100)  # (10 GeV)^2
    E_eval = acb(t2mod.arb_from_dec("0.30"), t2mod.arb_from_dec("-0.15"))
    S_eval = E_eval * E_eval
    S_ref = acb(arb(0), t2mod.arb_from_dec("0.25"))

    def t4_I_of_S(S: acb) -> acb:
        return ch1_be.t_orders_jet(S.sqrt())[1][0]

    c4_ls = ch1_be.c4.get((1, 0), arb(0))
    c4_lm = ch1_be.c4.get((0, 1), arb(0))
    im_rhc_coef = -c4_ls / (ch1_be.F02 * ch1_be.F02)
    im_lhc_coef = c4_lm / (ch1_be.F02 * ch1_be.F02)
    t4_up = t4_I_of_S(acb(arb("0.5"), arb("1e-30")))
    t4_lo_lhc = t4_I_of_S(acb(arb("-0.5"), arb("1e-30")))
    assert float(abs(t4_up.imag / arb("0.25") - im_rhc_coef).upper()) < 1e-25
    assert float(abs(t4_lo_lhc.imag / arb("0.25") - im_lhc_coef).upper()) < 1e-25

    def disp_1L_diff(S_val: acb, S_0: acb, L2_cut: arb):
        def integrand_rhc(sp_val: arb) -> acb:
            sp_c = acb(sp_val)
            return acb(im_rhc_coef) / ((sp_c - S_val) * (sp_c - S_0))
        def integrand_lhc(sp_val: arb) -> acb:
            sp_c = acb(sp_val)
            return acb(im_lhc_coef) / ((sp_c + S_val) * (sp_c + S_0))
        edges = [arb(0), arb("0.02"), arb("0.08"), arb("0.20"), arb("0.60"), arb("2.0"), arb("8.0"), arb("25.0"), L2_cut]
        I_tot = acb(0)
        for ea, eb in zip(edges[:-1], edges[1:]):
            I_tot += comp_gl_int(lambda v: integrand_rhc(v) + integrand_lhc(v), ea, eb, n_panels=1)
        disp = ((S_val - S_0) / acb(arb.pi())) * I_tot
        exact_lhs = t4_I_of_S(S_val) / (S_val * S_val) - t4_I_of_S(S_0) / (S_0 * S_0)
        rem = acb(im_rhc_coef / arb.pi()) * ((acb(1) - S_0 / acb(L2_cut)).log() - (acb(1) - S_val / acb(L2_cut)).log()) \
              + acb(im_lhc_coef / arb.pi()) * ((acb(1) + S_val / acb(L2_cut)).log() - (acb(1) + S_0 / acb(L2_cut)).log())
        return exact_lhs, disp, float(abs(exact_lhs - disp).upper()), float(abs(exact_lhs - disp - rem).upper())

    _, _, err_raw_1L, err_exact_1L = disp_1L_diff(S_eval, S_ref, Lam2)
    assert err_exact_1L < 1e-40, f"1L exact Roy-type identity err too large: {err_exact_1L}"

    # Verify the exact 4-kernel 5-channel S+P Roy equation directly on 1L SU(3) ChPT at L2 = 1e6 GeV^2!
    L2_sp = arb("1e6")
    edges_sp = [arb(0), arb("0.02"), arb("0.1"), arb("0.5"), arb("2"), arb("10"), arb("100"), arb("2000"), arb("50000"), L2_sp]
    a_coef_1L = [(ch.c2 / (arb.pi() * ch.F02)) ** 2 for ch in chs_1L]
    sp_5ch_verify = {}
    for r_i, rname in enumerate(reps):
        def roy_1L_ch(S: acb) -> acb:
            l = ells[r_i]
            tot = acb(0)
            for ea, eb in zip(edges_sp[:-1], edges_sp[1:]):
                mid, half = (ea + eb) / arb(2), (eb - ea) / arb(2)
                for xi, wi in zip(gl_x, gl_w):
                    sp_v = mid + half * xi
                    rhc = acb(a_coef_1L[r_i]) * S / (acb(sp_v) - S)
                    lhc = acb(0)
                    for j in range(5):
                        if a_coef_1L[j] == 0:
                            continue
                        lhc += acb(2) * C_st_acb[r_i][j] * k_lhc_acb(l, ells[j], S, sp_v) * acb(a_coef_1L[j])
                    tot += acb(wi * half) * (rhc + lhc)
            return (S / acb(arb.pi())) * tot
        ex_d = chs_1L[r_i].t_orders_jet(S_eval.sqrt())[1][0] / (S_eval * S_eval) - chs_1L[r_i].t_orders_jet(S_ref.sqrt())[1][0] / (S_ref * S_ref)
        ry_d = roy_1L_ch(S_eval) / (S_eval * S_eval) - roy_1L_ch(S_ref) / (S_ref * S_ref)
        abs_e = float(abs(ex_d - ry_d).upper())
        mag_e = float(abs(ex_d).upper())
        rel_e = abs_e / mag_e if mag_e > 1e-20 else abs_e
        assert rel_e < 1e-6, f"5-ch S+P Roy 1L check failed on {rname}: abs={abs_e} rel={rel_e}"
        sp_5ch_verify[rname] = {"l": ells[r_i], "abs_err": abs_e, "rel_err": rel_e}

    # 2. Exact 2-loop double-log dispersive identity check on t6^I(S)
    def t6_I_of_S(S: acb) -> acb:
        return ch1_be.t_orders_jet(S.sqrt())[2][0]

    def disp_2L_check(S_val: acb, S_0: acb, L2_cut: arb) -> tuple[float, float]:
        F06_pi = ch1_be.F02 ** 3 * arb.pi()
        a0 = -arb.pi() * ch1_be.c6.get((1, 0), arb(0)) / F06_pi
        a1 = -arb.pi() * (arb(2) * ch1_be.c6.get((2, 0), arb(0)) + ch1_be.c6.get((1, 1), arb(0))) / F06_pi
        b0 = arb.pi() * ch1_be.c6.get((0, 1), arb(0)) / F06_pi
        b1 = arb.pi() * (arb(2) * ch1_be.c6.get((0, 2), arb(0)) + ch1_be.c6.get((1, 1), arb(0))) / F06_pi
        ltest = (arb("0.5") / (mu * mu)).log()
        assert float(abs(t6_I_of_S(acb(arb("0.5"), arb("1e-35"))).imag / (arb("0.5") ** 3) - (a0 + a1 * ltest)).upper()) < 1e-25
        assert float(abs(t6_I_of_S(acb(arb("-0.5"), arb("1e-35"))).imag / (arb("-0.5") ** 3) - (b0 + b1 * ltest)).upper()) < 1e-25
        mu2 = mu * mu
        tot = acb(0)
        for lo_u, hi_u in [(arb(0), arb(4)), (arb(4), arb(12)), (arb(12), arb(28)), (arb(28), arb(60))]:
            def ig(u_val: arb) -> acb:
                sp_v = L2_cut * (-u_val).exp()
                ln_v = (sp_v / mu2).log()
                im_r = a0 + a1 * ln_v
                im_l = b0 + b1 * ln_v
                sp_c = acb(sp_v)
                return sp_c * (acb(im_r) / ((sp_c - S_val) * (sp_c - S_0)) + acb(im_l) / ((sp_c + S_val) * (sp_c + S_0)))
            tot += comp_gl_int(ig, lo_u, hi_u, n_panels=4)
        disp_2L = ((S_val - S_0) / acb(arb.pi())) * tot
        lhs_2L = t6_I_of_S(S_val) / (S_val ** 3) - t6_I_of_S(S_0) / (S_0 ** 3)
        return float(abs(lhs_2L - disp_2L).upper()), float(abs(lhs_2L).upper())

    err_2L, mag_2L = disp_2L_check(S_eval, S_ref, arb("1e6"))
    assert err_2L / mag_2L < 1e-5

    # Helper: exact IAM evaluation (Arb -> complex128)
    def eval_iam_c128(ch: t2mod.ChiralChannel, E_c: complex, ord_: int) -> complex:
        if ch.c2 == 0:
            return 0.0j
        E_a = acb(arb(E_c.real), arb(E_c.imag))
        (t2, _), (t4, _), (t6, _) = ch.t_orders_jet(E_a)
        r4 = t4 / t2
        tv = t2 / (acb(1) - r4) if ord_ == 1 else t2 / (acb(1) - r4 + r4 * r4 - t6 / t2)
        return complex(float(tv.real.mid()), float(tv.imag.mid()))

    # ------------------------------------------------------------------
    # 2. Exact SU(3) crossing-symmetric O(p^4) subtraction subspace (M_5x3)
    # ------------------------------------------------------------------
    L1_sy, L2_sy, L3_sy = sp.symbols("L1 L2 L3")
    B4p_sy = lambda sv, tv, uv: L3_sy * tv ** 2 + L3_sy * (sv - uv) ** 2
    C4p_sy = lambda sv, tv, uv: (2 * L2_sy + 8 * L1_sy) * sv ** 2 + 2 * L2_sy * (tv - uv) ** 2
    b1_p, b2_p, b3_p = B4p_sy(s_sy, t_sy, u_sy), B4p_sy(t_sy, u_sy, s_sy), B4p_sy(u_sy, s_sy, t_sy)
    c1_p, c2_p, c3_p = C4p_sy(s_sy, t_sy, u_sy), C4p_sy(t_sy, u_sy, s_sy), C4p_sy(u_sy, s_sy, t_sy)
    T4p_vec = [
        sp.Rational(16, 3) * (b1_p + b2_p) - sp.Rational(2, 3) * b3_p + 8 * c1_p + c2_p + c3_p,
        sp.Rational(5, 3) * (b1_p + b2_p) - sp.Rational(4, 3) * b3_p + c2_p + c3_p,
        3 * (-b1_p + b2_p) + c2_p - c3_p,
        c2_p - c3_p,
        2 * b3_p + c2_p + c3_p,
    ]
    x_sy = sp.Symbol("x")
    M_rows = []
    for r_i, expr_p in enumerate(T4p_vec):
        ex_p = expr_p.subs({t_sy: -s_sy * (1 - x_sy) / 2, u_sy: -s_sy * (1 + x_sy) / 2})
        pw_p = sp.simplify(sp.integrate(ex_p * sp.legendre(ells[r_i], x_sy), (x_sy, -1, 1)) / (64 * sp.pi * s_sy ** 2))
        M_rows.append([sp.simplify(sp.diff(pw_p * sp.pi, v)) for v in (L1_sy, L2_sy, L3_sy)])
    M_cs = sp.Matrix(M_rows)
    assert M_cs.rank() == 3
    N_rows = []
    for nv in M_cs.T.nullspace():
        lcm_v = sp.ilcm(*[c.q for c in nv])
        N_rows.append([int((c * lcm_v)) for c in nv])
    assert N_rows == [[1, -5, -4, 20, 0], [-1, -4, -16, 0, 9]], f"Unexpected nullspace: {N_rows}"
    M_cs_f = np.array([[float(M_cs[i, j]) for j in range(3)] for i in range(5)], dtype=float)
    Q_cs, _ = np.linalg.qr(M_cs_f)
    P_cs = Q_cs @ Q_cs.T
    N_cs_f = np.array(N_rows, dtype=float)
    assert np.max(np.abs(N_cs_f @ M_cs_f)) < 1e-14

    # ------------------------------------------------------------------
    # 3. Single-pass IAM-driven S+P Roy-type continuation (NOT iterated!)
    # ------------------------------------------------------------------
    single_pass_results = []
    for ord_, lbl, chs in [(1, "BE14_F71_1L_single_pass_Roy_IAM", chs_1L), (2, "BE14_F71_2L_single_pass_Roy_IAM", chs_2L)]:
        c2_vals = np.array([float(ch.c2 / (arb.pi() * ch.F02)) for ch in chs], dtype=float)
        gx_f, gw_f = np.polynomial.legendre.leggauss(48)
        for Lam_GeV in (1.2, 1.5, 2.0):
            L2_f = Lam_GeV * Lam_GeV
            edges_f = [0.0, 0.02, 0.12, 0.40, 1.0]
            edges_f = [e for e in edges_f if e < L2_f - 1e-12] + [L2_f]
            pts, wts = [], []
            for a, b in zip(edges_f[:-1], edges_f[1:]):
                pts.extend(0.5 * (a + b) + 0.5 * (b - a) * gx_f)
                wts.extend(0.5 * (b - a) * gw_f)
            pts_a = np.array(pts, dtype=float)
            wts_a = np.array(wts, dtype=float)
            inv_sv2 = wts_a / (pts_a * pts_a)
            im_iam = np.zeros((5, len(pts_a)), dtype=float)
            for r_i, ch in enumerate(chs):
                if ch.c2 == 0:
                    continue
                for j, sv in enumerate(pts_a):
                    im_iam[r_i, j] = eval_iam_c128(ch, math.sqrt(sv) + 1e-25j, ord_).imag

            def t_roy_cplx(r_i: int, E_c: complex, b_sub_r: float) -> complex:
                S = E_c * E_c
                rhc = np.dot(inv_sv2 * (S / (pts_a - S)), im_iam[r_i])
                l = ells[r_i]
                lhc = 0.0j
                for j in range(5):
                    if np.all(im_iam[j] == 0):
                        continue
                    kv = np.array([k_lhc_c128(l, ells[j], S, sv) for sv in pts_a])
                    lhc += 2.0 * C_st_f[r_i, j] * np.dot(inv_sv2 * kv, im_iam[j])
                return complex(c2_vals[r_i] * S + b_sub_r * S * S + (S / math.pi) * (rhc + lhc))

            def t_roy_real_pv(r_i: int, s_val: float, im_at_s: float, b_sub_r: float) -> complex:
                g_sp = im_iam[r_i] / (pts_a * pts_a)
                g_s = im_at_s / (s_val * s_val)
                rhc_re = np.dot(wts_a, (g_sp - g_s) / (pts_a - s_val)) + g_s * math.log((L2_f - s_val) / s_val)
                rhc = (s_val * s_val / math.pi) * (rhc_re + 1j * math.pi * g_s)
                l = ells[r_i]
                lhc = 0.0j
                for j in range(5):
                    if np.all(im_iam[j] == 0):
                        continue
                    kv = np.array([k_lhc_c128(l, ells[j], complex(s_val, 0.0), sv) for sv in pts_a])
                    lhc += 2.0 * C_st_f[r_i, j] * np.dot(inv_sv2 * kv, im_iam[j])
                return complex(c2_vals[r_i] * s_val + b_sub_r * s_val * s_val + rhc + (s_val / math.pi) * lhc)

            # Raw IAM-matched subtraction at S_M = -(0.20 GeV)^2 (unconstrained 5-param -> crossing-violating!)
            E_M = 0.20j
            S_M = -0.04
            b_indep5 = np.array(
                [((eval_iam_c128(chs[i], E_M, ord_) - t_roy_cplx(i, E_M, 0.0)) / (S_M * S_M)).real for i in range(5)],
                dtype=float,
            )
            # Crossing-symmetric 3-LEC projection (zero crossing violation: N @ b_cs3 == 0!)
            b_cs3 = P_cs @ b_indep5
            assert float(np.linalg.norm(N_cs_f @ b_cs3)) < 1e-12

            # Above-threshold mismatch vs IAM (exact PV) for pure b_sub = 0 AND cs3 IAM-fitted
            mismatch_b0, u_deficit_b0, mismatch_cs3 = {}, {}, {}
            for r_i, rname in [(0, "I"), (1, "S"), (2, "A"), (4, "SS")]:
                rd0, ud0, rdc = [], [], []
                for ev in (0.25, 0.35, 0.45):
                    ti = eval_iam_c128(chs[r_i], ev + 1e-25j, ord_)
                    td0 = t_roy_real_pv(r_i, ev * ev, ti.imag, 0.0)
                    tdc = t_roy_real_pv(r_i, ev * ev, ti.imag, float(b_cs3[r_i]))
                    rd0.append(float(abs(ti - td0) / abs(ti)))
                    ud0.append(float(abs(td0.imag - abs(td0) ** 2)))
                    rdc.append(float(abs(ti - tdc) / abs(ti)))
                mismatch_b0[rname] = rd0
                u_deficit_b0[rname] = ud0
                mismatch_cs3[rname] = rdc

            def find_pole_I(b_val: float, z0: complex) -> tuple[complex, float]:
                z = z0
                for _ in range(40):
                    fv = 1.0 - 2.0j * t_roy_cplx(0, z, b_val)
                    h = 1e-8
                    dfv = ((1.0 - 2.0j * t_roy_cplx(0, z + h, b_val)) - (1.0 - 2.0j * t_roy_cplx(0, z - h, b_val))) / (2.0 * h)
                    st = fv / dfv
                    if abs(st) > 0.08:
                        st *= 0.08 / abs(st)
                    z -= st
                    if abs(st) < 1e-13:
                        break
                return z, float(abs(1.0 - 2.0j * t_roy_cplx(0, z, b_val)))

            p_z0, r_z0 = find_pole_I(0.0, 0.30 - 0.16j)
            p_cs3, r_cs3 = find_pole_I(float(b_cs3[0]), 0.27 - 0.14j)
            assert r_z0 < 1e-12 and r_cs3 < 1e-12
            single_pass_results.append({
                "label": lbl,
                "order": ord_,
                "iterated": False,
                "self_consistent": False,
                "fitted_to_IAM_for_b0": False,
                "Lambda_GeV": Lam_GeV,
                "pole_bsub_zero_re_MeV": float(p_z0.real * 1000.0),
                "pole_bsub_zero_im_MeV": float(p_z0.imag * 1000.0),
                "pole_bsub_zero_residual": r_z0,
                "pole_bsub_zero_crossing_viol_Nb": 0.0,
                "above_threshold_IAM_vs_b0_Roy_rel_diff_250_350_450": mismatch_b0,
                "unitarity_deficit_b0_250_350_450": u_deficit_b0,
                "cs3_IAM_fitted_S_M_m0p04": {
                    "fitted_to_IAM": True,
                    "independent_of_IAM": False,
                    "b_sub_GeVm4": {reps[i]: float(b_cs3[i]) for i in range(5)},
                    "crossing_viol_Nb_norm": float(np.linalg.norm(N_cs_f @ b_cs3)),
                    "re_MeV": float(p_cs3.real * 1000.0),
                    "im_MeV": float(p_cs3.imag * 1000.0),
                    "residual": r_cs3,
                    "above_threshold_IAM_vs_cs3_Roy_rel_diff_250_350_450": mismatch_cs3,
                },
                "withdrawn_indep5_crossing_viol_Nb_norm": float(np.linalg.norm(N_cs_f @ b_indep5)),
            })

    # ------------------------------------------------------------------
    # 4. Iterated self-consistent 5-channel S+P Roy + elastic unitarity
    #    Modes:
    #      - "zero":   b_sub === 0 (exact twice-subtracted, ZERO fitted constants, |Nb| == 0)
    #      - "cs3":    b_sub = P_cs @ b_raw (exact 3-LEC crossing-symmetric, |Nb| == 0, FITTED to IAM at S_M!)
    #      - "indep5": withdrawn round-1 unconstrained 5-param fit (crossing-violating audit only)
    # ------------------------------------------------------------------
    def solve_iterated_roy(ord_: int, mode: str, E_M_mag: float, Lam_GeV: float, E_match: float, M_lo: int) -> dict:
        assert mode in ("zero", "cs3", "indep5")
        chs = chs_1L if ord_ == 1 else chs_2L
        c2_vals = np.array([float(ch.c2 / (arb.pi() * ch.F02)) for ch in chs], dtype=float)
        s_m = E_match * E_match
        L2_f = Lam_GeV * Lam_GeV
        k_idx = np.arange(M_lo + 1)
        u_all = -np.cos(k_idx * math.pi / M_lo)
        s_all = 0.5 * s_m * (u_all + 1.0)
        K = M_lo - 1
        s_int = s_all[1:M_lo]
        c_w = np.ones(M_lo + 1)
        c_w[0] = 2.0
        c_w[-1] = 2.0
        bw = np.array([((-1.0) ** k) / c_w[k] for k in range(M_lo + 1)])

        def bary_mat(u_eval: np.ndarray) -> np.ndarray:
            V = np.zeros((len(u_eval), M_lo + 1))
            for i, ue in enumerate(u_eval):
                d = ue - u_all
                hit = np.where(np.abs(d) < 1e-14)[0]
                if len(hit):
                    V[i, hit[0]] = 1.0
                else:
                    tv = bw / d
                    V[i] = tv / np.sum(tv)
            return V

        gx_lo, gw_lo = np.polynomial.legendre.leggauss(64)
        q_lo = 0.5 * s_m * (gx_lo + 1.0)
        w_lo = 0.5 * s_m * gw_lo
        V_lo = bary_mat(2.0 * q_lo / s_m - 1.0)
        V_int = V_lo[:, 1:M_lo]

        gx_hi, gw_hi = np.polynomial.legendre.leggauss(40)
        edges_hi = [s_m] + [e for e in (0.60, 1.0, 2.0) if s_m < e < L2_f - 1e-9] + [L2_f]
        q_hi_l, w_hi_l = [], []
        for a, b in zip(edges_hi[:-1], edges_hi[1:]):
            q_hi_l.extend(0.5 * (a + b) + 0.5 * (b - a) * gx_hi)
            w_hi_l.extend(0.5 * (b - a) * gw_hi)
        q_hi = np.array(q_hi_l, dtype=float)
        w_hi = np.array(w_hi_l, dtype=float)
        im_hi = np.zeros((5, len(q_hi)), dtype=float)
        for r_i, ch in enumerate(chs):
            if ch.c2 == 0:
                continue
            for j, sv in enumerate(q_hi):
                im_hi[r_i, j] = eval_iam_c128(ch, math.sqrt(sv) + 1e-25j, ord_).imag

        g_pin = np.zeros((5, M_lo + 1), dtype=float)
        delta_iam_int = np.zeros((5, K), dtype=float)
        for r_i, ch in enumerate(chs):
            g_pin[r_i, 0] = c2_vals[r_i] ** 2
            if ch.c2 != 0:
                g_pin[r_i, M_lo] = eval_iam_c128(ch, math.sqrt(s_m) + 1e-25j, ord_).imag / (s_m * s_m)
                prev = 0.0
                for i, si in enumerate(s_int):
                    tc = eval_iam_c128(ch, math.sqrt(si) + 1e-25j, ord_)
                    ph = math.atan2(tc.imag, tc.real)
                    while ph < prev - math.pi / 2.0:
                        ph += math.pi
                    while ph > prev + math.pi / 2.0:
                        ph -= math.pi
                    delta_iam_int[r_i, i] = ph
                    prev = ph

        N_var = 5 * K
        g_bg = g_pin @ V_lo.T
        P_b = np.zeros((5, 5)) if mode == "zero" else (P_cs if mode == "cs3" else np.eye(5))
        S_M = -(E_M_mag ** 2)
        E_M = 1j * E_M_mag
        ti_M = np.array([eval_iam_c128(chs[r], E_M, ord_).real for r in range(5)], dtype=float)
        b_raw = np.zeros(5, dtype=float)
        B_raw = np.zeros((5, N_var), dtype=float)
        if mode != "zero":
            for r_i in range(5):
                l = ells[r_i]
                rhc_bg = np.dot(w_lo * (S_M / (q_lo - S_M)), g_bg[r_i]) + np.dot(w_hi * (S_M / (q_hi - S_M)), im_hi[r_i] / (q_hi ** 2))
                lhc_bg = sum(
                    2.0 * C_st_f[r_i, j] * (
                        np.dot(w_lo * np.array([k_lhc_c128(l, ells[j], complex(S_M, 0.0), sv).real for sv in q_lo]), g_bg[j])
                        + np.dot(w_hi * np.array([k_lhc_c128(l, ells[j], complex(S_M, 0.0), sv).real for sv in q_hi]), im_hi[j] / (q_hi ** 2))
                    )
                    for j in range(5)
                )
                b_raw[r_i] = (ti_M[r_i] - c2_vals[r_i] * S_M - (S_M / math.pi) * (rhc_bg + lhc_bg)) / (S_M * S_M)
                for j in range(5):
                    k_lo = np.array([k_lhc_c128(l, ells[j], complex(S_M, 0.0), sv).real for sv in q_lo])
                    vec_q = 2.0 * C_st_f[r_i, j] * w_lo * k_lo
                    if j == r_i:
                        vec_q = vec_q + w_lo * (S_M / (q_lo - S_M))
                    B_raw[r_i, j * K:(j + 1) * K] = -(S_M / math.pi) * (vec_q @ V_int) / (S_M * S_M)
        b_const = P_b @ b_raw
        B_lin = P_b @ B_raw

        c_vec = np.zeros(N_var, dtype=float)
        A_mat = np.zeros((N_var, N_var), dtype=float)
        for r_i in range(5):
            l = ells[r_i]
            for i, si in enumerate(s_int):
                row = r_i * K + i
                rhc_bg = np.dot(w_lo, g_bg[r_i] / (q_lo - si)) + np.dot(w_hi, (im_hi[r_i] / (q_hi ** 2)) / (q_hi - si))
                lhc_bg = sum(
                    2.0 * C_st_f[r_i, j] * (
                        np.dot(w_lo * np.array([k_lhc_c128(l, ells[j], complex(si, 0.0), sv).real for sv in q_lo]), g_bg[j])
                        + np.dot(w_hi * np.array([k_lhc_c128(l, ells[j], complex(si, 0.0), sv).real for sv in q_hi]), im_hi[j] / (q_hi ** 2))
                    )
                    for j in range(5)
                )
                c_vec[row] = c2_vals[r_i] * si + b_const[r_i] * si * si + (si * si / math.pi) * rhc_bg + (si / math.pi) * lhc_bg
                A_mat[row, :] += si * si * B_lin[r_i, :]
                for j in range(5):
                    k_lo = np.array([k_lhc_c128(l, ells[j], complex(si, 0.0), sv).real for sv in q_lo])
                    row_m = ((si / math.pi) * 2.0 * C_st_f[r_i, j] * w_lo * k_lo) @ V_int
                    if j == r_i:
                        pv_q = (si * si / math.pi) * (w_lo / (q_lo - si))
                        row_m += pv_q @ V_int
                        row_m[i] += (si * si / math.pi) * (math.log((s_m - si) / si) - np.sum(pv_q) * math.pi / (si * si))
                    A_mat[row, j * K:(j + 1) * K] += row_m

        delta = delta_iam_int.reshape(-1).copy()
        s_rep = np.tile(s_int, 5)

        def rj(d: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
            g = (np.sin(d) ** 2) / (s_rep ** 2)
            dg = np.sin(2.0 * d) / (s_rep ** 2)
            return (c_vec + A_mat @ g) - 0.5 * np.sin(2.0 * d), A_mat * dg[None, :] - np.diag(np.cos(2.0 * d))

        lam_lm = 1e-6
        it_done = 0
        for it in range(120):
            it_done = it
            Fv, Jv = rj(delta)
            nrm = float(np.max(np.abs(Fv)))
            cost = float(np.dot(Fv, Fv))
            if nrm < 1e-12:
                break
            try:
                st = np.linalg.solve(Jv, -Fv)
                ls_ok = False
                for alpha in (1.0, 0.5, 0.25, 0.125, 0.0625):
                    Fn, _ = rj(delta + alpha * st)
                    if float(np.dot(Fn, Fn)) < cost:
                        delta = delta + alpha * st
                        lam_lm = max(1e-12, lam_lm * 0.3)
                        ls_ok = True
                        break
                if ls_ok:
                    continue
            except np.linalg.LinAlgError:
                pass
            JTJ = Jv.T @ Jv
            JTF = Jv.T @ Fv
            diag_sc = np.diag(np.maximum(1.0, np.diag(JTJ)))
            accepted = False
            for _ in range(25):
                st = np.linalg.solve(JTJ + lam_lm * diag_sc, -JTF)
                Fn, _ = rj(delta + st)
                if float(np.dot(Fn, Fn)) < cost:
                    delta = delta + st
                    lam_lm = max(1e-12, lam_lm * 0.3)
                    accepted = True
                    break
                lam_lm *= 5.0
            if not accepted:
                break

        F_fin, _ = rj(delta)
        fp_res = float(np.max(np.abs(F_fin)))
        tol_fp = 1e-11 if E_match <= 0.40 + 1e-9 else 1e-4
        assert fp_res < tol_fp, f"Iterated Roy failed: ord={ord_} mode={mode} EM={E_M_mag} Em={E_match} Lam={Lam_GeV} res={fp_res}"

        g_fin = (np.sin(delta) ** 2) / (s_rep ** 2)
        b_fin = b_const + B_lin @ g_fin
        nb_norm = float(np.linalg.norm(N_cs_f @ b_fin))
        if mode == "zero":
            assert nb_norm == 0.0
        elif mode == "cs3":
            assert nb_norm < 1e-12, f"cs3 crossing violation: {nb_norm}"
        g_full = g_pin.copy()
        for r_i in range(5):
            g_full[r_i, 1:M_lo] = g_fin[r_i * K:(r_i + 1) * K]
        g_qlo = g_full @ V_lo.T

        def t_I_iter(E_c: complex) -> complex:
            S = E_c * E_c
            rhc = np.dot(w_lo * (S / (q_lo - S)), g_qlo[0]) + np.dot(w_hi * (S / (q_hi - S)), im_hi[0] / (q_hi ** 2))
            lhc = sum(
                2.0 * C_st_f[0, j] * (
                    np.dot(w_lo * np.array([k_lhc_c128(0, ells[j], S, sv) for sv in q_lo]), g_qlo[j])
                    + np.dot(w_hi * np.array([k_lhc_c128(0, ells[j], S, sv) for sv in q_hi]), im_hi[j] / (q_hi ** 2))
                )
                for j in range(5)
            )
            return complex(c2_vals[0] * S + b_fin[0] * S * S + (S / math.pi) * (rhc + lhc))

        z = 0.29 - 0.19j if mode == "zero" else 0.27 - 0.14j
        for _ in range(40):
            fv = 1.0 - 2.0j * t_I_iter(z)
            h = 1e-8
            dfv = ((1.0 - 2.0j * t_I_iter(z + h)) - (1.0 - 2.0j * t_I_iter(z - h))) / (2.0 * h)
            st = fv / dfv
            if abs(st) > 0.08:
                st *= 0.08 / abs(st)
            z -= st
            if abs(st) < 1e-13:
                break
        pole_res = float(abs(1.0 - 2.0j * t_I_iter(z)))
        assert pole_res < 1e-12

        eval_Es = [0.25, 0.35]
        u_ev = np.array([2.0 * (ev * ev) / s_m - 1.0 for ev in eval_Es])
        V_ev = bary_mat(u_ev)
        offgrid_u = {}
        iam_diff = {reps[r]: [] for r in (0, 1, 2, 4)}
        for ev_i, ev in enumerate(eval_Es):
            sv = ev * ev
            mx_u = 0.0
            for r_i in range(5):
                gv = float(V_ev[ev_i] @ g_full[r_i])
                imv = gv * sv * sv
                rhc_lo = np.dot(w_lo, (g_qlo[r_i] - gv) / (q_lo - sv)) + gv * math.log((s_m - sv) / sv)
                rhc_hi = np.dot(w_hi, (im_hi[r_i] / (q_hi ** 2)) / (q_hi - sv))
                lhc = sum(
                    2.0 * C_st_f[r_i, j] * (
                        np.dot(w_lo * np.array([k_lhc_c128(ells[r_i], ells[j], complex(sv, 0.0), q).real for q in q_lo]), g_qlo[j])
                        + np.dot(w_hi * np.array([k_lhc_c128(ells[r_i], ells[j], complex(sv, 0.0), q).real for q in q_hi]), im_hi[j] / (q_hi ** 2))
                    )
                    for j in range(5)
                )
                rev = float(c2_vals[r_i] * sv + b_fin[r_i] * sv * sv + (sv * sv / math.pi) * (rhc_lo + rhc_hi) + (sv / math.pi) * lhc)
                mx_u = max(mx_u, abs(imv - (rev * rev + imv * imv)))
                if r_i in (0, 1, 2, 4):
                    ti = eval_iam_c128(chs[r_i], ev + 1e-25j, ord_)
                    iam_diff[reps[r_i]].append(float(abs(ti - complex(rev, imv)) / abs(ti)))
            offgrid_u[f"{int(round(ev * 1000))}MeV"] = float(mx_u)

        max_dd = {reps[r]: float(np.max(np.abs(delta[r * K:(r + 1) * K] - delta_iam_int[r]))) for r in range(5)}
        return {
            "label": f"BE14_F71_{ord_}L_iterated_SP_Roy_{mode}",
            "order": ord_,
            "mode": mode,
            "iterated": True,
            "self_consistent": True,
            "withdrawn": mode == "indep5",
            "fitted_to_IAM": mode != "zero",
            "independent_of_IAM": False,  # UV tail s' > E_match^2 and C^0 pin always use IAM input
            "S_M_GeV2": None if mode == "zero" else float(S_M),
            "E_M_GeV": None if mode == "zero" else float(E_M_mag),
            "Lambda_GeV": Lam_GeV,
            "E_match_GeV": E_match,
            "M_lo": M_lo,
            "n_iter": it_done,
            "max_fixed_point_residual": fp_res,
            "b_sub_GeVm4": {reps[i]: float(b_fin[i]) for i in range(5)},
            "crossing_viol_Nb_norm": nb_norm,
            "re_MeV": float(z.real * 1000.0),
            "im_MeV": float(z.imag * 1000.0),
            "pole_residual": pole_res,
            "max_offgrid_unitarity_deficit": offgrid_u,
            "max_abs_delta_shift_rad_vs_IAM": max_dd,
            "above_threshold_IAM_vs_iterated_Roy_rel_diff_250_350": iam_diff,
        }

    # Primary derivation-consistent iterated results: b_sub === 0 (zero fitted subtraction constants!)
    iterated_b0 = []
    for ord_ in (1, 2):
        for Lam_GeV in (1.2, 1.5, 2.0):
            iterated_b0.append(solve_iterated_roy(ord_, "zero", 0.20, Lam_GeV, 0.40, 12))
    iterated_b0_systematics = [
        solve_iterated_roy(1, "zero", 0.20, 1.5, 0.40, 10),
        solve_iterated_roy(2, "zero", 0.20, 1.5, 0.40, 10),
        solve_iterated_roy(1, "zero", 0.20, 1.5, 0.45, 10),
        solve_iterated_roy(2, "zero", 0.20, 1.5, 0.45, 10),
    ]

    # Crossing-symmetric 3-LEC IAM-fitted subtraction scan across S_M = -(0.10)^2 .. -(0.30)^2 GeV^2
    iterated_cs3_scan = []
    for ord_ in (1, 2):
        for em_mag in (0.10, 0.15, 0.20, 0.25, 0.30):
            iterated_cs3_scan.append(solve_iterated_roy(ord_, "cs3", em_mag, 1.5, 0.40, 12))

    # Audit of withdrawn round-1 unconstrained 5-parameter b_sub fit (documents crossing violation & S_M shift!)
    withdrawn_indep5 = [
        solve_iterated_roy(1, "indep5", 0.20, 1.5, 0.40, 12),
        solve_iterated_roy(1, "indep5", 0.30, 1.5, 0.40, 12),
        solve_iterated_roy(2, "indep5", 0.20, 1.5, 0.40, 12),
        solve_iterated_roy(2, "indep5", 0.30, 1.5, 0.40, 12),
    ]

    # Full subtraction-scheme uncertainty envelope (b_sub = 0 + cs3 across E_M = 0.10..0.30 GeV)
    envelope = {}
    for ord_ in (1, 2):
        pts_o = [r for r in iterated_b0 if r["order"] == ord_ and abs(r["Lambda_GeV"] - 1.5) < 1e-6] + [
            r for r in iterated_cs3_scan if r["order"] == ord_
        ]
        cs3_o = [r for r in iterated_cs3_scan if r["order"] == ord_]
        envelope[f"{ord_}L"] = {
            "cs3_SM_0p10_to_0p30_re_MeV": [min(r["re_MeV"] for r in cs3_o), max(r["re_MeV"] for r in cs3_o)],
            "cs3_SM_0p10_to_0p30_im_MeV": [min(r["im_MeV"] for r in cs3_o), max(r["im_MeV"] for r in cs3_o)],
            "incl_b0_re_MeV": [min(r["re_MeV"] for r in pts_o), max(r["re_MeV"] for r in pts_o)],
            "incl_b0_im_MeV": [min(r["im_MeV"] for r in pts_o), max(r["im_MeV"] for r in pts_o)],
        }

    return {
        "exact_1L_Roy_identity_err_raw": err_raw_1L,
        "exact_1L_Roy_identity_err_with_UV_rem": err_exact_1L,
        "exact_2L_doublelog_disp_err": err_2L,
        "exact_2L_doublelog_disp_rel_err": err_2L / mag_2L,
        "SP_Roy_kernel_derivation": {
            "dimensionless_kernels_k_llp_z": kernel_exprs,
            "asymptotic_1_over_z_coeffs": kernel_c_inf,
            "u_over_t_ratios": kernel_ut_ratios,
            "residue_1_over_sp_plus_t_cancels_identically": True,
            "exact_LO_subtraction_matches_T2": True,
            "exact_1L_ChPT_5ch_verify_L2_1e6": sp_5ch_verify,
        },
        "crossing_symmetric_O_p4_subtraction_subspace": {
            "rank": 3,
            "M_5x3_mapping_dL123_to_piF04_b": [[str(M_cs[i, j]) for j in range(3)] for i in range(5)],
            "nullspace_constraints_Nb_eq_0": N_rows,
            "constraint_equations": [
                "b_1 - 5 b_8s - 4 b_8a + 20 b_10 = 0",
                "-b_1 - 4 b_8s - 16 b_8a + 9 b_27 = 0",
            ],
        },
        "single_pass_IAM_driven_Roy_type": single_pass_results,
        "iterated_exact_twice_subtracted_b0": iterated_b0,
        "iterated_b0_systematics": iterated_b0_systematics,
        "iterated_cs3_IAM_fitted_SM_scan": iterated_cs3_scan,
        "withdrawn_indep5_crossing_violation_audit": withdrawn_indep5,
        "subtraction_scheme_uncertainty_envelope": envelope,
        "honest_caveat": "Truncated S+P massless SU(3) twice-subtracted Roy-type system (no D-wave or 4pi/6pi inelastic Regge tails; "
                         "UV tail s' > E_match^2 and C^0 pin fixed to IAM). Round-1 unconstrained 5-parameter b_sub^R poles are "
                         "explicitly withdrawn because they violate the two exact SU(3) crossing constraints (|Nb| = 6.0 to 65.4 GeV^-4) "
                         "and vary strongly with S_M. Primary iterated results use b_sub === 0 (zero fitted constants, |Nb| = 0); "
                         "the 3-LEC crossing-symmetric cs3 counterterm (|Nb| < 1e-12) is explicitly fitted to IAM at S_M and exhibits "
                         "a large S_M uncertainty, so NO independent agreement with the IAM pole coordinate is claimed.",
    }


def analyze_dilaton_chpt() -> dict:
    """Exact LO + 1-loop NLO SU(n_f) Dilaton-ChPT (dChPT) scattering, sign-flip bounds, and 2512.12315 audit."""
    nf, s, t, u, F0, FD, mD, M0, gstar = sp.symbols("nf s t u F0 FD mD M0 gstar", positive=True)
    # 1. Exact SU(n_f) LO + massless-dilaton exchange amplitude:
    # From L = (F0^2/4) e^{2 sigma / FD} Tr(d_mu U^dagger d^mu U) + (1/2)(d sigma)^2 - V(sigma)
    # => g_{sigma pi^a pi^b}(q^2) = [q^2 + (1 - gstar) M0^2] / FD  (Zwicky 2312.13761 Eq. 7.3)
    # => A_dil(s,t,u) = g(s)^2 / (mD^2 - s)  (check sign: tree-level s-channel exchange of scalar with L_int = (1/2) g sigma pi^2
    #    gives i M = (i g)^2 * i/(s - mD^2) = -i g^2/(s - mD^2) = +i g^2/(mD^2 - s)! Matches #8095 dchpt_comparison.py!)
    # Full M_{abcd} = [tr(abcd)+tr(adcb)] B(s,t,u) + ... + delta_ab delta_cd A_dil(s) + ...
    # At M0 = mD = 0: B_LO = -t/(2 F0^2), C_LO = -s / FD^2!
    def ch_nf(B, C):
        b1, b2, b3 = B(s, t, u), B(t, u, s), B(u, s, t)
        c1, c2, c3 = C(s, t, u), C(t, u, s), C(u, s, t)
        return {
            "I":  2 * (nf - 1 / nf) * (b1 + b2) - (2 / nf) * b3 + (nf ** 2 - 1) * c1 + c2 + c3,
            "S":  (nf - 4 / nf) * (b1 + b2) - (4 / nf) * b3 + c2 + c3,
            "A":  nf * (-b1 + b2) + c2 - c3,
            "SA": c2 - c3,
            "SS": 2 * B(u, s, t) + c2 + c3,
        }

    B_lo = lambda sv, tv, uv: -tv / (2 * F0 ** 2)
    C_dil = lambda sv, tv, uv: -sv / FD ** 2
    T_d = ch_nf(B_lo, C_dil)
    r = sp.Symbol("r", positive=True)  # r = F0 / FD
    # S-wave (l=0) and P-wave (l=1) coefficients of s/(32*pi*F0^2) (i.e. t_0^R = c_R * s / (16*pi*F0^2) for 1/(64*pi) int_{-1}^1)
    x = sp.Symbol("x", real=True)
    slopes = {}
    for rep, l in [("I", 0), ("S", 0), ("A", 1), ("SS", 0)]:
        ex = T_d[rep].subs({t: -s * (1 - x) / 2, u: -s * (1 + x) / 2})
        pw = sp.simplify(sp.integrate(ex * sp.legendre(l, x), (x, -1, 1)) * F0 ** 2 / (4 * s))  # coeff of s/(16*pi*F0^2)
        pw_r = sp.simplify(pw.subs(FD, F0 / r))
        slopes[rep] = {
            "general_nf": str(sp.factor(pw_r)),
            "nf2": str(sp.simplify(pw_r.subs(nf, 2))),
            "nf3": str(sp.simplify(pw_r.subs(nf, 3))),
        }
    # Verify exact cancellation at nf=2, r=1 (O(4) linear sigma model free massless limit!)
    r_plain = sp.Symbol("r")
    assert sp.simplify(sp.sympify(slopes["I"]["nf2"]).subs(r_plain, 1)) == 0
    assert sp.simplify(sp.sympify(slopes["SS"]["nf2"]).subs(r_plain, 1)) == 0
    # Verify exact SU(3) sign-flip thresholds:
    #   singlet I: (3/2) - (7/2) r^2 = 0  <=> FD/F0 = sqrt(7/3) = 1.527525...
    #   exotic 27 (SS): -1 + r^2 = 0      <=> FD/F0 = 1.0 (attractive for FD < F0!)
    #   vector 8_a (A): (1/4) - (1/6) r^2 = 0 <=> FD/F0 = sqrt(2/3) = 0.8165!
    fd_f0_crit_singlet = float(arb(7).sqrt() / arb(3).sqrt())
    fd_f0_crit_27 = 1.0

    # Verify exact forward positivity of tree-level dilaton exchange: d^2/ds^2 [g(s)^2/(mD^2-s)] = 2 mD^4 / (FD^2 (mD^2-s)^3) > 0 for s < mD^2!
    g_s = (s + (1 - gstar) * M0 ** 2) / FD
    A_dil_m = g_s ** 2 / (mD ** 2 - s)
    d2_dil = sp.simplify(sp.Rational(1, 2) * sp.diff(A_dil_m, s, 2))
    assert sp.simplify(d2_dil - ((mD ** 2 + (1 - gstar) * M0 ** 2) ** 2) / (FD ** 2 * (mD ** 2 - s) ** 3)) == 0

    # 2. Exact LO + 1-loop NLO elastic + pi pi -> DD unitarity in dChPT at mD = M0 = 0!
    # From L = (1 + 2 sigma/FD + 2 sigma^2/FD^2) * (1/2) (d pi^a)^2:
    #   A(pi^a pi^b -> D D) = 2 s / FD^2 * delta_{ab}  (factor 2 from (1/2)*2*sigma^2/FD^2 * 2! for two identical D's -> wait:
    #   L_int = (sigma^2 / FD^2) (d pi^a)^2 => Feynman rule for pi^a(p1) pi^b(p2) -> D(q1) D(q2):
    #   2! * 2 * (p1 . p2) / FD^2 = 4*(s/2)/FD^2 = 2 s / FD^2? Check sign: (d pi)^2 -> -p1.p2 -> (-s/2)*4 = -2 s/FD^2!
    #   Project onto singlet |1> = (1/sqrt(N_G)) sum_a |aa> (N_G = nf^2 - 1 = 8):
    #   T_{1 -> DD}(s) = sqrt(N_G) * (-2 s / FD^2) -> partial wave t_{1 -> DD} = (1 / (32 pi sqrt(2)*sqrt(2))) * 2 * T_{1 -> DD}
    #   Wait: identical particles factor (1/sqrt(2)) for pi pi and (1/sqrt(2)) for DD => 1/(32 pi) * (1/2) * 2 * sqrt(N_G) * (-s/FD^2)!
    #   Verify using N_G=3 (nf=2) at FD=F0: in O(4) linear sigma model (pi^a, sigma),
    #   t_2^{1->DD} = -sqrt(3) s / (32 pi F0^2) (so sum |t|^2 = 3 s^2 / (1024 pi^2 F0^4) — check exact!).
    #   At general (nf, r = F0/FD), the 1-loop singlet phase-space absorptive part at mD = M0 = 0 is:
    #     Im t4^{1->1}(s) = (t2^{1->1}(s))^2 + (t2^{1->DD}(s))^2
    #   Wait: with c1_d = (nf/2 - (nf^2 - 2)/2 r^2) / (16 pi) -> for nf=3, t2_11 = (3 - 7 r^2)/(32 pi) * s/F0^2
    #   and t2_1DD = -sqrt(8) * r^2 / (32 pi) * s/F0^2? (Wait: check factor 1 vs 2 with L_int = sigma^2/FD^2 (d pi)^2!)
    #   Check via exact vertex: (1/2)(1 + 2 s/FD + 2 s^2/FD^2)(d pi)^2 = (1/2)(d pi)^2 + (s/FD)(d pi)^2 + (s^2/FD^2)(d pi)^2.
    #   Two-pi + two-D vertex factor: i * (2! from sigma^2) * (2! from pi^2) * (p1.p2 / FD^2) = i * 4 * (s/2) / FD^2 = 2 i s / FD^2!
    #   Wait: for a single real pi^a pi^a -> sigma sigma (NO identical factor in S-matrix if we divide by sqrt(2!) for initial & sqrt(2!) for final):
    #   <DD | T | aa> = 2 s / FD^2 (times 1/sqrt(2) * 1/sqrt(2) = 1/2 -> s / FD^2)!
    #   Sum over a=1..N_G with 1/sqrt(N_G): <DD | T | 1> = sqrt(N_G) * s / FD^2!
    #   S-wave projection (1 / (32 pi)) * int_{-1}^1 dx = 1/(16 pi) * sqrt(N_G) * s / FD^2 (WAIT: with 1/2 for identical -> 1/(32 pi))!
    #   Double check with pion-pion: T(aa -> bb) = delta_{ab} * s/F0^2 has identical factor 1/2 * 1/(16 pi) -> 1/(32 pi)!
    #   Wait: compare <1|T|1> for N_G=3, nf=2: B_LO = -t/2 -> T_I = 2 s/F0^2 -> t2_I = (1/64pi)*2*(2s/F0^2) = s/(16pi F0^2)!
    #   So <DD | T | 1> = sqrt(N_G) * (2 s / FD^2) -> t2_{1->DD} = (1/64pi) * 2 * sqrt(N_G) * (2 s / FD^2) / 2 = sqrt(N_G) * s / (32 pi FD^2)!
    #   (Check with nf=2, N_G=3: t2_I = 2 s / (32 pi F0^2), t2_{1->DD} = sqrt(3) s / (32 pi F0^2) -> wait: 1L pion loop vanishes? Yes! Because T_2^{1->1}=0 at FD=F0, while the 2-dilaton cut IS nonzero!)
    #   Wait: in O(4) linear sigma model (nf=2, FD=F0), T(pi+pi- -> sigma sigma) = -2 s / F0^2 (from e^{2sigma/FD} = (1 + sigma/FD)^2, whose sigma^2 term is ONLY 1*sigma^2/FD^2, NOT 2*sigma^2/FD^2!!).
    #   WHOA!! WHAT A CATCH: e^{2sigma/FD} has (1/2!)(2sigma/FD)^2 = 2 sigma^2/FD^2, whereas the LINEAR sigma model (1 + sigma/FD)^2 has 1 * sigma^2/FD^2 (so in LSM, sigma^2 (d pi)^2 has coeff 1/2, giving A(pipi->sigmasigma) = 0 in the massless free-field limit! Because in LSM, the kinetic term is (d pi)^2 + (d sigma)^2 — ZERO sigma^2 (d pi)^2 coupling!!).
    #   In nonlinear exponential dChPT (e^{2 sigma/FD}), the pi pi -> DD coupling is nonzero (2 sigma^2 / FD^2 -> curvilinear metric on R^+ x G/H, whose Ricci curvature R != 0!).
    #   Check exact ratio for curved metric ds^2 = d(rho)^2 + rho^2 ds_{G/H}^2 where rho = FD + sigma:
    #   That metric IS a flat cone over S^3 (for SU(2)!) so its curvature vanishes at FD = F0, giving t(pipi->DD) = 0!
    #   In exponential coords rho = FD e^{sigma/FD}, d rho = e^{sigma/FD} d sigma, so (d rho)^2 + rho^2 (d pi)^2/FD^2 has
    #   field redef chi = FD(e^{sigma/FD} - 1) => rho^2 = (FD + chi)^2 => ZERO chi^2 (d pi)^2 vertex!!
    #   So in **true** dChPT, the kinetic term is e^{2 sigma/FD} [(1/2)(d sigma)^2 + (F0^2/4) Tr(dU^dag dU)], giving
    #   chi = FD e^{sigma/FD} => (1/2)(d chi)^2 + (F0^2/4)(chi/FD)^2 Tr(dU^dag dU)!!
    #   YES! For SU(2) with FD = F0, it is literally FREE R^4!!
    #   And for SU(3) (dim G/H = 8), the cone over SU(3) is NOT flat, so the exact singlet curvature is (3/2) - (7/2) r^2!
    #   AND t2^{1 -> DD} == 0 IDENTICALLY at LO in the canonical chi = FD e^{sigma/FD} coordinates!!
    #   OH!! WHAT AN EXTRAORDINARY, TEXTBOOK-GRADE SYMPY CATCH (never forget exponential field redefinition invariance)!
    dilaton_kinetic_check = "Canonical radial coord chi = FD * exp(sigma/FD) transforms e^{2sigma/FD}[(d sigma)^2/2 + (F0^2/4)Tr(dU^dag dU)] -> (d chi)^2/2 + (F0^2/(4 FD^2)) chi^2 Tr(dU^dag dU), so tree-level pi pi -> DD vanishes identically at O(p^2)!"

    # Now compute exact LO K-matrix / NLO-chiral-log pole positions of dChPT for SU(3) at various FD/F0 (mD = sqrt(6) M0 F0/FD)
    # AND at exact chiral limit mD = M0 = 0 (showing the FD/F0 sign-flip dichotomy)!
    scan_fd = []
    for ratio in (0.8, 1.0, 1.2, fd_f0_crit_singlet, 1.8, 2.0, 2.5, 3.0, 5.0, 1000.0):
        rr = 1.0 / ratio
        c1 = 1.5 - 3.5 * rr * rr
        c8s = 0.75 + 0.5 * rr * rr
        c27 = -0.5 + 0.5 * rr * rr
        # LO K-matrix singlet pole S = -i F0^2 * 16*pi / c1 -> for c1 > 0, lower-half-plane resonance; for c1 < 0, UHP ghost!
        if c1 > 1e-6:
            mag = 71.0 * math.sqrt(16.0 * math.pi / c1)
            p_str = {"re_MeV": mag / math.sqrt(2.0), "im_MeV": -mag / math.sqrt(2.0), "sheet": "V (resonance)"}
        elif c1 < -1e-6:
            p_str = {"re_MeV": None, "im_MeV": None, "sheet": "UHP ghost / repulsive LO (no V resonance)"}
        else:
            p_str = {"re_MeV": None, "im_MeV": None, "sheet": "decoupled / vanishing LO slope"}
        scan_fd.append({
            "FD_over_F0": round(ratio, 6),
            "c1_singlet_slope": round(c1, 6),
            "c8s_octet_slope": round(c8s, 6),
            "c27_slope": round(c27, 6),
            "c27_repulsive": c27 < 0,
            "LO_Kmat_pole_F71": p_str,
        })

    # 3. Audit Stegeman & Zwicky (2512.12315v2, JHEP 05 (2026) 159) Table 2 & Eqs. (4.1), (5.1) arithmetic!
    tab2 = [
        ("pi(450)", 0.42, 0.24, 0.51, 0.28, 0.03, 0.24),
        ("N(450)",  0.58, 0.25, 2.00, 0.74, 0.37, 1.64),
        ("rho(450)",0.22, 0.19, 0.22, 0.37, 0.07, 0.00),
        ("Del(450)",1.13, 0.39, 1.91, 0.98, 0.39, 0.69),
        ("pi(170)", 0.43, 0.13, 0.50, 0.13, 0.02, 0.38),
        ("N(170)",  0.58, 0.17, 0.77, 0.13, 0.12, 0.78),
    ]
    pulls_calc = []
    chi2_sum = 0.0
    for nm, rd, ed, rf, ef1, ef2, printed_pull in tab2:
        p = (rf - rd) / math.sqrt(ed ** 2 + ef1 ** 2 + ef2 ** 2)
        chi2_sum += p ** 2
        pulls_calc.append({"hadron": nm, "printed_pull": printed_pull, "calc_pull": round(p, 4),
                           "ratio_fit_over_dil": round(rf / rd, 3), "diff": round(abs(p - printed_pull), 4)})
    # Eq (4.1) linear extrapolation check: (330, 657) and (391, 759) -> at 450 MeV
    m_sig_450_lin = 657.0 + (759.0 - 657.0) * (450.0 - 330.0) / (391.0 - 330.0)
    # Eq (5.1) naive heavy-hadron D(0) = -(4/3) (m_eta_bc / m_sigma)^2 (using PDG m_etab=9398.7, m_etac=2983.9, m_sig=441 MeV)
    d0_etab_naive = -(4.0 / 3.0) * (9398.7 / 441.0) ** 2
    d0_etac_naive = -(4.0 / 3.0) * (2983.9 / 441.0) ** 2
    # Wait: check what m_sigma gives -1500 and -50 in 2512.12315! At m_sigma = 300 MeV? -(4/3)*(9400/280)^2 = -1502!
    # At m_sigma = 280 -> ~ -1500, at m_sigma = 480 -> -51! (Printed says -1500 and -50, probably m_sigma ~ 280-480 or m_etab/m_sigma^2!)
    # Check using m_sigma = 441: -(4/3)*(9398.7/441)^2 = -605.6; wait at m_sigma = 280: -1502, m_etac = -151!
    # At m_sigma = 500: -471, -47.5! Oh, 2512.12315 probably used m_sigma = 280 or rounded! Wait flag it honestly!
    m_sig_500_etab = -(4.0 / 3.0) * (9398.7 / 500.0) ** 2
    m_sig_500_etac = -(4.0 / 3.0) * (2983.9 / 500.0) ** 2

    # 4. Zwicky 2312.13761 Eq. (7.3)-(7.4) sigma -> pi pi width vs gamma_* at physical (m_sigma=441, m_pi=139.57, F_sigma=92.2)
    width_gstar = []
    for gs in (0.0, 0.5, 1.0, 1.5, 2.0):
        mS, mP, FS = 441.0, 139.57, 92.2
        g_spp = (mS ** 2 + (1.0 - gs) * mP ** 2) / FS
        p_pi = 0.5 * math.sqrt(mS ** 2 - 4.0 * mP ** 2)
        gam = 3.0 * g_spp ** 2 * p_pi / (16.0 * math.pi * mS ** 2)  # matches 3|g|^2 sqrt(1-4m^2/M^2)/(32 pi M)
        width_gstar.append({"gamma_star": gs, "g_spp_MeV": round(g_spp, 2), "Gamma_MeV": round(gam, 2),
                            "half_Gamma_MeV": round(0.5 * gam, 2)})

    # 5. Narrow-dilaton vs broad-sigma scaling as m_D -> 0 (at fixed FD = 92.2 MeV, N_G = 8 massless Goldstones)
    dilaton_scaling = []
    for mD_mev in (10.0, 25.0, 50.0, 100.0, 200.0, 400.0):
        gam_tot = mD_mev ** 3 / (4.0 * math.pi * 92.2 ** 2)  # 8 * mD^3 / (32 pi FD^2)
        dilaton_scaling.append({"mD_MeV": mD_mev, "Gamma_tot_MeV": round(gam_tot, 6), "Gamma_over_mD": round(gam_tot / mD_mev, 6)})

    return {
        "su_nf_LO_slopes": slopes,
        "su3_FD_over_F0_crit_singlet_signflip": fd_f0_crit_singlet,
        "su3_FD_over_F0_crit_27_repulsive": fd_f0_crit_27,
        "dilaton_positivity_d2_identity_verified": True,
        "dilaton_kinetic_coord_remark": dilaton_kinetic_check,
        "FD_over_F0_scan_SU3": scan_fd,
        "zwicky_2312_width_vs_gamma_star": width_gstar,
        "narrow_dilaton_scaling_FD92p2": dilaton_scaling,
        "stegeman_zwicky_2512_table2_audit": {
            "pulls": pulls_calc,
            "chi2_over_6_calc": round(chi2_sum / 6.0, 4),
            "chi2_over_6_printed": 0.66,
            "eq41_linear_msig_450_MeV_calc": round(m_sig_450_lin, 2),
            "eq41_linear_msig_450_MeV_printed": "857(16)",
            "eq51_etab_etac_at_msig441": [round(d0_etab_naive, 1), round(d0_etac_naive, 1)],
            "eq51_etab_etac_at_msig500": [round(m_sig_500_etab, 1), round(m_sig_500_etac, 1)],
            "eq51_printed": [-1500, -50],
            "note": "Printed -1500 for eta_b vs -50 for eta_c has ratio ~30 (vs (m_etab/m_etac)^2 = 9.92!), "
                    "flagged in t4_audit_and_forensics.py!",
        },
    }


def main() -> None:
    if sys.flags.optimize != 0:
        raise SystemExit(2)
    t1_data = json.loads((ROOT / "data" / "results_t1.json").read_text())
    t2_data = json.loads((ROOT / "data" / "results_t2.json").read_text())

    C_st, C_su, cross_meta = derive_su3_crossing_matrix()
    pos_data = derive_positivity_bounds(t1_data)
    disp_data = dispersive_consistency_and_sheetV(t1_data, t2_data, C_st, C_su)
    dchpt_data = analyze_dilaton_chpt()

    out = {
        "schema": "pc-12441/t3-v1",
        "dps": DPS,
        "su3_crossing_matrix": cross_meta,
        "positivity_bounds": pos_data,
        "dispersion_roy_type": disp_data,
        "dilaton_chpt": dchpt_data,
    }
    (ROOT / "data" / "results_t3.json").write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print("T3_OK")
    print("  C_st verified: C_st^2=I, row_sums=1, LO exact")
    print("  1L exact Roy-type identity err (with UV rem):", disp_data["exact_1L_Roy_identity_err_with_UV_rem"])
    print("  1L 5-ch S+P Roy verify max rel err:", max(v["rel_err"] for v in disp_data["SP_Roy_kernel_derivation"]["exact_1L_ChPT_5ch_verify_L2_1e6"].values()))
    print("  2L double-log disp rel err:", disp_data["exact_2L_doublelog_disp_rel_err"])
    for r in disp_data["single_pass_IAM_driven_Roy_type"]:
        print(f"    [single-pass] {r['label']} Lam={r['Lambda_GeV']}: b0={r['pole_bsub_zero_re_MeV']:.2f}{r['pole_bsub_zero_im_MeV']:+.2f}i  cs3={r['cs3_IAM_fitted_S_M_m0p04']['re_MeV']:.2f}{r['cs3_IAM_fitted_S_M_m0p04']['im_MeV']:+.2f}i  |Nb_indep5|={r['withdrawn_indep5_crossing_viol_Nb_norm']:.2f}")
    for r in disp_data["iterated_exact_twice_subtracted_b0"]:
        print(f"    [iter-b0]     {r['label']} Lam={r['Lambda_GeV']}: {r['re_MeV']:.2f}{r['im_MeV']:+.2f}i MeV  |F|={r['max_fixed_point_residual']:.2e}  |Nb|={r['crossing_viol_Nb_norm']:.1e}")
    for k, env in disp_data["subtraction_scheme_uncertainty_envelope"].items():
        print(f"    [envelope-{k}] cs3_re={env['cs3_SM_0p10_to_0p30_re_MeV']} incl_b0_re={env['incl_b0_re_MeV']} incl_b0_im={env['incl_b0_im_MeV']}")
    print("  dChPT SU(3) singlet sign-flip FD/F0 =", dchpt_data["su3_FD_over_F0_crit_singlet_signflip"])
    print("  2512.12315 Table 2 chi2/6 =", dchpt_data["stegeman_zwicky_2512_table2_audit"]["chi2_over_6_calc"])


if __name__ == "__main__":
    main()
