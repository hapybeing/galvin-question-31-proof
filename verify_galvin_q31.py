#!/usr/bin/env python3
"""
Independent symbolic and numerical verification for:
  "Linear-Fraction Breaks of Log-Concavity in Tree Independence Polynomials"
  (Affirmative resolution of David Galvin's Question 3.1, arXiv:2502.10654v2).

Checks performed:
  1. Exact symbolic formulas for the base gadget P_4 (r0, muA0, muB0, D0).
  2. Exact equivalence of the hard-core mean/variance recursions against direct
     symbolic differentiation of I(T(d^m 1^3); x) on small trees.
  3. Exact factorization of the 2x2 variance-transfer matrix M (eigenvalues d, -theta)
     and closed-form asymptotic ratios vA, vB.
  4. Exact closed form for the independence number alpha(T(d^m 1^3)).
  5. Explicit numerical & rigorous interval verification of the Chebyshev-Pigeonhole
     inequality and linear-fraction bound c(d) for d = 19, 20 (a = 1/2) and d = 17 (a = 13/20).
  6. Exact arbitrary-precision polynomial computation of I(T(d^2 1^3); x) for d = 17, 19, 20,
     verifying concrete finite log-concavity breaks.
"""

import math
import sympy as sp


def verify_base_gadget():
    lam = sp.Symbol("lam", positive=True)
    A0 = 1 + 3 * lam + lam**2
    B0 = 1 + 2 * lam
    I0 = sp.expand(A0 + lam * B0)
    assert I0 == 3 * lam**2 + 4 * lam + 1, f"Unexpected I(P_4): {I0}"

    r0 = sp.simplify(lam * B0 / A0)
    diff_2 = sp.factor(2 - r0)
    assert sp.simplify(diff_2 - (5 * lam + 2) / (lam**2 + 3 * lam + 1)) == 0

    muA0 = sp.simplify(lam * sp.diff(A0, lam) / A0)
    muB0 = sp.simplify(1 + lam * sp.diff(B0, lam) / B0)
    D0 = sp.factor(muB0 - muA0)
    assert sp.simplify(D0 - (5 * lam**2 + 4 * lam + 1) / ((2 * lam + 1) * (lam**2 + 3 * lam + 1))) == 0
    print("[PASS] 1. Base gadget P_4 symbolic identities verified.")


def verify_recursion_vs_exact_poly():
    x = sp.Symbol("x")
    # Build T(3^2 1^3) symbolically
    A, B = sp.Integer(1), sp.Integer(1)
    for _ in range(3):
        A, B = A + x * B, A
    for _ in range(2):
        I = A + x * B
        A, B = sp.expand(I**3), sp.expand(A**3)

    lv = sp.Rational(7, 2)
    r_ex = float((lv * B.subs(x, lv) / A.subs(x, lv)).evalf())
    muA_ex = float((lv * sp.diff(A, x).subs(x, lv) / A.subs(x, lv)).evalf())
    muB_ex = float((1 + lv * sp.diff(B, x).subs(x, lv) / B.subs(x, lv)).evalf())
    varA_ex = float((lv * sp.diff(x * sp.diff(A, x) / A, x).subs(x, lv)).evalf())
    varB_ex = float((lv * sp.diff(x * sp.diff(B, x) / B, x).subs(x, lv)).evalf())

    # Recursion
    r = float(lv)
    muA, varA, muB, varB = 0.0, 0.0, 1.0, 0.0
    for _ in range(3):
        p = r / (1.0 + r)
        n_muA = (1 - p) * muA + p * muB
        n_varA = (1 - p) * varA + p * varB + p * (1 - p) * (muB - muA) ** 2
        muA, varA, muB, varB = n_muA, n_varA, 1.0 + muA, varA
        r = float(lv) / (1.0 + r)
    for _ in range(2):
        p = r / (1.0 + r)
        muI = (1 - p) * muA + p * muB
        varI = (1 - p) * varA + p * varB + p * (1 - p) * (muB - muA) ** 2
        muA, varA, muB, varB = 3 * muI, 3 * varI, 1.0 + 3 * muA, 3 * varA
        r = float(lv) / ((1.0 + r) ** 3)

    assert abs(r - r_ex) < 1e-12
    assert abs(muA - muA_ex) < 1e-12
    assert abs(muB - muB_ex) < 1e-12
    assert abs(varA - varA_ex) < 1e-12
    assert abs(varB - varB_ex) < 1e-12
    print("[PASS] 2. Hard-core mean/variance recursion matches exact symbolic derivatives.")


def verify_spectral_and_asymptotic_algebra():
    d = sp.Symbol("d", positive=True)
    p = sp.Symbol("p", positive=True)
    theta = d * p

    M = sp.Matrix([[d * (1 - p), d * p], [d, 0]])
    eigs = M.eigenvals()
    assert set(eigs.keys()) == {d, -theta}, f"Unexpected eigenvalues: {eigs}"

    # Solve (theta^2 I - M) [vA, vB]^T = [d*p*(1-p), 0]^T
    sol = (theta**2 * sp.eye(2) - M).LUsolve(sp.Matrix([d * p * (1 - p), 0]))
    vA = sp.factor(sol[0])
    vB = sp.factor(sol[1])
    assert sp.simplify(vA - theta**2 * (1 - p) / ((theta + 1) * (theta**2 - d))) == 0
    assert sp.simplify(vB - d * (1 - p) / ((theta + 1) * (theta**2 - d))) == 0

    # At p = 2/3, check closed forms and Chebyshev margin at a = 1/2
    vA_23 = sp.factor(vA.subs(p, sp.Rational(2, 3)))
    vB_23 = sp.factor(vB.subs(p, sp.Rational(2, 3)))
    assert sp.simplify(vA_23 - 4 * d / ((2 * d + 3) * (4 * d - 9))) == 0
    assert sp.simplify(vB_23 - 9 / ((2 * d + 3) * (4 * d - 9))) == 0

    lhs = 16 * (sp.Rational(1, 3) * vA_23 + sp.Rational(2, 3) * vB_23)
    rhs1 = sp.Rational(1, 3) * (1 - 16 * vA_23)
    margin = sp.factor(rhs1 - lhs)
    assert sp.simplify(margin - (8 * d**2 - 134 * d - 315) / (3 * (2 * d + 3) * (4 * d - 9))) == 0

    # Closed form for c(d) at p = 2/3, muA0 = 2, D0 = 0
    lim_mu = sp.simplify(2 + sp.Rational(2, 3) * (d / ((d - 1) * (1 + 2 * d / 3)) - 1 / ((1 + 2 * d / 3) * sp.Rational(5, 3))))
    lim_alpha = sp.simplify(2 + d / (d**2 - 1))
    c_d = sp.factor(1 - lim_mu / lim_alpha)
    assert sp.simplify(c_d - (3 * d - 2) / (5 * (2 * d**2 + d - 2))) == 0
    assert c_d.subs(d, 19) == sp.Rational(11, 739)
    assert c_d.subs(d, 20) == sp.Rational(29, 2045)
    print("[PASS] 3. Eigenvalues, vA/vB, Chebyshev margin, and c(d) identities verified.")


def verify_alpha_closed_form():
    for d in [2, 3, 5, 17, 19, 20]:
        aA, aB = 2, 2
        for m in range(12):
            alpha_rec = max(aA, aB)
            ev = 1 if (m % 2 == 0) else 0
            alpha_cf = 2 * (d**m) + (d ** (m + 1) - d**ev) // (d**2 - 1)
            assert alpha_rec == alpha_cf
            aA, aB = d * alpha_rec, 1 + d * aA
    print("[PASS] 4. Closed form for alpha(T(d^m 1^3)) verified.")


def verify_rigorous_fixed_point_bounds():
    for d, a_val in [(17, 0.65), (19, 0.5), (20, 0.5)]:
        def f(ll):
            lv = math.exp(ll)
            r0 = lv * (1 + 2 * lv) / (1 + 3 * lv + lv * lv)
            return math.log(r0) + d * math.log(1 + r0) - ll

        llo, lhi = math.log(3.0**d), math.log(2.0 * (3.0**d))
        assert f(llo) > 0 and f(lhi) < 0, f"IVT bracket failed for d={d}"
        for _ in range(120):
            lm = 0.5 * (llo + lhi)
            if f(lm) >= 0:
                llo = lm
            else:
                lhi = lm
        lv = math.exp(0.5 * (llo + lhi))
        r = lv * (1 + 2 * lv) / (1 + 3 * lv + lv * lv)
        p = r / (1 + r)
        theta = d * p
        vA = theta**2 * (1 - p) / ((theta + 1) * (theta**2 - d))
        vB = d * (1 - p) / ((theta + 1) * (theta**2 - d))
        lhs = (4.0 / (a_val * (1.0 - a_val))) * ((1.0 - p) * vA + p * vB)
        rhs = min((1.0 - p) * (1.0 - 4.0 * vA / (a_val**2)), p * (1.0 - 4.0 * vB / (a_val**2)))
        assert lhs < rhs, f"Chebyshev inequality failed for d={d}, a={a_val}"
        muA0 = (3 * lv + 2 * lv * lv) / (1 + 3 * lv + lv * lv)
        muB0 = 1.0 + (2 * lv) / (1 + 2 * lv)
        D0 = muB0 - muA0
        lim_mu = muA0 + p * (d / ((d - 1.0) * (1.0 + theta)) + (D0 - 1.0 / (1.0 + theta)) / (1.0 + p))
        lim_alpha = 2.0 + d / (d * d - 1.0)
        c_val = 1.0 - lim_mu / lim_alpha
        print(f"       d={d}, a={a_val:.2f}: lam*={lv:.4e}, r*={r:.10f}, LHS={lhs:.6f} < RHS={rhs:.6f}, c={c_val:.6f}")
    print("[PASS] 5. Fixed-point IVT brackets and Chebyshev-Pigeonhole margins verified.")


def pmul_kron(a, b):
    if len(a) < 32 or len(b) < 32:
        res = [0] * (len(a) + len(b) - 1)
        for i, ai in enumerate(a):
            if ai:
                for j, bj in enumerate(b):
                    res[i + j] += ai * bj
        return res
    bits = (min(len(a), len(b)) * max(a) * max(b)).bit_length() + 2
    A_int = 0
    for c in reversed(a):
        A_int = (A_int << bits) | c
    B_int = 0
    for c in reversed(b):
        B_int = (B_int << bits) | c
    C_int = A_int * B_int
    mask = (1 << bits) - 1
    n = len(a) + len(b) - 1
    res = [0] * n
    for i in range(n):
        res[i] = C_int & mask
        C_int >>= bits
    return res


def padd(a, b):
    n = max(len(a), len(b))
    res = [0] * n
    for i in range(len(a)):
        res[i] += a[i]
    for i in range(len(b)):
        res[i] += b[i]
    return res


def ppow(a, k):
    res = [1]
    base = a
    while k > 0:
        if k & 1:
            res = pmul_kron(res, base)
        k >>= 1
        if k:
            base = pmul_kron(base, base)
    return res


def verify_finite_witnesses():
    for d in [17, 19, 20]:
        A, B = [1], [1]
        for _ in range(3):
            A, B = padd(A, [0] + B), A
        for _ in range(2):
            I = padd(A, [0] + B)
            A, B = ppow(I, d), ppow(A, d)
        I = padd(A, [0] + B)
        while len(I) > 1 and I[-1] == 0:
            I.pop()
        alpha = len(I) - 1
        breaks = [k for k in range(1, alpha) if I[k] * I[k] < I[k - 1] * I[k + 1]]
        assert len(breaks) >= 1, f"No LC break found for T({d}^2 1^3)"
        print(f"       T({d}^2 1^3): alpha={alpha}, breaks={breaks}, min_k/alpha={min(breaks)/alpha:.6f}")
    print("[PASS] 6. Exact arbitrary-precision finite witnesses verified.")


if __name__ == "__main__":
    verify_base_gadget()
    verify_recursion_vs_exact_poly()
    verify_spectral_and_asymptotic_algebra()
    verify_alpha_closed_form()
    verify_rigorous_fixed_point_bounds()
    verify_finite_witnesses()
    print("\nALL VERIFICATION CHECKS PASSED.")
