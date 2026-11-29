#!/usr/bin/env python3
"""Exact population constants for the error laws of the revision experiments.

Round-2 revision (Reviewer 1, minor comment 1): the law headers of Supplement Tables S8-S9 and
the 1/g columns of main-text Table 4 printed gamma_4, gamma_6 and 1/g_3 estimated from an
auxiliary sample of 4e6 draws (common.R::oracle_table), e.g. Exp gamma_6 = 116.7 instead of 120
and t_7 1/g_3 = 1.05 instead of 26/25. Every law used here has closed-form central moments,
so the constants are computed exactly instead (sympy; rational where the law allows).

Usage:  python3 experiments/revision_2026-11/analytic_constants.py
Writes experiments/revision_2026-11/analytic_constants.csv:
  err, gamma3, gamma4, gamma6, inv_g2, inv_g3   (gamma6 and inv_g3 empty for t_5: no sixth moment)
Self-check: prints the reviewer's three values (Exp, t_10, t_7) and the paper's Table 1 constants.
"""
import csv
import os

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))


def central_from_cumulants(k):
    """Central moments mu_2..mu_6 from cumulants k[2..6] (k[1] irrelevant)."""
    k2, k3, k4, k5, k6 = (k[i] for i in range(2, 7))
    return {2: k2, 3: k3, 4: k4 + 3 * k2**2, 5: k5 + 10 * k3 * k2,
            6: k6 + 15 * k4 * k2 + 10 * k3**2 + 15 * k2**3}


def central_from_raw(raw):
    """Central moments mu_2..mu_6 from raw moments raw[0..6]."""
    m = raw[1]
    return {r: sp.nsimplify(sum(sp.binomial(r, j) * raw[j] * (-m) ** (r - j) for j in range(r + 1)))
            if all(isinstance(x, sp.Rational) for x in raw) else
            sp.simplify(sum(sp.binomial(r, j) * raw[j] * (-m) ** (r - j) for j in range(r + 1)))
            for r in range(2, 7)}


def gamma_law(shape, scale=1):
    s = sp.Rational(shape) if not isinstance(shape, sp.Basic) else shape
    return central_from_cumulants({r: s * scale**r * sp.factorial(r - 1) for r in range(1, 7)})


def lnorm(sig):
    raw = [sp.exp(sp.Rational(j * j, 2) * sig**2) for j in range(7)]
    return central_from_raw(raw)


def unif():  # U(-1,1); scale-free
    return {r: (sp.Rational(1, r + 1) if r % 2 == 0 else sp.Integer(0)) for r in range(2, 7)}


def beta22():
    raw = [sp.Integer(1)]
    for j in range(1, 7):
        raw.append(raw[-1] * sp.Rational(2 + j - 1, 4 + j - 1))
    return central_from_raw(raw)


def student_t(nu):
    nu = sp.Integer(nu)
    mu = {2: nu / (nu - 2), 3: sp.Integer(0), 4: 3 * nu**2 / ((nu - 2) * (nu - 4)), 5: sp.Integer(0)}
    mu[6] = 15 * nu**3 / ((nu - 2) * (nu - 4) * (nu - 6)) if nu > 6 else sp.oo
    return mu


def gauss():
    return {2: sp.Integer(1), 3: sp.Integer(0), 4: sp.Integer(3), 5: sp.Integer(0), 6: sp.Integer(15)}


LAWS = {
    "chisq3": gamma_law(sp.Rational(3, 2), 2), "gamma1": gamma_law(1), "gamma2": gamma_law(2),
    "gamma4": gamma_law(4), "gamma8": gamma_law(8), "lnorm05": lnorm(sp.Rational(1, 2)),
    "unif": unif(), "beta22": beta22(), "t10": student_t(10), "t7": student_t(7),
    "t5": student_t(5), "gauss": gauss(),
}


def constants(mu):
    a = {1: sp.Integer(0), **mu}
    s2 = a[2]
    g3c = a[3] / s2 ** sp.Rational(3, 2)
    g4c = a[4] / s2**2 - 3
    finite6 = a[6] != sp.oo

    def inv_g(S):
        F = sp.Matrix(S, S, lambda i, j: a[i + j + 2] - a[i + 1] * a[j + 1])
        b = sp.Matrix([(k + 1) * (1 if k == 0 else a[k]) for k in range(S)])
        return sp.simplify(s2 * (b.T * F.LUsolve(b))[0])

    out = {"gamma3": g3c, "gamma4": g4c, "inv_g2": inv_g(2)}
    if finite6:
        out["gamma6"] = a[6] / s2**3 - 15 * a[4] / s2**2 - 10 * g3c**2 + 30
        out["inv_g3"] = inv_g(3)
    return out


def main():
    rows = []
    for law, mu in LAWS.items():
        c = constants(mu)
        rows.append({"err": law, **{k: (f"{float(v):.6f}" if k in c else "") for k, v in
                                    ((k, c.get(k)) for k in ("gamma3", "gamma4", "gamma6", "inv_g2", "inv_g3"))}})
        if law in ("gamma1", "t10", "t7", "chisq3", "gamma2", "unif"):
            print(law, {k: sp.nsimplify(v) if v.is_rational else round(float(v), 6) for k, v in c.items()})
    path = os.path.join(HERE, "analytic_constants.csv")
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["err", "gamma3", "gamma4", "gamma6", "inv_g2", "inv_g3"])
        w.writeheader(); w.writerows(rows)
    print("wrote", path)


if __name__ == "__main__":
    main()
