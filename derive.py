"""
derive.py -- Part 1 (math): symbolic derivations and checks for Section 6.4.

  1. 1-point and 2-point Gauss rules from the moment ("precision") equations, Definition 6.1.
  2. Error constants K of Theorem 6.5 (K = 1/24 for l=1, K = 1/4320 for l=2).
  3. Numerical illustration of the 2n-1 barrier: p(x) = prod (x - z_i)^2.
"""
import numpy as np
import sympy as sp
from gauss import golub_welsch, gauss_rule

h = sp.symbols("h", positive=True)
x = sp.symbols("x")


def moments_rule(npts):
    """Solve sum_j w_j z_j^k = int_0^h x^k dx for k = 0..2*npts-1 (on [0, h], i.e. x_i = 0)."""
    w = sp.symbols(f"w1:{npts+1}")
    z = sp.symbols(f"z1:{npts+1}")
    eqs = [sp.Eq(sum(w[j] * z[j] ** k for j in range(npts)), sp.integrate(x ** k, (x, 0, h)))
           for k in range(2 * npts)]
    sols = sp.solve(eqs, list(w) + list(z), dict=True)
    # keep one ordering (z1 < z2) of the symmetric solutions
    sol = sorted(sols, key=lambda s: [float(s[zz].subs(h, 1)) for zz in z])[0]
    return [sp.simplify(sol[ww]) for ww in w], [sp.simplify(sol[zz]) for zz in z]


def first_failing_power(w, z):
    k = 0
    while True:
        exact = sp.integrate(x ** k, (x, 0, h))
        approx = sum(wj * zj ** k for wj, zj in zip(w, z))
        if sp.simplify(exact - approx) != 0:
            return k, sp.simplify(exact - approx)
        k += 1


def theorem_6_5_K(l):
    return sp.Rational(sp.factorial(l) ** 4, (2 * l + 1) * sp.factorial(2 * l) ** 3)


if __name__ == "__main__":
    print("=" * 70)
    for npts in (1, 2):
        w, z = moments_rule(npts)
        k, err = first_failing_power(w, z)
        # err = K h^(2l+1) f^(2l)(eta), and for f = x^(2l) we have f^(2l) = (2l)!
        K = sp.simplify(err / (sp.factorial(k) * h ** (k + 1)))
        print(f"{npts}-point rule on [0,h]:")
        print(f"   weights = {w}")
        print(f"   nodes   = {z}")
        print(f"   precision = {k-1}  (first failure at x^{k}, error = {err})")
        print(f"   K from x^{k}: {K}   |   K from Theorem 6.5: {theorem_6_5_K(npts)}")
    print("=" * 70)
    print("Fair-comparison constants (Section 6.4.3): 2-pt Gauss with spacing 2h ->",
          sp.Rational(1, 4320) * 2 ** 4, " vs Simpson 1/90")

    print("=" * 70)
    print("2n-1 barrier: Q(p) = 0 but integral of p > 0, p(x) = prod (x - z_i)^2 on [-1,1]")
    rng = np.random.default_rng(0)
    for n in (2, 3, 5, 8):
        for label, (zn, wn) in (("Gauss nodes ", golub_welsch(n)),
                                ("random nodes", (np.sort(rng.uniform(-1, 1, n)), None))):
            coeffs = np.poly(np.repeat(zn, 2))               # coefficients of p, degree 2n
            P = np.polyint(coeffs)
            integral = np.polyval(P, 1) - np.polyval(P, -1)
            Q = 0.0 if wn is None else float(np.dot(wn, np.polyval(coeffs, zn)))
            print(f"   n={n}  {label}: deg p = {2*n:2d}   Q(p) = {Q:.2e}   integral = {integral:.4e}")
