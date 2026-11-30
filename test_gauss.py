"""Quick self-checks.  Run:  python3 test_gauss.py"""
import numpy as np
from numpy.polynomial.legendre import leggauss
from gauss import golub_welsch, gauss_rule, composite_gauss, gauss_on_edges, precision_of

for n in range(1, 41):
    z, w = golub_welsch(n)
    zr, wr = leggauss(n)
    assert np.allclose(z, zr, atol=1e-13) and np.allclose(w, wr, atol=1e-13), n
for n in range(1, 8):
    assert precision_of(*gauss_rule(n, 0.0, 1.0), 0.0, 1.0) == 2 * n - 1, n
# 2-point rule = formula (6.33)
z, w = gauss_rule(2, 0.0, 1.0)
assert np.allclose(z, [0.5 - 1 / (2 * np.sqrt(3)), 0.5 + 1 / (2 * np.sqrt(3))]) and np.allclose(w, 0.5)
# book example (6.36): 6.3549
assert round(composite_gauss(lambda t: np.exp(3 * t), 0, 1, 2, 2)[0], 4) == 6.3549
# kink demo: breakpoint at 0.37, midpoint each side -> exact
v, ev = gauss_on_edges(lambda t: np.abs(t - 0.37), [0, 0.37, 1], 1)
assert ev == 2 and abs(v - (0.37 ** 2 + 0.63 ** 2) / 2) < 1e-15
print("all tests passed")
