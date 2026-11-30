"""
gauss.py -- Gaussian quadrature built from scratch (Holmes, Section 6.4).

Main pieces
-----------
golub_welsch(n)            nodes/weights of the n-point Gauss-Legendre rule on [-1, 1]
gauss_rule(n, a, b)        same rule mapped to [a, b]
composite_gauss(f, a, b, n_points, n_sub)   n_sub equal subintervals, n_points per subinterval
gauss_on_edges(f, edges, n_points)          arbitrary breakpoints (used for the 0.37 demo)
composite_simpson(f, a, b, n_sub)           reference method from Section 6.3
"""
import numpy as np


def golub_welsch(n):
    """n-point Gauss-Legendre nodes and weights on [-1, 1].

    Build the symmetric tridiagonal (Jacobi) matrix of Exercise 4.22:
        zero diagonal, off-diagonal c_i = i / sqrt((2i-1)(2i+1)),  i = 1..n-1.
    Its eigenvalues are the nodes (roots of the Legendre polynomial P_n).
    If v_j is the normalised eigenvector of eigenvalue lambda_j, the weight is
        w_j = 2 * (first component of v_j)^2     (2 = integral of 1 over [-1, 1]).
    """
    if n < 1:
        raise ValueError("n must be >= 1")
    if n == 1:
        return np.array([0.0]), np.array([2.0])
    i = np.arange(1, n)
    c = i / np.sqrt((2 * i - 1) * (2 * i + 1))
    J = np.diag(c, 1) + np.diag(c, -1)
    lam, V = np.linalg.eigh(J)          # symmetric -> eigh, eigenvalues sorted
    w = 2.0 * V[0, :] ** 2
    return lam, w


def gauss_rule(n, a, b):
    """n-point Gauss rule on [a, b]:  z_j = (b+a)/2 + (b-a)/2 * lambda_j,  w_j = (b-a)/2 * w_hat_j."""
    lam, w = golub_welsch(n)
    return 0.5 * (b + a) + 0.5 * (b - a) * lam, 0.5 * (b - a) * w


def gauss_on_edges(f, edges, n_points):
    """Apply the n_points Gauss rule on every subinterval [edges[k], edges[k+1]].
    Returns (approximation, number_of_function_evaluations)."""
    lam, w = golub_welsch(n_points)
    total, evals = 0.0, 0
    for a, b in zip(edges[:-1], edges[1:]):
        z = 0.5 * (b + a) + 0.5 * (b - a) * lam
        total += 0.5 * (b - a) * np.dot(w, f(z))
        evals += n_points
    return total, evals


def composite_gauss(f, a, b, n_points, n_sub):
    """n_sub equal subintervals, n_points Gauss points in each.  Cost = n_points * n_sub."""
    return gauss_on_edges(f, np.linspace(a, b, n_sub + 1), n_points)


def composite_simpson(f, a, b, n_sub):
    """Composite Simpson's rule, n_sub even.  Cost = n_sub + 1 evaluations."""
    if n_sub % 2:
        raise ValueError("n_sub must be even")
    x = np.linspace(a, b, n_sub + 1)
    y = f(x)
    h = (b - a) / n_sub
    return h / 3 * (y[0] + y[-1] + 4 * y[1:-1:2].sum() + 2 * y[2:-1:2].sum()), n_sub + 1


def precision_of(nodes, weights, a, b, kmax=60, tol=1e-12):
    """Largest m such that the rule is exact (relative error < tol) for x^k, k = 0..m (Definition 6.1)."""
    m = -1
    for k in range(kmax + 1):
        exact = (b ** (k + 1) - a ** (k + 1)) / (k + 1)
        approx = np.dot(weights, nodes ** k)
        if abs(approx - exact) > tol * max(1.0, abs(exact)):
            break
        m = k
    return m
