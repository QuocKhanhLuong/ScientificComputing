"""
experiments.py -- Parts 2 & 3: validation of Golub-Welsch and the 16-evaluation budget experiment.

Outputs (folder results/):
  results.txt                  all printed tables
  fig1_budget_sweep.png        error vs number of function evaluations, e^{3x} and |x-0.37|
  fig2_extra_functions.png     same sweep for Runge 1/(1+25x^2) and sqrt(x)
  fig3_kink_location.png       why |x-0.37| hurts: error of the single subinterval containing the kink
"""
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from numpy.polynomial.legendre import leggauss
from gauss import (golub_welsch, gauss_rule, gauss_on_edges, composite_gauss,
                   composite_simpson, precision_of)

os.makedirs("results", exist_ok=True)
log = open("results/results.txt", "w")


def out(*a):
    s = " ".join(str(v) for v in a)
    print(s)
    log.write(s + "\n")


C = 0.37
FUNCS = {
    "e^{3x}":       (lambda t: np.exp(3 * t),               0.0, 1.0, (np.exp(3) - 1) / 3),
    "|x-0.37|":     (lambda t: np.abs(t - C),               0.0, 1.0, (C ** 2 + (1 - C) ** 2) / 2),
    "1/(1+25x^2)":  (lambda t: 1 / (1 + 25 * t ** 2),      -1.0, 1.0, 0.4 * np.arctan(5.0)),
    "sqrt(x)":      (lambda t: np.sqrt(t),                  0.0, 1.0, 2 / 3),
}

# ---------------------------------------------------------------- 0. intro: pipe flow
out("=" * 72)
out("0. Intro -- Poiseuille pipe flow  Q = int_0^R 2*pi*r*v(r) dr,  v = vmax(1 - r^2/R^2)")
R, vmax = 0.05, 2.0                                   # m, m/s
g = lambda r: 2 * np.pi * r * vmax * (1 - r ** 2 / R ** 2)   # cubic in r
Q_exact = np.pi * vmax * R ** 2 / 2
rows = [("midpoint (1 eval)", *gauss_on_edges(g, [0, R], 1)),
        ("trapezoid (2 evals)", (g(0.0) + g(R)) * R / 2, 2),
        ("Gauss 2-pt (2 evals)", *gauss_on_edges(g, [0, R], 2)),
        ("Simpson (3 evals)", *composite_simpson(g, 0, R, 2))]
out(f"   exact Q = {Q_exact:.10e} m^3/s")
for name, val, ev in rows:
    out(f"   {name:22s} Q = {val:.10e}   rel.err = {abs(val-Q_exact)/Q_exact:.2e}")

# ---------------------------------------------------------------- 1. Golub-Welsch validation
out("=" * 72)
out("1. Golub-Welsch validation")
out("   n   max|z - leggauss|   max|w - leggauss|   |sum w - 2|   precision (expected 2n-1)")
for n in (1, 2, 3, 4, 5, 8, 16, 32, 64):
    z, w = golub_welsch(n)
    zr, wr = leggauss(n)
    p = precision_of(z, w, -1.0, 1.0, kmax=200, tol=1e-11)
    out(f"  {n:3d}   {np.max(abs(z-zr)):.2e}           {np.max(abs(w-wr)):.2e}"
        f"           {abs(w.sum()-2):.1e}       {p:3d} ({2*n-1})")
out("   (precision for large n is limited by floating point: x^k for large k is ill-conditioned)")
out("   precision check on [0,1] (as in Table 6.5), n = 1..6:",
    [precision_of(*gauss_rule(n, 0.0, 1.0), 0.0, 1.0) for n in range(1, 7)])

# ---------------------------------------------------------------- 2. reproduce the book
out("=" * 72)
out("2. Reproducing Section 6.4 results for int_0^1 e^{3x} dx")
f, a, b, I = FUNCS["e^{3x}"]
val, _ = composite_gauss(f, a, b, 2, 2)
out(f"   Example 1: composite 2-pt, 2 subintervals  I2G = {val:.4f}   (book: 6.3549)")
out("   Table 6.6:  l   E_G (ours)    E_S (ours, l evals)")
for l in range(1, 10):
    eg = abs(composite_gauss(f, a, b, l, 1)[0] - I)
    es = f"{abs(composite_simpson(f, a, b, l-1)[0]-I):.2e}" if (l % 2 == 1 and l >= 3) else ""
    out(f"              {l}   {eg:.2e}      {es}")

# ---------------------------------------------------------------- 3. the budget experiment
out("=" * 72)
out("3. Budget = 16 function evaluations on [0,1]")
configs = [("A", 16, 1), ("-", 8, 2), ("B", 4, 4), ("C", 2, 8), ("-", 1, 16)]
out(f"   {'plan':4s} {'points x subintervals':22s} {'error e^{3x}':>14s} {'error |x-0.37|':>16s}")
for tag, l, n in configs:
    e1 = abs(composite_gauss(*FUNCS["e^{3x}"][:3], l, n)[0] - FUNCS["e^{3x}"][3])
    e2 = abs(composite_gauss(*FUNCS["|x-0.37|"][:3], l, n)[0] - FUNCS["|x-0.37|"][3])
    out(f"   {tag:4s} {f'{l} x {n}':22s} {e1:14.2e} {e2:16.2e}")

out("   breakpoint at 0.37 (knowing where the kink is):")
f, a, b, I = FUNCS["|x-0.37|"]
for l in (1, 2, 8):
    val, ev = gauss_on_edges(f, [0.0, C, 1.0], l)
    out(f"      {l}-pt rule on [0,0.37] and [0.37,1]: evals = {ev:2d}   error = {abs(val-I):.2e}")

# ---------------------------------------------------------------- 4. sweeps + slopes
def sweep(name, Nmax=128):
    f, a, b, I = FUNCS[name]
    curves = {}
    for l in (1, 2, 4, 8):
        Ns, Es = [], []
        for n in range(1, Nmax // l + 1):
            v, ev = composite_gauss(f, a, b, l, n)
            Ns.append(ev); Es.append(abs(v - I))
        curves[f"h-refine, {l} pt/sub"] = (np.array(Ns), np.array(Es))
    Ns = np.arange(1, Nmax + 1)
    curves["p-refine (1 sub)"] = (Ns, np.array([abs(composite_gauss(f, a, b, l, 1)[0] - I) for l in Ns]))
    return curves


def slope(N, E, lo, hi):
    m = (N >= lo) & (N <= hi) & (E > 1e-14)
    return np.polyfit(np.log(N[m]), np.log(E[m]), 1)[0] if m.sum() >= 3 else np.nan


def plot(ax, name, curves):
    styles = {"h-refine, 1 pt/sub": "C0", "h-refine, 2 pt/sub": "C1",
              "h-refine, 4 pt/sub": "C2", "h-refine, 8 pt/sub": "C3", "p-refine (1 sub)": "k"}
    for k, (N, E) in curves.items():
        E = np.maximum(E, 1e-17)
        ax.loglog(N, E, "-" if "p-" in k else ".-", color=styles[k], lw=2 if "p-" in k else 1,
                  ms=3, label=k)
    ax.axvline(16, color="grey", ls=":", lw=1)
    ax.set_title(f"$\\int$ {name}")
    ax.set_xlabel("number of function evaluations")
    ax.set_ylabel("absolute error")
    ax.set_ylim(1e-17, 10)
    ax.grid(True, which="both", alpha=0.3)


out("=" * 72)
out("4. Observed convergence rates  (error ~ N^slope, fitted on 16 <= N <= 128)")
out("   theory for smooth f with l points/sub: error = O(h^{2l}) = O(N^{-2l})")
all_curves = {}
for name in FUNCS:
    all_curves[name] = c = sweep(name)
    out(f"   {name}:")
    for k, (N, E) in c.items():
        out(f"      {k:22s} slope = {slope(N, E, 16, 128):6.2f}   error@N=16: {E[N == 16][0]:.2e}"
            f"   error@N=128: {E[N == 128][0] if (N == 128).any() else float('nan'):.2e}")

fig, axs = plt.subplots(1, 2, figsize=(12, 4.6))
for ax, name in zip(axs, ["e^{3x}", "|x-0.37|"]):
    plot(ax, f"${name.replace('|', chr(124))}$ dx on [0,1]", all_curves[name])
axs[0].legend(fontsize=8, loc="lower left")
fig.suptitle("Same budget, different winner: Gauss points (p) vs subdivision (h)")
fig.tight_layout(); fig.savefig("results/fig1_budget_sweep.png", dpi=160)

fig, axs = plt.subplots(1, 2, figsize=(12, 4.6))
plot(axs[0], "$1/(1+25x^2)$ dx on [-1,1]", all_curves["1/(1+25x^2)"])
plot(axs[1], "$\\sqrt{x}$ dx on [0,1]", all_curves["sqrt(x)"])
axs[0].legend(fontsize=8, loc="lower left")
fig.tight_layout(); fig.savefig("results/fig2_extra_functions.png", dpi=160)

# ---------------------------------------------------------------- 5. bound check (6.38)
out("=" * 72)
out("5. Theorem 6.5 bound on the whole interval for e^{3x}:  |E| <= K_l * 1 * max|f^(2l)| = K_l 3^{2l} e^3")
from math import factorial, e
f, a, b, I = FUNCS["e^{3x}"]
for l in (2, 4, 6, 8):
    K = factorial(l) ** 4 / ((2 * l + 1) * factorial(2 * l) ** 3)
    bound = K * 3 ** (2 * l) * np.exp(3)
    lower = K * 3 ** (2 * l) * 1.0          # f^(2l) >= 3^{2l} on [0,1]
    err = abs(composite_gauss(f, a, b, l, 1)[0] - I)
    out(f"   l={l}: actual = {err:.2e}   bracket from theorem: [{lower:.2e}, {bound:.2e}]"
        f"   R=(b-a)e/(8l) = {e/(8*l):.3f}")

# ---------------------------------------------------------------- 6. kink diagnostics
out("=" * 72)
out("6. Where does the error of |x-0.37| come from? (l=4 points per subinterval)")
f, a, b, I = FUNCS["|x-0.37|"]
for n in (1, 2, 4, 8, 16):
    edges = np.linspace(a, b, n + 1)
    errs = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        v, _ = gauss_on_edges(f, [lo, hi], 4)
        ex = (abs(hi - C) * (hi - C) - abs(lo - C) * (lo - C)) / 2   # antiderivative (x-c)|x-c|/2
        errs.append(abs(v - ex))
    k = int(np.argmax(errs))
    out(f"   n={n:2d} subintervals: total err = {sum(errs):.2e}, all of it from [{edges[k]:.4f},"
        f" {edges[k+1]:.4f}] ({errs[k]/max(sum(errs),1e-300)*100:.1f}%), h = {1/n:.4f}")

# error vs kink location for plan B (4x4) and plan A (16x1)
cs = np.linspace(0.0, 1.0, 1001)
fig, ax = plt.subplots(figsize=(7, 3.6))
for (l, n, lab) in ((16, 1, "A: 16 pts x 1"), (4, 4, "B: 4 pts x 4"), (2, 8, "C: 2 pts x 8")):
    errs = []
    for c in cs:
        v, _ = composite_gauss(lambda t: np.abs(t - c), 0, 1, l, n)
        errs.append(abs(v - (c ** 2 + (1 - c) ** 2) / 2))
    ax.semilogy(cs, np.maximum(errs, 1e-17), label=lab, lw=1)
ax.axvline(C, color="grey", ls=":")
ax.set_xlabel("kink location c in |x - c|"); ax.set_ylabel("error (16 evaluations)")
ax.legend(fontsize=8); ax.grid(alpha=0.3)
fig.tight_layout(); fig.savefig("results/fig3_kink_location.png", dpi=160)

out("=" * 72)
log.close()

# ---------------------------------------------------------------- 7. robust comparison: average over kink location
log = open("results/results.txt", "a")
out("7. Robust version: |x-c| with c uniformly spread over (0,1), 2000 values")
rng = np.random.default_rng(1)
cs = rng.uniform(0.0, 1.0, 2000)
def kink_err(l, n, c):
    v, _ = composite_gauss(lambda t: np.abs(t - c), 0, 1, l, n)
    return abs(v - (c ** 2 + (1 - c) ** 2) / 2)
out(f"   {'plan':4s} {'l x n':8s} {'mean err':>10s} {'median':>10s} {'max err':>10s}")
for tag, l, n in configs:
    E = np.array([kink_err(l, n, c) for c in cs])
    out(f"   {tag:4s} {f'{l}x{n}':8s} {E.mean():10.2e} {np.median(E):10.2e} {E.max():10.2e}")
fig, ax = plt.subplots(figsize=(7, 4))
Nlist = [2, 4, 8, 16, 32, 64, 128]
for l, col in ((1, "C0"), (2, "C1"), (4, "C2"), (8, "C3")):
    Ns = [N for N in Nlist if N % l == 0]
    ax.loglog(Ns, [np.mean([kink_err(l, N // l, c) for c in cs[:400]]) for N in Ns], "o-", color=col,
              label=f"h-refine, {l} pt/sub")
ax.loglog(Nlist, [np.mean([kink_err(N, 1, c) for c in cs[:400]]) for N in Nlist], "k-", lw=2,
          label="p-refine (1 sub)")
ax.loglog(Nlist, [0.05 * N ** -2.0 for N in Nlist], "k:", label="reference $N^{-2}$")
ax.set_xlabel("number of function evaluations"); ax.set_ylabel("mean error over kink location c")
ax.grid(True, which="both", alpha=0.3); ax.legend(fontsize=8)
ax.set_title("$\\int_0^1 |x-c|\\,dx$, averaged over c")
fig.tight_layout(); fig.savefig("results/fig4_kink_average.png", dpi=160)
out("=" * 72)
log.close()
