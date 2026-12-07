"""
plots_slides.py -- presentation-quality figures (deck palette, Inter font, direct labels).

Output: results/slides/*.png  (transparent background, 200 dpi)
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from gauss import composite_gauss

for f in ("Inter-Regular.otf", "Inter-SemiBold.otf", "Inter-Bold.otf"):
    p = f"/usr/share/fonts/opentype/inter/{f}"
    if os.path.exists(p):
        fm.fontManager.addfont(p)

INK, BODY, MUTED, GRID = "#14213D", "#3D4A60", "#5B667A", "#D3D9E3"
ACCENT = "#B8500F"
H = {1: "#A9BCD8", 2: "#6F8FC6", 4: "#2B5BA8", 8: "#14213D"}

plt.rcParams.update({
    "font.family": "Inter", "font.size": 15, "text.color": BODY,
    "axes.edgecolor": GRID, "axes.labelcolor": BODY, "axes.linewidth": 1.2,
    "xtick.color": MUTED, "ytick.color": MUTED, "xtick.labelsize": 13, "ytick.labelsize": 13,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8, "grid.alpha": 0.7,
    "savefig.transparent": True, "figure.dpi": 100,
})
os.makedirs("results/slides", exist_ok=True)
C = 0.37
FUNCS = {
    "exp":   (lambda t: np.exp(3 * t), 0.0, 1.0, (np.exp(3) - 1) / 3),
    "kink":  (lambda t: np.abs(t - C), 0.0, 1.0, (C ** 2 + (1 - C) ** 2) / 2),
    "runge": (lambda t: 1 / (1 + 25 * t ** 2), -1.0, 1.0, 0.4 * np.arctan(5.0)),
    "sqrt":  (np.sqrt, 0.0, 1.0, 2 / 3),
}
FLOOR = 1e-16


def err(name, l, n):
    f, a, b, I = FUNCS[name]
    return max(abs(composite_gauss(f, a, b, l, n)[0] - I), FLOOR)


def sweep(name, Nmax=128, floor=FLOOR):
    out = {}
    for l in (1, 2, 4, 8):
        N = np.arange(1, Nmax // l + 1) * l
        out[l] = (N, np.maximum(np.array([err(name, l, k // l) for k in N]), floor))
    N = np.arange(1, Nmax + 1)
    out["p"] = (N, np.maximum(np.array([err(name, k, 1) for k in N]), floor))
    return out


def base(ax, ylabel=True):
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(1, 180); ax.set_ylim(3e-17, 30)
    ax.set_xticks([1, 2, 4, 8, 16, 32, 64, 128]); ax.set_xticklabels(["1", "2", "4", "8", "16", "32", "64", "128"])
    ax.set_yticks([1e0, 1e-4, 1e-8, 1e-12, 1e-16])
    ax.set_yticklabels(["1", "10⁻⁴", "10⁻⁸", "10⁻¹²", "10⁻¹⁶"])
    ax.minorticks_off()
    ax.set_xlabel("số lần tính hàm N")
    if ylabel:
        ax.set_ylabel("sai số tuyệt đối")
    ax.axvline(16, color=MUTED, ls=(0, (2, 3)), lw=1.2, zorder=0)
    ax.text(16, 12, " N = 16", color=MUTED, fontsize=12, va="center")


def draw_sweep(ax, curves, labels=True, label_at=None):
    for l in (1, 2, 4, 8):
        N, E = curves[l]
        ax.plot(N, E, color=H[l], lw=2.2, solid_capstyle="round")
        if labels and l < 8:
            i = -1 if label_at is None else label_at[l]
            ax.text(N[i] * 1.08, E[i] * (3 if l == 4 else 1), f"{l} điểm/đoạn", color=H[l] if l > 1 else "#7F95B8",
                    fontsize=13, fontweight="semibold", va="center")
    N, E = curves["p"]
    ax.plot(N, E, color=ACCENT, lw=3.2, solid_capstyle="round", zorder=5)


# ---------------------------------------------------------------- 1. smooth vs kink (two panels)
for name, title, fn in (("exp", "∫₀¹ e³ˣ dx — hàm trơn", "sweep_exp.png"),
                        ("kink", "∫₀¹ |x − 0,37| dx — có điểm gãy", "sweep_kink.png")):
    cv = sweep(name, floor=(1e-7 if name == "kink" else FLOOR))
    fig, ax = plt.subplots(figsize=(6.40, 4.32))
    base(ax)
    if name == "kink":
        ax.set_ylim(3e-8, 30); ax.set_yticks([1, 1e-2, 1e-4, 1e-6]); ax.set_yticklabels(["1", "10⁻²", "10⁻⁴", "10⁻⁶"])
    draw_sweep(ax, cv, labels=(name == "exp"), label_at={1: -1, 2: -1, 4: 7})
    if name == "exp":
        ax.text(1.15, 1e-11, "tăng số điểm\n(1 đoạn)", color=ACCENT, fontsize=13, fontweight="semibold")
        for tag, l, n in (("A", 16, 1), ("B", 4, 4), ("C", 2, 8)):
            e = err(name, l, n)
            ax.plot(16, max(e, 1e-16), "o", ms=9, mfc="white", mec=INK, mew=2, zorder=6)
            ax.text(13.2, max(e, 1e-16), tag, color=INK, fontsize=14, fontweight="bold", ha="right", va="center")
    else:
        N = np.array([2, 128]); ax.plot(N, 0.05 * N ** -2.0, color=INK, ls=(0, (5, 4)), lw=1.6)
        ax.text(2.3, 1.5e-3, "N⁻²", color=INK, fontsize=15, fontweight="bold")
        ax.text(1.15, 1.2e-6, "mọi cách gộp thành một dải,\nkhông ai vượt trội", color=MUTED, fontsize=13)
        ax.text(1.15, 1.6e-7, "cam: tăng số điểm · xanh: chia nhỏ", color=MUTED, fontsize=12)
    ax.set_title(title, loc="left", color=INK, fontsize=17, fontweight="semibold", pad=12)
    fig.tight_layout(); fig.savefig(f"results/slides/{fn}", dpi=250); plt.close(fig)

# ---------------------------------------------------------------- 2. error vs kink location
cs = np.linspace(0.0, 1.0, 1201)
def kink_err(l, n, c):
    v, _ = composite_gauss(lambda t: np.abs(t - c), 0, 1, l, n)
    return max(abs(v - (c ** 2 + (1 - c) ** 2) / 2), 1e-9)
fig, ax = plt.subplots(figsize=(6.72, 3.68))
for (l, n, lab, col, lw) in ((16, 1, "A · 16 × 1", ACCENT, 2.0), (2, 8, "C · 2 × 8", "#2B5BA8", 2.0)):
    E = [kink_err(l, n, c) for c in cs]
    ax.plot(cs, E, color=col, lw=lw, label=lab)
ax.set_yscale("log"); ax.set_ylim(5e-6, 6e-3); ax.set_xlim(0, 1)
ax.set_yticks([1e-5, 1e-4, 1e-3]); ax.set_yticklabels(["10⁻⁵", "10⁻⁴", "10⁻³"]); ax.minorticks_off()
ax.axvline(C, color=INK, lw=1.4, ls=(0, (2, 3)))
for l, n, col in ((16, 1, ACCENT), (2, 8, "#2B5BA8")):
    e = kink_err(l, n, C)
    ax.plot(C, e, "o", ms=9, mfc="white", mec=col, mew=2.2, zorder=6)
ax.text(C - 0.012, 4.2e-3, "c = 0,37", color=INK, fontsize=13, fontweight="semibold", ha="right")
ax.annotate("C: 2,5·10⁻⁵", (C, 2.5e-5), xytext=(0.47, 8e-6), color="#2B5BA8", fontsize=13, fontweight="semibold", bbox=dict(boxstyle="round,pad=0.3", fc="#FDFCF9", ec="none"), arrowprops=dict(arrowstyle="-", color="#2B5BA8", lw=1.2))
ax.annotate("A: 5,1·10⁻⁴", (C, 5.1e-4), xytext=(0.47, 2.0e-3), color=ACCENT, fontsize=13, fontweight="semibold", bbox=dict(boxstyle="round,pad=0.3", fc="#FDFCF9", ec="none"), arrowprops=dict(arrowstyle="-", color=ACCENT, lw=1.2))
ax.set_xlabel("vị trí điểm gãy c"); ax.set_ylabel("sai số (16 lần tính hàm)")
ax.legend(frameon=False, loc="lower left", bbox_to_anchor=(0, 1.0), fontsize=13, ncol=2)
fig.tight_layout(); fig.savefig("results/slides/kink_location.png", dpi=250); plt.close(fig)

# ---------------------------------------------------------------- 3. average over kink location
rng = np.random.default_rng(1); csr = rng.uniform(0, 1, 400)
Nl = [2, 4, 8, 16, 32, 64, 128]
fig, ax = plt.subplots(figsize=(5.92, 3.84))
for l in (1, 2, 4, 8):
    Ns = [N for N in Nl if N % l == 0 and N >= l]
    ax.plot(Ns, [np.mean([kink_err(l, N // l, c) for c in csr]) for N in Ns], "o-", color=H[l], lw=2, ms=6)
ax.plot(Nl, [np.mean([kink_err(N, 1, c) for c in csr]) for N in Nl], "o-", color=ACCENT, lw=3, ms=7)
ax.plot(Nl, [0.045 * N ** -2.0 for N in Nl], color=INK, ls=(0, (5, 4)), lw=1.6)
ax.text(20, 0.045 * 20 ** -2 * 0.15, "N⁻²", color=INK, fontsize=15, fontweight="bold")
ax.set_xscale("log"); ax.set_yscale("log"); ax.minorticks_off()
ax.set_xticks(Nl); ax.set_xticklabels([str(n) for n in Nl])
ax.set_yticks([1e-2, 1e-3, 1e-4, 1e-5, 1e-6]); ax.set_yticklabels(["10⁻²", "10⁻³", "10⁻⁴", "10⁻⁵", "10⁻⁶"])
ax.set_xlabel("số lần tính hàm N"); ax.set_ylabel("sai số trung bình theo c")
ax.text(2.2, 2.2e-6, "cam: tăng số điểm · xanh: chia nhỏ", color=MUTED, fontsize=12)
fig.tight_layout(); fig.savefig("results/slides/kink_average.png", dpi=250); plt.close(fig)

# ---------------------------------------------------------------- 4. extensions
for name, title, fn in (("runge", "1/(1 + 25x²) trên [−1, 1]", "sweep_runge.png"),
                        ("sqrt", "√x trên [0, 1]", "sweep_sqrt.png")):
    cv = sweep(name)
    fig, ax = plt.subplots(figsize=(6.08, 3.68))
    base(ax)
    draw_sweep(ax, cv, labels=False)
    if name == "runge":
        ax.text(1.2, 1e-12, "tăng số điểm (cam)\nvượt lên khi N > 30", color=ACCENT, fontsize=13, fontweight="semibold")
    else:
        ax.set_ylim(1e-9, 1); ax.set_yticks([1, 1e-2, 1e-4, 1e-6, 1e-8])
        ax.set_yticklabels(["1", "10⁻²", "10⁻⁴", "10⁻⁶", "10⁻⁸"])
        ax.texts[-1].set_position((16, 0.4))
        ax.text(1.15, 3e-8, "tăng số điểm: độ dốc −3", color=ACCENT, fontsize=13, fontweight="semibold")
        ax.text(1.15, 3e-7, "chia nhỏ: độ dốc −1,5", color="#2B5BA8", fontsize=13, fontweight="semibold")
    ax.set_title(title, loc="left", color=INK, fontsize=17, fontweight="semibold", pad=12)
    fig.tight_layout(); fig.savefig(f"results/slides/{fn}", dpi=250); plt.close(fig)
print("done")
