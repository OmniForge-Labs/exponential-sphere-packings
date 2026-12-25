import math
import pathlib
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle

plt.rcParams.update({
    "figure.facecolor": "#0d1117",
    "axes.facecolor": "#0d1117",
    "axes.edgecolor": "#30363d",
    "axes.labelcolor": "#e6edf3",
    "xtick.color": "#8b949e",
    "ytick.color": "#8b949e",
    "text.color": "#e6edf3",
    "font.size": 10,
})

ZETA3 = 1.2020569031595943
ZETA5 = 1.0369277551433699
CATALAN_G = 0.9159655941772190
V0_TET = 1.0149416064096536

fig, axes = plt.subplots(2, 2, figsize=(13.5, 11.0), dpi=160)
fig.suptitle(r"The Four Normed Division Algebras ($\mathbb{R},\mathbb{C},\mathbb{H},\mathbb{O}$) in Hyperbolic Space: $\mathbb{H}^2 \to \mathbb{H}^3 \to \mathbb{H}^5 \to \mathbb{H}^9$",
             fontsize=13.5, fontweight="bold", y=0.975, color="#f0f6fc")

# --- Panel A: Division-Algebra Hyperbolic Horoball vs. Same-Dim Euclidean Lattice Records ---
ax = axes[0, 0]
ax.set_title(r"(A) Hyperbolic Horoball Packings vs. Best Euclidean Lattices ($d = 2, 3, 5, 9$)", fontsize=10.2, pad=8)
labels = [
    r"$\mathbb{R} \to \mathbb{H}^2$" + "\n" + r"$A_1$ ($\frac{3}{\pi}$)",
    r"$\mathbb{C} \to \mathbb{H}^3$" + "\n" + r"$\mathbb{Z}[i]$ ($\frac{3}{4G}$)",
    r"$\mathbb{C} \to \mathbb{H}^3$" + "\n" + r"$A_2$ ($\frac{\sqrt{3}}{2V_0}$)",
    r"$\mathbb{H} \to \mathbb{H}^5$" + "\n" + r"$D_4$ ($\frac{5}{7\zeta(3)}$)",
    r"$\mathbb{O} \to \mathbb{H}^9$" + "\n" + r"$E_8$ ($\frac{1}{4\zeta(5)}$)",
]
euclid_bench = [
    100 * math.pi / (2 * math.sqrt(3)),          # 2D A2 = 90.69%
    100 * math.pi / (3 * math.sqrt(2)),          # 3D FCC = 74.05%
    100 * math.pi / (3 * math.sqrt(2)),          # 3D FCC = 74.05%
    100 * (math.pi**2) / (15 * math.sqrt(2)),    # 5D D5 = 46.53%
    100 * (32 * math.pi**4 / 945) / (16 * math.sqrt(2)),  # 9D Lambda_9 = 14.58%
]
hyp_horo = [
    100 * 3.0 / math.pi,
    100 * 3.0 / (4.0 * CATALAN_G),
    100 * math.sqrt(3) / (2.0 * V0_TET),
    100 * 5.0 / (7.0 * ZETA3),
    100 * 1.0 / (4.0 * ZETA5),
]
hyp_sub = [99.111, 84.661, 87.881, 59.929, 24.147]

x = np.arange(len(labels))
w = 0.26
b1 = ax.bar(x - w, euclid_bench, w, color="#484f58", edgecolor="#8b949e", label="Best Euclidean lattice (same dim $d$)")
b2 = ax.bar(x,     hyp_horo,     w, color="#1f6feb", edgecolor="#79c0ff", label="Division-algebra Ford horoballs")
b3 = ax.bar(x + w, hyp_sub,      w, color="#3fb950", edgecolor="#7ee787", label="+ Sub-Ford rational Pell/chain towers")

for bi, bars in enumerate([b1, b2, b3]):
    for bar in bars:
        h = bar.get_height()
        # Slightly stagger heights when blue & green bars are nearly identical (H^5, H^9)
        y_off = 1.0 + (2.8 if (bi == 2 and h < 65) else 0.0)
        ax.text(bar.get_x() + bar.get_width()/2, h + y_off, f"{h:.1f}%", ha="center", va="bottom", fontsize=7.4)

ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=8.4)
ax.set_ylabel("Packing Density (%)")
ax.set_ylim(0, 114)
ax.grid(True, axis="y", color="#21262d", lw=0.7)
ax.legend(loc="upper right", fontsize=8.0, facecolor="#161b22", edgecolor="#30363d")

# --- Panel B: Ratio (Hyperbolic Horoball / Euclidean Lattice) Growth with Dimension ---
ax = axes[0, 1]
ax.set_title(r"(B) Hyperbolic Advantage Ratio $\eta_{\mathrm{hyp}} / \eta_{\mathrm{Euclid}}$ & Kissing Units", fontsize=10.2, pad=8)
dims_d = [2, 3, 5, 9]
ratios = [hyp_horo[0]/euclid_bench[0], hyp_horo[2]/euclid_bench[2], hyp_horo[3]/euclid_bench[3], hyp_horo[4]/euclid_bench[4]]
alg_names = [r"$\mathbb{R}$ ($A_1$, 2 units)", r"$\mathbb{C}$ ($A_2$, 6 units)", r"$\mathbb{H}$ ($D_4$, 24 units)", r"$\mathbb{O}$ ($E_8$, 240 units)"]

ax.plot(dims_d, ratios, "-o", color="#f0883e", lw=2.5, ms=8, markeredgecolor="#fff", label=r"Horoball / Euclidean ratio $\eta_{\mathrm{hyp}}/\eta_{\mathrm{Euclid}}$")
ax.axhline(1.0, color="#8b949e", ls="--", lw=1.0)
offsets = [(0.0, 0.06), (0.0, 0.07), (-0.1, 0.08), (-0.15, 0.05)]
has = ["left", "center", "center", "right"]
for dd, rr, nm, (dx, dy), ha in zip(dims_d, ratios, alg_names, offsets, has):
    ax.text(dd + dx, rr + dy, f"{rr:.2f}x\n{nm}", ha=ha, va="bottom", fontsize=8.5, color="#ffa657", fontweight="bold")

ax.set_xlabel(r"Ambient Hyperbolic Dimension $d = \dim(\mathbb{A}) + 1$")
ax.set_ylabel(r"Density Gain Factor ($\eta_{\mathrm{hyp}} / \eta_{\mathrm{Euclid}}$)")
ax.set_xlim(1.3, 9.8); ax.set_ylim(0.92, 1.88)
ax.set_xticks(dims_d)
ax.grid(True, color="#21262d", lw=0.7)
ax.legend(loc="upper left", fontsize=8.5, facecolor="#161b22", edgecolor="#30363d")

# --- Panel C: Universal Covering-Radius 1/sqrt(2) Pell Tower Shared by Z[i] (H3), D4 (H5), E8 (H9) ---
ax = axes[1, 0]
ax.set_title(r"(C) Universal Deep-Hole Pell Tower ($R_{\mathrm{cov}}^2 = \frac{1}{2}$ in $\mathbb{Z}[i]\,/\,D_4\,/\,E_8$)", fontsize=10.0, pad=8)
sq2 = math.sqrt(2.0)
ax.add_patch(Rectangle((-0.05, 1.0), 1.55, 0.35, facecolor="#1f6feb", alpha=0.22, edgecolor="#58a6ff", lw=1.2))
ax.text(1.0/sq2, 1.13, r"Horoball $H_\infty = \{t \geq 1\}$ ($\mathbb{H}^3, \mathbb{H}^5, \mathbb{H}^9$)", color="#79c0ff", ha="center", fontsize=9.0)

th = np.linspace(0, math.pi, 300)
for s0 in [0.0, sq2]:
    ax.plot(s0 + np.cos(th), np.sin(th), color="#8b949e", ls="--", lw=1.2)
    ax.add_patch(Circle((s0, 0.5), 0.5, facecolor="#1f6feb", edgecolor="#79c0ff", alpha=0.35, lw=0.9))

# Universal Pell tower balls along deep-hole axis s = 1/sqrt(2)
ax.add_patch(Circle((1/sq2, 7/8), 1/8, facecolor="#f0883e", edgecolor="#fff", alpha=0.88, lw=1.0, label=r"Gen-1: $t=\frac{7}{8}, r=\frac{1}{8}$"))
ax.add_patch(Circle((1/sq2, 41/56), 1/56, facecolor="#bc8cff", edgecolor="#fff", alpha=0.92, lw=0.9, label=r"Gen-2: $t=\frac{41}{56}, r=\frac{1}{56}$"))
ax.add_patch(Circle((1/sq2, 239/336), 1/336, facecolor="#f778ba", edgecolor="#fff", alpha=0.95, lw=0.7, label=r"Gen-3: $t=\frac{239}{336}, r=\frac{1}{336}$"))
# Also show an edge-midpoint sphere at s = 0.5 (projected distance 1/2 from 0)
ax.add_patch(Circle((0.5, 15/16), 1/16, facecolor="#3fb950", edgecolor="#7ee787", alpha=0.85, lw=0.8, label=r"Edge: $t=\frac{15}{16}, r=\frac{1}{16}$"))
ax.add_patch(Circle((sq2 - 0.5, 15/16), 1/16, facecolor="#3fb950", edgecolor="#7ee787", alpha=0.85, lw=0.8))

ax.annotate(r"3 deep holes/cell ($D_4$, $\mathbb{H}^5$)" + "\n" + r"135 deep holes/cell ($E_8$, $\mathbb{H}^9$)",
            xy=(1/sq2, 7/8), xytext=(0.12, 0.25),
            color="#ffa657", fontsize=8.3, fontweight="bold",
            arrowprops=dict(arrowstyle="->", color="#ffa657", lw=1.0))
ax.set_xlim(-0.05, sq2 + 0.05); ax.set_ylim(0.0, 1.30)
ax.set_xlabel(r"Cross-section through lattice point & deep hole ($s = 1/\sqrt{2}$)")
ax.set_ylabel(r"Hyperbolic height $t$")
ax.set_aspect("equal")
ax.legend(loc="lower right", fontsize=8.0, facecolor="#161b22", edgecolor="#30363d")

# --- Panel D: Odd-Zeta & L-Value Signature of the Four Division Algebras ---
ax = axes[1, 1]
ax.set_title(r"(D) Radial Volume Kernel $(1 - |z|^2)^{-n/2}$ Over Voronoi Cells", fontsize=10.2, pad=8)
rs = np.linspace(0.0, 0.707, 300)
ax.plot(rs, (1 - rs**2)**(-0.5), color="#58a6ff", lw=2.2, label=r"$\mathbb{H}^2$ ($n=1$, $A_1$, $\pi/3$): $(1-r^2)^{-1/2}$")
ax.plot(rs, (1 - rs**2)**(-1.0), color="#3fb950", lw=2.2, label=r"$\mathbb{H}^3$ ($n=2$, $\mathbb{Z}[i]/A_2$, $G, V_0$): $(1-r^2)^{-1}$")
ax.plot(rs, (1 - rs**2)**(-2.0), color="#f0883e", lw=2.2, label=r"$\mathbb{H}^5$ ($n=4$, $D_4$, $\frac{7}{40}\zeta(3)$): $(1-r^2)^{-2}$")
ax.plot(rs, (1 - rs**2)**(-4.0), color="#bc8cff", lw=2.2, label=r"$\mathbb{H}^9$ ($n=8$, $E_8$, $\frac{1}{32}\zeta(5)$): $(1-r^2)^{-4}$")
ax.axvline(0.5, color="#8b949e", ls=":", lw=1.0, label=r"Packing radius $r = 1/2$ (edge midpoint)")
ax.axvline(1/math.sqrt(2), color="#f85149", ls="--", lw=1.2, label=r"Covering radius $r = 1/\sqrt{2}$ (deep hole)")

ax.set_xlabel(r"Euclidean distance $|z|$ from lattice point inside Voronoi cell")
ax.set_ylabel(r"Hyperbolic excess factor $(1 - |z|^2)^{-n/2}$")
ax.set_ylim(0.8, 16.8)
ax.grid(True, color="#21262d", lw=0.7)
ax.legend(loc="upper left", fontsize=8.0, facecolor="#161b22", edgecolor="#30363d")

plt.tight_layout(rect=[0, 0, 1, 0.955])
out_path = str(pathlib.Path(__file__).resolve().parent.parent / "figures" / "division_algebra_hyperbolic.png")
plt.savefig(out_path, dpi=160)
print(f"Saved figure to {out_path}")
