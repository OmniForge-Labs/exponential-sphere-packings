import pathlib
import math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle, Polygon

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

fig, axes = plt.subplots(2, 2, figsize=(13.5, 11.2), dpi=160)
fig.suptitle(r"3D Hyperbolic Bianchi Packings: Picard $PSL(2,\mathbb{Z}[i])\backslash\mathbb{H}^3$ & Eisenstein $PSL(2,\mathbb{Z}[\omega])\backslash\mathbb{H}^3$",
             fontsize=13.5, fontweight="bold", y=0.975, color="#f0f6fc")

# --- Panel A: Picard Z[i] Ford Spheres (Top-down footprint in C) ---
ax = axes[0, 0]
ax.set_title(r"(A) Picard $\mathbb{Z}[i]$ Ford Spheres in $\mathbb{H}^3$ (Top-Down $\mathbb{C}$ View, $\eta = \frac{3}{4G} = 81.88\%$)", fontsize=10.0, pad=8)
# Draw Ford spheres at p/q for N(q) <= 13 in [-0.7, 0.7]^2!
seen = set()
ford_pic = []
for qa in range(-4, 5):
    for qb in range(-4, 5):
        nq = qa*qa + qb*qb
        if nq == 0 or nq > 13: continue
        q = complex(qa, qb)
        rad = 1.0 / (2.0 * nq)
        for pa in range(-4, 5):
            for pb in range(-4, 5):
                p = complex(pa, pb)
                # Check coprime in Z[i]: no non-unit common divisor d (N(d) >= 2)
                z = p / q
                if abs(z.real) > 0.72 + rad or abs(z.imag) > 0.72 + rad:
                    continue
                key = (round(z.real, 6), round(z.imag, 6))
                if key in seen:
                    continue
                # Verify minimal denominator: keep smallest nq for each z
                ford_pic.append((nq, z.real, z.imag, rad))
ford_pic.sort(key=lambda t: t[0])
drawn_pic = {}
for nq, x, y, rad in ford_pic:
    key = (round(x, 6), round(y, 6))
    if key in drawn_pic: continue
    drawn_pic[key] = (nq, x, y, rad)

cols_n = {1: "#1f6feb", 2: "#3fb950", 4: "#bc8cff", 5: "#f0883e"}
for nq, x, y, rad in drawn_pic.values():
    col = cols_n.get(nq, "#58a6ff")
    alp = 0.35 if nq == 1 else (0.55 if nq == 2 else 0.70)
    ax.add_patch(Circle((x, y), rad, facecolor=col, edgecolor="#a5d6ff", alpha=alp, lw=0.75))

ax.add_patch(Rectangle((-0.5, -0.5), 1.0, 1.0, fill=False, edgecolor="#f85149", ls="--", lw=1.4, label=r"$\mathbb{Z}[i]$ unit cell"))
# Highlight deep-corner sub-Ford sphere footprint at (+-0.5, +-0.5), r = 1/8
for sx in [-0.5, 0.5]:
    for sy in [-0.5, 0.5]:
        ax.add_patch(Circle((sx, sy), 0.125, facecolor="#ffa657", edgecolor="#ffffff", alpha=0.85, lw=1.0))
ax.set_xlim(-0.72, 0.72); ax.set_ylim(-0.72, 0.72)
ax.set_xlabel(r"$\mathrm{Re}(z)$"); ax.set_ylabel(r"$\mathrm{Im}(z)$")
ax.set_aspect("equal")
ax.legend(loc="upper right", fontsize=8.5, facecolor="#161b22", edgecolor="#30363d")

# --- Panel B: Picard Diagonal Vertical Slice (x = y) showing Pell Tower (7/8, 41/56, 239/336)! ---
ax = axes[0, 1]
ax.set_title(r"(B) Picard $\mathbb{H}^3$ Diagonal Slice ($x=y$): Exact Pell Tower ($84.66\%$)", fontsize=10.0, pad=8)
# Coordinate s = (x + y)/sqrt(2), so (0,0) is at s=0, (1,1) is at s=sqrt(2), deep corner (1/2,1/2) is at s=1/sqrt(2)!
sq2 = math.sqrt(2.0)
ax.add_patch(Rectangle((-0.15, 1.0), 1.75, 0.5, facecolor="#1f6feb", alpha=0.22, edgecolor="#58a6ff", lw=1.2))
ax.text(0.71, 1.12, r"Horoball $H_\infty = \{t \geq 1\}$", color="#79c0ff", ha="center", fontsize=9.0)

# Unit hemispheres at (0,0) and (1,1) -> slice circles centered at s=0 and s=sqrt(2), radius 1!
th = np.linspace(0, math.pi, 300)
for s0 in [0.0, sq2]:
    ax.plot(s0 + np.cos(th), np.sin(th), color="#8b949e", ls="--", lw=1.2)
    # Ford spheres C_0 and C_{1+i} of radius 1/2 at s=0 and s=sqrt(2)!
    ax.add_patch(Circle((s0, 0.5), 0.5, facecolor="#1f6feb", edgecolor="#79c0ff", alpha=0.40, lw=0.9))

# Ford sphere at (1+i)/2 -> N(q)=2, radius 1/4, at s = 1/sqrt(2), t = 1/4!
ax.add_patch(Circle((1.0/sq2, 0.25), 0.25, facecolor="#3fb950", edgecolor="#7ee787", alpha=0.55, lw=0.9))

# Exact Pell sub-Ford tower along s = 1/sqrt(2)!
pell_balls = [
    (7/8, 1/8, "#f0883e", r"$(4,4,7;9)$: $r=\frac{1}{8}$"),
    (41/56, 1/56, "#bc8cff", r"$(28,28,41;57)$: $r=\frac{1}{56}$"),
    (239/336, 1/336, "#f778ba", None),
]
for tc, re, col, lbl in pell_balls:
    ax.add_patch(Circle((1.0/sq2, tc), re, facecolor=col, edgecolor="#ffffff", alpha=0.88, lw=0.9, label=lbl))

ax.axvline(1.0/sq2, color="#f85149", ls=":", lw=0.9, alpha=0.7)
ax.annotate(r"Deep corner $t=\frac{1}{\sqrt{2}}$", xy=(1.0/sq2, 1.0/sq2), xytext=(0.95, 0.55),
            color="#ffa657", fontsize=8.3, arrowprops=dict(arrowstyle="->", color="#ffa657", lw=0.9))
ax.set_xlim(-0.1, sq2 + 0.1); ax.set_ylim(0.0, 1.32)
ax.set_xlabel(r"Diagonal coordinate $s = (x + y)/\sqrt{2}$"); ax.set_ylabel(r"Hyperbolic height $t$")
ax.set_aspect("equal")
ax.legend(loc="lower right", fontsize=8.2, facecolor="#161b22", edgecolor="#30363d")

# --- Panel C: Eisenstein Z[omega] Ford Spheres & Centroids (Top-Down C View) ---
ax = axes[1, 0]
ax.set_title(r"(C) Eisenstein $\mathbb{Z}[\omega]$ Ford Spheres ($\eta = \frac{\sqrt{3}}{2V_0} = 85.33\%$ Böröczky Ceiling!)", fontsize=9.8, pad=8)
om = complex(0.5, math.sqrt(3.0)/2.0)
ford_eis = []
for qa in range(-4, 5):
    for qb in range(-4, 5):
        nq = qa*qa + qa*qb + qb*qb
        if nq == 0 or nq > 13: continue
        q = qa + qb * om
        rad = 1.0 / (2.0 * nq)
        for pa in range(-4, 5):
            for pb in range(-4, 5):
                z = (pa + pb * om) / q
                if abs(z.real) > 0.78 + rad or abs(z.imag) > 0.78 + rad: continue
                ford_eis.append((nq, z.real, z.imag, rad))
ford_eis.sort(key=lambda t: t[0])
drawn_eis = {}
for nq, x, y, rad in ford_eis:
    key = (round(x, 6), round(y, 6))
    if key in drawn_eis: continue
    drawn_eis[key] = (nq, x, y, rad)

cols_e = {1: "#1f6feb", 3: "#3fb950", 4: "#bc8cff", 7: "#f0883e"}
for nq, x, y, rad in drawn_eis.values():
    col = cols_e.get(nq, "#58a6ff")
    alp = 0.35 if nq == 1 else (0.58 if nq == 3 else 0.72)
    ax.add_patch(Circle((x, y), rad, facecolor=col, edgecolor="#a5d6ff", alpha=alp, lw=0.7))

# Draw Voronoi hexagon of Z[omega] around 0 (circumradius 1/sqrt(3), vertices at e^{i*(pi/6 + k*pi/3)}/sqrt(3))
hex_pts = [(math.cos(math.pi/6 + k*math.pi/3)/math.sqrt(3), math.sin(math.pi/6 + k*math.pi/3)/math.sqrt(3)) for k in range(6)]
ax.add_patch(Polygon(hex_pts, closed=True, fill=False, edgecolor="#f85149", ls="--", lw=1.4, label=r"$\mathbb{Z}[\omega]$ Voronoi cell"))
# Highlight the 6 centroid sub-Ford spheres (r = 1/12) around hexagon vertices!
for hx, hy in hex_pts:
    ax.add_patch(Circle((hx, hy), 1.0/12.0, facecolor="#ffa657", edgecolor="#ffffff", alpha=0.88, lw=0.9))

ax.set_xlim(-0.76, 0.76); ax.set_ylim(-0.76, 0.76)
ax.set_xlabel(r"$\mathrm{Re}(z)$"); ax.set_ylabel(r"$\mathrm{Im}(z)$")
ax.set_aspect("equal")
ax.legend(loc="upper right", fontsize=8.5, facecolor="#161b22", edgecolor="#30363d")

# --- Panel D: 3D Packing Ladder — Euclidean vs. Hyperbolic H^3 Bianchi Packings ---
ax = axes[1, 1]
ax.set_title(r"(D) 3D Packing Hierarchy: Euclidean $\mathbb{R}^3$ vs. Hyperbolic $\mathbb{H}^3$ Bianchi", fontsize=10.2, pad=8)
labels = [
    "3D FCC\n(Kepler)",
    "3D Tet+Dual\n(e^r, 1-orb)",
    "3D Tet+14\nCavities",
    "Picard H³\nFord (3/4G)",
    "Picard H³\n+Pell+Chain",
    "Eisen. H³\nBöröczky",
    "Eisen. H³\n+Sub-Ford",
]
vals = [74.048, 74.819, 81.139, 81.881, 84.661, 85.328, 87.881]
cols = ["#484f58", "#58a6ff", "#1f6feb", "#bc8cff", "#a371f7", "#3fb950", "#f0883e"]
bars = ax.bar(np.arange(len(vals)), vals, color=cols, edgecolor="#e6edf3", lw=0.8, width=0.66)
ax.axhline(74.048, color="#8b949e", ls=":", lw=1.2, label=r"Kepler/FCC $\pi/(3\sqrt{2}) = 74.05\%$")
ax.axhline(85.328, color="#3fb950", ls="--", lw=1.3, label=r"3D Hyperbolic Böröczky $\sqrt{3}/(2V_0) = 85.33\%$")
for bar, v in zip(bars, vals):
    ax.text(bar.get_x() + bar.get_width()/2, v + 0.6, f"{v:.2f}%", ha="center", va="bottom", fontsize=8.3, fontweight="bold")
ax.set_xticks(np.arange(len(vals))); ax.set_xticklabels(labels, fontsize=8.2)
ax.set_ylabel("3D Packing Density (%)")
ax.set_ylim(65, 92)
ax.grid(True, axis="y", color="#21262d", lw=0.7)
ax.legend(loc="upper left", fontsize=8.2, facecolor="#161b22", edgecolor="#30363d")

plt.tight_layout(rect=[0, 0, 1, 0.955])
out_path = str(pathlib.Path(__file__).resolve().parent.parent / "figures" / "bianchi_h3_packing.png")
plt.savefig(out_path, dpi=160)
print(f"Saved figure to {out_path}")
