import pathlib
import math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Polygon

THUE = math.pi / (2 * math.sqrt(3))
rho0 = math.sqrt(3) / 2.0
r_step = 5.0 + 2.0 * math.sqrt(6.0)
delta30 = math.log(r_step)

def descartes(z1, r1, z2, r2, z3, r3):
    k1, k2, k3 = 1.0/r1, 1.0/r2, 1.0/r3
    k4 = k1 + k2 + k3 + 2.0*math.sqrt(k1*k2 + k2*k3 + k3*k1)
    r4 = 1.0/k4
    zc = (z1 + z2 + z3)/3.0
    w1, w2, w3 = z1 - zc, z2 - zc, z3 - zc
    s = k1*w1 + k2*w2 + k3*w3
    disc = np.sqrt(k1*k2*w1*w2 + k2*k3*w2*w3 + k3*k1*w3*w1)
    c1, c2 = zc + (s + 2.0*disc)/k4, zc + (s - 2.0*disc)/k4
    e1 = max(abs(abs(c1-z1)-(r4+r1)), abs(abs(c1-z2)-(r4+r2)), abs(abs(c1-z3)-(r4+r3)))
    e2 = max(abs(abs(c2-z1)-(r4+r1)), abs(abs(c2-z2)-(r4+r2)), abs(abs(c2-z3)-(r4+r3)))
    return (c1, r4) if e1 < e2 else (c2, r4)

def recurse_apoll(c1, c2, c3, depth):
    if depth == 0: return []
    c4 = descartes(c1[0], c1[1], c2[0], c2[1], c3[0], c3[1])
    res = [c4]
    if depth > 1:
        res += recurse_apoll(c1, c2, c4, depth - 1)
        res += recurse_apoll(c2, c3, c4, depth - 1)
        res += recurse_apoll(c3, c1, c4, depth - 1)
    return res

def circle_inter_area(R, d, r):
    if d >= R + r: return 0.0
    if d + r <= R: return math.pi * r * r
    if d + R <= r: return math.pi * R * R
    a1 = max(-1.0, min(1.0, (d*d + R*R - r*r)/(2*d*R)))
    a2 = max(-1.0, min(1.0, (d*d + r*r - R*R)/(2*d*r)))
    return R*R*math.acos(a1) + r*r*math.acos(a2) - 0.5*math.sqrt(max(0.0, (-d+R+r)*(d+R-r)*(d-R+r)*(d+R+r)))

wA = 1.0 + 0j
wB = np.exp(2j * math.pi / 3.0)
wC = r_step * np.exp(1j * math.pi / 3.0)
wD = r_step * np.exp(-1j * math.pi / 3.0)
tri1 = ((wA, rho0), (wB, rho0), (wC, rho0*r_step))
tri2 = ((wA, rho0), (wC, rho0*r_step), (wD, rho0*r_step))

# Depth-2 Euclidean [inf, avg, sup]
cell_d2 = [(wA, rho0)] + recurse_apoll(*tri1, 2) + recurse_apoll(*tri2, 2)
phis = np.linspace(0.0, delta30, 300, endpoint=False)
etas_d2 = []
for phi in phis:
    R = math.exp(phi)
    tot = 0.0
    for z, rad in cell_d2:
        cb = abs(z)
        rh = rad / cb
        k_in = math.floor((phi - math.log(cb*(1+rh)))/delta30)
        k_max = math.ceil((phi - math.log(cb*(1-rh)))/delta30)
        tot += 3*math.pi*(rh*cb)**2 * math.exp(2*k_in*delta30)/(1 - math.exp(-2*delta30))
        for k in range(k_in + 1, k_max + 1):
            Rk = cb * math.exp(k * delta30)
            tot += 3 * circle_inter_area(R, Rk, rh*Rk)
    etas_d2.append(tot / (math.pi * R * R))
etas_d2 = np.array(etas_d2)
print(f"Depth-2 Euclidean [inf, avg, sup]: [{etas_d2.min():.6f}, {etas_d2.mean():.6f}, {etas_d2.max():.6f}]")

# Exact rho where 2-arm crosses Thue:
from scipy.optimize import brentq
def f_cross(rho):
    S = 2*rho*rho/(1 - rho*rho)
    r = 0.5*(S + math.sqrt(S*S - 4))
    return -math.log(1 - rho*rho)/math.log(r) - THUE
rho_cross = brentq(f_cross, 0.99, 0.99999)
print(f"2-arm (2,0)_rho crosses Thue (0.9069) at rho = {rho_cross:.8f} (1 - rho = {1 - rho_cross:.3e})")

# ==============================================================================
# RENDER 4-PANEL PUBLICATION FIGURE
# ==============================================================================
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

fig, axes = plt.subplots(2, 2, figsize=(13, 11.5), dpi=160)
fig.suptitle(r"Packing $e^z$ Like Sphere Packing: Domain, Doyle Spirals, Tongues, & Apollonian Towers",
             fontsize=14, fontweight="bold", y=0.975, color="#f0f6fc")

# --- Panel 1: Domain z-plane (C / 2pi i Z) showing A2 optimal + 2-arm preimage tongues ---
ax = axes[0, 0]
ax.set_title(r"(A) Domain $z$-strip $\mathbb{C}/2\pi i\mathbb{Z}$: $A_2$ vs. $(2,0)_{0.98}$ Preimages", fontsize=11, pad=8)
# Draw strip boundaries Im(z) = -pi, pi
ax.axhline(math.pi, color="#f85149", ls="--", lw=1.2, alpha=0.85, label=r"Period cut $\mathrm{Im}(z)=\pm\pi$")
ax.axhline(-math.pi, color="#f85149", ls="--", lw=1.2, alpha=0.85)

# Plot A2 disks on left half (Re(z) < 0) at r = pi/2 (2 circles per circumference -> exact A2)
r_a2 = math.pi / 2.0
dx_a2 = r_a2 * math.sqrt(3)
for col in range(-5, 0):
    x = col * dx_a2 + 0.3
    y_shift = (col % 2) * r_a2
    for row in range(-2, 3):
        y = row * 2 * r_a2 + y_shift
        if -math.pi - r_a2 <= y <= math.pi + r_a2:
            c = Circle((x, y), r_a2, facecolor="#58a6ff", edgecolor="#a5d6ff", alpha=0.35, lw=1.0)
            ax.add_patch(c)

# Plot preimage of 2-arm Euclidean disks |e^z - w_0| <= rho*|w_0| on right half (rho = 0.98)
rho_demo = 0.98
S_d = 2*rho_demo**2/(1 - rho_demo**2)
r_d = 0.5*(S_d + math.sqrt(S_d**2 - 4))
delta_d = math.log(r_d)
# Contour of |e^(u+iv) - 1| = rho_demo => cos(v) = (e^u + (1-rho^2)e^-u)/2
us = np.linspace(math.log(1 - rho_demo) + 1e-6, math.log(1 + rho_demo) - 1e-6, 400)
cosv = np.clip(0.5*(np.exp(us) + (1 - rho_demo**2)*np.exp(-us)), -1.0, 1.0)
vs = np.arccos(cosv)
u_poly = np.concatenate([us, us[::-1]])
v_poly = np.concatenate([vs, -vs[::-1]])

colors_t = ["#3fb950", "#d29922"]
for k, u_off in enumerate([4.8, 4.8 + delta_d]):
    v_off = (k % 2) * (math.pi / 2.0)
    for m in [-1, 0, 1]:
        v_shift = v_off + m * math.pi
        if -1.8*math.pi <= v_shift <= 1.8*math.pi:
            pts = np.column_stack([u_poly + u_off, v_poly + v_shift])
            ax.add_patch(Polygon(pts, closed=True, facecolor=colors_t[k % 2], edgecolor="#e6edf3", alpha=0.45, lw=0.9))

ax.axvline(0.5, color="#8b949e", ls=":", lw=1.0)
ax.text(-4.5, 3.45, r"Flat $A_2$: $90.69\%$", color="#79c0ff", fontsize=9.5, ha="center")
ax.text(5.2, 3.45, r"$(2,0)_{0.98}$ tongues $\to 100\%$", color="#56d364", fontsize=9.5, ha="center")
ax.set_xlim(-8.5, 9.5)
ax.set_ylim(-4.2, 4.2)
ax.set_xlabel(r"$\mathrm{Re}(z) = \ln|w|$")
ax.set_ylabel(r"$\mathrm{Im}(z) = \arg(w)$")
ax.set_aspect("equal")

# --- Panel 2: (3, 0) Doyle Spiral + Depth-2 Apollonian-Exponential Tower in w = e^z ---
ax = axes[0, 1]
ax.set_title(r"(B) Image $w = e^z$: $(3,0)$ Doyle ($90.71\%$) + Depth-2 Tower ($97.13\%$)", fontsize=11, pad=8)
ins1_d1 = recurse_apoll(*tri1, 1)
ins2_d1 = recurse_apoll(*tri2, 1)
ins1_d2 = recurse_apoll(*tri1, 2)
ins2_d2 = recurse_apoll(*tri2, 2)
d1_set = ins1_d1 + ins2_d1
d2_only = [c for c in (ins1_d2 + ins2_d2) if c not in d1_set]

for k in [-2, -1, 0, 1]:
    sc = (r_step ** k) * np.exp(1j * k * math.pi / 3.0)
    for rot_i in range(3):
        rot = np.exp(2j * math.pi * rot_i / 3.0)
        # Primary
        z0 = wA * sc * rot
        rad0 = rho0 * (r_step ** k)
        if abs(z0) - rad0 < 14:
            ax.add_patch(Circle((z0.real, z0.imag), rad0, facecolor="#1f6feb", edgecolor="#79c0ff", alpha=0.55, lw=1.0))
        # Gen-1
        for z, rad in d1_set:
            zz, rr = z * sc * rot, rad * (r_step ** k)
            if abs(zz) - rr < 14:
                ax.add_patch(Circle((zz.real, zz.imag), rr, facecolor="#3fb950", edgecolor="#7ee787", alpha=0.72, lw=0.8))
        # Gen-2
        for z, rad in d2_only:
            zz, rr = z * sc * rot, rad * (r_step ** k)
            if abs(zz) - rr < 14:
                ax.add_patch(Circle((zz.real, zz.imag), rr, facecolor="#f0883e", edgecolor="#ffa657", alpha=0.85, lw=0.6))

ax.plot(0, 0, "o", color="#f85149", ms=3)
ax.set_xlim(-12, 12)
ax.set_ylim(-12, 12)
ax.set_xlabel(r"$\mathrm{Re}(e^z)$")
ax.set_ylabel(r"$\mathrm{Im}(e^z)$")
ax.set_aspect("equal")

# --- Panel 3: 2-Arm Exponential Packing (2, 0)_0.90 in w = e^z ---
ax = axes[1, 0]
rho_p3 = 0.90
S3 = 2*rho_p3**2/(1 - rho_p3**2)
r3 = 0.5*(S3 + math.sqrt(S3**2 - 4))
ax.set_title(r"(C) Single-Orbit 2-Arm $(2,0)_\rho$ ($\rho=0.90$, $r=8.41$; $\rho\to 1^- \Rightarrow \eta_{\mathrm{Haar}}\to 100\%$)", fontsize=10.5, pad=8)
pal = ["#bc8cff", "#58a6ff", "#3fb950", "#d29922", "#f778ba"]
for k in range(-2, 3):
    Rk = r3 ** k
    rk = rho_p3 * Rk
    ang0 = (k % 2) * (math.pi / 2.0)
    col = pal[(k + 2) % len(pal)]
    for sgn in [0, math.pi]:
        ang = ang0 + sgn
        cx, cy = Rk * math.cos(ang), Rk * math.sin(ang)
        if abs(Rk) - rk < 18:
            ax.add_patch(Circle((cx, cy), rk, facecolor=col, edgecolor="#e6edf3", alpha=0.50, lw=1.0))

ax.plot(0, 0, "o", color="#f85149", ms=3)
ax.set_xlim(-14, 14)
ax.set_ylim(-14, 14)
ax.set_xlabel(r"$\mathrm{Re}(e^z)$")
ax.set_ylabel(r"$\mathrm{Im}(e^z)$")
ax.set_aspect("equal")

# --- Panel 4: Exact Density Comparison Curve ---
ax = axes[1, 1]
ax.set_title(r"(D) Density vs. Parameter: Single-Orbit 2-Arm & Apollonian Tower", fontsize=11, pad=8)
# 2-arm density vs -log10(1 - rho)
eps_grid = np.logspace(-0.67, -6.5, 300)
# Start at golden ratio threshold rho* = 1/sqrt(phi) => 1 - rho* = 0.2138486
rho_star = (2.0 / (1.0 + math.sqrt(5))) ** 0.5
eps_grid = eps_grid[eps_grid <= (1.0 - rho_star)]
rhos = 1.0 - eps_grid
eta_2arm = []
for rh in rhos:
    S = 2*rh*rh/(1 - rh*rh)
    r = 0.5*(S + math.sqrt(S*S - 4))
    eta_2arm.append(-math.log(1 - rh*rh)/math.log(r))
x_vals = -np.log10(eps_grid)

ax.plot(x_vals, 100*np.array(eta_2arm), color="#bc8cff", lw=2.4, label=r"Single-orbit 2-arm $(2,0)_\rho$ ($\eta_{\mathrm{Haar}}$)")
ax.axhline(100*THUE, color="#f85149", ls="--", lw=1.4, label=r"Thue planar limit $\pi/(2\sqrt{3}) = 90.69\%$")
ax.axhline(100*0.9070898685, color="#58a6ff", ls=":", lw=1.4, label=r"Doyle $(3,0)$ exact $= 90.71\%$")
ax.axhline(100*0.9498812049, color="#3fb950", ls="-.", lw=1.4, label=r"$(3,0)$ Depth-1 (3 orbits) $= 94.99\%$")
ax.axhline(100*0.9712852293, color="#f0883e", ls="-.", lw=1.4, label=r"$(3,0)$ Depth-2 (9 orbits) $= 97.13\%$")
ax.scatter([-math.log10(1 - rho_star)], [100*0.906855993], color="#d29922", s=55, zorder=5, label=r"Golden ratio $\rho_* = \varphi^{-1/2}$")
ax.scatter([-math.log10(1 - rho_cross)], [100*THUE], color="#f85149", s=50, zorder=5)

ax.set_xlabel(r"$-\log_{10}(1 - \rho)$  (closeness of 2-arm disks to origin)")
ax.set_ylabel("Haar / log-average Euclidean density (%)")
ax.set_ylim(75, 101)
ax.grid(True, color="#21262d", lw=0.7)
ax.legend(loc="lower right", fontsize=8.5, facecolor="#161b22", edgecolor="#30363d")

plt.tight_layout(rect=[0, 0, 1, 0.955])
out_path = str(pathlib.Path(__file__).resolve().parent.parent / "figures" / "exp_z_packing.png")
plt.savefig(out_path, dpi=160)
print(f"Saved figure to {out_path}")
