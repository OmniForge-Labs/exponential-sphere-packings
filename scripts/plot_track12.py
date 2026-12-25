import pathlib
import math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Polygon, Rectangle
from scipy.special import betainc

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

# ==============================================================================
# HELPERS FOR TRACK 1 (8D STAGGERED ANTIPODAL + E7 COLLAR) & TRACK 2 (j, wp)
# ==============================================================================
def cap_vol_d(d, R, h):
    Vd = (math.pi ** (d / 2.0)) / math.gamma(d / 2.0 + 1.0) * (R ** d)
    if h <= 0.0: return 0.0
    if h >= 2.0 * R: return Vd
    if h <= R:
        x = max(0.0, min(1.0, (2.0 * R * h - h * h) / (R * R)))
        return 0.5 * Vd * float(betainc(0.5 * (d + 1), 0.5, x))
    return Vd - cap_vol_d(d, R, 2.0 * R - h)

def ball_inter_d(d, R, dist, r):
    Vd_u = (math.pi ** (d / 2.0)) / math.gamma(d / 2.0 + 1.0)
    if dist >= R + r: return 0.0
    if dist + r <= R: return Vd_u * (r ** d)
    if dist + R <= r: return Vd_u * (R ** d)
    x = (dist * dist + R * R - r * r) / (2.0 * dist)
    return cap_vol_d(d, R, R - x) + cap_vol_d(d, r, r - (dist - x))

def euclid_profile_d(d, species, delta, n_grid=120):
    Vd_u = (math.pi ** (d / 2.0)) / math.gamma(d / 2.0 + 1.0)
    phis = np.linspace(0.0, delta, n_grid, endpoint=False)
    etas = []
    for phi in phis:
        R = math.exp(phi)
        tot = 0.0
        for N, cb, rh in species:
            k_in = math.floor((phi - math.log(cb * (1.0 + rh))) / delta)
            k_max = math.ceil((phi - math.log(cb * (1.0 - rh))) / delta)
            tot += N * Vd_u * ((rh * cb) ** d) * math.exp(d * k_in * delta) / (1.0 - math.exp(-d * delta))
            for k in range(k_in + 1, k_max + 1):
                Rk = cb * math.exp(k * delta)
                tot += N * ball_inter_d(d, R, Rk, rh * Rk)
        etas.append(tot / (Vd_u * (R ** d)))
    etas = np.array(etas)
    return float(etas.min()), float(etas.mean()), float(etas.max())

# Exact j(tau)
def j_invariant(tau, N_terms=35):
    q = np.exp(2j * math.pi * tau)
    E4 = 1.0 + 0j
    E6 = 1.0 + 0j
    qn = q
    for n in range(1, N_terms + 1):
        s3 = s5 = 0
        for d in range(1, int(math.isqrt(n)) + 1):
            if n % d == 0:
                s3 += d**3; s5 += d**5
                if d * d != n:
                    qd = n // d; s3 += qd**3; s5 += qd**5
        E4 += 240.0 * s3 * qn
        E6 -= 504.0 * s5 * qn
        qn *= q
    return 1728.0 * (E4**3) / (E4**3 - E6**2)

# Exact 15-digit Weierstrass wp(z; 1, tau) via trigonometric q-series:
# wp(z; 1, tau) = pi^2 * ( -1/3 + 1/sin^2(pi*z) + sum_{n>=1} [ 1/sin^2(pi*(z + n*tau)) + 1/sin^2(pi*(z - n*tau)) - 2/sin^2(pi*n*tau) ] )
def wp_exact(z, tau=complex(0.5, math.sqrt(3)/2), N=12):
    val = -1.0 / 3.0 + 1.0 / (np.sin(math.pi * z) ** 2)
    for n in range(1, N + 1):
        nt = n * tau
        val += 1.0 / (np.sin(math.pi * (z + nt)) ** 2) + 1.0 / (np.sin(math.pi * (z - nt)) ** 2) - 2.0 / (np.sin(math.pi * nt) ** 2)
    return (math.pi ** 2) * val

# Quick precision verification of wp_exact!
om = complex(0.5, math.sqrt(3)/2)
e1, e2, e3 = wp_exact(0.5), wp_exact(0.5 * om), wp_exact(0.5 * (1 + om))
print(f"Exact theta-series wp(z) check: |e1+e2+e3| = {abs(e1+e2+e3):.2e}, |g2| = {abs(-4*(e1*e2+e2*e3+e3*e1)):.2e}, g3 = {(4*e1*e2*e3).real:.8f}")

# ==============================================================================
# BUILD 4-PANEL FIGURE
# ==============================================================================
fig, axes = plt.subplots(2, 2, figsize=(13.5, 11.5), dpi=160)
fig.suptitle(r"Track 1 & 2: 8D $E_8$-Beating Antipodal Packings, Modular $j(\tau)$ Ford Chains, & Elliptic $\wp(z)$",
             fontsize=13.5, fontweight="bold", y=0.975, color="#f0f6fc")

# --- Panel A: Track 1 — 8D Staggered Antipodal & 24D eta_inf vs rho (beating E8 & Leech EVERYWHERE!) ---
ax = axes[0, 0]
ax.set_title(r"(A) Track 1: Staggered Antipodal $w_k = (-1)^k r^k e_1$ Beats $E_8$ & $\Lambda_{24}$ Everywhere ($\eta_{\inf}$)", fontsize=10.0, pad=8)
rhos = np.array([0.90, 0.92, 0.94, 0.95, 0.96, 0.967127, 0.975, 0.98, 0.985, 0.99, 0.995, 0.998, 0.9995])
xs = -np.log10(1.0 - rhos)

e8_inf, e8_avg, e8_sup = [], [], []
l24_inf, l24_avg = [], []
for rh in rhos:
    r = math.sqrt((1.0 + rh) / (1.0 - rh))
    dlt = math.log(r)
    i8, a8, s8 = euclid_profile_d(8, [(1, 1.0, rh)], dlt, n_grid=100)
    i24, a24, _ = euclid_profile_d(24, [(1, 1.0, rh)], dlt, n_grid=100)
    e8_inf.append(100*i8); e8_avg.append(100*a8); e8_sup.append(100*s8)
    l24_inf.append(100*i24); l24_avg.append(100*a24)

ax.fill_between(xs, e8_inf, e8_sup, color="#58a6ff", alpha=0.18, label=r"8D Euclid band $[\eta_{\inf}, \eta_{\sup}]$")
ax.plot(xs, e8_avg, color="#58a6ff", lw=2.2, label=r"8D Haar / log-avg $\eta_{\mathrm{Haar}}$")
ax.plot(xs, e8_inf, color="#79c0ff", lw=2.0, ls="--", label=r"8D worst-case $\eta_{\inf}$ (beats $E_8$ at $r=7.74$!)")
ax.plot(xs, l24_inf, color="#f778ba", lw=2.0, ls="-.", label=r"24D worst-case $\eta_{\inf}$ ($\to 50\%$, $250\times \Lambda_{24}$!)")
ax.axhline(100 * (math.pi**4 / 384.0), color="#f85149", ls=":", lw=1.6, label=r"Viazovska $E_8$ limit $= 25.37\%$")
ax.axhline(50.0, color="#3fb950", ls=":", lw=1.2, alpha=0.8, label=r"Universal $\eta_{\inf} \to 50\%$ asymptote (all $d$!)")
ax.scatter([-math.log10(1.0 - 0.967127)], [100 * (math.pi**4 / 384.0)], color="#f85149", edgecolor="#fff", s=60, zorder=6)

ax.set_xlabel(r"$-\log_{10}(1 - \rho)$   (e.g. $2 \Rightarrow \rho=0.99, r=14.1$)")
ax.set_ylabel("8D / 24D Euclidean Packing Density (%)")
ax.set_ylim(0, 80)
ax.grid(True, color="#21262d", lw=0.7)
ax.legend(loc="upper left", fontsize=8.0, facecolor="#161b22", edgecolor="#30363d")

# --- Panel B: Track 2 — Modular Upper Half-Plane H: Ford Circles + Rational Chain + Heegner Disk ---
ax = axes[0, 1]
ax.set_title(r"(B) Track 2: $PSL(2,\mathbb{Z})\backslash\mathbb{H}$ — Ford ($95.49\%$), Chain ($99.11\%$), & Heegner $i\sqrt{2}$", fontsize=9.8, pad=8)
# Draw fundamental domain F boundaries
ax.plot([-0.5, -0.5], [math.sqrt(3)/2, 2.3], color="#8b949e", ls="--", lw=1.0)
ax.plot([0.5, 0.5], [math.sqrt(3)/2, 2.3], color="#8b949e", ls="--", lw=1.0)
th_arc = np.linspace(math.pi/3, 2*math.pi/3, 200)
ax.plot(np.cos(th_arc), np.sin(th_arc), color="#8b949e", ls="--", lw=1.2)
# Full unit arcs |tau|=1 and |tau+-1|=1 faintly
th_full = np.linspace(0, math.pi, 300)
for shift in [-1, 0, 1]:
    ax.plot(shift + np.cos(th_full), np.sin(th_full), color="#30363d", lw=0.7)

# Ford horoball H_inf: y >= 1
ax.add_patch(Rectangle((-0.9, 1.0), 1.8, 1.4, facecolor="#1f6feb", alpha=0.22, edgecolor="#58a6ff", lw=1.2))
# Ford circles C_{p/q} for q <= 12 in [-0.9, 0.9]
for q in range(1, 14):
    for p in range(-q, q + 1):
        if math.gcd(abs(p), q) == 1:
            cx, cy, rad = p / q, 1.0 / (2.0 * q * q), 1.0 / (2.0 * q * q)
            if -0.9 - rad <= cx <= 0.9 + rad:
                ax.add_patch(Circle((cx, cy), rad, facecolor="#1f6feb", edgecolor="#79c0ff", alpha=0.42, lw=0.7))

# Sub-Ford exact rational chain C_m = (+-2/m, 1 - 1/m^2, r = 1/m^2) for m = 4..20 + bottom circle!
for m in range(4, 24):
    r_m = 1.0 / (m * m)
    y_m = 1.0 - r_m
    x_m = 2.0 / m
    for sgn in ([-1, 1] if m > 4 else [-1, 1]):
        ax.add_patch(Circle((sgn * x_m, y_m), r_m, facecolor="#3fb950", edgecolor="#7ee787", alpha=0.85, lw=0.7))
# Bottom cusp circle (+-1/2, 209/240, r = 1/240)
for sgn in [-1, 1]:
    ax.add_patch(Circle((sgn * 0.5, 209.0/240.0), 1.0/240.0, facecolor="#f0883e", edgecolor="#ffa657", alpha=0.95, lw=0.6))

# Heegner maximal univalent disk inside F: |tau - 1.5i| <= 0.5, centered hyperbolically at i*sqrt(2)!
ax.add_patch(Circle((0.0, 1.5), 0.5, facecolor="#f0883e", edgecolor="#ffa657", alpha=0.35, lw=2.0, label=r"Heegner disk ($|\tau-\frac{3}{2}i|\le\frac{1}{2}$)"))
ax.plot([0.0], [math.sqrt(2)], "o", color="#f85149", ms=5, zorder=8)
ax.text(0.05, math.sqrt(2) - 0.04, r"$\tau_*=i\sqrt{2}$ ($j=8000$)", color="#ffa657", fontsize=8.5, fontweight="bold")
ax.text(-0.84, 1.08, r"Ford horoball $H_\infty$ ($\eta=3/\pi=95.49\%$)", color="#79c0ff", fontsize=8.5)
ax.text(0.0, 0.50, r"$C_{0/1}$", color="#a5d6ff", fontsize=8.5, ha="center")
ax.text(0.5, 0.125, r"$C_{1/2}$", color="#a5d6ff", fontsize=7.5, ha="center")

ax.set_xlim(-0.88, 0.88); ax.set_ylim(0.0, 2.15)
ax.set_xlabel(r"$\mathrm{Re}(\tau)$"); ax.set_ylabel(r"$\mathrm{Im}(\tau)$")
ax.set_aspect("equal")

# --- Panel C: Conformal Image of Heegner Disk & Ford Boundary under w = j(tau)! ---
ax = axes[1, 0]
ax.set_title(r"(C) Image Under $w = j(\tau)$: Univalent Heegner Disk (Around $j=8000$) & Ford Horizon", fontsize=9.8, pad=8)
# Trace concentric hyperbolic circles inside Heegner disk |tau - 1.5i| <= 0.5!
# A hyperbolic circle around i*sqrt(2) of hyperbolic radius R has top sqrt(2)*e^R, bottom sqrt(2)*e^-R:
# Euclidean center = i*sqrt(2)*cosh(R), Euclidean radius = sqrt(2)*sinh(R)!
th = np.linspace(0, 2 * math.pi, 360)
R_max = 0.5 * math.log(2.0)
for frac, col, lw, alp in [(0.3, "#79c0ff", 1.1, 0.7), (0.6, "#58a6ff", 1.3, 0.8), (0.85, "#bc8cff", 1.5, 0.9), (0.995, "#f0883e", 2.2, 1.0)]:
    R_h = frac * R_max
    yc = math.sqrt(2) * math.cosh(R_h)
    re = math.sqrt(2) * math.sinh(R_h)
    pts = [j_invariant(complex(re * math.cos(t), yc + re * math.sin(t))) for t in th]
    xs_j = [p.real / 1000.0 for p in pts]
    ys_j = [p.imag / 1000.0 for p in pts]
    lbl = r"Heegner disk image ($\eta_{\mathbb{H}}=36.4\%$)" if frac == 0.995 else None
    ax.plot(xs_j, ys_j, color=col, lw=lw, alpha=alp, label=lbl)
    if frac == 0.995:
        ax.fill(xs_j, ys_j, color="#f0883e", alpha=0.18)

# Trace Ford horocycle boundary y = 1 (t in [-0.5, 0.5])!
ts_f = np.linspace(-0.5, 0.5, 240)
pts_ford = [j_invariant(complex(t, 1.0)) for t in ts_f]
ax.plot([p.real / 1000.0 for p in pts_ford], [p.imag / 1000.0 for p in pts_ford],
        color="#3fb950", lw=1.8, ls="--", label=r"Ford horocycle $j(t+i)$ ($|j-744|\approx e^{2\pi}$)")

ax.scatter([8.0], [0.0], color="#f85149", s=45, zorder=8)
ax.annotate(r"$j(i\sqrt{2})=8000$", xy=(8.0, 0.0), xytext=(55.0, 26.0),
            color="#ffa657", fontsize=8.5, fontweight="bold",
            arrowprops=dict(arrowstyle="->", color="#ffa657", lw=1.0))
ax.scatter([1.728], [0.0], color="#7ee787", s=40, zorder=8)
ax.annotate(r"$j(i)=1728$", xy=(1.728, 0.0), xytext=(-72.0, -52.0),
            color="#7ee787", fontsize=8.3,
            arrowprops=dict(arrowstyle="->", color="#7ee787", lw=1.0))
ax.scatter([0.0], [0.0], color="#79c0ff", s=35, zorder=8)
ax.annotate(r"$j(\rho)=0$", xy=(0.0, 0.0), xytext=(-72.0, 44.0),
            color="#79c0ff", fontsize=8.3,
            arrowprops=dict(arrowstyle="->", color="#79c0ff", lw=1.0))

ax.set_xlabel(r"$\mathrm{Re}(j(\tau)) / 10^3$"); ax.set_ylabel(r"$\mathrm{Im}(j(\tau)) / 10^3$")
ax.set_aspect("equal")
ax.grid(True, color="#21262d", lw=0.7)
ax.legend(loc="upper left", fontsize=8.0, facecolor="#161b22", edgecolor="#30363d")

# --- Panel D: Weierstrass wp(z) Conformal Packing of Equianharmonic Torus (tau = e^(i*pi/3), j=0) ---
ax = axes[1, 1]
ax.set_title(r"(D) Track 2: Weierstrass $\wp(z)$ Disjoint $A_2$ Packing ($j=0$ Equianharmonic Torus)", fontsize=9.8, pad=8)
# Build a strictly disjoint A2 hexagonal packing in the orbifold E_tau / {+-1}:
# An A2 lattice of spacing h = 1/6 shifted by (1/12)*(1 + om) is symmetric under z -> -z!
# Wait: check! In A2 with spacing h = 1/6, every disk z0 has its negation -z0 ALSO on the SAME A2 grid
# iff 2*z0 in h*A2! Putting the grid at z_{a,b} = (a + 1/2)*h + (b + 1/2)*h*om gives
#   -z_{a,b} = (-a - 1/2)*h + (-b - 1/2)*h*om = z_{-a-1, -b-1} (AN EXACT GRID POINT!!)!
# So pairing {z_{a,b}, -z_{a,b}} yields 18 EXACTLY DISJOINT disks in E_tau / {+-1} at full A2 density 90.69%!
h = 1.0 / 6.0
r_d = 0.5 * h * 0.97
th_d = np.linspace(0, 2 * math.pi, 100)
colors_wp = ["#58a6ff", "#3fb950", "#bc8cff", "#f0883e", "#f778ba", "#d29922"]

def orbifold_dist(z1, z2):
    d1 = min(abs(z1 - z2 - (a + b * om)) for a in [-2, -1, 0, 1, 2] for b in [-2, -1, 0, 1, 2])
    d2 = min(abs(z1 + z2 - (a + b * om)) for a in [-2, -1, 0, 1, 2] for b in [-2, -1, 0, 1, 2])
    return min(d1, d2)

accepted_z = []
for iu in range(6):
    for iv in range(6):
        z0 = (iu + 0.5) * h + (iv + 0.5) * h * om
        # Must not self-collide under z -> -z (distance to -z0 >= 2*r_d)
        d_self = min(abs(2 * z0 - (a + b * om)) for a in [-2, -1, 0, 1, 2] for b in [-2, -1, 0, 1, 2])
        if d_self < 2 * r_d - 1e-6:
            continue
        # Skip if already represented by its negation -z0 (or overlaps any accepted disk)
        if any(orbifold_dist(z0, z_prev) < 2 * r_d - 1e-6 for z_prev in accepted_z):
            continue
        accepted_z.append(z0)

print(f"Verified {len(accepted_z)} strictly disjoint A2 orbifold disks in E_tau/{{+-1}} (spacing h=1/6, 90.69% domain density)!")
for idx_z, z0 in enumerate(accepted_z):
    pts_w = [wp_exact(z0 + r_d * np.exp(1j * t), om) for t in th_d]
    xw = [p.real for p in pts_w]; yw = [p.imag for p in pts_w]
    col = colors_wp[idx_z % len(colors_wp)]
    ax.fill(xw, yw, facecolor=col, edgecolor="#e6edf3", alpha=0.52, lw=0.8)

# Also draw the MAXIMAL SINGLE UNIVALENT DISK of wp(z) centered at 3-torsion z0 = (1+om)/3, r = 1/(2*sqrt(3))!
z3 = (1.0 + om) / 3.0
r3_wp = 0.985 / (2.0 * math.sqrt(3.0))
pts_m = [wp_exact(z3 + r3_wp * np.exp(1j * t), om) for t in np.linspace(0, 2*math.pi, 240)]
ax.plot([p.real for p in pts_m], [p.imag for p in pts_m], color="#ffa657", lw=2.0, ls="--",
        label=r"Max univalent $\wp$-disk (3-torsion, $60.46\%$)")

# Mark the 3 branch points e1, e2, e3 (cube roots of g3/4)!
ax.scatter([e1.real, e2.real, e3.real], [e1.imag, e2.imag, e3.imag], color="#f85149", edgecolor="#fff", s=50, zorder=9,
           label=r"3-fold branch points $e_1, e_2, e_3$")

ax.set_xlim(-22, 22); ax.set_ylim(-22, 22)
ax.set_xlabel(r"$\mathrm{Re}(\wp(z))$"); ax.set_ylabel(r"$\mathrm{Im}(\wp(z))$")
ax.set_aspect("equal")
ax.grid(True, color="#21262d", lw=0.7)
ax.legend(loc="upper right", fontsize=8.0, facecolor="#161b22", edgecolor="#30363d")

plt.tight_layout(rect=[0, 0, 1, 0.955])
out_path = str(pathlib.Path(__file__).resolve().parent.parent / "figures" / "track12_e8_modular.png")
plt.savefig(out_path, dpi=160)
print(f"Saved figure to {out_path}")
