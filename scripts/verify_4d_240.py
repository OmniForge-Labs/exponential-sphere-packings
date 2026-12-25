import math
import numpy as np
from itertools import product
from scipy.special import betainc
from scipy.optimize import least_squares

BENCH_4D = (math.pi ** 2) / 16.0

def cap_vol_d(d, R, h):
    Vd = (math.pi ** (d / 2.0)) / math.gamma(d / 2.0 + 1.0) * (R ** d)
    if h <= 0.0: return 0.0
    if h >= 2.0 * R: return Vd
    if h <= R:
        x = max(0.0, min(1.0, (2.0 * R * h - h * h) / (R * R)))
        return 0.5 * Vd * float(betainc(0.5 * (d + 1), 0.5, x))
    return Vd - cap_vol_d(d, R, 2.0 * R - h)

def ball_inter_vol_d(d, R, dist, r):
    Vd_unit = (math.pi ** (d / 2.0)) / math.gamma(d / 2.0 + 1.0)
    if dist >= R + r: return 0.0
    if dist + r <= R: return Vd_unit * (r ** d)
    if dist + R <= r: return Vd_unit * (R ** d)
    x = (dist * dist + R * R - r * r) / (2.0 * dist)
    return cap_vol_d(d, R, R - x) + cap_vol_d(d, r, r - (dist - x))

def exact_euclid_profile_d(d, species, delta, n_grid=250):
    Vd_unit = (math.pi ** (d / 2.0)) / math.gamma(d / 2.0 + 1.0)
    phis = np.linspace(0.0, delta, n_grid, endpoint=False)
    etas = []
    for phi in phis:
        R = math.exp(phi)
        tot = 0.0
        for N, cb, rh in species:
            k_in = math.floor((phi - math.log(cb * (1.0 + rh))) / delta)
            k_max = math.ceil((phi - math.log(cb * (1.0 - rh))) / delta)
            tot += N * Vd_unit * ((rh * cb) ** d) * math.exp(d * k_in * delta) / (1.0 - math.exp(-d * delta))
            for k in range(k_in + 1, k_max + 1):
                Rk = cb * math.exp(k * delta)
                tot += N * ball_inter_vol_d(d, R, Rk, rh * Rk)
        etas.append(tot / (Vd_unit * (R ** d)))
    etas = np.array(etas)
    return float(etas.min()), float(etas.mean()), float(etas.max())

def haar4(rho):
    return -0.5 * math.log(1.0 - rho * rho) - 0.5 * rho * rho

def qmul(q1, q2):
    a1,b1,c1,d1 = q1; a2,b2,c2,d2 = q2
    return np.array([a1*a2-b1*b2-c1*c2-d1*d2, a1*b2+b1*a2+c1*d2-d1*c2,
                     a1*c2-b1*d2+c1*a2+d1*b2, a1*d2+b1*c2-c1*b2+d1*a2])

r4 = (1.0 + 2.0 * math.sqrt(2.0) + 2.0 * (2.0 ** 0.25)) / 3.0
delta4 = math.log(r4)
q8 = np.vstack([np.eye(4), -np.eye(4)])
hurwitz = np.array(list(q8) + [np.array(s) for s in product([-0.5, 0.5], repeat=4)], dtype=float)
q_d24 = np.array([1.0, 1.0, 0.0, 0.0]) / math.sqrt(2.0)
hurwitz_dual = np.array([qmul(q_d24, q) for q in hurwitz])

# 1. Exact Octahedral pocket (24/shell, along dual ray, sandwiched between k=-1 and k=+1!):
# Lower bound from k=-1: 1.5 / r4; Upper bound from k=+1: 0.5 * r4
c_oct = 0.5 * (0.5 * r4 + 1.5 / r4)
s_oct = 0.5 * (0.5 * r4 - 1.5 / r4)
rho_oct = s_oct / c_oct
print(f"4D Octahedral pocket (24/shell): c={c_oct:.6f}, s={s_oct:.6f}, rho={rho_oct:.6f}")

# 2. 96 Edge-midpoint pockets (96/shell, between shell 0 and shell 1):
edges_24 = []
for i in range(24):
    for j in range(i + 1, 24):
        if abs(np.dot(hurwitz[i], hurwitz[j]) - 0.5) < 1e-8:
            mid = hurwitz[i] + hurwitz[j]
            edges_24.append(mid / np.linalg.norm(mid))
edges_24 = np.array(edges_24)
# Wait: check 96 triangular-face centers of 24-cell too (96 triangles in a 24-cell)!
tris_24 = []
for i in range(24):
    for j in range(i + 1, 24):
        if abs(np.dot(hurwitz[i], hurwitz[j]) - 0.5) < 1e-8:
            for k in range(j + 1, 24):
                if abs(np.dot(hurwitz[i], hurwitz[k]) - 0.5) < 1e-8 and abs(np.dot(hurwitz[j], hurwitz[k]) - 0.5) < 1e-8:
                    tri = hurwitz[i] + hurwitz[j] + hurwitz[k]
                    tris_24.append(tri / np.linalg.norm(tri))
tris_24 = np.array(tris_24)
print(f"Found {len(edges_24)} edge midpoints and {len(tris_24)} triangle centers on 24-cell.")

# Triangle center max dot with hurwitz and hurwitz_dual:
dt0 = float(np.max(tris_24[0] @ hurwitz.T))
dt1 = float(np.max(tris_24[0] @ hurwitz_dual.T))
print(f"Triangle center max dot: with 2T = {dt0:.6f} (sqrt(2/3)={math.sqrt(2/3):.6f}), with 2T_dual = {dt1:.6f} (sqrt(3)/2={math.sqrt(3)/2:.6f})")

# Solve triangle-center pocket (tangent to 3 balls of shell 0 + 2 balls of shell 1!):
def res_tri(x):
    c, s = x
    return [
        math.sqrt(c*c - 2*dt0*c + 1.0) - (s + 0.5),
        math.sqrt(c*c - 2*dt1*r4*c + r4*r4) - (s + 0.5*r4),
    ]
sol_t = least_squares(res_tri, [math.sqrt(r4), 0.15*math.sqrt(r4)], bounds=([0.5, 1e-6], [r4, r4]))
c_tri, s_tri = sol_t.x
rho_tri = s_tri / c_tri
print(f"4D Triangle-center pocket (96/shell): c={c_tri:.6f}, s={s_tri:.6f}, rho={rho_tri:.6f}")

# Edge-center pocket (tangent to 2 balls of shell 0 + 3 balls of shell 1!):
de0 = float(np.max(edges_24[0] @ hurwitz.T))
de1 = float(np.max(edges_24[0] @ hurwitz_dual.T))
def res_edge(x):
    c, s = x
    return [
        math.sqrt(c*c - 2*de0*c + 1.0) - (s + 0.5),
        math.sqrt(c*c - 2*de1*r4*c + r4*r4) - (s + 0.5*r4),
    ]
sol_e = least_squares(res_edge, [math.sqrt(r4), 0.15*math.sqrt(r4)], bounds=([0.5, 1e-6], [r4, r4]))
c_edg, s_edg = sol_e.x
rho_edg = s_edg / c_edg
print(f"4D Edge-center pocket (96/shell):     c={c_edg:.6f}, s={s_edg:.6f}, rho={rho_edg:.6f}")
print(f"Inversion symmetry check: rho_tri == rho_edg? diff = {abs(rho_tri - rho_edg):.2e}")

# Exhaustive overlap check across shells k=-1, 0, 1 for:
# (a) 24-cell + 24 Oct-pocket
# (b) 24-cell + 24 Oct-pocket + 96 Edge + 96 Tri
def check_4d_combo(use_oct, use_edg, use_tri):
    balls = []
    for k in [-1, 0, 1]:
        rk = r4 ** k
        P = hurwitz if (k % 2 == 0) else hurwitz_dual
        D = hurwitz_dual if (k % 2 == 0) else hurwitz
        E = edges_24 if (k % 2 == 0) else np.array([qmul(q_d24, e) for e in edges_24])
        T = tris_24 if (k % 2 == 0) else np.array([qmul(q_d24, t) for t in tris_24])
        for p in P: balls.append((rk * p, 0.5 * rk, f"P{k}"))
        if use_oct:
            for d in D: balls.append((rk * c_oct * d, rk * s_oct, f"O{k}"))
        if use_edg:
            for e in E: balls.append((rk * c_edg * e, rk * s_edg, f"E{k}"))
        if use_tri:
            for t in T: balls.append((rk * c_tri * t, rk * s_tri, f"T{k}"))
    # Vectorized pairwise distance check!
    C = np.array([b[0] for b in balls])
    R = np.array([b[1] for b in balls])
    diff = C[:, None, :] - C[None, :, :]
    dist = np.linalg.norm(diff, axis=-1)
    rsum = R[:, None] + R[None, :]
    rmin = np.minimum(R[:, None], R[None, :])
    gap = (dist - rsum) / rmin
    np.fill_diagonal(gap, 1e9)
    idx = np.unravel_index(np.argmin(gap), gap.shape)
    return float(gap[idx]), (balls[idx[0]][2], balls[idx[1]][2]), len(balls)

for label, uo, ue, ut in [
    ("24-cell + 24 Oct", True, False, False),
    ("24-cell + 24 Oct + 96 Edge", True, True, False),
    ("24-cell + 24 Oct + 96 Tri", True, False, True),
    ("24-cell + 24 Oct + 96 Edge + 96 Tri (ALL 240/shell!)", True, True, True),
]:
    mg, wp, nb = check_4d_combo(uo, ue, ut)
    sp = [(24, 1.0, 0.5)]
    if uo: sp.append((24, c_oct, rho_oct))
    if ue: sp.append((96, c_edg, rho_edg))
    if ut: sp.append((96, c_tri, rho_tri))
    eta_h = sum(n * haar4(rh) for n, _, rh in sp) / delta4
    ei, ea, es = exact_euclid_profile_d(4, sp, delta4)
    print(f"{label:52s} | gap={mg:+.2e} {str(wp):14s} | Euclid=[{100*ei:.3f}%, {100*ea:.3f}%, {100*es:.3f}%] (Haar={100*eta_h:.3f}%)")
