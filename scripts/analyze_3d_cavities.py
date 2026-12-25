import math
import numpy as np
from itertools import product
from scipy.special import betainc

# ==============================================================================
# EXACT d-DIMENSIONAL SPHERICAL CAP & TWO-BALL INTERSECTION VOLUME (ALL d >= 2)
# ==============================================================================
def cap_vol_d(d, R, h):
    """
    Exact d-dim volume of spherical cap of radius R and height h in [0, 2R].
    Standard exact formula using regularized incomplete beta function I_x(a, b):
      For 0 <= h <= R: V_cap = (1/2) * V_d(R) * I_{(2Rh - h^2)/R^2}((d+1)/2, 1/2)
      For R < h <= 2R: V_cap = V_d(R) - cap_vol_d(d, R, 2R - h)
    """
    Vd = (math.pi ** (d / 2.0)) / math.gamma(d / 2.0 + 1.0) * (R ** d)
    if h <= 0.0:
        return 0.0
    if h >= 2.0 * R:
        return Vd
    if h <= R:
        x = max(0.0, min(1.0, (2.0 * R * h - h * h) / (R * R)))
        return 0.5 * Vd * float(betainc(0.5 * (d + 1), 0.5, x))
    else:
        return Vd - cap_vol_d(d, R, 2.0 * R - h)

def ball_inter_vol_d(d, R, dist, r):
    """Exact d-dim intersection volume of B^d(0, R) and B^d(dist*e_1, r)."""
    Vd_unit = (math.pi ** (d / 2.0)) / math.gamma(d / 2.0 + 1.0)
    if dist >= R + r:
        return 0.0
    if dist + r <= R:
        return Vd_unit * (r ** d)
    if dist + R <= r:
        return Vd_unit * (R ** d)
    # Distance from origin to radical hyperplane: x = (dist^2 + R^2 - r^2) / (2*dist)
    x = (dist * dist + R * R - r * r) / (2.0 * dist)
    h1 = R - x               # height of cap of B(0, R)
    h2 = r - (dist - x)      # height of cap of B(dist, r)
    return cap_vol_d(d, R, h1) + cap_vol_d(d, r, h2)

def exact_euclid_profile_d(d, species, delta, n_grid=250):
    """
    species: list of (N_count, c_base, rho) repeated at radii c_base * exp(k * delta) for k in Z.
    Returns (eta_inf, eta_log_avg, eta_sup) over one multiplicative period log(R) in [0, delta).
    """
    Vd_unit = (math.pi ** (d / 2.0)) / math.gamma(d / 2.0 + 1.0)
    phis = np.linspace(0.0, delta, n_grid, endpoint=False)
    etas = []
    for phi in phis:
        R = math.exp(phi)
        tot = 0.0
        for N, cb, rh in species:
            k_in = math.floor((phi - math.log(cb * (1.0 + rh))) / delta)
            k_max = math.ceil((phi - math.log(cb * (1.0 - rh))) / delta)
            # Exact geometric series for k <= k_in: sum_{k=-inf}^{k_in} exp(d * k * delta)
            tot += N * Vd_unit * ((rh * cb) ** d) * math.exp(d * k_in * delta) / (1.0 - math.exp(-d * delta))
            for k in range(k_in + 1, k_max + 1):
                Rk = cb * math.exp(k * delta)
                tot += N * ball_inter_vol_d(d, R, Rk, rh * Rk)
        etas.append(tot / (Vd_unit * (R ** d)))
    etas = np.array(etas)
    return float(etas.min()), float(etas.mean()), float(etas.max())

def haar_integral(d, rho):
    if d % 2 == 0:
        m = d // 2
        val = -0.5 * math.log(1.0 - rho * rho)
        for k in range(1, m): val -= (rho ** (2 * k)) / (2 * k)
        return val
    else:
        m = (d - 1) // 2
        val = math.atanh(rho)
        for k in range(m): val -= (rho ** (2 * k + 1)) / (2 * k + 1)
        return val

# ==============================================================================
# 1. 3D TETRAHEDRON + DUAL + EXACT SECONDARY SPHERES (CAVITY PACKING!)
# ==============================================================================
print("=== 1. 3D TETRAHEDRON + DUAL EXPONENTIAL PACKING + CAVITY INSERTS ===")
rho3 = math.sqrt(2.0 / 3.0)
r3 = 3.0 + 2.0 * math.sqrt(2.0)
delta3 = math.log(r3)
tet0 = np.array([[1,1,1], [1,-1,-1], [-1,1,-1], [-1,-1,1]], dtype=float) / math.sqrt(3)
tet1 = -tet0

e_inf, e_avg, e_sup = exact_euclid_profile_d(3, [(4, 1.0, rho3)], delta3)
eta3_ex = (4.0 / delta3) * haar_integral(3, rho3)
print(f"3D Tet+Dual Gen-0 (N=4):  Euclid [inf, avg, sup] = [{100*e_inf:.4f}%, {100*e_avg:.4f}%, {100*e_sup:.4f}%]  (exact Haar={100*eta3_ex:.4f}%)")

# Cavity 1 (6 cavities per shell, on the +-x, +-y, +-z axes = edge midpoints of tetrahedron!):
# Wait: check! In tet0, two vertices (1,1,1)/sqrt(3) and (1,-1,-1)/sqrt(3) have midpoint along +e_x = (1,0,0)!
# And in tet1 = -tet0, two vertices (1,1,-1)/sqrt(3) and (1,-1,1)/sqrt(3) ALSO have midpoint along +e_x!
# So a secondary sphere centered at c_e * (1, 0, 0) with radius s_e can simultaneously kiss:
#   - 2 spheres in shell 0 (tet0, at dot = +1/sqrt(3), radius rho3)
#   - 2 spheres in shell 1 (r3*tet1, at dot = +1/sqrt(3), radius rho3*r3)!
# Wait: solve for (c_e, s_e)!
# Distance to (1,1,1)/sqrt(3): sqrt(c^2 - 2c/sqrt(3) + 1) = s + rho3
# Distance to r3*(1,1,-1)/sqrt(3): sqrt(c^2 - 2*r3*c/sqrt(3) + r3^2) = s + rho3*r3
# Maximize s_e / c_e (or exact tangency to ALL FOUR spheres — wait: by symmetry, 2 eqs in 2 unknowns (c_e, s_e)!)
from scipy.optimize import least_squares
def res_3d_edge(x):
    c, s = x
    d0 = math.sqrt(c*c - 2*c/math.sqrt(3) + 1.0) - (s + rho3)
    d1 = math.sqrt(c*c - 2*r3*c/math.sqrt(3) + r3*r3) - (s + rho3*r3)
    return [d0, d1]
# Wait: actually there's a 1-parameter family tangent to 4 spheres? No, 2 equations in 2 unknowns (c, s) -> UNIQUE SOLUTION!
sol_e = least_squares(res_3d_edge, [math.sqrt(r3), 0.3*math.sqrt(r3)], bounds=([0.1, 1e-6], [r3, r3]))
c_e, s_e = sol_e.x
rho_e = s_e / c_e

# Cavity 2 (4 cavities per shell, along the 4 vertex rays -u_i = tet1! Between 3 spheres of shell 0 and 1 sphere of shell 1!):
# Center at c_f * v (where v in tet1, e.g. (-1,-1,-1)/sqrt(3) has dot +1/3 with 3 vertices of tet0 and dot +1 with r3*v in shell 1!):
# Tangent to r3*v (radius rho3*r3): r3 - c_f = s_f + rho3*r3 => s_f = r3*(1 - rho3) - c_f
# Tangent to 3 vertices of tet0 (dot = +1/3): sqrt(c_f^2 - (2/3)*c_f + 1) = s_f + rho3 = K_f - c_f!
K_f = r3 * (1.0 - rho3) + rho3
c_f = (K_f * K_f - 1.0) / (2.0 * K_f - 2.0 / 3.0)
s_f = r3 * (1.0 - rho3) - c_f
rho_f = s_f / c_f

# Cavity 3 (dual of Cavity 2, along +u_i = tet0, between 1 sphere of shell 0 and 3 spheres of shell 1!):
# Tangent to u in shell 0: c_g - 1 = s_g + rho3 => s_g = c_g - (1 + rho3)
# Tangent to 3 vertices of r3*tet1 (dot = +1/3): sqrt(c_g^2 - (2/3)*r3*c_g + r3^2) = s_g + rho3*r3 = c_g + M_g
M_g = rho3 * r3 - 1.0 - rho3
c_g = (r3 * r3 - M_g * M_g) / (2.0 * M_g + (2.0 / 3.0) * r3)
s_g = c_g - (1.0 + rho3)
rho_g = s_g / c_g

print(f"  3D Edge cavity (6/shell):  c={c_e:.5f}, s={s_e:.5f}, rho={rho_e:.6f}")
print(f"  3D Face-A cavity (4/shell): c={c_f:.5f}, s={s_f:.5f}, rho={rho_f:.6f}")
print(f"  3D Face-B cavity (4/shell): c={c_g:.5f}, s={s_g:.5f}, rho={rho_g:.6f} (inversion match diff={abs(rho_f-rho_g):.2e})")

# CHECK IF EDGE CAVITY AND FACE CAVITIES OVERLAP EACH OTHER!
octa = np.vstack([np.eye(3), -np.eye(3)])
def check_3d_overlap(include_edge=True, include_faces=True):
    balls = []
    for k in [-1, 0, 1]:
        rk = r3 ** k
        pts_p = tet0 if (k % 2 == 0) else tet1
        pts_d = tet1 if (k % 2 == 0) else tet0
        for p in pts_p:
            balls.append((rk * p, rho3 * rk, f"P{k}"))
        if include_edge:
            for p in octa:
                balls.append((rk * c_e * p, rk * s_e, f"E{k}"))
        if include_faces:
            for p in pts_d:
                balls.append((rk * c_f * p, rk * s_f, f"FA{k}"))
            for p in pts_p:
                balls.append((rk * c_g * p, rk * s_g, f"FB{k}"))
    min_gap = 1e9
    worst_pair = None
    for i in range(len(balls)):
        pi, ri, ti = balls[i]
        for j in range(i + 1, len(balls)):
            pj, rj, tj = balls[j]
            gap = (np.linalg.norm(pi - pj) - (ri + rj)) / min(ri, rj)
            if gap < min_gap:
                min_gap = gap
                worst_pair = (ti, tj)
    return min_gap, worst_pair

g_e, wp_e = check_3d_overlap(True, False)
g_f, wp_f = check_3d_overlap(False, True)
g_all, wp_all = check_3d_overlap(True, True)
print(f"  Overlap check: Edge-only gap={g_e:.3e} {wp_e} | Faces-only gap={g_f:.3e} {wp_f} | Both gap={g_all:.3e} {wp_all}")

# Compute exact density for valid combinations!
if g_f > -1e-9:
    eta3_f = (4*haar_integral(3, rho3) + 4*haar_integral(3, rho_f) + 4*haar_integral(3, rho_g)) / delta3
    ei, ea, es = exact_euclid_profile_d(3, [(4, 1.0, rho3), (4, c_f, rho_f), (4, c_g, rho_g)], delta3)
    print(f"  3D Tet+Dual + 8 Face spheres:  Euclid [inf, avg, sup] = [{100*ei:.4f}%, {100*ea:.4f}%, {100*es:.4f}%] (Haar={100*eta3_f:.4f}%)")
if g_e > -1e-9:
    eta3_e = (4*haar_integral(3, rho3) + 6*haar_integral(3, rho_e)) / delta3
    ei, ea, es = exact_euclid_profile_d(3, [(4, 1.0, rho3), (6, c_e, rho_e)], delta3)
    print(f"  3D Tet+Dual + 6 Edge spheres:  Euclid [inf, avg, sup] = [{100*ei:.4f}%, {100*ea:.4f}%, {100*es:.4f}%] (Haar={100*eta3_e:.4f}%)")
if g_all > -1e-9:
    eta3_all = (4*haar_integral(3, rho3) + 6*haar_integral(3, rho_e) + 4*haar_integral(3, rho_f) + 4*haar_integral(3, rho_g)) / delta3
    ei, ea, es = exact_euclid_profile_d(3, [(4, 1.0, rho3), (6, c_e, rho_e), (4, c_f, rho_f), (4, c_g, rho_g)], delta3)
    print(f"  3D Tet+Dual + ALL 14 cavities: Euclid [inf, avg, sup] = [{100*ei:.4f}%, {100*ea:.4f}%, {100*es:.4f}%] (Haar={100*eta3_all:.4f}%)")

# ==============================================================================
# 2. 4D QUATERNIONIC 24-CELL (2T) + DUAL 24-CELL + EXACT CAVITY SPHERES!
# ==============================================================================
print("\n=== 2. 4D QUATERNIONIC 24-CELL (2T) EXPONENTIAL PACKING + CAVITY INSERTS ===")
rho4 = 0.5
r4 = (1.0 + 2.0 * math.sqrt(2.0) + 2.0 * (2.0 ** 0.25)) / 3.0
delta4 = math.log(r4)
e_inf4, e_avg4, e_sup4 = exact_euclid_profile_d(4, [(24, 1.0, rho4)], delta4)
eta4_ex = (24.0 / delta4) * haar_integral(4, rho4)
print(f"4D 24-cell+Dual Gen-0 (N=24): Euclid [inf, avg, sup] = [{100*e_inf4:.4f}%, {100*e_avg4:.4f}%, {100*e_sup4:.4f}%] (exact Haar={100*eta4_ex:.4f}%)")

# Check cavities inside 4D 24-cell + Dual 24-cell!
# Every dual vertex v in 2T_dual sits directly over the center of an octahedral cell of 2T (6 vertices of 2T at dot = 1/sqrt(2))!
# Wait: what is the radius of a sphere centered at c_A * v (tangent to v*r4 in shell 1 AND the 6 vertices of shell 0 at dot = 1/sqrt(2))?
# Tangent to r4*v (radius rho4*r4): r4 - c_A = s_A + rho4*r4 => s_A = 0.5*r4 - c_A
# Tangent to 6 vertices of shell 0 (dot = 1/sqrt(2)): sqrt(c_A^2 - sqrt(2)*c_A + 1) = s_A + 0.5 = (0.5*r4 + 0.5) - c_A
K4 = 0.5 * (r4 + 1.0)
c4A = (K4 * K4 - 1.0) / (2.0 * K4 - math.sqrt(2.0))
s4A = 0.5 * r4 - c4A
rho4A = s4A / c4A

# Wait: what about the DUAL cavity along u in 2T (between u in shell 0 and 6 vertices of shell 1 at dot = 1/sqrt(2))?
# Tangent to u (rad 0.5): c4B - 1 = s4B + 0.5 => s4B = c4B - 1.5
# Tangent to 6 vertices of r4*2T_dual (dot = 1/sqrt(2)): sqrt(c4B^2 - sqrt(2)*r4*c4B + r4^2) = c4B + (0.5*r4 - 1.5)
M4 = 0.5 * r4 - 1.5
c4B = (r4 * r4 - M4 * M4) / (2.0 * M4 + math.sqrt(2.0) * r4)
s4B = c4B - 1.5
rho4B = s4B / c4B
print(f"  4D Octahedral-hole A (24/shell): c={c4A:.5f}, s={s4A:.5f}, rho={rho4A:.6f}")
print(f"  4D Octahedral-hole B (24/shell): c={c4B:.5f}, s={s4B:.5f}, rho={rho4B:.6f} (inversion match diff={abs(rho4A-rho4B):.2e})")

# WAIT A SECOND! Check ALSO the 96 tetrahedral-facet holes (between 3 vertices of shell 0 + 3 vertices of shell 1!
# Wait: a 24-cell has 96 triangular faces! Each triangular face of 2T has 3 vertices mutually at dot 1/2,
# centroid norm = sqrt((3 + 6*0.5)/9) = sqrt(6)/3 = sqrt(2/3), so dot with the 3 vertices is sqrt(2/3)!
# Wait: first check overlap of the 24+24 Octahedral-hole spheres!)
def qmul(q1, q2):
    a1,b1,c1,d1 = q1; a2,b2,c2,d2 = q2
    return np.array([a1*a2-b1*b2-c1*c2-d1*d2, a1*b2+b1*a2+c1*d2-d1*c2,
                     a1*c2-b1*d2+c1*a2+d1*b2, a1*d2+b1*c2-c1*b2+d1*a2])
q8 = np.vstack([np.eye(4), -np.eye(4)])
hurwitz = np.array(list(q8) + [np.array(s) for s in product([-0.5, 0.5], repeat=4)], dtype=float)
q_d24 = np.array([1.0, 1.0, 0.0, 0.0]) / math.sqrt(2.0)
hurwitz_dual = np.array([qmul(q_d24, q) for q in hurwitz])

# Wait: check if c4A*v is ACTUALLY disjoint from shell 0 and shell 1 and c4B*u!
balls4 = []
for k in [-1, 0, 1]:
    rk = r4 ** k
    P = hurwitz if (k % 2 == 0) else hurwitz_dual
    D = hurwitz_dual if (k % 2 == 0) else hurwitz
    for p in P: balls4.append((rk * p, 0.5 * rk, f"P{k}"))
    if s4A > 0:
        for p in D: balls4.append((rk * c4A * p, rk * s4A, f"A{k}"))
    if s4B > 0:
        for p in P: balls4.append((rk * c4B * p, rk * s4B, f"B{k}"))

min_g4 = 1e9
wp4 = None
for i in range(len(balls4)):
    pi, ri, ti = balls4[i]
    for j in range(i + 1, len(balls4)):
        pj, rj, tj = balls4[j]
        g = (np.linalg.norm(pi - pj) - (ri + rj)) / min(ri, rj)
        if g < min_g4:
            min_g4 = g; wp4 = (ti, tj)
print(f"  4D Overlap check ({len(balls4)} balls across 3 shells): min_rel_gap = {min_g4:.3e} {wp4}")
if s4A > 0 and min_g4 > -1e-9:
    eta4_ab = (24*haar_integral(4, rho4) + 24*haar_integral(4, rho4A) + 24*haar_integral(4, rho4B)) / delta4
    ei4, ea4, es4 = exact_euclid_profile_d(4, [(24, 1.0, rho4), (24, c4A, rho4A), (24, c4B, rho4B)], delta4)
    print(f"  4D 24-cell + 48 Oct-hole spheres: Euclid [inf, avg, sup] = [{100*ei4:.4f}%, {100*ea4:.4f}%, {100*es4:.4f}%] (Haar={100*eta4_ab:.4f}%)")

# What about the 96-hole / edge-midpoint holes of 24-cell (between 2 vertices of shell 0 + 2 vertices of shell 1)?
# Find pairs (u1, u2) in hurwitz with dot = 1/2 (there are 24*8/2 = 96 edges!).
edges_24 = []
for i in range(24):
    for j in range(i + 1, 24):
        if abs(np.dot(hurwitz[i], hurwitz[j]) - 0.5) < 1e-8:
            mid = hurwitz[i] + hurwitz[j]
            mid /= np.linalg.norm(mid)
            edges_24.append(mid)
edges_24 = np.array(edges_24)
# Check dot of an edge midpoint with hurwitz and hurwitz_dual:
d_p0 = float(np.max(edges_24[0] @ hurwitz.T))
d_p1 = float(np.max(edges_24[0] @ hurwitz_dual.T))
print(f"  4D 96-edge midpoints: max dot with 2T = {d_p0:.6f} (sqrt(3)/2={math.sqrt(3)/2:.6f}), with 2T_dual = {d_p1:.6f} (sqrt(2/3)={math.sqrt(2/3):.6f})")
# Solve for sphere centered at c_96 * mid tangent to shell 0 (dot d_p0) and shell 1 (dot d_p1)!
def res_4d_96(x):
    c, s = x
    return [
        math.sqrt(c*c - 2*d_p0*c + 1.0) - (s + 0.5),
        math.sqrt(c*c - 2*d_p1*r4*c + r4*r4) - (s + 0.5*r4),
    ]
sol96 = least_squares(res_4d_96, [math.sqrt(r4), 0.1*math.sqrt(r4)], bounds=([0.5, 1e-6], [r4, r4]))
c96, s96 = sol96.x
rho96 = s96 / c96
print(f"  4D 96-edge cavity: c={c96:.5f}, s={s96:.5f}, rho={rho96:.6f}, res={np.linalg.norm(sol96.fun):.2e}")
# Check if 96-edge spheres overlap each other (min chord between 96 edge midpoints!)
G96 = edges_24 @ edges_24.T
np.fill_diagonal(G96, -2.0)
min_ch96 = math.sqrt(2.0 - 2.0 * float(np.max(G96)))
print(f"  4D 96-edge intra-shell max rho = {0.5*min_ch96:.6f} vs rho96 = {rho96:.6f} (non-overlap={rho96 <= 0.5*min_ch96})")
if rho96 <= 0.5 * min_ch96:
    # Check full overlap of 24-cell + 96-edge (+ Oct holes if they fit!)
    balls96 = []
    for k in [0, 1]:
        rk = r4 ** k
        P = hurwitz if (k % 2 == 0) else hurwitz_dual
        E = edges_24 if (k % 2 == 0) else np.array([qmul(q_d24, e) for e in edges_24])
        for p in P: balls96.append((rk * p, 0.5 * rk, f"P{k}"))
        for e in E: balls96.append((rk * c96 * e, rk * s96, f"E{k}"))
    mg96 = 1e9
    for i in range(len(balls96)):
        pi, ri, _ = balls96[i]
        for j in range(i+1, len(balls96)):
            pj, rj, _ = balls96[j]
            g = (np.linalg.norm(pi - pj) - (ri + rj)) / min(ri, rj)
            if g < mg96: mg96 = g
    eta4_96 = (24*haar_integral(4, rho4) + 96*haar_integral(4, rho96)) / delta4
    print(f"  4D 24-cell + 96-edge: min_gap={mg96:.3e}, Haar density = {100*eta4_96:.4f}%!")
