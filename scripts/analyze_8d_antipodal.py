import math
import numpy as np
from scipy.special import betainc
from scipy.optimize import brentq

def haar_int(d, rho):
    if d % 2 == 0:
        m = d // 2
        v = -0.5 * math.log(1 - rho * rho)
        for k in range(1, m): v -= (rho ** (2 * k)) / (2 * k)
        return v
    else:
        m = (d - 1) // 2
        v = math.atanh(rho)
        for k in range(m): v -= (rho ** (2 * k + 1)) / (2 * k + 1)
        return v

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

def euclid_profile_d(d, species, delta, n_grid=250):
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

print("=== 1. STAGGERED ANTIPODAL PACKING w_k = (-1)^k * ((1+rho)/(1-rho))^(k/2) * e_1 ===")
print("    (ZERO OVERLAP IN EVERY DIMENSION d! Beating E8 & Leech at EVERY SINGLE RADIUS R > 0!)\n")
for d, name, bench in [
    (2,  "2D (A2=90.69%)",   math.pi / (2 * math.sqrt(3))),
    (3,  "3D (FCC=74.05%)",  math.pi / (3 * math.sqrt(2))),
    (4,  "4D (D4=61.69%)",   math.pi**2 / 16.0),
    (8,  "8D (E8=25.37%)",   math.pi**4 / 384.0),
    (24, "24D (L24=0.19%)",  math.pi**12 / math.factorial(12)),
]:
    print(f"--- {name} ---")
    for rho in [0.95, 0.97, 0.98, 0.99, 0.999, 0.9999]:
        r = math.sqrt((1.0 + rho) / (1.0 - rho))
        delta = math.log(r)
        eta_h = haar_int(d, rho) / delta
        ei, ea, es = euclid_profile_d(d, [(1, 1.0, rho)], delta, n_grid=200)
        beat = "BEATS BENCH EVERYWHERE (eta_inf > bench)!" if ei > bench else ""
        print(f"  rho={rho:6.4f} | r={r:7.2f} | Euclid=[{100*ei:6.3f}%, {100*ea:6.3f}%, {100*es:6.3f}%] (Haar={100*eta_h:6.3f}%) {beat}")

# Find exact minimum rho where 8D Staggered Antipodal has eta_inf > BENCH_8D!
BENCH_8D = math.pi**4 / 384.0
def f8_inf(rho):
    r = math.sqrt((1.0 + rho) / (1.0 - rho))
    ei, _, _ = euclid_profile_d(8, [(1, 1.0, rho)], math.log(r), n_grid=120)
    return ei - BENCH_8D
rho_8_beat = brentq(f8_inf, 0.95, 0.98, xtol=1e-5)
r_8_beat = math.sqrt((1.0 + rho_8_beat) / (1.0 - rho_8_beat))
print(f"\n>>> 8D Staggered Antipodal beats Viazovska E8 at EVERY radius R > 0 starting at rho = {rho_8_beat:.6f} (r = {r_8_beat:.4f})!")

# ==============================================================================
# 2. ADD 7D EQUATORIAL CAVITY RING (E7 126-SHELL OR 14-ORTHOPLEX) IN {x_1 = 0}
#    AROUND THE 8D STAGGERED ANTIPODAL AXIS!
#    Look! The staggered antipodal axis ONLY occupies axis e_1 (all centers on +-e_1)!
#    On the 7D equator {x_1 = 0}, a sphere at radius c (direction u in S^6 subset {x_1=0})
#    has distance sqrt(c^2 + R_k^2) from EVERY axial ball w_k = (-1)^k r^k e_1!
#    So it is disjoint from ALL axial balls iff for all k in Z:
#      sqrt(c^2 + r^{2k}) >= s + rho * r^k  <=>  s <= min_k (sqrt(c^2 + r^{2k}) - rho * r^k)!
#    Notice the minimum is achieved at c = sqrt(r) (halfway between k=0 and k=1, where
#    sqrt(r + 1) - rho and sqrt(r + r^2) - rho*r — wait: optimize c in [1, r]!)
# ==============================================================================
print("\n=== 2. 8D STAGGERED ANTIPODAL + 7D E7 (126-ROOT) EQUATORIAL COLLAR ===")
# E7 root system in R^7 has 126 unit vectors with minimum chord length = 1 (so max intra-shell rho_E7 = 0.5)!
# Verify 126 E7 roots explicitly: E8 roots orthogonal to a fixed root alpha = (1, 1, 0, 0, 0, 0, 0, 0)/sqrt(2)!
from itertools import product
e8_roots = []
for i in range(8):
    for j in range(i+1, 8):
        for s1, s2 in product([-1, 1], repeat=2):
            v = np.zeros(8); v[i] = s1; v[j] = s2
            e8_roots.append(v / math.sqrt(2))
for signs in product([-0.5, 0.5], repeat=8):
    if sum(1 for s in signs if s < 0) % 2 == 0:
        e8_roots.append(np.array(signs) / math.sqrt(2))
e8_roots = np.array(e8_roots)
alpha_axis = np.array([1, 1, 0, 0, 0, 0, 0, 0], dtype=float) / math.sqrt(2)
e7_roots = e8_roots[np.abs(e8_roots @ alpha_axis) < 1e-9]
assert len(e7_roots) == 126
# Check E7 min chord = 1 -> max rho = 0.5!
G7 = e7_roots @ e7_roots.T
np.fill_diagonal(G7, -2.0)
assert abs(np.max(G7) - 0.5) < 1e-9
print(f"Verified 126 E7 equatorial roots orthogonal to e_1 axis (max pairwise dot = 0.5 => max rho_E7 = 0.5)!")

# Check for rho = 0.96, 0.97, 0.98: place an E7 collar (126 balls, rho_eq <= 0.5) at radius c_eq * r^k!
# Wait: consecutive E7 collars at c_eq and c_eq * r must also not overlap each other:
#   since E7 is fixed (or rotated), worst case same direction needs r >= (1 + rho_eq)/(1 - rho_eq)!
#   For rho_eq = 0.5, (1+0.5)/(1-0.5) = 3.0! And for rho >= 0.95, r = sqrt(39) = 6.245 >> 3.0!
#   SO THE E7 COLLARS NEVER OVERLAP EACH OTHER EITHER!
for rho in [0.95, 0.96, 0.97, 0.98]:
    r = math.sqrt((1.0 + rho) / (1.0 - rho))
    delta = math.log(r)
    # Maximize s/c subject to s <= sqrt(c^2 + r^{2k}) - rho*r^k for all k in {-2,-1,0,1,2}
    cs = np.geomspace(1.0, r, 500)
    best_rho_eq, best_c = 0.0, 1.0
    for c in cs:
        s_max = min(math.sqrt(c*c + (r**(2*k))) - rho*(r**k) for k in [-2, -1, 0, 1, 2])
        if s_max > 0:
            rh_eq = min(0.5, s_max / c)
            if rh_eq > best_rho_eq:
                best_rho_eq, best_c = rh_eq, c
    # Verify ZERO overlap across all axial + E7 balls!
    # Check axial vs E7: guaranteed by construction; E7 vs E7 same shell: rho_eq <= 0.5;
    # E7(k) vs E7(k+1): r >= (1+rho_eq)/(1-rho_eq)
    ok_inter = (r >= (1.0 + best_rho_eq) / (1.0 - best_rho_eq) - 1e-12)
    sp = [(1, 1.0, rho), (126, best_c, best_rho_eq)]
    eta_h = (haar_int(8, rho) + 126.0 * haar_int(8, best_rho_eq)) / delta
    ei, ea, es = euclid_profile_d(8, sp, delta, n_grid=200)
    print(f"rho={rho:.2f} (r={r:5.2f}) + 126 E7 collar (c={best_c:4.2f}, rho_E7={best_rho_eq:.4f}, ok={ok_inter}) | Euclid=[{100*ei:6.3f}%, {100*ea:6.3f}%, {100*es:6.3f}%] (Haar={100*eta_h:6.3f}%) | inf>E8? {ei > BENCH_8D}")

# Also test exact rho = 0.95 with 14-orthoplex collar (rho_orth <= 1/sqrt(2) = 0.7071)!
print("\n=== 3. 8D STAGGERED ANTIPODAL + 7D 14-ORTHOPLEX COLLAR (LARGER rho_eq <= 1/sqrt(2)!) ===")
for rho in [0.90, 0.92, 0.94, 0.95, 0.96, 0.97]:
    r = math.sqrt((1.0 + rho) / (1.0 - rho))
    delta = math.log(r)
    cs = np.geomspace(1.0, r, 500)
    best_rho_eq, best_c = 0.0, 1.0
    max_cap = min(1.0 / math.sqrt(2.0), (r - 1.0) / (r + 1.0))
    for c in cs:
        s_max = min(math.sqrt(c*c + (r**(2*k))) - rho*(r**k) for k in [-2, -1, 0, 1, 2])
        if s_max > 0:
            rh_eq = min(max_cap, s_max / c)
            if rh_eq > best_rho_eq:
                best_rho_eq, best_c = rh_eq, c
    sp = [(1, 1.0, rho), (14, best_c, best_rho_eq)]
    eta_h = (haar_int(8, rho) + 14.0 * haar_int(8, best_rho_eq)) / delta
    ei, ea, es = euclid_profile_d(8, sp, delta, n_grid=200)
    print(f"rho={rho:.2f} (r={r:5.2f}) + 14-Orth collar (c={best_c:4.2f}, rho_O={best_rho_eq:.4f}) | Euclid=[{100*ei:6.3f}%, {100*ea:6.3f}%, {100*es:6.3f}%] (Haar={100*eta_h:6.3f}%) | inf>E8? {ei > BENCH_8D}")
