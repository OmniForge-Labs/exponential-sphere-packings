import math
import numpy as np
from scipy.optimize import least_squares, minimize_scalar

THUE = math.pi / (2 * math.sqrt(3))

def circle_intersection_area(R, d, r):
    """Exact area of intersection of disk B(0, R) and disk B(d, r) with d >= 0."""
    if d >= R + r:
        return 0.0
    if d + r <= R:
        return math.pi * r * r
    if d + R <= r:
        return math.pi * R * R
    # Standard lens formula
    arg1 = max(-1.0, min(1.0, (d*d + R*R - r*r) / (2.0 * d * R)))
    arg2 = max(-1.0, min(1.0, (d*d + r*r - R*R) / (2.0 * d * r)))
    part1 = R * R * math.acos(arg1)
    part2 = r * r * math.acos(arg2)
    part3 = 0.5 * math.sqrt(max(0.0, (-d + R + r) * (d + R - r) * (d - R + r) * (d + R + r)))
    return part1 + part2 - part3

def solve_doyle(p, q):
    if p * p + p * q + q * q < 5:
        return None
    zeta6 = complex(0.5, math.sqrt(3) / 2)
    e1_0 = 2j * math.pi / (p + q * zeta6)
    e2_0 = e1_0 * zeta6
    s0 = max(0.05, min(0.99, math.cos(e1_0.imag / 2) / math.cosh(e1_0.real / 2)))

    def residuals(x):
        a1, t1, a2, t2, s = x
        return [
            math.cos(t1 / 2) / math.cosh(a1 / 2) - s,
            math.cos(t2 / 2) / math.cosh(a2 / 2) - s,
            math.cos((t1 - t2) / 2) / math.cosh((a1 - a2) / 2) - s,
            p * a1 + q * a2,
            p * t1 + q * t2 - 2 * math.pi,
        ]

    x0 = [e1_0.real, max(-math.pi + 1e-3, min(math.pi - 1e-3, e1_0.imag)),
          e2_0.real, max(-math.pi + 1e-3, min(math.pi - 1e-3, e2_0.imag)), s0]
    sol = least_squares(
        residuals, x0,
        bounds=([-50, -math.pi, -50, -math.pi, 1e-12], [50, math.pi, 50, math.pi, 1 - 1e-12]),
        xtol=1e-15, ftol=1e-15, gtol=1e-15,
    )
    if not sol.success or np.linalg.norm(sol.fun) > 1e-11:
        return None
    a1, t1, a2, t2, s = sol.x
    rho = math.sqrt(1.0 - s * s)
    Delta = abs(a1 * t2 - a2 * t1)
    d = math.gcd(p, q)
    # Radial step delta: since p*a1 + q*a2 = 0, a1 = (q/d)*delta, a2 = -(p/d)*delta
    # Wait: if q == 0, a1 = 0, d = p, so delta = |a2|!
    delta = abs(a2) / (p // d) if p > 0 else abs(a1)
    eta_haar = -2.0 * math.pi * math.log(s) / Delta
    return dict(p=p, q=q, d=d, a1=a1, t1=t1, a2=a2, t2=t2, s=s, rho=rho,
                Delta=Delta, delta=delta, eta_haar=eta_haar)

def exact_euclidean_density_profile(d, delta, rho, n_grid=200):
    """
    For any scale-invariant ring-periodic packing where each k in Z has d disjoint disks
    at radius R_k = exp(k * delta) with disk radius r_k = rho * R_k:
    Compute exact Euclidean density eta(R) = Area(P cap B(0, R)) / (pi R^2)
    for log(R) in [0, delta).
    """
    # For R = exp(phi), disks intersecting B(0, R) satisfy:
    # R_k * (1 - rho) < R  =>  k * delta < phi - log(1 - rho)
    # Disks completely inside B(0, R) satisfy:
    # R_k * (1 + rho) <= R =>  k * delta <= phi - log(1 + rho)
    # Sum of areas of completely inside disks (k <= k_in):
    #   d * pi * rho^2 * sum_{k=-inf}^{k_in} exp(2*k*delta)
    #   = d * pi * rho^2 * exp(2*k_in*delta) / (1 - exp(-2*delta))
    phis = np.linspace(0.0, delta, n_grid, endpoint=False)
    etas = []
    for phi in phis:
        R = math.exp(phi)
        k_in = math.floor((phi - math.log(1.0 + rho)) / delta)
        k_max = math.ceil((phi - math.log(1.0 - rho)) / delta)
        # Exact geometric series for all k <= k_in
        area = d * math.pi * rho * rho * math.exp(2.0 * k_in * delta) / (1.0 - math.exp(-2.0 * delta))
        # Exact lens intersection for boundary rings k_in < k <= k_max
        for k in range(k_in + 1, k_max + 1):
            Rk = math.exp(k * delta)
            rk = rho * Rk
            area += d * circle_intersection_area(R, Rk, rk)
        etas.append(area / (math.pi * R * R))
    etas = np.array(etas)
    return float(etas.min()), float(etas.mean()), float(etas.max())

print("=== 1. EXACT EUCLIDEAN DENSITY [inf, log-avg, sup] FOR DOYLE SPIRALS ===")
print(f"{'(p,q)':>8} {'d':>3} {'delta':>9} {'rho':>9} {'eta_inf':>13} {'eta_avg(num)':>13} {'eta_Haar(ex)':>13} {'eta_sup':>13} {'inf-Thue':>12}")
test_pairs = [(3,0), (4,0), (3,1), (5,0), (4,1), (6,0), (5,1), (7,0), (8,0), (10,0), (12,0), (15,0), (20,0), (2,1), (3,3), (5,5), (10,10)]
for p, q in test_pairs:
    r = solve_doyle(p, q)
    if not r:
        continue
    e_inf, e_avg, e_sup = exact_euclidean_density_profile(r["d"], r["delta"], r["rho"], n_grid=400)
    print(f"({p:2d},{q:2d}) {r['d']:3d} {r['delta']:9.5f} {r['rho']:9.6f} {e_inf:13.9f} {e_avg:13.9f} {r['eta_haar']:13.9f} {e_sup:13.9f} {e_inf - THUE:+12.9f}")

print("\n=== 2. 2-ARM EXPONENTIAL PACKING (2,0)_rho AS rho -> 1^- ===")
print(f"{'rho':>10} {'r=e^delta':>12} {'eta_inf':>12} {'eta_Haar':>12} {'eta_sup':>12}")
for rho in [0.75, 0.80, 0.85, 0.90, 0.95, 0.99, 0.999, 0.9999]:
    # r + 1/r = 2*rho^2 / (1 - rho^2)
    S = 2 * rho * rho / (1 - rho * rho)
    r_step = 0.5 * (S + math.sqrt(S * S - 4))
    delta = math.log(r_step)
    # Check non-overlap with 2nd ring: r^2*(1-rho) >= 1 + rho
    ok = (r_step * r_step * (1 - rho) >= 1 + rho - 1e-12)
    eta_haar = -math.log(1 - rho * rho) / delta
    e_inf, e_avg, e_sup = exact_euclidean_density_profile(2, delta, rho, n_grid=600)
    print(f"{rho:10.5f} {r_step:12.4f} {e_inf:12.8f} {eta_haar:12.8f} {e_sup:12.8f}  (valid={ok})")

print("\n=== 3. MULTI-SPECIES (APOLLONIAN-EXPONENTIAL) PACKING INSIDE (3,0) ===")
# Inside (3,0): 3 circles of radius rho=sqrt(3)/2 at 1, e^{2pi i/3}, e^{4pi i/3},
# next ring at r*e^{i pi/3} with r = 5 + 2*sqrt(6).
# Insert TWO secondary circles into the 2 triangular gaps per fundamental triangle!
# Gap A (upward triangle): tangent to disks at 1, e^{2pi i/3}, and r*e^{i pi/3} (center on ray arg=pi/3!).
# Gap B (downward triangle): by inversion w -> r/w, identical relative size! Wait: let's solve Gap A directly!
rho0 = math.sqrt(3) / 2
r_step = 5.0 + 2.0 * math.sqrt(6)
# Gap A: center at c1 * exp(i * pi/3), radius s1.
# Tangent to disk at 1 (radius rho0) and disk at exp(2pi i/3) (radius rho0) — by symmetry same distance!
# Distance from c1*exp(i*pi/3) to 1 is sqrt(c1^2 - c1 + 1).
# Also tangent to disk at r_step*exp(i*pi/3) (radius rho0 * r_step):
# Since c1 < r_step, distance is r_step - c1 = s1 + rho0 * r_step => s1 = r_step*(1 - rho0) - c1.
# Tangency to disk at 1: sqrt(c1^2 - c1 + 1) = s1 + rho0 = r_step*(1 - rho0) + rho0 - c1.
# Square both sides: c1^2 - c1 + 1 = (K - c1)^2 = K^2 - 2*K*c1 + c1^2, where K = r_step*(1 - rho0) + rho0!
# LINEAR IN c1!!
K = r_step * (1.0 - rho0) + rho0
c1 = (K * K - 1.0) / (2.0 * K - 1.0)
s1 = r_step * (1.0 - rho0) - c1
rho1 = s1 / c1
# Gap B (downward triangle): tangent to disk at 1 (rad rho0), r_step*exp(i*pi/3), r_step*exp(-i*pi/3).
# Center at c2 (positive real axis!), radius s2.
# Tangent to disk at 1: c2 - 1 = s2 + rho0 => s2 = c2 - (1 + rho0).
# Tangent to disk at r_step*exp(i*pi/3): sqrt(c2^2 - c2*r_step + r_step^2) = s2 + rho0*r_step = c2 + (rho0*r_step - 1 - rho0).
M = rho0 * r_step - 1.0 - rho0
# c2^2 - c2*r_step + r_step^2 = c2^2 + 2*M*c2 + M^2 => c2*(r_step + 2*M) = r_step^2 - M^2
c2 = (r_step * r_step - M * M) / (r_step + 2.0 * M)
s2 = c2 - (1.0 + rho0)
rho2 = s2 / c2

print(f"Primary (3,0) disk:      center=1.0000,   rad={rho0:.6f}, rho={rho0:.6f}")
print(f"Gap A (upward tri):      center={c1:.6f}*e^(i pi/3), rad={s1:.6f}, rho1={rho1:.6f}")
print(f"Gap B (downward tri):    center={c2:.6f}, rad={s2:.6f}, rho2={rho2:.6f}")
print(f"Check inversion symmetry: rho1 == rho2? diff = {abs(rho1 - rho2):.2e}, c1*c2 == r_step? diff = {abs(c1*c2 - r_step):.2e}")

# Verify NO overlap between Gap A and Gap B or any primary disk!
# Compute exact Haar density of (3,0) + 1st generation Apollonian-exponential inserts:
# Per fundamental cell of (3,0) (area Delta = (2*pi/3)*ln(r_step)), there is:
#   1 primary disk (rho0), 1 Gap-A disk (rho1), 1 Gap-B disk (rho2)!
Delta30 = (2.0 * math.pi / 3.0) * math.log(r_step)
eta_gen0 = -math.pi * math.log(1 - rho0**2) / Delta30
eta_gen1 = -math.pi * (math.log(1 - rho0**2) + math.log(1 - rho1**2) + math.log(1 - rho2**2)) / Delta30
print(f"Gen-0 (pure Doyle 3,0) Haar density:        {eta_gen0:.10f}  (vs Thue: {eta_gen0 - THUE:+.10f})")
print(f"Gen-1 (+2 gap circles per cell) density:    {eta_gen1:.10f}  ({100*eta_gen1:.4f}%!)")

# Compute exact Euclidean [inf, avg, sup] for Gen-1!
delta30 = math.log(r_step)
phis = np.linspace(0.0, delta30, 400, endpoint=False)
etas_g1 = []
species = [(1.0, rho0), (c1, rho1), (c2, rho2)]
for phi in phis:
    R = math.exp(phi)
    total_area = 0.0
    for c_base, rh in species:
        # Rings at c_base * r_step^k
        k_in = math.floor((phi - math.log(c_base * (1.0 + rh))) / delta30)
        k_max = math.ceil((phi - math.log(c_base * (1.0 - rh))) / delta30)
        total_area += 3 * math.pi * (rh * c_base)**2 * math.exp(2.0 * k_in * delta30) / (1.0 - math.exp(-2.0 * delta30))
        for k in range(k_in + 1, k_max + 1):
            Rk = c_base * math.exp(k * delta30)
            rk = rh * Rk
            total_area += 3 * circle_intersection_area(R, Rk, rk)
    etas_g1.append(total_area / (math.pi * R * R))
etas_g1 = np.array(etas_g1)
print(f"Gen-1 Euclidean [inf, avg, sup]:            [{etas_g1.min():.8f}, {etas_g1.mean():.8f}, {etas_g1.max():.8f}]")
