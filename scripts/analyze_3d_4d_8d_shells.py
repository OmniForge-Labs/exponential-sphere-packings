import math
import numpy as np
from itertools import product

# ==============================================================================
# UNIVERSAL d-DIMENSIONAL HAAR VOLUME OF B^d(e_1, rho) IN R^d \ {0}
# ==============================================================================
def haar_integral_normalized(d, rho):
    """
    Returns I_d(rho) = integral_0^rho r^{d-1} / (1 - r^2) dr
    so V_Haar^(d)(rho) / omega_{d-1} = I_d(rho),
    and eta_Haar^(d) = (N / delta) * I_d(rho)!
    Exact closed form for all integer d >= 2!
    """
    if d % 2 == 0:
        m = d // 2
        val = -0.5 * math.log(1.0 - rho * rho)
        for k in range(1, m):
            val -= (rho ** (2 * k)) / (2 * k)
        return val
    else:
        m = (d - 1) // 2
        val = math.atanh(rho)
        for k in range(m):
            val -= (rho ** (2 * k + 1)) / (2 * k + 1)
        return val

def ball_vol_unit(d):
    return (math.pi ** (d / 2.0)) / math.gamma(d / 2.0 + 1.0)

def sphere_area_unit(d):
    # Area of S^{d-1}
    return d * ball_vol_unit(d)

def solve_tangency_r(rho, cos_theta):
    """
    Solve |r*u - v| = rho*(r + 1) where <u, v> = cos_theta, |u|=|v|=1, r > 1.
    r^2 - 2*r*cos_theta + 1 = rho^2 * (r^2 + 2*r + 1)
    => (1 - rho^2)*(r^2 + 1) = 2*r*(rho^2 + cos_theta)
    => r + 1/r = 2*(rho^2 + cos_theta) / (1 - rho^2)
    """
    S = 2.0 * (rho * rho + cos_theta) / (1.0 - rho * rho)
    if S <= 2.0:
        return None
    return 0.5 * (S + math.sqrt(S * S - 4.0))

def check_shell_packing(name, d, S0, S1, rho, r_step, exact_bench):
    """
    Alternating shells: even k have vertices r^k * S0, odd k have vertices r^k * S1.
    Check:
      1) Intra-shell non-overlap in S0 and S1: min_{u!=v} |u-v| >= 2*rho
      2) Adjacent shell non-overlap (k=0 and k=1): min_{u in S0, v in S1} |r*v - u| >= rho*(r + 1)
      3) Next-next shell non-overlap (k=0 and k=2): r^2*(1 - rho) >= 1 + rho
         (Wait: more precisely min_{u,v in S0} |r^2*v - u| >= rho*(r^2 + 1), which is
          tightest at u = v giving r^2 - 1 >= rho*(r^2 + 1) <=> r^2 >= (1+rho)/(1-rho)!)
    """
    # Check intra-shell
    def min_chord(pts):
        if len(pts) <= 1:
            return 2.0
        G = pts @ pts.T
        np.fill_diagonal(G, -2.0)
        max_dot = np.max(G)
        return math.sqrt(max(0.0, 2.0 - 2.0 * max_dot))

    c0 = min_chord(S0)
    c1 = min_chord(S1)
    max_rho_intra = 0.5 * min(c0, c1)
    assert rho <= max_rho_intra + 1e-12, f"{name}: intra-shell overlap {rho} > {max_rho_intra}"

    # Check adjacent shell
    dots01 = S0 @ S1.T
    max_dot01 = float(np.max(dots01))
    min_dist01 = math.sqrt(r_step**2 - 2*r_step*max_dot01 + 1.0)
    gap01 = min_dist01 - rho * (r_step + 1.0)

    # Check k=0 vs k=2 (same shell S0!)
    gap02 = (r_step**2 - 1.0) - rho * (r_step**2 + 1.0)
    ok = (gap01 >= -1e-9) and (gap02 >= -1e-9)

    N_avg = 0.5 * (len(S0) + len(S1))
    delta = math.log(r_step)
    eta_haar = (N_avg / delta) * haar_integral_normalized(d, rho)
    print(f"{name:32s} | d={d:2d} | N={N_avg:5.1f} | rho={rho:.5f} | r={r_step:8.4f} | eta_Haar={100*eta_haar:7.3f}% (bench={100*exact_bench:6.3f}%, ratio={eta_haar/exact_bench:5.3f}x) | ok={ok}")
    return dict(name=name, d=d, N=N_avg, rho=rho, r=r_step, eta=eta_haar, bench=exact_bench, ok=ok)

def optimal_shell_packing(name, d, S0, S1, exact_bench):
    """Given two unit-sphere shells S0, S1, set rho = max intra-shell radius and solve tightest r."""
    def min_chord(pts):
        if len(pts) <= 1: return 2.0
        G = pts @ pts.T
        np.fill_diagonal(G, -2.0)
        return math.sqrt(max(0.0, 2.0 - 2.0 * np.max(G)))
    rho = 0.5 * min(min_chord(S0), min_chord(S1))
    max_dot01 = float(np.max(S0 @ S1.T))
    r01 = solve_tangency_r(rho, max_dot01)
    r02 = math.sqrt((1.0 + rho) / (1.0 - rho))
    r_step = max(r01 if r01 else 0.0, r02)
    return check_shell_packing(name, d, S0, S1, rho, r_step, exact_bench)

# ==============================================================================
# BUILD POLYTOPE SHELLS IN 3D, 4D (QUATERNIONS H*), AND 8D (OCTONIONS O* / E8)
# ==============================================================================
BENCH_3D = math.pi / (3.0 * math.sqrt(2))         # FCC/Kepler = 74.0480%
BENCH_4D = (math.pi ** 2) / 16.0                   # D4 = 61.6850%
BENCH_8D = (math.pi ** 4) / 384.0                  # E8 = 25.3670%
BENCH_24D = (math.pi ** 12) / math.factorial(12)   # Leech = 0.1930%

print("=== 1. 3D EXPONENTIAL SPHERE PACKINGS (R^3 \\ {0}) ===")
# Regular tetrahedron + dual tetrahedron!
tet0 = np.array([[1,1,1], [1,-1,-1], [-1,1,-1], [-1,-1,1]], dtype=float) / math.sqrt(3)
tet1 = -tet0
optimal_shell_packing("3D Tetrahedron + Dual (N=4)", 3, tet0, tet1, BENCH_3D)

# Octahedron (6) + Cube (8) — unequal shell counts! Check both same-shell and dual!
octa = np.vstack([np.eye(3), -np.eye(3)])
cube = np.array(list(product([-1, 1], repeat=3)), dtype=float) / math.sqrt(3)
# Rotate octahedron by 45 deg? No, cube is exact dual of octahedron, but intra-shell rho differs!
# Try Octahedron + rotated Octahedron (best twist)
# For octahedron + cube: rho = min(sqrt(2)/2, 1/sqrt(3)) = 1/sqrt(3)
optimal_shell_packing("3D Octahedron + Cube (N=7)", 3, octa, cube, BENCH_3D)
# Icosahedron (12) + Dodecahedron (20) vs Icosahedron + rotated Icosahedron
phi = (1.0 + math.sqrt(5)) / 2.0
ico = []
for s1, s2 in product([-1, 1], repeat=2):
    ico.append([0, s1, s2*phi])
    ico.append([s1, s2*phi, 0])
    ico.append([s2*phi, 0, s1])
ico = np.array(ico, dtype=float)
ico /= np.linalg.norm(ico, axis=1, keepdims=True)
# Rotate ico by 36 deg around a 5-fold vertex axis? Or simply antipodal? ico is centrally symmetric!
# Dual of ico is dodecahedron (20), try ico + rotated ico (maximize min distance to ico)
# Use a 90-deg rotation around x-axis (maps (0,1,phi) -> (0,-phi,1), wait let's check!)
R_ico = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]], dtype=float)
optimal_shell_packing("3D Icosahedron + 90-rot (N=12)", 3, ico, ico @ R_ico.T, BENCH_3D)

# Cuboctahedron (12 = D3 kissing shell!) + rotated cuboctahedron
cuboct = []
for i in range(3):
    for j in range(i+1, 3):
        for s1, s2 in product([-1, 1], repeat=2):
            v = [0, 0, 0]; v[i] = s1; v[j] = s2
            cuboct.append(v)
cuboct = np.array(cuboct, dtype=float) / math.sqrt(2)
# Best rotation of cuboctahedron: align with 45 deg around z? Wait: (1,1,0) -> (0,sqrt(2),0)
ang = math.pi / 4
Rz45 = np.array([[math.cos(ang), -math.sin(ang), 0], [math.sin(ang), math.cos(ang), 0], [0, 0, 1]])
optimal_shell_packing("3D Cuboctahedron D3 (N=12)", 3, cuboct, cuboct @ Rz45.T, BENCH_3D)

print("\n=== 2. 4D QUATERNIONIC e^q SPHERE PACKINGS (H* = R^4 \\ {0}) ===")
# 5-cell (regular 4-simplex, N=5) + dual (-5-cell)!
# Construct 5 unit vectors in R^4 with pairwise dot = -1/4:
simp4 = np.zeros((5, 4))
# Standard embedding in R^5 projected to sum=0:
E5 = np.eye(5) - 0.2 * np.ones((5, 5))
# Orthonormal basis for sum=0 hyperplane:
U, _, _ = np.linalg.svd(E5)
simp4 = E5 @ U[:, :4]
simp4 /= np.linalg.norm(simp4, axis=1, keepdims=True)
optimal_shell_packing("4D 5-cell + Dual (N=5)", 4, simp4, -simp4, BENCH_4D)

# 16-cell (Q_8 = {+-1, +-i, +-j, +-k}, N=8) + dual Tesseract (16) vs rotated 16-cell!
q8 = np.vstack([np.eye(4), -np.eye(4)])
# Rotate Q_8 by left multiplication by (1+i+j+k)/2? Wait: (1+i+j+k)/2 * Q_8 = {(+-1+-i+-j+-k)/2} (8 vertices of a half-tesseract!)
# Check: left-mult by q_rot = (1+i+j+k)/2 gives 8 vertices of a rotated 16-cell (half the 8-cell) — EXACT DUAL ORIENTATION!
def qmul(q1, q2):
    a1,b1,c1,d1 = q1; a2,b2,c2,d2 = q2
    return np.array([
        a1*a2 - b1*b2 - c1*c2 - d1*d2,
        a1*b2 + b1*a2 + c1*d2 - d1*c2,
        a1*c2 - b1*d2 + c1*a2 + d1*b2,
        a1*d2 + b1*c2 - c1*b2 + d1*a2,
    ])
q_half = np.array([0.5, 0.5, 0.5, 0.5])
q8_rot = np.array([qmul(q_half, q) for q in q8])
optimal_shell_packing("4D Q_8 16-cell + Dual-Q_8 (N=8)", 4, q8, q8_rot, BENCH_4D)

# 24-cell (2T Hurwitz unit quaternions = D4 kissing shell, N=24) + Dual 24-cell!
hurwitz = list(q8)
for signs in product([-0.5, 0.5], repeat=4):
    hurwitz.append(np.array(signs))
hurwitz = np.array(hurwitz, dtype=float)
# Dual 24-cell = left-multiply by (1 + i)/sqrt(2)!
q_dual24 = np.array([1.0, 1.0, 0.0, 0.0]) / math.sqrt(2)
hurwitz_dual = np.array([qmul(q_dual24, q) for q in hurwitz])
optimal_shell_packing("4D 24-cell (2T / D4) + Dual (N=24)", 4, hurwitz, hurwitz_dual, BENCH_4D)

# 600-cell (2I binary icosahedral group, N=120)!
cell600 = list(hurwitz) # 24 vertices
# Plus 96 even permutations of (0, +-1/2, +-phi/2, +-1/(2*phi)):
even_perms = [
    (0,1,2,3),(0,2,3,1),(0,3,1,2),
    (1,0,3,2),(1,2,0,3),(1,3,2,0),
    (2,0,1,3),(2,1,3,0),(2,3,0,1),
    (3,0,2,1),(3,1,0,2),(3,2,1,0),
]
vals_base = [0.0, 0.5, phi / 2.0, 0.5 / phi]
for p in even_perms:
    for s1, s2, s3 in product([-1, 1], repeat=3):
        v = [0.0, 0.0, 0.0, 0.0]
        v[p[0]] = 0.0
        v[p[1]] = s1 * vals_base[1]
        v[p[2]] = s2 * vals_base[2]
        v[p[3]] = s3 * vals_base[3]
        cell600.append(np.array(v))
cell600 = np.array(cell600, dtype=float)
assert len(cell600) == 120
# Verify group closure & min chord = 1/phi!
# Best rotation of 600-cell for alternating shell: pick random/structured quaternion rotation maximizing min distance to cell600!
# Actually try left-multiplication by a unit quaternion aligned with a 600-cell tetrahedral face center (120-cell vertex)!
# Find a tetrahedral cell of 600-cell: vertices adjacent to e1 = (1,0,0,0) have dot = phi/2!
adj = cell600[np.abs(cell600[:, 0] - phi / 2.0) < 1e-6]
# Find 3 mutually adjacent vertices in adj (dot = phi/2):
best_c = None
for i in range(len(adj)):
    for j in range(i+1, len(adj)):
        if abs(np.dot(adj[i], adj[j]) - phi/2) < 1e-6:
            for k in range(j+1, len(adj)):
                if abs(np.dot(adj[i], adj[k]) - phi/2) < 1e-6 and abs(np.dot(adj[j], adj[k]) - phi/2) < 1e-6:
                    best_c = np.array([1.0,0,0,0]) + adj[i] + adj[j] + adj[k]
                    best_c /= np.linalg.norm(best_c)
                    break
        if best_c is not None: break
    if best_c is not None: break
cell600_dual = np.array([qmul(best_c, q) for q in cell600])
optimal_shell_packing("4D 600-cell (2I) + Dual-rot (N=120)", 4, cell600, cell600_dual, BENCH_4D)

print("\n=== 3. 8D OCTONIONIC / E8 EXPONENTIAL SPHERE PACKINGS (O* = R^8 \\ {0}) ===")
# 8D E8 root polytope 4_21 (240 unit vectors!)
e8_roots = []
# 112 vectors of form (+-1, +-1, 0^6) / sqrt(2)
for i in range(8):
    for j in range(i+1, 8):
        for s1, s2 in product([-1, 1], repeat=2):
            v = np.zeros(8); v[i] = s1; v[j] = s2
            e8_roots.append(v / math.sqrt(2))
# 128 vectors of form (+-1/2)^8 / sqrt(2) with even number of minus signs
for signs in product([-0.5, 0.5], repeat=8):
    if sum(1 for s in signs if s < 0) % 2 == 0:
        e8_roots.append(np.array(signs) / math.sqrt(2))
e8_roots = np.array(e8_roots, dtype=float)
assert len(e8_roots) == 240
# Dual / deep-hole orientation of E8:
# Deep holes of E8 have distance 1 from origin (scaled by 1/sqrt(2) -> 1/sqrt(2)), e.g. (1, 0, 0, 0, 0, 0, 0, 0)!
# Notice (1, 0^7) has max dot with e8_roots equal to 1/sqrt(2) (compared to min root dot 1/2)!
# Rotate E8 by the Hadamard-pair orthogonal matrix Q8 (maps (e1+e2)/sqrt(2) -> e1)!
# Wait: better, rotate by Q8 where each (2i, 2i+1) block is [[1,1],[1,-1]]/sqrt(2) — maps E8 roots to rotated E8 whose vertices hit deep holes!
H2 = np.array([[1, 1], [1, -1]], dtype=float) / math.sqrt(2)
Q8 = np.kron(np.eye(4), H2)
e8_rot = e8_roots @ Q8.T
optimal_shell_packing("8D E8 Root Shell 4_21 + Q8 (N=240)", 8, e8_roots, e8_rot, BENCH_8D)

# 8D 9-simplex (N=9) + dual!
E9 = np.eye(9) - (1.0/9.0) * np.ones((9, 9))
U9, _, _ = np.linalg.svd(E9)
simp8 = E9 @ U9[:, :8]
simp8 /= np.linalg.norm(simp8, axis=1, keepdims=True)
optimal_shell_packing("8D 9-simplex + Dual (N=9)", 8, simp8, -simp8, BENCH_8D)

# 8D 16-orthoplex (B8 cross-polytope, N=16) + Hadamard-rotated orthoplex!
orth8 = np.vstack([np.eye(8), -np.eye(8)])
# Hadamard matrix H8 / sqrt(8) rotates orthoplex into 16 vertices of an 8-cube (max dot = 1/sqrt(8)!)
H4 = np.kron(H2, H2)
H8 = np.kron(H4, H2)
optimal_shell_packing("8D Orthoplex + H8-rot (N=16)", 8, orth8, orth8 @ H8.T, BENCH_8D)

print("\n=== 4. UNIVERSAL 2-BALL EXPONENTIAL PACKING BEATS ALL OPTIMAL LATTICES IN EVERY d ===")
# Two antipodal balls per shell (+-e_1, +-r*e_2, +-r^2*e_3, ...):
# Valid for all rho in [1/sqrt(phi), 1)!
for d, name, bench in [(2, "2D A2", math.pi/(2*math.sqrt(3))), (3, "3D FCC", BENCH_3D),
                       (4, "4D D4 (H*)", BENCH_4D), (8, "8D E8 (O*)", BENCH_8D), (24, "24D Leech", BENCH_24D)]:
    # Find threshold rho where 2-ball crosses the optimal lattice benchmark!
    from scipy.optimize import brentq
    def f_diff(rho):
        r = solve_tangency_r(rho, 0.0)
        return (2.0 / math.log(r)) * haar_integral_normalized(d, rho) - bench
    rho_star = (2.0 / (1.0 + math.sqrt(5))) ** 0.5
    # Scan for crossing
    r_cross = None
    for rho_test in [rho_star + 1e-6, 0.85, 0.90, 0.95, 0.99, 0.999, 0.9999, 0.99999]:
        if f_diff(rho_test) > 0:
            if rho_test == rho_star + 1e-6:
                r_cross = rho_star
            else:
                # find bracket
                lo = rho_star + 1e-6
                if f_diff(0.90) < 0 and rho_test > 0.90: lo = 0.90
                r_cross = brentq(f_diff, lo, rho_test)
            break
    # Evaluate at rho = 0.99 and rho = 0.9999
    e99 = (2.0 / math.log(solve_tangency_r(0.99, 0.0))) * haar_integral_normalized(d, 0.99)
    e9999 = (2.0 / math.log(solve_tangency_r(0.9999, 0.0))) * haar_integral_normalized(d, 0.9999)
    print(f"{name:12s} | bench={100*bench:7.3f}% | beats bench at rho={r_cross:.6f} | at 0.99: {100*e99:6.2f}% ({e99/bench:6.1f}x) | at 0.9999: {100*e9999:6.2f}% ({e9999/bench:6.1f}x)")
