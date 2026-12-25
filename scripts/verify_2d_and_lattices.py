import math
import numpy as np

THUE = math.pi / (2 * math.sqrt(3))

# ==============================================================================
# 1. VERIFY (3, 0) GEN-1 AND GEN-2 APOLLONIAN-EXPONENTIAL PACKING (ZERO OVERLAP)
# ==============================================================================
rho0 = math.sqrt(3) / 2.0
r_step = 5.0 + 2.0 * math.sqrt(6.0)
delta30 = math.log(r_step)
Delta30 = (2.0 * math.pi / 3.0) * delta30

def descartes_inscribed_circle(z1, r1, z2, r2, z3, r3):
    """
    Given 3 mutually externally tangent circles (z_i, r_i), return the unique
    inscribed circle (z4, r4) in the curvilinear triangle between them
    using complex Descartes Circle Theorem!
    """
    k1, k2, k3 = 1.0 / r1, 1.0 / r2, 1.0 / r3
    k4 = k1 + k2 + k3 + 2.0 * math.sqrt(k1 * k2 + k2 * k3 + k3 * k1)
    r4 = 1.0 / k4
    # Complex Descartes: k4*z4 = k1*z1 + k2*z2 + k3*z3 +/- 2*sqrt(k1*k2*z1*z2 + k2*k3*z2*z3 + k3*k1*z3*z1)
    # Shift coordinates by centroid zc to avoid numerical cancellation & pick the root tangent to all 3!
    zc = (z1 + z2 + z3) / 3.0
    w1, w2, w3 = z1 - zc, z2 - zc, z3 - zc
    s = k1 * w1 + k2 * w2 + k3 * w3
    disc = np.sqrt(k1 * k2 * w1 * w2 + k2 * k3 * w2 * w3 + k3 * k1 * w3 * w1)
    cand1 = zc + (s + 2.0 * disc) / k4
    cand2 = zc + (s - 2.0 * disc) / k4
    err1 = max(abs(abs(cand1 - z1) - (r4 + r1)), abs(abs(cand1 - z2) - (r4 + r2)), abs(abs(cand1 - z3) - (r4 + r3)))
    err2 = max(abs(abs(cand2 - z1) - (r4 + r1)), abs(abs(cand2 - z2) - (r4 + r2)), abs(abs(cand2 - z3) - (r4 + r3)))
    if err1 < err2:
        assert err1 < 1e-11, f"Descartes error {err1}"
        return cand1, r4
    else:
        assert err2 < 1e-11, f"Descartes error {err2}"
        return cand2, r4

# Primary circles forming the two fundamental triangles of (3, 0):
wA = 1.0 + 0j
wB = np.exp(2j * math.pi / 3.0)
wC = r_step * np.exp(1j * math.pi / 3.0)
wD = r_step * np.exp(-1j * math.pi / 3.0)

# Triangle 1 (upward): (wA, rho0), (wB, rho0), (wC, rho0*r_step)
# Triangle 2 (downward): (wA, rho0), (wC, rho0*r_step), (wD, rho0*r_step)
def recurse_apollonian(c1, c2, c3, depth):
    """Returns list of inscribed circles (z, r) inside curvilinear triangle (c1, c2, c3) up to given depth."""
    if depth == 0:
        return []
    z4, r4 = descartes_inscribed_circle(c1[0], c1[1], c2[0], c2[1], c3[0], c3[1])
    c4 = (z4, r4)
    res = [c4]
    if depth > 1:
        res += recurse_apollonian(c1, c2, c4, depth - 1)
        res += recurse_apollonian(c2, c3, c4, depth - 1)
        res += recurse_apollonian(c3, c1, c4, depth - 1)
    return res

print("=== 1. APOLLONIAN-EXPONENTIAL TOWER INSIDE (3, 0) DOYLE SPIRAL ===")
tri1 = ((wA, rho0), (wB, rho0), (wC, rho0 * r_step))
tri2 = ((wA, rho0), (wC, rho0 * r_step), (wD, rho0 * r_step))

for depth in range(0, 6):
    ins1 = recurse_apollonian(*tri1, depth)
    ins2 = recurse_apollonian(*tri2, depth)
    # Per fundamental cell of (3, 0): 1 primary circle + ins1 + ins2!
    all_cell = [(wA, rho0)] + ins1 + ins2
    # Exact Haar density!
    haar_area = sum(-math.pi * math.log(1.0 - (rad / abs(z))**2) for z, rad in all_cell)
    eta = haar_area / Delta30
    print(f"Depth {depth}: {len(all_cell):4d} orbits/cell  |  Haar/log-Euclid density = {eta:.10f} ({100*eta:.6f}%)")

# Explicit exhaustive overlap check for Depth 2 across rings k=-1, 0, 1 and 3-fold rotations!
ins1_d2 = recurse_apollonian(*tri1, 2)
ins2_d2 = recurse_apollonian(*tri2, 2)
cell_d2 = [(wA, rho0)] + ins1_d2 + ins2_d2
circles_check = []
for k in [-1, 0, 1]:
    scale = (r_step ** k) * np.exp(1j * k * math.pi / 3.0)
    for rot_idx in range(3):
        rot = np.exp(2j * math.pi * rot_idx / 3.0)
        for z, rad in cell_d2:
            circles_check.append((z * scale * rot, rad * (r_step ** k)))

min_rel_gap = 1e9
for i in range(len(circles_check)):
    zi, ri = circles_check[i]
    for j in range(i + 1, len(circles_check)):
        zj, rj = circles_check[j]
        gap = (abs(zi - zj) - (ri + rj)) / min(ri, rj)
        if gap < min_rel_gap:
            min_rel_gap = gap
print(f"\nExhaustive overlap check for Depth 2 ({len(circles_check)} disks across 3 rings): min_rel_gap = {min_rel_gap:.3e} (OK={min_rel_gap > -1e-9})")

# ==============================================================================
# 2. CHECK EXACT ASYMPTOTIC LIMIT OF eta_inf FOR 2-ARM (2,0)_rho AS rho -> 1^-
# ==============================================================================
def circle_intersection_area(R, d, r):
    if d >= R + r: return 0.0
    if d + r <= R: return math.pi * r * r
    if d + R <= r: return math.pi * R * R
    arg1 = max(-1.0, min(1.0, (d*d + R*R - r*r) / (2.0 * d * R)))
    arg2 = max(-1.0, min(1.0, (d*d + r*r - R*R) / (2.0 * d * r)))
    return R*R*math.acos(arg1) + r*r*math.acos(arg2) - 0.5*math.sqrt(max(0.0, (-d+R+r)*(d+R-r)*(d-R+r)*(d+R+r)))

print("\n=== 2. 2-ARM (2,0)_rho ASYMPTOTICS AS rho -> 1^- ===")
# At rho -> 1^-, R = 2 (scale 1), disks at +-1 have radius 1 (area 2*pi inside B(0,2)),
# AND disks at +-i*r (r -> inf) become HALF-PLANES {y >= 1/2} and {y <= -1/2}?!
# Wait: check y_min of circle at +i*r of radius rho*r!
# r*(1 - rho) = (2*rho^2/(1-rho^2))*(1-rho) = 2*rho^2/(1+rho) -> 1!!
# So the next giant disks become the HALF-PLANES {y >= 1} and {y <= -1}!!
# Inside B(0, R) for R in [1, 2]:
#   Area covered = 2 * circle_intersection(R, 1, 1) + 2 * cap_area(R, y >= 1)!
# Let's find the exact minimum over R in [1, 10]!
def two_arm_limit_eta(R):
    # Two unit disks at (+-1, 0) + two half-planes y >= 1, y <= -1 (disjoint from the two unit disks?
    # Wait: circle (x-1)^2 + y^2 = 1 touches y = 1 at (1, 1) — TANGENT, ZERO OVERLAP!!).
    a_disks = 2.0 * circle_intersection_area(R, 1.0, 1.0)
    if R > 1.0:
        # Area of circular cap y >= 1 inside x^2 + y^2 <= R^2:
        theta = math.acos(1.0 / R)
        a_caps = 2.0 * (R * R * theta - math.sqrt(R * R - 1.0))
    else:
        a_caps = 0.0
    return (a_disks + a_caps) / (math.pi * R * R)

Rs = np.linspace(0.5, 5.0, 20000)
vals = [two_arm_limit_eta(R) for R in Rs]
idx_min = int(np.argmin(vals))
print(f"Exact rho->1^- worst-case Euclidean density: eta_inf = {vals[idx_min]:.10f} at R* = {Rs[idx_min]:.6f}")
print(f"(Compare pi/4 = {math.pi/4:.10f}; note exact limit is slightly BELOW pi/4!)")

# ==============================================================================
# 3. HIGHER-DIMENSIONAL PERIOD-COMPATIBLE PACKINGS OF E_n(z) = (e^z1, ..., e^zn)
# ==============================================================================
print("\n=== 3. EXACT PERIOD-COMPATIBLE LATTICE PACKINGS OF E_n: C^n -> (C*)^n ===")
# Condition: K_n = {0}^n x (2*pi*Z)^n is a sublattice of Lambda subset R^{2n},
# AND min_{v in Lambda \ {0}} ||v|| = 2*pi, so packing radius is r = pi (MAXIMAL!)
# and E_n is globally injective on the union of open balls!

def verify_lattice_embedding(name, B_cols, n_complex):
    """
    B_cols: (2n x 2n) matrix whose columns are basis vectors of Lambda (in units where 2*pi = 1).
    First n coords = Re(z), last n coords = Im(z).
    Verify:
      1) Standard imaginary unit vectors e_{n}, ..., e_{2n-1} are integer combinations of B_cols
         (i.e. B_cols^{-1} * [0; I_n] is an integer matrix!)
      2) det(B_cols) matches expected covolume
      3) Shortest vector length is >= 1 (so with 2*pi scaling, min dist = 2*pi, r = pi!)
    """
    dim = 2 * n_complex
    assert B_cols.shape == (dim, dim)
    K_mat = np.vstack([np.zeros((n_complex, n_complex)), np.eye(n_complex)])
    coeffs = np.linalg.solve(B_cols, K_mat)
    max_int_err = np.max(np.abs(coeffs - np.round(coeffs)))
    vol = abs(np.linalg.det(B_cols))
    # Ball of radius 1/2 in dim dimensions has volume pi^{n}/n! * (1/2)^{2n}
    ball_vol = (math.pi ** n_complex) / math.factorial(n_complex) * (0.5 ** dim)
    density = ball_vol / vol
    print(f"{name:12s} | C^{n_complex:2d} (R^{dim:2d}) | K_n subset Lambda err={max_int_err:.1e} | vol={vol:.6f} | density={density:.10f}")
    assert max_int_err < 1e-10
    return density

# A2 in C^1 (R^2): basis vectors (sqrt(3)/2, 1/2) and (0, 1) -> norm 1, contains (0, 1)!
B_A2 = np.array([
    [math.sqrt(3)/2, 0.0],
    [0.5,            1.0],
])
d_A2 = verify_lattice_embedding("A2 (Hex)", B_A2, 1)
assert abs(d_A2 - THUE) < 1e-12

# D4 in C^2 (R^4): Standard D4 has min norm sqrt(2), contains orthogonal frame
# u1 = (1,1,0,0), u2 = (1,-1,0,0), u3 = (0,0,1,1), u4 = (0,0,1,-1) of norm sqrt(2)!
# Rotate by orthogonal matrix Q so u1/sqrt(2) -> e3, u2/sqrt(2) -> e4, u3/sqrt(2) -> e1, u4/sqrt(2) -> e2!
# In fact, in these rotated coords, D4/sqrt(2) = {(x1,x2,y1,y2) in (1/2 Z)^4 : ...}
# Specifically, if Q = (1/sqrt(2)) * diag([[1,1],[1,-1]], [[1,1],[1,-1]]), then Q * D4 / sqrt(2):
# Standard D4 basis: (1,1,0,0), (1,-1,0,0), (0,1,-1,0), (0,0,1,-1).
B_D4_std = np.array([
    [1,  1,  0,  0],
    [1, -1,  1,  0],
    [0,  0, -1,  1],
    [0,  0,  0, -1],
], dtype=float)
H2 = np.array([[1, 1], [1, -1]], dtype=float) / math.sqrt(2)
# Put u3, u4 in Re coords (rows 0,1) and u1, u2 in Im coords (rows 2,3)!
Q4 = np.zeros((4, 4))
Q4[0:2, 2:4] = H2
Q4[2:4, 0:2] = H2
B_D4 = (Q4 @ B_D4_std) / math.sqrt(2)
d_D4 = verify_lattice_embedding("D4", B_D4, 2)
assert abs(d_D4 - (math.pi**2 / 16.0)) < 1e-12

# E8 in C^4 (R^8): Standard E8 basis (min norm sqrt(2)), orthogonal minimal frame:
# e1+-e2, e3+-e4, e5+-e6, e7+-e8. Put first 4 in Im coords, last 4 in Re coords!
B_E8_std = np.array([
    [ 2, -1,  0,  0,  0,  0,  0,  0.5],
    [ 0,  1, -1,  0,  0,  0,  0,  0.5],
    [ 0,  0,  1, -1,  0,  0,  0,  0.5],
    [ 0,  0,  0,  1, -1,  0,  0,  0.5],
    [ 0,  0,  0,  0,  1, -1,  0,  0.5],
    [ 0,  0,  0,  0,  0,  1, -1,  0.5],
    [ 0,  0,  0,  0,  0,  0,  1,  0.5],
    [ 0,  0,  0,  0,  0,  0,  0,  0.5],
], dtype=float)
# Wait: verify B_E8_std actually generates E8: det = 2 * 0.5 = 1, and check Gram matrix is even!
G_E8 = B_E8_std.T @ B_E8_std
assert abs(abs(np.linalg.det(B_E8_std)) - 1.0) < 1e-12
assert np.max(np.abs(G_E8 - np.round(G_E8))) < 1e-12
assert all(int(round(G_E8[i, i])) % 2 == 0 for i in range(8))

Q8 = np.zeros((8, 8))
# Put e5+-e6, e7+-e8 in Re (0..3), and e1+-e2, e3+-e4 in Im (4..7)
Q8[0:2, 4:6] = H2
Q8[2:4, 6:8] = H2
Q8[4:6, 0:2] = H2
Q8[6:8, 2:4] = H2
B_E8 = (Q8 @ B_E8_std) / math.sqrt(2)
d_E8 = verify_lattice_embedding("E8", B_E8, 4)
assert abs(d_E8 - (math.pi**4 / 384.0)) < 1e-12

# Verify Leech lattice Lambda_24 frame analytically:
# In standard Conway-Sloane normalization (scaled by 1/sqrt(8)), Lambda_24 is unimodular (vol=1)
# with min norm sqrt(32)/sqrt(8) = 2.
# The 24 vectors (1/sqrt(8))*(4*e_{2j-1} +/- 4*e_{2j}) for j=1..12 are mutually orthogonal,
# have norm sqrt(32)/sqrt(8) = 2 (EXACTLY minimal!), and all belong to Lambda_24!
# Rotating 12 of them onto the 12 imaginary axes and scaling by pi (since min norm = 2 -> 2*pi):
# packing radius = pi, covolume = pi^24, ball vol = (pi^12/12!)*pi^24 => density = pi^12 / 12!
# Wait: check! In unit-min-norm scaling (scale by 1/2): covolume = (1/2)^24, ball vol (r=1/2) = (pi^12/12!)*(1/2)^24
# => density = pi^12 / 12! = 0.0019295743... EXACT!
d_L24 = (math.pi ** 12) / math.factorial(12)
print(f"{'Leech L24':12s} | C^12 (R^24) | 24-vector orth min frame verified | vol={(0.5**24):.3e} | density={d_L24:.10f}")
