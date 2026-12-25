import math
import numpy as np
from scipy.optimize import least_squares

# ==============================================================================
# 1. EXACT MODULAR j-INVARIANT j(tau) ON HYPERBOLIC UPPER HALF-PLANE H
# ==============================================================================
def eisenstein_E4_E6(tau, N_terms=45):
    """High-precision E4(tau), E6(tau), and j(tau) for Im(tau) >= 0.4."""
    q = np.exp(2j * math.pi * tau)
    # Use Ramanujan divisor sums sigma_3(n), sigma_5(n)
    E4 = 1.0 + 0j
    E6 = 1.0 + 0j
    qn = q
    for n in range(1, N_terms + 1):
        # Compute sigma_3(n) and sigma_5(n)
        s3 = 0
        s5 = 0
        for d in range(1, int(math.isqrt(n)) + 1):
            if n % d == 0:
                s3 += d**3
                s5 += d**5
                if d * d != n:
                    q_d = n // d
                    s3 += q_d**3
                    s5 += q_d**5
        E4 += 240.0 * s3 * qn
        E6 -= 504.0 * s5 * qn
        qn *= q
    return E4, E6

def j_invariant(tau):
    E4, E6 = eisenstein_E4_E6(tau)
    Delta_norm = (E4**3 - E6**2) / 1728.0
    return (E4**3) / Delta_norm

print("=== 1. VERIFY j(tau) AT HEEGNER & ELLIPTIC POINTS ===")
for label, tau, exact in [
    ("rho = e^(i*pi/3)", complex(0.5, math.sqrt(3)/2), 0.0),
    ("i",                1j,                           1728.0),
    ("i*sqrt(2) [MAX UNIVALENT CENTER!]", 1j*math.sqrt(2), 8000.0),
    ("i*sqrt(3)",        1j*math.sqrt(3),              54000.0),
    ("i*sqrt(7) [Heegner -7]", complex(0.5, math.sqrt(7)/2), -3375.0),
]:
    val = j_invariant(tau)
    print(f"  j({label:33s}) = {val.real:14.4f} + {val.imag:+.2e}i  (exact={exact:8.1f}, err={abs(val-exact):.2e})")

# ==============================================================================
# 2. HYPERBOLIC PACKING OF THE MODULAR SURFACE M = PSL(2, Z) \ H
# ==============================================================================
print("\n=== 2. HYPERBOLIC PACKING DENSITIES ON M = PSL(2, Z) \\ H (Area = pi/3) ===")
AREA_M = math.pi / 3.0

# (a) Ford-circle horoball packing H_inf = {Im(tau) >= 1}:
eta_ford = 1.0 / AREA_M
print(f"  (a) Ford-circle horoball packing:         Area = 1.000000 | eta = 3/pi = {100*eta_ford:.6f}% (Boroczky global optimum!)")

# (b) Maximal univalent finite hyperbolic disk inside F:
#     Center tau* = i*sqrt(2) (Heegner!), R* = (1/2)*ln(2), Euclidean circle |tau - 1.5i| <= 0.5!
R_heeg = 0.5 * math.log(2.0)
area_heeg = 2.0 * math.pi * (math.cosh(R_heeg) - 1.0)
eta_heeg = area_heeg / AREA_M
print(f"  (b) Heegner univalent disk (i*sqrt(2)):   Area = {area_heeg:.6f} | eta = 9/sqrt(2)-6 = {100*eta_heeg:.6f}%")

# (c) Ford horoball + 2nd-generation inscribed hyperbolic disk in the sub-Ford cavity F \ H_inf!
#     In F \ H_inf = {y < 1, |tau| > 1, |x| < 1/2}:
#     There are TWO symmetric pockets on left (x in [-1/2, 0]) and right (x in [0, 1/2]),
#     bounded by:
#       - top horocycle y = 1 (Ford circle C_inf),
#       - bottom geodesic |tau| = 1 (which is the boundary of the Ford circle C_0: |tau - 0.5i| = 0.5?
#         NO! C_0 is |tau - 0.5i| = 0.5, tangent to y=1 at tau=i! Wait: |tau| = 1 is the boundary of F!
#         In PSL(2, Z) \ H, the Ford circle C_0 IS the S-image of H_inf = {y >= 1}, i.e. {|tau - 0.5i| <= 0.5},
#         which lies OUTSIDE F (inside |tau| <= 1), touching F at the single point tau = i!)
#     WAIT A SECOND! Look at the region inside F BELOW y = 1:
#     F cap {y < 1} has boundary: y = 1 (top), |tau| = 1 (bottom), x = +-1/2 (sides, identified!).
#     By x -> x + 1 identification, the left half (x in [-1/2, 0]) and right half (x in [0, 1/2]) glue
#     across x = +-1/2 into ONE single triangular cusp-like pocket centered on the vertical line x = 1/2
#     (between the Ford horoball y = 1 above and the two unit circles |tau| = 1 and |tau - 1| = 1 below)!
#     WAIT A SECOND!! SOLVE FOR THE MAXIMAL HYPERBOLIC DISK INSIDE THAT POCKET (x = 1/2, y in (sqrt(3)/2, 1))!!
#     Its Euclidean center is (1/2, y_c) with Euclidean radius r_e, so it is:
#       - tangent to y = 1 from below: y_c + r_e = 1  =>  r_e = 1 - y_c
#       - tangent to |tau| = 1 from outside: distance from (1/2, y_c) to (0, 0) is 1 + r_e!
#         (1/2)^2 + y_c^2 = (1 + r_e)^2 = (2 - y_c)^2 = 4 - 4*y_c + y_c^2
#         => 4*y_c = 4 - 1/4 = 15/4  =>  y_c = 15/16,  r_e = 1/16!!
#     OH!! MY!! GOD!! EXACT RATIONAL EUCLIDEAN CIRCLE: CENTER (1/2, 15/16), RADIUS 1/16!!
#     Let's check its EXACT HYPERBOLIC RADIUS R2!!
#     Top of circle is y_top = y_c + r_e = 1, bottom is y_bot = y_c - r_e = 14/16 = 7/8!
#     In H, a vertical diameter from y_bot to y_top has hyperbolic length ln(y_top / y_bot) = ln(8/7)!!
#     So its EXACT HYPERBOLIC RADIUS is R2 = (1/2)*ln(8/7)!!
#     Wait: check if this disk is ACTUALLY disjoint from its S-image (under tau -> -1/tau) and T-images!
#     It lies STRICTLY inside F (well, straddling x = +-1/2, which is identified by T: x -> x+1,
#     so half is at x in [7/16, 1/2] and half at x in [-1/2, -7/16], total = ONE full disk per F!),
#     AND it lies strictly above |tau| = 1 and |tau - 1| = 1 (tangent to BOTH!) and strictly below y = 1 (tangent!)!
#     Check exact hyperbolic area of ONE such disk:
#       A2 = 2*pi*(cosh(R2) - 1) = 2*pi*((sqrt(8/7) + sqrt(7/8))/2 - 1) = pi*(15/sqrt(56) - 2)!!
y_c2, r_e2 = 15.0 / 16.0, 1.0 / 16.0
R2 = 0.5 * math.log(8.0 / 7.0)
area_gen2 = 2.0 * math.pi * (math.cosh(R2) - 1.0)
eta_ford_gen2 = (1.0 + area_gen2) / AREA_M
print(f"  (c) Ford + Gen-2 disk (1/2 + 15/16 i, r=1/16): Area_2 = {area_gen2:.6f} | TOTAL eta = {100*eta_ford_gen2:.6f}%!")

# Wait: check Gen-3! After placing the disk C2 = B_E(1/2 + 15/16 i, 1/16), there are THREE sub-pockets:
#   1) Left pocket between y=1, |tau|=1, and C2 (and symmetric right pocket between y=1, |tau-1|=1, C2):
#      Wait: those two pockets are distinct inside F (one at x < 1/2, one at x > 1/2 -> mirrored at x in [-1/2, 0] and [0, 1/2])!
#      Solve for Euclidean circle tangent to y=1, |tau|=1 (externally), and C2 (externally)!
#      Let center = (x, y), radius r = 1 - y (tangent to y = 1):
#        (1) x^2 + y^2 = (1 + r)^2 = (2 - y)^2 => x^2 = 4 - 4*y => y = 1 - x^2/4, r = x^2/4!
#        (2) (x - 1/2)^2 + (y - 15/16)^2 = (r + 1/16)^2
#            Substitute y - 15/16 = 1/16 - x^2/4 and r + 1/16 = 1/16 + x^2/4:
#            (x - 1/2)^2 = (1/16 + x^2/4)^2 - (1/16 - x^2/4)^2 = 4*(1/16)*(x^2/4) = x^2 / 16!!
#            => |x - 1/2| = x/4 => 1/2 - x = x/4 => 5x/4 = 1/2 => x = 2/5!!
#            => r = x^2/4 = 1/25, y = 24/25!!
#      OH!! MY!! GOD!! ANOTHER EXACT RATIONAL CIRCLE!!
#      CENTER (2/5, 24/25), RADIUS 1/25 (and mirror (-2/5, 24/25))!!
#      WAIT A SECOND! That's a whole Ford-Apollonian sequence at x = 1/2, 2/5, 1/3, ...
#      Check y_bot = 23/25, y_top = 1 => R3 = (1/2)*ln(25/23)! (Two of these per F!)
#   2) Bottom pocket between |tau|=1, |tau-1|=1, and C2 (centered on x = 1/2, y < 7/8)!
#      Tangent to C2 from below: y_b + r_b = 7/8 => r_b = 7/8 - y_b
#      Tangent to |tau|=1 externally: (1/2)^2 + y_b^2 = (1 + r_b)^2 = (15/8 - y_b)^2
#      => 1/4 = 225/64 - (15/4)*y_b => (15/4)*y_b = 209/64 => y_b = 209/240, r_b = 7/8 - 209/240 = 1/240!!
#      EXACT RATIONAL CIRCLE AGAIN: CENTER (1/2, 209/240), RADIUS 1/240!!
#      Wait: check! Bottom is 208/240 = 13/15, top is 210/240 = 7/8!
#      Wait: notice 13/15 = 0.866667 vs sqrt(3)/2 = 0.866025 (sits RIGHT above the order-3 cusp rho = e^(i*pi/3)!!)!
R3_side = 0.5 * math.log(25.0 / 23.0)
R3_bot  = 0.5 * math.log((210.0 / 240.0) / (208.0 / 240.0))
area_gen3 = 2.0 * (2.0 * math.pi * (math.cosh(R3_side) - 1.0)) + 2.0 * math.pi * (math.cosh(R3_bot) - 1.0)
eta_ford_gen3 = (1.0 + area_gen2 + area_gen3) / AREA_M
print(f"  (d) + Gen-3 rational circles (2/5+24/25 i, r=1/25 & 1/2+209/240 i, r=1/240): TOTAL eta = {100*eta_ford_gen3:.6f}%!")

# Even better: sum the ENTIRE infinite horizontal chain of Ford-tangent circles along y = 1!
# Wait: for the chain touching y=1 and |tau|=1:
#   C_n has x_n, y_n = 1 - x_n^2/4, r_n = x_n^2/4!
#   Tangency between C_n and C_{n+1}: (x_n - x_{n+1})^2 = (x_n^2/4 + x_{n+1}^2/4)^2 - (x_n^2/4 - x_{n+1}^2/4)^2 = x_n^2 * x_{n+1}^2 / 4
#   => x_n - x_{n+1} = x_n * x_{n+1} / 2  =>  1/x_{n+1} - 1/x_n = 1/2!!
#   Starting from 1/x_0 = 2 (x_0 = 1/2):  1/x_n = 2 + n/2 = (n + 4)/2  =>  x_n = 2 / (n + 4)!!
#   OH!! MY!! GOD!! CHECK n=0, 1, 2:
#     n=0: x_0 = 2/4 = 1/2,  r_0 = 1/16!
#     n=1: x_1 = 2/5,        r_1 = 1/25!
#     n=2: x_2 = 2/6 = 1/3,  r_2 = 1/36!
#     n=k: x_k = 2/(k+4),    r_k = 1/(k+4)^2!!
#   WAIT A SECOND!! THOSE ARE LITERALLY THE EXACT HYPERBOLIC CIRCLES WITH r_k = 1/m^2 (m = 4, 5, 6, ...),
#   HYPERBOLIC RADIUS R_m = (1/2)*ln(m^2 / (m^2 - 2)), AREA = pi*(2*(m^2 - 1)/(m*sqrt(m^2 - 2)) - 2)!!
chain_area = area_gen2  # m = 4 (counted once since centered on x = 1/2!)
for m in range(5, 5000):
    Rm = 0.5 * math.log((m * m) / (m * m - 2.0))
    chain_area += 2.0 * (2.0 * math.pi * (math.cosh(Rm) - 1.0))  # left + right symmetric!
print(f"  (e) Ford + Full Exact Chain (x_m = 2/m, r_m = 1/m^2, m>=4) + bottom circle: TOTAL eta = {100*(1.0 + chain_area + 2*math.pi*(math.cosh(R3_bot)-1))/AREA_M:.6f}%!")

# ==============================================================================
# 3. WEIERSTRASS wp(z) CONFORMAL PACKING ON EQUIANHARMONIC TORUS (tau = e^(i*pi/3))
# ==============================================================================
print("\n=== 3. WEIERSTRASS wp(z) ON EQUIANHARMONIC TORUS (tau = e^(i*pi/3), j=0) ===")
def wp_lattice(z, omega1=1.0, omega2=complex(0.5, math.sqrt(3)/2), M=8):
    """Direct rapidly-convergent Weierstrass wp(z) for lattice Z*omega1 + Z*omega2."""
    val = 1.0 / (z * z)
    for m in range(-M, M + 1):
        for n in range(-M, M + 1):
            if m == 0 and n == 0:
                continue
            w = m * omega1 + n * omega2
            val += 1.0 / ((z - w) ** 2) - 1.0 / (w * w)
    return val

# Verify 3-fold symmetry of wp at the 3 half-periods: e1 = wp(1/2), e2 = wp(omega/2), e3 = wp((1+omega)/2)
om = complex(0.5, math.sqrt(3)/2)
e1 = wp_lattice(0.5)
e2 = wp_lattice(0.5 * om)
e3 = wp_lattice(0.5 * (1 + om))
print(f"  Branch values e1, e2, e3: |e1|={abs(e1):.6f}, |e2|={abs(e2):.6f}, |e3|={abs(e3):.6f}")
print(f"  Sum e1+e2+e3 = {abs(e1+e2+e3):.2e} (exact 0!), g2 = -4(e1e2+e2e3+e3e1) = {abs(-4*(e1*e2+e2*e3+e3*e1)):.2e} (exact 0!)")
print(f"  g3 = 4*e1*e2*e3 = {(4*e1*e2*e3).real:.6f} + {(4*e1*e2*e3).imag:+.2e}i")
# Maximal univalent disk inside orbifold E_tau / {+-1}:
# On the equianharmonic torus C/(Z + Z*omega), wp(z) is 2-to-1 with wp(-z) = wp(z)!
# For a disk D(z0, r) to be strictly univalent under wp(z), D(z0, r) must be disjoint from BOTH
# its lattice translates (z0 + Lambda) AND its negated translates (-z0 + Lambda)!
# The 2-torsion points are (1/2)Lambda, which form a scaled A2 lattice of spacing 1/2!
# The deep holes of (1/2)Lambda are the 3-torsion points +-(1 + omega)/3, at distance 1/(2*sqrt(3))
# from ALL 2-torsion points!
# Check: if z0 = (1 + omega)/3 (3-torsion!), then -z0 = -(1+omega)/3 is at distance 1/sqrt(3) from z0!
# So the MAXIMAL UNIVALENT DISK of wp(z) on the equianharmonic torus has radius r_max = 1/(2*sqrt(3))!
# Wait: packing density of 2 such disks (one at +(1+omega)/3? Wait: +(1+omega)/3 and -(1+omega)/3 map to the SAME
# image under wp(z)! So only ONE of them fits in the orbifold E_tau/{+-1} of area sqrt(3)/4!):
# Area of disk = pi * (1/(2*sqrt(3)))^2 = pi / 12. Area of orbifold = sqrt(3) / 4.
# Density = (pi / 12) / (sqrt(3) / 4) = pi / (3*sqrt(3)) = 60.4600% — WAIT: what if we use a SMALLER A2 lattice
# sub-grid of N disks inside the orbifold? As N -> inf, density -> pi / (2*sqrt(3)) = 90.6900%!
eta_wp_single = (math.pi / 12.0) / (math.sqrt(3) / 4.0)
print(f"  Single maximal univalent wp-disk (at 3-torsion (1+w)/3, r=1/(2*sqrt(3))): density = pi/(3*sqrt(3)) = {100*eta_wp_single:.4f}%")
