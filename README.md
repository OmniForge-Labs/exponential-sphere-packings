# Exponential, Modular, and Division-Algebra Hyperbolic Sphere Packings

> **Status:** Technical research artifact and machine-checked formalization — *not yet externally peer reviewed*.

Exact geometric constructions, overlap-checked numerical verifiers, visualizations, and **zero-sorry Lean 4.36.0 kernel-checked proofs** spanning scale-covariant sphere packings across Euclidean, exponential, modular, and division-algebra hyperbolic spaces:

1. **Complex exponential $e^z : \mathbb{C} \to \mathbb{C}^\times$**: domain cylinders $\mathbb{C}/2\pi i\mathbb{Z}$, Doyle spirals, 2-arm tongue limits, and Apollonian–exponential towers.
2. **Higher-dimensional & quaternionic exponentials ($e^q \in \mathbb{H}^\times$, $\mathbb{R}^d \setminus \{0\}$)**: exact polytope & cavity packings in 3D, 4D, 8D, and 24D exceeding congruent lattice densities (FCC, $D_4$, $E_8$, $\Lambda_{24}$) at both Haar/log-average and worst-case Euclidean density $\eta_{\inf}$, plus period-compatible embeddings of $A_2, D_4, E_8, \Lambda_{24}$ into $\mathbb{C}^n / (2\pi i\mathbb{Z})^n$ at maximal univalent radius $r = \pi$.
3. **Modular $j(\tau)$ on $PSL(2,\mathbb{Z})\backslash\mathbb{H}^2$ and Weierstrass $\wp(z)$**: Ford-circle Böröczky optimum $\frac{3}{\pi}$, an exact infinite rational sub-Ford circle chain reaching $99.111\%$, the Heegner maximal univalent disk at $\tau_* = i\sqrt{2}$ ($j = 8000$), and 3-fold symmetric orbifold packings under $\wp(z)$.
4. **The Four Normed Division Algebras ($\mathbb{R}, \mathbb{C}, \mathbb{H}, \mathbb{O}$) in Hyperbolic Space ($\mathbb{H}^2 \to \mathbb{H}^3 \to \mathbb{H}^5 \to \mathbb{H}^9$)**: universal Ford-sphere Farey disjointness theorems over $\mathbb{Z}$, $\mathbb{Z}[i]$ (Picard), $\mathbb{Z}[\omega]$ (Eisenstein), Hurwitz quaternions $\mathcal{H} = D_4$ ($\mathbb{H}^5$, Apéry's $\zeta(3)$), and Coxeter integral octonions $\mathcal{O}_{E_8} = E_8$ ($\mathbb{H}^9$, $\zeta(5)$), together with the shared rational Pell deep-hole sub-Ford tower.

---

## Summary of Main Results

### 1. Universal $d$-Dimensional Haar Volume Identity
By the $d$-dimensional Poisson kernel, a Euclidean $d$-ball $B^d(w_0, \rho|w_0|) \subset \mathbb{R}^d \setminus \{0\}$ has exact scale-invariant Haar volume for all $d \ge 2$:
$$V_{\mathrm{Haar}}^{(d)}(\rho) = \int_{|w - e_1| \le \rho} \frac{d^d w}{|w|^d} = \omega_{d-1}\int_0^\rho \frac{r^{d-1}}{1 - r^2}\,dr$$
By Fubini's theorem over one multiplicative period $\delta = \ln r_{\mathrm{step}}$, the **exact log-average Euclidean density** of any scale-invariant packing equals its Haar density $\eta_{\mathrm{Haar}}^{(d)} = \frac{N}{\delta}\int_0^\rho \frac{r^{d-1}}{1 - r^2}\,dr$.

### 2. Bounded-Scale Exponential Packings vs. Congruent Lattice Benchmarks

| Dimension & Packing | Radial Step $r$ | Worst-Case $\eta_{\inf}$ | Exact $\eta_{\mathrm{Haar}}$ | Peak $\eta_{\sup}$ | Congruent Lattice Benchmark |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **2D** Doyle $(3,0)$ ($N=3$, $\rho=\frac{\sqrt{3}}{2}$) | $5+2\sqrt{6} \approx 9.90$ | $84.93\%$ | **$90.71\%$** | $96.29\%$ | $A_2$: $90.69\%$ |
| **2D** $(3,0)$ Depth-2 Apollonian tower (9 orbits) | $5+2\sqrt{6}$ | **$95.26\%$** | **$97.13\%$** | $98.44\%$ | $A_2$: $90.69\%$ |
| **2D** Single-orbit 2-arm $(2,0)_\rho$ ($\rho \in [\varphi^{-1/2}, 1)$) | $\frac{2\rho^2}{1-\rho^2}$ | $\to 78.07\%$ | **$\to 100\%$** | $\to 100\%$ | $A_2$: $90.69\%$ |
| **3D** Tetrahedron + Dual ($N=4$, $\rho=\sqrt{2/3}$, kiss $=9$) | $3+2\sqrt{2} \approx 5.83$ | $69.09\%$ | **$74.82\%$** | $80.97\%$ | FCC/Kepler: $74.05\%$ |
| **3D** Tet+Dual + 14 Cavities (6 edge $\sin 15^\circ$ + 8 face) | $3+2\sqrt{2}$ | **$74.54\%$** | **$81.14\%$** | $87.26\%$ | FCC/Kepler: $74.05\%$ |
| **4D** Quaternionic $e^q$ 24-cell $2T$ + Dual ($N=24$, kiss $=20$) | $\frac{1+2\sqrt{2}+2\sqrt[4]{2}}{3} \approx 2.07$ | $59.96\%$ | **$62.20\%$** | $64.83\%$ | $D_4$: $61.69\%$ |
| **4D** 24-cell + 216 Pockets (240 spheres/shell) | $\approx 2.07$ | **$64.97\%$** | **$66.39\%$** | $68.05\%$ | $D_4$: $61.69\%$ |
| **8D** Staggered Antipodal + 126-$E_7$ Collar ($\rho=0.98$) | $\sqrt{99} \approx 9.95$ | **$30.36\%$** | **$33.02\%$** | $36.72\%$ | $E_8$: $25.37\%$ |
| **8D** Staggered Antipodal ($\rho=0.9999$) | $141.4$ | **$48.70\%$** | **$67.50\%$** | $82.72\%$ | $E_8$: $25.37\%$ |
| **24D** Staggered Antipodal ($\rho=0.9999$) | $141.4$ | **$47.05\%$** | **$55.53\%$** | $68.71\%$ | $\Lambda_{24}$: $0.193\%$ |

*(In every dimension $d \ge 2$, the staggered antipodal packing $w_k = (-1)^k \left(\frac{1+\rho}{1-\rho}\right)^{k/2} e_1$ satisfies $\eta_{\mathrm{Haar}}^{(d)} \to 100\%$ and $\eta_{\inf}^{(d)} \to \ge 50\%$ as $\rho \to 1^-$.)*

### 3. Division-Algebra Hyperbolic Horoball Tower ($\mathbb{H}^2 \to \mathbb{H}^3 \to \mathbb{H}^5 \to \mathbb{H}^9$)

| Algebra $\mathbb{A}$ | Cusp Lattice $\Lambda$ | Space | Kissing Units | Cell Volume $\operatorname{Vol}(\mathcal{D})$ | Horoball Density $\eta_{\mathrm{horo}}$ | + Sub-Ford Rational Spheres | Same-Dim Euclidean Lattice |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **$\mathbb{R}$** | $A_1 = \mathbb{Z}$ | $\mathbb{H}^2$ | $2$ ($\{\pm 1\}$) | $\pi / 3$ | **$\frac{3}{\pi} = 95.493\%$** ($\mathbb{H}^2$ Böröczky max) | **$99.111\%$** (chain $C_m$, $m\ge 4$) | $A_2$: $90.69\%$ |
| **$\mathbb{C}$** | $\mathbb{Z}[i]$ (Picard) | $\mathbb{H}^3$ | $4$ ($C_4$) | $2G/3$ (full cell) | **$\frac{3}{4G} = 81.881\%$** (Catalan $G$) | **$84.661\%$** (Pell + chains) | FCC: $74.05\%$ |
| **$\mathbb{C}$** | $A_2 = \mathbb{Z}[\omega]$ | $\mathbb{H}^3$ | $6$ ($C_6$) | $V_0 / 2$ (full cell) | **$\frac{\sqrt{3}}{2V_0} = 85.328\%$** ($\mathbb{H}^3$ Böröczky max) | **$87.881\%$** (centroids + chains) | FCC: $74.05\%$ |
| **$\mathbb{H}$** | Hurwitz $\mathcal{H} = D_4$ | $\mathbb{H}^5$ | $24$ ($2T$) | $\frac{7}{40}\zeta(3)$ (GL32 err $4.6\times 10^{-9}$) | **$\frac{5}{7\zeta(3)} = 59.422\%$** (Apéry $\zeta(3)$) | **$59.929\%$** (3 Pell + 12 edge) | $D_5$: $46.53\%$ |
| **$\mathbb{O}$** | Coxeter $\mathcal{O}_{E_8} = E_8$ | $\mathbb{H}^9$ | $240$ ($\Phi(E_8)$) | $0.0324041 \pm 2.7\times 10^{-6}$ ($\frac{1}{32}\zeta(5)$: $+0.06\sigma$) | **$24.110\% \pm 0.002\%$** ($\frac{1}{4\zeta(5)}$) | **$24.147\%$** (135 Pell + 120 edge) | $\Lambda_9$: $14.58\%$ |

- **Heegner Univalent Disk for $j(\tau)$:** The unique maximal finite hyperbolic disk strictly inside $\mathcal{F} \subset \mathbb{H}^2$ centers at $\tau_* = i\sqrt{2}$ ($j(i\sqrt{2}) = 20^3 = 8000$), with Euclidean circle $|\tau - \frac32 i| \le \frac12$, hyperbolic radius $\frac12\ln 2$, and density $\frac{9}{\sqrt{2}} - 6 \approx 36.396\%$.
- **Multivariable Period-Compatible Packings $E_n(z) = (e^{z_1}, \dots, e^{z_n})$:** $A_2 \subset \mathbb{C}^1$, $D_4 \subset \mathbb{C}^2$, $E_8 \subset \mathbb{C}^4$, and $\Lambda_{24} \subset \mathbb{C}^{12}$ each admit an orthogonal minimal period frame, embedding into $\mathbb{C}^n / (2\pi i\mathbb{Z})^n$ at maximal univalent radius $r = \pi$.

---

## Four-Way Verification Partition

To maintain strict epistemic boundaries, every claim in this repository belongs to exactly one of four verification tiers:

1. **Tier 1 — Kernel-Checked Lean 4.36.0 Proofs (zero `sorry`, zero `native_decide`, zero custom axioms):**
   - [`lean/ExpPackingProofs.lean`](lean/ExpPackingProofs.lean): 2D Doyle $(3,0)$ tangency/non-overlap in $\mathbb{Z}[\sqrt{6}]$, universal 2-arm Golden Ratio elimination, 3D Tet+Dual tangency/non-overlap in $\mathbb{Z}[\sqrt{2}]$, 4D 24-cell quartic tangency in $\mathbb{Z}[2^{1/4}]$ + exhaustive $24\times 24$ verification of zero intra-shell overlap and exact kissing number $8+6+6=20$, and exact $D_4$/$E_8$ even unimodular orthogonal period frames.
   - [`lean/Track12Proofs.lean`](lean/Track12Proofs.lean): $d$-D staggered antipodal same/opposite-parity identities, mod-8 algebraic proof of $\langle u, v\rangle \le 4$ for distinct $2E_8$ roots + certification of all 126 orthogonal $E_7$ roots, universal Ford-circle Farey theorem over $\mathbb{Z}$, Heegner $\tau_* = i\sqrt{2}$ equidistance in $\mathbb{Z}[\sqrt{2}]$, universal infinite rational sub-Ford chain $C_m$ ($\forall m \in \mathbb{Z}$), and bottom cusp triple $120^2 + 209^2 = 241^2$.
   - [`lean/BianchiH3Proofs.lean`](lean/BianchiH3Proofs.lean): universal 3D Ford-sphere Farey disjointness/tangency over $\mathbb{Z}[i]$ and $\mathbb{Z}[\omega]$, Picard Pell Pythagorean quadruples $(4,4,7;9)$, $(28,28,41;57)$, $(168,168,239;337)$, and Eisenstein centroid towers.
   - [`lean/DivisionAlgebraH5H9Proofs.lean`](lean/DivisionAlgebraH5H9Proofs.lean): Euler's 4-square quaternion norm multiplicativity, Degen's 8-square Cayley–Dickson octonion norm multiplicativity, universal 5D Hurwitz ($\mathbb{H}^5$) and 9D Octonionic $E_8$ ($\mathbb{H}^9$) Ford-sphere disjointness, and the universal covering-radius-$\frac{1}{\sqrt{2}}$ Pell tower.
2. **Tier 2 — Analytical Derivations:** Poisson-kernel $d$-D Haar volume integral, Fubini equivalence between log-average Euclidean density and Haar density, universal $\eta_{\inf}^{(d)} \to \ge 50\%$ staggered-antipodal asymptotics, and classical Humbert/Böröczky/Kellerhals hyperbolic volume formulas.
3. **Tier 3 — Deterministic High-Precision Numerical & Overlap Verifiers (`scripts/*.py`):** Exact incomplete-beta ball-intersection density profiles $[\eta_{\inf}, \eta_{\mathrm{Haar}}, \eta_{\sup}]$, pairwise non-overlap checks across consecutive shells (e.g. all 720 4D hyperspheres in `verify_4d_240.py`), 15-digit $j(\tau)$ and trigonometric-series Weierstrass $\wp(z)$ evaluations, and piecewise-smooth 32-point Gauss–Legendre verification of $\operatorname{Vol}_{\mathbb{H}^5}(\mathcal{D}(D_4)) = \frac{7}{40}\zeta(3)$ (error $4.55\times 10^{-9}$).
4. **Tier 4 — Monte Carlo Estimation (Explicit Uncertainty):** 15,000,000-sample uniform Voronoi sampling via the Conway–Sloane $E_8$ decoder yielding $\operatorname{Vol}_{\mathbb{H}^9}(\mathcal{D}(E_8)) = 0.0324041 \pm 2.7 \times 10^{-6}$ (consistent with $\frac{1}{32}\zeta(5) = 0.0324040$ within $+0.06\sigma$).

---

## Figures

| 2D $e^z$: Doyle, Tongues & Apollonian | 3D, 4D $e^q$ 24-Cell & Universal $d$-D |
| :---: | :---: |
| ![2D exp(z) packings](figures/exp_z_packing.png) | ![3D/4D/d-D exponential packings](figures/hyper_exp_packing.png) |

| 8D Antipodal, Modular $j(\tau)$ & Elliptic $\wp(z)$ | 3D Hyperbolic Bianchi $\mathbb{H}^3$ (Picard & Eisenstein) |
| :---: | :---: |
| ![8D antipodal and modular j/wp](figures/track12_e8_modular.png) | ![3D hyperbolic Bianchi packings](figures/bianchi_h3_packing.png) |

### Unified Four Division Algebras ($\mathbb{H}^2 \to \mathbb{H}^3 \to \mathbb{H}^5 \to \mathbb{H}^9$)
![Four division algebras hyperbolic tower](figures/division_algebra_hyperbolic.png)

---

## Reproducing & Verifying Everything

Requires Lean 4 (`v4.36.0`) and Python 3 with `numpy`, `scipy` (and `matplotlib` for figure regeneration):

```bash
bash verify_all.sh
```

To regenerate all five figures from scratch:

```bash
python3 scripts/plot_2d_exp.py
python3 scripts/plot_hyper_packing.py
python3 scripts/plot_track12.py
python3 scripts/plot_bianchi_h3.py
python3 scripts/plot_division_algebras.py
```

---

## Authorship & Accountability

Prepared by Dustin Reed (Omniforge Labs) with AI-assisted drafting, numerical exploration, and Lean 4 formalization. The author assumes responsibility for all content. Licensed under [MIT](LICENSE).
