# Disproof of Universal Saddle-Center Birth for Symmetric Prograde Cycler Families in the Restricted Three-Body Problem

**PC-90171 · Celestial mechanics & dynamical systems**

The universal saddle-center birth conjecture for symmetric prograde cycler families in the planar circular restricted three-body problem (Ross and Roberts-Tsoukkas, *Phys. Rev. E* **114**, L052201, 2026; [arXiv:2606.29189v3](https://arxiv.org/abs/2606.29189v3), p. L052201-4) **is false** under the strict Jacobi-window, interior-realm, and transverse-crossing definitions of PC-90171.

At the exact rational/decimal mass parameter

$$\mu = 0.3909344021767164089710534650760174031189071126866257732574 \in \left(0, \tfrac{1}{2}\right]$$

and directed outer crossing counts $(k_1, k_2) = (5, 5)$, there exists an entire non-singleton connected component $\gamma(J) \subset \mathcal{A}$ ($J = (Y_*, 0)$, $-5\epsilon < Y_* < -3\epsilon$, $\epsilon = 10^{-25}$) of collision-free least-period symmetric prograde cyclers inside the strict Jacobi window $C_{\min}(\mu) < C < 2\Omega(l, 0)$ whose Jacobi constant satisfies

$$-0.71 < \frac{dC}{dY} < -0.68 < 0 \quad \text{on } J, \qquad C_0 + 3\epsilon < \sup_{\gamma(J)} C = C(Y_*) < C_0 + 5\epsilon$$

with $C_0 = 3.8279837850534397118937440872381908607023177282571748663609$, **and no admissible orbit in the family attains $\sup C$**. In particular, $\sup C$ is not attained at a nondegenerate saddle-center.

## Proof Architecture

[PROOF.md](PROOF.md) establishes the counterexample via computer-assisted rigorous interval enclosures and topological component isolation:

1. **Levi-Civita regularized Taylor enclosures and uniform Banach contraction (§§2–4):** Regularizing both primary charts and propagating high-order validated Taylor tubes and variational matrices in exact integer dyadic arithmetic (`BITS = 286` and `BITS = 320`, zero floating-point) certifies $\|I - A \mathcal{F}_z\|_\infty < 0.001$ across the entire parameter box $|Y| \le 8\epsilon$, producing a smooth one-dimensional shooting graph with $-0.71 < C'(Y) < -0.68$.
2. **Whole-step admissibility, least period, and boundary exits (§§3, 5):** Closed-tube sign enclosures certify $x_3 < -1.1 < x(t) < 1.1 < x_2$, $r_1, r_2 > 0.03$, strict inner-neck passage $2\Omega(l, s) > 3.93 > C > 3.82 > C_{\min}(\mu)$, exactly two transverse $x = l$ crossings per period (ruling out every proper subperiod $0 < d < P$), five downward left outer hits, five upward right outer hits, zero retrograde outer hits, and twelve inner transverse $y = 0$ hits throughout $J = (Y_*, 0)$. At $Y \downarrow Y_*$ the left outer symmetry hit develops a stationary cubic contact ($\dot{y} = 0$), and at $Y \uparrow 0$ the junction develops an inner quadratic tangency ($y = \dot{y} = 0$), excluding both endpoints from $\mathcal{A}$.
3. **Whole-component isolation and strict non-attainment (§6 and [Component.lean](Component.lean)):** Local implicit-function recovery of $(X, Y, C, T, S)$ from any nearby admissible triple $(x(0), \dot{y}(0), P)$ proves relative openness of $\gamma(J)$ in $\mathcal{A}$, while compactness of $\gamma([Y_*, 0])$ and exclusion of both endpoints prove relative closedness. Hence $\gamma(J)$ is a complete connected component of $\mathcal{A}$ on which $C$ strictly decreases from its unattained supremum $C(Y_*)$.

## Offline Verification

Zero-float 286-bit and 320-bit pure-stdlib Python certificates, unregularized 100-digit `mpmath.iv` physical-time Cartesian integration cross-check, and four formal theorems in [Component.lean](Component.lean) (Lean 4.35.0 with Mathlib `v4.35.0`, standard axioms only):

```sh
python3 -IB verify_pc90171.py
python3 -IB verify_refined_320bit.py
sh check_lean.sh
python3 -IB physical_cartesian_iv_check.py
shasum -a 256 -c SHA256SUMS.txt
```

If Mathlib `.olean` artifacts are not pre-populated in `MATHLIB_CACHE`, run `lake exe cache get && lake build` before `sh check_lean.sh`.
