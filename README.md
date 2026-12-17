# Disproof of Universal Saddle-Center Birth for Symmetric Prograde Cycler Families in the Restricted Three-Body Problem

**PC-90171 · Celestial mechanics & dynamical systems**

We disprove the universal saddle-center birth conjecture for symmetric prograde cycler families in the planar circular restricted three-body problem (Ross and Roberts-Tsoukkas, *Phys. Rev. E* **114**, L052201, 2026; [arXiv:2606.29189v3](https://arxiv.org/abs/2606.29189v3), p. L052201-4) under **both** the strict connected-component formulation of PC-90171 **and** unrestricted smooth collision-free periodic-orbit continuation:

1. **Collision-bounded $(5, 2)$ family under unrestricted smooth collision-free continuation ([PROOF.md](PROOF.md) §8, `verify_collision.py`, `boxes.txt`, `verify_return.py`):** At the exact 101-digit rational mass $\mu \approx 0.445614001059 \in (0, 1/2]$ (`boxes.txt`) and $(k_1, k_2) = (5, 2)$, 432-bit exact integer dyadic Taylor-tube and Banach-contraction enclosures certify a real-analytic family of least-period symmetric prograde $(5, 2)$ cyclers parametrized globally by $C \in (C_-, C_+)$ ($\bar C - 10^{-30} < C_- < \bar C < C_+ < \bar C + 10^{-30}$, $\bar C \approx 3.446802962892$) such that **even after dropping all Jacobi, realm, direction, count, transversality, primitivity, and symmetry filters**, its maximal classical collision-free periodic-orbit continuation terminates at both endpoints in genuine physical left-primary collisions ($x_0 = -\mu - \beta(C)^2 \to -\mu$, $\dot y_0 \to -\infty$, finite limiting period $P \in (0, 36.4)$, $dC / ds_{(x_0, C)} \to 1$), with planar return trace $-80000 < \operatorname{tr} D\mathcal P_C < -50000$ throughout $(C_-, C_+)$ ruling out any $+1$ or $-1$ multiplier or symmetry-breaking bifurcation. Its supremum $\sup C = C_+$ is finite and **unattained** on the entire continued classical family.
2. **Boundary-truncated $(5, 5)$ strict-admissibility component ([PROOF.md](PROOF.md) §§1–7, `verify_pc90171.py`, `Component.lean`):** At $\mu \approx 0.390934402177$ and $(k_1, k_2) = (5, 5)$, 286/320-bit dyadic interval enclosures and four formal Lean 4.35.0 theorems ([Component.lean](Component.lean)) certify a complete connected component $\gamma(J)$ ($J = (Y_*, 0)$, $-5\epsilon < Y_* < -3\epsilon < 0$, $\epsilon = 10^{-25}$, $-0.71 < C'(Y) < -0.68$) of the strict transverse-crossing admissible set $\mathcal A$ bounded by a zero-speed left outer hit at $Y_*$ and an inner tangency at $Y = 0$, on which $\sup_{\gamma(J)} C = C(Y_*)$ is unattained.

## Offline Verification

Zero-float 286-bit, 320-bit, and 432-bit pure-stdlib Python dyadic interval certificates, unregularized 100-digit `mpmath.iv` physical-time Cartesian cross-check, and Lean 4.35.0 formal verification:

```sh
python3 -IB verify_pc90171.py
python3 -IB verify_refined_320bit.py
sh check_lean.sh
python3 -IB physical_cartesian_iv_check.py
python3 -IB verify_collision.py
python3 -IB verify_return.py
shasum -a 256 -c SHA256SUMS.txt
```

If Mathlib `.olean` artifacts are not pre-populated in `MATHLIB_CACHE`, run `lake exe cache get && lake build` before `sh check_lean.sh`.
