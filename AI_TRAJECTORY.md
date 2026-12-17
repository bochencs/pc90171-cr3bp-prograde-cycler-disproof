# AI Trajectory — PC-90171 (Disproof of Universal Saddle-Center Birth for Symmetric Prograde Cycler Families in the Restricted Three-Body Problem)

Date: 2026-12-17 UTC
Model: GPT-6 series (xhigh)
Full redacted session record: [`trace/session_trace.jsonl`](trace/session_trace.jsonl) (845 chronological events across initial session `2026-12-17T06:44:09.412Z`–`2026-12-17T07:33:14.787Z` and revision session `2026-12-17T13:38:29.774Z`–`2026-12-17T14:01:13.872Z`, carrying original per-event millisecond UTC wall-clock timestamps from the local session logs)

## Chronological Summary of Working Sessions

1. **Problem formulation and $(5, 5)$ strict-admissibility component discovery (`2026-12-17T06:44:09.412Z` – Stage 1)**:
   - Analyzed the PC-90171 connected-component formulation and Ross and Roberts-Tsoukkas (`arXiv:2606.29189v3`), identifying how non-transverse boundary exits ($\dot{y} = 0$ outer contact and $y = \dot{y} = 0$ inner tangency) can isolate an open connected component $J = (Y_*, 0)$ ($Y_* \in (-5\epsilon, -3\epsilon) < 0$, $\epsilon = 10^{-25}$) of admissible $(5, 5)$ prograde cyclers on which $C'(Y) \in (-0.71, -0.68) < 0$.
2. **286/320-bit dyadic Taylor-tube certification, 100-digit Cartesian cross-check, and Lean 4.35.0 formalization (`2026-12-17T07:33:14.787Z` – Stage 2)**:
   - Certified the $(5, 5)$ strict-component counterexample in `verify_pc90171.py` (286-bit) and `verify_refined_320bit.py` (320-bit), verified unregularized physical Cartesian integration in `physical_cartesian_iv_check.py`, and formalized the topological component isolation in `Component.lean` (Lean 4.35.0).
3. **Unrestricted continuation audit and discovery of the collision-bounded $(5, 2)$ prograde cycler family (`2026-12-17T13:38:29.774Z`–`2026-12-17T14:01:13.872Z` – Stage 3)**:
   - Addressed the review inquiry regarding unrestricted smooth periodic-orbit continuation beyond non-transverse axis contacts: traced the unrestricted $(5, 5)$ continuation numerically and conducted a single-ejection Levi-Civita continuation search, discovering a $(5, 2)$ symmetric prograde cycler family near $\mu \approx 0.445614$ and $\bar{C} \approx 3.446803$ whose **entire maximal classical collision-free periodic-orbit branch** $(C_-, C_+)$ terminates at both endpoints in genuine physical left-primary collisions ($x_0 \to -\mu$, $\dot{y}_0 \to -\infty$, finite limiting period, unattained supremum $C_+$).
   - Certified the $(5, 2)$ collision-bounded branch and its uniform planar return hyperbolicity ($-80000 < \operatorname{tr} D\mathcal{P}_C < -50000$, ruling out any $+1$ or $-1$ multiplier or symmetry-breaking bifurcation anywhere on the branch) in 432-bit exact integer dyadic arithmetic (`verify_collision.py`, `boxes.txt`, `verify_return.py`).
