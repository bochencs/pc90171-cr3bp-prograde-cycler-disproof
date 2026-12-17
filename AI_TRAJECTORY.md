# AI Trajectory — PC-90171 (Disproof of Universal Saddle-Center Birth for Symmetric Prograde Cycler Families in the Restricted Three-Body Problem)

Date: 2026-12-17 UTC
Model: GPT-6 series (xhigh)
Full redacted session record: [`trace/session_trace.jsonl`](trace/session_trace.jsonl) (410 chronological events, `2026-12-17T06:44:09.412Z` to `2026-12-17T07:33:14.787Z`)

**Timestamp provenance:** [`trace/session_trace.jsonl`](trace/session_trace.jsonl) carries the original per-event UTC wall-clock timestamps from the local session log (`2026-12-17T06:44:09.412Z` to `2026-12-17T07:33:14.787Z`; system clock outputs labeled `CST` reflect the local `UTC+8` timezone). In commit `6171d71`, a headless JSON stdout export without per-line timestamps fell back to synthetic `2.1 s` sequential offsets anchored to the log file's completion `ctime`; all 410 event records and all proof, code, and verification files are unchanged.

## Chronological Summary of Working Sessions

1. **Formulation analysis and grazing-collision search (`2026-12-17T06:44:09.412Z` – Stage 1)**:
   - Reviewed Ross and Roberts-Tsoukkas (*Phys. Rev. E* **114**, L052201, 2026; `arXiv:2606.29189v3`; AAS 25-621) and the strict Jacobi-window, interior-realm, and transverse-crossing conditions of PC-90171.
   - Searched symmetric prograde cycler families for double boundary-exit grazing phenomena and isolated a `(5, 5)` component near `mu = 0.390934402...` bracketed between an inner quadratic junction tangency (`Y = 0`) and a stationary left outer cubic contact (`Y = Y_* in (-5e-25, -3e-25)`).
2. **Levi-Civita regularized integer-dyadic Taylor and Banach contraction certificate (Stage 2)**:
   - Derived the Levi-Civita regularized two-chart shooting system and implemented pure-integer dyadic Taylor tube integration (`BITS = 286` in `verify_pc90171.py` and `BITS = 320` in `verify_refined_320bit.py`) certifying `||Id - A D_z F||_inf < 0.001`, `-0.71 < dC/dY < -0.68`, whole-step collision/realm/neck enclosures, exact `(5, 5)` directed outer counts, zero retrograde hits, and least period `P`.
3. **Whole-component isolation and Lean 4.35.0 formalization (Stage 3)**:
   - Proved local parameter recovery from nearby admissible triples `(x(0), ydot(0), P)` (relative openness) and boundary exclusion at both endpoints `Y_*` and `0` (relative closedness), proving that `gamma((Y_*, 0))` is a complete connected component on which `sup C = C(Y_*)` is strictly unattained.
   - Formalized `arc_component`, `arc_unattained_supremum`, `boundary`, and `last_segment` in `Component.lean` (Lean 4.35.0, standard axioms only).
4. **Independent physical-time Cartesian interval cross-check (`2026-12-17T07:33:14.787Z` – Stage 4)**:
   - Verified the same component directly in unregularized Cartesian coordinates using 100-digit `mpmath.iv` enclosures and exact `Z[s]` defect polynomials in `physical_cartesian_iv_check.py`.
