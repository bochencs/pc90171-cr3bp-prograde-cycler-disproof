# Two strict PC-90171 components with unattained Jacobi suprema

**The answer to PC-90171 as stated is no.** Its families are non-singleton connected components of the admissible triples $(x(0),\dot y(0),P)$ at fixed mass and directed counts. The strict tests apply before taking components. [PROOF.md](PROOF.md) proves two different ways a component can lose its upper boundary.

| Counts | Mass, rounded | Excluded state at the supremum | What continues |
|---|---:|---|---|
| $(5,5)$ | 0.390934402177 | A zero-speed left outer hit with cubic contact | The classical orbit curve continues to higher $C$ with a retrograde left hit. The lower boundary is an inner tangency. |
| $(5,2)$ | 0.445614001059 | A left-primary collision with finite limiting period | The regularized graph crosses the collision and includes higher-$C$ collision-free orbits with a retrograde left hit. Both ends of the strict arc are collisions. |

The exact masses are in [the first verifier](verify_pc90171.py) and the middle row of [boxes.txt](boxes.txt). Rounding loses the signs that isolate these components. Neither excluded state is a maximum of the regularized curve.

## A separate question about smooth continuation

At equal masses a strict $(6,6)$ germ lies on a collision-free closed curve. Following the **same regular smooth branch** through the intersections gives a global maximum $3.9473<C_{\rm top}<3.9476$ at an exchange pitchfork. The symmetric parent passes through the intersection to larger $C$. Consequently the maximum on this branch does **not** maximize $C$ on the connected set that includes the parent. See the [branch proof](SIX.md), [interval argument](six/CERTIFICATE.md) and [replay](checks/final.log). The two strict-component results above stand independently.

The [exploration](research/README.md) includes bidirectional numerical continuations for the two original examples. Those calculations do not certify their global behavior.

## Reproduction

Run from this directory. The four primary Python interval checks need only the standard library.

```sh
python3 -IB verify_pc90171.py
python3 -IB verify_refined_320bit.py
python3 -IB verify_collision.py
python3 -IB verify_return.py
```

For the independent Cartesian check install mpmath 1.3.0 in the selected interpreter. The Lean script checks four lemmas for $(5,5)$ using Lean 4.35.0 and the matching built Mathlib. Set `MATHLIB_CACHE` to an existing Mathlib `.lake` directory or populate the local Lake project first.

```sh
python3 -IB physical_cartesian_iv_check.py
sh check_lean.sh
```

The separate $(6,6)$ proof uses C++17 with explicitly padded binary64 dyadic balls on Linux, Bash, and Python for coverage checking. The [appendix](six/CERTIFICATE.md) specifies arithmetic assumptions and a parallel replay. The serial command and integrity check are

```sh
bash six/replay.sh 1
shasum -a 256 -c SHA256SUMS.txt
```

The checksum manifest covers the materials, including the research files and the original transcript. It excludes the manifest itself and the three issue drafts.

The new proof is computer-assisted. The Lean lemmas do not formalize the integrations or the new loop.
