# Numerical continuation and discovery data

The search uses double precision. One Cartesian cross-check uses binary128. The three proofs in [PROOF.md](../PROOF.md) and [SIX.md](../SIX.md) can be replayed without this directory. In particular, small residuals in the files here are not interval enclosures.

![The equal-mass branch and the early parts of the two (5,2) traces](branches.svg)

The left plot uses subsampled panel centres and approximate join coordinates. The parent segments indicate local existence and their lengths are schematic. The right plot stops at $P=58$ for legibility. The samples continue to $P>300$.

## Numerical method

* [pilot.py](pilot.py) uses the middle row of [boxes.txt](../boxes.txt) with $X=.113$ for 52 and the $Y=0$ seed from [verify_pc90171.py](../verify_pc90171.py) for 55. These data round to much less precision than is needed to decide the strict boundary signs. Start with the two local Levi-Civita lifts in [trace.py](trace.py) and [lc.cpp](lc.cpp).
* [bvp.py](bvp.py) lifts the two sampled legs to a common regularized right-to-left half. For $d=1/2-\mu$, use $x+iy=d+\cosh(u+iv)/2$, $dt/d\tau=\rho=r_1r_2$, $p=u'$, $q=v'$. With $a=\cosh u,b=\cos v$, the potential in [birk.cpp](birk.cpp) is $K=\rho((a^2+b^2-1)/4+dab+d^2-C)+a-2db$. The equations are $p'=K_u/2+2\rho q$ and $q'=K_v/2-2\rho p$. Integrate each segment by fixed-step DOP853 with state and energy variations. Match four variables at every seam and enforce the energy at the start. The lifted symmetry conditions are $u=q=0$ at an inner hit or $v=n\pi,p=0$ at an outer hit. Continue the chosen endpoint charts even if a hit changes sense.
* The pseudo-arclength corrector uses all $N+1$ node states scaled by $1/\sqrt{N+1}$, $C$ with weight 1, and the regularized **half** duration with weight .08. Sign $+1$ selects initially increasing $C$. A closure candidate is corrected onto the original normal cut, starting from the returning state. [diagnose.py](diagnose.py) refines sign changes of the energy tangent for $P$ up to about 77, projects the half variational map $H$ to fixed-energy sections, and evaluates $R H^{-1}R H$ with $R=\operatorname{diag}(1,-1)$. Shear and curvature depend on coordinates. [tail.py](tail.py) interpolates the long-period ends onto 96 segments and continues them with 44 substeps per segment.
* [survey.cpp](survey.cpp) searches backwards from symmetry hits in the two local charts and intersects sampled loci at the neck. [grid.py](grid.py) lists the 22 masses and the energy choices. Positive grid values are absolute. A value $-j-\delta$ denotes the collinear value minus $\delta$, using $L_3,L_1,L_2$ in that order for $j=1,2,3$. The sampler skips $C\ge C(L_1)$. It uses 1,400 samples per starting chart and 4,000 at equal masses, with a finite flight horizon. The optional earlier [scan.cpp](scan.cpp) pilot is unnecessary for this grid.
* [screen.py](screen.py) subsamples and corrects at fixed $C$, with sampled tests for the window, passage, confinement, direction and counts. [breadth.py](breadth.py) selects a stratified subset and estimates short regularized continuations. Some runs stop early or fail to return a row. [target.py](target.py) starts finer continuations toward increasing $C$ near collinear levels, or follows the first 52 turn as a function of mass. [explore.py](explore.py) refines the equal-mass candidate by numerical continuation. These tests cannot exclude missed crossings, repeated families, missed turns, or branch switching.
* [cartesian_six.py](cartesian_six.py) independently shoots from $x=0$ in physical time, without the lift, using the Cartesian equations and the initial vertical-velocity variation. On the parent it solves for a perpendicular hit and vanishing odd event derivative. It also shoots at two energies on the parent and with opposite nonzero vertical velocities on the asymmetric branch. The companion [cartesian_high.cpp](cartesian_high.cpp) checks both crossings by order-30 physical Taylor integration in GNU binary128. It evolves the variation directly and expands each inverse cube via $S R'=-3 R S'/2$ with $S$ the squared distance. Both checks are numerical.

## Replay

Use a scratch copy of the package on x86-64 Linux with Python, NumPy, SciPy and g++. The recorded discovery environment used NumPy 2.1.3 and SciPy 1.14.1. Start Bash under `taskset -c 24-55 bash` on the 32-core allocation. The grid, screening, breadth and collinear stages use worker pools of 26, 30, 28 and 14, respectively. The commands below run the stages sequentially. Run from the package root.

```sh
cd research
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
g++ -std=c++17 -O3 -march=native -fPIC -shared lc.cpp -o lc.so
g++ -std=c++17 -O3 -march=native -fPIC -shared birk.cpp -o birk.so
g++ -std=c++17 -O3 -march=native survey.cpp -o survey
for k in 52 55
do
    for d in 1 -1
    do
        python3 bvp.py "$k" "$d" 36 28
        python3 bvp.py "$k" "$d" 48 36 .012
    done
done
python3 diagnose.py > diagnose.log
python3 tail.py 1 > tail1.csv
python3 tail.py -1 > tail-1.csv
python3 grid.py > raw.txt
python3 screen.py > roots.txt
python3 breadth.py > breadth.txt
python3 target.py > targeted.txt
python3 target.py tune > tune.txt
python3 explore.py 38944
python3 cartesian_six.py > cartesian_six.log
g++ -std=c++17 -O3 cartesian_high.cpp -lquadmath -o cartesian_high
./cartesian_high > cartesian_high.log
python3 figures.py
```

The files above are generated in the working directory. [data](data/) holds the recorded outputs, including the CSVs, one coarse 52 state archive used for tuning, and the 38944 trajectory. Rerunning `bvp.py` creates all the intermediate NPZ files used by the diagnostics. The figure script uses the **archived** data and [panels.dat](../checks/panels.dat). Floating-point results and row IDs can vary with the compiler and libraries. To revisit the selected candidate directly in a scratch copy, use `cp data/roots.txt roots.txt` before `python3 explore.py 38944`. Only the C++ verifier in the sibling [six directory](../six/) is required for the branch certificate.

## Reading the data

* `b52_1_48_36.csv` means counts $(5,2)$, initially increasing $C$, 48 segments and 36 substeps. The other seven files use the same naming scheme. The header gives index, accumulated weighted distance, $C$, half duration $T$, physical period $P$, energy tangent, residual, maximum sampled node energy defect, distance to the launch and both endpoint states. `tail*.csv` uses every tenth point and the final point, with the minimum sampled four-dimensional distance to $L_4$ on the half orbit.
* `raw.txt` stores mass, grid value, left and right counts, neck abscissa, vertical velocity, $C$, two local flight times and height. `roots.txt` prefixes the zero-based raw row ID and appends period, sampled clearance, a speed test and confinement margin. Its ID 38944 is the $(6,6)$ launch at $C=3.94$.
* `breadth.txt` has a header. `top` is the largest **sampled** $C$, `symtop` a lift symmetry discrepancy where tested, `coltop` an endpoint proximity indicator, and `dist` the final distance to launch. A short-trace closure count uses $d=1$, an enabled exchange test and distance below $10^{-6}$.
* `targeted.txt` gives ID, mass, counts, collinear index, starting $C$, collinear value, its difference from the refined turn, period, smallest sampled phase-space distance to that equilibrium, step index and stop reason. `tune.txt` gives direction, step, mass, turning $C$, left $u$ and energy tangent, and a candidate with return data when the sign changes.

