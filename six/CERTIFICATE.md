# Finite certificate for the equal-mass circle

This appendix proves the numerical lemmas of [SIX.md](../SIX.md). It uses interval enclosures with dyadic endpoints stored as binary64 centres and radii. The algebraic error bounds below are part of the certificate. It is independent of the double-precision discovery survey and of the integer-only Python proofs for the other two examples.

## Reproduction

Run `bash six/replay.sh 1` from the package root on x86-64 Linux with g++, Bash and Python 3. For the parallel replay use `taskset -c 24-55 bash six/replay.sh 32`. Set `SAVE_PANELS` to an absolute output path if the individual rows are desired. The saved [panel table](../checks/panels.dat) is for inspection only. The program regenerates it. Success requires the parent test and every panel, with no gaps or duplicates. The test uses no external data beyond [seed](seed). Compilation uses `-O3 -fno-fast-math -ffp-contract=off`, round-to-nearest IEEE binary64, gradual underflow and correctly rounded basic operations including square root. Do not substitute fast math or an extended-precision evaluation mode. The replay used GCC 11.4.0. The proof depends on those arithmetic semantics and the execution of the supplied code, as usual for a computer-assisted proof.

The 173 lines of [seed](seed) are starting guesses at increments of .001. Their accuracy is immaterial. [six.cpp](six.cpp) contains the pair algebra and Taylor recurrences. Its double-only Newton routine proposes panel centres and matching boundary centres. [cert.cpp](cert.cpp) verifies them, including the defect of the actual computed approximate inverse. [geo.inc](geo.inc) checks the trajectories. [parent.inc](parent.inc) tightens two panels and checks section derivatives. The optional build `g++ -std=c++17 -O3 -DSEEDS six.cpp -o seeds` regenerates guesses from one decimal seed. The decimal-to-binary conversion and the proposal solve are never used as equations satisfied by the exact orbit.

## 1. Time steps

Use (A) and (B) in [SIX.md](../SIX.md). Let $X_i$ be the twelve entries at time $iT/N$, $N=256$. The unknown $Y$ comprises $Z=(D,e,f,T,C)$ and all $X_0,\ldots,X_N$, in that order. Use the square system $\mathcal F$ of dimension $3089$ with rows
$$
X_0-I(h,Z),\quad X_{i+1}-\Phi(X_i,D,C,T/N),\quad
R X_N,\quad E(h,Z),
$$
where $I$ is the initial state, $\Phi$ the exact flow and $R$ selects zero-based rows $1,5,7,11$. The state matching equations uniquely eliminate the nodes. Invertibility of the full Jacobian therefore implies invertibility in (B).

The polynomial time series in `Taylor::run` have factorial-normalized coefficients. At degree $j$ compute products by convolution in the pair algebra. First form $(a^2-b^2)/2$ and $a^2/8-C/4-1/16$, $b^2/8-C/4-1/16$, inserting constants only at degree zero. Multiply the latter expressions by $a,b$, adding $1/2$ to the first. The right sides of (A) now give coefficient $j+1$ after division by $j+1$. The sign for $b'$ uses a negative divisor. The first jet has 15 entries, value followed by the 12 state derivatives and the $D,C$ derivatives. Products use the Leibniz rule, including differentiation of $D$ in the pair product. These are derivatives of the exact flow at fixed elapsed time.

Given an input box $X$ for a step of duration $\Delta$ and the extended vector field $V$, `tube` accepts a tube $U$ only after checking
$$
X+[0,\sup\Delta]\,V(U)\subset\operatorname{int}U .
$$
The box on the left is enlarged slightly for rounding. Every trial uses the field of the preceding unmodified box. If a coordinate needs inflation the trial fails. Inclusion proves existence and enclosure through the step by a first-exit argument and smooth continuation on a compact set. This applies to the state with jets as well. In `local` degrees 0 through 17 are evaluated at entry, degree 18 on the tube. Real Taylor's theorem with remainder and Horner evaluation give the terminal enclosure. The time column is the terminal field divided by $N$. A separate centre integration with its own tube bounds the defect at the proposed point. No subdivision of the parameter interval is implicitly assumed inside a step.

The geometry uses the same polynomial evaluated on each of four consecutive closed time quarters per step. For $D\ge0$ substituting the interval $[-\sqrt{\sup D},\sqrt{\sup D}]$ encloses both evaluations of the pairs. Panels wholly at $D<0$ need no geometry. At a possible upper root, the extra sign tests use intervals still enclosing the even part (subtracting the interval odd term again may only enlarge it). Indices $0,\ldots,1023$ refer to closed slabs. The strict sign tests are listed in [§4](../SIX.md). In particular the events are controlled between nodes.

## 2. Parameter panels and the contraction

Write $\delta=2^{-18}$, $h_0=(2i+1)\delta$. Use the closed parameter interval $h_0\pm\delta$. For a panel, `anchor` gives numerical centres $b,l,r$ at the midpoint and ends. Each input to verification is the exact dyadic value stored. The same endpoint calls in adjacent panels have identical input and deterministic execution. The common endpoint box has coordinate radii $m_j$ given by $\delta$ times fixed weights in `prepare`. Panel radii $R_j$ are slightly larger than $\max(|l_j-b_j|,|r_j-b_j|)+m_j$. The inclusion of both endpoint boxes is explicitly checked with slack. Below, $R_j$ denotes these radii, as distinct from the terminal row selector $R$.

Let $A_*$ be the dyadic matrix constructed row by row in `Panel::bound`. It is constant on a panel. For each row $j$ the code bounds
$$
w_j\ \ge |(A_*\mathcal F(b,h_0))_j|,\quad
d_j\ \ge \sum_k |(\operatorname{Id}-A_*\mathcal F_Y)_{jk}|R_k,\quad
H_j\ \supseteq -(A_*\mathcal F_h)_j
$$
uniformly where applicable over the panel and full box. The same bounds hold for segment averages. It verifies, with a threshold of .98 leaving ample rounding margin,
$$
d_j<R_j,\qquad w_j+d_j+\delta\sup|H_j|<R_j ,
$$
$$
w_j+d_j+\sup|b_j-l_j-\delta H_j|<m_j,\quad
w_j+d_j+\sup|b_j-r_j+\delta H_j|<m_j .
$$
Consequently $Y\mapsto Y-A_*\mathcal F(Y,h)$ contracts in the weighted maximum norm and maps the box strictly inside itself. Both square factors of $A_*\mathcal F_Y$ are invertible. The unique fixed point is an analytic solution, interior to the box. At either end the fixed point lies in the common endpoint box, hence in the neighboring contraction box. Uniqueness identifies the solutions. The implicit function theorem glues the analytic germs at the seams.

For the derivative, the affine map $V\mapsto -A_*\mathcal F_h+(\operatorname{Id}-A_*\mathcal F_Y)V$ contracts and preserves $|V_j|\le R_j/\delta$ by the same bounds. Thus
$$
Y'_j\in H_j+[-d_j/\delta,d_j/\delta].
$$
The executable checks $C_h<-.3$ with floating comparisons, so in particular $C_h<-.29$. It checks $D<0$ on the two outside groups of panels, $D>0$ on the middle group and $D_h>.005$ or $D_h<-.001$ on the two intervening groups, respectively. Group membership is determined by the centre as in `panel`. This contiguous partition brackets exactly two simple zeros. Direct energy bounds are checked on every panel whose $D$ interval contains zero. The tighter parent runs below locate them inside specific panels. No derivative is inferred from sampled point differences.

## 3. Checking the inverse without a large matrix file

Write the step derivatives as $M_i$ for the 12 state columns and $B_i$ for the five parameter columns. Only columns $D,C,T$ of the latter can be nonzero, in that storage order. A hat denotes the stored midpoint. A row of $A_*$ consists of $G_0,\ldots,G_N$ for the initial and matching equations and $W$ for the four terminal rows and energy. The first forward sweep in `setup` merely proposes $W$ using a $5\times5$ inverse. It need not be correct.

For target row $j$ let $v_n$ be the unit row selecting the target if it lies in node $n$ and zero otherwise, and $v_Z$ the analogous row on the five parameters. The code forms the actual $G_n$ by the rounded backward recursion
$$
G_N\simeq v_N-W_{0:4}R,\qquad G_n\simeq v_n+G_{n+1}\widehat M_n .
$$
Here $W_{0:4}$ denotes the first four entries. The results of the individual rounded operations define the row. No stability of a long product is needed. In $A_*\mathcal F_Y-\operatorname{Id}$ the node columns are precisely the defects in those local recurrences, now with $M_n$ in place of $\widehat M_n$. Their weighted absolute sum is bounded by the dot-product rounding charges and $\sum |G_{n+1}|\operatorname{rad}(M_n)R_n$, with $R_n$ here the vector of state radii at node $n$. The parameter columns are
$$
-G_0 I_Z-\sum_n G_{n+1}B_n+W_4 E_Z-v_Z.
$$
The corresponding midpoint sums are `col`. The interval radii of $B_n$ are charged together with those of $M_n$ in `defect`. The remaining terms, including all initial and energy derivatives, are evaluated by balls. For $H_j$ the formula is $G_0 I_h-W_4 E_h$. The bound on $w_j$ is the sum of absolute row coefficients times the corresponding residual bounds for all four types of equation. The sign of the centre matching residual is immaterial because its absolute value is used.

For example the initial derivatives in the $a,r$ entries are $h/\sqrt{1+h^2}$ and $-1/(2\sqrt{1-D})$ in $h,D$, respectively. The $s,q,p_1$ entries give units in $h,f,e$. With $A=1+h^2$ the six energy derivatives in the order $D,e,f,T,C,h$ are
$$
e^2+(2D-1-4C)/16,\quad 2De,\quad 2f,\quad0,\quad(A-D)/4,\quad
-h(2A-1-4C)/8-h/\sqrt A.
$$

## 4. Dyadic enclosure and rounding proof

For clarity the centres and radii are themselves finite binary fractions. The represented mathematical interval is $[x-r,x+r]$ with exact endpoints, regardless of whether their printed decimal renderings round inward. A normal round-to-nearest operation has relative error at most $u=2^{-53}$. For all finite results one may add $2^{-1074}$ absolute error to this model to include underflow. Overflow, invalid operation and division by zero are excluded by the runtime checks and the domain tests. No fused multiply-add or reassociation is used. The following budgets concern the validation code only.

* In `I` let $c$ be the rounded centre. The exact-centre rounding error is at most $2u|c|+2^{-1073}$. Addition or subtraction incurs the two radii. For multiplication of $(x,r),(y,s)$ the input uncertainty is at most $(|x|+r)s+r|y|$. The centre allowance $2^{-50}|c|$, inflation by $1+2^{-46}$ and addition of $2^{-900}$ cover these expressions. In particular fewer than 16 serial operations on nonnegative quantities have relative loss below $17u$, whereas the inflation exceeds $120u$.
* For division by $(y,s)$ the denominator magnitude is bounded below by $|y|-s>0$. The numerator for the input uncertainty is bounded by $r+|x/y|s$, using the exact centre quotient. The code replaces that quotient by its rounded magnitude, adds $2^{-900}$ to the numerator, inflates the final radius and separately charges the centre error. The one relative rounding of the positive difference in the denominator and that of the quotient are covered by the same inflation. For square root the input change is at most $r/\sqrt{x}$ by rationalization. The rounded denominator is again covered. Divisors have checks at $10^{-9}$ and square-root input lower bounds at $10^{-6}$ in the ball routines. The tiny additive pads dominate subnormal losses, including in divisions. In a product the only nontrivial intermediate addition before multiplication is $|x|+r$, exact in the subnormal range. The code uses interval division also for the Taylor coefficient divisors in the two specializations of `over`.
* The Picard time interval uses half the rounded upper endpoint as centre, enlarged by $2^{-50}$ times an upper magnitude in the radius. This covers both zero and the exact upper endpoint. The square-root bound for $W$ is inflated similarly. Sign tests compare centres with radii directly. For threshold tests by rounded sums the slack used in the conclusions exceeds endpoint rounding. In particular the sign of a rounded sum of binary64 numbers cannot reverse. The input and geometry ranges in the proof have slack, e.g. the confinement test $|ab|<2.1$ uses the inflated upper magnitude. Comparisons with .98 or .9999 below use only the implied strict inequality with 1.
* Outside the ball class, a sum of $n$ rounded products has absolute rounding error at most $\gamma_{2n}\sum|x_i y_i|$ plus $4n\,2^{-1074}$, with $\gamma_j=ju/(1-ju)$. This follows by expanding the at most $2n$ rounding factors on each term. For each local adjoint product $n=12$, so the $10^{-12}|\widehat M|$ charge inside `defect` dominates the dot-product error. The one unit injection is charged separately at $10^{-13}(1+|G|)$. The terminal assignment before injection is an exact sign change. The three parameter sums contain at most $256\cdot12=3072$ products, with $\gamma_{6144}<7\cdot10^{-13}$. Their rounded sums of absolute products are `cost`. A radius $10^{-11}$ times this sum plus $10^{-180}$ safely encloses the rounding error. Defects in intermediate $G_n$ are charged locally because the stored coefficients themselves define the preconditioner.
* The remaining nonnegative accumulations for `defect`, `error` and `rem` use fewer than 20,000 operations along any summation path. Relative loss is below $3\cdot10^{-12}$, covered by multiplying by `safe` $=1.00000001$. The local additive $10^{-200}$ and final $10^{-180}$ dominate accumulated subnormal errors. For example loss in a local sum before multiplication by $|G|$ costs at most the same bound times $|G|$ and is included **before** that multiplication in `defect`. The centre residual magnitudes already include the ball pad. All actual step entries have checked magnitudes below $10^5$ and all box radii are below .02. The preconditioner coefficients are treated as exact dyadics regardless of how they were proposed. The final positive additions and ratios used to test inclusion have a margin of at least .02 to 1. The approximate proposal and the textual diagnostic columns carry no proof burden.

## 5. The two tighter boxes

The same executable first runs [parent.inc](parent.inc). Inside panels 21154 and 42941 it proposes a dyadic midpoint $\hat h$ and uses $\delta'=2^{-25}$. The smaller parameter interval and every component of its box are checked inside the original panel. It repeats the contraction with the same rules, requiring $d_j/R_j<.01$, $w_j/R_j<.015$. At $\hat h$ the solution therefore differs from the proposal by less than $.026R_j$ in every entry. For $D$ the proposed centre has magnitude below $.001R_D$ and $R_D<.08\delta'$. Thus $|D(\hat h)|<.0022\delta'$. The slope exceeds $.01$ at the upper box throughout, and is below $-.004$ at the lower one throughout. Each box contains its claimed zero. The program checks the stated brackets for $h$ and energy on these boxes.

At $D=0$ the even initial six coordinates evolve independently of the odd coordinates. Thus the upper left $6\times6$ state blocks of the enclosed step derivatives contain the ordinary variational matrices of (A). Multiply them in time order by a balanced product. For output $j$ at $s=0$ use the row
$$
L_j=M_j-\frac{V_j}{V_s}M_s
$$
with $M$ that product and $V$ the terminal vector field. The event is transverse. At initial $b=p=0$ the section tangent with respect to $h$ is $(h/\sqrt A,1,0,0,0,-E_h/(2f))$. The tangent in $p$ is the $p$ unit vector because $p=0$. The two output rows for $q,b$ applied to these vectors give the three tested entries in [SIX.md §5](../SIX.md). The code checks $2f,V_s$ away from zero before relying on these enclosures. This is a local return near the specified times.

The final [replay log](../checks/final.log) records the tighter tests, the total number of panels and the largest displayed bounds. The full table has columns for index, inclusion ratio, contraction ratio, lower and upper $D$, lower and upper $C$, upper $C_h$ and centre of the $D_h$ interval. The executable inequalities, including the derivative bounds at the crossings, are stronger evidence than this rounded table.
