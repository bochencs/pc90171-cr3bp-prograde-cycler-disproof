# Two strict PC-90171 components with unattained Jacobi suprema

## Result and scope

**Theorem.** At the two fixed masses specified below, the strict PC-90171 admissible set has a non-singleton connected component whose supremum of $C$ is unattained. The upper boundary is a zero-speed left outer hit for $(5,5)$ and a left-primary collision for $(5,2)$. Thus the answer to the stated question is **no**.

The definition in PC-90171 is

> A family means a non-singleton connected component of these solutions in $(x(0),\dot y(0),P)$ at fixed $\mu,k_1,k_2$. The strict Jacobi window, confinement and component conventions specify our restricted question; they are not asserted to be equivalent to every use of “cycler”.

Each shooting graph extends beyond its strict upper boundary to higher $C$. The first extension is classical. The second uses the Levi-Civita collision-ejection extension. Neither example decides how a continued family reaches its highest energy parameter $C$.

A separate [equal-mass theorem and proof](SIX.md) gives a $(6,6)$ prograde germ on a closed branch with an exchange pitchfork at its global maximum, under continuation along the same smooth branch. The intersecting parent reaches larger $C$. Its presence is essential to the distinction between a smooth branch and a connected component.

### First example

Use the exact rational mass parameter
$$
\mu=0.3909344021767164089710534650760174031189071126866257732574
$$
and $(k_1,k_2)=(5,5)$. Put $\epsilon=10^{-25}$ and
$$
C_0=3.8279837850534397118937440872381908607023177282571748663609.
$$
There is a non-singleton connected component of the specified triples on which the Jacobi constant is strictly monotone in an arc parameter. Its supremum satisfies
$$
C_0+3\epsilon<C_*<C_0+5\epsilon
$$
and is **unattained**. The limiting trajectory has zero velocity at its left outer symmetry hit. The other end of the component is excluded by a horizontal tangency between the primaries.

The small scale is intentional. We shoot from a horizontal velocity near a tangency, with two adjustable flight times to symmetry hits. A left outer hit approaching zero speed and an inner tangency cut out a short interval of the shooting curve. This lets a single validated box cover the closure of a whole admissible component. The proof uses no conjecture about global continuation or generic bifurcations.

All decimal constants in this first proof and certificate are exact rationals. The mass in `verify_pc90171.py` is written as `MBASE + EPS`. The numerical value of `MBASE` need not be an exact bifurcation parameter.

## 1. Conventions and equations

For a chart with mass parameter $m$ write $w=x+iy$, $r_1=|w+m|$, $r_2=|w+m-1|$, and
$$
\Omega_m(w)=\tfrac12|w|^2+(1-m)/r_1+m/r_2.
$$
In physical coordinates $m=\mu$. We solve
$$
\ddot x-2\dot y=\Omega_x,\qquad \ddot y+2\dot x=\Omega_y,\qquad
C=2\Omega_\mu-\dot x^2-\dot y^2 .
$$
Differentiating $C$ and using the two equations gives $\dot C=0$. Write $x_3,l,x_2$ for the three successive zeros of $\Omega_x(x,0)$ separated by the primaries.

Let $\mathcal A$ be the admissible set of triples $(x(0),\dot y(0),P)$ for this $\mu$ and counts $(5,5)$. The other two initial coordinates are $y(0)=\dot x(0)=0$. At $P/2$ those coordinates vanish again, and $x(0)<l<x(P/2)$. Here $P$ is the least positive period of a collision-free orbit. We require
$$
\min_s 2\Omega_\mu(l,s)<C<2\Omega_\mu(l,0),\qquad
x_3<x(t)<x_2 .
$$
There must be exactly two transverse meetings per period with $x=l$, in opposite directions, with $2\Omega_\mu(l,s)>C$ on the closed segment from zero to each crossing height. All $y=0$ meetings must be transverse. On the left outer ray $x<-\mu$ there must be five, all with $\dot y<0$, and on the right outer ray $x>1-\mu$ five, all with $\dot y>0$. We count modulo $P$. These ray conventions follow [1, Eq. (3)] and [2, Def. 1]. The component and strict admissibility conditions here are those of PC-90171. This distinction matters when following a smooth periodic family through a tangency.

## 2. Shooting from a horizontal velocity

Temporarily set the time origin at a junction between the two symmetry hits. At that point prescribe
$$
(w,\dot w)=(X+iY,v),\qquad v=-\sqrt{2\Omega_\mu(X,Y)-C}.
$$
The left chart $L$ runs forward from there with $m=\mu$. The right chart $R$ runs forward in its own time $u$ with position $-\overline{w(-u)}$ and $m=1-\mu$. Indeed, changing $(x(t),y(t))$ to $(-x(-u),y(-u))$ negates the left side of the horizontal equation, preserves that of the vertical equation and interchanges primary distances. This gives the stated change of $m$ and preserves $C$. The initial horizontal coordinate in the two charts is $X_c=X$ and $X_c=-X$, respectively. The ordinate and velocity are $Y$ and $v$ in both.

### 2.1. The regularized equations

In either chart use $u$ for its physical time and $\tau$ for a new time. Write
$$
U=a+ib,\quad U'=p+iq,\quad Z=U^2,\quad z=\Re Z=a^2-b^2,\quad
w=Z-m,\quad R=|U|^2,\quad du/d\tau=R,
$$
where prime denotes the $\tau$ derivative. Here $R$ as a scalar is the first chart distance, distinct from the subscript $R$ for the right chart. Define
$$
D=|Z-1|^2=1-2z+R^2,\quad W=D^{-3/2},\quad
F=Z-m-m(Z-1)W,\quad Q=(|Z-m|^2+2mD^{-1/2}-C)/4.
$$
The physical equation in this chart is $\ddot w+2i\dot w=F-(1-m)Z/R^3$, now with dots denoting $u$ derivatives. For $R,D>0$,
$$
\dot w=\frac{2U'}{\overline U},\qquad
\ddot w=\frac{2}{R\overline U}\left(U''-\frac{U|U'|^2}{R}\right),\qquad
4|U'|^2=4RQ+2(1-m).
$$
The last identity is the Jacobi relation. Multiplying the equation by $R\overline U/2$ and substituting gives
$$
U''=-2iRU'+UQ+\tfrac12R\overline U F .
$$
Conversely $Q'=\Re(\overline F UU')$ and $R'=2\Re(\overline U U')$. Taking $8\Re(\overline{U'}U'')$ in this last equation gives $4R'Q+4RQ'$. Thus $4|U'|^2-4RQ-2(1-m)$ remains zero for the initialized solution. The change of variables recovers the original physical equations throughout every interval with both distances positive.

Since $F=Z(1-mW)+m(W-1)$ and $D^{-1/2}=DW$, the coefficients of $U,\overline U$ in $UQ+R\overline U F/2$ are
$$
h=\frac{3R^2+m^2-C+2m((1-2z)W-z)}4,\qquad
j=\frac{mR(W-1)}2.
$$
We therefore integrate
$$
a'=p,\qquad b'=q,\qquad
p'=2Rq+a(h+j),\qquad q'=-2Rp+b(h-j). \tag{1}
$$
At $\tau=0$ put
$$
d=X_c+m,\quad r=\sqrt{d^2+Y^2},\quad
a=\sqrt{(r+d)/2},\quad b=Y/(2a),\quad p=av/2,\quad q=-bv/2 .
$$
These choices give $U^2=d+iY$ and $\dot w=v$. All square roots are on the positive branch. The certificate checks their domains.

### 2.2. The system of four equations

Let $T,S$ be the **regularized** terminal times in the two charts. For $\mathbf z=(X,C,T,S)$ define
$$
\mathcal F(\mathbf z,Y)=(a_L(T),q_L(T),a_R(S),q_R(S))^{\mathsf T},
\qquad B(\mathbf z,Y)=p_L(T).
\tag{2}
$$
We solve $\mathcal F=0$. At $a=0$, $b\ne0$ the chart position and velocity obey
$$
x=-m-b^2,\quad y=0,\quad \dot x=-2q/b,\quad\dot y=2p/b . \tag{3}
$$
Hence these are outer symmetry hits. Conversely on that outer ray $U^2$ is negative real, so $a=0$ and $\dot x=0$ implies $q=0$. This equivalence does not divide by the possibly vanishing vertical velocity.

## 3. Finite interval certificate

Write $\mathbf z_0=(X_0,C_0,T_0,S_0)$, where
$$
\begin{aligned}
X_0&=0.0815776508716803044351000604006019413218267995708606841801,\\
T_0&=11.9451555772489898907502496705574571401156500860952204717051,\\
S_0&=15.3344377430893105653880204882548606156541528561601811138523 .
\end{aligned}
$$
Use the closed box $\mathcal D$ defined by
$$
\|\mathbf z-\mathbf z_0\|_\infty\le100\epsilon,\qquad |Y|\le 8\epsilon .
$$
Use the induced maximum row-sum matrix norm. Set
$$
A=10^{-6}\begin{pmatrix}
1617985&0&-828771&555989\\
1020540&0&-1393893&935105\\
10982380&-3074051&-4419225&2964677\\
-25188854&0&12641693&-15137836
\end{pmatrix}.
$$

**Certificate lemma.** Both chart solutions exist on their indicated intervals for every input in $\mathcal D$. The following bounds hold there. Subscript $0$ on a function denotes evaluation at $(\mathbf z_0,0)$.

1. We have
$$
\|I-A\mathcal F_{\mathbf z}\|_\infty<0.001,\qquad
\|A\mathcal F_0\|_\infty<29\epsilon,\qquad
\|A\mathcal F_Y\|_\infty<2. \tag{4}
$$
2. Let $\Delta$ range over $-A\mathcal F_0+[-0.03\epsilon,0.03\epsilon]^4$ and let $V$ range over $-A\mathcal F_Y+[-0.003,0.003]^4$, allowing any input in $\mathcal D$ in the derivative. With subscript $C$ denoting the second coordinate,
$$
\begin{aligned}
1&<\Delta_C/\epsilon<1.3, & -0.71&<V_C<-0.68,\\
-0.70&<(B_0+ B_{\mathbf z}\Delta)/\epsilon<-0.64,
& -0.17&<B_Y+B_{\mathbf z}V<-0.15 .
\end{aligned}\tag{5}
$$
The enclosures also hold with the derivative entries independently chosen from their computed bounds, in particular for averages of the entries over line segments in the box.
3. Throughout both charts $0.03<R<0.8$ and $-1.1<x_{\rm phys}<1.1$, where $x_{\rm phys}=z-m$ on $L$ and $x_{\rm phys}=m-z$ on $R$. The left chart has $x_{\rm phys}<0.154$ throughout. For the right chart, using percentages of $S$, we have $x_{\rm phys}<0.154$ up to $2\%$, $bq-ap>0$ and $|2ab|<0.04$ up to $3\%$, and $x_{\rm phys}>0.155$ from $3\%$ onwards.
4. For the axis tests use percentages of the appropriate duration $T$ or $S$. Every range in the table is closed, so both adjacent tests hold at a common endpoint. Set $(g,h_1,j_1,k)=(13,19,50,55)$ on $L$ and $(18,24,55,61)$ on $R$.

| Range in percent | First group of signs | Range in percent | Second group of signs |
|---|---|---|---|
| $[0,g]$ | $a>0$ | $[0,3]$ | $a>0,\ q'>0$ |
| $[g,h_1]$ | $p<0,\ b>0$ | $[3,40]$ | $b>0$ |
| $[h_1,j_1]$ | $a<0$ | $[40,46]$ | $q<0,\ a<0$ |
| $[j_1,k]$ | $p>0,\ b<0$ | $[46,79]$ | $b<0$ |
| $[k,98]$ | $a>0$ | $[79,84]$ | $q>0,\ a>0$ |
| $[98,100]$ | $b>0$, also $p''<0$ on $L$ and $p<0$ on $R$ | $[84,100]$ | $b>0$ |


### Proof of the certificate lemma

This is the computer-assisted part of the proof. The complete finite calculation is in `verify_pc90171.py`. Here are the enclosure rules, recurrences, and schedule so the checks can also be implemented independently.

**Scalar arithmetic.** Let $M=2^{286}$. A pair of integers $(c,r)$ represents $[(c-r)/M,(c+r)/M]$, with $r\ge0$. To enclose an interval, first round its endpoints outwards at scale $M$ to integers $l,u$. Use center $\lfloor(l+u)/2\rfloor$ and radius $\lceil(u-l)/2\rceil$. Negation, addition, subtraction and integer scaling use the exact center and the corresponding sum or absolute scaling of radii. Positive integer division uses outward division of endpoints. For general division the denominator is checked positive. The minimum uses the lower numerator with the smaller denominator if negative, the larger otherwise. The maximum uses the upper numerator with the larger denominator if negative, the smaller otherwise. These choices follow by monotonicity. For square roots of intervals with positive scaled endpoints $l,u$ use $\lfloor\sqrt{Ml}\rfloor$ and $\lfloor\sqrt{Mu}\rfloor+1$ by integer square root.

For a sum of products of balls $(a_i,s_i),(b_i,t_i)$ with positive integer weights $w_i$, set
$$
P=\sum_i w_i a_i b_i,\qquad
Q_*=\sum_i w_i\left(|a_i|t_i+s_i(|b_i|+t_i)\right).
$$
Expansion and the triangle inequality put the answer within $Q_*/M^2$ of $P/M^2$. Return $(\lfloor P/M\rfloor,2+\lfloor Q_*/M\rfloor)$. One unit covers discarding the remainder of the center and one covers discarding that of the uncertainty. This rule applies to both `mul` and `conv`. All arithmetic and comparisons used for certification are integer or rational, including parsing the inputs.

**First variations.** The wide runs propagate each variable together with its three partials in $(X,C,Y)$ at fixed regularized time. For a product use the sum of the two product-rule terms. If $z=x/y$ its variation is $(\delta x-z\,\delta y)/y$, and if $z=\sqrt{x}$ it is $\delta x/(2z)$. These rules give the initial data and the extended differential equation by differentiating (1). The $X$ derivative of the initial chart abscissa on the right is $-1$. At termination, the derivative with respect to the chart's own duration is the vector field, and with respect to the other duration it is zero. Thus `leg` returns value followed by derivatives in $(X,C,T,S,Y)$ on wide runs. The center runs need only values.

**Time coefficients.** Given the state and any variations, compute Taylor coefficients divided by factorials, so that $f_k=f^{(k)}/k!$. Products use $\sum_{i=0}^k f_i g_{k-i}$ with the same variation rules. The only nonpolynomial time series needed in (1) is $W$. Use $W_0=1/(D_0\sqrt{D_0})$ and for $k>0$ use
$$
W_k=-\frac{\sum_{i=1}^k(2k+i)D_iW_{k-i}}{2kD_0}.
$$
Indeed $2DW'+3D'W=0$ gives this identity at degree $k-1$. In `series`, having computed $R_k,z_k,(R^2)_k,D_k,W_k$, compute the coefficients of $h+j$ and $h-j$ from (1) (lists `H` and `J`). The coefficient of each state variable of degree $k+1$ is the corresponding right side coefficient of degree $k$ divided by $k+1$. This proves the coefficient recurrence by induction. The same reasoning holds for the first variations, since (1) is smooth on $D>0$ and all differentiated quantities are evaluated there.

**Time enclosure.** For a chart of length $U_f=T$ or $S$, the step is an interval enclosing $\delta=U_f/n$. Let $E$ be the state box at entry to a step including any variations, and $G$ the corresponding vector field with the parameters enclosed. The routine `picard` accepts a trial box $K$ only on verifying
$$
E+[0,\sup\delta]\,G(K)\ \subset\ \operatorname{int} K. \tag{6}
$$
The notation $\sup\delta$ here refers to the upper endpoint of the step enclosure. The computation starts with $K=E$ and, on a failed inclusion, takes the computed left side and inflates every integer radius $r$ to $r+\lfloor r/5\rfloor+\lfloor M/10^{14}\rfloor$. At most 18 trials are allowed. Failure or a nonpositive lower bound in a required positive denominator or radicand stops the run.

For any allowed initial point, (6) puts the initial point in the interior and prevents a first exit, since integrating to such an exit would still give a point in the interior. Smoothness on a neighborhood of the compact tube gives extension through the step by local existence and uniqueness. The same argument applies to the extended system. This proves a bound on the whole step. For order $N$, compute coefficients of orders $0,\ldots,N-1$ on $E$ and the order $N$ coefficient on $K$. Horner evaluation with the latter as the last coefficient encloses the endpoint by the real Taylor theorem with remainder applied separately to each component. Each possible step is covered even though the exact duration is used repeatedly. The variations so propagated enclose the partials at each fixed choice of duration. No differentiation of the interval bounds is involved.

The exact schedule is

| Inputs | Chart | $n$ | $N$ |
|---|---|---:|---:|
| $\mathcal D$ with first variations | $L$ | 500 | 23 |
| $\mathcal D$ with first variations | $R$ | 600 | 30 |
| $(\mathbf z_0,0)$ | $L$ | 500 | 40 |
| $(\mathbf z_0,0)$ | $R$ | 750 | 48 |

On the two wide runs, `geometry` checks conclusions 3 and 4 on every $K$, including the initial and final times of each step. The normalized step interval is $[i/n,(i+1)/n]$ with $i$ starting at zero. The cut points are all grid points. The derivative tests use the first coefficient of $q$ and the second coefficient of $p$, the latter equal to $p''/2$, over $K$. In particular the signs are certified *between* the grid points.

Finally `solve` takes endpoint rows $a_L,q_L,a_R,q_R$ in that order, using $p_L$ separately. It computes the interval row sums in (4), then the boxes for $\Delta,V$ by adding the indicated radii to the two matrix products. It checks (5) by interval dot products, using the center run for $B_0$ and the wide run for $B_{\mathbf z},B_Y$. Each entry is enclosed independently, so averages remain enclosed by convexity of real intervals. The following standalone command evaluates all the finite inequalities.

```sh
python3 -IB verify_pc90171.py
```

The successful output is

```text
Left box and geometry 500 steps, order 23 OK
Right box and geometry 600 steps, order 30 OK
Left center 500 steps, order 40 OK
Right center 750 steps, order 48 OK
||Id-A D_z F||_inf < 0.001, ||A F0||_inf < 29 eps, ||A F_Y||_inf < 2
1 < (C(0)-C0)/eps < 1.3, -0.71 < dC/dY < -0.68
-0.70 < p_*(0)/eps < -0.64, -0.17 < dp_*/dY < -0.15
ALL VERIFICATION CHECKS PASSED
```

Here `p_*(0)` is the left **terminal** momentum on the graph at junction height $Y=0$. The next section justifies the derivative and shift labels. This completes the finite certificate. $\square$

## 4. A one-parameter graph and its endpoints

For fixed $Y$ in the box, let $H_Y(\mathbf z)=\mathbf z-A\mathcal F(\mathbf z,Y)$. The certificate gives smooth shooting functions on neighborhoods of all inputs by smooth dependence for the differential equation. By (4) and the mean value bound on the convex box, $H_Y$ has Lipschitz constant at most $0.001$ in $\mathbf z$. Its displacement from $\mathbf z_0$ anywhere in the box is at most
$$
(29+2\cdot8+0.001\cdot100)\epsilon=45.1\epsilon<100\epsilon .
$$
Here the three terms bound the displacement at the center, the change in $Y$ at fixed $\mathbf z_0$, and the change in $\mathbf z$. Thus iterating $H_Y$ stays inside the box and successive distances decrease geometrically. Completeness gives a fixed point, and contraction gives uniqueness. Since $\|I-A\mathcal F_{\mathbf z}\|<1$, the square matrix $A\mathcal F_{\mathbf z}$ has trivial kernel, so both factors are invertible. The fixed point solves (2) with $\mathcal F=0$. It is interior in $\mathbf z$, and the implicit function theorem gives a smooth graph $\mathbf z(Y)$, the only zeros in the box. Denote its Jacobi coordinate by $C(Y)$ and write $p_*(Y)=B(\mathbf z(Y),Y)$.

To verify the use of (5), set $d_0=-A\mathcal F_0$ and $E=I-A\mathcal F_{\mathbf z}$. Integrating the derivative of $H_0$ on the segment from $\mathbf z_0$ to $\mathbf z(0)$ gives
$$
\Delta=\mathbf z(0)-\mathbf z_0=d_0+\overline E\Delta,\qquad
\|\Delta-d_0\|_\infty\le 29\epsilon/999<0.03\epsilon .
$$
Here $\overline E$ is the segment average and we used $\|\Delta\|\le29\epsilon/(1-0.001)$. Differentiating the fixed point equation in $Y$ gives
$$
V=\mathbf z'(Y)=-A\mathcal F_Y+EV,\qquad
\|V+A\mathcal F_Y\|_\infty\le 2/999<0.003 .
$$
Using the segment average of $B_{\mathbf z}$ in the first line below and the chain rule in the second gives
$$
\begin{aligned}
1&<(C(0)-C_0)/\epsilon<1.3, & -0.70&<p_*(0)/\epsilon<-0.64,\\
-0.71&<C'(Y)<-0.68, & -0.17&<p_*'(Y)<-0.15 .
\end{aligned}\tag{7}
$$
In particular $p_*(-5\epsilon)>(-0.70+5\cdot0.15)\epsilon>0$ and $p_*(-3\epsilon)<(-0.64+3\cdot0.17)\epsilon<0$. There is a unique $Y_*$ in $(-5\epsilon,-3\epsilon)$ with $p_*(Y_*)=0$. Throughout
$$
J=(Y_*,0)
$$
we have $p_*(Y)<0$ and $Y<0$. The point $0$ in $C(0)$ denotes the parameter $Y=0$, distinct from the nominal center $C_0$.


## 5. From the graph to admissible periodic solutions

### 5.1. Assembly and phase

Use the graph on $[Y_*,0]$. The certificate gives $R>0.03$ and the other distance is $|Z-1|\ge1-R>0.2$. Thus neither chart encounters a collision, and both changes of time are strictly increasing. Define physical durations
$$
D_L=\int_0^T R_L(\tau)\,d\tau,\qquad D_R=\int_0^S R_R(\tau)\,d\tau,\qquad
P=2(D_L+D_R).
$$
Translate time so the junction is at $t_j=P-D_L=P/2+D_R$. On $[P/2,t_j]$ undo the right chart reflection and time reversal. On $[t_j,P]$ use the left chart directly. Both give the prescribed physical data $(X,Y,v,0)$ at $t_j$, so they form a single solution by uniqueness. At the ends $P/2$ and $P$, (2) and (3) give $y=\dot x=0$, with $x(P/2)=1-\mu+b_R(S)^2$ and $x(P)=-\mu-b_L(T)^2$.

The map $\mathcal R(x,y,\dot x,\dot y)=(x,-y,-\dot x,\dot y)$ reverses the physical flow. Indeed, replacing $(x(t),y(t))$ by $(x(-t),-y(-t))$ preserves the differential equations because $\Omega$ is even in $y$. On $[0,P/2]$ use the state $\mathcal R$ applied to the state at $P-t$. It matches the second half at $P/2$ and at $0$ gives precisely the state at $P$, since both end states are fixed by $\mathcal R$. This proves periodicity by uniqueness. The resulting triple is
$$
\gamma(Y)=
\left(-\mu-b_L(T)^2,\ \frac{2p_*(Y)}{b_L(T)},\ 2(D_L+D_R)\right). \tag{8}
$$
It is continuous on the closed interval by smooth dependence, continuity of the integrals, and $b_L(T)>0$. Its Jacobi constant is $C(Y)$.

### 5.2. Realm and passage

On each interval of the horizontal axis separated by the primaries, $\Omega_x$ has derivative $1+2(1-\mu)/r_1^3+2\mu/r_2^3>0$. At $-1.1,0.154,0.155,1.1$ its signs are respectively $+,-,+,-$, by rational substitution (`prelim`). The signs at the two infinities follow from the linear term. Hence
$$
x_3<-1.1,\qquad 0.154<l<0.155,\qquad 1.1<x_2 .
$$
This and the certificate prove confinement at all times. The left chart never meets $x=l$. In the right chart the physical abscissa starts below $l$ and is above it from $3\%$ onwards. Its derivative with respect to right regularized time is $2(bq-ap)>0$ up to $3\%$. Thus the second half traverses the line once, transversely, from right to left in physical time. Reflection gives the sole other meeting, from left to right.

These crossings have $|y|<0.04$. For $|s|\le0.04$, the bounds $0.3909<\mu<0.391$ and the bracket for $l$ give
$$
r_1(l,s)^2<0.546^2+0.04^2<0.548^2,\qquad
r_2(l,s)^2<0.4551^2+0.04^2<0.457^2 .
$$
Consequently
$$
2\Omega_\mu(l,s)>2(0.609)/0.548+2(0.3909)/0.457>3.93,
\qquad
\min_s2\Omega_\mu(l,s)\le 2\Omega_\mu(l,1)\le3+0.155^2<3.1 .
$$
The minimum exists by continuity and growth at infinity. Throughout $\mathcal D$ we have $3.82<C<3.83$. This proves the strict window and the entire inner passage test.

There is precisely one positive-direction $x=l$ crossing modulo $P$. Any smaller positive period would translate it to a distinct such crossing modulo $P$, a contradiction. This proves the least-period requirement without a numerical period comparison.

### 5.3. All axis meetings for $Y\in J$

In either chart $y=2ab$ with $a,b$ never simultaneously zero. By the first group of signs there is exactly one zero of $a$ in $(g,h_1)$ percent and one in $(j_1,k)$ percent. On those intervals $a$ is strictly decreasing and strictly increasing, respectively, with opposite signs at their ends. The table excludes other zeros through $98\%$.

There is a terminal zero of $a$ in each chart. On the final $2\%$ of the right chart $p<0$, so $a$ is positive before this zero. On the left, (1) and (2) give $p'(T)=0$. Since $p''<0$ throughout the final $2\%$, we have $p'(\tau)>0$ and hence $p(\tau)<p(T)=p_*(Y)<0$ for $\tau<T$ on that segment. Again $a>0$ before the terminal zero. This argument works even as $p_*(Y)$ tends to zero.

At the first interior $a$ zero $(b,p)$ has signs $(+,-)$, at the second $(-,+)$, and at the terminal zero $(+,-)$. Formula (3) gives negative chart vertical velocity at all three outer meetings. The right chart reverses physical time and leaves the ordinate unchanged, so the physical right outer hits have *positive* vertical velocity.

At the junction $b(0)=Y/(2a(0))<0$ in both charts. By $3\%$ it is positive and on this first interval $b''=q'>0$. Thus there is a zero. At any such zero its derivative is strictly positive, since the secant slope from the start is positive and the derivative strictly increases. There can be only one. The other zeros of $b$ occur once each in $(40,46)$ and $(79,84)$ percent, by the signs and strict monotonicity there. At every $b$ zero $0<a^2=R<1$, so the hit is between the primaries and $\dot y=2q/a\ne0$ in chart time. This exhausts the meetings in the second half.

The reverser $\mathcal R$ preserves vertical velocity. On each outer ray there are two interior hits of the second half, reflected to two more in the first half, and a single symmetry hit counted once modulo $P$. Thus the two counts are exactly $(5,5)$ and there is no retrograde outer hit. The discussion also proves transversality at every inner axis hit. We have established $\gamma(J)\subset\mathcal A$.

### 5.4. Exclusion of both limit triples

At $Y=Y_*$ the left symmetry hit has $a=q=p=0$, $b>0$. It has zero velocity on $y=0$ and violates transversality. More precisely $a'=a''=0$ there while $a'''=p''<0$. Thus $y=2ab$ has a cubic zero, which remains cubic in physical time since $R>0$. At $Y=0$ the junction has $y=\dot y=0$ with horizontal velocity $v<0$ and $\ddot y=-2v>0$. This is a quadratic tangency. Both limits are collision-free, and
$$
\gamma(Y_*)\notin\mathcal A,\qquad \gamma(0)\notin\mathcal A .
$$
The triples prescribe the initial state and period, so another solution cannot realize the same triple while avoiding its violation.

## 6. The whole component and its supremum

We prove relative openness in the **full** set $\mathcal A$. Fix any $Y\in J$. At its junction the distances to the two primaries are below one, since $0.08<X<0.09$, $0.3909<\mu<0.391$ and $|Y|\le8\epsilon$. Therefore
$$
\ddot y(t_j)=Y\left(1-\frac{1-\mu}{r_1^3}-\frac{\mu}{r_2^3}\right)-2v>0 .
$$
In particular $\dot y=0$ identifies a simple event strictly inside the second half.

Start solutions at nearby triples with $y(0)=\dot x(0)=0$. Smooth dependence on the collision-free reference interval, slightly extended by periodicity, gives nearby trajectories up to their slightly varying terminal times. The implicit function theorem applied to $\dot y(t)=0$ gives a unique nearby junction time, continuously varying and still strictly between the nearby half and full periods. Its horizontal velocity is negative. Other zeros of $\dot y$ away from this local time interval do not affect the construction.

For a nearby **admissible** triple with period $\widetilde P$, take $\widetilde X,\widetilde Y$ at this event $\widetilde t_j$, and its Jacobi constant $\widetilde C$. Its horizontal velocity is the prescribed negative square root. Recover the regularized times by
$$
\widetilde T=\int_{\widetilde t_j}^{\widetilde P}\frac{dt}{r_1(t)},\qquad
\widetilde S=\int_{\widetilde P/2}^{\widetilde t_j}\frac{dt}{r_2(t)} .
$$
These depend continuously on the nearby data. The square root lifts in each chart are uniquely determined by taking $a>0$ at the junction and continuing along the interval. Indeed, the squared coordinate never vanishes, so a local square root extends along the path by overlapping local branches with matching sign. Equivalently one may integrate the argument derivative $\Im(Z'/Z)$ to obtain a continuous argument and halve it. The left endpoint at $\widetilde P$ and right endpoint at $\widetilde P/2$ remain on the respective outer rays by their strict separation from the primaries and the imposed symmetry. As seen in (3), they force $\mathcal F=0$ for the recovered parameters.

All recovered parameters are close to the original ones, which are interior to $\mathcal D$, and $\widetilde Y$ remains in $J$ if the neighborhood is small enough. The uniqueness proved in Section 4 forces the recovered data onto the same graph. Formula (8) recovers precisely the nearby triple, including its period. Thus every point of $\gamma(J)$ has an ambient open neighborhood whose intersection with $\mathcal A$ lies in $\gamma(J)$.

For relative closedness, the continuous image $K=\gamma([Y_*,0])$ is compact in $\mathbb R^3$. Section 5 gives $K\cap\mathcal A=\gamma(J)$ exactly. Hence $\gamma(J)$ is relatively closed as well as relatively open. It is connected as a continuous image of an interval. Any connected subset of $\mathcal A$ meeting both this image and its complement would be separated by those two relatively open sets. This proves that the image is an entire connected component. It is non-singleton since $C(Y)$ is strictly decreasing and is determined by the triple.

By continuity and strict decrease, its supremum is $C(Y_*)$ and every member has smaller $C$. From (7) and $3\epsilon<-Y_*<5\epsilon$,
$$
(1+3\cdot0.68)\epsilon<C(Y_*)-C_0<(1.3+5\cdot0.71)\epsilon .
$$
This implies the asserted enclosure. No admissible member attains the supremum, so in particular there can be no maximizing nondegenerate saddle-center on this component. $\square$

## 7. Verification

`verify_pc90171.py` (286-bit dyadic integer interval arithmetic, zero floating-point) and `verify_refined_320bit.py` (320-bit dyadic integer interval arithmetic) certify the ODE enclosures, contraction bounds, and monotone slopes using only the Python standard library. `physical_cartesian_iv_check.py` independently verifies the same whole-component counterexample directly in unregularized Cartesian coordinates using 100-digit `mpmath.iv` interval arithmetic. `Component.lean` formalizes the endpoint root bracket, terminal-segment positivity, whole-component openness/closedness criterion, and strict non-attainment of $\sup C$ in Lean 4.35.0 (`sh check_lean.sh`).

## 8. A strict $(5,2)$ component cut off by physical collisions

### 8.1. Statement

Fix the exact rational mass and reference Jacobi constant from the middle row of `boxes.txt`:

```text
mu   = 0.44561400105871065035731888157582119757039292292326679527672324700545008564319572012820027987203319229
Cbar = 3.44680296289234502029598777957903523553846468963759743654808341374269279875963840959415040754709998698
E    = 1e-30
```

**Theorem 2.** There are $C_-,C_+$ with
$$
\bar C-E<C_-<\bar C<C_+<\bar C+E
$$
and a real-analytic family $\Gamma$ of least-period symmetric prograde $(5,2)$ cyclers parametrized by $C\in(C_-,C_+)$. Its image is an entire connected component of the strict admissible triples $\mathcal A_{5,2}$ defined as in §1 with the new mass and counts. Both endpoints are excluded primary collisions. The strict supremum $C_+$ is finite and absent. The regularized curve contains collision-free periodic solutions above $C_+$ with a retrograde left outer symmetry hit.

### 8.2. Regularized shooting at $X = 0.113$ and 432-bit contraction certificate

At a junction point in the second half-period set
$$x = X = 0.113, \qquad y = Y, \qquad \dot y = w, \qquad \dot x = v = -\sqrt{2\Omega_\mu(X, Y) - C - w^2}.$$
The left Levi-Civita chart ($m = \mu$, $du/d\tau = R = a^2 + b^2$) integrates forward from $(X, Y, v, w)$ for regularized duration $T$. The right chart ($m = 1 - \mu$) integrates backward after $x \mapsto -x$ from $(-X, Y, v, -w)$ for regularized duration $S$, using the exact initial lift
$$d = X_c + m, \quad r = \sqrt{d^2 + Y^2}, \quad a = \sqrt{(r + d)/2}, \quad b = \frac{Y}{2a}, \quad p = \frac{a v + b w_c}{2}, \quad q = \frac{a w_c - b v}{2}$$
and the regularized vector field of Section 2.1 (which conserves $4|U'|^2 - 4 R Q = 2(1 - m)$ for general $w \neq 0$ and remains smooth across $U = 0$). For $Z = (w, T, S, Y)$ and fixed $C$, set
$$F(Z, C) = \big(a_L(T),\, q_L(T),\, b_R(S),\, p_R(S)\big), \qquad B(Z, C) = b_L(T).$$
Here $b_R(S) = p_R(S) = 0$ with $a_R(S) \in (-0.63, -0.61)$ and $q_R(S) \in (-0.27, -0.25)$ gives an interior perpendicular symmetry crossing at $x(P/2) = 1 - \mu - a_R(S)^2 > l$ (even right parity $k_2 = 2$), while $a_L(T) = q_L(T) = 0$ gives a left outer perpendicular symmetry crossing at $x_0 = -\mu - B^2$ with $\dot y_0 = 2 p_L(T) / B$ whenever $B \neq 0$.

Using exact integer dyadic ball arithmetic at `BITS = 432` ($M = 2^{432}$, zero floating-point decisions), `verify_collision.py` reads the three exact rational rows $Z_{-1}, Z_0, Z_1$ at $C_i = \bar C + i E$ ($i \in \{-1, 0, 1\}$, $E = 10^{-30}$) from `boxes.txt` and certifies on the closed box $\|Z - Z_0\|_\infty \le 100 E$, $|C - \bar C| \le E$ (using midpoint mean-value restart at $T/2$ on the left chart and preconditioner $A$):
$$\|I - A F_Z\|_\infty < 0.01, \quad \|A F_C\|_\infty < 75, \quad \|B_Z\|_1 < 16, \quad \|Z_i - Z_0\|_\infty < 74 E, \quad \|A F(Z_i, C_i)\|_\infty < \frac{\rho}{2}$$
with $\rho = 10^{-63}$. Since $\rho/2 + 75 E + 0.01(100 E) < 100 E$ and $\rho/2 + 0.01\rho < \rho$, the Banach contraction and implicit function theorems yield a unique real-analytic shooting graph $Z(C)$ inside the box with $\|Z(C_i) - Z_i\|_\infty < \rho$, and certify for $\beta(C) = B(Z(C), C)$:
$$\beta(\bar C - E) \in (-1.5\times 10^{-59}, -1.4\times 10^{-59}) < 0, \qquad \beta(\bar C) \in (9\times 10^{-61}, 1.1\times 10^{-60}) > 0,$$
$$\beta(\bar C + E) \in (-1.5\times 10^{-59}, -1.4\times 10^{-59}) < 0.$$
Letting $(C_-, C_+)$ be the connected component of $\{\beta > 0\}$ containing $\bar C$, continuity yields $\bar C - E < C_- < \bar C < C_+ < \bar C + E$ with $\beta(C_\pm) = 0$ and $\beta(C) > 0$ on $(C_-, C_+)$.

### 8.3. Whole-trajectory geometry, last-4% variation-of-constants positivity, and $(5, 2)$ counts

Across the entire product box, `verify_collision.py` certifies $R < 0.7$ (so $|U^2 - 1| > 0.3$ on both charts), $-1.1 < x(t) < 1.1$ with $x_3 < -1.1$, $0.076 < l < 0.077$, $x_2 > 1.1$, a unique transverse crossing of $x = l$ on the left chart within its first $1\%$ with $|y| < 0.15$ and $2\Omega(l, s) > 3.7 > C > 3.44 > C_{\min}(\mu)$ for all $|s| \le 0.15$ (hence exactly two opposite-direction inner-neck crossings per period $P = 2(D_L + D_R)$ and least period $P$), and sign-separated interior zeros of $a$ and $b$ up to $96\%$ of $T$ on the left chart and $100\%$ of $S$ on the right chart.

On the final $4\%$ of the left chart ($\tau \in [0.96 T, T]$), $p < 0$ and $a_L(T) = 0$ force $a(\tau) > 0$ for $\tau < T$, while $R < 1/4$, $D \ge (1 - R)^2 > 9/16$, $W \le 64/27$, and $C < 3.45$ imply $h - j > -2$. Setting $s = T - \tau$ and $f(s) = b_L(T - s)$, we have $f(0) = \beta(C) > 0$, $f'(0) = -q_L(T) = 0$, and $g(s) := f''(s) + 2 f(s) = -2 R p + (h - j + 2) f(s) \ge 0$ as long as $f \ge 0$. Since $0 \le s \le 0.04 T < 0.76 < \pi / (2\sqrt{2})$, variation of constants up to any putative first zero gives
$$f(s) = \beta(C)\cos(\sqrt{2}\,s) + \int_0^s \frac{\sin(\sqrt{2}(s - u))}{\sqrt{2}}\,g(u)\,du \ge \beta(C)\cos(\sqrt{2}\,s) > 0,$$
ruling out any hidden axis crossing near the nearly colliding left symmetry hit uniformly as $\beta(C) \downarrow 0$. Combining both charts with time reversal yields $R > 0$ everywhere for $C \in (C_-, C_+)$, $2\cdot 2 + 1 = 5$ prograde downward left outer hits ($x < -\mu, \dot y < 0$), $2\cdot 1 = 2$ prograde upward right outer hits ($x > 1 - \mu, \dot y > 0$), $5$ transverse interior hits, and zero retrograde outer hits.

#### Details of the finite check and the reconstruction

The enclosure rules in §3 apply with $M=2^{432}$. The four rows of $10^6A$ here are
$$
(0,-221634,-77125,194080),\quad(-1899367,542136,-672349,1691927),
$$
$$
(0,-206529,-3781158,-175984),\quad(0,-6068,49029,-123379).
$$
The wide runs take 1000 left steps at order 32 and 300 right steps at order 25. Each point run uses 1000 base left steps at order 83, halving steps on 0–8% and 76–95%, and 300 right steps at order 62. At the wide left midpoint the centre enclosure $H_0$ is enlarged by the product of the interval matrix $[H_w,H_Y,H_C,V(H)]$ and the centred box of radii $(100,100,1,50)E$. Here $V$ is the vector field. This mean-value bound accounts for the varying midpoint time $T/2$. Restart with four independent state columns and one explicit $C$ column. For the second flow $G$ compose the fixed-duration derivatives as $G_H H_i+\mathbf1_{i=C}G_C$ for $i=w,Y,C$. Autonomy gives the derivative in total $T$ as the final field. The right leg uses the unsplit rule. The comparisons determining success are integer or rational.

Here are the axis tests from `geo` in percent of each chart. Each sign holds on a closed range, including common endpoints.

| Leg | Tests isolating $a=0$ | Tests isolating $b=0$ |
|---|---|---|
| Left | $a>0$ to 14, $p<0,b>0$ on 14–19, $a<0$ on 19–60, $p>0,b<0$ on 60–65, $a>0$ on 65–96, $p<0,R<1/4$ on 96–100 | $b>0$ to 34, $q<0,a<0$ on 34–40, $b<0$ on 40–76, $q>0,a>0$ on 76–81, $b>0$ on 81–96 |
| Right | $a>0$ to 28, $p<0,b>0$ on 28–33, $a<0$ thereafter | $b>0$ to 94, $q<0$ thereafter |

The endpoint equations and these strict derivative signs give one zero in each indicated interior bracket. At the right end $b(S)=0$, $q<0$ implies positivity immediately before it. At the left end the comparison in §8.3 handles $b$. The interior hits are separated from both primaries. Each interior $a$ zero has $bp<0$. The chart formula $\dot y=2p/b$ and reversal on the right give the claimed outer directions. At $b=0$, the chart derivative is $2q/a\ne0$. The two left interior $b$ zeros are reflected, while the terminal right $b$ zero is counted once. This gives the five inner hits. The flights match at $x=.113$ and are closed by $\mathcal R$ as in §5.1.

On the right the physical abscissa exceeds $.09$, and on the left it decreases through $l$ in the first percent since $bq-ap>0$ there and $x<.076$ thereafter. For $|s|\le.15$, $r_1(l,s)<.545$ and $r_2(l,s)<.503$, so $2\Omega(l,s)>2(.554)/.545+2(.445)/.503>3.7$. Also $C_{\min}\le2\Omega(l,1)\le3+.077^2$. This proves the full passage condition and strict window. The unique positive passage proves least period as in §5.2.

### 8.4. Component proof, endpoint limits and continuation

The image in the triples is connected and non-singleton since $C$ is its continuous inverse parameter. At each member the local event $x=.113$ at the junction has negative horizontal velocity. For nearby admissible triples it recovers $w,Y,C$ continuously. Integrating $dt/r_1,dt/r_2$ on the corresponding arcs recovers $T,S$, since the reference orbit has strictly positive distances on a compact interval. Lift continuously from the specified square root at the junction. The two terminal rays persist locally, so symmetry forces $F=0$. The parameters stay interior to the box and $C$ stays in the open interval locally. Uniqueness in §8.2 proves relative openness.

At either end $\beta\to0^+$ and $-.53<p_L<-.52$, giving
$$
x_0=-\mu-\beta^2\longrightarrow-\mu,\qquad \dot y_0=2p_L/\beta\longrightarrow-\infty .
$$
The period extends continuously by the integrals of $R$. It has positive limits below $2(.7)(19+7)=36.4$ since the integrands start positive. At collision $4p_L^2=2(1-\mu)$ and $R\sim p_L(T)^2(T-\tau)^2$, so this is an actual finite-time primary collision. A sequence convergent in the strict space has a subsequence with energies converging in the closed energy interval. These endpoint limits exclude both boundary values. An interior limit is in $\Gamma$ by continuity. Relative closedness and openness give the full component as in §6. This proves nonattainment. The prograde arc is maximal within this collision-free classical graph. Physical collision prevents a classical extension through either endpoint. This says nothing about the maximum of the collision-ejection continuation.

**What the continuation does.** The single analytic $Z(C)$ of §8.2 passes smoothly through both bounding zeros, with $C$ itself a regular parameter. The terminal conditions at $U=0$ are consistent with regularized reflection since $(a,b,p,q)\mapsto(-a,b,p,-q)$ reverses (1) and fixes $a=q=0$. Away from that terminal point the axis tests rule out collision even when $\beta\le0$. In the last 4% on the left $a>0$ before $T$, independently of the sign of $b$. Thus whenever $\beta<0$ the lifted solution again gives a collision-free periodic orbit. Its left symmetry hit has $\dot y_0=2p_L/\beta>0$. In particular this holds on an interval about $\bar C+E$ within the box, at energies strictly above $C_+$. The same argument applies at $\bar C-E$. The three comparison signs suffice for these statements. We do not infer the number or multiplicities of all intervening zeros from those signs. There is no extremum of $C$ at the regularized collision. $\square$

### 8.5. Supplementary planar return bound on the open arc

At fixed $C$ use $(w,Y)$ at the junction. Let $L,R$ be the event derivatives to $(b_L,q_L)$ at $a_L=0$ and $(a_R,p_R)$ at $b_R=0$, respectively. For event $e=0$ and output $f$ the projected derivative is $f_{(w,Y)}-(f'/e') e_{(w,Y)}$. The divisors are $p_L$ and $q_R$, both strictly negative. On $\Gamma$ these are regular sections. Reversal acts by $D_0=\operatorname{diag}(1,-1)$ in each pair. The half-map derivative in backward time is $M=RL^{-1}$. The full backward return is $D_0M^{-1}D_0M$. It has determinant one and thus the same trace as the forward return. With subscripts denoting rows this gives
$$
\operatorname{tr}D\mathcal P_C=2+4\,\frac{\det(L_1,R_1)\det(R_2,L_2)}{\det L\det R}.
$$
The verifier `verify_return.py` repeats the wide derivative calculation with an order-42 centre midpoint enclosure. It tests $-80000<\operatorname{tr}D\mathcal P_C<-50000$ on the open arc using the box enclosures. This excludes unit multipliers there. It gives no bound along a distant continuation.

## 9. Separate continuation result and verification

[The equal-mass proof](SIX.md) and [its interval certificate](six/CERTIFICATE.md) give an independent branch theorem. At $\mu=1/2$ a strict $(6,6)$ germ lies on a collision-free analytic circle in the regularized periodic-orbit space. Continuing along the same smooth branch, the maximum $3.9473<C_{\rm top}<3.9476$ is a pitchfork. Switching to the exchange-invariant parent gives higher $C$. In particular this circle is not offered as a connected component counterexample. The two strict components above suffice for PC-90171.

The commands in [README.md](README.md) reproduce the checks. None of the exploratory traces are hypotheses in these proofs.

## References

1. S. D. Ross and M. Roberts-Tsoukkas, *Stable ballistic prograde cyclers in the three-body problem*, Physical Review E **114**, L052201 (30 November 2026), DOI `10.1103/6jy8-bls1`. See especially p. L052201-4. Preprint `arXiv:2606.29189v3`, DOI `10.48550/arXiv.2606.29189`.
2. S. D. Ross and M. Roberts-Tsoukkas, *Stable, low-energy prograde Earth-Moon cycler orbits*, AAS/AIAA Astrodynamics Specialist Conference, Boston (2025), paper AAS 25-621, Definition 1. Author PDF `https://ross.aoe.vt.edu/papers/ross-roberts-tsoukkas-2025-AAS-25-621.pdf`. The consulted conference copy and author listing give the paper number.
3. W. S. Koon, M. W. Lo, J. E. Marsden and S. D. Ross, *Heteroclinic connections between periodic orbits and resonance transitions in celestial mechanics*, Chaos **10**, 427–469 (2000), DOI `10.1063/1.166509`.
4. R. Pinho, *Switching periodic orbits for hypothetical test particles across Gaia DR4 binaries (elliptic restricted three-body problem)*, Zenodo (2026), DOI `10.5281/zenodo.25146482`. Metadata and accompanying research report.


