# A closed equal-mass branch with a pitchfork at its highest Jacobi constant

## 1. Statement and convention

Use the equations in [PROOF.md](PROOF.md) §1 with $\mu=1/2$. Identify phases by time translation, retain the least period and count the two primaries as labelled. By continuation **along a branch** we mean following a regular real-analytic curve germ of periodic solutions, with the orbit and period continued together. Equivalently here one can use regular $C^\infty$ continuation (see §6). The curve can pass through bifurcations. Regularity means that the derivative of the parametrized solution curve in a local section with $C$ included is nonzero. One cannot choose an intersecting germ just because it shares a point. We also give the consequence of permitting such a change.

**Theorem.** There is a germ of symmetric prograde $(6,6)$ cyclers satisfying every strict PC-90171 condition whose maximal continuation along its branch, allowing both regularized collisions and loss of the hit tests, has image an embedded circle. In fact every member of the circle avoids collision. It has a unique maximum and a unique minimum of $C$, with
$$
3.9473<C_{\rm top}<3.9476,\qquad 3.8275<C_{\rm bottom}<3.8283 .
$$
At the top there is an exchange-symmetry pitchfork. A parent invariant under spatial inversion persists to both sides in energy. The two other orbits for $C$ just below the top are exchanged by inversion. The planar fixed-energy return has two unit multipliers and is nonidentity. Its fixed-point equation has a persistent solution and a cubic degeneracy, so the top is not a saddle-center. The top and a neighborhood on all these branches satisfy the strict tests.

In particular the top is **not** a maximum of the entire connected set containing this circle, even locally in the strict set. That set includes the parent at higher energies. This theorem answers a question about following a smooth branch. It makes no claim about the maximum obtained by taking all possible branch switches. The strict connected-component counterexamples are the different examples in [PROOF.md](PROOF.md).

## 2. Regularization and the choice of midpoint

Write the physical complex coordinate as $z=x+iy=\cosh(u+iv)/2$ and let
$$
a=\cosh u,\quad s=\sinh u,\quad b=\cos v,\quad r=\sin v,\quad
p=u',\quad q=v',\quad \rho=(a^2-b^2)/4.
$$
Primes denote regularized time with $dt/d\tau=\rho$. We have $x=ab/2,\ y=sr/2$, distances $(a+b)/2,(a-b)/2$ and $\rho=r_1r_2=|dz/d(u+iv)|^2$. Define
$$
K=\rho(2\Omega-C)=(a^2-b^2)(a^2+b^2-1-4C)/16+a.
$$
The equation is $p^2+q^2=K$ and
$$
\begin{aligned}
a'&=sp,&s'&=ap,& b'&=-rq,& r'&=bq,\\
p'&=s\{a(2a^2-1-4C)/16+1/2\}+2\rho q,\\
q'&=rb(2b^2-1-4C)/16-2\rho p .
\end{aligned}\tag{A}
$$
For a derivation, write $Q=u+iv$, $z=g(Q)$. Then $\dot z=Q'/\overline{g'}$. Multiplying $\ddot z+2i\dot z=\Omega_x+i\Omega_y$ by $\rho\overline{g'}$ gives
$$
Q''+2i\rho Q'=\rho(\Omega_u+i\Omega_v)+|Q'|^2\overline{g''}/\overline{g'}.
$$
Using $\rho_u+i\rho_v=2g'\overline{g''}$ and the energy relation, the right side is $(K_u+iK_v)/2$. Differentiation verifies conservation of $|Q'|^2-K$. This proves equivalence for $\rho>0$. The polynomial equations preserve $a^2-s^2=b^2+r^2=1$ and extend through the two branch points. This is a two-centre regularization with local square maps at either primary.

Use two reversing symmetries. The ordinary one is $\mathcal R(x,y,\dot x,\dot y)=(x,-y,-\dot x,\dot y)$. Composing with spatial inversion $\mathcal I$ gives $\mathcal J(x,y,\dot x,\dot y)=(-x,y,\dot x,-\dot y)$. In the lifted coordinates $\mathcal J$ acts by $(u,v,p,q)\mapsto(u,\pi-v,-p,q)$. Both preserve $\rho$.

Take the midpoint in **regularized time** of the half going from the right to the left symmetry hit. Prescribe
$$
(a,s,b,r,p,q)=(\sqrt{1+h^2},h,W,\sqrt{1-W^2},W e,f).
$$
Integrate (A) for time $T$ to the left hit. The right hit is found by running the same calculation with $-W$ and undoing $\mathcal J$. Require $s=q=0$ at each end. The energy residual is
$$
E=f^2+D e^2-\{(A-D)(A+D-1-4C)/16+\sqrt A\},\qquad A=1+h^2,\quad D=W^2.
$$
The letter $D$ is local to this proof.

## 3. Dividing out the exchange symmetry

Work in the algebra of pairs $(x_0,x_1)$ representing $x_0+W x_1$ with $W^2=D$. Multiplication gives $(x_0y_0+D x_1y_1,x_0y_1+x_1y_0)$. The twelve real initial entries are
$$
(\sqrt A,h,0,\sqrt{1-D},0,f\,;\ 0,0,1,0,e,0).
$$
Integrate (A) in this algebra, with $C$ scalar. For $D>0$ the two evaluations are exactly the two flights by uniqueness. At $D=0$ the odd entry gives the divided difference by analytic extension. Small negative $D$ is used only for a root bracket. Solve
$$
F=(s_0(T),q_0(T),s_1(T),q_1(T),E)=0
\quad\text{for}\quad Z=(D,e,f,T,C)
\tag{B}
$$
with $h$ free. In particular a solution at $D=0$ imposes the extra two odd equations on the symmetric parent.

**Validated graph lemma.** On the union of the 22,049 closed panels
$$
[i\,2^{-17},(i+1)2^{-17}],\qquad 20972\le i\le43020,
$$
there is one glued real-analytic graph in the certified neighborhoods. Its $F_Z$ is invertible, $16<T<18$, $e<-0.1$, $|D|<0.001$, $3.82<C<3.95$, and $C_h<-0.29$. It has two and only two zeros of $D$, at $h_A<h_B$, with
$$
|h_A-0.161393|<0.000001,\qquad |h_B-0.327616|<0.000001 .
$$
Between them $D>0$, outside them $D<0$, and $D_h(h_A)>0>D_h(h_B)$. The energies are in the intervals of §1. The trajectory and derivative inequalities in §§4–5 below hold.

The [finite verification](six/CERTIFICATE.md) is part of the proof. It includes the contraction on each panel, the overlap argument, the bound on the derivative of the implicit function and the full-time sign tests. The derivative bound uses the radii of the validated boxes. A tangent estimated from the predictor would not suffice here.

## 4. A circle of physical solutions and a strict prograde germ

The real set $W^2=D(h)$ above $[h_A,h_B]$ consists of two arcs smoothly joined at both ends, with local coordinate $W$ there. It is an analytic circle. On each arc $C_h<0$. At either join $dC/dW=0$ and
$$
d^2C/dW^2=2C_h/D_h.
$$
This proves the global extremum assertions on the entire circle.

On each flight and for both signs, the enclosure gives $a>0$, $|ab|<2.1$, and $(s,r)\ne(0,0)$. Hence $\rho=(s^2+r^2)/4>0$ and the whole flight is classical. The endpoint lies on the interior axis with $s=q=0$, $b<0$, $r<0$, $p<0$ in the left chart. Undoing $\mathcal J$ puts the other endpoint on the positive side. At $s=0$ the horizontal derivative is $-arq/2$, and at $r=0$ it is $spb/2$. There is no other fixed point of $\mathcal R$ during either open flight. Indeed $(r,p)\ne(0,0)$ throughout and $(s,q)\ne(0,0)$ through the first $960/1024$ of a flight. Thereafter $p<0$ gives $s'=ap<0$ up to the terminal zero. The two halves join at the prescribed midpoint by reversibility. Reflection by $\mathcal R$ closes a periodic trajectory with regularized period $4T$ and physical period twice the sum of the two integrals of $\rho$. These times are finite and strictly positive. A proper shorter period would put another $\mathcal R$-fixed state half that shorter period from the starting hit. This proves primitivity and singles out the left hit even after allowing arbitrary phase.

At $h_A$, $W=0$ and the two flights in the common chart coincide. The following is the certified table for this flight. Times are in units of $T/1024$. A change of test at a cut uses both tests at that instant.

| Quantity | Consecutive closed ranges and tests |
|---|---|
| $b$ | $[0,64]$ has $q,r>0$, then $[64,1024]$ has $b<0$ |
| $s$ | $[0,460]$ positive, $[460,540]$ has $p<0$, $[540,735]$ negative, $[735,815]$ has $p>0$, $[815,960]$ positive, $[960,1024]$ has $p<0$ |
| $r$ | $[0,235]$ positive, $[235,285]$ has $q,s>0,b<0$, $[285,555]$ negative, $[555,625]$ has $q,s,b<0$, $[625,827]$ positive, $[827,895]$ has $q,s>0,b<0$, $[895,1024]$ negative |

Since $b(0)=0$, $b'=-rq$ puts the whole open flight on the left. The midpoint crosses $l=0$ transversely with height $h_A/2$. For $|y|\le h_A/2$,
$$
2\Omega(0,y)\ge 4/\sqrt{1+.162^2}>3.948> C_{\rm top}.
$$
Also $C_{\min}=11/4$, $2\Omega(0,0)=4$ and $x_3<-1.05<1.05<x_2$ by the signs of $\Omega_x$ and its monotonicity. The abscissa bound thus gives confinement.

Each of the three $r$ zeros is unique by $r'=bq$ and the table. There $b=-1$, $s\ne0$ and $y'=sbq/2<0$, giving three prograde left outer hits. Each of the two interior zeros of $s$ and the terminal zero is transverse because $s'=ap\ne0$ and $r\ne0$, and lies between the primaries. There are no other axis meetings. Undoing $\mathcal J$ gives three upward right outer hits. Reflection duplicates the nonterminal hits and gives the other passage through $l$. This proves the strict $(6,6)$ tests at the upper join. All crossings there are simple and all margins strict on compact sets, so they persist locally, including on the two exchange-related asymmetric arcs and on the parent constructed next.

The map into phased triples is an embedding. Indeed the Jacobi value recovers $h$ on the graph by strict monotonicity. More directly, from the right symmetry hit follow the solution to the regularized midpoint, using $d\tau=dt/(r_1r_2)$. There $s=h>0,r>0$ and $b=W$, recovered analytically using the local inverse of the conformal map $z=\cosh(u+iv)/2$ away from branch points, with these signs. This also proves immersion at the joins. The left hit distinguishes representatives modulo phase. Spatial inversion exchanges $W$ and $-W$ because it interchanges the two reversed flights after the phase change. They are distinct for $W\ne0$.

## 5. The crossing is a pitchfork

Here we describe the local return near the flight times in question. All transformations take place away from collision. At either join the midpoint $b=0$ is a transverse section since $f\ne0$. Use coordinates $(h,p)$ there at fixed $C$, solving energy for $q$ on the given sheet. On the terminal section $s=0$ use $(b,q)$, solving energy for $p$. Let $L$ denote the event map to this terminal section. In the reflected chart the other event map is $L(h,-p,C)$. With subscripts for differentiation and outputs denoted by $b_{\rm end},q_{\rm end}$, the additional enclosures are

| Join | $(q_{\rm end})_h$ | $(b_{\rm end})_h$ | $(b_{\rm end})_p$ |
|---|---:|---:|---:|
| Top | $(-1.02,-.97)$ | $(-1.27,-1.24)$ | $(.40,.41)$ |
| Bottom | $(7,8)$ | $(14,15)$ | $(-.032,-.027)$ |

Thus $q_{\rm end}(h,0,C)=0$ defines a parent for every nearby $C$. Its two flights agree in the reflected charts. It is invariant under $\mathcal I$ up to phase. In particular there are orbits above the circle's maximum.

For completeness the full planar fixed-point problem reduces locally to symmetric shooting. Write $J_0(h,p)=(h,-p)$ and $R_0(b,q)=(b,-q)$. The map between terminal sections following the half flight backwards in the two local charts is $M=L J_0 L^{-1}$. At the join it fixes the reference coordinates. The other half is given by reversibility, so the equation is $M R_0=R_0 M$ **at the variable point**. These are local maps with the indicated choices of events. If $DL$ has entries $(a_1,b_1;c_1,d_1)$ in row order, $(DM)_{12}=-2a_1b_1/\det DL\ne0$ by the table and flow transversality. The first equation $M_1(b,-q)=M_1(b,q)$ therefore forces $q=0$, with a nonzero analytic factor. The remaining equation is $M_2(b,0)=0$. Equivalently both terminal $q$ values vanish. The return derivative is nonidentity since $DM$ does not commute with $DR_0$. The tangent to the circle at a join is a nonzero fixed-energy tangent, so it gives a $+1$ eigenvector. The determinant of $DR_0(DM)^{-1}DR_0 DM$ is one, hence the second multiplier is also $+1$.

We give the nondegeneracy argument to distinguish a cubic pitchfork from a higher order crossing. Allow **independent** initial $b=W$ and $p=P_0$ at the regularized midpoint, with the opposed data $(-W,-P_0)$. Take sums and differences divided by two of the two terminal $s,q$ values. At the join the even $s,q$ equations and energy can be solved for $(T,h,f)$ at fixed $(W,P_0,C)$. Indeed eliminate energy by $2f\ne0$, terminal $s$ by $s'\ne0$, then terminal $q$ by $(q_{\rm end})_h\ne0$. The solutions are even under simultaneous negation. Let $O(W,P_0,C)$ be the remaining two odd residuals. Substitution $P_0=W e$ gives
$$
O(W,W e,C)=W\,B(W^2,e,C)
$$
with analytic $B$. These two divided equations are exactly those in (B) after the even elimination.

The Jacobian of $B$ with respect to $(D,e)$ at fixed $C$ is invertible. In fact $F_Z$ is invertible and $C_h\ne0$, so exchanging the parameter $h$ for $C$ gives an invertible five-variable Jacobian as well. Taking the Schur complement of the even equations proves the assertion. In particular one component, say $B_1$, has nonzero $e$ derivative. This is $(O_1)_{P_0}$ at the join. Solving $O_1=0$ yields $P_0=W e(D,C)$ by uniqueness and oddness. The scalar equation is now
$$
W\,G(W^2,C)=0,\qquad G_D\ne0,\qquad
G_C=-G_D D_h/C_h\ne0.
$$
The last identity follows along the divided graph. Thus the cubic coefficient and mixed linear coefficient are both nonzero. At the top the two extra orbits are on the lower-energy side. This reduction describes the same local fixed-point equations, including order of vanishing. To see this, use a flow box at the midpoint section $b=0$. A general midpoint is described by a section point and a time offset. The two terminal $s=0$ equations solve for that offset and $T$ by the sum and difference of the event times, since both event speeds are nonzero. Energy removes the extra speed variable. What remains is exactly the two terminal $q$ equations above. Eliminating nonsingular variables in either order gives equivalent scalar germs up to changes of coordinate and multiplication by a unit. Explicitly, adjoining or eliminating a solved variable replaces its residual by that variable minus its graph via an invertible averaged derivative. The other residuals can be restricted to the graph by subtracting multiples of the solved residual. In the resulting one-variable quotient the change of free coordinate is invertible on the kernel, and the remaining generators of the same principal ideal differ by a unit.

Even existence of the parent alone contradicts a saddle-center here. Differentiating any proposed reduced equation along the parent at $g_q=0$ gives $g_C=0$, contrary to the test in PC-90171.

## 6. Maximality along the germ

The reconstructed circle is compact, regular and embedded. Analytic continuation along its germ cannot leave it by the identity theorem in a local analytic chart straightening the circle. There is no missing endpoint or untested long-period end. There is also a useful stronger smooth statement. In local transverse sections the determinant of $D\mathcal P_C-I$ along the circle is analytic, with compatible values on overlaps by conjugacy. It is nonzero on the asymmetric side sufficiently near the upper pitchfork away from the join, by the simple nonzero roots of the reduced equation. Hence it has only isolated zeros of finite order on the circle.

At any proposed first departure of a regular smooth continuation, use a smooth parameter $t$ along the circle and coordinates $y$ normal to it in the space of section points and energy. The period near the reference one is recovered by the local return. A departing curve agreeing on one side must have the same tangent, can be written over $t$, and has $y(t)$ flat at the departure point. For the two fixed-point equations the normal derivative is a square matrix. Its determinant is analytic and nonzero wherever the fixed-energy derivative minus identity is invertible, because the tangent is then the full kernel. Its inverse on the punctured interval therefore grows at most as a finite power of inverse distance. Taylor expansion about $y=0$ implies $|y|\le K|t-t_0|^{-m}|y|^2$ there. Flatness forces $y=0$ also on the other side. This excludes departure even if nonsymmetric planar orbits are allowed. Compactness and the analytic charts make the same argument apply at any limiting point. Allowing the two collision regularizations cannot change the result since the circle has uniform positive primary clearance.

A choice to turn onto the parent at the pitchfork would instead follow another tangent. Under connected-component conventions one must include that parent. The branch result and the strict-component result address these different operations.
