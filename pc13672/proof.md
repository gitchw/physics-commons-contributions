# Exponential localization and a gap law for the longitudinal Euler spectrum

## 1. Statement

Consider any regular member of the family in [PC-13672](https://openrsi.foundation/openrsi-physics/commons/p/PC-013672/), in finite or infinite depth. Use period $2\pi$, gravity $g>0$ and no surface tension. Regular here means a smooth irrotational traveling graph with no surface stagnation and positive clearance from any bed. Choose the direction so the horizontal surface fluid speed $U$ is less than the wave speed $c$. Write $B$ for the vertical surface velocity. Primes on functions of the physical horizontal coordinate $x$ mean differentiation along the surface. Define

$$
 a=c-U,\qquad b=g-a B',\qquad
 k=\langle a^{-1}\rangle_x^{-1},\qquad
 \frac{dy}{dx}=k/a,\qquad w(y)=kb(x)/a(x).
$$

Angle brackets denote normalized averages in the indicated coordinate. Define a second circle coordinate $t$ (time will be denoted by $T$), positive constants and a real Hill potential by

$$
 m=\langle\sqrt w\rangle_y,\qquad t_y=\sqrt w/m,\qquad
 \kappa=m^2/k^2,\qquad \delta=\langle w\rangle_y/(2k^2),
$$

$$
 r(t)=(t_y)^{-1/2},\qquad
 V(t)=\frac{r_{tt}}r-\frac{m^2 w(y(t))}{4k^4},\qquad V_0=\langle V\rangle_t.
 \tag{1}
$$

For each large integer $p$ put $P=p/2$. Let $G_p$ be the difference of the two eigenvalues of $-\partial_t^2+V$ near $P^2+V_0$, counting multiplicity, with periodic boundary conditions for even $p$ and antiperiodic ones for odd $p$. It may vanish. These auxiliary boundary conditions do **not** restrict the physical Floquet exponent $\mu\in\mathbb R/\mathbb Z$.

**Theorem.** Write $\lambda=i z$ for the temporal exponent in the moving frame. The whole unstable tail with large positive $\operatorname{Im}\lambda$ is the following disjoint sequence of possible bands, one per sufficiently large $p$. The opposite tail follows by $(\lambda,\mu)\mapsto(\bar\lambda,-\mu)$.

1. Each band is absent or is carried by one open interval on the Floquet circle. Inside, there is a unique growing frequency in the band and its decaying partner. They meet on the imaginary $\lambda$ axis at the endpoints. The imaginary part of the growing eigenvalue increases strictly on a lift of this interval. For the exact opening test see (12) below.
2. Denote the interval length by $L_p$ and the maximum growth by $M_p$, both set to zero if absent. For constants $C,\sigma>0$ independent of $p$,

$$
 G_p\le C e^{-\sigma p},\qquad
 |\kappa L_p-G_p|+\left|\frac{2p}{k}M_p-G_p\right|
 \le \frac{C}{p^2}G_p+C e^{-\sigma p^2}.
 \tag{2}
$$

   Thus even the **additive** uncertainty in comparing to a closed Hill gap is exponentially small in $p^2$. One cannot infer exact closure from $G_p=0$ alone. In particular $|\operatorname{Re}\lambda|\le C |\operatorname{Im}\lambda|^{-1/2}\exp(-\sigma\sqrt{|\operatorname{Im}\lambda|})$ for large frequencies, with adjusted constants.
3. There is a real $x_p^H$ computed from the Hill operator alone, specified in §6, such that every growing point in the band satisfies

$$
 \begin{aligned}
 \mu &= \delta+(P^2+V_0+x_p^H)/\kappa-P+O(e^{-\sigma p})\pmod 1,\\
 \operatorname{Im}\lambda&=(k/\kappa)(P^2+V_0+x_p^H)+O(e^{-\sigma p}),\\
 x_p^H&=\langle (V-V_0)^2\rangle_t/p^2+O(p^{-3}).
 \end{aligned}
 \tag{3}
$$

All estimates are uniform with uniform regularity as specified in §2. In particular the high bands remain separated in temporal frequency on compact regular portions of the branch. The cutoff and constants need not persist to the corner. Section 7 gives fixed-period and branch-parameter consequences, including a fixed-fiber finiteness criterion at rational $1/(4\kappa)$.

The distinction between two small scales is important. The coupling of waves traveling with large **positive** spatial carrier is read from a Hill gap on the scale $p$. The error from the bed and from retaining the wrong sign of the spatial multiplier in the comparison is controlled on the much larger carrier scale $p^2$. We keep that error in the exact opening test.

## 2. Euler equation and regularity

Let $\eta$ denote the surface elevation and $\psi$ the surface potential. For a perturbation let $u=(dx/dy)\,\dot\eta$ and $q=\dot\psi-B\dot\eta$ in the $y$ coordinate. The dot denotes variation. The moving-frame linearization on functions with multiplier $e^{2\pi i\mu}$ is

$$
 \partial_T u=k\partial_y u+\mathcal G q,\qquad
 \partial_T q=k\partial_y q-w u .
 \tag{4}
$$

Here $\mathcal G$ is the harmonic Dirichlet-to-Neumann flux density in $y$. To see this, the potential variation at fixed fluid point has boundary value $q$. Varying the kinematic flux $\Phi_{\rm vert}-\eta_x\Phi_x$ adds $-\partial_x(U\dot\eta)$ to its harmonic flux, by Laplace's equation. Varying Bernoulli at the surface gives $(\partial_T-a\partial_x)q=-b\dot\eta$ since the negative vertical pressure derivative is $g-aB'$. Including the frame transport in the first equation and changing density gives (4). The pressure is superharmonic, zero on top, has positive outward derivative at the flat bed or increases to infinity below. The boundary point lemma gives $b>0$. See also [Rodrigues, Sun and Yang, §1](https://arxiv.org/pdf/2612.24996) and [He and Cao, §3](https://arxiv.org/pdf/2611.38738) for the good unknown.

Use the normalized moving complex potential as conformal coordinate, denoting its real top coordinate by $\xi$ with period $2\pi$. More explicitly, take the complex potential of velocity $(c-U_{\rm fluid},-B_{\rm fluid})$ divided by its positive mean horizontal speed $c_0$ over a period below the trough. Its real derivative in $x$ is positive in the fluid by harmonicity, reflection at a bed and the far-field condition in deep water. The imaginary part is constant on the two stream boundaries and strictly increasing vertically. Its level curves are graphs, and on each one the real part is strictly increasing and advances by $2\pi$ per period. This gives a strip of conformal depth $d>0$ or a lower half-plane. In deep water bounded constant potential is allowed at the zero mode. By harmonic extension in this strip and conformal invariance of flux,

$$
 (\mathcal G q)\,dy=(G_d q)\,d\xi,\qquad
 G_d(l)=|l|\tanh(d|l|),\qquad G_\infty(l)=|l|,\quad l\in\mathbb Z+\mu ,
 \tag{5}
$$

where the boundary function on the right is pulled back to $\xi$. In particular $\mathcal G$ is self-adjoint and nonnegative.

Here are details giving the analytic strips used below. Let $F$ be the inverse conformal map, regular up to the top, and put $F^*(\zeta)=\overline{F(\bar\zeta)}$ above it. On the top Bernoulli gives
$F'(F^*)'[C_0+i g(F-F^*)]=c_0^2$
for a real constant $C_0$, with the bracket equal to the squared relative speed. Solve this identity for $F'$ above the line with the given $F^*$ and initial value $F$ at a real point. The right hand side is holomorphic in the upper half disk, continuous up to its diameter and locally Lipschitz in the unknown, with nonzero denominators. Picard iteration integrating on straight segments on a sufficiently small half disk is a contraction in the sup norm. Its trace agrees with $F$ by real ODE uniqueness. Gluing across the diameter gives a holomorphic continuation by Morera's theorem. All surface velocities follow from the inverse derivative. Thus $y(\xi), t(y)$ and their inverses are analytic increasing lifts of circle diffeomorphisms, and the periodic coefficients used here are analytic. For additional background see [Constantin and Varvaruca](https://arxiv.org/pdf/0910.0618).

Uniformity requires common strip widths with bounded periodic parts and bounded coefficients, positive lower bounds on the real coordinate derivatives, $a,b,k,m$, and a lower bound on finite $d$. These follow locally on compact regular families with smooth dependence of the conformal data up to the top and uniform nondegeneracy. Indeed the preceding continuation uses only uniform local bounds on the reflected data, their first two derivatives and the reciprocal denominators. One can shrink the strips to invert the coordinates. We only use continuity of these data for the uniform estimates.

Equation (4) has domain $H^1\times H^1$ in $L^2\times L^2$ in each fiber. Here and below Sobolev spaces carry the indicated multiplier. For clarity, the triangular part with $w$ removed is closed with graph norm equivalent to $H^1\times H^1$ by (5) and the second row followed by the first. At a large real resolvent parameter $R$ the inverse of $R-k\partial_y$ has norm $O(R^{-1})$ on $L^2$ and $O(1)$ into $H^1$. The triangular resolvent is therefore compact with norm $O(R^{-1})$, and the bounded remaining entry preserves compact resolvent. Eigenfunctions are smooth by iterating the two rows, gaining one derivative on $q$ first. In the co-periodic fiber integration forces zero volume variation at nonzero frequency, and quotienting out constant potential does not affect these frequencies.

We will use $|\operatorname{Im} z|\le C$ for all eigenvalues. Differentiate $\langle u,wu\rangle+\langle q,(\mathcal G+1)q\rangle$ in time. The flux terms cancel, the transport in the first row costs a bounded multiple of $\|u\|^2$, and the remaining cross term is bounded by the energy. In $\xi$ the transport on $q$ is $f(\xi)\partial_\xi$ with smooth real $f$. The term with $G_d$ is bounded by $C\|q\|_{H^{1/2}}^2$ by writing the symmetric part as $[G_d,f]\partial_\xi-f'G_d$. The commutator has matrix entries bounded by $C|l-j||f_{l-j}|$ since the symbol is uniformly Lipschitz, hence is bounded on $H^{-1/2}$ by weighted convolution. The energy controls this Sobolev norm of order $1/2$ by (5). Applying the energy inequality to an exponential proves the strip bound.

## 3. An exact Hill equation with a controlled remainder

Put $D_y=-i\partial_y$, $T_z=z-kD_y$. Eliminating $u=-i w^{-1}T_z q$ in (4) gives
$T_z w^{-1} T_z q=\mathcal G q$.
The comparison pencil has the exact square completion

$$
 T_z w^{-1} T_z-D_y=
 (T_z+w/(2k))w^{-1}(T_z+w/(2k))-z/k-w/(4k^2).
 \tag{6}
$$

In (5), $D_y q\,dy=D_\xi q\,d\xi$. Choose a real carrier $N$ and $\nu=0$ or $1/2$ with $N+\nu=\mu\bmod 1$. Use $v(t)$ with Fourier lattice $\mathbb Z+\nu$. Define

$$
 \alpha=N-\delta-z/k,\qquad
 \chi_y=w/(2k^2)-\delta,\qquad
 q=U_\alpha v=\sqrt{t_y}\,
 e^{iNy+i\chi(y)+i\alpha(t-y)} v(t).
$$

Here $\chi$ is a real periodic primitive. On removing the phase, $T_z+w/(2k)$ acts as $-k(D_y+\alpha t_y)$. Changing density by the unitary real factor $\sqrt{t_y}$ in the coordinate change and multiplying (6) by $\kappa$ gives exactly

$$
 \left[(D_t+\alpha)^2+V-\kappa(N-\delta-\alpha)+R_N(\alpha)\right]v=0,
 \qquad R_N(\alpha)=-\kappa U_{\bar\alpha}^*(G_d-D_\xi)U_\alpha .
 \tag{7}
$$

In the remainder the outputs of $U$ are read in $\xi$ and the adjoint uses $d\xi$ against $dt$. Indeed the inverse in the $dy$ pairing is the adjoint with conjugate parameter, and the flux density accounts for the measure change. For the differential part, with $s=t_y$, conjugating $m^2 D_y w^{-1} D_y$ gives $-s^{1/2}\partial_t(s^{-1}\partial_t(s^{1/2}\cdot))=D_t^2+r_{tt}/r$. The shift by $\alpha$ follows by conjugating each derivative with $e^{i\alpha t}$. These operations are invertible for complex $\alpha$ on a period. The pencil is holomorphic in $\alpha$ with adjoint symmetry on the real axis.

We give the estimates for $N\to+\infty$ and bounded complex $\alpha$. With $\Pi$ the projection to $|j|\le\epsilon N$ on the $t$ lattice and $\epsilon>0$ small enough,

$$
 \begin{aligned}
 \|R_N v\|_2&\le C(N\|v\|_2+\|D_t v\|_2),\\
 \|R_N\Pi\|_{2\to2}+\|\Pi R_N\|_{2\to2}&\le C e^{-c_1 N}.
 \end{aligned}
 \tag{8}
$$

The constant $c_1$ may decrease from line to line. The first line follows from the chain rule. For the second, write $Y=y(\xi)$, $S=t(Y)$ and consider the Fourier coefficient from $j$ to $l$ of $U_\alpha$. Its phase with large parameters is $NY+jS-l\xi$. For $l\le\epsilon N$, $|j|\le\epsilon N$, the real derivative is at least $c_2(N+|l|)$, since $Y'>0$. This bound on the real part of the derivative persists in a narrow common strip. Moving the contour up by a fixed small distance gives a bound $Ce^{-c_1(N+|l|)}$ as the integrand is periodic. For $l>\epsilon N$ the multiplier $G_d(l)-l$ is zero in deep water and bounded by $2l e^{-2dl}$ in finite depth. Summation, followed by adjoint symmetry, proves (8). No sign approximation has been made to the operator on large negative spatial modes.

The bounds hold for fixed orders of $\alpha$ derivatives by Cauchy's estimate. They also hold for local Lipschitz differences in $N$ per unit change, taking the low cutoff fixed on the neighborhood, with exponents decreased as necessary. In fact, label $l=N+\nu+n$, $n\in\mathbb Z$, or shift by any fixed integer. Removing the output twist conjugates the $N$ derivative of the phase to multiplication by $i(Y-\xi)$, a periodic analytic function. The symbol difference has bounded one-sided derivatives and exponentially small derivatives at large positive $l$ for fixed finite $d$ (uniform for $d$ bounded below). The same contour estimate applies. Thus this argument needs no differentiability of $|l|$ at zero. It works when a band crosses the co-periodic fiber in deep water.

## 4. Reduction and exhaustion of the tail

Write $D_j^0=(j+\alpha)^2-\kappa(N-\delta-\alpha)$. Suppose a set $J$ of at most two indices of size $O(\sqrt N)$ is retained and that, off this set, $|D_j^0|\ge c_3\sqrt N$ and $|D_j^0|\ge c_3 j^2$ for $|j|\ge C_3\sqrt N$. We include $J=\varnothing$. Let $Q$ project off $J$ and let $D^0$ denote the diagonal. The complementary block is invertible with inverse norm $O(N^{-1/2})$. Indeed $VQ(D^0)^{-1}Q$ has this bound, interpreting the inverse on the complement. For $R_N$ use (8) on low indices and
$\sup_{|j|>\epsilon N}(N+|j|)/|D_j^0|=O(1/N)$
on the rest. This gives a convergent Neumann series into the domain $H^2$ (the diagonal inverse is the leftmost factor). Consequently the Schur matrix on $J$ is well defined. In it the complementary correction is $O(N^{-1/2})$, since both couplings to $J$ are bounded.

Two more precise facts will be useful.

* Deleting $R_N$ changes the Schur matrix by $O(e^{-c_1 N})$. To see the indirect effect through the inverse, apply the complementary inverse **without** $R_N$ to $QV e_j$ for $j\in J$. This vector after inversion has norm $O(N^{-1/2})$ in the Fourier weight $e^{c_4|l-j|}$, since $V$ is bounded by convolution in that weight for small $c_4>0$ and the diagonal inverse estimate is unchanged. Its tail beyond $\epsilon N$ is exponentially small even with one derivative. Apply (8) to this vector and use the resolvent identity. All other changes touch $J$ directly.
* In the matrix without $R_N$ the off-diagonal entry between $j,j'$ is $O(e^{-c_4|j-j'|})$ by the same weighted bound, including the direct coefficient of $V$.

These estimates hold on any fixed complex neighborhood with the stated diagonal separation. They apply to $\alpha$ derivatives on smaller neighborhoods. For changes in $N$ in the same separated chart they also hold as Lipschitz bounds, by differencing the two inverses, using (8) and the same weighted estimate. More explicitly, the difference of two complementary inverses is the product of the inverses with the intervening operator difference up to sign. The latter, per unit change, is bounded after right composition with the diagonal inverse by the argument above. For the Hill inverse alone the difference costs two inverse factors and a scalar $\kappa$. In particular its contribution to each diagonal correction has $N$ derivative $O(N^{-1})$.

We next verify that no other large nonreal frequencies are missed. For $\operatorname{Re} z$ large take $\nu=0$ and $N\in\mu+\mathbb Z$ nearest to $\delta+\operatorname{Re} z/k$. Then $|\operatorname{Re}\alpha|\le1/2$, $|\operatorname{Im}\alpha|\le C$. Retain the indices for which

$$
 \left||j+\operatorname{Re}\alpha|-\sqrt{\kappa(N-\delta)}\right|<1/10 .
$$

Off these indices the diagonal separation holds on a fixed small neighborhood of the entire segment from $\operatorname{Re}\alpha$ to $\alpha$. Indeed the real part of $D_j^0$ differs from $(j+\operatorname{Re}\alpha)^2-\kappa(N-\delta)$ by a bounded amount on the vertical segment, and the real coordinate can move by a further $1/40$. If none are retained the pencil is invertible. With only one retained index the scalar Schur entry has imaginary part

$$
 [2(j+\operatorname{Re}\alpha)+\kappa+O(N^{-1/2})]\operatorname{Im}\alpha .
$$

This follows by integrating the derivative of the correction from the real axis, where the entry is real. Its zero must be real in $\alpha$.

If two are retained, denote them by $j_+>j_-$, set $p=j_+-j_-$ and shift $N,\alpha$ both by $(j_++j_-)/2$, shifting the indices by its negative. This leaves $U_\alpha v$ unchanged under the corresponding reindexing. Now $\nu=P\bmod 1$, the indices are $\pm P$, $N\asymp p^2$, $|\operatorname{Re}\alpha|\le1/10$, and $P-\sqrt{\kappa(N-\delta)}$ is bounded in modulus by $1/10+O(1/p)$. Set

$$
 X=\kappa(N-\delta)-P^2-V_0 .
$$

The matrix has diagonal entries
$-X+\kappa\alpha+\alpha^2\pm p\alpha+O(1/p)$
and off-diagonals $O(e^{-c_4p})$. For a nonreal root take the imaginary part of the scalar product with a normalized kernel vector $v_J$ and divide by $\operatorname{Im}\alpha$. By adjoint symmetry the correction to the diagonal polynomial plus the constant Hermitian direct potential contributes $O(1/p)$, again by the derivative bound along the segment. Thus

$$
 p(|v_+|^2-|v_-|^2)+\kappa+2\operatorname{Re}\alpha=O(1/p).
$$

Both entries of the vector are bounded away from zero. Each diagonal is therefore $O(e^{-c_4 p})$ by its row equation. Subtracting and adding the two diagonals gives $|\alpha|=O(p^{-2})$, $|X|=O(1/p)$. This reduces every unstable point in the upper tail to the charts below.

## 5. Exact opening and dimensions of a band

Fix $p$ large and take $|X|\le1$ with

$$
 N=\delta+(P^2+V_0+X)/\kappa,\qquad
 \mu=N-P\bmod 1,\qquad z=k(N-\delta-\alpha).
 \tag{9}
$$

The complementary separation for $J=\{P,-P\}$ holds for $|\alpha|\le1/4$ by the unit lattice spacing. Write the **exact** Schur matrix of (7) as

$$
 \mathcal S=
 \begin{pmatrix}b_0+\ell & d_+\\ d_-&b_0-\ell\end{pmatrix},
 \quad
 b_0=-X+\kappa\alpha+\alpha^2+h_0,\qquad
 \ell=p\alpha+h_1 .
 \tag{10}
$$

For real $\alpha$, $b_0,\ell$ are real and $d_-=\overline{d_+}$. Use a superscript $H$ for the same construction deleting $R_N$. Uniformly on $|\alpha|\le 1/6$ we have, also for one $\alpha$ derivative when applicable,

$$
 \begin{aligned}
 h_i&=O(1/p), &\operatorname{Lip}_X h_i&=O(1/p^2),\\
 |d_\pm|+\operatorname{Lip}_X d_\pm&\le C e^{-c_4p},&
 \|\mathcal S-\mathcal S^H\|+\operatorname{Lip}_X(\mathcal S-\mathcal S^H)&\le C e^{-c_1' p^2}.
 \end{aligned}
 \tag{11}
$$

All follow from §4. Conjugating the real Hill problem at $\alpha=0$ interchanges the retained modes and commutes with the complement projection, so $h_1^H(X,0)=0$. In particular $h_1(X,0)=O(e^{-c_1' p^2})$. This last estimate need not hold at nonzero $\alpha$.

There is a unique real pair $(X_c,\alpha_c)$ with $|X_c|\le1$, $|\alpha_c|\le1/8$ and $b_0=\ell=0$. Indeed for fixed $X$ the second equation is strictly increasing in $\alpha$ with slope $p+O(1/p)$ and root $O(e^{-c_1'p^2}/p)$, of Lipschitz constant $O(p^{-3})$ in $X$. Substitution into the first gives a strictly decreasing function with endpoint signs opposite. We get $X_c=O(1/p)$. Define the exact number

$$
 D_p=|d_+(X_c,\alpha_c)| .
 \qquad\boxed{\text{The band opens if and only if } D_p>0.}
 \tag{12}
$$

For the proof put $F=\det\mathcal S$. At each real $X$, on $|\alpha|=1/8$ we have $F=-p^2\alpha^2+O(1)$, so there are exactly two zeros inside counted with multiplicity by Rouché's theorem. They are conjugates when nonreal. At both real ends $F<0$. Hence the roots are nonreal precisely when $F<0$ throughout the real segment. At a fixed real $\alpha$, this inequality means that the Hermitian matrix is indefinite. Both ordered eigenvalues decrease strictly with $X$ by (10)–(11) and the variational principle, so their opposite-sign set is an interval. Intersect over $\alpha$ to obtain an interval in $X$, open in the chart by compactness and continuity. This proof also works at the deep-water kink.

For quantitative bounds write $u_0=X-X_c$, $v_0=\alpha-\alpha_c$, $D=D_p$, and $\epsilon_p=Ce^{-c_4p}$. At $v_0=0$ only the second coordinate is fixed at its center value. From (11) and $\ell(X_c,\alpha_c)=0$ we have $|\ell(X,\alpha_c)|\le (C/p^2)|u_0|$. Thus negativity at this test point requires

$$
 (1-C/p^2)|u_0|\le |b_0|
 <\sqrt{\ell^2+|d_+|^2}\le D+(C/p^2+\epsilon_p)|u_0| .
$$

Moving both small multiples of $|u_0|$ to the left excludes any opening when $D=0$ and otherwise gives $|u_0|<(1+C'/p^2)D$. Conversely, for real $v_0$ and $|u_0|\le 2D$,

$$
 \begin{aligned}
 |b_0|&\le (1+C/p^2)|u_0|+C|v_0|,\\
 \ell^2&\ge (p-C/p)^2 v_0^2-C|v_0 u_0|/p,\\
 |d_+|^2&\ge D^2-2D\epsilon_p(|u_0|+|v_0|).
 \end{aligned}
$$

For the middle inequality expand around $\ell(X,\alpha_c)$ using the real derivative. In $F=b_0^2-\ell^2-|d_+|^2$, the mixed terms are bounded by $CD|v_0|$ and can be absorbed by part of the negative quadratic, leaving
$F\le u_0^2-D^2+C D^2/p^2$.
Thus $|u_0|<(1-C''/p^2)D$ implies strict negativity for $D>0$. In particular the interval is interior, each endpoint is a double real zero in $\alpha$ by continuity and the count, and (9) projects it injectively to the circle.

For growth, any root inside the disk for $|u_0|\le2D$ satisfies $p|v_0|\le CD$. Indeed $|\ell|\le |b_0|+|d_+d_-|^{1/2}$ there by the determinant, while $|\ell-pv_0|\le C(|v_0|/p+|u_0|/p^2)$ by (11). For $D>0$ set $s_0=u_0/D$ and $y_0=pv_0/D$. Substitution and division by $D^2$ give

$$
 (y_0+\kappa s_0/p)^2=s_0^2-1+O(p^{-2}).
$$

Indeed $b_0/D=-s_0+\kappa y_0/p+O(p^{-2})$, $\ell/D=y_0+O(p^{-2})$, and $d_\pm$ differ from their center values by at most $C\epsilon_p D$. Therefore $|\operatorname{Im} y_0|\le1+C/p^2$ throughout the interval and $|\operatorname{Im} y_0|\ge1-C/p^2$ at its center. This proves

$$
 \kappa L_p=2D_p(1+O(p^{-2})),\qquad
 (p/k)M_p=D_p(1+O(p^{-2})).
 \tag{13}
$$

Here and in the interval estimates no lower bound on a nonzero $D_p$ was used.

Finally the sum of the two roots depends on $X$ with Lipschitz constant $O(p^{-2})$. On $|\alpha|=1/8$ the difference $F+p^2\alpha^2$ is bounded with bounded $X$ Lipschitz constant by (11). The argument-principle integral for the sum, subtracting the one for $-p^2\alpha^2$ and integrating by parts, is

$$
 -\frac{1}{2\pi i}\oint \log\left(\frac{F}{-p^2\alpha^2}\right)\,d\alpha
$$

with the branch near zero for the logarithm of a number near one. This yields the claimed bound. In the unstable interval half that sum is the real part of either $\alpha$, and (9) proves strict increase of $\operatorname{Im}\lambda$. With opposite real parts the branches form one simple loop including the two ends. Different large $p$ cannot meet at a fixed wave because their temporal frequency centers are separated by order $p$.

## 6. Comparison with a real Hill gap and evaluation of the center

At $\alpha=0$ let $x_p^H$ be the unique zero in $[-1,1]$ of $b_0^H(X,0)=-X+h_0^H(X,0)$. By (11) and the estimate of $\alpha_c$,

$$
 |X_c-x_p^H|+|\alpha_c|\le C e^{-c_1'p^2},\qquad
 \big|D_p-|d_+^H(x_p^H,0)|\big|\le C e^{-c_1'p^2}.
 \tag{14}
$$

The two Hill energies $P^2+V_0+X$ are exactly the zeros of $b_0^H(X,0)\pm|d_+^H(X,0)|$, one for each sign, with coincidence allowed. This follows by the Schur complement, the equality of its diagonals and (11), which makes both functions strictly decreasing with opposite endpoint signs. The full-space complement has no kernel in this window. When both zeros coincide the kernel has dimension two. Since the correction to $-X$ has Lipschitz constant $O(p^{-2})$, the distance of each zero from $x_p^H$ is $|d_+^H(x_p^H,0)|(1+O(p^{-2}))$. This proves (2) by (11), (13) and (14). Equations (9), (13)–(14) and the root bound give the first two lines of (3).

For the last line set $W=V-V_0$ and denote its Fourier coefficients by $W_l$. Expand the Hill complementary inverse at $X=0$ on the complement of $\pm P$. At the $P$ entry the correction is

$$
 h_0^H(0,0)=
 \sum_{l\ne0,p}\frac{|W_l|^2}{l(p-l)}
 +\sum_{l,j\ne0,p}
 \frac{W_l W_{j-l} W_{-j}}{l(p-l)j(p-j)}
 +O(p^{-3}).
 \tag{15}
$$

Indeed the intermediate indices are $P-l,P-j$, and every additional complementary free inverse costs $O(1/p)$. In each sum indices of modulus at least $p/2$ contribute exponentially little by Fourier decay. In the first sum pairing opposite $l$ gives the factor $2/(p^2-l^2)$ for $l>0$. Thus the sum equals $\langle W^2\rangle_t/p^2+O(p^{-4})$. In the second replace the denominator factors by $pl,pj$ at total cost $O(p^{-3})$, and extend the resulting coefficient sum to all nonzero $l,j$. The coefficient vanishes. In fact with $(a_1,a_2,a_3)=(l,j-l,-j)$ their sum is zero, zero factors disappear since $W_0=0$, and the cyclic sum of $-1/(a_1 a_3)$ vanishes. Absolute convergence allows this reordering. Finally $x_p^H=h_0^H(x_p^H,0)$ and the Lipschitz bound in (11) prove the expansion. This completes the theorem.

## 7. Which perturbation periods can see the tail?

**At a fixed wave.** Physical co-periodic (including superharmonic) perturbations have $\mu=0$. Perturbations periodic on a domain of $q$ carrier periods use the $q$ fibers $\mu=j/q\bmod 1$. The circle description also allows irrational exponents. For every regular wave, the set of exponents carrying infinitely many growing eigenvalues has Hausdorff dimension zero. Indeed both tails are covered for each $p$ by at most two intervals of length $Ce^{-\sigma p}$, summable to any positive power. More precisely the limsup has zero Hausdorff measure for each gauge $|\log r|^{-1-\epsilon}$ at small $r$, $\epsilon>0$. Compact resolvent and the strip estimate exclude accumulation at bounded frequency.

If $\gamma=1/(4\kappa)$ is rational and $V$ is nonconstant, **every fixed fiber** has only finitely many growing eigenvalues. In (3), the terms
$\gamma p^2-p/2+\delta+V_0/\kappa$
have only finitely many residues modulo one. A fixed exponent outside those residues is eventually excluded. Even on a matching residue, the strictly positive correction $\langle (V-V_0)^2\rangle_t/(\kappa p^2)+O(p^{-3})$ dominates the exponentially small width. The argument applies also to the negative of the exponent. This criterion involves the wave itself. Rationality of the perturbation period alone gives no such conclusion by this argument.

**Along the branch.** On any compact regular parameter arc on which $\gamma(s)$ is continuously differentiable with $|\gamma'|$ bounded below by a positive constant, and $\delta,\kappa,V$ are $C^1$ (for $V$, in the sup norm), fix any one $\mu$. The part of the arc where this fiber carries a growing order-$p$ mode is covered by $O(p^2)$ intervals of lengths

$$
 O\!\left(p^{-2} e^{-\sigma p}\right).
 \tag{16}
$$

Indeed $x_p^H(s)$ has bounded derivative. At $\alpha=0$ the complementary Hill matrix at fixed $X$ has diagonal free part $j^2-P^2-X$ plus the potential $V-V_0$. Differentiation of the inverse and the two coupling factors bounds the derivative of $h_0^H$ at fixed $X$ by $O(p^{-1})$, and the implicit derivative denominator is $1+O(p^{-2})$ in magnitude. Thus the lifted center in (3) has derivative $p^2\gamma'(s)+O(1)$, with fixed sign and magnitude comparable to $p^2$. Pull back the two exponentially small neighborhoods for $\pm\mu$ at each integer translate. This proves (16). In particular, off a single set of parameter values of Hausdorff dimension zero all finite period multiples simultaneously have only finitely many growing eigenvalues each. Countable unions over periods and regular subarcs suffice. The statement also holds on real analytic arcs with nonconstant $\gamma$ by adding the isolated critical points. No use is made of monotonicity of physical steepness.

To illustrate the last hypothesis, on a primary analytic continuation from small waves normalize $g=1$ by time scaling and take zero mean elevation and no imposed current. With $C=\tanh h$ ($C=1$ at infinite depth), $c_f=\sqrt C$, and first cosine coefficient $e$ of the physical elevation, the expansion in [PC-13674, §12, (28)](https://github.com/bochencs/pc13674-stokes-wave-3d-spectrum-certified-instabilities/blob/dbe18d24e8d14bff1cee8096bb387fb390e4e863/PROOF.md) gives

$$
 c_f\sqrt\kappa=1+\frac{-9+21C^2-3C^4-C^6}{16 C^4}e^2+O(e^3).
$$

For the normalization check, $\sqrt\kappa=\sqrt k\,\langle\sqrt b\,a^{-3/2}\rangle_x$ is the quantity called $A$ there. The first coefficients of $a/c_f$ and $b$ are $-\cos x/C$ and $-C\cos x$. Their second coefficients have means $c_2/c_f-1/2$ and $1/2$, where the speed coefficient is $c_2/c_f=(9-10C^2+9C^4)/(16C^4)$ in that calculation. Expanding the two averages gives $3/8-c_2/c_f+11/(16C^2)-C^2/16$ as stated. This input shows nonconstancy at infinite depth and at all finite depths except possibly the single zero of the displayed numerator in $0<C<1$ (strict increase there). Nonconstancy propagates on overlapping real analytic continuations by the identity theorem. Neither the main theorem nor (16) at points of nonzero derivative needs this small-wave input.

**Removing the depth exception for fixed-period finiteness.** Suppose the waves are followed from the flat end through regular overlapping real analytic arcs, with $\kappa,\delta,V$ real analytic in the local parameter ($V$ valued in continuous functions). On each compact regular subarc the conclusion about all finite period multiples outside a dimension-zero set holds at **every** fixed depth. The exceptional set may depend on depth. It suffices to treat the possibility that $\gamma$ is constant along such a continuation. By the expansion just given this is possible only at a finite depth. In that case the next center term $\beta=\delta+V_0/\kappa$ is nonconstant. Indeed by (1), changing $dy$ to $r^2 dt$ and integrating the logarithmic derivative,

$$
 \beta=\frac{\kappa}{4}
 +\frac1\kappa\left\langle (r_t/r)^2\right\rangle_t
 -\frac{\kappa}{4}\left\langle (r^{-2}-1)^2\right\rangle_t .
 \tag{17}
$$

In the flat limit $\kappa_f=1/C$, and the first-order data above give
$r^{-2}=\sqrt w/m=1+e f\cos t+O(e^2)$ with $f=(C^{-1}-C)/2$. Here the coordinate origins are aligned and the expansion holds with one spatial derivative, since the regular small waves have the smooth Stokes expansion. In particular

$$
 \beta-\kappa/4=\frac{e^2 f^2}{8}\left(\kappa_f^{-1}-\kappa_f\right)+O(e^3).
$$

The coefficient is nonzero for every $0<C<1$. If $\kappa$ is constant, on compact subarcs away from isolated critical points of $\beta$ the lifted center has derivative $\beta'+O(1/p)$ by the same inverse estimate as in (16). Its range has bounded length independently of $p$. This time $O(1)$ intervals of length $O(e^{-\sigma p})$ suffice for a fixed exponent, again summable to any positive power. The same countable union argument proves the assertion. For charts with singular reparametrizations the exceptional set statement refers to the local analytic parameter, or to arclength by local Lipschitz continuity. This argument does not assume a uniform strip at the limiting wave.

**Flat check.** With $a=k=c$, $b=w=g$ one gets $\kappa=g/c^2$, $\delta=\kappa/2$, $V=-\kappa^2/4$. The comparison center has $N=P^2/\kappa+\kappa/4$, $z/k=N-\kappa/2$. Both modes $l=N\pm P$ satisfy $(z-cl)^2=g l$ for large $p$. The actual finite-depth right side is $g l\tanh(dl)$, giving the exponentially small diagonal change at the carrier scale. For either depth the exact matrix is diagonal, hence $D_p=0$, consistent with neutral flat dispersion.

**Scope.** These results use the temporal Euler pencil throughout. No count of negative directions of a steady profile equation is interpreted as a count of growing modes. The proof gives neither a nonvanishing theorem for all the exact couplings nor a continuation of the low-frequency Benjamin–Feir, period-doubling or reconnection events up to stagnation.
