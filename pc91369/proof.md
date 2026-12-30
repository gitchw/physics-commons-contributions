# Four tangent reversals at every conjugate order on a triaxial ellipsoid

**Theorem (PC-91369).** Let $a>b>c>0$, with the induced metric on the ellipsoid of these semiaxes. Fix any nonumbilic source $p$. For each integer $n\ge 1$, the parametrized $n$th conjugate locus has exactly four cusps under the oriented-tangent convention of the question. They occur for the two senses of each principal direction at $p$.

We locate the $n$th zero between $nQ$ and $nP$, where $Q<P$ are two periods measured in a common auxiliary time. The two multiples can be many oscillations apart. We index zeros by turns of just one coordinate, then differentiate at fixed endpoints in that turn interval. A positive integral for the period difference supplies both signs needed for the proof.

## 1. Reduction to a sign

Measure the angle $\theta$ in an orthonormal frame at $p$. Write $t$ for arclength, and $J$ for the scalar normal Jacobi field from an angle variation, with $J(0)=0,\ J'(0)=1$. Positive curvature on the compact surface has a positive lower bound, so Sturm comparison gives infinitely many zeros. All are simple by uniqueness. The geodesic flow and Jacobi equation are smooth in the initial data. Each $t_n$ is smooth by the implicit function theorem, with the ordering locally preserved by simplicity and compactness of finite time intervals (and $J'(0)=1$).

The fixed-time angle variation is perpendicular to the velocity by unit speed and the common source. Indeed for $Z=\partial_\theta\gamma_\theta$ at fixed $t$, we have $\partial_t\langle Z,\dot\gamma\rangle=\frac12\partial_\theta|\dot\gamma|^2=0$ and $Z(0)=0$. Its component in the parallel unit normal within the surface is $J$, by the Jacobi equation and the initial conditions. Consequently

$$
 C_n'(\theta)=t_n'(\theta)\,\dot\gamma_\theta(t_n(\theta)).
$$

The last factor is a smooth unit vector, so it suffices to count sign changes of $t_n'$. In particular we need no nondegeneracy assumption at its zeros.

## 2. Smooth lifted coordinates

The coordinates and separation below are classical. See [Itoh and Kiyohara, §1, equation (1.1)](https://arxiv.org/pdf/1901.06123v1) for the metric in arbitrary dimension.

Put $A=a^2,\ B=b^2,\ C=c^2$, and index the Cartesian components of $X$ by $\alpha\in\{A,B,C\}$. Use confocal coordinates $x\in[B,A]$, $y\in[C,B]$. We give details at the coordinate planes so the argument includes sources there. The coordinate identities are

$$
 \sum_\alpha\frac{X_\alpha^2}{\alpha-z}-1
 =\frac{z(x-z)(y-z)}{(A-z)(B-z)(C-z)},\qquad
 X_\alpha^2=
 \frac{\alpha(\alpha-x)(\alpha-y)}
 {\prod_{\beta\ne\alpha}(\alpha-\beta)}.
$$

For nonzero components, the left side has a zero at $0$ and one between each pair of consecutive poles by monotonicity. The formulas follow by factoring and comparing residues, and extend by continuity to zero components. Conversely the second formula gives the first by partial fractions.

Set

$$
 w(z)=\frac{\sqrt z}{\sqrt{|(z-A)(z-B)(z-C)|}},\qquad
 |du|=\tfrac12 w(x)|dx|,\qquad |dv|=\tfrac12 w(y)|dy|.
$$

On the real lines of $u,v$ let $x=f(u)$ and $y=g(v)$ run repeatedly between their respective extrema by even reflection. The endpoint singularities of $w$ are inverse square roots times analytic positive factors. Thus the inverse functions extend smoothly with nondegenerate extrema (use the square root of the distance to the endpoint as local variable). Choose signs in the Cartesian formulas by continuing each vanishing square root as a signed smooth factor. For example $X_B$ is a constant times the product of signed roots of $x-B$ and $B-y$. This gives a smooth map to the ellipsoid for any initial sheet, including at simultaneous extrema.

Off the coordinate planes, differentiating the formulas gives

$$
 |dX|^2=(x-y)\left(\tfrac14 w(x)^2 dx^2+\tfrac14 w(y)^2 dy^2\right)
       =(f(u)-g(v))(du^2+dv^2).
$$

Indeed $\partial_x X_\alpha=X_\alpha/(2(x-\alpha))$, and likewise for $y$. The mixed term vanishes by subtracting the two root identities, and the squared norms follow by differentiating the rational identity in $z$ at each root. The lifted metric identity extends by continuity, hence the map is a local diffeomorphism wherever $x>y$.

For $L=\operatorname{diag}(1/A,1/B,1/C)$ one has
$L\partial_x X=x^{-1}\partial_x X+(2x)^{-1}LX$, and likewise for $y$. Since $LX$ is normal, the two coordinate lines are principal, with curvatures up to common sign $1/(x|LX|)$ and $1/(y|LX|)$. This extends at regular lifts by continuity, and the curvatures coincide when $x=y=B$ by taking a limit. Thus the given source admits a regular lift $(u_0,v_0)$, with $x_0=f(u_0)>y_0=g(v_0)$. Fix that lift.

## 3. Separation and the two periods

Use the normalized coordinate vectors at the source for the angle frame. Write $U=(x-y)\dot u,\ V=(x-y)\dot v$ and introduce $s$ by $dt/ds=x-y,\ t(0)=0$. The unit-speed Hamiltonian equation for $(U^2+V^2)/(2(f-g))=1/2$ gives

$$
 u_s=U,\quad U_s=f'(u)/2,\qquad
 v_s=V,\quad V_s=-g'(v)/2 .
$$

In particular

$$
 U^2=f(u)-k,\qquad V^2=k-g(v),\qquad
 k=y_0\cos^2\theta+x_0\sin^2\theta .
$$

For now work in any open quadrant with $k\ne B$. Then $y_0<k<x_0$, $dk/d\theta\ne 0$, and both initial momenta are nonzero. The lifted dynamics never reach a branch point because $x-y\ge |k-B|>0$. They exist for all $s$ and project to the physical geodesic by uniqueness. We can use $k$ locally as launch parameter, keeping the quadrant fixed.

Exactly one lifted coordinate oscillates, and the other moves strictly monotonically on its real line. A **turn** means a zero of $U$ or $V$. Passing an extremum of $f$ or $g$ with nonzero momentum keeps the lifted coordinate moving in the same direction. Define the times

$$
 P(k)=\int_{\max(B,k)}^A\frac{w(z)}{\sqrt{z-k}}\,dz,\qquad
 Q(k)=\int_C^{\min(B,k)}\frac{w(z)}{\sqrt{k-z}}\,dz .
$$

Each counts a trip through the range of its scalar variable ($x$ or $y$) and back, hence the factor $1/2$ in the coordinate differential has canceled. The following properties explain why these times can be used with fixed endpoints.

* If $k>B$, $u$ oscillates between the two solutions of $f(u)=k$ surrounding a maximum of $f$. Successive turns are separated by $P$. After time $P$ the lifted position is reflected across that maximum and the momentum negated. The $v$ motion advances in time $Q$ by one spatial period of $g$ in its direction of travel.
* If $k<B$, $v$ oscillates between the two solutions of $g(v)=k$ surrounding a minimum of $g$. Successive turns are separated by $Q$. After $Q$ the position is reflected across that minimum and the momentum negated. The $u$ motion advances in time $P$ by one spatial period of $f$ in its direction of travel.

For the oscillation these assertions follow by starting at a turn, using the reflection symmetry of the equation and uniqueness, then shifting the initial time. For the monotone motion the integral over a spatial period is independent of the starting phase by periodicity. In particular, for any integer $m\ge0$,

$$
 u_m^*=u(mP),\qquad v_m^*=v(mQ)
$$

are **independent of $k$ locally**. Each is obtained by a fixed reflection iterated $m$ times or a fixed spatial translation iterated $m$ times. These are generally taken at different times.

## 4. A positive integral for the period difference

Let $D=P-Q$. We have

$$
 D(k)=\int_0^\infty \rho_k(r)\,dr,\qquad
 \rho_k(r)=\frac{\sqrt r}{\sqrt{(r+A)(r+B)(r+C)(r+k)}} .
$$

To see this, integrate

$$
 \frac{\sqrt z}{\sqrt{z-A}\sqrt{z-B}\sqrt{z-C}\sqrt{z-k}}
$$

in the upper half-plane with each root positive to the right of its branch point. Close the contour above, traversing the real axis left to right. The large semicircle contributes $O(R^{-1/2})$ and indentations at finite branch points vanish. The imaginary parts of the boundary integrals come from these intervals only.

| interval | imaginary contribution |
| --- | --- |
| $(-\infty,0)$ | $\int_0^\infty\rho_k(r)\,dr$ |
| $(C,\min(B,k))$ | $+Q$ |
| $(\max(B,k),A)$ | $-P$ |

Indeed a negative real radicand approached from above contributes a factor $i$ to its root. Cauchy's theorem gives the identity. In particular $P>Q$. Write

$$
 M_j=\int_0^\infty\frac{\rho_k(r)}{(r+k)^j}\,dr
 \quad (j=0,1,2).
$$

The integrands and needed derivatives are dominated locally in $k>0$ by integrable functions (orders $r^{1/2}$ at zero and at most $r^{-3/2}$ at infinity). Thus

$$
 M_0=D,\quad D'=-\tfrac12 M_1,\quad D''=\tfrac34 M_2,\qquad
 0<k M_1<D,\qquad 0<k M_2<M_1 .
$$

The strict inequalities follow from $r+k>k$ almost everywhere.

## 5. Exactly one positive zero after each successive turn

Turn interlacing is known in this setting. Compare [Itoh and Kiyohara, Corollary 5.2](https://arxiv.org/pdf/0904.4743v1) and [the proof of their Theorem 5.5](https://arxiv.org/pdf/1901.06123v1). We derive it here in a form that also gives the endpoint derivatives used in Section 6.

Let $H=P$ for $k>B$ and $H=Q$ for $k<B$, and let $\tau\in(0,H)$ be the first forward turn. The open interval

$$
 I_m=(\tau+(m-1)H,\ \tau+mH)
$$

contains $mH$. For any nonnegative $s\in I_m$, exactly $m$ turns have occurred since the launch. Let $\epsilon_u,\epsilon_v$ be the signs of $U,V$ on $I_m$, fixed for the branch considered. For lifted endpoint variables $(u,v)$ define

$$
 F_m(k,u,v)=mD(k)
 +\int_{u_m^*}^u \frac{\epsilon_u\,d\xi}{\sqrt{f(\xi)-k}}
 -\int_{v_m^*}^v \frac{\epsilon_v\,d\eta}{\sqrt{k-g(\eta)}} .
$$

At an actual endpoint with $s\in I_m$ the two integrals equal $s-mP$ and $s-mQ$ respectively. For the oscillator this uses the fact that the reference time and $s$ lie in the same turn interval. For the monotone coordinate no interval restriction is needed, even across many spatial periods. Hence $F_m=0$. The integrals are smooth locally in $k,u,v$ at each such endpoint, since the intervening segments avoid all momentum zeros. The same branch applies to nearby rays by continuous dependence and simple turns.

Subscripts $k$ below denote partial derivatives **at fixed lifted endpoints**. For brevity write $F=F_m$. Along the ray

$$
 (F_u,F_v)=(1/U,-1/V).
$$

This nonzero covector has kernel the velocity line. Differentiating $F=0$ for a variation of $k$ at fixed physical $t$ shows that $F_k=0$ exactly when the variation lies along that line. The fixed-time variation is perpendicular to the velocity, so this is equivalent to its vanishing, hence to $J(t)=0$.

Write $x(s)=f(u(s))$, $y(s)=g(v(s))$. Differentiation before changing back to the time variable gives, with oriented limits,

$$
 F_k=-\frac{m}{2} M_1
 +\frac12\int_{mP}^s\frac{d\sigma}{x(\sigma)-k}
 +\frac12\int_{mQ}^s\frac{d\sigma}{k-y(\sigma)} . \tag{1}
$$

For example the derivative of the first endpoint integrand is $\epsilon_u/(2(f-k)^{3/2})$, and $du=U\,d\sigma$. There are no moving reference terms in the endpoint integrals by Section 3. For fixed $k$ the right side is strictly increasing in $s$ on $I_m$. At the left and right ends it tends respectively to $-\infty$ and $+\infty$. Indeed the oscillating momentum has a simple zero at a turn by the equations of motion, so its reciprocal square has a divergent integral. The other momentum stays bounded away from zero.

A turn cannot itself be a conjugate time on the branches under consideration. If $U=0$, differentiate $U^2=f(u)-k$ at fixed physical $t$ to get $f'(u)\,\partial_k u=1$. If $V=0$, the same argument gives $g'(v)\,\partial_k v=1$. In each case the variation is nonzero. In $I_0$ the unique zero is at $s=0$. Therefore the unique zero in $I_n$ for $n\ge 1$ is precisely the $n$th positive one. Denote its auxiliary time by $s_n$.

## 6. The bracket and the sign of the time derivative

We claim that

$$
 nQ<s_n<nP . \tag{2}
$$

If $s_n\le nQ$, both integrals in (1) are nonpositive and the first term is strictly negative. If $s_n\ge nP$, the first integral is nonnegative and the second, before its factor $1/2$, is at least $nD/k$, since $0<k-y<k$ there. This exceeds $nM_1$. Either case contradicts $F_k=0$. This argument evaluates (1) only at the zero itself. There is no assumption that both $nQ$ and $nP$ belong to $I_n$.

Define positive integrals for $j=1,2$ by

$$
 R_j=\int_{s_n}^{nP}\frac{d\sigma}{(x(\sigma)-k)^j},
 \qquad S_j=\int_{nQ}^{s_n}\frac{d\sigma}{(k-y(\sigma))^j}.
$$

Equation (1) gives $S_1=nM_1+R_1$. Differentiating the original **endpoint** expression twice and only then evaluating at $s_n$ yields

$$
 F_{kk}=\tfrac34(nM_2-R_2-S_2).
$$

In fact the second derivatives of the two signed integrands before subtraction are $3\epsilon_u/(4(f-k)^{5/2})$ and $3\epsilon_v/(4(k-g)^{5/2})$. The upper-coordinate integral runs backwards by (2). Since $y\ge C>0$,

$$
 S_2>S_1/k>nM_1/k>nM_2,
$$

so $F_{kk}<0$.

Finally write the lifted coordinates as functions of physical time and launch parameter, and differentiate $F_k(k,u(t_n(k),k),v(t_n(k),k))=0$. The fixed-$t$ variation of the endpoint vanishes there, so

$$
 0=F_{kk}+\left(\frac{d}{dt}F_k\right)\frac{dt_n}{dk},\qquad
 \frac{d}{dt}F_k
 =\frac{1}{2(x-y)}\left(\frac{1}{x-k}+\frac{1}{k-y}\right)
 =\frac{1}{2(x-k)(k-y)}>0 .
$$

In particular, evaluating $x,y$ at the conjugate point, we obtain

$$
 \frac{dt_n}{dk}=\frac32(x-k)(k-y)(R_2+S_2-nM_2)>0 . \tag{3}
$$

This is a branchwise derivative. Launches with equal $k$ in different quadrants need not have equal conjugate times.

## 7. Exceptional directions and the count

Away from the quadrant boundaries and $k=B$ we have proved

$$
 \operatorname{sgn} t_n'(\theta)
 =\operatorname{sgn}\big((x_0-y_0)\sin(2\theta)\big).
$$

In an open quadrant at most one angle has $k=B$. Even if the corresponding geodesic passes through an umbilic, $t_n$ is smooth by Section 1 in the original metric. The derivative has the same strict sign on the two punctured sides in this quadrant. A zero at that angle cannot reverse the oriented tangent.

At each quadrant boundary the signs on the two punctured sides are opposite. This remains true if $k=B$ at the boundary, including sources on the middle coordinate plane. Smoothness forces a zero there, and the strict signs make it isolated. Thus exactly four launch directions give reversals. Changing the initial orthonormal frame only rotates or reflects the angle circle. The argument counts parameters even when images coincide, and makes no assertion about the order of a cusp. $\square$
