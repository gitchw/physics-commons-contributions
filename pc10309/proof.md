# Which gradient distributions can a sharp Aviles–Giga recovery realize?

## 1. Problem, answer and extra information

Use exactly the free problem [PC-10309](https://openrsi.foundation/openrsi-physics/commons/p/PC-010309/). Let $\Omega\subset\mathbb R^2$ be bounded with $C^2$ boundary. Suppose $u\in W^{1,\infty}(\Omega)$, $p=\nabla u$ has unit length a.e. and **infinite total variation**, and some $H^2$ sequence converges to $u$ strongly in $W^{1,3}$ with bounded energies at parameters decreasing to zero. Write

$$
 e_\varepsilon(v)=\varepsilon |D^2v|^2+\varepsilon^{-1}(1-|\nabla v|^2)^2,\qquad
 F_\varepsilon(v)=\int_\Omega e_\varepsilon(v)\,dx,\qquad
 \lambda=\tfrac13|p^+-p^-|^3\mathcal H^1\!\llcorner S .
$$

The Hessian norm is Frobenius. We write $F_\varepsilon(v;U)$ for the integral restricted to $U$. At points of $S=J_p$ the two distinct approximate limits are taken on half-balls. Regard $\lambda$ as zero on the boundary. A sharp family means a **single family** of functions $v_\varepsilon\in C^\infty(\Omega)\cap H^2(\Omega)$, with free traces, tending to $u$ strongly in $W^{1,\ell}$ for **every** $1\le\ell<\infty$ and with $\limsup F_\varepsilon(v_\varepsilon)\le\lambda(\Omega)$. Equality follows below.

**Scalar answer and dependence.** Yes, subject to the BV density assertion of [Peng and Wu, Theorem 1](https://hexagonmath.org/pdf/2612.10003v1) (PW). That preprint already claims the scalar result. Section 8 checks how its density assertion applies and separates it from the new conclusions. Nothing in Sections 2–7 assumes PW, absence of diffuse entropy production, or BV of the given gradient. The realization statement in those sections takes one sharp family as input. Section 8 also supplies a non-BV application independent of PW.

**What can be prescribed?** Sample positions and gradients with weight $e_\varepsilon\,dx$, retaining also the bending tensor. More precisely lift each of

$$
 e_\varepsilon\,dx,\qquad
 2\varepsilon (D^2v_\varepsilon)^{\otimes 2}\,dx
 \tag{1}
$$

by $x\mapsto(x,\nabla v_\varepsilon(x))$ to $\overline\Omega\times(\mathbb R^2\cup\{\infty\})$ with one-point compactification. For a symmetric matrix $L$, $L^{\otimes 2}$ is the operator $M\mapsto(L:M)L$. Weak convergence uses continuous tests on this compact space.

Choose measurable unit normals $n$ from minus to plus, $t=n^\perp$, $N=n\otimes n$, $T=t\otimes t$. Tangential components agree by rescaling $\operatorname{curl}p=0$ at the jump. In the coordinates $(r,q)$ of the gradient $rn+qt$ write

$$
 p^\pm=\pm\sigma b n+c t,\qquad b=\sqrt{1-c^2}>0,\quad
 \sigma=\pm1,\quad j=8b^3/3,\qquad P=\{x\in S:c=0\}.
$$

Define two probability laws. For $-1<h<1$, $L_h$ has $q=h$ and $r=\sqrt{1-h^2}\,z$ with $z$ of density $\frac34(1-z^2)$ on $[-1,1]$. Let $K_h$ be its coordinate swap. Write $\bar L_h=(L_h+L_{-h})/2$, and similarly $\bar K_h$. At endpoints use continuous limits. For $a\in[0,1]$ put $d=\sqrt{1-a^2}$ and define the **pair** of subprobabilities

$$
 A_a=d^3\bar L_a,\qquad
 D_a=d a^2\bar K_d+\int_d^1\bar K_z\,dz .
 \tag{2}
$$

The masses sum to $d^3+da^2+1-d=1$. At $a=0$ the pair is $(L_0,0)$, at $a=1$ it is $(0,\int_0^1\bar K_z\,dz)$.

**Theorem.** For a sharp recovery every joint subsequential limit of (1) is, in the above frames,

$$
 \lambda(dx)(A_x+D_x)(dg),\qquad
 \lambda(dx)\big[N^{\otimes2} A_x(dg)+T^{\otimes2}D_x(dg)\big].
 \tag{3}
$$

Here $g=rn+qt$ and the subscript $x$ denotes a spatial conditional measure. Off $P$ the pair is $(L_c,0)$. On $P$ it is exactly of the form

$$
 (A_x,D_x)=\int_{[0,1]}(A_a,D_a)\,\pi_x(da)
 \tag{4}
$$

for a measurable probability kernel $\pi_x$, unique up to $\lambda$-null sets for this **joint** observation. There is no mass on the unit circle, outside it or at infinity. Necessity only requires strong $W^{1,3}$ convergence and sharp energy along a sequence.

Conversely, from any one sharp family, **every** such kernel can be realized by a sharp family for all sufficiently small $\varepsilon$, with both limits in (3). The scalar observation $A_x+D_x$ alone determines $\pi_x$ precisely modulo multiples of $da-\delta_1$ on $[0,1]$, subject to positivity. Thus a uniform distribution of $a$ and the single choice $a=1$ give the same gradient law but normal bending fractions $3\pi/16$ and $0$.

**Prior work.** The [fixed PC-10307 proof, Sections 2–6](https://github.com/gitchw/physics-commons-contributions/blob/e75a33ebf8935bccabe2829dbf976226a236baf8/pc10307/proof.md) gives the unweighted bending split, the non-antipodal law, and a local procedure for changing the split. We reuse its odd tests and taper, giving the details needed for the stronger topology and the gradient variable. [PC-10308](https://github.com/gitchw/physics-commons-contributions/blob/e77e6c5d853caa72e766f081ebeeec68346abefd/pc10308/proof.md) treats entropy bounds. [Ignat and Monteil, Appendix C, Lemma C.1](https://people.maths.bris.ac.uk/~pi19745/Articles/symmetry_Bloch_wall.pdf) compute equal cubic costs for cross-ties with $0<\alpha\le\pi/4$, in their energy normalization. We put $a=\sin\alpha$ and calculate directly on the entire interval $0\le a\le1$. [Ignat and Moser, Sections 1 and 6](https://arxiv.org/pdf/2508.13753) study transition costs via currents. Our additions are the exhaustion of the gradient-dependent measures by (2)–(4), the exact information lost on forgetting the bending tensor, and the simultaneous realization of these measures on the original jump set.

## 2. Calibration with the gradient retained

In fixed Cartesian coordinates put $g=\nabla v_\varepsilon$, $W(g)=1-|g|^2$, $B=W(g)/\sqrt\varepsilon$, $H=\sqrt\varepsilon D^2v_\varepsilon$. Pass to a weak limit of the lifted positive matrix measures $V\otimes V\,dx$ where $V=(H_{11},\sqrt2 H_{12},H_{22},B)$. The projected trace is the limiting energy measure $\mu$. A matrix measure here can be disintegrated by taking its density with respect to its trace and then disintegrating the trace.

We recall why the jump formula applies. For $m=p^\perp$ the divergence is zero. A smooth circle entropy on $m$ has angular derivative $k(\phi)e_\phi^\perp$, $e_\phi=(\cos\phi,\sin\phi)$, by testing a smooth vortex away from its center. Extend it near the circle as $\Phi(e_\phi)+(\rho-1)k(\phi)e_\phi$ and cut off away from that annulus. Its derivative on the circle is $kI$. The derivative contracted with the trace-free matrix $D(g^\perp)$ is bounded by $C|W||D^2v_\varepsilon|$, so the limiting production is a finite measure. This checks the hypothesis of [De Lellis and Otto, Definition 1 and Theorem 1](https://www.math.ias.edu/delellis/sites/math.ias.edu.delellis/files/JEMS.pdf). Their traces and vanishing mean oscillation off the rectifiable set identify $S$ up to length-null sets after discarding equal traces. In particular $S$ is countably rectifiable and the restriction of each production to $S$ is the normal flux difference times length. Only this restriction is needed. For fluxes on the gradient one rotates the input back. Any smooth flux with skew derivative on the circle is admissible in these coordinates, with a cutoff away from the circle if needed.

The doubled polynomial calibration of [Ambrosio, De Lellis and Mantegazza, Sections 3 and 6](https://sites.pitt.edu/~lewicka/3020/Am_Del_Mant.pdf), expressed in any fixed positive orthonormal frame, is

$$
 \Sigma=(2r(1-q^2-r^2/3),-2q(1-r^2-q^2/3)),\qquad
 \operatorname{div}\Sigma(g)=2B(H_{11}-H_{22}).
 \tag{5}
$$

Strong $L^3$ convergence passes this cubic flux to the limit. We need a gradient-weighted null identity. For smooth compactly supported $f$ set $Q(r,q)=\int_0^r f(z,q)\,dz$. In distributions

$$
 f(g)\det H
 =\varepsilon\{\partial_1(Q(g)\partial_2g_2)
               -\partial_2(Q(g)\partial_1g_2)\}\longrightarrow0 .
 \tag{6}
$$

The primitives including $\varepsilon$ have $L^1$ norm $O(\sqrt\varepsilon)$, also for $f=1$ using $Q=r$. Local smooth approximation justifies these identities in $H^2$ by strong $L^2$ convergence of second derivatives and local strong convergence of gradients in all finite powers. Density gives (6) for every continuous weight on the compactification, since $|\det H|\le |H|^2/2$.

In the interior $e_\varepsilon-2\det H=(H_{11}-H_{22})^2+4H_{12}^2+B^2$ dominates the absolute divergence in (5). Thus $\mu$ dominates each limiting absolute production there. In the jump frame the normal difference is $\sigma j$. First use countably many dense frames, then continuity of the densities on rectifiable pieces, to get $\mu\ge\lambda$. This also proves $\lambda(\Omega)<\infty$ from the original bounded sequence. At sharpness $\mu=\lambda$ on the closure, so no boundary mass survives.

Disintegrate over $\lambda$. In the jump frame set $X=n^THn$, $Y=t^THt$, $Z=n^THt$. Use brackets for the conditional values of quadratic expressions, allowing continuous coefficients of $g$. In particular the conditional trace is one. Equations (5) and (6) yield

$$
 \langle (X-Y-\sigma B)^2+4Z^2\rangle=0,\qquad
 \langle f(XY-Z^2)\rangle=0.
$$

Positivity permits $Z=0$, $B=\sigma(X-Y)$ in products, by Cauchy–Schwarz. Thus $\langle fXY\rangle=0$ for **all** weights. Define measures $A(f)=2\langle fX^2\rangle$, $D(f)=2\langle fY^2\rangle$. Then $2\langle f B^2\rangle=A(f)+D(f)$, a probability law, and (3) follows with these as yet unidentified measures.

For any smooth bounded flux $E=(E_1,E_2)$ with bounded first derivative, skew on the circle, and continuous coefficients $(\operatorname{sym}DE)/W$ extending to the compactification, the same passage to the limit gives

$$
 \frac{2}{j}\,[E_1(b,c)-E_1(-b,c)]
 =\int\frac{\partial_r E_1}{W}\,dA
  -\int\frac{\partial_q E_2}{W}\,dD .
 \tag{7}
$$

The left side uses the jump normal after the rotation and cancellation of $\sigma$. Indeed the divergence before the limit is $B((\operatorname{sym}DE)/W):H$. All frame choices are made after passage to measures. For simultaneity use a countable dense set of frames and flux data in the product of the continuous circle values and continuous extended coefficients, with the uniform norms. This product is separable, and rotations act continuously on it. The fixed-frame jump formula uses the actual normal dotted into the full flux difference before rotation. This gives (7) at common good points for all tests used here.

## 3. Chords and exceptional sets

First recall the odd tests of [PC-10307, Section 3](https://github.com/gitchw/physics-commons-contributions/blob/e75a33ebf8935bccabe2829dbf976226a236baf8/pc10307/proof.md). For a smooth compactly supported $f$ odd in $q$ and vanishing near $q=0$, choose

$$
 E_1(r,q)=2\int_0^r W(z,q) f(z,q)\,dz,\qquad E_2=G(r),\quad
 G'(r)=-\partial_q E_1(r,\sqrt{1-r^2})\quad (|r|<1).
$$

Take $G(0)=0$ and extend $G'$ by zero outside. The extension of $G'$ is smooth near the endpoints by the strip condition. Evenness of $\partial_q E_1$ makes the off-diagonal numerator vanish on both semicircles. Smooth division by $W$ near its regular zero set and bounded numerators at infinity give the required coefficients. By (7),

$$
 \int f\,dA=\frac{2}{j}\int_{-b}^b (b^2-r^2) f(r,c)\,dr=L_c(f).
 \tag{8}
$$

If $c\ne0$, on the half-plane of $c$ the difference of $A$ and its reflection is the whole probability $L_c$. Since $A+D$ has mass one this forces $A=L_c$ and $D=0$ everywhere. If $c=0$, $A$ is even in $q$. Applying the same flux in coordinates $(q,-r)$ shows $D$ is even in $r$ on $P$. Indeed the original normal component of that flux is $-G(q)$ with equal endpoint values and only the $Y$ term survives, with reversed sign.

Now fix a point of $P$. Test (7) with $(\psi,0)$ or $(0,\psi)$ compactly supported away from the unit circle. It gives

$$
 \partial_r(A/W)=0,\qquad \partial_q(D/W)=0 .
$$

On the exterior, each open horizontal component is unbounded and $\int |W|\,dr=\infty$ there, so $A$ gives the exterior zero mass. Likewise for $D$. More explicitly, on rectangles these equations give Lebesgue measure in the differentiated variable times a transverse measure, by testing against primitives of zero-integral tests. In the exterior one can take each rectangle on $r>0$ out to $+\infty$ at fixed transverse interval, and similarly on $r<0$ to $-\infty$. For $r=0$, $|q|>1$ use a full strip. Finiteness then gives zero on a countable cover. Swap axes for $D$.

On the open disk all chord sections are connected. The rectangle descriptions agree on overlaps and extend from neighborhoods of the central axes to entire open chords. Thus there are positive even locally finite measures $\alpha,\beta$ on $(-1,1)$ such that inside the disk

$$
 dA=\tfrac34 W\,dr\,\alpha(dq),\qquad
 dD=\tfrac34 W\,\beta(dr)\,dq .
 \tag{9}
$$

We have not assumed the absence of a remainder. Use $(W^2\psi,0)$ in (7) with compactly supported smooth $\psi$. The interior chord contribution vanishes by integration between the endpoints. On the circle the quotient is $-4r\psi$. Consequently circle mass of $A$ is possible only at $(0,\pm1)$. For $D$ only $(\pm1,0)$ remain possible. Mass at infinity has yet to be excluded.

## 4. The balance that determines all mixtures

Let $U,V$ denote the pushforwards of $\alpha,\beta$ by absolute value and set $F(s)=U([0,s])$, $G_0(z)=V([0,z])$ for arguments in $[0,1)$. Choose any $h\in C^\infty_c(0,\pi/2)$. Extend to the circle by odd reflection across both coordinate axes. Prescribe circle flux values by

$$
 \frac{d}{d\phi} E(e_\phi)=h(\phi)e_\phi .
$$

Both component integrals around the circle vanish by reflection. A compactly supported extension is obtained near the circle by adding $-(\rho-1)h(\phi)e_\phi^\perp$ to these values and cutting off radially away from it. Its derivative is skew on the circle, the quotient in (7) is smooth there, and the flux is locally constant at all four poles. Thus none of the possible remainders enters (7).

On a horizontal chord at height $\pm y$, $0\le y<1$, the right-minus-left difference of $E_1$ is $-2\int_{\arcsin y}^{\pi/2}\cos\phi\,h(\phi)\,d\phi$. On a vertical chord at offset $\pm z$ the top-minus-bottom difference of $E_2$ is $2\int_0^{\arccos z}\sin\phi\,h(\phi)\,d\phi$. These follow by integrating around the nearer semicircle, with reflection for negative offsets. Substitute (9) in (7). Since $2/j=3/4$ and $h$ is arbitrary, Fubini gives, for almost every $0<s<1$,

$$
 F(s)+\frac{s}{\sqrt{1-s^2}}\,G_0(\sqrt{1-s^2})=1 .
 \tag{10}
$$

For each test only compact subintervals of the transverse parameters below 1 occur. In particular $F\le1$ by monotonicity, so extend $U$ to a probability $\pi$ on $[0,1]$ by putting the missing mass at 1. Then, for almost every $0<z<1$,

$$
 G_0(z)=\frac{z}{\sqrt{1-z^2}}\,\pi((\sqrt{1-z^2},1]).
 \tag{11}
$$

At atoms use right limits in $z$, i.e. include equality at the lower endpoint of the tail. In particular (10) need not hold pointwise when both cumulative functions include an atom at the paired endpoints. Right continuity determines the measure also at zero, where the right side tends to zero.

For a unit mass at $a$, write $d=\sqrt{1-a^2}$. Its contribution to the right-continuous version of (11) is zero for $z<d$ and $z/\sqrt{1-z^2}$ for $d\le z<1$. For $0<a<1$ the associated measure has atom $d/a$ at $d$ and density $(1-z^2)^{-3/2}$ on $(d,1)$. For $a=0$ it is zero on $[0,1)$ and for $a=1$ there is just the density on $(0,1)$. By Tonelli these measures mix according to $\pi$. Formula (9) gives a chord at offset $z$ total weight $(1-z^2)^{3/2}$ per unit transverse mass. Using the even splitting of signs, we get exactly (2) and (4) on the open disk. Their total mass is one, exhausting every possible remainder, including at the poles and infinity.

The law $\pi$ is unique from $A$. Push $A$ forward under $|q|$ and divide by $(1-|q|^2)^{3/2}$ below 1, then restore the missing mass. This also proves measurability in $x$ by measurable integration. The map $a\mapsto(A_a,D_a)$ is weakly continuous on the closed interval by (2).

### What is lost by observing only the energy?

If two laws give the same $A+D$, write $\Delta$ for their difference. On the open disk (9) implies

$$
 dr\,\Delta\alpha(dq)+\Delta\beta(dr)\,dq=0 .
$$

On overlapping interior rectangles this forces constant opposite densities. Indeed integrate on subrectangles and divide by area, then overlap rectangles along the two axes. Thus $\Delta\alpha=k\,dq/2$, $\Delta\beta=-k\,dr/2$ throughout $(-1,1)$ for a constant $k$. Consequently $\Delta\pi=k(da-\delta_1)$ since both laws have mass one. Conversely this difference gives $\Delta F(s)=ks$, $\Delta G_0(z)=-kz$ by (11), so the two product measures cancel. This proves the exact ambiguity. For uniform $a$ the normal fraction is $\int_0^1(1-a^2)^{3/2}da=3\pi/16$ by $a=\sin\phi$. At $a=1$ it is zero. Even the unweighted bending fraction alone leaves freedom. For example $a=3/5$ and a mixture of $a=0,1$ with weight $64/125$ on zero have the same fraction and different energy laws.

## 5. A wall giving each pair

We compute what a cross-tie of a specified angle contributes to (1). Use normal and tangential spatial coordinates $(x,y)$ in $Q=(-1,1)^2$ and a period $s>0$. Put $z=\operatorname{dist}(y,s\mathbb Z)$ and

$$
 C_a(x,y)=\max_{0\le l\le a}\{\sqrt{1-l^2}\,|x|+l z\}
 =\begin{cases}
 \sqrt{x^2+z^2} & d z\le a |x|,\\
 d|x|+a z & d z>a |x|.
 \end{cases}
 \tag{12}
$$

For $0<a\le1/\sqrt2$ this gives the geometry in Ignat and Monteil in potential coordinates. We use (12) also beyond that range. It lies between $|x|$ and $|x|+s/2$. At fixed period it is eikonal with locally BV gradient. Inside a bounded disk there are finitely many pieces, gradients match at the radial-sector edges, and the Hessian of a cone is locally integrable. Points where cones start have zero length. For $a>0$ the following calculation uses only non-antipodal jumps up to length-null sets.

* At $x=0$ the gradients are $(\pm d,\pm a)$ with the second sign common to the two sides and equally frequent over a period. There is no such jump for $d=0$. In units of $(8/3)s$ the normal contribution is $d^3\bar L_a$.
* On the ridge $y=(k+1/2)s$, in the interval $|x|<ds/(2a)$, the normal component in the $x$ direction is fixed on either half at $\pm d$ and the $y$ component jumps by $2a$ in magnitude. The tangential contribution is $da^2\bar K_d$.
* Farther along this ridge put $v=|x|/\sqrt{x^2+s^2/4}$. The jump is $2\sqrt{1-v^2}$. On the two halves together $2\,d|x|/s=(1-v^2)^{-3/2}dv$, so the tangential contribution is $\int_d^1\bar K_v\,dv$.

Each law in this computation follows from (8) in the individual wall frame, then rotation back to the fixed frame. The two signs on the ridge are paired by reflection. This gives (2) for one period using the whole normal line. At $a=0$ use $\eta\log\cosh(x/\eta)$ for the smooth core, where $\eta$ is the local diffuse parameter. Its gradient is $(\tanh(x/\eta),0)$ and the two energy terms are each $\operatorname{sech}^4(x/\eta)/\eta$. Substitution gives $L_0$ and only normal bending. For $a=1$ the ridge has an antipodal jump only at its midpoint.

For the other cores take sharp smooth approximants on the radius-two disk by [Conti and De Lellis, Theorem 1](https://www.math.ias.edu/delellis/sites/math.ias.edu.delellis/files/Glim_MathAnn.pdf) (CDL). This is a bounded $C^2$ domain, the potentials there are bounded Lipschitz with BV unit gradients, no boundary condition is required, and the energy has the same normalization. The approximants are smooth, have finite energy for all sufficiently small parameters, and converge in every finite $W^{1,\ell}$ and uniformly on $\overline Q$. The lower bound in Section 2 makes them sharp. The lifted limits there are unique by (8), so convergence on the disk holds without a choice of subsequence.

Here are the error bounds needed to localize the period computation. For $s\ll w\ll1$ set

$$
 Q_*=\{|x|<w/16,\ |y|<1-4w\}.
$$

The limiting energy on $\overline Q$ is at most $16/3+O(s)$. In $Q_*$ both lifted measures, integrated against any continuous gradient test of norm at most one, agree with $16/3$ times the pair of observations from (2)–(3) in this frame, up to $O(w+s+(s/w)^2)$ in the limit superior of the absolute error. Indeed cutting the period array at either end changes at most two periods of mass $O(s)$ each, and the removed end strips cost $O(w+s)$. The jump on a ridge is at most $s/|x|$, hence its tail beyond $w/16$ costs $O(s^3/w^2)$ per ridge. The boundary of the rectangle has at most two coincident ridges, each of cost $O(s)$. These statements for the diffuse integrals follow by weak convergence with continuous inner and outer cutoffs, since the trace of the second observation at finite parameter is bounded by twice the first. All bounds are uniform in the angle, with $\eta\to0$ first for fixed geometry and fixed tests.

## 6. Inserting the wall in one square

We detail the modification of [PC-10307, Section 4](https://github.com/gitchw/physics-commons-contributions/blob/e75a33ebf8935bccabe2829dbf976226a236baf8/pc10307/proof.md). It is important to keep the gradient variable, to permit all $a$, and to work with one family for all exponents.

For $0<\delta<1/10$ fix

$$
 w=\delta^4,\qquad \gamma=\sqrt{1-\delta^2},\qquad
 s=(1-\gamma)w/16,\qquad h=s/\delta .
$$

Suppose on $Q$ the old smooth family $U_\eta$ has bounded energy, converging uniformly and strongly in all finite $W^{1,\ell}$ to $U$, with

$$
 \|U-|x|\|_\infty\le s/4,\qquad
 \int_Q|\nabla U-(\operatorname{sgn}x,0)|^4\le s\delta^2 .
 \tag{13}
$$

Use the preceding smooth core and a CDL approximation of the taper

$$
 M=\gamma |x|+\delta\,\operatorname{dist}(y,h\mathbb Z)
$$

on the same disk. At fixed $h$ it has finitely many affine pieces there with unit gradient. Add two planes $L_\pm=1-w\pm y$. Shift the four new potentials independently by constants uniform on $[s,2s]$ for the core, $[4s,5s]$ for the taper and $[0,s]$ for each plane.

Form the smooth minimum of the core and taper and then with each plane successively. Take the smooth maximum with the unshifted old potential to get $V_\eta$. For a maximum use $v+\rho_\eta(u-v)$, with $\rho_\eta$ the convolution of the positive part with a smooth even probability density supported on $[-\eta,\eta]$, positive inside, scaled from one fixed density. For a minimum use negation. Errors are at most $\eta$ per operation, and each choice is exact outside the transition interval. Gradient weights are convex and $|\rho_\eta''|\le C/\eta$.

For sufficiently small $\eta$ the following support conclusions hold for all shifts.

1. When $|x|\ge w/2$ the shifted taper is at most $|x|-8s+s/2+5s+o(1)$, below the old potential. When $|y|\ge1-w/2$ a plane is at most $-w/2+s$. Thus the old potential survives on a collar.
2. The shifted core is above the old potential everywhere by a fixed margin. For $|x|\le w/16$ the taper is at least $|x|+3s+o(1)$ and the core at most $|x|+5s/2+o(1)$. In $Q_*$ the planes are at least $3w$. There the result is exactly the shifted smooth core.
3. A plane can contribute only in the end regions $|x|\le w/2$, $|y|\ge1-4w$. The taper can contribute only on $w/16\le|x|\le w/2$. There its limiting energy is at most $Cw\delta^3(1+1/h)=O(\delta^2)$ by counting the small jumps. The large jump at zero is excluded.

For clarity, let $v_i$ be the shifted leaves including the old family, and $\omega_i$ their final derivative weights. For $0<\tau<1$ the energy satisfies

$$
 e_\eta(V_\eta)\le (1+\tau)\sum_i\omega_i e_\eta(v_i)
 +\frac{C}{\tau\eta}\sum_{i<k}
 \mathbf{1}_{E_{ik}}\mathbf{1}_{|v_i-v_k|\le C\eta}
 |\nabla v_i-\nabla v_k|^4 .
 \tag{14}
$$

Here $E_{ik}$ is the end region for pairs involving a plane and the taper band otherwise, omitting the impossible old–core pair. Indeed the extra Hessian term at a binary join is bounded by $C/\eta$ times the squared child gradient difference, multiplied by the ancestor weights. A nonzero term needs two contributing children close in value. A contributing leaf differs from its child root by at most $C\eta$ because the depth is fixed. Convexity controls each squared difference by the corresponding leaf differences. For the well term use

$$
 1-\big|\sum_i\omega_i g_i\big|^2=
 \sum_i\omega_i(1-|g_i|^2)+\sum_{i<k}\omega_i\omega_k|g_i-g_k|^2 .
$$

Squaring the two estimates with Young's inequality yields (14).

Each pair contains an independent shift of interval length $s$ when conditioned on the other shifts. The probability of contact is at most $2C\eta/s$. The gradients of leaves are independent of the shifts. In the taper band the core gradient differs from $(\operatorname{sgn}x,0)$ by $O(s/w)$, since its maximizing $l$ is at most $z/|x|$. The taper error is $O(\delta)$. Strong fourth-power convergence, (13), and the $O(w^2)$ end area bound show that the expected integrated last term of (14) has upper limit

$$
 \frac{C}{\tau s}\left(w^2+w\delta^4+s\delta^2\right)\le C\delta^2/\tau .
$$

Choose shifts with at most the mean error and set $\tau=\delta$. Consequently

$$
 \limsup_{\eta\downarrow0} F_\eta(V_\eta;Q)
 \le (1+\delta)\limsup_{\eta\downarrow0}F_\eta(U_\eta;Q\setminus Q_*)
       +16/3+O(\delta).
 \tag{15}
$$

The core alone in $Q_*$ contributes at least $16/3-O(\delta)$ in the lower limit. If the old outside term is $O(\delta)$ this leaves only $O(\delta)$ elsewhere in the square, for both observations in (1). Formula (15) and the estimates for $Q_*$ therefore control **every fixed finite list** of bounded continuous gradient tests after reducing the threshold for $\eta$. No uniform convergence against the entire unit ball of continuous functions is needed.

## 7. A measurable choice on the original jump set

We now realize (4). First let the angle parameter be a simple measurable label $a(z)$ on $P$. Work with a finite list of continuous tests for (1) of sup norm at most one, using components for the matrix. Let the target integrals at each point of $P$ be computed from (2)–(3) with that label and the local frame.

For $\lambda$-a.e. center $z\in P$ take arbitrarily small squares $Q_R=z+R(n,t)Q$ with closures inside $\Omega$, $R<\delta$. Subtract $u(z)$, divide values by $R$ and multiply by $\sigma$ in the rescaled coordinates. The rescaled limit tends to $|x|$ uniformly and in every finite $W^{1,\ell}(Q)$ as $R\to0$, by the half-ball limits, bounded gradients and the fixed value at the center. Thus (13) holds at sufficiently small scales. For fixed $R$ the rescaled input family tends to this rescaled limit in the same senses, with uniform convergence by Sobolev embedding. Energies and both lifted measures, undoing the rotation and sign, scale by $R$ with $\eta=\varepsilon/R$. Formula (2) is invariant under reversal of both gradient coordinates and the tensor squares are unchanged by negating the potential.

Write $Q_{*,R}$ for the corresponding inner rectangle. We require

$$
 \left|\lambda(Q_R)-(16/3)R\right|\le\delta R,\qquad
 \lambda(Q_R\setminus Q_{*,R})\le C\delta R,\qquad
 \lambda(Q_R\setminus P)\le\delta R .
 \tag{16}
$$

Also require that for each target test the integral on $P\cap Q_R$ of the absolute difference from its center value be at most $\delta R$. The tangent of $\lambda$ at almost every such center, scaling mass by $1/R$, is $8/3$ times length on the tangent line. The omitted portion of that line in normalized coordinates has length $8w$. This proves the first two estimates for small radii. The other conditions follow by differentiation of the bounded measurable target values and the indicator of $P$, comparing squares to balls. We can ensure $\lambda(B_{10R}(z))\le C\lambda(Q_R)$ as well, and avoid the countably many radii with mass on either rectangle boundary.

Select finitely many such squares with disjoint closures missing at most $\delta$ of the mass of $P$. Indeed take enclosing balls of radius $2R$ avoiding previously selected closed squares. The disjoint-ball covering lemma gives a disjoint collection whose fivefold dilates cover the remaining good centers. The preceding bound on $\lambda(B_{10R})$ gives a sum of square masses at least a fixed fraction of the remaining mass. Keep a finite part retaining half this bound and repeat. Indefinite repetition with remaining mass above $\delta$ would violate finiteness. In particular $\sum R\le C\lambda(\Omega)$, and total modified area is $O(\delta\lambda(\Omega))$.

Apply Section 6 in each selected square, using its center label. By convergence of the old energy to $\lambda$ on continuity sets, the outside term in (15) is $O(\delta)$ in normalized units. The squares agree with the old smooth potential on collars. For the prescribed tests freeze position at the center in each square, with error bounded by the modulus of continuity at $2\delta$ times the relevant total mass. By Sections 5–6 and (16), after lowering the parameter threshold, the integral over the squares differs from the target on $P$ by at most

$$
 C\delta(1+\lambda(\Omega))+
 C\lambda(\Omega)\max_{\text{listed tests}}\omega(2\delta),
$$

where $\omega$ is the spatial modulus for the individual test. Equivalently this bound holds for each test with its own modulus. The total energy has upper limit at most $\lambda(\Omega)+C\delta\lambda(\Omega)$, by subtracting the old mass of the squares and using (15). Include the constant first test so that the scalar mass accounting is part of this procedure.

For a general kernel choose a countable dense list of continuous tests of norm at most one. At stage $k$ approximate its target on $P$ for the first $k$ tests within $1/k$ by a simple label. Here is an explicit measure argument. Quantize $a$ on a finite mesh using uniform continuity of the tested laws in position, frame and $a$ on compact parameter spaces. This gives finitely many probabilities $p_i(z)$. Partition $P$ into finitely many measurable cells where all tested values for all mesh choices oscillate by at most a chosen tolerance, by binning their ranges. In each cell $B$ assign disjoint subsets of masses $\int_B p_i\,d\lambda$ to the respective choices. This is possible because $\lambda$ has no atoms. The integrated errors are bounded by twice the tolerance times the mass, in addition to quantization error. This construction does not require continuous normal fields.

Use this label, let $\delta=\delta_k\downarrow0$ and take the first $k$ tests, making their moduli small. Choose strictly decreasing thresholds tending to zero so that the estimates hold for all smaller parameters at that stage. For convergence of gradients, the final gradient is a convex combination of leaf gradients in each square. For each integer $1\le\ell\le k$, at the fixed stage the integrals of $|\nabla v_i|^\ell$ over the squares for each kind of leaf converge to the total area of the squares, because all limiting leaf gradients are unit and the list of squares is finite. Reduce the threshold to give error at most $1/k$ per kind and exponent. Thus the modified gradients converge strongly in each finite power by the vanishing area, convergence off the squares, and Hölder interpolation. The value change is $O(\max R)$ by uniform convergence at the fixed stage and rescaling. This gives one family on the successive parameter intervals in the required spaces. Empty collections require no modification.

Finally, by Section 2 the projected scalar limit on the whole closure is $\lambda$. The squares give exactly its restriction to $P$ in projection, so the remaining positive scalar measures have no limiting mass there. Their bending traces are bounded by twice the scalar measures. Off $P$ the full lifted limits are forced by (8). Compactness and uniqueness now give both limits for the entire family.

## 8. Supplying the first sharp family

**General case, conditional on density.** In the [fixed later PW manuscript](https://raw.githubusercontent.com/zxcipo753/planar-aviles-giga-gamma-limit/39d1c517b678df2dbb03160351d7e132bf6321a2/main.pdf), as in [v1](https://hexagonmath.org/pdf/2612.10003v1), Theorem 1 uses a bounded planar Lipschitz domain, strong $W^{1,1}$, unit gradient and finite joint variation of the divergences of (5) in frames at angles $0,\pi/4$. Our domain is $C^2$ and bounded, $u\in W^{1,\infty}$, and both measures are finite by (5) and the given bounded sequence, hence so is their joint variation. PW use the same approximate jumps, Frobenius norm and free traces. The density assertion gives potentials $u_i$ on neighborhoods of the closure with locally BV unit gradients, converging uniformly on the closure and strongly in $W^{1,1}$, with cubic measures on the closure tending to $\lambda$ there. The interior costs have upper limit at most $\lambda(\Omega)$ because the closed-set masses count even boundary jumps. The unit gradient bound upgrades convergence to every finite $W^{1,\ell}$. For each fixed $i$ the restriction has BV gradient on $\Omega$ by compactness of the closure. Apply CDL there as in Section 5, then take successive parameter intervals with cost error and errors for the first $i$ integer exponents at most $1/i$. This proves the stated scalar implication and supplies the family in Section 7. The given bounded sequence need not itself be sharp.

**Optional gradient cap.** If one uses also the fixed-kernel construction of PW, Lemma 17, the realizations above may even be chosen with $|\nabla v_\varepsilon|\le1$ everywhere. For clarity, apply that lemma to the compact closure with the neighborhood potentials just obtained, and to the closed radius-two disk with the locally BV cores and tapers defined on the plane. In each case there is a neighborhood with unit gradient and locally finite variation, as required. For these disks the straight walls meet the circle in finitely many points, hence there is no boundary jump mass. At each **fixed** finite smooth partition and kernel choice in the proof of that lemma, the gradient is a convex average of unit gradients plus $O(\varepsilon)$ by cancellation of the derivatives of the partition and local Lipschitz continuity. Thus division of the potential by $1+C\varepsilon$ gives the cap, with a change of $O(\sqrt\varepsilon)$ in the scaled well term in $L^2$ and a relative $O(\varepsilon)$ change in the bending norm. Constants may depend on the fixed choice. Make these errors vanish by decreasing thresholds before diagonalizing over choices. The cap upgrades $W^{1,1}$ convergence to all finite exponents. The flat profile already obeys it, and every smooth join preserves it by convexity. This extra conclusion uses the indicated kernel construction. The classification and the transfer from a sharp family do not require a cap.

**Unconditional non-BV application.** To see that the ambiguity of Section 4 actually occurs under the hypotheses, use the [PC-10307, Section 7 example](https://github.com/gitchw/physics-commons-contributions/blob/e75a33ebf8935bccabe2829dbf976226a236baf8/pc10307/proof.md). In $B_2(0)$ take the distance to $K\times\{0\}$, starting $K$ from $[-1/2,1/2]$ and removing from each remaining interval a centered open gap of length

$$
 d_k=\frac{1}{4k(k+1)2^{k-1}}
$$

at stage $k$. Total removed length is $1/4$, each removal fits by symmetry and remaining length, and $|K|=3/4$. At density points of $K$ on the axis the two vertical traces are opposite, giving $\lambda(P)=2$. In each gap the two endpoint cones meet on the vertical bisector with jump $d_k/\sqrt{y^2+d_k^2/4}$. Only its midpoint has opposite traces. Away from these walls and the axis the gradient is continuous in the approximate sense, including over $K$ since horizontal distance to $K$ tends to zero. The linear jump sum on $|y|<1/2$ diverges by summing $2d_k\operatorname{arsinh}(1/d_k)$ with multiplicity $2^{k-1}$. Testing on disjoint rectangles inside any finite collection of gaps proves infinite variation even locally. The cubic cost per bisector is bounded by $(8/3)d_k$ by integration on the whole line.

Stop after stage $m$. The distance has BV gradient by the finite cone decomposition and the straight folds. Potentials converge uniformly by convergence of the compact sets, gradients a.e. by eventual stabilization off a null set, hence strongly in all finite powers. The retained bisectors are unchanged. The excess length on the axis and the omitted cubic tail both tend to zero. Applying CDL on this disk and diagonalizing as above gives a sharp family, in particular the required bounded sequence. Sections 2–7 apply with no recent density theorem. On this **same** non-BV potential one can therefore realize the two indistinguishable scalar laws of Section 4 with different bending tensors on a set of cubic mass two. No assertion of uniqueness of spatial profiles or of convergence under a prescribed microscopic rescaling is made.
