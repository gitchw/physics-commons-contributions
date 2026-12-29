# A uniform one-frequency band for convex heaving sections

**Part I of the partial result for Physics Commons PC-91310.** [Part II](bounded-bands.md) extends the exclusion to every fixed bounded $kB$ interval as $s$ tends to zero. All constants below are absolute unless a dependence is indicated. They are existence constants. No numerical threshold is claimed.

## 1. Result

Use the hypotheses of [PC-91310](https://github.com/OpenRSI-Foundation/physics-commons/issues/12056), including the prescribed unit heave and the energy formulation. Thus $f$ is absolutely continuous and concave on $[0,h]$, positive before $h$, with $f(h)=0$, $f'\in L^p$ for some $p>1$, $a=f(0)>0$ and $s=f'(0+)$ finite. Put
$$
 B=\max f,\qquad I(k)=\int_0^h e^{-ky}f'(y)\,dy.
$$
For $s>0$ let $k_0$ be the unique positive zero of $I$. The uniqueness is recalled below.

**Theorem.** There are $s_*,c_*,C>0$ such that for every $0<s\le s_*$ the following statements hold, without any restriction on $h/a$.

1. There is **at most one** silent wavenumber in $0<kB\le c_*$.
2. Any silent wavenumber in this band satisfies
   $$
   |\log(k/k_0)|\le C\sqrt{kB+B/h}.
   \tag{1}
   $$
3. If $k_0B\le c_*/2$, there is **exactly one** silent wavenumber in the band. It lies between $k_0/\sqrt2$ and $\sqrt2 k_0$ and obeys (1).

The same three conclusions hold when $0<s\le 1/2$ and $B/h\le s_*$, with the same constants after reducing them if needed.

In particular, if $k_1<k_2$ are silent and $0<s\le s_*$, then
$$
 k_2 h>c_*\,h/B\ \ge\ \frac{c_*}{a/h+s}.
 \tag{2}
$$
This forces the upper dimensionless wavenumber $k_2h$ to diverge as $s\downarrow0$ and $h/a\to\infty$, with a rate uniform over changing profiles. For a fixed admissible positive-slope shape scaled horizontally by $\epsilon$, the one-zero interval now extends to a constant times $\epsilon^{-1}$, with no second zero even arbitrarily close to the first. The theorem does not decide whether a second zero can occur above the band or settle the infimum in PC-91310.

**Antecedents and idea.** Zhang and Cui [Z1, §§7, 11–17] gave the vertical moment projection, a scalar equation and a one-zero interval of order $\epsilon^{-1/3}$ for horizontal contractions of a fixed profile. Their proposal [Z2, §10] excludes even one bounded-$ka$ zero as $s\to0$ when $h/a$ is bounded. We use the moment method of [M, Lemma 5.5] as adapted in [Z1]. The new estimates are relative to the *exponentially weighted* total variation of the actual contour. To obtain them we use a plane wave phased at the contact, separate a mixed problem with bounded stream, and subtract local constants on the entire side including the axis. This avoids a loss depending on the draft or on the smallness of the outward rise. Short drafts on the wavelength scale require an additional cancellation. Finally, we compare the errors at the two frequencies with the exact increase of a centered Laplace transform.

## 2. A quantitative fact about the leading transform

Choose $d$ at a maximum of $f$. Write $\mu(dy)=|f'(y)|\,dy$ and let $P(k),N(k)$ be its exponentially weighted masses to the left and right of $d$. Both are positive. Write $M=P+N$, so $I=P-N$. Then
$$
 (\log(P/N))'\ \ge\ c\min(h,1/k).
 \tag{3}
$$
Indeed the derivative is the sum of the mean distances from $d$ on the two sides with those weights. On $[0,d]$ the weighted density is nonincreasing, so the mean distance is at least $d/2$. On $[d,h]$ the exponential is multiplied by a nondecreasing density. This can only increase the mean distance by the nonnegative covariance of two increasing functions (integrate the product of their differences over two independent copies). For the truncated exponential alone the mean is bounded below by $c\min(h-d,1/k)$, by integrating on the middle half of the first interval of that length and bounding the denominator by that length. This proves (3), including flat maxima. Since $I(0)=-a$ and $k I(k)\to s$ by localization, there is exactly one $k_0$.

We will use the following consequence. If
$$
 |I(k)|/M(k)\le \eta\min(kh,1)
 \tag{4}
$$
with sufficiently small $\eta$, then $|\log(k/k_0)|\le C\eta$. Indeed $I/M=\tanh(\tfrac12\log(P/N))$. Integrating (3) first over a factor of two on either side of $k$ puts $k_0$ in that interval, and integrating again between $k$ and $k_0$ gives the claimed estimate. The same argument gives $|I|/M\ge c\min(k_0 h,1)$ at $k_0/\sqrt2$ and $\sqrt2 k_0$, with opposite signs.

## 3. Normalization and the exact residual

In §§3–7 fix a frequency scale $K>0$. Multiply all lengths and potential values by $K$, replacing $f(y)$ by $Kf(y/K)$. Use $q=k/K\in[1,2]$, and reuse $a,h,f,d,\mu,I,M$ for the scaled objects, writing $b=KB$ for the scaled maximum half-width. Ratios of the two masses are unchanged. Assume $s\le1/2$ and $b$ sufficiently small. We work in
$$
 G=\{(x,y):y>0,\ x>f(y)\},
$$
where $f$ is extended by zero below the keel. Denote the free ray by $F$ and the other boundary, including the axis, by $\Gamma$. Put
$$
 \|v\|^2=\int_G|\nabla v|^2+\int_F v^2,\quad
 A_q(u,v)=\int_G\nabla u\cdot\nabla v-q\int_F uv,\quad
 L(v)=\int_0^h f'(y)v(f(y),y)\,dy .
$$
The functions are locally $H^1$ up to the boundary with finite displayed norm. Even reflection of a solution gives the full equation for all tests, by splitting tests into their even and odd parts.

The boundary is a single uniform Lipschitz graph in $\xi=y-x,\ \zeta=y+x$. It has slope $-1$ on $F$ and $(1+f')/(1-f')\in[-1,3]$ on $\Gamma$, as in [Z1, §12]. Subtracting the graph height flattens $G$ with uniform bi-Lipschitz constants. In particular on fixed bounded boxes near the origin the local $H^1$ norm and boundary $L^4$ norm are controlled by $C\|v\|$, by the Poincaré inequality anchored on a fixed free segment and the trace theorem. Completeness follows by exhaustion. On a graph patch of diameter $O(r)$, after subtracting a mean over a comparable flattened box, the boundary $L^4$ norm is at most $Cr^{1/4}$ times the gradient norm there, by scaling. These facts do not use a bound on the negative slope. Smooth compact tests are dense in the energy norm. For the cutoff at infinity, outside a box containing the body the domain is a quadrant, and angular integration from the free edge bounds $R^{-2}\int_{R<|z|<2R}v^2$ by a constant times the annular gradient integral plus $R^{-1}$ times the free-edge squared norm.

Fix a small absolute $D>0$ and take $b<D/4$. For $x>D$ put
$$
 m_q v(x)=\int_0^\infty e^{-qy}v(x,y)\,dy,\qquad X_q=\ker m_q .
$$
Here $q m_qv=v(x,0)+\int e^{-qy}v_y\,dy$ and $(m_qv)'=\int e^{-qy}v_x\,dy$. Thus $m_q$ maps the energy space boundedly to $H^1(D,\infty)$. A full solution has $m_q u=0$, since testing with $e^{-qy}$ times a compact horizontal test there gives $m''+q^2m=0$. On $X_q$,
$$
 q\int_{x>D}v(x,0)^2\,dx\le\tfrac12\int_{x>D}|v_y|^2 .
$$
On the remaining free segment the $L^4$ estimate costs $C\sqrt D\|v\|^2$. Fix $D$ so small that $A_q$ is uniformly coercive on $X_q$ for $1\le q\le2$. The restricted solution $u_q\in X_q$ with $A_q(u_q,v)=L(v)$ for $v\in X_q$ exists uniquely. The loading is bounded for each shape since $|f'|\,dy\le ds$ and the side is finite.

The following projection onto a complement of $X_q$ is the one used in [Z1, §14]
$$
 \Pi_q v=e^{-qy}p_q(\max(x,D)),\qquad p_q(x)=2q\,m_qv(x).
$$
It has kernel $X_q$. It and its $q$ derivative are uniformly bounded in operator norm by the moment formulas, the $H^1$ endpoint bound and the finite width on the left. In particular the restricted solution depends continuously on $q$, as also follows from the difference estimates below. For $u\in X_q$ the pairing with $e^{-qy}p(x)$ on $x>D$ vanishes for every $p\in H^1(D,\infty)$ by the two moment formulas. Consequently exactly one extra scalar test suffices, with $p(D)=1$ and constant horizontal factor on the left.

Use instead the plane wave $V=e^{-qy}\cos(q(x-a))$, cut off horizontally far to the right. Its projected horizontal factor at $D$ is $\cos(q(D-a))\ne0$. In fact $2q\int_0^\infty e^{-2qy}\,dy=1$. Subtracting the projection leaves a test in $X_q$, and the projected test pairs on the left of $D$ exactly as the single missing test times this nonzero factor. Integration by parts on $V$ yields the following equivalent condition for silence:
$$
 R(q)=\int_0^h e^{-qy} f'(y)\cos(q(f(y)-a))\,dy
       +\int_0^\infty U_q(y) S_q'(y)\,dy=0,
 \tag{5}
$$
where $U_q(y)=u_q(f(y),y)$, $S_q(y)=e^{-qy}\sin(q(f(y)-a))$, and the prime on $S_q$ denotes depth differentiation. Indeed $\partial_n V\,ds=-S_q'\,dy$ on $\Gamma$, and the free term cancels. The Laplacian of the cut-off wave is $e^{-qy}$ times a horizontal function supported beyond $D$, so its integral against $u_q$ is exactly zero. A depth cutoff can first be removed by exponential decay, using the local trace and Poincaré estimates on consecutive boxes (their means grow at most linearly). This derivation uses no outgoing-wave approximation. Including the axis gives $S_q(0)=S_q(\infty)=0$.

Write $E(q)=R(q)-I(q)$. We next prove two estimates for this error.

## 4. Local estimates independent of the draft

We prove, on every interval $J_n=[n,n+1]$, $n\ge0$,
$$
 \operatorname{osc}_{J_n} U_q\le C\sqrt b,\qquad
 \operatorname{osc}_{J_n}(U_q-U_r)\le C\sqrt b\,|q-r|.
 \tag{6}
$$
The same bounds hold on the union of any two consecutive intervals. A bound on the global energy of the heave field obtained by simply taking the norm of its load would introduce a draft dependence here.

### 4.1. Separate the mixed solution

Let $\psi$ minimize Dirichlet energy with trace $x$ on $\Gamma$ and no constraint on $F$. A competitor is $\min(x,b)$ cut off outside a box containing the body. The zero-trace variation space is complete in the gradient norm by local Poincaré inequalities anchored on $\Gamma$. Truncation and uniqueness give $0\le\psi\le b$. Its harmonic conjugate $u^0$, with $u^0_y=\psi_x,\ u^0_x=-\psi_y$, is constant on $F$ by the natural Neumann condition there. Choose this constant to be zero. Then $\partial_n u^0\,ds=f'(y)\,dy$ on $\Gamma$ by tangential differentiation. Indeed the conjugate exists on the simply connected domain and has finite gradient norm, so is locally $H^1$ up to the boundary after fixing its mean. The tangential derivative of the trace of $\psi$ along $\Gamma$ in increasing depth is the flux of $u^0$, since $f'\psi_x+\psi_y=f'u^0_y-u^0_x$. This identity holds weakly by integration by parts against smooth tests in a Lipschitz chart. The same trace identity interchanging the conjugates on the open free ray gives the constant free value. In particular $u^0$ solves the mixed problem with zero free trace and heave load.

On every fixed-size box along the side, including at the contact,
$$
 \|\nabla u^0\|_{L^2(\text{box}\cap G)}\le C\sqrt b .
 \tag{7}
$$
Test the minimizing equation by $\chi^2(\psi-\min(x,b))$ with a smooth cutoff on an enlarged box. Cauchy's inequality bounds the local energy by $C\int_{\mathrm{supp}\,\chi}|\nabla\min(x,b)|^2+Cb^2$, which is $O(b)$ by the width of the strip $0<x<b$. Also, for $x>b$,
$$
 |\nabla u^0(x,y)|\le C b/(x-b)
 \tag{8}
$$
by even reflection of $\psi$ across $F$ and the interior gradient estimate on a disk of radius $(x-b)/2$. The fixed-size constants in (7) are uniform under translation in depth.

### 4.2. Control the correction and its variation

Set $w_q=u_q-u^0$. We claim
$$
 \|w_q\|\le C\sqrt b,\qquad
 \|w_q-w_r\|\le C\sqrt b\,|q-r|.
 \tag{9}
$$
First the functional $T(v)=L(v)-\int_G\nabla u^0\cdot\nabla v$ has norm $O(\sqrt b)$. Split $v$ into $\chi v$ and $(1-\chi)v$ with $\chi=1$ near the contact and the free interval up to $x=1$, supported in a fixed box. For the first part use (7), local trace control and
$$
 \int_\Gamma |n_y|^2\,ds\le\int_0^h |f'|\,dy=2b-a.
$$
For the second part the mixed equation leaves only the free flux away from the contact, whose $L^2$ norm is $O(b)$ by (8). For example, isolate the remaining free trace by a multiplier supported in $x>1/2$ and equal to one for $x\ge1$. In this region $u^0$ is smooth up to $F$ by reflection. The part with zero free trace pairs by the mixed equation. This argument follows first for compactly supported tests and then by density.

Also $\|\Pi_q u^0\|+\|(\partial_q\Pi_q) u^0\|\le C b$ by (8) for $x>D$, the zero free trace and the two moment formulas. More explicitly the moments, their first horizontal derivatives, and the $q$ derivatives of both are bounded pointwise by $Cb/(x-b)$ there. This majorant has $L^2(D,\infty)$ norm at most $C_D b$, and $D$ has been fixed absolutely. In particular the estimate does not differentiate any possibly large global mixed energy. We have
$$
 \Pi_q w_q=-\Pi_q u^0,\qquad A_q(w_q,v)=T(v)\quad(v\in X_q).
$$
Coercivity applied to $(1-\Pi_q)w_q$ gives the first bound in (9). For the difference $z=w_q-w_r$,
$$
 \Pi_q z=-(\Pi_q-\Pi_r)(u^0+w_r).
$$
Its norm is $O(\sqrt b\,|q-r|)$. For $v\in X_q$ compare with $v_r=(1-\Pi_r)v\in X_r$. Then
$$
 A_q(z,v)=T(v-v_r)+A_r(w_r,v_r-v)+(A_r-A_q)(w_r,v).
$$
Each term is $O(\sqrt b\,|q-r|\|v\|)$. Coercivity on $(1-\Pi_q)z$ proves (9). This comparison also shows that if the original load $L$ has norm $T_0$, then
$$
 \|u_q\|+\frac{\|u_q-u_r\|}{|q-r|}\le C T_0\quad(q\ne r)
 \tag{10}
$$
by the same proof with reference field zero.

### 4.3. From local energies to oscillations

For clarity, here is the local boundary estimate used in passing to (6). In flattened coordinates, on half-disks about the boundary, suppose $v$ satisfies a divergence-form equation with uniformly elliptic bounded coefficients and Neumann density $g\in L^2$ on the diameter. On a patch of fixed radius the oscillation of its trace on a smaller patch is bounded by a constant times the sum of its gradient norm and $\|g\|_2$.

Indeed write $A(t)$ for its gradient energy on a concentric half-disk of radius $t$. Test by $\chi^2(v-m)$, where $\chi$ is one on the half-disk of radius $t$, supported in the one of radius $2t$, $|\nabla\chi|\le C/t$, and $m$ is the mean on the intervening half-annulus. Poincaré on this half-annulus bounds the cutoff cross term by a constant times $A(2t)-A(t)$ after absorbing a fraction of the left side. The diameter trace norm of $v-m$ is at most $Ct^{1/2}A(2t)^{1/2}$ by scaled trace Poincaré on the large half-disk. Young's inequality with a small coefficient on $A(2t)$ therefore gives
$$
 A(t)\le \theta A(2t)+Ct\|g\|_2^2,\qquad \theta<1 .
$$
Iteration gives $A(t)\le C t^\alpha(A(R)+\|g\|_2^2)$ at fixed outer radius $R$, with some $\alpha>0$, uniformly at all centers on a smaller diameter. Means on successive halved disks differ by $O(A(t)^{1/2})$, a summable bound. The limiting means represent the trace almost everywhere by trace Poincaré and differentiation on the diameter. Comparing nearby centers at the scale of their separation gives a continuous representative and the claimed oscillation bound.

On patches strictly to the left of $x=D$, compact local tests belong to $X_q$. The transformed equation has exactly the above form since the flattening is uniformly bi-Lipschitz. The Neumann densities before flattening are $n_y$ on $\Gamma$ and $q u_q$ on $F$. Their $L^2$ norms are $O(\sqrt b)$ by the load estimate and (9), and the local gradient has this bound by (7) and (9). For $u_q-u_r$ the side load vanishes and the free load and gradient have the additional factor $|q-r|$. The boundary Jacobian is uniformly bounded in the graph coordinate. Patches of a fixed small radius suffice as $b<D/4$. The arclength of $\Gamma$ over two consecutive depth intervals is at most $2+2b$. Chaining a bounded number of patches gives (6).

## 5. Relative errors on the long scale

For every draft, uniformly on $1\le q\le2$,
$$
 |E(q)|\le C\sqrt b\, M(q).
 \tag{11}
$$
For $1\le q<r\le2$ we also have
$$
 \begin{split}
 |e^{rd} E(r)-e^{qd}E(q)|
 &\le C\sqrt b\int_q^r\!\int_0^h
  (1+|y-d|)e^{-t(y-d)}\,\mu(dy)\,dt .
 \end{split}
 \tag{12}
$$
In particular these estimates can resolve a leading transform whose two masses are both extremely small.

To see this, put $l(y)=f(y)-a$ on the extended side. Then $|l|\le b$ and $|l(y)|\le\mu([0,y])$. The cosine error in (5) has (11)–(12) with $b^2$ in place of $\sqrt b$, by differentiation. For the second term put $K_t=e^{td} S_t$. Direct differentiation gives
$$
 \begin{aligned}
 |K_t|&\le C e^{-t(y-d)}|l|,\\
 |K_t'|&\le C e^{-t(y-d)}(|f'|+|l|).
 \end{aligned}
$$
The same estimates for $\partial_t K_t,\partial_t K_t'$ hold with the additional factor $1+|y-d|$. Here and below the derivative of the extended $f$ is zero past $h$. Thus
$$
 \int_0^\infty|\partial_t K_t'|\,dy
   +\sum_{n\ge1}|\partial_t K_t(n)|
 \le C \int_0^h (1+|y-d|)e^{-t(y-d)}\,\mu(dy).
 \tag{13}
$$
For the terms involving $|l|$ interchange integration with $\mu([0,y])$. From a source depth $z$, the remaining integral or sum over $y\ge z$ is bounded using $(1+|y-d|)\le(1+|z-d|)(1+y-z)$ and the exponential in $y-z$. With $K_t$ in place of $\partial_t K_t$ on the left, the bound omits $1+|y-d|$ on the right.

Let $c_n(t)$ be the depth average of $U_t$ on $J_n$. The centered second term of (5) equals
$$
 \sum_{n\ge0}\int_{J_n}(U_t-c_n(t))K_t'\,dy
 +\sum_{n\ge1}(c_{n-1}(t)-c_n(t))K_t(n).
 \tag{14}
$$
This is telescoping, since $K_t(0)=0$ and the means grow at most linearly. The coefficients involving $U_t$ have sup norm and Lipschitz seminorm in $t$ bounded by $C\sqrt b$ by (6), including the differences of adjacent means. The undifferentiated estimate gives (11). To obtain (12), take differences in (14) and use (13) and its undifferentiated version. More explicitly, for a scalar Lipschitz coefficient multiplying a differentiable kernel, integrate the product derivative, bounding the coefficient and its a.e. derivative separately. Apply this pointwise to the continuous traces (a common representative follows by the local estimates for differences), then sum and integrate the absolute bounds. This proves (12) without differentiating a moving subspace at a boundary point.

## 6. Short drafts on the wavelength scale

For $b\le h\le1$ define
$$
 T_0=h^{1/4}b^{3/4}+a h^{-1/4}.
$$
We claim
$$
 \sup_{1\le q\le2}|E(q)|+\operatorname{Lip}_{[1,2]} E
      \le C(T_0^2+b^3).
 \tag{15}
$$
The extra smallness matters when $kh$ in the original units is small.

Choose a mean $m$ of a test $v$ on a flattened box of size comparable to $h$ covering the side through the keel. The local estimates of §3 give
$$
 \|v-m\|_{L^4(\Gamma_{[0,h]})}\le C h^{1/4}\|v\|,\qquad
 |m|\le C h^{-1/4}\|v\|.
$$
For the second inequality compare with the trace on a free segment of length $h$ in the enlarged box, using the fixed-box $L^4$ estimate. The signed mass of the load is $-a$, and $|f'|\,dy\le ds$ has mass at most $2b$. Subtracting $m$ and using Hölder shows $\|L\|\le C T_0$. Hence (10) controls the restricted fields and their differences by $C T_0$ and $C T_0|q-r|$.

The functional $v\mapsto\int_\Gamma v\, S_q'(y)\,dy$ (with the integral parametrized by depth) and its $q$ derivative also have norm at most $C T_0$. On $[0,h]$ their densities in absolute value are bounded by $C(|f'|+b)$ and have total absolute mass $O(b)$. Their signed masses are $S_q(h)$ and $\partial_q S_q(h)$ of size $O(a)$ since $f(h)=0$. Apply the same mean subtraction. On the axis past $h$ the bounds are $Ca(1+y)e^{-y}$, which suffice since the boundary $L^2$ norm on each unit piece is at most $C(1+n)\|v\|$ by telescoping means of overlapping flattened boxes from the contact. The cosine error and its derivative cost $Cb^3$. This proves (15).

If either $R(q)=0$ or $I(q)=0$ at some $q\in[1,2]$ and $b/h$ is sufficiently small, then
$$
 a\le C b h,\qquad
 \sup |E|+\operatorname{Lip} E\le C\sqrt{b/h}\,b h .
 \tag{16}
$$
Indeed $I(q)=-a+q\int_0^h e^{-qy} f(y)\,dy$. By (15),
$$
 a\le C b h+C\big(h^{1/2}b^{3/2}+a^2 h^{-1/2}+b^3\big).
$$
The term with $a^2$ is absorbed because $a/\sqrt h\le b/h$ for $h\le1$. Substituting the resulting bound on $a$ in (15) gives (16). In this range $M(q)\ge e^{-2}b$.

## 7. Excluding two roots in one normalized interval

Assume $b$ and $b/h$ sufficiently small. Suppose $1\le q<r\le2$ are zeros of the exact residual. With $\widetilde M(t)=e^{td}M(t)$, the increase of the centered leading term is
$$
 \Delta=e^{rd}I(r)-e^{qd}I(q)
  =\int_q^r\!\int_0^h |y-d|e^{-t(y-d)}\,\mu(dy)\,dt>0.
 \tag{17}
$$
At both endpoints $P/N$ is between $1/2$ and $2$ by (11), and by (3) this holds at every intermediate $t$. Thus the two sides each carry at least one third of the centered mass. The mean-distance proof of (3) gives, pointwise in $t$,
$$
 \int |y-d|e^{-t(y-d)}\,\mu(dy)
     \ge c\min(h,1)\widetilde M(t).
 \tag{18}
$$
For $h\ge1$, (12) and (18) bound the centered error difference by $C\sqrt b\,\Delta$. For $h\le1$, we have $\Delta\ge c(r-q)hb$ by (18), and (16) bounds the centered error difference by $C\sqrt{b/h}(r-q)hb$, since $d\le h\le1$. Both cases contradict the identity that the error difference must equal $-\Delta$. This comparison works for arbitrarily close roots.

## 8. Return to physical units

In this section $a,B,h$ again denote the original lengths. We first justify the small aspect ratio used in §7. For a silent $k$ with $kB$ small, apply (11) with $K=k,\ q=1$. Then
$$
 a\le kh B+C\sqrt{kB}\,B
$$
by integration by parts in $I$ and $M\le2B$ in original units. The same inequality holds for a zero of $I$ without the last term. If $a\ge B/2$, sufficiently small $kB$ implies $kh\ge1/4$, hence $B/h\le4kB$. Otherwise $B-a\le s h$ gives $B/h\le 2s$. Thus at either type of root
$$
 B/h\le 4kB+2s.
 \tag{19}
$$
In particular the smallness conditions imposed on the scaled width and the aspect ratio can all be met by choosing $c_*,s_*$ sufficiently small.

For a silent $k$ in the band, apply (11) if $kh\ge1$ and (16) if $kh\le1$, with $K=k$. Since $M$ in scaled coordinates is at least $e^{-2}kB$ in the latter case, these bounds give (4) with $\eta=C\sqrt{kB+B/h}$. Section 2 proves (1). Reduce the absolute constants $s_*,c_*$ if necessary so that (1) and (19) put any two silent wavenumbers in the band within a factor of two of each other. Scale by the smaller one. Now both are in the *same* normalized interval and use the same cut $D$. Section 7 excludes the pair.

Conversely suppose $k_0 B\le c_*/2$. By (19) the aspect ratio is small. Set $K=k_0/\sqrt2$ and consider $1\le q\le2$. The leading zero is at $\sqrt2$. The endpoint values of $I/M$ have opposite signs with magnitudes at least $c\min(Kh,1)$ by §2. For $Kh\ge1$, (11) preserves the signs. For $Kh\le1$, the zero of $I$ permits (16), which again preserves the signs after division by $M$. The constants can be chosen simultaneously since there are only finitely many absolute smallness conditions. The continuous real residual in (5) therefore vanishes in the interior. Its equivalence to the full weak equation gives an actual silent field, and the entire bracket lies in the stated band. This proves the theorem for small $s$. Under the alternative condition $0<s\le 1/2$, $B/h\le s_*$, the required aspect bound is already given. No other step after the graph estimate needs smallness of $s$, so the same proof applies.

## 9. A family with exponentially small outward rise

For $0<\epsilon<1$ take the right vertices
$$
 (\epsilon-\delta,0),\quad(\epsilon,1/2),\quad(0,1),
 \qquad \delta=\epsilon\exp(-1/(2\sqrt\epsilon)).
$$
Here $B=\epsilon$, $s=2\delta$, and the consecutive slopes $2\delta,-2\epsilon$ give the required concavity. Direct integration gives
$$
 I(k)=\frac{2}{k}(1-e^{-k/2})(\delta-\epsilon e^{-k/2}).
$$
Hence $k_0=\epsilon^{-1/2}$ and $k_0B=\sqrt\epsilon$. The theorem gives a true silent wavenumber
$$
 k=\epsilon^{-1/2}\big(1+O(\epsilon^{1/4})\big)
$$
and no other one up to $c_*/\epsilon$ for all sufficiently small $\epsilon$. The profile divided by $\epsilon$ varies with $\epsilon$. Neither a fixed-profile limit nor an absolute algebraic error in the leading integral would certify this example. The example demonstrates the one-zero band only.

## Sources and scope

- **[PC]** [Physics Commons PC-91310](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91310) and [proposal #12056](https://github.com/OpenRSI-Foundation/physics-commons/issues/12056). These specify the weak forced problem.
- **[Z1]** X. Zhang and Z. Cui, [Two silent heave frequencies for a convex section?](https://github.com/DelicateNorman/convex-heave-zeros/blob/616fa5fb32a997eb5d0ab905c7a9b7d79a00c14c/proof.md), fixed version, especially §§7–8 and 11–17. The [earlier discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/10938#issuecomment-8148037880) answers the unrestricted existence question at large slopes.
- **[Z2]** X. Zhang and Z. Cui, [How steep a waterline does double wave-free heave require?](https://github.com/DelicateNorman/heave-waterline-threshold/blob/789b330b570462ed7a3542bd5a69addc4809b8e7/proof.md), fixed version, §§1, 7, 9–10. The mixed stream and the use of projection for genuine scalar tests have precedents there. The slope-one construction is not used as a theorem here.
- **[M]** D. Maity, V. Ocqueteau and M. Tucsnak, [Scattering of water waves in presence of a partially immersed obstacle](https://arxiv.org/pdf/2611.14215v1), Lemma 5.5. Only the unobstructed-tail moment argument is used, rederived in §3.

All estimates concern forced heave on the original infinite-depth water domain. No free-body resonance, truncation of the water, lower bound on a positive slope, uniform bound on the inward slope or uniform $L^p$ norm of the profile derivative is assumed. Part II treats the possibility of a second zero above this absolute band when its scaled wavenumber stays bounded along a sequence of slopes tending to zero.
