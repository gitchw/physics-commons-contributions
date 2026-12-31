# Equal complex spectra for distinct three-image lenses

## Result and strategy

**Theorem.** The answer to [PC-91608](https://openrsi.foundation/openrsi-physics/commons/p/PC-091608/) is **no**. In every $C^2$ neighborhood of the convergence in Section 1 there are two different admissible convergences with the same off-axis delay measure. They agree with the base lens, including its aligned delay, near the center, the three image radii and the edge. One may additionally require the two lenses to agree with each other on any prescribed finite list of real observables continuous in the $C^2$ topology of convergence.

This is an existence proof. It does not prescribe the common spectrum. The base lens supplies two monotone radial branches. On the outer branch we perturb the inverse of the lower angular endpoint, and on the inner branch we perturb the inverse of the upper endpoint. These two ranges overlap and cover the time interval where the cumulative area can change. For each branch, the map from the chosen endpoint to the opposite endpoint **expands**. The latter therefore has a smaller effect on high derivatives.

We use the finite-dimensional Borsuk–Ulam theorem to match more and more projections of the exact cumulative areas. This alone could give pairs converging to the same lens. Sections 3–5 estimate the nonlinear changes of variables and rule out that collapse. All Sobolev spaces below are real, with Fourier transforms used for norm calculations.

## 1. A lens and two intervals

Use $T=32\phi$, so the scaled observed time is $T(r)-r\cos\theta$. Write $\ell=T-r=32B$ and $h=T+r=32A$. Keep $R=3/2$, put $e=1/32$, and take

$$
 \kappa_0(r)=\frac54-\frac{r^2}{2}
   +\frac1{32}\left[\frac4{e^2}(1-r^2/e^2)_+^3-\frac1{R^2}\right],
 \qquad 0\le r\le R .
$$

Here the positive part is taken before cubing. The convergence is zero beyond $R$. On the disk it is $C^2$, exceeds one at zero, has zero slope there, and has strictly negative derivative at every positive radius. Its edge value is $1/8-1/72>0$. Its mass function is

$$
 m_0(r)=\frac54r^2-\frac14r^4+
 \frac1{32}\left[1-(1-r^2/e^2)_+^4-r^2/R^2\right],
 \qquad m_0(R)=99/64 .
$$

Integrating $T_0'=32(r-m_0/r)$ with $T_0(R)=0$ gives, for $e\le r\le R$,

$$
 T_0(r)=2(r^2-1)^2-\frac{25}{8}+\log(R/r)-\frac{1-r^2/R^2}{2},
 \qquad T_0'=8r^3-\frac{68}{9}r-\frac1r .
$$

On this interval $T_0''=24r^2-68/9+1/r^2>0$ by AM–GM. The derivative rises from below $-1$ to $15$. In the core put $P_0(r)=1-(1-r^2/e^2)^4$. There $T_0'=8r^3-(68/9)r-P_0(r)/r$. On $[e^2,e]$, $P_0(r)\ge r^2/e^2$ gives $T_0'<-1$. On $(0,e^2]$ we have $rP_0'(r)=8(r/e)^2(1-r^2/e^2)^3>4(r/e)^2\ge P_0(r)$, so $T_0''<0$. As $T_0'(0)=0$, there is one simple crossing $a$ of $-1$ before $e^2$, then one crossing $b$ of $-1$ and one $c$ of $1$ beyond $e$, both simple.

We will use the ordered rational times

$$
 L=-7/2,\qquad C=-7/4,\qquad D=-8/5,\qquad E=-31/20,\qquad U=3/2.
$$

The needed bounds are

$$
 \begin{aligned}
 h_0(1/16)&>U, & h_0(4/5)&< C, &
 -24<T_0'(1/16)&<T_0'(4/5)<-1,\\
 \ell_0(6/5)&<L, & \ell_0(R)&=-3/2>E, &
 T_0'(6/5)&>1 .
 \end{aligned}
$$

They follow by substitution. For an exact check of the logarithms see [check.py](check.py), which bounds $\log v$ by summing $2\sum_{j=0}^{63} z^{2j+1}/(2j+1)$ for $z=(v-1)/(v+1)$ and bounding the positive remainder by $2z^{129}/(129(1-z^2))$. In particular $h_0(a)>h_0(1/16)>U=h_0(R)>h_0(c)$.

Use a sign $\sigma\in\{+1,-1\}$ to label branches. Let $p_\sigma(x)$ be the inverse radius for $x=T_0(r)-\sigma r$ on the indicated branch.

| Sign | Interval $I_\sigma$ of $x$ | Radial location | Opposite endpoint $g_\sigma(x)$ |
| --- | --- | --- | --- |
| $+$ | $[L,E]$ | $(6/5,R)$, increasing inverse | $x+2p_+(x)$ |
| $-$ | $[C,U]$ | $(1/16,4/5)$, decreasing inverse | $x-2p_-(x)$ |

Here the radial location column gives enclosing open intervals. Both inverses are smooth on neighborhoods of their intervals. In both rows $g_\sigma=x+2\sigma p_\sigma$ is increasing with

$$
 g_\sigma'=1+2\sigma p_\sigma'\ \ge\ \lambda=25/23>1 .
$$

Indeed $p_\sigma'=1/(T_0'(p_\sigma)-\sigma)$, giving $g_+'\ge 1+2/14$ and $g_-'>1+2/23$. The opposite endpoints lie strictly inside $[L,U]$. For the outer branch $g_+\le E+2R<U$. For the inner branch $g_-\ge C-2(4/5)>L$. The other two inequalities follow from the sign of $g_\sigma-x$. Neither branch touches an image.

## 2. Perturbations and the exact cumulative area

Use the full-line Sobolev norm

$$
 \|v\|_q^2=\int_{\mathbb R}(1+\xi^2)^q|\widehat v(\xi)|^2\,d\xi
$$

with unitary Fourier transform and phase $-ix\xi$. Fix the integer $s=32$. Take small $f_\sigma\in H^s(\mathbb R)$ supported in $I_\sigma$ and replace $p_\sigma$ there by

$$
 P_\sigma(x)=p_\sigma(x)+\sigma f_\sigma(x)/\beta(p_\sigma(x)),
 \qquad \beta(r)=\sqrt{r/2}.
$$

Keep all other radii unchanged. This defines $T_f$ by $T_f(P_\sigma(x))=x+\sigma P_\sigma(x)$. Full-line support makes the perturbation and derivatives through order $s-1$ vanish at the interval ends. For sufficiently small norms, the inverses retain their respective signs of derivative, the opposite maps $G_\sigma=x+2\sigma P_\sigma$ have derivative bounded away from zero, and the radial and opposite time intervals have the same endpoints as before.

These are genuine lenses. On the two compact radial intervals the perturbation is small in $C^4$ by one-dimensional Sobolev embedding and inversion with derivative separated from zero. Recover

$$
 m_f=r^2-rT_f'/32,\qquad
 \kappa_f=1-\frac{T_f''+T_f'/r}{64}.
$$

The formula on changed radii gives $m_f'=2r\kappa_f$ and matches the base elsewhere. The edge delay and mass, central conditions, and image neighborhoods stay fixed. Positivity, strict decrease, and absence of new crossings follow from strict margins on the two compact intervals. Thus $\kappa_f$ is admissible and tends to $\kappa_0$ in $C^2$ as the perturbation norms tend to zero. Moreover $f\mapsto\kappa_f$ is injective, since the mass and edge normalization recover $T_f$ and then each inverse.

Let $M_f(t)$ be disk area where $T_f(r)-r\cos\theta\le t$. Define

$$
 F(f)=\frac{M_f-M_0}{2\sqrt{\pi}} .
$$

We derive an exact strip formula for the contribution of each branch, temporarily dropping the subscript $\sigma$ from $p,P,I,g,G$. At fixed $r,\theta$ set $x=t+r\cos\theta-\sigma r$. On the changed interval the sublevel condition is $T_f(r)-\sigma r\le x$. For $x\in I$ this means $r\le P(x)$ on the outer branch or $r\ge P(x)$ on the inner one. Outside $I$ the two indicators agree. Changing the angle on both semicircles gives the following oriented integral, with $d=\sigma(t-x)$,

$$
 F_\sigma(t)=\frac{\sigma}{\sqrt\pi}
 \int_I dx\int_{p(x)}^{P(x)}
 \frac{r\,{\bf1}_{0<d<2r}}{\sqrt{d(2r-d)}}\,dr ,
 \qquad F(f)=F_++F_- .
 \tag{1}
$$

The integrand is taken to be zero outside the indicated range. Indeed $d=r(1-\sigma\cos\theta)$, so $|dx/d\theta|=r|\sin\theta|=\sqrt{d(2r-d)}$. The factor two from the two semicircles cancels the two in the definition of $F$. The formula counts every preimage. All exchanges of integrals here also hold for absolute values after integration in $t$, since the angular kernel integrates to $\pi$ without the factor $r$. The times of a strip point range between $x$ and $x+2\sigma r$, hence $F(f)$ is supported in $[L,U]$.

## 3. Separating the two endpoints

Introduce one-sided operators on the full line,

$$
 J_\sigma v(t)=\frac1{\sqrt\pi}\int_0^\infty
 e^{-d}d^{-1/2} v(t-\sigma d)\,\mathrm{d}d,\qquad
 D_\sigma=(1+\sigma\partial_t)J_\sigma .
$$

Their multipliers are $(1+\sigma i\xi)^{-1/2}$ and $(1+\sigma i\xi)^{1/2}$ by the gamma integral, with the root positive at zero. Thus $J_\sigma:H^s\to H^{s+1/2}$ is an isometry onto, with inverse $D_\sigma$. Both operators preserve support bounded below by a given point for sign $+$, and bounded above for sign $-$.

Let $W'=\beta$. For the opposite coordinate $z=x+2\sigma r$ define

$$
 \rho(z)=p(g^{-1}(z)),\qquad Q(z)=P(G^{-1}(z)),\qquad z\in g(I)=G(I).
$$

With differences extended by zero, set

$$
 a_\sigma(x)=\sigma[W(P(x))-W(p(x))],\qquad
 b_\sigma(z)=\sigma[W(Q(z))-W(\rho(z))].
$$

We claim that

$$
 F_\sigma=J_\sigma a_\sigma+J_{-\sigma} b_\sigma+R_\sigma,\qquad
 \|R_\sigma\|_{s+1}\le K
 \tag{2}
$$

uniformly on a small fixed input ball. The symbols $K$ below denote finite bounds that need not be small.

**Change of strip coordinates.** The shear $(x,r)\mapsto(z,r)$ has determinant one. At fixed $r$, work on $I$ and set $x=z-2\sigma r$. For $z\in G(I)$ the two identities
$$
 2\sigma(P(x)-r)=G(x)-z,\qquad
 2\sigma(Q(z)-r)=x-G^{-1}(z)
$$
show that $P(x)-r$ and $Q(z)-r$ have the same sign, since $G$ is increasing. The same holds for $p,\rho$. If $r$ lies between $p(x)$ and $P(x)$ then $z$ lies between $g(x)$ and $G(x)$ and belongs to their common range. Conversely if $r$ lies between $\rho(z)$ and $Q(z)$ then $x$ lies between $g^{-1}(z)$ and $G^{-1}(z)$. This proves the signed strip identity even for infinitely many crossings. The distance $2r-d$ becomes $-\sigma(t-z)$.

**Kernel splitting.** Take a smooth cutoff $\eta$ equal to one for $u\le 1/3$, zero for $u\ge 2/3$, with $\eta(u)+\eta(1-u)=1$. In (1) use the factors $\eta(d/(2r))$ and $\eta((2r-d)/(2r))$, changing strip coordinates for the second one. Each piece in its own variable has kernel, for $d>0$,

$$
 \frac{r\,\eta(d/(2r))}{\sqrt{d(2r-d)}}
 = \beta(r)e^{-d}d^{-1/2}+d^{1/2}\psi(d,r).
$$

Continue the left side by zero beyond the cutoff. The identity follows by subtracting the value at zero of the smooth coefficient of $d^{-1/2}$. For $r$ in a compact subinterval of $(0,\infty)$, $\psi$ is smooth up to $d=0$, with exponentially decaying derivatives at infinity. Integrating the first terms in $r$ gives the differences of $W$. Including the prefactor $\sigma/\sqrt\pi$ gives exactly the two $J$ terms of (2).

**Regularity details.** Both $P$ and $Q$ have bounded $H^s$ norms on their respective intervals. For $Q$, use $d/dz=(G')^{-1}d/dx$ and $Q'(G(x))=P'(x)/G'(x)$. In particular for integers $2\le k\le s$,

$$
 Q^{(k)}(G(x))=\frac{P^{(k)}(x)}{G'(x)^{k+1}}
     +H_k(P'(x),\ldots,P^{(k-1)}(x)).
 \tag{3}
$$

The functions $H_k$ are smooth wherever $G'=1+2\sigma P'>0$. Indeed $H_2=0$ since differentiating $P'/G'$ cancels the term $2\sigma P'P''$ in the numerator. Each further differentiation followed by division by $G'$ gives (3). Derivatives through $s-1$ are continuous and bounded, and the last step holds almost everywhere by absolute continuity of the preceding derivative and the bi-Lipschitz substitution. The same calculation for $p$ gives matching jets of $Q,\rho$ through order $s-1$ at the endpoints. Thus both $a_\sigma,b_\sigma$ are bounded in full-line $H^s$.

Each remainder, up to a constant, has form

$$
 \int_0^\infty d^{1/2} V(t-\tau d,d)\,\mathrm{d}d,\qquad
 V(u,d)=\int_{v_0(u)}^{v_1(u)}\psi(d,r)\,dr ,
$$

where $\tau=\sigma$ or $-\sigma$ and the pair is $(p,P)$ or $(\rho,Q)$, using zero extension of the difference. Both $V(\cdot,d)$ and $\partial_d V(\cdot,d)$ have $H^s$ norms bounded by $K e^{-d/2}$. This follows by the chain rule on a fixed interval, since only a single highest derivative can occur in a product and all lower derivatives are bounded. The matching jets justify extension. Take up to $s$ derivatives in $u$ under the integral. For one more derivative use

$$
 \partial_u V(t-\tau d,d)=\tau\left[
 (\partial_d V)(t-\tau d,d)-\frac{\mathrm d}{\mathrm d d}V(t-\tau d,d)\right]
$$

also with $V$ replaced by $\partial_u^s V$. Integration by parts moves the total derivative to $d^{1/2}$, leaving integrable weights $d^{-1/2}$ and $d^{1/2}$ times the exponential bound. This is valid in distributions by testing in $t$, with zero boundary terms at zero and infinity. Translation is an $L^2$ isometry, proving the remainder estimate. In particular $F(f)$ belongs to

$$
 Y=\{u\in H^{s+1/2}(\mathbb R):\operatorname{supp}u\subset [L,U]\}
$$

and is bounded there on the small ball.

## 4. The estimate that prevents collapse

For a bounded sequence $f_{\sigma,n}\rightharpoonup 0$ in $H^s$ with support in $I_\sigma$, the derivatives through order $s-1$ converge uniformly to zero. Indeed the highest of these has a uniform $1/2$-Hölder bound by Cauchy–Schwarz and all have common compact support. Use compactness and uniqueness of the weak limit. In the next estimates all indices $n$ on the right-hand functions are understood.

For the chosen endpoint the top derivative of $a_\sigma$ is $\sigma\beta(P)P^{(s)}-\sigma\beta(p)p^{(s)}$ plus terms whose difference tends uniformly to zero. Since $P=p+\sigma f_\sigma/\beta(p)$, we get

$$
 \|a_\sigma-f_\sigma\|_s=o(1).
 \tag{4}
$$

For the opposite endpoint use (3). The lower derivatives of $Q$ converge uniformly to those of $\rho$, since $G$ converges in $C^{s-1}$ to $g$ and $G'$ stays positive. At $z=G(x)$ the terms involving only the smooth base and lower derivatives cancel up to $o(1)$, including the shift from $g(x)$ to $G(x)$ in the smooth base term. More explicitly,

$$
 b_\sigma^{(s)}(G(x))
  =\frac{\beta(P(x))}{\beta(p(x))}
     \frac{f_\sigma^{(s)}(x)}{G'(x)^{s+1}}+o_{L^2(I)}(1).
$$

Here one subtracts $\sigma(W\circ\rho)^{(s)}(G(x))$, which converges uniformly to $\sigma(W\circ\rho)^{(s)}(g(x))$. No continuity estimate for translating an arbitrary top derivative is needed. The Jacobian $dz=G'(x)\,dx$ yields

$$
 \|b_\sigma\|_s\le \lambda^{-s-1/2}\|f_\sigma\|_s+o(1).
 \tag{5}
$$

Indeed $G'$ converges uniformly to $g'\ge\lambda$, the weight ratio converges to one, and the lower derivatives tend to zero in $L^2$. In our integer Sobolev norm the squared top derivative has coefficient one. Crucially,

$$
 2\lambda^{-s-1/2}=2(23/25)^{65/2}<1 .
 \tag{6}
$$

These estimates concern the exact nonlinear formula (1), including both moving boundaries.

## 5. A family of test perturbations

Choose a smooth function $\chi$ taking values in $[0,1]$, equal to one on $(-\infty,C]$, zero on $[D,\infty)$ and strictly between them on $(C,D)$. Given $u\in Y$ set

$$
 K_+u=\chi D_+u,\qquad K_-u=(1-\chi)D_-u .
$$

These are bounded into $H^s$ with supports in $[L,D]$ and $[C,U]$ by the one-sided properties. The pair determines $u$. Indeed if both vanish, $D_+u$ vanishes to the left of $D$ and $D_-u$ to the right of $C$. Applying the corresponding $J$ operators gives $u=0$ on the union, the entire line.

The error in the following identity gains a full derivative relative to $D_\sigma u$.

$$
 J_+K_+u+J_-K_-u=u+V_u,\qquad \|V_u\|_{s+1}\le K\|u\|_{s+1/2}.
 \tag{7}
$$

To see this, commute each cutoff $\alpha=\chi$ or $1-\chi$ past its $J_\sigma$. The commutator acting on $v=D_\sigma u$ has integrand proportional to

$$
 e^{-d}d^{-1/2}[\alpha(t-\sigma d)-\alpha(t)]v(t-\sigma d).
$$

The bracket and each of its $t$ derivatives are $O(\min(d,1))$, and their $d$ derivatives are bounded. After $s+1$ differentiations in $t$, only the term with all derivatives on $v$ needs attention. Replace the last derivative on $v$ by $-\sigma$ times a total $d$ derivative on $v^{(s)}(t-\sigma d)$ and integrate by parts. The boundary terms vanish and the new coefficients are integrable in $d$ uniformly in $t$ with bound $O(d^{-1/2})$ near zero and exponential decay at infinity. This proves (7) first for smooth $v$, then by density. The two uncommuted parts sum to $u$.

For any bounded $u_n\rightharpoonup 0$ in $Y$,

$$
 \|u_n\|_s=o(1),\qquad
 \|K_\sigma u_n\|_s\le \|u_n\|_{s+1/2}+o(1).
 \tag{8}
$$

For the first statement, the compact support gives pointwise convergence of the Fourier transforms to zero and a uniform bound on each bounded frequency interval. The high-frequency tail in the weaker norm is uniformly small. For the second, Leibniz terms with a derivative on the cutoff are bounded by a constant times $\|D_\sigma u_n\|_{s-1}=o(1)$. The undifferentiated cutoff is at most one in absolute value, and $D_\sigma$ is isometric.

Let $k\ge0$ be the number of additional real observables, with $k=0$ sufficient for the question. Choose $k+1$ linearly independent real smooth bumps compactly supported in $(D,E)$ and denote by $\mathcal E v$ their linear combination with coefficients $v\in\mathbb R^{k+1}$. Put

$$
 f_+(u,v)=K_+u+\mathcal E v,\qquad f_-(u,v)=K_-u .
$$

The disjoint extra interval makes this linear map injective. Fix a radius $\delta>0$ small enough that all inputs with $\|u\|_{s+1/2}^2+|v|^2\le\delta^2$ give admissible lenses as in Section 2. Let

$$
 \mathcal A(u,v)=\tfrac12\big[F(f(u,v))-F(f(-u,-v))\big]\in Y .
$$

**Noncollapse estimate.** If $(u_n,v_n)$ lies on this sphere and tends weakly to zero, then $v_n\to0$, $\|u_n\|_{s+1/2}\to\delta$, and

$$
 \liminf_n \langle\mathcal A(u_n,v_n),u_n\rangle_{s+1/2}
 \ \ge\ (1-2\lambda^{-s-1/2})\delta^2>0 .
 \tag{9}
$$

In fact (4) and the isometries replace the chosen endpoint terms of the half difference by $\sum_\sigma J_\sigma K_\sigma u_n$ up to $o(1)$ in $H^{s+1/2}$, since $\mathcal E v_n\to0$. Equation (7) leaves $u_n$ plus a bounded $H^{s+1}$ error. All such errors, including the remainders of (2), have vanishing pairing with $u_n$ because

$$
 |\langle V,u_n\rangle_{s+1/2}|
 \le\|V\|_{s+1}\|u_n\|_s .
$$

Finally each of the two opposite endpoint terms of the half difference has norm at most $\lambda^{-s-1/2}\delta+o(1)$ by (5) and (8), applied separately at the two signs. This proves (9).

## 6. Passage from finite tests to exact equality

On the closed ball above, weak convergence of $(u_n,v_n)$ implies weak convergence of $\mathcal A(u_n,v_n)$ to the value at the limit. Indeed $f_{\sigma,n}$ converge weakly in $H^s$ and hence in $C^{s-1}$ by their fixed compact supports. Inverting the branches then gives convergence of $T_f$ in $C^4$ and of $\kappa_f$ in $C^2$. The cumulative differences converge in $L^1$ because integrating the absolute difference of the two sublevel indicators in time gives the absolute difference of their delays at each disk point. The uniform $H^{s+1/2}$ bound in Section 3 identifies every weak subsequential limit with this $L^1$ limit. This argument gives continuity of each scalar pairing on finite-dimensional balls as well.

Take increasing $n$-dimensional subspaces $Y_n$ with dense union in the separable infinite-dimensional Hilbert space $Y$, and denote orthogonal projection by $\Pi_n$. On the sphere of radius $\delta$ in $Y_n\times\mathbb R^{k+1}$, consider the map with components

1. $\Pi_n\mathcal A(u,v)$ in $Y_n$,
2. the $k$ differences of the extra observables of $\kappa_{f(u,v)}$ and $\kappa_{f(-u,-v)}$.

This continuous odd map has domain a sphere of dimension $n+k$ and target of dimension $n+k$. By the [Borsuk–Ulam theorem, Powell, Theorem 1.1](https://www.maths.gla.ac.uk/~mpowell/BorskUlam.pdf#page=1), it has a zero $(u_n,v_n)$. Extract a weakly convergent subsequence in the closed ball. Its limit $(u,v)$ cannot be zero, since each projected zero has $\langle\mathcal A(u_n,v_n),u_n\rangle_{s+1/2}=0$, contradicting (9) for a weakly null sequence.

At this nonzero limit the extra differences vanish by continuity. The weak continuity just proved gives zero pairing of $\mathcal A(u,v)$ with every member of the dense union, hence $\mathcal A(u,v)=0$. Injectivity of both parameterizations gives distinct convergences. Their cumulative areas agree almost everywhere, hence everywhere by right continuity. Their full disk time measures therefore agree, and for each real frequency

$$
 S_y(w)=\int_{\mathbb R}e^{iwt/32}\,dM_f(t)
$$

is identical for the two profiles. No phase, time origin, scale or exterior term has been adjusted. Since $\delta$ can be taken arbitrarily small, the neighborhood assertion follows.

## Relation to prior work

[Zhang and Cui's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15811) and its [fixed partial proof](https://github.com/DelicateNorman/single-spectrum-circular-lens/blob/0c6e4e4802f1450873770e05a3aab1570a069f4e/proof.md) isolate the obstruction to one-sided recovery and show uniqueness when the full aligned spectrum is added. Their [example](https://github.com/DelicateNorman/single-spectrum-circular-lens/blob/0c6e4e4802f1450873770e05a3aab1570a069f4e/example.md) preserves aligned data but changes an off-axis moment. Here the outer changed radii exceed $c$ and their upper endpoints are below the inner maximum. The construction exploits that overlap, matches the entire off-axis measure, and makes no assertion of matching the entire aligned spectrum. The optional finite list may include any finite selection of aligned moments.
