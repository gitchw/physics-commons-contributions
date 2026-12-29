# Where multiplicity can occur in the central Leidenfrost film

## 1. Result

Use the equations and the downward-crossing convention of [PC-91315](https://github.com/OpenRSI-Foundation/physics-commons/issues/12128).
The centre data are $a>0,\ b\in\mathbb R$ with $(1,0)$ removed. Write
$f=F_\infty$, $n=\log(1/f)$ and $\beta=b a^{3/2}$. Distance in phase is
distance on $\mathbb R/\mathbb Z$ of circumference one. All unmarked logarithms are natural.

**Theorem.** The map to $(f,\theta)$ is proper, onto and $C^\infty$ (Section 9 gives the higher derivatives).
From $(a,b)$ to $(f,\theta)$ its degree is $-1$.
There are constants $f_0>0$ and $B,C<\infty$ such that for $0<f<f_0$ the following hold.

1. The entire flux level is a single regular simple closed curve. There is a unique point of it with $b=0$ and $a$ sufficiently small. Denote its phase by $\theta_0(f)$.
2. **Every preimage of every multiply attained pair** on this level satisfies
   $|\beta|\le B$ and $a\asymp(f/n)^{2/3}$. All critical points on the level obey the same bounds.
3. Every phase at distance greater than $C/n^2$ from $\theta_0(f)$ is attained exactly once, with nonsingular differential. The exceptional arc is an upper bound. Its existence as a bound does not imply any multiple values.

The constants are existential. Section 9 also proves a uniform finite bound on the size of every small-flux fibre, and an exact count for rescaled regular values. The result is a partial answer to injectivity. It covers an asymptotically full fraction of phases at each sufficiently small prescribed flux and excludes remote extra sheets over these phases. We give a limiting sign test inside the remaining region as well.

For that test, solve the auxiliary problem
$$
 (s u')'=w,\qquad w'=\frac{g}{8s u^3},\qquad g'=\frac1u,\qquad
 (u,w,g)(0)=(1,\beta/4,0)
 \tag{1}
$$
with the regular condition $s u'\to0$. Put
$$
 m=\lim_{s\to\infty}w(s),\quad
 H(\beta)=\lim_{s\to\infty}(m g(s)-\log s)-\frac53\log m+\log32.
 \tag{2}
$$
We will show that $0<m<\infty$ and $H$ is $C^1$. On every fixed compact $\beta$ interval, the small-$a$ branch of $F_\infty=f$ is a graph over $\beta$. With continuous lifts on that interval extended to include zero,
$$
 n^2[\theta(f,\beta)-\theta(f,0)]
 \longrightarrow
 \frac{21}{256\log 8}\,[H(\beta)-H(0)]
 \qquad\text{in }C^1_\beta .
 \tag{3}
$$
Consequently $H'<0$ everywhere would give uniqueness for **all** sufficiently small fluxes. A positive value of $H'$ anywhere would imply nonuniqueness for every sufficiently small flux. We do not establish either sign alternative. No part of assertions 1–3 assumes a sign for $H'$.

### Dependencies and plan

We use the following results from Zhang and Cui's [fixed proposal note](https://github.com/DelicateNorman/levitation-neck-phase/blob/42211e140c798da77b44e37de89df87f7c47a304/proof.md), Sections 2–6. These are the proposers' arguments supplied for review. We use global regular positive solutions, finite positive limiting flux off the flat point, late passages with their slope and pressure estimates (11), (15), (19), and phase winding $+1$. The note gives the incoming solution of $Y'''=Y^{-3}$ with slope $-1$ and zero curvature at the left end, unique up to translation, with limiting right curvature $\kappa>0$. Its numerical value is unnecessary. We do not assume any uniformity of the note's iteration as the incoming flux goes to zero, nor differentiability of its limits.

Sections 2–4 below derive a passage estimate including first derivatives, sum the infinite tail, and identify the actual crossing phase. Sections 5–7 cover all ways of escaping in centre data. Section 8 converts local signs into a global fibre count. The role of (1) is confined to a rescaled early interval. All fluxes and phases in the theorem refer to the full equations with gravity and evaporation.

## 2. A common normalization

Set $t=r^2$, $p=h_t$, $P=W/4$. The exact system is
$$
 (t p)_t=P-t/8,\qquad P_t=F/(8t h^3),\qquad F_t=1/h.
 \tag{4}
$$
For positive scales $K,T$ use
$$
 s=t/T,\quad u=h/(KT),\quad v=p/K,\quad w=P/K,\quad \phi=KF,\qquad
 \lambda=\frac{T}{32K},\quad
 \epsilon=\frac1{8K^5T^3},\quad L=\log(1/\epsilon).
$$
Thus, with $x=\log K$, $c=8\cdot32^3$ and $k=\log(c\kappa)$,
$$
 L=8x+\log c+3\log\lambda,\qquad
 u'=v,\quad (s v)'=w-4\lambda s,\quad
 w'=\frac{\epsilon\phi}{s u^3},\quad \phi'=\frac1u .
 \tag{5}
$$
The output section will always be at $s=2$, well after the turn. Write
$$
 K_+=P(2T),\quad f_+=F(2T),\quad
 d_+=\frac{h(2T)}{2TK_+},\quad e_+=\frac{p(2T)}{K_+},\quad
 \sigma_+=\frac{2T}{32K_+}.
 \tag{6}
$$
The next scales are $K_+,32K_+$. In their variables the initial data are
$(u,v,w,\phi)=(d_+\sigma_+,e_+,1,K_+ f_+)$ at $s=\sigma_+$.

Here and below $o_{C^1}(1)$ means a quantity and its first derivatives in the specified coordinates tend uniformly to zero. A power error means $O(K^{-\eta})$ for some fixed $\eta>0$, which may decrease between estimates. We use the elementary Cauchy estimate in the following way. A uniform holomorphic error on polydiscs of fixed small radius around the real data has the same order for first derivatives on smaller discs. For an initial flux $I$ allowed to vary on a disc of radius proportional to $M$, its derivative gains a factor $1/M$. Logarithmic variables are complexified by exponentiation. All logs of near-positive ratios use the branch at the positive reals. We complexify **one passage at a time**, never an infinite iterate. In these estimates every straight or log-affine segment between analytic endpoints is parametrized over a fixed real interval. Its parametrization is holomorphic in the inputs, and absolute values in path bounds serve only for estimates. Analytic dependence follows by local Picard iteration and continuation along the segment while the bounds keep denominators nonzero.

## 3. The passage estimate

Here are three sets of inputs. Each is used along sequences $K\to\infty$.

* **Axis.** Start at zero with $u(0)=1-\lambda$, $w(0)=v(0)=2\lambda-1$, $\phi(0)=0$, $0<\lambda\le3/4$, $L\to\infty$. Use $M=L$ and the coordinates $(x,L)$.
* **Middle.** Start at $s=1/2$ with $(u,v,w)$ equal to the values of
  $U_\lambda=(1-s)(1-\lambda+\lambda s)$, $U_\lambda'$, $2\lambda-1$, plus a vector $E=o(1)$, respectively. Here $1/2\le\lambda\le1$, $\phi=I$, $0\le I\le K^{2/3}$ and $M=L+I$. The coordinates are $x,\lambda,E,I$. Use discs of fixed small radius for the first three and of radius $\rho M$ for $I$, with fixed small $\rho>0$. For estimates of convergence in this case, $E$ tends to zero. Derivatives with respect to $E$ are only required to be bounded for the normalized outputs.
* **Regular return.** Take $\lambda=1$, start at $\sigma$ with $(d\sigma,e,1,J)$, where
  $K^{-2}\le\sigma\le K^{-1/2}$, $K^{1/3}\le J\le K^{3/2}$ and $(d,e)$ are in a fixed small closed neighborhood of
  $(d_*,e_*)=((1-\log 2)/2,1/2)$. Use $M=J$ and coordinates $(x,\log\sigma,\log J,d,e)$.

In each case $\Delta=\epsilon M\to0$. The assertion is
$$
 K_+=\frac{\kappa K}{\epsilon M}(1+o(1)),\qquad
 f_+=\frac M K(1+o(1)),\qquad
 (d_+,e_+)=(d_*,e_*)+o(1).
 \tag{7}
$$
The errors are $o_{C^1}(1)$ with the derivative conventions above (for $I$ use $M\partial_I$). In the regular case the errors including derivatives are power errors. We prove the estimate, paying particular attention to the two long ends of the passage.

### 3.1 Approach to a descending height

If $w$ is frozen at its initial value, the axis and middle profiles with $E=0$ are $U_\lambda$. For the regular return the frozen profile is
$$
 s-s^2+\sigma\{d-1+\sigma+(e-1+2\sigma)\log(s/\sigma)\}.
 \tag{8}
$$
It is bounded below by a positive multiple of $s$ up to $s=1/4$ for small $\sigma$. For example the derivative of the frozen profile there is
$1-2s+(e-1+2\sigma)\sigma/s$, positive uniformly by checking the endpoints (it is concave). The bound continues up to $s=3/4$ by (8). While $|u|\ge c_1|s|$,
$$
 |\phi-J|\le C(1+\log |s/\sigma|),\qquad
 |w-1|\le C|\epsilon|(|J|+1)|\sigma|^{-3}=O(K^{-1/2}).
$$
Indeed the logarithm is integrable against $z^{-4}dz$ on $[1,\infty)$. Integrating $(sv)'$ and then $u'$ bounds the errors in $v$ and $u/s$ by the last order. This closes the lower bound by continuation. For nearby complex inputs take the path from $\sigma$ to $3/4$ with $\log s$ affine in a real parameter. Its argument stays small, $|ds|\le 2\,d|s|$, and (8) divided by $s$ changes by $O(\rho)$ from the real comparison at the corresponding moduli, by boundedness of $(1+\log z)/z$. This proves the same estimates there.

For the other two inputs up to $s=3/4$, $U_\lambda$ is uniformly separated from zero on the part in use. Ordinary integral estimates give errors $O(|E|+|\epsilon|(1+|I|))$ in $(u,v,w)$, setting $I=E=0$ on the axis. At zero use $\phi=O(s)$ and $v=s^{-1}\int_0^s(w-4\lambda z)\,dz$. These integral equations also give holomorphic dependence by local iteration. The flux change is bounded on this interval.

Continue to a small fixed descending height $u=\delta$ by ordinary dependence and the transverse crossing of the frozen polynomial. One may first continue to a fixed height smaller than the minimum at $3/4$ and use height as independent variable from there. The derivative on this last part stays separated from zero. To make the complex continuation explicit, start at $3/4$ with its actual complex height and use the straight height segment to the chosen fixed section. The frozen real slope is bounded away from zero on this compact part, uniformly over the stated input sets. At $\delta$,
$$
 s=1+O(\delta)+o(1),\quad v=-1+O(\delta)+o(1),\quad
 w=O_\delta(1),\qquad \phi=I+O_\delta(1)
$$
for the first two inputs. In the regular case take $\delta=1/K$ (fixed at the real centre of the complex neighborhood). Then the first two errors from $1,-1$ are power errors, $w=O(1)$, $\phi=J+O(\log K)$. Indeed the extra change of $w$ is $O(|\Delta|/\delta^2)$ and that of $\phi$ is $O(1+|\log\delta|)$ under a fixed lower slope bound. Comparison in height with the frozen profile preserves this bound, since the equations for $s,v$ have bounded Lipschitz constants there with $w$ as input. For complex data all these sections are analytic continuations of the real descending sections.

### 3.2 Incoming neck and core

Take $B_0$ a large fixed number. Descend from $\delta$ to $u=B_0\Delta$ using $\log u$ affine along the path (so $|du|\le -2\,d|u|$ on the descending path). In the height equations use $ds/du=1/v$. While $|v+1|\le1/2$ and $s$ stays near one,
$$
 |\phi|\le C|M|,\quad
 |w|\le C(1+|\Delta|/|u|^2),\quad
 |v+1|\le C\delta+o(1)+C|\Delta|/|u|.
 \tag{9}
$$
For fixed small $\delta$ the initial $w$ is uniformly bounded for sufficiently large $K$ since it tends to the frozen value. The first bound follows by integrating $1/(uv)$, the second by integrating $w' /v$, and the third by integrating $(w-4\lambda s-v)/(sv)$. Also $s$ changes by $O(\delta)$. This continues the estimates through the endpoint. With small fixed nonzero $E$ add $O(|E|)$ to the errors in $s,v$. In particular, for $E=0$ or $E\to0$, at $u=B_0\Delta$ we have $s\to1$, $\phi/M\to1$. To see the latter, the added flux is
$$
 \log\frac{\delta}{B_0\Delta}
 +O\big((C\delta+o(1))\,|\log|\Delta||+1\big)
$$
for fixed $\delta$ (the term $|\Delta|/|u|$ costs $O(1)$).
Use $\log(1/\Delta)=L-\log M$, then let $\delta$ decrease. For the regular case $\phi/M=1+O((\log K)/J)$ throughout this descent in modulus of the error, and $s-1$ is power small.

In the core put $y=u/\Delta$, $z=\Delta w$, $G=\phi/M$ and $ds=\Delta\,d\xi$, taking $\xi=0$ at $y=B_0$. Exactly,
$$
 \dot y=v,\qquad \dot v=(z-\Delta(4\lambda s+v))/s,\qquad
 \dot z=G/(s y^3),\qquad \dot\phi=1/y .
 \tag{10}
$$
At fixed incoming heights the limiting $v,z$ are the branch
$$
 z_0(y)=-\int_y^\infty\frac{dt}{v_0(t)t^3},\qquad
 v_0^2(y)=1-2\int_y^\infty z_0(t)\,dt,\qquad v_0(\infty)=-1 .
 \tag{11}
$$
Here are details of the limit and its uniformity. From (9), $|z|\le C(|\Delta|+|y|^{-2})$ and $|v+1|\le C\delta+o(1)+C/|y|$. On any bounded subinterval of incoming $|y|\ge B_0$ the logarithmic path in $y$ tends in $C^1$ to the real interval, since its ending argument is zero and its angular rate in $\log |y|$ is $O(1/\log(\delta/|\Delta|))$. The height equations give compactness on each such interval. Letting $\delta$ go to zero gives the boundary values in (11). Equivalently one may split the integrals at a large fixed height $N$ and use the bounds at $N$, first letting the scales diverge and then $N\to\infty$. The small fixed descending section can be changed without affecting the analytic endpoint. For real inputs this follows by uniqueness, and for complex inputs by continuation of the same analytic germ. The two successive integrals in (11) contract on $|v_0^2-1|\le1/2$ in sup norm for large $B_0$, with constant $O(1/B_0)$. Thus the limit is unique also for the complex perturbations.

For clarity, in the regular case there is a power rate. The limiting branch extends to $|y|\ge B_0$ as a function analytic in $1/y$ by the same contraction (integrate along rays or integrate convergent series in $1/y$). Compare on the path starting at $y_i=\delta/\Delta$. Let $D_v$ be the supremum of $|v-v_0|$ on it and $q$ a power bound on $|s-1|+|G-1|$ and the initial velocity error. Subtracting the height equations gives
$$
 |z-z_0|\le C(|\Delta|+|y_i|^{-2})+
 C(q+D_v)|y|^{-2}.
$$
Integration of the equation for $v^2$ gives
$$
 D_v\le C(q+\delta+|y_i|^{-1})+C D_v/B_0.
$$
This proves the rate. The estimates also justify boundedness on fixed small $E$ discs in the middle case. Indeed, with $|E|$ small, (9) has an additional $O(|E|)$, and the differences $|s-1|,|G-1|$ on the descent need not both be small at the initial height. In the last comparison integrate the $G-1$ term with the weight $|y|^{-2}d|y|$ after the two integrations. Its integral is $O((|E|+\delta+o(1))/B_0)$ by the flux estimate at bounded heights and the integrable majorant. The initial $v$ and the integrated $\Delta$ terms cost $O(|E|+\delta)+o(1)$. Thus the data at $B_0$ can be kept in any fixed small neighborhood of the limiting data.

The real orbit $Y$ of (11), continued by $Y'''=1/Y^3$, is positive, turns once and has $Y''\to\kappa>0$, $Y'\sim\kappa\xi$, $Y\sim\kappa\xi^2/2$ at the right end, as in Section 5 of the proposal. By (10) the solutions converge on every fixed core interval to this orbit and $G\to1$, with power errors for regular returns. This uses ordinary continuous dependence on a compact set with $y$ away from zero. For real inputs the turn is simple.

### 3.3 Outgoing estimates and differentiation

Take a sufficiently large fixed positive time $H_0$ on the outgoing branch. For the qualitative conclusion we may stop the core at any fixed $H_1\ge H_0$. For the regular rate we may take $H_1=K$ (the real reference value, fixed during complex differentiation). To justify this, compare (10) with $Y$ on $[H_0,K]$. Use the supremum $D_1$ of
$$
 |y-Y|/\xi^2+|v-Y'|/\xi+|z-Y''|
$$
up to the current time, initially assuming it small. Then $|s-1|$ is power small, $|\phi-\phi(H_0)|=O(1)$, and $|G-1|$ is power small. Hence
$|\dot z-Y'''|\le C(\text{power error}+D_1)\xi^{-6}$.
In $\dot v$ the extra terms besides $z-Y''$ are bounded by a power error, since $|\Delta| K$ is power small. Integrating first the curvature and then twice more gives
$D_1\le\text{power error}+C H_0^{-5}D_1$. This closes the comparison for fixed large $H_0$. Also $|\kappa-Y''(K)|=O(K^{-5})$.

For the rest of the path use $\mathcal U=\Delta u$, $\mathcal V=\Delta v$, $Z=\Delta w$. Starting at $s_1=s(H_1)$, integrate on the straight segment to 2. The equations are
$$
 \mathcal U'=\mathcal V,\quad (s\mathcal V)'=Z-4\lambda\Delta s,\quad
 Z'=G\Delta^5/(s\mathcal U^3),\quad \phi'=\Delta/\mathcal U .
$$
For $q=|s-s_1|$ one has $|\mathcal U|\ge c_2(H_1|\Delta|+q)^2$.
Indeed initially $\mathcal U=\Delta^2 y(H_1)$, $\mathcal V=\Delta v(H_1)$.
As long as $Z$ is close to $\kappa$, the two integrations along the segment give this lower bound by taking real parts. In the integrated expression the initial terms have sizes comparable to $(H_1|\Delta|)^2$ and $q H_1|\Delta|$, the forced term to $q^2$, and all lie in a fixed narrow sector about the positive axis. Here $s_1$ is close to 1, the segment direction close to positive real and $\arg\Delta$ small. This argument is uniform for small complex neighborhoods. It gives
$$
 |\phi-\phi(H_1)|\le C/H_1,\qquad |Z-Z(H_1)|\le C/H_1^5
$$
by integration, closing the assumed bound on $Z$. Thus $Z(2)\to\kappa$ and $\phi(2)/M\to1$. In the qualitative case first take the scale large for each fixed $H_1$, then take $H_1$ large. In the regular case the errors are power small. Integrating the first two equations gives
$\mathcal V(2)\to\kappa/2$, $\mathcal U(2)\to\kappa(1-\log 2)$ with the same rates. This proves (7). For real data $v$ is positive after the core on this segment.

All one-step comparisons were on fixed small complex neighborhoods in the coordinates stated above. For the middle case take $E=0$ for convergence there, and take a small fixed $E$ disc for boundedness, using a fixed sufficiently large $H_1$ for the latter. Cauchy estimates give bounded $E$ derivatives and bounded mixed derivatives on smaller discs, so convergence in the other variables persists for $E=o(1)$. This proves the derivative statements of (7). No estimates of a solution at a fixed complex radius across a moving thin minimum are needed.

## 4. The infinite tail

For regular returns write $\ell=\log F$ for the log of the **starting** flux. In the coordinates $x,\ell,\log\sigma,d,e$, (7) gives
$$
 x_+=8x-\ell+k+O_{C^1}(K^{-\eta}),\qquad
 \ell_+=\ell+O_{C^1}(K^{-\eta}),\qquad
 \log\sigma_+=\log2+x-x_+ .
 \tag{12}
$$
The remaining two outputs are constants up to power errors. The regular region is invariant at large $K$ because $x_+/x$ lies between $7.5-o(1)$ and $8+2/3+o(1)$, $J_+=K_+ f_+\sim\kappa c K^8$ and $\sigma_+=2K/K_+$. These bounds are strictly inside the required inequalities at the next step.

Let $A_0$ denote the unlogged phase amplitude with the first regular bubble indexed zero. Its downward unit crossing satisfies $t/(32K)\to1$. Indeed the initial physical height is $\asymp K^2\sigma$ (possibly only of constant order), and it increases first by (8) and (5), then stays large on fixed interior intervals. The frozen slope is bounded away from zero on each side away from its one maximum, and near the maximum $v'<0$ by (5). In the descent $u=1/(32K^2)$ lies between the outer section and the core, with $\Delta\ll K^{-2}$. The slope is negative there by (9). The core stays below unit physical height on every fixed scaled interval, then increases to the output. At every subsequent start $K_+^2\sigma_+\to\infty$, so these give all successive late downward crossings. An initial omission or insertion only changes the representative by a power of eight. In particular
$$
 A_0=\frac12\lim_{j\to\infty}8^{-j}x_j .
$$
For regular starts, (12) implies
$$
 \log f=\ell+O_{C^1}(K^{-\eta'}),\qquad
 A_0=\frac12\left(x+\frac{k+n}{7}\right)+O_{C^1}(K^{-\eta'})
 \tag{13}
$$
for some $\eta'>0$. Indeed the derivative of a single real log-step has norm bounded by a constant $C_0$, so derivatives of the $j$th error after composition are bounded by $C C_0^j\exp(-\eta\,7^j x)$. These are summable even without the phase weights. Sum the flux increments first, then sum $8^{-j-1}(x_{j+1}-8x_j)$, replacing each $\ell_j$ by $\log f$ with a summable power error. This is a derivative estimate of the **true limits**.

Every nonflat solution enters this region locally smoothly. Indeed take a late upward unit crossing at $t=\tau$ in the proposal, with $K=P(\tau)$. The cited estimates give $\tau=K^{1/8+o(1)}$, $p(\tau)/K=o(1)$ and bounded flux converging to a positive limit. On $[\tau,2\tau]$, $h$ increases since $P-t/8>0$ and $p(\tau)>0$, so $P$ changes by $O(1)$ by (4) and the flux bound. Integration gives $p(2\tau)/P(2\tau)\to e_*$ and $h(2\tau)/(2\tau P(2\tau))\to d_*$. The regular inequalities are strict. The chosen crossing persists smoothly by transversality and regular dependence at the axis. Therefore the map is $C^1$ everywhere in its domain.

For a first passage of (7) whose output is regular, index the **output** bubble zero and put
$$
 A=A_0(\text{output}),\qquad Q=2A-8n/7-k/7 .
$$
Then, by (7) and (13),
$$
 n=x-\log M+o(1),\qquad Q=L+\log\kappa+o(1).
 \tag{14}
$$
The same derivative rules as in (7) apply. The cancellation in $Q$ is useful when the initial scaled flux varies. For a middle start with $\lambda=1$ it is convenient instead to index the middle bubble zero, using $\mathcal A=A/8$. Put $X=x$. We get
$$
 n=X-\log(8X+\log c+I)+o(1),\qquad
 \mathcal A=\frac X2+\frac{n+k}{14}+o(1).
 \tag{15}
$$
With $M=8X+\log c+I$ the derivative errors in $X$ are $o(1)$ and those in $I$ are $o(1/M)$, with bounded derivatives in the state errors $E$. In particular, at fixed $E=o(1)$,
$$
 \det\frac{\partial(n,\mathcal A)}{\partial(X,I)}
       =\frac{1+o(1)}{2M}.
 \tag{16}
$$
All middle outputs in (15) are regular since $K_+\asymp K^9/M$, $J_+\sim\kappa c K^8$ and $\sigma_+=2K/K_+$. These computations also justify (14) after differentiation, since log-output derivatives are bounded in the indicated scaled coordinates.

## 5. Escape via the first polynomial bubble

For axis data define
$$
 K=\sqrt{(b/4)^2+a/8},\quad
 T=\text{positive zero of } a+bt/4-t^2/32,\qquad
 a=32K^2\lambda(1-\lambda),\quad b=4K(2\lambda-1).
 \tag{17}
$$
These are exact input coordinates, with $0<\lambda<1$. The positive orientation of $(a,b)$ agrees with $(x,\lambda)$ and $(x,L)$ since the determinant in $(x,\lambda)$ is $128K^3$. Write $D=-\log(1-\lambda)$. The identity
$$
 \epsilon/(1-\lambda)^3=1/(8K^2 a^3)
 \tag{18}
$$
separates the regimes. By escape we mean leaving compact subsets of the **unpunctured** half-plane. Along any escaping sequence, after a subsequence, either $K^2a^3\to\infty$ or $a\to0$ with bounded $\beta$. Indeed $K^2a^3=\beta^2/16+a^4/8$, and bounded $a,\beta$ away from $a=0$ keep the data compact. In the first regime $K\to\infty$, $L\to\infty$ and $L-3D\to\infty$.

First consider $L\ge x$, $D\le x$ in this regime.

* If $\lambda\le3/4$, use the axis case. The output is regular since $x_+=x+L-\log L+O(1)$, $\log J_+=L+O(1)$, and
  $-\log\sigma_+=(8x+2L)/3-\log L+O(1)$.
  For $1\le L/x\le8+o(1)$ the limiting ratios to $x_+$ are strictly inside the regular bounds. Thus $n\to\infty$ and (14) has determinant $1+o(1)$ in $(x,L)$.
* If $\lambda\ge3/4$, use the middle case. At $s=1/2$ the error $E$ and the error in $\phi$ relative to
  $I=D+\log(2-\lambda)$ are power small with first derivatives in $(x,D)$. In fact $U_\lambda\asymp 1-\lambda+s$ up to that section. Under this lower bound, $|\phi|\le C\log(1+s/(1-\lambda))$ and $|w-w(0)|\le C\epsilon/(1-\lambda)^3=O(K^{-5})$, by rescaling $s$ by $1-\lambda$ in the integral. This gives the same relative bound in $u$ and an $O(K^{-5}(1+D))$ flux error, closing the estimate. Integrating $1/U_\lambda$ gives the stated $I$. The comparisons hold on small complex discs in $(x,D)$ since $1-\lambda$ then stays in a small sector. In (14) treat $\lambda$ and $I$ as independent before substitution. Then
  $n_x=1+o(1)$, $n_D=-(L_D+I_D)/M+o(\lambda_D+1/M)$,
  $Q_D=3\lambda_D/\lambda+o(\lambda_D+1/M)$ and $Q_x=8+o(1)$, where $\lambda_D=1-\lambda$. Thus
  $$
   \det\frac{\partial(n,Q)}{\partial(x,D)}
   =\frac{3\lambda_D}{\lambda}+\frac{8 I_D}{M}
     +o(\lambda_D+M^{-1}) .
   \tag{19}
  $$
  Here $I_D=1-\lambda_D/(2-\lambda)$ is bounded below, and $L_D/M=o(\lambda_D)$. Again $n\to\infty$ with positive determinant.

In both cases $\det\partial(n,\theta)/\partial(a,b)>0$ since $\log_8 A$ is increasing. The remaining two ends require a more accurate treatment of the early part of a large bubble.

## 6. Resetting the pressure scale

The following early-interval calculation avoids multiplying a small pressure error by a large logarithm. Temporarily use $K=N$, $T=32N$ in (5). Suppose $N\to\infty$, $0<\alpha\le C/N$, $|\log\alpha|=O(\log N)$. Use one of the starts

* at zero, $u(0)=\alpha$, $w(0)=v(0)=1+O(\alpha)$, $J=\phi(0)=0$,
* at $\alpha$, $(u,v,w,\phi)=(d\alpha,e,1,J)$, with $d,e$ close to $d_*,e_*$ and $0<J\le N^{3/5}$.

Suppose
$$
 \zeta=\frac{1+J}{cN^8\alpha^3}\to0 .
$$
Let $w_c=w(N^{-1/2})$, $X=\log(Nw_c)$. Use the new scale $\exp X$ with $\lambda=1$ and sample at its middle, i.e. at the old $s=w_c/2$. The inputs to (15) then satisfy
$$
 \begin{split}
 w_c&=1+O(\alpha+\zeta),\qquad E=O(N^{-\eta}),\\
 I&=\log(1/\alpha)+o(1) \quad\text{at the axis start},\\
 I&=w_c J+\log(1/\alpha)+O(1) \quad\text{at the other start}.
 \end{split}
 \tag{20}
$$
The error estimates hold with first derivatives in $\log N,\log\alpha$, and, where applicable, $\log J,d,e$. For the axis take the initial $O(\alpha)$ analytic and of the same order on the small log discs, as it is below.

To verify (20), set $z=s/\alpha$, $U(z)=u(\alpha z)/\alpha$. The equations are
$$
 (zU')'=w-4\alpha z,\quad
 w_z=\frac{\phi}{cN^8\alpha^3 z U^3},\quad \phi_z=1/U.
$$
On the interval up to $z=w_c/(2\alpha)$ the frozen $U$ is comparable to $1+z$. For the second start its formula is
$d+z-1+(e-1)\log z-\alpha(z^2-1-2\log z)$, $z\ge1$. The same bound holds for the true $U$. A provisional lower bound on $U$ gives $|\phi-J|\le C\log(1+z)$ and $|w-w_{\rm in}|\le C\zeta$ by integration, with $\phi=O(z)$ at the axis. Thus the error in $U$ is $O(\zeta z)$. This argument first runs to the cut and then up to the indicated endpoint. Put $z_c=N^{-1/2}/\alpha$. For $1\le z\le z_c$ we have
$$
 |w-w_c|\le C\zeta(1+\log z)/z^3,
$$
and beyond $z_c$ use the same bound evaluated at $z_c$. Below one at the axis use $O(\zeta)$. Integrating twice, with $q_c=\zeta(1+\log z_c)/z_c^3$, gives
$$
 U=w_c z-\alpha z^2+R,\quad
 |R|+|z R'|\le C(1+\log(1+z))+C q_c z .
 \tag{21}
$$
In the axis case $R-1$ and $zR'$ have the sharper bound $C\zeta(1+\log(1+z))+C q_c z$.
Since $z_c\ge c_1 N^{1/2}$, the middle state in the new variables, $(u/w_c^2,v/w_c,w/w_c)$, has power errors.

For the flux integrate $w_c/U$. Above any fixed large $Z_0$ the cost of dropping $R$ is at most
$C(1+\log Z_0)/Z_0+C q_c|\log\alpha|$ by (21). The remaining primitive is $\log z-\log(1-\alpha z/w_c)$, with endpoint value $\log(w_c/\alpha)$. For the axis start the integral up to $Z_0$ tends to $\log(1+Z_0)$, giving zero constant after $Z_0\to\infty$. For the other start a bounded constant suffices. The estimates extend to small fixed complex log discs by using paths close to the positive rays with $\log z$ affine between successive nonzero endpoints, splitting at $1$ and $Z_0$ where needed. The estimates with $z$ replaced by its modulus still hold. In particular the frozen lower bounds persist by the small arguments and boundedness of $(1+\log|z|)/|z|$ above one. The primitive uses the same branch throughout. Cauchy estimates prove the derivative assertions. This argument explains why it is important to use the **measured** pressure $Nw_c$ in $I$.

### 6.1 Positive initial pressure, $D\ge x$

Continue to assume $K^2a^3\to\infty$. In (20) set $N=K$, $\alpha=\lambda(1-\lambda)$ and start at the axis. These are (17) expressed with $T=32K$. Then $\zeta=1/(8K^2a^3)\to0$ and $D=O(x)$ by (18). Thus, in $(x,D)$,
$$
 X=x+o_{C^1}(1),\qquad I=D+o_{C^1}(1).
$$
Since $M\asymp x$, the power errors in $E$ cost $o(1/M)$ in the determinant. Equations (15)–(16) give $n\to\infty$ and positive orientation in $(n,\theta)$.

### 6.2 Small first bubble relative to the pressure scale, $L\le x$

Here $\lambda\to0$, $L\to\infty$. Apply the axis case of (7) with $M=L$. Its output need not yet be regular. Set
$$
 N=K_+,\quad \alpha=\sigma_+,\quad J=Nf_+,\quad d=d_+,\quad e=e_+ .
$$
In $(x,L)$, with $y=\log N$,
$$
 \begin{split}
 y&=x+L-\log L+\log\kappa+o_{C^1}(1),\\
 \log J&=L+\log\kappa+o_{C^1}(1),\\
 \log(1/\alpha)&=y-x-\log(2\lambda)
 =\tfrac83 y-2L+\tfrac53\log L+O(1).
 \end{split}
 \tag{22}
$$
The last bounded term is a constant plus $o_{C^1}(1)$. In particular $J\le N^{3/5}$, $\alpha\le C/N$ (the lower limiting ratio $\log(1/\alpha)/y$ is at least $5/3$), and
$$
 \zeta=\frac{1+J}{8}\,\epsilon(K/N)^5=O((L e^{-L})^5).
$$
Apply (20). We have $X=y+o_{C^1}(1)$ and $I=w_c J+\log(1/\alpha)+O_{C^1}(1)$. At fixed $X$, differentiation in $L$ gives
$I_L|_X=(1+o(1))J$, since $J\to\infty$ and (22) has bounded first derivatives for all the log quantities. Also $X_x=1+o(1)$ at fixed $L$. Thus $\partial(X,I)/\partial(x,L)$ has positive determinant asymptotic to $J$. The two columns of the derivative of $(n,\mathcal A)$ are bounded by (15), since $I_x,I_L=O(J+1)$ and $M\gtrsim J+X$. The omitted state errors and derivatives are power small in $N$ and hence $o(J/M)$. Using (16) proves the positive sign again, and $n\to\infty$ since $I\le\exp(2X/3)$ eventually.

This exhausts escaping sequences with $K^2 a^3\to\infty$. In particular it does not require the total flux increment after the first neck to be relatively small compared to that neck's incoming flux.

## 7. The bounded inner parameter

Let $a\to0$ with $\beta=b a^{3/2}$ in a fixed compact interval. Set $z=t/a^{5/2}$, $U=h/a$, $w=a^{3/2}P$, $g=F/a^{3/2}$. Now
$$
 (zU')'=w-4\delta z,\quad w'=g/(8z U^3),\quad g'=1/U,\qquad
 \delta=a^4/32 .
 \tag{23}
$$
The initial values are those of (1). At $\delta=0$ there is a global positive solution. For completeness $w$ is increasing, so $U'\ge\beta/4$. At a putative first finite endpoint with $\liminf U=0$, $U$ is therefore at most a constant times the distance to the endpoint. Then $w'$ is at least a positive multiple of the inverse cube of that distance and $(zU')'=w$ forces $U'\to+\infty$, a contradiction. A positive lower bound gives ordinary continuation. Eventually $w>0$ since otherwise $U$ is nonincreasing, $g\ge z$, and $w'\ge1/8$. Thus $U\ge c_1 z$ for large $z$ and $g=O(1+\log z)$. It follows that $w$ has a finite positive limit $m$ and
$$
 w-m=O((1+\log z)/z^3),\qquad
 U=m z+O(1+\log z),\qquad U'=m+O(1/z).
$$
This proves convergence in (2).

Let $z_c=a^{-1}$, $m_a=w(z_c)$ in (23), $X=\log(a^{-3/2}m_a)$. The middle section of (15) is $z=m_a/(2\delta)$. We claim, in $(\log a,\beta)$,
$$
 m_a=m+o_{C^1}(1),\qquad E=O_{C^1}(a^\eta),\qquad
 I=\tfrac83 X+H(\beta)+o_{C^1}(1).
 \tag{24}
$$

Here are uniformity details for this matching. For each real parameter start sufficiently far out at a fixed $Z_0$ in the gravity-free estimates just proved. Up to $Z_0$ the data vary analytically in nearby complex $\beta,\delta$. For $\delta=0$ this continuation stays in a small sector about linear growth after $Z_0$. Indeed, as long as $|U|\ge c_1 |z|$ the additional change in $w$ is bounded by $C(1+\log Z_0)/Z_0^3$. Integrating $(zU')'=w$ preserves the lower bound with room by choosing $Z_0$ large and shrinking the neighborhood. This gives the same convergent integrals for complex $\beta$, so $m$ and $H$ are locally analytic. Use finitely many neighborhoods on each compact real interval.

For small nonzero $\delta$, up to the cut and then up to $m_a/(2\delta)$, the corresponding comparison is with $m z-\delta z^2$. More explicitly the initial errors at $Z_0$ in $U/Z_0,U',w$ relative to $m,m,m$ are arbitrarily small for large $Z_0$ and small $a$. A provisional linear lower bound gives the same small tail change in $w$. Integrating gives $U/z=m-\delta z$ up to a uniformly small error (the data term from the slope is proportional to $Z_0\log(z/Z_0)/z$). First this proves the bound through the cut and $m_a\to m$, then to the endpoint since $|\delta z|\le |m_a|/2$ there. The same construction works on small complex discs in $\log a,\beta$ using the paths of Section 6. In particular the argument does not require solving through a complex zero of the quadratic.

On $Z_0\le |z|\le |z_c|$ the difference $w-m_a$ is bounded by $C(1+\log|z|)/|z|^3$, and after the cut by $q_c=C(1+\log|z_c|)/|z_c|^3$. As in (21),
$$
 U=m_a z-\delta z^2+R,\qquad
 |R|+|z R'|\le C(1+\log |z|)+C q_c |z|.
$$
At the endpoint the variables of (15) are $(\delta U/m_a^2,U^\prime/m_a,w/m_a,m_a g)$, so the first three have the claimed power accuracy. The constants can be fixed using a single starting $Z_0$ before splitting the integral at an arbitrarily large $Z\ge Z_0$. In the integral of $m_a/U$ above $Z$, dropping $R$ costs at most $C(1+\log Z)/Z+C q_c|\log a|$. The resulting upper primitive equals $\log(m_a/\delta)$ and the lower one tends to $\log Z$. The part below $Z$ tends to $m g_0(Z)$, where $g_0$ solves (1). Letting $Z$ increase proves
$$
 I=\log(32m_a/a^4)+\lim_{Z\to\infty}(m g_0(Z)-\log Z)+o(1).
$$
Subtract $\tfrac83 X$ and use Cauchy estimates as above to obtain (24).

On compact $\beta$ intervals, $X_{\log a}=-3/2+o(1)$, so $(X,\beta)$ are local coordinates. Equations (15), (24) give
$$
 n_X|_\beta=1+o(1),\quad
 n=X-\log((32/3)X)+o(1),\quad
 \mathcal A=\frac{4n}{7}+\frac12\log((32/3)n)+\frac{k}{14}+o(1).
 \tag{25}
$$
Thus for each sufficiently large $n$ the small-$a$ branch is a single graph on the prescribed compact interval, with $a\asymp(f/n)^{2/3}$. By (16), (24) and the power bounds for $E$, differentiation along that level gives
$$
 \left.\frac{\partial\mathcal A}{\partial\beta}\right|_n
 =\frac{\det\partial(n,\mathcal A)/\partial(X,\beta)}
        {n_X|_\beta}
 =\frac{H'(\beta)+o(1)}{2M},\qquad M\sim(32/3)n .
$$
Passing to $\log_8\mathcal A$ and integrating on a compact interval proves (3), including its $C^1$ assertion. The use of the common map in (16) is essential. Subtracting the two undifferentiated $o(1)$ errors in (25) would not establish (3).

## 8. From local signs to the whole fibre

The estimates show $f\to0$ at the escaping end, by the subsequence dichotomy after (18). At the flat puncture $f\to\infty$, since at each fixed radius $F(r)\to r^2$ and $F$ increases. On the rest of the domain $f$ is continuous and strictly positive. Consequently the flux and the pair are proper.

Use the oriented plane coordinates $(\log a,b)$ with the origin removed. Orient loops enclosing the origin counterclockwise. In output coordinates $(n,\theta)$ we obtain degree $+1$ by a boundary homotopy. On a compact annulus with inner $n$ below the target and outer $n$ above it, deform the first coordinate linearly to an increasing radial function having these endpoint inequalities. The phase, of winding one by the proposal, is homotopic to the polar angle in turns by lifting their difference. These homotopies avoid the target on the boundary. The resulting degree is one, proving surjectivity and degree $-1$ in $(f,\theta)$.

For all sufficiently large $n$, the level has no flux critical point. Otherwise an escaping sequence of such points would contradict the positive determinants of Sections 5–6 or $n_X|_\beta>0$ in Section 7. Likewise there are fixed $B_1<\infty$ and $n_1$ such that
$$
 \det\frac{\partial(n,\theta)}{\partial(a,b)}>0
 \quad\text{for }n>n_1,\quad |\beta|>B_1 .
 \tag{26}
$$
Indeed failure would supply a sequence with both $n$ and $|\beta|$ tending to infinity and hence $K^2a^3\to\infty$.

A regular large-$n$ level is a compact one-manifold, a finite union of circles. Choose a fixed disk about the puncture in the plane above, outside of which $dn\ne0$ (increase its radius using the escaping-end estimate). For high enough levels the disk lies entirely below the level, using $n\to-\infty$ at the puncture. A component not enclosing this disk would bound a disk outside it, forcing an interior extremum. Two enclosing components would similarly force an extremum on the intervening closed annulus. The constant case also contradicts $dn\ne0$. Thus there is one circle. Its outward normal points toward increasing $n$, so (26) means positive phase derivative in the positive loop orientation.

One subtlety is that bounded $\beta$ also occurs for **large** $a$. The determinant is strictly positive on all sufficiently high levels there as well, by $K^2a^3\ge a^4/8$. More precisely, for large $n$ any point with nonpositive determinant must lie on the small-$a$ graph of Section 7 for $|\beta|\le B_1$. Otherwise a sequence outside that graph with $n\to\infty$ and bounded $\beta$ would have $a\to\infty$ along a subsequence, or $a\to0$ and then belong to that graph. Compact intermediate $a$ is excluded by escape. Increase $B_1$ if necessary so it is positive.

It remains to control **all preimages**, including ones on the regular complement of that graph. We record why its phase range can be bracketed by a larger fixed graph. At fixed $n$, $\beta$ increases in the *negative* loop orientation on the small-$a$ graph, since $(a,b)\mapsto(X,\beta)$ reverses orientation and $n_X|_\beta>0$. We will use
$$
 H(\beta)\to-\infty\quad(\beta\to+\infty),\qquad
 H(\beta)\to+\infty\quad(\beta\to-\infty).
 \tag{27}
$$
A proof is given just below. Choose $B>B_1$ with $H(B)$ strictly below and $H(-B)$ strictly above the entire range of $H$ on $[-B_1,B_1]$. By (3) the lifted endpoint phases strictly bracket the inner graph's phase range for each sufficiently high level. On both added segments the phase increases in positive orientation by (26). The enlarged graph therefore has its minimum and maximum at its endpoints, strictly so away from them, with range of length $O(n^{-2})$. The remaining open arc of the circle has strictly increasing phase, and by winding one its lifted range is the open complementary interval up to the next translate. Thus no value on that open arc has another preimage, even on the graph. This proves assertions 1–3. The two sign implications after (3) follow from the same orientation, compactness of $[-B,B]$, and winding one.

### Proof of (27)

The following two rescalings are solely for the auxiliary equation (1). Write $N=|\beta|/4$. For positive $\beta$, rescale $s=z/N$ and keep $u$ unchanged, with $\widehat w=w/N$, $\phi=Ng$. Then
$$
 (z u_z)'=\widehat w,\qquad \widehat w'=\epsilon\phi/(z u^3),\quad
 \phi'=1/u,\qquad \epsilon=1/(8N^2).
$$
Here $\widehat w(0)=1$, so $u\ge1+z$ and $\phi\le\log(1+z)$. Hence $\widehat m=m/N=1+O(\epsilon)$, with tail $O(\epsilon(1+\log z)/z^3)$ above one. Integrating gives $u=1+\widehat m z+O(\epsilon(1+\log(1+z)))$. Thus $\lim(\widehat m\phi-\log z)=O(1)$ by integration. In original variables $H=\log N-\tfrac53\log m+O(1)\to-\infty$.

For negative $\beta$ use the same scaling with $\widehat w(0)=-1$. This is exactly the axis passage in (5) with the gravity coefficient $\lambda=0$, the same frozen $1-z$, and independent small $\epsilon=1/(8N^2)$. The proof of (7) uses only $L\to\infty$ and the displayed scaled equations in this case, so applies unchanged through $z=2$. With $L=\log(1/\epsilon)$ it gives $\widehat w(2)\sim\kappa/(\epsilon L)$, $\phi(2)\sim L$ and the positive outgoing $d,e$ of (6). Denote $P_2=\widehat w(2)$. For $z\ge2$, $u\ge c_2 P_2 z$ by integration. Hence
$$
 0\le\widehat m-P_2\le C\epsilon (L+1)/P_2^3
$$
by the flux bound $\phi(z)\le\phi(2)+C P_2^{-1}\log(z/2)$. The same integral from $z$ to infinity gives a bound $C\epsilon (L+1+\log z)/(P_2^3 z^3)$. Integrating the pressure tail shows $u=\widehat m z+O(P_2(1+\log z))$. Therefore $\int_2^\infty|\widehat m/u-1/z|\,dz=O(1)$. We obtain
$$
 H=\widehat m\phi(2)+\log N-\tfrac53\log(N\widehat m)+O(1)\to+\infty ,
$$
since the first term is asymptotic to $\kappa/\epsilon$. This proves (27) and completes the proof.

## 9. Number of preimages inside the exceptional arc

**Further conclusion.** There is a finite integer $N_*$ bounding the number of preimages of *every* pair with sufficiently small flux. More precisely put $d_0=21/(256\log 8)$. For any fixed real regular value $q$ of $H$, the pair
$$
 \left(f,\ \theta_0(f)+d_0\,\frac{q-H(0)}{n^2}\pmod 1\right)
 \tag{28}
$$
has, for all sufficiently small $f$ depending on $q$, exactly as many preimages as $H(\beta)=q$. All these preimages are regular. This statement does not require $H$ to be monotone.

Here are the smoothness details needed for counting near possibly degenerate critical points. In fact the full map is $C^\infty$, and (3) holds in every fixed $C^j$ norm on compact intervals.

* All the boundedness and convergence estimates on complex neighborhoods in the one-passage proof apply by Cauchy estimates to any fixed number of derivatives in smaller neighborhoods. In the middle estimate each differentiation in $I$ gains a factor $1/M$. For any derivative involving $E$ only boundedness after this scaling is asserted. The same observation applies to the power-small state errors and the convergent terms of (24) in log coordinates.
* For the regular tail, the $i$th derivative of a composition of $l$ log-steps is bounded by $C_i^{l+1}$ for fixed $i\ge1$. Indeed the highest derivative in the next composition enters linearly with bounded coefficient, and the other terms are products of lower-order derivatives, hence at most exponential in $l$ by induction. In the composed error the chain rule retains a factor $\exp(-\eta\,7^l x)$ at each order. Thus (13) holds with power errors through any fixed number of derivatives. This proves smoothness by the same local entry argument. After the first middle step the output log coordinates have bounded derivatives of positive order with the $I$ scaling above. The resulting error estimates for (15) therefore have the same higher-order interpretation.
* In (24) changing from $\log a$ to $X$ preserves the estimates since $X_{\log a}$ is separated from zero and all positive-order derivatives are bounded. At fixed $X$ the positive-order $\beta$ derivatives of $I$ equal those of $H$ up to $o(1)$, and its $X$ derivative is $8/3+o(1)$, with the corresponding higher derivatives. Write $M=8X+\log c+I$. After substitution, (15) implies for any fixed order
  $$
  n_\beta|_X=-(H'+o(1))/M,\qquad
  n_X|_\beta=1+o(1),\qquad
  (\mathcal A-X/2-(n+k)/14)_\beta|_X=o(1/M).
  $$
  The estimates persist under any fixed number of further $X,\beta$ derivatives in the sense that differentiated remainder terms have the same orders. This follows by the chain rule, since a $\beta$ derivative on the error in (15) either takes an $I$ derivative or pays a power-small state factor. Differentiation along a fixed level is $\partial_\beta-(n_\beta/n_X)\partial_X$ in these coordinates. Its $\partial_X$ coefficient and all fixed derivatives are $O(1/M)$. Thus the formula for $\partial_\beta\mathcal A|_n$ after (25) persists in all fixed orders along the level, and so does (3) after taking the logarithm. All uses of higher derivatives are for fixed finite orders.

Now $H$ is real analytic by Section 7 and nonconstant by (27). Every point of $[-B,B]$ has a neighborhood on which some derivative of positive order of $H$ is separated from zero. Choose a finite interval cover with these orders $j_i$. By the strengthened (3) the corresponding derivatives of the scaled phase are also separated from zero there for all sufficiently large $n$. On each interval any horizontal line has at most $j_i$ intersections by repeated Rolle's theorem. The lifted range on the whole graph has length less than one turn. Section 8 then gives the bound $\max(1,\sum_i j_i)$ for all phases.

Finally for fixed regular $q$, enlarge $B$ so that $H(B)<q<H(-B)$, that all roots of $H=q$ lie strictly inside, and that the bracketing property used in Section 8 still holds. This is possible by (27). There are finitely many roots, all simple. Uniform $C^1$ convergence gives one nearby root per simple root and none on the compact remainder, by separation from the target there. The open complementary arc contributes no other preimage. This proves (28).

### Tail signs for the one-dimensional test

The unknown derivative sign in this test is itself confined to a compact interval. In fact
$$
 H'(\beta)\sim -2/(3\beta)\quad(\beta\to+\infty),\qquad
 H'(\beta)\sim \kappa\beta\quad(\beta\to-\infty).
$$
To see this, take small fixed complex neighborhoods in $\log N$ in the proof of (27). On the positive side compare with $1+z$ on the real ray. The bound $|u|\ge(1+z)/2$ gives $|\widehat w-1|\le C|\epsilon|$ and hence maintains that lower bound. The integrable difference
$\widehat m/u-\widehat m/(1+\widehat m z)$ has integral $O(|\epsilon|)$ by the estimate on $u-(1+\widehat m z)$. Thus
$H=-(2/3)\log N+\log32+O(|\epsilon|)$ there.

On the negative side the complex passage estimates of Section 3 at $\lambda=0$ give the same relative $o(1)$ errors in $\widehat w(2)$ and $\phi(2)$ on these discs. For $z\ge2$ divide $u,\widehat w$ by $P_2$. Freezing $\widehat w/P_2=1$ gives
$2d+z-2+2(e-1)\log(z/2)$ with $d,e\to d_*,e_*$. Its real part is bounded below by a positive multiple of $z$ since the limiting derivative is at least $1/2$. The integral bound on $(\widehat w-P_2)/P_2$ in the proof of (27) closes this lower bound with room on the whole ray. Hence the same absolutely convergent tail estimate gives $H=(\kappa/\epsilon)(1+o(1))$ uniformly there. Cauchy differentiation in $\log N$ proves both signs, since $1/\epsilon=\beta^2/2$. In particular $H'$ has at most finitely many real zeros by analyticity. No numerical sign test on the intervening compact interval is used.
