# The universal entropy bound in PC-10308

## 1. What is being normalized?

Let $R$ denote counterclockwise rotation by $\pi/2$, $e_\theta=(\cos\theta,\sin\theta)$ and $t_\theta=Re_\theta$. An admissible sequence on a bounded planar $C^2$ domain $\Omega$ has $u_k\in H^2(\Omega)$, $\varepsilon_k\downarrow0$, $u_k\to u$ strongly in $W^{1,3}(\Omega)$ and uniformly bounded energy

$$
 F_\varepsilon(v;U)=\int_U\left(\varepsilon |D^2v|^2+
       \varepsilon^{-1}(1-|\nabla v|^2)^2\right)dx
$$

on $\Omega$. Write $m=R\nabla u$. Then $\operatorname{div}m=0$ and $|m|=1$ almost everywhere. PC-10308 asks about gradients of infinite total variation on $\Omega$. We retain that condition even for the necessity test below.

Let $S_m$ be the set of points with distinct approximate half-ball traces $m^\pm$ across a line with unit normal $n$ from the minus to the plus side. For a Borel set $B$, define the cubic jump **measure**

$$
 J_m(B)=\frac13\int_{B\cap S_m}|m^+-m^-|^3\,d\mathcal H^1.
$$

For a smooth circle entropy $\Phi$, meaning $\partial_\theta\Phi(e_\theta)=a(\theta)t_\theta$, put $\mu_\Phi=\operatorname{div}\Phi(m)$. The argument also works for $C^{1,1}$ entropies with Lipschitz $a$. A flux is **universally normalized** if, for every admissible sequence on every such domain, the production is a Radon measure and for every open $U\subseteq\Omega$,

$$
 |\mu_\Phi|(U)\le\liminf_k F_{\varepsilon_k}(u_k;U). \tag{1}
$$

This is a condition on the flux across fields and sequences. Write the class of fluxes satisfying it as $\mathcal E$. Define a separate number by testing chords,

$$
 C(\Phi)=\sup_{\substack{z,w,n\in S^1,\ z\ne w\\(z-w)\cdot n=0}}
          \frac{3|n\cdot(\Phi(z)-\Phi(w))|}{|z-w|^3}. \tag{2}
$$

It is finite. Up to ordering and reversing $n$, the states are $e_{\theta\pm\beta}$ with $n=e_\theta$ and $0<\beta\le\pi/2$. The normal difference is $-\int_{-\beta}^{\beta}(a(\theta+r)-a(\theta))\sin r\,dr$, bounded in absolute value by $2\operatorname{Lip}(a)\beta^3/3$. Since the chord has length $2\sin\beta\ge 4\beta/\pi$, the ratio is bounded.

**Normalization theorem.** Using [Tan, Wang and Wu (TWW), v2, Theorem A](https://arxiv.org/pdf/2612.40268v2), one has

$$
 \Phi\in\mathcal E\quad\Longleftrightarrow\quad C(\Phi)\le1,
 \qquad
 \bigvee_{\Phi\in\mathcal E}|\mu_\Phi|=J_m. \tag{3}
$$

The first equivalence holds whether the testing class includes BV limits or only infinite-variation limits. More generally the least nonnegative multiplier of the right side of (1) is $C(\Phi)$. The second equality is an equality of measures, so it gives the total mass asked for in the question.

**Attribution.** TWW prove the exclusion of diffuse entropy production. Formula (3) is an application of their theorem and the classical calibrations with the normalization step supplied here. The [disk construction](DISK.md) and the [finite-list estimates](FINITE_LISTS.md) give separate quantitative results. Neither uses the exclusion of diffuse production.

## 2. A common energy bound for rotated calibrations

In the frame $(\xi,\eta)=(e_\alpha,t_\alpha)$ write $p=g\cdot\xi$, $q=g\cdot\eta$ for a gradient variable $g$. Use the Jin–Kohn flux in the convention of [Ambrosio, De Lellis and Mantegazza (ADLM), Section 3](https://sites.pitt.edu/~lewicka/3020/Am_Del_Mant.pdf), multiplied by two because their energy has an overall factor $1/2$.

$$
 \begin{aligned}
 \Sigma_\alpha(g)&=2p(1-q^2-p^2/3)\xi-2q(1-p^2-q^2/3)\eta,\\
 \Phi_\alpha(z)&=\Sigma_\alpha(R^{-1}z),\qquad z\in S^1 .
 \end{aligned} \tag{4}
$$

On $|g|=1$ the two components reduce to $(4p^3/3,-4q^3/3)$. Differentiation gives the circle entropy condition. In the gradient variable, equality of mixed derivatives gives, for $H=D^2v$ and $W=1-|\nabla v|^2$,

$$
 \begin{aligned}
 \operatorname{div}\Sigma_\alpha(\nabla v)&=2W(H_{11}-H_{22}),\\
 |\operatorname{div}\Sigma_\alpha(\nabla v)|
 &\le W^2/\varepsilon+\varepsilon\big((H_{11}-H_{22})^2+4H_{12}^2\big)\\
 &=W^2/\varepsilon+\varepsilon |H|^2-2\varepsilon\det H .
 \end{aligned} \tag{5}
$$

These distributional calculations follow for $H^2$ functions by local smooth approximation and the two-dimensional Sobolev embedding for the gradient. In frame coordinates $\det H=\partial_1(v_1v_{22})-\partial_2(v_1v_{12})$. Thus for a smooth compactly supported $\zeta$ the absolute value of $\varepsilon\int\zeta\det H$ is at most $\varepsilon\|\nabla\zeta\|_\infty\|\nabla v\|_2\|H\|_2=O(\sqrt\varepsilon)$ along the sequence.

For any open $U$ take a subsequence attaining its local liminf, then a further subsequence whose energy measures converge on compactly supported continuous tests in $U$ to $\lambda$. Its mass on $U$ is at most that liminf, by exhaustion. The cubic fluxes converge in $L^1$ by strong $L^3$ convergence of gradients. Test both signs of (5) against nonnegative smooth functions to get

$$
 |\mu_{\Phi_\alpha}|\le\lambda\quad\text{on }U\quad\text{for every }\alpha. \tag{6}
$$

The same subsequence works for every rotation. This proves (1) for the calibrations without any assumption on concentration.

## 3. The jump part and the local lower bound

We use [De Lellis and Otto (DLO), Theorem 1(a)–(d)](https://www.math.ias.edu/delellis/sites/math.ias.edu.delellis/files/JEMS.pdf). Here is the measure hypothesis. For a smooth circle entropy extend it near radius one by

$$
 \widetilde\Phi(r e_\theta)=\Phi(e_\theta)+(r-1)a(\theta)e_\theta
$$

and cut off smoothly inside and outside an annulus. At $r=1$ the derivative is $a(\theta)I$. Contracted with a trace-free matrix $M$, the derivative is bounded in absolute value by $K_\Phi|1-r^2||M|$ globally. Apply this with $M=D(R\nabla u_k)$ and use the energy bound and the arithmetic-geometric mean inequality. Passing to the limit gives finite production for every smooth entropy. Conversely the smooth entropies used by DLO restrict to circle entropies by testing on the vortex $Rx/|x|$ away from zero.

DLO give the trace density $n\cdot[\Phi]$ on their rectifiable set, with $[\Phi]=\Phi(m^+)-\Phi(m^-)$. The part with equal traces gives zero. Off that set their vanishing mean oscillation conclusion excludes nontrivial approximate jumps except on a length-null set. This identifies the formula on $S_m$. No assertion about all production outside $S_m$ is needed in this section.

At a jump, rescaling the distributional divergence equation gives $[m]\cdot n=0$. Up to ordering, put $n=e_\theta$, $\tau=Rn$ and

$$
 m^\pm=c\,n\pm s\,\tau,\qquad c^2+s^2=1,\qquad s>0.
$$

The two gradients are $\pm s n-c\tau$. Projecting the difference of the component cubes in (4) onto $n$ cancels the mixed terms in $sc^2$. The remaining factor is $\cos^4(\theta-\alpha)-\sin^4(\theta-\alpha)$. Hence

$$
 |n\cdot[\Phi_\alpha]|=\frac83s^3|\cos(2\theta-2\alpha)|. \tag{7}
$$

A finite supremum of positive measures with densities relative to a common measure has the pointwise maximum density. Partition into the sets where each index is the first maximizer. A countable supremum follows by increasing finite maxima. Apply this on $S_m$ with a countable dense set of angles, using (6) and $(2s)^3/3=8s^3/3$. It follows that

$$
 J_m(D)\le\lambda(D)\quad(D\subseteq U\text{ Borel}),\qquad
 J_m(U)\le\liminf_k F_{\varepsilon_k}(u_k;U). \tag{8}
$$

The argument through (8) allows both finite and infinite variation. It precedes the use of TWW.

## 4. Necessity and the two testing conventions

First allow a BV limit. On a disk write $t=x\cdot n$, $y=x\cdot\tau$ and take

$$
 u_\varepsilon=-cy+\varepsilon\log\cosh(st/\varepsilon),
 \qquad u_0=-cy+s|t| . \tag{9}
$$

The uniform error is at most $\varepsilon\log 2$. Bounded convergence of the gradients $s\tanh(st/\varepsilon)n-c\tau$ gives strong $W^{1,3}$ convergence. The limiting rotated traces are $c n\pm s\tau$. The sole nonzero Hessian component is $s^2\varepsilon^{-1}\operatorname{sech}^2(st/\varepsilon)$. Both terms of the energy have the same density. The integral per unit length tends to

$$
 2s^3\int_{\mathbb R}\operatorname{sech}^4 r\,dr
 =2s^3\int_{-1}^1(1-z^2)\,dz
 =\frac83s^3,\qquad z=\tanh r. \tag{10}
$$

Indeed on any rectangle $(-h,h)\times I$ compactly contained in the disk in these coordinates one truncates the first integral to $|r|<sh/\varepsilon$ and multiplies by $|I|$. The full disk has uniformly bounded energy by its diameter times (10). The distributional divergence of the limiting piecewise constant flux has variation $|n\cdot[\Phi]|\,|I|$ in the rectangle. Thus (1) implies $C(\Phi)\le1$ if straight BV walls are among the tests.

**If only non-BV limits are allowed**, (9) by itself is insufficient. [The disk lemma, Sections 1–4](DISK.md), gives a non-BV limit with sharp recovery and, after rotation, every prescribed pair $c n\pm s\tau$ on a smooth portion of a bisector, at a point where the two traces vary continuously along the line. The sharp recovery and (8) give convergence of energy on small balls meeting just that bisector. Apply (1) there and shrink the balls. This yields exactly the same chord inequality for every pair. The disk lemma uses (8) and BV recovery only on finite truncations. In particular it does not assume (3) or the normalization of the entropy being tested.

With a multiplier $K$ on the right of (1), both tests give $C(\Phi)\le K$.

## 5. Sufficiency and the full envelope

TWW v2, equation (1.4), use

$$
 A(z)=-\tfrac13(z_2^3,z_1^3),\qquad
 B(z)=(z_1/2-z_1^3/3,-z_2/2+z_2^3/3).
$$

Both are smooth circle entropies. The estimate in Section 3 supplies the required finite productions. Equivalently (4) gives $\Phi_0=-4A$ and $\Phi_{\pi/4}=-4B$ on the circle. TWW **Theorem A**, (1.5)–(1.6), gives for every Borel set $D$

$$
 \mu_\Phi(D)=\int_{D\cap S_m} n\cdot[\Phi]\,d\mathcal H^1,
 \qquad |(\mu_A,\mu_B)|(D)=\tfrac14 J_m(D). \tag{11}
$$

Their second identity concerns **Euclidean vector variation**. Theorem B on directional increments and Corollary 1.1 on regularity are not used.

Equations (2), (11) and (8) give $|\mu_\Phi|(U)\le C(\Phi)J_m(U)\le C(\Phi)\liminf_k F_{\varepsilon_k}(u_k;U)$. This proves sufficiency and optimality of the multiplier. Every normalized variation is now dominated by $J_m$. Conversely every common dominator dominates the countable subfamily in Section 3 and therefore dominates $J_m$. This proves (3) without interchanging uncountably many exceptional sets. The argument applies to every open subset, including $\Omega$ itself. It makes no general recovery claim for non-BV gradients.
