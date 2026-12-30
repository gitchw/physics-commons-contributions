# Point attraction and attainment at the nonlinear Landau threshold

## 1. Problem and results

Work on the whole plane, with complex scalars, $2<p<\infty$,
$A(x)=(-x_2,x_1)/2$ and $D=\nabla+iA$. Write

$$
N(u)=\int |u|^p,\qquad E(u)=\int |Du|^p,\qquad
\lambda=\lambda_p=\inf_{N(u)=1}E(u),\qquad Q(u)=E(u)-\lambda N(u).
$$

The norm on $\mathbb C^2$ is Euclidean. The space $X_p$ is the completion
of complex smooth compactly supported functions in $(E+N)^{1/p}$.
All infima below use this space unless otherwise indicated. This is
[Physics Commons PC-91358](https://github.com/OpenRSI-Foundation/physics-commons/issues/13200),
the attainment question in [Krejčiřík and Sannipoli, §5(1)](https://arxiv.org/pdf/2609.37313v1#page=25).

For $\alpha>0$ introduce a point attraction and measure its effect by

$$
L_p(\alpha)=\inf_{N(u)=1}\{E(u)-\alpha |u(0)|^p\},
\qquad d_p(\alpha)=\lambda-L_p(\alpha).
$$

Write $P_p=\sup\{|u(0)|^p:N(u)=1,\ Q(u)=0\}$, with the empty supremum
defined here to be zero.

**Theorem 1 (fixed exponent).**

1. Every positive attraction binds. The infimum $L_p(\alpha)$ is attained,
   every minimizing sequence has a strongly converging subsequence in $X_p$,
   and $d_p(\alpha)>0$. For small $\alpha$ one has
   $d_p(\alpha)\ge \exp(-C_p/\alpha)$ for some finite constant $C_p$.
2. As $\alpha\downarrow0$,
   $d_p(\alpha)/\alpha\to P_p$. For *any* mass-one minimizers $u_\alpha$,
   $\|u_\alpha\|_\infty^p=|u_\alpha(0)|^p\to P_p$.
   Attainment of $\lambda$ is equivalent to $P_p>0$. In that case the
   minimizers are strongly precompact along $\alpha\downarrow0$, and all
   limits maximize the point value among mass-one minimizers of $\lambda$.
   Otherwise the minimizers vanish uniformly and in mass on all fixed-radius
   balls, uniformly in the center.
3. In either case, $u_\alpha/u_\alpha(0)$ is locally precompact as
   $\alpha\downarrow0$, both uniformly and strongly in $W^{1,p}_{\rm loc}$.
   Each limit $U$ has $U(0)=1$, $|U|\le1$, solves the threshold equation
   on the whole plane and minimizes the threshold energy against all
   compactly supported variations. It admits compactly supported cutoffs
   equal to $U$ on expanding disks and having $Q\to0$.
   A finite-mass limit is an actual minimizer after normalization.

**Theorem 2 (a test using only disks).** Let $\mu_R$ denote the
mass-one Dirichlet infimum on the disk $B_R=B_R(0)$. Set, for $R>1$,

$$
b_R=\inf_{\substack{v\in W^{1,p}_0(B_R;\mathbb C)\\v(0)=1}}
\left[N(v)+R^2\big(E(v)-\mu_R N(v)\big)\right].
$$

Functions on the disk are extended by zero. Then

$$
0\le\mu_R-\lambda=O_p(R^{-2}),\qquad
b_R=O_p(R^2/\log R),\qquad \lim_{R\to\infty} b_R=\frac1{P_p},
$$

where $1/0=+\infty$. If the limit is finite, minimizers for $b_R$ are strongly precompact in $X_p$
along $R\to\infty$. Their limits have the least mass among threshold states
with value one at zero. Thus even a bounded subsequence of these particular
disk values would suffice. Mere convergence of $\mu_R$ does not suffice.

[The large-exponent theorem](peaks.md) evaluates the leading asymptotics
of both $\lambda_p$ and the response to a fixed fraction of the point
energy. None of these theorems decides the sign of $P_p$ for a prescribed
finite $p$.

## 2. Compactness facts and localization

On every bounded disk ordinary and magnetic first-order norms are
equivalent. Conversely, a locally Sobolev function with $u,Du\in L^p$
belongs to $X_p$, by cutting off at large radii and then smoothing on
bounded sets. The closed graph realization $u\mapsto(u,Du)$ in a product
of $L^p$ spaces gives reflexivity. Weak convergence in $X_p$ gives local
uniform convergence by compact Morrey embedding in dimension two.
Magnetic recentering

$$
(S_a u)(x)=e^{i A(a)\cdot x}u(x+a)
$$

preserves both integrals, since $A(x)+A(a)=A(x+a)$. The usual scaled
Morrey estimate on $B_r$ gives, for $0<r\le1$,

$$
|u(0)|^p\le C_p\left(r^{-2} N(u)+r^{p-2} E(u)\right).
\tag{1}
$$

Indeed $\nabla u=Du-iAu$ there and $|A|\le r/2$. The same estimate
applies at every center with local integrals after recentering. In
particular $X_p$ embeds in the continuous functions vanishing at infinity.
The coefficient of $E$ can be made arbitrarily small. In particular,
$P_p$ is finite. We use $C_p$ for positive constants that may vary
from line to line with $p$ fixed.

We need weak lower semicontinuity of **the difference** $Q$. If
$v_j\rightharpoonup v$ in $X_p$, take $0\le\chi\le1$ zero in $B_R$,
one off $B_{2R}$ and $|\nabla\chi|\le C/R$. The product rule and
boundedness give

$$
\int_{B_R^c}|Dv_j|^p\ \ge E(\chi v_j)-O(1/R)
\ \ge \lambda\int_{B_{2R}^c}|v_j|^p-O(1/R).
$$

Use lower semicontinuity on $B_R$ and strong convergence on $B_{2R}$,
then let $R\to\infty$. This yields $\liminf Q(v_j)\ge Q(v)$, without
assuming convergence of the total mass.

We repeatedly use the Taylor estimate, in the real Euclidean structure
on complex vectors,

$$
0\le |z+h|^p-|z|^p-p|z|^{p-2}\operatorname{Re}(\bar z\cdot h)
\le C_p\big(|z|^{p-2}|h|^2+|h|^p\big).
\tag{2}
$$

Integrating the Hessian along the segment proves it also at $z=0$.
If $w$ is a weak solution at level $\nu$ on a disk with zero boundary
values or on the plane, its equation means

$$
\operatorname{Re}\int |Dw|^{p-2}\overline{Dw}\cdot D\phi
=\nu\operatorname{Re}\int |w|^{p-2}\bar w\phi .
\tag{3}
$$

Test with $\eta^p w$ for a nonnegative compactly supported Lipschitz
cutoff. In the disk case we may let the cutoff cross the boundary
because the product has zero trace. Applying (2) at $z=\eta Dw$,
$h=w\nabla\eta$ gives

$$
0\le E(\eta w)-\nu N(\eta w)
\le C_p\int\left(\eta^{p-2}|Dw|^{p-2}|w|^2|\nabla\eta|^2+
                    |w|^p|\nabla\eta|^p\right).
\tag{4}
$$

All disk estimates here use the zero extension inside the integrals.
The equation itself is used only with legitimate zero-trace tests.

## 3. Logarithmic cutoffs and binding for every strength

The direct method and compact embedding on disks give Dirichlet
minimizers satisfying (3). By density, $\mu_T\downarrow\lambda$.
Recenter a disk minimizer at a maximum of its modulus and divide by
its complex value there. Denote the resulting zero extension by $w_T$.
Then $w_T(0)=1$, $|w_T|\le1$ and the equation holds on a possibly displaced
disk at level $\mu_T$. No lower bound on the distance of its maximum
from the boundary is required.

For $T\ge1$ and $s\ge1$,

$$
\int_{B_s}|Dw_T|^p\le C_p s^2 .
\tag{5}
$$

Indeed, for $\eta=1$ on $B_s$, supported in $B_{2s}$, $0\le\eta\le1$,
$|\nabla\eta|\le 2/s$, (3) gives
$X^p\le\mu_T\|\eta w_T\|_p^p+pX^{p-1}\|w_T\nabla\eta\|_p$,
where $X=\|\eta Dw_T\|_p$. Use $\mu_T\le\mu_1$ (disk radius one)
and $|w_T|\le1$. The same estimate holds for any bounded entire
threshold solution with modulus at most one.

For $L\ge 2$ choose $\eta$ equal to one on $B_L$, decreasing linearly
in $\log r$ to zero at $L^2$, and zero beyond. On each intervening
dyadic annulus of inner radius $s$, Hölder and (5) bound the integral
of $|Dw_T|^{p-2}$ by $C_p s^2$. Since $|\nabla\eta|\le1/(s\log L)$,
the first error in (4) costs $O_p((\log L)^{-2})$ per annulus. The
second costs $O_p(s^{2-p}(\log L)^{-p})$. Summing yields

$$
Q(\eta w_T)\le C_p/\log L+\pi L^4(\mu_T-\lambda).
\tag{6}
$$

First choose $L=\exp(B_p/\alpha)$ with $B_p$ large and then $T$ large
enough that the right side is at most $\alpha/2$ for small $\alpha$.
The value at zero is one and $N(\eta w_T)\le\pi L^4$. Hence
$d_p(\alpha)\ge\alpha/(2\pi L^4)$, which implies the stated exponential
bound after changing the constant. Monotonicity gives binding at every
larger strength. With $\nu=\lambda$ the same argument proves the cutoff
assertion for bounded entire solutions directly.

## 4. Removing the attraction

By (1), any minimizing sequence for $L_p(\alpha)$ is bounded in $X_p$,
uniformly for $\alpha$ in a bounded interval when the energies are
bounded above after subtraction of the point term. Let $u$ be a weak
limit and $m=N(u)\le1$. Homogeneity and the lower semicontinuity proved
in §2 give

$$
-d_p(\alpha)m\le Q(u)-\alpha|u(0)|^p\le-d_p(\alpha).
$$

Thus $m=1$. Both $N$ and $E$ converge by equality and point convergence.
Uniform convexity gives strong convergence. Recentering a larger value
to zero would improve the energy, so all minimizers peak at zero.

Take now $\alpha\downarrow0$. For normalized minimizers,

$$
P_p\le d_p(\alpha)/\alpha\le |u_\alpha(0)|^p,\qquad
0\le Q(u_\alpha)\le\alpha|u_\alpha(0)|^p .
\tag{7}
$$

The first lower bound follows by testing all normalized threshold
minimizers, or by binding when the set is empty. The family is bounded
by (1). Every weak subsequential limit $u$ has $Q(u)=0$ and
$|u(0)|^p\le P_p N(u)\le P_p$. This proves both limits in Theorem 1.
If $P_p>0$, (7) forces $N(u)=1$ and gives strong convergence as before.
Any nonzero minimizer can be recentered at a nonzero value,
so attainment implies $P_p>0$. If $P_p=0$, the peak identity proves
uniform vanishing. In particular the mass of any fixed-radius ball
tends to zero uniformly in its center.

Set $v_\alpha=u_\alpha/u_\alpha(0)$. The constrained Euler equation is
(3) with $\nu=L_p(\alpha)$ and the extra term
$\alpha\operatorname{Re}\phi(0)$ on the right. This follows by real
differentiation, testing also with imaginary variations and using
$v_\alpha(0)=1$. Since $|v_\alpha|\le1$ and $L_p(\alpha)\to\lambda$,
the test in (5) gives uniform local $W^{1,p}$ bounds, with an extra
bounded term $\alpha\eta(0)^p$. Extract a locally uniform and weak
local Sobolev limit $U$. Test the equation with
$\chi(v_\alpha-U)$, for a smooth nonnegative compactly supported
$\chi$. Terms containing $v_\alpha-U$ without derivatives vanish by
uniform convergence and the local bounds. Subtract the weakly vanishing
pairing with $\chi |DU|^{p-2}DU$. The real monotonicity inequality

$$
\operatorname{Re}\big(\overline{|z|^{p-2}z-|y|^{p-2}y}\cdot(z-y)\big)
\ge 2^{2-p}|z-y|^p
$$

gives strong local convergence, and hence (3) at $\lambda$.
The inequality applies on $\mathbb R^4$ under the identification with
$\mathbb C^2$. Its constant follows by writing $z,y$ as a
midpoint plus and minus a half-difference, projecting onto the latter
axis and minimizing the resulting difference of
$t(t^2+c^2)^{(p-2)/2}$ on intervals of fixed length. Its derivative
is even and increasing for $t>0$. The centered interval of length
$2d=|z-y|$ thus gives a lower bound $4d^2(d^2+c^2)^{(p-2)/2}$
for the pairing, where $c$ is the length of the perpendicular component.

For any compactly supported Sobolev variation $\phi$, apply $Q\ge0$
to $\eta U+\phi$ with the cutoffs of §3. Subtract $Q(\eta U)\to0$.
On the support of the variation $\eta=1$, so the resulting local
energy difference is nonnegative. If $N(U)<\infty$, testing (3) with
the cutoff from (5) bounds $\int_{B_s}|DU|^p$ uniformly in $s$.
Thus $U\in X_p$ and $Q(U)=0$ by testing with $U$ itself. This proves
Theorem 1.

## 5. The disk test

Take a fixed nonnegative nonzero $\zeta\in C_c^\infty(B_1)$ and
$\eta_a(x)=\zeta((x-a)/R)$. Integrate
$\mu_R N(\eta_a u)\le E(\eta_a u)$ in $a$. The disk infimum
is independent of the center by magnetic translation. Apply (2).
At fixed $x$ the entire term linear in $\nabla\eta_a$ integrates to
zero because $\int\nabla(\zeta^p)=0$. Divide by $R^2\int\zeta^p$.
For $N(u)=1$ this yields

$$
\mu_R\le E(u)+C_{p,\zeta}
     \left(R^{-2}E(u)^{(p-2)/p}+R^{-p}\right).
$$

Taking a minimizing sequence proves the asserted exhaustion rate.
For every admissible disk function, the objective $J_R$ defining $b_R$
satisfies

$$
N(v)\le J_R(v)=N(v)+R^2(E(v)-\mu_R N(v))
            \le N(v)+R^2 Q(v).
\tag{8}
$$

For fixed $R$ its bounded sublevels control $E$ as well. The point
constraint is closed, and disk compactness gives a minimizer.
For the unconditional upper bound use the bounded entire $U$ of
Theorem 1, with the cutoff in §3 at $L=R^{1/4}$. Its support lies
in the closed disk of radius $\sqrt R$, its mass is at most $\pi R$,
and its deficit is $O_p(1/\log R)$. Apply (8).

If $b_R$ is bounded along any sequence $R\to\infty$, minimizers on
these disks have bounded mass by (8), and
$Q(v)\le b_R/R^2+(\mu_R-\lambda)N(v)\to0$. They are bounded in $X_p$.
Any weak limit has value one and zero deficit. Its mass is at least
$1/P_p$ and at most the lower limit of $b_R$ along a subsequence
realizing that lower limit. This proves the lower bound, including
divergence if $P_p=0$. In fact only $\mu_R\to\lambda$ is needed here.

If $P_p>0$, §4 supplies a threshold minimizer $v$ with $v(0)=1$,
$N(v)=1/P_p$. Cut it off with a smooth function equal to one on
$B_{R/2}$, supported in $B_R$ and with derivative bounded by $C/R$.
In (4) the integral of $|Dv|^{p-2}|v|^2$ on the escaping annulus
tends to zero by Hölder, and the $R^{-p}$ term is $o(R^{-2})$.
Hence $R^2Q(\eta v)\to0$. This gives the matching upper limit for $b_R$ by (8).
Equality forces convergence of both norms for disk minimizers along
weakly convergent subsequences, proving Theorem 2.

The remaining fixed-exponent question is whether $b_R$ stays bounded.
The upper estimate in (6) only proves that the cost of
pinning at the threshold can be made arbitrarily small. It gives no
uniform bound on the total mass required to achieve this.
