# Two finite-frequency restrictions

Use the original units and assumptions of [PC-91502](https://openrsi.foundation/openrsi-physics/commons/p/PC-091502/). These bounds complement [the near-ball proof](proof.md). They are independent of the high-contrast limit.

## A. A uniform diameter bound, including crossing boundaries

**Theorem A.** If $\lambda=1$, at most one candidate for the prescribed nonzero pattern can satisfy

$$
 k\max(1,\sqrt q)\operatorname{diam}(D)
 \le\begin{cases}1/2&d=2,\\3/4&d=3.\end{cases} \tag{A1}
$$

Thus at least two members of any triple violate (A1). There is no bound on the relative placement or aspect ratios, nor a lower bound on $|q-1|$.

**Setup.** We first strengthen the intersection observation of §2 of the main proof. Two equal-data candidates must overlap in their interiors. To include the tangency case, disjoint interiors of strictly convex bodies can have at most one common closure point. Gluing the exterior scattered fields then gives a bounded outgoing solution off that point, which is removable. Indeed on a small ball subtract a Newton potential of its bounded Laplace right side and use removable singularities for bounded harmonic functions. Thus disjoint interiors would give zero data.

Put the origin at a common interior point. Rescale by the larger diameter, so that both bodies are in the closed unit ball and have diameter at most one. Write $t,s$ for the resulting exterior and interior wave numbers, $\kappa=s^2-t^2\ne0$, and $\Delta_* = |\kappa|$. We will use one common real projection of the complex solution, allowing multiplication by a common nonzero complex constant first. In a cap of the symmetric difference let $f$ be that projection of the **exterior** field of the absent body. For the difference $W$ of the two projected total fields we have

$$
 (\Delta+s^2)W=-\kappa(\chi_{D_1}-\chi_{D_2}) f .
$$

The right side is taken as zero off the caps. Indeed in the overlap both fields have wave number $s$, and outside the union they agree. Both pressure and normal derivative are continuous. As in (6) of the main proof, the source pairs to zero with every interior Helmholtz test in the union $\Omega$. The pairing also holds for tests in $L^2(\Omega)$ solving the equation distributionally. In fact $W\in H^2(\mathbb R^d)$ by the equation and compact support. Dilation of its support slightly inward, then mollification, approximates it in $H^2$ by functions in $C_c^\infty(\Omega)$ since the union has a positive Lipschitz radial boundary.

### A radial test at nonzero frequency

Set $\alpha=s^2/(2d)$ and $\phi(r)=1-\alpha r^2$. We claim distinct candidates are impossible if everywhere on both caps

$$
 f>0,\qquad [d-(d+2)\alpha] f>2r(\partial_r f)_-. \tag{A2}
$$

Here $y_-=\max(-y,0)$. This uses the star-shaped integration idea from the static inverse potential problem (see the historical result in [Ramm, Proposition 1](https://arxiv.org/pdf/1801.04237)). We give the frequency correction and the variable-field argument.

Write $a,b$ for the smaller and larger radial endpoints along a ray and $\sigma$ for the sign of the first radial function minus the second. Solve $(\Delta+s^2)h=0$ on $\Omega$ with boundary values $\phi(b)\sigma_j$, where $\sigma_j$ is the signed radial difference clipped after multiplication by $j$ to $[-1,1]$. Thus $\sigma_j\to\sigma$ on all nonempty rays. Since $s\le1$ the Dirichlet form is coercive by containment in the unit ball (even the slab $|x_1|<1$ suffices by one-dimensional Poincaré). The weak maximum principle follows by testing the positive part. As $(\Delta+s^2)\phi\le0$ we have $|h|\le\phi$.

With $L=\Delta+s^2$ solve $Lz=2s^2h$ with zero boundary trace. Then

$$
 H=(d+x\cdot\nabla)h+z,\qquad LH=0,\qquad
 |z|\le\frac{2s^2}{2d-s^2}(1-r^2).
$$

Indeed $[\Delta,x\cdot\nabla]=2\Delta$, and the stated barrier has $L$-image at most $-2s^2$. In particular $H\in L^2$ is an allowed test. On a nonempty ray integration by parts gives

$$
 \int_a^b \sigma f H r^{d-1}\,dr
 =[\sigma f r^d h]_a^b
 -\int_a^b \sigma f' r^d h\,dr
 +\int_a^b \sigma f z r^{d-1}\,dr.
$$

The endpoint contribution is at least $[fr^d\phi]_a^b-b^df(b)\phi(b)(1-\sigma\sigma_j)$. These identities hold on almost all rays by Sobolev slicing in radial coordinates. Expand the bracket by differentiation. After combining both terms containing $f'$, the integrand with weight $r^{d-1}$ is bounded below by

$$
 f(d\phi+r\phi'-|z|)+r f'(\phi-\sigma h)
 \ \ge\ f(d\phi+r\phi'-|z|)-2r\phi(f')_- .
$$

The sign follows from $0\le\phi-\sigma h\le2\phi$. In particular a decreasing incident cosine contributes to the loss. Also

$$
 d\phi+r\phi'-|z|\ge d-(d+2)\alpha,
$$

because $2s^2/(2d-s^2)\le(d+2)\alpha$ for $d=2,3$, $s\le1$. The endpoint error disappears after angular integration by dominated convergence as $j\to\infty$. By (A2) the resulting lower bound is strictly positive, contradicting the zero pairing. This works for arbitrarily thin caps.

### Explicit estimates for the real projection

Use the outgoing kernel $G_t$ of $-(\Delta+t^2)$ and

$$
 U(x)=e^{it e\cdot x}+\kappa\int_D G_t(|x-y|)U(y)\,dy .
$$

This follows from the distributional equation and free outgoing uniqueness. The far-field coefficient is a common nonzero factor times $\kappa\int_D e^{-it\theta\cdot y}U(y)\,dy$. See [Diao, Fei and Liu, §2.1, (2.1)–(2.2)](https://arxiv.org/html/2612.41111v1) for the kernel conventions. By the isodiametric inequality $|D|\le |B_{1/2}|$ (also immediate from Brunn–Minkowski applied to $D-D$). For a nonnegative decreasing radial kernel its integral is maximized by filling the centered ball first, by layer cake.

**Dimension three.** Here $G_t(r)=e^{itr}/(4\pi r)$. The integrals of $|G_t|$ and $|G_t'|$ over a body are at most $1/8$ and $1/2+t^2/48\le25/48$, using $\sqrt{1+t^2r^2}\le1+t^2r^2/2$. Thus $\|U\|_\infty\le8/7$ on the unit ball. Take $f=\operatorname{Re}U$ in each exterior. The derivative of $\cos(tr e\cdot\omega)$ has magnitude at most $t^2 r$ by $|\sin v|\le|v|$. With $s,t\le3/4$ this gives

$$
 f\ge 23/32-\Delta_*/7,\qquad
 2r(f')_-\le 2t^2+(25/21)\Delta_*,
$$

where $\cos t\ge1-t^2/2\ge23/32$. The final comparisons for both dimensions are given below.

**Dimension two.** The logarithm of $t$ cannot simply be bounded as $t\downarrow0$. Let $G_t(r)=iH_0^{(1)}(tr)/4$ and

$$
 c_t=\frac{\log(2/t)-\gamma_E}{2\pi}+\frac i4,\qquad
 A=1+\kappa c_t\int_D e^{-it e\cdot y}U(y)\,dy .
$$

The forward **complex** amplitude makes $A$ the same for both candidates. On $0<t\le1/2$, $t|c_t|\le1/5$ by the triangle inequality and monotonicity of $t(\log(2/t)-\gamma_E+\pi/2)$. The elementary bounds $0.55<\gamma_E<0.60$ follow, for example, by bracketing the Euler constant with the harmonic sum through 32 minus $\log 33$ and minus $\log 32$.

For $|x|,|y|\le1$ let $r=|x-y|$, $K=G_t(r)-c_t e^{-it e\cdot y}$. We record comfortable bounds

$$
 \int_D |K|\,dy\le 0.44,\quad
 \int_D |\nabla_x K|\,dy\le0.64,\quad t|c_t||D|\le0.16 . \tag{A3}
$$

Indeed by [NIST (10.2.2)](https://dlmf.nist.gov/10.2) and [(10.8.2)](https://dlmf.nist.gov/10.8),

$$
 G_t(r)=(c_t-\log r/(2\pi))J_0(tr)-S(tr)/(2\pi),
$$

where $S(z)=\sum_{j\ge1}(-1)^{j+1}H_j(z^2/4)^j/(j!)^2$ and $H_j$ is the harmonic sum. On $0\le z\le1$, the alternating series and their differentiated versions give $|J_0|\le1$, $|1-J_0|,|S|\le z^2/4$ and $|J_0'|,|S'|\le z/2$. Thus

$$
 |K|\le|\log r|/(2\pi)+0.10+0.04+0.20,\qquad
 |\nabla_x K|\le 1/(2\pi r)+0.10+0.03+0.04,
$$

using $r|\log r|\le1.4$. The singular terms integrate to at most $(\log2+1/2)/8<0.15$ and $1/2$ respectively. For the first use $|\log r|\le\log2$ on $[1/2,2]$. With $|D|\le\pi/4<0.8$ the derivative integral is bounded by $1/2+0.17(0.8)<0.64$, and the other two bounds in (A3) follow as well.

Write $M=\sup_{B_1}|U|$. We have $|1-A|\le\Delta_*|c_t||D|M$ and

$$
 U=A+(e^{it e\cdot x}-1)+\kappa\int_D K U,\qquad
 M\le(1+t)|A|+0.60\Delta_*M
$$

by $t\le t|A|+t|1-A|$. Since $M>0$ and $\Delta_*\le1/4$, $A\ne0$ and $M/|A|\le30/17<1.8$. For $f=\operatorname{Re}(U/A)$ compare to the real incident term, treating $(e^{it e\cdot x}-1)(1/A-1)$ as an error. It and its radial derivative have size at most $0.16\Delta_* M/|A|$. Thus

$$
 f\ge 7/8-0.60(30/17)\Delta_*,\qquad
 2r(f')_-\le 2t^2+1.60(30/17)\Delta_* ,
$$

using $|\partial_r\cos(tr e\cdot\omega)|\le t^2r$ and $2(0.16+0.64)=1.60$.

### Endpoint verification of (A2)

Write $u=\Delta_*$ and $S$ for the squared cutoff. The bounds just proved take the form $f\ge L-A_0u>0$ and $2r(f')_-\le2t^2+B_0u$. The factor on the left of (A2) is $d-cs^2$. The exact constants are

$$
 \begin{array}{c|ccccc}
 d&S&L&A_0&B_0&c\\ \hline
 2&1/4&7/8&18/17&48/17&1\\
 3&9/16&23/32&1/7&25/21&5/6
 \end{array}
$$

For $s\le t$ the margin in (A2) is bounded below by

$$
 (d-c(S-u))(L-A_0u)-2S-B_0u,
$$

a concave quadratic on $[0,S]$. For $s\ge t$ the corresponding lower bound is

$$
 (d-cS)(L-A_0u)-2(S-u)-B_0u,
$$

which is affine. Thus only endpoints matter. In the order $u=0$ (both cases), $u=S$ with $s\le t$, $u=S$ with $s\ge t$, the margins are

$$
 d=2:\quad 33/32,\ 1/68,\ 197/544,\qquad
 d=3:\quad 711/1024,\ 27/224,\ 969/1024 .
$$

All are strictly positive. This completes Theorem A.

## B. Spectral cost of a nested chain

**Theorem B.** Suppose $(\lambda-1)(\lambda q-1)\le0$. Take $N$ different nested realizations of the data and a bounded ball $\Omega$ containing all their closures. For a candidate $D$ let $i(D)$ be the strictly negative index on real $H_0^1(\Omega)$ of

$$
 A_D(z,z)=\int_\Omega (1+(\lambda-1)\chi_D)|\nabla z|^2
 -k^2(1+(\lambda q-1)\chi_D)z^2 .
$$

It counts negative Dirichlet eigenvalues with multiplicity. Then

$$
 2(N-1)\le |i(D_{\rm largest})-i(D_{\rm smallest})|.
$$

Thus a nested triple requires a gap of at least four on **every** such ball. Zero eigenvalues are excluded on both sides. For $\lambda=1$ the right side is bounded above by the difference between ordinary Dirichlet counts strictly below $k^2\max(q,1)$ and $k^2\min(q,1)$ on $\Omega$, by comparison.

**Proof.** Order adjacent candidates so $A_2=A_1-B$ with $B$ nonnegative, which is possible in one direction throughout the chain by the sign condition. At least one coefficient in $B$ is strictly positive on the open shell. For $c=(c_1,c_2)\in\mathbb R^2$ put $u_j=c_1\operatorname{Re}U_j+c_2\operatorname{Im}U_j$ for the physical total fields. These satisfy $A_j(u_j,\psi)=0$ for zero-trace tests and have the same Cauchy data on $\partial\Omega$. In particular $w=u_2-u_1\in H^1_0$ and $A_2(u_2,u_2)=A_1(u_1,u_1)$ by the boundary pairing. Expansion gives

$$
 A_2(z+w,z+w)=A_1(z,z)-B(z-u_1,z-u_1).
$$

For $c\ne0$, $B(u_1,u_1)>0$. Otherwise $u_1$ or its gradient would vanish on the shell, and a constant Helmholtz solution there is zero. Continuation through the homogeneous phase and, if needed, across the interface by both zero traces would contradict the nondecaying incident sinusoid at infinity. Hence for $z$ in a maximal strictly negative subspace of $A_1$ the displayed expression is strictly negative unless $(z,c)=(0,0)$. This proves injectivity of the linear map $(z,c)\mapsto z+w$ there and a gain of at least two. Telescope over adjacent pairs.

For comparison, [Harrach, Pohjola and Salo, Theorem 1.1](https://arxiv.org/pdf/1901.08495) control negative eigenvalues of a boundary-map difference by a Neumann index difference. Here a common pair of real Cauchy data forces an index increase for bulk forms with a possible principal-coefficient jump. The [PC-91347 count](https://raw.githubusercontent.com/gitchw/physics-commons-contributions/8bb86d3cb8a28611c95b94c3115fe351159ce421/pc91347/count.md) uses vanishing pressure on impenetrable boundaries. No such vanishing is available here.
