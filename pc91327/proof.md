# Depletion forced by a corner, and what the low Hessian modes measure

A partial result for [PC-91327](https://github.com/OpenRSI-Foundation/physics-commons/issues/12071). All constants below are independent of the truncation radius unless indicated otherwise. The argument uses specific inputs from [Zhang and Cui, fixed note](https://github.com/DelicateNorman/superflow-corner-scale/blob/5ecacb3bd96ba3d9230548208c559ae8d299607d/proof.md), abbreviated ZC. They are itemized below and in [the source notes](sources.md).

## 1. Results and conventions

Write $\nu=2/3$, $b=3\pi/4$, $W=\{r>0,\ 0<\theta<2b\}$, $W_R=W\cap B_R$ and $d(x)=\operatorname{dist}(x,\partial W)$, including the vertex in the distance. Use the increasing **whole-boundary** zero-data exhaustion $U$ of the question. We keep

$$
-\Delta u=2(1-|u|^2)u,\qquad u|_{\text{rays}}=0,\qquad
u|_{r=R}=Ue^{iaF},\qquad F=r^\nu\cos(\nu\theta)/\nu .
$$

On the original branch let $\rho=|u|$, $B=\rho^2$, $m=\rho/U$ and $u=\rho e^{i\phi}$, lifting the continuous nonzero quotient on the closed sector with $\phi=aF$ on the arc. Minima of $m$ include **all** boundary values of that quotient. We use the full real form

$$
 Q_u(v)=\int_{W_R}\left[|\nabla v|^2+2(B-1)|v|^2+
 4(\operatorname{Re}(\bar u v))^2\right]\,dx,\qquad v\in H^1_0(W_R;\mathbb C).
$$

The branch consists of the $H^1(W_R)$-continuous solutions from $U$ with the nonvanishing quotient and strictly positive bottom eigenvalue required in the question. Its supremal drive is $a_c(R)$. Local uniqueness on each admissible path follows by the implicit function theorem as in ZC §6. Thus paths agree on overlaps. No symmetry constraint is put on perturbations.

**Theorem 1 (how far depletion must reach).** For every $\nu<t<1$ there are $C_t,K_t<\infty$ such that, on the branch,

$$
  L\ge1,\quad R\ge K_t L,\quad
  \rho\ge t\ \text{on }\{x\in W_R:d(x)\ge L\}
  \quad\Longrightarrow\quad a\le C_t L^{1/3}. \tag{1}
$$

Consequently for all large $R$ and sufficiently large $a$ on the branch there is a point with

$$
 |u|^2<t^2,\qquad d(x)\ge c_t\min\{a^3,R\}. \tag{2}
$$

Indeed take $L=\min\{(a/(2C_t))^3,R/K_t\}$. This measures distance from the solid, with no claim of separation from the driven arc. In particular, if $a$ diverges along admissible paths, density losses down to any fixed level above $4/9$ cannot stay in a fixed neighborhood of the solid. More precisely, if $R_j\to\infty$ and $a_j\to\infty$, then for every fixed $L$ the limsup of the infimum of $|u_j|^2$ on $d\ge L$ is at most $4/9$.

**Theorem 2 (first relative-amplitude levels).** Set $s=\sqrt{2/3}$. For each $t\in[s,1)$ and all large $R$, the first drive $A_R(t)$ on the original path at which $\min m=t$ exists, and

$$
 0<c_t\le A_R(t)\le C,\qquad A_R(t)<a_c(R). \tag{3}
$$

In particular the level $s$ is reached **strictly before** failure. A solution with $m\ge s$ has positive first eigenvalue even at equality. For every $t\in(s,1)$ except possibly a countable set, $A_R(t)$ has a finite positive limit. [The infinite-sector characterization and proof](contacts.md) give one-sided bounds at every level, and show that points of first contact stay in a bounded physical region, possibly on the walls or at the vertex. No monotonicity of $m$ with drive is assumed.

**Theorem 3 (all fixed low modes).** For each fixed $k\ge1$, uniformly over branch states with $\min m\ge s$ (including the first contact at $s$),

$$
 R^2\lambda_k(Q_u)\longrightarrow \mu_k,\qquad
 \{\mu_k\}_{k\ge1}=\operatorname{sort}\{j_{2n/3,\ell}^2:n\ge0,\ \ell\ge1\}. \tag{4}
$$

Eigenvalues count real multiplicities, and $j_{\alpha,\ell}$ is the $\ell$-th positive zero of $J_\alpha$. The scalar limit on $W_1$ has outer Dirichlet and natural Neumann ray conditions. In particular $\mu_1=j_{0,1}^2$. By (3) this includes a radius-independent interval of drives starting at zero. [The spectral proof](spectrum.md) controls weighted mass up to the whole boundary and handles concentration of the cross term without a pointwise far-field estimate.

The first relative-amplitude levels are diagnostics **on** the specified branch. The argument gives neither a uniform upper bound for $a_c(R)$ nor convergence of $a_c(R)$. The interval after the crossing of $s$ is a genuine gap in the analysis.

## 2. Elementary inputs and the phase

By comparison $\rho\le U\le1$. Indeed the amplitude equation gives a scalar subsolution with the same boundary values as $U$, and ZC §2 gives comparison by the positive-solution ground-state identity. We use their bulk bound $1-U\le C e^{-cd}$, their wall and vertex regularity (§§2, 5), and parts of their corrected-current construction (§3). In the chart $w=z^\nu=X+iY$ the equation becomes $-\Delta_w u=(9/2)|w|(1-|u|^2)u$ and $U/Y$ is strictly positive up to the diameter locally at zero. Odd reflection and division by the normal coordinate give $C^1$ quotients there. Physical-coordinate $C^1$ bounds up to straight walls are only used away from the vertex. For each fixed solution, $m,\phi$ are bounded and their physical gradients are at worst $O_u(r^{-1/3})$ near zero. Write $g=\nabla\phi$. Then

$$
 \operatorname{div}(B g)=0,\qquad
 -\Delta\rho+\rho|g|^2=2(1-B)\rho. \tag{5}
$$

For the phase equation one can test with any bounded real function $\psi$ of finite $B$-weighted gradient energy and zero arc trace that is locally Sobolev in the fluid. The variation $iu\psi$ has zero trace and finite energy by the product rule, with the zero wall trace following from boundedness. This also justifies half-sector tests vanishing on the bisector by zero extension. The same conclusion follows by cutting off near the rays and vertex, using the stated vanishing of $U$. Thus

$$
 \int B|g|^2\le a^2\int B|\nabla F|^2\le C a^2 R^{2\nu}. \tag{6}
$$

Use $\phi-aF$ as test. By reflection with conjugation and branch uniqueness, the lift is odd across $\theta=b$ (the arc fixes the additive constant). Testing with the negative part gives $\phi\ge0$ on $0<\theta<b$. For $a>0$ it is positive inside by the interior strong maximum principle. This proof of (1) uses only the lift, symmetry and stationarity.

## 3. A sharp growth estimate through a depleted sector

Assume the hypotheses of (1) and $a>0$. Put $T=R/L$, $y=x/L$, $r=|y|$ for this section only, and

$$
 p(y)=\phi(Ly)/L,\quad D(y)=B(Ly),\quad
 h=\log(1+p),\quad z=\log r,\quad w(\theta)=\cos(\nu\theta).
$$

Work on $0<\theta<b$. On $d(y)\ge1$ we have $t^2\le D\le1$. Here $d(y)$ uses the same infinite rays. At points with $r\le T/2$, $d(y)\ge1$, interior estimates for the original bounded field at physical scale $1/2$ give $|\nabla_y p|=|g(Ly)|\le C_t$. Connecting to the bisector on the circle (clearance is nondecreasing) gives $0\le p\le C_t r$ there.

We record the interior comparison used below. For a positive solution $P$ of $\operatorname{div}(D\nabla P)=0$ in a disk of radius $2l$ with $t^2\le D\le1$, the ratio of its values in the concentric disk of radius $l$ is bounded by a constant depending only on $t$. In fact test with $\eta^2/P$, where $\eta$ equals one up to $3l/2$ and vanishes before $2l$. This bounds $\int_{B_{3l/2}}|\nabla\log P|^2$ by $C_t$. On some intermediate circle of radius in $(l,3l/2)$ the angular energy of $\log P$ is at most $C_t$ by polar integration. Apply one-dimensional Cauchy–Schwarz and the maximum and minimum principles inside that circle. We use this for $P=1+p$.

### 3.1 The logarithmic test

Let $M=\int_0^b w^2\,d\theta=b/2$. Dirichlet energy in $(z,\theta)$ is conformally invariant. Test the phase equation with $\eta^2/(1+p)$, $\eta=\zeta(z)w(\theta)$, where $\zeta=1$ on $[\log r_0,\log S]$ and falls to zero over intervals of fixed length $\log 2$ at both ends. Take $r_0$ large and $r_0<S\le T/4$. The test is allowed at the hard wall by §2 and vanishes on the bisector. Completing the square gives

$$
 \int D|\eta\nabla h-\nabla\eta|^2=\int D|\nabla\eta|^2,\qquad
 \int_{\log r_0}^{\log S}\int_0^b D w^2 h_z^2
 \le \nu^2 M\log(S/r_0)+C. \tag{7}
$$

Here the derivatives in (7) are cylindrical and $\int_0^b(w')^2=\nu^2 M$. The coefficient on the logarithm is crucial.

Choose a fixed $I=[\delta,b-\delta]$, with $M_I=\int_I w^2$ so close to $M$ that $\kappa=(\nu/t)\sqrt{M/M_I}<1$. Increase $r_0$ so the whole interval is clear of $d<1$ from then on. By Cauchy–Schwarz in (7),

$$
 M_I^{-1}\int_I w^2 h(\log S,\theta)\,d\theta
 \le C_t+\kappa\log(S/r_0). \tag{8}
$$

Indeed the second squared factor is at most $M_I\log(S/r_0)/t^2$, and the initial values are bounded by the circular path estimate. There is an angle in $I$ with log value no larger than the average in (8). An interior chain of a fixed number of disks from it to the middle angle now yields $1+p(S,b/2)\le C_t S^\kappa$.

### 3.2 Summability of the conductivity deficit

We claim, uniformly for large $T$,

$$
 \int_{r_0}^{T/32}\int_0^b(1-D)\,d\theta\,\frac{dr}{r}\le C_t. \tag{9}
$$

Here and below $T$ can be required larger than a fixed constant by choosing $K_t$. On $N\le r\le2N$ put $\epsilon=N^{-\beta}$ for a small fixed $\beta>0$. On the larger annulus $N/2<r<4N$ trimmed to $\epsilon/2<\theta<b-\epsilon/2$, one has

$$
 1+p\le C_t \epsilon^{-P}N^\kappa \tag{10}
$$

for some fixed $P$. Indeed connect to the middle angle at the same radius. Split angular distances from the nearer edge into doubling intervals up to a fixed angle. Each costs a bounded number of disks of radii a small constant times radius times angular distance, whose doubles lie in the half-sector with $d\ge1$ for $N\epsilon$ large. There are $O(1+|\log\epsilon|)$ intervals. Use (8) at the relevant radius and multiply the disk comparisons. It suffices to consider $N\le T/32$, discarding bounded initial scales.

Choose a smooth cutoff $\eta$ there, one on $N\le r\le2N$, $\epsilon\le\theta\le b-\epsilon$, with first and second derivatives bounded by $C/(\epsilon N)$ and $C/(\epsilon N)^2$. Testing with $\eta^2 p$ gives

$$
 \int \eta^2|\nabla_y p|^2\le C_t\epsilon^{-2-2P}N^{2\kappa}.
$$

Set $q(y)=\rho(Ly)$. The scaled amplitude equation is
$-L^{-2}\Delta_y q+q|\nabla_y p|^2=2q(1-D)$.
Integrate against $\eta^2$, moving both derivatives onto the cutoff. Since $q\ge t$ on its support, the integral of $1-D$ on the trimmed target annulus, divided by $N^2$, is bounded by

$$
 C_t\left(\epsilon^{-2-2P}N^{-2(1-\kappa)}
               +L^{-2}\epsilon^{-2}N^{-2}\right).
$$

The omitted angular strips cost at most $C\epsilon$ in this average. Choose $0<\beta<\min\{1,(1-\kappa)/(1+P)\}$. All three bounds decay by positive powers, proving (9) by dyadic summation. No estimate of velocity in the discarded strips was used.

### 3.3 Recovering the exact exponent

In this half-sector $d(y)=r\sin\theta$ up to $\pi/2$ and $d(y)=r$ thereafter. Let $S=T/32$, $\ell=\log(S/r_0)$, and
$\sigma(\theta)=\min\{1,\theta,b-\theta\}$. Start each radial integration at $r_\theta=r_0/\sigma(\theta)$ and use only angles $J=\{\theta:r_\theta<S\}$. The region so swept has $d\ge1$. The starting cost $\int_J w^2 h(\log r_\theta,\theta)\,d\theta$ is bounded since $\log(1+C_t r_0/\sigma)$ is integrable. Moreover

$$
 \int_J\int_{\log r_\theta}^{\log S} w^2 D^{-1}\,dz\,d\theta
 \le M\ell+C_t
$$

by $D^{-1}-1\le t^{-2}(1-D)$ there and (9). Hence (7) gives

$$
 \int_J w^2 h(\log S,\theta)\,d\theta
 \le C_t+\sqrt{(\nu^2 M\ell+C)(M\ell+C_t)}
 \le C_t+\nu M\ell .
$$

At the final radius the same doubling chains as in (10) give
$|h(\log S,\theta)-h(\log S,b/2)|\le C_t(1+|\log\sigma|)$ on $J$, since $S\sigma>r_0$. The omitted weight is $O(1/S)$ and $h(\log S,b/2)\le\log(1+C_t S)$. Thus

$$
 1+p(T/32,b/2)\le C_t T^\nu. \tag{11}
$$

### 3.4 Reading the imposed drive

Write $H=aR^\nu/L$. In the $y$ coordinates (6) gives $\int D|\nabla_y p|^2\le C H^2$. On a fixed closed angle interval about $b/2$ inside $(0,b)$, the outer value is at least $cH$. For fixed small $\gamma>0$, radial Cauchy–Schwarz shows

$$
 \int_I |p(T,\theta)-p((1-\gamma)T,\theta)|^2\,d\theta
 \le C_t \log(1/(1-\gamma)) H^2
$$

with $I$ here any such fixed interval. Choose $\gamma$ so the right side is below $|I|c^2 H^2/4$. At some angle in $I$ the inner value is at least $cH/2$. A fixed interior chain in the clear region transmits this lower bound for $1+p$ to $(T/32,b/2)$ up to a fixed factor. By (11), $H\le C_t T^\nu$. Substitution gives (1).
