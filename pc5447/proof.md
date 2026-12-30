# Concentration of the diametric giant in a narrowing spherical band

## 1. Statement and inputs

Write $n=\ell$, $b=\lfloor n^\beta\rfloor+1$ and $J=\{n-b+1,\ldots,n\}$. Use geodesic distance $d$ on the unit two-sphere, closed caps $B(x,r)$ and unnormalized area $dA$. Throughout, $0<\beta<1$ and $t>0$ are fixed. Put

$$
D=\sum_{j\in J}(2j+1)=b(2n+2-b),\qquad H=n^{(1+\beta)/2}.
$$

In particular $D\asymp H^2$. Use a real orthonormal harmonic basis for $dA$, independent standard normal coefficients $Z_{jm}$ and the field

$$
g(x)=\sqrt{\frac{4\pi}{D}}\sum_{j\in J}\sum_{m=-j}^j Z_{jm}Y_{jm}(x).
$$

The addition theorem gives precisely the covariance of PC-5447,

$$
K_n(x,y)=D^{-1}\sum_{j\in J}(2j+1)P_j(x\cdot y).
$$

Let $A_n(u)$ be the area of a component of **largest geodesic diameter** in $\{g\le u\}$, using any measurable tie rule. Write $a(u)=4\pi\varphi(1,u)$, with $\varphi(1,u)$ the probability that the origin belongs to an unbounded component of the sublevel set at $u$ of the planar wave of covariance $J_0(|x-y|)$.

**Theorem.** For each fixed $\epsilon>0$ there are positive constants such that for all sufficiently large $n$,

$$
\begin{aligned}
\mathbb P\{A_n(t)\le a(t)-\epsilon\}&\le \exp(-c H),\\
\mathbb P\{A_n(t)\ge a(t)+\epsilon\}&\le \exp(-c D).
\end{aligned} \tag{1}
$$

In the respective interior ranges there are also bounds in the reverse direction,

$$
\begin{aligned}
\mathbb P\{A_n(t)<a(t)-\epsilon\}&\ge \exp(-C n)
&& (0<\epsilon<a(t)),\\
\mathbb P\{A_n(t)>a(t)+\epsilon\}&\ge \exp(-C D)
&& (0<\epsilon<4\pi-a(t)).
\end{aligned} \tag{2}
$$

Constants may depend on $\beta,t,\epsilon$. Thus the absolute-deviation bound in the question holds for every $\delta\ge (1-\beta)/2$, including equality, by (1) and absorption of the factor two. For $\epsilon\ge a(t)$ the lower event is null and (1) gives the requested bound for all $\delta>0$. The remaining gap for $0<\epsilon<a(t)$ is on the deficit side.

### Results used from the literature

[MW] denotes [Muirhead and Wigman, arXiv:2406.09659v2](https://arxiv.org/pdf/2406.09659v2). The model is their (1.9). Their Theorem 1.4(i) gives the two-sided power $\beta-\delta$ and Theorem 1.5 gives the upper-tail power $4\beta/3$ (one can halve the tolerance to pass from a strict inequality). The induction for the narrowing band in their proof of Proposition 4.7 starts its large-scale estimate at angular radius of order $n^{-\beta}$.

We use the following inputs.

* By [MW, Theorem 1.4(i), Proposition 1.7 and the identification preceding it], $A_n(u)\to a(u)$ in probability for each fixed $u>0$, $0<a(u)<4\pi$, and $a$ is continuous there with limit $4\pi$ at infinity. We need only the qualitative convergence.
* By [MW, Proposition 2.2 and Examples 2.3], the field in exponential coordinates scaled by $1/n$ converges in law on each fixed ball in the uniform topology to the planar wave.
* For $0<\theta=d(x,y)\le\pi/2$, [MW, Lemma 3.3] gives

$$
|K_n(x,y)|\le C F_n(\theta),\qquad
F_n(v)=n^{-1/2}\min\{v^{-1/2},n^{-\beta}v^{-3/2}\},\quad v>0. \tag{3}
$$

* A rotated square $S_w$ is the image of $[-w,w]^2$ by an exponential chart with orthonormal axes. For fixed $u>0$, $1/n\le w=o(1)$, the probability of a path in $\{g\ge u\}$ joining $S_w$ to the boundary of its concentric, equally oriented $S_{2w}$ is at most

$$
C_u(nw)^{-1/2}\log^3(1+nw). \tag{4}
$$

This is the polynomial estimate in [MW, Proposition 4.7 with Proposition 4.6(iii)], by sign symmetry. In particular the proof of 4.7 treats the narrowing band in its polynomial step before invoking that step to start the large-scale induction.

We work on regular levels when referring to components. For each deterministic level used, this has probability one. Indeed the value and the two orthonormal gradient components have nonsingular Gaussian law by isotropy, positive frequency and unit variance. On a finite atlas of compact coordinate patches the densities are uniformly bounded for fixed $n$. With the $C^2$ norm bounded by $M$, a critical point at the level forces all three quantities (subtracting the level from the value) to be $O_M(\eta)$ at one of $O(\eta^{-2})$ net points. Send $\eta$ to zero and then $M$ to infinity. On the sphere, regular level sets are finite unions of disjoint smooth simple closed curves (called level circles below) by compactness, and components of the closed excursions are path connected. Regularity and path connectedness of individual excursion components also hold for the plane wave by the local argument on a countable exhaustion. Path events used below are measurable in the completed law, since existence of a continuous path with the specified closed constraints is a projection of a Borel set in the product with continuous path space. At large $n$ the spherical mean is zero since $0\notin J$. At positive regular levels the sublevel set has nonempty interior and all its components have positive area.

## 2. A local area observable

For $0<\rho<\pi$ define

$$
T_{x,\rho}(f)=\inf_\gamma\max_{y\in\gamma} f(y),
$$

over continuous paths in $B(x,\rho)$ from $x$ to its boundary. It is 1-Lipschitz for the uniform norm on the cap. Local rotations make the dependence on $x$ continuous for continuous $f$. The existence of a path at level $u$ implies $T_{x,\rho}\le u$, and $T_{x,\rho}<u$ implies such a path. These implications suffice even without attainment of the infimum.

For a fixed Lipschitz function $\psi:\mathbb R\to[0,1]$ let

$$
Q_\rho(\psi)=\int_{S^2}\psi(T_{x,\rho}(g))\,dA(x).
$$

If $1\le R\le n$ and $\rho=R/n$, the Lipschitz constant of this observable in the Euclidean norm of the coefficients is bounded by

$$
C\,\mathrm{Lip}(\psi)\,R/\sqrt D. \tag{5}
$$

To prove this, for a perturbation $h$ of degree at most $n$ write $h=\sum_{j=0}^n h_j$ and extend it harmonically by $p(sy)=\sum_j s^j h_j(y)$ for $y\in S^2$. By the mean-value inequality in the Euclidean ball of radius $1/n$ about any $y\in B(x,R/n)$,

$$
\sup_{y\in B(x,R/n)} |h(y)|^2
\le C n^3 \int_{\substack{\big||z|-1\big|\le 1/n\\ |z-x|\le (R+1)/n}}
|p(z)|^2\,dz .
$$

For each $z$ in this shell the admissible $x$ have area at most $C(R/n)^2$, by comparison with a cap around $z/|z|$. Radial integration and orthogonality give a shell integral at most $C\|h\|_2^2/n$ since $s^{2j+2}$ is uniformly bounded there. Integration in $x$ therefore gives $C R^2\|h\|_2^2$ as an upper bound on the integrated squared supremum. Cauchy–Schwarz and $\|h\|_2^2=(4\pi/D)\|\Delta Z\|_2^2$ yield (5).

We use the Gaussian bound $\mathbb P(|Q-\mathbb E Q|\ge v)\le 2\exp(-c v^2/L^2)$ for an $L$-Lipschitz function of standard normals. For completeness, Jensen bounds the centered moment generating function at $\lambda$ by that of $Q(Z')-Q(Z)$ with an independent copy $Z'$. Integrate the derivative along $Z_\theta=Z\cos\theta+Z'\sin\theta$ for $0\le\theta\le\pi/2$. Jensen with uniform measure in $\theta$ and independence of $Z_\theta$ and its standard normal derivative give the bound $\exp(\pi^2\lambda^2 L^2/8)$. This argument applies first after smooth mollification preserving $L$, then by passage to the limit. Optimize in $\lambda$ for both tails.

### Upper deviation

Take $h>0$ so that $a(t+2h)<a(t)+\epsilon/4$. Let $\psi_+$ be one up to $t$, decrease linearly to zero at $t+h$, and vanish thereafter. For fixed $R$, local convergence and bounded continuity give

$$
\lim_{n\to\infty}\mathbb E Q_{R/n}(\psi_+)
=4\pi\mathbb E\psi_+(T_{0,R}(f))
\le 4\pi\,\mathbb P\{0\text{ reaches radius }R\text{ in }\{f\le t+2h\}\},
$$

where $f$ is the plane wave and $T$ on the right uses Euclidean paths. The last expression decreases to $a(t+2h)$ by path connectedness of components. Choose $R\ge1$ fixed and large, then $n$ large, so the mean is below $a(t)+\epsilon/2$. Any component of diameter at least $2R/n$ supplies a path to radius $R/n$ from each of its points by the triangle inequality and first hitting. A component of smaller diameter lies in a cap of radius $2R/n$ and has area $o(1)$. Hence an upper deviation forces $Q_{R/n}(\psi_+)\ge a(t)+\epsilon$. Equation (5) gives the second bound in (1).

### A lower estimate before checking connectivity

Set

$$
\alpha=\frac{1-\beta}{8},\qquad r=n^{-1+\alpha},\qquad \rho=40r.
$$

Here $\alpha$ is only a scale exponent. Choose $0<h<t$ with $a(t-h)>a(t)-\epsilon/8$. Let $\psi_-$ equal one up to $t-h$, decrease linearly to zero at $t$ and vanish thereafter. Write $Q=Q_{40r}(\psi_-)$. As above,

$$
Q\ge A_n(t-h)-\operatorname{Area}(B(x,80r))
$$

for any $x$, by considering the diameter of the selected component at $t-h$. Thus $\mathbb E Q>a(t)-\epsilon/4$ for large $n$, by qualitative convergence and boundedness. From (5) with $R=40n^\alpha$,

$$
\mathbb P\{Q<a(t)-\epsilon/2\}
\le 2\exp(-c D n^{-2\alpha}). \tag{6}
$$

The exponent power $1+\beta-2\alpha$ exceeds $(1+\beta)/2$ by $(1+3\beta)/4$. Every point contributing positive weight to $Q$ lies in a sublevel component at $t$ of diameter at least $40r$. The task is to bound the contribution of all such components except the diametric giant.

## 3. Simultaneous crossings in the original field

### An interpolation inequality

Let $X$ be a centered continuous Gaussian field on finitely many compact metric sets $U_1,\ldots,U_m$. Let $L_i$ be a real functional of its restriction to $U_i$, 1-Lipschitz in uniform norm. Write

$$
q_{ij}=\sup_{x\in U_i,\ y\in U_j}|\mathbb E X(x)X(y)|.
$$

For $\lambda>0$, $h>0$ and $u\in\mathbb R$ we have

$$
\mathbb P\{L_i(X)\ge u\ \forall i\}
\le \exp\left(\lambda^2\sum_{i<j}q_{ij}\right)
\prod_i\left(\mathbb P\{L_i(X)>u-h\}+e^{-\lambda h}\right). \tag{7}
$$

This is a multiplicative estimate for soft indicators, in the setting of sprinkled decoupling studied by [Muirhead](https://arxiv.org/pdf/2302.06309). Here is a proof. In each block take $f_i=\exp[-\lambda(u-L_i)_+]$. The left side is at most $\mathbb E\prod_i f_i$. For finite vectors, the logarithm of $f_i$ is $\lambda$-Lipschitz in the maximum norm. Smooth $f_i$ by convolution with a nonnegative smooth compactly supported probability density. The ratio bound $f_i(z+w)\le e^{\lambda\|w\|_\infty} f_i(z)$ is preserved, so $\|\nabla f_i\|_1\le\lambda f_i$ for the smoothed functions.

Interpolate the vector as $\sqrt{s}\,X+\sqrt{1-s}\,Y$, where $Y$ is independent of $X$ and has independent blocks with the same respective marginal laws. For the expectation $M(s)$ of the product at this vector, Gaussian integration by parts gives

$$
M'(s)=\sum_{i<j}\sum_{a,b}\mathbb E[X_{ia}X_{jb}]\,
\mathbb E_s\left[(\partial_a f_i)(\partial_b f_j)
\prod_{k\ne i,j}f_k\right].
$$

Indeed the derivative inserts half the covariance difference contracted with the Hessian. The diagonal blocks vanish and the two cross-block orders cancel the half. This follows by differentiating for $0<s<1$ and integrating by parts in the underlying standard normals, also for singular covariances. Thus $M'(s)\le\lambda^2(\sum_{i<j}q_{ij})M(s)$. Integrate from zero to one using continuity at the endpoints, then remove the smoothing. For each continuous field restriction, approximate it by interpolating finitely many values with a continuous partition of unity on balls of vanishing mesh. This map from the sampled values is a contraction in maximum norm and converges uniformly on every continuous sample. Pass to the limit for the product and marginal expectations by bounded convergence. Finally $\mathbb E f_i\le\mathbb P(L_i>u-h)+e^{-\lambda h}$. This proves (7) with the full cross-covariance cost retained.

### Amplifying the polynomial input

Write $C(z,w,u)$ for the event that a continuous path in $\{g\ge u\}$ inside $B(z,4w)$ joins $B(z,w)$ to $\partial B(z,4w)$. The score $L_{z,w}$ is the supremum, over all paths with this geometry, of the minimum of the field along the path. It is 1-Lipschitz, and

$$
\{L_{z,w}>u\}\subseteq C(z,w,u)\subseteq\{L_{z,w}\ge u\}.
$$

For small $w$, $B(z,w)\subset S_w$ and $S_{2w}\subset B(z,2\sqrt2\,w)$ in a centered chart. Hence (4) bounds $\mathbb P(C(z,w,u))$ for $u>0$.

For each fixed $u,M>0$ and all sufficiently large $n$ we claim

$$
\sup_z\mathbb P(C(z,r,u))\le n^{-M}. \tag{8}
$$

Fix a positive integer $k$ and set $w=r/(100k)$. A path for $C(z,r,u)$ meets the $k$ distance circles about $z$ at radii $r+jr/k$, $1\le j\le k$. Cover each circle by a $w$-net on it of size at most $Ck$, using its length. From a hitting point the path must still reach distance $4r$ from $z$, so it gives a $C(z_j,w,u)$ at a net center on each circle. For any choice, the $4w$-caps are separated by at least $r/k-8w$. The cross-covariance bounds in (7) are $O_k(n^{-\alpha/2})$ by (3). With $h=u/2$ and $\lambda=(4/u)\log n$ the exponential factor is $\exp(o(1))$ for fixed $k$. Each factor of the product is at most

$$
C_{k,u} n^{-\alpha/2}\log^3 n+n^{-2}\le n^{-\alpha/3}
$$

eventually. Sum over at most $(Ck)^k$ choices and take $k>3M/\alpha$, fixed before letting $n$ grow. This proves (8).

### A projection estimate

Let $W$ be the union of components of $\{g\ge t\}$ of diameter at least $16r$. For the three ambient coordinate projections $\pi_i(x)=x_i$, let $|\pi_i(W)|$ denote one-dimensional Lebesgue measure. For each fixed $0<q<1$,

$$
\mathbb P\left\{\max_{1\le i\le3}|\pi_i(W)|\ge q\right\}
\le e^{-c_q H}. \tag{9}
$$

Regularity makes $W$ a finite union of compact components. Equivalently, membership can be tested by a compact connected subset of the closed high excursion containing the point and having diameter at least $16r$. The latter description has closed graph by compactness of the space of nonempty compact subsets in Hausdorff distance and preservation of connectedness in the limit. Projections are compact and their lengths are measurable by integration.

Cover the sphere by $N_0$ fixed closed caps of radius $\pi/12$. If the event in (9) holds, for one coordinate and one cap the projection of the part of $W$ in that cap has length at least $q/N_0$. Set

$$
s=B\frac{\log n}{H},\qquad
m=\left\lfloor\frac{q}{8N_0s}\right\rfloor
$$

with $B>0$ a sufficiently large fixed constant to be chosen. We have $s\to0$ and $r/s\to0$ since $\alpha<(1-\beta)/2$. Select $m$ points of this part in order of increasing coordinate with successive coordinates at least $2s$ apart. Indeed intervals of radius $2s$ about a maximal separated family cover the projected set. Move each point by at most $r$ to a deterministic spherical $r$-net of size at most $C r^{-2}$ (take a maximal separated family and compare cap areas). At the resulting centers $z_1,\ldots,z_m$, each $C(z_j,r,t)$ occurs. Each original point has a path in its high component to distance at least $8r$ from itself.

For these ordered tuples, the support caps $B(z_j,4r)$ stay within a common cap of radius $\pi/12+5r$, avoiding antipodal pairs. Distances between the $i$-th and $j$-th support caps are at least $2s|i-j|-10r\ge s|i-j|$, because the coordinate is 1-Lipschitz. For any deterministic tuple satisfying these bounds, (3) and monotonicity give

$$
\sum_{i<j} q_{ij}
\le C m \sum_{k\ge1} F_n(ks)
\le \frac{C m}{s}\int_0^\infty F_n(v)\,dv
=\frac{4C m}{s H}. \tag{10}
$$

In the integral the switch is at $n^{-\beta}$. Both integrals equal $2/H$. The extension of the envelope to infinity only bounds the sum.

Apply (7) to the scores $L_{z_j,r}$ with $h=t/2$ and $\lambda=(24/t)\log n$. By (8) with $u=t/2$ and $M=12$, each factor is at most $2n^{-12}$. By (10), choosing $B$ sufficiently large makes the interpolation exponent at most $m\log n$. Even counting all ordered net tuples costs at most $(C r^{-2})^m\le n^{3m}$ for large $n$. A union bound over the admissible tuples and $3N_0$ choices gives at most $3N_0 n^{-7m}$ for large $n$. Since $m\log n\ge c_q H$, this proves (9). All choices made using the field have been removed by this union bound.

### The crossing estimate at intermediate radii

The same argument gives a finite-scale consequence for this band. For $0<v\le 1/16$, $R=nv$ sufficiently large and any $z$,

$$
\mathbb P(C(z,v,t))\le
\exp\left[-c\max\{\sqrt R,Hv\}\right]. \tag{10a}
$$

Both the constant and the minimum allowed $R$ can be chosen depending only on $\beta,t$. This quantifies the change between the two regimes of (3). Compare the polynomial input (4) and the large-scale bound of [MW, Propositions 4.6(ii) and 4.7] with exponent proportional to $v n^{\beta-\delta'}$ for any fixed $\delta'>0$.

To check uniformity, put $r_*=R^\alpha/n$. The proof of (8) gives $\mathbb P(C(y,r_*,t/2))\le R^{-12}$ uniformly in $y$. Indeed with $w=r_* /(100k)$ one has $nw=R^\alpha/(100k)$, the covariance cost per pair before multiplication by $\lambda^2$ is $O_k(R^{-\alpha/2})$, and the same proof uses $\log R$ throughout in place of $\log n$.

Write $L=\max\{\sqrt R,Hv\}$, so $\sqrt R\le L\le R^{(1+\beta)/2}$ since $v\le1$. Set $s_*=B v\log R/L$ and $m_*=\lfloor v/(4s_*)\rfloor$. Then $s_*/v\to0$ and $r_*/s_*\to0$ uniformly as $R\to\infty$. On a crossing take points at radial distances $v+2j s_*$ from $z$, $1\le j\le m_*$. Each gives a crossing at scale $r_*$ centered on a nearby point of an $r_*$-net of $B(z,2v)$, using the rest of the path out to radius $4v$. The net has size at most $C(v/r_*)^2\le R^3$ for large $R$. As before, support distances are at least $s_*|i-j|$ and at most $\pi/2$. The sum per index over subsequent indices is now bounded by

$$
\frac C{s_*}\int_0^v F_n(x)\,dx
\le \frac C{s_*}\min\{2\sqrt{v/n},4/H\}
\le \frac{4C v}{s_* L}.
$$

Use (7) with $h=t/2$, $\lambda=(24/t)\log R$. Taking $B$ large makes the exponential cost at most $R^{m_*}$. Summing over tuples gives at most $R^{3m_*} R^{m_*}(2R^{-12})^{m_*}\le R^{-7m_*}$ for large $R$. This proves (10a) since $m_*\log R\ge c L$. The area proof needs (9), which also controls many disconnected high components.

## 4. From projections to the component of largest diameter

Work at a regular level $t$ and assume all three lengths in (9) are below $q$, where $q<1/100$. Every component of $\{g\ge t\}$ has diameter less than $1/10$ for large $n$. Indeed a component of diameter at least $16r$ projects to an interval of length less than $q$ on each axis. Its chordal diameter is then at most $\sqrt3 q$, and geodesic distance is at most $\pi/2$ times chordal distance.

Each level circle $\Gamma$ therefore has diameter $d_\Gamma<1/10$. It bounds a unique small closed disk $E_\Gamma$ of area less than $2\pi$, contained in a closed cap of radius $d_\Gamma$ centered on any chosen point of $\Gamma$. In fact the open exterior of that cap is connected, disjoint from the curve and has area greater than $2\pi$, so it lies on the large side by the Jordan curve theorem. In particular $\operatorname{diam} E_\Gamma\le 2d_\Gamma$.

These small disks are nested or disjoint. For any pair take a point outside both, possible by area, and use the planar Jordan theorem with that point at infinity. The maximal disks are thus pairwise disjoint. The complement of their interiors, denoted by $E$, is a connected sphere with finitely many open disks removed. Its interior is connected and dense in $E$ (one can detour around the finitely many smooth disks in disjoint exterior collars). All level circles are on the boundary or inside removed disks. Every point of the sphere lies within $1/5$ of $E$ because each removed disk has diameter below $1/5$. Thus $\operatorname{diam} E\ge\pi-2/5$ by considering antipodes.

The sign of $g-t$ is constant on the interior of $E$. If it were positive then $E$ would lie in one high component, contradicting the diameter bound. Hence $E$ lies in one sublevel component. All other sublevel components lie inside individual removed disks and have diameter below $1/5$. The component containing $E$ is the unique diametric giant. The same argument covers an empty level set by taking $E=S^2$.

Consider a point contributing to $Q$ outside this giant. Its component has diameter at least $40r$, so its enclosing maximal disk satisfies $d_\Gamma\ge20r$. The entire circle $\Gamma$ is in $W$, since it is connected in $\{g\ge t\}$. For each such disk there is at least one coordinate $\pi_i$ with neither pole $\pm e_i$ in the disk, by its diameter bound. The extrema of this coordinate on the disk must be on the boundary, since the only critical points on the sphere are the poles. As the circle projects to an interval,

$$
E_\Gamma\subseteq\pi_i^{-1}(\pi_i(\Gamma))\subseteq\pi_i^{-1}(\pi_i(W)).
$$

Area on the unit sphere pushes forward under each coordinate to $2\pi$ times Lebesgue measure on $[-1,1]$. Taking the union over the three coordinates bounds the **total** possible lost area, regardless of how many disks occur. We have proved

$$
Q\le A_n(t)+6\pi q. \tag{11}
$$

Choose $q<\min\{1/100,\epsilon/(12\pi)\}$. Outside the exceptions in (6) and (9), (11) gives $A_n(t)>a(t)-\epsilon$. This proves the first bound in (1). In particular no monotonicity of the area of a diameter maximizer as the level varies was required.

## 5. Reverse probability bounds

### Excess area

Suppose $a(t)+\epsilon<4\pi$. Take $u>t$ with $a(u)>a(t)+\epsilon$, using [MW, Proposition 1.7]. Put $\sigma=t/u\in(0,1)$. Under the Gaussian law with coefficient variance $\sigma^2$, the sublevel set at $t$ has the original law at $u$. With probability tending to one at $u$, the diametric giant is unique and exceeds the target area. Indeed [MW, Theorem 1.4(i)] gives both area convergence and absence of any other component of a fixed sufficiently small positive diameter or larger (use a smaller tolerance there). A fixed positive area forces a fixed positive diameter. The density of the original coefficient law relative to the scaled one at $z$ is

$$
\sigma^D\exp\left((\sigma^{-2}-1)\|z\|^2/2\right)\ge\sigma^D.
$$

This gives an original probability at least $\sigma^D/2$ for all large $n$. It proves the second bound of (2). No matching estimate is asserted at the endpoint $a(t)+\epsilon=4\pi$.

### Deficit by latitude barriers

Let $v=a(t)-\epsilon>0$. Choose finitely many distinct fixed colatitudes $0<\theta_1<\cdots<\theta_k<\pi$ whose circles cut the sphere into strips and polar caps each of area strictly less than $v$. Equal spacing in the height coordinate with $4\pi/(k+1)<v$ works. If $g>t$ on this union of circles, every sublevel component has area less than $v$. This uses the loop idea of [MW, Proposition 7.1] for Kostlan fields. We give the probability estimate for the oscillating band directly.

Choose the zonal basis vector at degree $j$ to be $\sqrt{(2j+1)/(4\pi)}P_j(\cos\theta)$. Shifting only the $b$ zonal coefficients by a vector $w$ shifts values on the circles by $Uw$, where

$$
U_{ij}=\sqrt{(2j+1)/D}\,P_j(\cos\theta_i),\qquad j\in J.
$$

By the [Darboux formula, DLMF 18.15.4_5](https://dlmf.nist.gov/18.15.E4_5) at Jacobi parameters $(0,0)$,

$$
\sqrt{2j+1}\,P_j(\cos\theta_i)
=\frac{2}{\sqrt{\pi\sin\theta_i}}
\cos((j+1/2)\theta_i-\pi/4)+O(j^{-1}).
$$

Hence, as $n\to\infty$,

$$
\frac D b UU^{\mathsf T}
\longrightarrow \operatorname{diag}_{1\le i\le k}
\left(\frac{2}{\pi\sin\theta_i}\right). \tag{12}
$$

Indeed averaging products of the cosines over $b$ consecutive frequencies leaves only the constant half on the diagonal. All other exponential sums are bounded independently of the starting degree and of the number of terms since the nonzero differences and all sums of these angles avoid $2\pi\mathbb Z$. Here $b\to\infty$ and $\min J\to\infty$. With $y=(t+2)\mathbf 1$, take $w=U^{\mathsf T}(UU^{\mathsf T})^{-1}y$. Equation (12) gives $Uw=y$ and $\|w\|^2\le C D/b\le C' n$.

We next bound the probability of the symmetric event $\mathcal B$ that the unshifted field has absolute value at most one on all the circles. On each circle it is a trigonometric polynomial $p$ of degree at most $n$ in longitude, by restriction of a polynomial in the ambient coordinates. Its derivative satisfies $\|p'\|_\infty\le (1+2e)n\|p\|_\infty$. Indeed $P(z)=z^np(\arg z)$ on the unit circle is the boundary value of a polynomial of degree at most $2n$. By the maximum principle for $P$ and its reversed polynomial, $|P(z)|\le \max(1,|z|^{2n})\|p\|_\infty$. Apply Cauchy's derivative estimate at radius $1/(2n)$ about each point of the unit circle and differentiate $p(\theta)=e^{-in\theta}P(e^{i\theta})$. Thus a grid of $O(n)$ equally spaced longitudes on each circle, with nearest point distance at most $1/[2(1+2e)n]$ in angle, controls the supremum by twice the grid maximum.

The vector $X$ of the $m=O(n)$ grid values has unit marginal variances. With probability at least $1/2$ it lies in the Euclidean ball of radius $\sqrt{2m}$ by Markov's inequality. This ball meets at most $C^m$ half-open grid cubes of side $1/2$ in $\mathbb R^m$. Indeed their union lies in the ball of radius $2\sqrt m$, whose volume is at most $e^{2m}(2\pi)^{m/2}$ by integrating the standard Gaussian density. By Cauchy–Schwarz, two independent copies $X,X'$ fall in a common such cube with probability at least $1/(4C^m)$. The vector $(X-X')/\sqrt2$ has the law of $X$ even for a singular covariance, and on that event has all absolute values below $1/2$. Consequently $\mathbb P(\mathcal B)\ge\exp(-C' n)$.

Extend $w$ by zeros to all coefficients. Translating the symmetric event in coefficient space gives

$$
\mathbb P\{Z\in w+\mathcal B\}
=e^{-\|w\|^2/2}\mathbb E[\mathbf1_{\mathcal B}(Z)\cosh\langle w,Z\rangle]
\ge e^{-C n}.
$$

On this event the field is at least $t+1$ on every chosen circle. This proves the first bound in (2).

## 6. What remains open

The estimate of joint crossings uses absolute cross-covariances in (7). The integral in (10) then sets a scale $1/H$, larger than $1/n$ for every fixed $\beta<1$. Thus (1) and (2) leave a gap between $H$ and $n$ in the negative logarithm of the deficit probability for $0<\epsilon<a(t)$. The latitude construction rules out a deficit bound with power strictly above one, while remaining compatible with power one. The argument makes no uniform assertion as $\beta$ approaches either endpoint or $t$ tends to zero.
