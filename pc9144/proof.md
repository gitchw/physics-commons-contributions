# A resonance bound from the additive energies of Schottky cylinders and their frequencies

## 1. Statement

Let $X=\Gamma\backslash\mathbb H^2$ be a smooth, infinite-area convex cocompact hyperbolic surface with $\Gamma<\mathrm{PSL}_2(\mathbb R)$ torsion-free and non-elementary. Put $d=\delta=\dim_H\Lambda$, where $\Lambda$ is its limit set. Use the nonnegative Laplacian and the outgoing convention of [Physics Commons PC-9144](https://openrsi.foundation/openrsi-physics/commons/p/PC-009144/). Thus $s=1/2-i\lambda$.

**Theorem.** If $1/3<d<3/5$, set

$$
b(d)=\frac{3-5d}{8},\qquad A(d)=\frac12-b(d)=\frac{1+5d}{8}.
$$

For every $\epsilon>0$ only finitely many resonances lie in $\Re s\ge A(d)+\epsilon$, equivalently in $\Im\lambda\ge-b(d)+\epsilon$. In particular the entire closed half-plane $\Re s\ge (7d+2)/12$ contains only finitely many resonances in this range. At $d=1/2$ the new cutoff is $7/16$ with an arbitrarily small loss.

The last closed half-plane follows because $(7d+2)/12-A(d)=(1-d)/24>0$. The theorem gives neither finiteness for $\Re s>A(d)$ nor finiteness for $\Re s>d/2$. Indeed $A(d)-d/2=(1+d)/8$. Even a bound on the limiting rightmost real part by $d/2$ would allow infinitely many poles approaching that line from the right. See [Jakobson–Naud, Conjecture 1.1](https://www.math.mcgill.ca/jakobson/papers/critline.pdf) for the infimum formulation and [Zworski, p. 64](https://arxiv.org/abs/1609.03550) for the open half-plane formulation.

### Strategy

At scale $r\asymp\sqrt h$, linearizing the logarithmic phase gives a family of local Fourier transforms. [Cohen–Dyatlov, §§3–4](https://arxiv.org/abs/2609.30261v2) and [Wu–Peng, §§3–5](https://hexagonmath.org/pdf/2612.10012v1) use energy estimates on the frequency side. We also estimate the energy of the **spatial measure in each rescaled cylinder**. A Möbius map makes this a second reciprocal projection. Reversing the word controls how its pole is distributed. The two energies can be highly correlated. A fourth Schatten moment estimate and Hölder's inequality pair them without any independence.

We prove the rectangular energy bound we need from [O’Regan–Wu–Yi, Theorem 4.4](https://arxiv.org/abs/2607.08461) (OWY), following the incidence method of Cohen–Dyatlov. The surface application could also use Wu–Peng's Proposition 3.1 under its multiscale covering hypotheses. We do not assume that preprint's estimates here.

Constants can depend on the fixed surface, charts, cutoffs and positive loss parameters. We work at small dyadic $r$. All sets of labels can have repeated locations. A bound on their count always includes multiplicity.

## 2. Energy on a rectangle of pins and summands

For a finite positive measure $\nu$ on a bounded interval write

$$
E_r(\nu)=\int {\bf 1}_{|z_1+z_2-z_3-z_4|\le r}\,d\nu^{\otimes4}.
$$

Changing the tolerance to any fixed multiple of $r$ costs at most a constant. Indeed, put the pair sums in bins of length $r$. Their squared masses sum to at most $E_r$, and only boundedly many neighboring bins interact. The same argument works with pair differences.

Let $P,B$ lie in two fixed bounded, separated intervals. Suppose both obey, for intervals $J$ of length $\ell\ge r$,

$$
\#(P\cap J),\ \#(B\cap J)\ \lesssim\ (\ell/r)^d. \tag{1}
$$

Use weight $w=r^d$ and $\phi_p(z)=1/(p-z)$. For $S\subset P$, $Y\subset B$ put $x=w\#S$, $y=w\#Y$.

**Rectangular estimate.** For $0<d\le 2/3$ and any $\eta>0$,

$$
\sum_{p\in S} w E_r\left(\sum_{z\in Y} w\,\delta_{\phi_p(z)}\right)
\lesssim_\eta r^{3d/2-\eta}\,x^{1/2}y . \tag{2}
$$

Here $\delta_u$ denotes a point mass. Translations of the two intervals and fixed changes of scale are allowed uniformly for intervals in a fixed box with separation bounded below and uniform constants in (1).

### 2.1. Curves and first jets

Subdivide the pin interval into a fixed number of pieces so that the pin coordinate is $p=p_0+Lt$ with $|t|\le 1/2$, $L>0$ fixed, and even $|t|\le2$ stays separated from the summands. It suffices to work on each piece. For an ordered pair $z,z'\in Y$, consider

$$
F(t)=c\big((p_0+Lt-z)^{-1}+(p_0+Lt-z')^{-1}\big)
$$

with a fixed $c>0$ small enough for the $C^2([-2,2])$ norm to be less than $1/2$. A collision at the original tolerance gives a difference $O(r)$ after rescaling. The counts (1) survive the coordinate change. Write $u=(p-z)^{-1}$, $v=(p-z')^{-1}$. The jet $(F,F')$ equals $(c(u+v),-cL(u^2+v^2))$. The two reciprocals are bounded above and away from zero in absolute value.

These curves are uniformly transversal in the sense of OWY. At any fixed $t$, the jet determines $U=u+v$ and $V=uv$ by uniformly Lipschitz formulas. At $t'$ the curve divided by $c$ equals

$$
\frac{U+2qV}{1+qU+q^2V},\qquad q=L(t'-t).
$$

The denominator is $(1+qu)(1+qv)$ and is uniformly bounded away from zero. Subtracting these rational expressions and their first two derivatives bounds the $C^2$ distance by a constant times the jet distance at every $t$.

Group pairs by dyadic separation $D\le |z-z'|<2D$, $D\ge r$, and use a separate group $|z-z'|<r$ with $D=r$. The number of pairs in one group is $\lesssim y D^d r^{-2d}$ by (1). For each $t$ and each rectangle of side lengths $\ell_1,\ell_2\in[r,1]$ in jet space, the number of pairs in the group with jets in the rectangle is

$$
\lesssim D^{-d}(\ell_1\ell_2/r^2)^d. \tag{3}
$$

Indeed put $M=\max(\ell_1,\ell_2)$, $m_0=\min(\ell_1,\ell_2)$. The jet confines $u+v$ and $(u-v)^2$ to intervals of lengths $O(M)$. On either ordering, $|u-v|\asymp D$ in a separated group, so $u$ lies in an interval of length $O(M/D)$. In the close group that length already covers a bounded range. For fixed $u$, the shorter jet coordinate confines $v$ to length $O(m_0)$, using $|v|\gtrsim 1$ for the square. The reciprocal changes of variables are uniformly bi-Lipschitz. Applying (1) twice proves (3), including fixed-factor enlargements.

### 2.2. Counting large bins

In a group take a maximal $r$-separated family in $C^2$ and assign every pair to a representative within $r$. Sort the representatives by dyadic multiplicity $m$ (between $m$ and $2m$ assigned pairs). For such a family $\mathcal F$ we have

$$
\#\mathcal F\lesssim m^{-1}yD^d r^{-2d},\qquad
C_1\lesssim m^{-1}D^{-d}, \tag{4}
$$

where $C_1\ge1$ is the rectangular Katz–Tao constant of OWY Definition 4.3 with exponent $2d$. In fact, enlarge the jet rectangle by $O(r)$, apply (3) and divide by $m$. This bounds the count and hence the mesh covering number. Taking an $r$ by $r$ rectangle about one representative also gives $m\lesssim D^{-d}$.

Use the half-open dyadic grid of squares of side $r$ in $(t,F)$ coordinates. In each vertical column containing pins from $S$, choose one pin. Every other pin there is within $r$, and there are $O(1)$ pins by (1). For each representative mark the square containing the graph point at each chosen pin. Let $n_Q$ be the number of representatives marking $Q$. The marks on any one curve satisfy the cube count $O((\ell/r)^d)$ in each square of side $\ell\ge r$ by projection to $t$. This implies the OWY hypothesis with exponent $\min(2d,2-2d)$ since $d\le2/3$. Our marked points are inside $[-1,1]^2$.

Let $\mathcal P$ be the squares with $k\le n_Q<2k$ for a dyadic $k\ge1$. OWY Theorem 4.4 applied to just those marks gives, for every $\zeta>0$,

$$
k\#\mathcal P\ \lesssim_\zeta C_1^{2/3}r^{-2d/3-\zeta}(\#\mathcal P)^{2/3}(\#\mathcal F)^{1/3}.
$$

The small scale threshold there is independent of $C_1$. Cubing and using (4) yields the second of the following bounds. The first just counts all pair labels times all pins.

$$
(mk)\#\mathcal P\lesssim xyD^d r^{-3d},\qquad
(mk)^3\#\mathcal P\lesssim_\zeta yD^{-d}r^{-4d-3\zeta}. \tag{5}
$$

Taking the geometric mean cancels $D$, giving $(mk)^2\#\mathcal P\lesssim_\zeta x^{1/2}y r^{-7d/2-3\zeta/2}$.

For each pin, replacing the actual pair by its representative and using the chosen pin in the column changes the scaled sum by $O(r)$, since the slopes are bounded. Thus collisions in one group and multiplicity class are bounded by a constant times $\sum_Q (m n_Q)^2$, by the neighboring-bin inequality and the bounded pin count per column. For cross terms, put all actual sums into bins first and apply Cauchy–Schwarz over the group and multiplicity classes. The numbers of $D,m,k$ levels are all $O(\log(2/r))$ by (1). Multiplying by $w^5$ for one pin and four summands and choosing $\zeta$ sufficiently small absorbs every logarithm in the loss of (2). Empty families contribute zero.

The estimate also applies to summand measures supported on a bounded interval with mass $\lesssim r^d$ per $r$-bin, provided their occupied bin centers satisfy (1). Move each such bin to its center and majorize the mass by a constant times $w$. This changes the tolerance by $O(r)$ because of separation. In that version $y$ is $w$ times the number of occupied bins.

## 3. A Fourier estimate with two energies

Let $\nu,\tau$ be finite positive measures in a fixed bounded interval and $c_0$ a real number with $|c_0|\asymp1$. Define

$$
T f(v)=\int e^{ic_0uv/r} f(u)\,d\nu(u).
$$

Then

$$
\|T\|_{L^2(\nu)\to L^2(\tau)}^2
\lesssim r^{-1/4} E_r(\nu)^{1/4} E_r(\tau)^{1/4}. \tag{6}
$$

To see this, let $\sigma=\nu*\widetilde\nu$, $\omega=\tau*\widetilde\tau$, with tilde denoting reflection. Both are positive measures with nonnegative Fourier transforms, using $\widehat f(\xi)=\int e^{-i\xi u}f(u)\,du$. The fourth power of the operator norm is bounded by the squared Hilbert–Schmidt norm of $TT^*$, which equals

$$
I=\iint e^{ic_0uv/r}\,d\sigma(u)\,d\omega(v).
$$

Choose an even smooth probability density $\psi$ supported sufficiently near zero that $\widehat\psi(c_0v)\ge1/2$ throughout the fixed support ranges enlarged by one, and put $\psi_r(u)=r^{-1}\psi(u/r)$. Replacing $\sigma$ by $\sigma*\psi_r$ leaves at least $I/2$, by integrating in $u$ first and using $\widehat\sigma\ge0$. Replacing $\omega$ likewise retains at least half of this, integrating in $v$ first and using positivity of the smoothed measure and $\widehat\omega$. Plancherel and Cauchy–Schwarz give

$$
I\lesssim r^{1/2}\|\sigma*\psi_r\|_2\|\omega*\psi_r\|_2
\lesssim r^{-1/2}E_r(\nu)^{1/2}E_r(\tau)^{1/2}.
$$

The last step follows by expanding the squared norms. Each convolution of two smoothing kernels is $O(r^{-1})$ and vanishes outside $O(r)$, so the bound uses the pair-difference form of energy. Taking a square root proves (6).

## 4. The second energy from the reversed word

Use a Schottky presentation with the limit set in a bounded real interval. We use the notation and estimates of [Bourgain–Dyatlov, §§2.1–2.4](https://arxiv.org/abs/1704.02909) (BD). In particular $\mu$ is the Patterson–Sullivan probability and is $d$-regular. Use the stopping partition $Z(r)$ in BD (2.7). For each word $a=a_1\ldots a_n$ in it let $a^-$ be the prefix omitting the last letter, $j=a_n$, and

$$
I_a=\gamma_{a^-}(I_j),\qquad z_a\in I_a\cap\Lambda,\qquad
\nu_a=\left(z\mapsto (z-z_a)/r\right)_*
                 \frac{\mu|_{I_a}}{\mu(I_a)}.
$$

Here $I_j$ is a first-level interval. The $I_a$ are disjoint, $|I_a|\asymp r$, and $\mu(I_a)\asymp r^d=w$ (BD Lemmas 2.10–2.12). In particular the centers satisfy (1), by the upper regularity bound in an enlarged interval and the lower mass of each cylinder. All $\nu_a$ are probabilities supported in $[-1,1]$.

For **every** subset $S\subset Z(r)$ of weight $x=w\#S$ we claim

$$
\sum_{a\in S} w E_r(\nu_a)\lesssim_\eta r^{3d/2-\eta} x^{1/2}. \tag{7}
$$

For small $r$ the prefix is nonempty. Put $p_a=\gamma_{a^-}^{-1}(\infty)$. This belongs to the interval $I_{\overline{a^-}}$ of the inverse word, by the Schottky inclusions (BD (2.1)). Its first letter is inverse to the penultimate letter of $a$, hence different from $j$. Thus $p_a$ stays a fixed distance away from $I_j$.

The pin labels $p_a$ satisfy (1), even counting repetitions. In fact $|I_{a^-}|\asymp r$ by the parent-child ratio and $|I_{\overline{a^-}}|\asymp r$ by reversal (BD Lemmas 2.6 and 2.8). A prefix has only boundedly many possible last letters. The inverse intervals of these sizes have bounded overlap, since intersecting word intervals are nested and each step contracts by a fixed factor less than one (BD (2.4)). Their masses are comparable to $w$. Those meeting an interval of length $\ell\ge r$ are contained in an $O(\ell)$ enlargement, of mass $O(\ell^d)$. This proves the count without a separation assumption on the poles.

For $z\in I_j$, the exact Möbius formula gives

$$
\frac{\gamma_{a^-}(z)-z_a}{r}=u_a+v_a\phi_{p_a}(z),
\qquad |v_a|\asymp 1.
$$

Indeed $|\gamma_{a^-}'|\asymp r$ there (BD (2.28)) and $|p_a-z|\asymp1$. By BD (2.30)–(2.32) the pullback of $\mu|_{I_a}/\mu(I_a)$ is bounded above by $C\mu|_{I_j}$, since the ball-model derivative differs from the real derivative by bounded positive factors here. Consequently $E_r(\nu_a)$ is bounded by a constant times the energy of $(\phi_{p_a})_*(\mu|_{I_j})$ at tolerance $Cr$. The translation cancels in the pair sums.

Separate the finitely many choices of $j$ and of the first letter of the inverse prefix. In each case apply (2) with pins $p_a$ and the measure version for $\mu|_{I_j}$. The occupied bin centers satisfy (1) by $d$-regularity. Indeed a bounded coloring lets us choose separated support points from the bins in each color and count disjoint balls of mass $\gtrsim r^d$ in an enlarged interval. The mass in each bin is $O(r^d)$ and $y=O(1)$. This proves (7).

## 5. The transform between two copies of the limit set

On a fixed separated pair of bounded coordinate intervals consider

$$
K_h f(z)=\int e^{2i\log|z-z'+s_0|/h}G(z,z')f(z')\,d\mu(z'),
$$

where $G$ is smooth and compactly supported in the rectangle. All estimates are uniform for sufficiently small real shifts $s_0$ and amplitudes bounded in every fixed smooth norm. We show, for each $\theta>0$,

$$
\|K_h\|_{L^2(\mu)\to L^2(\mu)}
\lesssim_\theta h^{(3d-1)/8-\theta}. \tag{8}
$$

Choose dyadic $\sqrt h\le r<2\sqrt h$. Take cylinder labels on the output and input sides meeting the support projections. For small $r$ their centers lie in slightly enlarged intervals still uniformly separated after translation. Denote the two index sets by $P_0,B_0$. In a bilinear test against unit vectors $g,f$ set

$$
U_a=\|g(z_a+r\,\cdot)\|_{L^2(\nu_a)},\qquad
V_b=\|f(z_b+r\,\cdot)\|_{L^2(\nu_b)}.
$$

By disjointness and $\mu(I_a)\asymp w$ we have $\sum_a w U_a^2,\sum_b w V_b^2\lesssim1$. Write the restrictions of $\overline g,f$ as $U_a g_a,V_b f_b$ with local norms at most one, choosing zero on zero cells.

### 5.1. Linearization

Write $z=z_a+ru,\ z'=z_b+rv,\ D_{ab}=z_a-z_b+s_0$. The linear part of the phase after removing its constant term is

$$
\frac{c_0}{r}\left(\frac{u}{D_{ab}}-\frac{v}{D_{ab}}\right),\qquad c_0=2r^2/h\in[2,8).
$$

The residual phase and all its derivatives on $[-2,2]^2$ are uniformly bounded, by Taylor's formula and $r^2/h\le4$. Multiply its exponential and the amplitude by a smooth cutoff equal to one on $[-1,1]^2$ and supported in $(-2,2)^2$. Their period-four Fourier series has coefficients bounded by $C_N(1+|k|+|l|)^{-N}$ uniformly in the pair and $h$, by integration by parts. For each fixed mode, absorb its one-variable factors in $g_a,f_b$, preserving their norms. The constant phase has modulus one. Since $\mu(I_a),\mu(I_b)\asymp w$, it suffices by the triangle inequality and summability to bound

$$
\sum_{a,b}w^2 U_a V_b P_{ab}Q_{ba},\quad
P_{ab}=\left|\int e^{ic_0u/(rD_{ab})}g_a(u)\,d\nu_a(u)\right|,\quad
Q_{ba}=\left|\int e^{-ic_0v/(rD_{ab})}f_b(v)\,d\nu_b(v)\right|. \tag{9}
$$

In particular $P,Q\le1$. It is important that the modified $g_a$ in a fixed mode does not depend on $b$, and likewise $f_b$ does not depend on $a$.

### 5.2. Restricted second moments and summation

Take any $S\subset P_0$, $Y\subset B_0$ with weights $x=w\#S$, $y=w\#Y$. For each $a$ put

$$
\tau_{a,Y}=\sum_{b\in Y}w\,\delta_{1/D_{ab}}.
$$

By (2) with translated pins $z_a+s_0$ and summands $z_b$,

$$
\sum_{a\in S}w E_r(\tau_{a,Y})\lesssim_\eta r^{3d/2-\eta} x^{1/2}y. \tag{10}
$$

Apply (6) to the local input measure $\nu_a$ and output measure $\tau_{a,Y}$. Sum in $a$ and use Hölder with exponents $2,4,4$, then (7) and (10). This gives

$$
\begin{aligned}
\sum_{a\in S,b\in Y}w^2 P_{ab}^2
&\lesssim r^{-1/4} x^{1/2}
\left(\sum_{a\in S}w E_r(\nu_a)\right)^{1/4}
\left(\sum_{a\in S}w E_r(\tau_{a,Y})\right)^{1/4}\\
&\lesssim_\eta r^{(3d-1)/4-\eta/2} x^{3/4}y^{1/4}.
\end{aligned} \tag{11}
$$

The same estimate for $Q_{ba}^2$ interchanges $x,y$, since $-1/D_{ab}=1/(z_b-s_0-z_a)$. Cauchy–Schwarz on the rectangle now gives

$$
\sum_{a\in S,b\in Y} w^2 P_{ab}Q_{ba}
\lesssim_\eta r^{(3d-1)/4-\eta/2}\sqrt{xy}. \tag{12}
$$

This is where both restricted estimates are needed. No distributional assumption on the pins conditional on a chosen local energy has been made.

For (9) discard the portions $U_a<r^2$ or $V_b<r^2$ at cost $O(r^2)$ by the weighted $L^1$ bounds. The remaining levels are at most $O(w^{-1/2})$, so dyadic decomposition uses $O(\log(2/r))$ levels on each side. On a level starting at $u_*$ of weight $x$ we have $u_*\sqrt x\lesssim1$, and likewise on the other side. Thus (12) pays exactly for the two level heights. Summing and taking $\eta$ small proves (8), since $r\asymp\sqrt h$.

## 6. Thickening and poles

For clarity we give the transfer to Lebesgue neighborhoods. Let $W>0$ be small and $\mu_W$ the convolution of $\mu$ with uniform probability on $[-2W,2W]$. Its density is $\gtrsim W^{d-1}$ on $\Lambda(W)$ by lower regularity. Use now the same oscillatory kernel as in §5 at $s_0=0$, before any measure is attached. Its operator with input and output measure $\mu_W$ has the same bound (8). Indeed write its bilinear form as the average over two independent shifts $t,t'$ in $[-2W,2W]$ of forms against $\mu$, with shift $s_0=t-t'$ in the phase and translated amplitude and tests. Use slightly larger separated rectangles. The averaged squared norms of the translated tests equal their squared norms for $\mu_W$, so Cauchy–Schwarz proves the assertion.

To use Lebesgue tests supported in $\Lambda(W)$, divide each by the density of $\mu_W$ on this neighborhood, extending by zero elsewhere. Each resulting $L^2(\mu_W)$ norm costs at most $C W^{(1-d)/2}$ times the original Lebesgue norm. Thus including the semiclassical normalization gives a bound

$$
C_\theta h^{-1/2} W^{1-d}h^{(3d-1)/8-\theta}. \tag{13}
$$

On the circle the kernel in [Dyatlov–Zahl, (1.6)](https://arxiv.org/abs/1504.06589) is $(2\pi h)^{-1/2}|y-y'|^{2i/h}\chi(y,y')$ with smooth cutoff supported away from the diagonal. In the bounded Schottky chart the squared chordal distance is $4(z-z')^2/((1+z^2)(1+(z')^2))$. The extra factors give unitary multipliers, and the smooth arclength factors go into the amplitude. A finite partition reduces to separated rectangles. The chart is bi-Lipschitz near the compact limit set, so for each fixed neighborhood constant in their Definition 1.1 we may take $W=C h^\rho$ in (13). The exponent becomes

$$
-\tfrac12+\rho(1-d)+(3d-1)/8-\theta
=b(d)-(1-\rho)(1-d)-\theta.
$$

Given any loss $\epsilon>0$, choose $\theta<\epsilon/2$ and $0<\rho<1$ with $(1-\rho)(1-d)<\epsilon/2$, independently of the cutoff and neighborhood constant. This is exactly the hyperbolic fractal uncertainty principle with exponent $b(d)>0$. Dyatlov–Zahl Theorem 3 gives finiteness for $\Im\lambda>-b(d)+\epsilon/2$, which contains $\Im\lambda\ge-b(d)+\epsilon$. This proves the theorem.

If orientation-reversing isometries are allowed, take the orientable double cover. Its group has the same limit set since the full orbit is a union of two subgroup orbits at bounded pointwise distance from one another. The cover remains convex cocompact and of infinite area. The base resolvent is the compression of the covering resolvent under normalized pullback, first in the physical region by intertwining the Laplacians and then by meromorphic continuation on compactly supported tests. Thus a base pole must also occur upstairs.

## 7. Comparison and limitations

For curvature $-1$ the geodesic flow pressure in this normalization is $\mathcal P(q)=d-q$. The classical half-pressure estimate gives the gap $1/2-d$ when positive. [Bourgain–Dyatlov, §1](https://doi.org/10.4007/annals.2018.187.3.5) give a positive surface-dependent gap throughout $d<1$. The gain of the present exponent over $1/2-d$ is $(3d-1)/8$. Positivity of the new exponent cuts off at $3/5$.

The dimension-only exponents in Cohen–Dyatlov v2 and Wu–Peng are $2/5-3d/4$ and $(4-7d)/12$ respectively, with arbitrarily small losses in their stated ranges. Our increases there are $(5d-1)/40$ and $(1-d)/24$. The proof uses the Schottky structure and makes no corresponding claim about arbitrary regular sets.

[Soares, Theorem 1.2](https://arxiv.org/abs/2610.17276) gives a different bound $d-d\beta_F/(4d+2\beta_F)$ for the limiting real part, with $\beta_F$ defined by uniform nonlinear Fourier decay of order $\beta_F/2$. In that convention the dyadic summation in [Dyatlov, §5.1, (5.6)–(5.7)](https://arxiv.org/abs/1903.02599) gives the comparison $d-\beta_F/4$ when combined with the thickening argument. Indeed the kernel of $K_hK_h^*$ on $\mu$ is bounded by $C\min(1,(h/|z-\tilde z|)^{\beta_F/2})$ by the normalized phase difference on separated intervals as in BD (4.6)–(4.7), for any admissible decay exponent. The Schur integral is $O(h^{\beta_F/2})$ since $\beta_F/2<d$. One may pass to the supremum of admissible exponents with a loss. Our bound improves this last comparison when $\beta_F<(3d-1)/2$. We do not claim to dominate all surface-specific bounds, nor to improve local resonance counting estimates.

The only pole-finiteness conclusion is the partial one in §1. In particular no assertion about the absence of an infinite sequence with $\Re s\downarrow d/2$ from the right follows from this proof.
