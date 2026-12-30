# Twofold brightening by point lenses on analytic arcs

## 1. Results

Consider [Physics Commons PC-91420](https://openrsi.foundation/openrsi-physics/commons/p/PC-091420/).
For $N$ distinct poles of positive masses summing to one, use exactly the map
and total unsigned flux in the question. Thus
$$
 G(z)=\sum_j\frac{m_j}{z-a_j},\quad F(z)=z-\overline{G(z)},\quad
 u(z)=|G'(z)|,\quad \mu(y)=\sum_{F(z)=y}|1-u(z)^2|^{-1}.
$$
There is no external field. Write $\Delta=2\pi-|\{\mu\ge2\}|$ for one
configuration, $D_N=\inf\Delta$ and $\epsilon=\sqrt{\log N/N}$ for $N>1$.
All logarithms are natural. We prove
$$
 \boxed{\quad \frac{c_*}{\sqrt N}\le D_N\le(4\sqrt2+o(1))\epsilon,\qquad
 c_*=4\sqrt{\tfrac12(1-\log 2)e^{-5}
                 +(\log 2-\tfrac12)e^{-3-2\sqrt2}}.\quad} \tag{1}
$$
The lower bound also applies at $N=1$. Both constants improve on
[Zhang and Cui, fixed note, eq. (1)](https://github.com/DelicateNorman/lens-brightening-area/blob/664c3287a329f00de233b25a2932702c42dbadaf/proof.md),
whose constants are $e^{-3}\sqrt{2(1-\log 2)}$ and $2\sqrt2\,\pi$.
Their polygon at the specified radius has that latter leading constant.
Our upper bound uses a different configuration, with its **full** deficit
asymptotic to $4\sqrt2\,\epsilon$.

For arbitrary lenses let $M=|\{z:u(z)>1\}|$ be the negative-parity
**image-plane area**. We also prove
$$
 \boxed{\quad N\Delta M\ \ge\ 16 e^{-6}\log(1+\pi/M).\quad} \tag{2}
$$
Thus any family with $M=O(\epsilon)$ has $\Delta=\Omega(\epsilon)$.
To beat the logarithm along a sequence, in the sense $\Delta=o(\epsilon)$,
one must have $M/\epsilon\to\infty$. Section 2 identifies where almost all
of this area would have to map. We do not settle logarithmic necessity for
unrestricted configurations.

### Exact law for a class of lenses on simple arcs

Fix a real analytic injection $\psi:[0,1]\to\mathbb C$ with
$\psi'\ne0$ including at both ends. Write $\Gamma=\psi([0,1])$.
Let $f(s)=q(s)\sqrt{s(1-s)}$ be a probability density in the parameter,
where $q$ is real analytic and strictly positive on $[0,1]$.
Analyticity here includes a neighborhood of each endpoint. Put
$$
 s_j=(j-\tfrac12)/N,\quad x_j=\psi(s_j),\quad
 Z_N=N^{-1}\sum_{j=1}^N f(s_j),
 \qquad a_j=L x_j,\qquad m_j=\frac{f(s_j)}{N Z_N}.
 \tag{3}
$$
The scale $L=L_N>0$ is arbitrary. The positions are distinct,
and the positive weights sum exactly to one. Define
$$
 S(w)=\int_0^1\frac{f(s)}{w-\psi(s)}\,ds,\quad
 \mathcal E=\int_{\mathbb C\setminus\Gamma}|S'(w)|^2\,dA(w),\quad
 I=\int_0^1|\psi'(s)|^2\,ds,\qquad \lambda=L^{-2}.
$$
Here $dA$ is ordinary planar area. If $c_N=\lambda/\epsilon$ stays in a
compact subinterval of $(0,\infty)$ then
$$
 \frac{\Delta}{\epsilon}=c_N\mathcal E+\frac{I}{2\pi c_N}+o(1).
 \tag{4}
$$
Conversely $\Delta=O(\epsilon)$ forces this restriction on $c_N$.
Consequently, for any sequence of scales,
$$
 \liminf_{N\to\infty}\frac{\Delta}{\epsilon}
 \ \ge\ 2\sqrt{\frac{\mathcal E I}{2\pi}}\ \ge\ 4\sqrt2. \tag{5}
$$
The first bound is attained in the limit at
$c_N=\sqrt{I/(2\pi\mathcal E)}$. For the second bound take
$$
 \psi(s)=2s-1,\qquad f(s)=\frac8\pi\sqrt{s(1-s)},\qquad
 L^2=\pi\sqrt2/\epsilon . \tag{6}
$$
Thus the limiting density in $x=2s-1$ is
$\rho(x)=(2/\pi)\sqrt{1-x^2}$. These fixed profiles are optimal within (3).
The theorem is pointwise
in the pair of profiles. It does not compare arbitrary $N$-dependent
profiles. The continuous semicircle lens and its transform are classical,
see [Martínez Alonso and Medina, eqs. (30)–(32)](https://arxiv.org/pdf/1803.03424).
The sampling, scale selection and loss analysis here concern finite
point lenses.

## 2. Flux bookkeeping and a uniform obstruction

We use the excess-area identity and the level and disk arguments of
[Zhang and Cui, §§2–3](https://github.com/DelicateNorman/lens-brightening-area/blob/664c3287a329f00de233b25a2932702c42dbadaf/proof.md).
For clarity we give the details, including the changes that allow all
shear levels and both parities to be used.

Ignore null sets of critical values and their preimages. Indeed $u=1$
is a proper real algebraic level off the poles, and Sard's theorem and
local inversion give the other null sets. The map is proper on the
punctured plane and has finite regular fibers. Their number $p(y)$ of
positive images is at least one. A minimum of
$|z-y|^2/2-\sum m_j\log|z-a_j|$ exists away from the poles and at regular
values its Hessian is positive definite. Each positive image has flux
at least one. The area formula gives
$|F^{-1}(B)|=\int_B\mu\,dA$. At infinity
$|F(z)|=|z|-|z|^{-1}+O(|z|^{-2})$ for each fixed lens.
The preimage of a large disk of radius $R$ therefore differs from
the disk of radius $R+1/R$ by a strip of width $O(R^{-2})$ and holes
within $O(R^{-1})$ of the finitely many poles. Subtracting $\pi R^2$
and using monotone convergence gives $\int(\mu-1)\,dA=2\pi$.

Write $a(y)$ for the sum over positive images of their flux minus one
per image, and $b(y)$ for the sum of negative-image fluxes. Set
$W=\{p=1,\ \mu\ge2\}$. With all source integrals over regular values,
$$
 \mu-1=p-1+a+b,\qquad
 \int b\,dA=M,\qquad\int a\,dA=\int_{u<1}u^2\,dA.
$$
In particular $0<M\le2\pi$. Since $p\ge2$ suffices for twofold
brightening, the exact identity is
$$
 \Delta=\int_{\mathbb C}\min(u^2,1)\,dA
            +\int_{\mathbb C}(p-2)_+\,dA-|W| . \tag{7}
$$
The loss $\ell=\mu-1-\mathbf 1_{\{\mu\ge2\}}$ is nonnegative and
integrates to $\Delta$. Off $W$ it dominates $a+b$.
Thus $\int_{W^c}b\,dA\le\Delta$. In particular a sequence beating the
logarithm must send a fraction tending to one of its negative image area
to sources in $W$, by (2). Moreover (7) implies
$M\le\Delta+|W|$, so such a sequence also requires
$|W|/\epsilon\to\infty$. To see the growth directly, if
$M\le C\epsilon$ on a subsequence, then
$\log(1+\pi/M)\ge(\tfrac12+o(1))\log N$ there and (2) forces
$\Delta\ge(8 e^{-6}/C+o(1))\epsilon$.

### A perimeter bound at every level

Let $P(t)$ denote the length of $u=t$ at a positive regular level.
For every finite-area image set $U\subset\{u\le t\}$ we claim
$$
 \int_U u\,dA\le\sqrt{|U|\Delta}+3\pi+(t-1)_+ M . \tag{8}
$$
For positive images over $W^c$ use Cauchy–Schwarz and
$\int_{W^c}a\le\Delta$. Over $W$ the one positive image contributes
$u/(1-u^2)=\sqrt{a(1+a)}\le a+1/2$ per source area. Here
$|W|\le2\pi$ and $\int_W a\le2\pi-M$. The negative images in $U$
cost at most $tM$. This proves (8).

Cover the closures of the components of $u>t$ (with their poles filled in) by
disks with sum of radii $\le P(t)/4+\eta$, for arbitrarily small
$\eta>0$. In fact a closed simple curve of length $l$ fits in a disk
of radius $l/4$. Its smallest enclosing disk has center in the convex
hull of its boundary contacts, else a small shift would reduce the
radius by compactness and strict separation. Two antipodal contacts
give the assertion by the two paths between them. Otherwise three
contacts suffice by planar convexity, with successive central angles
at most $\pi$. Their triangle has perimeter at least $4r$ for radius
$r$, since $2r\sin(\theta/2)\ge 2r\theta/\pi$ and the angles sum
to $2\pi$. The curve is at least as long as this triangle. The disk also
contains the enclosed region. Apply this to the outer boundaries and
enlarge slightly.

Merge touching or intersecting disks into enclosing disks of radius
the sum of the radii (a suitable center lies on the line of centers). Grow the disjoint disks by common factors, merging
at contacts, for total log growth $T$. This is the growing-disk
construction of the fixed note, cf. [Serfaty, §8.1](https://arxiv.org/pdf/1403.6860v4).
The swept annuli have disjoint interiors, are in $u\le t$, and their
union $U$ has area at most $\pi e^{2T}(P(t)/4+\eta)^2$.
A growing circle of center $d$, radius $r$, enclosing mass $m$ has
$\int u\,ds\ge|\oint (z-d)G'(z)\,dz|/r=2\pi m/r$ by residues.
The enclosed masses sum to one at each time, hence $\int_U u\ge2\pi T$.
Use (8) with $T=5/2+(t-1)_+ M/(2\pi)$ and let $\eta\downarrow0$.
This also excludes $\Delta=0$ and gives
$$
 P(t)^2\ge\frac{64\pi}{\Delta}
       \exp\!\left(-5-\frac{(t-1)_+M}{\pi}\right). \tag{9}
$$

The rational map $G'$ has degree $2N$ by its double poles. Consequently
$\int_{u=t}|G''|\,ds=4\pi Nt$. Cauchy–Schwarz on the level and coarea
give, for any nonnegative measurable $k$,
$$
 \int k(u)\,dA\ge\frac1{4\pi N}
               \int_0^\infty k(t)P(t)^2\,\frac{dt}{t}. \tag{10}
$$
The finitely many exceptional levels can be omitted. Taking
$k=\mathbf 1_{(1,\infty)}$ and restricting the right side to
$1<t<1+\pi/M$ proves (2).

Finally take $k(t)=(2t^2-1)_+$ for $t<1$ and
$k(t)=(2-t^2)_+$ for $t>1$, with $k(1)=0$.
Then $\int k(u)\,dA\le\Delta$. Indeed each positive image contributes
its flux in excess of two, truncated below at zero, and each negative
image its flux in excess of one, similarly truncated. A nonzero term
forces $\mu\ge2$. If a positive term occurs, at least two have been
subtracted from the total. If only negative terms occur, the omitted
positive image and one unit subtracted from a negative image already
account for two. This proves the inequality source by source.
The two integrals of $k(t)/t$ below and above one are respectively
$(1-\log 2)/2$ and $\log 2-1/2$. Inserting (9) into (10) and using
$M\le2\pi$ gives the lower bound of (1).

## 3. Scaling and the range of interest

For (3) use $w=z/L$, so source coordinates scaled by $L$ are given by
$$
 \mathcal F_N(w)=w-\lambda\overline{S_N(w)},\qquad
 S_N(w)=\frac1{N Z_N}\sum_{j=1}^N\frac{f(s_j)}{w-x_j}.
$$
The physical shear is $u(Lw)=\lambda|S_N'(w)|$, and physical areas
are $1/\lambda$ times scaled areas, on either plane. The normalization
$Z_N=1+O(N^{-1})$ follows from bounded variation of $f$.

First, if $\Delta=O(\epsilon)$ then $\lambda=O(\epsilon)$.
Indeed for $|z|>R=C\max(1,L)$ with $C$ sufficiently large for the fixed arc,
$G'(z)=-z^{-2}(1+O(1/C))$ by positivity and total mass one.
The integral of $u^2$ there is at least $c/R^2$ for some $c>0$.
Removing the positive images of $W$ costs at most $O(R^{-4})$ since
the preimage of $\{\mu\ge2\}$ has area at most $4\pi$ by the budget.
Taking $C$ large, the remaining integral is bounded above by $\Delta$
and below by $c/(2R^2)$.

Second, $\Delta\to0$ requires $B=N\lambda\to\infty$ for the profiles
in (3). Otherwise pass to a subsequence with $B\to b_0<\infty$.

* For $b_0=0$, near each bulk pole ($1/4\le s_j\le3/4$) the annulus
  where its own shear is between $0.82$ and $0.88$ has physical area
  a fixed positive multiple of $m_j$. Its radius is $O(N^{-1/2})$,
  whereas adjacent separations are at least $cL/N$ with
  $(L/N)\sqrt N=B^{-1/2}$. These annuli are disjoint for large $N$.
  The sum of the other shear moduli there is $O(B)$ by the spacing
  bound and summability of $k^{-2}$. The function $k(u)$ from the
  end of §2 is bounded below by a positive constant on these annuli,
  whose combined area is bounded away from zero.
* For $b_0>0$ take $w=x_j+\psi'(s_j)\zeta/N$ at bulk poles.
  Uniformly on compact subsets of the upper $\zeta$ half-plane and
  in these indices,
  $$
    -\lambda S_N'(w)=
       \frac{b_0 f(s_j)}{\psi'(s_j)^2}
           \sum_{k\in\mathbb Z}(\zeta-k)^{-2}+o(1).
  $$
  For each fixed offset this follows by Taylor expansion, and the
  tails are uniformly bounded by a constant times $\sum_{|k|>K}k^{-2}$
  for large $K$, by the lower spacing bound. Here and in the preceding case
  $|\psi(s)-\psi(t)|\ge c|s-t|$ by compactness and the nonzero
  continuous divided difference. The modulus of the sum
  on the positive imaginary axis varies continuously from infinity
  to zero (bound the absolute sum at height $h$ by $O(1/h)$ as
  $h\to\infty$). With $s_j$ replaced by $1/2$ in the coefficient,
  choose a point where the limiting modulus of the whole expression
  is $0.85$. By continuity, for all $s_j$ in a fixed small interval
  about $1/2$ and $\zeta$ in a fixed small disk there, the actual
  shear lies between $0.8$ and $0.9$ for large $N$. Make the disk
  small enough to ensure disjointness in $w$ by the same spacing bound. Each
  physical area is comparable to $1/(N^2\lambda)$ and there are
  order $N$ disks. Again the last estimate of §2 precludes $\Delta\to0$.

It now suffices to work with
$$
 \lambda=O(\epsilon),\quad B=N\lambda\to\infty,\quad
 H=\frac{\log B}{2\pi N},\qquad K=\lambda+H/\lambda.
 \tag{11}
$$
We shall prove the more flexible expansion
$$
 \Delta=\lambda\mathcal E+2 H I/\lambda+o(K). \tag{12}
$$
Here $K\to0$, $NH\to\infty$ and $\lambda^2=O(H)$.
For the last estimate, when $B\ge N^{1/4}$ use
$H\ge(\log N)/(8\pi N)$, and otherwise use $\lambda^2<N^{-3/2}$.

## 4. Midpoint estimates near the arc

We give the estimates used to handle the discrete row. Use a complex
coordinate $w=\psi(v)$, $v=t+i h$, on a fixed small rectangular
neighborhood of $[0,1]$. The chart is holomorphic
and bi-Lipschitz after shrinking the rectangle. Indeed the divided
difference of $\psi$, completed by its derivative on the diagonal,
is bounded away from zero on $[0,1]^2$ and hence on a neighborhood.
Write $d=\min(|v|,|1-v|)$ and $p_0(v)=f(v)/\psi'(v)$, continuing the
square roots from the open interval into $0<\operatorname{Re}v<1$.
Then $p_0(v)$ is $\sqrt{v(1-v)}$ times a nonvanishing analytic factor.

In the upper part of this strip define
$$
 Q_N(v)=\pi\cot(\pi(Nv-\tfrac12))+i\pi .
$$
For $0\le t\le1$, $h>0$ we have
$$
 Z_NS_N(\psi(v))=S(\psi(v))+p_0(v)Q_N(v)+R_N(v),\qquad
 |R_N^{(j)}(v)|\le C/(N d^{j+1/2}),\quad j=0,1. \tag{13}
$$
Throughout, constants may depend on the fixed profiles and chart.
On the lower half use $-i\pi$ in place of $+i\pi$ in $Q_N$.
The estimates below work on both sides, without assuming a real arc.

Here are details of the remainder estimate. In the quadrature variable
$s$ subtract $p_0(v)/(v-s)$ from the Cauchy integrand, leaving
$$
 T(s,v)=\frac{p_0(s)D(s,v)-p_0(v)}{v-s},\quad
 D(s,v)=\frac{(v-s)\psi'(s)}{\psi(v)-\psi(s)}.
$$
The factor $D$ is analytic with removable diagonal, bounded together
with the derivatives used below, and $D(v,v)=1$.
The midpoint error for a function of $s$ is bounded by $1/N$ times
its total variation. We verify
$$
 \int_0^1|\partial_s\partial_v^j T(s,v)|\,ds
       \le C d^{-j-1/2},\qquad j=0,1.
$$
For $|v-s|<d/4$, $p_0$ and its derivatives of order $l\le3$ along
the joining segment are $O(d^{1/2-l})$. This follows from the
square-root factorization, continuing locally in a disk missing both
ends. Write the divided difference as an integral of the first
derivative in its first variable of $p_0(s)D(s,v)$ along that segment
(with a minus sign). The integrand after the required differentiations
is $O(d^{-3/2-j})$ on a set of length $O(d)$.

On a shell $r\le|v-s|\le2r$, $r\ge d/4$, the numerator is
$O(\sqrt r)$, its $v$ derivative is $O(d^{-1/2})$, and the integrals
of the absolute values of its $s$ and mixed derivatives are
$O(\sqrt r)$ by the integrable inverse square roots at the endpoints.
The quotient rule therefore gives a bound $C r^{-1/2}$ for $j=0$
on the shell, and $C(r^{-3/2}+d^{-1/2}r^{-1})$ for $j=1$.
Summing dyadically proves the estimates.

For the subtracted pole kernel the midpoint sum minus the integral
over the entire real line equals $Q_N(v)$, taking symmetric limits.
Indeed pairing the half-integer poles in the logarithmic derivative
of the cosine product gives
$\sum_{k\in\mathbb Z}(Nv-k-1/2)^{-1}=\pi\cot(\pi(Nv-1/2))$
in that pairing, and the symmetric integral of $(v-s)^{-1}$ is
$-i\pi$. The omitted half-lines outside $[0,1]$ consist of full
mesh cells. Their errors for the kernel and its $v$ derivative are
$O(1/(N d^{1+j}))$ by integrating $C|v-s|^{-2-j}/N$ there.
Multiplication by $p_0(v)$ and the product rule finish (13).

We record also that
$$
 |S(\psi(v))|\le C,\qquad |S'(\psi(v))|\le C d^{-1/2}
 \tag{14}
$$
off the arc in the chart. In fact in the expression for $S(\psi(v))$,
replace $1/(\psi(v)-\psi(s))$ by $1/((v-s)\psi'(v))$ and $q(s)$ by
$q(v)$. Both subtractions leave terms analytic across $[0,1]$ by
removable divided differences. The remaining integral is
$$
 \frac{q(v)}{\psi'(v)}
       \int_0^1 \frac{\sqrt{s(1-s)}}{v-s}\,ds
 =\frac{\pi q(v)}{2\psi'(v)}
       \left(2v-1-\sqrt{(2v-1)^2-1}\right),
$$
where the root is asymptotic to $2v-1$ at infinity. This follows by
$2s-1=\cos\theta$ and the elementary integral
$\int_0^\pi(w-\cos\theta)^{-1}\,d\theta=\pi/\sqrt{w^2-1}$
(use the half-angle substitution for $w>1$, then continuation).
This proves (14) and $\mathcal E<\infty$, since $S'=O(|w|^{-2})$
at infinity.

For $t$ outside $[0,1]$ in the chart and $d\ge1/N$ the bounds (14)
also hold for $S_N$ with uniform constants. For instance on the left,
$|\psi(v)-x_j|\ge c(d+s_j)$ and $f(s_j)\le C\sqrt{s_j}$.
Summing the resulting bounds with denominator $d+s_j$ or
$(d+s_j)^2$ on $s_j\le d$ and then on dyadic shells gives the assertions.
The right end follows by reflection. Off a fixed neighborhood of the
arc, $S_N,S_N'$ converge locally uniformly to $S,S'$ by quadrature,
and the decay at infinity is uniform.

## 5. Exterior and central images

Fix $0<\delta<1/4$. All little-oh estimates in this section first
take $N\to\infty$ at fixed $\delta$. Put
$$
 H_+=(1+\delta)H,\qquad H_-=(1-\delta)H,\qquad r=H^{3/4}.
$$
Take the following disjoint regions in the scaled image plane, up to
null boundaries. The boundaries also map to null sets by local
smoothness off the poles.

* The **exterior** $U$ is everything except the chart images of
  $\{0\le t\le1,\ |h|\le H_+\}$ and of the two disks $d\le r$.
* The **central region** $V$ is the chart image of
  $\{\delta\le t\le1-\delta,\ 1/N\le|h|\le H_-\}$.
  For large $N$ it misses the endpoint disks.
* Call the remainder $T_0$.

Taylor expansion of the area factor $|\psi'(v)|^2$ and boundedness
of $\psi'$ give the scaled areas
$$
 |V|=2HI+O(\delta H)+o(H),\qquad
 |T_0|\le C\delta H+o(H). \tag{15}
$$
In fact the omitted central line strip costs $O(1/N)=o(H)$ and the
endpoint disks cost $O(r^2)=o(H)$. Constants multiplying $\delta$
in these area bounds are independent of $\delta$.

### Small shear, energy and image count on the exterior

Uniformly on $U$,
$$
 |S_N|\le C,\qquad \lambda|S_N'|=o(1).
 \tag{16}
$$
To see this, in the strip of (13) use
$|Q_N|\le C e^{-2\pi Nh}$ and $|Q_N'|\le CN e^{-2\pi Nh}$
for $h\ge1/N$, from the exponential form of the cotangent.
For $h\ge H_+$ and $d\ge r$ the derivative after multiplication by
$\lambda$ is bounded by
$$
 C\left(\lambda r^{-1/2}+B^{-\delta}
                       +\frac{\lambda}{N r^{3/2}}\right)=o(1)
$$
by (11), $Nr\to\infty$ and $\lambda^2=O(H)$. The bounds for the
remaining points follow from §4. We also have
$$
 \lambda\int_U |S_N'|^2\,dA=\lambda\mathcal E+o(K). \tag{17}
$$
Indeed the omitted part of the continuum energy tends to zero by
integrability. On the portions with $t\notin[0,1]$ and away from the
chart use dominated convergence with the bounds of §4 for the squared
difference of derivatives, extending by zero outside $U$.
In the strip the squared derivative error from $R_N$ has integral
$O(1/(N^2 r))$ by (13). The $p_0' Q_N$ contribution has squared
integral $O(B^{-2(1+\delta)})$ since $d^{-1}$ is integrable.
The $p_0 Q_N'$ contribution has squared integral
$O(N e^{-4\pi N H_+})$ by integration in $h$. Multiplying the last
bound by $\lambda$ gives $O(B^{-1-2\delta})=o(H/\lambda)$.
The normalization tends to one and chart derivatives are bounded
above and away from zero. Thus
$\lambda\int_U|S_N'-S'|^2=o(K)$, which yields (17) by Cauchy–Schwarz
since $\lambda\le K$.

For large $N$ the exterior supplies at most two images per source.
Otherwise take three for each member of a subsequence. By (16)
they have mutual distances $O(\lambda)$. Pass to a common limit
on the sphere. If the limit is off the arc or at infinity, their
short chords have uniformly small physical shear, impossible by
integration of $S_N'$. Otherwise the three lie in the chart near
the arc. Two have $v$ coordinates in the same closed half-plane.
We describe a path between those two in the upper half, the lower
case following by reflection of the path in parameter space.
Denote their distance in $v$ by $l$.

If both heights are at least $H_+$, join by a chord, replacing any
parts inside the endpoint disks by the shorter circular arcs in the
upper half. The arcs stay at height at least $H_+$, and their lengths
are at most $\pi/2$ times those of the replaced parts. If a height
is below $H_+$ and $l\ge H_+$, first raise each low point vertically
to $H_+$, at total cost at most $2l$. These vertical paths are outside
the horizontal span of the strip and move away from both disk centers.
Then apply the preceding construction. If a height is below $H_+$
and $l<H_+$, the low point is outside $[0,1]$ horizontally by at
least $\sqrt{r^2-H_+^2}$ since it misses the endpoint disks.
The chord stays outside that interval and at distance at least $r/2$
from the endpoints for large $N$. The same derivative estimates hold
there with $r/2$ in place of $r$. In every case the path has length
$O(l)$ and maps under $\psi$ to a path of length bounded by a constant
times the distance between the two $w$ points. Boundary estimates follow
by continuity. Integrating the $o(1)$ shear along the path contradicts
equality of the sources. This proves the assertion. All exterior images
are positive by (16).

### Uniform control of all central images of one source

We now show that $V$ consists of negative images whose combined
flux at **any one regular source** is $o(1)$, uniformly in that source.
This part uses the image separation idea in [Zhang and Cui, §6](https://github.com/DelicateNorman/lens-brightening-area/blob/664c3287a329f00de233b25a2932702c42dbadaf/proof.md)
with a different kernel and geometry. We may discard a strip of
width $2/N$ in (15), so we need no estimates at individual poles.

On the upper half of $V$ group the images by layers
$j\le Nh\le j+1$, $j\ge1$ integral, truncating at $H_-$.
Write $b_j=B e^{-2\pi j}$. Then $b_j\ge B^\delta$ and
$$
 \lambda |S_N'(\psi(v))|\asymp_\delta b_j,\qquad
 \left|\mathcal F_N(\psi(v))
 -\left(\psi(v)-\frac{\lambda}{Z_N}\overline{S(\psi(v))}\right)\right|
     \le C_\delta b_j/N . \tag{18}
$$
Indeed $|Q_N'|\asymp N e^{-2\pi Nh}$ by the exponential formula.
The coefficient $p_0$ is bounded away from zero on this compact
inner range for large $N$. The other terms in the derivative in (13)
are bounded there, while $N e^{-2\pi Nh}\ge B^\delta/\lambda$.
The value estimate follows from (13). The derivative upper bound
still holds up to a constant on a $w$ disk of radius $\gamma/N$
about each point of the layer for a sufficiently small fixed
$\gamma>0$. Its inverse chart points move by $O(\gamma/N)$, stay
above $1/(2N)$ and remain in the inner range with $\delta/2$ margins.

Cauchy's derivative estimate on these disks shows that on a smaller
disk of radius $\gamma_\delta/N$ the change in $S_N'$ is at most
half its central modulus, by the two-sided bound in (18). On a
radius from the center $w_0$ to a distinct point $w$ in this disk,
integration gives
$$
 \lambda |S_N(w)-S_N(w_0)|
       \ge \tfrac12\lambda |S_N'(w_0)|\,|w-w_0|>|w-w_0|
$$
for large $N$. Thus two images for the same source in the layer are
separated by at least $\gamma_\delta/N$.

On the other hand, the comparison map in parentheses in (18) separates
points in this layer by at least half their $w$ distance. Indeed
$S\circ\psi$ has bounded derivative on the intervening upper
rectangle by (14), the chart is bi-Lipschitz and $\lambda\to0$.
Thus the preimages of any one source in the layer have diameter
$O_\delta(b_j/N)$ also in $v$. They lie in a rectangle of this
width and height $1/N$, with mutual distances at least
$c_\delta/N$. Packing disks shows there are $O_\delta(b_j)$ such
images. Each has flux $O_\delta(b_j^{-2})$. Summing over the layers
and both signs (using the lower-half version of (13)) costs
$O_\delta(B^{-\delta})$ by the geometric series.
This proves the uniform assertion.

### Combining the regions

For almost every source in $W$ the contribution from $U$ is at most
$1+o(1)$ by (16) and the presence of only one positive image overall.
The central region contributes $o(1)$. Thus at least $1/2$ of flux
must come from $T_0$ for large $N$. By the area formula,
$|W|\le 2|T_0|/\lambda$. For almost every regular source every positive image
in excess of two must be accounted for by $T_0$, since $V$ has none
and $U$ supplies at most two. Hence
$\int(p-2)_+\,dA\le |T_0|/\lambda$, as each positive image supplies
at least one unit of flux.

In (7) the exterior integral equals (17), the central integral is
$|V|/\lambda$, and the remainder is at most $|T_0|/\lambda$.
Equations (15)–(17) give an error bounded by
$C\delta K+o_\delta(K)$ in (12), with $C$ independent of $\delta$.
Taking the limit superior of the absolute error divided by $K$
and then letting $\delta\downarrow0$ proves (12). In particular
the same argument, using $|V|\le\lambda M\le|V|+|T_0|$, gives
$M=2HI/\lambda+o(H/\lambda)$ and $|W|=o(H/\lambda)$ in (11).

## 6. Optimization and comparison

Write $\ell_\Gamma=\int_0^1|\psi'|$ for arc length. We give details of
the capacity estimate used here (for background on the exterior map
see [Totik](https://www.math.bas.bg/mathmod/Proceedings_CTF/CTF-2019/files_CTF-2019/C-13-VT.pdf)).
The complement of $\Gamma$ on the sphere is simply connected.
Indeed arbitrarily small closed Jordan neighborhoods are given by
the chart images of thin closed rectangles about $[0,1]$.
Any two points off the arc, or any loop missing it, lie outside one
such neighborhood, whose exterior on the sphere is an open disk.
The Riemann mapping theorem gives a conformal bijection $P$ from
the unit disk onto this complement with $P(0)=\infty$ and
$P(\xi)=a_0/\xi+O(1)$, $a_0>0$. We claim
$$
 a_0\le\ell_\Gamma/4.
$$

For $n\ge2$ take the $n$th roots of unity $\omega_i$ and put
$m=n(n-1)/2$. For each pair the function
$\xi(P(\omega_i\xi)-P(\omega_j\xi))$ extends analytically and
is zero-free in the disk, with modulus $a_0|\omega_i-\omega_j|$
at zero. The sum of the logs of these moduli is harmonic. Thus
on every circle $|\xi|=r<1$ there is a point where
$$
 \prod_{i<j}|P(\omega_i\xi)-P(\omega_j\xi)|
 \ \ge\ (a_0/r)^m n^{n/2}.
$$
Here the root-of-unity product follows by multiplying the moduli
of the derivatives of $z^n-1$ at its zeros. As $r\uparrow1$ take
a subsequential limit for all $n$ points. They land on $\Gamma$
since the inverse map is continuous throughout the complement,
including at infinity. We obtain a product at least $a_0^m n^{n/2}$
on the arc.

Replacing arc points by their arc length coordinates in
$[0,\ell_\Gamma]$ can only increase distances. The resulting
Vandermonde determinant is at most
$n^{n/2}2^{n-1}(\ell_\Gamma/4)^m$. Indeed replace its successive
monomials of degrees $k\ge1$ by monic Chebyshev polynomials on
this interval. Their sup norms are $2(\ell_\Gamma/4)^k$ by rescaling
$T_k(\cos\theta)=\cos(k\theta)$, whose leading coefficient is
$2^{k-1}$ by the cosine recurrence. Apply the column norm bound
for determinants. Taking $m$th roots and letting $n\to\infty$
proves the claim.

The function $A(\xi)=S(P(\xi))$ extends at zero with
$A(\xi)=\xi/a_0+O(\xi^2)$ by total mass one. Conformal change of
variables and orthogonality of monomials on concentric disks give
$$
 \mathcal E=\int_{|\xi|<1}|A'|^2\,dA
 =\pi\sum_{n\ge1}n\,|[\xi^n] A|^2
 \ \ge\ \pi/a_0^2\ \ge\ 16\pi/\ell_\Gamma^2 .
$$
Cauchy–Schwarz gives $I\ge\ell_\Gamma^2$, so
$\mathcal E I\ge16\pi$. For (6) the arc has length two and $I=4$.
The Joukowski map $P(\xi)=(\xi+\xi^{-1})/2$ works because the two
inverse roots are reciprocals and only on the slit do they have
unit modulus. The transform $S(w)=2(w-\sqrt{w^2-1})$ from §4
gives $A(\xi)=2\xi$ and hence $\mathcal E=4\pi$.

Suppose $\Delta=O(\epsilon)$. By §3 we are in (11), and (12) and the
positive lower bounds on $\mathcal E,I$ imply $K=O(\epsilon)$.
If $B<N^{1/4}$ along a subsequence, then
$H/\lambda=(\log B)/(2\pi B)\gg\epsilon$ there, a contradiction
since $B\to\infty$ (the ratio to $\epsilon$ diverges).
Thus $H\ge(\log N)/(8\pi N)$ eventually, and
$H/\lambda=O(\epsilon)$ implies $\lambda\ge c\epsilon$ for some
$c>0$. Along any sequence with $\lambda\asymp\epsilon$ we have
$\log B\sim(\log N)/2$ and $H\sim\epsilon^2/(4\pi)$. Substitution
into (12) gives (4). Apply this reasoning along any subsequence
on which $\Delta/\epsilon$ is bounded and minimize the right side
of (4) over $c_N>0$ to obtain (5).

For (6) the two terms in (4) are each $2\sqrt2$. All point masses
are positive, including the two endmost ones. This gives the upper
bound of (1) on the original supremum problem. Its leading constant
is a factor $2/\pi$ of the fixed note's polygon constant.
The logarithm persists for the entire fixed-profile class (3).
Neither the class optimum nor (2) proves the same order for $D_N$.
