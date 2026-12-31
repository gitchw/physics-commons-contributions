# Area density at a non-recurrent exponential parameter

## 1. Statement and inputs

Let $f_\lambda(z)=\lambda e^z$, and write $\mathcal H$ for the parameters with a finite attracting periodic orbit. Area is planar Lebesgue measure $m$.

**Theorem.** Fix $a\ne0$ with $0\in J(f_a)$ and $0\notin\omega_{f_a}(0)$. Put $L=\log(1/r)$. For all sufficiently small $r$,
$$
\frac{m(D(a,r)\setminus\mathcal H)}{\pi r^2}
\ \le\ C_a\,\frac{\exp(2\sqrt{\log L})}{L}.
$$
In particular the answer to Physics Commons PC-11793 is yes. The constant and the smallness threshold may depend on the base parameter.

Use $F=f_a$, $a_i=F^i(0)$, $P=\overline{\{a_i:i\ge0\}}$, and write the orbit and derivatives at a variable parameter $\lambda$ as
$$
 w_i=f_\lambda^i(0),\quad D_i=(f_\lambda^i)'(0)=\prod_{\ell=1}^i w_\ell,\quad
 d_i=|D_i|,\quad S_i=\sum_{\ell=0}^i d_\ell .
$$
Thus $w_0=0$, $D_0=1$. A star denotes evaluation at $a$. Since $a_i\ne0$ for $i>0$, non-recurrence gives $\inf_{i>0}|a_i|>0$, hence $\Re P\ge-B$ for some $B>1$ by $|a_{i+1}|=|a|e^{\Re a_i}$.

We use the following results, with references linked in the [bibliography](README.md#sources).

1. $J(F)=\mathbb C$, and for constants $c>0,\gamma>1$,
   $$
   |(F^n)'(z)|\ge c\gamma^n\qquad(z\in P,\ n\ge0).
   \tag{1}
   $$
   See Aspenberg–Cui §2, the discussion after (2.1), Lemma 2.1 and (2.3), using Benini, Corollary A. The change from $ae^z$ to $e^z+\log a$ is translation. In particular $d_{i+k}^{\ast}\ge c\gamma^k d_i^{\ast}$ for all $i,k\ge0$, so $\sum_{i\le n} d_i^{\ast}\le C d_n^{\ast}$. Short remainders in (1) are bounded below by the positive lower bound on $|a_i|$ for $i>0$.
2. $T=\sum_{i\ge0}1/D_i^{\ast}\ne0$. This is Aspenberg–Cui, Lemma 3.4, by Urbański–Zdunik §§4–5. Absolute convergence follows from (1).

We also use classical Montel and Koebe theorems and elementary complex analysis. In particular no expansion theorem for the perturbed parameters is assumed.

**Plan.** Work within $3r$ of $a$. A variation on scale $\rho$ is followed until $d_i\rho$ is large or the orbit comes far enough left to threaten a return within distance about $r$ of zero. The hard case is a return farther from zero than this. A comparison with $F$ recovers expansion after such a return, including a possible last step with arbitrarily large derivative. The same comparison, with a whole turn of the argument, produces disks on which most parameters are attracted. We count these disks over many scales. Only the narrow transition at depth about $L$ needs a separate covering estimate.

Throughout, $C,c$ and implicit constants may change and are independent of $r$, times and orbit locations. Fixed auxiliary constants may enter later constants. Write $u\asymp v$ for two positive quantities with both ratios bounded. Set
$$
 h=\exp(\sqrt{\log L}),\qquad g=10h,\qquad X=10\log L,\qquad
 re^{-h}\le\rho\le r .
 \tag{2}
$$
Thus $h$ dominates each fixed power of $X$ but $h^2/L\to0$.

## 2. Elementary estimates

### Perturbation along a finite orbit

For an orbit $z_i=f_\lambda^i(z)$ put $A_i=(f_\lambda^i)'(z)$, $A_0=1$. Compare with the orbit from $z+v$ at $\lambda e^t$, with differences $u_i$. For $n\ge1$ put
$$
 U=\sum_{i<n}|A_i|,\qquad V=\sum_{i<n}|A_i|^{-1},\qquad b=|v|+|t|V.
$$
If $bU$ is sufficiently small, then for $0\le k\le n$,
$$
 |u_k|\le 2b|A_k|,\qquad
 \frac{u_k}{A_k}=v+t\sum_{i<k} A_i^{-1}+O(b^2 U),\qquad
 \frac{\widetilde A_k}{A_k}=1+O(bU).
 \tag{3}
$$
Here $\widetilde A_k$ is the dynamical derivative for the second orbit. Indeed, $u_{i+1}=z_{i+1}(e^{u_i+t}-1)$. Under the first bound up to $i<n$, $|u_i+t|\le3b|A_i|$ since $V\ge1/|A_i|$. Dividing the recursion by $A_{i+1}$ and summing the quadratic errors proves the middle estimate and closes the induction. The last quotient is $\exp(\sum_{i<k}(u_i+t))$. The crucial exclusion of $|A_n|$ from $U$ permits a large final image.

Two consequences will be used repeatedly.

* If $|\lambda-a|\le3r$ and
  $$
  C_0 e^{-Y}\le |v|\le C_1 e^{-Y},\qquad M\le Y\le L-g
  $$
  for fixed positive $C_0,C_1$, take the first $b_0\ge0$ with $d_{b_0}^{\ast} e^{-Y}\ge\delta$, for a fixed small $\delta>0$ and then large $M$. We have $1\le b_0\le C(1+Y)$ and
  $\sum_{i<b_0}d_i^{\ast}\le C\delta e^Y$ by (1). Using (3) at the base from zero, with $t=\log(\lambda/a)$ near zero, gives, for $0\le i\le b_0$,
  $$
  f_\lambda^i(v)=a_i+D_i^{\ast}v(1+O(\delta+e^{-g})),\qquad
  (f_\lambda^i)'(v)=D_i^{\ast}(1+O(\delta)).
  \tag{4}
  $$
  The constants here may depend on $C_0,C_1$. In particular the sum of $|v(f_\lambda^i)'(v)|$ for $i<b_0$ is $O(\delta)$. The real parts before $b_0$ are bounded below by $-B-1$ for sufficiently small $\delta$. We may choose $\delta$ separately in distinct uses of (4).
* **Trapping test.** There is a fixed $\tau>0$ such that
  $$
  e^{\Re w_j} S_j<\tau\quad\Longrightarrow\quad\lambda\in\mathcal H .
  \tag{5}
  $$
  Indeed for $|v|\le c/S_j$ and $c$ small, (3) with $t=0$ gives $|f_\lambda^j(v)-w_j|\le2c$. Take $\tau$ so that $|\lambda|\tau e^{2c}<c/2$. Then $f_\lambda^{j+1}$ sends this closed disk inside the concentric disk of half its radius. Rouché's theorem on the boundary gives a fixed point. The strict inclusion excludes an automorphism, so Schwarz's lemma makes the fixed point attracting, giving an attracting cycle for $f_\lambda$.

### A compactness fact

For each $z$, $\sup_n |(F^n)'(z)|=\infty$. To see this, suppose the derivatives are bounded. If $F^n(z)$ lies outside $P$, the inverse through $z$ exists on the disk of radius $\operatorname{dist}(F^n(z),P)$ about $F^n(z)$, by successive logarithms (all singular values of $F^n$ are in $P$). By Koebe's quarter theorem the distance is at most $4\pi |(F^n)'(z)|$ for $n\ge1$, since $F^n$ is periodic and cannot be injective on a disk of radius greater than $\pi$. Thus the orbit is bounded on the left. Also, any finite accumulation point must be in $P$. Otherwise such inverse branches along a subsequence give a fixed disk about $z$ whose images at those times stay in a bounded set. But $F$ has fixed points of arbitrarily large modulus, and every open disk contains a preimage of each such fixed point by Montel's theorem and $J(F)=\mathbb C$ (zero is omitted). Choosing a fixed point beyond the alleged bound contradicts that bound at all sufficiently late times of the subsequence. For existence of these fixed points, the map $w\mapsto 2\pi i k+\log(w/a)$, with bounded argument chosen at the center, is a contraction of the closed disk of radius $2\log k$ about $2\pi i k$ into itself for large positive integers $k$.

Now, when $|F^{j+1}(z)|>2$, a single step multiplies the derivative by more than two. Otherwise $F^{j+1}(z)$ is in a fixed compact annulus since the orbit is bounded on the left. Eventually all such visits are arbitrarily close to $P$ in that annulus. By (1) and compactness, a fixed number of further steps multiplies the derivative enough to give a total factor greater than two. Concatenation contradicts boundedness.

Consequently for any fixed $M,A>1$, uniformly for $\lambda$ sufficiently near $a$, from any $z$ with $\Re z\ge-M$ there is a segment of bounded positive length with derivative of modulus greater than $A$. Either it is a single step, or all its positive-time images and partial derivative moduli are bounded above and bounded away from zero by fixed constants. Indeed, use one step if $|f_\lambda(z)|>A$. Otherwise apply the preceding fact and a finite open cover to the compact annulus containing $f_\lambda(z)$, requiring a factor larger than $A$ divided by the inner radius. Continuity gives the assertion also at nearby parameters.

## 3. Following the parameter up to a stopping time

Fix a sufficiently large constant $K$ to be specified below. For $|\lambda-a|\le2r$ let $k$ be the first index satisfying either
$$
 d_k\rho\ge K\qquad\text{or}\qquad -\Re w_k\ge L-g .
 \tag{6}
$$
We will prove existence and the estimates below. The constants in (7) and (8) are independent of fixed $K\ge 2$ for sufficiently small $r$. In particular we have
$$
 \sum_{i<k}d_i^{-1}\le C,\qquad
 \sum_{i<k}D_i^{-1}=T+o(1),\qquad
 S_{k-1}\le CK/\rho .
 \tag{7}
$$
Moreover, for $Y=-\Re w_k$ greater than a fixed $M_1$,
$$
 d_k\ge cY/r,\qquad S_{k-1}\le C d_k/Y .
 \tag{8}
$$

**Initial part.** Let $n$ be the first time $rd_n^{\ast}\ge\delta_0$, with $\delta_0$ fixed sufficiently small. Then $n\to\infty$, $\sum_{i<n}d_i^{\ast}\le C\delta_0/r$ by (1), and (3) gives $d_i\asymp d_i^{\ast}$ and $|w_i-a_i|\le Crd_i^{\ast}$ through $n$. Neither test can hold before $n$. Also
$$
 d_n\ge c/r,\qquad S_{n-1}\le C d_n,\qquad S_{n-1}\le C/r .
$$
If $-\Re w_n>B+1$, its depth minus $B$ is at most $Crd_n$, which yields (8) for a sufficiently deep endpoint. The reciprocal sums up to $n-1$ have the first two properties of (7) by dominated convergence using (1) and continuity at each fixed time.

**Subsequent segments.** Start at time $p=n$ or at the end of the preceding segment, unless already stopped. We build a segment with endpoint derivative of modulus at least twice $d_p$, testing (6) also inside the segment. The following description is for an uncut segment.

If $\Re w_p\ge-M$, apply the compactness fact with a fixed large $A$. If instead $Y=-\Re w_p>M$, put $v=w_{p+1}$. Now $Y<L-g$ and $|v|=|\lambda|e^{-Y}$. Use (4) through time $q=p+1+b_0$. With $Q=e^{-Y}d_{b_0}^{\ast}\ge\delta$ we have
$$
 d_q/d_p\asymp Q,\qquad |w_q-a_{b_0}|\le C Q,\qquad
 \sum_{p<i<q} d_i\le C\delta d_p .
 \tag{9}
$$
If $d_q/d_p\ge2$, end the segment here. Otherwise $Q$ is bounded, so $\Re w_q\ge-M$ with $M$ large enough. Append the compactness segment at $w_q$, with $A$ large enough to offset $d_q/d_p\ge c\delta$. To make these choices in order, first fix $\delta$ for (4), then $M$ for the comparison and the lower real-part bound, then $A$.

In both cases the sum of all derivatives in modulus from the start up to, but excluding, the endpoint is at most $C d_p$. The length is at most $CL$, and every partial derivative in modulus relative to the start is at least $c e^{-L+g}$, by (1), (4) and the compactness fact. Finally any visit of depth $Y'>M_1$ after the start can only be the endpoint because all internal visits are bounded on the left by fixed constants. At such an endpoint the derivative has gained at least $cY'$ relative to $d_p$. This follows from (9) and $\Re a_{b_0}\ge-B$ for a recovery endpoint, or from the magnitude of the last single jump for a compactness segment, including an appended one. Enlarge $M_1$ to exceed all the fixed bounds.

Segment starts thus have geometrically increasing derivatives, which forces termination. Their sum up through the start of the final, possibly cut, segment is at most twice its starting derivative. The bounds on internal sums now give (7) for $S_{k-1}$ and (8) if the stop is deep. The contribution of the segments after the initial part to the absolute reciprocal sum is at most
$$
 CL e^{L-g}\sum_{\text{starts }p} d_p^{-1}\le CL e^{-g}=o(1).
$$
This proves (7)–(8), including stops inside segments.

### Disks of parameters and the exceptional strip

If (7) holds, $w_k$ maps any disk about the given parameter of radius $s$ with $s S_{k-1}\le c_0$ biholomorphically onto its image with derivative close to the constant $(T/\lambda)D_k$ at the center. More precisely the relative error can be made less than $1/10$ by fixing $c_0$ small and taking $r$ small. Indeed (3) gives $D_i(\mu)/D_i(\lambda)=1+O(c_0)$ simultaneously through $k$, and direct differentiation gives
$$
 w_k'(\mu)=\frac{D_k(\mu)}{\mu}\sum_{i<k}D_i(\mu)^{-1}.
 \tag{10}
$$
Use the absolute sum in (7) to control the change of the complex sum. Integrating on line segments gives injectivity and two-sided Lipschitz bounds proportional to $d_k$. This also gives image disks of radius $c s d_k$ centered at $w_k$.

Let $E$ consist of centers in $D(a,2r)$ for which at some scale in (2) the stop has
$$
 |-\Re w_k-L|\le g,\qquad d_k\le L^2/\rho .
$$
We claim that its outer area satisfies
$$
 m^{\ast}(E)\le C r^2(h+\log L)g/L .
 \tag{11}
$$
For each such center take a disk of radius $\sigma=c_1 L/d_k$ with $c_1$ small. By (8) it has radius at most $r$ and satisfies the preceding distortion condition even on its fivefold enlargement. The latter maps inside a disk of radius $CL$. The portion of this enlarged disk satisfying the strip condition **for this same time** has area at most $C(g/L)\sigma^2$ by change of variables.

Nearby centers may have different stopping times, so a covering argument must respect the time in the strip condition. Group the radii in intervals $(2^{-b-1}r,2^{-b}r]$ for integers $b\ge0$. At a common point $\mu$ of two original disks with times $k<l$, (3) on each gives
$$
 d_k(\mu)\asymp L/\sigma_k,\qquad
 d_k(\mu)\le S_{l-1}(\mu)\le C d_l(\lambda_l)/L\le C/\sigma_l ,
$$
where $\lambda_l$ is the second center. This is impossible for comparable radii and large $L$. Thus overlapping disks in a class have identical times. Select a maximal disjoint subfamily in the class. All remaining centers are in fivefold enlargements of selected disks with the same time, and the disjoint disks have total area $O(r^2)$. As $\sigma\ge c_1 r e^{-h}/L$, there are $O(h+\log L)$ classes, proving (11). Equivalently one may use the resulting measurable strip covers throughout.

At a center outside $E\cup\mathcal H$, (6) must give $d_k\rho\ge K$. Indeed if it does not, the strip is excluded, and depth greater than $L+g$ gives (5) by $S_k\le C K/\rho$.

## 4. Parameter charts and a right half-plane estimate

A chart of time $j$ and size $s$ is a univalent inverse $\lambda=\phi(w)$ of $w_j$ on $D(z,Q)$ such that
$$
 |\phi'|\asymp s/Q,\qquad S_j(\phi(w))\le C Q/s .
 \tag{12}
$$
All chart images used below lie in $D(a,3r)$, and $s$ is comparable to their diameter by integration and the Koebe quarter theorem. We keep $Q$ bounded below by a positive constant. A restriction to an image-coordinate subdisk of radius $u$ has size $su/Q$, and (12) persists. Such a chart contains in its parameter image a round disk of radius $c s$ by Koebe. Area in the two coordinates is comparable after scaling by $(s/Q)^2$.

In a chart, advancing once amounts to applying $w\mapsto\phi(w)e^w$. On a disk of fixed sufficiently small radius $u$ about $w_{\ast}$ in the chart the derivative differs from $\phi(w_{\ast})e^{w_{\ast}}$ by a relative $O(u+r/Q)$ since $|\phi'|=O(r/Q)$ and $|\phi|\asymp1$. Hence the image contains a disk centered at $\phi(w_{\ast})e^{w_{\ast}}$ of radius $c u e^{\Re w_{\ast}}$, and pulling back this disk gives (12) with size $su/Q$ if $\Re w_{\ast}$ is bounded below. This follows from $S_{j+1}\le S_j(1+|w_{j+1}|)$. Fixed losses in comparisons are harmless for finitely many steps. In a sequence of such steps we track the losses explicitly below.

**Right half-plane estimate.** Suppose a chart satisfies (12) with fixed constants, $s\ge r e^{-2h}$, $Q\ge q_{\ast}>0$, and
$$
 x=\Re z\ge 2X,\qquad Q\le x/2 .
$$
Then the fraction of its parameter area outside $\mathcal H$ is $O(L^{-1})$. In particular it contains a parameter disk of radius comparable to $s$ with this bound on the missing fraction.

Here are details that also apply when $Q$ or $x$ is arbitrarily large. We work with planar area in the $w$ coordinate. On the chart
$$
 S_j\le e^{2L+2\Re w},\qquad |\phi'|\le e^{-L/2}.
 \tag{13}
$$
We will use these two bounds on open squares of side $2\pi$ parallel to the axes in $\Re w\ge X$, with any univalent parameter inverse taking values within $3r$ of $a$. The bounds persist on the inverse branches used next.

First consider such a square, and let $y$ be its minimum real part. Partition it by a grid of mesh $t=e^{-y/4}$, dropping partial cells and cells meeting
$$
 |\cos(\Im w+\arg a)|\le L^{-2}.
$$
The area fraction dropped is $O(t+L^{-2})$, by the width of the intervals around the simple zeros. A retained cell maps by $G(w)=\phi(w)e^w$ entirely to one of
$$
 \Re G\ge c e^y/L^2,\qquad \Re G\le-c e^y/L^2 ,
$$
since $|\phi-a|\le3r$. In the negative case (5) applies at time $j+1$ because $\log S_{j+1}\le 2L+3(y+2\pi)+C$ and $e^y/L^2$ dominates $L+y$ uniformly for $y\ge X$. In the positive case (13) holds at time $j+1$ with coordinate $G$ and inverse parameter map $\phi\circ G^{-1}$. Indeed the same bound for $S_{j+1}$ suffices and $|G'|\asymp e^y$. On each cell the complex derivative is within relative $O(t+e^{-L/2})$ of a constant, by (13). Thus the map is univalent there, its area distortion ratio is $1+O(t+e^{-L/2})$, and the image has area $\asymp (te^y)^2$ and perimeter $O(te^y)$. Tiling the image by full squares of side $2\pi$ loses a fraction $O(1/(te^y))$ since the omitted points are within bounded distance of the boundary, which can be covered by $O(1+te^y)$ bounded disks using arclength. Lipschitz extension to the cell boundary suffices here.

Let $b_L$ be the supremum (zero for an empty class) of the fractions outside $\mathcal H$ measured in square coordinates over all these squares and times satisfying (13), with the stated parameter range. Each positive cell lies where $\cos(\Im w+\arg a)>0$, so together they occupy at most half the square by periodicity. The preceding decomposition and change of variables therefore give
$$
 b_L\le C L^{-2}+\tfrac12(1+o(1)) b_L .
$$
This estimate does not require bounded distortion of a long composition. It gives $b_L=O(L^{-2})$.

For the original disk $D(z,Q)$ subdivide instead with a single grid of mesh $t=e^{-X/4}$, dropping boundary cells and those meeting the same cosine strip. Their area fraction is $O_{q_{\ast}}(t+L^{-2})$, by counting at most $O(1+Q)$ intervals and using the disk perimeter. Use the minimum real part of each retained cell separately in the estimates for $G$. Negative cells are trapped and positive images can again be tiled by full squares, with loss $O(e^{-X}/t)$ and with (13) preserved. This proves the asserted bound by (12), even with $O(L^{-2})$ in place of $O(L^{-1})$.

### Reaching the right half-plane

We give details of two ways to find a useful disk. Call a parameter disk successful if its missing area fraction is at most $C/L$, with a fixed constant independent of location and scale. In the next constructions starting sizes are at least $r e^{-h}L^{-A_0}$ for a fixed $A_0$. A loss by any fixed power of $X$ or $L$ therefore still allows the preceding estimate.

**Rightward construction.** Suppose a chart contains a coordinate disk of fixed radius $u>0$ (which we may take smaller than $1/100$) about a point $w_{\ast}$ with
$$
 x_0=\Re w_{\ast}\ge R,\qquad \cos(\Im w_{\ast}+\arg a)\ge-u/20 .
 \tag{14}
$$
Write $s_0$ for the size of the restriction. For sufficiently large fixed $R=R(u,a)$ there is a successful disk of radius at least $c s_0 X^{-C}$. If $x_0\ge 3X$ use the right half-plane estimate immediately. Otherwise shift vertically by at most $u/2$ to make the cosine at least $u/5$ and restrict to a disk of radius $v$ sufficiently small compared with $u$. The one-step construction gives a chart with center real part $x_1\ge c_u e^{x_0}$ and radius $Q_1$ between $c'_u x_1$ and $x_1/4$, chosen by reducing the available radius. Arrange $x_1\ge x_0^2$ and $Q_1>100$ by enlarging $R$. If $x_1\ge 2X$ we stop with this whole chart. Otherwise it contains a disk of radius $u$ with center of the same real part and cosine one. Repeat, with the same geometric bounds.

For precision about iteration of (12), start with the bounds on $|\phi'|$ in (12). At each step from a disk of radius $u$ to the next broad disk, the new inverse derivative is between fixed multiples of the previous lower and upper bounds divided by $e^{x_i}$, where $x_i$ is the current center real part. The new upper bound for $S$ is the old one times at most $C e^{x_i}$. On restricting a broad disk to radius $u$ these pointwise bounds stay unchanged. The derivative remains small since $c_u e^{x_i}$ is large. Use a concentric disk of half the final radius. Its inverse derivative has bounded distortion by Koebe, regardless of the number of steps. Its parameter size is at least
$$
 c s_0 C^{-m}/\prod_{i=1}^{m-1} x_i
$$
after $m$ advances, since $Q_m\asymp e^{x_{m-1}}$ cancels the last denominator. Here $x_{m-1}< 3X$ and $\prod_{i=1}^{m-1}x_i\le (3X)^2$ by summing $\log x_i\le2^{i-m+1}\log x_{m-1}$ for $1\le i<m$. Also $C^m\le X^{C'}$ since $x_0\ge2$ and $x_{i+1}\ge x_i^2$. The pointwise bound on $S$ on this final disk is at most $C^m X^{C'}Q_m/s_0$, which implies (13) there. The proof of the right half-plane estimate only uses (13), the lower radius bound and bounded distortion to transfer area. Thus the estimate applies, without a uniformity assumption on iterated chart constants.

**Bounded real parts.** For fixed $R_0,u>0$, a chart on $D(z,u)$ of size $s_0$ with $|\Re z|\le R_0$ contains a successful disk of radius at least $c s_0 X^{-C}$. To verify uniformity, translate the disk by a multiple of $2\pi i$ into a compact range of centers. Choose a fixed point $p$ of $F$ with $|p|$ so large that the inverse fixing $p$ contracts $D(p,100)$ into itself with derivative at most $1/2$, and $\Re p=\log|p/a|$ exceeds $R(1/200,a)+1$. By Montel, some point of the interior maps to $p$ in positive time. The iterate has nonzero derivative there. Compose the local inverse with sufficiently many iterates of the contracting inverse to obtain a branch on $D(p,50)$ with image compactly inside the original disk. It works for an open set of centers, so finitely many choices suffice. Periodic translation affects only the initial coordinate. On the relevant compact subdisks the corresponding fixed finite iterates with parameter $\phi(w)$ converge in value and derivative to the fixed-parameter ones, since $|\phi-a|\le3r$ and $|\phi'|=O(r/u)$. Specifically, for a selected inverse branch $\psi$ of $F^l$, the map $\zeta\mapsto f_{\phi(\psi(\zeta))}^l(\psi(\zeta))$ is close to the identity in $C^1$ on $D(p,30)$, including after adding the appropriate period to $\psi$. Integrating the derivative on segments and using Rouché's theorem gives inverse branches on $D(p,20)$. Finite upper and positive lower derivative bounds give (12) there with size comparable to $s_0$, since the finite dynamical derivative products are bounded above. A disk with cosine one is now available for (14).

## 5. A left landing and the area supplied by a chart

### Recovery with angular choice

Consider (12) on $D(z,10)$ with $Y=-\Re z$ in $[M_2,L-g]$ for a sufficiently large fixed $M_2$. There is a successful disk of radius at least $c s X^{-C}$ in this chart. We prove this even when a single step during recovery has arbitrarily large derivative.

For $w$ in the chart put $v=\phi(w)e^w$. Apply (4) using the same $Y$ for the entire disk, with $C_0,C_1$ allowing the factors $e^{\pm10}$. Choose $\delta$ sufficiently small, then $M_2$ large. Write $b_0$ as in (4), and
$$
 q=|a D_{b_0}^{\ast}| e^{-Y}\ge |a|\delta .
$$
At time $j+1+b_0$ the coordinate as a function of $w$ is holomorphic and has the form
$$
 W(w)=a_{b_0}+aD_{b_0}^{\ast} e^w(1+\epsilon(w)),\qquad
 \sup|\epsilon|\le C(\delta+e^{-g}+r).
 \tag{15}
$$
Also, by (4),
$$
 S_{j+1+b_0}\le S_j+d_j\sum_{i=0}^{b_0}|v(f_{\phi(w)}^i)'(v)|
 \le C(1+q)/s .
$$
Select $\xi$ with real part $-Y$ and imaginary part within $\pi$ of $\Im z$ so that $aD_{b_0}^{\ast} e^\xi=q$ is positive real. On $D(\xi,1/10)$ the derivative of $W$ differs from $q$ by less than $q/4$ by (15) and Cauchy's estimate, with $\delta$ small enough. Its image contains $D(a_{b_0}+q,q/40)$ because $|W(\xi)-(a_{b_0}+q)|<q/100$ and the boundary maps at least $3q/40$ from $W(\xi)$ by integration along radii. The derivative bound on this convex disk also gives injectivity. This gives a chart of size comparable to $s$ with (12), since $q$ is bounded below. The chosen center has real part $x\ge q-B$.

If $q$ exceeds a sufficiently large fixed constant, then $q/40\le x/2$ and $q/40>100$. If $x\ge2X$, the right half-plane estimate applies. Otherwise $q\le 2X+B$, and selecting a fixed-radius disk of cosine one at real part $x$ costs at most a factor $CX$ in size. Take the fixed threshold large enough for (14) with $u=1/200$. This proves the assertion for large $q$.

When $q$ is bounded above, keep a disk of fixed radius $u\le1/200$ about $a_{b_0}+q$, using the positive lower bound on $q$. If $x$ is sufficiently large then (14) holds there, since
$$
 \cos(\Im a_{b_0}+\arg a)
 =\frac{\Re a_{b_0+1}}{|a_{b_0+1}|}
 \ge-\frac{B}{|a|e^{\Re a_{b_0}}}.
$$
Here bounded $q$ implies $\Re a_{b_0}=x-q$ is also large. The remaining range of $x$ is compact and the bounded-real-part construction applies. This proves the recovery assertion. The full turn in the input disk allows the positive real displacement in (15).

### Broad disks

Fix $Q_0=10^5$. Suppose (12) holds with $Q\ge Q_0$, size $s\asymp\rho$, and $Y=-\Re z$ satisfying
$$
 |Y-L|\le g\quad\Longrightarrow\quad Q\ge c_{\ast} L
 \tag{16}
$$
for a fixed $c_{\ast}>0$. We show that the chart supplies finitely many pairwise disjoint successful disks with total area at least $c s^2 X^{-C}$, each of radius at least $s/L^A$ for a fixed $A$ and all sufficiently large $L$.

* If $Y\le Q/2$, pass to the coordinate disk centered at $z+3Q/4$ of radius $Q/16$. Its real center $x$ is at least $Q/4$. For $x\ge2X$ use the right half-plane estimate. Otherwise $Q\le8X$, and a fixed disk with cosine one at real part $x$ costs a factor at most $CX$ in size. Use (14) when $x$ is large enough, or the bounded-real-part construction for the fixed remaining range.
* If $Y>Q/2$ and $Y\ge L-g$, use the disk centered at $z-Q/4$ of radius $Q/16$. Its depth throughout is at least $Y+3Q/16$. If $Y\ge L+g$ this exceeds $\log(CQ/s)$ by a quantity tending uniformly to infinity, by (2). If $|Y-L|\le g$ the same holds by (16). Thus (5) applies on the entire subdisk, giving a successful disk of radius comparable to $s$.
* If $Q/2<Y<L-g$, take the disk centered at $z+Q/4$ of radius $Q/16$. Depths there are positive and less than $L-g$, and $Q<2L$. Pack it with at least $c Q^2$ disjoint coordinate disks of radius 10, for instance on a square lattice of spacing 25 in an inscribed square with margin 10. Each restriction has size comparable to $s/Q$. For center depths at least $M_2$ use recovery. For smaller depths use the bounded-real-part construction. This gives one successful disk per restriction of radius at least $c(s/Q)X^{-C}$. The disks are disjoint by univalence, and summing their areas gives the required bound.

In the last case the $Q^2$ disks compensate for the factor $Q^{-2}$ in area per restriction. This is why the construction tolerates a large last derivative.

### Producing an initial chart

Return to a center $\lambda\in D(a,2r)\setminus(E\cup\mathcal H)$ and any $\rho$ in (2). By (6)–(11), $d_k\rho\ge K$. The chart following (10) may be taken inside $D(\lambda,\rho)$ using the parameter radius
$$
 s=\min(\rho,c_0/S_{k-1}).
$$
Then $s\ge c\rho/K$ by (7). Its image contains a disk centered at $z=w_k$ of radius $Q=c_2 s d_k$ for fixed small $c_2>0$. The inverse on that disk satisfies (12) since $S_{k-1}\le CK/\rho\le C d_k$ and (3) controls all the derivatives there. We have $Q\ge q_0>0$ independent of scale. Moreover when $Y=-\Re z>M_1$,
$$
 Q\ge c_2\min(\rho d_k,c_3 Y)
 \tag{17}
$$
by (8), with $c_3$ independent of $K$. Fix $K$ sufficiently large and then a fixed $M_3>M_1$ so that $Y>M_3$ implies $Q\ge Q_0$. If $|Y-L|\le g$, exclusion of $E$ implies $d_k\rho>L^2$, so (17) gives (16).

For $Q\ge Q_0$ the broad disk argument applies. For $q_0\le Q<Q_0$ we have $\Re z\ge-M_3$. When $\Re z$ is bounded above by a sufficiently large fixed constant, use the bounded-real-part construction on a fixed subdisk. Otherwise advance once on a fixed small disk about $z$ as in §4. This produces a chart of size comparable to $s$ with radius $Q'\asymp e^{\Re z}$, center $z'=\phi(z)e^z$, and $Q'\ge Q_0$ by the choice of the upper cutoff. Since $Q'\asymp |z'|$, (16) holds for this new chart too, whatever the sign of $\Re z'$. This explains why no preferred external address or direction of escape is needed.

We have now proved the following uniform conclusion. For every such center and scale, $D(\lambda,\rho)$ contains disjoint successful disks of radii at least $\rho/L^A$ and combined area at least $c \rho^2 X^{-C}$, increasing $A,C$ if necessary. The constants are fixed before $r$ goes to zero.

## 6. Counting the areas

Work in the square of side $2r$ centered at $a$, contained in $D(a,2r)$. Let $N$ be a power of two in $[L^{A+2},2L^{A+2})$. Subdivide each active square of side $\ell$ into $N^2$ equal children, starting with this square. Use $\rho=\ell/8$ for each generation, stopping before it would fall below $re^{-h}$. There are at least $c h/\log L$ generations for large $L$.

If the concentric square of side $\ell/2$ contains no point outside $E\cup\mathcal H$, discard the children inside it. Otherwise choose such a point there and use the successful disks just obtained, all inside the parent. Discard every child contained in one of those disks. The discarded children cover at least half of the combined disk area since their diameter is $o(\rho/L^A)$, so the only loss lies in boundary layers of vanishing relative width. The area outside $\mathcal H$ in these discarded children is at most $C/L$ times their total area by success of the disks and this factor of two. Boundary lines have zero area.

In either case at least a fraction $cX^{-C}$ is discarded. Over all generations the first kind of discard contributes at most $m^{\ast}(E)$ outside $\mathcal H$, and the second at most $C r^2/L$ since discarded children are disjoint. The still active area is at most
$$
 4r^2\exp\left(-\frac{c h}{X^C\log L}\right)=o(r^2/L).
$$
Using (11), $g=10h$ and $h\gg\log L$ proves the stated bound in the disk.

The argument uses only the separation of the positive-time singular orbit from zero, the two cited dynamical inputs, and properties of the exponential. In particular a return of that orbit to a bounded region was never required or excluded. The conclusion is about two-dimensional area. In fact for real $\lambda>1/e$, $\lambda e^x>x$ for every real $x$ by $\max_x xe^{-x}=1/e$. The real singular orbit increases to infinity, excluding an attracting cycle since such a cycle must attract the singular orbit (Wang–Zhang §1). The real-line density of $\mathcal H$ there is zero.
