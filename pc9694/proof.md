# How long can a thin billiard collar pass the second variation test?

## 1. Statement

Let $\gamma$ be the centrally symmetric simple closed $C^2$ plane curve of strictly positive curvature in [Physics Commons PC-9694](https://openrsi.foundation/openrsi-physics/commons/p/PC-009694/). Write $L$ for its perimeter and $K$ for its maximum curvature. Take counterclockwise arclength on the universal cover with the center as origin, so $\gamma(x+S)=-\gamma(x)$ for $S=L/2$. The half-turn preserves orientation and arclength and has order two without fixed points on the curve. Set $N=2^n$, $n\ge3$. Assume the specified rotational invariant circle $\alpha_n$ of rotation $1/N$, all of whose points are periodic of period $N$. Write $U$ for the open annulus from positive grazing to $\alpha_n$.

Use the following finite part $V_H$ of the variational hypothesis in variant (c). Along every orbit in $U$, the Hessian of length on interior vertices of each segment of at most $H$ edges is nonpositive with the two endpoints fixed. Integer $H$ counts flights. Neither a foliation nor information across $\alpha_n$ is part of $V_H$.

For each reduced $0<p/q<1/N$ define

$$
 P_{p,q}(x)=\max\left\{\sum_{i=0}^{q-1}\ell(x_i,x_{i+1})
 \ \middle|\ x_0=x,\ x_q=x+pL,\ 0\le x_{i+1}-x_i\le L\right\},
 \qquad \ell(x,y)=|\gamma(y)-\gamma(x)|.
$$

Let $D_{p,q}=\max P_{p,q}-\min P_{p,q}$. This is the oscillation of the longest pinned polygon, with no normalization by the number of sides. Use

$$
 S=L/2,\qquad g=\gcd(2,q),\qquad r=q/g,\qquad a=2p/g,\qquad
 M(t)=\max_{1\le m\le\lfloor t/2\rfloor}m(t-2m+1)
      =\left\lfloor (t+1)^2/8\right\rfloor \quad(t\ge2).
$$

Here $m,t$ are integers. In particular $M(t)\ge t^2/8$, by rounding $(t+1)/4$ to a nearest admissible integer, or by the four residues modulo four.

**Theorem 1 (finite returns).** For any $t\ge2$, if

$$
 D_{p,q}>\frac{g K L^2}{32 r^2 M(t)}, \tag{1}
$$

there are two genuine billiard segments in $U$ with $tr$ edges, the same starting pin $x$ and the same lifted endpoint $x+taS$, but different lengths. One follows a periodic orbit of type $(p,q)$, meaning $q$ steps with $p$ full turns. There is also a possibly different segment in $U$ of $tr+1$ edges with a strictly positive direction of second variation. Consequently, under $V_H$, simultaneously for all the indicated rationals with $2r+1\le H$, taking $t=\lfloor(H-1)/r\rfloor$ gives

$$
 D_{p,q}\le\frac{g K L^2}{32 r^2 M(t)}
 \le\frac{g K L^2}{4(H-r)^2}\le\frac{g K L^2}{H^2}. \tag{2}
$$

In particular the estimate is uniform in the eligible denominators. For even $q$ one may use odd $t$ to test paths to the antipodal pin. For odd $q$ the two pins coincide on the original table. The lift, including the winding, matters.

**Theorem 2 (exact test).** The following conditions on the same annulus are equivalent.

1. $U$ is foliated by individually invariant continuous essential circles.
2. $V_H$ holds for every $H$.
3. For every reduced $0<p/q<1/N$ there are arbitrarily large integers $t$ for which, at every pin $x$, all $tr$-edge billiard segments in $U$ from $x$ to $x+taS$ have the same length.
4. All $D_{p,q}$ in this interval vanish.

One may restrict the tests in item 3 to odd $t$. In fact one suitably chosen pin per rational suffices, as specified in Section 4. The usual local maximum condition on all finite pieces is equivalent as well. The conclusions include the entire rational leaves with the specified periods.

**Theorem 3 (geometry and sharpness).** Suppose also that rotation by $2\pi/k$ preserves the table, with even $k>N$. Let $R_+,R_-$ be its largest and smallest radius about the center. Under $V_H$, for $H\ge k+1$ and $t=\lfloor 2(H-1)/k\rfloor$,

$$
 R_+-R_-\le \frac{K L^2}{8 k^3\sin(\pi/k) M(t)}
 \le\frac{K L^2}{k\sin(\pi/k)H^2}. \tag{3}
$$

Violation of the first bound gives two unequal length paths starting at a point of minimum radius, and a positive second variation as above. For each fixed $N$, the exponent two in (2) and (3) is optimal over these tables, even with analytic boundary, the exact prescribed $\alpha_n$, and uniformly bounded $K,L$. The example has $k=3N/2$ and uses $p/q=1/k$.

In (2) and (3) sharpness refers to the exponent only. The infinite-time circle conclusion in the higher symmetry class is known. The new quantitative issue is how long a noncircular table can pass the variational test, including when only central symmetry is given and the defect is measured by $D_{p,q}$. These results do not independently prove ellipse rigidity for general centrally symmetric tables.

## 2. Billiard facts and the exact interval

We use the classical Birkhoff graph theorem for invariant essential circles, as in [Bialy and Tsodikovich, Section 2](https://arxiv.org/pdf/2106.06956). Here the billiard map is an area-preserving $C^1$ twist diffeomorphism of the open cylinder in coordinates $(x,u)$ with $u=-\cos\varphi$. It extends continuously to the grazing ends. The finite invariant area gives the intersection property. With $0<y-x<L$, the endpoint derivatives are

$$
 \ell_1=-\cos\varphi=u,\qquad \ell_2=\cos\varphi'=-u',
 \qquad \ell_{12}=\frac{\sin\varphi\sin\varphi'}{\ell}>0,\qquad
 \ell_{11}=\frac{\sin^2\varphi}{\ell}-\kappa(x)\sin\varphi ,
 \tag{4}
$$

with the corresponding formula for $\ell_{22}$. Here $\varphi'$ is the reflected outgoing angle at $y$. These follow by differentiating the Euclidean norm along unit tangents. Thus $\ell$ generates the map and gives the twist. Use always the lift with one step in $(0,L)$.

We will need the uniform bound

$$
 0<\ell_{12}\le B,\qquad B=K/2. \tag{5}
$$

At either endpoint the inner tangent disk of radius $1/K$ lies in the table. Indeed, relative to its center, the support function minus $1/K$ has zero initial value and derivative at the contact normal, and its second derivative plus itself is $\rho-1/K\ge0$ in normal angle, where $\rho$ is the radius of curvature. Integration against the sine kernel up to angle $\pi$ in either direction gives nonnegativity. Thus $\ell\ge 2\sin\varphi/K$ and likewise at the other endpoint. This proves (5). At $y=x$ the derivatives from the positive side extend continuously, with first derivatives $(-1,1)$ and second derivatives zero by (4) and the disk bound. The signed extension across zero separation is $C^2$.

Let $f$ be the increasing impact lift on $\alpha_n$. Then $f^N(x)=x+L$. A segment strictly above the graph has each next coordinate greater than $f$ of the current one, and a segment below has the opposite inequality. This follows from twist and preservation of the sides. The translate by $S$ of $\alpha_n$ is the same graph, since any other point with $N$-step advance $L$ is excluded by this comparison. Hence $f(x+S)=f(x)+S$. For $j=tr$ we have

$$
 x<x+taS<f^j(x).
$$

Indeed a violation of the upper inequality iterated $N$ times would give $jL\le NtaS$, contrary to $p/q<1/N$. Every genuine segment with these lifted endpoints therefore lies in $U$. This applies to all positive $t$, in particular to full periods. No extension of the foliation to $1/4$ is implicit.

A longest path with fixed endpoints and total advance strictly between $0$ and $jL$ exists by compactness. Its increments are interior. A path with only extreme increments has zero length and can be improved. At an adjacent pair with one extreme increment and one interior increment, moving the common vertex slightly to make both increments interior strictly increases length by strict triangle inequality. Thus the interior vertices satisfy reflection. These maxima depend continuously in value on the pin when the total advance is fixed, since the compact set of admissible increments is fixed.

If two distinct genuine paths in $U$ connect the same lifted pins in $j$ steps, vary the initial $u$ between theirs. Rolle's theorem gives an intermediate orbit on which the derivative of $x_j$ vanishes. The variations $\xi_i=\partial_u x_i$ have $\xi_0=\xi_j=0$, $\xi_1=1/\ell_{12}>0$ and solve the linearized reflection equations. Thus they give a nonzero null vector of the fixed-end Hessian. Also $\xi_{j-1}\ne0$ by the recurrence with positive off-diagonals. Extend by one edge and set the new interior variation at $j$ equal to $v$. The quadratic form on this vector is $2\ell_{12}(x_{j-1},x_j)\xi_{j-1}v+O(v^2)$, positive for a suitable small signed $v$. This proves the assertion about one extra edge.

## 3. An ordered family of competitors

Write $\mathcal L$ for the sum of chords on a block of $r$ edges, on configurations extended by $z_{i+r}=z_i+aS$. Simultaneous translation by $S$ preserves every chord. We construct two ordered maximizers $b^-,b^+$ with

$$
 \sum_{i=0}^{r-1}(b_i^+-b_i^-)=S,
 \qquad b_i^+\le b_{i+1}^-<b_{i+1}^+\le b_i^-+S. \tag{6}
$$

Start with full $q$-edge cyclic maximizers of type $(p,q)$, where the pin varies. They exist and are interior by Section 2. They are stationary also at the pin. Any two such lifted configurations are strictly ordered coordinatewise or identical. Here are details. Their pointwise minimum and maximum are feasible. Sorting cannot decrease the sum of the two actions, by the rectangle identity for the positive mixed derivative (4). At an edge with a strict reversal of order, the rectangle lies in the chord strip because the two unsorted chords give its extreme advances. The increase would be strict. Therefore both sorted configurations maximize. If they touch at any vertex, stationarity there and strict positivity of the two adjacent mixed derivatives imply equality at both neighbors, hence everywhere. Without a touch, a reversal would have to be strict.

The time shift by $r$ followed by translation by $-aS$ preserves this set of maximizers. Its $g$-th power is the identity and it preserves order, so it fixes every maximizer. Otherwise iteration of a strict order would return a configuration strictly above or below itself. Consequently

$$
 \max_x P_{p,q}(x)=g A_+,\qquad A_+=\max\mathcal L.
$$

Indeed any quotient configuration repeats $g$ times to give a full competitor, and a full maximizer has just been shown to be such a repetition.

Fix one maximizer $b^-$. For integers $h,l$ write $(\tau z)_i=z_{i+h}+lS$ with $ha+lr=1$. Such integers exist since $a,r$ are coprime. Then $\tau^r z=z+S$ on the quotient configurations and $\tau^a z$ is the time shift by one. Since $\tau$ takes maximizers to maximizers and preserves their order, $b^+=\tau b^->b^-$. The consecutive translates are strictly ordered. Since $1\le a<r$ this gives the coordinate bounds of (6). Summing the coordinate increases over $r$ iterates of $\tau$, which permutes differences, gives the sum in (6).

The closed box $Q=[b^-,b^+]$ of $r$ coordinates consists of feasible configurations. Mixed choices of successive coordinates from this box are also feasible. The action is $C^2$ up to its boundary by (4)–(6). A critical point of $\mathcal L$ means zero full gradient, even at a face. No such point has a zero edge, since stationarity there would force the preceding edge to be zero and hence all edges to vanish. Critical points therefore describe actual periodic billiards, after repetition if needed. Put

$$
 A_-=\min\{\mathcal L(z):z\in Q,\ \nabla\mathcal L(z)=0\},\qquad
 \Delta=A_+-A_-,
$$

and take a minimizer $w$ in this definition. The critical set is compact and contains both endpoints.

**Path lemma.** Any ordered pair of critical points in $Q$ can be joined by a continuous coordinatewise monotone path on which $\mathcal L\ge A_--\eta$, for every $\eta>0$.

For the proof, apply repeated steps of $G(z)=z+\lambda\nabla\mathcal L(z)$ to the straight segment joining the two points. All off-diagonal Hessian entries are nonnegative by (4). For small fixed $\lambda>0$, $DG$ is entrywise nonnegative throughout $Q$. Integration on line segments shows that $G$ preserves the coordinate order. It fixes the endpoints of $Q$ and of the chosen segment, and maps $Q$ into itself. Taking $\lambda$ also small relative to a uniform Hessian norm bound gives

$$
 \mathcal L(G(z))-\mathcal L(z)\ge(\lambda/2)|\nabla\mathcal L(z)|^2.
$$

On the compact set where $\mathcal L\le A_--\eta$ the gradient norm is bounded away from zero if that set is nonempty. A single sufficiently large finite number of steps works for the entire segment. This proves the lemma without a nondegeneracy assumption.

Apply the lemma from $b^-$ to $b^+$. By taking all $\tau$-translates of this path, the zeroth coordinates cover the real line. Thus every pin permits a full competitor of length at least $g(A_--\eta)$. Letting $\eta$ decrease to zero yields

$$
 D_{p,q}\le g\Delta. \tag{7}
$$

This argument avoids differentiating the pinned maximum, which could have competing optimizers.

## 4. Joining many blocks at low cost

Choose $b$ among $b^-,b^+$ so that $d_i=|b_i-w_i|$ satisfy $\sum d_i\le S/2$. Some cut $i$ has $d_{i-1}+d_i\le S/r$ by averaging. Relabel to put the cut at zero. This chooses the pin $x=w_0$ independently of $t$. All distances here are periodic in the index modulo $r$, since both configurations acquire the same shift $aS$. A path as in the lemma connects $w$ to $b$. Sample it at $m+1$ successive points $z^0=w,\ldots,z^m=b$ dividing the total change in coordinates $-1,0$ together into equal parts. Continuity and monotonicity suffice. If the total change is zero take any subdivision.

Use a chain of $t$ blocks starting with $z^0$ and passing through $z^1,\ldots,z^m$, staying there for $t-2m$ more blocks, then going back along the same list, with final endpoint in $z^0$. More precisely, if the list of states at the block boundaries is $Z^0,\ldots,Z^t$, block $j$ uses coordinates $0,\ldots,r-1$ of $Z^j$ translated by $jaS$ and ends at $Z^{j+1}_0+(j+1)aS$. It is admissible by (6). The counted block starts are $Z^0,\ldots,Z^{t-1}$, so there are $t-2m+1$ blocks based at $b$.

Only the last chord of each block needs correction. For adjacent states $z,z'$ the loss relative to the two original last chords, adding the forward and reverse transition, is

$$
 \ell(z_{-1},z_0)+\ell(z'_{-1},z'_0)
 -\ell(z_{-1},z'_0)-\ell(z'_{-1},z_0)
 \le B |z_{-1}-z'_{-1}|\, |z_0-z'_0|.
$$

This is the mixed derivative integrated over a rectangle in the closed strip. Each product is bounded by $S^2/(4r^2 m^2)$. Let $F_t$ be the maximum length over all paths of $tr$ edges from $x$ to $x+taS$. Comparing with this chain and sending $\eta$ to zero gives

$$
 F_t-tA_-\ \ge\ (t-2m+1)\Delta-\frac{B S^2}{4r^2m}. \tag{8}
$$

The periodic orbit $w$ has length $tA_-$ on that segment. Choosing $m$ attaining $M(t)$ and using (5), (7) shows that (1) makes (8) strictly positive. The longer maximizer is a billiard segment by Section 2. Both segments lie in $U$, and Section 2 now gives the asserted positive direction. This proves Theorem 1, since $rt\ge H-r$ in (2).

At the selected pin the shorter orbit and the choice of cut work for every $t$. For condition 3 of Theorem 2 one may use only this pin for each rational, chosen by the rule above, with equality of the lengths to that of $w$. The choice of pin is part of the test.

## 5. Exact equivalence and coverage

On any invariant graph $u=h(x)$ in $U$, take a primitive $W$ of $h$ on the line. If $F$ is its increasing impact lift, for fixed $x$ the function $\ell(x,y)+W(y)$ is strictly increasing up to $F(x)$ and strictly decreasing thereafter on $[x,x+L]$. Indeed its derivative is $\ell_2(x,y)-\ell_2(F^{-1}(y),y)$, with sign given by (4). Its maximum minus $W(x)$ is constant in $x$, since its derivative is $\ell_1(x,F(x))-h(x)=0$. This differentiation also follows by comparing the maximum at nearby pins using the old and new interior optimizers, which depend continuously on the pin. In other words, for a constant $C_h$ one has $\ell(x,y)\le C_h+W(x)-W(y)$ with equality along the graph. Summation proves global maximality for every orbit segment on the graph. Thus 1 implies 2 and the local maximum condition. Section 2 gives 2 implies 3, and Theorem 1 gives 3 implies 4 even along unbounded subsequences.

Suppose now 4 holds. At each pin a full maximizing polygon for $p/q$ is then a free cyclic maximizer, stationary everywhere. It is unique at that pin by the sorting argument of Section 3. Compactness and uniqueness give continuity of its first step, and cyclic shifting gives an invariant periodic graph through all pins. Its rotation is $p/q$ and Section 2 places it in $U$. By strict comparison with its impact lift, all orbits with the same $q$-step advance $pL$ belong to it.

For clarity we include the gap argument. Adjoin the graphs at $0$ and $1/N$. Distinct rational graphs are disjoint and ordered by rotation, since a common point would have both rotations and ordering the momenta orders the increasing impact lifts. For such lifts we use their ordinary translation numbers divided by $L$. Recall that the minimum and maximum of the $j$-step displacement bracket $jL$ times the rotation and differ by at most $L$, by monotonicity and periodicity. The bracket follows by iteration, or by superadditivity of the minima and subadditivity of the maxima. It also gives continuity of rotation under uniform convergence of lifts.

The graphs in $u$ have a common Lipschitz bound. For $x<x'$ sufficiently close on one fixed interior graph, its next points satisfy $F(x)<F(x')$. Comparing $\ell_1(x',F(x'))$ first with $\ell_1(x',F(x))$ and then with $\ell_1(x,F(x))$ gives a lower bound $-C(x'-x)$ for the change in $u$. The previous points also increase. Applying the same comparison to $-\ell_2(F^{-1}(x),x)$ gives the upper bound $C(x'-x)$. Here (4) and the tangent disk bound give a common bound on both pure derivatives. Subdivision proves the assertion even though the initial allowable increment may depend on the graph.

Approaching any rotation by increasing or decreasing rational rotations from within the interval gives a pointwise limit by order, hence a uniform limit by the common Lipschitz bound. Each limit is a continuous invariant graph with the required rotation. Invariance in both directions follows by continuity of the compactified map and its inverse. At a rational rotation, a limiting impact lift $G$ has a point with $G^q(x)=x+pL$ by the displacement bracket.

A limiting graph of this rational rotation touches the periodic graph, by the point just found and the uniqueness of a $q$-step return. If it differs, consider a component of the open region between the two ordered graphs. This region is invariant since the map preserves the sides of each graph. Its components are the lenses over the intervals of strict inequality. They are permuted, so every lens is periodic by preservation of finite area and positivity of its area. At the rational in question, both ends of a lens are fixed modulo $L$ under the $q$-th iterate, since the two graphs touch there and the periodic graph closes. Its lifted interval is carried to its translate by $pL$ on the periodic graph, so the lifted lens returns to its translate by $pL$. But every interior point lies strictly to one side of the periodic graph, so comparison with that graph gives strict drift in the same direction under each $q$-th iterate after subtracting $pL$. This contradicts recurrence on the finite-area lens. Equivalently, the bounded lifted base coordinate has strictly signed change and its integral must be unchanged. This also works at the top endpoint. At rotation zero the displacement bracket gives a point of zero advance, hence contact with grazing. Any lens above grazing contradicts the same integral argument with one step and zero translation.

At an irrational rotation two distinct ordered limits cannot be disjoint. Otherwise their impact lifts $F<G$ have gap at least $d>0$, so $G^j\ge F^j+d$ for every $j\ge1$. For their common irrational rotation $\omega$, choose integers $j>0,b$ with $0<b-j\omega<d/L$. At some point $F^j(x)\ge x+jL\omega$ by the bracket. Then $G^j(x)>x+bL$, forcing rotation at least $b/j$. If the limits touch but differ, a periodic lens would have periodic endpoints (possibly after doubling the period), impossible for irrational rotation.

Thus the graphs vary continuously in the uniform norm, by compactness and squeezing between rational graphs. At each pin they fill the entire interval and are strictly ordered. Parametrization by pin and rotation gives the claimed product foliation by compactness on the closed annulus. This proves 4 implies 1 and completes Theorem 2.

## 6. A direct geometric bound

For Theorem 3 take $p=1,q=k,r=k/2,a=1$. All points under rotation about the center through $2\pi/k$ advance by arclength $L/k$. At a radial extremum the normal is radial, hence successive rotations of that point form a specular regular polygon. Start at a minimum $x$ and choose a maximum $y$ at arclength distance at most $L/(2k)$ by rotating a maximum. The half polygons

$$
 z_i(s)=s+iL/k,\quad 0\le i\le r,\qquad
 \mathcal L(z(s))=k\sin(\pi/k)|\gamma(s)|
$$

use the center as origin. Only the extrema need satisfy reflection. All intermediate block lengths are at least that at $x$. Join the two extremal states along the short interval in $m$ equal steps. Mixed chords have advances between $L/(2k)$ and $3L/(2k)$, so the rectangle comparison of Section 4 applies. The total loss on the round trip is at most $B L^2/(4k^2m)$. Thus the gain over repeating the shorter orbit is at least

$$
 (t-2m+1) k\sin(\pi/k)(R_+-R_-)-\frac{K L^2}{8 k^2 m}.
$$

Positivity gives the two paths and a positive variation exactly as before. This proves (3) using $rt\ge H-r>H/2$. It also shows that for this geometric test the starting pin can be **any** minimum. When a table has odd rotation order as well as central symmetry, the combined group gives an even order to which the bound applies if it exceeds $N$.

## 7. Sharpness inside the prescribed class

Fix $N$ and put $k=3N/2$, $c=\pi/N$, $\beta=2c$. Given any $H\ge k+1$, set

$$
 R=\cos c,\qquad \epsilon=\frac{R}{256(k^2+2)H^2},
 \qquad \eta=\frac{(k^2+2)\epsilon}{R}=\frac{1}{256H^2}.
$$

Prescribe the support function and angle

$$
 d(\psi)=c+\epsilon\cos(k\psi),\qquad
 h(\psi)=\cos(\beta-d(\psi)).
$$

Write $n(\psi)=(\cos\psi,\sin\psi)$ and $\tau=n'$. The curve $X=h n+h'\tau$ has derivative $\rho\tau$, where $\rho=h+h''$. The bounds $|h-R|\le\epsilon$, $|d'|\le k\epsilon$, $|d''|\le k^2\epsilon$ give $|\rho-R|\le (1+k^2)\epsilon+k^2\epsilon^2\le R\eta$. Thus $\rho>0$. It is an analytic strictly convex oval with the stipulated support function (each normal projection is maximized at the corresponding parameter). The even $k$ gives central symmetry. The perimeter and maximum curvature stay bounded and bounded away from zero.

**Exact periodic boundary.** Since $k\beta=3\pi$, $d(\psi+\beta)=\beta-d(\psi)$. Write $b=\beta-d(\psi)$. At $\psi$ and $\psi+\beta$ the support values are respectively $\cos b,\cos d$ and the derivatives are $\sin b\,d',-\sin d\,d'$. The two projections onto $n(\psi+d)$ are both

$$
 \cos b\cos d+\sin b\sin d\,d'.
$$

The chord is directed along $\tau(\psi+d)$, since that direction points inward at the first point and outward at the second. Its outgoing and incoming angles are $d,b$. It therefore reflects into the next such chord. This is an exact invariant graph of rotation $1/N$. Also $(|X|^2)'=2\rho h'$, so the radial extrema occur at $\cos(k\psi)=\pm1$, giving

$$
 R_+-R_-=2\sin c\sin\epsilon. \tag{9}
$$

**Uniform control including grazing.** Along a segment in $U$ let $s_i=\sin\varphi_i$ and let $\ell_i$ denote the next chord length. Consecutive normals differ by $\delta_i=\varphi_i+\varphi_{i+1}\le 2(c+\epsilon)<\pi/2$ since both angles lie below $d$ at their pins. For $\delta=\delta_i$,

$$
 \left|\frac{\ell_i}{2R\sin(\delta/2)}-1\right|\le 2\eta,\qquad
 \frac{\ell_i s_j}{R(1-\cos\delta)}\in[1-\eta,1+\eta]
 \quad(j=i,i+1).
$$

Indeed integrate $\rho\tau$ along the normal interval. The vector error from the circle has norm at most $R\eta\delta$. For the sines project onto the inward normal at the initial pin and the outward normal at the final pin. Each numerator is the integral of $\rho$ against $\sin v$ or $\sin(\delta-v)$ for $0\le v\le\delta$. These relative bounds remain valid down to arbitrarily small $\delta$.

By (4), the Hessian has off-diagonals $b_i=s_i s_{i+1}/\ell_i$ and diagonal

$$
 A_i=s_i^2(1/\ell_{i-1}+1/\ell_i)-2\kappa_i s_i .
$$

The ratio $2R s_j/\ell_i$ for either adjacent $j$ lies between $(1-\eta)/(1+2\eta)^2$ and $(1+\eta)/(1-2\eta)^2$, hence differs from one by at most $6\eta$ since $\eta\le1/100$. Also $|R\kappa_i-1|\le2\eta$. Applying these bounds to the four positive terms and one negative term gives

$$
 |A_i+b_{i-1}+b_i|\le16\eta s_i/R.
$$

Successive sines have ratio at most $(1+\eta)/(1-\eta)\le\exp(3\eta)$ in either order. Over $H$ flights each $s_i/s_0$ is therefore between $1/2$ and $2$. In particular $b_i\ge s_0/(5R)$. On variations with both end values zero the form is

$$
 -\sum_i b_i(\xi_{i+1}-\xi_i)^2+\sum_{i\ {\rm interior}}(A_i+b_{i-1}+b_i)\xi_i^2
 \le \frac{s_0}{R}\left(-\frac15+32\eta H^2\right)
 \sum_i(\xi_{i+1}-\xi_i)^2 .
$$

Here $\sum\xi_i^2\le H^2\sum(\xi_{i+1}-\xi_i)^2$ by telescoping and Cauchy–Schwarz. Since $32\eta H^2=1/8$, this proves $V_H$ with strict negativity on nonzero variations.

**Pinned oscillation.** At either extremal pin the regular $k$-gon is stationary. The longest once-around $k$-edge path through that pin is a genuine orbit segment in $U$ by Section 2. If different, these two paths would contradict $V_{k+1}$ by the extra-edge argument. Consequently

$$
 D_{1,k}\ge 2k\sin(\pi/k)(R_+-R_-).
$$

Together with (9) and $\sin\epsilon\ge\epsilon/2$, this proves both optimal exponent assertions. One can see the eventual failure on the minimum polygon directly. Put $\rho_-=R_-+k^2\epsilon\sin(c+\epsilon)$, the curvature radius at its vertices, and $s=\sin(\pi/k)$. Then $b=s/(2R_-)$ and the diagonal is $2b-2s/\rho_-$. For $j$ edges the variation $\xi_i=\sin(i\pi/j)$ has eigenvalue

$$
 4b\left(\frac{\rho_--R_-}{\rho_-}-\sin^2\frac{\pi}{2j}\right).
$$

It is strictly positive for $j>\pi\sqrt{\rho_-/(\rho_--R_-)}/2$, of order $H$ for fixed $N$. Each example thus fails the infinite-time test. None is a counterexample to ellipse rigidity.

## 8. Prior work and limits

* [Bialy and Mironov, Theorem 1.1 and the question following Corollary 1.3](https://arxiv.org/pdf/2008.03566) use a four-periodic boundary and ask about periods eight, sixteen and beyond. Their [ICM survey, Theorem 1 and Section 9.1(2)](https://arxiv.org/pdf/2510.03790) includes the variational version and asks about higher symmetry. For $N=8$ our interval contains $1/9$, $1/10$, $2/17$ and every other rational strictly below $1/8$, with $1/8$ supplied separately. It gives neither $1/6$ nor $1/4$. Even adding a four-periodic graph alone would leave the intervening band untreated.
* [Bialy and Tsodikovich, Theorem 1](https://arxiv.org/pdf/2106.06956) already give the circle for matching symmetry and a periodic invariant graph. Thus under a full foliation one already gets the circle for $k>N$ using $1/k$, and for $k=N$ from the boundary alone. Their [effective estimate, Theorem 1.4](https://arxiv.org/pdf/2203.15552) concerns phase area in the four-periodic band. [Bialy, Theorem 1.1](https://arxiv.org/pdf/2209.12743) treats the region between the two four-periodic graphs. Our estimates use a number of flights and apply inside the thinner band. They do not settle fourfold or sixfold symmetry at $N=8$.
* Qualitative implications between absence of conjugate points and integrability have substantial precedent. See [Arcostanzo, especially Lemma 2.4](https://arxiv.org/pdf/1606.03132) for global twist maps, and the discussion following Theorem 3.2 of Bialy and Mironov. For rational graphs and foliations compare [Kaloshin, Koudjinan and Zhang, Proposition 12 and Appendix D](https://arxiv.org/pdf/2306.12301). For order-preserving gradient evolution compare [Mramor and Rink, Section 6](https://arxiv.org/pdf/1111.5963). The specific estimate here uses many paired transitions with a common cut, a half-turn quotient and a matching family within the required billiard class. We claim no priority for the qualitative principles or the elementary periodic-graph construction by itself.
* [Bo Chen, Commons #9562](https://github.com/OpenRSI-Foundation/physics-commons/issues/9562), in the [fixed proof for PC-9692](https://github.com/bochencs/pc9692-birkhoff-grazing-collar-c2-smoothness/blob/d3700a312d3556fd624065c73c4dde1a0017eedd/PROOF-9692.md), gives a smoothness argument under the all-length second variation condition. This is an AI-checked Commons contribution. The band here contains a uniform grazing strip by compactness of the boundary graph. If that regularity result and the unrefereed September 2026 [phase theorem](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Continuous-Phase-Foliations-Create-Analytic-Caustic-Collars-September-24-2026/build/sections/introduction.tex) with its [physical-collar companion](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Rigidity-of-Smooth-Billiards-with-a-Continuous-Caustic-Collar-September-24-2026/build/sections/01-introduction.tex) are accepted, Theorem 2 supplies the phase foliation under the variational or return tests and the conditional ellipse conclusion follows. For the original foliated hypothesis this route is already contained in #9562. We have checked the hypothesis match only. Theorems 1–3 above use none of these regularity or smooth rigidity claims.
