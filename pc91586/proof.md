# Late wave fronts in every planar convex billiard with $C^1$ boundary

## 1. Result

Let $D$ be a nonempty bounded open convex set in the plane with $C^1$ boundary.
Write $K=\overline D$, let $d$ be its diameter and let $AB$ be **any**
diameter segment. Denote the line through it by $\ell$. Use the unit-speed,
finite-reflection front $W_t(P)$ of [PC-91586](https://openrsi.foundation/openrsi-physics/commons/p/PC-091586/).

**Theorem.** For every compact $S\subset D\setminus\ell$,

$$
\lim_{t\to\infty}\ \sup_{P\in S}\ \sup_{X\in K}
\operatorname{dist}(X,W_t(P))=0.
$$

In fact for any compact $S,T\subset D\setminus\ell$ and any $\eta>0$, at
every sufficiently large real $t$, **each** $P\in S$ can be joined to
**each** $Q\in T$ by a genuine billiard path of length in $(t,t+\eta)$.
The threshold is uniform in both endpoints. Empty sets can be omitted.

Thus every such table has an open dense set of good sources of full area.
In Section 7 we narrow the possible exceptions to a proper central subsegment
of each diameter. Every interior source works in every noncircular $C^1$
table of constant width.
Flat pieces of the boundary are allowed. Corners remain outside the theorem.

**Idea.** Lift the oriented boundary coordinate to the real line. Maximize
the length between the first and last impacts, prescribing an edge count
and an integer shift of the last impact. We will obtain two asymptotically
constant increments of this maximum. The first comes from concavity in
the shift. To find the second, we can add one edge at either end. The two
computations force the same constant. Choosing a rotation close to half
a turn makes it possible to free both end impacts, and choosing the two
increments incommensurable makes the arrival lengths dense at late times.

## 2. Boundary chains and their maximizers

Parametrize $\partial D$ counterclockwise by normalized arclength
$\gamma:\mathbb R\to\partial D$, of period one and speed $L$, the perimeter.
Put $h(u,v)=|\gamma(u)-\gamma(v)|$. A chain of $n$ edges is a sequence
$x_0,\ldots,x_n$ with $0\le x_{i+1}-x_i\le1$. Its length is the sum of
$h(x_i,x_{i+1})$. For $0\le y-x\le n$ set

$$
F_n(x,y)=\max_{x_0=x,\ x_n=y}\ \sum_{i=0}^{n-1}h(x_i,x_{i+1}),
\qquad
M(n,k)=\max_{0\le x\le1}F_n(x,x+k)
\quad (k=0,\ldots,n).
$$

The feasible sets are compact, and $F_n(x+1,y+1)=F_n(x,y)$.
Each endpoint separately has Lipschitz constant at most $2L$ on its feasible
interval. For instance to increase $x$ to $x'$ clip the chain from below
at $x'$. The removed prefix has length at most $L(x'-x)$ and the next
edge changes by at most that much. To decrease $x$, apply the same clipping
to $i-x_i$ using the reversed parametrization $\gamma(-s)$. This preserves
physical points before clipping and interchanges steps $u$ and $1-u$.
Reversing a chain and changing the sign of the coordinates gives the other
endpoint estimate.

**Regularity of maximizers.** We use two kinds of maxima.

- In $M(n,k)$ with $0<k<n$ the chain is cyclic, with $x_{i+n}=x_i+k$.
- In an open chain, add $|P-\gamma(x_0)|+|Q-\gamma(x_n)|$ to its length,
  where $P,Q\in D$. Assume the two end coordinates are free in neighborhoods
  of their maximizing values, and $0<x_n-x_0<n$. The interior coordinates
  are maximized globally subject only to the step bounds.

In either case all steps at a maximum are strictly between zero and one.
Every boundary impact is transverse and specular.

To prove this, group consecutive equal physical points, cyclically in the
first case. The internal steps of a group are zero or one. All its coordinates
can be varied by the same small signed amount, since steps between groups are
strictly interior. A cyclic maximizer cannot be a single physical point, as
equal steps $k/n$ give positive length. In the open case a single physical
point would require both kinds of step, zero and one. An adjacent pair of
different kinds can be replaced by $1/2,1/2$ to increase length.

Now differentiate with respect to a group displacement. The two nonzero
incident edges have equal incoming and outgoing tangential velocity
components. If either is tangent, both must be tangent with the very same
velocity. An edge tangent at one end lies on a supporting line, so it is also
tangent at its other boundary end by uniqueness of the tangent there.
Tangency would propagate to an interior endpoint or make a whole closed
polygon move in one fixed direction, both impossible. Thus the two normal
components have opposite signs and equal absolute values. All nonzero
boundary chords have their open segments in $D$.

Finally a redundant step adjacent to a nonzero boundary step $u\in(0,1)$
can be eliminated. Split their total, either $u$ or $1+u$, into
two equal steps. This inserts a distinct boundary point off the open
transverse chord and strictly increases length without changing the two
ends of the pair. Such a pair exists if any redundant step remains.
This proves the assertion, including for tables with flat sides.

## 3. Ordering and strict concavity of the mean length

For $a\le b\le c\le e\le a+1$,

$$
h(a,c)+h(b,e)\ \ge\ h(a,e)+h(b,c). \tag{1}
$$

The two diagonals in boundary order intersect, so the triangle inequality
at their intersection suffices. This also holds for degenerate convex
quadrilaterals by continuity or directly for collinear points. If $a<b$,
$c<e$ and both original edges $(a,e),(b,c)$ are transverse and nonzero,
the inequality is strict. Indeed the four vertices are distinct and no
three can be collinear on a supporting line, as any three contain one of
these two edges.

Taking the coordinatewise minimum and maximum of two chains preserves
admissibility. Where their order reverses, (1) shows that sorting does
not decrease the sum of lengths. Hence

$$
F_n(x,y)+F_n(x',y')\ \ge\ F_n(x,y')+F_n(x',y)
\quad (x\le x',\ y\le y') \tag{2}
$$

whenever the right side is feasible. The same sorting works for finitely
many chains by a fixed sequence of pairwise comparisons that sorts each
column.

**Repetition.** For $m\ge1$, $M(mn,mk)=mM(n,k)$. Repeating gives one
inequality. For the other, cut a maximizing chain into $m$ blocks of $n$
edges and subtract $jk$ from every coordinate of block $j$, starting with
$j=0$. The multiset of last coordinates equals the multiset of first
coordinates shifted by $k$. Sort the columns simultaneously as above.
The resulting chains each have displacement $k$, proving the upper bound.

Thus $b(k/n)=M(n,k)/n$ is well defined on the rationals of $[0,1]$.
It is $2L$-Lipschitz by the endpoint estimate at a common denominator,
so extends continuously. We have $b(0)=b(1)=0$, $b(1-r)=b(r)$ by reversing
the cyclic chain with complementary steps, and $b(1/2)=d$ by alternating
along a diameter.

**Strict concavity.** Take two interior rationals with common denominator
$n$ and numerators $k_1>k_2$. Choose maximizing cyclic chains $x,y$, starting
and translating the second so that $x_0<y_0<x_0+1$. This is possible
because it visits at least two different physical points. Then $x_n>y_n$.
Sort the two chains. Follow their minimum and then their maximum translated
by $k_2$. This produces a cycle of $2n$ edges and displacement $k_1+k_2$.
Its length is at least the sum of the two maxima.

Equality of $M(2n,k_1+k_2)$ with that sum is impossible. A strict reversal
across an edge gives a strict gain in (1). Otherwise there is an interior
vertex tie. At the start of any run of ties the incoming velocities differ, since the
previous coordinates are distinct in the open unit interval before the
tied coordinate and a backward transverse ray has a unique preceding
boundary hit. The outgoing velocities therefore differ
by the specular law on the original cycles. The tie cannot persist to the
next vertex. At a tie where order changes, sorting exchanges the outgoing
edges, violating the unique specular law on the purported maximizing cycle.
This proves strict midpoint concavity on interior rationals. Continuity gives
concavity on $[0,1]$, and any nontrivial affine interval would contain two
interior rationals contradicting the strict inequality. Hence $b$ is strictly concave.

## 4. Two increments for paths with fixed boundary endpoints

Fix any differentiability point $r\in(0,1/2)$ of $b$ and put

$$
c=b'(r),\qquad \tau=b(r)-r c,\qquad K_{n,k}(x,y)=F_n(x,y+k).
$$

Both $c$ and $\tau$ are positive by strict concavity, symmetry and $b(0)=0$.
We claim that as $n\to\infty$, $k/n\to r$ through integer pairs,

$$
\begin{aligned}
K_{n,k+1}-K_{n,k}&\longrightarrow c,\\
K_{n+1,k}-K_{n,k}&\longrightarrow \tau
\end{aligned} \tag{3}
$$

locally uniformly in $(x,y)\in\mathbb R^2$. All fixed bounded endpoint
ranges are feasible eventually.

**Shift increment.** The endpoint estimate and periodicity imply

$$
K_{n,k}(x,y)=n b(k/n)+O(1) \tag{4}
$$

uniformly on bounded ranges there. Indeed one can move the endpoints
from $(s,s+k)$ attaining $M(n,k)$ with $s\in[0,1]$ at bounded cost.
For large $n$ the intermediate pair $(x,s+k)$ stays feasible because both
$k$ and $n-k$ tend to infinity.
By (2) applied with first coordinates $x,x+1$ and last coordinates
$y+k,y+k+1$, periodicity gives $2K_{n,k}\ge K_{n,k+1}+K_{n,k-1}$.
Thus its forward difference
is between the right and left secant slopes over $m=\lfloor\delta n\rfloor$
steps, for fixed small $\delta>0$. Using (4) at the three indices and
then letting $\delta$ decrease to zero gives the first limit in (3).

**Separation of the endpoints.** Write $G=K_{n,k}$ temporarily.
For $x\le x'$, $G(x',y)-G(x,y)$ is nondecreasing in $y$ by (2).
Its change on an interval of length one tends to zero by the shift
increment. Covering bounded intervals by finitely many such intervals
shows that, locally uniformly,

$$
G(x,y)-G(0,0)=
[G(x,0)-G(0,0)]+[G(0,y)-G(0,0)]+o(1). \tag{5}
$$

Pass from any sequence to a subsequence on which the two bracketed
functions converge locally uniformly to $U(x),V(y)$, by their uniform
Lipschitz bounds and normalization at zero. Periodicity and the first
limit in (3) give

$$
U(x+1)=U(x)-c,\qquad V(y+1)=V(y)+c. \tag{6}
$$

**Edge increment.** Compute $K_{n+1,k}-K_{n,k}$ by adding an edge at
the beginning or at the end. In the second calculation subtract the
integer $k$ from the two arguments of the last chord. Explicitly, on
bounded endpoint ranges and for all large $n$,

$$
\begin{aligned}
K_{n+1,k}(x,y)
&=\max_{x\le z\le x+1}\{h(x,z)+K_{n,k}(z,y)\}\\
&=\max_{y-1\le z\le y}\{K_{n,k}(x,z)+h(z,y)\}.
\end{aligned}
$$

After subtracting $K_{n,k}(x,y)$ and using (5), the two
limits along this subsequence are

$$
\max_{x\le z\le x+1}\{h(x,z)+U(z)\}-U(x)
=
\max_{y-1\le z\le y}\{V(z)+h(z,y)\}-V(y). \tag{7}
$$

The convergence is locally uniform because each recursion uses only
a bounded enlargement of the endpoint ranges. As the left side depends
only on $x$ and the right only on $y$, both equal a constant $\lambda$.

Iterate the first formula in (7) for $q$ steps. Testing on a maximizing
cycle for $M(q,p)$ gives $q\lambda\ge M(q,p)-cp$ by (6).
Consequently $\lambda\ge b(r)-cr$ by rational approximation. Conversely
start at zero and choose a maximizing chain in the iteration, ending at
$z\in[0,q]$. With $p=\lfloor z\rfloor$, the endpoint estimate and (6) give

$$
q\lambda
=F_q(0,z)+U(z)-U(0)
\le q b(p/q)-cp+O(1)
\le q[b(r)-cr]+O(1).
$$

The constants are independent of $q$, and the last inequality uses the
supporting tangent to $b$. Hence $\lambda=\tau$. Every subsequence has a
further subsequence giving this same limit, proving (3). We do not need
uniqueness of $U,V$.

## 5. Freeing the first and last impacts

Choose lifts $a<b_0<a+1$ of $A,B$. Write $f_R(s)=|R-\gamma(s)|$.
For $R\in D\setminus\ell$, $f_R'$ at $a,b_0$ has opposite nonzero signs.
Indeed the two oriented tangents are perpendicular to the diameter and
opposite to each other, and $R$ is strictly on one side of its line.
Choose $I_R=[u,v]$ to be $[a,b_0]$ or $[b_0,a+1]$ so the signs at
its left and right endpoints are respectively positive and negative.

For $R$ ranging over $S\cup T$ there are fixed $\delta,\mu>0$ such that
$\delta$ is smaller than half either arc length in parameter units, and

$$
\begin{aligned}
f_R(u+\delta)-f_R(u)+h(u+\delta,v)-d &\ge \mu,\\
f_R(v-\delta)-f_R(v)+h(u,v-\delta)-d &\ge \mu.
\end{aligned} \tag{8}
$$

The gains in $f_R$ are uniformly positive to first order by compactness,
whereas both chord losses are $o(\delta)$ because a diameter is stationary.

For the limiting functions in (7), each diameter step from a lift $w$ to
the next opposite lift $w'$ gives the inequalities

$$
\tau+U(w)-d-U(w')\ge0,\qquad
\tau+V(w')-d-V(w)\ge0.
$$

For either function, the two consecutive slacks sum by (6) to

$$
E(r)=2\tau-2d+c=2[b(r)-d]+(1-2r)c.
$$

This tends to zero as $r\uparrow1/2$ through differentiability points since
$b$ is Lipschitz. Each slack is therefore between zero and $E(r)$.
For $H=U$ or $V$ we obtain

$$
\begin{aligned}
H(u+\delta)-H(u)&\ge h(u+\delta,v)-d-E(r),\\
H(v-\delta)-H(v)&\ge h(u,v-\delta)-d-E(r).
\end{aligned} \tag{9}
$$

For clarity, in the first line of (9) use the outgoing chord to $v$ for
$U$ and the incoming chord from $v-1$ for $V$ in (7). In the second line
use the outgoing chord to $u+1$ for $U$ and the incoming chord from $u$
for $V$. All four comparison chords remain feasible.

Fix $r$ close enough that $E(r)<\mu/2$. Consider

$$
J_{n,k}(P,Q)=
\max_{x\in I_P,\ y\in I_Q}
\{ f_P(x)+K_{n,k}(x,y)+f_Q(y)\}. \tag{10}
$$

For all large $n$ with $k/n\to r$ the two end coordinates of every
maximizer are interior to these intervals, uniformly for $P\in S,Q\in T$.
In fact, were a cut endpoint attained along a sequence, pass to a
subsequence as in (5) with the same choice of cut and side.
Moving that coordinate inward by $\delta$ improves the objective by
at least $\mu-E(r)+o(1)>0$ by (8) and (9). This is impossible.

Since also $0<y+k-x<n$, Section 2 applies to the chain from $x$ to $y+k$
including its two free impacts. Thus (10) is an actual specular length
from $P$ to $Q$, with $n+1$ boundary impacts. The compactness argument
allows $P,Q$ to vary in their indicated sets throughout.

## 6. Hitting every late time

We can impose one further requirement on $r$ in Section 5, namely that
$\tau/c$ be irrational. A concave function has at most countably many
interior points of nondifferentiability, since the open gaps between
one-sided derivatives are disjoint. On the differentiability set in
$(0,1/2)$, $c$ decreases strictly by strict concavity. If $r_1<r_2$
there, then

$$
\tau_2=\max_{0\le s\le1}(b(s)-c_2s)
\ \ge\ \tau_1+(c_1-c_2)r_1>\tau_1.
$$

Thus $\tau/c$ is strictly increasing there. Only countably many choices
are excluded by rational ratios.

Fix this $r$. By (4) and (10), for $n=\lfloor t/b(r)\rfloor$ and
$k=\lfloor rn\rfloor$, the value $J_{n,k}(P,Q)-t$ stays in a fixed
bounded interval, uniformly in the endpoints. For each fixed integer
pair $(i,j)$, telescoping (3) yields

$$
J_{n+i,k+j}(P,Q)-J_{n,k}(P,Q)=i\tau+jc+o(1). \tag{11}
$$

Indeed the kernel difference converges uniformly on the two possible
arcs at either end. Taking maxima on identical rectangles preserves
this estimate. Negative offsets are allowed since the rotation stays
interior. The error tends to zero uniformly for any finite list of pairs.

The group $\mathbb Z\tau+\mathbb Zc$ is dense in $\mathbb R$.
For example, dividing by $c$ and applying the pigeonhole principle to
fractional parts of multiples of $\tau/c$ gives arbitrarily small nonzero
group elements. Multiples of one sufficiently small element give a finite
$\eta/4$-net of the bounded range of $t+\eta/2-J_{n,k}(P,Q)$.
Choose those finitely many pairs in advance. For all sufficiently large
real $t$, every corresponding maximum is a genuine path length by Section 5
and all errors in (11) are less than $\eta/4$. Selecting a pair from the
net now gives a length strictly between $t$ and $t+\eta$.

At the exact time $t$ the ray still has less than $\eta$ to travel to $Q$.
It is within Euclidean distance $\eta$ of $Q$, even if a reflection occurs
during the remaining travel. It has made only finitely many reflections.
Given $\varepsilon>0$, take $\eta=\varepsilon/3$ and choose a finite
$\eta$-net $T$ of $K$ in $D\setminus\ell$, which is dense in $K$.
The uniform threshold just proved gives covering radius at most
$2\eta<\varepsilon$ for all $P\in S$ and all later times. In particular
$S$ may be a singleton chosen once and for all.

## 7. What can remain exceptional?

Each diameter line contains every possible bad source. Two different
diameter lines therefore leave at most one possible exception, and if
there is no common intersection in $D$, every interior source works.

We can shorten the possible exceptional set even for a unique diameter.
Let $O$ be the midpoint of $AB$ and let $c_*=b'_-(1/2)$, the left derivative.
It is the limit of $c$ from Section 4 as $r\uparrow1/2$ through differentiability
points, by concavity. Any bad source on $AB$ must satisfy

$$
|P-O|\ \le\ c_*/4\ \le\ [3d-M(3,1)]/2\ <\ d/2. \tag{12}
$$

The last two inequalities follow by bounding the terminal slope by the
secant from $1/3$ and using $M(3,1)>2d$ (take a triangle with base $AB$
and a third point off its line).

To see the first bound, suppose $P$ lies on the diameter with
$2|P-O|>c_*/2$. Let $u$ be a lift of its nearer end and $v$ the next
lift of the farther end. In (10) use $I_P=[u,u+1]$, keeping the old
target arcs for $Q\in T$. The slack estimate of Section 5 gives

$$
U(v)-U(u)\ge\tau-d-E(r)\ \longrightarrow\ -c_*/2
$$

where the arrow concerns the lower bound. Since
$f_P(v)-f_P(u)=2|P-O|$, the value of $f_P+U$ at $v$ exceeds that at
$u$ by a fixed positive margin for $r$ sufficiently near $1/2$. It also
exceeds that at $u+1$ by (6). The same subsequence argument as in Section 5
now excludes both cuts of the source interval. Section 6 applies unchanged
with this fixed source. This proves (12) as a necessary condition for failure.

For a table of constant width $w$, every distance is at most $w$ by
projection onto the direction of the joining line. Opposite support points
for any direction are at distance at least $w$ by projection, hence exactly
$w$ and joined parallel to that direction. Thus every boundary point is
the end of a normal diameter. If all those lines passed through an interior
$P$, then $|\gamma(s)-P|$ would have zero derivative everywhere, making the
table a disk. This proves the stated all-source corollary for noncircular
tables of constant width. In a disk the center really is exceptional by
simultaneous refocusing.

The argument does not pass directly to corners. There a length maximum
can be attained at a vertex without defining a specular reflection.
Approximating the table by smooth ones would also require control of
late-time thresholds and of which limiting rays remain admissible.
