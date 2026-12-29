# The largest internal gap is an end gap

**PC-91309 · Partial result for expert review**

Use the objective and normalization of [Physics Commons PC-91309](https://openrsi.foundation/openrsi-physics/commons/p/PC-091309/).
The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/12035) and its
[fixed note by Zhang and Cui](https://github.com/DelicateNorman/quiet-synchrotron-arc/blob/5aea23851fabcb69fdd8b50312f68b970d977014/proof.md)
are denoted by ZC. They obtain a positive uniform lower limit and an upper limit of
$0.533474695891$ for the scaled second gap. They explicitly leave its location open in §8.

## 1. Result

For an exact global minimizer cut the circle at its longest gap, orient the remaining
arc either way, and measure in units of $1/N$ turn. Write

$$
0=z_0\le\cdots\le z_{N-1}=D,\qquad
d_i=z_i-z_{i-1},\qquad r_i=\min(i,N-i).
$$

The depth $r_i$ counts gaps from the nearer end **by label**, with multiplicities.
All terminating decimals below denote rationals.

**Theorem.** Uniformly for all sufficiently large $N$ and all global minimizers,

$$
N g_2=\max(d_1,d_{N-1}),\qquad
0.292<\min(d_1,d_{N-1})\le N g_2<0.400.
$$

More precisely, the following strict upper bounds hold.

| Depth | 1 | 2 | 3 | 4 | 5 | 6 | 7 or more |
|---|---:|---:|---:|---:|---:|---:|---:|
| Bound | .400 | .355 | .335 | .325 | .319 | .316 | .292 |

Every nonterminal gap of size at least $.292$ is strictly smaller than the
next gap toward the nearer end. Thus the gaps at or above this threshold form
two strictly ordered end segments, each of at most six gaps. Ties between the
two terminal gaps are allowed.

Every subsequential edge limit is also a locally finite infinite array on the
half-line satisfying a comparison principle **allowing changes in particle number**. It costs
nonnegative energy to make any finite replacement, including unequal numbers of
removed and added points, with the limiting kernel defined below. The full
interaction with the unmodified array enters this comparison. No residual
constant from distant particles is needed.

These conclusions reduce the question to the larger of two terminal spacings.
They do not establish a unique limiting value or a unique half-line minimizer.
The finite inequalities in the proof are certified by [verify.py](verify.py).
Sections 2 and 3 explain why they apply to the original, finite-$N$ problem.

## 2. Inputs from the proposal and coarse estimates

Here are derivations of the inputs used from ZC §§2–4. In particular we do
not need the sharp length or energy expansions of ZC §§5–7. On the circle
of circumference $N$ let

$$
 k_N(z)=\sum_{n\ge1}p_n\cos(2\pi nz/N),\quad
 H_N(x)=\sum_i k_N(x-z_i),\quad
 \mathcal Q_N(\nu)=\iint k_N(x-y)\,d\nu(x)d\nu(y).
$$

For the counting measure $\mu_N$ of the labels, $\mathcal Q_N(\mu_N)=N R_N$.
The weights $p_n$ are those in the problem with $\gamma=N^{1/3}$ and
$\beta=\sqrt{1-\gamma^{-2}}$. They are positive. The form is positive
semidefinite also for signed measures. Write $f_N=k_N'$ and $h_N=k_N''$.
Throughout, only phases vary. Comparisons always use the original $N$ in the
kernel, even when a signed measure has a different mass.

### 2.1. Real space

For $t\in(0,1)$ solve $\theta-\beta\sin\theta=\pi t$ and put

$$
 F(t)=\frac{3}{\beta}\,
 \frac{\sin\theta+(1-\beta^2)/(2\beta^2\sin\theta)}{1-\beta\cos\theta},
 \qquad B(t)=\frac{F(t)-F(1-t)}2 .
$$

Then $k_N(z)=B'(z/N)/(4\pi\gamma^4)$, with periodic continuation.
Indeed, differentiate the integer-order [Bessel integral](https://dlmf.nist.gov/10.9#E2)
for the first term of $p_n$ and integrate it in speed for the second.
The extra integral of $\sin(2n\theta)/\sin\theta$ vanishes by reflection.
Changing variable from $\theta$ to $t$ gives
$\gamma^4 p_n=n\int_0^1 B(t)\sin(2\pi nt)\,dt$.
The two endpoint poles of $F$ have the same coefficient
$3(1-\beta^2)/(2\pi\beta^3)$ in distance to the endpoint, with odd Laurent
series by local inversion. Thus $B$ is regular and periodic, and integration
by parts gives the formula.

On each real compact set, with every fixed number of derivatives, $k_N\to k$.
Use $v^3+3v=6\pi z$, $w=v^2$, and define

$$
 P(z)=\frac{3v(w+2)}{4\pi(1+w)(3+w)},\qquad
 k(z)=P'(z)=-\frac{3(w^3+2w^2-w-6)}{2(1+w)^3(3+w)^2}.
$$

In particular $k_N(0)\to1$. To see the limit, set $\delta=N^{-1/3}$ and
$\theta=\delta v$ in the first inverse equation. After division by $\delta^3$
its left side tends to $v/2+v^3/6$, with positive derivative. At the other
endpoint use $u+\beta\sin u=\pi\delta^3 z$. This gives
$\delta B(\delta^3 z)\to 4\pi P(z)$, by analytic inversion, including at
zero by the pole cancellation (or by convergence on a small surrounding circle).

For $z\to+\infty$, $z=o(N)$, the matching estimates are

$$
 k_N(z)\sim-c z^{-4/3},\quad
 f_N(z)\sim(4c/3)z^{-7/3},\quad
 h_N(z)\sim-(28c/9)z^{-10/3},\quad c>0.                 \tag{1}
$$

Indeed set $t=z/N$, $a=t^{1/3}$, $\delta/a=z^{-1/3}$ and solve at $t u$
for complex $u$ near 1 with $\theta=a V$. Division by $a^3$ gives the
regular limit $V^3/6=\pi u$. Thus $aF(tu)\to6(6\pi u)^{-1/3}$ and
$aF(1-tu)\to0$ analytically. Differentiate the resulting limit of $aB(tu)$
to obtain (1). At fixed $t$ away from the endpoints, the limit of $F$ is
$3\cot(\theta_1/2)$ with $\theta_1-\sin\theta_1=\pi t$. Its derivative
$-3\pi\csc^4(\theta_1/2)/4$ has strictly negative second derivative,
since $\theta_1$ is increasing and concave and the positive cosecant power
is decreasing and strictly convex. Consequently $h_N<0$ on $[.79,N/2]$
for large $N$ by compact convergence, (1), and the signs below.

For future reference write $f=k'$, $h=k''$. Direct differentiation gives

$$
\begin{aligned}
 p(w)&=2w^4+5w^3-7w^2-49w-63,\\
 q_2(w)&=14w^6+45w^5-91w^4-854w^3-2016w^2-1575w+189,\\
 f(z)&=\frac{6\pi v p(w)}{(1+w)^5(3+w)^3},\qquad
 h(z)=-\frac{12\pi^2 q_2(w)}{(1+w)^7(3+w)^4}.
\end{aligned}
$$

Descartes' rule and the endpoint signs checked in **shape** give one positive
zero of $f$ in $(.533,.534)$ and two of $h$ in $(.053,.054)$ and $(.777,.779)$.
Thus $f$ is increasing on $[.054,.777]$ and has a single maximum on
$[.534,\infty)$, with no interior minimum there. Also $k<0$ on $[.300,\infty)$.

### 2.2. Fourier bounds

We record the weight estimate of ZC (10) in the needed form. With
$\sigma_N=2N(\operatorname{arctanh}\delta-\delta)=2/3+O(N^{-2/3})\ge2/3$,

$$
 p_n\asymp N^{-4/3} n^{1/3}(1+n/N)^{1/6} e^{-\sigma_N n/N}.       \tag{2}
$$

For $\nu=2n$ the equation $(xJ_\nu')'=(\nu^2/x-x)J_\nu$ and the
positive small-argument solution give $J_\nu,J'_\nu>0$ up to $\nu$.
Integrating yields
$J_\nu'(\nu\beta)\ge\nu(1-\beta^2)\beta^{-2}\int_0^\beta J_\nu(\nu s)\,ds$.
Hence the subtracted term costs at most half the first term. In the
[uniform expansion 10.20.7](https://dlmf.nist.gov/10.20#E7) the leading
derivative term is a positive bounded prefactor, bounded away from zero,
times $\nu^{-2/3}|\operatorname{Ai}'(\nu^{2/3}\zeta)|$, with
$2\zeta^{3/2}/3=\operatorname{arctanh}\delta-\delta$.
The other Airy term is smaller uniformly since its coefficient is
$O(\nu^{-4/3})$ and $\operatorname{Ai}/|\operatorname{Ai}'|$ stays bounded
on the nonnegative axis. The [positive-axis estimate](https://dlmf.nist.gov/9.7#E6)
$|\operatorname{Ai}'(u)|\asymp(1+u)^{1/4}\exp(-2u^{3/2}/3)$ and
$\zeta\asymp\delta^2$ give (2), with bounded orders covered by continuity.

Put the labels at $j/L$ in scaled coordinates for $0\le j<N$,
$L=10\log N$. The normalized geometric sum is bounded by
$\min(1,CL/n)$ for $n\le NL/2$. Beyond that use 1 and the exponential
tail in (2). Summing proves, for all minimizers,

$$
 R_N\le C N^{-1/3}(\log N)^{4/3}.                                  \tag{3}
$$

Two gaps of size at least $.79$ would allow a translation of the labels
between them relative to their complement with strictly negative second
variation, by the curvature just proved. Hence the longest gap is unique for
large $N$, and all internal gaps are below $.79$. Also $D\ge c' N/\log N$.
Indeed for $D<N/8$, rotate to the arc midpoint and take real parts for
$1\le n\le\lfloor N/(8D)\rfloor$. The normalized sum is at least $1/2$.
For the estimate one may replace $D$ by $\max(D,1)$ in this cutoff.
Equations (2) and (3) then give the claim, including exclusion of $D<1$.

## 3. A region where a label can be transferred at vanishing cost

The following argument is used both to get $D=o(N)$ cheaply and, crucially,
to retain the self-energy factor $1/2$ in the edge test.

Fix $0<\epsilon<1/4$. Take
$A(t)=(\sin t/t)^8+(\sin(\sqrt2 t)/(\sqrt2 t))^8$ using continuous values.
This bandlimited function is strictly positive because the two sinc factors
have no common real zero. Choose $\lambda>0$ so
$\phi(t)=(\epsilon^2/4-t^2)A(\lambda t)$ has integral zero. This is possible
by the scaling of the zeroth and second moments. Its Fourier transform has
compact support (convolution of intervals and differentiation), and
$|\widehat\phi(u)|\le C_\epsilon |u|$ by the finite first absolute moment.
Periodize at period $N$ and sum the translates at the labels to obtain $V_N$.
At every point of the occupied interval at distance at least $\epsilon$
from all labels, $V_N\le-c_\epsilon<0$. All terms are nonpositive and a
nearest label gives a uniform negative contribution by compactness of
$[\epsilon,.79]$.

With $S_n=\sum_i\exp(2\pi i n z_i/N)$, the Fourier coefficient moduli
of $H_N$ and $V_N$ at $n\ne0$ are respectively $p_{|n|}|S_n|/2$
and $|\widehat\phi(n/N) S_n|/N$, and the means are zero.
On the support of the latter transform,
$|\widehat\phi(n/N)|^2\le C_\epsilon Np_{|n|}$ by (2).
Also $\sup_n Np_n(1+n/N)^4$ is bounded. Parseval gives

$$
 \|V_N\|_{H^1(0,N)}^2+\|H_N\|_{H^2(0,N)}^2
 \le C_\epsilon N R_N=o(D).                                        \tag{4}
$$

On the unit subintervals partitioning $[0,D]$ (omit the final remainder),
all but $o(D)$ have $\|V_N\|_\infty<c_\epsilon$, by the one-dimensional
Sobolev bound. Their total length is at most $2\epsilon N$, by covering
with the intervals around labels. Letting $\epsilon\downarrow0$ gives
$D=o(N)$. In particular (1) applies at every diverging internal distance.
Since $f_N>0$ on $[.534,D]$ for large $N$, the first variation translating
one side of any internal cut gives $d_i<.534$.

For any fixed interval length $L>4$, tolerance $\eta>0$ and mesh radius
$\epsilon$, (4) likewise gives arbitrarily many disjoint intervals of
length $L$ in the middle third of $[0,D]$ on which every point is within
$\epsilon$ of a label and $\sup(|H_N|+|H_N'|)<\eta$.
Use a diagonal choice with $L\to\infty$ slowly and
$\epsilon L,\eta L\to0$. Any fixed number of such intervals may be used.

**Transfer lemma.** In one such interval we can change the counting measure
by a signed measure $\Delta$ of mass $+1$ or $-1$ so that

$$
 \mathcal Q_N(\Delta)=o(1),\qquad \int H_N\,d\Delta=o(1).
                                                                    \tag{5}
$$

Take the nodes $y_0<\cdots<y_m$ of distinct occupied positions inside it,
one label each, leaving any remaining labels in place. Their span $l\sim L$
has mesh at most $2\epsilon$. Give the nodes weights $\lambda_i$ by projecting
uniform probability on the span onto nearest nodes. The resulting probability
$\rho$ satisfies $\mathcal Q_N(\rho)=O(1/l+\epsilon)$ by the uniform bound
$|k_N(t)|\le C(1+|t|)^{-4/3}$ on the span from §2.1 and bounded first
derivatives.

For deletion, replace the selected labels by one point on each consecutive
segment, at fraction $\tau_i=\sum_{j=0}^i\lambda_j$ from its left node.
For addition take $\tau_i=1-\sum_{j=0}^i\lambda_j$ and include both endpoints
as well. If each new segment point is replaced by its barycentric endpoint
weights, the change telescopes to $-\rho$ or $+\rho$, respectively.
The error in the seminorm $\mathcal Q_N^{1/2}$ is
$O(\sum_i(y_{i+1}-y_i)^2)=O(\epsilon L)$.
Indeed the vector with entries $\sqrt{p_n}\exp(2\pi i n y/N)$ realizes that
seminorm for a point mass, and its second derivative has uniformly bounded
norm by (2). Linear interpolation therefore has a quadratic error. Finally,
pairing the change with $H_N$ costs at most $O(\eta(1+L))$ by pairing one
label to a point on each segment and accounting for the endpoint terms.
This proves (5).

Any fixed finite alteration at bounded distance from an end can now be
compensated by such transfers, keeping exactly $N$ labels. Cross terms
involving the changes are $o(1)$ by Cauchy–Schwarz in the seminorm, since a
bounded number of atoms has bounded seminorm. Global minimality thus makes
the energy increment of the alteration alone at least $-o(1)$. In particular
a single insertion at $-.300$ gives

$$
 \sum_i W_N(z_i)\le\tfrac12+o(1),\qquad
 W_N(x)=-k_N(x+.300)>0\quad(0\le x\le D).                           \tag{6}
$$

Here the diagonal term is $k_N(0)=1+o(1)$ and the two ordered cross terms
are $-2\sum W_N$. Moving a single existing label directly would lose this
threshold.

## 4. Local force tests and the coarse depth bounds

We give all details of the exclusion of extra negative pairs, since a
separation assumption or omission of coincident labels would change the problem.
Below, inequalities on $f,h,k$ with strict margins on compact sets hold for
$f_N,h_N,k_N$ for all sufficiently large $N$. For inequalities up to $D+1$
the diverging case follows from (1), as detailed in §8. We use finite-$N$
versions **before summation**, including when the numbers of terms are
unbounded.

### 4.1. A cut and two one-label tests

For a gap $d$, put its endpoints at $0,d$ and write the labels as
$-x$ and $d+y$, with $x,y\ge0$ on the respective sides. Label offsets
are multisets. Each contains a distinguished zero. Set

$$
 q(u)=(-f_N(u))_+,\quad B(u)=-h_N(u)-160 f_N(u),\quad
 E(u)=h_N(u)-160 f_N(u).
$$

Here $B$ denotes a new function, distinct from the angular primitive in §2.1.
Translation of one whole side gives

$$
 \sum_{x,y} f_N(d+x+y)=0.                                           \tag{7}
$$

At the distinguished left label the first derivative vanishes and the
diagonal second derivative is nonnegative. Adding 160 times the former to
the latter, after dropping a common factor 2, gives

$$
 \sum_{x\ne *} B(x)\le\sum_y E(d+y).                                 \tag{8}
$$

The star excludes just that one label. Reflection gives the other inequality.
These are unconstrained variations even at coincidences.

For $.292\le d<.534$, let $X,Y$ consist of the offsets at most
$a=.541-d$, including the distinguished labels, with sizes $m,n$.
Only $X\times Y$ can have negative cross forces. Write
$Q=\sum_{X\times Y}q(d+x+y)$.
Let $P_X$ be the sum of positive forces for $x\notin X,y\in Y$, and $P_Y$
the corresponding sum for $x\in X,y\notin Y$. The rectangles are disjoint,
so $P_X+P_Y\le Q$ by (7).

Here are the scalar bounds used below, verified in **compact**, **location**
and §8. We have $B>0$ on $[0,.520]$, $E<0$ on $[.541,D+1]$, and

$$
 -B(u)<310 f_N(u+s)\qquad
 (.520\le u\le D,\ .292\le s\le .541).                             \tag{9}
$$

For a far offset $x\notin X$, each $y\in Y$ gives
$-B(x)\le310 f_N(x+d+y)$ by (9) or by $B(x)>0$ and $x+d>.541$.
Averaging and using (8) yields

$$
 \sum_{X\setminus *} B(x)\le\sum_Y E(d+y)+310P_X/n,                 \tag{10}
$$

and the reflected bound with $310P_Y/m$. In this notation removal of $*$
always means removal of one distinguished occurrence.

### 4.2. Isolation for $d\ge.316$

The following bounds will also be used later. The last two columns in
each row refer to $d+u\le.541$.

| Range of $u$ | $B(u)>$ | $q(d+u)<$ | $E(d+u)<$ |
|---|---:|---:|---:|
| $[0,.170]$ | 270 | .235 | 41 |
| $[.170,.200]$ | 178 | .015 | 3 |
| $[.200,.225]$ | 123 | .005 | 2 |

Thus for every near offset,
$B(u)-310q(d+u)-E(d+u)>113.85$ and also
$B(u)-310q(d+u)>113.85$. Here $113.85=41+310\cdot.235$.
On the distances used here $q$ is nonincreasing from $.292$ onwards,
since $f_N$ increases up to $.534$ and stays positive thereafter.

If $m>1,n=1$, (10) gives
$\sum_{X\setminus *}(B(x)-310q(d+x))\le E(d)+310q(d)$, impossible.
The reflected case is identical. If both sizes exceed one, add the two
inequalities (10), using $Q/n\le\sum_X q(d+x)$ and
$Q/m\le\sum_Y q(d+y)$. The sum of $B-310q-E$ over the nondistinguished
near labels is at most $2(E(d)+310q(d))$, again impossible.
Therefore $m=n=1$. Only the distinguished pair can contribute negative
force in (7).

For each entry $t$ after the first row of the next table, **adjacent**
certifies

$$
 \inf_{0\le u\le t-.090} B(u)>
 \sup_{t\le z\le .541}\left(E(z)+310q(z)\right).                    \tag{11}
$$

If $d\ge t$ and there is an offset $0\le u\le t-.090$ other than the
distinguished label, keep its $B(u)$ in (8). All other far offsets together
contribute at worst $-310q(d)$ by (9) and (7). This contradicts (11).
Hence each existing adjacent gap is greater than $t-.090$.

### 4.3. Iterated bounds by depth

Each row bounds the six depth classes from above. The entries are in
thousandths and the last class includes all larger depths.

| Step | 1 | 2 | 3 | 4 | 5 | ≥6 |
|---|---:|---:|---:|---:|---:|---:|
| 0 | 534 | 534 | 534 | 534 | 534 | 534 |
| 1 | 441 | 398 | 379 | 367 | 360 | 355 |
| 2 | 410 | 365 | 344 | 333 | 326 | 321 |
| 3 | 402 | 357 | 337 | 326 | 320 | 316 |
| 4 | 401 | 355 | 336 | 325 | 319 | 316 |
| 5 | 400 | 355 | 335 | 325 | 319 | 316 |

Write $U_s$ for the preceding row in scaled units, extended constantly
for $s\ge6$. Consider a cut in class $r\le6$, oriented so the side with
fewer labels is on the left. Suppose its size is at least the proposed
new entry $t$. Use the first $r$ left labels and the first 240 right
labels, counting from the cut starting at zero. For $(i,j)\ne(0,0)$
their distance lies between

$$
 A_{ij}=t+(t-.090)({\bf1}_{i>0}+{\bf1}_{j>0}),\qquad
 C_{ij}=\sum_{s=r-i}^{r+j}U_s .
$$

The lower bound follows from (11). For classes 1 to 5, the labels used
lie before the middle for large $N$, giving the displayed upper bound by
addition of the corresponding gaps. For class 6 the actual depth may
exceed 6. The $i$ steps outward have depths at least $6-i,\ldots,5$
in increasing order, and the bounded number of steps inward all have
depth at least 6 for large $N$, even if the middle is crossed.
This proves the upper bound also in this case.

Since $A_{ij}\ge.542$, the smaller endpoint value of $f$ bounds it below
on the interval. For the distinguished pair use $f(t)$ by monotonicity
up to $.534$. **stage** checks for each of the 30 entries that

$$
 f(t)+\sum_{(i,j)\ne(0,0)}
 \min\{f(A_{ij}),f(C_{ij})\}>0,                                      \tag{12}
$$

with indices as above. The finite sum retains a positive margin for
the finite-$N$ kernel. All omitted cross pairs have nonnegative force.
This contradicts (7) and proves the table.

## 5. A quantitative lower bound at both ends

Work at the left end. Its one-label variations give
$\sum_{i>0} f_N(z_i)=0$ and $\sum_{i>0}h_N(z_i)\ge0$.
For $0\le u\le.255$ we have $h_N(u)+500 f_N(u)<-266$.
On $[0,.520]$ this combination is negative since $B>0$ and $f_N\le0$
(the latter also follows near zero from $h_N<0$ there). For $u\ge.520$
up to $D$ we have

$$
 h_N(u)+500 f_N(u)<530W_N(u),\qquad f_N(u)<1.06 W_N(u).              \tag{13}
$$

These are the last checks in **compact**, with the tail justified in §8.
If $d_1\le.255$, summing the first combination over $i>0$ gives at most
$-266+530(1/2+o(1))<0$ by (6), impossible. This step also excludes
a repeated first label.

Set $b=.316$ and $T_N(u)=1.06W_N(u)-f_N(u)\ge0$.
Suppose $d_1\le t=.292$ along a subsequence. Then $W_N(d_1)\ge W_N(t)$
and $f_N(d_1)\le f_N(t)$ by monotonicity on the relevant compact intervals.
Using the endpoint force balance and (6),

$$
 .530+o(1)\ \ge\ 1.06 W_N(0)+T_N(d_1)+\sum_{i\ge2}T_N(z_i).          \tag{14}
$$

The fifth label after the first one has coordinate at most
$.400+.355+.335+.325+.319<2$. Hence every fixed window $[2,M]$ is
covered for large $N$ by intervals $[z_i-b,z_i]$ from labels up to
$M+b$ with $i\ge 2$. Indeed the next gap is bounded by $b$ by §4.3,
and the other end escapes to infinity. For $x$ in such an interval
and in the window, monotonicity gives

$$
 T_N(z_i)\ge 1.06 W_N(x+b)-f_N(x).
$$

Integrate using the first label to the right of each $x$, so that a label
is used for length at most $b$. Nonnegativity of $T_N$ gives
$b\sum_{i\ge2} T_N(z_i)\ge\int_2^M(1.06 W_N(x+b)-f_N(x))\,dx$.
Let $N$ tend to infinity first, then $M$ to infinity. Since $P'=k$
and $P(+\infty)=0$, (14) implies

$$
 .530\ \ge\
 1.06\left[-k(.300)-k(.592)+P(2.616)/.316\right]
 -f(.292)+k(2)/.316.                                                \tag{15}
$$

The right side exceeds $.530$ by at least $.000248$ (**edge**).
Reflection gives the same lower bound for the other end.

## 6. Location of the maximum

### 6.1. Isolation down to .292 at a nonterminal gap

It remains to treat $.292\le d\le.316$. Assume at least two labels on
each side. First keep $a=.541-d$ and the notation of (10).
We show that every nondistinguished offset is greater than $.170$.
For near offsets the bounds now are

| Range | $B(u)>$ | $q(d+u)<$ | $E(d+u)<$ |
|---|---:|---:|---:|
| $[0,.170]$ | 270 | .327 | 57 |
| $[.170,.249]$ | 85 | .026 | 5 |

If $n=1$, (10) bounds the sum over $X\setminus *$ of $B-310q(d+\cdot)$
by $57+310\cdot.327=158.37$. Each term is positive and a term in the first
range exceeds $168.63$. The same holds with sides reversed.

If $m\ge n\ge2$, add (10) and its reflection. This time use disjointness
to bound the two rectangle terms together by $310Q/n\le310\sum_X q(d+x)$.
Thus, with the arguments of $E,q$ shifted by $d$,

$$
 \sum_{X\setminus *}(B-E-310q)+\sum_{Y\setminus *}(B-E)
 \le 2\cdot57+310\cdot .327=215.37.
$$

Each term in the first sum exceeds $71.94$ and each in the second exceeds
80. This is impossible for $m\ge3$. If $m=n=2$ and there is a
nondistinguished offset at most $.170$, orient it into $Y$. Its term exceeds
213, again impossible. This proves the exclusion.

Now **shrink** the near sets by taking $a=.534-d\le.242$ and recompute
$m,n,Q,P_X,P_Y$. Only these near pairs can contribute negatively.
For each nondistinguished near label, $-f_N(u)>.663$ since
$.170<u\le.242$, whereas $q(d+u)<.026$. Two such offsets together
give positive cross force because $d+2\cdot.170>.534$. Putting
$k_0=m+n-2$, we have $Q\le.327+.026 k_0$.

Use first derivatives alone. At the left distinguished label,
$\sum_{x\ne *} f_N(x)=\sum_y f_N(d+y)$. Write
$F_X=\sum_{x\notin X}(f_N(x))_+$, and similarly $F_Y$.
The scalar comparisons in **location** imply

$$
 \begin{aligned}
 F_X&\le1.94 P_X/n,\qquad F_Y\le1.94 P_Y/m,\\
 F_X&\le .90 Q\quad\text{if }n=1,
 \end{aligned}                                                      \tag{16}
$$

with the reflected last bound too. Indeed a positive $f_N(x)$ requires
$x>.533$. For $y\in Y$, $x+d+y\in[x+.292,x+.534]$ is on the decreasing
branch, so $f_N(x)<1.94 f_N(x+.534)\le1.94 f_N(x+d+y)$.
For the last bound use the first **two** opposite labels. The second offset
is at most $.400$ by §4.3, and the two cross forces sum to at least
$f_N(x+.316)+f_N(x+.716)>f_N(x)/.90$. These are distinct positive pairs
even when labels coincide. Their aggregate is bounded by $Q$.

Explicitly the left test for $m>1$ gives
$.663(m-1)<F_X+\sum_Y q(d+y)$ by discarding all other negative
same-side forces and all positive opposite-side forces.
If $m,n\ge2$, summing both tests and using (16) yields

$$
 .663 k_0 < .654+.026 k_0+.97(.327+.026 k_0),
$$

false for $k_0\ge2$. If $m>1,n=1$ the left test yields
$.663(m-1)<.327+.90(.327+.026(m-1))$, false for $m-1\ge1$.
Reflection handles the remaining case. Therefore $m=n=1$.
Together with §4 this proves that for any nonterminal gap of size
at least $.292$, **all cross forces except possibly the distinguished one
are positive**, and both adjacent gaps exceed $.534-d$.

### 6.2. Rows of compulsory positive forces

In a row of the cross-pair sum fix one left label and proceed through
the right labels in order of increasing distance. Suppose the initial
distance is at most $A$, and the subsequent increments are at most $b$
in the region used. Start at the first distance at least $.660$. Its
upper bound is $U=\max(A,.660+b)$. Given enough length on the right,
the next $J$ terms, counting that first one, contribute at least

$$
 L(U,b,J)=\sum_{j=0}^{J-1}\min\{f(.660),f(U+jb)\}
                                                                    \tag{17}
$$

up to $o(1)$ for the finite-$N$ kernel. This uses the single maximum of
$f$. The distances in (17) remain bounded independently of $N$. The index
of the first crossing need not be bounded.

Suppose both sides have at least seven labels. Orient the cut with the
physically longer side on the right, so its length tends to infinity.
For the first seven left labels, initial distances are at most the cut
bound $.316$ plus the successive outward bounds of depths at least
$6,5,\ldots,1$. Within any bounded distance to the right, gaps have depth
at least six for large $N$, so $b=.316$ works. The seven values of $U$ are

$$
 .976,\ .976,\ .976,\ 1.276,\ 1.611,\ 1.966,\ 2.366 .
$$

By **location**, summing (17) with $J=600$ gives at least $.329327$.
The distinguished pair has force greater than $-.327$ and all other
omitted terms are nonnegative by §6.1. This contradicts (7).
Hence a gap of size at least $.292$ has depth at most six.

### 6.3. Strict ordering toward the end

Consider a gap $d\ge.292$ of depth $r=2,\ldots,6$ with the nearer end
on the left. Denote its previous gap by $e$. Suppose $e\le d$.
We know $e>.534-d$ and $d<.400$, so both are in the increasing range
of $f_N$ and $f_N(e)\le f_N(d)$. At the left endpoint of $d$ the sum of
forces from distances to its left equals the corresponding sum to its right.

If $r\le5$, after the term $f_N(e)$ the left sum has at most three terms,
each at most $.01635$. On the right, in addition to $f_N(d)$, all terms
are positive and (17) gives at least
$L(1.015,.355,240)+o(1)\ge.054595+o(1)>3\cdot.01635$.
Here all required right-hand increments have depth at least two.
If $r=6$, we have $d\le.316$ and the distance to the second predecessor
is at most $.316+.325=.641$ since $e\le d$. Its force is below $.01329$.
There are three more predecessors. On the right we have at least
$L(.976,.316,600)+o(1)\ge.062463+o(1)>.01329+3\cdot.01635$
in addition to $f_N(d)$. These constants are checked by **location**.
Both cases contradict stationarity. Thus $e>d$.

By §5 both terminal gaps exceed the threshold. Following any
nonterminal gap above it toward the end now proves all finite-configuration
claims of §1.

## 7. A limiting comparison principle with no constraint on particle count

Consider either end along any sequence. By (1) and compact convergence,
$W_N(x)\asymp(1+x)^{-4/3}$ on $[0,D]$. Thus (6) bounds the number
of labels in every fixed compact set. Since $D\to\infty$ and gaps are
bounded, diagonal extraction of the ordered coordinates gives a locally
finite infinite array $\Lambda$ starting at 0, counting repetitions.
Its counting measure $\mu$ satisfies
$\int(1+x)^{-4/3}\,d\mu(x)<\infty$.

We need tightness of this **weighted** bound to pass energy comparisons
to the limit. Fix $m$ and insert $m$ test atoms at
$-a_j=-.300-jh_m$, $0\le j<m$, with $h_m=m^{-1/8}$.
By (5) applied $m$ times, their positive self-energy must cover their
interaction with the array, up to $o(1)$:

$$
 2\sum_{i,j}[-k_N(z_i+a_j)]\le
 \sum_{j,l} k_N(a_j-a_l)+o(1).
$$

All terms on the left are nonnegative. For fixed $m$ the ratio
$[-k_N(x+a_j)]/W_N(x)$ tends uniformly to 1 as $x\to\infty$ along
$0\le x\le D$, $N\to\infty$, by (1). Hence

$$
 \lim_{R\to\infty}\limsup_N \sum_{z_i>R} W_N(z_i)
 \le \frac{1}{2m}\sum_{j,l} k(a_j-a_l).
$$

The right side tends to zero. Indeed the sum divided by $m$ is the
trapezoidal sum $\sum_{j\in\mathbb Z}(1-|j|/m)_+ k(jh_m)$.
Replacing it by $h_m^{-1}\int_\mathbb R k=0$ costs
$O(h_m)+O(h_m^{-1}(mh_m)^{-1/3})$.
For the first term use the ordinary trapezoid error on each mesh interval
for the unweighted infinite sum, bounded in total after division by $h_m$
by $C h_m\int|k''|$. For the second use $|k(x)|\le C(1+|x|)^{-4/3}$
on the omitted tail and on the linear taper. Both errors vanish.

Thus $H_N$ at bounded arguments converges locally uniformly along the
subsequence to $H=k*\mu$, including convergence against finitely many
moving test atoms. Indeed distant summands are dominated by a fixed
multiple of $W_N$, and on compact sets one can use ordered convergence
with a cutoff avoiding limit atoms. For any finite signed change $\sigma$
which removes a submultiset of $\Lambda$ and inserts any finite multiset
in $\mathbb R$, carry it out on the corresponding labels at finite $N$.
Compensate its net mass by (5) and pass to the limit. We obtain

$$
 2\int H\,d\sigma+\iint k(x-y)\,d\sigma(x)d\sigma(y)\ge0.             \tag{18}
$$

For example $H(y)\ge-1/2$ everywhere and $H(x)\le1/2$ at each occupied
site. Equation (18) does not require the infinite total energy to exist.
A proof that all allowable edge limits select the same first gap would
suffice for universality. No such uniqueness is inferred here.

## 8. Arithmetic certificate and transfer to finite $N$

[verify.py](verify.py) uses integer interval arithmetic with outward
rounding on a grid of spacing $10^{-20}$. Machin's identity and alternating
arctangent series enclose $\pi$. The monotone cubic is bracketed by integer
bisection using both ends of that enclosure. Each compact inequality is
tested on closed intervals, bisected until the full interval passes. An
unresolved cell causes a failure. Only the finite row sums and explicitly
identified scalar inequalities are computer-assisted.

For completeness, the extension beyond 8 in the limiting kernel uses

$$
 0<\frac{z f(z)}{-k(z)}
 =\frac{2w p(w)}{3(1+w)^2(w^3+2w^2-w-6)}<4,\qquad
 0<-\frac{z h(z)}{f(z)}
 =\frac{q_2(w)}{3(1+w)^2p(w)}<4.
$$

For $z\ge8$ we have $w>25$. After clearing denominators, **tails**
checks positive coefficients in $w-25$. Integrating the logarithmic
derivatives bounds each ratio $F(z)/F(z+s)$ for $F=f,-k$ by
$(1+s/z)^4$ for $s\ge0$. This proves (9), (13), and the scalar comparisons
for (16) on the tail, using the endpoint multipliers in the script and
$h<0$. For (9) on the compact part $u\ge.520$, the shifted arguments are
above $.779$, so the worst shift is the largest. The same observation
applies to (16).

To make the quantifiers explicit, any failure of one of these strict
scalar comparisons along a sequence of minimizers would have a bounded
subsequence of arguments or a subsequence diverging to infinity. The
bounded case is excluded by compact convergence and the strict enclosures.
In the diverging case $D=o(N)$, so (1) gives $h_N/f_N\to0$,
$f_N/(-k_N)\to0$ and ratios of bounded translates of $f_N$ or $k_N$
tending to one. The inequalities then hold with room in their respective
ratios. Sign claims near the origin use oddness of $f_N$ and negative
curvature on a fixed neighborhood of zero. In (12) and (17) only boundedly
many terms on fixed compact sets are replaced by limiting values. Elsewhere
the sign and comparison tests are applied directly to the finite kernels.
There is no exchange of an uncontrolled growing sum with a pointwise limit.

The accompanying checks address the arithmetic. The analytic implications,
including (5), the multiplicity argument and (18), require expert review.
