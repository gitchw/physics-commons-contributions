# Rough one-dimensional bands and bulk eigenvector mass

## 1. Statement

Put $d(x,y)=\min_{j\in\mathbb Z}|x-y+jN|$ on the ring $\mathbb Z/N\mathbb Z$.
Let $S$ be symmetric and stochastic. Assume that for fixed $0<c\le C$,

$$
 \frac{c}{W}\mathbf 1_{\{d(x,y)\le W\}}
 \le S_{xy}\le
 \frac{C}{W}\mathbf 1_{\{d(x,y)\le W\}}.                         \tag{1}
$$

There is no regularity requirement on the individual entries. We use integer
$48\le W\le\lfloor N/2\rfloor$ in the proof. Rounding down a growing bandwidth
and truncating at the largest ring distance preserve (1) up to constants.
Indeed stochasticity forces the original bandwidth to be at most $CN$.
For a fixed power margin one can decrease its exponent slightly after this
change. All asymptotic conclusions are unaffected.

**Theorem A (deterministic).** For every profile (1), the polynomial
envelope [ER, (2.28)] satisfies the seven kernel and envelope inequalities
(i)–(vii) of Erdős–Riabov [ER, Definition 2.4]. These inequalities hold
in a fixed bounded bulk domain with arbitrarily small positive heights
$|\Im z|$, without a relation between $W^2$ and $N$. On the original
domain of [ER] with their bandwidth assumption this proves admissibility
as in Definition 2.5. The additional lower bound in [ER, (2.17)] and
the random local laws are only used in their stated regime (Section 4).

More precisely, for the following kernel bounds let

$$
 K_q=qS(I-qS)^{-1},\qquad
 t=|1-q|,\quad |q|\le1,\quad q\ne1 .
$$

Uniformly on this disk,

$$
 \max_{x,y}\left|(K_q)_{xy}-\frac{q}{N(1-q)}\right|
 \ \lesssim\ \frac{N}{W^2}.                                      \tag{2}
$$

If $t\ge a(W/N)^2$ for any fixed $a>0$, there are constants depending
only on $a,c,C$ such that, with $r=W/\sqrt t$,

$$
 |(K_q)_{xy}|\lesssim \frac{1}{W\sqrt t}e^{-c_1d(x,y)/r},           \tag{3}
$$

$$
 |(K_q)_{xy}-(K_q)_{xz}|
 \lesssim \frac{1+d(y,z)/W}{W}
 \left(e^{-c_1d(x,y)/r}+e^{-c_1d(x,z)/r}\right).                  \tag{4}
$$

The constants in (2) depend only on $c,C$. The part of (4) for neighboring
sites is important. The size estimate (3) alone loses a factor $t^{-1/2}$
there. Section 5 gives a matching order for the deterministic two-resolvent
term for macroscopic arcs when $W^2/N$ diverges arbitrarily slowly.

**Theorem B (probabilistic, partial answer to PC-14872).** Take exactly the
real symmetric ensemble of the question, with variance matrix (1), independent
centered upper triangle and uniformly subgaussian standardized in-band entries.
Suppose $W^2\ge N^{1+\zeta}$ for some **fixed** $\zeta>0$. Order eigenvalues
in increasing order. For each fixed $0<\rho<1/2$, $\xi>0$ and $D>0$, with
probability at least $1-N^{-D}$ for all sufficiently large $N$,

$$
 \max_{\rho N\le k\le(1-\rho)N}
 \ \sup_{Hu=\lambda_k u,\ \|u\|_2=1}
 \ \max_{I\ \mathrm{cyclic\ interval}}
 \left|\sum_{x\in I}|u(x)|^2-\frac{|I|}{N}\right|
 \le N^\xi \frac{\sqrt N}{W}.                                    \tag{5}
$$

This includes wrapped arcs and all lengths. For $\xi<\zeta/2$ the right
side vanishes. The new step for (5) is Theorem A. We use the random
matrix theorem of [ER] as stated. Its Proposition 2.8 treats particular
translation-invariant and block profiles. A general profile in (1) need
have neither symmetry. Section 6 makes clear where the power restriction
still enters. Section 7 gives a weighted variance formula for squared overlaps.

**Theorem C (mass on a bulk spectral subspace).** Retain Theorem B's
fixed power margin $W^2\ge N^{1+\zeta}$ and suppose also $W=o(N)$ and put $g=W^2/N$. Fix $0<\sigma<\zeta$, $0<\kappa<2$,
$0<\epsilon<1/2$ and $\xi>0$. For $|E|\le 2-\kappa$ and $N^\sigma\le b\le g$,
let $P_{E,b}$ project onto the eigenvalues in $[E-b/N,E+b/N]$.
For an arc $I$, let $A$ be its diagonal indicator minus $(|I|/N)$ times
the identity. With the same probability convention, simultaneously for
these $E,b$ and all arcs with $\epsilon N\le |I|\le (1-\epsilon)N$,

$$
 c_3\sqrt{b/g}\le \|P_{E,b} A P_{E,b}\|\le N^\xi\sqrt{b/g}.
$$

Here $c_3>0$ can depend on the fixed parameters. The upper bound holds for all arcs. Section 8 also gives a deterministic
leading term with a vanishing normalized error for the **squared
Hilbert–Schmidt norm** of this compression. The operator norm is the
largest absolute mass discrepancy among unit vectors in the subspace.
It tends to zero for $b/g\le N^{-\beta}$ for any fixed $\beta>0$
(take $\xi<\beta/2$). At $b=g$ some linear combination has order-one
discrepancy even though each bulk eigenvector satisfies (5). Section 9
proves the same two-sided norm bounds for consecutive sets of ranks and
gives matching bounds for the average squared off-diagonal overlap. This lower
bound concerns superpositions and gives no counterexample to PC-14872.

## 2. A local factorization with independent edge variables

Use $M=\lceil 6N/W\rceil$ consecutive cells around the ring, as equal in
size as possible. Their sizes $n_j$ lie between $W/8$ and $W/4$.
Write $j(x)$ for the cell of $x$ and $\partial(i,j)$ for distance on the
$M$-cycle. In particular $\partial(j(x),j(y))\lesssim 1+d(x,y)/W$ and
$d(x,y)\lesssim W(1+\partial(j(x),j(y)))$. In estimates below, a constant
number of cells always means a number independent of $W,N$.

Use site inner product $\langle v,u\rangle_W=W^{-1}\sum_x\bar v_x u_x$.
Write $u_x=p_{j(x)}+b_x$ with $p_j$ the cell average and $b$ of zero
sum on each cell. Set $m_j=n_j/W$ and use counting measure for edge
variables $g_j$ indexed by the oriented bonds $j\to j+1$.
Let $(Dp)_j=p_{j+1}-p_j$, $Tu=(Dp,b)$ and $L=I-S$.
Use the direct sum of edge space and the zero-cell-sum spaces, with norm

$$
 \|(g,b)\|^2=\sum_j|g_j|^2+\|b\|_W^2 .
$$

There is a self-adjoint operator $B$ on this **whole** space such that

$$
 \langle v,Lu\rangle_W=\langle Tv,BTu\rangle,\qquad
 c_0 I\le B\le C_0 I,\qquad B_{ij}=0\quad(\partial(i,j)>R) .       \tag{6}
$$

Here a block comprises an edge and the internal space of its initial cell,
and $R,c_0,C_0$ are fixed. To construct its quadratic form, take each
unordered pair $\{x,y\}$ with $0<d(x,y)\le W$ once. Orient the pair and
use a shortest site arc from $x$ to $y$, breaking ties arbitrarily.
Sum the corresponding signed edge variables at the cell boundaries crossed,
writing the sum as $G_{xy}$. Use the form

$$
 \frac1W\sum_{\{x,y\}} S_{xy}|G_{xy}+b_y-b_x|^2 .                  \tag{7}
$$

Substitution of $g=Dp$ gives the Dirichlet form, hence (6) by polarization.
Each arc crosses a bounded number of cell boundaries. Each edge is used
by at most $O(W^2)$ pairs, since their endpoints are within $W$ of
the boundary. These facts, (1) and stochasticity give the upper bound
and finite range. All pairs in one cell take the internal arc. Their
contribution is at least $c W^{-2}\sum_j n_j\sum_{x\in j}|b_x|^2$.
Between two neighboring cells all pairs interact and the shortest arc
uses their common edge. Replacing weights by the lower bound in (1),
the cross terms against that edge vanish by zero cell sums. This gives
at least $c W^{-2}\sum_j n_j n_{j+1}|g_j|^2$ in addition. In particular
coercivity holds even for edge data with nonzero circulation.

Consequently

$$
 \|(B^{-1})_{ij}\|_{\mathrm{op}}\lesssim e^{-c_2\partial(i,j)} .   \tag{8}
$$

Indeed expand the inverse as $C_0^{-1}\sum_{l\ge0}(I-B/C_0)^l$.
The power of order $l$ has range $lR$ and norm at most $(1-c_0/C_0)^l$.
No bound on the dimension of a cell is needed.

We will also use $\operatorname{spec}(S)\subset[-1+\gamma,1]$ with
$\gamma>0$ uniform. The within-cell averaging projection $Q$ satisfies
$S\ge\epsilon Q$ **entrywise** for small fixed $\epsilon>0$ by (1).
Then $(S-\epsilon Q)/(1-\epsilon)$ is symmetric stochastic and has norm
at most one, which gives the assertion. By (6) constants are the full
kernel of $L$.

## 3. Proof of the kernel estimates

### Away from the pole

For $t\ge1/8$, the spectral inclusion above and compactness give
$\|(I-qS)^{-1}\|\lesssim 1$. For a source site $y$, set
$\omega_j=\exp(\alpha\partial(j,j(y)))$ and let $\omega$ act by cell
multiplication. The absolute row and column sums of
$\omega S\omega^{-1}-S$ are $O(\alpha)$ by finite range. Thus for
small fixed $\alpha$ the conjugated inverse is bounded as well. For
$u=K_q e_y$ we get $\|\omega u\|_W\lesssim 1/W$ since $S e_y$ has this
bound and is supported near $y$. The equation $u=q(S e_y+Su)$ gives
$|u_x|\lesssim \omega_{j(x)}^{-1}/W$ by Cauchy–Schwarz and (1).
This proves (3)–(4) here, and (2) follows by subtracting the constant
term, whose size is $O(1/N)$.

### Near the pole, before the scale reaches the ring

Suppose $t<1/8$. Set $\lambda=q^{-1}-1$, $h=|\lambda|^{-1/2}$, so
$h\asymp t^{-1/2}$ and $h>1$. The equation for a column becomes

$$
 (L+\lambda)u=f,\qquad f=S e_y .                                 \tag{9}
$$

Since $|1+\lambda|\ge1$, $\Re\lambda\ge-|\lambda|^2/2$. Rotation by
$e^{-i\arg(\lambda)/2}$ and (6) give

$$
 |\langle v,(L+\lambda)v\rangle_W|\gtrsim
 E_h(v)^2,\qquad E_h(v)^2=\|Tv\|^2+h^{-2}\|v\|_W^2 .               \tag{10}
$$

First let $h\le M$ and put $\omega_j=\exp(\alpha\partial(j,j(y))/h)$.
Estimate (10) holds also for $\omega(L+\lambda)\omega^{-1}$. Indeed
on an interacting pair the weight ratio differs from one by $O(\alpha/h)$.
In the polarized Dirichlet form for
$\langle \omega v,L\omega^{-1}v\rangle_W$, factor out the weights at
one endpoint from each difference. They cancel in the product. The change
in the form is bounded, using stochasticity and Cauchy–Schwarz, by

$$
 C\left(\frac{\alpha}{h}\|Tv\|\|v\|_W+
         \frac{\alpha^2}{h^2}\|v\|_W^2\right).
$$

Take $\alpha$ small enough to absorb this error. For the cell means of
any $v$ we have

$$
 \max_j |p_j(v)|\lesssim h^{-1/2}\|v\|_W+\sqrt h\,\|Dp(v)\|_2
 \lesssim \sqrt h\, E_h(v).
$$

Average over $\lfloor h\rfloor$ successive cells starting at $j$ and
telescope the differences to obtain the first inequality. Since $f$
is supported in a bounded number of cells near $y$, with
$\|\omega f\|_W\lesssim 1/W$, it follows that
$|\langle v,\omega f\rangle_W|\lesssim \sqrt h\,E_h(v)/W$.
Apply this with $v=\omega u$. The conjugated estimate gives

$$
 E_h(\omega u)\lesssim\sqrt h/W,\qquad
 \max_j \omega_j |p_j|\lesssim h/W,\qquad
 \|\omega Tu\|\lesssim\sqrt h/W.                                 \tag{11}
$$

For the last estimate use the product rule for $D$, costing
$O(\alpha/h)\|\omega u\|_W$ in addition to $\|T(\omega u)\|$.

Write $BTu=(J,F)$ and $f^\perp=f-Qf$. Testing (9) on cell constants
and then on internal vectors yields

$$
 J_{j-1}-J_j=W^{-1}\sum_{x\in j} f_x-\lambda m_jp_j,\qquad
 F=f^\perp-\lambda b.                                             \tag{12}
$$

By finite range and (11), $\|\omega J\|_2\lesssim\sqrt h/W$. In the
next $\lfloor h\rfloor$ edges starting at $j$, one edge has
$|J|\lesssim 1/(W\omega_j)$, since weights are comparable there.
The total variation from this edge back to $j$ is bounded by the same
order. Indeed the source term has total absolute sum $1/W$ and
can enter this segment only if $\omega_j\lesssim1$. The mass term is
at most $O(1/(h W\omega_j))$ per cell by (11).
Also $\|\omega F\|_W\lesssim 1/W$ by (11)–(12).
Applying (8) with $\alpha<c_2/2$ therefore gives

$$
 |p_{j+1}-p_j|+\|b\mathbf 1_j\|_W\lesssim 1/(W\omega_j) .           \tag{13}
$$

Here $\mathbf 1_j$ denotes the cell indicator. To get a site estimate
use $(1+\lambda)u_x=f_x+\sum_z S_{xz}u_z$, subtracting
$(1+\lambda)p_{j(x)}$ on both sides. The neighboring means differ
from $p_{j(x)}$ by $O(1/(W\omega_{j(x)}))$ by (13), and the internal
parts obey the same bound after averaging by $S$, by (1) and
Cauchy–Schwarz. The source and $\lambda p_{j(x)}$ also satisfy this
bound. Thus $|b_x|\lesssim 1/(W\omega_{j(x)})$.

Together with (11) this gives (3). For two sites separated by at most
$Wh$, the weights along a shortest arc are comparable. Sum (13) along
the arc and use the site estimate at both ends. For larger separations
use (3) at both ends. Since $K_q$ is symmetric under transpose, these
column estimates give (4) in the stated row form. Finally $h\le M$
implies $h/W+1/(Nt)\lesssim N/W^2$, proving (2) in this case.

### Beyond the ring scale

For $h>M$ replace $f$ by $f_0=f-N^{-1}\mathbf 1$ in (9). The new
solution is $u_0=u-(N\lambda)^{-1}\mathbf 1$ and has mean zero. Its
cell means have weighted sum zero. Telescoping around the ring gives
$\max_j |p_j(u_0)|\le\sqrt M\,\|Dp(u_0)\|_2$. Since the constant
part of $f_0$ pairs to zero, (10) gives $E_h(u_0)\lesssim\sqrt M/W$,
exactly as for the local source bound above. Thus the maximum cell mean
is $O(M/W)$. Equations (12) now hold for $u_0,f_0$. The current has
norm $O(\sqrt M/W)$ and total variation $O(1/W+|\lambda|M^2/W)=O(1/W)$.
Averaging over all edges gives $\max|J_j|\lesssim1/W$. Applying (8)
and the same site argument gives (13) and the site bound with weight
one. In particular $\max |(u_0)_x|\lesssim M/W$, proving (2).
If also $t\ge a(W/N)^2$, then $h\asymp_a M$, the subtracted constant
has size $O_a(M/W)$ and the exponentials in (3)–(4) are bounded below
by positive constants depending on $a$. This proves both estimates
by telescoping, completing the proof of (2)–(4).

## 4. Verifying all the admissibility conditions

Keep the fixed upper bound $|z|\le C_{\rm bulk}$ and fixed phase
separation $|(m_{\rm sc}(z)/|m_{\rm sc}(z)|)^2-1|\ge\kappa>0$ in
[ER, (2.9)]. For the seven inequalities below we allow $0<|\Im z|$
with no lower cutoff. For spectral parameters $z_1,z_2$ in the same
half-plane let $m_i=m_{\rm sc}(z_i)$ be the semicircle transform with
$\Im m_i$ of the same sign as $\Im z_i$. Put $\eta=\min_i|\Im z_i|$
and $\ell=\min(W/\sqrt\eta,N)$.

**Height restriction for the probabilistic input.** The monotonicities
of $\ell$ and $\ell\eta$ in [ER, (2.17)] persist, but its separate lower
bound has the precise range

$$
 1\le\ell\eta=\min(W\sqrt\eta,N\eta)
 \quad\Longleftrightarrow\quad \eta\ge\max(W^{-2},N^{-1}).
$$

In particular this lower bound fails below $1/N$. The proof of (i)–(vii)
does not use it. Whenever invoking a probabilistic local law we impose both
$W^2\ge N^{1+\zeta}$ and $\eta\ge N^{-1+\delta_0}$ with fixed positive
exponents as in [ER], so the full (2.17) holds there.

For fixed large $D_0\ge 8$ take

$$
 U_\eta(x,y)=\frac{1}{\ell\eta}(1+d(x,y)/\ell)^{-D_0}.
$$

This is [ER, Example 2.6]. All constants below may also depend on
$D_0$ and the fixed bulk domain. We check each part of Definition 2.4.

* **(i), (vi), (vii).** In [ER, (2.10)] the two kernels are
  $\Theta=K_{m_1\overline{m_2}}$ and $\Xi=K_{m_1 m_2}$.
  On the bulk domain $|m_i|\asymp 1$, $1-|m_i|^2\asymp|\Im z_i|$,
  and each argument stays a fixed distance from $\pi\mathbb Z$.
  These follow from $m_i+m_i^{-1}=-z_i$ and the phase cutoff in (2.9).
  Thus $|1-m_1m_2|\gtrsim1$ by the same-half-plane convention, and
  $|1-m_1\overline{m_2}|\gtrsim\eta$.
  Formula (3) gives $|\Xi_{xy}|\lesssim U_1(x,y)$.
  For $\eta\ge c_*(W/N)^2$ with fixed small $c_*>0$ we have
  $\ell\asymp W/\sqrt\eta$ and $r\lesssim\ell$ for $\Theta$.
  Equation (3) gives $|\Theta_{xy}|\lesssim U_\eta(x,y)$.
  In (4) use $\ell^2\eta\asymp W^2$ and exponential decay to get

$$
 |\Theta_{xy}-\Theta_{xz}|\lesssim
 \min\left(1,\frac{d(y,z)+W}{\ell}\right)
 [U_\eta(x,y)+U_\eta(x,z)] .
$$

  The cap follows from the size estimate. This is (2.26). Formula (2)
  is exactly the needed (2.27) since $K_q\mathbf 1=q(1-q)^{-1}\mathbf 1$.
  For $\eta<c_*(W/N)^2$ it also gives the remaining bound
  $|\Theta_{xy}|\lesssim N/W^2+1/(N\eta)\lesssim U_\eta(x,y)$.

* **(ii), (iii).** Summation gives row bound $O(1/\eta)$, the maximum
  is $1/(\ell\eta)$, and the minimum is bounded below by a fixed inverse
  power of $N$ (increase the exponent in [ER, (2.20)] if needed).
  When $\ell=N$ all entries are comparable to $1/(N\eta)$.
  Monotonicity follows because $\ell$ decreases and $\ell\eta$ increases
  with $\eta$.

* **(iv), (v).** For clarity, let $l=\ell_2\le L'=\ell_1$ when
  $\eta_1\le\eta_2$, and $f_s(d)=(1+d/s)^{-p}$ with $p=D_0/2$.
  The triangle inequality gives
  $f_l(d(x,a)) f_{L'}(d(a,y))\le f_{L'}(d(x,y))$,
  proving (2.23) after squaring and restoring normalization.
  For the other two inequalities it suffices, upon canceling the scalar
  factors in (2.24)–(2.25), to prove for $s=l,L'$ and $b=0,1$,

$$
 \sum_a \min(1,(d(x,a)+W)/L')^b f_l(d(x,a)) f_s(d(a,y))
 \lesssim l(l/L')^b f_{L'}(d(x,y)).                               \tag{14}
$$

  Write $R'=d(x,y)$. If $R'\le L'$, or on the part where
  $d(a,y)\ge R'/2$, the second kernel is $O(f_{L'}(R'))$.
  Sum the zeroth or first moment of $f_l$, using $W\lesssim l$.
  Otherwise $R'>L'$ and $d(x,a)>R'/2$. The first kernel is at most
  $C(l/L')^p f_{L'}(R')$. Bound the weight by one and sum the second
  kernel at cost $O(L')$. This proves (14) since $p\ge2$ and the
  first moment is finite for $p>2$.

This completes Theorem A. In particular, the constants in (i)–(vii)
have no dependence on a power margin.

## 5. Size of the deterministic term at an arbitrarily small margin

Here $\langle\cdot,\cdot\rangle$ and traces are **unnormalized** on sites.
Write $g=W^2/N$. Let $a=\mathbf 1_I-(|I|/N)\mathbf 1$, $A=\operatorname{diag}a$,
$z=E+i\eta$ with $|E|\le2-\kappa$ and $0<\eta\le1$, and $m=m_{\rm sc}(z)$.
For $R_q=q(I-qS)^{-1}$ define

$$
 B_\eta(a)=\frac{\eta^2}{2}
 \left(\langle a,R_{|m|^2}a\rangle-\Re\langle a,R_{m^2}a\rangle\right).
                                                                    \tag{15}
$$

This is the deterministic expression for the product of two imaginary
parts from [ER, (3.4)] by taking the four sign choices in
$\Im G=(G-G^*)/(2i)$. Formula (15) is meaningful whether or not a local
law is available. Let $L^\dagger$ be the inverse on the orthogonal complement
of the constants, extended by zero. Then

$$
 B_\eta(a)=\frac{\eta^2}{2}\langle a,L^\dagger a\rangle+
 O_\kappa\!\left(\eta^2 N[1+\eta(N/W)^4]\right),\qquad
 |B_\eta(a)|\lesssim_\kappa \frac{(N\eta)^2}{g}.                   \tag{16}
$$

Indeed (6) and the zero-mean telescoping bound in Section 3 imply
$\|L^\dagger\|\lesssim (N/W)^2$.
On that subspace $R_{|m|^2}=(L+(|m|^{-2}-1)I)^{-1}$ with
$|m|^{-2}-1=O_\kappa(\eta)$ positive. Use the resolvent identity once
for the expansion and the norm bound directly for the inequality.
The same-sign $R_{m^2}$ has bounded norm by the spectral inclusion
and bulk phase separation. Also $\|a\|_2^2\le N$.

If $|I|/N$ stays in $[\epsilon,1-\epsilon]$, then

$$
 \langle a,L^\dagger a\rangle\asymp_\epsilon N(N/W)^2 .
$$

For the lower bound test with $v_x=e^{2\pi i x/N}$. The finite geometric
sum gives $|\langle v,a\rangle|=|\sin(\pi |I|/N)|/\sin(\pi/N)\gtrsim_\epsilon N$.
By (1) and stochasticity $\langle v,Lv\rangle\lesssim N(W/N)^2$.
Apply Cauchy–Schwarz on the mean-zero subspace.
Consequently if $W=o(N)$, $g\to\infty$ and $\eta=b/N$ with
$1\le b=o(\sqrt g)$, the deterministic term is of order $b^2/g$ and
tends to zero, uniformly on the bulk. This includes logarithmic margins.
For arcs approaching full length the upper bound still holds.

To see the remaining probabilistic issue explicitly, set $G=(H-z)^{-1}$ and

$$
 X_\eta(a)=\eta^2\operatorname{Tr}[(\Im G)A(\Im G)A].
$$

At $E=\lambda_k$ spectral expansion gives
$|\langle u_k,A u_k\rangle|^2\le X_\eta(a)$, since the expansion is a sum
of nonnegative multiples of $|\langle u_i,A u_j\rangle|^2$ with coefficient
one at $(k,k)$. At the above scales it would suffice to show
$(X_\eta(a)-B_\eta(a))_+=o_{\mathbb P}(1)$ at this **random** energy on
the bulk event. Equation (16) controls only $B_\eta$, and we do not
assume such a fluctuation estimate for slowly growing $g$.

## 6. Real matrices, a two-resolvent asymptotic and the rank statement

First the deterministic bulk ranks lie in a compact energy bulk with very
high probability. Here is a justification for completeness. For each fixed
moment order $s$, expand $N^{-1}\mathbb E\operatorname{Tr}H^s$ over closed
walks. Every distinct unordered edge must occur at least twice for a nonzero
term. A pattern on $v$ vertices has at most $N(2W+1)^{v-1}$ labelings by
a spanning tree, and each contribution before normalization is
$O_s(W^{-s/2})$ by the uniform moments. Thus only $v=1+s/2$ can survive
as $W\to\infty$. These are trees traversed twice. For each such pattern
the unrestricted sum of products of edge variances equals $N$ by removing
leaves. Identifications of two vertices cost $O_s(N/W)$ in this sum by
the same labeling count with at least one vertex lost. Tree tours in order
of discovery are counted by Dyck paths (a first traversal opens an edge
and its return closes it), giving the semicircle moments. Tightness from
the second moment, bounded higher moments and determinacy of the compactly
supported limit give weak convergence of the expected empirical law.

For any fixed energy, changing a single independent group
$(H_{ij})_{j\ge i}$ changes the matrix by rank at most two. By interlacing,
the empirical distribution function changes by at most $2/N$. The bounded
differences inequality thus gives tails at most $2\exp(-Nu^2/2)$ at fixed
deviation $u>0$. Choose $\kappa>0$ so that the two semicircle tails outside
$[-2+2\kappa,2-2\kappa]$ each have mass less than $\rho/4$. Applying the
bound at both endpoints puts all the ranks in (5) inside this interval
except with exponentially small probability. This argument only requires
$W\to\infty$.

We now use [ER, Theorem 3.4, (3.20)] in the case of two traceless
observables. This gives the basis-independent argument behind their
Corollary 3.5(ii) and also gives a mesoscopic asymptotic here.
Their (2.1) holds by the fixed $\zeta$ hypothesis, (2.2)–(2.4) follow
from (1), stochasticity and subgaussianity, and Theorem A supplies
admissibility. Entries outside the band can be represented by zero times
independent standardized variables. The real case is explicitly included
in Theorem 3.4. For diagonal inputs the self-energy in (3.4) acts as $S$
on the diagonal also in this case, by independence and centering
(see [ER, Section 14]).

Fix small $0<\delta<\zeta/2$, put $b=N^\delta$, $\eta=b/N$ and use a
deterministic energy grid in $[-2+\kappa,2-\kappa]$ of mesh at most $\eta$
with $O(1/\eta)$ points. This is inside (2.9) with any sufficiently small
fixed lower-cutoff exponent less than $\delta$, adjusting the bulk phase
cutoff if necessary. We have $\eta\le(W/N)^2$. The observable norm of $A$
in [ER, (3.8)] is at most $N$, using all coefficients one by stochasticity.
For each grid energy, interval and choice $z_i=E\pm i\eta$, set
$q=m_{\rm sc}(z_1)m_{\rm sc}(z_2)$. Equation (3.20) bounds

$$
 \left|\operatorname{Tr}(G(z_1)A G(z_2)A)-\langle a,R_q a\rangle\right|
 \le N^\tau (N\eta)^{-2}(N\sqrt\eta/W)^2 N^2
$$

with very high probability for each fixed small $\tau>0$. The spectral
parameters satisfy the comparability condition with ratio one. The bound
is simultaneous by a polynomial union bound over the grid, four signs
and at most $N^2+2$ arcs, using the arbitrary probability exponent in
[ER, (1.9)]. Equivalently, a violation of uniformity in deterministic
tests would give a deterministic sequence of worst tests. Taking imaginary
parts in both slots gives

$$
 |X_\eta(a)-B_\eta(a)|\le N^\tau b/g .                              \tag{17}
$$

For $\tau<\delta$, $W=o(N)$ and lengths in $[\epsilon N,(1-\epsilon)N]$,
this proves, uniformly on the grid and those arcs, with very high probability,

$$
 X_\eta(a)=(1+o(1))\frac{\eta^2}{2}\langle a,L^\dagger a\rangle.     \tag{18}
$$

Indeed the relative errors from (16) and (17) are bounded by a constant
times $(W/N)^2+b/g+N^\tau/b$. This concerns a sum of squared eigenvector
overlaps. It supplies no lower bound for a single eigenvector's discrepancy.

For **all** intervals, (16)–(17) imply $X_\eta(a)\lesssim b^2/g$.
For any unit vector $u$ and grid point $E$, put $Y=\eta\Im G$.
The Hilbert–Schmidt norm of $Y^{1/2} A Y^{1/2}$ is $\sqrt{X_\eta(a)}$.
Since $Y^{-1}=I+(H-E)^2/\eta^2$, we have

$$
 |\langle u,A u\rangle|
 \le \sqrt{X_\eta(a)}\left(1+\|(H-E)u\|_2^2/\eta^2\right).           \tag{19}
$$

Choose the closest grid point to the eigenvalue. The factor in parentheses
is at most two, including for arbitrary vectors in a repeated eigenspace.
This also bounds any normalized approximate eigenvector with residual
at most $\eta$ at an energy in $[-2+2\kappa,2-2\kappa]$, with factor at
most five. Choose $\delta<\xi$ as well and absorb fixed constants for
large $N$. Together with rank confinement this proves (5).

Both the fixed bandwidth exponent in [ER, (2.1)] and the fixed loss in
(17) matter. In particular the estimate cannot be applied with
$\delta,\zeta,\tau$ varying to zero. The general conclusion in probability
when $g$ grows more slowly than every power remains open here.

## 7. A positive weighted variance for rough profiles

There is a more local description of the coefficient in (18). In particular
it can be computed from the cell operator, without inverting the nearly
singular $L$. Put $T_0=N/W$ and number cells in cyclic order starting at any
cut. Set

$$
 F_j=N^{-1}\sum_{i=1}^j\sum_{x\in i} a_x,\qquad
 V_S(a)=\frac1{T_0}\min_{z\in\mathbb R}
           \sum_{j=1}^M w_j(z-F_j)^2 .
$$

There are positive weights $w_j\asymp1$ depending on the profile and the
partition alone for which, uniformly for the interval vectors above,

$$
 \frac{\langle a,L^\dagger a\rangle}{N T_0^2}
   = V_S(a)+O(1/T_0).                                             \tag{20}
$$

To construct them, let $C_e$ be the edge-edge compression of $B^{-1}$
and let $r_j=\sum_i (C_e)_{ji}$. These row sums are bounded by (8).
For any consecutive group $U$ of cells,

$$
 \sum_{j\in U}r_j
 = \langle\mathbf 1_U,C_e\mathbf 1_U\rangle+O(1)
 \ge C_0^{-1}|U|-O(1).
$$

Indeed the cross-boundary sum is bounded by (8), since at distance
$k$ at most $O(k)$ ordered pairs cross from $U$ to its complement.
Choose a sufficiently large fixed integer $K$ and group the cells into
consecutive sets of sizes between $K$ and $2K$, using the whole ring if
$M<K$. For that exceptional group the cross term is zero. Take $w_j$ to
be the average of $r_i$ on the group containing $j$. This ensures both
bounds even if individual row sums have no fixed sign.

To prove (20), use the adjoint of $T$ for the inner products in Section 2.
We have the exact dual identity

$$
 W^{-1}\langle a,L^\dagger a\rangle
  =\min_{T^*v=a}\langle v,B^{-1}v\rangle .
$$

In fact $v_*=BTL^\dagger a$ is feasible by (6) and every feasible
difference is orthogonal to $B^{-1}v_*$. All data here are real.
By (12) at zero mass, the feasible vectors are precisely
$v=(J,a-Qa)$, $J_j=T_0(z-F_j)$ for a free constant $z$. This follows by
summing $J_{j-1}-J_j=W^{-1}\sum_{x\in j}a_x$ from the cut. The minimizing
$z$ is bounded uniformly by coercivity and the trial $z=0$, since
$|F_j|\le1$, $M\asymp T_0$ and $\|a-Qa\|_W\le\sqrt{T_0}$.
The weighted scalar minimum also has a bounded minimizer.

For bounded $z$ the internal component and the cross term together cost
$O(T_0^2)$ in the dual objective by (6). Moreover $|J_j|\lesssim T_0$,
$|J_j-J_i|\lesssim\partial(i,j)$, as follows from the cell sizes and the
zero total of $a$. Hence

$$
 \langle J,C_e J\rangle
 =\sum_j r_j J_j^2-\frac12\sum_{i,j}(C_e)_{ij}(J_i-J_j)^2
 =\sum_j w_j J_j^2+O(T_0^2).
$$

The double sum is $O(M)$ by (8), and replacing $r_j$ by its group mean
uses only the $O_K(T_0)$ oscillation of $J_j^2$ in a group. Minimizing
and dividing by $T_0^3$ proves (20).

For $W=o(N)$ and $g\to\infty$, (16) and (20) give
$g B_\eta(a)/b^2=V_S(a)/2+O_\kappa(T_0^{-1}+b/g)$ for $\eta=b/N$,
$1\le b=o(\sqrt g)$. In the fixed-power regime of Section 6, (17) gives
the following **random** estimate with very high probability for all arcs
and all $E\in[-2+\kappa,2-\kappa]$,

$$
 \left|\frac{g}{b^2}X_\eta(a)-\frac12 V_S(a)\right|
 \lesssim_\kappa T_0^{-1}+b/g+N^\tau/b+N^{-1}.                    \tag{21}
$$

For the continuum assertion choose mesh at most $\eta/N$ in Section 6,
still of polynomial cardinality. Each spectral weight
$\eta^2/((\lambda_i-E)^2+\eta^2)$ has logarithmic derivative in $E$
bounded by $1/\eta$. Thus nonnegative summands in $X_\eta$ change by
factors between $e^{-2/N}$ and $e^{2/N}$ from a grid point within
$\eta/N$. The grid bound $X_\eta\lesssim b^2/g$ proves (21) and extends
(18) to the same continuum. The weights encode the variance profile.
The random quantity in (21) still sums overlaps over a spectral window.

## 8. Sharp spectral windows and the size of the compression

Assume the hypotheses of Theorem C. Write $\eta=b/N$, $D_E=\sqrt{4-E^2}$
and $J=[-1,1]$. Let $(\ell_j,v_j)$ be an orthonormal spectral resolution
of $L=I-S$ on the mean-zero subspace, in the ordinary site inner product.
Define

$$
 d_j=\frac{|\langle v_j,a\rangle|^2}{NT_0^2\ell_j},\qquad
 s_j=\frac{\eta}{D_E\ell_j},\qquad
 K(x,y)=\frac{1}{2\pi^2}\sum_j\frac{d_j}{1+s_j^2(x-y)^2}.
$$

Here $a$ is the diagonal of $A$, $T_0=N/W$, and all $d_j$ and $s_j$ are
nonnegative. Section 5 gives $\ell_j\gtrsim T_0^{-2}$ and $\sum_j d_j\lesssim1$.
Thus $s_j\lesssim_\kappa b/g\le C_\kappa$. For arcs with the length
restriction in Theorem C, $\sum_j d_j\gtrsim_\epsilon1$. In particular
$K$ is then bounded below on $J^2$ by a positive constant.

We will prove the following estimate uniformly in the parameters of
Theorem C, including **all** arc lengths, with very high probability,

$$
 \frac{g}{b^2}\|P_{E,b} A P_{E,b}\|_{\rm HS}^2
 =\int_{J^2} K(x,y)\,dx\,dy
   +O_\kappa(T_0^{-2}+N^{-\sigma/6}).                              \tag{22}
$$

Here the implicit constant can also depend on the fixed model parameters
and $\sigma$. When $b/g\to0$, (20) shows that the right side is
$2V_S(a)/\pi^2+O_\kappa((b/g)^2+T_0^{-1}+N^{-\sigma/6})$.
At $b=g$ the full dependence on $s_j$ is retained.

### Two spectral parameters

Put $x_i=(\lambda_i-E)/\eta$ and introduce the positive measure

$$
 \mu=\frac{g}{b^2}\sum_{i,k}|\langle u_i,A u_k\rangle|^2
                      \delta_{(x_i,x_k)} .
$$

Its mass on $J^2$ is the left side of (22). Take $t=N^{-\sigma/3}$,
$p_t(x)=t/(\pi(x^2+t^2))$ and $z_x=E+\eta x+i t\eta$.
For $|x|,|y|\le2$, its convolution with $p_t$ in both variables is

$$
 \mu_t(x,y)=\frac{1}{\pi^2 N T_0^2}
       \operatorname{Tr}[(\Im G(z_x))A(\Im G(z_y))A].               \tag{23}
$$

This normalization uses $p_t(x-x_i)=(\eta/\pi)\Im(\lambda_i-z_x)^{-1}$.
Apply [ER, (3.20)] to the four sign choices as in Section 6. Indeed
$t\eta\ge N^{-1+2\sigma/3}$, $t\eta\le(W/N)^2$, the heights have ratio
one, and $\eta\le T_0^{-2}=o(1)$ keeps both energy arguments in a compact
bulk. With $q_-=m_{\rm sc}(z_x)\overline{m_{\rm sc}(z_y)}$ and
$q_+=m_{\rm sc}(z_x)m_{\rm sc}(z_y)$, the result is

$$
 \mu_t(x,y)=
 \frac{\Re\langle a,(R_{q_-}-R_{q_+})a\rangle}{2\pi^2 N T_0^2}
 +O\left(\frac{N^{\sigma/6}}{tb}\right).                           \tag{24}
$$

In fact the error in the unnormalized trace is at most
$N^{\sigma/6}(Nt\eta)^{-2}(N\sqrt{t\eta}/W)^2 N^2$.
The same estimates apply with $t=1$.

The $q_+$ contribution after normalization is $O_\kappa(T_0^{-2})$ by
the same-sign bound from Section 5. At $E+i0$ the upper boundary value
of $m_{\rm sc}$ has modulus one and logarithmic derivative $i/D_E$.
Taylor expansion on this branch, uniform on the compact bulk, gives

$$
 q_-^{-1}-1=\frac{\eta}{D_E}(2t-i(x-y))+O_\kappa(\eta^2).
$$

On eigenmode $j$, the coefficient of $d_j$ from $R_{q_-}$, apart from
$1/(2\pi^2)$ and taking the real part, is therefore

$$
 \frac{\ell_j}{\ell_j+q_-^{-1}-1}
 = \frac{1}{1-i s_j(x-y)} + O_\kappa(t+T_0^{-2}).
$$

Indeed $\eta^2/\ell_j\lesssim T_0^{-2}$, and the real part of
$1+2ts_j-i s_j(x-y)$ is at least one. Summing and using (24) yields

$$
 \sup_{|x|,|y|\le2}|\mu_t(x,y)-K(x,y)|
   \lesssim_\kappa T_0^{-2}+N^{-\sigma/3}.                          \tag{25}
$$

For $t=1$ we only need the resulting bound
$\int(1+x^2)^{-1}(1+y^2)^{-1}\,d\mu(x,y)=\pi^2\mu_1(0,0)\lesssim1$.

### Removing the smoothing, including endpoint atoms

Let $h=\sqrt t$ and $J_\pm=[-1\mp h,1\pm h]$ (the plus choice enlarges
the interval). Set $f_\pm=p_t*\mathbf 1_{J_\pm}$. For $x\in J$ we have
$f_+(x)\ge1-Ct/h$ by the Cauchy tail bound. On the entire line
$f_-(x)\lesssim 1/(1+x^2)$, and outside $J$ even
$f_-(x)\lesssim(t/h)/(1+x^2)$. The latter follows by integrating the
tail beyond $h$ for $|x|\le2$ and bounding the kernel directly for
$|x|>2$. Hence positivity and the preceding weighted integral imply

$$
 \int_{J_-^2}\mu_t(x,y)\,dx\,dy-O(t/h)
 \le\mu(J^2)\le
 (1-Ct/h)^{-2}\int_{J_+^2}\mu_t(x,y)\,dx\,dy .
$$

For example, the first integral equals $\int f_-(x)f_-(y)\,d\mu(x,y)$.
On $J^2$ its integrand is at most one. The complementary integral is
$O(t/h)$. Since $K$ is uniformly bounded, (25) proves (22) with the
additional error $O(h+t/h)=O(N^{-\sigma/6})$. No simplicity or exclusion
of eigenvalues exactly at a boundary is needed.

### From squared overlaps to extremal vectors

The single-resolvent estimate [ER, Theorem 3.3, (3.17)] with identity
observable at height $\eta$ gives
$|\operatorname{Tr}G(E+i\eta)-Nm_{\rm sc}(E+i\eta)|\le N^{\sigma/2}N/b$ with very high probability, since the length in that
estimate is $N$. Each eigenvalue in the window contributes at least
$1/2$ to the trace of $Y=\eta\Im G(E+i\eta)$. Thus
$\operatorname{rank} P_{E,b}\le 2\operatorname{Tr}Y\lesssim b$.
Combining this with (22) and the lower bound for $K$ proves the operator
norm lower bound in Theorem C.

For the upper bound let $k$ be a fixed even integer with $2/k<\xi$.
With $Z=Y^{1/2}AY^{1/2}$, the trace $\operatorname{Tr} Z^k$ is
nonnegative and dominates $\|Z\|^k$. Expand $\operatorname{Tr}(YA)^k$
using both signs of the resolvent. Each term has $k$ traceless
observables. Using [ER, (3.20) and (3.22)] with loss $N^{1/2}$, and
including the factor $\eta^k$, gives

$$
 \operatorname{Tr} Z^k
 \le N^{1/2}\eta^k
 \left((N\eta)^{-k}+(N\eta)^{1-k}\right)
 (N\sqrt\eta/W)^k N^k
 = N^{1/2}(1+b)(b/g)^{k/2}.
$$

The absolute coefficients from the sign expansion sum to one. On the
range of $P_{E,b}$, $Y^{-1}$ is bounded by two. Consequently
$\|P_{E,b} A P_{E,b}\|\le 2\|Z\|\le N^\xi\sqrt{b/g}$ for large $N$,
using $b\le N$. The variational characterization of the norm of a
self-adjoint compression proves the interpretation in Theorem C.

### Simultaneity

All estimates above can first be taken on deterministic grids for $E,b$
and the two scaled energy offsets $x,y$ with mesh at most $N^{-2k-20}$,
including endpoints. The number of points, intervals and sign choices
is polynomial for fixed $k$. The probability exponent in [ER, (1.9)] is
arbitrary. To pass to the continuum one only has to interpolate **smooth**
traces, before the positivity arguments. More explicitly, $\|G\|\le N$,
each of its derivatives in the four parameters has norm $O(N^2)$ by the
resolvent identity, and $\|Y\|\le1$. Thus derivatives of (23), the
single trace and $\operatorname{Tr}(YA)^k$ are $O_k(N^4)$.
The derivatives of $K$ are bounded by the estimates for $\ell_j,s_j$
and $\sum_j d_j$. This extends (25), the weighted integral bound and
the rank estimate, allowing fixed factors in the errors. The additive
interpolation error in the even moment is $O_k(N^{-2k-16})$, negligible
even compared with $(b/g)^{k/2}\ge N^{-k/2}$. A fixed factor is harmless
in the final upper bound by $2/k<\xi$. This proves Theorem C.

## 9. Consequence for deterministic ranks

Here is a version that locates the subspace result directly in the
ordering used in PC-14872. Under Theorem C's bandwidth assumptions, let
$R$ run through consecutive sets of $m$ ranks in $[\rho N,(1-\rho)N]$,
with $N^\sigma\le m\le g$. Use **any** ordered orthonormal eigenbasis,
and let $\Pi_R$ denote the projection onto its vectors with ranks in $R$.
With very high probability, uniformly over these choices and the
macroscopic arcs of Theorem C,

$$
 c_4\sqrt{m/g}\le\|\Pi_R A\Pi_R\|\le N^\xi\sqrt{m/g},\qquad
 \sum_{\substack{i,j\in R\\ i\ne j}}|\langle u_i,A u_j\rangle|^2
      \asymp m^2/g .                                                \tag{26}
$$

In particular the squared overlap averaged over distinct pairs has order
$1/g$ in every such rank interval. This statement does not lower-bound
the diagonal discrepancies.

We give details to avoid assuming rigidity at a random center.
Apply Section 8 with its lower exponent decreased to $\sigma/2$ and
choose the compact bulk to allow a fixed buffer around all the ranks in
question, as in Section 6. On this bulk, uniformly for $N^{\sigma/2}\le b\le g$,

$$
 c_5 b\le\operatorname{rank} P_{E,b}\le C_5 b .                    \tag{27}
$$

The upper bound was proved in Section 8. For the lower bound let
$Y_r=r\Im G(E+ir)$, $r=b/N$. By (3.17) of [ER] at $r$ and at
$r/B$ for a sufficiently large fixed $B$, we have
$\operatorname{Tr}Y_r\le C b$ and
$\operatorname{Tr}Y_{r/B}\ge c b/B$. Indeed the limiting bulk imaginary
part is bounded above and below, and we can use a loss of $N^{\sigma/8}$
in the single-resolvent law. The two heights are allowed
by choosing the fixed cutoff exponent sufficiently small. These bounds
are uniform by the grid argument of Section 8. Outside the radius $r$,
each eigenvalue's contribution at $r/B$ is at most $2/B^2$ times its
contribution at $r$. The remaining part has trace at least
$cb/B-2Cb/B^2$, and all weights are at most one, proving (27).

Center a window at the eigenvalue of a middle rank in $R$. Taking
$b=c_6 m$ with $c_6>0$ small, (27) puts fewer than $m/3$ eigenvalues
in the window. The entire window lies in $R$ in rank order, including
every tie there. The compression to this window is a further compression
of $\Pi_R A\Pi_R$, so (22) and Theorem C give the lower bounds for the
squared Hilbert–Schmidt norm and operator norm.

Conversely fix $C_6$ large. If $C_6m\le g$, take $b=C_6m$. In the window
centered at the same middle eigenvalue $E$, consider the two smaller
windows centered at $E\pm 3b/(4N)$ with parameter $b/4$. By (27) they
each contain at least $m$ eigenvalues if $c_5C_6/4\ge1$. One window is
strictly below $E$ and the other strictly above it. The buffer and $g=o(N)$
keep both centers in the bulk. Thus the larger window contains the whole
rank set, regardless of ties at its middle. Apply (22) and Theorem C with
loss exponent $\xi/2$ and absorb the fixed factors. When $C_6m>g$ use
the elementary upper bounds one for the operator norm and $m$ for the
squared Hilbert–Schmidt norm. In both directions compression cannot
increase either norm.

Finally the diagonal terms in the squared Hilbert–Schmidt norm sum to
at most $m N^{\sigma/2}/g=o(m^2/g)$ by (5) with loss exponent
$\sigma/4$. Removing them proves (26).

## Sources and scope

* [Physics Commons PC-14872](https://openrsi.foundation/openrsi-physics/commons/p/PC-014872/),
  statement and list of settled cases.
* [ER] L. Erdős and V. Riabov, [The Zigzag Strategy for Random Band Matrices](https://arxiv.org/html/2506.06441v1),
  Definitions 2.1, 2.4, 2.5, Example 2.6, Proposition 2.8, Theorems 3.3–3.4,
  Corollary 3.5 and Section 14. The probabilistic input is their theorem.
* J. Fan, F. Yang and J. Yin, [A Block Reduction Method for Random Band Matrices with General Variance Profiles](https://arxiv.org/abs/2507.11945),
  (1.5), Theorem 1.7 and the discussion on p. 8. They impose block translation
  symmetry and discuss the distinction between block and pointwise bounds.
* P. Ghosal and G. Remy, [Quantum unique ergodicity and the critical crossover for 1-d Gaussian band matrices](https://arxiv.org/abs/2611.15085),
  Section 1 and Theorem 1.1, for the sharp deterministic-rank result in a
  complex Gaussian block ensemble. We do not transfer that theorem to real
  entries.
* For context, P. Bourgade, [Random band matrices](https://arxiv.org/abs/1807.03031),
  Sections 2.2 and 3.3, and H.-T. Yau and J. Yin,
  [Delocalization of One-Dimensional Random Band Matrices](https://arxiv.org/abs/2501.01718),
  Theorem 2.5 for the Gaussian block model.
