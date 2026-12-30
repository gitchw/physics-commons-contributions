# Escape from a neighborhood of the circular Lagrange triangle

## 1. Statement

Use the Newtonian planar three-body problem in the center-of-mass frame. Let the mass fractions be $m_0,m_1,m_2$ and let $e$ be the eccentricity of a Lagrange equilateral solution. Each directed side of this solution follows a Kepler ellipse about the origin in the relative plane.

**Theorem.** There is a $\delta>0$ such that, if

$$
\max_i |m_i-1/3|<\delta,\qquad 0\le e<\delta,
$$

then for **each choice of the escaping body** there is an entire collision-free trajectory asymptotic in positions and velocities to the given Lagrange solution as $t\to-\infty$, with the same total energy and angular momentum. In forward time the other two bodies form a bounded binary separated from collision, and the two distances $d_i(t)$ to the escaper satisfy $d_i(t)/t\to v_\infty>0$. In particular every neighborhood of **each phase point** of the periodic solution contains forward collision-free escaping data, even on the prescribed joint energy and angular momentum level.

**Additional conclusion for equal masses.** For the same sufficiently small eccentricities, at each such phase point and for each choice of escaper, the corresponding set of forward collision-free escaping data has positive lower volume density in the eight-dimensional center-of-mass phase space. These volume statements allow variation in both integrals.

The parameter neighborhood is qualitative. The computer-assisted part is at exactly equal masses and $e=0$. This is a partial answer to [Physics Commons PC-9311](https://openrsi.foundation/openrsi-physics/commons/p/PC-009311/). The remaining classes include linearly stable examples.

Choose length units so the Kepler semimajor axis of a side is one, mass units so total mass is one and time units so $G=1$. Thus a reference period is $T=2\pi$. Any original length scale $a$ and total mass $M$ are restored using time unit $\sqrt{a^3/(GM)}$. Throughout, norms of vectors of edges are Euclidean unless an adapted norm is specified.

## 2. A sufficient condition for escape

Write $s=m_1+m_2$, $\mu=m_1m_2/s$, $\nu=m_0s$, and

$$
b=q_2-q_1,\quad y=q_0-(m_1q_1+m_2q_2)/s,\quad
r=|b|,\quad R=|y|,\quad H=b\times\dot b .
$$

The cross product here is a signed scalar. Let $E$ be the total energy. Suppose at some time the following strict inequalities hold.

$$
0<r<1/2,\quad H>3/10,\quad R>5,\quad \dot R>4/5,
\tag{1}
$$

$$
\max(m_1,m_2)/s<3/5,\quad m_0<2/5,\quad E+\nu/(5-3/5)<-m_1m_2.
\tag{2}
$$

At equal masses and $E=-1/6$ the last left side is $-23/198$ and the right side is $-22/198$. In particular (2) persists under small changes.

Work up to a possible first exit from $r<1$, $\dot R>2/5$, $H>1/5$, or loss of regularity. Each point of the binary segment lies at least $R-3/5$ from body 0. The center-of-mass energy identity gives

$$
E=\frac{\mu}{2}|\dot b|^2-\frac{m_1m_2}{r}
  +\frac{\nu}{2}|\dot y|^2-\sum_{i=1,2}\frac{m_0m_i}{|q_0-q_i|}.
$$

Thus the inner energy is bounded above by $E+\nu/(5-3/5)<-m_1m_2$, keeping $r$ uniformly below one.

Put $g(z)=z/|z|^3$. Subtracting the binary center acceleration from the acceleration of body 0 gives $\ddot y=-\sum_{i=1,2}(m_i/s)g(q_0-q_i)$, since total mass is one. Hence $\ddot R\ge-1/(R-3/5)^2$. Integration against $2\dot R$ yields

$$
\dot R^2>(4/5)^2-2/(5-3/5)>(2/5)^2.
$$

The internal pair force is central. Since $\|Dg(z)\|=2/|z|^3$, the two external accelerations differ by at most $2m_0r/(R-3/5)^3$. Consequently

$$
|\dot H|\le\frac{2m_0 r^2}{(R-3/5)^3},\qquad
|\Delta H|\le\frac{m_0}{(2/5)(5-3/5)^2}<1/10.
$$

In the second bound one integrates in $R$ using $dt\le(5/2)\,dR$. Thus $H>1/5$. Negative inner energy now implies $r>H^2/(2s)$, using $|\dot b|\ge H/r$. All separations stay bounded away from zero. Accelerations are bounded, so no finite terminal time or first exit is possible. As $R$ grows at least linearly, $\ddot y$ is absolutely integrable and $\dot y$ has a limit of norm at least $2/5$. Dividing the two outer relative position vectors by time gives this same vector limit, up to sign. This proves the asserted linear growth and gives an open condition for future escape. The positive limiting speed refers to separation divided by time, or equivalently to the limit of $\dot R$, without requiring convergence of the binary velocities.

## 3. An orbit approaching the circle in the past

For equal masses define the three complex directed edges

$$
x_0=q_1-q_0,\quad x_1=q_2-q_1,\quad x_2=q_0-q_2.
$$

Let $P$ subtract the mean of the three entries. The exact equations on the zero-sum subspace are

$$
\ddot x=-P g(x),\qquad g(x)_j=x_j/|x_j|^3.
\tag{3}
$$

Indeed the first component is $(-2g(x_0)+g(x_1)+g(x_2))/3$, and cyclically. Edges summing to zero reconstruct a unique centered configuration and likewise for velocities. These equations recover Newton's equations since the acceleration differences agree and the net force vanishes.

Write $\omega=\exp(2\pi i/3)$, $\lambda=1/\sqrt2$. The circle is $x_j=\omega^j e^{it}$. We seek a solution for $t\le0$ in the form

$$
X=d e^{(\lambda-i)t},\quad Y=\overline X,\qquad
x_j=\omega^j e^{it} A(\omega^j X,\omega^{-j}Y),\qquad
A=\sum_{k,l\ge0}a_{kl} X^kY^l.
\tag{4}
$$

Use $a_{00}=a_{10}=1$, $a_{01}=0$. Let $B$ have coefficients $b_{kl}=\overline{a_{lk}}$, so its evaluations are the conjugates of those of $A$. The normalized force is $F=A^{-1/2}B^{-3/2}$ with both branches equal to one at the origin. For $n=k+l$, $p=k-l$, a term in (4) has spatial character $1+p$ modulo three and time exponent $n\lambda+i(1-p)$. If $1+p=0\bmod 3$, set $a_{kl}=0$, since $P$ removes this character. Otherwise, using the linear terms of $F$ gives

$$
D(n,p)a_{kl}-\tfrac32 b_{kl}=f_{kl},\quad
D(n,p)=(n\lambda+i(1-p))^2-\tfrac12,
\tag{5}
$$

where $f_{kl}$ is minus the coefficient of $F$ computed with the current and higher degrees omitted from $A,B$. This equation is for $n\ge1$. The zeroth and prescribed first degrees satisfy (3). For the second equation conjugate (5) with $k,l$ interchanged, using $\overline{D(n,-p)}$. When $1-p=0\bmod 3$ the second unknown is zero instead. The two-by-two solve is over $\mathbb Q(i\sqrt2)$.

At degree two this gives

$$
a_{20}=0,\quad a_{11}=-1/4+i\sqrt2/4,\quad
a_{02}=25/228+5i\sqrt2/57 .
$$

### Convergence and the exact seed

Let $u_n=\sum_{k+l=n}|a_{kl}|$, also the sum for $B$. For $n\ge3$, $|D(n,p)|\ge n^2/2-1/2$. Summing absolute values in (5) and moving the coupling bound to the left gives

$$
u_n\le\frac{2}{n^2-4}[z^n]\big((1-U)^{-2}-1-2U\big),
\qquad U=\sum_{j=1}^{n-1}u_j z^j .
$$

This uses the absolute binomial series of the two force factors. The same strict diagonal dominance guarantees solvability. With $\rho=1/40$, all partial sums $\sum_{j=1}^N u_j\rho^j$ are at most $1/20$. Indeed $u_2\le20$ and, using a preceding partial sum at most $1/20$, the new total is bounded by

$$
\rho+20\rho^2+\tfrac25\big((1-1/20)^{-2}-1-2/20\big)<1/20.
$$

For this induction one uses the same polynomial through degree $N-1$ to majorize all nonlinear terms through degree $N$. This proves absolute convergence with termwise differentiation strictly inside the bidisk. Since $|A-1|\le1/20$, (4) is a genuine collision-free solution there and converges with its derivative to the circle in the past. Indeed the constant term is the circle and the remaining terms and their derivatives decay at least as fast as $e^{\lambda t}$. Its energy and angular momentum equal the circular values $E=-1/6$, $J=1/3$ by conservation and this convergence.

The chosen parameter is exactly

$$
d=\frac{-195752-980653i}{10^{16}}.
\tag{6}
$$

At $t=0$ the ratio $|d|/\rho\le4.4\cdot10^{-9}=:z_*$. After degree 23 the error in each edge or its derivative is at most $49z_*^{24}/20<2^{-650}$, since the velocity multiplier is bounded by $2n+1$ and $(2n+1)z_*^n$ decreases. The file `past.py` computes coefficients exactly. For $C=A^\alpha$, applying the total-degree derivative to the power relation gives

$$
C_{kl}=\sum_{\substack{0\le i\le k,\ 0\le j\le l\\i+j>0}}
 \left((\alpha+1)\frac{i+j}{n}-1\right)a_{ij} C_{k-i,l-j}.
$$

It uses this also for $B$ and multiplies the two powers. The verifier independently recovers the force coefficients through degree 23 by inverting $AB^3$ and taking the formal square root with constant term one. Only for final evaluation are $\sqrt2,\sqrt3$ replaced by their lower dyadic approximations of denominator $2^{720}$ using integer square roots. To see the error bound, write $a_{kl}=a+b i\sqrt2$. Substitution changes this coefficient by at most $|a_{kl}|2^{-720}$ and the root of unity by at most $2^{-720}$. The velocity multiplier $n\sqrt2/2+i(1-p)$ changes by at most $12\cdot2^{-720}$ and has modulus at most 47. Telescoping the products and using $\sum |a_{kl}||d|^n\le21/20$ gives less than $1000\cdot2^{-720}$ per complex entry. The powers of $d$ are exact. The output uses denominator $D=2^{610}$ and truncates each real component toward zero. Thus $6/D$ bounds each of the two six-dimensional norm errors, since $\sqrt6(1+2^{610}(2^{-650}+1000\cdot2^{-720}))<6$.

## 4. Finite passage with residual bounds

The following lemma is computer-assisted. The complete integer calculations are in `bridge.py` and `verify.py`. Run `python -B verify.py` in this directory. All printed intervals enclose the **same** solution (4) continued by (3).

**Passage lemma.** Until $t_*=123/2$ every edge stays longer than $0.056$ on $[0,t_*]$. At that time (1) holds with $b=x_1$ and $y=(x_2-x_0)/2$.

Here is the justification of the algorithm. There is no floating-point arithmetic in the certificate. Denote the integer grid denominator by $D$ and the step by $h=k/W$ with $W=2^{32}$. During a step use local time $\tau\in[0,1]$ and primes for derivatives in $\tau$. In this section $X$ denotes a real vector polynomial of approximate edges, unrelated to the variable in (4). At a node the position and physical velocity approximations are $x/D,v/D$, with Euclidean error bounds $p/D,u/D$ respectively. For each scalar component start $X_0=x/D$, $X_1=\lfloor kv/W\rfloor/D$. Polynomial coefficients below are described as real values on this grid, while arrays in the code store their integer numerators.

### Polynomial construction

For each edge $(a,b)$ of $X$, form polynomials $S,Q$ approximating $a^2+b^2$ and $S^{-3/2}$. In order $i=0,\ldots,n$ do the following, rounding each assigned coefficient down to the grid.

1. Set $S_i=[\tau^i](a^2+b^2)$. Set $Q_0=S_0^{-3/2}$ by integer square root. For $i>0$ use
   $$
   Q_i=-\frac{\sum_{\ell=1}^{i}(2i+\ell)S_\ell Q_{i-\ell}}{2iS_0}.
   $$
2. Form the exact coefficients $F_i=[\tau^i](XQ)$ using the corresponding $Q$ on each edge. Set
   $$
   X_{i+2}=-\frac{h^2 P F_i}{(i+1)(i+2)} .
   $$

The step and order choices only affect efficiency. Degree $n+2$ is retained in $X$, degree $n$ in $S,Q$. The code stops if any required bound fails.

### Checking the defect on the whole step

For polynomial arrays $a,b$ in **integer numerator units**, `tail(a,b,n)` sums $|a_i b_j|$ over all $i+j>n$, including coefficients up to $n+2$ when present. Below write this sum as $T_n(a,b)$ using the stored arrays. It bounds the neglected product uniformly after division by $D^2$.

For each edge put $s_0=DS_0$ and compute the integers

$$
e_s=n+1+\left\lceil\frac{T_n(a,a)+T_n(b,b)}D\right\rceil,\qquad
e_q=\left\lceil\frac{n(n+1)s_0+5nT_n(S,Q)}D\right\rceil .
$$

Then

$$
|S-(a^2+b^2)|\le e_s/D,\qquad |2S Q'+3S' Q|\le e_q/D
$$

in real units. For the second estimate the retained coefficient of degree $i-1$ has error at most $2i S_0/D$, from rounding $Q_i$. Higher products have weights at most $5n$. The variation bound $\sum_{i>0}|S_i|+e_s/D$ about $S_0$ checks that both $S$ and the actual squared polynomial length lie in $[1/1000,100]$. Its lower endpoint gives a rounded-down length bound, minimized across the three edges as $d_0/D$.

Differentiating $S^{3/2}Q$ gives $\sqrt S(2S Q'+3S' Q)/2$. Integration and the error in $Q_0$ bound $|Q-S^{-3/2}|$ by

$$
\frac{(10^5)^{3/2}+5\cdot1000^{3/2}e_q}{D}.
$$

The derivative of $s^{-3/2}$ has modulus at most $(3/2)1000^{5/2}$ on the checked range. Thus $d_q=10^8(1+e_s+e_q)$ suffices for $D|Q-(a^2+b^2)^{-3/2}|$. Let $F_*$ be the largest over all edges of

$$
10 d_q + \left\lceil\frac{\max(T_n(a,Q),T_n(b,Q))}{D}\right\rceil .
$$

Every component of the force before projection differs from its retained approximation by at most $F_*/D$. The operator $P$ is an orthogonal projection. Rounding the acceleration recurrence contributes at most $\sum_{i=0}^n(i+1)(i+2)/D$ per component after two derivatives. Since $\sqrt6<3$, we get

$$
\|X''+h^2P g(X)\|\le f/D,\qquad
f=3\left((n+3)^3+\left\lceil k^2 F_*/W^2\right\rceil\right).
$$

### From defect to true error

Reserve a position radius $G_*/D$, $G_*=\lceil D/10^5\rceil$. Throughout this tube the derivative of $h^2Pg$ has operator norm at most $L/W$, where

$$
L=\left\lceil\frac{2k^2D^3}{W(d_0-G_*)^3}\right\rceil .
$$

We check $d_0>G_*$ and $L<2W$. Increase $u$ by $\lceil 3W/k\rceil$ to cover rounding the linear term. On any initial part of the step within the tube, twice integrating the error equation bounds the supremum position error in grid units by $p+hu+f/2$ plus $L/(2W)$ times that supremum. Therefore set

$$
p_+=\left\lceil\frac{2Wp+2ku+Wf}{2W-L}\right\rceil,\qquad
u_+=u+\left\lceil\frac{Lp_{+}+Wf}{k}\right\rceil+3 .
$$

The check $p_{+}<G_*$ prevents a first exit and permits continuation across the step. The second formula follows by one integration, division by $h$, and rounding the endpoint velocity. Position evaluation at one is exact. Coarsening the grid by $2^j$ between steps divides both error numerators by $2^j$ with upward rounding and adds three for rounding each vector. No assumption that rounded edges close is used in the error estimates. The true solution stays in the zero-sum subspace.

### Certificate output

The replay takes 1704 steps, with maximum $n=173$. The minimum certified clearance is at least $242233314/2^{32}$. The final position and velocity norm errors before decimal boxing are each less than $10^{-30}$. Outward rounding gives the following component intervals in units of $10^{-6}$.

| Edge | Horizontal | Vertical | Horizontal velocity | Vertical velocity |
|---|---:|---:|---:|---:|
| 0 | [−2857318, −2857317] | [−4393685, −4393684] | [134213, 134214] | [−1004509, −1004508] |
| 1 | [−3941, −3940] | [414643, 414644] | [−787381, −787380] | [370500, 370501] |
| 2 | [2861257, 2861258] | [3979040, 3979041] | [653167, 653168] | [634008, 634009] |

For $Y_2=x_2-x_0=2y$, the four tests are $2|x_1|<1$, $10(x_1\times\dot x_1)>3$, $|Y_2|>10$ and $5Y_2\cdot\dot Y_2>8|Y_2|$. Integer interval operations verify them, proving the passage lemma. As cross-checks, the endpoint boxes enclose zero sums for edges and velocities, and the circular values for

$$
E=\tfrac1{18}\sum_j|\dot x_j|^2-\tfrac19\sum_j |x_j|^{-1},
\qquad J=\tfrac19\sum_j x_j\times\dot x_j .
$$

These checks test consistency. Exact equality follows from the past limit. Sections 2–4 together give the claimed orbit at the central parameters.

## 5. Persistence when masses and eccentricity vary

We give the continuation argument since following a finite perturbation of (6) alone would leave the arbitrary-neighborhood claim open.

Use the fixed eight-real-dimensional space of closed edges and closed edge velocities. For each nearby mass triple, centered positions and velocities are recovered by translation depending smoothly on the masses. With mass fractions and eccentricity collected into a parameter $\eta$, let $p_\eta$ denote the equilateral reference data at pericenter, edges $\omega^j(1-e)$ with velocities $i\omega^j\sqrt{(1+e)/(1-e)}$. The common edge factor $a(t)$ solves $\ddot a=-a/|a|^3$ for every mass triple by subtracting the Newton equations at equal distances. Thus the time-$T$ map fixes $p_\eta$. Write $\eta_0$ for equal masses and zero eccentricity.

At equal masses, along $x_j=\omega^j a(t)$ any closed edge variation is uniquely $\omega^j b(t)+\omega^{-j} c(t)$. The derivative of $-g$ at $z$ acts by

$$
h\longmapsto \frac{h+3(z/\bar z)\bar h}{2|z|^3}.
$$

After projection the $b$ equation is the Kepler variation and the $c$ equation is
$\ddot c=c/(2|a|^3)$, because the conjugate contribution from $c$ is constant in $j$. The Kepler time-$T$ derivative has all eigenvalues one. Indeed nearby Kepler data have a smooth period $2\pi(-2\mathcal E)^{-3/2}$ depending only on specific Kepler energy $\mathcal E$, and differentiation of return after that period gives the identity plus a rank-at-most-one term squaring to zero by energy conservation.

At the circle the two real expanding multipliers are both $\alpha=\exp(T/\sqrt2)$, acting as $\alpha I$, and the two contracting ones are $\alpha^{-1}$. Translate the time-$T$ map to the origin at $p_\eta$ and write it as

$$
F_\eta(z)=Lz+g_\eta(z),\qquad L=DF_{\eta_0}(0)=\alpha I_U\oplus C_V.
$$

Here $U$ is the two-dimensional expanding space and $V$ the complementary invariant subspace. Choose $\sqrt\alpha<\beta<\alpha$ and a product maximum norm with $\|C_V\|<\beta$, possible by rescaling Jordan chains. The maps are smooth in a common neighborhood since over one period the reference solution is away from collisions. As $g_\eta(0)=0$, $Dg_{\eta_0}(0)=0$, the Lipschitz constant of $g_\eta$ can be made arbitrarily small by shrinking that neighborhood and the parameter range.

Seek the deviations $z_j=(u_j,v_j)$ at times $-jT$ for $j\ge0$ in the sequence norm $\sup_{j\ge0}\beta^j\|z_j\|$. For prescribed small $u_0=\xi$, define an operator whose output components are

$$
\begin{aligned}
\widetilde u_j&=\alpha^{-j}\xi-\sum_{k=1}^j\alpha^{-(j+1-k)}g_{\eta,U}(z_k),\\
\widetilde v_j&=\sum_{k=j+1}^{\infty} C_V^{k-j-1}g_{\eta,V}(z_k).
\end{aligned}
$$

The Lipschitz constant in a small closed sequence ball is at most

$$
\operatorname{Lip}(g_\eta)
\max\{1/(\alpha-\beta),\,1/(\beta-\|C_V\|)\}.
$$

Make this less than $1/2$ and take $\|\xi\|$ below half the ball radius. This is a contraction into the ball. The fixed point depends continuously on $\eta$ by uniform contraction and continuous variation of the maps in $C^1$. Subtraction of the series gives $F_\eta(z_j)=z_{j-1}$ for $j\ge1$. Conversely any such small decaying orbit satisfies the series by iteration, since the terminal term involving $C_V$ vanishes in the limit. The sequence pieces join to give a past solution converging to the reference motion, also between multiples of $T$ by smooth finite-time dependence.

Take a sufficiently early multiple $-mT$ of the orbit of Sections 3–4 as the new time zero. Its backward sequence belongs to this ball and has arbitrarily small $\xi$ as $m$ increases, by (4) and the rate $\alpha^{-j}$. For this fixed $\xi$ the constructed solution at $\eta_0$ is therefore the certified one shifted by $-mT$. Fix this finite $m$. Continuous dependence now applies over the **fixed** remaining duration $mT+t_*$ all the way to (1)–(2). The reference segment of the escaping orbit is compact and collision-free and the terminal tests are strict. Consequently the continued past solutions for every sufficiently close $\eta$ are collision-free on the connecting segment and satisfy the escape test. Their integrals equal those of their own Lagrange orbits by the past convergence.

For any phase $\theta$, take initial data along such an orbit at times $\theta-jT$ with $j$ arbitrarily large. This proves the neighborhood claim. Cyclic permutation combined with a rotation at the equal-mass circle supplies all three choices of escaper while preserving the reference data. Continue each choice separately and intersect the finitely many parameter neighborhoods. Permuting the labels and their masses together, reflection of the plane, rotations and changes of time origin cover both labeled triangle orientations, both senses of revolution and arbitrary pericenter direction. We may shrink to a permutation-invariant parameter neighborhood. No time reversal of an escape is required.

## 6. Lower volume density for equal masses

Fix an equal-mass reference orbit in the preceding range and one outgoing channel. The equal-mass scalar equation for $c$ in Section 5 acts identically on its two real components. Its real two-by-two period matrix at $e=0$ has distinct positive eigenvalues $\alpha,\alpha^{-1}$. By continuity for small $e$ it has an expanding eigenvalue $A$ with $\beta<A<\beta^2$ and a contracting one. Thus at the chosen fixed point the time-$T$ derivative acts as $A I$ on the real expanding plane. In a new product norm its complementary block has norm less than $\beta$. We may shrink the eccentricity range to ensure these inequalities.

For the continued sequence from Section 5, $\|z_j\|=O(\beta^{-j})$ also in this norm. In fact $\|z_j\|\le C A^{-j}$. To see this, use the two series of Section 5 with the actual derivative at the chosen parameter, $A$ in place of $\alpha$, and a quadratic remainder. Its value on $z_k$ is $O(\beta^{-2k})$. The expanding sum is bounded by a constant times $A^{-j}\sum_{k\ge1}(A/\beta^2)^k$, while the other sum is $O(\beta^{-2j})$.

In translated coordinates choose a small ball around $z_0$ consisting of forward escaping points with this same escaper, using the strict terminal inequalities. There is a constant $c_0>0$ such that every point within $c_0 A^{-n}$ of $z_n$ reaches this ball under $n$ iterates. Here are details. Enlarge $C$ if necessary so $C\ge1$. On a fixed small neighborhood the derivative norm is at most $A+K\|z\|$ by smoothness. Keep the backward sequence inside a smaller neighborhood by starting sufficiently far back, which still leaves an open escape ball at its endpoint. For deviations at most $A^{-j}$ from $z_j$, the one-step Lipschitz bound is $A+K(C+1)A^{-j}$ as long as the segment lies in the neighborhood. The product

$$
M_*=\prod_{j\ge1}\left(1+K(C+1)A^{-j}/A\right)
$$

is finite. Choose $c_0 M_*$ smaller than one, the margin to the neighborhood boundary and the radius of the escape ball. Induction from $j=n$ to $j=0$ then bounds each actual deviation by $c_0 M_* A^{-j}$, justifying the segment condition and the final inclusion. Each step uses the collision-free time map.

Consequently a ball of radius $(C+1)A^{-n}$ about the reference point contains a ball of radius $c_0 A^{-n}$ of escaping data. For an arbitrary small radius choose the first $n$ for which the former fits. Its escaping subball has relative radius at least $c_0/(A(C+1))$. Taking eighth powers gives a positive lower density in this norm. Norm equivalence preserves positivity, and the local smooth flow diffeomorphism to any other phase preserves the conclusion by local bi-Lipschitz bounds. The escape balls use the full phase space at fixed masses. Only the asymptotic trajectories of the theorem are required to share both reference integrals.

## 7. Scope relative to earlier results

- [Montgomery, draft, Chapter 2, §1, p. 81](https://www.crm.cat/wp-content/uploads/2022/06/bookQ-copy.pdf#page=81) asks about arbitrary relative periodic solutions. [Chenciner, p. 4](https://perso.imcce.fr/alain-chenciner/Livre%20RichardGazette.pdf#page=4) discusses the unbounded-motion question. The result here fixes the reference family and supplies genuine forward escape.
- [Moeckel, *Qualitative Features of the Three-Body Problem*, discussion of Fig. 14](https://www.cimat.mx/~connor.jackman/cm/MoeckelQual3bdy.pdf) describes connections of highly eccentric equilateral Lagrange orbits to parabolic infinity for small nonzero angular momentum. [Moeckel, *Symbolic Dynamics in the Planar Three-Body Problem*, Fig. 2 and Theorem 1](https://www-users.cse.umn.edu/~rmoeckel/research/SymDyn5.pdf) uses small angular momentum at fixed negative energy and regularized binary collisions. Those hypotheses concern the near-triple-collision regime. Here at equal masses the equilateral family has $E=-1/6$ and $|J|=\sqrt{1-e^2}/3$ in our units. The proof starts at the circular endpoint and gives positive escape speed and direct collision exclusion.
- [Guardia, Martín, Paradela and Seara, Theorems 1.3–1.4](https://arxiv.org/pdf/2207.14351) give final-motion combinations and a shift construction assuming an unequal pair. [Guardia and Paradela, v2, geometric Theorem D](https://arxiv.org/pdf/2512.02133v2) gives accumulation on an open portion of the invariant manifold at infinity with an unequal pair and large angular momentum. These results do not specify the near-circular equilateral orbit as the backward limit. Our proof includes the all-equal case and gives three prescribed channels near this particular family. It makes no general density claim for all periodic or all bounded motions.
- [Boekholt and Portegies Zwart, §3.2 and Fig. 2](https://link.springer.com/article/10.1186/s40668-014-0005-3) examine loss of the equilateral configuration in numerical integration. Their duration test stops at a ten percent distance change. Here the constructed departure belongs to an exact asymptotic solution, and the estimates continue through the outgoing regime.
- The related Physics Commons submissions [#6295, PC-4459](https://github.com/wwwbxy123/physics-commons-solutions/blob/f0c04fcc343857b7d7cd33ca201eb076811ef570/pc-4459/proof.md), [#11261, PC-90838](https://github.com/bochencs/pc90838-three-body-quantitative-escape-analytic-accessibility/blob/7f5def65819681990dc3ad183adb3969d577ddb5/modules/PROOF-90838.md) and [#12819, PC-90838](https://github.com/yuema137/physics-commons-tasks/blob/5122889b7604d70d1b31c385bc9a7654437d750b/results/pc-090838-escape-phase/phase.txt) respectively concern hierarchical eccentricity drift, spatial escape and wandering sets including estimates for small configurations, and separation of escape and return thresholds far out in a channel. Their stated results do not give escape from every neighborhood of the circular triangle. They are comparisons only. This proof does not require their results.
