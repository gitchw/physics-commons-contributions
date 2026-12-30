# A second-order window for stationary percolation on the nearest-neighbour lattice

## 1. Statements

Use unit coordinate steps on $\mathbb Z^d$, degree $D=2d$, unit emptying rate and rate $\lambda$ on **each directed edge**. Write $t=D\lambda$ for the total arrow rate per vertex and $u$ for time. The upper invariant law $\nu_\lambda$ is the limit from full occupancy. Let $\lambda_1$ be the infimum of rates allowing positive survival probability from one site, and $\lambda_p$ the infimum giving positive probability that the origin belongs to an infinite nearest-neighbour occupied component in one sample of $\nu_\lambda$.

**Theorem 1.** As $d\to\infty$,

$$
\begin{aligned}
 \lambda_1 &= D^{-1}+D^{-2}+O(D^{-5/2}),\\
 \lambda_p &\le D^{-1}+(1+\mathrm e)D^{-2}+O(D^{-5/2}),\\
 0\le\lambda_p-\lambda_1 &\le \mathrm e D^{-2}+O(D^{-5/2}).
\end{aligned} \tag{1}
$$

Here $\mathrm e=\exp(1)$. The upper estimates are one-sided. Strict separation remains open, even for large fixed $d$.

**Theorem 2.** Let $H=\mathbb Z^k\times\{0\}^{d-k}$, $\alpha=k/d$, $\beta=1-\alpha$ and

$$
 L(\alpha)=-\frac{\beta}{\alpha}\log\beta .
$$

Let $p_*(H)$ be the supremum of densities of independent Bernoulli site laws stochastically dominated by the restriction of $\nu_\lambda$ to $H$. At $t=1+b/D$, for $b$ in any compact subinterval of $(1,\infty)$ and $\alpha$ in any compact subinterval of $(0,1)$,

$$
 \rho:=\nu_\lambda(\eta(0)=1)=\frac{b-1}{D}+O(D^{-3/2}),\qquad
 p_*(H)=\frac{b-1}{D} L(\alpha)+O(D^{-3/2}). \tag{2}
$$

The error bounds are uniform on these intervals. Throughout, $O(\cdot)$ inside a one-sided estimate with a specified sign denotes a nonnegative error bounded in magnitude by a constant times its argument. The factor $L$ measures the cost of asking for product domination throughout a plane. It is strictly less than one.

Write $G_j$ for the mean number of visits to zero, including time zero, of discrete-time simple random walk started there in dimension $j$. Write $p_c(k)$ for independent site percolation on $\mathbb Z^k$.

**Proposition 3.** For $2\le k\le d-3$,

$$
 \lambda_p \ \le\ \frac{G_d^2}{D}
 (1-p_c(k))^{-G_{d-k}/(\beta G_d)}. \tag{3}
$$

We first estimate extinction from arbitrary finite sets, using a correction to random walk capacity. To obtain the constant in (1), we let a process from a finite part of $H$ evolve before using that estimate. We also bound how well any independent comparison on the same plane can do.

## 2. Duality, correlation and the survival lower bound

For a finite set $A$, write $q(A)$ for extinction probability. Put independent rate-one emptying marks on sites and independent rate-$\lambda$ arrows on ordered edges. Reversing time and arrows up to time $u$ identifies the probability of vacancy on $A$ at that time from full occupancy with extinction by $u$ from $A$. Thus

$$
 q(A)=\nu_\lambda(\eta|_A=0),\qquad 1-q(\{0\})=\rho .
$$

The construction gives monotonicity and additivity in the initial set. Finite starts are nonexplosive by comparison with linear pure birth. In particular $\lambda_1\le\lambda_p$.

We need downward FKG for bounded increasing cylinder functions $f,g$ after conditioning on $Z_F=\{\eta|_F=0\}$ for any finite $F$, including $F=\varnothing$. Here are the approximations for [Liggett, Theorem 1.8(a)](https://arxiv.org/pdf/math/0507392). In a finite box $\Lambda$ keep only edges with both ends inside. The emptying rate is constant and the filling rate is additive, a sum over singleton neighbours. For a deterministic starting set $S$ (the whole lattice here, or $H$ in Section 7), start instead from independent sites of density $p$ on $S\cap\Lambda$ and $1-p$ elsewhere in $\Lambda$, with $0<p<1$. Conditioning on zeros leaves a product on the remaining sites. Every configuration has positive probability, also at any finite time by the event of no marks or arrows. The theorem therefore gives, for the law $\mu$ at fixed time $u>0$ and a box containing all the test sites,

$$
 \mu(fg\,\mathbf 1_{Z_F})\,\mu(Z_F)
 \ \ge\ \mu(f\,\mathbf 1_{Z_F})\,\mu(g\,\mathbf 1_{Z_F}).
$$

First take $p\uparrow1$ in this undivided inequality in the finite box, by continuity in the initial distribution. Next exhaust the lattice by boxes at the same fixed $u$. In a common arrow construction, the backward search from the finitely many test sites visits only finitely many vertices almost surely up to time zero, by the linear pure birth bound. Once a box contains this search the test configurations coincide, giving convergence of all four expectations. This yields in particular the unconditioned association needed for a plane start at fixed time.

Only for the full start do we now take $u\to\infty$, using convergence on cylinder functions to $\nu_\lambda$. The infinite-volume laws from full occupancy decrease stochastically in time by monotonicity and the semigroup property. Their limit is invariant since the same finite ancestry argument makes finite-time expectations of cylinder functions continuous in the initial configuration. For any fixed $u>0$ the probability of $Z_F$ is positive by blocking arrows into $F$ and requiring an emptying mark at every site of $F$ during the final $\min(u,1)$ units of time. The lower bound is uniform for $u\ge1$, so division by $\mu(Z_F)^2$ also yields conditional association in the stationary limit.

For a neighbour $y$ of $0$, let $m=\nu_\lambda(\eta(0)\eta(y))$. One-site and two-site stationarity give

$$
 \rho=t(\rho-m),\qquad
 m=\lambda\left(\rho-m+
 \sum_{z\sim0,\ z\ne y}\nu_\lambda((1-\eta(0))\eta(z)\eta(y))\right).
$$

In the second equation we divided the two loss terms and two equal gain terms by two. Conditional association given $\eta(0)=0$ bounds each summand below by $(\rho-m)^2/(1-\rho)$. Indeed, both conditional one-site means are $(\rho-m)/(1-\rho)$, by lattice symmetry. Assume $\rho>0$. Using $\rho-m=\rho/t$ and $\lambda=t/D$ in the resulting inequality and dividing by $\rho$ gives

$$
 1-\frac1t\ \ge\ \frac1D+\left(1-\frac1D\right)\frac{\rho}{t(1-\rho)} .
$$

Multiply by $t$ and collect the terms in $t$ to obtain $(1-1/D)t-1\ge(1-1/D)\rho/(1-\rho)$. Thus

$$
 \frac{\rho}{1-\rho}\le w:=t-\frac{D}{D-1},
 \qquad
 \rho\le\frac{w}{1+w}
 =\frac{(D-1)t-D}{(D-1)t-1}. \tag{4}
$$

Here $\rho<1$ by the vacancy bound. Positive density forces $w>0$, so $1+w>0$ and $\lambda_1\ge1/(D-1)$. For $w\le0$ we have $\rho=0$, without dividing by $\rho$. For $w\ge0$ the upper bound in (4) also holds trivially at zero density. At $t=1+b/D$ with $b$ in a compact subinterval of $(1,\infty)$, $w$ is positive for large $D$, and

$$
 \frac{w}{1+w}
 =\frac{b-1}{D}-\frac{1}{D(D-1)}-\frac{w^2}{1+w}
 =\frac{b-1}{D}+O(D^{-2}).
$$

## 3. Capacity and its increments

Let $X$ be simple random walk and $P$ its transition matrix in dimension $d\ge3$, $G(x,y)=\sum_{n\ge0}P^n(x,y)$ and $G=G_d=G(0,0)$. We will use

$$
 G=1+D^{-1}+O(D^{-2}),\qquad G(x,y)=G-1\quad(x\sim y). \tag{5}
$$

For independent uniform angles on $[-\pi,\pi]$ put $Y=d^{-1}\sum_i\cos\theta_i$. Fourier inversion for even steps and monotone summation give $G=\mathbb E(1-Y^2)^{-1}$. The singularities are integrable for $d\ge3$ by the quadratic behaviour at the extrema. We have $\mathbb E Y^2=1/D$ and $\mathbb E Y^8=O(d^{-4})$ by centring and counting indices repeated at least twice. The second moment of $(1-Y^2)^{-1}$ is bounded uniformly for $d\ge5$ by convexity of $(1-v^2)^{-2}$ and averaging over all five-coordinate means, whose common integral is finite. Cauchy-Schwarz bounds $\mathbb E[Y^4/(1-Y^2)]$ by $O(d^{-2})$. The neighbour identity follows by a first step. Also $G(x,y)\le G-1$ for distinct sites, by stopping on the neighbours of $y$.

Use $A+x$ and $A-y$ for adjoining and removing a site. For finite $A$ write $H_A$ and $H_A^+$ for first entrance at times at least zero and at least one, respectively. Put

$$
 h_x=\Pr_x(H_A=\infty),\quad
 e_y=\Pr_y(H_A^+=\infty)=\sum_x P(y,x)h_x\quad(y\in A),\qquad
 C(A)=\sum_{y\in A}e_y .
$$

For $x\notin A$ define $k_x(y)=\Pr_x(H_A<\infty,X_{H_A}=y)$ and $g_x$ as the expected visits to $x$ before $H_A$ from $x$, including the start. On adding $x$, primes denoting the new set,

$$
 1\le g_x\le G,\qquad e'_x=h_x/g_x,\qquad
 e'_y=e_y-k_x(y)e'_x,\qquad C(A+x)-C(A)=h_x^2/g_x. \tag{6}
$$

Indeed, split escape according to the last visit to $x$ before avoiding $A$ forever. For the loss at $y$, start from $y$, escape $A$ at positive times but visit $x$, and split at the last visit to $x$. Reversal of each initial path avoiding $A$ after the start gives precisely the first-hit sum $k_x(y)$. Summing proves (6). The increment is at most $e'_x\le1/G$, since escape from the singleton has probability $1/G$ by the return decomposition. The loss on deleting $y$ is $g_y^{(-y)} e_y^2\le G e_y^2$, with the Green factor computed before hitting $A\setminus\{y\}$. These identities include the empty set with $C(\varnothing)=0$.

Write $r_v=\sum_{y\in A}P(v,y)$ for every vertex. Separate the neighbour variance on occupied and vacant sites by setting

$$
 W=\sum_{y\in A}e_y^2,\quad U=\sum_{y\in A}r_y e_y^2,\quad
 V=\sum_{y\in A}r_y^2 e_y^2,\quad
 J=\sum_{y\in A,\ x\notin A}P(y,x)(h_x-e_y)^2 .
$$

Then

$$
 \sum_{x\notin A}r_x h_x^2=W+U+J,\qquad V\le U,\qquad V\le J . \tag{7}
$$

The first equality expands the full neighbour variance, since $h=0$ on $A$. For the last inequality the sum of $P(y,x)(h_x-e_y)$ over vacant $x$ is $r_y e_y$. Apply Cauchy-Schwarz for each $y$.

## 4. Turning drift into a void bound

For a finite-set function $F\ge0$ with $F(\varnothing)=0$ and $s>0$, define $\phi_s(a)=(1-\exp(-sa))/s$ and

$$
 B_s(F)=\sum_{y\in A}\phi_s(F(A-y)-F(A))
 +t\sum_{x\notin A}r_x\phi_s(F(A+x)-F(A)).
$$

If $B_s(F)\ge0$ on every finite set then $\exp(-sF)$ has nonpositive generator. Stopping at bounded population and then removing the stop by nonexplosion gives

$$
 q(A)\le \exp(-sF(A)), \tag{8}
$$

since on extinction by time $u$ the terminal function equals one. This argument needs no limit of $F$ along surviving paths.

For $F=C$ use concavity and the chords of $\phi_s$ on $[-1/G,0]$ and $[0,1/G]$. The ratio of the negative-side to positive-side slopes is $\exp(s/G)$. The rate-weighted sums of loss and gain magnitudes are at most $GW$ and at least $tW/G$, respectively, by (6) and (7). Thus (8) holds for $t>G^2$ with $s=G\log(t/G^2)$. If $A\subset H$ and $d-k\ge3$, escape from the whole plane at positive times has probability $\beta/G_{d-k}$ by projecting the walk onto the last $d-k$ coordinates and deleting holds after the first step out. Consequently $C(A)\ge |A|\beta/G_{d-k}$.

We recall the box criterion of [Liggett and Steif, Section 4, Theorem 4.1](https://arxiv.org/pdf/math/0504530). For the restricted law write $Q_n=[1,n]^k\subset H$. Then

$$
 1-p_*(H)=\lim_{n\to\infty} q(Q_n)^{1/|Q_n|}. \tag{9}
$$

Here are details in arbitrary dimension. Let $a$ be the supremum of the conditional vacancy probability at zero given vacancy on finite subsets of the strict lexicographic past. Downward FKG makes these probabilities increase with the conditioning set. Factoring box vacancy in lexicographic order gives an upper bound $a$ on every factor. For any fixed past subset, all but a vanishing fraction of the factors are at least its conditional vacancy probability by translation. The rest are at least $1-\rho>0$ by association and the vacancy event in Section 2. This proves that the limit is $a$. Conditioning also on a set of ones in the past can only lower the vacancy probability by association after the zeros are specified, for each past pattern of positive probability. Sequential sampling on any finite box therefore dominates independent density $1-a$. Conversely, domination gives $q(Q_n)\le(1-p)^{|Q_n|}$ at every dominated density $p$. This proves (9).

A dominated density strictly above $p_c(k)$ suffices for percolation by taking decreasing limits of connection-to-distance events. Using the plane estimate above with (8) and (9) gives (3) by taking the infimum over rates satisfying the strict test. We make no percolation assertion at the endpoint.

## 5. A correction for adjacent sites

We now improve (8) near $t=1$. Write $\epsilon=D^{-1}$, $t=1+b\epsilon$, with $1\le b\le B$ for fixed $B>1$. All errors in this section are uniform over **all finite sets**. Define

$$
 R(A)=\tfrac12 U,\qquad F=C+(1-\sqrt{\epsilon})R .
$$

**Drift lemma.** There is a constant $K$ depending only on $B$ such that, for all sufficiently large $D$, (8) holds with this $F$ whenever

$$
 0<s\le (b-1)\epsilon-K\epsilon^{3/2}. \tag{10}
$$

The term $R$ recovers a contribution of order $\epsilon W$ to the drift from the formation of adjacent pairs. Changes in the escape probabilities of the older sites have to be accounted for even when the population is large.

### 5.1. Excursions

In sums below $x$ ranges outside $A$, while $y,z$ range in $A$. Define a symmetric nonnegative matrix

$$
 T(z,y)=\sum_x P(z,x) k_x(y)
       =\Pr_z(X_{H_A^+}=y,\ 2\le H_A^+<\infty).
$$

Reversing each excursion proves symmetry. Its row sums are at most one, so it contracts the Euclidean norm by Cauchy-Schwarz and the column bound. By (5),

$$
 T(y,y)=O(\epsilon),\qquad T(z,y)=O(\epsilon^2)\quad(z\sim y). \tag{11}
$$

Indeed these are bounded by $G-1$ and $G-1-\epsilon$, respectively, by omitting walks of length zero or one. Define

$$
 a_x=\sum_y r_y e_y k_x(y),\quad
 M=\sum_{z,y}e_z T(z,y)r_y e_y,\qquad
 N=\sum_x r_x h_x a_x.
$$

We have

$$
 0\le M\le\sqrt{WV},\qquad |N-M|\le\sqrt{JV}. \tag{12}
$$

For the second bound subtract the two sums to get $\sum_{z,x}P(z,x)(h_x-e_z)a_x$. As $\sum_y k_x(y)\le1$,

$$
 \sum_x r_x a_x^2
 \le\sum_y r_y^2 e_y^2 \sum_x r_x k_x(y)
 =\sum_y r_y^2 e_y^2\sum_z T(z,y)\le V .
$$

Now apply Cauchy-Schwarz. In particular $\sqrt{JV}\le J$. This estimate uses only the variance on vacant neighbours, leaving $U$ available for the cost of deleting pairs.

### 5.2. Increments of the correction

On adding $x$ the exact change in $R$ is the positive contribution

$$
 A_x=\tfrac12 r_x(e'_x)^2+\tfrac12\sum_y P(x,y)(e'_y)^2
$$

minus $\tfrac12\sum_y r_y(e_y^2-(e'_y)^2)$, a number in $[0,h_x a_x]$ by (6). The positive terms satisfy

$$
 \sum_x r_x A_x\ge
 \epsilon W-O(\epsilon U+\epsilon^2 W). \tag{13}
$$

Indeed, whenever $r_x>0$ we have $r_x\ge\epsilon$. Thus the first term contributes at least $\epsilon W/(2G^2)$ by (7). For the second term use $(e'_y)^2\ge e_y^2-2e_y k_x(y)h_x$, with $k_x(y)\le G-1$ on neighbours. Replacing the outer $r_x$ by $\epsilon$ on the nonnegative squares and summing gives at least

$$
 \tfrac{\epsilon}{2}(W-U)-\epsilon(G-1)W ,
$$

since $\sum_x P(y,x)h_x=e_y$. This proves (13).

On deleting $z$, the negative contribution to $R$ has magnitude

$$
 D_z=\tfrac12 r_z e_z^2+\tfrac12\sum_{y\ne z}P(y,z)e_y^2,\qquad \sum_z D_z=U .
$$

For $y\ne z$, (6) in reverse shows that the increase in $e_y$ is $e_z$ times the probability from $z$ of first hitting $A\setminus\{z\}$ at $y$. This probability is at least $T(z,y)$. Keeping the linear term in the square, the positive contribution is at least

$$
 I_z=\sum_{y\ne z}(r_y-P(y,z))e_y e_z T(z,y).
$$

By (11),

$$
 \sum_z I_z\ge M-O(\epsilon U+\epsilon^2 W). \tag{14}
$$

The missing diagonal costs $O(\epsilon U)$, and the subtracted neighbour term costs at most $O(\epsilon^2)\sum_{z,y}P(y,z)e_y e_z=O(\epsilon^2 W)$.

### 5.3. Combining the estimates in the exponential

For $0<s\le B\epsilon$, applying the same capacity chords as in Section 4 and expanding their slopes gives

$$
 B_s(C)\ge
 [(b-2)\epsilon-s-O(\epsilon^2)]W+
 (1-O(\epsilon))(U+J). \tag{15}
$$

In detail, the coefficients before expanding are $t(1-s/(2G)+O(s^2))/G$ on $W+U+J$ for gains and $-G(1+s/(2G)+O(s^2))$ on $W$ for losses.

Set $\theta=1-\sqrt{\epsilon}$. For a birth or deletion, bound the increment of $R$ below by $p-n$, taking $(p,n)=(A_x,h_xa_x)$ or $(I_z,D_z)$ respectively. Both numbers belong to $[0,1]$ by the probability bounds and row sums. Since $|\Delta C|\le1$ and $\phi_s'(v)=\exp(-sv)$, monotonicity and the derivative on $[-2,2]$ give

$$
 \phi_s(\Delta F)-\phi_s(\Delta C)
 \ge \theta[(1-O(\epsilon))p-(1+O(\epsilon))n].
$$

Thus (13) and (14), absorbing the factor $t=1+O(\epsilon)$ in the birth terms, give

$$
 B_s(F)-B_s(C)\ge \theta\left[
 \epsilon W-U+M-N
 -O\big(\epsilon^2 W+\epsilon U+\epsilon(M+N)\big)\right].
$$

The lower estimates on positive terms are used with positive multipliers. By (12), $M-N\ge-J$ and $M+N\le 2\sqrt{WU}+J$. Adding (15) yields

$$
 B_s(F)\ge[(b-1)\epsilon-s-O(\epsilon^{3/2})]W
 +(\sqrt{\epsilon}-O(\epsilon))(U+J)-O(\epsilon\sqrt{WU}).
$$

For any fixed $c$, $c\epsilon\sqrt{WU}\le\sqrt{\epsilon}\,U/2+c^2\epsilon^{3/2}W/2$. This proves the drift lemma, including configurations with vanishing escape mass at some sites.

Taking $b=1+(K+1)\sqrt{\epsilon}$ for large $D$ (use $B=2$), we can take $s=\epsilon^{3/2}>0$. Since $F(\{0\})=1/G$, (8) gives positive density. This proves the upper estimate on $\lambda_1$ in (1). Its lower estimate follows from the necessary condition $w>0$ in (4), since $1/(D-1)=D^{-1}+D^{-2}+O(D^{-3})$.

For the compact $b$ ranges of Theorem 2 take equality in (10). Then $s/G=(b-1)/D+O(D^{-3/2})$ by (5). Expanding the singleton bound in (8) and using the exact expression following (4), for some uniform $c>0$ we obtain

$$
 \frac{b-1}{D}-cD^{-3/2}\le 1-\exp(-s/G)
 \le \rho\le \frac{w}{1+w}\le\frac{b-1}{D}.
$$

This proves the density assertion of (2).

## 6. Letting mass leave the plane

Throughout Sections 6 and 7 use the compact parameter ranges of Theorem 2. Start from an arbitrary finite nonempty $A\subset H$ of size $n$. For a time

$$
 T_0=\beta^{-1}\log D
$$

use a smaller process $\xi$ with arrow rate $1/D$ per ordered edge, suppressing arrows from outside $H$ into $H$. It has total birth rate at most its population and emptying rate equal to its population. Hence $\mathbb E|\xi_u|\le n$. Write $P_u=\xi_u\cap H$, $B_u=\xi_u\setminus H$. We prove

$$
 \mathbb E C(B_{T_0})\ge n\left[L(\alpha)-O((\log D)/D)\right]. \tag{16}
$$

### 6.1. Occupancy in the plane

The marginal $P_u$ is the plane process with total arrow rate $\alpha$. By additivity and translation,

$$
 \mathbb E|P_u|\ge n\,p(u)
$$

where $p(u)$ is its one-site occupancy from the full plane. Indeed, for each endpoint in $H$ take the set of possible plane ancestors at time zero. If this finite set is nonempty, the indicator of intersecting $A$ is at least the fraction of its points in $A$. Summing the expected fractions over endpoints and translating their common relative law gives $n$ times the probability of a nonempty set. By duality this probability is $p(u)$.

Compare a single start to a linear birth-death process with rates $\alpha$ and $1$ per particle, putting each new particle at a uniform plane neighbour of its parent. Until the first birth onto an occupied site they agree. At size $j$ the rate of such collisions before disagreement is at most $j(j-1)/D$. For branching population $Z_u$,

$$
 \mathbb E Z_u=e^{-\beta u},\qquad
 (\mathbb E[Z_u(Z_u-1)])'=-2\beta\mathbb E[Z_u(Z_u-1)]+2\alpha e^{-\beta u}.
$$

The time integral of this factorial moment is $\alpha/\beta^2$, so disagreement by any given time has probability $O(1/D)$. The branching survival probability to time $u$ is

$$
 f(u)=\frac{\beta e^{-\beta u}}{1-\alpha e^{-\beta u}},
 \qquad f'=-\beta f-\alpha f^2,\quad f(0)=1 ,
$$

by conditioning on the first event. Thus $p(u)\ge f(u)-O(1/D)$ uniformly in $u$, and

$$
 \beta\int_0^{T_0} f(u)\,du
 =-\frac{\beta}{\alpha}\log\beta+O(D^{-1}) . \tag{17}
$$

### 6.2. Capacity outside the plane

At a state with plane part $S$ and outside part $B'$, consider the generator on $C(B')$. If the outside population were evolved alone on the whole lattice, its capacity would have drift at least $(1/G-G)W$ by (6) and (7) applied to $B'$. Suppressing its arrows into the plane costs at most $|B'|/D$ since each outside site has at most one plane neighbour. These terms therefore give drift at least $-O(|B'|/D)$.

For arrivals from $S$, the increment at an outside destination $x$ is at least $h_x^2/G$, including zero when already occupied. Here $h$ refers to $B'$. Use $h_x^2\ge1-2\sum_{z\in B'}G(x,z)$ by a union bound. For each $z\notin H$,

$$
 \sum_{y\in H}\sum_{x\notin H}P(y,x)G(x,z)
 \le \sum_{y\in H}G(y,z)
 =\beta^{-1}G_{d-k}(z_\perp,0)
 \le \beta^{-1}(G_{d-k}-1)=O(1/D). \tag{18}
$$

The two-argument Green function is in the indicated dimension. The equality counts visits to $H$ from $z$ by symmetry. Its transverse projection starts at $z_\perp\ne0$ and holds with probability $\alpha$, giving mean holding multiplier $1/\beta$. Thus arrivals contribute at least $\beta |S|/G-O(|B'|/D)$. Integrating the combined drift, using $\mathbb E|\xi_u|\le n$, Section 6.1 and (17), proves (16). Here we used $W\le |B'|$ and $G=1+O(1/D)$. All finite-time first moment calculations follow by localization, with a linear pure birth process providing an integrable bound for each finite time horizon.

### 6.3. From the mean to the exponential moment

Set $m(u,E)=\mathbb E_E C(\xi_{T_0-u}\setminus H)$ for $0\le u\le T_0$. Under the smaller dynamics it solves the backward equation by first-jump conditioning, justified by linear growth and the finite-time pure birth bound. Changing $E$ by one site changes $m$ by at most one. Indeed, in the common arrow construction any discrepancy is contained in the descendants of that single site, of expected size at most one, and each capacity increment is at most one.

For $s$ as in (10), put $v(u)=8s^2(T_0-u)$. For large $D$, $0\le v\le s$ and

$$
 Y_u=\exp\{-s m(u,\xi_u)+v(u)|\xi_u|\}
$$

is a nonnegative supermartingale. To verify the drift, divide the space-time generator by $Y_u$. The time derivative and the terms linear in the jumps of $-s m$ cancel by the backward equation. The population drift multiplied by $v$ is nonpositive, and $v'$ contributes $-8s^2|\xi_u|$. Each jump of the logarithm is bounded in magnitude by $2s$. Using $\exp(w)-1-w\le w^2$ for $|w|\le1$ and total jump rate at most $2|\xi_u|$, the remainder is at most $8s^2|\xi_u|$. Localize at finite population and use nonnegativity and Fatou's lemma.

At time $T_0$ the full process contains $B_{T_0}$ in the natural coupling. The Markov property of the full process, monotonicity of extinction, (8) with $F\ge C$, and (16) now give

$$
\begin{aligned}
 q(A)&\le \mathbb E q(B_{T_0})
 \le\mathbb E\exp(-s C(B_{T_0}))\\
 &\le\exp\{-s\,\mathbb E C(B_{T_0})+8s^2 T_0 n\}\\
 &\le\exp\left\{-n\left[\frac{b-1}{D}L(\alpha)-O(D^{-3/2})\right]\right\}.
\end{aligned} \tag{19}
$$

In the last line take the largest $s$ in (10). The term $(\log D)/D^2$ is $O(D^{-3/2})$. The estimate holds uniformly in $n$, so (9) gives the lower bound for $p_*(H)$ in (2).

## 7. The matching obstruction to product domination

Return to the full process with total arrow rate $t=1+b/D$. For the start from the whole plane let $p_w(u)$ be the occupancy probability at transverse coordinate $w\in\mathbb Z^{d-k}$. Put $p=p_0$, $a=\sum_w p_w$ and $o=a-p$. Horizontal translation invariance makes these quantities well defined. Summing the linear first-moment upper bound (or counting branching descendants per unit plane volume) gives $a(u)\le\exp((t-1)u)\le2$ up to $T_0$ for large $D$. For instance, the linear kernel is $\exp(u(tP-I))$, whose row sum is $\exp((t-1)u)$, and summation over transverse endpoints and horizontal starting positions counts each displacement once.

The one-site equations and the fixed-time association for the plane start established in Section 2 give

$$
 \begin{aligned}
 p'&\le -p+t\alpha p(1-p)+(t/D)o,\\
 o'&\le (t-1)o+t\beta p .
 \end{aligned} \tag{20}
$$

In the first line an in-plane neighbour contributes at most $p(1-p)$ before multiplying by its arrow rate. Incoming transverse terms are bounded by summing the outside densities. For the second line ignore all blocked arrows and allow up to $t$ total output from each outside site. Summation is justified in integral form by the first-moment bound.

In particular $p'\le-\beta p-\alpha p^2+O(D^{-1})$. Subtracting the equation for $f$ in Section 6.1 gives a damping coefficient $\beta+\alpha(p+f)\ge\beta$ on the difference. Thus $p(u)\le f(u)+O(D^{-1})$. Integrating the second inequality of (20), with $o(0)=0$, gives

$$
 a(T_0)\le L(\alpha)+O((\log D)/D), \tag{21}
$$

since $p(T_0)=O(D^{-1})$, $\beta\int_0^\infty f=L(\alpha)$ and $(t-1)o=O(1/D)$.

For starts from finite boxes, at each fixed $d$ and $T_0$,

$$
 \limsup_{n\to\infty}
 \frac{\mathbb E|\eta_{T_0}^{Q_n}|}{|Q_n|}\le a(T_0).
$$

Inside the vertical cylinder over $Q_n$ this follows from comparison with the full plane start. Outside, use the linear kernel above. After dividing by $|Q_n|$, each displacement is weighted by the fraction of plane starting points whose displaced horizontal coordinates fall outside the box. For each fixed displacement this fraction tends to zero. The kernel is summable, so dominated convergence proves the assertion.

For any finite $E$, association gives $q(E)\ge(1-\rho)^{|E|}$. By the Markov property and Jensen's inequality,

$$
 q(Q_n)\ge (1-\rho)^{\mathbb E|\eta_{T_0}^{Q_n}|}.
$$

Taking box roots and using (9) gives $1-p_*(H)\ge(1-\rho)^{a(T_0)}$. The inequality uses the limsup of the expected size per box site because the base is in $(0,1]$. For $0\le a(T_0)\le2$ and $\rho=O(D^{-1})$, Taylor's formula has a uniform remainder, so (4) and (21) give

$$
 p_*(H)\le 1-(1-\rho)^{a(T_0)}
 \le a(T_0)\rho+O(\rho^2)
 \le L(\alpha)\frac{b-1}{D}+O((\log D)/D^2).
$$

Together with (19) this proves the second assertion of (2). The box limit was taken with dimension fixed. No independence between occupied sites was assumed.

## 8. From the plane to percolation

By [Heydenreich and Matzke, Theorem 1.1](https://arxiv.org/pdf/1912.04584) independent nearest-neighbour site percolation has

$$
 p_c(k)=(2k)^{-1}+O(k^{-2})=(\alpha D)^{-1}+O(D^{-2})
$$

in the range considered. Consequently (2) places the comparison $p_*(H)>p_c(k)$, to leading order, at $(b-1)\alpha L(\alpha)>1$. More precisely, if the limiting difference of the two sides is positive, domination proves percolation for all sufficiently large dimensions. A negative limiting difference rules out that particular independent comparison and gives no non-percolation conclusion.

The function $\alpha L(\alpha)=-\beta\log\beta$ attains its maximum $1/\mathrm e$ at $\beta=1/\mathrm e$ by differentiation. Choose $k$ nearest to $(1-1/\mathrm e)d$ and $b=1+\mathrm e+C_0 D^{-1/2}$. For a sufficiently large fixed $C_0$, the strict comparison follows from the uniform error in (2) on fixed compact neighbourhoods of these parameters. Rounding $\alpha$ costs only $O(D^{-1})$ in the scaled comparison. The infinite component in $H$ is connected by ordinary lattice edges in the same configuration. This proves the second line of (1), and the third follows from $\lambda_1\ge1/(D-1)$ in Section 2 and duality.

The constant $\mathrm e$ here is optimal for the leading comparison on proportional coordinate planes with a fixed limiting fraction in $(0,1)$. The proof supplies no matching lower bound on the percolation threshold beyond the survival bound.
