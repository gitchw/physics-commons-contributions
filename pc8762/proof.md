# A connection bound beyond homogeneous product domination for the cubic Ising model

## 1. Statement

Use unit ferromagnetic couplings, zero field and nearest neighbours on $\mathbb Z^3$. Write $X_x=1$ for spin $+1$, and take its law under the infinite-volume minus boundary limit $\mu_\beta^-$. The pressure $f(\beta)$ is the limit of the log partition function per site, counting each edge once. Define

$$
L=f(\beta)-3\beta,\qquad
p=1-e^{-L},\qquad
K=\frac{\sqrt{1+8(e^{4\beta}-1)e^{-24\beta}}-1}{4},
\qquad q_j=1-\exp(-L-jK/4),\quad j=0,1,2.
$$

Thus $q_0=p$. This $p$ is the **maximum homogeneous independent site density stochastically dominated in full space** [LS, JL2]. Write $p_c$ for the nearest-neighbour Bernoulli **site** threshold on $\mathbb Z^3$ and $\beta_c$ for the Ising critical inverse temperature.

**Theorem.** For any finite subgraph $G$ of the cubic lattice and disjoint nonempty vertex sets $A,B$ of $G$, with paths including their endpoints,

$$
\mu_\beta^-(A\longleftrightarrow B\text{ by plus sites in }G)
\ \ge\ \mathbb{P}^{G}_{q_1,q_2}(A\longleftrightarrow B)
\ \ge\ (q_1/q_2)^2\,\mathbb{P}^G_{q_2}(A\longleftrightarrow B).
\tag{1}
$$

The middle law has independent sites with parameter $q_1$ on $A\cup B$ and $q_2$ elsewhere. This holds at every finite $\beta\ge0$, including in the ordered phase. For positive $\beta$, even $q_1$ is strictly larger than $p$. Only the stated connection events get this improvement.

**Consequence for PC-8762.** Whenever $q_2>p_c$, there is a deterministic finite $k$ such that almost surely both signs have infinite paths confined to $\mathbb Z^2\times\{0,\ldots,k\}$, under each of $\mu_\beta^-$ and $\mu_\beta^+$. In full space there is almost surely exactly one infinite cluster of each sign. In particular, define $b$ by the unique equation

$$
1-\exp(3b-f(b))=p_c.
$$

One fixed slab works for the entire closed interval

$$
0\le\beta\le b+K(b)/12.
\tag{2}
$$

The width and $b$ are implicit. On the nonempty part of (2) above $b$, the best homogeneous product minorant in full space is strictly subcritical. Section 5 proves that (2) still lies strictly below $\beta_c$. Section 6 optimizes over slab widths. The appendix gives a stronger limitation on the product method near $\beta_c$.

## 2. The all-closed observation

We work first in a finite cube $\Lambda$ containing $G$, with minus boundary and **all** the usual interactions, including those off $G$. Use ordinary ferromagnetic Ising positive association and monotonicity in the fields (FKG). They apply also after multiplying the weight by one-site likelihoods, which only change fields. Equivalently, likelihood ratios increasing in the spin increase expectations of increasing functions. These facts follow from the lattice condition, since the ferromagnetic edge factors are log-supermodular and the one-site factors cancel in that condition.

Let $0<s<1$, $r=1-s$. Write $m_{\Lambda,x}(s)$ for the probability that $X_x=1$ after weighting the minus-box law by $r^{\sum_{z\in\Lambda}X_z}$ and normalizing. It satisfies

$$
0<m_{\Lambda,x}(s)\le r/(1+r).
$$

Indeed, before applying the factor at $x$, all fields are nonpositive so its odds are at most one. In expanding centred cubes the tilted probability increases to a translation-invariant value $m(s)$ by boundary monotonicity. For any fixed $x$, translated inscribed and circumscribed boxes give the same limit. The spatial mean over $\Lambda$ converges to that value as well, by using a fixed inscribed box around each site away from the boundary and then increasing its radius.

For the unweighted minus-box expectation $\mathbb E_\Lambda$,

$$
-\frac1{|\Lambda|}\frac{d}{ds}\log\mathbb E_\Lambda r^{\sum X_z}
=\frac1{|\Lambda|}\sum_{x\in\Lambda}\frac{m_{\Lambda,x}(s)}r .
$$

Integrate from zero to one. The all-minus configuration has log weight $3\beta|\Lambda|+O_\beta(|\partial\Lambda|)$. The pressure is independent of boundary conditions, since the correction is at most a surface term. Its existence also follows by tiling large cubes by fixed cubes and then sending the tile size to infinity, as the change in log partition function is at most $\beta$ per cut edge. The bound above gives dominated convergence and

$$
\int_0^1\frac{m(s)}{1-s}\,ds=L.
\tag{3}
$$

## 3. Gaining from open neighbours

At vertex $x$ set $j_x=1$ on $A\cup B$, $j_x=2$ on the other vertices of $G$, and $j_x=0$ outside $G$. Define

$$
h_x(s)=\frac{m_{\Lambda,x}(s)}{r}
       +j_x K\frac{s}{(1+r)^3},\qquad
g_x(s)=1-\exp\left(-\int_s^1 h_x(t)\,dt\right).
$$

Given the spins, independently declare $Y_x$ open with probability $g_x+(1-g_x)sX_x$. At $s=0$ these are independent sites. At $s=1$ they are the spins themselves. Put $D=1+2K$. We have

$$
g_x' = -(1-g_x)h_x,\qquad
h_x\le D/(1+r),\qquad
g_x\le 1-(1+r)^{-D}\le Dr/(1+r).
\tag{4}
$$

The last inequality uses $D\ge1$. An observation of a closed site multiplies the spin weight by $r^{X_x}$ up to a constant. An open observation multiplies it by $g_x+(1-g_x)sX_x$.

**Local estimate.** In a configuration of observations with $x$ closed, change just a neighbour $y$ from closed to open. For any observations elsewhere, the posterior probability of $X_x=1$ increases by at least

$$
rK\frac{s}{(1+r)^3}.
\tag{5}
$$

To prove this, first fix all spins away from the pair. Before either observation at $x,y$, the four relative weights in order $00,10,01,11$ are

$$
1,\quad a,\quad c,\quad Eac,\qquad
E=e^{4\beta},\qquad e^{-12\beta}\le a,c\le e^{8\beta}.
$$

Indeed, each of the five other neighbours contributes a sign, and the remaining neighbour is initially minus when computing a single flip. With $g=g_y(s)$ the two normalizers for closed-closed and closed-open, dropping common constants, are

$$
Z_0=1+r(a+c)+E r^2 ac,\qquad
Z_1=g(1+ra)+(gr+s)c(1+Era).
$$

Subtracting the two probabilities of $X_x=1$ gives exactly $rs(E-1)ac/(Z_0Z_1)$. Each of $1,a,c,Eac$ divided by $\sqrt{ac}$ is at most $e^{12\beta}$. Hence

$$
Z_0/\sqrt{ac}\le e^{12\beta}(1+r)^2,\qquad
Z_1/\sqrt{ac}\le e^{12\beta}(1+r)[g(1+r)+s]\le e^{12\beta}(1+r)D.
$$

Since $K D=(E-1)e^{-24\beta}$, the conditional gain is at least (5). To remove the conditioning, the open observation reweights the entire previous posterior by the increasing factor $g+(s/r)X_y$. Its exterior marginal therefore increases stochastically by FKG. The conditional probability at $x$ with both observations closed is increasing in the exterior spins. Averaging the conditional gain under the new exterior law and using this monotonicity proves (5). This step accounts for interactions through the rest of the lattice.

**Interpolation.** Write $H$ for the connection event on $Y$. A site is pivotal when switching it from closed to open changes failure to success with all the other observations fixed. On every such pattern at $x\in G$, there are at least $j_x$ distinct open neighbours. A simple witnessing path after the switch must pass through $x$, and it has two incident path edges there unless $x$ is a terminal.

Fix the observations away from $x$, with conditional probability $u$ that $X_x=1$. The hypothetical additional observation that $x$ is closed gives probability $ru/(1-su)$. Starting from the all-closed pattern and adding the observed open sites, (5) gives on pivotal patterns

$$
\frac{ru}{1-su}\ge m_{\Lambda,x}(s)+j_x rK\frac{s}{(1+r)^3}=r h_x(s).
$$

Other switches can only increase the probability. Differentiate the finite product law **conditional on the original spins**, then average. The contribution of $x$ is the expectation over the other observations of the pivotal indicator times

$$
g_x'(1-su)+(1-g_x)u
=(1-g_x)(1-su)\left(\frac{u}{1-su}-h_x\right)\ge0
$$

on the pivotal patterns. No derivative of a posterior is taken. Thus the event probability is nondecreasing. Passing to the endpoints and then increasing $\Lambda$ at fixed $G$ gives the first inequality of (1) by (3) and $\int_0^1 s/(2-s)^3\,ds=1/4$. For the second, sample at density $q_2$, choose a witnessing path deterministically when possible and trim it to have no internal terminals. Independently thin the terminals to $q_1$. Keeping the two endpoints suffices. This proves (1).

At $\beta=0$ the comparison is equality. As a further check, taking $j_x=0$ everywhere works for *any* increasing cylinder event by the all-closed bound alone, giving the known homogeneous product domination at $p$. Conversely, on cubes of volume $V$ the all-minus probability in the infinite law is $\exp(-LV+o(V))$ by the Gibbs property and the uniform surface estimate in Section 2. Testing this decreasing event forces any homogeneous dominated density to be at most $p$. Thus replacing $p$ by either improved parameter for arbitrary increasing events would be false.

## 4. From finite graphs to coexistence

By the site theorem of Grimmett and Marstrand [GM], for $q_2>p_c$ some finite $k$ has site threshold strictly below $q_2$ in the slab $S=\mathbb Z^2\times\{0,\ldots,k\}$. Take $G$ to be $[-n,n]^2\times\{0,\ldots,k\}$ with its induced edges, $A$ a fixed vertex of positive Bernoulli survival probability and $B$ the lateral boundary. For large $n$ the sets are disjoint. The right side of (1) is bounded below independently of $n$ by a positive constant. Taking the decreasing limit gives positive probability of an infinite plus path in $S$ from that vertex under $\mu_\beta^-$. The spin law in this argument is always the restriction of the full-space state.

Existence of an infinite plus cluster in this slab is a tail event, since finite changes cannot destroy or create all infinite paths in a locally finite graph. The minus state is tail trivial. Indeed, it is the minimal Gibbs measure by finite-volume boundary comparison. Conditioning on a tail event of probability strictly between zero and one and on its complement would yield two Gibbs measures, both dominating this minimum and averaging to it, hence both equal to it. The plus state is handled by spin flip. Thus plus existence is almost sure under the minus state and also under the plus state by monotonicity. Spin flip gives minus existence under each. Stationarity and finite energy allow Burton–Keane [BK] for each sign in full space. No uniqueness assertion in the slab is needed.

## 5. Size and limits of the improvement

The site threshold satisfies $1/5\le p_c<1/2$ by counting nonbacktracking paths and by Campanino–Russo [CR]. The function $L$ decreases strictly and continuously from $\log 2$. Indeed in free boxes the log partition function derivative is the sum of edge correlations, nonnegative by Griffiths and bounded above per edge by $\tanh(6\beta)$ by conditioning on the other spins. Integration and the box limit show that for $0\le v<w$,

$$
-3(w-v)\le L(w)-L(v)\le -3(1-\tanh(6w))(w-v)<0.
$$

Put $\beta_0=\frac{1}{2}\log(100/67)$. We check that $q_2(\beta)<1/5$ for **all** $\beta\ge\beta_0$. We give the short finite-sum argument, also useful below.

For a $d$-regular bipartite graph on $N$ vertices, put nonnegative weights on a finite alphabet at each vertex (same weights everywhere) and the same symmetric nonnegative interaction factor on each edge. Its partition sum is at most $Z(K_{d,d})^{N/(2d)}$ for those weights. To see this, sum out the right side, leaving a product of functions of the $d$ left neighbours at each right vertex. Integrate against the product of the left vertex weights. Each left variable occurs in $d$ functions. Apply Hölder of exponent $d$ to these functions one variable at a time. This bounds the integral by the product of their $L^d$ norms, since successive integrals of their $d$th powers commute. Each norm to power $d$ is precisely the complete bipartite partition sum.

On even cubic tori use unit vertex weights and factor $w=67/100$ for disagreement, one for agreement. This removes the aligned energy from the partition sum, so the limiting log sum per vertex is $L(\beta_0)$. With $d=6$ the bound gives

$$
e^{12L(\beta_0)}
\le \sum_{i,j=0}^6 {6\choose i}{6\choose j}w^{6(i+j)-2ij}
< (50/41)^{12}.
$$

Since $K\le e^{-20\beta}\le w^{10}<1/50$ here, $1-q_2=e^{-L-K/2}>(41/50)(99/100)>4/5$. The rational arithmetic is included in the verifier. Also $\beta_0<\beta_c$, since $\tanh\beta_0=33/167<1/5$. For completeness, wire plus boundary spins to a ghost vertex. The magnetization is the correlation to the ghost in the zero-field graph. Expanding each edge factor as $\cosh\beta(1+\sigma_i\sigma_j\tanh\beta)$ gives even edge sets in the denominator and edge sets odd just at the source and ghost in the numerator. Removing a simple source-to-ghost path leaves an even set. Thus the magnetization is bounded by the sum of $(\tanh\beta)^\ell$ over such paths, at most $6\cdot5^{\ell-1}$ paths of length $\ell$ (retain edge multiplicities). Their minimum length tends to infinity, proving the claim whenever $5\tanh\beta<1$.

Consequently $b\in(0,\beta_0)$ exists uniquely. For $t\ge0$ we have $K(b+t)\ge K(b)e^{-24t}$ by the defining quadratic and monotonicity of $u(1+2u)$ for $u\ge0$. Also $K(b)\le z^5(1-z)\le 1/6$ with $z=e^{-4b}$, by maximization on $[0,1]$. If $0\le t\le K(b)/12$, then

$$
L(b+t)+K(b+t)/2\ \ge\ L(b)-K(b)/4+K(b)e^{-2K(b)}/2>L(b).
$$

Here $e^{-2K(b)}\ge1-2K(b)\ge2/3$. For $\beta<b$ already $L(\beta)>L(b)$. This proves (2) and shows its right endpoint is below $\beta_0$. Continuity on the compact interval gives a minimum of $q_2$ strictly above $p_c$, so [GM] supplies a single slab thickness. These conclusions use no numerical estimate of either critical point and no temperature monotonicity of spin percolation.

## 6. A strict gap after optimizing the slab width

We also obtain a strict extension relative to the best slab comparison. Write $S_l=\mathbb Z^2\times\{1,\ldots,l\}$, $c_l=p_c^{\rm site}(S_l)$, and let $P_l(\beta)$ be the largest homogeneous independent site parameter dominated by the restriction of $\mu_\beta^-$ to $S_l$. Define

$$
B_*=\sup\{\beta\ge0:\ P_l(\beta)\ge c_l\text{ for some finite }l\}.
$$

**Slab comparison theorem.** We have $b\le B_*<\beta_0$. For some $\delta>0$ the almost-sure conclusions of Section 1 hold on $[0,B_*+\delta]$, with one fixed finite slab. In particular there is a nonempty open interval of coexistence where **every** such homogeneous slab comparison is strictly subcritical. This claim also excludes the full-space homogeneous method there. We make no claim that arbitrary inhomogeneous comparisons fail on this interval.

We give details since the spins projected onto a slab are generally neither an autonomous slab Ising model nor transitive in the height coordinate.

### 6.1. Void costs per unit area

Throughout this section take $0\le\beta\le\beta_0$ unless stated otherwise. For a finite set of heights $J$, let $R(J)$ be the limit of the negative log probability of all minus on $D_n\times J$, divided by $|D_n|$, where $D_n=[-n,n]^2\cap\mathbb Z^2$. Set $R(\varnothing)=0$ and $a=R(\{1\})$. We will use

$$
R(J)\ge a+(|J|-1)L\quad(J\ne\varnothing),\qquad
R(\{1,\ldots,l\})=a+(l-1)L.
\tag{6}
$$

A uniform locality observation makes the limiting conditioning operations precise. Add any nonpositive fields, including minus pins, and flip signs. In a larger box with plus boundary and nonnegative fields, forcing the exterior vertex boundary of a smaller cube of radius $n$ to plus changes its centre magnetization by at most the zero-field plus-boundary magnetization of that smaller cube. Indeed, by the Griffiths–Hurst–Sherman inequality [GHS] the covariance of the centre with each boundary site decreases as any nonnegative field increases. Integrate over the added boundary field up to infinity, comparing to the larger free box with all fields initially zero. Its starting magnetization is zero and after forcing the boundary the smaller cube is isolated. Pins follow by limits. This upper bound tends uniformly to zero by the path bound in Section 5 at $\beta_0$. Thus local probabilities with such fields or pins are approximated uniformly by taking the smaller box with minus boundary in the original signs. This works for finitely many pins under $\mu_\beta^-$ by first passing to the larger-box limit, and defines the infinite pin limits independently of exhaustion. It also gives continuity in $\beta$ for fixed pins or fields. Here and below, infinite pinning always denotes a limit of finite operations.

Order $D_n\times J$ by increasing height, then lexicographically within each plane. Factor the all-minus probability into conditional single-site probabilities with earlier entries pinned minus. For interior horizontal positions each factor tends to the one obtained by pinning the complete earlier planes and the same-plane lexicographic past. More precisely one can first keep a fixed minimum distance from the sides, with the above uniform error, then increase that distance. The log factors are bounded by finite energy and a fixed boundary strip has vanishing fraction. This proves existence and gives one cost per height. The first cost is $a$. The same chain rule on three-dimensional cubes gives $L$ for the cost with the entire lower half-space and same-plane past pinned, by the surface estimate of Section 3. Every subsequent plane costs at least $L$ by monotonicity. If the immediately preceding plane is pinned, lower pins have no effect by nearest-neighbour separation in the smaller boxes and the uniform locality bound. Hence its cost equals $L$, proving (6).

For $\beta>0$, $a>L$. Adding the pin directly below a site strictly increases its conditional probability of minus even with the same-plane past pinned. Indeed, conditional on the rest, the adjacent pair has strictly positive covariance by its four-entry table in Section 3 with no observation factors. This has a positive lower bound for fixed $\beta>0$ since the possible surrounding spins form a finite set. Averaging preserves this lower bound by total covariance, as the two conditional means are increasing in the remaining spins and the remaining law is associated. Pass first through finite pins and boxes. Further minus pins only help. Both $a$ and $L$ are continuous. Also $a$ decreases strictly. In the free zero-field box the derivative of the log probability of all minus on a finite planar square is a sum, over edges, of the conditional edge correlation minus the original correlation. Every summand is nonnegative by expanding the all-minus indicator after spin flip and using Griffiths inequalities. For internal edges of the square the difference is at least $1-\tanh(6\beta)$. Integrate between temperatures before taking the box and area limits. Free and minus limits coincide in this range by the magnetization bound and monotone comparison.

### 6.2. Balancing the layers

We prove the exact identity

$$
P_l(\beta)=1-\exp(-\lambda_l),\qquad
\lambda_l=R(\{1,\ldots,l\})/l=L+(a-L)/l .
\tag{7}
$$

The upper bound is the all-minus test. The reverse inequality needs care because the layers have different environments. If $\beta=0$ it is immediate. Fix $\beta>0$ and $l$. For $\mathbf u\ge0$, let

$$
F(\mathbf u)=\lim_n -|D_n|^{-1}\log\mathbb E_{\mu_\beta^-}
\exp\left(-\sum_{i=1}^l u_i\sum_{x\in D_n\times\{i\}}X_x\right).
$$

Its partial derivative in $u_i$ is $m_i(\mathbf u)$, the plus probability at height $i$ with the same weights on the entire slab. Indeed the finite derivatives are averages of tilted one-site probabilities. The locality estimate gives uniform convergence on compact parameter sets by the interior and boundary strip argument. Integrating from zero gives the limit and the derivative assertion. By conditioning on the neighbours,

$$
0<m_i(\mathbf u)\le \min(1,e^{12\beta-u_i}).
$$

Taking coordinates in $J$ to infinity and the others zero yields $R(J)$, since the same bound controls the integral tail uniformly in $n$. More generally,

$$
|F(\mathbf u)-R(J)|\le\sum_{i\notin J}u_i+e^{12\beta}\sum_{i\in J}e^{-u_i}.
\tag{8}
$$

Choose rates $v_i=e^{w_i}>0$. We want $\int_0^\infty v_i m_i(t\mathbf v)\,dt=\lambda_l$ simultaneously. Minimize on $\sum_i w_i=0$ the function

$$
\Phi(\mathbf w)=\int_{-\infty}^{\infty}
[F((e^{w_i-y})_i)-F((e^{-y})_i)]\,dy .
$$

Replace each term in this integral by the void cost of indices with exponent at least zero. The total absolute error is bounded independently of $\mathbf w$, by (8) and the integrability on the respective half-lines of $e^{-z}$ for $z>0$ and $\exp(-e^{-z})$ for $z<0$. Sort $w_{i_1}\ge\cdots\ge w_{i_l}$ and set $J_j=\{i_1,\ldots,i_j\}$. The resulting step-function integral is

$$
\sum_{j=1}^{l-1}(w_{i_j}-w_{i_{j+1}})(R(J_j)-j\lambda_l),
$$

by summing the lengths of the steps and using $\sum_i w_i=0$. Each bracket is at least $(1-j/l)(a-L)>0$ by (6). Thus a minimum exists since the range of the coordinates tends to infinity along any unbounded sequence escaping compact sets in the hyperplane. For $l=1$ just take $w_1=0$. Differentiating the original integral is justified locally by the bound on $m_i$ at both ends. Its $i$th partial derivative is $\int_0^\infty v_i m_i(t\mathbf v)\,dt$ by $t=e^{-y}$. These derivatives are equal at a constrained minimum and sum to $R(J_l)$ by integrating the derivative of $F(t\mathbf v)$. This proves the balancing assertion.

### 6.3. A strict gain on a fixed slab

For any finite event on sites of $S_l$, at time $t\in[0,\infty)$ use the observation rule of Section 3 with layer-specific $r_i=e^{-v_i t}$ and $s_i=1-r_i$. Put

$$
h_i(t)=v_i m_i(t\mathbf v)+\eta\,\mathbf{1}_{[1,2]}(t),\qquad
g_i(t)=1-\exp\left(-\int_t^\infty h_i(u)\,du\right).
$$

For a site at height $i$, define $u$ as in Section 3. The pivotal derivative has sign given by

$$
v_i\frac{r_i u}{1-s_i u}-h_i(t).
$$

The fraction is the posterior plus probability with an extra closed observation at that site. It is at least $m_i(t\mathbf v)$, by changing every other observation to closed and extending the closed observations to the whole slab by a finite exhaustion. Hence $\eta=0$ works for all increasing cylinder events. At the balanced rates the starting distribution is independent with density $1-e^{-\lambda_l}$, proving (7).

For a connection between disjoint terminal sets, **every** pivotal has an open neighbour, even at a terminal. On $[1,2]$, changing that neighbour from a closed observation to an open observation improves the fraction by a uniformly positive amount. It suffices to change closed to unobserved, since an open observation then only increases it. Given the other spins, the improvement for this first change, in the notation of Section 3 and with neighbour height $j$, is

$$
\frac{r_i(1-r_j)(E-1)ac}
{(1+r_i a+r_j c+E r_i r_j ac)(1+r_i a+c+E r_i ac)}.
$$

As before the exterior marginal changes in the favourable direction. For fixed positive rates and positive $\beta$, the minimum over the compact time interval, finitely many layer pairs and bounded closed ranges of $a,c$ from Section 3 is positive. It stays bounded away from zero for nearby positive temperatures in $[0,\beta_0]$. Choose $\eta>0$ below this bound times $\min_i v_i$. The derivative is again nonnegative almost everywhere. This proof is on each finite event under the infinite law, with the posterior comparisons justified by finite boxes and limits. As $t\to\infty$ the observations converge to the spins. We obtain a connection bound as in (1) with **all** sites, including terminals, at density $1-\exp(-\lambda_l-\eta)$ on this slab. With those same rates, the starting layer densities vary continuously with $\beta$ by locality and the integrable bound on $v_i m_i$. Balance need only hold at the chosen temperature.

### 6.4. The best width

By the appendix, at $\beta_0$ even the maximal homogeneous comparison on any slab has exponentially decaying connections. In fact $P_l(\beta_0)<c_l$. The one- and two-plane bounds used to obtain (9) are strict with uniform slack, including when outside layers are assigned probability zero. In the one-layer case the cross-boundary test also follows from $d_z\ge1/2>(3/5)^2$. Increasing the homogeneous density a little still satisfies (9) and hence gives exponential decay. The same exclusion applies for every $\beta\ge\beta_0$ by the appendix.

Since $\lambda_l\to L$ uniformly here and $c_l\downarrow p_c$ by [GM], $B_*\ge b$. A sequence of feasible temperatures approaching $B_*$ either has a subsequence with widths tending to infinity, giving $B_*\le b$, or has a constant-width subsequence, giving $P_l(B_*)\ge c_l$ at that width by continuity. In either case $B_*<\beta_0$. If $B_*=b$, (2) suffices. Otherwise the constant width works at all lower temperatures by strict decrease in (7). At $B_*$ the strict connection gain from Section 6.3 puts every starting density above $c_l$, also throughout a small right neighbourhood by continuity. Apply the finite-to-infinite argument of Section 4 within this slab. This proves the slab comparison theorem.

## Appendix. A near-critical obstruction even for alternating site probabilities

Consider an independent site field whose probabilities in plane $z$ are $p_z$ and $t_z$ according to the parity of the sum of the first two coordinates. Allow arbitrary variation with $z$. If the plus field under $\mu_\beta^-$ stochastically dominates it and $\beta\ge\beta_0$, then uniformly in this profile and the starting vertex, its probability of connection to distance $n$ is at most

$$
C_0(1001/1000)^{-n}
$$

for an absolute finite $C_0$. This also applies to comparisons on any fixed slab by setting outside probabilities to zero. The exponential bound concerns only the independent field. It proves the cubic obstruction anticipated for homogeneous domination in [JL2, Remark 4] and excludes this larger class of alternatives.

### A.1. One and two layers

Write $d_z=(1-p_z)(1-t_z)$. Then

$$
d_z\ge 1/2,\qquad d_z d_{z+1}\ge(3/5)^2.
\tag{9}
$$

Indeed, consider an even square with $N$ sites per layer in one or two consecutive layers. Its probability of all minus is at most $d_z^{N/2}$ or $(d_zd_{z+1})^{N/2}$ by domination. It is at least the probability in the free induced graph at $\beta_0$. To see this, use finite minus boundary boxes, flip spins and expand the resulting all-plus indicator into spin products with nonnegative coefficients. Griffiths inequalities [GKS] permit removing the positive boundary fields and reducing or deleting couplings. Positive fields can equivalently be treated with a ghost spin by adjoining it to odd products. Pass to the infinite-volume limit.

For this lower bound the all-minus probability is the reciprocal of the partition sum with the aligned energy removed. Adding horizontal periodic edges changes its logarithm by $O(\sqrt N)$. Group the $l=1,2$ spins over each horizontal site as a word. The vertex weight is $w$ to the number of vertical disagreements, and the horizontal interaction is $w$ to the Hamming distance. Apply the bipartite bound in Section 5 with $d=4$. The complete bipartite sums $Z_l$ satisfy $Z_1<16$ and $Z_2<(5/3)^8$ by summing over the four words on one side and raising the conditional one-word sum on the other side to power four. Taking $N$th roots and passing to the limit gives (9). In particular $p_z,t_z\le1/2$.

### A.2. Shortest paths

Use the nearest-neighbour graph distance. A shortest open path has no repeated vertices or edges joining nonconsecutive path vertices. Give each vertex on a path its site probability multiplied by $R=1001/1000$. We bound the sum of these products for shortest-path candidates from one vertex. Relaxing the path constraints overcounts this sum with nonnegative weights. Repeated sites in the relaxation are always counted with multiplicity, with no probabilistic assertion for the relaxed walks.

Break a path at vertical steps. A run consists of its arrival vertex and $m\ge0$ horizontal steps in that layer. Put $x=Rp_z$, $y=Rt_z$ in the order of the two parities starting with the arrival parity, and $v=xy$. From (9), $\sqrt{p_z t_z}\le 1-\sqrt{d_z}<3/10$ by Cauchy–Schwarz. Thus $\sqrt v<1/3$.

After a specified first horizontal step, the generating functions for allowed continuations, paying $u$ per further step, satisfy

$$
F=1+uF+2uJ,\qquad J=1+uF+uJ,\qquad F=\frac{1+u}{1-2u-u^2}.
$$

Here $F$ applies after the first step or straight motion, and $J$ after a turn. Forbid immediate reversal and completing three sides of a unit square, which removes one turn after a turn. These local restrictions suffice for an upper bound.

For a run between vertical steps, state 0 means the preceding run had no horizontal step and state 1 means it did. A zero-length horizontal part forces continuation in the incoming vertical direction and leads to state 0, with weight $x$. For $m\ge1$ there are at most four choices of first direction in state 0 and three in state 1, since reversing the last horizontal direction across a vertical step would create a square shortcut. The outgoing vertical step has one choice for $m=1$ by the same shortcut, and at most two for $m\ge2$. For a specified first direction the sum for $m\ge1$, including the outgoing direction count but leaving the next arrival vertex to its own run, is bounded by

$$
T(x,y)=v\frac{1+8v-v^2+2x(3-v)}{1-6v+v^2}.
$$

Indeed, write $F(u)=F_e(u^2)+uF_o(u^2)$. The respective numerators are $1+v$ and $3-v$ over the displayed denominator. The sum is $v[2(F_e(v)+xF_o(v))-1]$ because of the single outgoing direction at $m=1$.

Weight states 0 and 1 by $1$ and $U=22/25$. Multiplying by the new state weight and dividing by the old telescopes along runs. The resulting row sums are bounded by $x+4UT$ and $x/U+3T$. On the entire region in (9) the following finite polynomial checks hold for either arrival parity, with $C=77/1000$,

$$
d_z^5(x+4UT)\le C,\qquad d_z^5(x/U+3T)\le C.
\tag{10}
$$

Any two successive internal runs, even when immediately returning to the previous layer, have total normalized extension weight at most $C^2/(3/5)^{10}<1$ by (9)–(10). This follows by bounding the next row by $C/d_{z'}^5$ separately for each outgoing neighbour layer $z'$ and then summing the current row. An unpaired row is bounded by $32C$. The initial and final runs have uniformly bounded sums even with four first directions and two vertical choices, by $\sqrt v<1/3$ and the same convergent series. This also covers paths without vertical steps. The state weights are bounded above and away from zero. Summing the geometric series over numbers of runs gives a uniform finite total. Any connection to distance $n$ has a shortest witness with at least $n+1$ vertices. Removing the factors $R$ and using independence on the simple witnesses proves the exponential bound.

### A.3. Finite certificate

For (10) move each left side to the right and multiply by $1-6v+v^2>0$. The verifier expands these polynomials in the two unscaled probabilities on $[0,1/2]^2$. For the interval rescaled to $[0,1]$, the degree-$m$ Bernstein coefficients of the monomial of degree $k$ are $\binom{i}{k}/\binom{m}{k}$ at indices $i=0,\ldots,m$. Use the tensor product in two variables. The basis is nonnegative and sums to one. Recursively halve both axes by midpoint de Casteljau subdivision, clearing positive common denominators. Discard a square only if its lower left corner already has vacancy product below $1/2$. All other terminal squares have strictly positive coefficients. This certifies a continuum of parameters. The script also rejects two stronger trial constants, which tests the arithmetic bounds and does not assert optimality.

## Sources and scope

- [PC-8762](https://openrsi.foundation/openrsi-physics/commons/p/PC-008762/) specifies the zero-field problem and its first milestone.
- [CR] Campanino and Russo, [An upper bound on the critical percolation probability for the three-dimensional cubic lattice](https://math.bme.hu/~balint/oktatas/perkolacio/percolation_papers/campanino_russo.pdf), including Theorem 5.1. Their high-temperature comparison uses the worst single-site conditional probability.
- [LS] Liggett and Steif, [math/0504530](https://arxiv.org/pdf/math/0504530), Theorem 4.1 and the remark following Corollary 4.2. The homogeneous optimum is prior work.
- [JL1] Jiang and Lang, [2503.21147v2](https://arxiv.org/pdf/2503.21147v2), Theorem 1.1 and Remark 3. Their all-high-temperature result concerns triangular-type graphs. Here the slab conclusion is for the cubic graph on the interval stated above.
- [JL2] Jiang and Lang, [2609.29806v1](https://arxiv.org/pdf/2609.29806v1), Theorem 2, Remark 4, Theorem 4, equation (5) and Proposition 2. The connection gain in (1) uses the exact pressure baseline, even if their lower estimate of that pressure is replaced by its true value.
- Jiang and Lang, [2611.27805v1](https://arxiv.org/pdf/2611.27805v1), introduction. The roughening theorem there concerns dimensions at least four.
- [GM] Grimmett and Marstrand, [The supercritical phase of percolation is well behaved](https://www.statslab.cam.ac.uk/~grg1000/papers/procrsa430-439.pdf), pp. 439–440, for independent site percolation.
- [BK] Burton and Keane, [Density and uniqueness in percolation](https://sites.math.northwestern.edu/~auffing/papers/BurtonKeane.pdf), Theorem 2.
- [GHS] Camia, Garban and Newman, [1205.6610v5](https://arxiv.org/pdf/1205.6610v5), Theorem 3.6, for the Griffiths–Hurst–Sherman inequality on finite graphs.
- [GKS] [Geometric analysis of Ising models, Part III](https://arxiv.org/pdf/2509.02850), Theorem A.1, for the classical Griffiths inequalities.

No inference from failure of product domination to failure of Ising percolation is made. The rest of the high-temperature interval, criticality itself and the requested ordered-phase extension remain unresolved here.
