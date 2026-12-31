# A bound on the ratios of total-variation mixing times

## 1. Statement

Let $G_n$ be any sequence in [PC-91622](https://openrsi.foundation/openrsi-physics/commons/p/PC-091622/). Thus the graphs are finite, connected, simple, undirected, vertex-transitive and $d$-regular with fixed $d\ge 3$. Write $N=|V(G_n)|\to\infty$, $L=\log N$, $Q=A/d$ and assume $\lambda_2(Q)\le 1-\delta$ with fixed $\delta>0$. Logs are natural. Use either clock

$$
K_s=\exp(s(Q-I)),\quad s\ge0,
\qquad
P^m=((I+Q)/2)^m,\quad m\in\mathbb Z_{\ge0}.
$$

The second is the official walk. For either kernel $W$ the distance is $\max_x\frac12\sum_y|W(x,y)-1/N|$. All rows give the same distance. Let $t_n(a)$ be its first time at or below $a$ in that clock's own units.

Define

$$
\rho_d=\frac{2\sqrt{d-1}}d,\qquad
B(r)=2\sqrt{1-r^2}\,\operatorname{artanh}\sqrt{1-r^2},
\qquad
h_d=\frac{d-2}{d}\log(d-1)=B(\rho_d).
$$

One explicit choice of constants is

$$
h=h_d,\qquad b=B(\max\{\rho_d,1-\delta\}),\qquad
\kappa=\frac{h-b}{h+b}.
$$

**Theorem.** For each clock and every $0<\beta<\alpha<1$,

$$
\limsup_{n\to\infty}\frac{t_n(\beta)}{t_n(\alpha)}
\ \le\
\min\left\{\frac hb,\,
\left(\frac{\alpha(1-\beta)}{\beta(1-\alpha)}\right)^{\kappa}\right\}.
\tag{1}
$$

In particular the second bound is $((1-\epsilon)/\epsilon)^{2\kappa}$ for the question's pair. It improves the first whenever $b<h$ and $\log((1-\epsilon)/\epsilon)\le 1$, since $\log(h/b)=2\operatorname{artanh}\kappa>2\kappa$. For example at $\epsilon=1/3$ it gives $4^\kappa$. For $b<h$ neither bound forces the ratio to one at any fixed pair.

Section 7 also bounds the time between two interior thresholds by $O((\alpha-\beta)L+\log L)$ uniformly, allowing the thresholds to vary with $n$. In addition, for every fixed $p\in(0,1)$, even without assuming cutoff,

$$
t_n^{\rm lazy}(p)/(2t_n^{\rm cont}(p))\longrightarrow 1.
$$

There is also a cutoff criterion involving only **mean Shannon entropy**. Let $H$ denote row entropy. Take any subsequential limit

$$
E(t)=\lim_n H(K_{tL}(x,\cdot))/L,\qquad t\ge0.
$$

The lazy version with $\lfloor 2tL\rfloor$ has the same limits. If cutoff fails, there exists such a limit and a nonempty open interval on which $E'_+(s)-E'_+(t)\ge c(t-s)$ for all $s<t$ in that interval, with $c>0$. Thus cutoff holds if every limit has singular curvature measure $-E''$, or if every limit has an affine subinterval of positive length in each open interval. Section 6 gives the quantitative version.

**Optional sharpening.** In all these assertions one can use

$$
\begin{aligned}
\sigma&=\max\left\{\rho_d,\,
\lim_{\eta\downarrow0}\limsup_n
\max_{1\le |S|\le N^{1-\eta}}\lambda_{\max}(Q_{S,S})\right\},\\
b&=B(\sigma),\qquad
h=\inf_{k\in\mathbb N,\ k\ge1}\limsup_n H(K_k(x,\cdot))/k .
\end{aligned}
\tag{2}
$$

Indeed $\sigma\le\max\{\rho_d,1-\delta\}$ by decomposing any unit vector supported on $S$ into its constant and orthogonal parts. Its squared constant projection is at most $|S|/N$. We show below that $0<b\le h\le h_d$. Either sharpening can be used separately.

## 2. Two bounds on information gained during an extension

Start a stationary rate-one walk $X$. For $i\le j$ set

$$
Z_n(i,j)=L^{-1}\log\big(N K_{(j-i)L}(X_{iL},X_{jL})\big).
$$

Only nonnegative times are needed. This is at most one, equals one on the diagonal, and has $\Pr(Z_n<-v)\le e^{-vL}$ for $v>0$ by summing over low-density endpoints. On the countable set of rational pairs we may pass to a joint subsequential limit $Z$ by tightness and diagonal extraction. Equivalently one can first clip to $[0,1]$ and use compactness of the countable product. Its laws are translation invariant under admissible shifts. Values on intervals with disjoint interiors are independent, including when endpoints touch. Indeed the conditional law of each new value given the path up to its start is constant by transitivity.

We prove, almost surely, for an extension of length $u\ge0$,

$$
(Z(i,j)-hu)_+\ \le\ Z(i,j+u)\ \le\ (Z(i,j)-bu)_+ .
\tag{3}
$$

The same bounds hold on extending to the left by reversibility. All interval comparisons are first proved at rational times.

### The lower bound on $Z$

The semigroup identity retaining just the observed intermediate vertex bounds the loss in $L Z_n$ by the information $-\log K_{uL}(X_{jL},X_{(j+u)L})$. This information is at most $(h_d u+o(1))L$ in probability. To see this, project the simple walk from the infinite $d$-regular covering tree. At positive radius the outward jump probability is $(d-1)/d$. The number of visits to the root is almost surely finite by biased gambler's ruin, and the jump count is Poisson with mean $uL$. Thus the graph endpoint lies with high probability in a ball of radius $((d-2)u/d+o(1))L$, of size at most $\exp((h_d u+o(1))L)$. On any set of size $M$ the mass at probabilities below $e^{-v}/M$ is at most $e^{-v}$.

For the entropy choice of $h$, split the extension into blocks of fixed length $k$ and a remainder shorter than $k$. Their information values are independent by transitivity and the full information is bounded by their sum. Each has uniformly bounded second moment for fixed $k$. Indeed a specific realized path of $m$ jumps in duration $r\in(0,k]$ has probability $e^{-r}(r/d)^m/m!$ when only its jump count and neighbor choices are specified. Its negative log dominates the endpoint information and has bounded second moment uniformly in $r$, by Poisson moments and boundedness of $r\log^2 r$ near zero. A zero duration costs zero. Chebyshev's inequality followed by the infimum over $k$ gives the asserted loss bound. The tree estimate also bounds the mean entropy per unit time as $k\to\infty$ uniformly in $n$. On the tree the entropy is at most the entropy of its radius plus the expected log sphere size. The radius has mean at most $k$ and hence entropy $O(\log(k+2))$ by comparison with a geometric law of mean $k$. Its mean divided by $k$ tends to $(d-2)/d$ by the jump law and uniform integrability. Projection cannot increase entropy.

## 3. The upper bound on $Z$ via decay of moments

Use uniform probability $\pi$ for integrals and inner products. Write $\sigma$ for either spectral bound above. For any nonzero nonnegative subprobability density $f$ ($\pi f\le1$), let $f_s=K_s f$, $1<p<2$, $M(s)=\pi f_s^p$, $g=f_s^{p/2}$. Fix $\xi>0$. Whenever $M(s)\ge N^\xi$,

$$
\langle g,Qg\rangle/M(s)\le \sigma+o(1)
\tag{4}
$$

uniformly in $f,s$. In fact the part of $g$ above $N^{\xi/4}$, obtained by zeroing out all other entries, has support at most $N^{1-\xi/(2p)}$ by $\pi f_s\le1$. The removed part has norm at most $N^{\xi/4}$ compared with $\|g\|_2\ge N^{\xi/2}$. Apply the small-set bound and $\|Q\|_{2\to2}\le1$. This also proves (4) with the explicit gap choice.

Put $a=2/p-1$ and define on $[0,1]$

$$
\psi_p(r)=1-r\cosh(a\operatorname{arcosh}(1/r))
$$

with continuous endpoint values. It is decreasing and convex. Indeed $C(x)=\cosh(a\operatorname{arcosh}x)$ is concave for $x\ge1$. At $x=\cosh v$ the sign of $C''$ for $v>0$ is the sign of $a\tanh v-\tanh(av)\le0$. Thus $rC(1/r)$ is concave by differentiation, and increasing since $C(x)-xC'(x)\ge C(1)-C'(1)=1-a^2$.

Differentiate the moment and symmetrize over oriented edges. For $A=f_s(x),D=f_s(y)$ give $(x,y)$ weight $\pi(x)Q(x,y)(A^p+D^p)/(2M(s))$. These weights sum to one. Under them let $R=2(AD)^{p/2}/(A^p+D^p)$, ignoring zero weights. Then

$$
-\frac{M'(s)}{pM(s)}
=\mathbb E\frac{(A-D)(A^{p-1}-D^{p-1})}{A^p+D^p}
=\mathbb E\psi_p(R)
\ \ge\ \psi_p\!\left(\frac{\langle g,Qg\rangle}{M(s)}\right).
\tag{5}
$$

The middle equality follows by putting $v=(p/2)|\log(A/D)|$, so $R=1/\cosh v$, with zeros handled by continuity. In particular the moment is nonincreasing. For fixed $0<r<1$,

$$
\lim_{p\downarrow1}\frac{p\psi_p(r)}{p-1}
=2\sqrt{1-r^2}\operatorname{arcosh}(1/r)=B(r).
$$

For any $0<c<b$ choose $p$ sufficiently close to one. By (4) and (5), for each fixed $\xi>0$ and all sufficiently large $n$,

$$
M(uL)\le\max\{N^\xi,M(0)N^{-(p-1)cu}\}.
\tag{6}
$$

Indeed the differential inequality holds until the first crossing of $N^\xi$ and the moment stays below thereafter.

To apply this to a path, condition on the start $x$ of $[i,j]$. Let $f$ be the density of its endpoint with respect to $\pi$, set to zero wherever that density exceeds $N^z$, for $z\ge0$. Then $M(0)\le N^{(p-1)z}$. The law restricted to $Z_n(i,j)\le z$ and propagated for $uL$ has density $K_{uL}f$ by symmetry. The set where the **unrestricted** extended density exceeds $N^y$ has $\pi$-mass at most $N^{-y}$. Hölder’s inequality therefore gives

$$
\Pr\{Z_n(i,j)\le z,\ Z_n(i,j+u)>y\}
\le \left(\max\{N^\xi,N^{(p-1)(z-cu)}\}N^{-(p-1)y}\right)^{1/p}.
\tag{7}
$$

For $y>\max(0,z-cu)$ choose $0<\xi<(p-1)y$ to make this vanish. Using the open events with first inequality strict, countably many rational $z,y$ and $c\uparrow b$ gives the other half of (3). Applying (3) from a diagonal point with sufficiently small $u$ proves $b\le h$.

## 4. A common limit for the two clocks

By (3), $Z$ extends continuously to all real interval endpoints, with Lipschitz constant $h$ in each endpoint on its domain. Stationarity, independence on disjoint interiors and (3) pass to this extension by approximation. We can include any fixed finite set of real times in the original extraction. Its joint limit is uniquely prescribed by the rational values, since the same bounds hold for these additional pairs. Thus finite-dimensional convergence holds along the chosen subsequence at real times too.

For the lazy walk use $\lfloor2iL\rfloor,\lfloor2jL\rfloor$ as endpoints and the difference of these integers as the kernel power. Couple both stationary walks by a common stationary simple jump chain, with independent clock processes, Poisson for the first and Bernoulli with parameter $1/2$ at each tick for the second. At any fixed finite list of rescaled times the jump counts differ by at most $L^{2/3}$ with probability tending to one by Chebyshev. Each pair of observed vertices for one clock then has at most $\exp(O_d(L^{2/3}))$ possible partners for the other, in either direction, using graph distance at both endpoints.

For clarity, if two coupled outcomes of laws $p_1,p_2$ are in a relation with at most $M$ partners in either direction, the probability of being in the relation **and** having log masses differ by more than $\log M+v$ is at most $2e^{-v}$. For one tail sum the smaller mass bound $e^{-v}p_2(y)/M$ over the partners of $y$, then sum over $y$. Reverse the roles for the other tail. This counting argument also appears for equal laws in [OpenAI Codex and Cinna Davis](https://itsdavis.com/solved-conjectures/results/transitive-expander-cutoff/reach/). Here the pair masses are $N^{-1}$ times the respective transition entries. Consequently the two scaled log densities differ by $o_{\Pr}(1)$. Their means also agree in the limit by the exponential lower-tail estimate in Section 2, valid for both clocks. In particular $E(t)=1-\mathbb E Z(0,t)$ along this subsequence.

Define

$$
R_s=\inf\{t\ge0: Z(s,s+t)=0\},\qquad
F(t)=\Pr(R_0>t).
$$

By (3) the zero set in length is $[R_s,\infty)$ and $1/h\le R_s\le1/b$. For either clock write $D_n(t)$ for TV at time $tL$ or $\lfloor 2tL\rfloor$, respectively. At every continuity point of $F$,

$$
D_n(t)\longrightarrow F(t).
\tag{8}
$$

To see the lower bound, the set of row densities above $N^v$ has stationary mass at most $N^{-v}$, so the limit inferior dominates $\Pr(Z(0,t)>v)$ for each $v>0$. Let $v$ decrease to zero. For the upper bound split the row at time $t-w$ for $0<w<t$ at this same threshold. The high-density component contributes at most its mass. The other component has density of $L^2(\pi)$ norm at most $N^{v/2}$. After the remaining steps its deviation from its own mass times uniform has TV at most $\tfrac12 N^{v/2}\exp(-\delta wL+O(1))$ by the spectral gap. The lazy spectrum lies in $[0,1]$. For $0<v<2\delta w$ the limit superior is thus at most $\Pr(Z(0,t-w)\ge v)\le F(t-w)$. Send $w$ down to zero. At $t=0$ the claim follows directly.

## 5. Sliding intervals and the ratio bound

If $b=h$, the bounds on $R_s$ give $R_s=1/h$. Then (8) gives cutoff at $L/h$ and $2L/h$ respectively, proving both assertions about times. Suppose $b<h$ and put $\kappa=(h-b)/(h+b)$. Fix $0<u\le t$. Consider length-$t$ intervals $[0,t]$ and $[u,t+u]$. Center between them the interval

$$
J=[(u-\kappa u)/2,\ t+(u+\kappa u)/2]
$$

of length $t+\kappa u$. If $Z(J)>0$, then **both** short intervals have positive $Z$. To obtain the first, remove $(1+\kappa)u/2$ on the right, then add $(1-\kappa)u/2$ on the left. By (3), removal from an interval of positive value gains at least $b$ per unit time. Addition costs at most $h$ per unit time. The net lower bound on the change is zero since $b(1+\kappa)=h(1-\kappa)$. The second short interval follows by reflection.

Let $A_j$ be the event of positive value on $[ju,ju+t]$. Stationarity and the inclusion just proved give

$$
\Pr(A_j\setminus A_{j+1})\le F(t)-F(t+\kappa u).
$$

With $m=\lceil t/u\rceil$, $A_0$ and $A_m$ are independent. The event $A_0\setminus A_m$ requires at least one transition from true to false, whence

$$
F(t)(1-F(t))\le \lceil t/u\rceil [F(t)-F(t+\kappa u)] .
\tag{9}
$$

For $u=t$ this also gives $F((1+\kappa)t)\le F(t)^2$. Letting $u\downarrow0$ at differentiability points yields

$$
-F'(t)\ge \frac{F(t)(1-F(t))}{\kappa t}\quad\text{a.e.}
\tag{10}
$$

This rules out an interior plateau, including one flanked by jumps. Write $\ell(p)=\log(p/(1-p))$. Where $s<t$ and $0<F(t)\le F(s)<1$, the total decrease of the monotone function $\ell(F)$ dominates the integral of its a.e. rate of decrease. Thus

$$
\log(t/s)\le\kappa[\ell(F(s))-\ell(F(t))].
\tag{11}
$$

No absolute continuity of $F$ is assumed.

For $0<p<1$ set $T(p)=\inf\{t:F(t)\le p\}$. At all positive times strictly before $T(p)$ one has $F>p$, and at all later times $F<p$ by monotonicity, right continuity and (9). Squeezing with continuity points in (8) gives $t_n(p)/L\to T(p)$ for the continuous clock and $t_n(p)/(2L)\to T(p)$ for the lazy one. If $T(\alpha)<T(\beta)$, choose $T(\alpha)<s<t<T(\beta)$. Then $\beta<F(t)\le F(s)<\alpha$. Let $s$ decrease and $t$ increase to the respective endpoints in (11). This gives the second bound in (1), with equality of the times trivial. Their range $[1/h,1/b]$ gives the first bound. Both normalized times at $p$ converge to the same strictly positive value along this extraction. Every subsequence admits such a further subsequence, proving both (1) and the fixed-threshold comparison between clocks.

## 6. An obstruction visible in the mean entropy

For $0\le i<j\le k<l$, almost surely

$$
Z(j,k)+Z(i,l)-Z(i,k)-Z(j,l)\ge0.
\tag{12}
$$

In the finite walk the corresponding difference times $L$ is the log likelihood ratio of the joint law of the two inner vertices given the two outer vertices against the product of its conditional marginals. Indeed the ratio is $K_{jk}K_{il}/(K_{ik}K_{jl})$, with subscripts here abbreviating the observed transition entries at the indicated times. When $j=k$ the joint law is concentrated on the diagonal. In either case the chance the log ratio is below $-vL$ is at most $e^{-vL}$ under the joint law. Pass to rational limits and use continuity.

For $0<s<t$ and $0<w<s$ the nonnegative difference

$$
[Z(w,s)-Z(0,s)]-[Z(w,t)-Z(0,t)]
$$

has expectation $E(s)-E(s-w)-E(t)+E(t-w)$, so $E$ is concave by continuity and the midpoint inequality. To obtain right derivatives use instead
$[Z(w,w+s)-Z(0,w+s)]-[Z(w,w+t)-Z(0,w+t)]$.
On $\{Z(w,w+s)>0,\ Z(w,w+t)=0\}$, the second bracket vanishes and the first is at least $\min\{bw,Z(w,w+s)\}$ by (3). By stationarity the expectation divided by $w$ is at least

$$
\mathbb E\left[
\mathbf{1}_{\{s<R_0\le t\}}\min\{b,Z(0,s)/w\}
\right].
$$

Taking $w\downarrow0$ yields

$$
E'_+(s)-E'_+(t)\ge b[F(s)-F(t)] .
\tag{13}
$$

Equivalently the curvature measure $-E''$ dominates $b$ times the law of $R_0$. If cutoff fails, extract along a subsequence with a complementary ratio bounded away from one. Section 5 gives an interval of positive length between the two limiting times on which $\epsilon<F<1-\epsilon$. There (10) and (13) imply

$$
E'_+(s)-E'_+(t)\ge
\frac{b\epsilon(1-\epsilon)}{\kappa}\log(t/s)
\ge \frac{b^2\epsilon(1-\epsilon)}{\kappa}(t-s).
$$

This proves the criterion in Section 1. A nondegenerate distribution with a continuously descending survival function is still compatible with the ratio inequality. Ruling out all such behavior, or realizing it on graphs in the question, remains open here.

## 7. Finite bounds without passage to a limiting profile

Here is a second argument for the exclusion of plateaus. It gives rates and also works for thresholds that depend on $n$. Fix $0<\eta<1/2$. Uniformly for $\eta\le\beta<\alpha\le1-\eta$, in either clock,

$$
t_n(\beta)-t_n(\alpha)
\le C\big((\alpha-\beta)L+\log L\big).
\tag{14}
$$

Moreover, uniformly for $\eta\le p\le1-\eta$,

$$
|t_n^{\rm lazy}(p)-2t_n^{\rm cont}(p)|\le C\sqrt{L\log L}.
\tag{15}
$$

Here and below $C$ may depend on $d,\delta,\eta$, and $n$ is sufficiently large.

Work in the native time units of a single clock, writing $W_t$ for the kernel, $D(t)$ for TV, and $X$ for the stationary walk. Define

$$
A(s,t)=\{N W_t(X_s,X_{s+t})>M\},\quad
q_t=\Pr(A(0,t)),\qquad M=L^6,\quad r=\lceil 12\log L/\delta\rceil .
$$

For both clocks the mean-zero contraction at lag $r$ is at most $e^{-\delta r/2}$. Splitting at density $M$ as in Section 4 gives

$$
D(t+r)\le q_t+L^{-3},\qquad q_t\le D(t)+M^{-1}.
$$

On the complement of $A(0,t)$ the endpoint sublaw from a fixed start has density bounded by $M$. After another $r$ units it is within $L^{-3}$ in TV of its mass times uniform. Since the longer interval's high-density set has stationary mass at most $1/M$,

$$
\Pr(A(0,t+r)\setminus A(0,t))\le L^{-3}+M^{-1}.
$$

By reversal the same holds with $A(r,t)$ in place of $A(0,t)$. Consequently
$\Pr(A(0,t)\setminus A(r,t))\le q_t-q_{t+r}+2(L^{-3}+M^{-1})$.
Slide by $r$ as in Section 5 and use independence at shift $\lceil t/r\rceil r$. For $t>0$ this gives

$$
D(t)-D(t+2r)\ \ge\ \frac{q_t(1-q_t)}{\lceil t/r\rceil}-6L^{-3}.
\tag{16}
$$

The gap bound $D(t)\le\sqrt N e^{-\delta t/2}/2$ gives $t_n(\eta)\le C L$. Starting at $t_n(\alpha)$, take steps of size $2r$ ending strictly before $t_n(\beta)$. During each such step $q_t$ lies between $\eta/2$ and $1-\eta/2$ by the two comparisons above. Hence each step costs at least $c_\eta r/L$ in TV for some positive constant depending also on the gap. Their total cost is at most $\alpha-\beta$, and at most one further step reaches $t_n(\beta)$. This proves (14).

Finally compare the clocks at a continuous time $s$ and integer $m$ with $|m-2s|\le1$, both at most $C L$. From a fixed common start the jump-count coupling gives endpoints at graph distance at most $R=C_1\sqrt{L\log L}$ except with probability at most $L^{-4}$. Indeed for jump counts of mean $\mu\le CL$ the centered log moment generating function is bounded by $\mu(e^\theta-1-\theta)\le CL\theta^2$ for $|\theta|\le1$, for both Poisson and binomial counts. Taking $\theta$ of either sign with magnitude proportional to $R/L$ and $C_1$ large gives the claim.

Suppose the first clock is at distance at most $p$. Let $S$ be the set where the second clock's density exceeds $M\exp(C_2R)$. Its $R$-neighborhood has stationary mass at most $1/M$ for $C_2$ large enough, since every radius-$R$ ball has size at most $\exp(C_2R)$. By the coupling, the second clock is in $S$ with probability at most $p+1/M+L^{-4}$. Evolve the second clock for $\lceil C_3 R\rceil$ more units. Taking $C_3$ sufficiently large, the low-density part has TV error at most

$$
\tfrac12\sqrt{M\exp(C_2 R)}\exp(-\delta C_3 R/2)\le L^{-4}.
$$

Thus when the first clock reaches $p$, the second reaches $p+O(L^{-4})$ by the matched time plus $O(R)$. By (14) with $\eta/2$ the remaining time to $p$ is $O(\log L)$. Using each clock as the first proves (15).
