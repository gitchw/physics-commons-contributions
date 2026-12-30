# Bounds on a possible jump at critical density in the square-lattice frog model

## 1. Result

Fix $t>0$. At each site of $\mathbb Z^2$ put an independent Poisson number of frogs of mean $\lambda$. Activate precisely the frogs at the origin, with no extra frog. After activation a frog performs an independent nearest-neighbour simple random walk of total jump rate one for time $t$. Visits activate all frogs at the visited site. Write $\theta_t(\lambda)$ for the probability that infinitely many sites are visited and $\lambda_c(t)=\inf\{\lambda:\theta_t(\lambda)>0\}$. Set

$$
J(t)=\theta_t(\lambda_c(t)),\qquad
L=\log 2,\quad F=1-e^{-t},\quad u=\lambda F/4,\quad u_c=\lambda_c(t)F/4.
$$

Let $\Theta(p)$ denote the infinite-cluster probability at the origin for independent nearest-neighbour **bond** percolation on the square lattice. For $N\sim{\rm Poisson}(t)$ write $r_k=\Pr(N\ge k)/F$ for $k\ge1$ and $\rho=r_2=1-t/(e^t-1)$. Thus $u$ is the intensity per first direction and $\rho$ is the probability of a second jump conditional on making a first.

**Theorem.** With the explicit $K,U,D$ below, for every fixed $t>0$,

$$
u_c\le U=\frac{L}{1+K\rho/4}\le\frac{L}{1+\rho/4}<L,
\qquad
J(t)\le\min\left\{1-e^{-4U},\ \Theta\big(1-e^{-(U+D)}\big)\right\}. \tag{1}
$$

If $L-D\ge L/(1+t)$, then also $u_c\ge L-D$. This condition holds for all sufficiently small positive $t$. In particular,

$$
\frac{L}{4}\ \le\
\liminf_{t\downarrow0}\left(\lambda_c(t)-\frac{4L}{t}\right)
\ \le\
\limsup_{t\downarrow0}\left(\lambda_c(t)-\frac{4L}{t}\right)
\ \le\ L. \tag{2}
$$

The bond parameter in (1) is $1/2+(3L/32)t+O(t^2)$ as $t\downarrow0$. Consequently there are absolute constants $C_0,\alpha>0$ such that $J(t)\le C_0 t^\alpha$ for $0<t\le1$. In fact for every $\epsilon>0$ and all sufficiently small $t>0$,

$$
J(t)\le\Theta\left(\tfrac12+(\tfrac{3L}{32}+\epsilon)t\right).
$$

These are bounds on the original critical probability. They leave open whether $J(t)$ vanishes at each positive $t$.

### Constants for (1)

All constants depend only on $t$. Define

$$
y=\frac{L}{1+t},\qquad p=1-e^{-y(1-\rho)},\qquad
M=\sum_{k\ge2} r_k p^{-k}
=\frac{\exp(t(p^{-1}-1))-1}{(1-p)F}-\frac1p.
$$

The last identity follows by summing $\sum_{k=1}^{N}p^{-k}=(p^{-N}-1)/(1-p)$ before taking the expectation. Here $p>0$ is an auxiliary lower bound on singleton opening probabilities, distinct from the bond parameter in (1). Put

$$
K=\max\{1,2(1-4LM)\},\quad B=LpM,\quad W=L+B,\quad R=4L(t+\rho),
\qquad h_m=1-(1-p)^m .
$$

Finally let

$$
H=\max\left(\{3\}\cup
\left\{3+m(h_m^{-1}-1)-(3-m)e^{-R-(3-m)W}:m=1,2,3\right\}\right),
\quad D=\frac{LH p^2 M}{4}. \tag{3}
$$

We have $H\le 3/p$, since $h_m\ge p$, so $D\le B$. Also $1\le K\le2$ and $\rho\le t$ by $\mathbb E[N\mathbf1_{\{N\ge2\}}]=tF$. In particular $U\ge y$.

## 2. Interpolation by entire walk paths

We use the presampled directed ranges of Angel, de la Riva, Hermon and Shi [1, p. 2]. A path born at $x$ supplies arrows **from $x$** to every vertex it visits. Transitivity of directed reachability gives the visited set from the seed. A site along a trajectory has no automatic right to follow its remaining suffix. An empty seed gives just the origin.

For a finite box $\Lambda$ containing the origin, consider the event that the seed reaches $\Lambda^c$. Only walks rooted in $\Lambda$ are needed. Any escaping trajectory visits the boundary along nearest-neighbour steps, so exhaustion gives the infinite-volume survival probability. Each finite-box probability is continuous in $\lambda$ by Poisson marking, and the decreasing limit is upper semicontinuous. Together with monotonicity in $\lambda$ this gives right continuity, so $J(t)$ is the size of any jump at the threshold. Work with these more general Poisson intensities at each site $x$.

* There are independent single-step paths in each direction of intensity $w_x-\beta u\rho$ per direction.
* Each particular ordered walk of length $n\ge2$ starting at $x$ has intensity $\beta u(r_n-r_{n+1})/4^{n-1}$.

Counts of distinct **whole paths** are independent. Here $0\le\beta\le1$ and $w_x\ge\beta u\rho$. Zero-step frogs have no effect. At $\beta=1,\ w_x=u$ the process is exactly the specified model, by Poisson thinning. At $\beta=0$ only independent arrows remain. At intermediate values, the total intensity of walks beginning in any prescribed direction at $x$ is $w_x$.

Let $f$ be the exit probability. For $S\subseteq\Lambda$ containing the origin let $A=A_S$ be the nearest-neighbour adjacency matrix within $S$, let $d(v)=4-\deg_S(v)$, and let $a(v)$ be the probability the seed reaches $v$ using only paths entirely inside $S$. These retained paths have their original intensities. Write $Z$ for the random set of vertices of $\Lambda$ **unable** to reach $\Lambda^c$. The following identities use the same safe-set decomposition as [1, §3] and Mönch and Klippel [2, Proposition 4.1], with a different variation of the path intensities. A singleton below means a walk making exactly one jump. In each summand all vectors refer to its set $S$.

$$
\begin{aligned}
\partial_{w_x} f
&=\sum_{S\ni0,x}\Pr(Z=S)\,a(x)d(x),\\
\partial_\beta f
&=u\sum_{S\ni0}\Pr(Z=S)\sum_{v\in S} d(v)
\sum_{k\ge2}\frac{r_k}{4^{k-1}}\,(A^{k-1}a)(v).
\end{aligned} \tag{4}
$$

To prove (4), fix a deterministic path rooted at $x$. The derivative in its intensity is the probability that adding one copy changes failure into success. If there is such a change, an original path reaches $x$ before the new copy is used and some site on that copy could already reach $\Lambda^c$. On original failure these two reachability conditions also suffice. Indeed a directed witness can be taken simple, so the added copy cannot be needed twice. On $Z=S$ with $0\in S$, every walk born in $S$ stays in $S$, and every vertex outside $S$ in $\Lambda$ escapes without entering $S$. These two conditions characterize $Z=S$. They expose none of the counts of paths wholly inside $S$. Thus the conditional probability of reaching $x\in S$ is $a(x)$.

Changing $w_x$ adds the four possible single steps. Increasing $\beta$ replaces singleton intensity by longer paths with the same first step. Their contributions cancel for exits on step one. For first exit on step $k\ge2$, the total added intensity per unit $\beta$ for any specified prefix of length $k$ is $u r_k/4^{k-1}$. Count the first $k-1$ steps inside $S$ and the final step outside. Symmetry of $A$ gives (4). For fixed $\Lambda$ the total absolute intensity variation is finite. Equivalently one can group paths by rooted range in $\Lambda$ and a single exit flag, obtaining finitely many independent Poisson counts with affine means. This justifies differentiation, with one-sided derivatives at endpoints.

## 3. Two local estimates in the retained process

We will use the following bounds for $0<u\le L$, $w_x\ge y$, and singleton intensities $w_x-\beta u\rho\ge y(1-\rho)$. The latter condition holds on our interpolations because $w_x\ge u\ge y$ there.

For neighbours $x,v\in S$, reaching $x$ is independent of the paths born at $x$ by the simple-witness observation. A single-step path from $x$ to $v$ therefore yields $a(v)\ge p\,a(x)$. Iteration gives

$$
(A^j a)(v)\le (4/p)^j a(v) \qquad(j\ge0). \tag{5}
$$

**Lower estimate off the seed.** If $v\ne0$, reaching $v$ implies reaching a neighbour of $v$, because the activating trajectory visits the preceding site. Thus $(Aa)(v)\ge a(v)$. If $w_x\le L+\delta/2$ everywhere with $\delta\ge0$, set

$$
K_\delta=\max\{1,(1-4LM)/(1-e^{-(L+\delta/2)})\}.
$$

Then

$$
(Aa)(v)\ge K_\delta\,a(v)\quad(v\ne0). \tag{6}
$$

For each reached source, split visits to $v$ by the index of the step. Include first-step hits from walks of **every** positive length. Their union for each reached neighbour $x$ has conditional probability at most $1-e^{-w_x}$ given that $x$ is reached. For hits at step $k\ge2$, sum over possible prefixes in $S$ from each reached source. The contribution from these later hits is bounded by

$$
\sum_{k\ge2}\frac{\beta u r_k}{4^{k-1}}(A^k a)(v)
\le 4LM\,a(v).
$$

Here $(4/p)^k/4^{k-1}=4p^{-k}$. Every visit may be counted, including repeat visits. Independence from the source's own activation and (5) justify the estimate. We have thus bounded $a(v)$ by $(1-e^{-(L+\delta/2)})(Aa)(v)+4LM a(v)$. Rearrangement proves (6), including $K_0=K$. No such lower bound is needed at the seed.

**Upper estimate on the inner boundary.** If $w_x\le W$ everywhere, then

$$
(Aa)(v)\le H a(v)\quad\text{whenever }d(v)>0. \tag{7}
$$

The proof uses a second deletion inside $S$. Remove all the retained paths visiting $v$, including those born at $v$, and let $C^-$ be the seed's reachable set in what remains. For $v=0$, (7) follows from $a(0)=1$ and $\deg_S(0)\le3$. Otherwise reveal only the paths avoiding $v$. Write $m$ for the number of neighbours of $v$ in $C^-$, and $h$ for the conditional probability of reaching $v$ after restoring the other paths. Then $m\le3$, and $h\ge h_m$ by independent single steps. If $v$ is never reached the reachable set is exactly $C^-$, since using any removed path would reach $v$.

Let $Y$ count the reached neighbours of $v$ in the restored process. For $m=0$ we have $\mathbb E[Y\mid\text{reveal}]\le3h$. For $m\ge1$ consider the following simultaneous events.

1. A single step goes from a vertex of $C^-$ to $v$.
2. No retained path of length at least two visits $v$, counting time zero.
3. No singleton from $v$ goes to any neighbour in $S\setminus C^-$.

They concern disjoint Poisson counts still independent after the reveal. The mean number excluded in item 2 is at most $R$. Indeed, bound the length-$n$ intensity per source by $4u(r_n-r_{n+1})$ and count visits at indices $0,\ldots,n$. At each index the sum over all lattice sources of the probability of occupying $v$ is one, by translation invariance. Dropping retention gives the upper bound

$$
4u\sum_{n\ge2}(n+1)(r_n-r_{n+1})=4u(t+\rho)\le R.
$$

Item 1 has probability at least $h_m$. Item 3 excludes at most $3-m$ directions of intensity at most $W$ each. On these three events $v$ is reached and the final set is precisely $C^-\cup\{v\}$. In particular $Y=m$. Bounding $Y$ by three on the other outcomes that reach $v$ gives

$$
\mathbb E[Y\mid\text{reveal}]
\le m(1-h)+3h-(3-m)h_m e^{-R-(3-m)W}.
$$

After division by $h$ the right side is $3-m+[m-(3-m)h_m e^{-R-(3-m)W}]/h$. If the bracket is negative the ratio is at most three. Otherwise use $h\ge h_m$ to get at most $H$. Averaging proves (7). Deleting only the end arrows into $v$ while keeping the other arrows of the same walks would not justify the independence used here.

## 4. Comparison with independent bonds

When $\beta=0$ and $w_x=w$ everywhere, the origin's reachable set has the law of its bond cluster at $1-e^{-w}$ [2, proof of Proposition 5.3]. Explore from reached to unreached sites. At most one orientation of each pair is ever queried, each with a fresh independent indicator. In particular the threshold in $w$ is $L$ by Harris–Kesten [3, Theorems 8 and 10]. This fact is used only at the independent end of the interpolation.

**Upper threshold bound.** Take $u=U$, so $y\le U\le L$. For a small $\delta>0$ freeze the intensity parameter of the longer walks at $U$ and use

$$
w_0=U+\delta,\qquad
w_x(\beta)=(1-\beta)(L+\delta/2)+\beta(U+\delta)\quad(x\ne0).
$$

Choose $\delta<2(L-U)$ so the nonseed rates decrease. Their common slope is $-(L-U-\delta/2)$. By (4) and (6), retaining only the $k=2$ term and dropping the seed term,

$$
\partial_\beta f\ge \frac{U\rho K_\delta}{4}
\sum_{x\in\Lambda\setminus\{0\}}\partial_{w_x} f .
$$

We have $0\le K-K_\delta\le\delta$. For $1-4LM>0$ this follows from
$1-e^{-(L+\delta/2)}\ge1/2$ and $1-e^{-\delta/2}\le\delta/2$, and otherwise both coefficients are one. Since $L-U=U\rho K/4$ and $U\rho/4<1/2$, the total derivative of $f$ along the interpolation is nonnegative.

At $\beta=0$ there is positive survival. The homogeneous single-step intensity $L+\delta/2$ is supercritical and changing the four seed arrow probabilities to other numbers in $(0,1)$ preserves positive probability by mutual absolute continuity. At $\beta=1$ the model consists of the original frogs at normalized density $U$ plus singletons of intensity $\delta$ per direction at every site. It is contained in the visited set at normalized density $U+\delta$ by retaining only the first jumps of the extra frogs. Passing the finite-box comparison to the limit gives survival at $U+\delta$, hence $u_c\le U$. This argument never adds a guaranteed particle to the original seed.

**Upper survival comparison.** For any $y\le u\le L$, use $w_x(\beta)=u+(1-\beta)D$ everywhere. All singleton intensities are at least $y(1-\rho)$ and $w_x\le W$. For $d(v)>0$, (5) followed by (7) gives

$$
(A^{k-1}a)(v)\le (4/p)^{k-2} H a(v)\qquad(k\ge2).
$$

The coefficient of $a(v)$ in the inner sum of (4), including $u$, is therefore at most

$$
u H\sum_{k\ge2}\frac{r_k}{4^{k-1}}(4/p)^{k-2}
=\frac{u H p^2 M}{4}\le D .
$$

Consequently $\partial_\beta f\le D\sum_x\partial_{w_x}f$, and the total derivative is nonpositive. Exhaustion yields

$$
\theta_t(4u/F)\le\Theta(1-e^{-(u+D)}). \tag{8}
$$

Use $u=U$ and monotonicity for the second bound on $J(t)$ in (1). For the other bound, survival requires at least one first jump at the seed, of probability $1-e^{-4u_c}$. If $L-D\ge y$, (8) at $u=L-D$ gives extinction there, proving the stated lower threshold bound. Nowhere is (8) applied outside its range, even when $u_c$ is unknown.

## 5. Short lifetimes and the size of a possible jump

As $t\downarrow0$, $\rho=t/2+O(t^2)$, $p=1/2+O(t)$ and $M=2t+O(t^2)$. Indeed the $k=2$ term of $M$ is $\rho/p^2$ and the rest is $O(t^2)$ by $\Pr(N\ge k)\le t^k/k!$ and $F\sim t$. Thus $K=2+O(t)$, $R=O(t)$ and $W=L+O(t)$. In (3) the three entries for $m=1,2,3$ tend respectively to

$$
3+1-2/4=7/2,\qquad 3+2/3-1/2=19/6,\qquad 3+3/7=24/7 .
$$

It follows that
$$
H=7/2+O(t),\quad D=7Lt/16+O(t^2),\quad U=L-Lt/4+O(t^2).
$$
In particular $L-D>y=L-Lt+O(t^2)$ for small $t$. Using $4/F=4/t+2+O(t)$ on $[L-D,U]$ gives (2). The sum $U+D=L+3Lt/16+O(t^2)$ gives the parameter claimed after (2).

For completeness, the polynomial conclusion requires only the usual critical circuit estimate. By the rectangle bound and circuit construction in [3, Corollary 7 and proof of Theorem 8], at $p_b=1/2$ a closed-primal, open-dual circuit surrounding the origin has probability at least $c>0$ in a square annulus on scale $n$, uniformly in $n$. For instance use the four $6n$ by $2n$ rectangles in the dual lattice centred as a frame about $(1/2,1/2)$, with inner and outer half-widths $n$ and $3n$. For $n\ge2$ the circuit surrounds the origin. The event uses at most $c_1 n^2$ bonds for an absolute $c_1$.

Under $p_b=1/2+s$, the product likelihood ratio on $b$ bonds relative to $1/2$ has mean one and second moment $(1+4s^2)^b$, by multiplication of the one-bond moments. Cauchy–Schwarz bounds the change of any such event probability by $\sqrt{\exp(4c_1 n^2s^2)-1}$. Thus the circuit probability remains at least $c/2$ when $ns\le c_2$ for some $c_2>0$. Use $n=8^j$, $j\ge1$, up to $c_2/s$. The frames use disjoint sets of bonds. Survival requires every frame to lack such a circuit. Hence $\Theta(1/2+s)=O(s^\alpha)$ with $\alpha=-\log(1-c/2)/\log 8>0$. This proves the assertion for small $t$ and increasing $C_0$ covers the rest of $(0,1]$. No conjectured critical exponent is used.

## 6. Scope and prior work

* [1, Theorems 1.4 and 1.8, Conjecture 1.10] gives nontriviality and sharpness. Its subcritical estimate stops strictly below the threshold. Equation (1) bounds the possible jump right at the threshold.
* [2, Theorem A, Proposition 5.3, (5.8)] gives critical-curve regularity, $t\lambda_c(t)\to4L$ here, and $u_c\le L$. The factor $1+\rho/4$ in (1) strictly improves that last bound at every positive lifetime. Equation (2) puts the additive correction in a bounded interval separated from zero. The comparison (8) controls survival in the transition region. A qualitative $J(t)\to0$ alone already follows by comparing first jumps on each fixed box using $u_c\le L$, discarding the vanishing probability of longer walks there, then increasing the box.
* The new estimates concern the safe-set activation vector under a redistribution between singletons and full walks. In particular the proof of (7) keeps the loss from boundary neighbours which fail to activate after restoration. The elementary comparison $(Aa)(v)\le 3a(v)/p$ on the boundary would give a limiting coefficient six in place of $7/2$ and would lose the positive lower bound in (2).
* The independent long-range results [4, 5] apply to undirected bonds. For frogs, reaching another vertex need not yield the same out-cluster, and outgoing arrows from a source can share an entire walk. No claim is made that an adaptively reached relay can be restarted with its unconditional success probability. The proof here requires neither that assertion nor a directed version of undirected cluster gluing.

## References

1. O. Angel, D. de la Riva, J. Hermon and Y. Shi, [Existence and sharpness of the phase transition for the frog model on transitive graphs](https://arxiv.org/pdf/2512.06640v3), v3.
2. C. Mönch and A. Klippel, [Critical-curve regularity for finite-lifespan frog models via local-to-global comparisons](https://arxiv.org/pdf/2609.29699v2), v2.
3. B. Bollobás and O. Riordan, [A short proof of the Harris–Kesten Theorem](https://arxiv.org/pdf/math/0410359), especially Corollary 7 and Theorems 8 and 10.
4. O. Angel, D. de la Riva, C. Panagiotis and Y. Shi, [Continuity of the phase transition for long-range Bernoulli percolation with exponential decay on the square lattice](https://arxiv.org/pdf/2610.35233), Theorem 1.1.
5. Y. R. Pei, [No infinite cluster at criticality for long-range percolation with fast-decaying interactions](https://arxiv.org/pdf/2611.01490), Theorem 1.1 and Sections 4–6.
