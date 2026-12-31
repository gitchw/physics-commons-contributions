# Flat faces and runs of high edges in planar first-passage percolation

## 1. Statements

On the undirected nearest-neighbor square lattice let the edge times be independent copies of an almost surely finite nonnegative variable $\tau$. Assume $\Pr(\tau=0)<1/2$. Write $a=\operatorname{ess\,inf}\tau$, $p=\Pr(\tau=a)$, $|x|=\|x\|_1$, $T$ for the passage time, and $\mu$ for the deterministic time constant. Write $B=\{\mu\le1\}$, $p_o$ for the oriented **bond** threshold and

$$
\mathcal D=\{v\ne0:\mu(v)=a|v|\}.
$$

The classification in PC-8766 concerns the usual almost sure limit shape. The Cox–Durrett hypothesis in the plane is $\mathbb E Y^2<\infty$ for $Y$ the minimum of four independent copies of $\tau$ [ADH, Theorem 2.16]. We also work with the deterministic ball defined by convergence in probability along integer multiples [CT, Theorems 1, 2 and 4]. Those constants agree when the shape theorem applies. In every case $\mu$ is a norm. Indeed subadditivity for deterministic limits follows by the triangle inequality and translation in law. The norm is positive by the zero-mass assumption. This use of convergence in probability imposes no upper-tail moment and entails no assertion of almost sure rooted shape convergence without the shape hypothesis.

**Theorem 1 (classification, using the intermediate estimates of AB Part V).** A nontrivial boundary segment exists precisely when $a>0$ and $p>p_o$. Every such segment lies on a diamond side in the directions $\mathcal D$. For $p_o<p<1$ the maximal first-quadrant segment has endpoints

$$
 a^{-1}\left(\tfrac12\pm\alpha_p/\sqrt2,\ \tfrac12\mp\alpha_p/\sqrt2\right)
$$

with the oriented speed in the convention of [AD, Theorem 1.2]. Reflect for the other quadrants. At $p=p_o$, $a>0$, each contact is a single diagonal point and the ball is strictly convex. For $p=1$ the ball is the whole rescaled diamond. For $a=0$ the set $\mathcal D$ is empty and the ball is strictly convex.

Here is the probabilistic result used for exclusion. It gives a test on **all** competing paths with a linear cost allowance. Its proof does not use the road construction, strict convexity or differentiability away from the diamond.

**Theorem 2 (runs near a support).** Fix $u>a$ with $\Pr(\tau\ge u)>0$ and any integer $k\ge1$. For a word of edges let $N_k$ count the starting indices of $k$ consecutive times at least $u$, allowing overlaps. Let $h$ be a linear form with $h\le\mu$ and

$$
 \Delta_h=\min_{|v|=1}\{2\mu(v)-h(v)-a\}\ge g>0. \tag{1}
$$

There are $c,C,\varepsilon,\rho>0$, uniform in all such $h$, such that for $x\in\mathbb Z^2$, $n=|x|\ge1$,

$$
 \Pr\{\exists\text{ simple path }\pi:0\to x,\quad
 t(\pi)\le h(x)+\varepsilon n,\ N_k(\pi)<\rho n\}\le C e^{-cn}. \tag{2}
$$

Here $t$ denotes cost. In fact the same exceptional bound works simultaneously over $h$ in (1) and over all weight caps $M\ge M_0$ for a fixed finite $M_0$. A cap replaces every time by $\tau\wedge M$. The comparison form and $\mu$ stay those of the original law. Disjoint runs number at least $N_k/k$ by greedy selection. More precisely the greedy count is at least $\lceil N_k/k\rceil$.

**Corollary 3 (directional criterion).** On every compact set of unit directions outside $\mathcal D$, (2) holds with $\mu(x)$ in place of $h(x)$. In a contact direction, any paths of displacement $x_j$ with $x_j/|x_j|$ tending to that direction, $|x_j|\to\infty$ and cost $\mu(x_j)+o(|x_j|)$ have $N_1=o(|x_j|)$. This follows there from

$$
 (u-a)N_1\le t(\pi)-a|x_j|.
$$

Consequently, for any fixed $b>0$, raising every edge of time at least $u$ by $b$ leaves the time constant unchanged exactly on $\mathcal D$ and at zero. In fact (2) for $k=1$ forces the increased time to be at least $\mu(x)+\min(\varepsilon,b\rho)|x|$ outside the exceptional event in the indicated directions. Erase loops before applying it. Take limits on lattice multiples and use continuity, with a closed neighborhood for each noncontact direction. On $\mathcal D$ use the unchanged minimum and its mass and the contact theorem below. The run estimate also implies a positive linear increase for the minimum over simple paths if a fixed positive toll is charged for each overlapping $k$-run, without requiring a limit theorem for that minimum.

In particular the exclusion in Theorem 1 includes the positive minimum regime $1/2\le p<p_o$ without an exponential moment. These statements distinguish the critical singleton from a positive-length contact interval. No quantitative curvature or assertion about lines in higher dimensions is needed.

## 2. Elementary inputs and contact

### 2.1 Length and a product estimate

There exist $\lambda,c,C>0$ such that the probability of a simple path starting at a prescribed point, of length $j\ge m$ and cost at most $\lambda j$, is at most $Ce^{-cm}$. The same event bound works for all sufficiently large caps. For $a>0$ take $\lambda<a$. Otherwise choose $d>0$ with $\Pr(\tau\le d)<1/2$. Apply the marked-edge lemma [AB, lines 2027–2042] to the bounded indicators of $\{\tau>d\}$. Its proof uses only subcriticality of the zeros of these indicators. In brief, a large square rarely has a zero connection to the boundary of its triple, by the bounded shape theorem on a fixed finite mesh. A simple word of length $j$ meets at least $(j+1)/L^2$ squares of side $L$. Except for at most nine terminal squares, every visited square without that connection costs a marked traversal within its triple, counted at most nine times. Connected sets of $s$ squares through a fixed square number at most $16^s$. If at least half are exceptional, at least $s/18$ of those are independent by residues modulo three. The union bound $32^s q_L^{s/18}$ is summable with exponential decay for $L$ large, where $q_L\to0$ is the exceptional probability. For the mesh step, approximate the starting point within $\eta L$ by a mesh point. The indicator distance from that point to the exit would be at most $\eta L$, in contradiction to the positive norm lower bound at distance at least $(1-\eta)L$ with high probability for fixed small $\eta$. This proves the length estimate and, by loop removal, existence of simple minimizing paths almost surely.

We use a one-sided version of the finite minimum argument [AB, lines 2044–2085]. For a bounded finite-coordinate function $F$, let $F_i^*$ be a measurable upper envelope over coordinate $i$, independent of that coordinate. If $\sum_i(F_i^*-F)^2\le V$ pointwise, then

$$
 \Pr(F\le\mathbb EF-t)\le\exp(-t^2/(2V)),\qquad t>0. \tag{3}
$$

Indeed entropy tensorization for $e^{-sF}$ and comparison in coordinate $i$ with the positive constant $e^{-sF_i^*}$ give, for $s>0$,

$$
 \operatorname{Ent}(e^{-sF})
 \le \mathbb E\left[e^{-sF}\sum_i(e^{-sD_i}+sD_i-1)\right]
 \le (s^2V/2)\mathbb E e^{-sF},\qquad D_i=F_i^*-F.
$$

For the one-coordinate inequality use $\operatorname{Ent}(Z)\le\mathbb E[Z\log(Z/c)-Z+c]$ for any positive constant $c$. Integrate the derivative of $s^{-1}\log\mathbb E e^{-sF}$ from zero and optimize Markov's bound. For a minimum of path functionals, changing a coordinate off a selected minimizer cannot raise the minimum. On it, the increase is bounded by testing the same path. We will use these observations also for weighted sums over disjoint paths.

### 2.2 Caps and lower deviations

For $\mu_M$ the norm of the capped law we use

$$
 0\le\mu(v)-\mu_M(v)\le C e^{-cM}|v|. \tag{4}
$$

We give details in §6, extending [D, heavy.md] to include zero minimum. For the structural estimate a fixed large cap suffices in (6) and (7). For later use, uniformly in large $M$, including infinity, and $r=|z|\ge1$,

$$
 \Pr\{T_M(0,z)<\mu_M(z)-C r^{7/8}\}\le C e^{-c r^{1/4}}. \tag{5}
$$

Use the minimum at cap $H=\min(M,r^{1/4})$ over simple paths of length at most $Lr$, with $L$ larger than $1+(\max_{|v|=1}\mu(v)+1)/\lambda$. A cheaper witness longer than this is exponentially unlikely by §2.1. The finite minimum has mean at least $\mu_H(z)$ by subadditivity for bounded weights. The cap loss relative to $\mu_M$ is zero or at most $Cr e^{-c r^{1/4}}$. Apply (3) with $V\le LrH^2$ and enlarge constants for small $r$.

### 2.3 Diamond contact and its supports

For $a>0$ divide weights by $a$ in this paragraph. Each cap above one has the same contact with the unit diamond by Marchand's theorem [AD, Theorem 1.2, ADH, Theorem 2.24]. The contact is empty below $p_o$, a singleton in each quadrant at equality and the stated segments above it. This passes to the original law by (4). If $p=1$ the answer is immediate. For $p<1$ the support at a contact point is unique. In the interior of a segment this is geometric. At its endpoints we recall the extension in [D, contact.md] of [AD, Theorem 2.1] to avoid imposing a raw first moment.

In the first quadrant take the right contact $N_p$ and suppose a second support $f\le\mu$, $f(N_p)=1$, exists. Then $c_f=f(1,-1)>0$, after reflection at criticality. Choose an integer $m\ge\max(2,3/c_f)$. For $p>p_o$ open precisely the unit edges, with density $q=p$. At $p=p_o$, independently thin edges with $1<\tau\le K$ to add density $q-p>0$, using any fixed $K$ with $\Pr(\tau\le K)>p$. The mean time $b_q$ conditional on being open satisfies $b_q\le1+(K-1)(q-p)/q$ in this second case.

Use the Bernoulli construction in [AD, §§3.3–3.5, (3.6), (3.7), Proposition 1 and the critical argument before (3.14)]. On oriented survival $E_j$ to level $mj$, it gives an indicator-measurable endpoint $X_j$ connected by at most $mj+2J_j$ open steps, where $0\le J_j\le j$, $J_j/j\to r_m(q)$ in probability and $r_m$ is continuous and positive on $(0,1)$. With $s(q)$ the infinite survival probability the displacement bound is

$$
 \liminf_j\mathbb E[\mathbf{1}_{E_j} f(X_j)/(mj)]
 \ge s(q)(1+c_f r_m(q)).
$$

The baseline in the sprinkled case uses $f(N_q)\ge f(N_p)$. These are claims about Bernoulli connections only. By (5) and a union bound, on $E_j$ the positive part of $f(X_j)-T(0,X_j)$ divided by $j$ tends to zero in probability and in mean, since $|X_j|\le(m+2)j$. Condition on the indicators and use the selected simple open path. The left side is at most $s(q)b_q(1+2r_m(q)/m)$. Cancel the positive $s(q)$ before sending $q$ down to $p$ if needed. This gives $c_f\le2/m$, a contradiction. In particular uniqueness has not been inferred by taking a limit of smooth boundaries.

Return to the original units. For a support $h$ whose face misses contact, (1) holds for some $g>0$, since both $\mu(v)-h(v)$ and $\mu(v)-a|v|$ are nonnegative and cannot vanish together on the unit sphere. Every support at a noncontact point misses contact by the uniqueness just proved. Compactness of the support pairs over any closed set of noncontact unit directions makes $g$ uniform. When $a=0$, positivity of the norm suffices. This proves the missing implication in Corollary 3 once (2) is established.

## 3. Proof of the run estimate

The basic shortcut observation in [D, savings.md, §1] is that low excess relative to a support away from contact forces many short portions with excess over lattice distance. We need those portions spatially separated, for capped weights which may vanish, and on the optimizer of a path-dependent cost. We prove the required version. The new use of an exterior shell makes a prescribed run necessary on every optimizer after a successful local change.

### 3.1 Locating many separated boxes

Fix $n=|x|$, $\eta=g/100$, and a constant $L\ge2$ large enough that paths costing at most $h(x)+\eta n$ have length at most $Ln$ except on the exponentially small event in §2.1. This choice is uniform in $h$ and sufficiently large caps. Put $b=g/(100L)$. We show the following for any sufficiently large fixed integer $R$, followed by sufficiently large $n$.

With exception probability $Ce^{-cn}$, any simple path of length at most $Ln$ and cost at most $h(x)+\eta n$ under any cap $H\ge H_0$ has at least $n/(200R)$ different centers $z$. Each has the following properties, in microscopic units.

1. Both terminals are outside the square $Q_{3R}(z)=\{y:\|y-z\|_\infty\le3R\}$.
2. At most $200LR$ edges of the path have both ends in that square.
3. A subpath starting at $z$ stays in $Q_R(z)$ and costs at least $aR+bR$ with endpoint displacement of $\ell^1$ length $R$.

To prove this, cut the path successively at the first vertex at distance $R$ from the preceding cut. Write $m$ for the number of full pieces, $v_i$ for their displacements, $c_i$ for their costs. The last remainder has displacement of length less than $R$. Thus $mR\le Ln$.

Choose $H_0$ by (4) so that $2L\sup_{|v|=1}(\mu-\mu_{H_0})(v)\le\eta/2$. For all possible cuts and subsets $I$ of the full pieces, simultaneously,

$$
 \sum_{i=1}^m (1+\mathbf{1}_{i\in I})c_i
 \ge \sum_{i=1}^m (1+\mathbf{1}_{i\in I})\mu(v_i)-\eta n \tag{6}
$$

except on an event of probability $Ce^{-cn}$. Indeed, fix $m$, the displacements and $I$. The start is zero, hence the prescribed pairs are fixed. Minimize the weighted sum at cap $H_0$ over tuples of edge-disjoint simple paths between those pairs with total length at most $Ln$. This is a finite minimum whenever feasible. Its mean is at least the sum of the corresponding weighted $\mu_{H_0}(v_i)$ by relaxing the constraints. In (3) use $V=4H_0^2 Ln$ by disjointness. A violation gives a deviation at least $\eta n/2$. Summing over at most $\sum_{m\le Ln/R}(8R)^m$ choices works because $L\log(8R)/R\to0$. The original pieces compete for the minimum and their costs only increase with the cap. This proves (6) without conditioning on the path.

Take $I=\{i:c_i<aR+bR\}$. By (1) and (6),

$$
 gR|I|-\eta n
 \le \sum_i(c_i-h(v_i))+\sum_{i\in I}(c_i-aR)
 \le \eta n+R\max_{|v|=1}\mu(v)+bLn .
$$

Thus $R|I|\le n/8$ for large $n$. Project the sequence of cut vertices onto a coordinate with $|x_j|\ge n/2$. Their successive intervals, including the remainder, cover the full displacement on that coordinate. Intervals from outside $I$ cover length at least $n/4$. Greedily take a maximal set of their starting projections at mutual distance greater than $7R$. Each retained projection covers, within radius $8R$, the intervals assigned to it. There are at least $n/(64R)$ retained centers. Their $3R$ squares are disjoint. Drop at most two containing terminals and at most $n/(200R)$ with more than $200LR$ internal path edges, by the total length bound. The remaining number is at least $n/(200R)$ for large $n$. This proves all three properties.

### 3.2 A shell forcing a run

Choose $K\ge u$ finite with $\Pr(u\le\tau\le K)>0$. Fix $0<d<\min(u-a,b/32)$. Increase $H_0$ to exceed $K$ and $a+d$ before the choice of $R$. Define for $H\ge H_0$

$$
 F_H=\min_{\pi:0\to x,\ \mathrm{simple},\ \#\pi\le Ln}
 \big(t_H(\pi)+N_k(\pi)\big), \tag{7}
$$

where $\#\pi$ is edge length. The high indicators agree under all these caps. Choose a minimizer by a fixed order. Suppose $F_H\le h(x)+\eta n$ and the conclusion of §3.1 holds for the minimizer.

Fix one of its centers, suppress $z$ and consider integer radii $R\le r<2R$ spaced by $k$ starting at $R$. For each use the shell of edges with both endpoints in $Q_{r+k}\setminus Q_r$. These shells are disjoint. Some $r$ has at most $B_0=400Lk$ old path edges in its shell, for $R\ge2k$. Use the first such $r$. Apply the following change to the original independent coordinates, then cap at $H$.

- Redraw every edge internal to $Q_r$ from the law conditioned on $\tau\le a+d$.
- Redraw each edge crossing from $Q_r$ to its complement from the law conditioned on $u\le\tau\le K$.
- In the exterior shell only, keep each already high edge and redraw each low edge from that same high interval. Use independent replacement draws throughout.

For an avoiding path, meaning one with no vertex in $Q_r$, the objective cannot decrease, since every coordinate it uses stays fixed or increases. There is a strictly better competitor than the old minimum in the changed environment. To see this, keep the first entrance edge and last exit edge of the old path at their new prices. Join their inner endpoints by a coordinate shortest path in $Q_r$. The two exterior portions and the new interior form a simple path of no greater length. The subpath from property 3 lies between these two visits. If the inner endpoints are distance $D$ apart, the old interior portion, including any excursions, cost at least $aD+bR$ by the triangle inequality. The new interior costs at most $(a+d)D$ with $D\le8R$. The two crossing edges cost at most $2K$ in total and the kept exterior increases by at most $K B_0$.

An additional run either includes one of the two crossing edges or includes a raised exterior edge. Indeed the new interior is low, and even when it has length zero any new window spanning the join contains a crossing edge. Thus the increase of the run count is at most $k(B_0+2)$. The objective decreases strictly as soon as

$$
 bR>8dR+(K+k)(B_0+2), \tag{8}
$$

which we require in fixing $R$. This reasoning pays for all earlier visits and does not require a geodesic to visit the box only once.

Every new minimizer must therefore enter $Q_r$. Its last $k$ steps up to and including first entrance are high. Indeed its start lies outside $Q_{3R}$ and the preceding $k-1$ edges have both endpoints in the exterior shell, by the unit step bound. In particular a run ends within $Q_{2R}(z)$.

### 3.3 A uniform mean gap and its lower tail

For each **fixed** $z,r$ the law after the change has density bounded above by a finite $A_R$ relative to the original product, independently of $n,H$. The conditional draws have bounded densities, the keep-or-redraw rule has density at most $1+1/\Pr(u\le\tau\le K)$, and only boundedly many coordinates are involved. This is an upper bound on the image law even if the input measure is first restricted to an event. No independence of a chosen center from the environment is assumed.

Write $E=\{F_H\le h(x)+\eta n\}$. If $\Pr(E)\ge1/2$, the expected number of eligible centers on $E$ and the good event of §3.1 is at least $n/(600R)$ for large $n$. Assign each its selected radius. For each fixed pair the input probability of assignment is at most $A_R$ times the ordinary probability that the selected optimizer of (7) has a run ending in $Q_{2R}(z)$. Sum over the at most $R$ radii and all centers. Any run end belongs to at most $(4R+1)^2$ of these boxes. Hence

$$
 \mathbb E N_k(\pi_H)\ge q n,\qquad
 q=[600R^2 A_R(4R+1)^2]^{-1}
$$

for the selected optimizer $\pi_H$. Its unpenalized cost has mean at least $\mu_H(x)$. Now fix one finite $H\ge H_0$ with $\sup_{|v|=1}(\mu-\mu_H)(v)<q/2$. Also require this cap error to be below $\eta/8$. All constants used to obtain $q$ were uniform before this choice. If $\Pr(E)\ge1/2$ we have $\mathbb EF_H\ge h(x)+qn/2$. If $\Pr(E)<1/2$, use
$$
 \mathbb EF_H\ge h(x)+\eta n\Pr(E^c)-\mathbb E(h(x)-T_H(0,x))_+
 \ge h(x)+\eta n/4
$$
for large $n$. Here the deficit is at most $\eta n/8+o(n)$ in mean by (5) and the deterministic linear bound on the positive part.

For (7) the coordinate upper envelope may set an edge to $H$ and high. A selected word uses each edge at most once, so (3) applies with $V=Ln(H+k)^2$. Take $\varepsilon=\rho=\min(q,\eta)/16$. A violating simple path of length at most $Ln$ at any cap at least $H$ forces $F_H\le h(x)+(\varepsilon+\rho)n$, exponentially unlikely by (3). Longer paths were handled in §2.1. For each fixed $x$, the largest $h(x)$ among the compact family (1) subsumes all other choices, with an empty family vacuous. Translation and union bounds allow all pairs in a polynomial-size box at separations at least a fixed positive fraction of its side. This proves Theorem 2.

## 4. Application to a hypothetical face

We give the reduction to specific intermediate results of [AB, Part V]. Line numbers refer throughout to the pinned combined TeX source in the references. There is a short route for the actual shape question. Under $\mathbb EY<\infty$, use the original product law throughout §§4–5. In particular this covers $\mathbb EY^2<\infty$. Section 6 separately verifies a uniform version for the deterministic ball when even $\mathbb EY$ can be infinite. Theorem 2 and the argument below use no conclusion about strict convexity of approximating balls.

Suppose a boundary segment exists outside the asserted list. Take a support at its midpoint, normalized as $h\le\mu$. The whole exposed face is a maximal segment $[P_1,P_2]$ on $h=1$, with linearly independent extreme endpoints. On its positive cone $\mu=h$. By §2.3 the whole face misses contact, so (1) holds. We can assume the law is nonconstant. Choose $u>a$ as in Theorem 2 and $\ell\in(a,u)$ with $p_L=\Pr(\tau\le\ell)>0$. Put $p_H=\Pr(\tau\ge u)$ and $\delta=u-\ell>0$.

### 4.1 What is used from the two-direction argument

Here we specify the inputs to the cited estimates and the point where a proof for the present laws is required. Positions are scaled by $1/n$ and costs are unchanged. All products below use the same physical law (or, in §6, the same cap), including fresh independent copies. Set

$$
 \lambda_n=1-\frac1{2n^2},\quad
 Q_n(\gamma)=t(\gamma)-n\lambda_n h(y-x),\quad
 P(x)=\sup_{z\in\mathbb Z^2}\{\lambda_n h(z-nx)-T(nx,z)\}
$$

for a walk from $x$ to $y$ and a scaled vertex $x$, respectively. In the capped version $t,T$ use the cap, but $\mu,h$ never change.

The following facts are the metric inputs.

- $P$ is stationary and integrable at each scale. The defect $Q_n-P(y)+P(x)$ is nonnegative and additive. Its expectation equals the expected charge between translated cuts of identical law relative to the environment, for walks of integrable cost. This follows by triangle inequality and stationarity [AB 2136–2162, 2212–2229]. In the original law the drift $(1-\lambda_n)\min_{|v|=1}\mu(v)>0$ beats $Cr^{7/8}/r$ for all sufficiently large distances at fixed $n$. Summing (5) over shells proves integrability. Affine interpolation on edges preserves the inequalities.
- In any fixed-size scaled box the chance of a vertex pair violating
$$
 T(nx,ny)\ge n\mu(y-x)-n^{9/10} \tag{9}
$$
  decays faster than every inverse power of $n$. Use (5) for distances above $n^{9/20}$, nonnegativity below and a union bound. The expected maximum positive deficit over metric-graph pairs is $O(n^{9/10})$. Trimming partial end edges costs at most a constant in norm, and the deficit always has a deterministic $O(n)$ bound. Marking failures witnessed by a confined walk has the same probability bound and uses only that box.
- Local initial paths have integrable cost and sublinear mean excess in the directions in the cone. At fixed $n$, for each endpoint $P_i$ one can choose $N\ge n^2$ so a simple path to the nearest vertex to $nNP_i$ has length at most $CnN$ and absolute charge at most $N/n$ with probability at least $1-1/n$. For this last assertion use convergence of the normalized cost to $n\mu(P_i)$ as $N\to\infty$ and §2.1. Bounded rounding errors in the target contribute $o_{\Pr}(N)$ by translation. For nonintegral directions convergence follows by sandwiching with fixed caps for the lower bound and, for the upper bound, a rational approximation together with the uniform upper estimate explained just below or in §6.

Here are direct details under $\mathbb E Y<\infty$. Between adjacent vertices use the minimum $W$ of the four disjoint short detours in [AB 2019–2023]. Its tail is bounded by $9^4\Pr(Y>t/9)$ at $t$, hence $\mathbb E W<\infty$. A coordinate path with such detours has expected cost at most $\mathbb E W$ times lattice distance. This proves the upper approximation from rational directions by Markov's inequality, taking the rational error to zero. For each fixed rational displacement $d$ on a suitable progression, minimize over simple paths of length at most $C n|d|$ from zero to $nd$, with $C$ large enough for §2.1 and the detours. This minimum divided by $n$ converges to $\mu(d)$ in probability because a true minimizer meets the length bound with high probability. The detour sums divided by $n$ are uniformly integrable by truncating each copy of $W$ at a common threshold and using the mean of its tail. Thus the local mean is $n\mu(d)+o(n)$. All inputs lie in the deterministic ball of radius $Cn|d|$. This supplies initialization without any raw edge moment. Alternatively [AB 2087–2122] gives the local paths, since its only use of the marked-edge estimate is for the cheap-long-path bound of §2.1.

### 4.2 The estimates retained from AB

We record the precise intermediate bounds used, so that the altered probability estimate in §4.3 can be checked independently. They are citations of the indicated parts of the proof, not of the conclusion of AB's main theorem.

1. **Roads and cuts** [AB 2163–2247]. Choose rational $v,w$ in the cone near $P_1,P_2$ respectively, and put $A=v+sw$, $B'=w+sv$. The second symbol here denotes a direction. Take $s=8000/q_s$, $q_s\equiv1\bmod 8000$, small, and $n$ on a common divisibility progression. Each input is a two-sided path tracking $td_0$ for $d_0=A$ or $B'$ within $s/1000$ in the maximum norm of $(v,w)$ coordinates. Its nominal parameter is continuous and nondecreasing, its marked cuts at integers are covariant under period translation and its records on intervals use only inputs within distance ten, including independent private variables. Use AB's occurrence conventions, including at pauses. The mean cost per period is finite. Write $\beta$ for one plus the larger expected period charge. By the defect identity $\beta\ge1$. Every forward part inside finitely many deterministic periods has defect bounded by their total defect with expected value at most their count times $\beta$. The local paths of §4.1 for a sufficiently small fixed rational fraction $1/m$ of each direction initialize these rules by concatenation. Choose $m$ so their input balls in scaled coordinates fit within half the tracking radius of each point of the nominal patch. Then initial $\beta=o(n)$ since $\mu=h$ in both directions.

2. **Local prices** [AB 2231–2423]. Private completion off each tracking strip preserves the joint law of each road and all its traversed costs. The local gauge $\psi$ of [AB 2296–2365] at a labeled cut is obtained by projecting forward charges onto nearby road inputs and interpolating along a marked period. It uses no physical data outside the prepared strip. The signed rectangle argument and the cost and increment lemma bound the expected supremum of corrected costs $Q_n+\psi(\mathrm{start})-\psi(\mathrm{end})$ in fixed road windows, including a fixed number of switches, by $C\beta$. Within one period corrected cost is linear in nominal length. The linear-scale bound [AB 2381–2400] gives
$$
 \mathbb E\sup|\psi-\mathrm{reference}|\le C_s(\beta+n^{9/10}) \tag{10}
$$
   for any fixed finite list of these windows with a common deterministic reference. Its proof uses (9) to bound negative charges, the complete period means for positive charges and the signed comparison for the difference of reference means. No absolute bound on the height $P$ uniform in $n$ is involved.

3. **Links and extraction** [AB 2424–3190]. In $(v,B')$ coordinates $(U,y)$ put $d_0'=1-s^2$, $\xi_1=U/d_0'$, $\xi_2=y-s\xi_1$. At phase $\phi\in\{0,1/q_s,\ldots,(q_s-1)/q_s\}$ the transverse walls have origins $jA+\phi B'$. A link at a mesh height crosses between two successive walls within vertical distance $s/50$ of that height, with longitudinal padding and maximum drawdown $s/20$ in $U$, up to lattice rounding. It is priced at the fixed row centers by adding the signed corrected wall intervals to the corrected crossing [AB 2724–2746]. Denote the minimum by $X$ in the phase mixture. At fixed phase its negative part has mean at most $C\beta$ [AB 2748–2755]. For a preliminary choice giving an integer $Q$ and lower cutoff threshold, and then any fixed sufficiently large $T$ and integer $J\ge1$, set
$$
 w_*(t)=J^{-1}\sum_{j=0}^{J-1}\max(-Q2^jT,\min(t,2^jT)).
$$
   For each prescribed $0<\zeta\le1$ the preliminary choices, final direction tolerances and size threshold of [AB 3173–3190] give
$$
 \overline{\mathbb E}w_*(X/\beta)\le\zeta,\qquad
 \overline{\mathbb E}\min((X/\beta)^+,T)\le C_X+\zeta. \tag{11}
$$
   The bar means equal phase mixture. The same bounds apply to either orientation, for all input pairs with $\beta$ bounded by a fixed sublinear envelope.

For the applicability of item 3, the square collection estimate [AB 2587–2604] joins finitely many box minima along road periods and uses the defect identity. Each minimum is bounded above by a perimeter trip in finitely many integrable periods. Its accounting bound [AB 2625–2649] holds simultaneously for the candidate paths. The bounds for selected cuts use (10), independent separated strips and the finite-range product bounds of [AB 2436–2557]. In extraction, §4.1 gives exactly the length and charge event at [AB 2940–2944]. Confined violations of (9) are the finite-range marks of [AB 2946–2952]. Extremality is used for the fixed norm $\mu$ [AB 2779–2804]. The small error at [AB 3028–3032] uses $(\beta+n^{9/10})/n\to0$ and the fixed count 24. The bounded row average then uses only these estimates, geometry and spatial independence. In particular none of the estimates up to (11) requires a supply of high edges on arbitrary long paths. This division of the inputs also follows the moment audit in [AB 3483–3494].

### 4.3 Price separation for the original crossings

This is the change to [AB 3234–3278]. It is essential to restrict the close-price event to a bounded range. In the percolating case an assertion that *every* long path has many high edges would be false.

Use the primary construction [AB 3201–3232] at column zero. The longitudinal road $G$ meets the two walls at labeled vertices $c_0,c_1$. The two complete trips go forward on the first wall, across an original link at height $7s/16$ or $9s/16$, then forward on the other wall. Denote their corrected costs by $L_-,L_+$. They use the same terminal correction $\psi(c_0)-\psi(c_1)$. Telescoping the link definition gives $L_\pm/\beta=X_\pm/\beta+e_\pm$, with $\mathbb E_\phi|e_\pm|\le C_1 s$ by the short corrected wall intervals. Each $X_\pm$ has the law in (11) after averaging phases. In particular
$$
 \overline{\Pr}\{\max(|L_-|,|L_+|)>T\beta\}\le C/T \tag{12}
$$
by the negative first moments, the positive mean clipped at $T$ and Markov at $T/2$. All constants here are uniform for small $s$.

Take the bonds with both endpoints in

$$
 S=\{1/8\le\xi_1\le1/4,\ |y-7s/16|\le s/40\}.
$$

There are at most $C(sn^2+n)$ such bonds. This region misses both wall strips, the prepared $G$ strip and the upper row with positive margins. All its inputs are physical iid weights within $|\xi_2|<3s/5$. After conditioning on the remaining inputs the two walls, gauges, endpoint data and $L_+$ are fixed. The lower price is a minimum over words with fixed attachment-dependent corrections. A minimizer can have its crossing simple by loop erasure, which preserves both the band and the ordered drawdown constraint.

On $|L_-|\le T\beta$ the full lower trip has raw cost at most $h$ of its microscopic displacement plus
$$
 T\beta+|\psi(c_0)-\psi(c_1)|+O(1/n).
$$
The last term uses bounded scaled displacement and the tilt. For fixed $T,s$ the extra amount is $o_{\Pr}(n)$ by (10) and the sublinear envelope. Stop the lower crossing at its first hit of $\xi_1=7/32$ and start at the last preceding hit of $5/32$. Trim the two partial edges. The resulting simple subpath lies in $S$ and its endpoint distance is at least $\kappa n$ for some $\kappa>0$ uniform in the initial direction neighborhoods and small $s$. Indeed the coordinate changes and their inverses are uniformly bounded, and $s/50<s/40$. The actual prefix and suffix have costs at least their $h$ increments minus $n^{9/10}$ each by (9). All are physical paths in a bounded scaled region. Thus, outside an event of probability $o(1)$ at each phase, this subpath satisfies the cost hypothesis of (2). A union bound over vertex pairs in that region with $k=1$ gives at least $c_0n$ distinct high edges in $S$, with $c_0$ fixed **before** $s$. The exceptional estimate is unconditional at each fixed phase. Here and below an exceptional event on a restricted price range means that its intersection with that range has small probability. There is no assertion that a chosen path is independent of its surroundings.

Put $f=\min(32+\delta,(L_++16-L_-)_+)$. Replacing one high weight in $S$ by an independent draw conditional on the low interval never decreases $f$. On
$$
 E_0=\{|L_-|\le T\beta,\ |L_+-L_-|\le16\}
$$
outside the exceptional event, each of these $c_0n$ separate replacements increases $f$ by at least $\delta$. The old word still competes with its old attachments, and the unclipped input was between zero and 32. For $H_i=\{\tau_i\ge u\}$ and $D_i=\{\tau_i\le\ell\}$, product integration gives
$$
 \sum_{i\in S}\mathbb E_\phi[\mathbf{1}_{H_i}(f^{i,L}-f)]
 =
 \mathbb E_\phi\left[f\sum_{i\in S}
 ((p_H/p_L)\mathbf{1}_{D_i}-\mathbf{1}_{H_i})\right] .
$$
Here $f^{i,L}$ denotes the recomputed value. The centered sum has variance $(p_H+p_H^2/p_L)\#S$. Consequently
$$
 \Pr_\phi(E_0)\le o(1)+
 \frac{(32+\delta)\sqrt{(p_H+p_H^2/p_L)C(sn^2+n)}}{\delta c_0 n}.
$$
Choose $s$ sufficiently small and then take $n$ sufficiently large after $T$ and the directions are fixed. This bound is at most $1/4$. Its leading constant does not depend on $T$ or $s$.

By (12) with $T$ sufficiently large, the two prices are both in the identity interval after normalization and differ by more than 16 in unscaled costs with mixture probability at least $1/2$. For $Z=\min(B_0',L_-,L_+)/\beta$, with $B_0'$ the corrected trip along $G$, monotonicity gives the minimum of the clipped values or less. On this event the gain over the two-row average is at least $8/\beta$. By (11), the Lipschitz bound and the two wall adjustments we obtain exactly [AB 3278],
$$
 \sup_\phi\mathbb E_\phi |Z|\le C_0,\qquad
 \overline{\mathbb E} w_*(Z)\le C_1s+\zeta-4/\beta. \tag{13}
$$
For the absolute moment, the positive part is bounded by the corrected $G$ trip's positive part and the negative part by the three negative parts [AB 3232]. The physical path, input set, signed prices and locality rules are unchanged. The resampled boxes of §3 enter only in proving a probability bound. They are never used as links.

## 5. Iteration

We detail the remaining use of the AB assembly estimates. In particular the restriction to bounded prices in §4.3 has disappeared from (13). No later step needs the probability of closeness without that restriction.

Use [AB 3283–3446]. Fix a common longitudinal input radius $L_0$ for the original primary records in the two orientations, before fixing $s$ or any cutoff. Let $b_0=24L_0$. At each block end, compare the sums of positive primary prices over radius $4L_0$ at the two possible cuts separated by $12L_0$. At fixed phase these sums are independent and have bounded first moments by (13), so the smaller has tail at most $C/x^2$. Between selected cuts compare the primary concatenation with the forward alternative of [AB 3308–3386], using the original links. In that estimate each fixed cut pair uses alternative inputs disjoint from interior primary inputs. The enumeration of the four possible pairs precedes selection. The bound on the alternative's upper tail at a cutoff $M\ge T$ follows from (11) by testing its links already at $T$ and using first moments for the adjustments [AB 3360–3381]. This costs $O_{b_0}(1/T)$ in the large-price comparison. At the ends use the smaller-sum tail, and in the interior multiply the fixed-pair tail by the first moment of the primary positive part. These are precisely the hypotheses for [AB 3383–3419].

In that notation $V_0$ is the normalized corrected cost of the cheaper whole trip between selected cuts. Summing the clipped comparison there over $M=2^jT$, $0\le j<J$, uses $\sum_j 2^j T\,\mathbf{1}_{\{z>2^jT\}}\le2 z^+$. The primary sum has mean $b_0$ times the one-step mean since the removed and added prefixes are translates. Applying (13) gives
$$
 b_0^{-1}\overline{\mathbb E}V_0
 \le C_1s+\zeta+C_{b_0,1}/T+C_{b_0,2}(1+Q)/J-4/\beta . \tag{14}
$$
There is one actual path rule across all the analytical cutoffs. Both options have the same endpoint labels, so the chosen raw cost is bounded by the primary raw cost. The endpoint gauge terms and the prefix differences are integrable and cancel between translates [AB 3422–3446]. The expected charge per deterministic block in the selected phase $\phi$ is $\beta\mathbb E_\phi V_0$. That construction gives tracking error at most $C_{\rm tr}s$ and input radius $L_{b_0}$, both structural constants fixed before $s$.

Choose a common integer $D\ge2$ divisible by $b_0$ with $C_{\rm tr}/D\le1/1000$ and $L_{b_0}/D\le10$. Then choose $s$ on the phase cycle sufficiently small for §4.3 and $DC_1s<1/4$. Take $D\zeta<1/4$, do the preliminary extractions of (11), choose $T$ for (11), (12) and $DC_{b_0,1}/T<1/4$, and finally $J$ with $DC_{b_0,2}(1+Q)/J<1/4$. Now take rational $v,w$ in both final tolerances, impose the common progression of multiples and take scales large. For a chosen orientation select a deterministic phase with mean no greater than the phase average. Rescale space and nominal parameter by $D$. The new period in direction $d_0$ has expected charge
$$
 (D/b_0)\beta\mathbb E_\phi V_0-Dn(\lambda_{Dn}-\lambda_n)h(d_0)
 \le \beta-4D,
$$
since the mean displacement between translated cuts is $D d_0$ in the old coordinates, and $h(d_0)>0$. This is the rescaling in [AB 3448–3466], and it restores admissibility. Therefore $\beta'\le\beta-1$.

For the original law, bound all inputs on the progression by the nondecreasing envelope of the initial $\beta$ values up to scale $n$, with default one. This is $o(n)$ by initialization. All applications of (10)–(14) are uniform under this bound. From a sufficiently large initial scale, $\lceil\beta_{\rm initial}\rceil$ steps contradict $\beta\ge1$. This proves Theorem 1 under $\mathbb E Y<\infty$, in particular for the whole rooted shape question. The proof uses the indicated intermediate arguments of the AB manuscript. No formal verification of this extension is asserted.

## 6. Cap details and the deterministic ball without moments

This section gives the promised proof of (4), the upper approximation used for arbitrary directions, and the optional extension of §5. The finite-cap device and component bypass are from [D, heavy.md and inputs.md]. The length estimate in §2.1 replaces the positive minimum where needed.

### 6.1 Exponential accuracy

Fix $K$ large and call a vertex bad when an incident time exceeds $K$. Join bad vertices at maximum-norm distance one. For prescribed roots in different components with prescribed sizes $m_1,\ldots,m_j$, the probability is bounded by $\exp(-A\sum m_i)$, with $A$ as large as desired by increasing $K$. Indeed each connected set through a root has at most $8^{2(m_i-1)}$ tree traversal encodings, and at least half the sites in the disjoint union have a common parity with independent badness tests. The same estimate for connected subsets excludes infinite components. A fixed site belongs to some closed coordinate bounding rectangle of a component with probability at most $\sum_{m\ge1}(2m+1)^2e^{-Am}$. Make this less than $1/4$. Both endpoints avoid all such rectangles with probability at least $1/2$.

If both endpoints are outside a component's rectangle, replace all visits by a walk of at most $8m$ good-site steps from the predecessor of the first visit to the successor of the last. Both neighbors reach infinity in the nearest-neighbor complement of that component. For the length bound, draw the sides of the unit squares centered on its sites. The resulting connected plane graph has a single outer face walk with at most $4m$ exposed sides, since every edge lies on a cycle. Trace the exterior cells across these sides. At a convex turn connect diagonal exterior cells through the extra exterior cell at that corner. At a corner shared diagonally by two occupied squares the walk follows a single exterior sector there. This gives at most two steps per side, through cells adjacent in maximum norm to the component and outside it, hence good. Both neighbors occur in this walk because their cell paths to the exterior avoid the graph. The replacement introduces no bad site.

On the endpoint event a capped minimizer at $M>K$ can traverse an edge with raw weight $\ge M$ only in a component of size at least $h_M=\lceil M/(8K)\rceil$. Otherwise the bypass is strictly cheaper. Iterate bypasses of components still carrying such edges. Cost in the raw law is then at most capped minimum plus $8K$ times the sum $S$ of sizes of distinct large components originally visited. Erasing a visit to another component in the process requires no additional charge.

For a walk from zero of length at most $N$ list these components by first visits at vertices $z_i$, with $z_0=0$. Then $\sum_i |z_i-z_{i-1}|\le N$. For $0<s\le1$, the union bound for existence of any such walk with $S\ge t$ is
$$
 e^{sN-At/2}\sum_{j\ge1}
 \left[\left(\sum_{z\in\mathbb Z^2}e^{-s|z|}\right)
 \left(\sum_{m\ge h_M}e^{-Am/2}\right)\right]^j .
$$
This follows by giving half the component exponent to the size constraint and inserting the factor $e^{s(N-\sum |z_i-z_{i-1}|)}\ge1$ before relaxing the constraints. Set $s=e^{-Ah_M/8}$ and $t=4sN/A$. The bracket is at most $Cs^{-2}e^{-Ah_M/2}<1/2$ for large $M$, giving probability at most $e^{-sN}$.

Fix an integer $x\ne0$ and send $j\to\infty$ at fixed $M$. A simple capped minimizer to $jx$ has length at most $N=\lceil L j|x|\rceil$ with probability tending to one for a fixed sufficiently large $L$, by §2.1 and convergence in probability to $\mu_M(x)\le\mu(x)$. With probability at least $1/2-o(1)$ all the bounds hold together. The difference of passage times divided by $j$ tends in probability to a deterministic constant. Hence that constant is at most $32KsL|x|/A$. This proves (4) by homogeneity, continuity and adjustment of constants at bounded caps.

### 6.2 Upper estimates and initialization

For any deterministic displacement $z$ of length $r\ge1$ start with a fixed coordinate path. Bypass bad components on it whose rectangles contain neither endpoint, skipping erased visits. Let $m(y)$ be the component size at $y$, zero at good sites, and $U(y)$ the sum of sizes over components with rectangle containing $y$. Both have bounded second moment uniformly in $y$. Indeed
$$
 U(y)\le \sum_z m(z)\mathbf{1}_{\{m(z)>\|z-y\|_\infty\}},
$$
and the $L^2$ norms sum by the exponential tail. The good edges on the resulting path cost at most $K(r+8\sum_{\rm path}m(y))$. Other edges are original edges in components counted at the terminals and number at most $2(U(0)+U(z))$. Their total raw cost is tight uniformly in $z$. With arbitrarily high probability both sums of sizes are bounded, so those edges lie in two fixed-radius terminal neighborhoods with finite weights. Thus $T(0,z)$ is bounded above by a nonnegative term of mean $O(r+1)$ plus a uniformly tight term. For $z_j/j\to v$ approximate $v$ by a rational vector, use convergence along multiples and apply this estimate to the connecting distance, then let the approximation error tend to zero. Triangle inequality in both directions yields $T(0,z_j)/j\to\mu(v)$ in probability.

Initialize at $n=M$ for integral caps on the progression. For fixed rational patch direction $d_0\ne0$ and $z=Md_0$, minimize the capped cost inside the ball of radius $C r$ with relative tie breaking. The upper bound in probability divided by $M$ is $\mu(d_0)+o_{\Pr}(1)$, since an uncapped simple minimizer stays in that ball with high probability by §2.1 and the limit just proved. The lower bound follows from (4)–(5). To pass to means, use the preceding bypass with the residual cost bounded by $2M(U(0)+U(z))$. Outside probability $O((r+1)e^{-c r})$ all touched components have size at most $r$, so the bypass fits in the ball for a fixed large $C$. On failure use the coordinate cost bound $Mr$. The resulting bounds divided by $M$ have bounded second moment for fixed $d_0$, proving uniform integrability. The ball radius constant can be fixed before choosing the patch fraction. Hence the initial value $\beta_M$ is $o(M)$.

### 6.3 Uniformity of the finite iteration

Keep the physical cap $M$ fixed for every dilation, with
$$
 M\le n\le \exp(cM/5)
$$
where $c$ is the exponent in (4). At all these scales $\mu-\mu_M\le n^{-4}|\cdot|$ for sufficiently large $M$. Put $m_*=\min_{|v|=1}\mu(v)>0$. Then $\mu_M-\lambda_n h\ge m_*|\cdot|/(4n^2)$, so the integrable potential and period identity of §4.1 hold by (5). The negligible cap loss in a bounded scaled box is absorbed in (9), including the expected bound. At each fixed $n,M$, use the bounded-law shape theorem and §2.1 for the comparison path toward $P_i$. Its charge divided by $N$ tends in probability to $n(\mu_M(P_i)-\lambda_n h(P_i))\in[0,1/(2n)]$. This gives the same event of §4.1 by choosing $N$ large separately at each step. There is no union bound over a box of side $N$ in (9). The cited extraction marks *local* cells and bounds sparse visits to failures.

In §§4.2–5 all norm geometry including extremality uses $\mu$. All actual trips and product completions use the same bounded law at both scales of a step. The metric inputs just verified are uniform, including the fixed length constant in extraction, and (2) is simultaneous for large caps. The two indicator probabilities in §4.3 do not change. The constants in the cited estimates use bounded strip radii, the period defect bound in units of $\beta$, the expected deficit in (9), the mark probabilities and the fixed norm geometry. Integrability of an individual height is needed only for cancellation. No upper moment of the physical edge, nor a convergence rate to its norm in the choice of $N$, enters these estimates. Thus one can use the nondecreasing sublinear envelope of the initialization values $\beta_m$ up to scale $n$ on the progression. All small errors there tend to zero uniformly as the initial cap tends to infinity.

Even the final scale $MD^{\lceil\beta_M\rceil}=\exp(o(M))$ stays in this window. The decrease in §5 is impossible, completing the extension to the deterministic ball.

## Sources and scope

- [PC-8766](https://openrsi.foundation/openrsi-physics/commons/p/PC-008766/) and [ADH, Auffinger, Damron and Hanson, *50 years of first passage percolation*](https://arxiv.org/pdf/1511.03262), Theorems 2.16, 2.24 and Questions 6–7.
- [CT, Cerf and Théret, *Weak shape theorem in first passage percolation with infinite passage times*](https://arxiv.org/pdf/1404.4539), Theorems 1, 2 and 4. We use only finite weights.
- [AD, Auffinger and Damron, *Differentiability at the edge of the percolation cone and related results in first-passage percolation*](https://arxiv.org/pdf/1105.4172), Theorems 1.2 and 2.1 and §3. Marchand's contact and comparison results are used or discussed through the restatements here. Theorem 4.2, Remark 9 and Lemma 9 already give directional comparison and a single-edge density argument for geodesics in their setting.
- [AB, Armstrong and Bou-Rabee, *Geodesics and the limit shape in planar first-passage percolation*, Part V, pinned source](https://github.com/nitromannitol/FPP-Geodesics/blob/9e730be7ed4d18f8fbc5b5d78447c65f77e258cd/papers/simplified/Combined/paper.tex#L1961-L3499). The authors' [repository](https://github.com/nitromannitol/FPP-Geodesics) describes AI authorship of the draft and proof development. Its [formal statements](https://raw.githubusercontent.com/nitromannitol/FPP-Geodesics/main/docs/LEAN-STATEMENTS.md) cover a narrower law class. The separate written theorem at lines 3475–3499 already covers $\mathbb EY<\infty$ when the bottom atom is below one half. We cite intermediate mathematical arguments of the manuscript and do not transfer a Lean certificate.
- [D, Jacob Damböck, PC-8768 issue 10442](https://github.com/OpenRSI-Foundation/physics-commons/issues/10442), [pinned materials](https://github.com/JD-AI-Research-Labs/physics-commons-pc8768/tree/08e18a23319c23bbb80e49864f5af88fcf5f06d3). The conditional contribution already proposes the critical and supercritical exclusion. We use its component estimate, finite-cap method, endpoint extension and shortcut idea, with changes specified above. Here the high-edge runs are proved for the competing paths themselves. No enlarged class of output trips is needed.
- [Jacquet, *Geodesics cross any pattern in first-passage percolation without any moment assumption and with possibly infinite passage times*](https://arxiv.org/pdf/2310.04091), Theorem 1.5, gives much more general patterns for exact geodesics under usefulness. [Armstrong, archived planar manuscript](https://raw.githubusercontent.com/scottnarmstrong/FPP-fluctuations/main/research/archive/20261213T145302Z/planar.tex) uses increased weights and that theorem in the heavy-edge lemma. See also the [fluctuations project](https://github.com/scottnarmstrong/FPP-fluctuations) for the exponential-moment scope. Theorem 2 here concerns the specified high runs with a linear allowance, including outside contact for non-useful laws.
