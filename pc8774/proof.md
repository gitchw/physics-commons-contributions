# Stabilization at both ends of bigeodesics in lattice FPP

## 1. Result

Work on the nearest-neighbor graph of $\mathbb Z^d$, $d\ge3$, with i.i.d. finite, nonnegative, atomless edge weights. **No moment condition is needed.** Write $T$ for passage time and $G(u,v)$ for the unique minimizing path. We work throughout on full-probability events. Section 2 justifies existence and uniqueness.

A line is an oriented bigeodesic $\gamma=(\gamma_i)_{i\in\mathbb Z}$, indexed with a specified vertex $\gamma_0=y$. Every finite segment is minimizing. Its two ends are represented by the rays $\gamma_{\sigma j}$ for $j\ge0$ and $\sigma\in\{+1,-1\}$. Two rays represent the same end if they agree after deleting finite prefixes, allowing different shifts. This is **exact** eventual agreement, stronger than equality of directions.

Say that $x$ **joins** the sign $\sigma$ at index $k\ge0$ if for all $l\ge k$,

$$
G(x,\gamma_{\sigma l})
= G(x,\gamma_{\sigma k})\ \circ\ \gamma[\sigma k,\sigma l].
\tag{1}
$$

The segment on the right is traversed in the indicated order. Equivalently, a ray from $x$ merges with that end by $k$. Joining persists at every larger index. A line **stabilizes at both ends** if each $x$ joins each sign at some finite index depending on $x$ and the sign.

**Theorem 1 (density).** Fix $y$ and any deterministic Borel restriction on the vertex sequence of a line rooted at $y$. Almost surely, every finite central segment of any line satisfying the restriction extends to a line satisfying the same restriction that stabilizes at both ends. One can also keep any finite list of already valid joins, including their prescribed finite paths to the line.

In particular, a.s. the existence of any bigeodesic is equivalent to the existence of one stabilizing at both ends. On such a line, for either sign and any $u,v$ the differences

$$
T(u,\gamma_{\sigma l})-T(v,\gamma_{\sigma l})
$$

are **eventually constant**. Indeed, take the larger of the two joining indices. From every vertex the routes to these point targets converge locally to a ray, and all the rays for one sign coalesce. Thus both limiting directed graphs contain the line, with opposite orientations. The targets depend on the environment. There is no assertion of a stationary choice of line, nor of membership in a graph constructed from hyperplanes.

**Theorem 2 (multiplicity).** Fix a deterministic Borel restriction on oriented lines invariant under lattice translations and shifts of the index. Almost surely, if any qualifying line exists, then even after requiring avoidance of a prescribed finite vertex set one can find infinitely many qualifying lines stabilizing at both ends, with **all their ends pairwise distinct**. This holds simultaneously for all finite sets. In particular, each vertex has rays to both ends of every line in this family. These rays need not form a line through that vertex.

For example, take any fixed Borel set $D$ on the unit sphere and require the positive end to have a limiting direction in $D$. If even one qualifying line exists, **every vertex emits infinitely many rays with limiting direction in $D$**, each merging with a different qualifying bigeodesic end. They include arbitrarily large finite subfamilies with disjoint tails by uniqueness of finite geodesics. Finiteness at even one vertex excludes such lines. One can likewise prescribe a Borel set of *pairs* of limiting directions, or require a given direction to occur subsequentially. These restrictions are Borel by the countable limit and subsequence tests, and invariant since a simple ray escapes every finite set.

For $D=\{\theta\}$ this is a necessary condition for a fixed direction, with no hypothesis on the shape. The probability-one event can be intersected for a countable list of restrictions. It does not license choosing a singleton after seeing the weights. The theorems leave existence in the unrestricted model open.

**Proof idea.** A far segment offers order $n$ positions for a bounded number of decreases. These force a requested route onto the line while protecting previously fixed routes. In the resulting environment one short route and one segment suffice to locate *all* possible changes up to order $n$ choices. If a join were impossible with positive probability, the least possible joining index would thus have a finite tail bounded away from zero. Iterating the resulting extension lemma needs care because prescribed directions need not survive a local limit.

## 2. Two length estimates without moments

Choose $0<a<b$ such that $p_0=\mathbb P(t_e\le a)>0$ and $q=\mathbb P(t_e<b)$ is so small that $4d q^{1/4}<1$. This is possible by atomlessness near the essential infimum, including when that infimum is positive. By a union bound, the probability of some simple $m$-edge path from a fixed vertex having at least $m/4$ edges below $b$ is at most $(4d q^{1/4})^m$. By summability, simultaneously from each fixed root, every sufficiently long simple path has cost at least $cm$, where we can take $c=b/2$. In particular finite minimizers exist, and atomlessness and independence rule out ties by conditioning on a differing edge and taking a countable union.

We also need a deterministic $C$ such that a.s. for each root $y$, for all sufficiently large integers $r$, every ray $\pi$ from $y$ satisfies

$$
T(y,\pi_i)\le Cr \quad\text{whenever}\quad \|\pi_i-y\|_1\le r.
\tag{2}
$$

Here and below the threshold may depend on the environment and the root, uniformly in the ray. The restriction to rays matters.

Declare edges of weight at most $M$ open, taking $M$ finite and $p=\mathbb P(t_e\le M)$ sufficiently near one. For $p=1$ use coordinate paths directly. Otherwise take $p>p_c$ and $p>p_{\rm fin}$. There is a unique infinite open cluster $I$, and all nearest-neighbor components of its vertex complement are finite by [GHK], Theorem 4.2. We give the tail detail needed for uniformity.

For a complement component $A$ containing a specified $z$, all edges on its external boundary are closed, since a neighbor outside $A$ belongs to $I$. Their dual plaquettes form a connected set by [GHK], Lemma 3.1. If the $\ell^\infty$ diameter of $A$ is $h$, there are at least $h+1$ such edges. Use the $h+1$ distinct slices in a coordinate attaining the diameter, and in each slice exit from an extreme vertex along another coordinate to infinity. For a boundary of size $m$, some dual plaquette is within $\ell^\infty$ distance $m+2$ of $z$. The bounded degree of the plaquette adjacency graph gives at most $C_d(m+2)^d L_d^m$ connected sets to check, by walking around a spanning tree. Each specified set has probability $(1-p)^m$ of being all closed. Choose $M$ so $L_d(1-p)<1$. This gives an exponential diameter tail. By a union bound and summability, all holes meeting the radius-$r$ ball about $y$ have diameter $O(\log r)$ eventually.

The Antal–Pisztora estimate as stated in [GM], equation (1), implies by summability that, simultaneously for each $w\in I$, all sufficiently distant $v\in I$ connect to $w$ by at most $\rho\|v-w\|_1$ open edges, with deterministic $\rho$. Take any such $w$, paying the finite cost $T(y,w)$. If $\pi_i$ is outside $I$, follow the ray until its next visit to $I$. This occurs because its hole is finite, and the exit vertex is within $r+O(\log r)$ of $y$ in $\ell^1$. The cost to $\pi_i$ is no greater than the cost to that exit. The finitely many nearby exceptions for $w$ cost a finite random additive constant. This proves (2) with deterministic $C$.

Two consequences will be used. For every ray from $y$, the time to its $2n$-th vertex is at most $2Cn$ for large $n$. Also every individual line meets $[-n,n]^d$ in $O(n)$ vertices, by (2) and the linear lower bound applied from any vertex on the line in both directions. Both statements hold for environment-dependent paths.

## 3. Adding one join

Fix a root $y$, a deterministic Borel path restriction, a prescribed middle including the two neighbors of $y$, and a finite list of joins. Each join specifies a site, sign, index and finite path to that indexed vertex, and requires (1) with that path. Call a line meeting these requirements admissible. Fix another vertex $x$ and one more sign, taken as positive by reversing indices if necessary. Write $J$ for the least positive $k$ at which **some** admissible line has the additional join from $x$, with $J=\infty$ if none does.

**Extension lemma.** Almost surely, if an admissible line exists, then $J<\infty$.

All existential tests below on finite tuples of paths with Borel requirements are analytic projections, hence measurable in the completed law [DST]. This includes tests for $J\le k$. We count finite sets of edges by existence of witnesses, without choosing a measurable random line.

### 3.1. Many possible changes

Let $B$ be the event of existence of an admissible line but $J=\infty$. First restrict to $B_R$, where $T(y,x)$ and the distances from $y$ to all old joining sites are at most a fixed integer $R$. Choose an integer $s$ with $s(b-a)>2R$, and put $L=4s$. Independently resample the weights on a specified set $W$ of $s$ edges. The favorable outcome that all these fresh weights are at most $a$ has probability $p_0^s$.

Fix a positive integer $K$. For large $n>K$ consider the following tests on the original environment, in addition to $B_R$.

1. The maximum of $T(x,v)$ for $\|v-y\|_1\le K$ is less than $cn-R$, and $cn>R$. Take $n$ beyond the prescribed indices.
2. There is an admissible $\gamma$ with $T(y,\gamma_n)\ge cn$, $T(y,\gamma_{2n})\le 2Cn$, and $G(x,\gamma_n)$ does **not** visit $\gamma_K$.
3. $W$ lies within a run of $L$ consecutive edges of $\gamma[n,2n]$, all its own $s$ weights are at least $b$, and $W$ misses all old prescribed joining paths.

Let $N_n$ count the distinct $W$ passing these tests using the same witness for items 2 and 3 within each test. Each set counted lies in a deterministic finite ball about $y$.

On $B_R$ fix any admissible $\gamma$. If $G(x,\gamma_n)$ passed through $\gamma_K$ for arbitrarily large $n$, uniqueness of subpaths would give the join at $K$ for every $l\ge K$. Thus the required nonvisit in item 2 holds eventually. The other bounds follow from Section 2. Old finite paths are eventually missed by simplicity. In the segment of $n$ edges there are at least $n/2$ edges of weight at least $b$, by the bound for the first $2n$ edges. Partition it into full blocks of length $L$ and a remainder. Blocks with fewer than $s$ such edges account for at most $n/4$ of them, and the remainder for at most $L$. Thus for all sufficiently large $n$ at least $n/(8L)$ full blocks supply disjoint choices of $W$. Fatou's lemma gives

$$
\liminf_{n\to\infty}\frac{\mathbb E N_n}{n}
\ \ge\ \frac{\mathbb P(B_R)}{8L}.
\tag{3}
$$

### 3.2. What the change forces

For a counted $W$, resample favorably and use primes for the result. Work off the null set of ties in either environment. This is legitimate since unconditional resampling of any fixed $W$ preserves the product law. Denote the total decrease by $\Delta>2R$. Since only decreases are made, $T'(u,v)\le T(u,v)$ for all vertices. In particular, $T'(x,y)\le T(x,y)\le R$ on these outputs, and likewise $T'(z,y)\le R$ for every old joining site $z$.

The entire $\gamma$ stays minimizing. For a segment containing all changed edges its cost falls by $\Delta$, and no simple competitor saves more. Any smaller segment lies in such a segment. In particular, for every endpoint $w$ of a changed edge, $T'(y,w)\ge cn$, since the prefix to $\gamma_n$ is unchanged.

The old positive joins persist by the same total-decrease comparison for sufficiently distant positive targets, then by taking subpaths. For an old negative join from $z$, the prescribed route to any sufficiently distant negative target $v$ is unchanged and costs at most $R+T(y,v)$. A competing path meeting a changed edge at $w$ costs at least

$$
T'(z,w)+T'(w,v)
\ \ge\ 2T'(y,w)-R+T(y,v)>R+T(y,v),
$$

using the surviving line through $w,y,v$. A competitor avoiding the changes cannot improve. This protects the opposite half, including all earlier joins.

For $l\ge 2n$, a route from $x$ to $\gamma_l$ avoiding $W$ costs at least $T(y,\gamma_l)-R$, while going by $y$ costs at most $R+T(y,\gamma_l)-\Delta$. Thus every new optimum meets $W$, then follows the line to the target by uniqueness. It includes $\gamma_{2n}$, so $J'\le 2n$.

In fact $J'>K$. Suppose an admissible line $\eta$ in the new environment has the join by $K$.

- If it meets an edge of $W$, uniqueness from $y$ to that edge forces it to agree with $\gamma$ at least through $\gamma_n$ on the positive side. It cannot hit on its negative side since the two neighbors at $y$ were prescribed. The geodesic through $\gamma_K$ from $x$ to $\gamma_n$ would use no changed edge. Indeed $T'(x,\gamma_K)\le T(x,\gamma_K)<cn-R$ by item 1, whereas for an endpoint $w$ of $W$ we have $T'(x,w)\ge T'(y,w)-T'(x,y)\ge cn-R$. The rest follows the unchanged segment. A new optimum using no changed edge was also optimal before the decreases, because restoring the original weights can only raise competitors' costs. This contradicts item 2.
- If $\eta$ avoids $W$, its line and old joining paths were optimal before the change as well. The new route from $x$ to $\eta_K$ also avoids $W$ by item 1 and the same distance comparison. Thus the entire join at $K$ was valid before the change, contradicting $J=\infty$.

### 3.3. Only linearly many possible locations in the output

For an output metric $T'$, call an admissible line $\eta$ a short-time witness if $x$ joins it on the positive side by $2n$ and $T'(y,\eta_{2n})\le 2Cn$. In every favorable output from a counted input, the surviving $\gamma$ is such a witness by item 2 and monotonicity. The output also satisfies $T'(y,x)\le T(y,x)\le R$. We retain this last test even when considering outputs without a specified input.

For any fixed counted $W$ and its favorable output, **every** short-time witness $\eta$ must have $W$ intersecting the edges of

$$
\eta[0,2n]\ \cup\ G'(x,\eta_{2n}).
\tag{4}
$$

Indeed, if $\eta$ hits $W$ anywhere, compare with the surviving input line as in Section 3.2. The common prefix contains the hit within $2n$ steps on the positive side. If $\eta$ avoids $W$ and the second path also avoids it, all of $\eta$, the old joins and the new join at $2n$ lift unchanged to that input, impossible. Here the prescribed old paths avoid $W$ by item 3.

For deterministic $A>(R+2C)/c+2$, let $U_n$ require that every simple path from $x$ costing at most $R+2Cn$ has length at most $An$. For any output satisfying $T'(y,x)\le R$ and any short-time witness, symmetry and the triangle inequality give

$$
T'(x,\eta_{2n})\le T'(x,y)+T'(y,\eta_{2n})\le R+2Cn.
$$

Thus on $U_n$ **with this distance test**, the second path in (4) is simple and has at most $An$ edges. The two paths together have at most $(2+A)n$ edges. Each edge belongs to at most $D_0=2L(2d)^L 2^L$ choices of a subset of a simple $L$-edge run containing it, by bounded degree.

We ensure $U_n$ for **all** favorable outputs of an input before summing over locations. Require that every simple path from $x$ of length $m>An$ has at least $3m/4$ weights at least $b$ in the input. For $n$ sufficiently large, $m/4\ge s$, so even after the change at least $m/2$ such weights remain and the path costs at least $cm>R+2Cn$. This input event $V_n$ holds eventually almost surely by Section 2, so (3) also holds with $N_n\mathbf 1_{V_n}$ by the same Fatou argument.

Let $\mathcal W_n$ be the deterministic finite family of $s$-edge sets contained in a simple $L$-edge path in the radius-$2n$ ball about $y$. Define a common output event $E_n$ by all four tests

- $U_n$ holds in the output,
- $T'(y,x)\le R$,
- $K<J'\le 2n$,
- at least one short-time witness exists.

For $W\in\mathcal W_n$ let $F_{n,W}$ be $E_n$ with the additional requirement that **every** short-time witness satisfy the intersection test (4) for $W$. These events are measurable by projection and complementation. For a fixed $W$, the probability of being counted on $V_n$ and resampling favorably is $p_0^s\,\mathbb P(W\text{ counted},V_n)$. This event implies $F_{n,W}$ in the output. Unconditional resampling on that deterministic set preserves the product law, so this probability is at most the product-law probability of $F_{n,W}$.

For each output in $E_n$, use **one** short-time witness for all $W$ pointwise. By the length and counting bounds above,

$$
\sum_{W\in\mathcal W_n}\mathbf 1_{F_{n,W}}
\le (2+A)D_0 n\,\mathbf 1_{E_n}.
$$

Only after this count do we use $\mathbb P(E_n)\le\mathbb P(K<J\le 2n)$ under the common product law. Summing the per-set bounds and taking expectations gives

$$
p_0^s\,\mathbb E[N_n\mathbf 1_{V_n}]
\ \le\ (2+A)D_0\, n\,\mathbb P(K<J\le2n).
\tag{5}
$$

Divide by $n$ and take the lower limit. Then send $K$ to infinity. With $R$ fixed, $s,L,A,D_0$ are independent of $K$. The right side after division is bounded by $(2+A)D_0$ times $\mathbb P(K<J<\infty)$, which tends to zero. This gives $\mathbb P(B_R)=0$. Taking the countable union over $R$ proves the extension lemma.

## 4. From one join to all sites, with the restriction intact

Let $\mathcal P$ be the Polish product space of doubly indexed vertex sequences. Write the fixed Borel restriction as the projection of a closed set $F\subset\mathcal P\times\mathbb N^{\mathbb N}$ using [DST], Proposition 12.2. For every finite string $s$, also allow the restriction that the path has some witness in $F$ extending $s$. The extension lemma applies unchanged to these analytic restrictions. Indeed all its existence tests merely add a witness coordinate to Borel tests, and the path and witness of a surviving input line are unchanged. Equivalently one may keep the witness variable in the tests throughout Section 3.

Take the simultaneous full-probability event for these countably many strings, finite middles, finite lists of paths and joins, and additional sites and signs. Start with any admissible line and any desired finite central segment, extending it to include both neighbors of $y$. Enumerate all site-sign pairs. At step $j$, impose the next join by the lemma. Choose a witnessing admissible line and witness sequence. Freeze the joining index and finite joining path, a central segment containing all previous ones and reaching at least $j$ steps in both directions and all frozen indices, and a witness prefix extending the previous one of length at least $j$. The next problem is still nonempty.

The nested specifications give a limiting line and witness. They belong to $F$ by closedness. Every finite geodesic test and every fixed target test in (1) survives because it uses finitely many stabilized vertices in the same fixed metric. This proves Theorem 1. Freezing the witness avoids any assumption that a direction is preserved by unqualified local limits of lines.

## 5. Infinitely many distinct pairs of ends

We give the details because merely counting the lines does not distinguish a family with a shared end.

Form an undirected graph whose vertices are ray ends and whose edges are the pairs realized by qualifying lines stabilizing at both ends. Disregard orientation in this graph only, retaining the existence of a qualifying orientation. An edge has two different ends by simplicity. The graph is translation covariant by the assumptions in Theorem 2. Each incident end has a unique representative ray from every site. Existence follows from (1), and uniqueness follows by comparing the finite paths to a point far along the common tail. Taking a suffix gives the representative from the new site.

We first rule out a nonempty finite covariantly specified set of incident ends. We only need the sets $S_j$ of ends with at least $j$ distinct neighbors, for fixed positive integers $j$. Here are measurability details. Membership can be witnessed by $j$ lines and tail comparisons, which are Borel tests on paths and weights, including the countable quantifiers over vertices and joining indices in (1). For each finite $h$, the event $|S_j|\ge h$ has a finite tuple of witnesses with pairwise inequivalent chosen ends, so is measurable by analytic projection. The same applies to counting the marked states and transitions used below, by including the appropriate representative rays and lines in the witnesses. Intersect with $|S_j|\le m$ after computing the counts. No enumeration of an arbitrary random set of ends is required.

Fix $j,m$ and use $S=S_j$ if $|S_j|\le m$, otherwise $S=\varnothing$. At each site $v$, make one state $(v,e)$ per $e\in S$ and direct it to $(w,e)$ where $w$ is the next vertex on the representative ray. Mark a state if it belongs to a doubly infinite directed path of such states. Equivalently a bigeodesic through $v$ has forward end $e$, since the representatives are unique. Every marked state has a marked successor and at least one marked predecessor.

Send one unit along the arrow from each marked state. Expected mass sent per lattice site is at most $m$ and equals expected mass received, by translation invariance and summation over displacements. Every marked state receives at least one and unmarked states receive none. Thus almost surely every marked state at every site receives exactly one. For a given $e$, any two doubly infinite trajectories coalesce forward, so the unique marked predecessor forces them to coincide backward as well.

There are therefore at most $m$ marked lines. Each occupies $O(n)$ sites of $[-n,n]^d$ by Section 2. The fraction of sites with a mark tends to zero. By bounded convergence and stationarity the probability of a mark at any specified vertex is zero. Since every selected end is incident to a line, $S$ must be empty almost surely. Taking all $j,m$ rules out finite nonempty $S_j$.

If a nonempty graph had finite maximum matching size $h$, the $2h$ endpoints of a maximum matching would cover every edge. All vertices of degree greater than $2h$ would belong to this finite cover. Thus $S_{2h+1}$ would be finite, hence empty, and the cover would have finite total degree. Then $S_1$ would be nonempty and finite, another contradiction. We conclude that on nonemptiness there are arbitrarily large matchings.

Finally fix a finite set $Q$ and an integer $k$. Call a translate $z+Q$ obstructing if the full graph has a matching of size $k$ but the graph formed using just lines avoiding $z+Q$ does not. In a realization with such a full matching, fix $k$ realizing lines. Every obstructing translate must meet their union, so there are only $O_{Q,k,\omega}(n)$ obstructing shifts in $[-n,n]^d$. If there is no full matching of size $k$ there are none by definition. Bounded convergence and stationarity again give probability zero of obstruction. Intersect over the countably many choices. Arbitrarily large matchings yield an infinite matching by successively deleting the two endpoints of each chosen edge, since each deletion removes at most two edges from any matching. Theorem 1 guarantees nonemptiness whenever a qualifying line exists, on the intersection of the full-probability events over all roots. This proves Theorem 2.

## 6. Prior work and references

- [Physics Commons PC-8774](https://openrsi.foundation/openrsi-physics/commons/p/PC-008774/) asks about the existence of any line. [Auffinger, Damron and Hanson](https://arxiv.org/pdf/1511.03262), Question 31 and Theorem 4.24, give background and report Wehr's zero-or-infinitely-many result for lines under a finite mean. The matching statement above concerns distinct ends, stabilization, and prescribed restrictions.
- [Brito, Damron and Hanson](https://arxiv.org/pdf/2003.03367), assumption A, (1.3), Theorems 1.2 and 2.6 and Corollary 1.3, exclude directed lines in their geodesic graph laws. Their i.i.d. condition includes $\mathbb E[(\min_{1\le i\le 2d} t_i)^d]<\infty$ for independent copies. Their construction and their upward modification argument are different from the two random point-target sequences here.
- [Alexander](https://arxiv.org/pdf/2001.08736), Theorem 1.3(iii), obtains directional exclusion under A1, A2 and A3, including an exponential moment, a positive fluctuation exponent hypothesis and local curvature. Our result supplies a necessary condition without those hypotheses. [Basu, Sidoravicius and Sly](https://arxiv.org/pdf/2312.14143), introduction, discuss other models. The [2026 OpenAI release](https://github.com/openai/math/tree/main/preprints/No-bigeodesics-in-planar-first-passage-percolation-September-24-2026) concerns the plane. Neither is a proof input.
- [Nakajima](https://arxiv.org/pdf/1807.05900), Theorem 1 and Sections 2.1–2.3, proves equality of ray counts under an exponential moment and supplies the key precedent for lowering weights far along a ray and counting possible interventions. Section 3 adapts this device to a constrained **two-sided line**, protects already joined routes on the other side, and uses a single output witness to count reverse possibilities. Sections 4–5 give the simultaneous conclusion and the distinct-end obstruction.
- [Ahlberg and Hoffman](https://arxiv.org/pdf/1609.02447), Section 8, discuss a related planar lowering argument. [Ahlberg](https://arxiv.org/pdf/2001.04142), Section 2.5, distinguishes the geodesic count from higher-dimensional coalescence questions. Our representatives are defined for each realized end, without an equivariant choice of a distinguished end.
- [GHK] [Grimmett, Holroyd and Kozma](https://arxiv.org/pdf/1303.1657), Lemma 3.1 and Theorem 4.2, on external boundaries and percolation of the complement.
- [GM] [Garet and Marchand](https://arxiv.org/pdf/math/0409317), pp. 1–2 and equation (1), for the unique supercritical cluster and the Antal–Pisztora chemical distance estimate.
- [DST] [Tserunyan, Introduction to Descriptive Set Theory](https://sites.math.rutgers.edu/~ds2005/Anush%20DST%20lecture%20notes.pdf), Proposition 12.2 and the discussion of universal measurability on p. 59. We only use the standard closed projection representation and universal measurability of analytic sets.
