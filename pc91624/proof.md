# Analyticity of the axial mass after saturation in PC-91624

**Theorem.** On $\mathbb Z^2$ put $q=3$ and, for every pair of distinct vertices, take

$$
J_{xy}=\exp(-4r-2\sqrt r),\qquad r=\|x-y\|_2,\qquad v_e(z)=e^{zJ_e}-1.
$$

Use the free limit of the square-volume weights $q^{k(\omega)}\prod_{e\in\omega}v_e(\beta)$ on **all** pairs, counting isolated vertices in $k$. Write $G_\beta(x)=\phi_\beta(0\leftrightarrow x)$ and

$$
m(\beta)=-\lim_{n\to\infty}n^{-1}\log G_\beta(ne_1),\quad
\beta_c=\inf\{\beta>0:\phi_\beta(0\leftrightarrow\infty)>0\},\quad
\beta_{\rm sat}=\inf\{\beta>0:m(\beta)<4\}.
$$

Then $m$ is real analytic on $(\beta_{\rm sat},\beta_c)$.

The argument is local at an arbitrary $b$ in this interval. We prove two estimates. The first is a mass gap for **whole open clusters** with no separating cone vertex. The second gives holomorphic control of the cost of deleting sites, even in domains with holes. A transfer operator then detects the abscissa of convergence of an axial Laplace transform. No pointwise Ornstein–Zernike asymptotic is required.

## 1. Real inputs and exact weights

Use $|x|=\|x\|_\infty$ in geometric estimates only. Put $m=m(b)$. We use [Aoun, Ott and Velenik, *On the Two-Point Function of the Potts Model in the Saturation Regime*](https://d-nb.info/1282613685/34) (AOV), §§2.2–2.4, Theorem 3.1, Corollary 3.2 and Lemma 5.2. To match their normalization divide $J$ by $S=\sum_{y\ne0}J_{0y}$ and multiply the temperature parameter by $S$. Here $\rho(x)=4\|x\|_2$ and the correction before normalization is $e^{-\sqrt{\rho(x)}}$. In particular $0<m<4$ by sharpness, monotonicity and the definition of the open interval. For context, AOV Theorem 3.3 applies since $\sum_{y\ne0} e^{4y_1}J_{0y}\le \sum_{y\ne0}e^{-2\sqrt{\|y\|_2}}<\infty$, giving $\beta_{\rm sat}>0$. As in the [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15883), at $\beta=30$ the nearest-neighbour conditional lower bound $(e^{30e^{-6}}-1)/(e^{30e^{-6}}+2)$ exceeds $e^{-4}$, while $30S\le 240e^{-6}/(1-e^{-4})^2<1$ by sup shells. A straight path lowers the mass below 4, and the probability of a simple open path of $k$ edges from 0 is at most $(30S)^k$ by summing the conditional upper bounds over paths. Both strict estimates persist nearby, so $\beta_{\rm sat}<30<\beta_c$.

The following are the estimates we need.

1. For real $\beta$ near $b$ the connectivity decays exponentially, uniformly by comparison with a larger subcritical parameter. At $b$ we have the more precise bound
   $$
   G_b(x)\le e^{-m|x|}. \tag{1}
   $$
   Indeed, reflect the displacement in the horizontal axis and concatenate the two connections using positive association. This gives $G_b(x)^2\le G_b(2x_1e_1)\le e^{-2m|x_1|}$ by supermultiplicativity. Interchange the axes for the other coordinate.
2. At $b$, for two events on finite edge sets with endpoint sets $U,V$, the joint probability is at most twice the product if $\sum_{u\in U,v\in V} C e^{-c|u-v|}\le 1$ (AOV Corollary 3.2, with changed constants). We only use this in the full infinite-volume measure.
3. The size of the root component has an exponential tail by AOV Lemma 5.2 with $x=0$ and $b<b'<\beta_c$. This holds uniformly on finite induced free graphs by domination. The number of its open edges also has an exponential tail. Explore one reached vertex at a time, testing incident edges still untested. The conditional probability of opening edge $e$ is at most $1-e^{-bJ_e}\le bJ_e$. Thus the conditional exponential moment at parameter 1 of the number newly opened per vertex is at most $\exp((e-1)bS)$. Pad a finished exploration by zeros. For a threshold $u$, use the size tail for more than $\lfloor a u\rfloor$ vertices and the moment bound for that many steps otherwise, with $a>0$ sufficiently small. The infinite-volume estimate follows also by exhaustion. Write $s(C)=|V(C)|+|E(C)|$ for the resulting exponentially integrable size, where $V(C)$ and $E(C)$ denote the vertex set and open edge set of $C$.

Let $Z_V$ be the free partition function on the induced graph on $V$, with $Z_\varnothing=1$. For a specified finite connected open graph $C$ containing a prescribed root, its exact component probability is

$$
W_{\beta,V}(C)=q\left(\prod_{e\in E(C)}v_e(\beta)\right)
\frac{Z_{V\setminus V(C)}(\beta)}{Z_V(\beta)}. \tag{2}
$$

This follows by summing the other components. Every unspecified edge incident to $V(C)$ is closed, with weight 1. The one-site deletion factor $R_V(u)=Z_{V\setminus\{u\}}/Z_V$ satisfies $e^{-\beta S}\le qR_V(u)\le1$, since $qR_V(u)$ is the isolation probability. Write $W_\beta$ for the infinite-volume weight. Formula (2) passes to the limit by telescoping the site factors. Existence of the factors for fixed holes follows from monotonicity, and the isolation and component events can be approximated by finite restrictions with error bounded by the sum of the omitted incident opening bounds. Thus if two exact graphs differ by a bounded number of vertices and edges, and all changed edges have bounded length, their positive weights are within a bounded factor of each other. To see this, first delete their common vertices in both products and cancel all common edge factors. The constant can depend on these bounds and $\beta$.

## 2. A gap for clusters with no internal cut

For $x=(n,y)$, $n\ge1$, consider finite connected graphs containing $0,x$. A cut at integer $0<j<n$ requires all three conditions below.

- There is a unique vertex $v$ in column $j$.
- Every vertex $p$ satisfies $|p_2-v_2|\le M|p_1-j|$.
- No open edge has one endpoint strictly to the left and the other strictly to the right of $j$.

The last condition matters for infinite range. We prove that some finite $M$ and $\eta>0$ give

$$
\sum_{\substack{C\ni 0,x\\\text{no cut}}} W_b(C)\le C_0 e^{-(m+\eta)n} \tag{3}
$$

uniformly in $y$. We give details because a finite-range skeleton alone would miss jumps across its boundaries. The construction is inspired by [Campanino, Ioffe and Velenik, §2](https://arxiv.org/pdf/math/0610100).

### 2.1. A covering with paid edges

Fix a large integer $K$, let $h=\lceil K^{1/2}\rceil$, $L=\lceil K^{3/4}\rceil$, and call edges of sup length $>L$ long. Balls are closed sup balls. Start the covered set $U$ at the singleton root. Each update adds a node to a rooted tree, with one recorded open edge (a connector) from a vertex of $C$ in a previous region to the new center. Choose a containing region for its tail as the parent. Use fixed tie rules throughout.

1. Whenever an unrecorded long edge of $C$ touches $U$, record it from a covered endpoint and add its head as a singleton region, even if already covered. Give this rule priority.
2. Otherwise look for a short edge of $C$ from $U$ to $z\notin U$ followed by a short-edge path in $C$ outside $U$ starting at $z$. Require that it reach distance at least $K$ from $z$ or visit an endpoint of an unrecorded long edge. Allow zero path length for the latter. Stop the path at its first success. Record the entering edge as connector, let $r_i$ be the maximal distance reached on the stopped path, and record a vertex $p_i$ attaining it. Add the region $B(z,r_i+h)$, called an arm region, centered at $z$. Here $0\le r_i\le K+L$.
3. Stop when neither update is possible.

A short edge throughout means one of sup length at most $L$. Each arm adds a vertex and each long update uses a distinct edge. At termination every long edge has been recorded and every cluster vertex is within $K+L$ of $U$. Indeed, for an outside vertex follow a path from the root after its last exit from $U$. A first long edge there would have triggered one of the rules, and a short path reaching the stated distance from its first outside vertex would also have triggered the second rule. If a long edge were still unrecorded, its endpoints would be outside $U$. Following such a path to one endpoint would trigger the second rule at the latest upon reaching it. For each arm with $r_i<K$, a previously untouched long edge is now incident to $U$ and must be processed before another arm. Thus, writing $N$ for the number of updates, $R=\sum r_i$ over arms, $E=\sum\ell_i$ over all connector lengths and $W=R+E$, we have

$$
N\le R/K+2E/L. \tag{4}
$$

### 2.2. Probability and counting

For each arm use the event that $z_i$ reaches $p_i$ by short edges inside $B(z_i,r_i)$ with the earlier **arm regions** removed and with all recorded connectors forbidden. This is witnessed by the path used in the update. Earlier connectors have both ends in the old covered set, the current connector enters from it, later short connectors have a new endpoint outside this arm region, and long connectors cannot occur on the path. Omitting earlier singletons from the forbidden vertices only enlarges the event.

The supporting vertex sets are pairwise separated by more than $h$, since the later event avoids the full $h$-enlargement of the earlier ball. For one support versus the union of all its predecessors, the mixing sum in §1 is at most $C K^2 \sum_{|w|>h}e^{-c|w|}$, hence less than 1. By successive application of that estimate and (1), the simultaneous arm probability is at most $2^N e^{-mR}$. The connector variables are absent from these events. Conditioning one at a time and using finite energy bounds gives the additional factor at most $b^N e^{-4E}$, since $\|d\|_2\ge |d|$ for every edge displacement $d$. This use of the interaction keeps the full original weights in the measure.

Here is an entropy bound including the order information needed to specify the supports. For fixed positive integer $W$ the total number of descriptions is at most $\exp(o_K(1)W)$, uniformly in $W$ as $K\to\infty$.

- Encode an ordered rooted tree with $N$ edges (at most $4^N$ shapes), the node types, radii, tail offsets within the parent region, and arm witness offsets. The latter choices cost at most $K^{O(N)}$. Give each edge its displacement. Positive lengths of total at most $W$ have at most $\binom WN$ lists, and the displacement choices for a list are bounded by $\prod_i 8\ell_i\le(8W/N)^N$.
- Tile the plane by squares of side $10K$. For each tile take the three-by-three block centered on that tile. In each such block rank every arm whose center lies anywhere in the block in chronological order. Each arm belongs to nine blocks, each with $O(K^2)$ distinct arm centers. This costs another $K^{O(N)}$. Intersecting balls and earlier arm regions have centers in a common block since their radii are less than $3K$. These ranks determine all needed exclusions. No chronological permutation of distant updates is charged.
- By (4), $N/W\le 2/L$ for large $K$. Thus $N(\log K+\log(eW/N))=o_K(1)W$, and summing over $N$ adds at most a factor $2^{2W/L}$ for admissible positive $W$. For $W=0$ the description is trivial. The notation $o_K(1)$ here and below means a quantity tending to zero as $K$ tends to infinity.

Only realizable descriptions are needed. Consequently, for fixed $W$, a union bound uses the individual costs $\exp(-mR-4E)$ with an overall loss at most $\exp(o_K(1)W)$, absorbing constants per update.

### 2.3. From small excess to many narrow columns

Fix $\epsilon=10^{-4}$. Set

$$
B=W+h(N+1)+2K,\qquad D=B-n.
$$

Choose a region within $K+L$ of $x$ and follow its ancestral line from the root. Join successive centers by straight segments and finally join the last center to $x$. The sup length $s$ is at most $B$ and at least $n$. In fact each step costs at most the parent's $r_i+h$ plus the child's connector length, and the final step costs at most the last $r_i+h$ plus $2K$, using $r_i=0$ for singletons. Each region radius is used just once on this line.

Descriptions with $D+E>\epsilon n$ have total probability at most $C_K e^{-mn-c_K n}$ for sufficiently large fixed $K$, with $c_K>0$. To see this, multiply by $e^{mn}$. After counting, the exponent for fixed $W$ is bounded above by the worst admissible value of

$$
-mD-(4-m)E+o_K(1)W + m(h+2K).
$$

Here $hN=o_K(1)W$. For $W\le 2n$ absorb the small loss into $\min(m,4-m)\epsilon n$ and sum over at most $2n+1$ choices. For $W>2n$ use $D\ge W-n>W/2$ and a geometric series. Both strict inequalities $0<m<4$ are used.

For every other description we claim that, for large $n$, at least $n/2$ interior integer columns $j$ admit an integer $y_j$ such that

$$
|p_2-y_j|\le 20K+3|p_1-j|\quad(p\in V(C)), \tag{5}
$$

and no long edge has horizontal projection containing $j$, endpoints included.

To prove this, parametrize the polygonal line above by sup arclength $u\in[0,s]$, writing $(f(u),g(u))$ for its coordinates. Both are 1-Lipschitz. For each ancestral node at parameter $u_i$, let $a_i$ be the sum of $r+h+\ell$ for the nodes in all the off-line subtrees attached there, each node counted once. Charging each on-line radius to its one outgoing step (including the terminal step) and each off-line radius to its own subtree gives

$$
s+\sum_i a_i\le B.
$$

Every cluster vertex is within $5K+a_i$ of some ancestral center at $u_i$. Indeed start with the covering region for that vertex and use the branch back to the line. The initial ancestral radius costs at most $K+L+h$, all branch radii and connectors are covered by $a_i$, and the terminal covering error is at most $K+L$.

On the real horizontal axis put the positive measure

$$
\mu=f_*\big(d(u-f(u))\big)+\sum_i a_i\delta_{f(u_i)}.
$$

The first term is the pushforward of the Stieltjes measure of the nondecreasing arclength loss. The total mass is at most $D$. Discard $j$ if some $t\ge1$ has $\mu([j-t,j+t])> t/4$. At most $28D$ integers are discarded. Indeed choose one offending interval for each such interior integer, select disjoint closed intervals greedily by decreasing radius, and triple them to cover the original centers. Each tripled interval has at most $7t$ integers and the selected radii sum to at most $4D$.

For a remaining $j$ take $f(u_*)=j$ and round $g(u_*)$ to $y_j$. With $t=\max(1,|u_i-u_*|)$ the whole intervening path projects inside $[j-t,j+t]$. Thus $a_i\le t/4$ and $|u_i-u_*|\le |f(u_i)-j|+t/4$. For $p$ assigned to node $i$ this implies $t\le 1+2|p_1-j|+10K$ and
$|p_2-y_j|\le 5K+5t/4+1$, proving (5). Finally the long-edge projections exclude at most $2E$ integers. This proves the claim.

### 2.4. Local changes and their multiplicities

Set $M=100K$. From the good columns choose a deterministic subset separated by more than $2L$, of size at least $n/(10L)$, by greedy selection. Assume the original graph has no cut. For **any** subset of the chosen columns do the following simultaneously.

At $j$, remove all vertices in that column and all their incident edges. Remove also every edge strictly straddling $j$. Insert the vertex $(j,y_j)$ and join it by one edge to every distinct outside endpoint of the removed edges. This includes both endpoints of a strictly straddling edge. There is always a connection across the column before the operation because $0,x$ are connected. The new graph is connected and still contains $0,x$. In fact old paths can be routed through the new vertices, suppressing repeated visits, and each new vertex is incident to a rerouted connection. The modified parts lie in disjoint strips $|p_1-j|\le L$, since every edge meeting or jumping over the column is short. By (5) they lie within boxes of bounded size about their respective inserted vertices. New edges can be longer than $L$, but their lengths are bounded in terms of $K$, and all pairs are available.

The set of internal cuts in the image is **exactly** the selected subset on which the operation was performed.

- Each inserted vertex satisfies the cone bound for unchanged vertices by (5). For two inserted vertices one can use a vertex of the original graph within horizontal distance $L$ of the second column. Such a vertex exists by connectivity and the exclusion of long jumps there. Applying (5) twice gives $|y_j-y_k|\le40K+6L+3|j-k|\le M|j-k|$. The new singleton columns are uncrossed.
- A different column has its old vertices. Any edge formerly strictly straddling it still straddles it or has a replacement edge strictly straddling it, since a removed edge is routed through the selected column. If the different column has a unique vertex $w$, no erased vertex in column $j$ could have violated its cone condition. The vertical difference was at most $40K+3|w_1-j|\le M|w_1-j|$ by (5). Thus a cut there would already have been a cut.

For $k$ operated columns each image therefore has at most $A_K^k$ preimages including the subset choice. The columns and hubs are visible from the image and only bounded boxes about them need be reconstructed. By (2) each preimage has weight at most $B_K^k$ times the image weight for a finite $B_K\ge1$. Fix one admissible construction per original graph. Sum its weight times $(A_K B_K)^{-k}$ over subset choices and original graphs. Grouping by images bounds this sum by $G_b(x)\le e^{-mn}$, whereas each original weight is multiplied by at least $(1+1/(A_K B_K))^{n/(10L)}$. Together with the excess bound this proves (3), increasing the prefactor for bounded $n$.

### 2.5. An integrable margin

There exists $\delta>0$ such that

$$
\sum_{n\ge1,\ y\in\mathbb Z}\quad
\sum_{\substack{C\ni0,(n,y)\\\text{no cut}}}
 W_b(C)\exp\big((m+\delta)n+\delta s(C)\big)<\infty. \tag{6}
$$

For fixed $n$, first omit the size tilt and sum (3) over $|y|\le 2n$. Use (1) for the rest. This gives $O(e^{-(m+\eta')n})$ for some $\eta'>0$. For the same sum without displacement tilt, the factor $e^{d s(C)}$ with small $d>0$ costs at most $\mathbb E_b[s(C_0)e^{d s(C_0)}]$ uniformly in $n$, by counting possible marks of the root component $C_0$. Interpolate these two bounds by Hölder with a sufficiently small positive weight on the latter estimate, then take $\delta$ small. This proves (6) also for any subfamily of these marked graphs.

## 3. Holomorphic deletion factors on arbitrary induced domains

We prove that on a complex disk about $b$, for **every** finite $V$ and $u\in V$, the functions $Z_V$ have no zeros and $\log R_V(u;z)$ are uniformly bounded, with logs real at $b$. On a smaller disk, if two domains agree in a ball of radius $r$ about $u$, then

$$
|\log R_V(u;z)-\log R_{V'}(u;z)|\le C e^{-cr}. \tag{7}
$$

This step controls the effect of the complement of an exact open graph on its complex weight.

### 3.1. Real locality

Write $F_V(u)=qR_V(u)$. If $D\subset V$ omits $u$, expose the full components meeting $D$ and let $T$ be their union. Given those components, the remaining graph has free law on $V\setminus T$. By monotonicity of isolation under deletion,

$$
(1-\phi_{\beta,V}(u\leftrightarrow D))F_{V\setminus D}(u)
 \le F_V(u)\le F_{V\setminus D}(u).
$$

For real $\beta$ on a small closed interval about $b$, the connection probability $\phi_{\beta,V}(u\leftrightarrow D)$ is exponentially small in the distance from $u$ to $D$ by the uniform two-point estimate and summation. Comparing both domains with their intersection proves (7) there, using $F_V\ge e^{-\beta S}$.

### 3.2. A uniform complex disk

Here and below the finite-volume convention for $F$ uses the same free induced graph after any deletions. Fix an integer $a$ and let $I=V\cap B(u,a)$. List the exact components that meet **both** $I$ and $V\setminus I$. Denote one such list by $\gamma$, its vertex union by $T$, its edge set by $H$, and its number of components by $k$. Lists are unordered, including the empty list. After they are specified every remaining edge across the partition must be closed. Thus the complex normalized weight of the list is exactly

$$
P_z(\gamma)=q^k\left(\prod_{e\in H}v_e(z)\right)
 Z_{I\setminus T}(z)\frac{Z_{V\setminus(I\cup T)}(z)}{Z_V(z)}. \tag{8}
$$

Where denominators are nonzero we have $\sum_\gamma P_z(\gamma)=1$ and

$$
F_V(u;z)=\sum_\gamma P_z(\gamma) f_z(\gamma),\qquad
f_z(\gamma)=
\begin{cases}
0 & u\in T,\\
F_{I\setminus T}(u;z) & u\notin T.
\end{cases} \tag{9}
$$

Only bounded inner domains occur in $f_z$. For fixed $a$, finiteness up to translation gives $|f_z-f_b|\le C_a|z-b|$ on a uniform small disk. The same holds for changes in $\log Z_{I\setminus T}$. Also $|\log(v_e(z)/v_e(b))|\le C|z-b|$ uniformly, by extending $(e^{zJ}-1)/J$ continuously to $J=0$.

Let $Q=|I|+|T|+|H|$. Under $P_b$, $Q$ is at most $|I|$ plus the sum of the sizes $s(C_w)$ of components of $w\in I$. By §1 and Hölder it has a uniform exponential moment for fixed $a$, and $\mathbb E_b Q^2\le C(1+a)^4$. Also

$$
\mathbb E_b[Q\, |f_b-F_V(u;b)|]\le C(1+a)^2 e^{-ca}. \tag{10}
$$

Indeed the probability that $T$ hits $B(u,\lfloor a/2\rfloor)$ is exponentially small by summing the two-point estimate from this inner ball to the exterior of $B(u,a)$, and on its complement real locality applies. Use Cauchy–Schwarz on the exceptional event.

For a finite ambient set, consider **all** its subsets simultaneously. Continue from $b$ along a straight segment and suppose all changes in the logs of their one-site factors are at most $\alpha$ in modulus up to the point under consideration. Logs are continued from real values. Telescoping the last ratio in (8) through $|I\cup T|$ deletions gives, with $\sigma=|z-b|$,

$$
|P_z/P_b-1|\le (\alpha Q+C_a\sigma Q)\exp((\alpha+C_a\sigma)Q).
$$

By centering (9) at $F_V(u;b)$, and writing $d=\alpha+C_a\sigma$, we obtain

$$
|F_V(u;z)-F_V(u;b)|\le
 C_a\sigma\,\mathbb E_b e^{dQ}
 + d\,\mathbb E_b[Q e^{dQ}|f_b-F_V(u;b)|]. \tag{11}
$$

Choose $a$ first so that (10) is less than $e^{-bS}/64$. Then choose $\alpha>0$ sufficiently small, at most $1/2$, so that for $0\le d\le2\alpha$ the second expectation in (11) is at most $e^{-bS}/32$ and the first expectation is at most 2. This is uniform by the fixed-$a$ exponential moment (use $e^{dQ}-1\le dQ e^{dQ}$). Finally take the disk small enough that $C_a\sigma\le \alpha e^{-bS}/32$ with a common enlarged $C_a$. The right side is at most $\alpha e^{-bS}/8$. Hence the log changes are strictly below $\alpha/2$, using $F_V(u;b)\ge e^{-bS}$ and the log branch near 1.

There can be no first exit at $\alpha$. Nor can a first zero of any partition function intervene, since up to it each partition function is a finite product of reciprocals of bounded, nonvanishing deletion factors with bounded logarithms, starting from $Z_\varnothing=1$. This argument works on every radius, with constants independent of the ambient set. It gives a common disk, and changes of the log factors can be made uniformly arbitrarily small by shrinking it.

### 3.3. Locality in the disk and infinite domains

For the difference of logs in (7) we have a uniform constant bound on a closed disk and $C e^{-cr}$ on its real diameter. To see the resulting interior estimate directly, rescale this disk to the unit disk and use $w$ for the rescaled variable. In its upper half, the harmonic function $\Re(1-w^2+2\mathrm i w)$ is at most 1 on the diameter and at most 0 on the semicircle, and is at least $1/3$ for $|w|\le1/4$. Apply the maximum principle to the difference times $\exp(cr(1-w^2+2\mathrm i w))$, increasing the common constant if necessary. Use the conjugate choice below. This proves (7).

Exhausting any infinite induced domain gives unique holomorphic log factors by (7), with the same bounds. Write $R_z(A\mid D)$ for the product deleting the finite set $A$ from $\mathbb Z^2\setminus D$ one vertex at a time, $A\cap D=\varnothing$. Products are order independent by finite telescoping and passage to the limit. Thus

$$
W_z(C)=q\left(\prod_{e\in E(C)}v_e(z)\right)R_z(V(C)\mid\varnothing),\qquad
|W_z(C)|\le W_b(C)\exp(\varepsilon s(C)), \tag{12}
$$

for any prescribed $\varepsilon>0$ in a sufficiently small disk. For real arguments these are the exact weights from §1. No probabilistic positivity at complex temperature is assumed.

## 4. Chains of irreducible graphs

Call $Y=\{(i,j): i\ge0,\ |j|\le Mi\}$ the forward cone. An element $A$ of our alphabet is a finite connected open graph with endpoints $0,x_A$, $d_A=(x_A)_1\ge1$, contained in $Y\cap(x_A-Y)$, with no cut strictly between its endpoints. The one-step axial bond is an element. Concatenate graphs by identifying the terminal vertex with the next initial vertex, translating all remaining vertices accordingly and adding no further open edges.

At a cut the restrictions to the two closed half-planes are connected and share just the cut vertex. This follows by taking simple paths to that vertex and using the absence of bypass edges. Splitting at all cuts between $0$ and a mark $x=(n,y)$ therefore gives a left end graph, a word of alphabet elements, and a right end graph when there is at least one cut. The end graphs run from $0$ to the first cut and from the last cut to $x$. The graph between each consecutive pair of cuts belongs after translation to the alphabet by both cone conditions and the absence of any further cut, as detailed below. They can extend past the **outer** marked columns and are constrained to the appropriate half-cone about the cut at the other end. Each of the pieces has no internal cut between its marks. Indeed a local cut there would be global, since $Y+Y\subset Y$ extends the cone condition through the joins and edges do not bypass a join. Likewise a word of alphabet elements has exactly its joins as cuts, so distinct words give distinct marked graphs. These statements use all vertices and edges, including branches outside the interval of marked columns.

For two connected graphs $A,B$ joined at $v$ with $A\subset v-Y$, $B\subset v+Y$, write $A B$ for the union. Equations (7) and (12) give

$$
\frac{W_z(A B)}{W_z(B)}
 = \left(\prod_{e\in E(A)} v_e(z)\right)
 R_z(V(A)\setminus\{v\}\mid V(B)). \tag{13}
$$

Comparing $B$ with the singleton at $v$ changes the logarithm of the deletion product by a bounded amount independent of either graph. More generally, if the future vertex sets agree up to horizontal distance $k$ from $v$ (agreement strictly before $k$ suffices), the difference is at most

$$
\sum_{i\ge1} (2Mi+1) C e^{-c(i+k)}\le C' e^{-ck}. \tag{14}
$$

Indeed delete the same vertices of $A$ in the same order. At depth $i$ the two domains have their nearest possible discrepancy at distance at least $i+k$, and the cone bounds the count in that column. Constants absorb one lattice unit in the radius of agreement. In particular at real nearby $\beta$,

$$
W_\beta(A B)\le C W_\beta(A)W_\beta(B), \tag{15}
$$

since the singleton weight is bounded below. The bound applies also when a whole chain lies on one side of the join. We will apply (15) at most twice per chain.

Let $\mathcal X$ be the countable set of finite words, including the empty word interpreted as the singleton. Words are placed with initial point at zero. For distinct $w,w'$ write $\ell(w,w')$ for the length of their common prefix and give them distance $\theta^{\ell(w,w')}$, choosing $e^{-c}<\theta<1$ from (14). Work on bounded complex Lipschitz functions with norm $\|F\|_\infty+\operatorname{Lip}(F)$. Put

$$
g_A(w;z,t)=e^{t d_A}\frac{W_z(Aw)}{W_z(w)},\qquad
\mathcal L_{z,t} F(w)=\sum_A g_A(w;z,t) F(Aw). \tag{16}
$$

All weights are nonzero near $(b,m)$ by the product representations. A common prefix of length $k$ ensures the agreement needed in (14). Consequently the differences of $\log g_A$ are bounded by $C\theta^k$ uniformly in $A$ (use (13) for the branch). Comparing to the empty word bounds the sup and Lipschitz norms of $g_A$ by

$$
 C e^{(m+\delta/2)d_A} W_b(A)e^{\delta s(A)/2}
$$

on a sufficiently small complex polydisk by (12). This is summable by (6). The operator is holomorphic in norm. Indeed scalar Cauchy estimates on a slightly larger polydisk apply both to each coefficient and its word differences divided by the word distance, giving norm-convergent local Taylor expansions. Prepending a letter contracts distances by $\theta$, and the sum converges normally.

## 5. The positive eigenvalue and its equation

Here are details of the spectral step to handle the countable alphabet without a compactness assumption on $\mathcal X$. Fix real parameters in the polydisk and abbreviate the operator by $\mathcal L$. For $j$ successive prepends, the log ratio of the weights of the same list of choices at two starting words is bounded by

$$
C(1+\theta+\cdots+\theta^{j-1})\,\operatorname{dist}(w,w')
\le H\,\operatorname{dist}(w,w').
$$

Put $a_j=\mathcal L^j1(\varnothing)$. Thus $\mathcal L^j1$ is within factors $e^{\pm H}$ of $a_j$, and $e^{-H}a_i a_j\le a_{i+j}\le e^H a_i a_j$. Applying subadditivity and superadditivity to $\log a_j\pm H$ gives a finite positive $\lambda=\lim_j a_j^{1/j}$ with $e^{-H}\lambda^j\le a_j\le e^H\lambda^j$.

The Cesàro means of $\lambda^{-j}\mathcal L^j1$ have uniform positive lower and finite upper bounds and a uniform Lipschitz bound by the log ratio estimate. A diagonal subsequence converges pointwise on the countable state space to a function $h_0$ with the same bounds. Dominated convergence in (16) and telescoping of the means give $\mathcal L h_0=\lambda h_0$.

Normalize to $P F=\mathcal L(h_0F)/(\lambda h_0)$. This is a Markov operator. For every $j$, the laws of its $j$ choices from $w,w'$ have log ratios bounded by $H'\operatorname{dist}(w,w')$ by the preceding estimate and the two endpoint factors from $h_0$. They have overlap at least $\kappa=e^{-H'}>0$ and total variation distance at most $C'\operatorname{dist}(w,w')$. Couple using their common mass. With $\operatorname{osc}F=\sup_{v,w}|F(v)-F(w)|$, this yields

$$
\begin{aligned}
\operatorname{osc}(P^jF)&\le(1-\kappa)\operatorname{osc}F+\theta^j\operatorname{Lip}(F),\\
\operatorname{Lip}(P^jF)&\le C'\operatorname{osc}F+\theta^j\operatorname{Lip}(F).
\end{aligned}
$$

Indeed equal choices contract the final distance by $\theta^j$, and unequal choices cost at most the oscillation. On the quotient by constants, $\operatorname{osc}+\tau\operatorname{Lip}$ is an equivalent norm. Choose $\tau>0$ so that $\tau C'<\kappa/2$, then $j$ so large that $(1+\tau)\theta^j<\tau/2$. This proves strict contraction for a power on the quotient. Since $P1=1$, splitting off constants by evaluation at the empty word gives a triangular operator with scalar block 1 and the quotient block of spectral radius less than 1. Thus $\lambda$ is simple and isolated for $\mathcal L$.

Near $(b,m)$ it continues holomorphically. For completeness, take a small circle isolating it at the base point. The resolvent on the circle continues by its norm-convergent Neumann series. Its contour integral divided by $2\pi\mathrm i$ is the spectral projection, of rank one since it is norm close to the base projection. Applying this projection to the base eigenfunction and evaluating the eigenvalue equation at the empty word gives a holomorphic eigenvalue. For real parameters the continued eigenfunction stays real and uniformly positive by norm continuity, so comparison of its iterates with those of 1 identifies that eigenvalue with the growth limit above.

To locate it consider

$$
\chi_\beta(t)=\sum_{n\ge1,\ y\in\mathbb Z} e^{tn}G_\beta((n,y)).
$$

For nearby real $\beta$, (1) with $m(\beta)$ gives convergence for $t<m(\beta)$ by summing over $y$. The original axial limit gives divergence for $t>m(\beta)$. On the other hand, locally in the real parameters,

$$
\chi_\beta(t)<\infty\quad\Longleftrightarrow\quad \lambda(\beta,t)<1. \tag{17}
$$

Indeed the contribution of all nonempty pure words is $W_\beta(\varnothing)\sum_{j\ge1} a_j$ by telescoping (16), with the empty word denoting a singleton. These marked graphs occur without duplication. For the reverse bound, graphs without an internal cut have finite tilted sum by (6) and (12). For graphs with at least one cut apply (15) to detach both ends, leaving the pure word. The two marked end sums are finite by the same estimates after translation, since their horizontal spans are positive and they have no internal cut. With only one cut use (15) once and take the middle word empty. Hence convergence follows when $\sum_{j\ge0}a_j$ converges. This proves (17).

Taking $t$ on either side of $m$ at $b$ gives $\lambda(b,m)=1$ by continuity. For $u>0$ small, every step advances at least one column, so $a_j(\beta,t+u)\ge e^{ju}a_j(\beta,t)$. Thus $\partial_t\lambda(b,m)\ge1$. The holomorphic implicit function theorem gives a real analytic root $t=t(\beta)$ locally. By strict increase and (17), arbitrarily close values to its left converge and to its right diverge. This identifies $t(\beta)=m(\beta)$ without assuming continuity of the mass. Since $b$ was arbitrary, the theorem follows.

## Scope and provenance

The conclusion concerns only the specified three-state interaction, free boundary conditions, the axis $e_1$ and the open interval in [PC-91624](https://openrsi.foundation/openrsi-physics/commons/p/PC-091624/). It makes no assertion at either endpoint or for general directions. The wider question in [Aoun, Ioffe, Ott and Velenik, Conjecture 1.6](https://arxiv.org/pdf/2011.09802) remains outside this claim. The axial tilt and the strict gap $4-m$ are essential to the estimates above. Compare [Aoun, Ott and Velenik, §3](https://arxiv.org/pdf/2112.13057) for the symmetry observation in an Ising setting and [Shmalo](https://zenodo.org/records/25734284) for the obstruction in other directions. The transfer approach follows the program discussed in [D'Alimonte and Gassmann, §§1.4 and 3](https://homeweb.unifr.ch/GassmaLo/Pub/analyticity_correlation_length_FK_Potts.pdf). The required long-range gap and complex estimates were proved here in §§2–3.
