# Generic exclusion of the Berger–Biebler fold chains on surfaces

## 1. Result and scope

Let $M$ be a closed smooth surface and $D=\mathrm{Diff}^{\infty}(M)$ with its smooth topology. Write $\mathcal B$ for the maps $f$ for which some positive iterate $f^k$ contains a surface model and a chain as specified below. The marking of the model, its scale, the times, the words and the adapted projection may all depend on the map.

**Theorem.** $\mathcal B$ is contained in a countable union of closed nowhere dense subsets $K_l$ of $D$. For each compact smooth parameter manifold $P$ there is a residual subset of the smooth embeddings $p\mapsto f_p$ into $D$ such that

$$
\operatorname{vol}_P\{p:f_p\in\textstyle\bigcup_l K_l\}=0 .
$$

This holds for every smooth volume on $P$. In fact, each $K_l$ has a finite-dimensional smooth perturbation for which the set of perturbation parameters hitting $K_l$ has Lebesgue measure zero, locally uniformly in the starting map as in Sections 6–7.

Here and below [BB] is [Berger and Biebler, *Emergence of wandering stable components*, v2](https://arxiv.org/pdf/2001.08649v2). We use the real boxes, graph, hyperbolic arrows, folds and adapted projection of [BB, Definitions 1.1, 1.3–1.4, 1.9, 1.18–1.19 and 1.23]. The following conventions specify the hypotheses and the estimates we need. A marking records the charts, branch data, permitted symbolic pasts and projection field.

**Hyperbolic branches.** A finite directed graph has vertices carrying disjoint embedded copies of $I^2$, $I=[-1,1]$. The embeddings are $C^2$, extending over neighborhoods. The arrows are restrictions of $f^k$ in these coordinates, as in the embedding identity of [BB, Definition 1.45]. A hyperbolic arrow takes a full vertical strip across the target as a full horizontal strip. The input misses the vertical sides and the image misses the horizontal sides. Inputs at a common vertex are pairwise disjoint. The source and target boundary matching is that of [BB, Definition 1.4]. In particular, with horizontal and vertical cones of slope and reciprocal slope $<\theta<1$, the complement of the vertical cone goes strictly into the horizontal one with horizontal expansion $>\lambda>1$. The inverse satisfies the switched condition. Each hyperbolic branch $T$ satisfies the following bound.

$$
\sup_z\big(\|DT(z)\|\,|\det DT(z)|\big)<1 .
$$

The moderate dissipation of [BB, Definition 1.43] implies this inequality since the norm exceeds one and the determinant in modulus is less than one. We need no parameter family in the definition of $\mathcal B$.

**Folds.** A fold $c$ is a diffeomorphic branch $T_c$ on a compact rectangle away from the vertical sides, with image away from the horizontal sides. We use its clopen set of admissible infinite pasts from [BB, Definition 1.18]. Each corresponding unstable graph crosses the fold and has a unique interior quadratic contact with the pullback under $T_c$ of the projection fibers. The projection $\pi$ is a $C^1$ submersion, normalized on $y=0$, with $C^1$ kernel field strictly in the vertical cone. Its fibers are carried into fibers by the hyperbolic branches. The quadratic condition means a simple zero of the tangent-direction equation, which uses the kernel field and only one derivative of that field.

**Finite words.** For a hyperbolic word $w$, write $Y^w$ for the input strip and $T_w$ for the composition. Let $r(w)$ be the maximum horizontal section length of $Y^w$ and $h(w)$ the maximum vertical section length of $T_wY^w$. Let $H^w$ be the image of the part of $y=0$ in $Y^w$. If $w$ ends an admissible past for $c$ and is sufficiently long, write $z(w,c)$ for the critical point on $H^w$ from [BB, Proposition 1.28]. Thus $T_c H^w$ there is tangent to a fiber. Only tails of chains matter.

**Chain condition.** Take an infinite admissible itinerary $w_1 c_1 w_2 c_2 \cdots$ with each $w_i$ ending an admissible past for $c_i$. Put

$$
r_i=r(w_i),\quad h_i=h(w_i),\quad R_i=\sup_{j\ge i}r_j,\quad
z_i=z(w_i,c_i),\quad q_i=T_{c_i}z_i .
$$

Require $r_i\to0$ and, for some finite $A$, eventually

$$
q_i\in Y^{w_{i+1}},\qquad
h_i\le A r_{i+1} R_{i+2},\qquad
|T_{w_{i+1}}q_i-z_{i+1}|\le A R_{i+2}.                       \tag{1}
$$

We allow repeated folds and arbitrary fluctuations in the word lengths. The theorem excludes even these necessary estimates for the sufficient criterion in [BB, Theorem 1.32]. We make no assertion that (1) suffices to construct a wandering domain.

**Connection with PC-2423.** For [BB, Theorem 1.32], the scale $\breve\gamma_i=\prod_{j\ge1}r_{i+j}^{2^{-j}}$ satisfies $\breve\gamma_i^2=r_{i+1}\breve\gamma_{i+1}$ and $\breve\gamma_{i+1}\le R_{i+2}$. Thus (iii) gives the height bound. Condition (ii) evaluates the next branch at $q_i$ and bounds the distance of the two terminal fibers by $o(\breve\gamma_{i+1})$. Both terminal points lie in the same horizontal strip of height $h_{i+1}$. Their distance is at most a fixed constant times the fiber distance plus $O(h_{i+1})$. Indeed, the projection is Lipschitz on the box, and along $H^{w_{i+1}}$ its derivative in the horizontal graph coordinate is bounded away from zero by transversality. Move the first point vertically to that graph and compare projected values. This proves (1). The argument also works if (ii) uses projected distance directly.

In particular this covers the chains of [BB, Corollary 4.24, Proposition 4.28 and Theorem 1.44] when embedded as in Definition 1.45, including the use of iterates in Theorem 1.48. Those examples can have divergent empirical measures on an open set, hence on a set of positive smooth volume. Our theorem shows that this source of counterexamples disappears with both genericity quantifiers in [PC-2423](https://openrsi.foundation/openrsi-physics/commons/p/PC-002423/). For example, on the residual set in the theorem, **if** the historic set of a map has positive volume, that map cannot realize even one of these chains. The same statement holds at almost every parameter of generic embeddings. There is no classification here of historic sets, of all wandering components, or of maps with the conclusions alone of [BB, Theorem B]. Both general questions remain open in this argument.

## 2. Estimates for words

We give details to keep track of uniformity as the model moves. Constants denoted by $C$ can increase from one inequality to another. All local statements allow the underlying smooth map to vary near the base map. The iterate $k$ and the finite symbolic data are fixed locally.

In mixed coordinates the branch for $w$ is

$$
x_0=X_w(x_n,y_0),\qquad y_n=Y_w(x_n,y_0),\qquad n=|w|.
$$

Subscripts on $X,Y$ below denote derivatives when they are $x,y$. Full crossing and the cone conditions give, for a nonempty word,

$$
|X_{w,x}|,\ |Y_{w,y}|\le\lambda^{-n},\qquad
|X_{w,y}|,\ |Y_{w,x}|\le\theta .
\tag{2}
$$

For example, at fixed input height the map to output abscissa is monotone onto $I$. Its derivative has modulus at least $\lambda^n$. The mixed representation for adjoining two words is obtained by solving for the intermediate abscissa and height, whose two cross slopes have product at most $\theta^2$. These statements also follow from [BB, Proposition 1.7]. Write $b(w)=\max|X_{w,x}|$.

We record three uniform consequences.

**(a) Regularity and limits.** The mixed functions have bounded $C^2$ norms independent of word length, also jointly with a parameter in any bounded smooth finite-dimensional perturbation used below. For sequences of words of increasing length whose fixed initial windows stabilize to an infinite future, $X_w(x,y)$ approaches the corresponding stable graph at height $y$. If the fixed terminal windows stabilize to an infinite past, $Y_w(x,y)$ approaches the corresponding unstable graph at abscissa $x$. These statements use only the indicated end of each word. The differences tend to zero with derivatives through order two, uniformly locally at the base data. In particular these limits and their derivatives are continuous in the infinite codes. The same assertions for sequences of models converging in $C^2$ use limits at the limiting model.

Here is a proof. Choose an integer $m$ with $\theta+\lambda^{-m}<1$. Group any sufficiently long word into blocks of lengths $m$ to $2m-1$. With initial $y$ and terminal $x$ prescribed, update simultaneously each unknown $x_j$ from the mixed $X$ for the block to its right and each unknown $y_j$ from $Y$ for the block to its left. In the sup norm this maps a product of intervals into itself with Lipschitz constant $\rho\le\theta+\lambda^{-m}<1$. The same argument works for a half-infinite word, with only the finite-end coordinate prescribed. The block functions and their derivatives through order two are uniformly bounded since there are finitely many block types. Differentiating the fixed point equation gives a linear system with inverse norm at most $(1-\rho)^{-1}$ by the geometric series. The second derivative solves the same system with a bounded right side built from first and second derivatives. This proves the bounds, also for half-words by the same contraction on bounded sequences (the Taylor remainders are uniform for finitely many block types).

For convergence at the initial end group from the left, and at the terminal end group from the right. Along any subsequence of increasingly long codes one can extract convergent finite windows of symbols, endpoint data, states and derivatives by successive subsequences. Each limit solves the corresponding half-infinite system and its differentiated equations. Their bounded solutions are unique, including zero derivatives with respect to the remote endpoint. This proves the claimed convergence by contradiction and works unchanged for converging branch data. In particular, one may use parameters given by composing a varying base map with fixed smooth flows. The jets of the block functions then converge jointly if the base maps converge smoothly. The argument concerns local limits at a fixed model and requires no compactness of a neighborhood in $D$.

**(b) Distortion and counting.** There is a uniform $C$ such that

$$
 b(w)/C\le |X_{w,x}|\le b(w),\qquad 2b(w)/C\le r(w)\le 2b(w).
\tag{3}
$$

Indeed the formula for the unstable expansion starting with a horizontal tangent is the product of $|a_j+b_j s_j|$, where $(a_j,b_j)$ is the first derivative row of the arrow at the current point and $s_j$ is the slope of the propagated tangent. Compare any two such segments. Their positions at time $j$ differ by at most $C(\lambda^{-j}+\lambda^{-(n-j)})$, by applying (2) to the prefix and suffix and solving the two inequalities for the position differences with cross slopes $\le\theta$. The empty ends merely use boundedness. For a fixed orbit the map on slopes for any subword of length $l$ has derivative in the starting slope of modulus at most $C\lambda^{-2l}$ for $|s|\le\theta$. In fact, for a derivative matrix $A$ with rows $(a,b)$ and $(c,d)$ this derivative has modulus $|\det A|/|a+bs|^2$. We have $|a|\ge\lambda^l$, $|b/a|\le\theta$, and $|\det A/a|\le\lambda^{-l}$ from inverse vertical expansion. Telescoping the slope maps one arrow at a time, the one-step change due to position is bounded by a constant times the position change, followed by this summable slope bound. Hence the sum of the slope differences, like the sum of the position differences, is bounded independently of $n$. The log expansion factors have uniformly bounded first derivatives on these cones and the result follows on taking reciprocals. This is the distortion estimate used in [BB, Section 4.1].

There exist $d<1$, $d>0$, and numbers $B_w>0$ with

$$
 b(w)\le B_w,\qquad \sum_{w} B_w^d<\infty
\tag{4}
$$

simultaneously for all sufficiently close models with the fixed symbolic data. To see the strict exponent, take the reference strips on $y=0$. From each cylinder a fixed fraction is lost on passage to its children. At the exit a fixed interval next to the left edge misses all outgoing strips for every height, by finiteness and strict interior crossing. Its preimage occupies a fixed fraction by (3). Distinct children are disjoint. Consequently $\sum_{|w|=n} b(w)$ decays exponentially, using (3) and summing over finitely many vertices. Also

$$
 b(uv)\le (1-\theta^2)^{-1} b(u)b(v)
$$

by implicit differentiation at the junction. With $L=(1-\theta^2)^{-1}$, fix $N$ so $\sum_{|w|=N} L b(w)<1$. This strict inequality persists with each factor replaced by its supremum over a small neighborhood, and then with all factors raised to a common power $d<1$ sufficiently near one. Multiply the resulting majorants for successive $N$-blocks, with a bounded final factor for the remainder. These are $B_w$. Summing products, even over incompatible concatenations, gives (4).

**(c) Comparison for nearby markings.** All widths and heights here are positive. They tend to zero for long words by (2). At a common physical orbit crossing the same word in two nearby coordinates, the two values of $b(w)$ are comparable by a uniform factor. Indeed $1/|X_{w,x}|$ is the outgoing horizontal component of the derivative on the incoming horizontal unit vector. In nearby coordinates that vector has horizontal component comparable to one and small slope $s$. The expansion changes by the factor $|1-X_{w,y}s|$ in addition to bounded endpoint coordinate factors. Apply (3). No coordinate factor is multiplied separately at each step.

## 3. A common reference for moving markings

A measure-zero assertion in each of uncountably many coordinate systems would not prove the theorem. We now construct tests in **one** coordinate system that work for every sufficiently nearby marking.

Fix a marked model for $f_0$. Freeze the vertex charts and denote branches in these charts for a nearby $g$ by $T_a(g),T_c(g)$, using $g^k$. They are defined on neighborhoods of the original compact branches. The hyperbolic strips continue by solving the one-arrow mixed equations for all $(x_1,y_0)\in I^2$. This follows from the implicit function theorem, compactness and strict crossing. The strict margins and the cone bounds persist, after slightly relaxing $\theta,\lambda$. We use the folds only near the compact collection of interior critical points. Restrict nearby markings to have the same clopen sets of allowed pasts. This is a discrete, countable choice since a clopen subset of the compact shift is a finite union of cylinders.

We need a reference direction at the output of each fold. It must follow long hyperbolic itineraries and vary differentiably along perturbations of $g$. The following construction does not assume that the given adapted projections vary with $g$.

Represent the kernel field of the base projection by the slope $s_0$ of $(s_0,1)$. Extend it as a bounded $C^1$ function across the edges of each square with values in $(-\theta,\theta)$, increasing $\theta$ slightly within the strict margins if necessary. For a matrix $A$ with rows $(a,b)$ and $(c,d)$ put

$$
P_A(s)=\frac{ds-b}{a-cs}.
$$

This is the slope coordinate of the pullback of $(s,1)$. For a word of length $m$ the slope derivative obeys

$$
 |P'_A(s)|=\frac{|\det A|}{|a-cs|^2}
 \le \frac{|\det A|}{(1-\theta^2)^2\lambda^{2m}},
 \qquad |s|\le\theta .
\tag{5}
$$

In particular it is at most $C\lambda^{-2m}$ by the inverse expansion bound used in Section 2. Also $|P'_A(s)|\|A\|$ is bounded by $(1-\theta^2)^{-2}\lambda^{-2m}$ times the product of the single-step bounds on $|\det DT|\|DT\|$. Choose $m$ so both bounds are less than $1/4$. These inequalities hold with $1/2$ on small neighborhoods of the finitely many $m$-strips for nearby maps. The pullbacks still have slope strictly inside the cone.

Use smooth cutoffs $\chi_v$ equal to one around the base strips of length-$m$ words $v$ and supported in such neighborhoods, disjoint in each source chart. For $g$ sufficiently close they are one throughout the continued strips. On the disjoint union of extended coordinate planes use the operator

$$
 S_g s(z)=s_0(z)+\sum_v \chi_v(z)
 \left[P_{D T_v(g)(z)}\big(s(T_v(g)z)\big)-s_0(z)\right].
\tag{6}
$$

Only the indicated target chart is used in each summand. The operator maps the closed slope interval into itself and contracts in the uniform norm. Its fixed point $s_g$ is $C^1$ in position and jointly $C^1$ along smooth finite-dimensional perturbations. Indeed, start the iteration at $s_0$. In the differentiated recursion the coefficient on the previous spatial derivative has norm $\le1/2$ by (5) and its norm-weighted bound. The other terms converge uniformly by uniform convergence of the fields. More explicitly the limiting affine recursion for the derivative is a contraction on continuous bounded fields. Subtract its fixed point from the iterated derivatives to obtain an error bounded by half the preceding error plus a term tending uniformly to zero. Then do the same for the parameter derivatives, whose inhomogeneous term also uses the now convergent spatial derivatives. The bounds and convergence apply on compact parameter boxes. For fixed cutoffs, the functions and derivatives so obtained vary continuously along converging data by the same estimates, or by comparing the limiting contraction equations.

We can ensure that $s_g$ is as close as needed in $C^1$ to $s_0$ near the base squares. To verify this first take $g=f_0$. On every closed $m$-strip the expression in brackets in (6) at $s=s_0$ vanishes identically by invariance. Its spatial derivative vanishes there as well by continuity from the interior. With supports in distance $\epsilon$ of the strips and $|D\chi_v|\le C/\epsilon$, the residual has norm $o(\epsilon)$ in $C^0$ and $o(1)$ in $C^1$. Such cutoffs follow by smoothing a slightly enlarged neighborhood. The fixed point differs by $o(\epsilon)$ in $C^0$ by contraction. In the spatial derivative equation the cutoff derivative times this difference is $o(1)$, and all other coefficient changes are $o(1)$ by continuity of the fixed finite branch data. The derivative contraction gives $o(1)$ closeness of derivatives. Fix the cutoffs and then shrink the map neighborhood. This proves the assertion. We use invariance only on full $m$-blocks. In particular $s_g$ is the stable tangent on any infinite future by repeated (5).

Here are details about common strips that will be used for a different marking of the **same** map $g$. Denote its quantities by a star. Require closeness of the charts, the finite branches and rectangles, and the kernel field in $C^1$ in chart coordinates. If a starred orbit crosses a word with entry height and exit abscissa a fixed distance from the edges, it crosses the identical word in reference coordinates. The reason is that at intermediate vertices the arriving image stays a uniform distance from horizontal edges and the next input stays a uniform distance from vertical edges. The entry abscissa and exit height have these margins as well. At each arrow the physical transition is therefore in the same local mixed-coordinate inverse branch, by uniqueness on a neighborhood of the original compact graph. The required closeness is uniform, independent of the word length. This argument applies to infinite pasts ending away from the vertical edges by taking all finite tails. Thus near the critical points the starred and reference unstable graphs of the same past are the same physical curves. For the opposite inclusion one can reverse the charts on a slightly smaller neighborhood, or use uniqueness of the graph over its abscissa. Compactness of the allowed pasts and interiority of their critical points give uniform margins. A folded output always has the entry height margin by the fold hypothesis.

In particular, at any such folded output $q$ crossing a word $v$ of length $n$, the reference direction and the starred kernel, expressed in common coordinates, differ by at most

$$
 C r^*(v).                                                       \tag{7}
$$

Indeed pull both directions back along the prefix of length $m\lfloor n/m\rfloor$. Both terminal directions are in a common vertical cone, slightly widened if needed, with $\theta$ times the widened slope bound less than one. For the prefix, (5) bounds the difference by $C|\det A|/|a|^2\le C/|a|$ since $|\det A/a|\le\lambda^{-m\lfloor n/m\rfloor}$. The remaining fewer than $m$ arrows have bounded derivatives, hence the reciprocal expansion for the prefix is at most a constant times that for $v$. Use (3) and Section 2(c). Exactly the same estimate holds between the reference direction and the pullback of a vertical line at the end of $v$, since the latter also has bounded vertical slope at the end of the prefix. All estimates for marked chains are needed only sufficiently far along their tails.

## 4. Two-word functions and perturbations

For each compatible $(w,c)$ fix one admissible infinite past ending in $w$. In reference coordinates let $Z_{w,c}(g)$ be the point on that **infinite** unstable graph where its folded tangent has direction $s_g$ at the image. Use the root near the original critical point for the chosen past. These roots are well defined with uniform simple-zero bounds. To see this, write an unstable graph as $U(x)$, a point in the plane with first coordinate $x$, and put $Q(x)=T_c(g)U(x)$. The scalar equation is

$$
 Q_1'(x)-s_g(Q(x))Q_2'(x)=0 .                                    \tag{8}
$$

At the base with $s_0$, its roots are simple and interior, varying continuously on a compact clopen set by uniqueness and the implicit function theorem. There are uniform intervals about the roots with derivative bounded away from zero. Sections 2(a) and 3 allow the same intervals with slightly reduced margins. The roots and their first parameter derivatives are continuous in the data and pasts. The terminal abscissa of $Z_{v,d'}$ is denoted by $\xi_{v,d'}$, where $d'$ labels the next fold.

Define the function, for adjacent words and folds, by

$$
 Q=T_c(g)Z_{w,c}(g),\qquad
 D_{w,c,v,d'}(g)= Q_1-X_v(\xi_{v,d'},Q_2).
\tag{9}
$$

It only involves reference data. It is continuous in $g$ and differentiable along smooth finite-dimensional perturbations.

**Uniform transverse perturbations.** There is a finite list of smooth vector fields on $M$ and a small cube of flow times $t$ about zero. Let $\Phi_t$ be the composition of their time maps in a fixed order. For all sufficiently long $w,v$, each function in (9) on $g\circ\Phi_t$, for $g$ close to $f_0$, either stays uniformly away from zero or has one fixed partial derivative in $t$ bounded in modulus below by a common positive constant throughout this product neighborhood. The choice of coordinate may depend on the words and folds.

To prove this, take limits as both word lengths grow. Extract a subsequence along which the chosen first past tends to $u$. For $v$, retain a subsequence with a constant first symbol, then a subsequence with a constant first two symbols, and continue diagonally. The stabilized prefixes define an admissible infinite future $s$ because every adjacent pair occurs in the graph. This argument also covers words ending at vertices with no outgoing edges. By Section 2(a), the limiting function with its parameter derivatives is

$$
 Q_1-S_s(Q_2),\qquad Q=T_c(g)Z_{u,c}(g),
\tag{10}
$$

where $S_s$ is the stable graph, parametrized by height. The remote abscissa in (9) has bounded first derivatives and its coefficient tends to zero. Equivalently one can extract a convergent subsequence of the second chosen past too. These limit statements hold also along base maps tending smoothly to $f_0$ and times tending to zero.

At a zero of (10) for $f_0$, the image of the unstable graph is tangent to the stable graph since (8) holds and the reference field is the stable tangent there. Let $z$ be the physical preimage of $Q$ at the fold. Let $\Lambda$ be the compact set of points with a bi-infinite itinerary using only the hyperbolic arrows. It is compact by the closed strip conditions and compactness of the finite-alphabet sequence space. On each complete orbit the two graph tangents are in disjoint cones, are invariant and contract in their respective time directions by (2). Equivalently they are the tangent lines to the half-word graphs of Section 2(a). They therefore give a hyperbolic splitting on that orbit.

Both tails of the $f_0$ orbit approach $\bigcup_{j=0}^{k-1} f_0^j\Lambda$. Indeed, take times escaping in either direction and first fix the phase modulo $k$ by passing to a subsequence. Shift back by that phase. Around those shifted points every fixed window of consecutive $k$-step transitions eventually consists entirely of hyperbolic arrows, since the single fold is outside the window. By compactness extract a limit point and stabilize the words on all centered windows by diagonal extraction. Closedness and continuity give a bi-infinite hyperbolic itinerary through the limit. Restoring the phase proves the assertion for every accumulation point.

The point $z$ is outside that compact union. Indeed the tangency supplies a nonzero tangent at $z$ contracted exponentially both backwards along the unstable graph and forwards along the stable graph after the fold. At a point of any phase this contradicts the splitting transported by $Df_0^j$ from a complete hyperbolic orbit. On such an orbit forward decay forces the unstable component to vanish and backward decay forces the stable component to vanish. It follows that $z$ is nonperiodic and has a neighborhood missing all other points of its two-sided $f_0$ orbit.

Take a smooth vector field supported in that neighborhood with its value at $z$ carried by $Df_0^k$ transverse to the stable graph at $Q$. Precompose $f_0$ with its short flow. Locally the incoming unstable graph and outgoing stable graph stay fixed as physical curves. Indeed a small incoming arc shadows the backward orbit uniformly, by inverse contraction on the unstable graph, and a small outgoing arc shadows the forward orbit by stable contraction. The intermediate fewer than $k$ steps are uniformly continuous. Shrinking arcs and support ensures that none of these steps uses the support except the first step from the incoming point. The arcs therefore retain their one-sided itineraries and coincide with the continued graphs by uniqueness. In the fold passage the intermediate steps also miss the support. In differentiating (10), the motion of the critical point along the incoming curve contributes zero by tangency. The remaining variation is nonzero by the chosen transverse vector. This argument perturbs $f_0$ itself even when $k>1$.

The zero set of the limiting tests in the symbolic data is compact. Finitely many of these vector fields suffice by continuity. If the limiting index set is empty there are no arbitrarily long pairs by the same diagonal extraction. Otherwise on this compact set the maximum of the absolute value and the absolute partial derivatives at the base is at least some $3\kappa>0$. If there are no zeros a dummy flow suffices.

Suppose the asserted alternative with lower bound $\kappa$ failed. Take pairs with both lengths tending to infinity and neighborhoods shrinking to $(f_0,0)$ such that for each pair **every** component (value or one of the finitely many partial derivatives) has absolute value below $\kappa$ somewhere in its neighborhood. The witness points may differ among components. Extract the past and prefix limits of these pairs as above. For each component its sequence of witness points tends to $(f_0,0)$, so by Section 2(a) and (8)–(10) it converges in value to that component of the same limiting test there. This forces every limiting component to have modulus at most $\kappa$, a contradiction. Thus each pair admits a single component throughout the common neighborhood, with no extension of its full second word required.

In particular for small $\eta>0$ the Lebesgue measure in the cube of

$$
 \{t: |D_{w,c,v,d'}(g\circ\Phi_t)|\le\eta\}
$$

is at most $C\eta$, uniformly for $g$ in this neighborhood. This follows by slicing in the chosen coordinate and the mean value theorem. It holds in every smaller cube about zero as well, with an upper bound using the original cube.

## 5. From an arbitrary nearby chain to the reference test

Consider a chain in any nearby starred marking of $g$. For $0<\delta<1$ sufficiently small take the **last** index $i$ with $r_i^*\ge\delta$. It exists for small $\delta$, tends to infinity as $\delta\downarrow0$, and all later widths are $<\delta$. Write

$$
 (w,c,v,d')=(w_i,c_i,w_{i+1},c_{i+1}),\qquad a=r^*_{i+1}.
$$

In particular $0<a<\delta$. From (1) we have

$$
 h_i^*\le A a\delta,\qquad h_{i+1}^*\le A\delta^2,\qquad
 |T^*_v q_i^*-z^*_{i+1}|\le A\delta .
\tag{11}
$$

Both $q_i^*$ and $q_{i+1}^*$ cross their next words with the uniform margins in Section 3, by (1) for the two indices. In the following calculation all points are expressed in reference coordinates by the physical chart changes. These changes have bounded $C^2$ norms, including their inverses on the needed compact parts. We claim that

$$
 |D_{w,c,v,d'}(g)|\le C_A a\delta .
\tag{12}
$$

First compare the starred finite incoming graph for $w$ with the reference infinite graph chosen in (9). In starred coordinates both lie in the horizontal image strip of $w$ near the critical point, by the common-past observation of Section 3. The difference at matching abscissae is $O(h_i^*)$. Their second derivatives are uniformly bounded by Section 2(a), so the first derivatives differ by $O(\sqrt{h_i^*})$ on a smaller fixed interval. This follows by taking a difference quotient of step $\sqrt{h_i^*}$ and using the second derivative bound. After chart change and reparametrization over reference abscissae the estimates persist, since the new horizontal coordinate has derivative bounded away from zero on those graphs. The same applies at $i+1$.

Let $x_0$ be the reference abscissa of $z_i^*$ and let $Q(x)$ denote the folded infinite graph as in (8). At $x_0$, $Q(x_0)$ is within $O(h_i^*)$ of $q_i^*$. The folded starred tangent is the starred kernel. Estimate (7), the $C^1$ bound of the reference field and the graph estimates show that the left hand side of (8) at $x_0$ is $O(\sqrt{h_i^*}+a)$. Thus the abscissa $\bar x$ of $Z_{w,c}$ satisfies

$$
 |\bar x-x_0|\le C(\sqrt{h_i^*}+a).
\tag{13}
$$

All points used for this root comparison are on the same simple-root interval. Indeed the starred finite graphs approach the corresponding infinite graphs in $C^2$ by Section 2(a), the allowed pasts are fixed, and the starred and reference data are close to the base. Compactness and uniqueness of the original roots give this assertion uniformly by taking a convergent subsequence of pasts if necessary. The second comparison, with $r^*_{i+2}<\delta$, gives an error in abscissa at most $C(\sqrt{h_{i+1}^*}+\delta)$. If $b$ denotes the reference exit abscissa of the actual orbit from $q_i^*$ through $v$, (11) therefore gives

$$
 |b-\xi_{v,d'}|\le C_A\delta .
\tag{14}
$$

It is important to use quadratic contact at the first fold. Retain the actual exit abscissa for now and set

$$
 L(x)=Q_1(x)-X_v(b,Q_2(x)).
$$

We have $|L(x_0)|\le C h_i^*$ since $q_i^*$ crosses the reference word with exit abscissa $b$. The graph $x=X_v(b,y)$ at $q_i^*$ is the pullback of the terminal vertical line. Its tangent differs from the starred kernel there by $O(a)$ by (7) and the comparison following it. Thus $|L'(x_0)|\le C(\sqrt{h_i^*}+a)$, using the graph comparison and the uniform $C^2$ bound for $X_v$. Taylor's formula with (13) gives

$$
 |L(\bar x)|\le C(h_i^*+a^2).
$$

Replacing $b$ by $\xi_{v,d'}$ costs at most $C_A a\delta$ by (14), (3) and the width comparison on the actual crossing of $v$. Using (11) and $a<\delta$ proves (12). In particular we never had to count the possible words after $v$ or the choices of the marked projection.

## 6. Closed exceptional sets in the original space

Work near the fixed marked base with the constants, reference tests and perturbation cube obtained above. Take an open neighborhood $O$ of the base in $D$ on which the tests are defined. Choose a smaller open neighborhood $U$ with $\overline U\subset O$ so the transverse estimates hold for starting maps in a neighborhood of $\overline U$, even after allowing the small perturbations. Shrink the neighborhood of markings too so its maps lie in $U$. The count (4) holds for the starred widths there, so $r^*(u)\le 2B_u$ for every word $u$.

For integers $N,J\ge1$ and $\delta=2^{-n}$ let $E_{n,N}$ consist of the maps in $\overline U$ satisfying at least one of the following finite list of closed inequalities for compatible pairs of sufficiently large minimum length as in Section 4. The tests are

$$
 B_w\ge \delta/2,\qquad
 |D_{w,c,v,d'}(g)|\le N\delta\,\min(\delta,2 B_v),\qquad |w|,|v|\le N(n+1).
\tag{15}
$$

Here the first and third conditions select the list. The length cutoff on top makes the union finite. To justify that cutoff for chains, $r_i^*\ge\delta$ implies $|w|\le C(n+1)$ by (2). Also on each fixed model, with $L_0>1$ a bound for the norms of the inverse derivatives on the individual branches, $h_i^*\ge 2L_0^{-|w|}$. Indeed the inverse along a vertical output section maps its two ends to opposite horizontal sides and has derivative norm at most $L_0^{|w|}$. From (11), $a\delta\ge 2L_0^{-|w|}/A$. As $a\le 2\lambda^{-|v|}$ this bounds $|v|\le C_A(n+1)$. Thus (12) and (15) hold at every sufficiently large $n$ for one fixed $N$ depending on the chain. No rate of growth between successive words was imposed.

Put $K_{N,J}=\bigcap_{n\ge J}E_{n,N}$. These are closed in $D$. Every map bearing a chain in the chosen neighborhood of markings lies in one such set. For each starting map $g$ in the perturbation neighborhood, (15) and the sublevel estimate give, for large $n$,

$$
\begin{aligned}
 \operatorname{Leb}\{t:g\circ\Phi_t\in E_{n,N}\}
 &\le C N\delta\,\#\{w:B_w\ge\delta/2\}
       \sum_v \min(\delta,2 B_v) \\
 &\le C' N\delta^{2-2d}.
\end{aligned}
\tag{16}
$$

Indeed the count is at most $(2/\delta)^d\sum_w B_w^d$ and $\min(\delta,2B_v)\le\delta^{1-d}(2B_v)^d$. The finitely many fold choices are absorbed in $C$. The exponent is positive. Thus each $K_{N,J}$ is hit on a null set of flow times and has empty interior. The use of the last crossing is crucial here. For instance, neighborhoods of radius $2^{-3n}$ of the level-$n$ dyadic grid in $[0,1]$ have summable lengths, yet their limsup contains every dyadic rational and is a dense $G_\delta$.

To pass to all markings, use the second countable space of marked data. There are countably many iterates, finite graphs, fold labels and choices of clopen past sets. For any such choice use the subspace topology on the map in $D$, its finite list of $C^2$ charts and branch data, the rectangles and the $C^1$ kernel fields on compact squares. Variable strips may be recorded by their mixed functions on the fixed square. These are second countable spaces by separability and metrizability of the indicated smooth function spaces on compact domains, using finitely many local coordinate charts or a Euclidean embedding. Small extensions across the boundary for a **reference** chart can be chosen at the base alone. All comparisons used fixed interior margins for the moving charts. The nearby markings of Sections 3–5 consequently give a relative open cover. Choose a countable subcover and collect its $K_{N,J}$ into the list $K_l$. This step takes a countable cover of the data with tests valid on each whole neighborhood. Merely taking a countable dense set of markings would not suffice.

## 7. Smooth embedded families and the two volumes

Fix one such $K_l$ and its perturbation cube. Since $\overline U$ lies in the perturbation neighborhood, for any given compact family $F:p\mapsto f_p$ all sufficiently small common perturbations $f_p\circ\Phi_t$ which hit $K_l$ come from starting maps in that neighborhood. Otherwise a convergent subsequence of parameters with times tending to zero would contradict closedness of $K_l$. For each $p$, the exceptional times have measure zero by (16), or there are no hits. The incidence set is closed relative to the cube, so Fubini gives almost every sufficiently small $t$ with a null parameter section. Composition on the right by a fixed diffeomorphism preserves smooth embeddings and tends to the identity in the smooth family topology as $t\to0$. Hence embeddings with null section are dense.

For a finite smooth volume $\nu$ on $P$, the function

$$
 F\longmapsto \nu\{p:F(p)\in K_l\}
$$

is upper semicontinuous by closedness and the reverse Fatou inequality for bounded indicators. Its zero locus is therefore a dense $G_\delta$. Intersect over $l$. These are residual statements in the full smooth topologies. In particular the embedding space is Baire. To see this, use the joint smooth map on $P\times M$ and the open condition that its slices be diffeomorphisms. For a given family embedding, near each parameter a finite list of scalar evaluations of coordinate components at fixed points of $M$ detects the injective parameter differential. Such evaluations separate tangent vectors, so a finite sublist spans the dual of the finite-dimensional tangent image. Local injectivity and immersion persist on smaller coordinate balls by the inverse function theorem and a uniform derivative bound relative to the invertible derivative at the center. Compactness supplies a finite cover and injectivity away from the diagonal persists by compactness of the remaining pairs. The embeddings thus form an open subspace of the smooth mapping space, locally modeled on Fréchet spaces of smooth sections. Smooth positive volumes have the same null sets, and finite zero-dimensional parameter manifolds cause no exception. This proves the theorem.

For clarity, let $H(f)$ be the set of initial points with nonconvergent empirical measures and $m$ a smooth reference volume on $M$. For residual $f$, $H(f)$ receives no points from domains constructed by the indicated criterion. For residual embeddings the corresponding exceptional pairs $(p,x)$ are contained in the product of a parameter null set with $M$, and so have zero $\nu\times m$ outer measure. This assertion needs no selection of domains and does not presume invariance of $m$. The remaining question is whether $m(H(f))$ can be positive outside the excluded mechanism under either genericity quantifier.

## 8. Dimension bounds and a direct test in the five-parameter families

**Corollary.** For $p_0$ in the interior of a five-parameter geometric model of [BB, Definition 1.45], some neighborhood $V$ of $p_0$ and some $0<d<1$ satisfy

$$
 \dim_H\{p\in V \mid \text{the given marked model admits a chain (1)}\}
 \le 4+d <5 .
$$

The set is also meagre and Lebesgue null in the parameter interior. Here the given unfolding itself is tested. In the ambient theorem, for each $K_l$ and each $P$ of dimension $b\ge1$, a residual set of embeddings satisfies

$$
 \dim_H\{p:f_p\in K_l\}\le b-1+d_l,\qquad 0<d_l<1 .
$$

The $d_l$ depend on the local word counts. We do not claim a uniform dimension gap for the countable union.

*Direct proof for a given unfolding.* One can verify the first bound without the change-of-marking argument. Use the unfolding's own mixed coordinates and the **finite** critical points from (1). For each pair use

$$
 D(p)=(T_c z(w,c))_1 -
 X_v\big((z(v,d'))_1,(T_c z(w,c))_2\big)
$$

with all data at $p$. At a last crossing as in Section 5 the orbit goes through $v$ with exit abscissa within $A\delta$ of $(z(v,d'))_1$. Thus $|D(p)|\le A\delta b(v)$ directly. The length bound in Section 6 applies unchanged. By Section 2(a) and (8) with the given kernel field, these tests have locally bounded first derivatives, and as the word lengths tend to infinity the limiting functions and their derivatives are given by (10) in the family's coordinates. This uses the joint regularity and common clopen pasts of [BB, Definition 1.35].

At a zero of (10), the differential of the projected gap $V(u,s,p)$ of [BB, Definition 1.39] equals the differential of (10) times the nonzero horizontal derivative of the given projection at $Q$. Indeed the projected gap is $\pi_p(Q)-\pi_p(S_s(Q_2),Q_2)$ by fiber invariance and normalization. By [BB, Definition 1.42, (H2)] the differential of each such $V$ is nonzero, since it is one row of an invertible matrix after choosing the other pasts and futures. Compactness and convergence then give the uniform alternative of Section 4 on a sufficiently small cube about $p_0$, with the original five coordinates and no auxiliary flows. For long pairs the sublevel sets of thickness $\eta$ have volume $O(\eta)$ there and can be covered on a smaller closed cube by $O(\eta^{-4})$ balls of radius $C\eta$. Indeed all grid cells of side $\eta$ hitting the sublevel set lie in its enlargement to thickness $C'\eta$ by the common derivative bound. The larger cube absorbs the boundary cells.

For $d$ from (4) and $d<\alpha<1$, take $\eta=N\delta\min(\delta,2B_v)$ as in (15). The total cost of these covers in dimension $4+\alpha$ is at most

$$
 C_N\delta^\alpha \#\{w:B_w\ge\delta/2\}
 \sum_v \min(\delta,2B_v)^\alpha
 \le C'_N \delta^{2(\alpha-d)} .                                \tag{17}
$$

Here $\min(\delta,2B_v)^\alpha\le\delta^{\alpha-d}(2B_v)^d$. Radii tend uniformly to zero. For each $N,J$ the closed intersection as in Section 6 has zero Hausdorff measure in this dimension. Take the countable union and let $\alpha$ decrease to $d$. Closed sets of dimension below five have empty interior. A countable local cover gives the category and measure conclusions throughout the interior. In particular the dense family of examples obtained by the selection in [BB, Section 4] can lie in a meagre null set. The estimate concerns that mechanism, without any restriction on parameters producing historic behavior in other ways.

*Dimension for generic embeddings.* Fix $K_l=K_{N,J}$ in a marked neighborhood and a particular embedding $F$. Use the cube of Section 7, shrinking it so points hitting $\overline U$ have starting maps in the perturbation neighborhood with a uniform margin. This is possible by compactness, using an intermediate neighborhood of $\overline U$ whose closure lies inside the perturbation neighborhood. On the compact set of relevant $(p,t)$ and a slightly larger neighborhood the functions in (9) at $F(p)\circ\Phi_t$ have uniformly bounded first derivatives in $p$ by Sections 2–4. All arguments there hold jointly for the extra parameters $p$. The margin ensures the functions are defined on the small cells below.

In a finite atlas of $P$ use $O(\eta^{-b})$ cells of diameter at most $C\eta$ for each word pair, with $\eta$ as above. Include a cell if at its center the initial map lies in the perturbation neighborhood, the perturbed map lies in the test neighborhood and the absolute test value is at most $C'\eta$. For all sufficiently large $n$ these cells cover every hit in $K_l$ when combined over the pairs, by (15), the uniform margins and the derivative bound. Each center passes on a set of $t$ of measure at most $C''\eta$ by Section 4. Thus the integral over times of the total covering cost in dimension $b-1+\alpha$ is bounded by (17), with constants allowed to depend on $F$ and the time cube. The sum over $n$ is finite. For almost all times the costs tend to zero, so the Hausdorff measure in this dimension vanishes. This gives density by arbitrarily small time cubes.

Finally the zero-measure condition for $F^{-1}(K_l)$ in positive Hausdorff dimension $s=b-1+\alpha$ is a $G_\delta$. For each integer $j$ ask for a finite open cover by sets of diameter $<1/j$ with sum of $s$-powers of diameters $<1/j$. This characterizes zero measure by compactness and enlargement of a cover with slack. A fixed such cover continues to work under small changes of $F$, since the compact complement of its union maps off the closed set $K_l$. Intersect over $j$, then over a sequence of $\alpha$ decreasing to $d_l$ and over the countably many $l$. This proves the corollary.
