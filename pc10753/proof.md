# Bounded-length obstructions to first failure on coefficient rays

## 1. Statement

Use all complex polynomial fields of degree at most $d\ge1$ on $\mathbb C^2$, with coefficient vector $p\in\mathbb C^N$. Start at any degree $d$ field $p_0$ with the loop and fixed transverse affine line $T$ of [PC-10753](https://openrsi.foundation/openrsi-physics/commons/p/PC-010753/). Time is complex. Simple means the derivative of the return germ differs from $1$, allowing other roots of unity. Directions $b$ have sphere measure in the underlying $\mathbb R^{2N}$.

We continue the marked fixed-point germ with values in $T$. A realization at $p$ is a rectifiable leaf loop based at its value, with field transverse to $T$ there, simple holonomy, and that very fixed-point germ under variation of **all** coefficients. Sliding the original loop gives one locally. Any such word is allowed. Use Euclidean length with multiplicities, including travel to and from the mark.

Consider either the first failure of analytic continuation on $p_0+tb$, $t\ge0$, or the first failure when one also requires a simple realization locally at every parameter. Take the supremum of the corresponding interval from zero. In the first convention some points might have no realization, with infimal length then $+\infty$.

At a simple zero with nonreal eigenvalue ratio use its two local eigenaxes in linearizing coordinates. A gate on an axis is a transverse disk at a fixed nonzero point of that axis, the same gate for each occurrence. A regular leaf path between gate centers gives a transport. Call it persistent here if the corresponding holonomy takes center to center for all nearby coefficients, following zeros and gates holomorphically. On the same gate the local circuit acts as $u\mapsto q u$, with $u$ the other linearizing coordinate and $q=\exp(2\pi i\lambda)$ for the transverse-to-axial eigenvalue ratio $\lambda$. A cyclic return means an integer power of that circuit as a germ, including power zero. Moving gates by local axial paths preserves the tests, up to composition with local powers.

**Theorem.** For almost every direction $b$, suppose either stop is finite, at $p_*$. If along a sequence tending to it from below there are realizations of bounded length, their images stay in a common bounded set. Parametrize at constant speed on the circle with the mark fixed in the parametrization. Uniformly convergent subsequences exist. For **every** such limit $g$, at least one of the following holds.

* The loop $g$ visits a zero with real eigenvalue ratio.
* The preimage under $g$ of the finite singular set has **at least two connected components**, and among the eigenaxes at the visited zeros there is a persistent transport between distinct axes or a persistent return outside the local cyclic group. In the return alternative the germ is outside that group already at $p_*$.

Thus one connected encounter with a nonreal-ratio zero cannot cause such a stop, even with arbitrary winding, varying eigenvalue ratio and possible global connections. Where all finite ratios are nonreal and there are no indicated persistent transports, infimal marked length tends to infinity at any finite stop. Real-ratio walls are not discarded. We do not know that the indicated transports are absent or that lengths stay bounded.

We prove uniform extension. For a subsequence violating both alternatives, late members have simple realizations varying holomorphically on a parameter ball about $p_*$ of radius independent of the index. The fixed-point germ agrees at the member by simplicity. Uniqueness of continuation on the remaining straight segment contradicts either stopping convention.

## 2. Generic endpoint facts

We discard countably many local proper complex analytic sets in coefficient space. Away from $p_0$ their radial projections to the direction sphere have measure zero. Indeed projection is Lipschitz on countably many compact pieces and the real dimensions are at most $2N-2$. For a hypersurface this bound also follows by covering zeros of each finite order by smooth pieces of zero sets of derivatives one order lower. No genericity is required at $p_0$. For unoriented lines apply the argument also with $-b$.

We require the degree-$d$ forms to have no common projective zero, the finite zeros to be simple with distinct nonzero eigenvalues, no zero on $T$ and $T$ noninvariant. Failures are contained in proper algebraic sets by incidence dimension. At a finite point value and first derivative are independently prescribable. A singular or repeated spectrum at a zero costs three complex equations before allowing two coordinates for the point. A zero on $T$ or a common top zero costs two before allowing one. Invariance imposes linear equations.

We need three generic facts simultaneously for all limiting paths.

1. A regular return word with nearby simple fixed points converging to a specified fixed point has a simple fixed point there. If transverse marks on $T$ converge along a regular piece of that word, the limiting mark is transverse.
2. A regular transport of axial centers at nonreal-ratio zeros persists as a center transport. A return equal at the parameter to a power of the circuit equals that power as a family of germs.
3. Every intersection of an axial leaf of such a zero with $T$ reached by a regular path is transverse.

A regular word is a finite chain of overlapping holomorphic flow boxes with specified overlap components. Its maps between transverse disks are local biholomorphisms depending holomorphically on the parameters. One can use countably many such families. Take a countable cover of the regular part of the product of parameter and phase spaces by boxes retaining the parameters, with countably many smaller overlap boxes where transverse changes are single valued. Compact paths admit finite subdivisions in these. Represent any intermediate sections on box transversals. For returns use the same transversal at both ends. Use countably many parameter neighborhoods with labeled zeros, diagonal charts as below and chosen axial gates, shrinking sections in countable bases. Thus arbitrary cuts do not introduce uncountably many exceptional sets.

For fact 1 use the displacement $F(p,u)$ on a transversal. Exclude identity fibers by a nontrivial Taylor coefficient on each product box unless the function vanishes throughout, in which case simple roots cannot approach. At a root of finite order $m$ in $u$ solve $\partial_u^{m-1}F=0$ locally for $u=f(p)$. The lower derivatives on this graph must vanish at parameters giving this order. If any is nonidentically zero, discard its zero set. Otherwise the factor $(u-f(p))^m$ has a nonvanishing cofactor locally, and simple roots can approach only for $m=1$. Take a countable subcover of each order stratum. With the simple fixed point followed, apply the same argument to the equation of $T$ in the leaf coordinate of the plaque. A plaque contained in $T$ would imply invariance by polynomiality.

For fact 2 apply the identity test to the displacement of centers, then for each integer power to the Taylor coefficients of the difference of germs. For fact 3 use the same plaque intersection argument on the regular continuation of an axial leaf. A multiple root persisting for all nearby parameters is impossible. Translate the field through small vectors normal to $T$. Its chosen separatrix and a compact path along it translate with it up to local adjustments at the gates. The defining linear function of $T$ on the plaque is nonconstant with isolated critical points. Arbitrarily small such translations split the contact locally into simple intersections. This contradicts persistence of the multiple root.

## 3. Compactness and local passages

If a point of the loops has norm $R_j\to\infty$, dilate by $1/R_j$ and multiply the rescaled field by a constant to obtain $R_j^{-d}v_{p_j}(R_j\,\cdot)$. On compact sets it converges to the top part at $p_*$. At a subsequential limit of the rescaled points on the unit sphere this is nonzero. One uniform regular flow box contains the entire rescaled loop since its diameter tends to zero. Holonomy would be the identity. This argument works also in higher dimension under the top-part condition. The Lipschitz bound now gives subsequential uniform convergence. On compact regular subarcs of the limit, finite flow-box chains describe both the nearby paths and the limit since each subarc in a box has constant transverse coordinate. An entirely regular limit is covered by fact 1.

Suppose all visited zeros have nonreal ratio. In coordinates holomorphic in the parameters the local field up to nonzero constant rescaling is
$$
\dot x=x,\qquad \dot y=\lambda(p)y,\qquad \operatorname{Im}\lambda(p_*)\ne0.
$$
Here are details of uniform linearization. After translation and diagonalization write the field as $Az+f(z)$ with $f=O(|z|^2)$. A common rotation makes the eigenvalues have uniformly positive real parts locally in parameter. For $|m|\ge2$ the divisors $m\cdot\operatorname{spec}A-A_{ii}$ are bounded away from zero, for high orders by positivity and the rest by nonreal ratio. Solve for $z=w+h(w)$ by $Dh(w)Aw-Ah(w)=f(w+h(w))$. The coefficients follow in increasing degree and are holomorphic in the parameter. Summing absolute coefficients by degree, both components of $h$ together are majorized by the small analytic solution $H=C M(2s+H)$, where $C$ bounds inverse divisors and $M$ sums uniform Taylor coefficient bounds of $f$ by degree starting at degree two. This follows by multiplication of series and the implicit function theorem.

Choose disjoint small coordinate bidisks off $T$ about the visited zeros. Cover the closed set of singular times of the limiting loop by interiors of finitely many disjoint closed intervals with regular endpoints, each mapping strictly inside one chart. Take a finite union of short open intervals with closures there, merging overlaps and enlarging slightly if needed. The mark stays outside. If singular times are connected, one interval suffices. Complementary arcs give regular words. At each endpoint take a section by fixing a nonzero coordinate and slide the nearby endpoint to it by a short plaque path, with inverse adjustment on the adjacent piece. Keep margin inside the charts.

Each local piece has a lifted complex time $\tau$. Integrate $dx/x$ if $x\ne0$, otherwise $dy/(\lambda y)$. Its endpoints satisfy
$$
(x',y')=(xe^\tau,y e^{\lambda\tau}).
$$
The time preimage of a bidisk for a fixed start is convex, being cut out by real linear inequalities. Replacing a piece by its straight time segment preserves the holonomy including the lifted choice on an axis. If times stay bounded, pass to a limit of them. Straight segments then converge to a compact regular arc by the nonzero endpoint and bounded times. Absorb these pieces into regular words. Subsequences leave only passages with $|\tau_j|\to\infty$, called long. This measures net time, not time variation.

Call an end axial if its limiting point is on a local eigenaxis, ordinary otherwise. Every long passage has at least one axial end. Otherwise $\operatorname{Re}\tau_j$ and $\operatorname{Re}(\lambda_j\tau_j)$ are bounded, and these real linear forms have uniformly invertible joint matrix. At an axial end move to the chosen gate by a fixed bounded local path and its continuation. Normalize coordinates so gates are $x=1$ and $y=1$. For a passage with one ordinary and one axial end use the same section type at both ends. For example for axial end on $y=0$, move the ordinary end to $x=1$ by a chosen logarithm of $1/x$, adding a fixed integral turn count making the new $y$ sufficiently small and nonzero. This works since $|q|\ne1$, with the segment inside by convexity. These adjustments and inverses are regular words. Between two $x=1$ sections the passage acts by $u\mapsto q^k u$ for some integer $k$, since $\tau=2\pi i k$. Exchanging axes replaces $\lambda$ by $1/\lambda$.

## 4. Two extension calculations

The remaining word is cyclically alternating between long local passages and fixed regular words. Ignore the mark temporarily but retain its position on a regular word. We always solve in a coefficient ball about $p_*$, shrinking a finite number of times. A unit below means holomorphic and uniformly bounded above and away from zero there, for all late indices.

**One axial end per passage and per regular word.** Orient the circuit so each passage goes from ordinary to axial. Indeed once the orientation is chosen at one passage, alternation forces it everywhere. Reversal replaces the holonomy by its inverse with the same simple fixed-point germ. Write $r_i$ for ordinary inputs and $s_i$ for axial outputs. In gate coordinates the equations are
$$
s_i=q_i(p)^{k_{ij}}r_i,\qquad r_{i+1}=h_i(p,s_i)
$$
with indices cyclic, $h_i$ regular and $h_i(p_*,0)=r_{i+1}^*\ne0$. At $p_j$ each power tends to zero because $s_i\to0$ and $r_i\to r_i^*\ne0$. Its modulus decays uniformly exponentially in $|k_{ij}|$ on a common ball since the sign of $\log|q_i|$ is fixed with a gap. On a small closed polydisk about $r^*$ the right sides for $r_{i+1}$ therefore map strictly inside and have Lipschitz constant less than $1/2$ in max norm, by bounded derivatives of the finitely many $h_i$. Iteration gives a unique holomorphic solution there, necessarily the given one at $p_j$. The return derivative tends uniformly to zero in this orientation by the chain rule. Each $s_i$ is a power of its own circuit times a unit. There is no comparison between rates at different gates.

**One long passage with two axial ends.** The regular word between them takes center to center at the limit and hence persists by fact 2. If both gates are the same, the equation is $u=h(p,q^k u)$ where $h(p,0)=0$ and $h_u(p,0)\ne0$. Reverse if necessary so $q^k\to0$ uniformly. The unique nearby solution is $u=0$, simple, by contraction. This does not require $h$ cyclic.

For distinct axes of this one zero, travel from $(1,u)$ to $(v,1)$, returning via $u=h(p,v)=v c(p,v)$ where $c$ is a holomorphic unit near $(p_*,0)$. Then
$$
u=e^{-\lambda\tau},\quad v=e^\tau,\quad
-(1+\lambda)\tau=\log c(p,v)+2\pi i k.
$$
Use a fixed local logarithm. The integers $k=k_j$ have $|k_j|\to\infty$. At $p_j$ the real part of $\tau$ tends to $-\infty$. The real part of $-2\pi i/(1+\lambda)$ is nonzero at $p_*$. Hence on a common parameter ball the map
$$
v\longmapsto
\exp\left(-\frac{\log c(p,v)+2\pi i k_j}{1+\lambda(p)}\right)
$$
and its derivative tend uniformly to zero on a fixed small closed disk. Its unique fixed point recovers the original lifted time by the displayed log equation. Both endpoints stay close to the axes and the straight time segment realizes the local passage. For the actual return, differentiation with $p$ fixed gives $dv/du=-v/(\lambda u)$, so the return derivative is $-(1+v c_v/c)/\lambda$, uniformly separated from $1$ after shrinking. This checks simplicity for the genuine loop independently of contraction of the auxiliary equation.

In both calculations regular paths are continued by their finite box chains. On a regular word containing the mark the limiting plaque at the mark lies on a continued axial leaf, since the word has an axial end. By fact 3 it meets $T$ transversely. Thus the original mark is recovered holomorphically by the local intersection near the limiting mark. Endpoints stay in the required neighborhoods uniformly by shrinking the ball and taking late indices. This proves extension whenever there was just one long passage, in particular for connected singular times. It also treats a word with one axial end on each piece.

## 5. Several passages and restoration of the mark

Assume the second alternative's persistent transport condition fails among the visited zeros. By fact 2, whenever a regular word joins two axial ends it joins the same gate to itself and acts **exactly** by $q^m$ in a neighborhood of the center, for some fixed integer $m$. The path itself need not be local or homotopic to a local path.

If such a word lies between two different long passages, replace it by that local circuit power, storing the original word for restoration. Both neighboring passages are now in the same chart. Combine the three local pieces by adding their lifted times in the same normalization. This is valid for germs as well as endpoint values. A local circuit along the axis has exactly the same holonomy germ as the stored word for all nearby coefficients. At nearby endpoints the continued circuit is still inside the bidisk, and straightening the combined time preserves its holonomy. This operation can remove the mark temporarily.

By subsequence the new passage is long or has bounded converging times. In the latter case absorb its straightened arc into the regular words, retaining its two ends as auxiliary cuts. The new regular word is again a fixed finite chain near its limiting arc. Test its ends afresh. Each step decreases the long count. Bounded section adjustments can be inverted at any step. If only one long passage remains with both ends axial, the same-gate case of Section 4 applies. If no regular word between long passages has two axial ends, counting ends gives exactly one per passage and one per regular word. Indeed each long passage needs at least one and each intervening regular word has at most one. If no long passages remain, fact 1 applies to the regular loop. Simplicity of the given members is preserved at each reduction, by equality of germs and conjugacy under moving the cut.

We give details of undoing the reductions. Small gate values alone would not control the intermediate mark after a very large power followed by its inverse. We use the following property for every retained axial cut, using the normalized gate on its axis.

> Its solved transverse coordinate is identically zero, or is $q^{n_j}$ times a unit, with $q$ the circuit of this very gate and $|q^{n_j}|\to0$ uniformly.

For the final reduced word this holds at the ends by Section 4. In this part there is no distinct-axis one-passage case, by the assumption on persistent transports. For any additional axial cut in a regular piece, join it along that piece to its axial end. The limiting transport must be cyclic by the same assumption and fact 2, so just a fixed power intervenes. If the entire reduced word is regular, use fact 1. At an axial cut the whole regular return fixes the center persistently by fact 2, so the simple solution there is identically zero. Ordinary cuts stay near their nonzero coordinates after shrinking. All these statements concern finitely many retained cuts.

Undo a combination by recovering its intermediate axial gate, say $x=1$ with transverse coordinate $w$. Use one outer endpoint of the combined local arc, reversing time as needed to travel from it to this gate. If that endpoint is ordinary, its coordinates $(a,b)$ are near a fixed pair of nonzero numbers and
$$
w=b\exp(-\lambda\log a)\,q^{k_j}.
$$
The log is taken on a fixed disk off zero and the integer selects the original lift at $p_j$. If the endpoint is on the same gate in the limit, in normalized sections $w=u q^{k_j}$. The claimed property follows by adding exponents, or $w$ is identically zero.

For the other axial type the endpoint is $(u,1)$, where $u$ cannot be zero at $p_j$ since a local path reaches $x=1$. By the property already proved,
$$
u=\exp(2\pi i n_j/\lambda)\,U_j,\qquad
w=\exp(-\lambda\log U_j)\,q^{k_j}.
$$
Indeed the time to $x=1$ is $-2\pi i n_j/\lambda-\log U_j+2\pi i k_j$, and $\exp(-2\pi i n_j)=1$. Logs of the units can be chosen uniformly bounded after shrinking once. Choose bounded imaginary parts at the center, then use Cauchy estimates and the uniform lower bound on a smaller ball. In all three cases $w(p_j)\to0$ forces the resulting power to decay uniformly whenever $w$ is nonzero, since $|q|$ stays away from one. This establishes the property at the recovered cut. The other side of the intervening word differs by the fixed power $q^m$ and satisfies it too.

For clarity, the time on the remaining subarc is the total time minus the recovered time and the circuit time in common coordinates. Thus it realizes the prescribed far endpoint by the diagonal flow law. For bounded combined arcs the total time depends holomorphically near the given regular path by transversality at the end. For long arcs use the chosen lift of the solved passage. Straight segments for each reconstructed local piece stay inside by convexity. Restore the actual intervening regular word in place of the circuit, using equality of holonomy on a fixed small disk now containing the recovered coordinates. This preserves simplicity. At the original parameter every lift agrees with the chosen one by construction, including any axial circuit. Finite reverse induction restores the original words. If the mark was removed, its stored regular word had axial ends, hence the original transverse intersection is recovered by fact 3 just as in Section 4. If retained on a wholly regular final word use fact 1. This proves the asserted common-ball extension and the theorem.

## 6. Limits of the conclusion

A real nonzero ratio can occur on a real hypersurface. The exponential estimates on a common coefficient ball and the two independent real time bounds both fail there. The argument gives no global bound on the number of passages as length grows. Nor does a density theorem for separatrix connections settle which holonomy identities persist on an open coefficient neighborhood. This leaves the unrestricted almost-every-ray question open.
