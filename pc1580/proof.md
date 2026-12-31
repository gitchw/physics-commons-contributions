# Return scales and limits for PC-1580

## 1. Statements and scope

Consider the real map $f(x,y)=(x^2+c-by,x)$ of [PC-1580](https://openrsi.foundation/openrsi-physics/commons/p/PC-001580/). Thus $0<|b|<1$, the entropy is zero, and both stable branches are unbounded almost everywhere for every ergodic probability other than a sink measure. Use nested periodic disks $D_n$ as in the question. Put $R=R_n$, $T=f^R$, $\chi=-\log |b|$. We may retain strictly increasing periods. We write invariant for setwise equality with the image, and forward invariant for inclusion. Derivatives on a closed rectangle are understood up to its boundary. Throughout, $e^{o(R)}$ in upper bounds denotes a factor at least one whose logarithm divided by $R$ tends to zero. We use the interiors of the disks, with $T(\overline D_n)\subset D_n$ and disjoint open phases $f^jD_n$ for $0\le j<R$. Compact containment and the global homeomorphism give compact closures. The estimates use zero entropy on compact invariant dynamics and do not require the stable-branch hypothesis.

Here are three results. The first gives a necessary scale estimate for **every** tower in the problem. The second identifies a necessary property of limits. The third is a sufficient geometric criterion for **existence of a convergent sequence**, with additional hypotheses. No estimate assumes a bound on successive period ratios.

**Theorem 1 (physical scale).** There is a nonempty compact invariant aperiodic set $K$ in the tower. Write $K_{n,j}=K\cap f^jD_n$. Each phase is nonempty and $T(K_{n,j})=K_{n,j}$. Uniformly in $j$,

$$
\frac{1}{R_n}\log\operatorname{diam} K_{n,j}\longrightarrow 0 .
$$

In fact, once $|b|^R\le 1/20000$, the Euclidean operator-norm oscillation of $DT$ on the convex hull of any one of these phases exceeds $1/100$, even after any affine change of coordinates. For each fixed tower and choice of $K$, the diameter assertion also holds for orthogonal projections to every line outside a set of directions of Hausdorff dimension zero.

For a compact connected subset of the closed level-$n$ tower containing a whole phase and mapped into itself by $T$ there is also a width bound in **every** direction, including a direction chosen separately at each level. Its minimum width is at least $|b|^{R_n} e^{-o(R_n)}$. Section 3.1 proves a more general two-projection estimate (3a) that also applies before trapping has been established.

**Theorem 2 (limits).** Let a common closed rectangle $I\times J$, $I\subset J$, carry $C^1$ return maps into itself, each conjugate to a restriction of $T$ and retaining a compact, nonempty, invariant set with no periodic point. If these maps converge in $C^1$ there to $(g(s),s)$, then

$$
h_{\rm top}(g)=0,\qquad \operatorname{Per}(g)=\{2^k:k\ge0\},
$$

where periods are least periods. This argument uses control on a trapping rectangle containing the retained dynamics. It makes no assertion from convergence merely in a neighborhood of one turning point.

In the natural coordinates $(\pi_2 T,\pi_2)$ of Section 5, after equal affine scaling, **every** $C^1$ limit on such a rectangle has this form and period set when the physical box lies in $\overline D_n$ and contains $K_{n,0}$. The integral of the absolute transverse derivative is at most $|b|^R e^{o(R)}$ in any orthonormal observation frame. This assertion does not assume distortion estimates on the charts.

**Theorem 3 (a sufficient test).** Sections 5–7 give a criterion on horizontal inverse branches of $\pi_2 T$ and one reference slice. It forces actual Hénon-like trapping returns on the whole rectangle, precompactness in $C^1$, and a single nondegenerate quadratic turn for every limit. It permits exponential growth of the inverse horizontal derivative, including off the reference slice. In the notation there the transverse error in $C^1$ is at most

$$
e^{-\chi R+o(R)} M^3 .
$$

The test uses a graph branch with $\limsup R^{-1}\log M<\chi/4$, where $M=\max(1,\sup w/|q_x|)$ and $q=\pi_2 T$. On one slice it requires a trapping margin and a profile of the form $h$ or $a\pm h^2$ for a diffeomorphism $h$ with uniformly bounded $|h''/h'|$. The first option presumes no turn. The estimates allow exponentially small $|q_x|$ and require neither intermediate-time Pesin estimates nor a separate physical width hypothesis. We do not establish the hypotheses of this test for every map in PC-1580 or prove convergence of the entire tower to a unique fixed point.

## 2. A planar derivative estimate

Let $U$ be $C^1$ on a neighborhood of the convex hull of a nonempty compact set $E\subset\mathbb R^2$. Suppose $U(E)=E$ and $E$ contains no point fixed by $U^2$. Write

$$
\mathcal A=\operatorname{conv}\{DU(z):z\in\operatorname{conv}E\},
\quad t=\max_{\mathcal A}|\operatorname{tr} A|,\quad
m=\min_{\mathcal A}|\operatorname{tr} A|.
$$

**Lemma.** If $|\det A|\le\delta^2$ throughout $\mathcal A$ and $0<\delta\le1/100$, then

$$
t\ge 1-116\delta^2,\qquad m\le14\delta. \tag{1}
$$

Both convex hulls matter. Every difference $U(p)-U(q)$ for $p,q\in E$ is a matrix from $\mathcal A$ applied to $p-q$, by integration on the segment. A common operator norm strictly below one would contradict preservation of the positive diameter. All arguments allow simultaneous linear changes of basis. Polarizing the determinant at the midpoint of $A,B\in\mathcal A$ gives

$$
|\operatorname{tr} A\operatorname{tr} B-\operatorname{tr}(AB)|
=|4\det((A+B)/2)-\det A-\det B|\le6\delta^2. \tag{2}
$$

First suppose $t\le 1/4$. Maximize the absolute upper-right entry over $\mathcal A$ and all orthonormal frames. If the maximum $L$ vanishes all matrices are scalar and contract. Otherwise choose a maximizing matrix $A$ with entry $L>0$. Differentiating under rotation of the frame gives equal diagonal entries $a=\operatorname{tr} A/2$. The lower-left entry $c$ satisfies $|Lc|\le t^2/4+\delta^2$. For any $B$ with entries $u,v,z,d$ in row order, (2) gives

$$
|Lz|\le |a\operatorname{tr}B|+|cv|+6\delta^2
\le 3t^2/4+7\delta^2=:P .
$$

Since $|v|\le L$, we have $|(u-d)/2|^2\le t^2/4+\delta^2+P=t^2+8\delta^2$. A single diagonal rescaling bounds both off-diagonal entries by $\sqrt P$ for all $B$. The maximum absolute row sum is at most

$$
t/2+\sqrt{t^2+8\delta^2}+\sqrt P\le 5t/2+6\delta<1 .
$$

This is impossible.

Now $t>1/4$. Diagonalize a matrix $A$ with $|\operatorname{tr}A|=t$. The eigenvalues are real, with $|\lambda|\ge t/2$, $|\mu|\le 2\delta^2/t$ and $|\lambda-\mu|\ge 0.99t$ by the quadratic formula. For $B$ as above, (2) yields

$$
|(\lambda-\mu)d+\mu\operatorname{tr}B|\le 6\delta^2,
\qquad |d|\le9\delta^2/t,\qquad
|u|\le t+9\delta^2/t,\qquad |vz|\le11\delta^2 .
$$

For a second matrix $B'$ we get $|vz'+v'z|\le25\delta^2$ from (2) and the bounds on $u,d$. The smaller of $|vz'|,|v'z|$ is at most $11\delta^2$, by their product. Consequently $\max|v|\max|z|\le36\delta^2$.

One diagonal change therefore gives $|v|\le80\delta^2$, $|z|\le 36/80$. If one maximum vanishes, simply shrink the other entry. The row sums are at most $t+116\delta^2$ and $36/80+36\delta^2$. This proves the first bound of (1).

For the second, rescale instead to $|v|,|z|\le6\delta$. If $m>14\delta$, all traces have the same sign by convexity. Since $|d|\le0.36\delta$, the cone $|y|\le|x|$ maps strictly inside itself on nonzero vectors, with the sign of $x$ preserved for all matrices or reversed for all of them. Indeed $|u|-|v|>(14-0.36-6)\delta$ while $|z|+|d|\le6.36\delta$. Every chord of $E$ belongs to this cone. Otherwise its successive preimage chords must remain outside, where their second components contract forward by a factor at most $6.36\delta<1$, contradicting boundedness of $E$. Thus projection to $x$ is injective on $E$, and $U^2$ preserves the resulting order. Being onto, it fixes the least element. This contradiction proves (1).

**Constant determinant consequence.** Suppose $\det DU$ is constant of magnitude at most $1/20000$. If $\sup_{x,y\in\operatorname{conv}E}\|DU(x)-DU(y)\|\le1/100$, every convex combination $B=\sum_i p_i A_i$ of these derivatives satisfies

$$
\det B=\sum_i p_i\det A_i-\sum_{i<j}p_i p_j\det(A_i-A_j),
\qquad |\det B|\le 1/20000+(1/100)^2/2 .
$$

Apply (1) with $\delta=1/100$. The trace oscillation is at least $1-116\delta^2-14\delta$, whereas the norm assumption bounds it by $2/100$. Affine conjugacy preserves the constant determinant, convex hulls and the period obstruction, so the same contradiction holds in every affine frame.

## 3. From the tower to a physical scale

Put $E_n=\bigcup_{0\le j<R_n} f^j\overline D_n$. These are compact, forward invariant and decreasing, by nesting and forward invariance. Also $f^{R_n} E_n$ is inside the union of the disjoint open phases. Choose a minimal nonempty compact forward invariant set $K$ in $\bigcap E_n$. Then $f(K)=K$, so $K$ lies in the open phases at every level. They are cyclically permuted on $K$, proving the phase assertions. A periodic point there would have period divisible by every $R_n$, which is impossible. The same exclusion holds on $\bigcap E_n$ for periodic points. In particular one need not identify the given levels as consecutive renormalizations. In fact $R_n$ divides $R_{n+1}$ by following a point of $K\cap D_{n+1}$ for one return in the coarser cycle.

We need derivative bounds on the **moving disks**. Write

$$
L_n=\max_{0\le k\le R_n}\sup_{z\in E_n}\|Df^k(z)\|.
$$

Then $\log L_n=o(R_n)$. To see this, every invariant probability on $\bigcap E_n$ has top Lyapunov exponent at most zero on almost every ergodic component. A positive exponent would, by the constant determinant, give a hyperbolic saddle measure without atoms. The local obstruction is [Katok, Theorem (4.2), its proof and Corollary (4.1)](https://www.numdam.org/item/PMIHES_1980__51__137_0.pdf), also used in the proof of [Crovisier–Pujals–Tresser, Proposition 23](https://arxiv.org/pdf/2005.14278). We spell out the localization since entropy outside the physical dynamics would not suffice.

On a neighborhood of $E_1$ realize the polynomial map as the restriction of a smooth sphere diffeomorphism. Indeed it is the linear map $(x,y)\mapsto(-by,x)$ followed by the shear $(u,v)\mapsto(u+v^2+c,v)$. The latter is a time-one flow whose vector field can be smoothly cut off outside a ball containing the relevant flow segments. For the linear map, first separate a reflection if needed, then join the positive-determinant factor smoothly to the identity in the positive general linear group. Cutting off the corresponding time-dependent linear vector field in the same way gives a diffeomorphism equal to the identity near infinity. A Euclidean reflection itself extends smoothly to the sphere.

The invariant measure is supported in $f^{R_1} E_1$ inside the open forward invariant union of the level-one phases. Katok's proof for a nonatomic hyperbolic measure produces a periodic saddle arbitrarily close to a point of the support with a transverse homoclinic point, by closing in a common Pesin block and crossing stable and unstable plaques. Choose the saddle inside that open union. Its whole orbit and the orbit of the homoclinic point lie there by forward invariance, since the latter approaches the saddle orbit in backward time. Their compact closure is still inside. The horseshoe can be taken in any neighborhood of this closure, so it would give positive entropy for the original $f$. This proves the claimed exponent bound without any uniqueness assumption on measures.

If $L_n\ge e^{\epsilon R_n}$ along a subsequence, take maximizing base points and unit directions, and lengths $k_n\le R_n$. The lengths tend to infinity by boundedness of $Df$ on $E_1$. Form empirical probabilities up to $k_n-1$ for the continuous lift $(z,v)\mapsto (fz,Df(z)v/\|Df(z)v\|)$. A weak limit is invariant, projects to $\bigcap E_n$ and integrates $\log\|Df(z)v\|$ to at least $\epsilon$. By invariance this integral equals that of $k^{-1}\log\|Df^k(z)v\|$ for every $k$. Its limsup is at most zero by the preceding exponent bound and bounded convergence applied to the upper bound $k^{-1}\log\|Df^k(z)\|$ (uniformly bounded in absolute value by compactness and invertibility). This is a contradiction. In particular all fixed positive derivative orders of $T$ on $E_n$ are bounded by $e^{o(R)}$. For order $r\ge2$ differentiate the recursion for iterates, propagate its inhomogeneous terms by products of first derivatives of norm at most $L_n$, and sum at most $R$ terms. Each term before propagation is bounded by a fixed sum of products of lower derivatives because $f$ is quadratic. Induction gives the claim.

Here one must control chords that can leave the disks. For $p\in E_n$ and $a=\|h\|$, write $h_j=f^j(p+h)-f^j(p)$. The quadratic Taylor remainder has norm at most $\|h_j\|^2$. Propagating along the unperturbed orbit gives, for $j\le R$,

$$
\|h_j\|\le L_n a+L_n\sum_{i<j}\|h_i\|^2 .
$$

If $a\le(8R L_n^2)^{-1}$, induction bounds this by $2L_n a$. The matrix differences of the one-step derivatives are then bounded by $4L_n a$. The perturbed products $P_j=Df^j(p+h)$ satisfy

$$
\|P_j-Df^j(p)\|\le4 R L_n^2 a\max_{i<j}\|P_i\| .
$$

A second induction yields $\|P_j\|\le2L_n$ and $\|P_j-Df^j(p)\|\le8R L_n^3 a$.

If $d=\operatorname{diam}K_{n,j}\le(1600 R L_n^3)^{-1}$, every point of its convex hull is within $d$ of a fixed phase point. The oscillation of $DT$ there is at most $16 R L_n^3d\le1/100$, contradicting Section 2 for deep levels. Thus we have the explicit lower bound

$$
\operatorname{diam}K_{n,j}>(1600 R_n L_n^3)^{-1}.
\tag{3}
$$

For each phase choose a diameter chord. For fixed $\epsilon>0$ the directions in which its projection has length less than $e^{-\epsilon R}$ times its length lie in a bounded number of arcs of length $O(e^{-\epsilon R})$. There are $R$ phases. For any $s>0$, $\sum_n R_n e^{-s\epsilon R_n}<\infty$ since periods are strictly increasing integers. Covering the limsup by tails of these arcs, then taking $\epsilon=1/k$ for all positive integers $k$, proves the projection statement. This is for the chosen tower. It neither certifies a prescribed exceptional axis nor constructs charts in the other directions.

### 3.1. All observation directions on connected sets

Here is a different projection estimate with **no exceptional direction**. In any orthonormal frame write $T=(P,q)$. For each level and phase let $B_n$ be any compact connected subset of $E_n$ containing $K_{n,j}$. Write

$$
W=\max\{\operatorname{osc}_{B_n} y,\ \operatorname{osc}_{B_n}q\}.
$$

Then, uniformly in these choices, including frames varying with the level,

$$
W\ge \exp(-\chi R-o(R)),\qquad
\sup_{B_n}|\partial_x^a q|\le W e^{o(R)}
\quad\text{for every fixed integer } a\ge1. \tag{3a}
$$

For $B_n=f^j\overline D_n$, or any such set with $T(B_n)\subset B_n$, $W$ is just its width in the observed direction. For a straightening box we will use the two oscillations before proving trapping.

**Uniform local control.** For orbit lengths up to $2R$ the derivative bound on $E_n$ is $L_n^2$ by forward invariance. The chord argument above with $2R,L_n^2$ in place of $R,L_n$ gives a radius $(16R L_n^4)^{-1}$ on which all these products, starting at points this close to $E_n$, have norm at most $2 L_n^2$. We may shrink the radius to $(64R L_n^6)^{-1}$ so that intermediate positions are still within the first radius of $E_n$, by the bound on $h_j$. The same inhomogeneous recursion now bounds each fixed derivative order of $T,T^2$ by $e^{o(R)}$ throughout this smaller tube. Equation (3) also holds with $2R,L_n^2$ in place of $R,L_n$ for every nonempty compact $T^2$-invariant subset of $K_{n,j}$, since none contains a point fixed by $T^4$. All estimates are unchanged by orthonormal frames.

**A thin strip forces a critical point of the other projection.** Consider any subsequence on which $W\le e^{-\eta R}$ for some $\eta>0$. Take $y_0$ in the $y$ projection of $B_n$. The $x$ projection $H$ of $B_n$ is an interval by connectedness. Every point of $H\times[y_0-W,y_0+W]$ is within $2W$ of $E_n$ and hence is in the smaller tube for large $n$. The length of $H$ is at least $e^{-o(R)}$ by (3). We claim that $p(x)=P(x,y_0)$ cannot be monotone on $H$ for infinitely many of these levels.

Suppose otherwise and restrict to those levels. Let $\psi$ be $p$ clipped to $H$ by nearest-point projection, still monotone with Lipschitz constant at most $e^{o(R)}$. On $K_{n,j}$ one step of the $x$ dynamics differs from $\psi$ by at most $W e^{o(R)}$ by vertical comparison, since the actual image projects inside $H$. Two steps therefore differ from the nondecreasing $\psi^2$ by at most $d_n=W e^{o(R)}$ with a suitable uniform factor. Here $\psi^2$ denotes the second iterate. Choose a nonempty compact minimal set $A$ for $T^2$ in $K_{n,j}$. Every point in it is recurrent. At each $x$ in the projection of $A$ we must have $|\psi^2(x)-x|\le d_n$. For instance if $\psi^2(x)>x+d_n$, all positive $T^2$ iterates have first coordinate at least $\psi^2(x)-d_n>x$ by induction. The reverse inequality is ruled out in the same way.

It follows that $T^2$ moves each point of $A$ horizontally by at most $2d_n$. A dense forward orbit in $A$ shows that its horizontal projection has no gap longer than $2d_n$ in its interval hull $H_A$. The diameter estimate for $T^2$ above implies $|H_A|\ge e^{-o(R)}$. Consequently $T^2-\mathrm{Id}$ has norm at most $W e^{o(R)}$ on $H_A\times\{y_0\}$, by horizontal and vertical comparison with points of $A$. Its $x$ derivative tends to zero exponentially there by one-sided differences of step $e^{-\eta R/2}$ and the second derivative bound. At endpoints use the direction with more room. The same conclusion holds on $\operatorname{conv}A$ by vertical comparison.

Thus the first column of $D(T^2)$ there is $(1,0)^{\mathsf{T}}$ plus exponentially small errors. Its other entries are at most $e^{o(R)}$. Since $\det DT^2=b^{2R}$, its lower-right entry also tends to zero exponentially. On the convex hull of the derivative matrices the traces therefore tend uniformly to one and determinants to zero. This contradicts (1) with $U=T^2$ and $E=A$, proving the claim.

**Interpolation.** At a critical point of $p$ we have $|P_y q_x|=|b|^R$ on the segment $H\times\{y_0\}$. In particular $W$ cannot vanish, since if it did then $q$ would be constant there. Also $\operatorname{osc}_H q(\cdot,y_0)\le W e^{o(R)}$ by vertical comparison with $B_n$. For fixed integers $k>a\ge1$, take $k$ equally spaced points starting at an arbitrary $x\in H$ with step $W^{1/k}$ toward the longer side of $H$. They fit for all sufficiently large levels. Taylor expansion through degree $k-1$, or polynomial interpolation on the fixed nodes $0,\ldots,k-1$, gives

$$
\sup_{x\in H}|\partial_x^a q(x,y_0)|
\le e^{o(R)} W^{1-a/k}.
$$

Indeed subtract the constant term and solve the fixed Vandermonde system. Both the oscillation and the Taylor remainders are at most $W e^{o(R)}$, and the coefficient of order $a$ contains a factor $W^{a/k}$. With $a=1$ this yields

$$
e^{-\chi R}\le e^{o(R)} W^{1-1/k}.
$$

Taking a limsup of $R^{-1}\log(1/W)$ first and then sending $k$ to infinity gives the first bound in (3a). Dividing the general interpolation estimate by $W$ now gives an upper exponential rate at most $a\chi/k$ for the ratio. Again send $k$ to infinity and transfer the bound to $B_n$ by vertical comparison, using derivatives of order $a+1$ in the tube. This proves both estimates on every exponentially thin subsequence. On subsequences with $\log(1/W)=o(R)$ the direct derivative bounds suffice. Since $W$ is uniformly bounded above, any exponential violation of (3a) would have an exponentially thin subsequence. This proves uniformity.

## 4. Why a one-dimensional limit must have all dyadic periods

We first prove a stability fact for a $C^1$ interval self-map $g:I\to I$. Assume that all its periods divide the positive integer $l$. On $I\times J$ let $G(s,t)=(g(s),s)$. For **every** sufficiently $C^1$-close self-map $H$ of this rectangle, every nonempty compact invariant set contains a point fixed by $H^{2l}$. In particular every periodic orbit has period dividing $2l$. No hyperbolicity of the interval cycles is needed.

Otherwise take $H_i\to G$ and nonempty compact invariant sets avoiding $\operatorname{Fix}(H_i^{2l})$. Pass to minimal sets $A_i$ for $H_i^l$ inside them, then to a Hausdorff limit $A$. Each $A_i$ is internally chain transitive, since every forward orbit is dense there. The same holds for $A$ under $G^l$. Indeed for any error tolerance, approximate both endpoints by points of $A_i$, take a positive-length chain there with one third that tolerance, and move its vertices to $A$, using uniform convergence and uniform continuity. The errors are bounded step by step independently of chain length.

Project to $s$. The resulting compact set $C$ is internally chain transitive for $g^l$. Its points are chain recurrent, meaning that arbitrarily accurate positive-length approximate orbits return to their starting point. The periodic set of $g^l$ is its fixed set, hence closed. By the closed-periodic-set theorem of [Li and Ye, Theorem A](https://doi.org/10.1017/S0004972700032809) for tree maps, every chain recurrent point is periodic. Thus $g^l$ is the identity on $C$. Internal chain transitivity now implies $C$ is a point or a closed interval, since a gap blocks sufficiently fine chains.

On $\operatorname{conv}A$, the derivative

$$
DG^l(s,t)=
\begin{pmatrix}(g^l)'(s)&0\\(g^{l-1})'(s)&0\end{pmatrix}
$$

has constant trace. For an interval of positive length the trace is one, including its endpoints by continuity. For a singleton projection it is evaluated at one point. All convex combinations have determinant zero. As $H_i^l\to G^l$ in $C^1$ and $\operatorname{conv} A_i\to\operatorname{conv} A$, trace oscillations and maximum absolute determinants on the convex hulls of the derivative families tend to zero. Indeed each derivative is uniformly close to one in the limiting family, and the same error bounds convex combinations. This contradicts (1) applied to $H_i^l,A_i$ with $\delta=1/100$. This proves stability.

Apply it now to a limit as in Theorem 2. Bounded periods would divide a common $l$, which contradicts the aperiodic invariant sets. Also $g$ has zero entropy. If it had positive entropy, an iterate would have two separated intervals with endpoint images strictly spanning both intervals, by [Misiurewicz and Zgliczyński, Section 3, Theorem 3.2](https://ww2.ii.uj.edu.pl/~zgliczyn/papers/entropia/entr.pdf). The same strict horizontal crossings hold uniformly on each of the two vertical sides of each corresponding strip for the same iterate of every sufficiently close return. The second coordinate stays in $J$. A path across either strip thus maps over a subpath crossing either prescribed next strip. Repeatedly restricting the path realizes every finite binary itinerary. Distinct words give separated orbit segments at the strip gap, implying positive entropy for the return. This contradicts its conjugacy to a restriction of $f^R$. For the compact forward invariant restriction one can also pass to its maximal invariant subset, which carries all invariant probabilities. This use of crossings is classical, as in [Catsigeras, Gambaudo and Moreira, Section II](https://webiie.fing.edu.uy/sites/default/files/biblio/28914/catgammor1994preprint.pdf).

Finally the interval entropy criterion and Sharkovskii's theorem, as recalled in [Ruette, Section 1](https://arxiv.org/pdf/1906.03649), give precisely all powers of two from zero entropy and unbounded periods. This identifies a period set. It does not identify a unique map.

## 5. Straightening and an integral estimate without distortion bounds

At each level choose orthonormal physical coordinates $(x,y)$, with original $y$ the default, and write $T=(P,q)$. A different observation direction means first performing a Euclidean rotation of the plane, held fixed during the return. For $v\in\mathbb R$, $w>0$, consider the coordinates

$$
\Phi(x,y)=(s,t)=((q(x,y)-v)/w,(y-v)/w).
$$

These are a horizontal straightening followed by an affine change of scale. Use a single inverse branch $Z(s,t)=(X(s,t),v+wt)$ on $I\times J$, with $q_x\ne0$ there, $Z(I\times J)\subset\overline D_n$. A branch means an actual smooth inverse on a neighborhood of this compact rectangle. Both $I,J$ are fixed nontrivial compact intervals, with $I$ interior to $J$. Suppose for the moment that $T$ takes this physical rectangle into itself and the rectangle contains $K_{n,0}$. Define

$$
B=P\circ Z,\qquad F=\Phi T Z=(r(s,t),s),
\qquad r(s,t)=\frac{q(B(s,t),v+ws)-v}{w}.
$$

This is an exact conjugacy. Its companion form follows because $q$ is the second coordinate of $T$. Before knowing trapping, the formula still defines $r$ since the polynomial $q$ is global. The determinant of $D(TZ)$ gives a useful identity,

$$
-w B_t=b^R w X_s,\qquad B_t=-b^R X_s,\qquad
r_t=-\frac{b^R}{w}\,q_x(TZ)X_s. \tag{4}
$$

For each fixed $t$, $X$ is strictly monotone in $s$ and its range has length at most $\operatorname{diam}E_1$. For $B_n=Z(I\times J)$ the quantity $W$ in (3a) equals $w\max(|I|,|J|)$. Hence $\sup_{B_n}|q_x|/w\le e^{o(R)}$. Under trapping, $TZ\in B_n$, so (4) gives

$$
\int_{I\times J}|r_t|\,ds\,dt
\le |b|^R e^{o(R)} |J|\operatorname{diam}(E_1). \tag{5}
$$

This estimate allows concentration of inverse derivatives. Any continuous limit of the derivatives has zero $t$ derivative, proving the remaining assertion of Theorem 2. In fact uniform convergence alone implies independence of $t$. Integrate along vertical lines between any two heights, then in $s$, and use continuity of the limit. The argument uses trapping, retention of the phase and a single inverse branch. No direction or width test is required.

## 6. A test on the inverse branches and one slice

Here are the exact hypotheses of Theorem 3, on any infinite selection of levels. We give the margins explicitly to keep track of the turning region. Fix

$$
I=[-1,1],\quad J=[-3/2,3/2],\quad I^+=[-2,2].
$$

For a real $C^3$ diffeomorphism $u$ on $I^+$ write

$$
Su=\frac{u'''}{u'}-\frac32\left(\frac{u''}{u'}\right)^2,\qquad
N(u)=1+\int_{I^+}\max(0,-Su)\,ds .
$$

All the following tests are on the original iterates or on scalar functions of one variable.

**Box.** Use an inverse branch $Z$ as in Section 5, with $K_{n,0}\subset Z(I\times J)\subset\overline D_n$. No trapping assumption on the entire box is made. The affine horizontal width before scaling is $2w$, measured in the $q$ coordinate.

**Branch derivative.** Put

$$
M=\max\left(1,\sup_{I\times J}|X_s|\right)
=\max\left(1,\sup_{Z(I\times J)}\frac{w}{|q_x|}\right).
$$

Require

$$
\limsup_n R_n^{-1}\log M<\chi/4. \tag{6}
$$

One optional way to verify this uses branches on $I^+\times J$ with uniformly bounded horizontal ranges. Then (7) below shows it suffices that $\sup_{t\in J}N(X(\cdot,t))$ has upper exponential rate below $\chi/4$. For instance a nonpositive horizontal Schwarzian of $q$ along the extended branches gives $N(X(\cdot,t))=1$ by $S X=-(S_x q)(Z)X_s^2$.

**One slice.** Fix $0<\rho<1$. At **one** $t_0\in J$, allowed to depend on the level, require for $s\in I$ that

$$
TZ(s,t_0)=Z(r_0(s),s),\qquad r_0(s)=r(s,t_0)\in[-\rho,\rho].
$$

The equality checks branch membership. Assume on $I$ either $r_0=h$ or $r_0=a+\sigma h^2$, where $a$ is real, $\sigma\in\{-1,1\}$, and $h$ is a $C^2$ diffeomorphism onto its image with $\sup_I|h''/h'|$ uniformly bounded. A sufficient test for the latter bound is a $C^3$ diffeomorphic extension of $h$ to $I^+$ with uniformly bounded $N(h)$, by (7). We need no extension of the physical return or its inverse to use the direct tests. There is no requirement that $h$ vanish. The quadratic test can be made by taking the signed square root about a candidate critical value. For the additional arclength normalization in Section 7 use the specified center slice and the additional bound stated there.

These are sufficient conditions only. They do not stipulate full return regularity, recurrence of a prescribed critical orbit, or convergence of the reference profiles. For a test on the full given disk require $Z(I\times J)=\overline D_n$ (for Jordan disks) and carry the straightening to its boundary. In the subdomain version take the working box inside $D_n$. Its first $R$ open phases are disjoint by inclusion. For a nested family of subdomains require nested working boxes, or diameters tending to zero. In the latter case the common center of Section 7 is eventually interior to every selected box by trapping and invariance, so a nested subsequence can be chosen recursively. Inclusion in nested disks alone does not imply nesting of arbitrary subboxes.

### A one-sided estimate

For a diffeomorphism $u$ as above let $z=|u'|^{-1/2}$ and $V=(Su)_-/2$, with the subscript denoting the nonnegative negative part. Then $z''=-(Su)z/2\le Vz$. Fix $s\in J$ and choose the direction in which $z$ initially decreases, unless $z'(s)=0$, in which case the desired bound is immediate. Follow that ray up to distance $1/2$ or until the derivative first vanishes. While decreasing the directional derivative is at most $-|z'(s)|+z(s)\int V$. If $|z'(s)|>(2+\int V)z(s)$ it cannot reach zero and positivity fails by distance $1/2$. Consequently

$$
|(\log|u'|)'|\le4+\int (Su)_-\le 4N(u)\quad\text{on }J . \tag{7}
$$

On $I$ this gives $|u'|\le C N(u)\operatorname{osc}_{J}u$ by integrating the derivative on a neighboring interval of length $1/(4N(u))$, where the absolute derivative varies by at most a factor $e$. Thus $|u''|\le C N(u)^2\operatorname{osc}_{J}u$. For uniformly bounded $N(u)$, all absolute first derivatives on $J$ are comparable with one another by a fixed factor.

### Propagation across the full box

In the next estimates $S_n\ge1$ may increase from line to line, with $\log S_n=o(R)$. It absorbs constants and fixed products of the bounds in Sections 3 and 3.1. The physical box $B_n=Z(I\times J)$ already satisfies (3a) with $W=3w$, before trapping. For $a=1,2,3$,

$$
\sup_{B_n}|\partial_x^a q|\le w S_n .
$$

Differentiating $q(Z)=v+ws$ in $s$ gives

$$
q_x X_s=w,\qquad q_x X_{ss}=-q_{xx}X_s^2,\qquad
q_x X_{sss}=-q_{xxx}X_s^3-3q_{xx}X_s X_{ss}.
$$

Consequently $|X_{ss}|\le S_n M^3$. The derivative of $B=P\circ Z$ satisfies $|B_s|\le S_n M$ and $|B_{ss}|\le S_n M^3$. Put $Q=q_x(TZ)/w=q_x(B,v+ws)/w$. Wherever $TZ\in B_n$, we have

$$
|Q|\le S_n,\qquad |Q_s|\le S_n M,\qquad |Q_{ss}|\le S_n M^3.
$$

Indeed pure $x$ derivatives carry a factor $w$ by (3a), and mixed derivatives come with at least one factor $w$ from differentiating $v+ws$. The width $w$ is bounded above.

We need a better estimate on $X_{sss}$ only in the interior. Fix $\rho<\alpha<\beta<\gamma<1$. For $|s|\le\gamma$ the point $X(s,t)$ is at horizontal distance at least $(1-\gamma)/S_n$ from the ends of the physical slice, since $|q_x|\le w S_n$. The nonnegative function $u(x)=|q_x(x,v+wt)|/w$ there has no zeros, and $u,|u''|\le S_n$ on the entire slice. Thus $|u'|\le S_n'\sqrt u$ in this interior region, with $S_n'=e^{o(R)}$. To see this, take a Taylor step in the direction of decreasing $u$ of length $(1-\gamma)\sqrt{u}/(2S_n^{3/2})$ and use positivity at its endpoint. At $X(s,t)$ we have $u=1/|X_s|$. Hence

$$
|X_{ss}|\le S_n |X_s|^{5/2},\qquad
|X_{sss}|\le S_n M^4 \quad (|s|\le\gamma).
$$

For the second inequality the term with $q_{xxx}$ costs at most $S_n |X_s|^4$ and the other costs at most $S_n |X_s|^{-1/2}|X_s|^2 |X_{ss}|$.

Differentiating $r_t=-b^R Q X_s$ yields, wherever $TZ\in B_n$,

$$
\begin{aligned}
|r_t|&\le S_n |b|^R M,\\
|r_{st}|&\le S_n |b|^R M^3,\\
|r_{sst}|&\le S_n |b|^R M^4 \quad (|s|\le\gamma).
\end{aligned} \tag{8}
$$

To justify using these estimates on the entire rectangle, hold $s$ fixed and start at $t_0$. There $TZ(s,t_0)=Z(r_0(s),s)$ is interior to $B_n$. As long as $TZ(s,t)$ remains in that box, $TZ(s,t)=Z(r(s,t),s)$ by the inverse relation. The first estimate gives $|r(s,t)|\le\rho+|J| S_n|b|^R M<\alpha$ for large levels, uniformly in $s$. Since $s\in I\subset\operatorname{int}J$, a first exit through the boundary is impossible in either direction. This proves compact trapping and conjugacy. Integration in $t$ now gives

$$
\begin{aligned}
\|r-r_0\|_{C^1(I\times J)}&\le S_n |b|^R M^3,\\
\sup_{t\in J}\|r(\cdot,t)-r_0\|_{C^2([-\gamma,\gamma])}
&\le S_n |b|^R M^4 .
\end{aligned} \tag{9}
$$

Both errors tend to zero exponentially in $R$ by (6). The second estimate is horizontal only and is confined to the interior.

### Forcing and preserving the turn

Apply (1) to $F$ on the image of $K_{n,0}$. In companion form the determinant on any convex combination of derivatives is just the negative of the averaged $r_t$ entry. Thus $\delta=\sqrt{\sup|r_t|}$ is admissible for deep levels. On the convex hull of that invariant set the trace is $r_s$. The entire hull lies in $[-\alpha,\alpha]^2$ by invariance, since a second iterate has both coordinates in that interval. The hull is connected, so the trace range already contains every convex average. From (1) and (9), with $I_c=[-\alpha,\alpha]$,

$$
\max_{I_c}|r_0'|\ge1-o(1),\qquad
\min_{I_c}|r_0'|=o(1). \tag{10}
$$

By integrating the assumed bound on $|h''/h'|$, the ratio of the largest and smallest $|h'|$ on $I$ is bounded by a uniform $D$. This excludes $r_0=h$ for all sufficiently deep levels. In the quadratic case put $d=\min_I |h'|>0$. If $h$ has no zero on $[-\beta,\beta]$, then $\min_{I_c}|h|\ge(\beta-\alpha)d$ by monotonicity, while $\operatorname{osc}_{I_c}h\le 2\alpha Dd$. The ratio of maximum to minimum $|r_0'|=2|h h'|$ on $I_c$ is then at most $D(1+2\alpha D/(\beta-\alpha))$, contradicting (10). Hence a unique zero $c_n$ exists in $[-\beta,\beta]$.

Since $r_0(I)\subset[-\rho,\rho]$, evaluation at $c_n$ gives $|h|\le\sqrt{2\rho}$ on $I$. On the one hand $2d\le\operatorname{osc}_I h\le2\sqrt{2\rho}$. On the other, (10) gives $2\sqrt{2\rho}Dd\ge1-o(1)$. Thus $|h'|$ is bounded above and away from zero and $|h''|$ is uniformly bounded. In a fixed-radius neighborhood of $c_n$ chosen inside $[-\gamma,\gamma]$ the expression $\sigma r_0''=2(h')^2+2h h''$ is bounded below by a positive constant. Outside that neighborhood $|r_0'|\ge 2d^2|s-c_n|$ is bounded away from zero, with opposite signs on the two sides. By (9) every slice of $r$ has one nondegenerate turn and no other critical point. The inverse branch and the polynomial provide smoothness. This establishes the Hénon-like property on a common domain containing the fold.

Take any sequence of the selected deep levels. After passing to a subsequence, $\sigma$ is fixed, $a$ converges, and $h$ converges in $C^1(I)$ to a $C^{1,1}$ diffeomorphism onto its image, by the established bounds. The limiting profile $g=a_\infty+\sigma h_\infty^2$ has a unique quadratic turn, in the precise sense that the quotient of the increment there by squared distance tends to $\sigma h_\infty'(c_\infty)^2\ne0$. Equations (9) give $C^1$ convergence of the full normalized returns to $(g(s),s)$, including the whole turning region. Apply Theorem 2. This proves Theorem 3.

## 7. Centering, coordinates and what remains open

A centered straightening chart and a representative writing the return in companion form play different roles in [Yang, Sections 2.3, 2.4 and 2.7, especially (2.9)](https://arxiv.org/pdf/2411.08317). We give both explicitly. The horizontal leaves of $Z$ are physical horizontal lines. The vertical leaves are the level curves of $q$. Take a common center $p_*\in\bigcap_n K_{n,0}$, which exists since these are nested nonempty compact sets. Its coordinates $(s_*,t_*)$ lie in $I_c^2$ for the trapped boxes. It also belongs to every returned box.

Set

$$
A(s)=\int_{s_*}^s |X_s(u,t_*)|\,du,\qquad
V(t)=\int_{t_*}^t \sqrt{X_t(s_*,u)^2+w^2}\,du.
$$

Then $(A(s),V(t))$ is centered at $p_*$, with unit-speed inverse axes and unchanged foliations. The equivalent representative $(q,y)$ gives exactly $(r,s)$ after subtracting $v$ and dividing by $w$ in both coordinates, with horizontal width two. The two independent arclength changes by themselves need not preserve the companion form.

There is also a version **using the centered horizontal length for the affine normalization**. Suppose $X(\cdot,t_*)$ extends diffeomorphically over $I^+$ with $N(X(\cdot,t_*))$ bounded independently of the selected levels. This can be the reference slice of Section 6. Use the equivalent companion chart $(A(s),A(t))$, which is defined since $J\subset I^+$. Apply the same affine rescaling on both axes so that

$$
U(s)=2\frac{A(s)-A(-1)}{A(1)-A(-1)}-1 .
$$

By (7), $U'$ on $J$ is uniformly bounded above and below by positive constants and $U''$ is uniformly bounded. Along a further subsequence $U$ converges in $C^1(J)$ to a diffeomorphism $U_\infty$. Each $U(J)$ contains a common enlarged interval about $I$, since the derivative has a uniform positive lower bound. On a fixed slightly smaller such interval the inverses converge in $C^1$, by the derivative formula for inverses. The rescaled return there has first component

$$
U\big(r(U^{-1}(s),U^{-1}(t))\big)
$$

and second component $s$. It converges in $C^1$ on the common rectangle to the companion of $U_\infty g U_\infty^{-1}$. The turn remains interior and quadratic. This calculation keeps explicit which equivalent chart carries the second-coordinate identity.

### Comparison and limitations

- [The posing article, Question 8](https://armj.math.stonybrook.edu/html-articles/Files-2015-2024/23-70/index.html) asks about convergence. [De Carvalho, Lyubich and Martens](https://arxiv.org/pdf/math/0508477) obtain convergence to a particular renormalization fixed point in their small-perturbation period-doubling regime.
- [Crovisier, Pujals and Tresser, Theorem B, Section 15 and Question 12](https://arxiv.org/pdf/2005.14278) discuss the eventual dyadic structure in the disk setting and the issue of smooth renormalization. Their disk theorems assume a disk map. Our argument does not need a reduction of the plane problem to those theorems. No deduction of bounded ratios for an arbitrarily thinned list, or of smooth charts from topological periods, is used here. Theorem 2 concerns the period set of a limiting interval map, even for a subsequence that skips arbitrarily many levels.
- [Crovisier, Lyubich, Pujals and Yang](https://arxiv.org/pdf/2401.13559) study unicritical disk dynamics. Their [a priori bounds, Main Theorem](https://arxiv.org/pdf/2411.13624) control distortion under regular bounded-type hypotheses. [Yang's Theorems A and B](https://arxiv.org/pdf/2411.08317) give convergence toward the one-dimensional renormalization attractor under those hypotheses and a finite-depth criterion. The present sufficient test is a separate, level-by-level condition. It makes no assertion of an example outside those classes. The test uses a branch of a scalar projection, a bound on its inverse derivative and one slice of trapping and distortion data. The scale estimates (3) and (3a), the integral bound (5) in existing trapping branches, and the stability argument in Section 4 do not require the test of Section 6.
- To settle the general existence question one would still need, for example, to produce suitable working boxes and verify the scalar estimates along infinitely many levels for every admissible quadratic map. Identifying a common subsequential limit or obtaining convergence along every level would require further information. No numerical parameter is claimed to satisfy an infinite family of tests.
