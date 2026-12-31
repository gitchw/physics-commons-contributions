# A common region of agreement for all optimal stellar maps

## Statement

Use the geometry of [PC-91594](https://openrsi.foundation/openrsi-physics/commons/p/PC-091594/). Thus $s=\sqrt{2/3}$, $c=1/\sqrt3$, $r=\sqrt{1-z^2}$ and $n=(r\cos\lambda,r\sin\lambda,z)$. At phase $t$ put

$$
d=(s\cos t,s\sin t,c),\qquad e=(-\sin t,\cos t,0),\qquad
f=(c\cos t,c\sin t,-s).
$$

Let $Lh$ integrate $h(n)(n\cdot d)_+(1,n\cdot e,n\cdot f)$ against $d\Omega/\pi=dz\,d\lambda/\pi$. After subtracting the uniform disk, the requirement is

$$
|g|\le1,\qquad Lg=(0,-A\sin t,Ac\cos t)\quad\text{for every }t.
$$

Write $A_*$ for the maximum and $B$ for the belt $|z|<s$. On $B$ the visible arc starts at phase $u=\lambda-\alpha$ and ends at $u+\delta$, where

$$
\alpha=\arccos\!\left(-\frac{cz}{sr}\right),\qquad \delta=2\alpha\in(0,2\pi).
$$

**Theorem.** There is a measurable $S\subset B$ such that off $S$ in the belt all maximizers equal the same binary map almost everywhere. There is a measurable $T\subset\mathbb R$ whose translates by $k\pi$, $k\in\mathbb Z$, partition the line. Up to null sets,

$$
 (z,\lambda)\in S\quad\Longrightarrow\quad
 u,\ u+\delta\ \text{belong to the same translate of }T.
 \tag{1}
$$

In particular,

$$
 \frac{|S|}{|B|}<\frac14,\qquad
 \frac{|S_z|}{2\pi}\le\frac{|T\cap(T-\delta)|}{\pi}\quad\text{for a.e. }z.
 \tag{2}
$$

Here $|S|$ is spherical area, $S_z$ is the longitude section, and the bars on one-dimensional sets give length. The exceptional longitude fraction has essential limit zero as $z\to0$ from either side and as $z\uparrow s$. Also $S$ and its antipodal image are disjoint up to null sets.

These are simultaneous statements in the space of maps modulo almost-everywhere equality. One exceptional region works for the entire optimal face, including nonsymmetric maps. The theorem leaves open whether $|S|=0$.

The [proposal by Zhang and Cui](https://github.com/DelicateNorman/constant-flux-false-orbit/blob/6eb88a9b6b1d4d89f0e4d6385232bdaa543c460a/proof.md) already proves agreement on $z>s$, the equivalence of uniqueness and universal saturation, and existence of a binary maximizer. Its grid cancels both linear and quadratic moments. We prescribe a nonzero linear moment while cancelling the quadratic ones. Transporting this moment round a closed chain would allow an increase in $A$.

## 1. One map records all possible slack

The optimal face is nonempty by weak-star compactness. In fact each observation at fixed phase is weak-star continuous and the first sky component at $\pi/2$ determines the amplitude. The zero map is feasible. Fix the invisible cap to zero. Choose a countable family of maximizers dense in the face in the $L^1$ metric, possible by separability. Average each member with its image under $g(z,\lambda)\mapsto-g(z,\lambda+\pi)$, which preserves the target by linearity and a phase shift. Average the resulting maps with positive weights summing to one, obtaining $G$. The convergent average remains optimal, with $G(z,\lambda+\pi)=-G(z,\lambda)$.

Take $S=\{(z,\lambda)\in B:|G|<1\}$. On $B\setminus S$, equality at an endpoint of $[-1,1]$ forces every original member of the countable family to equal $G$ almost everywhere. This passes to all maximizers by $L^1$ density. The half-period symmetry of $S$ will be important.

### A useful improvement test

We use the strict inequality $A_*<1/4$ proved in the proposal. A verification is included in Section 6. The dipole $p(n)=n_x$ gives

$$
 Lp=\left(\frac{2s}{3}\cos t,-\frac14\sin t,\frac c4\cos t\right).
$$

Indeed the hemisphere integral of $(n\cdot d)n/\pi$ is $2d/3$, and the tangent eigenvalue of the second moment with the same weight is $1/4$, by integrating in polar coordinates around $d$.

Consequently there cannot be a bounded $h$ supported where $|G|\le1-\eta$ for some $\eta>0$ with

$$
 Lh=(b\cos t,0,0),\qquad b\ne0. \tag{3}
$$

Otherwise $(1-\epsilon)G+\epsilon p-\epsilon(2s/(3b))h$ obeys the box constraint for sufficiently small $\epsilon>0$. On the support there is room of at least $(1-\epsilon)\eta$ before the last term, and elsewhere the first two terms are a convex average. Flux is restored and the amplitude strictly increases.

## 2. Interpolation on a phase grid

For an ordered pair of real endpoints $a<b<a+2\pi$, write $x=\tan(a/2)$ and $y=\tan(b/2)$ away from the poles of these charts. The associated unit normal is

$$
 n=\sigma\,N(x,y)/\sqrt{D(x,y)},\qquad
 N=(1-xy,\ x+y,\ -\sqrt2(1+xy)),
$$

$$
 D=|N|^2=(1+x^2)(1+y^2)+2(1+xy)^2,\qquad
 \sigma=\operatorname{sign}(\cos(a/2)\cos(b/2)).
$$

These follow from $\lambda=(a+b)/2$ and $z/r=-\sqrt2\cos((b-a)/2)$. Each component of $N$ is affine in either variable separately.

Take two lists of 12 phase samples with half-angle coordinates $x_i,y_j$. For almost every choice of the 24 samples the following assertion holds. Given an arbitrary real array $P_{ij}$ there are real weights $b_{ij}$ with these properties on the array of normals $n_{ij}$:

* The row and column sums of $b_{ij}n_{ij}$ equal the corresponding sums of $P_{ij}N(x_i,y_j)$.
* All row and column sums of $b_{ij}n_{ij}n_{ij}^{\mathsf T}$ are zero.

To see this, use the Euclidean inner product of arrays, and let $V_k$ consist of arrays of the form

$$
 R_{ij}=\sum_{\ell=0}^{k-1} A_{i\ell} y_j^\ell+
         \sum_{\ell=0}^{k-1} x_i^\ell B_{j\ell}.
$$

Write $D_{ij}=D(x_i,y_j)$ and $M_{ij}=\sigma_{ij}\sqrt{D_{ij}}$. It suffices to choose $w$ with

$$
 w\perp V_3,\qquad M\odot w-P\perp V_2,\qquad b_{ij}=D_{ij}w_{ij},
 \tag{4}
$$

where $\odot$ acts entrywise. Indeed these conditions test all the required degree-two and degree-one polynomials on every row and column. Arbitrary right sides in (4) are possible if $V_3$ and $M\odot V_2$ form a direct sum.

**Disjoint sets of determining entries.** For distinct nodes let $X,Y$ be the two Vandermonde matrices with $k$ columns, so $R=AY^{\mathsf T}+XB^{\mathsf T}$. The two summand spaces intersect in the $k^2$-dimensional space $XCY^{\mathsf T}$, as is seen using left inverses. Thus $\dim V_k=24k-k^2$. Split each list into four groups of three, indexed modulo four. For $V_3$ take the blocks $(i,j)$ with group difference $j-i=0,1$ modulo four. For $V_2$ take the remaining blocks. Each pattern is a connected bipartite graph on the row and column groups. If $R$ vanishes on a chosen block then, denoting group restrictions by subscripts,

$$
 A_i=X_i C,\qquad B_j=-Y_j C^{\mathsf T}
$$

for a unique matrix $C$, since both restricted Vandermonde matrices have full column rank. For example, multiply $A_iY_j^{\mathsf T}=-X_i B_j^{\mathsf T}$ by a right inverse of $Y_j^{\mathsf T}$. Connectivity makes $C$ common to all groups, hence $R=0$ everywhere. From the two disjoint patterns we can therefore select 63 and 44 entries respectively giving nonsingular evaluation matrices for bases of the two spaces.

**Why the square roots do not cancel.** First work over the field of real rational functions in all 24 independent node variables. The polynomials $D_{ij}$ have independent square classes. As a quadratic in $x$, $D=(1+3y^2)x^2+4yx+3+y^2$ has coprime coefficients and discriminant $-12(1+y^2)^2$, so it is square-free and has no factor in $y$ alone. Symmetry excludes $x$-only factors as well. Hence distinct cells have no common factor, and any nonempty product has some irreducible factor with odd multiplicity.

For clarity, products of distinct square roots are then linearly independent over this field. Induct on the roots adjoined. If the next radicand already had a square root in the previous extension, each independent sign flip would send it to itself or its negative. In the previous product basis the simultaneous eigenspaces are one-dimensional, so squaring would contradict independence of the square classes. Thus each new quadratic extension doubles the basis and permits all sign flips.

Evaluate bases of $V_3$ and $M\odot V_2$ on the union of the 107 selected entries. In the determinant expansion by the last 44 columns, the product of square roots for the 44 selected $V_2$ entries has coefficient equal up to sign to the product of the two nonzero minors. Every other subset gives a different radical product. The determinant is nonzero over the extension. Multiplying all its sign conjugates gives a nonzero rational function, so the real determinant can vanish only on an algebraic null set, for any assigned signs. Half-angle coordinate changes preserve null sets locally off chart poles. This proves the assertion. A measurable choice in (4) follows by solving the full-row-rank linear system in bases, for instance by its minimum Euclidean norm solution. Only bounded pieces of the resulting weights will be used.

## 3. No path can connect a phase to a nontrivial half-period translate

On the real line join $a$ to $b$, with $0<b-a<2\pi$, if $(a,b)$ is a two-dimensional Lebesgue density point of the lift of some set

$$
 S_j=\{(z,\lambda)\in B: |G|\le 1-1/j\},\quad j\ge1,
$$

to entry and exit coordinates. Use the edges in either direction. The edge relation is Borel (averages over shrinking squares with radii $1/n$ are continuous in the center, and consecutive radii have ratio tending to one), is invariant under simultaneous translation by $\pi$, and recovers $S$ up to area zero in the oriented strip. Indeed the coordinate change is a smooth local diffeomorphism there and $S=\bigcup_j S_j$.

Suppose there is a finite path from $t_0$ to $t_0+k\pi$ for some nonzero integer $k$. If necessary append a translated copy so the endpoint is $t_0+2\pi q$ with $q$ a nonzero integer. Write the path as $t_0,\ldots,t_m$ with this endpoint. It has at least two steps. A single $j$ works for its finitely many edges, by nesting.

### Sampling the edges simultaneously

For each occurrence $\ell=0,\ldots,m-1$ sample a list of 12 independent phases in a small interval of radius $\rho$ around $t_\ell$, uniformly and independently across lists. The final list is the first list shifted by $2\pi q$. Repeated interior vertices use fresh lists. For small enough $\rho$ each step keeps its direction and length strictly between zero and $2\pi$ in absolute value for all sample pairs. For every step use the increasing order of the two phases to specify the physical arc. Each of the $144m$ pairs has probability tending to one of lying in the lift of $S_j$, by the density assumption and independence of adjacent lists. A union bound gives a simultaneous event of positive probability. No independence between different edges is needed. Section 2 applies almost surely on every edge, including the last one.

For a list with coordinates $x_i$, choose weights $p_i,l_i$ satisfying

$$
 \sum_i(p_i,x_i p_i)=(1,0),\qquad
 \sum_i(l_i,x_i l_i)=(0,1).
$$

Using only the first two distinct nodes suffices. Use the same rule on all lists. The final list is shifted from the first by a whole number of periods, so both have identical half-angle coordinates and weights. For adjacent lists $x_i,y_j$ take

$$
 P_{ij}=(p_i p'_j-l_i l'_j)/2,
$$

where primes denote weights at the other list. Then

$$
 \sum_j P_{ij}N(x_i,y_j)=
 U_i=\tfrac12(p_i+x_i l_i,\ x_i p_i-l_i,\ -\sqrt2(p_i-x_i l_i)),
 \qquad \sum_i U_i=(1,0,0)=e_x.
$$

The column formula is the same with the other list. The vector at each node is therefore independent of the neighboring list. Use Section 2 to realize these marginals with vanishing quadratic marginals. Multiply the realized weights by $+1$ on forward steps and $-1$ on backward steps. The formulas for $N$ and $P$ are symmetric under exchanging the endpoint lists.

### Cancellation and winding

For a fixed sample tuple place the signed weights on the corresponding normals, provisionally as atoms. At phase $t$ form the vector and matrix sums of the signed weights times $n$ and $nn^{\mathsf T}$ over arcs containing $t$ modulo $2\pi$. Away from the finitely many endpoints these are step functions. At a node of a list the outgoing step contributes a jump $+U_i$ and the incoming step $-U_i$, including for backward steps because both orientation and sign reverse. All matrix jumps vanish separately. The two sums are constant off the endpoints.

Choose a phase cut different modulo $2\pi$ from all path vertices, and shrink $\rho$ so that each list neighborhood avoids all copies of the cut. On each step all its arcs cross the cut or none do. In the first case the vector there is the step sign times $e_x$, and in either case the matrix contribution there is zero. The signed number of crossings is $q$, by telescoping the change of the integer period index between successive vertices. Thus the constant sums are $q e_x$ and zero. Contracting with $d$, with $(d,e)$ and with $(d,f)$, then dividing by $\pi$ gives the responses in (3) with $b=qs/\pi$. Endpoint conventions have no effect on those contractions since $n\cdot d=0$ at an endpoint.

### Replacing the atoms by a bounded brightness perturbation

All weights are measurable and finite almost surely on the simultaneous event. Restrict to a positive-probability subset on which they are uniformly bounded, possible by a countable union over integer bounds. Average the signed atomic measures under the conditional probability on this subset. Each selected pair of phases has a bounded joint density before conditioning and therefore also afterwards, with bound increased by at most the reciprocal of the event probability. The bounded weights preserve absolute continuity with bounded density. There are finitely many pairs, their neighborhoods stay a positive distance from arc lengths zero and $2\pi$, and the coordinate Jacobian there is bounded above and below by positive constants. The average is consequently $h\,d\Omega$ for a bounded $h$ supported in $S_j$ up to null sets. Its responses agree at every phase with the atomic responses. This contradicts (3), proving the path exclusion.

## 4. A measurable partition and two latitude limits

Here are the measurability details for passing from paths to (1). Write $N_x$ for the neighbors of $x$ in the lifted graph. Its section has finite length since all edges have length below $2\pi$. Let $D_+=\{x:|N_x|>0\}$. All edges except a two-dimensional null set have both endpoints in $D_+$, by Fubini applied in bounded windows.

For vertices in $D_+$ consider connectivity in the full graph, allowing paths through any vertices. Distinct components meeting $D_+$ have disjoint neighbor sets of positive length from any chosen representatives, so there are at most countably many. Their intersections with $D_+$ are measurable. Indeed $x\mapsto{\mathbf{1}}_{N_x}$ is measurable into the separable space $L^1(\mathbb R)$, as seen by integrating the distance to each member of a countable dense set. Around each vertex image take the open ball of radius $|N_x|/2$. A vertex image in that ball comes from a vertex sharing a neighbor with $x$. For a given component the union of these balls therefore pulls back on $D_+$ to precisely that component's intersection with $D_+$.

Translation by $\pi$ permutes these countably many pieces freely by Section 3. Select one piece per orbit and let $T$ be their union together with $[0,\pi)\setminus D_+$. Then $T+k\pi$ partition the line, and almost every edge has both endpoints in one piece of this partition. This proves (1), and integration over a half-period gives $|T|=\pi$.

At a fixed length $\delta$, the allowed entry phases on the line form the disjoint union of the translates by $k\pi$ of $T\cap(T-\delta)$. Its length per full period is twice that intersection length. This proves the section bound in (2) by Fubini. Translation is continuous in $L^1(\mathbb R)$, so the intersection length is continuous in $\delta$ and vanishes at $\pi$ and $2\pi$ by disjointness. These are the lengths for $z=0$ and the limit $z\uparrow s$. The antipode has arc from $u+\delta$ to $u+2\pi$, which cannot satisfy (1) together with the original arc.

One can also compare four latitudes explicitly. Write $m(h)=|S_{z(h)}|/(2\pi)$ in terms of arc length. Then for a.e. $0<h<\pi$,

$$
 m(h)+m(\pi-h)+m(\pi+h)+m(2\pi-h)\le 1.
$$

Indeed for $C(h)=|T\cap(T-h)|$, tiling gives $\sum_{k\in\mathbb Z} C(h+k\pi)=|T|$ by integration over $T$. Use the four terms $k=-2,-1,0,1$, evenness of $C$ and (2).

## 5. Spherical area

The inverse latitude change and its positive derivative are

$$
 z=-\frac{s\cos(\delta/2)}{\sqrt{1-s^2\sin^2(\delta/2)}},
 \qquad J(\delta)=\frac{dz}{d\delta}
 =\frac{\sqrt{1-\cos\delta}}{2(2+\cos\delta)^{3/2}}.
$$

Extend $J$ by this even periodic formula. The section bound, followed by symmetry and nonnegativity, gives

$$
 |S|\le 2\int_0^{2\pi}J(h)|T\cap(T-h)|\,dh
 \le \int_T\int_T J(y-x)\,dy\,dx .
$$

The second step just adds pairs with separation exceeding $2\pi$. Projecting $T$ modulo $2\pi$ gives a set $E$ of length $\pi$ with no multiplicity, since even the translates by $\pi$ are disjoint. The same double integral over $E$ thus results. On the circle $H=2{\mathbf{1}}_E-1$ satisfies $H(x+\pi)=-H(x)$. Since $\int_0^{2\pi}J=2s$, expansion gives

$$
 |S|\le \pi s+\tfrac14\int_0^{2\pi}\int_0^{2\pi}
 H(x)H(y)J(y-x)\,dy\,dx . \tag{5}
$$

We show that every odd Fourier coefficient of $J$ is strictly negative. Put $f(x)=(1+x)^{1/2}(1-x/2)^{-3/2}=\sum a_n x^n$ for $|x|<1$. Then $J(h)=2^{-5/2} f(-\cos h)$. From $(2+x-x^2)f'=(5/2+x)f$,

$$
 a_0=1,\quad a_1=5/4,\qquad
 2(n+1)a_{n+1}=(5/2-n)a_n+n a_{n-1}.
$$

Through index 11 the coefficients are positive. For easy checking the numerators in reduced form at indices 0 through 12 are

$$
 1,5,23,61,491,1267,4435,12941,131891,574999,404233,7812395,-32412737.
$$

The recurrence now maintains positive odd and negative even coefficients from indices 11 and 12 onward. The odd subseries has summable coefficients by monotone convergence as $x\uparrow1$ in $(f(x)-f(-x))/2$. Hence the part of $J(h)$ changing sign under $h\mapsto h+\pi$ is a uniformly convergent negative sum of positive multiples of $\cos^{2j+1}h$. The binomial expansion in exponentials gives nonnegative Fourier coefficients for each power, and a positive coefficient for every odd frequency in some power. This proves the sign claim. Since $H$ is nonzero and has only odd frequencies, Parseval's identity makes the double integral in (5) strictly negative. Finally $|B|=4\pi s$, proving (2).

## 6. Check of the input amplitude inequality

This is the variance argument of [Zhang and Cui](https://github.com/DelicateNorman/constant-flux-false-orbit/blob/6eb88a9b6b1d4d89f0e4d6385232bdaa543c460a/proof.md), included to specify the only strict numerical comparison used in the path argument. Put $\theta=\lambda-t$, $\mu=sr\cos\theta+cz$, and set

$$
 h(z)=\tfrac14\int_0^{2\pi}g(z,\lambda)\cos\lambda\,d\lambda,\qquad
 d\rho=\frac4{\pi^2}r\sin^2\theta\,{\mathbf{1}}_{\mu>0}\,dz\,d\theta.
$$

Here $|h|\le1$, and $\rho$ is a probability by antipodal symmetry. Projecting flux onto $\cos t$ and $X$ onto $-\sin t$ gives $\mathbb E_\rho h=0$ and $\mathbb E_\rho(\mu h)=A$. Indeed the flux integral uses $\int\mu_+\cos\theta\,d\theta=sr\int_{\mu>0}\sin^2\theta\,d\theta$ by parts. The second moment of $\mu$ equals its full-sphere weighted average by evenness. The $r$-weighted average of $z^2$ and the $\sin^2\theta$-weighted average of $\cos^2\theta$ are both $1/4$, giving $\mathbb E_\rho\mu^2=5/24$.

For the mean put $I_j=\pi^{-1}\int_{\mu>0}\sin^2\theta\cos^j\theta\,d\theta$. In the belt direct integration and differentiation give

$$
 I_1=\frac{2(s^2-z^2)^{3/2}}{3\pi s^3r^3},
 \qquad I_0'=\frac{2c\sqrt{s^2-z^2}}{\pi s^2r^4}.
$$

Both displayed quantities vanish outside the belt. Using $zr=-(r^3)'/3$ and substituting $z=su$ gives

$$
 \frac{\pi}{4}\mathbb E_\rho\mu
 =\int_{-1}^1(sr^2 I_1+czr I_0)\,dz
 =\frac{2}{3\pi}\int_{-1}^1
 \frac{s^2(1-u^2)^{3/2}+c^2(1-u^2)^{1/2}}{\sqrt{1-s^2u^2}}\,du.
$$

Replace the reciprocal square root by its lower bound $1+s^2u^2/2+3s^4u^4/8$. The masses of the two powers of $1-u^2$ are $3\pi/8,\pi/2$, with normalized second and fourth moments $(1/6,1/16)$ and $(1/4,1/8)$ by $u=\sin v$. The resulting lower bound is $(1+1/18+1/96)/6+(1+1/12+1/48)/9=173/576$. It follows by Cauchy–Schwarz and $\pi<22/7$ that

$$
 A^2\le\operatorname{Var}_\rho\mu
 <\frac5{24}-\left(\frac{4\cdot173\cdot7}{576\cdot22}\right)^2
 <\frac1{16}.
$$

## Scope

The area and section bounds constrain the entire optimal face. A small patch of arcs lying within $(0,\pi)$, together with its half-period shift, is compatible with (1) for $T=[0,\pi)$. This illustrates the logical limitation of path exclusion alone. No claim is made that such slack is attainable by an optimal map.
