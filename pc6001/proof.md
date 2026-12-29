# Two sharp local minima and a restricted global theorem for 56 balls

Let $B$ be the closed unit ball. For a set $X$ of 56 centers in Euclidean three-space with distances at least 2, write

$$
K_X=\operatorname{conv} X,\qquad W(X)=\operatorname{vol}(K_X+B).
$$

This is the requested convex hull of the union of the balls, since convex combinations commute with addition of a common convex summand. We compare two known packings using the same objective even when the hull changes combinatorics.

## Results

In the affine Euclidean three-space $\sum_{i=1}^4 x_i=s$, take the box section

$$
P(u;s)=\{x:0\le x_i\le u_i,\ \sum x_i=s\}.
$$

**All lengths in these coordinates are multiplied by $\sqrt2$.** Write $X(u;s)$ for the integer sites of this section in that metric. Equivalently the physical three-dimensional coordinates are

$$
\sqrt2\,(x_1+x_2,\ x_1+x_3,\ x_1+x_4).
$$

On differences of sum zero the map in parentheses is an isometry, by expansion. Nonzero integer differences of sum zero have squared length at least 2 before scaling. Define

$$
A=X((3,3,3,5);7),\qquad C=X((3,3,4,4);6),\qquad
\alpha=\arccos(1/3).
$$

Both sets have 56 points. Their squared diameters are 88 and 80, respectively, so they are not congruent. The common value is

$$
W_*=\frac{292\sqrt2}{3}+92\sqrt3+\frac{22\pi}{3}+24\alpha
\ \in [349.5801665098,349.5801665099].
$$

**Theorem 1 (restricted global minimum).** Suppose $K_X$ has dimension three and admits a finite face-to-face subdivision into regular tetrahedra and regular octahedra, all of edge 2, with every member of $X$ a vertex of the subdivision. Extra vertices are allowed. Then $W(X)\ge W_*$, with equality exactly for $A,C$ up to isometry. Every other such packing satisfies the sharp bound

$$
W(X)\ge W_2=\frac{272\sqrt2}{3}+96\sqrt3+\frac{40\pi}{3}+12\alpha
\ \in [351.1583222377,351.1583222378].
$$

In particular no packing with a vacant subdivision vertex in this class reaches either level. In a face-to-face subdivision, cells meet only in common faces of any dimension or are disjoint. The theorem imposes no common lattice or stacking direction.

**Theorem 2 (unrestricted local growth).** For $P=A$ or $C$ let $d$ be the minimum, over bijections and Euclidean isometries, of the square root of the **sum** of the 56 squared center displacements from $P$ to $X$. For every feasible placement $X$,

$$
0<d\le 1/8 \quad\Longrightarrow\quad W(X)>W_*+d/8 .
$$

The second theorem allows arbitrary off-lattice motions, broken contacts, and splitting or replacement of the original facets. Both theorems are partial results for [Physics Commons PC-6001](https://openrsi.foundation/openrsi-physics/commons/p/PC-006001/). Neither excludes a better remote placement outside the class in Theorem 1. The configurations and their common upper bound are prior work. See [source notes](README.md#sources-and-scope).

## 1. Classification of the subdivisions

Use $T,O$ for the two cell types. Their interior dihedral angles are $\alpha,\pi-\alpha$, as follows by dotting the face normals. In particular $\pi/3<\alpha<\pi/2$. Also $\alpha/\pi$ is irrational. If it were rational, $2\cos\alpha$ would be a rational algebraic integer (the sum of a root of unity and its inverse), whereas it equals $2/3$. Equivalently the recurrence for $2\cos(k\alpha)$ gives a monic integer polynomial for $2\cos\alpha$ if some positive multiple of $\alpha$ is a multiple of $2\pi$.

At an interior edge the angle sum is $2\pi$, so exactly two cells of each type occur. At a boundary edge convexity gives angle sum at most $\pi$, so the only lists are a single $T$, a single $O$, two $T$'s, or one of each. The last list is flat.

**Plane sections.** Call a triangular face shared by cells of the same type a seam triangle. At each of its edges in the interior of the body the cyclic cell order must be $T,T,O,O$ up to rotation and reversal. There are exactly two seam triangles there and they are coplanar, since the sector between them on either side is $\alpha+(\pi-\alpha)=\pi$. At a boundary edge of a seam triangle there can only be two $T$'s.

Consequently a seam triangle extends to a whole plane section. Indeed the plane cuts the interior of the body, and in the relative interior of its convex section any two generic points can be joined by a polygonal path avoiding the finitely many mesh vertices and crossing mesh edges transversely. Starting inside the triangle, continuation across every crossed edge covers the path. Closure gives the entire section. Distinct such planes cannot meet inside the body. An interior line of intersection would have to run along mesh edges by the face-to-face property, and there is only one seam plane at such an edge. Two sections cannot share a boundary segment either, by the boundary edge list.

**Chambers.** Cut along all seam sections. Each closed chamber is convex, being the intersection of the body with closed half-spaces, and its cells are connected by face adjacency (use a generic interior path). Across each shared face in a chamber the cell types alternate.

Here is an explicit model of that alternation. Slice the integer unit cubical grid of $\mathbb R^4$ by a hyperplane of integer coordinate sum, with the metric above. In a unit cube the residual sum after subtracting its lower corner must be 1, 2 or 3 for a three-dimensional cell. Relative to the lower corner, the cell vertices are the zero-one vectors of that sum. The first and third cases are regular tetrahedra and the middle one is a regular octahedron. Neighboring cells across a triangular face have successive residual sums. There are no further cell vertices, since at a vertex of the sliced cube at least three coordinates are fixed and hence all four are integral.

Match one chamber cell by an isometry with a model cell of its type. Each succeeding neighbor is forced because the specified regular solid on the opposite side of a given triangular face has a unique placement as a set. Face connectivity therefore embeds the entire chamber in this one grid. All chamber facets lie in integer coordinate planes. Taking the four coordinate minima as zero, its facet half-spaces give exactly $P(u;s)$ with positive integer widths, and every integer site there is a subdivision vertex. The latter follows also because any unit grid cube containing such a site has it as a corner. Conversely any such full-dimensional section is tiled by the grid slice and is the hull of its sites.

**A chamber touching a seam.** Permute and, if necessary, reverse all coordinates so the seam facet lies at $x_4=0$. No other seam meets the section in the interior of the body. Taking the closure therefore gives the entire section as a single chamber facet. Along every side of this facet the adjacent cell on the chamber side is a single $T$, so the chamber dihedral angle there is $\alpha$. The four increasing coordinate normals within the sum hyperplane have pairwise cosine $-1/3$. Thus each adjacent facet must also be a *lower* coordinate bound. An upper bound would give dihedral angle $\pi-\alpha$. The polygon is bounded by its sides, so it is the entire triangle $x_i\ge0$ for $1\le i\le3$, $\sum_{i=1}^3 x_i=s$. In particular $u_1=u_2=u_3=s=m$, say. The chamber is the tetrahedral frustum

$$
P((m,m,m,h);m),\qquad 1\le h\le m.
$$

Its three side facets each share a base edge with the seam. None can be another seam, since two seam sections cannot share a segment. If there is a top facet, its edges meet the sides at angle $\pi-\alpha$, ruling it out as well. Each chamber therefore touches at most one seam. As the chamber adjacency graph is connected, the entire body consists of one box section or of two such frusta joined at their common base triangle of side $2m$. This argument rules out intersecting, branching and multiple parallel seams within the stated class.

For completeness the two base meshes agree under any isometry identifying the triangles. The frusta lie on opposite sides and the angle at their join is $2\alpha<\pi$. Convexity also follows from the triangular sections shrinking linearly with absolute height. Sites strictly across the base have vertical separation at least $2\sqrt{8/3}>2$. All other pairs belong to a common frustum.

## 2. Exact global comparison in this class

For a convex polytope the nearest-point projection decomposes the unit parallel body, up to null boundaries, into the original body, height-one prisms on its facets, circular wedges at edges, and spherical sectors at vertices. The wedges have sector angle equal to the exterior angle $\theta_e$ between outward normals. The vertex normal cones partition the sphere up to null sets. Thus

$$
W=V+S+\tfrac12\sum_e \ell_e\theta_e+4\pi/3 .
$$

Here $V,S$ refer to the center hull. We use the tuple $(N,v,a,p,q)$ for the number of available sites and the coefficients

$$
V=(2\sqrt2/3)v,\qquad S=\sqrt3\,a,\qquad
\tfrac12\sum_e \ell_e\theta_e=p(\pi-\alpha)+q\alpha .
$$

### Finite cutoffs

Sort the widths of a single chamber increasingly and complement all coordinates if necessary so that $m=u_4\le s\le\sum u_i/2$. Both endpoints of each width are attained, giving the first inequality even after complementation.

If $m\ge15$, choose positive integers $a_i\le u_i$ for $i=1,2,3$ with sum $m$. This is possible since the first three widths sum to at least $m$. To fit a translate of $P((a_1,a_2,a_3,m);m)$ inside the section, add nonnegative offsets of total $s-m$ to the first three coordinates within their unused widths, which sum to $\sum u_i-2m\ge s-m$. This subbody is a parallelepiped with generator lengths $2a_i$ and pairwise angles $\pi/3$. Its volume, area and wedge term are

$$
4\sqrt2\,a_1a_2a_3,\qquad
4\sqrt3\sum_{i<j}a_i a_j,\qquad 2\pi m.
$$

The wedge term follows by summing exterior angles around each of the three edge directions. Writing $a_i=1+b_i$ gives $a_1a_2a_3\ge m-2$ and $\sum_{i<j}a_i a_j\ge 2m-3$. Even the resulting lower bound at 15 exceeds 352. Containment is preserved on adding $B$.

For a seam of side $2m$ with $m\ge9$, the parallel body of the base triangle alone has volume $2\sqrt3\,m^2+3\pi m+4\pi/3>352$. This follows from two face prisms, three half cylinders, and the vertex sectors. It suffices to check $m\le14$ for single chambers and $m\le8$ for the paired ones.

### Counting and evaluating a section

For a list $u$ put

$$
H_j(u,s)=\sum_{I\subseteq\{1,\ldots,|u|\}}(-1)^{|I|}
\left(s-\sum_{i\in I}u_i\right)_+^j .
$$

For a box section the formulas are

$$
\begin{aligned}
N&=\sum_I(-1)^{|I|}\binom{s+3-\sum_{i\in I}(u_i+1)}{3},\\
v&=H_3(u,s),\\
a&=\sum_{i=1}^4\sum_{b\in\{0,u_i\}}H_2(u_{\widehat i},s-b).
\end{aligned}
$$

Use zero for a binomial with top below 3. The count is ordinary inclusion-exclusion on compositions, and the continuous formulas are inclusion-exclusion on simplices after translating coordinates that exceed their bounds. The unrestricted simplex of nonnegative coordinates summing to $r>0$ has edge $2r$ in the physical metric, hence volume $(2\sqrt2/3)r^3$ in dimension three or area $\sqrt3 r^2$ in dimension two. The notation $u_{\widehat i}$ deletes coordinate $i$.

For each pair of fixed coordinates $i<j$, choose lower or upper endpoints and subtract their values from $s$ to get $r$. For the remaining widths $c,d$, the free interval has length

$$
L=(\min(c,r)-\max(0,r-d))_+ .
$$

Its physical length is $2L$. Add $L$ to $p$ for two lower or two upper endpoints, to $q$ otherwise. The normal dot products in Section 1 give these angles. A positive-length interval has just two fixed coordinates in its relative interior, so no edge is counted twice.

For a pair of frusta of parameters $(m,h,k)$ add their tuples and subtract

$$
\left(\binom{m+2}{2},\,0,\,2m^2,\,3m,\,3m\right).
$$

The shared sites and the two base areas disappear once and twice respectively. On each base edge two exterior angles $\pi-\alpha$ are replaced by one $\pi-2\alpha$, a loss of $\pi$ per unit of half-length. Here $p,q$ are formal coefficients and $q$ may be negative.

### Comparison certificate

`verify.py` loops over all increasing (allowing repeats) positive width quadruples up to 14 and every integer $u_4\le s\le\lfloor\sum u_i/2\rfloor$. Independently it checks $1\le h\le k\le m\le8$. Out of 10,593 single and 120 paired parameter choices, 10,331 and 99 respectively have $N\ge56$. The complete list with that capacity and $W\le352$ is

| $u$ | $s$ | $N$ | $v$ | $a$ | $p$ | $q$ |
|---|---:|---:|---:|---:|---:|---:|
| $(3,3,3,5)$ | 7 | 56 | 146 | 92 | 6 | 30 |
| $(3,3,4,4)$ | 6 | 56 | 146 | 92 | 6 | 30 |
| $(2,3,4,7)$ | 7 | 56 | 136 | 96 | 12 | 24 |
| $(2,4,4,6)$ | 6 | 56 | 136 | 96 | 12 | 24 |

The program uses integer square roots and rational alternating series. In detail $\pi/4=\arctan(1/2)+\arctan(1/3)$ by the addition formula, and $\alpha=\pi/2-\arctan(\sqrt2/4)$. Consecutive partial sums of 32 and 33 terms enclose each arctangent, using monotonicity at the two endpoints of the radical interval. The four constants are enclosed on a grid of spacing $10^{-15}$. Integer linear combinations use the sign of every coefficient, including $q-p$. The script fails on any undecided threshold comparison. It also checks all 1,540 pair distances of each winner by integer arithmetic. No rounded coordinates enter the proof.

All four rows have exactly 56 sites. Thus under the hypothesis on $X$ all are occupied, and each row conversely gives a packing by Section 1. This proves Theorem 1, including attainability of the gap.

### Independent check of the enumeration

`test_verify.py` computes the same tuples without the interval-length or inclusion-exclusion formulas. Let $T,O$ now count cells, $F$ count small boundary triangles and $E$ count mesh edges. Finite convolutions count integer sites and strictly interior sites. The triangulated boundary sphere gives $F=2(N_{\rm boundary}-2)$. For unit-cube lower corners with coordinates from 0 through $u_i-1$, residual sums 1 or 3 count $T$, and 2 counts $O$. At a seam subtract the shared vertices and both copies of the base triangles.

To justify the alternative wedge calculation, let $b,c,d$ count boundary mesh edges seeing just one tetrahedron, just one octahedron, or two tetrahedra. At all other edges the counts of the two cell types agree, so $6T-12O=b-c+2d$. Euler's relation for the ball, counting each internal triangle twice in cell incidences, gives $E=N-1+T+3O+F/2$. The $3F/2$ boundary edges have two incident cells except for $b+c$ singletons, while all internal edges have four. Thus $6T+12O=4E-3F-b-c$. It follows that

$$
v=T+4O,\quad a=F,\quad
p=b+d=2N-2-F/2+2T-6O,\quad q-p=12O-6T .
$$

Indeed the double-tetrahedron edge contributes $\pi-2\alpha$. These identities agree with the direct evaluation in every enumerated case.

## 3. Local growth with no cell hypothesis on the competitor

Fix either of the two fully occupied minimizers $P=\{p_i\}$, set $K=K_P$, and label and align the competitor so it has centers $p_i+u_i$ with $\sum_i |u_i|^2=d^2$. A minimizing alignment exists by centering and compactness. At this alignment $u$ is orthogonal to all infinitesimal translations and rotations of $P$, by differentiating the sum of squared errors as $P$ moves rigidly. Assume $0<d\le1/8$.

### 3.1. A lower bound from contact strains

Use the original contacts $e=ij$ and put

$$
r_e=(p_i-p_j)\cdot(u_i-u_j),\qquad D_e=|u_i-u_j|^2 .
$$

Feasibility implies $r_e\ge-D_e/2$. Writing $J=\sum_e |r_e|$ for the sum of absolute strains gives the two estimates

$$
J>2d,\qquad \sum_e D_e\le 3dJ . \tag{1}
$$

Let $y_i=p_i/\sqrt2$ in the integer three-coordinate realization. For each contact the row of $R$ has $y_i-y_j$ in block $i$, its negative in block $j$, and zeros elsewhere. Hence $r=\sqrt2 R u$. Append to $R$ six rows $Z$ consisting of the three translations and the infinitesimal rotations in each coordinate plane evaluated at the $y_i$. We have $Zu=0$ by alignment. Let $L$ denote the graph Laplacian on the original contacts acting on three-vectors, so $(Lu)_i=\sum_{j\sim i}(u_i-u_j)$ and $u^{\mathsf T}Lu=\sum_e D_e$.

The finite certificate consists of a left inverse $[Q\ H]$ of the $228\times168$ matrix $M$ obtained by stacking $R$ above $Z$. For each packing the block $Q$ has 222 columns and satisfies

$$
QR+HZ=I,\quad
\max_e\|Q_e\|_2\le 2/3,\qquad
\max_e\|LQ_e\|_2\le21/5 ,
$$

where $Q_e$ is column $e$ of $Q$. To reproduce the certificate, order the quadruples lexicographically, form $M$, and solve $(M^{\mathsf T}M)Y=M^{\mathsf T}$ by integer fraction-free elimination and back substitution. The routine `check_inverse` separately multiplies the resulting integer numerator matrix by $M$ to check the identity against the common denominator times $I$, and compares squared column norms by cross multiplication. Thus neither the algorithm used to find the inverse nor a numerical rank tolerance is needed to justify the certificate. Outward upper bounds for the two maxima are

| Packing | Columns of $Q$ | Columns of $LQ$ |
|---|---:|---:|
| $A$ | 0.615260 | 4.111397 |
| $C$ | 0.605922 | 4.112896 |

Now $u=Qr/\sqrt2$, so $d\le 2J/(3\sqrt2)<J/2$. Likewise $\|Lu\|_2\le21J/(5\sqrt2)<3J$. Cauchy–Schwarz applied to $u^{\mathsf T}Lu$ proves (1). This step uses the original contact graph even when some of its edges have opened.

### 3.2. A map into the actual parallel body

Extend the displacements to a continuous piecewise affine field $U$ on $K$. On each tetrahedron interpolate affinely. On each octahedron put the average of its six displacements at its center and cone to the eight triangular faces, interpolating affinely on the eight smaller tetrahedra. Restrictions agree on all common triangles.

Write $G$ for the gradient on each piece and $\|\cdot\|_F$ for the Frobenius norm. On an edge-2 regular tetrahedron the sum of outer products of the six edge vectors is $8I$, hence $\|G\|_F^2=\sum_{e\subset T}D_e/8\le d^2/2$. On an octahedral piece the three rays to a face from the center are orthogonal of length $\sqrt2$. Thus $\|G\|_F^2$ is half the sum on those three vertices of the squared displacement differences from the six-vertex average, again at most $d^2/2$. Here the tetrahedral bound uses the sum of squared differences of four vectors, equal to four times the sum of their squared deviations from the mean. A segment in the convex body crosses finitely many pieces, so $U$ is $d$-Lipschitz.

Let $\Pi$ be nearest-point projection onto $K$ and define

$$
\Phi(x)=x+U(\Pi x),\qquad x\in K+B.
$$

The usual projection inequality $(x-\Pi x)\cdot(z-\Pi x)\le0$ for $z\in K$, applied in both directions, shows that $\Pi$ is 1-Lipschitz. Consequently $\Phi$ separates points by at least $1-d$ times their distance. Since $\Pi x+U(\Pi x)$ is a convex combination of perturbed sites and $|x-\Pi x|\le1$, the image lies in $K_X+B$. This containment needs no correspondence between old and new hull facets.

On the interiors of the projection regions in Section 2, refined according to the interpolation, the map is affine. Indeed, projection there is orthogonal projection onto the affine span of the corresponding face, or the identity within the body. Its determinant is positive because the added linear map has norm below one. The regions have null boundaries, and injectivity lets us add their image volumes. For a projection region over a face of dimension $j$, use orthogonal tangent and normal coordinates. The Jacobian determinant reduces to $\det(I_j+H)$, where $H$ is the tangential component of the derivative of the displacement along that face. This reduction holds because the normal columns of the full derivative of $\Phi$ are unchanged. For $j=3$ take $H=G$, and for $j=0$ the determinant is 1.

### 3.3. Integrated first-order terms and remainders

For a three-dimensional matrix $G$ with $\|G\|_F\le d$,

$$
|\det(I+G)-1-\operatorname{tr}G|\le(41/40)\|G\|_F^2.
$$

Indeed the three principal second minors sum in absolute value to at most $\|G\|_F^2$ by $2|ab|\le a^2+b^2$, and by the arithmetic-geometric mean inequality for the three squared singular values, $|\det G|\le\|G\|_F^3/(3\sqrt3)\le\|G\|_F^2/40$. For a two-dimensional matrix $H$ the corresponding bound is $\|H\|_F^2/2$.

We give the coefficient of each incident $r_e$ in the integrated linear term and an upper bound for the error per incident $D_e$.

| Region | Linear coefficient | Absolute error coefficient |
|---|---:|---:|
| One tetrahedron | $\sqrt2/12$ | $(41/40)\sqrt2/12$ |
| One octahedron | $\sqrt2/6$ | $(41/40)\sqrt2/6$ |
| One boundary triangle prism | $\sqrt3/6$ | $\sqrt3/12$ |
| One mesh edge wedge | $\theta_e/4$ | 0 |

For a tetrahedron the outer-product identity gives $\sum r_e=8\operatorname{tr}G$ and volume $2\sqrt2/3$. For an octahedron let $V_O=8\sqrt2/3$. The average trace over its eight equal pieces is $\sum_{e\subset O}r_e/16$. To see this, take its six centered vertex vectors $z_i=\pm\sqrt2\,e_j$ in an orthonormal frame. On a piece the trace is $\frac12\sum_{i\text{ on face}} z_i\cdot(u_i-\bar u)$, and every vertex is counted four times. The average is therefore $\frac14\sum_i z_i\cdot u_i$. Also $\sum_{e\subset O}r_e=4\sum_i z_i\cdot u_i$, because each vertex has four neighbors whose vectors sum to zero. The integral of $\|G\|_F^2$ over the octahedron is

$$
\frac{V_O}{4}\sum_i |u_i-\bar u|^2
\le \frac{V_O}{16}\sum_{e\subset O}D_e .
$$

For the inequality, all 15 pairs contribute six times the centered sum of squares, and the three opposite pairs contribute at most twice that sum. This proves the octahedral row without treating diagonals as contacts.

For an equilateral edge-2 triangle, the three edge outer products sum to six times the tangent identity. Its prism has volume $\sqrt3$. Hence the trace is $\sum r_e/6$, and the squared Frobenius norm after tangent projection is at most $\sum D_e/6$. Finally a length-2 wedge has volume $\theta_e$ and longitudinal derivative $r_e/4$. Subdividing long hull edges at the sites gives precisely these wedges. No vertex sector contributes a change.

Every original contact is a mesh edge because a difference $e_i-e_j$ gives an elementary grid segment in the box slice (fix the two unchanged coordinates at grid planes). Equivalently the segment lies in a unit cube meeting the slice in a full cell, and its endpoints are neighboring vertices of that cell. To see that such a cube is available, choose intervals inside the box for the two fixed coordinates, using either incident interval when both exist. The two changing coordinates contribute residual sum 1 and the others contribute 0, 1 or 2 in total.

By Section 1 the possible edge incidences in the two unseamed packings are covered by the following rows. A boundary edge, including a flat one, is incident to two boundary triangles.

| $T$ | $O$ | Boundary triangles | $\theta_e$ |
|---:|---:|---:|---:|
| 2 | 2 | 0 | 0 |
| 1 | 1 | 2 | 0 |
| 1 | 0 | 2 | $\pi-\alpha$ |
| 0 | 1 | 2 | $\alpha$ |

Summing the preceding bounds at each edge gives a linear weight $7/10\le w_e\le6/5$ and an absolute error coefficient at most $3/4$ when $d\le1/8$. These small scalar comparisons are also checked by `verify.py`. Since $r_e\ge-D_e/2$,

$$
w_e r_e\ge \tfrac7{10}|r_e|-\tfrac{19}{20}D_e .
$$

Combining image containment, the Jacobian estimates and (1) yields

$$
\begin{aligned}
W(X)-W_* &\ge \tfrac7{10}\sum_e |r_e|-\tfrac{17}{10}\sum_e D_e\\
&\ge \left(\frac7{10}-\frac{51}{10}d\right)J
\ge J/16 > d/8 .
\end{aligned}
$$

This proves Theorem 2. In particular the local conclusion uses neither an assumed continuation of a contact graph nor differentiability of the convex hull as a function of its sites.
