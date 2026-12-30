# A quantitative Payne comparison on rectangles and three families of triangles

## 1. Statement and scope

Let $\lambda_j$ and $\Lambda_j$ denote the min–max values of
$\|\nabla v\|_2^2/\|v\|_2^2$ on $H^1_0$ and
$\|\Delta u\|_2^2/\|\nabla u\|_2^2$ on $H^2_0$, respectively. Both spaces are closures of compactly supported smooth functions in their indicated Sobolev norms. Indices start at one and count multiplicities. Complexification preserves the eigenvalues with their multiplicities, by the real spectral theorem. The embeddings needed here are compact by zero extension into a box and Rellich compactness.

**Theorem.** On any open rectangle, right isosceles triangle, equilateral triangle or triangle with angles $30^\circ,60^\circ,90^\circ$, one has

$$
\lambda_{k+1}<\Lambda_k\qquad(k\ge1).
$$

In the normalizations below, set $t=\lambda_{k+1}$ and

$$
H_s=\sum_{a=0}^s\frac1{2a+1},\qquad C_s=\frac{2(s+1)}{H_s}.
$$

Then

$$
\boxed{\quad\Lambda_k\ \ge\ t+D,\qquad D=\frac{r C_n}{5000}.\quad} \tag{1}
$$

* For $R=(0,\pi/\sqrt r)\times(0,\pi)$, $0<r\le1$, use the labels $(i,j)$ of positive integers with $d=ri^2+j^2$. For a diagonal half of the square use $r=1$ and exclude $i=j$, counting the pair $(i,j),(j,i)$ once. Here $n$ is the largest $j$ with $d<t$, allowing both orientations in the square.
* For an equilateral triangle of side $4\pi/3$, or its half cut along a median, take $r=1$. Use $d=i^2+ij+j^2$ with positive integers $i,j$, retaining only $i>j$ on the half. Here $n$ is the largest $i+j$ with $d<t$.

These are Dirichlet labels. The buckling eigenfunctions need no separation of variables. Under dilation by $b$, divide both sides of (1) by $b^2$. For each fixed shape, $n$ is comparable to $\sqrt t$ at large $t$ by the next-row bounds below. Since $H_n=O(\log(n+2))$, the guaranteed additive gap grows at least as a positive shape-dependent constant times $\sqrt t/\log(t+2)$.

Section 6 gives consequences for rough open sets, including disconnected sets. The general even-index problem for arbitrary bounded planar open sets remains open here.

## 2. How the count is reduced

For the Fourier expansions below, up to a common positive normalization the shifted buckling form equals

$$
Q_b[u]=\|\Delta u\|_2^2-b\|\nabla u\|_2^2
      =\sum_\ell d_\ell(d_\ell-b)|c_\ell|^2. \tag{2}
$$

We use one coefficient per independent label, or explicitly sum both orientations with identical weights. Let $N$ be the number of independent labels with $d<t$. The first Dirichlet level is simple in each list, so $1\le N\le k$ even when $t$ is multiple. Select one of them as the distinguished label, of energy $d_*$, and impose zero coefficients at the other $N-1$ labels. Every $k$-dimensional trial space meets this subspace nontrivially. Thus it suffices to show $Q_{t+D}\ge0$ there.

The elementary estimate used throughout is that
$\sum_\ell b_\ell c_\ell=-s c_*$ with positive weights $w_\ell$ gives

$$
\sum_\ell w_\ell|c_\ell|^2\ \ge\
\frac{s^2|c_*|^2}{\sum_\ell |b_\ell|^2/w_\ell}.
\tag{3}
$$

We call the sum on the left a tail when it runs over higher frequencies on a single line. The boundary derivative identities will give progressions with step two. We use

$$
\sum_{h\ge1}\frac1{(s+2h)^2-(s+1)^2}
=\frac{H_s}{2(s+1)}=\frac1{C_s}, \tag{4}
$$

by partial fractions and cancellation. The sequence $C_s$ increases since $H_s>(s+1)/(2s+3)$. If $s\ge n/2$, then $C_s\ge C_n/2$ by monotonicity or directly by $H_s\le H_n$ for $s\le n$.

Here is the weight accounting used in both geometries. Put $\beta=249/250$. For the distinguished coefficient we prove, using tails with $d>t+D$, that their weights at $t$ give at least $P|c_*|^2$, with

$$
d_*(t-d_*)\le\beta P,\qquad Dd_*\le P/1000. \tag{5}
$$

On those tails the weights at $t+D$ retain at least $4997/5000$ of the weights at $t$. We spend $999/1000$ of the shifted positive weights on this estimate. This suffices since

$$
(999/1000)(4997/5000)>\beta+1/1000.
$$

For each label of energy $t\le d<t+D$ we will obtain from its own higher tail, at $t+D$, at least

$$
(r C_n/4)d\,|c|^2. \tag{6}
$$

The tails for (6) are mutually disjoint. They may intersect those for (5). The reserved $1/1000$ of the positive weights therefore covers the loss $d(t+D-d)|c|^2\le Dd|c|^2$. This proves the desired sign in (2). In particular the argument handles a whole cluster around $t$ without a spectral spacing assumption.

## 3. Rectangular Fourier series

Use the normalized products of $\sin(i\sqrt r\,x)$ and $\sin(jy)$. Parseval and integration by parts give (2). For the half-square, extend oddly across the diagonal. On $C_c^\infty$ this doubles the squared norms, so by closure it gives an $H^2_0$ function on the square with $c_{ij}=-c_{ji}$. The antisymmetric sine combinations restrict to Dirichlet eigenfunctions and are complete by odd extension in $L^2$. In this section we sum over the full square, including both copies of the distinguished pair in that case.

The two horizontal edges give, at each fixed $i$,

$$
\sum_{j\equiv e\pmod 2} j c_{ij}=0\qquad(e=0,1).
\tag{7}
$$

The corresponding identities hold with $i,j$ exchanged. Indeed one projects the two normal derivatives for a compactly supported smooth function, then takes the $H^2$ limit. Each line functional is continuous by Cauchy–Schwarz since $\sum j^2/d_{ij}^2<\infty$ at fixed $i$. Thus there is no assumption of pointwise boundary regularity for the trial function.

### 3.1. Choice of the coefficient

Take $m$ largest in row $n$ with $d_*=rm^2+n^2<t$. Then

$$
t\le (n+1)^2+r,\qquad t\le n^2+r(m+1)^2. \tag{8}
$$

For the half-square, $m<n$ by transposition. If $m+1=n$, the second bound still holds for $n\ge3$ since $(n+1)^2+1\le2n^2$. The case $n=2$ on the half-square is precisely $k=1$, handled in Section 4.

In (7) all lower terms of the same parity as $n$ in column $m$ are zero. The same holds in row $n$ for index $m$. The opposite orientation in the half-square lies on neither line. Using (8) and then (3)–(4), the vertical tail with $j=n+2h$ gives at least $n^2 C_n |c_{mn}|^2$ at $t$, since

$$
d_{mj}(d_{mj}-t)\ge j^2(j^2-(n+1)^2).
$$

The horizontal tail with $i=m+2h$ analogously gives $r^2m^2 C_m |c_{mn}|^2$. The two tails are disjoint. On the half-square their transposes meet these tails only on the zero diagonal. Thus the same estimates apply to both orientations without using a nonzero coefficient twice.

For $n<16$ take $P=n^2 C_n+r^2m^2 C_m$, subject to the one correction below. For $n\ge16$ use only the vertical tail and $P=n^2 C_n$ (and its transpose on the half-square). By (8), $d_*<t\le5n^2$, giving the second bound in (5). On the vertical tail $d-t\ge2n+3$ and $C_n\le2(n+1)$. On the horizontal tail used for $n<16$, $d-t\ge r(2m+3)$ and $C_n\le C_{15}<15$. These imply the stated retention factor in Section 2.

### 3.2. The cost at the selected label

Write $W=d_*(t-d_*)$. By (8), for all $n$ we have

$$
t-d_*\le\min\{(2m+1)r,\ 2n+1-(m^2-1)r\}
\le 2\sqrt{2n+2}-1. \tag{9}
$$

Indeed for $m\le\sqrt{2n+2}-1$ use $r\le1$. Above this value the maximum of the minimum occurs at $r=(2n+1)/(m(m+2))$ and $(2m+1)/(m(m+2))$ decreases. Also $d_*<(n+1)^2+1$.

We first treat $n\ge16$. For $s\ge1$, $H_{s+1}/H_s\le 1+1/(2s+3)\le\sqrt{(s+1)/s}$. As $H_{16}<12/5$, $C_n\ge(10/3)\sqrt n$ for $n\ge16$. Consequently

$$
W/n^2\le (290/256)\,2\sqrt{2(17/16)}\sqrt n<\beta C_n.
$$

For $1\le n<16$, put $r_0=\min(1,(2n+1)/(m(m+2)))$. Bounding $W$ by the first expression in (9) times $d_*$ up to $r_0$, the bound for $W-\beta P$ increases in $r$ since $C_m\le2m+1$ (use $H_m\ge4/3$). Beyond an interior switch, the second expression gives a decreasing bound for $W-\beta P$. Its derivative is

$$
m^2(2n+1)-(m^2-1)n^2-2m^2(m^2-1+\beta C_m)r\le0
$$

because $2(m^2-1+\beta C_m)\ge m(m+2)$ for $m\ge2$. Thus it suffices to test

$$
(n^2+m^2 r_0)(2m+1)r_0\le\beta(n^2 C_n+m^2r_0^2 C_m).
\tag{10}
$$

For $m\ge9$, the left side is at most $(n+1)^2(2n+1)19/99$. The 15 comparisons with $\beta n^2 C_n$ and the 119 tests in (10) for $m\le8$ excluding $(n,m)=(1,1)$ use rational arithmetic in `verify.py`, function `rectangular`. The largest tested switch ratio is $6325/6354$ at $(3,2)$.

For $m=n=1$, $W\le3r(1+r)$, whereas $P=3+3r^2$ gives slack at least $3(1-r)$. For $r\ge1/2$, improve the vertical reciprocal cost by retaining $9+r$ in place of $9$ at $j=3$. The $1/5$ term in (4) decreases by at least $1/95$, so replace the vertical $3$ by $285/92$. The gain $9/92$ exceeds $(1-\beta)P$ even for the improved $P<7$. This proves (5) also in the exceptional case.

### 3.3. Modes in the short interval

For every oriented label with $t\le d<t+D$, choose the larger of $ri^2,j^2$ (either in a tie). Write it as $a s^2$ with $a=r$ or $1$, and use the line in this coordinate. Then $s\ge n/\sqrt2$ since $d\ge t>n^2$. The spacing to a preceding index, when present, is $a(2s-1)>D$ since $D\le 2r(n+1)/5000$. Thus no other mode of this interval lies on the chosen line, and all smaller indices have energy below $t$.

The distinguished coefficient cannot occur among the smaller indices of the **same parity**. In column $m$, index $n+2$ already has energy at least $t+2n+3$. In row $n$ for $n<16$, index $m+2$ has energy at least $t+r(2m+3)$. For $n\ge16$ a horizontal choice in row $n$ is impossible since $t+D<2n^2$. The transposed argument applies to the other distinguished coefficient on the half-square.

Now (7) expresses $s c$ by indices $l=s+2h$ alone. At such an index the energy $x$ satisfies $x\ge al^2$ and $x-t-D\ge a(l^2-(s+1)^2)$ since $D<a(2s+1)$. Hence (3)–(4) give at least $a^2s^2 C_s |c|^2\ge (r C_n/4)d|c|^2$. Vertical tails have distinct columns and horizontal tails have distinct rows. Every vertical tail has $j^2>ri^2$ and every horizontal tail has $ri^2>j^2$, so they are mutually disjoint even across the two directions. This proves (6) and completes the rectangular argument.

## 4. First index of the half-square

Here the first three levels are $5,10,13$, with the first two simple. We prove $\Lambda_1\ge 10+1/1000$, which implies (1) since $n=2$. Suppose a real $u\in H^2_0$ with $\|u\|_2=1$ has quotient below that bound. Write $L=\|\nabla u\|_2^2<11$ by Cauchy–Schwarz, and write $q[f]=\|\nabla f\|_2^2-10\|f\|_2^2$ with bilinear form $q(f,g)$.

With $X$ the displacement from the center of the square, integration by parts in dimension two gives
$\langle(\Delta+10)u,X\cdot\nabla u\rangle=-10$.
Indeed the Laplacian term is zero by cancellation and the mass term is $-10\|u\|_2^2$. All these identities extend from test functions by density. Since $|X|^2\le\pi^2/2<5$,

$$
100/55<\|(\Delta+10)u\|_2^2=Q_{10}[u]-10q[u],\qquad Q_{10}[u]<11/1000.
$$

Thus $q[u]<-1/6$. Both directional derivatives belong to $H^1_0$ and are $q$-orthogonal to $u$, by integration by parts. On this orthogonal complement $q$ is nonnegative because its negative index is one.

Choose a real unit direction so that $g=\partial_e u$ is $L^2$-orthogonal to the second Dirichlet eigenfunction. For normalized eigenfunctions $\phi_1,\phi_2$ write
$u=a\phi_1+b\phi_2+h$, $g=c\phi_1+v$ with $h,v$ orthogonal to both. Then

$$
5a^2-q[h]>1/6,\qquad 25a^2c^2=q(h,v)^2\le q[h]q[v].
$$

It follows that $q[g]\ge q[v]/30$ since $a^2\le1$, and
$\|g\|_2^2\le(1/5+1/3)q[v]$. So $q[g]\ge\|g\|_2^2/16$. The one-dimensional Dirichlet inequality along parallel chords of length at most $\pi\sqrt2$ gives $\|g\|_2^2\ge1/2$. Adding the nonnegative contribution of the perpendicular derivative gives

$$
Q_{10}[u]=q[\partial_e u]+q[\partial_{e^\perp}u]\ge 1/32,
$$

a contradiction. The identity follows by two integrations by parts for compactly supported functions and then by density.

## 5. Equilateral triangle and its median half

### 5.1. Fourier coordinates and derivative constraints

Take unit vectors $e_1,e_2$ with $e_1\cdot e_2=1/2$. Set
$\alpha_1=2e_1-e_2$, $\alpha_2=2e_2-e_1$ and $\alpha_3=\alpha_1+\alpha_2$. The triangle

$$
\alpha_1\cdot x>0,\qquad \alpha_2\cdot x>0,\qquad \alpha_3\cdot x<2\pi
$$

has vertices $0,(4\pi/3)e_1,(4\pi/3)e_2$. The two reflections in the first two walls generate a group of order six. Its images tile the hexagon $|\alpha_l\cdot x|<2\pi$ ($l=1,2,3$) up to edges. This is a period cell for the lattice generated by $(4\pi/3)\alpha_1,(4\pi/3)\alpha_2$. Indeed the six facets bisect the six shortest translation vectors, and the other nonzero vectors have length at least $4\pi$, exceeding twice the hexagon's radius. This follows from the squared-length factor $a^2-ab+b^2$ for integer lattice coordinates, which cannot equal two modulo three. Thus the hexagon is the Voronoi cell. The dual frequencies in the convention $\exp(\mathrm{i}\xi\cdot x)$ are $i_1e_1+i_2e_2$ with integer coordinates, by $e_a\cdot\alpha_b=(3/2)\delta_{ab}$ for $a,b=1,2$.

Extend oddly under these reflections and then periodically. For the median half, first extend oddly under the isometry interchanging $e_1,e_2$. Each reflected copy of a test function is supported away from all its edges. Lattice translations shift each wall coordinate by a multiple of $2\pi$, so no translated copy has support crossing any of the three mirrors through zero. These operations on test functions extend by closure in $H^2$ and multiply the three squared norms by the same factor. In integer frequency coordinates $(i,j)$ the reflections act by

$$
s_1(i,j)=(-i,i+j),\qquad s_2(i,j)=(i+j,-j).
$$

Fourier coefficients change sign under both. Wall coefficients ($ij(i+j)=0$) vanish. Every other orbit has size six and a unique representative with $i,j>0$. The six open sectors cut out by the three walls are permuted simply transitively. On the half one also has $c_{ji}=-c_{ij}$ and keeps $i>j$. Each retained orbit then consists of twelve frequencies. In particular we may use (2) with one coefficient per retained label and a common factor. No conjugacy condition is imposed on complex trial functions.

For clarity, the corresponding signed orbit sums vanish on the walls. Reflection across $\alpha_3\cdot x=2\pi$ differs from the linear reflection by a period, so the third Dirichlet edge is included. On the half, oddness gives the extra Dirichlet edge. Conversely the odd extension of any $L^2$ function has its Fourier expansion in these orbit sums. Restriction gives a complete orthogonal set of Dirichlet eigenfunctions of energies $d=i^2+ij+j^2$. This verifies the multiplicities used in Section 1.

For the line with $p=i-j$ fixed put $s=i+j$. The normal and tangential terms of the frequency vector are $s\alpha_3/2$ and $p(e_1-e_2)/2$. For the line with $p'=i+2j$ fixed put $s'=i$, so the corresponding terms are $s'\alpha_1/2$ and $p'e_2/2$. Pairing opposite normal frequencies and using the vanishing normal derivative gives

$$
\sum_{\substack{s>0\\s\equiv p\ (2)}}s\,c_{(s+p)/2,(s-p)/2}=0,\qquad
\sum_{\substack{s'>0\\s'\equiv p'\ (2)}}s'\,c_{s',(p'-s')/2}=0. \tag{11}
$$

Indeed the extended test function vanishes near each mirror on the torus, and the equations are its normal derivative's tangential Fourier coefficients. The tangential frequencies differ by integer multiples of half a unit, so one can integrate over length $4\pi$. At each fixed tangential frequency the line sums extend continuously by $\sum s^2/d_s^2<\infty$ away from the zero mode. This proves (11) on the required closure.

### 5.2. Highest occupied sum

Among the labels below $t$ having $i+j=n$, choose the largest $p=i-j$ with $p\ge0$ (strictly positive on the half). The chosen orientation exists by interchange on the full triangle. Put

$$
d_*=(3n^2+p^2)/4,\qquad
B_0=(3(n+1)^2+p_0^2)/4,
$$

where $p_0$ is the least nonnegative integer of parity $n+1$ on the full triangle, or the least positive such integer on the half. Set $B=B_0$ if $p=n-2$, and otherwise $B=\min(B_0,d_*+p+1)$. Then

$$
d_*<t\le B,\qquad B-d_*\le 3n/2+7/4. \tag{12}
$$

The second candidate for $B$ is the energy at $(i+1,j-1)$ when $j>1$. The first is the least energy at the next sum, including the half-triangle restriction.

In the first identity of (11) all lower terms than $n$ vanish since they have smaller energy, even when folded to a positive representative. The higher terms $(i+h,j+h)$ are already positive with the same difference. Their energies are $x_h=d_*+3h(n+h)$. For $p=n-2$ and $n\le6$ also use the second identity with the selected label $(a,1)$, $a=n-1$. Again all lower terms vanish. The first higher term $(a+2,0)$ is on a wall. For $h\ge2$, $(a+2h,1-h)$ reflects under $s_2$ to $(a+h+1,h-1)$, of difference $a+2$. Thus these terms are distinct and disjoint from the first tail of difference $a-1$, even after the median identification. Their energies are $d_*+3h(a+h)$.

Define the cost at $B$ of one such line by

$$
L(Q,b)=Q^2\left(\sum_{h=b}^{\infty}
 \frac{(Q+2h)^2}{x_h(x_h-B)}\right)^{-1},
\qquad x_h=d_*+3h(Q+h).
\tag{13}
$$

Use $P=L(n,1)$ plus $L(n-1,2)$ in just the additional cases above. All denominators are positive by (12), with $x_h-B\ge n+1$ on both tails. Therefore these weights retain at least $4997/5000$ of their value at $t$ upon shifting to $t+D$. Formula (3) gives the cost at $t$ at least $P$.

For the main line set $l=n+2h$. Then $x_h\ge3l^2/4$ and

$$
x_h-B\ge(3/4)(l^2-(n+1)^2)-1
\ge(3/8)(l^2-(n+1)^2).
$$

Thus $P\ge(9/32)n^2 C_n$ by (4). Since $d_*\le n^2$, this gives $Dd_*\le P/1000$.

### 5.3. Verifying the first inequality of (5)

For $n\ge64$, (12) implies $p^2<6n+7$. Hence $p+2<n$, $B-d_*\le p+1\le3\sqrt n$ and $d_*\le(4/5)n^2$. Since $3\sqrt n\le(3/4)(2n+1)$, the preceding lower bound on $x_h-B$ now holds with coefficient $3/4$ and no subtraction. Therefore $P\ge(9/16)n^2 C_n$. The bound on $H_{s+1}/H_s$ from Section 3 and $H_{64}<16/5$ give $C_n\ge5\sqrt n$. In particular

$$
d_*(B-d_*)\le(12/5)n^{5/2}<\beta P.
$$

For $2\le n<64$ use the positions $b\le h\le16$ of (13). In the remainder $x_h\ge3(Q+2h)^2/4$ and $x_h-B\ge3h^2$ by $3Qb\ge B-d_*$. Hence the remaining sum is at most $4/(9\cdot16)$ by integration of $h^{-2}$. Replacing it by that upper bound gives a rational lower bound for each cost. The functions `triangular_cases`, `trace_cost` and `triangular` in `verify.py` test $d_*(B-d_*)<\beta P$ with these lower bounds. They enumerate positive $i\ge j$ with $i+j=n$ (strict $i>j$ on the half), skipping $B\le d_*$. All 817 tests pass. In particular the first indices of both triangles are included.

### 5.4. The short interval on the triangular lattice

For a retained label $(i,j)$ with $t\le d<t+D$, take the first line of (11), with its own signed difference and $s=i+j$. Then $s^2\ge d\ge t>3n^2/4$. The energy step down in positive normal index, if any, is $3(s-1)>D$. It remains to exclude a lower occurrence of the distinguished orbit.

The possible positive normal indices of that orbit are $n$ and its two coordinates $i_*,j_*$, by the reflection formulas. If the lower index is $n$, the next energy is at least $d_*+3(n+1)$. If it is $i_*$, the absolute tangential difference is $i_*+2j_*$, by $4d_*=3i_*^2+(i_*+2j_*)^2$. A positive representative on this line requires normal index larger than that difference, hence at least $i_*+2(j_*+1)$. The energy increase is at least $3(j_*+1)(n+1)$. The calculation with $j_*$ is identical after exchange. But $t+D-d_*<3(n+1)$ by (12), excluding all cases.

Consequently only higher terms remain in the constraint for each such label. Their indices are $l=s+2h$. At $t+D$ the two factors of their weight are bounded below by $3l^2/4$ and $(3/4)(l^2-(s+1)^2)$, respectively, since $D<(3/4)(2s+1)$. Equations (3)–(4) give at least $(9/16)s^2 C_s |c|^2\ge d C_n |c|^2/4$. Distinct short-interval labels have distinct signed differences by the energy step, and their higher terms remain positive representatives with that same difference. On the half all retained differences are positive. This proves disjointness and (6), completing (1).

## 6. Transfer to other open sets

**Inclusions at a prescribed index.** In the units of (1), suppose a bounded open set $U$ is contained in one of the model sets $G$ and contains a translated or rotated copy of $\rho G$, with

$$
0<\rho\le1,\qquad \rho^2>t/(t+D).
$$

Extension by zero for both closures and the two min–max principles imply
$\lambda_{k+1}(U)\le \rho^{-2}t<t+D\le\Lambda_k(U)$.
This criterion allows inward cuts of positive area with no symmetry or boundary regularity. Its tolerance depends on the index. For any fixed finite list of indices one can use the most restrictive of the corresponding inequalities.

**Removable sets for the membrane.** If $F$ is relatively closed in $G$ and has zero Sobolev $H^1$ capacity locally in $G$, (1) holds at every index on $G\setminus F$ with the same right side. Here it suffices that every compact part of $F$ admit cutoffs equal to one near it with arbitrarily small $H^1$ norm in $G$. Multiplying a test function by one minus such a cutoff and smoothing away from $F$ proves that $H^1_0(G\setminus F)$ extends onto $H^1_0(G)$. For the plate we only use the inclusion by zero extension $H^2_0(G\setminus F)\subset H^2_0(G)$. Even a point imposes a genuine condition in the latter space by continuity of $H^2$ functions in dimension two.

For example, any relatively closed countable set works. Around a point take a cutoff one inside radius $\epsilon^2$, zero outside radius $\epsilon$, and linear in log radius in between. Its gradient energy is $2\pi/\log(1/\epsilon)$ and its squared mass at most $\pi\epsilon^2$. Choose the norms summably small over the points, take a finite subcover of the compact part by the inner disks, and truncate the sum at one. Such punctures can destroy every symmetry.

**Disjoint unions.** A bounded open union of pairwise disjoint open pieces satisfying the strict comparison at all indices also satisfies it at every index. For either closure the space is the Hilbert direct sum of the piece spaces. A compactly supported test function meets only finitely many pieces by compactness, and finite sums of test functions are dense in the direct sum. This works even with touching boundaries. Spectra consequently merge with multiplicity. For $b=\Lambda_k$ of the union let $a_i$ count buckling values at most $b$ on piece $i$. Compactness makes the sum finite and $\sum_i a_i\ge k$. Every piece with $a_i>0$ has at least $a_i+1$ Dirichlet values **strictly below** $b$. Summing gives at least $k+1$, with no parity or simplicity condition on the individual counts. This proves the strict inequality, without claiming the same formula for the margin on the merged sequence.

## 7. Relation to previous work

The [Physics Commons proposal by Xiaotian Li](https://github.com/OpenRSI-Foundation/physics-commons/issues/13178) contains a sine-series check for the second index on long rectangles, including a single transverse derivative constraint and a Cauchy–Schwarz tail. The present proof uses that idea with a movable lattice label, both families of constraints where needed, and an allocation of positive weights that controls all modes in a short interval. The triangular reflection calculation uses the same principle on a different frequency lattice. The [README](README.md) lists the comparison results checked for scope. None of their numerical certificates or conjectural assertions enters the inequalities above.
