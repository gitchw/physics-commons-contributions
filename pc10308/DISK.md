# A non-BV disk test with all jump sizes and a circular wall

Use $S_m$ for the approximate jump set and $J_m$ for the cubic measure defined in [the main proof](proof.md). This lemma uses its lower bound (8), which was obtained without the concentration theorem or the chord criterion.

**Disk lemma.** On $\Omega=B_2(0)$ there are unit-gradient potentials $u_a$, $0<a<1/2$, with $\nabla u_a\notin BV_{\mathrm{loc}}(\Omega)$ and $u_a=2-|x|$ for $1<|x|<2$. They admit sharp recovery in the energy of PC-10308. For $m_a=R\nabla u_a$ and $\Gamma=\{|x|=1\}$,

$$
 J_{m_a}(\Gamma)=16\pi/3,\qquad J_{m_a}(\Omega\setminus\Gamma)=O(a). \tag{D1}
$$

On $\Gamma$ the traces are opposite unit tangents. In the interior, one field at any fixed $a$ realizes all jump sizes in $(0,2]$ along parallel bisectors. Rotations of the field give every compatible pair of traces, up to ordering. The recovery sequences may be required to have $u=0$ and $\partial_\nu u=-1$ at the outer boundary.

## 1. Construction and interfaces

In order of increasing $k=1,2,\ldots$, concatenate blocks of $2^k$ equal gaps of size $a/(16 k^2 2^k)$. Call the resulting sequence $d_j$, $j\ge1$. Write $e_0=(1,0)$ for the horizontal coordinate vector. Let

$$
 p_j=\sum_{i\ge j}d_i,\qquad
 K=\{0\}\cup\{p_j e_0:j\ge1\},\qquad
 K_M=\{0\}\cup\{p_j e_0:1\le j\le M\}.
$$

Here $p_1<a/8$ by the integral test, and $p_j\downarrow0$. Write $r=|x|$ and $D_K(x)=\operatorname{dist}(x,K)$. Set

$$
 u_a(x)=
 \begin{cases}
 \max\{r,a-D_K(x)\},&r\le1,\\
 2-r,&1<r<2 .
 \end{cases} \tag{D2}
$$

Write $u_{a,M}$ for the same formula with $K_M$. All pieces are 1-Lipschitz, agree at their interfaces and have unit gradient almost everywhere. Indeed, away from the sites and vertical bisectors the distance is locally distance to one site, except possibly on the accumulation line $x_1=0$. The radial and distance pieces switch on the graph described next. All exceptional sets have area zero. The two outer radial pieces meet along $\Gamma$, giving the first equality in (D1).

The region where the distance piece wins is the union over $p e_0\in K$ of the ellipses $r+|x-p e_0|<a$. Its radial boundary has radius

$$
 b(\theta)=\max_{p e_0\in K} b_p(\theta),
 \qquad b_p(\theta)=\frac{a^2-p^2}{2(a-p\cos\theta)} . \tag{D3}
$$

This follows by squaring $|r e_\theta-p e_0|=a-r$ at the solution $r<a$. For all sites $(a-p)/2\le b_p\le(a+p)/2$ and $|b_p'|\le a$. Hence $a/2\le b\le9a/16$ (the origin is a site), and the graph has length at most $4\pi a$. These bounds apply also to the truncated graphs $b_M$. The cost of this transition is at most $8/3$ times its length.

Inside the graph, consecutive sites at separation $d$ give a vertical bisector. With $y=x_2$ and $\rho=\sqrt{d^2/4+y^2}$, its right and left traces of $R\nabla u_a$ are

$$
 m^\pm=(y/\rho,\ \pm d/(2\rho)),\qquad |m^+-m^-|=d/\rho. \tag{D4}
$$

Indeed the gradient of the active cone is the negative unit vector from its site. The bisector cost is bounded by the integral along the entire vertical line,

$$
 \frac13\int_{\mathbb R}\frac{d^3}{(d^2/4+y^2)^{3/2}}\,dy=\frac83d . \tag{D5}
$$

To see this, a primitive of $(h^2+y^2)^{-3/2}$ is $y/(h^2\sqrt{h^2+y^2})$. Summing gives at most $8p_1/3$, also for $K_M$ with its last gap $p_M$ to zero.

There is no unlisted jump cost on the accumulation line. Away from the origin and the switching graph, points approaching $(0,y)$ with $y\ne0$ in the distance piece have nearest sites tending to zero, since zero is uniquely nearest at $(0,y)$. The distance-branch gradients therefore have the same limit from both sides of the accumulation line. The switching graph meets this line in two points. Ties on the graph between two sites lie at intersections of a vertical bisector with a fixed ellipse, hence form a countable set. Individual sites and the origin also have zero length. Elsewhere the preceding list is exhaustive by local smoothness on the two sides. This proves (D1).

## 2. Infinite variation

Every bisector contains its segment $|y|<a/8$ in the distance region, by $p_1<a/8$ and $b\ge a/2$. Its **linear** jump integral there is

$$
 2d\,\operatorname{arsinh}\!\left(\frac{a}{4d}\right)
 \ \ge\ 2d\log\!\left(\frac{a}{2d}\right).
$$

The $k$th block contributes at least $a\log(2)/(8k)$, so the sum diverges. These segments lie in a fixed compact subdisk. On any finite collection one can take pairwise disjoint thin rectangles meeting only the chosen bisectors. Integration by parts on their two sides gives the indicated jump contributions to total variation. The unbounded finite sums exclude local BV. Rotation preserves variation.

## 3. Truncation and sharp recovery

For each fixed $M$, the gradient is BV. There are finitely many arcs and line segments of finite length, and the classical gradient derivatives in each cone are bounded by a constant times inverse distance to its vertex, integrable in two dimensions. Integration by parts with small vertex disks removed gives the BV assertion since the boundary terms there vanish with the radii.

As $M\to\infty$, $u_{a,M}\to u_a$ uniformly by convergence of the compact site sets in Hausdorff distance. Away from the area-null exceptional sets the selected site and branch stabilize, so bounded convergence gives strong $W^{1,p}$ convergence for every finite $p$. We claim

$$
 J_{R\nabla u_{a,M}}(\Omega)\longrightarrow J_{m_a}(\Omega). \tag{D6}
$$

The outer cost is fixed. Each already retained consecutive pair has exactly the same bisector segment inside the switching graph, since the two nearest distances on that line are unchanged. The missing tail has cost at most $8p_M/3$ and the replacement gap costs at most $8p_M/3$. On the switching graph, outside the countably many ties the maximizing site is unique and belongs to all sufficiently large truncations. At almost every such angle the derivatives of $b$, $b_M$ and the active $b_p$ agree once the site is included. Indeed each differentiable difference with $b_p$ has a minimum of zero there. Thus the two trace vectors and the arclength factor $\sqrt{b_M^2+(b_M')^2}$ converge almost everywhere. The cost integrand in the angle variable is bounded by $(8/3)\cdot 2a$, giving (D6) by dominated convergence.

The lower bound (8) in the main proof is valid for the truncations too, since its derivation allows BV limits. Apply [Conti and De Lellis, Theorem 1 and Remark 1, pp. 121–122](https://www.math.ias.edu/delellis/sites/math.ias.edu.delellis/files/Glim_MathAnn.pdf) to each **finite** truncation on the smooth disk. The boundary data are the same constants for every $M$. For each $M$ choose $\delta_M\downarrow0$ strictly decreasing so that for $0<\varepsilon\le\delta_M$ the recovery family for that truncation has $W^{1,3}$ error at most $1/M$ and energy at most its jump cost plus $1/M$. Use family $M$ for $\delta_{M+1}<\varepsilon\le\delta_M$. By (D6) this gives a sequence with limsup at most $J_{m_a}(\Omega)$, and (8) of the main proof gives the reverse liminf. This proves admissibility and sharp recovery for these particular non-BV fields.

For any open $U\subset\Omega$ with $J_{m_a}(\partial U\cap\Omega)=0$, subtract the lower bound on $\Omega\setminus\overline U$ from convergence of the total energies. Together with (8) this proves

$$
 F_\varepsilon(u_\varepsilon;U)\ \longrightarrow\ J_{m_a}(U). \tag{D7}
$$

It follows also that every universally normalized variation is dominated by $J_{m_a}$ on this field, without TWW. For example, approximate any compact subset of an open set by open neighborhoods inside it whose boundaries have zero jump measure, using distance sublevels and finiteness. Then use inner regularity.

## 4. Necessity using only non-BV limits

Take $c^2+s^2=1$, $s>0$, and prescribe a normal $n$. Rotate the construction so that $e_0$ goes to $n$. In the coordinates of (D4), take any gap small enough that $y=dc/(2s)$ satisfies $|y|<a/8$. At this point the traces are exactly $c n\pm sRn$. A sufficiently small ball around the point meets only the chosen bisector, with smooth sides. Its boundary has zero jump measure. Apply the universal inequality on the ball to the recovery in (D7), using integration by parts for the flux on its two sides. Divide by the diameter and let the radius decrease to zero. Continuity of both trace functions gives

$$
 \left|n\cdot\big(\Phi(c n+sRn)-\Phi(c n-sRn)\big)\right|
 \le (2s)^3/3 .
$$

The absolute value allows either ordering. A multiplier in (1) multiplies the right side here as well. The antipodal case $s=1$ occurs at $y=0$. All these tests have infinite variation in the interior.
