# A small mandatory region and a large linear response for a Hénon sink

## 1. Statement

Use the exact map and polygon of [Physics Commons PC-91530](https://openrsi.foundation/openrsi-physics/commons/p/PC-091530/). Write

$$
a=\frac75,\qquad b=\frac3{10},\qquad H(x,y)=(1+y-ax^2,bx).
$$

The closed polygon $Q$ is the convex hull of $(-1.33,0.42)$, $(1.32,0.133)$, $(1.245,-0.14)$ and $(-1.06,-0.5)$, all decimals exact. On a complete orbit write $z_i=(x_i,bx_{i-1})$. Our planar area convention uses the pair $(x_{i-1},x_i)$, so areas in the original plane are multiplied by $b$. Define

$$
A_i=DH(z_i)=
\begin{pmatrix}-2ax_i&1\\ b&0\end{pmatrix},
\qquad \gamma=\frac{11}{10}.
$$

**Theorem.** There is an explicit open set $C$ covered by 317 open parallelograms in the pair plane. Their **summed area is below $2\cdot10^{-8}$**. Use the union itself for $C$. It has the following properties.

1. Let $p\ge1$, $H^p(z_0)=z_0$ and $\rho(A_{p-1}\cdots A_0)\le\gamma^p$. After a cyclic shift, the pair $(x_{-1},x_0)$ lies in $C$ and in one of the four boxes below. At this **same phase** there is a $1\le j\le22$ such that
   $$
   \left|e_1^{\mathsf T}DH^j(z_0)e_2\right|>1144.
   $$
   Here $e_1,e_2$ are the coordinate vectors in the original plane. Every such period exceeds 22.
2. The compact set of complete bounded orbits avoiding $C$ at every time is uniformly hyperbolic, with one unstable direction of uniform forward growth rate greater than $\gamma$. In particular, a periodic orbit avoiding $C$ has a real multiplier of modulus greater than $\gamma^p$.
3. For any sink, one of the periodic and antiperiodic scalar variational equations over $p$ steps has an inverse entry of magnitude **greater than 1143**. More precisely, take the phase and $j$ in part 1. For one sign $\sigma\in\{1,-1\}$, a unit input in equation zero produces $|v_j|>1143$ in
   $$
   (L_\sigma v)_i=v_{i+1}+2ax_i v_i-bv_{i-1},\qquad
   v_{i+p}=\sigma v_i,\qquad 0\le i<p.
   $$
   Consequently the ordinary **$2p$-periodic** scalar Jacobian along the repeated orbit has least singular value below $1/1143$.

The following intervals are open. Counts refer to retained windows. Only the marked pairs need satisfy both the box and parallelogram conditions.

| $x_0$ | $x_{-1}$ | Count |
| --- | --- | ---: |
| $(-0.085,-0.083)$ | $(0.801,0.804)$ | 56 |
| $(-0.070,-0.068)$ | $(0.922,0.928)$ | 74 |
| $(-0.009,-0.005)$ | $(-0.990,-0.983)$ | 101 |
| $(0.014,0.022)$ | $(-0.702,-0.663)$ | 86 |

These conclusions apply throughout the real plane and in particular when every iterate belongs to $Q$. The existence of a sink in $Q$ remains open. The period check through 22 is auxiliary to part 3.

## 2. From a return product to a finite window

For a bounded complete orbit, set $B=\sup_i|x_i|$. The scalar orbit and tangent equations are

$$
x_{i+1}=1+bx_{i-1}-ax_i^2,\qquad
u_{i+1}=bu_{i-1}-2ax_i u_i.
$$

Taking suprema gives $aB^2\le 1+(1+b)B$, hence $B\le10/7<1.43$. A tangent at time $i$ has components $(u_i,bu_{i-1})$.

For a periodic point the determinant of the ordered return product is $d=(-b)^p$. Choose an eigenvalue $\lambda$ of largest modulus and transport a nonzero eigenvector, possibly complex, in both time directions. Its first components $v_i$ obey $v_{i+p}=\lambda v_i$ and cannot all vanish. Put $r=|\lambda|^{1/p}$. The determinant gives $r\ge\sqrt b$, and the hypothesis gives $r\le\gamma$. Shift to a maximum of the periodic sequence $|v_i|r^{-i}$ and take $u_i=\operatorname{Re}(v_i/v_0)$ in shifted coordinates. Then

$$
u_0=1,\qquad |u_i|\le r^i,\qquad
|x_0|\le\frac{r+b/r}{2a}\le\frac{151}{308}<\frac12.
$$

The last bound uses the tangent equation at zero and monotonicity on $[\sqrt b,\gamma]$. This marked-phase construction follows the Floquet argument in the [earlier computations](README.md#prior-work). It also handles a repeated eigenvalue. Cyclic shifts conjugate the return product since all $A_i$ are invertible.

**Window lemma.** On indices $-11,\ldots,22$ impose only the two recurrences at interior indices and the following conditions.

$$
|x_i|\le1.43,\quad |x_0|\le1/2,\quad u_0=1,\quad
|u_{-k}|\le b^{-k/2}\ (1\le k\le11),\quad
|u_k|\le\gamma^k\ (1\le k\le22).
$$

Every such window has the marked-pair and amplification properties of part 1. For each $1\le h\le22$ there are two unequal $x$ entries with index difference $h$.

Sections 3 and 4 give the finite interval proof. The lemma suffices for part 1 without any enumeration of cyclic words. A short period is impossible even when the chosen period is a multiple of a smaller one.

## 3. Proof of the window lemma by interval elimination

[check.py](check.py) implements the following cover. All endpoints are integers in units $1/D$, with $D=2^{70}$. A real enclosure is denoted by a capital letter. Every replacement of an orbit or tangent interval intersects it with a necessary enclosure. Only an empty intersection or a negative upper bound for a square discards a node.

### Arithmetic and initial box

Integer floor division rounds lower endpoints down. Upper endpoints use the negative floor of the negated value. Multiplication takes the extrema over the four endpoint products and divides by $D$ with these roundings. For division, negate both intervals if the denominator is negative. For a positive denominator interval $[c,d]$ the minimum uses $c$ for a negative numerator minimum and $d$ otherwise. The maximum uses $c$ for a positive numerator maximum and $d$ otherwise. The numerator is scaled by $D$ before division. Pivots containing zero are skipped. Squares use the smallest and largest possible magnitudes.

To restrict $X$ by $x^2\in Y=[l,h]/D$, a negative $h$ is impossible. Otherwise the two possible signs have absolute values enclosed, in grid units, by

$$
\left[\left\lfloor\sqrt{D\max(0,l)}\right\rfloor,
1+\left\lfloor\sqrt{Dh}\right\rfloor\right].
$$

The code removes a sign only when its entire interval misses $X$, and uses the hull if both remain possible. The seed uses the window bounds with outward rounding. In particular the past radius in grid units is $1+\lfloor\sqrt{\lfloor D^2 10^k/3^k\rfloor}\rfloor$. The list positions $0$ through $22$ and the last 11 positions are distinct.

### Orbit sweeps and the slanted enclosure

The ordinary sweep uses the forward equation, the inverse $x_{i-1}=(x_{i+1}-1+a x_i^2)/b$ and both signs of the square root from $a x_i^2=1+b x_{i-1}-x_{i+1}$. A second sweep keeps one dependence on the next variable. Starting at $i=-10$ with $s=0$ and $W=X_{-11}$, suppose $x_{i-1}=s x_i+w$ for some $w\in W$. Take a grid midpoint $h$ of $X_i$. The exact identity is

$$
(2ah-bs)(x_i-h)=1+b(sh+w)-a(h^2+(x_i-h)^2)-x_{i+1}.
$$

Let $T$ enclose the right side before subtracting $x_{i+1}$ and let $P$ enclose $2ah-bs$. If division is safe, take $V=-1/P$ and $s'$ the grid midpoint of $V$. Then

$$
x_i\in s'x_{i+1}+W',\qquad
W'=h+T/P+(V-s')X_{i+1}.
$$

The last term encloses the error in replacing the slope by a point. Resetting to slope zero and the current interval at any step is safe. The routine `past` does so for wide inputs, unsafe pivots or an unhelpful enclosure. Its final output gives $x_{-1}\in s x_0+W$.

The forward sweep uses $\delta=x_0-h_0$ with a grid midpoint $h_0$. It starts with $x_{-1}\in s\delta+(sh_0+W)$ and $x_0=\delta+h_0$. Write two consecutive coordinates as $p\delta+v$ and $q\delta+z$, with interval remainders for $v,z$. At a midpoint $t$ of $X_i$ use

$$
x_{i+1}=(bp-2atq)\delta+1+bv-a\left[t(2z-t)+(x_i-t)^2\right].
$$

Again the difference between the slope interval and its midpoint is multiplied by the entire displacement interval and added to the remainder. A reset or an early stop only drops information.

### Tangent sweeps

Eliminate toward zero. From the left, substitute $u_{i-1}=A u_i+z$ to obtain

$$
u_i=\frac{bz-u_{i+1}}{2ax_i-bA}.
$$

From the right, substitute $u_{i+1}=A u_i+z$ to obtain

$$
u_i=\frac{bu_{i-1}-z}{2ax_i+A}.
$$

Both sweeps start with zero slope and the outermost tangent interval as remainder. Interval division encloses each new slope and remainder. As before, a reset uses zero slope and the current interval. Finally $x_0=(b u_{-1}-u_1)/(2a)$ because $u_0=1$. Forward and inverse tangent recurrences propagate this restriction. No independence assumption about adjacent coordinates or tangent entries is used.

## 4. Exhaustion and numerical conclusions

At each node perform three sweeps. In the first stage the affine sweep runs only when $X_0$ has width less than $1/20$ up to the specified grid cutoff. Use the closest past interval among $X_{-1},\ldots,X_{-10}$ straddling zero, with distance $k=11$ if there is none. If $X_0$ is wider than the threshold below, bisect it instead.

| Distance $k$ | Width threshold |
| --- | --- |
| 1 to 3 | $1/16$ |
| 4 to 6 | $1/128$ |
| 7 to 11 | $1/1024$ |

Otherwise split the straddling interval at zero if one exists. With no such split left, compute the slanted enclosure on a copy. If $|X_0|\,|W|\ge3\cdot10^{-10}$, where bars here denote widths, allow up to four additional bisections per branch. Use the first of $X_{-1},\ldots,X_{-6}$ with width above $1/50$ and minimum magnitude below $1/4$, or $X_0$ if none qualifies. These additional nodes always use the affine sweep. The width choices affect efficiency only. Both closed children include the cut. A midpoint cut rounds down to the grid. At the depth limit the whole surviving window is kept.

The search empties its stack. The 1,515 nodes have 441 empty leaves and 317 retained leaves. All retained leaves enter the following tests.

* Strict inclusion of $X_0$ and $X_{-1}$ in the coarse table gives the four counts in Section 1.
* For each $1\le h\le22$, some $X_i$ and $X_{i-h}$ in the same leaf are disjoint.
* For each leaf let $I^+$ denote an interval $I$ enlarged at both ends by $1/D$ and made open. With the final point slope $s$ and remainder $W$, take
  $$
  \{(\xi,\eta):\eta\in X_0^+,\quad \xi-s\eta\in W^+\}.
  $$
  This contains every marked pair represented by the leaf, even on a subdivision boundary. The shear has determinant one. Summing $|X_0^+|\,|W^+|$ gives
  $$
  \frac{27348650715417190721896552482001991}{2^{140}}<2\cdot10^{-8}.
  $$
  The union is $C$. This is an upper bound on area, with overlaps counted. The corresponding bound in the original plane is $6\cdot10^{-9}$.
* For the vertical initial vector $e_2$ at time zero the first components satisfy
  $$
  K_0=0,\quad K_1=1,\quad K_{i+1}=bK_{i-1}-2ax_iK_i.
  $$
  Taking the maximum of the lower bounds on $|K_j|$ for $1\le j\le22$ separately in each leaf, then the minimum over leaves, gives
  $$
  \frac{1350824836335738309545706}{2^{70}}>1144.
  $$
  Thus $j$ can depend on the leaf.

This proves the window lemma. [audit.py](audit.py) replays the same traversal with alternate rounding and sign calculations and recomputes the last bound using full original-coordinate interval matrix products without intermediate rounding. For each lag it also finds a residue class in which the coordinate intervals have empty common intersection. Both programs are local verification aids for expert review.

## 5. Uniform hyperbolicity away from the cover

Let $\Lambda$ consist of the initial points of bounded complete orbits whose pairs avoid $C$ for all integer times. It is compact. Indeed the bound $10/7$ proved above puts every such orbit in a fixed closed box, and imposing membership in this box and avoidance of the open set at all integer times gives closed conditions. If $\Lambda$ is empty the claim is vacuous.

For $r\in[\sqrt b,\gamma]$ transport vectors by $T_r(z)=DH(z)/r$ along orbits of $\Lambda$. There is **no nonzero bounded two-sided vector sequence** for any of these transports. Otherwise its first components have positive finite absolute supremum. Shift to times approaching that supremum and take a convergent subsequence of the shifted base point and vector at time zero. Continuity and invertibility give a limiting solution attaining the supremum at time zero. Writing its first components as $f_i$, the sequence $u_i=r^i f_i/f_0$ solves the unscaled tangent equation and meets the hypotheses of the window lemma, including the bound on $x_0$ by Section 2. This forces a visit to $C$.

Here are details of the passage from this fact to uniform rates. Use the Euclidean norm. Compactness of $\Lambda$, the unit circle and the parameter interval gives a common integer $m\ge1$ such that **every** nonzero vector grows by a factor greater than two at some time $k$ with $|k|\le m$, forward or backward. Otherwise unit initial vectors with norms at most two on longer and longer centered intervals would have a limit giving a forbidden bounded solution. Let $B_0\ge1$ uniformly bound the operator norms of these transports for $|k|\le m$, including inverses.

At $r=\sqrt b$, every product has determinant of absolute value one. For each $n$ choose a unit vector with norm at most one after $n$ forward steps, using the smaller singular value. Its maximum norm on $[0,n]$ occurs within $m$ of an endpoint by the factor-two property. Thus the whole segment has norm at most $B_0$. Taking a subsequence as $n$ tends to infinity gives a nonzero vector bounded forward. The same argument backward gives a vector bounded backward. The two spaces of bounded vectors are linear and intersect trivially, so each is a line. They are invariant by shifting time.

For any allowed $r$ and a bounded backward solution, put $S_j=\sup_{k\le-j}\|v_k\|$ for $j\ge0$. The factor-two property gives $S_{j+m}\le S_j/2$, since each vector in that shorter tail has all its $m$-neighbors inside the larger tail. Also $S_0\le B_0\|v_0\|$ by separating off the first $m$ times and using $S_m\le S_0/2$. Thus

$$
\|v_{-j}\|\le 2B_0 2^{-j/m}\|v_0\|.
$$

The analogous forward estimate holds for a bounded forward solution. At $\sqrt b$ these uniform bounds show continuity of both lines by compactness and uniqueness of any subsequential limiting line.

The backward-bounded line stays backward bounded as $r$ increases from $\sqrt b$ to $\gamma$. An increase from $r$ to $r'$ multiplies its backward vectors at step $j$ by $(r'/r)^j$. Any ratio at most $2^{1/(2m)}$ preserves boundedness, and the same estimate then applies afresh at $r'$. Finitely many increases suffice. Returning to $DH$, the stable forward bound is $2B_0(\sqrt b\,2^{-1/m})^j$ and the unstable backward bound is $2B_0(\gamma\,2^{1/m})^{-j}$ on unit vectors. This proves part 2, including the uniform rate. The proof does not compute $m$.

## 6. From the open impulse to a cyclic inverse

A large short product can coexist with attraction over a whole period. We now use the full product again to obtain a quantitative restriction on a sink. At the marked phase let

$$
M=A_p\cdots A_1,\quad P_j=A_{j-1}\cdots A_1,\quad P_1=I,
\qquad T=\operatorname{tr}M,\quad d=\det M=(-b)^p.
$$

This is the return starting at time one. The exact sink criterion is $|T|<1+d$ since $|d|<1$. Indeed the two quantities $d_\sigma=\det(I-\sigma M)=1-\sigma T+d$ are positive for a sink. Conversely for real multipliers positivity at both signs and $|d|<1$ force both inside $(-1,1)$, and a conjugate pair already has modulus $\sqrt{|d|}<1$.

For either sign let $L_\sigma v$ be one at index zero and zero at the other indices through $p-1$. Extend the forcing and the solution by the sign rule. In original tangent coordinates set $w_\sigma=(v_1,bv_0)^{\mathsf T}$. There is no further input until equation $p$, where the next input is $\sigma$. Hence

$$
\sigma w_\sigma=Mw_\sigma+\sigma e_1,\qquad
w_\sigma=(I-\sigma M)^{-1}e_1,\qquad
v_j^\sigma=e_1^{\mathsf T}P_jw_\sigma\quad(1\le j\le p).
$$

The homogeneous equations have only the zero solution because $d_\sigma>0$, so these are inverse entries. The choice $j\le22<p$ is justified by the window lemma. For two-by-two matrices the adjugate is linear, so

$$
d_+v_j^+ + d_-v_j^- =
e_1^{\mathsf T}P_j\big(\operatorname{adj}(I-M)+\operatorname{adj}(I+M)\big)e_1
=2e_1^{\mathsf T}P_je_1=2K_j,
$$

where the last equality uses $A_0e_2=e_1$. Since $d_++d_-=2(1+d)$, positivity gives

$$
\max(|v_j^+|,|v_j^-|)
\ge\frac{|K_j|}{1+d}
>\frac{1144}{1+(3/10)^{23}}>1143.
$$

Extending a length-$p$ vector by its signed copy doubles the squared norm of both input and output. It intertwines $L_\sigma$ with the ordinary length-$2p$ periodic operator. An inverse entry exceeding 1143 in absolute value thus implies the asserted singular-value bound. The sign is not prescribed. The conclusion concerns the conditioning of the scalar orbit equations, and implies neither instability of the return product nor a bound on basin size.
