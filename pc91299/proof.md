# Six trapped Coulomb ions at transverse softening

## Theorem

For **six** identical ions in the trap of [PC-91299](https://github.com/OpenRSI-Foundation/physics-commons/issues/11850), the straight equilibrium is the unique global minimizer up to particle permutations at the exact softening stiffness $b_6$. In particular $g_6=b_6$. Transverse coordinates may be vectors in any fixed positive finite dimension, all with the same stiffness. The proof allows ties in axial projections and imposes no symmetry on a competitor.

The proof uses a finite certificate and two analytic estimates. First, a support of the Coulomb potential as a function of squared distance eliminates the transverse coordinates on whole boxes of axial gaps. Second, near the straight chain the support varies with the axial strain. Its leading variation is chosen to have zero expectation in the true soft mode. A smaller, quadratic adjustment then pays for mixing with the other modes. This gives a bound uniform in transverse amplitude even on boxes touching the degenerate equilibrium.

### 1. Units and reduction to a cube

Use $k=2/5$ and write

$$
 W_{k,B}(X,Y)=\frac{k}{2}\sum_i X_i^2+\frac B2\sum_i |Y_i|^2+
 \sum_{i<j}\big((X_j-X_i)^2+|Y_j-Y_i|^2\big)^{-1/2}.
$$

This equals $k^{1/3}V_{B/k}(k^{1/3}X,k^{1/3}Y)$. All indices below run from 1 through 6 unless stated otherwise. Write $q$ for the increasing axial equilibrium **in these units**, $E=W_{k,B}(q,0)$, $\Delta_e Z=Z_j-Z_i$ for $e=(i,j)$ with $i<j$, and $d_e=\Delta_e q$. Let

$$
 L_c[Z]=\sum_e c_e|\Delta_e Z|^2/d_e^3,\qquad
 L=L_{\mathbf 1},\qquad B=\lambda_{\max}(L)=k b_6.
$$

A matrix and its quadratic form use the same symbol. Vector-valued versions sum the scalar forms over coordinates. The ordered axial energy tends to infinity at collisions and at infinity. Its Hessian is $kI$ plus a positive semidefinite matrix, so it has a unique minimizer, with $Lq=kq$. The transverse Hessian at the chain is $BI-L$ per coordinate.

Center both coordinates by subtracting their respective means. This removes only the nonnegative energy $3k\bar X^2+3B|\bar Y|^2$. Sort by the actual axial projections, permuting both coordinates together and resolving ties arbitrarily. Write $g_i=X_{i+1}-X_i\ge0$ and $z_e=\Delta_e X$. The centered axial trap equals $(k/12)\sum_e z_e^2$. If one gap is greater than 4, decrease it to 4 keeping all other gaps and all transverse coordinates fixed, with the axial center fixed. Every crossing pair has $z_e\ge4$ throughout. Its contribution to the derivative with respect to this gap is

$$
 z_e\left(\frac{k}{6}-(z_e^2+|\Delta_eY|^2)^{-3/2}\right)
 \ \ge\ z_e(1/15-1/64)>0.
$$

Uncrossed pairs are unchanged. This operation strictly lowers the energy and creates no collision. It suffices to cover $[0,4]^5$. Collisions can equivalently be given infinite energy. In particular, no stationarity assumption on the competitor enters this reduction.

### 2. Rational data for the physical chain

All finite decimals in bounds are exact. [verify.py](verify.py), function `anchors`, checks the following data using rational arithmetic. Let $q^0,v^0,w$ have the final three entries shown here. The first three are the negatives of these in reverse order.

| Vector | Fourth | Fifth | Sixth |
|---|---:|---:|---:|
| $q^0$ | 0.50205953199171306406840268487 | 1.54195932114175694114968352312 | 2.73107692054806351867778178963 |
| $v^0$ | −0.6405787637255251 | 0.2953913550063941 | −0.0490183113883408 |
| $w$ | 0.54137354605148 | 0.98500661946722 | 0.92483130729717 |

The gradient norm at $q^0$ is less than $k\epsilon$, $\epsilon=10^{-22}$. Integrating the axial Hessian lower bound along the segment to $q$ gives $\|q^0-q\|<\epsilon$. Hence $d_e$ lies in $[d_e^-,d_e^+]$ with $d_e^\pm=\Delta_e q^0\pm2\epsilon$. The checks give

$$
 1<d_e<6,\qquad d_{i,i+1}<2,\qquad \sum_e 1/d_e<9,\qquad
 E\le W_{k,B}(q^0,0)<E_+=12.10618016120398 .
$$

Let $L^-,L^+$ have weights $(d_e^+)^{-3},(d_e^-)^{-3}$, respectively, so $L^-\preceq L\preceq L^+$. Put

$$
 B_-=3.45314186095736,\qquad B_+=3.45314186095737.
$$

The Rayleigh quotient of $v^0$ for $L^-$ exceeds $B_-$. Both $B_+I-L^+$ and $2.55I-L^+ + v^0(v^0)^\top$ are positive definite. The latter bounds the Rayleigh quotient of $L$ on $(v^0)^\perp$ by $2.55$, so at most one eigenvalue exceeds $2.55$. Thus $B_-<B<B_+$ and the gap to the other eigenvalues exceeds $0.9$.

Choose a unit top eigenvector $v$ with nonnegative inner product with $v^0$. The squared norm of the part of $v^0/\|v^0\|$ perpendicular to $v$ is below $10^{-14}/0.9$ by the Rayleigh deficit. The squared distance of the normalized vector from $v$ is at most twice this, since $2(1-c)\le2(1-c^2)$ for a cosine $c\in[0,1]$. Since $|\|v^0\|^2-1|<10^{-13}$, each entry of $v$ is within $10^{-6}$ of the displayed approximation. This proves the mode enclosure without using a rounded eigenvector as an exact null vector.

### 3. A neighborhood in axial gaps, with all transverse displacements allowed

Assume $|g_i-d_{i,i+1}|\le1/20000$ for all five gaps. For $u=X-q$ define edge vectors and a weighted inner product by

$$
 a_e=\Delta_e u/d_e,\quad h_e=(\Delta_e v)^2/d_e^2,\quad
 \langle f,g\rangle_*=\sum_e f_eg_e/d_e,\quad \rho=\|a\|_*.
$$

Since each reference gap exceeds 1, $|a_e|\le1/20000$ by summing gaps. Thus $\rho\le3/20000$. Let $P$ be the orthogonal projection onto $h^\perp$ in this product and put $\sigma=\|Pa\|_*$.

**Projection estimate.** We have $\sigma^2\ge0.36\rho^2$. To see this, define the site vector $\ell$ by $\ell^\top u=\langle h,a\rangle_*$, or equivalently

$$
 \ell=\sum_{i<j}(\Delta_e v)^2 d_e^{-4}(\mathbf e_j-\mathbf e_i).
$$

With $w$ from Section 2, the rational checks give

$$
 \|h\|_*^2>3.91,\qquad L[w]<1.569^2,\qquad
 \|\ell-Lw\|<0.0001.
$$

For the first two estimates, bound $|\Delta_e v|$ by $|\Delta_e v^0|\pm 2\cdot10^{-6}$ with the lower endpoint clipped at zero, and use the appropriate distance endpoints. For the third, enclose $(\Delta_e v)^2/d_e^4-\Delta_e w/d_e^3$ edge by edge, adding to site $j$ and subtracting from site $i$. Sum squared maximum absolute endpoint values at the sites.

For centered $u$, $\rho^2=L[u]\ge 6\|u\|^2/6^3$ by summing all squared differences. Cauchy–Schwarz gives

$$
 |\ell^\top u|\le (1.569+6\cdot0.0001)\rho,\qquad
 (1.5696)^2<0.64\cdot3.91.
$$

Subtracting $|\ell^\top u|^2/\|h\|_*^2$ from $\rho^2$ proves the estimate.

**Transverse matrix.** Choose the perturbation

$$
 t=-Pa-10\rho^2\mathbf{1} .
$$

Here $|t_e|\le\sqrt{6}\rho+10\rho^2<0.001$. We claim $R=BI-L_{\mathbf{1}+3t}\succeq0$. For any unit scalar site vector $Z$,

$$
 |L_{Pa}[Z]|\le \sigma\left(\sum_e|\Delta_e Z|^4/d_e^5\right)^{1/2}
 \le \rho\sqrt{2B},
$$

using $|\Delta_e Z|^2\le2$ and $d_e\ge1$. Thus $\|3L_{Pa}\|\le8\rho$. Also $L_{Pa}[v]=\langle Pa,h\rangle_*=0$. Split into $\mathbb R v$ and $v^\perp$. In $R=BI-L+3L_{Pa}+30\rho^2 L$, the first diagonal block is $30B\rho^2\ge90\rho^2$, the second is at least $(0.9-8\rho)I\succeq0.89I$. Because $Lv=Bv$, both $BI-L$ and $30\rho^2 L$ have zero off-diagonal block in this splitting. Only $3L_{Pa}$ contributes to that block, with norm at most $8\rho$. Since $90\cdot0.89>8^2$, taking the Schur complement of the second block proves $R\succeq0$, including $\rho=0$.

**Energy.** For every $s>0$ and pair distance $r>0$ we have the exact support and remainder

$$
 \frac1r=\frac{3s-s^3r^2}{2}
       +\frac{s(sr-1)^2(sr+2)}{2sr}.                       \tag{1}
$$

Use $s_e=(1+3t_e)^{1/3}/d_e$ and $r_e^2=z_e^2+|\Delta_eY|^2$. Call the sum of the remainders $D\ge0$. The transverse terms give $R[Y]/2$. The axial trap has linear term $kq^\top u=\sum_e a_e/d_e$ by equilibrium. Its remaining quadratic term is nonnegative. Consequently

$$
 W_{k,B}-E\ge D+\sum_e\frac1{d_e}\left[
 \tfrac32(1+3t_e)^{1/3}-\tfrac12(1+3t_e)(1+a_e)^2-1+a_e\right].
$$

The second derivative of $\tfrac32(1+3t)^{1/3}$ is $-3(1+3t)^{-5/3}$, at least $-3.02$ for $|t|\le0.001$. Expanding the other terms exactly gives

$$
 W_{k,B}-E\ge D-0.5015\rho^2-3\langle t,a\rangle_*-1.51\|t\|_*^2 .
$$

As $\|\mathbf{1}\|_*<3$, the mixed term is at least $3\sigma^2-90\rho^3$, and $\|t\|_*^2\le\sigma^2+60\rho^3+900\rho^4$. The lower bound is therefore at least

$$
 D+\rho^2\left[1.49\cdot0.36-0.5015-90\rho-1.51(60\rho+900\rho^2)\right]
 \ \ge\ D+0.007\rho^2 .                                   \tag{2}
$$

This argument uses the exact $B$ even in the singular direction. If $\rho=0$, then $X=q$ by centering, $s_e=1/d_e$, and vanishing of the remainder in (1) on all pairs requires $\Delta_e Y=0$ everywhere. Thus equality in the centered local comparison requires $Y=0$.

### 4. Certificate on the entire gap cube

The [tree](tree.json.gz) is gzip-compressed JSON. Its list gives a full binary tree in preorder, lower half first. The root is $[0,4]^5$. At depth $l$ starting from zero, a tag $-1$ bisects gap $1+(l\bmod5)$ at its midpoint. Both children include the midpoint. A zero tag requires the entire box to lie in the neighborhood of Section 3, checked with the outward gap bounds of Section 2. Every other leaf is an array of 15 positive integers. Divide these by $2^{44}$ to get $s_e$, in lexicographic order of $(i,j)$.

Write $A_s[Z]=\sum_e s_e^3|\Delta_e Z|^2$. The first test at such a leaf is

$$
 B_-I-A_s\succ0 .                                           \tag{3}
$$

Hence (1) bounds the energy from below for **every** transverse configuration by the axial expression

$$
 W_{k,B}\ \ge\ \tfrac12\sum_e(3s_e+c_e z_e^2),
 \qquad c_e=1/15-s_e^3.                                    \tag{4}
$$

The stiffness used in (3) is a strict lower bound for $B$ and the energy used for comparison is a strict upper bound. This is possible because these boxes avoid the degeneracy handled in Section 3.

For midpoint gaps $m_i$ and half-widths $r_i$ put $M_e=\sum_{i\le l<j}m_l$ and $R_e=\sum_{i\le l<j}r_l$. Here $r_i$ denotes a gap half-width only. Write $g_i=m_i+\delta_i$, with $|\delta_i|\le r_i$. Expand $z_e^2$ around $M_e$. The quadratic remainder after multiplication by $c_e$ is at least $\min(c_e,0)R_e^2$. Group the linear terms by gap before taking their absolute values. Thus the right side of (4) is bounded below by

$$
 F=\tfrac12\sum_e\left(3s_e+c_e M_e^2+\min(c_e,0)R_e^2\right)
      -\sum_l r_l\left|\sum_{i\le l<j} c_e M_e\right|.       \tag{5}
$$

The second test, enforced using the minimum over all supported leaves, is $F>E_+ + 8\cdot10^{-12}$. It applies on all faces, including $g_i=0$.

**Integer implementation.** Put $Q=2^{44}$, $S=2^{24}$. The stored numerators are $Q s_e$ and the reconstructed gaps use units $1/S$. The coefficient $15 Q^3 c_e$ is $Q^3-15(Qs_e)^3$. Thus $30 Q^3 S^2 F$ is integral. The matrix in (3) is multiplied by $Q^3$ and the denominator of $B_-$. Positive definiteness is checked by symmetric fraction-free elimination. For a pivot $p$, update each remaining upper-triangular entry $a_{ij}$ to $(p a_{ij}-a_{ki}a_{kj})/p_{\rm old}$, where $k$ is the pivot index and the initial old pivot is one. Each step is a positive multiple of the Schur complement if the pivots are positive. Divisibility and strict positivity are checked explicitly. This also verifies the rational matrix tests of Section 2 after denominators are cleared.

The traversal starts with the single root, replaces each split by both of its children and requires exhaustion of both the stack and the input. It also sums relative leaf volumes $2^{-l}$ exactly. The [transcript](check_output.txt) records 6,531 nodes, 3,265 splits, 7 local boxes and 3,259 supported boxes. The maximum depth is 85. The floor of $10^{15}\min(F-E_+)$ over the supported boxes is 8,651.

[The second implementation](audit.py) checks the same tree by a recursive endpoint traversal on a different grid. For (3) it uses the basis $\mathbf e_i-\mathbf e_6$ for $i=1,\ldots,5$ and Laplace expansion of leading minors. The missing constant direction has eigenvalue $B_->0$. In (4) it retains the quadratics with negative coefficients and replaces each positive one by its tangent in $z_e$ at $M_e$. The resulting function is concave in the five gaps, so checking its 32 corner values suffices. This gives 104,288 exact scalar checks, independently of formula (5). Its coarser local gap intervals are implied by the enclosures in Section 2.

### 5. Consequences and a quantitative bound

Sections 1–4 prove global minimality and uniqueness up to relabeling. Larger transverse stiffness only increases the cost for $Y\ne0$. At a smaller stiffness $B'<B$, take $X=q$ and $Y=\tau v$ in one transverse coordinate. The energy difference is $(B'-B)\tau^2/2+O(\tau^4)$, strictly negative for small nonzero $\tau$. This proves $g_6=b_6$ in the units of the question.

The same certificate gives, for centered configurations in the units of Section 1 and $\rho$ as in Section 3 (defined at any gaps),

$$
 W_{k,B}(X,Y)-E\ \ge\ 8\cdot10^{-12}
     \min\{1,\rho^2+\|Y\|^4\},\qquad \|Y\|^2=\sum_i |Y_i|^2.  \tag{6}
$$

The supported leaves already give this bound. For a gap above 4, the clipped point has a gap equal to 4, hence is on a supported leaf since the enclosed reference gaps are all less than 2. The bound there exceeds the full constant, which also suffices before clipping.

On a local leaf let $m=\min(1,\|Y\|^2)$. If $\rho\ge10^{-4}m$, then $\min(1,\rho^2+\|Y\|^4)\le\rho^2+m^2\le(1+10^8)\rho^2$, so (2) suffices. Otherwise $|a_e|,|t_e|\le0.00025m$ by the weighted norm bounds. Centering gives $\sum_e|\Delta_eY|^2=6\|Y\|^2$, so some pair has $|\Delta_eY|^2\ge 0.4m$. On that pair, using $d_e<6$,

$$
 (s_e r_e)^2\ge (1-0.00075m)(1-0.0005m+m/90)
              \ge(1+0.004m)^2 .
$$

The first inequality uses $(1+3t_e)^{2/3}\ge1-0.00075m$. The second follows by expansion for $0\le m\le1$. Since $s_e>0.16$, the remainder in (1) is at least $0.08(0.004m)^2>10^{-6}m^2$. Together with (2) this proves (6). The small numerical constant is a certified margin, with no optimality claim.

### 6. Scope and attribution

The problem, notation for the two thresholds, axial equilibrium comparison and earlier small-chain results come from [Xinglang Zhang and Zhiqing Cui, #11850](https://github.com/OpenRSI-Foundation/physics-commons/issues/11850) and their [fixed note](https://github.com/DelicateNorman/ion-chain-escape/blob/9adea2ea7440351cfd4631133430c65842bb3ed8/proof.md). Their six-ion critical value serves as a normalization check. The use of a gap subdivision with positive matrix supports in (1) and (3) builds on [Zongzheng Zhang, #13938](https://github.com/OpenRSI-Foundation/physics-commons/issues/13938), in particular the [six-site window](https://github.com/ZZongzheng0918/OpenRSI-Physics/blob/229e08d8b673873659216959738971e3d47525e0/unified9_window.md). That window uses allocated pressures, uniform reference gaps and a special alternating kernel. Here the full physical trap, all fifteen unweighted pairs, the nonuniform equilibrium and its actual top mode enter directly. The varying local support, the physical gap tree and its checks are derived here. No earlier certificate or large-size theorem is needed for the proof.

This is a partial answer to PC-91299. It gives no conclusion for any other size.
