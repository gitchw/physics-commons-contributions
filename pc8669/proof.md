# A one-fifth condition for perforated planar rectangles

## 1. Statement

Let $R=(0,L)\times(0,H)$ and let $\Omega\subset R$ be nonempty and open. Suppose that for almost every $x$ the missing part of the vertical section, up to one-dimensional null sets, is a union of $r(x)$ nonoverlapping intervals of positive length. We allow shared endpoints. Assume $r$ and the endpoints in increasing vertical order are measurable, with

$$
W=\int_0^L r(x)\,dx<\infty .
$$

In particular $r$ is finite almost everywhere. Use the Dirichlet form on $H^1_0(\Omega)$ and count eigenvalues **including equality**, with multiplicity, writing $N^{\le}_{\Omega}(E)$ for this count. Put $X=tH/\pi$ and

$$
d(v)=\frac{\pi v}{4}-\sum_{1\le j\le v}\sqrt{1-(j/v)^2},
\qquad b(v)=\frac52-\frac{9}{10\sqrt v}.
$$

**Theorem.** For $t>0$ with $X\le1$ the count at $t^2$ is zero. For $X>1$,

$$
\pi N^{\le}_{\Omega}(t^2)
\le \frac{|\Omega|t^2}{4}-tL d(X)+tW b(X). \tag{1}
$$

In particular, if $W\le L/5$, then at $X>1$

$$
N^{\le}_{\Omega}(t^2)
<\frac{|\Omega|t^2}{4\pi}-\frac{tL}{200\pi\sqrt X}. \tag{2}
$$

Thus $|\Omega|\lambda_k>4\pi k$ for **every** $k\ge1$, by setting $t^2=\lambda_k$. This also answers the strict-cutoff question in [PC-8669](https://openrsi.foundation/openrsi-physics/commons/p/PC-008669/) on this class. Either orientation of the box may be used. No assumption of smoothness, finite perimeter, separation scale, or small aspect ratio is needed.

For example, remove relatively closed holes whose vertical sections are intervals. If the sum of their horizontal projection lengths is at most $L/5$, and the union is relatively closed, the theorem applies for finitely or countably many such holes with measurable section data. Indeed, integrate the sum of the indicators of the projections and merge overlapping intervals. For compact convex holes the section endpoints are measurable by convexity. In particular the holes may be rotated ellipses, or arbitrarily tall rectangles. See the [worked examples](README.md).

**Method and attribution.** We use the phase count of [Luca Blanchi, Lemma 4](https://lucablanchi.it/ai-math/transverse-dirichlet-bounds) and his choice of fixed box sines and gap tests in Section 5. We give the phase argument below for completeness. The new step is to normalize the gap columns by their low-mode Gram matrix and bound a compressed trace by imposing at most two derivative constraints per gap at each level. This replaces the frequency-by-frequency overlap estimates in that work. Its Theorem 3 gives $L/30$ for finitely many axis-parallel rectangular holes. We make no claim that $1/5$ is optimal.

## 2. The phase count

Let $G$ be a bounded measurable real symmetric matrix on a finite interval, with $G\ge\delta I$ for some $\delta>0$. On vector-valued $H^1_0$ the dimension of any subspace on which

$$
\int \big(w'^T G^{-1}w'-w^TGw\big)\,dx\le0
$$

is at most $\pi^{-1}\int\operatorname{tr}G\,dx$.

Indeed, with the first integral term as the Hilbert space norm squared, the second defines a positive compact form by the compact interval embedding. By the spectral theorem the maximal dimension counts, with multiplicity, the parameters $0<s\le1$ for which replacing $G$ in the second term by $s^2G$ gives a nontrivial weak null vector. Write $z=s^{-1}G^{-1}w'$. Then $w'=sGz$ and $z'=-sGw$. The evolution of $z+iw$ has fundamental matrix $U'=isGU$ starting at $I$. Write $U_s$ for its terminal value. It is unitary for real $s$ and analytic in $s$ by the integral series.

A real initial vector gives zero final $w$ exactly when $U_s v=\overline{U_s}v$, equivalently $U_s^T U_s v=v$. This last complex kernel is invariant under conjugation by the equivalent first equation. Its complex dimension equals the real multiplicity. Differentiation gives

$$
-i U_s^*\partial_s U_s=\int U(x)^*G(x)U(x)\,dx>0.
$$

The transpose also has positive generator, by transposing $-i(\partial_s U_s)U_s^*$, and so does the product $U_s^T U_s$ by the product rule. Its eigenangles lift increasingly from zero. To see this locally, choose a cut away from the finite spectrum and take an analytic Hermitian logarithm divided by $i$. The one-parameter Hermitian perturbation theorem gives local analytic eigenpairs. Differentiating the unitary eigenvalue equation shows each angle derivative is a Rayleigh quotient of the positive generator. Join the lifts at coincidences. Each full turn counts one return to $1$, including at $s=1$. The determinant or the trace of the generator gives final total angle $2\int\operatorname{tr}G$. This proves the stated bound.

## 3. One transverse section

Dilate by $t$ so the energy is one. Denote the scaled height by $h=tH$, so $X=h/\pi$. We assume $X>1$, since otherwise even the first box eigenvalue exceeds one. Use real normalized Dirichlet sines $\phi_i$ on $(0,h)$ of frequencies $p_i=i\pi/h$. Split them into low ($p_i<1$) and high ($p_i\ge1$). In the respective coefficient spaces put

$$
B=\operatorname{diag}\sqrt{1-p_i^2},\quad
K=\operatorname{diag}\sqrt{p_i^2-1}.
$$

Here $B$ is finite and positive definite. $K$ may have a zero. For a section function $u\in H^1_0(0,h)$ write $u_l,u_h$ for its coefficient vectors and set $w=B^{1/2}u_l$, $z=K u_h$. Thus

$$
Q(u)=\int_0^h (|u|^2-|u_y|^2)\,dy=w^T B w-\|z\|^2.
$$

Let $S$ be the occupied part, and let $P_l$ map a transverse function to its low coefficients. We seek a matrix bounding both the derivative and the potential. For the derivative we need to dominate

$$
K_S=B^{1/2}P_l\,1_S\,P_l^* B^{1/2}.
$$

For each missing interval of length $g$ put $y=g/\pi$. For now use only intervals with $y>2$. On each take its normalized Dirichlet sines with frequency $q=j/y<1$, extending them by zero. Call these functions $\psi_j$, with interval labels implicit, and put $C=\operatorname{diag}\sqrt{1-q^2}$. Let $U,F$ be the low and high box coefficient matrices of their columns. Orthonormality and the transverse form identity give

$$
U^TU+F^TF=I,\qquad
D^2:=U^TB^2U=C^2+(KF)^T KF. \tag{3}
$$

All columns of $KF$ are square summable. Take $D$ to be the positive square root. It is invertible because $C>0$. If $u=0$ on the gaps, also $u_y=0$ there almost everywhere, so polarization against each gap sine gives

$$
U^T B^2 u_l=(KF)^T z.
$$

Define

$$
A=B^{1/2}U,\quad J=BU D^{-1},\quad V=B^{1/2}J,\quad
Y=KF D^{-1},\quad M=Y^TY=I-D^{-1}C^2D^{-1}.
$$

Consequently $J^TJ=I$, $A^T V=D$ and $V^T w=Y^T z$. Also $A^T A\le D$ since $(U^TBU)^2\le U^TB^2U$ by contraction, followed by operator monotonicity of the square root.

For $\epsilon>0$ let $M_\epsilon=M+\epsilon I$ and take the positive part in the sense of symmetric matrices,

$$
G=B-AA^T+\big(AA^T-V M_\epsilon^{-1} V^T\big)_+ . \tag{4}
$$

The projection onto the chosen gap sines is dominated by multiplication by $1_{S^c}$. Thus $G\ge B-AA^T\ge K_S\ge0$. Also $G\ge B-V M_\epsilon^{-1}V^T$. Since $Y M_\epsilon^{-1}Y^T\le I$, we have $Q(u)\le w^T G w$. With no selected sines take $G=B$ and all gap-matrix traces zero.

### A trace estimate

Let $P$ be the orthogonal projection onto the positive spectral subspace of $AA^T-V M_\epsilon^{-1} V^T$. The trace saved from the box is exactly

$$
s_0=\operatorname{tr}(B-G)
=\|(I-P)A\|_{\rm HS}^2+\|P V M_\epsilon^{-1/2}\|_{\rm HS}^2 .
$$

Split $\operatorname{tr}(A^TV)$ with $I-P$ and $P$. Apply twice the inequality $2\langle R,T\rangle\le\|R\|^2+\|T\|^2$ for the Hilbert–Schmidt inner product, pairing $P V M_\epsilon^{-1/2}$ with $P A M_\epsilon^{1/2}$ in the second term. This yields

$$
2\operatorname{tr}D
\le s_0+\|(I-P)V\|_{\rm HS}^2+\operatorname{tr}(M_\epsilon A^T P A)
\le s_0+\operatorname{tr}(J^T B J)+\operatorname{tr}(M_\epsilon D).
$$

Expanding the last term and using $\operatorname{tr}D+\operatorname{tr}(C D^{-1} C)-2\operatorname{tr}C=\|D^{1/2}-D^{-1/2}C\|_{\rm HS}^2\ge0$ gives

$$
s_0\ge 2\operatorname{tr} C-\operatorname{tr}(J^T B J)-\epsilon\operatorname{tr}D. \tag{5}
$$

No commutation between $C$ and $D$ was used.

### Two endpoint conditions per interval

In each selected gap let $m$ be its number of columns and $c_1\ge\cdots\ge c_m>0$ its entries in $C$. We claim

$$
\operatorname{tr}(J^T B J)
\le \sum_{\rm selected\ gaps}\left(2+\sum_{j=1}^{m-2} c_j\right). \tag{6}
$$

Here $m\ge2$. Fix $0<a<1$. In each gap keep only coordinates with $c_j\le a$, and on their linear combination impose zero first derivative at both endpoints. If $n_a$ is the number kept in this gap, the remaining dimension is at least $(n_a-2)_+$. Take the direct sum of these subspaces. For a coefficient vector $f$ there, the corresponding function $\psi$ is globally $H^2$ and Dirichlet on $(0,h)$, since both the values and the first derivatives glue to zero. Thus

$$
\|B^2 U f\|^2
=\|P_l(1+\partial_y^2)\psi\|^2
\le\|C^2 f\|^2\le a^2\|C f\|^2
\le a^2\|B U f\|^2 .
$$

The last inequality is (3). Since $J D f=B U f$, Cauchy–Schwarz gives
$\langle D f,J^T B J D f\rangle\le a\|D f\|^2$.
The invertible map $D$ preserves dimension. Min–max therefore bounds the number of eigenvalues of $J^T B J$ above $a$ by the sum over gaps of

$$
m-(n_a-2)_+=\min\{m,2+\#\{j:c_j>a\}\}.
$$

All the eigenvalues lie in $[0,1]$. Integrating in $a$ proves (6), since the last expression counts entries above $a$ in the list $1,1,c_1,\ldots,c_{m-2}$. In particular the loss of two weights is local to **each** gap, even though $D$ mixes them.

For a selected gap combine (5) and (6). Relative to its area contribution $g/4$, the cost is at most

$$
e(y)=2+d(y)-c_m-c_{m-1},\qquad y=g/\pi>2. \tag{7}
$$

This follows by subtracting the saving $\sum_j c_j+c_m+c_{m-1}-2$ from $g/4$. At an integer $y$, the zero weight at $j=y$ was excluded. Adding that zero to the list can only increase the bound in (7). For an unselected gap put $e(y)=\pi y/4$. Since $\operatorname{tr}B=h/4-d(X)$, we have shown

$$
\operatorname{tr}G\le |S|/4-d(X)+\sum_{\rm gaps} e(g/\pi)
 +\epsilon\operatorname{tr}D . \tag{8}
$$

## 4. Uniform scalar estimates

We prove

$$
d(X)>\frac12-\frac{7}{40\sqrt X}\quad (X\ge1),\qquad
e(y)\le b(X)\quad (0<y\le X,\ X\ge1). \tag{9}
$$

All short numerical comparisons below can be checked by squaring rational bounds. [verify.py](verify.py) does so with outward rounding.

### Lower bound for the full section

For $1\le X\le2$, the convex function $\pi X/4-\sqrt{1-X^{-2}}$ has tangent at $159/125$ exceeding $19/50$ at both endpoints, which suffices. For $X\ge2$ write $n=\lfloor X\rfloor$, $s=X-n$, and $f(u)=\sqrt{1-(u/X)^2}$. Then $d(X)$ is the integral of $f$ minus the right-endpoint sum. Let $T$ be the integral minus the trapezoidal sum on $[0,n]$ with step one. Concavity gives $T\ge0$, and

$$
d(X)=\tfrac12+T-\tfrac12 f(n)+\int_n^X f(u)\,du
\ge \tfrac12+T-(\tfrac12-2s/3) f(n).
$$

Indeed $\sqrt{X+u}\ge\sqrt{X+n}$ on the tail. This suffices for $s\ge3/4$. Otherwise $f(n)\le\sqrt{2s/X}$. The function $f(u)-\sqrt{2/X}\sqrt{X-u}$ is concave, as follows by comparing second derivatives on $0<u<X$. Indeed the ratio of the magnitudes of the second derivatives of $f$ and $\sqrt{2/X}\sqrt{X-u}$ is $(2X/(X+u))^{3/2}\ge1$. Thus the last two unit intervals alone give

$$
T\ge\sqrt{2/X}\left[
\tfrac23\big((2+s)^{3/2}-s^{3/2}\big)
-\tfrac12\sqrt{s}-\sqrt{1+s}-\tfrac12\sqrt{2+s}
\right].
$$

Substitution gives $\sqrt X(1/2-d(X))\le \sqrt2\,F(s)$ where

$$
F(s)=\sqrt s+\sqrt{1+s}-(5/6+2s/3)\sqrt{2+s}.
$$

This function is concave as the subtracted product is convex by differentiation. The tangent to $\sqrt2\,F$ at $3/10$ is less than $7/40$ at both $0$ and $3/4$. This proves the first bound in (9).

### Upper bound for a gap

For $y\le2$ use $\pi/2<8/5=b(1)$. Otherwise on each $[n,n+1]$, $n\ge2$, use the function

$$
2+\pi y/4-\sum_{j=1}^{n}\sqrt{1-(j/y)^2}
-\sqrt{1-(n/y)^2}-\sqrt{1-((n-1)/y)^2}.
$$

It equals (7) in the interior. It is convex since each weight is concave. At the left endpoint it uses a padded zero. At the right endpoint its value is no larger than the next left endpoint value, since the new zero replaces a nonnegative weight among the two subtractions. As $b$ is concave and increasing, it suffices to check at every integer $n\ge2$ that

$$
2+d(n)-\sqrt{2/n-1/n^2}\le\frac52-\frac{9}{10\sqrt n}. \tag{10}
$$

At $n=2$ this says $2+\pi/2-\sqrt3\le 5/2-9/(10\sqrt2)$. For $n\ge3$ use $f$ with $X=n$. On each unit interval $[j,j+1]$ up to $n-1$ the trapezoidal error equals

$$
\frac12\int_j^{j+1}(u-j)(j+1-u)(-f''(u))\,du .
$$

Summed over these intervals it is at most $-f'(n-1)/8$ since $f'(0)=0$. On the final interval bound the integral by $(2/3)\sqrt{2/n}$ and subtract $f(n-1)/2$. Hence

$$
\sqrt n\,\big(d(n)-1/2\big)
\le\frac{1-1/n}{8\sqrt{2-1/n}}+\frac{2\sqrt2}{3}
-\frac12\sqrt{2-1/n}.
$$

The first term is at most $1/(8\sqrt2)$, and
$1/(8\sqrt2)+2\sqrt2/3+9/10 < (3/2)\sqrt{5/3}$.
Since $\sqrt{2-1/n}\ge\sqrt{5/3}$, this proves (10), then (9).

## 5. Returning to the domain

Use the real spectral subspace through energy one on $t\Omega$. Extend functions by zero to $tR$. By approximation with smooth compactly supported functions these extensions are in $H^1_0(tR)$ and their first derivatives vanish almost everywhere off $t\Omega$. By slicing, the transverse identities hold for almost every scaled longitudinal coordinate $\xi$. One may take a common full-measure set for a finite basis. The vector $w(\xi)=B^{1/2}P_l u(\xi,\cdot)$ lies in vector-valued $H^1_0(0,tL)$ and is continuous across changes of section.

Use $G_\delta=G+\delta I$ with $\delta>0$. This is a measurable bounded matrix. There are at most as many selected columns as low box modes by (3). Their parameters are measurable by the hypotheses and their overlaps are integrals of sines over measurable endpoints. Formula (3) gives $M$ without any infinite matrix operations. For each fixed column count the positive square root, inversion of positive definite matrices and positive part are continuous. The formulas glue measurably over the possible counts. Also $0\le G\le 2I$ since $AA^T\le B\le I$ and the matrix inside the positive part is at most $I$.

For every low vector $v$,

$$
|v^T w'|^2\le(v^T K_S v)\|\partial_\xi u\|_{L^2(0,h)}^2
\le(v^T G_\delta v)\|\partial_\xi u\|_{L^2(0,h)}^2 .
$$

This is Cauchy–Schwarz on $S$. Taking $v=G_\delta^{-1}w'$ and using the potential estimate yields

$$
\int w'^T G_\delta^{-1}w'\,d\xi
\le \int_{tR}|\partial_\xi u|^2
\le \int Q(u(\xi,\cdot))\,d\xi
\le \int w^T G_\delta w\,d\xi .
$$

If $w=0$, this forces $\partial_\xi u=0$, hence $u=0$ by the longitudinal Dirichlet condition. The image therefore has the full dimension of the spectral subspace. Section 2 bounds this dimension by $\pi^{-1}\int\operatorname{tr}G_\delta$. In (8) we have $\operatorname{tr}D\le\dim B$ by (3) and contraction of $BU$. Thus we may send $\delta,\epsilon$ to zero in the integrated bound. The section lengths integrate to $t^2|\Omega|$, and the gap counts integrate to $tW$. Using (9) gives (1).

Finally, for $W\le L/5$ the net saving in (1) is at least $tL(d(X)-b(X)/5)>tL/(200\sqrt X)$ by (9). This proves (2), including the endpoint $W=L/5$. The argument uses no high-energy limit.
