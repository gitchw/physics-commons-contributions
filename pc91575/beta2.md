# Independent determinant check at beta two

This argument gives the requested limit for $\beta=2$ directly from [Johansson and Viklund, Theorem 1.4 and (1.25)](https://doi.org/10.1007/s00222-026-01417-5) and the local corner expansion of [Lehman](https://msp.org/pjm/1957/7-3/pjm-v7-n3-p12-p.pdf). It avoids Jack polynomials and the contour comparison of the [main proof](proof.md). The kernel is the exterior version of the half-order kernel studied in [Kristel, Schippers and Staubach](https://link.springer.com/article/10.1007/s00208-025-03210-w). We derive all its required properties here.

## Finite Gram identity

Use the capacity-one exterior map $g$, choosing $\sqrt{g'}=1$ at infinity. Define

$$
K(z,w)=\frac{\sqrt{g'(z)}\sqrt{g'(w)}}{g(z)-g(w)}-\frac1{z-w}
       =\sum_{k,l\ge1} C_{kl} z^{-k} w^{-l}.
$$

The diagonal singularity is removable. The kernel vanishes when either variable is infinity, and is skew-symmetric. In reciprocal coordinates at the joint infinity the difference factors as the reciprocal of $z-w$ times an analytic function vanishing on the diagonal, which justifies the double expansion.

The coefficient of $z^{-k}$ in $\sqrt{g'(z)}/(g(z)-v)$ is a monic polynomial $P_{k-1}(v)$ of degree $k-1$. Expanding first for $|z|>|w|>1$ gives

$$
P_{k-1}(g(w))\sqrt{g'(w)}
=w^{k-1}+\sum_{l\ge1} C_{kl}w^{-l}.
$$

There is radial $L^2$ convergence to the circle since the polynomial stays bounded and $|g'|$ has an integrable power majorant at each corner. The squared Vandermonde divided by $n!$ integrates to the Gram determinant of the monic polynomials, by expanding the two determinants and permuting coordinates. With normalized measure $|dz|/(2\pi)$ this gives the partition function divided by its circle value. Orthogonality of positive and negative powers therefore yields

$$
F_n=\Phi(P^{[n]}C),\qquad \Phi(X)=\log\det(I+XX^*),
$$

where $P^{[n]}$ keeps the first $n$ rows. Only the indicated Hilbert–Schmidt matrices are needed.

For $D_s=\operatorname{diag}(e^{-s(k-1/2)})$, the kernel of $g_s(z)=e^{-s}g(e^s z)$ is $e^s K(e^s z,e^s w)$, with matrix $D_s C D_s$. At **fixed** $s>0$ the matrix is Hilbert–Schmidt, so the finite Gram determinants tend to its full determinant by trace norm continuity of the products. By the fixed analytic curve formula,

$$
\Phi(D_s C D_s)=I^L(g_s(\mathbb T))/24.
\tag{A}
$$

## Comparing the two cutoffs

Write $D_0=I$ and $J(v,b)=\|D_v C D_b\|_2^2$ for nonnegative $v,b$ with $v+b>0$. This is the angular mean of $e^{v+b}|K(e^{v+ix},e^{b+iy})|^2$. We will show

$$
J(s/2,0)-J(s,0)=O(1),\qquad
J(0,s)-J(s,s)=O(1).
\tag{B}
$$

Near a common prevertex let $u=v+|x-t_p|$, $w=b+|y-t_p|$, $R=\max(u,w)$, $r=\min(u,w)$ and $\sigma=\max(0,1-\gamma_p)<1$. For small $v,b$ the absolute value of the $v$ derivative of the integrand is bounded by

$$
C u^{-1}R^{-2}(R/r)^\sigma .
\tag{C}
$$

Indeed the leading corner power and its differentiated expansion give $|g'|\asymp u^{\gamma_p-1}$ and the chord estimate (13) in the main proof. When the two points have separation at least a small fixed multiple of $R$, these estimates give $|K|\le C R^{-1}(R/r)^{\sigma/2}$. The same bound holds on a disk of radius a sufficiently small multiple of $u$ in the first variable, by extension into a slightly larger sector. For smaller separation the scales are comparable. Use a disk about the second point of radius a small multiple of $R$ inside the extended sector. The separated bound on the disk boundary and removability give the bound throughout, with room for a smaller disk around the first point. Cauchy's estimate supplies the factor $1/u$ for the derivative. This proves (C). For points near different prevertices the images are separated and the bound is $C u^{-1-\sigma}w^{-\sigma'}$, with the exponent for the second corner denoted by $\sigma'$. This is integrable in $v,x,y$ uniformly for $0\le b\le s$ on bounded small ranges, since $u=v+|x-t_p|$. Where one variable stays regular omit its singular factor. Compact regular diagonal pieces have bounded derivatives by removability. The same undifferentiated estimates justify the boundary Parseval formula above by dominated convergence for one radius fixed positive.

Integrating (C) in $y$ gives at most $C/u^2$ by splitting at $w=u$. For $b=s$ and $u<s$ one has the sharper $C u^{-1-\sigma}s^{-1+\sigma}$ by integrating only over $w\ge s$. Thus on $s/2\le v\le s$ the integral in $x,y$ is $O(1/v)$, proving the first estimate in (B). For the second, integrate over $0<v<s$. On $u\ge s$ use $\int_s^\infty u^{-2}du=1/s$. On $u<s$ the measure of the slice in $(v,|x-t_p|)$ is at most $u\,du$, giving

$$
C s^{-1+\sigma}\int_0^s u^{-\sigma}\,du=O(1).
$$

This proves (B), including the case of a reentrant corner.

Set $s=1/n$. The scalar inequality

$$
|\mathbf 1_{k\le n}-e^{-2s(k-1/2)}|
 \le C(e^{-s(k-1/2)}-e^{-2s(k-1/2)})
$$

follows by considering $s(k-1/2)$ below and above $1$. Compare $C^*P^{[n]}C$ to $C^*D_s^2 C$ by summing the trace norms of the weighted row outer products. The first estimate of (B) gives trace-norm difference $O(1)$. Next the product difference $D_s C(I-D_s^2)C^* D_s$ is positive with trace $J(s,0)-J(s,s)=O(1)$ by skew symmetry and (B). For positive trace-class products the log determinant of identity plus the product changes by at most their trace-norm distance, by integration on the line segment. Since $X^*X$ and $XX^*$ have the same nonzero eigenvalues, this proves

$$
F_n=\Phi(D_{1/n} C D_{1/n})+O(1).
$$

By (A) and the stated Theorem 1.4 with radius $e^{1/n}$, $F_n/\log n\to\sum_p h(\alpha_p)/12$. The bounded error here is between the original finite determinant and the smooth infinite determinant. The stronger bounded error relative to the leading logarithm follows separately in the main proof.
