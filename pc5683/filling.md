# Filling a polygon for the exponential law

This appendix proves the filling lemma of [Section 2](proof.md) directly. The coordinates, four-point splitting and contraction scheme are due to [Lorent and Peng, Sections 2–5](https://arxiv.org/pdf/2612.47080v1), especially Lemma 4.1 and Theorem 4.4. We specialize the calculation to $p(v)=1-\exp(-v)$, where $p''/(2p')$ is constant. The last part gives an elementary localization and convergence argument for the required affine boundary condition. We claim no priority for the filling theorem.

## 1. Coordinates and splitting

Use $H$, $X$, $F$ from the main proof. Write an arbitrary matrix in $H$ as

$$
N=\begin{pmatrix} z&b\\ b&v\\ bz+\theta&k+b^2/2 \end{pmatrix},
\qquad e=k-F(v),\qquad f=z-p(v)+e/2 .
$$

The physical matrices have $e=f=\theta=0$ and velocity $-b$. Fix a compact interval $I$ about $V_*$ in $(0,\infty)$, and work first with $v$ in a smaller closed interval about $V_*$ in its interior. Write $P=p'(v)=\exp(-v)$ and $\lambda=\sqrt e$. Assume

$$
0<e\ll1,\qquad |f|<\alpha e^{3/2},\qquad |\theta|<\alpha e
$$

with a fixed small $0<\alpha\le1$. The big-O bounds below are uniform in these $v$ and $\alpha$. The final smallness threshold on $e$ may depend on the chosen $\alpha$. We exhibit a two-level binary splitting along rank-one segments whose leaves have errors

$$
0<e'\le e/4,\qquad |f'|<\alpha(e')^{3/2},\qquad \theta'=0 .
\tag{A}
$$

Choose $r,s>0$ by

$$
rs=\frac{7e}{8P},\qquad s-r=-\frac{24 f}{P rs}.
\tag{B}
$$

The prescribed product is positive and the difference is $O(\lambda)$, so the positive roots exist, $r,s=O(\lambda)$ and $r+s$ is bounded below by a positive multiple of $\lambda$. For $T=-r,s$ and $\sigma=\pm1$, define the four leaves by their coordinates

$$
v_T=v+T,\quad b_{\sigma,T}=b+\sigma\sqrt m\,T,\quad z_T=z+mT,\quad
k_T=k+zT+\tfrac12 mT^2-mrs,\quad\theta_{\sigma,T}=0 .
\tag{C}
$$

Here $m>0$ is specified below. For fixed $\sigma$, the difference of the two matrices (at $s$ minus at $-r$) divided by $r+s$ has second column

$$
(\sigma\sqrt m,1,z+m(s-r)+\sigma\sqrt m\,b)^T
$$

and first column $\sigma\sqrt m$ times that column. The convex weights $s/(r+s),r/(r+s)$ at $-r,s$ give mean $T=0$ and mean $T^2=rs$. Thus the mean matrix for this sign equals $N$ with $\theta$ replaced by $\sigma m^{3/2}rs$. These two mean matrices differ only in entry $(3,1)$. They bracket $N$ provided $|\theta|\le m^{3/2}rs$.

## 2. A uniform decrease of the errors

Write $e_T=k_T-F(v+T)$ and $f_T=z_T-p(v+T)+e_T/2$. Choose $m$ by $f_s=f_{-r}$. This equation is affine in $m$. In $(f_s-f_{-r})/(s+r)$ the coefficient of $m$ is exactly $1+(s-r)/4$. The constant term is $-P+O(\lambda)$ by the mean value theorem and $z-p(v)=O(\lambda^2)$. Hence there is a unique $m=P+O(\lambda)>0$ for small $e$. As $m^{3/2}rs/e$ tends uniformly to $7\sqrt P/8$, choose $\alpha$ strictly below half the minimum of $7\sqrt P/8$ on $I$. The bracketing condition then holds for small $e$.

For clarity, the needed Taylor expansions, using $p''=-P$ and $p'''=P$ at $v$, are

$$
\begin{aligned}
e_T&=e-mrs+(z-p(v))T+(m-P)T^2/2+PT^3/6+O(\lambda^4),\\
f_T&=f-mrs/2+(m-P+(z-p(v))/2)T\\
&\qquad +(P/2+(m-P)/4)T^2-PT^3/12+O(\lambda^4).
\end{aligned}
$$

All remainders are uniform by smoothness on $I$. Subtracting the two $f_T$ values and dividing by $s+r$ gives $m-P=-P(s-r)/2+O(\lambda^2)$. In the same convex weights as above, the mean of $T^3$ is $rs(s-r)$. The common value of $f_T$ is consequently

$$
f+\frac{P-m}{4}rs-\frac P{12}rs(s-r)+O(\lambda^4)
=f+\frac P{24}rs(s-r)+O(\lambda^4)=O(\lambda^4).
$$

By (B), $e_T=e/8+O(\lambda^3)$. For sufficiently small $e$ this gives $e/16<e_T<e/4$ and (A), since $|f_T|/(e_T)^{3/2}=O(\lambda)$. Also $|v_T-v|, |b_{\sigma,T}-b|\le C\sqrt e$ for a common constant $C$.

## 3. An open set with arbitrarily fine splittings

Choose $R>0$ so the closed $R$-interval about $V_*$ lies in the smaller interval above. Put $b_*=-W_*$. Define $U$ by the three small-error conditions of Section 1, using a fixed upper threshold $e_0>0$ small enough for all the preceding estimates, and impose

$$
|v-V_*|+2C\sqrt e<R,\qquad |b-b_*|+2C\sqrt e<R .
$$

This is a bounded relatively open set in $H$. It contains the required $Z(V,W,e)$ since there $f=\theta=0$. All four leaves remain in $U$ by (A) and the bound on their increments. Repeating the split sends the maximum leaf energy excess to zero geometrically. Hence the leaves approach, uniformly in distance, the compact set

$$
K=\{X(v,-b): |v-V_*|\le R,\ |b-b_*|\le R\}.
$$

Indeed, use the physical matrix with the same $v,b$ and the error bounds for the other entries.

Let $\mathcal L$ be the union of $U$ and all matrices obtained by finitely many successive convex combinations of pairs with rank-one difference, starting from $U$. It is bounded since it lies in the convex hull of $U$. It is open in $H$ since the whole finite tree can be translated by any sufficiently small common increment in $H$. Every $M\in\mathcal L$ admits a finite splitting tree with all segments in $\mathcal L$ and all leaves arbitrarily close to $K$. To see this, first unfold its defining tree to $U$, then apply the preceding construction to those leaves.

## 4. Realizing a finite splitting to any accuracy

For $M\in\mathcal L$ and $\rho>0$, on the unit square $Q$ we construct $\psi\in C^\infty_c(Q;\mathbb R^3)$ such that

$$
M+D\psi\in\mathcal L\quad\text{everywhere},\qquad
\int_Q\operatorname{dist}(M+D\psi,K)<\rho .
\tag{D}
$$

Consider one split $M=\omega A+(1-\omega)B$ with $A-B=a\otimes n$, $|n|=1$, $0<\omega<1$. Since $A-B\in H$, the first two entries of $a$ are $c n$ for some scalar $c$. Pick a smooth one-periodic function $g$ of mean zero, between $-\omega$ and $1-\omega$, equal to one of those endpoints on open intervals covering all but an arbitrarily small fraction of each period. For instance, mollify the periodic step taking $1-\omega$ on a fraction $\omega$ and $-\omega$ elsewhere using a nonnegative smooth kernel of small support. There is a smooth periodic $G$ with $G''=g$ by integrating twice, choosing the first primitive to have mean zero.

Let $\chi\in C^\infty_c(Q)$ be between zero and one and equal to one in a slightly smaller concentric open square. With $\xi=y\cdot n/\varepsilon$ use

$$
(\psi_1,\psi_2)^T=c\nabla_y(\varepsilon^2\chi(y)G(\xi)),
\qquad
\psi_3=a_3\varepsilon\chi(y)G'(\xi).
$$

Then $D\psi\in H$ exactly by symmetry of the Hessian, and

$$
D\psi=\chi(y)g(\xi)(A-B)+O(\varepsilon)
$$

uniformly for fixed cutoffs. The leading perturbation takes $M$ into $[A,B]$, a compact subset of $\mathcal L$. Thus for small $\varepsilon$ the entire gradient stays in $\mathcal L$ after adding $M$. Where $\chi$ is identically one on a neighborhood and $g$ is on an endpoint plateau, $M+D\psi$ is exactly $A$ or $B$. The uncovered area can be made arbitrarily small. Indeed along each chord parallel to $n$ inside the smaller square it is bounded in length by the transition fraction times the chord length plus $2\varepsilon$, in addition to the discarded outer collar.

Take a finite tree whose leaves have distance $<\rho/2$ from $K$. Apply this procedure recursively on finitely many disjoint open squares compactly inside the open constant regions at each stage, rescaling the perturbation on a square of side $d$ by $d\psi((y-y_0)/d)$ with $y_0$ its lower left corner. Such squares cover all but an arbitrarily small area of any bounded open region, by a sufficiently fine grid. The resulting finite sum is smooth with compact support. Since the tree is finite, the total area missed at all stages can be made arbitrarily small, and the distance to $K$ is uniformly bounded on $\mathcal L$. This proves (D), including the case of a single leaf.

## 5. Passing to the exact inclusion

Let $D$ be the polygon in the lemma. Start with $Y_0(y)=My$, $M\in U$. We use the following consequence of (D). For smooth $Y$ on $\overline D$ with $DY\in\mathcal L$ there, we can add a smooth compactly supported perturbation $w$ with arbitrarily small sup norm, keeping $D(Y+w)$ in $\mathcal L$ and making $\int_D\operatorname{dist}(D(Y+w),K)$ arbitrarily small.

To justify this, use (D) at each matrix in the compact range of $DY$ with a common small $\rho$. Each chosen perturbation works with bound $2\rho$ on a relative neighborhood of its matrix, by compactness of the perturbed range in $\mathcal L$ and the Lipschitz property of distance. More precisely, for a template at $N$ take the neighborhood within distance $\rho$ of $N$ and within half the distance of the template range from $H\setminus\mathcal L$. Even for a matrix field taking values there, its perturbed distance to $K$ is pointwise at most $\rho$ plus the distance for the frozen template. Take a finite subcover. On a sufficiently fine square grid the gradient range on each closed square inside $D$ lies in one of those neighborhoods, by uniform continuity and a Lebesgue number of the cover. Insert the corresponding rescaled perturbation on each such square. Its sup norm tends uniformly to zero with the mesh because only finitely many templates are used. The integral on the squares is at most $2\rho |D|$, and the remainder tends to zero by boundedness and vanishing uncovered area. This proves the consequence.

Construct $Y_{j+1}=Y_j+w_j$ by this rule so that the integral error is $<2^{-j}$ and $\|w_j\|_\infty<2^{-j}$. Further reduce the permitted sup norm to make

$$
\left|\int_D Dw_j:DY_i\right|\le 2^{-j}
\qquad(0\le i\le j).
$$

This is possible by integration by parts, since the bound $\|w_j\|_\infty\int_D|\Delta Y_i|$ involves only finitely many known smooth maps. With $a_j=\|DY_j\|_2^2$ we have, for $m>n$,

$$
\|DY_m-DY_n\|_2^2
=a_m-a_n-2\sum_{j=n}^{m-1}\int_D Dw_j:DY_n
\le a_m-a_n+2^{2-n}.
$$

The bounded sequence $a_n$ converges, since $\liminf_m a_m\ge a_n-2^{2-n}$ for every $n$. Thus the gradients converge strongly in $L^2$. The maps converge uniformly to $Y_\infty$ with the prescribed affine boundary values. Its distributional gradient is that strong limit and belongs to $K$ almost everywhere by the vanishing integral error and closedness of $K$.

Finally extend $Y_\infty-My$ by zero off $D$. Each approximating difference vanishes on the boundary and has Lipschitz constant at most $2\sup_{N\in\mathcal L}|N|$ on the convex polygon. Extension by zero preserves that bound by intersecting a joining segment with the boundary. Uniform convergence preserves it too. This gives the claimed $\phi$ and completes the proof.
