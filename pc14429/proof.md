# A Gaussian component of the adjacency determinant of a random regular graph

## 1. Result

Fix an integer $d\ge3$. Take a uniform simple undirected $d$-regular graph on $[n]$, with $n>d$ and $nd$ even. Write $A$ for its adjacency matrix, $D=\det A$, $L=\log|D|$ and $\epsilon=\operatorname{sgn} D$. Use natural logarithms. In distributional statements about $L$ condition on $D\ne0$. Probabilities and expectations below use this conditioning unless specified otherwise. The sampled edges in (1) are averaged over as well. It costs $O_d(n^{2-d})$ in bounded tests by [Lei, Theorem 1.2](https://arxiv.org/abs/2612.20674v1).

Put

$$
m=2\left\lfloor \tfrac12(\log n)^{1/1000}\right\rfloor,\qquad
s=\sqrt{\log m},\qquad
\phi(u)=(2\pi)^{-1/2}e^{-u^2/2}.
$$

All statements are asymptotic, so take $m\ge 4$. The exponent is chosen to leave slack in the estimates. The bound is asymptotic and no finite threshold in $n$ is claimed.

**Theorem.** There is an explicit random variable $R$ defined in (1) below. For each fixed $0\le\gamma<1/2$ and $0<c_0<C_0<\infty$, uniformly for $c_0m^{-\gamma}\le h\le C_0$ and for each sign $a$,

$$
\sup_{x\in\mathbb R}
\left|
\frac{s}{h}\,\mathbb P\{\epsilon=a,\ x\le L\le x+h\}
-\frac12\,\mathbb E\,\phi\left(\frac{x-R}{s}\right)
\right|\longrightarrow0.
$$

In addition, $((L-R)/s,\epsilon)$ converges in law to an independent standard normal and fair sign. For each fixed $b>1$, the pair $(\epsilon,\{\log_b|D|\})$ converges to a fair sign independent of a uniform variable on $[0,1)$. Braces denote fractional part.

**Consequences involving only the original determinant.** Uniformly over deterministic centers, an interval of fixed length $h$ has $L$-probability at most $(h/\sqrt{2\pi}+o(1))/s$. The bound becomes $(1/\sqrt{2\pi}+o(1))h/s$ throughout the stated range of widths. Taking $h=c_0m^{-\gamma}$ and then sending $c_0$ down to zero gives

$$
\sup_{z\ne0}\mathbb P\{D=z\mid D\ne0\}
=o\left(\frac{(\log n)^{-\gamma/1000}}{\sqrt{\log\log n}}\right)
\qquad (0\le\gamma<1/2).
$$

Every interval of length $o(\sqrt{\log\log n})$ has probability $o(1)$ by covering with unit intervals. In particular no deterministic normalization of the magnitude by multiplication can have a proper limit giving positive mass to $(0,\infty)$. Also

$$
\liminf_{n\to\infty}\frac{\operatorname{Var}(L\mid D\ne0)}{\log\log n}\ \ge\ \frac1{1000}.
$$

We prove the variance assertion without passing moments through a weak limit. The true total scale, a sharp deterministic centering, and a full CLT for $L$ remain open here.

**Random center.** Given the graph, sample $m/2$ independent uniform oriented edges with replacement. Let $Q$ have the corresponding $m$ coordinate vectors as columns in consecutive pairs. Let $J$ exchange the members of each pair, and put $\sigma=\sqrt{d-1}/d$. Define

$$
M=Q^\top A^{-1}Q,\qquad K=(M-J/d)/\sigma,\qquad
U=(I+iK)(I-iK)^{-1},\qquad
P=2^{-m}D\det(I-iK),\qquad R=\log|P|. \tag{1}
$$

Equivalently $2^mP$ is the determinant of the bordered matrix with block rows $(A,Q)$ and $(iQ^\top/\sigma,I+iJ/(d\sigma))$. No shift of $A$ is used. The matrix $U$ is symmetric unitary, and for $F(U)=\det(I+U)$,

$$
D=P F(U),\qquad F(U)/\overline{F(U)}=\det U.
$$

The essential step is to average $U$ by special unitary congruence **with $P$ retained**. The center is correlated with the graph. A CLT after subtracting such a center alone would give no lower bound for the fluctuations of $L$.

### Inputs and scope

The question is stated in [PC-14429](https://openrsi.foundation/openrsi-physics/commons/p/PC-014429/) and in [Vu's survey](https://arxiv.org/abs/2005.02797v1), in the determinant question for $A_{n,d}$. [Huang, McKenzie and Yau, Theorem 1.1](https://arxiv.org/abs/2412.20263v2) and the fixed-energy point process already give the coarse scale. [Lee, Theorem 1.1](https://arxiv.org/abs/2611.09215v1) treats smooth mesoscopic statistics with restricted Fourier support. Neither a smooth-test CLT nor a count at one microscopic scale is used as a determinant CLT.

Throughout, HHW means [He, Huang and Wang, arXiv:2610.08127v2](https://arxiv.org/abs/2610.08127v2). We rely on their stated results as mathematical inputs. The section numbers below refer to v2. Use a fixed compact bulk interval containing zero in its interior and the unscaled adjacency convention. We need the following estimates under the unconditioned graph law.

* Theorem 1.2 and Proposition 2.5 give polynomial accuracy for mixed fourth moments on a uniform ordered star, polynomial rigidity, polylogarithmic delocalization of the rescaled eigenvectors, a star local law and logarithmic tree neighborhoods, outside events of polynomially small probability. We use the local law for a fixed exponent only.
* Lemma 4.1 bounds the number of colorings with a given star profile, explicitly allowing a growing palette. Lemma 4.3 controls changes of mixture entropy under changes of covariance. We detail the growing-dimensional argument below. The qualitative joint Gaussian corollary for fixed tuples would not suffice.
* Lemma 6.2 gives the conditional covariance bound for products of marks at two edges. Proposition 6.4 bounds the normalized trace $g(z)=n^{-1}\operatorname{Tr}(A-zI)^{-1}$ at $z=iy$, uniformly for $1/n\le y\le y_*$ with small fixed $y_{*}$. Specifically for $u$ sufficiently large,

$$
\mathbb P\{|g(iy)|>u\}\le C e^{-cu\log(2+u)}+C n^{-c}.
$$

This includes the error for leaving the good graph event. These bounds do not require a convergence rate in bulk universality.

The proof first develops the finite matrix symmetry, then establishes its accuracy down to zero using a growing-dimensional star estimate. Sections 6–7 analyze the resulting group average. All matrix norms are operator norms unless marked with a subscript $\mathrm F$ for Frobenius norm. Constants may depend on $d$.

## 2. One switch and a compact group

Switch the first two oriented edges $(v_1,v_2),(v_3,v_4)$ to $(v_1,v_4),(v_3,v_2)$ when all sampled endpoints are distinct and induce just the sampled matching. Otherwise keep the whole tuple. This involution preserves the unconditioned law since all graph and oriented-edge tuple pairs have the same weight. The rejection probability is $O_d(m^2/n)$ by bounded degree. In using the identities on nonsingular graphs we can discard either graph being singular at cost $O_d(n^{2-d})$.

In the old endpoint order let $H$ project onto the span of $(e_1-e_3)/\sqrt2,(e_2-e_4)/\sqrt2$ in $\mathbb R^m$. Write $\Pi$ for the transposition of 2 and 4. We have

$$
\Delta=-2JH,\quad J'=\Pi J\Pi=J+\Delta,\quad
C=I-2H/d,\quad S=2\sigma JH,\quad W=C+iS .
$$

Here $JH=HJ$ and $C^2+S^2=I$. The switched adjacency is $A'=A+Q\Delta Q^\top$. In the old order use $J'$ for recentering. The determinant and inverse identities give

$$
B=I+\Delta M=C-SK,\qquad D'/D=\det B,\qquad M'=MB^{-1},
\qquad K'=(CK+S)B^{-1}.
$$

Indeed $M-J'B/d=\sigma(CK+S)$. Thus $I\pm iK'=(C\pm iS)(I\pm iK)B^{-1}$. On the active plane $W$ has eigenvalues $e^{\pm i\theta}$ with $\cos\theta=1-2/d$ and $\sin\theta=2\sigma$. Elsewhere it is the identity. Its determinant is one. In the new tuple order we have exactly

$$
U_{\rm new}=\Pi W U W^\top\Pi^\top,\qquad P_{\rm new}=P. \tag{2}
$$

Write $p=P/|P|$ and endow $(U,R,p)$ with the sum of the operator, absolute and chordal distances. In Sections 3–5 we prove that for every real orthogonal $O$ and every test $f$ bounded by one with Lipschitz constant $B_f$,

$$
\left|\mathbb E f(OUO^\top,R,p)-\mathbb E f(U,R,p)\right|
\le C(1+B_f)m^{-10}. \tag{3}
$$

Complex tests are allowed by taking real and imaginary parts. Equation (2) and (3) imply the same bound for $W$ and its inverse. Indeed real congruence removes $\Pi$ and inversion follows by testing with the inverse action. All these actions are isometries.

Every $V\in SU(m)$ is a product of $O_d(m^2)$ such generators. To see this, diagonalize $JH$ by a real orthogonal matrix and place the two nontrivial phases of $W$ on a chosen coordinate and a spectator coordinate. Conjugating a real plane rotation on two coordinates, one carrying the positive phase and one untouched, supplies a second one-parameter subgroup of their $SU(2)$. The spectator cancels. The two generators are independent since $\sin\theta\ne0$. Their Lie bracket gives a third direction. More explicitly, conjugate the second generator by a small fixed rotation of the first. The three tangents now span the Lie algebra, so the inverse function theorem gives a neighborhood of the identity in bounded word length. Connectedness and compactness of $SU(2)$ give a uniform length bound by taking products of a symmetric neighborhood. Two-coordinate $SU(2)$ eliminations zero the entries below the diagonal, and at most $m-1$ more remove diagonal phases of product one.

Telescoping (3) and averaging with an independent Haar $V\in SU(m)$ therefore yields

$$
\left|\mathbb E f(U,R,p)-\mathbb E f(VUV^\top,R,p)\right|
\le C(1+B_f)m^{-8}. \tag{4}
$$

## 3. A growing number of eigenvectors

Here and in Section 4 we work on graph events of probability $1-O(n^{-c})$. We will prove the following coupling, uniformly for $1\le k\le m^{40}$ real orthonormal eigenvectors of $A$ with $|\lambda_a|\le m^{36}/n$. For one independent uniform oriented edge $(u,v)$ the $2k$ entries

$$
(\sqrt n\,u_a(u),\sqrt n\,u_a(v))_{a=1}^k
$$

can be coupled conditionally on the graph to independent standard normals with Euclidean error at most $m^{-120}$ except with probability $O(m^{-35})$. Here $u_a$ denotes eigenvector $a$. Uniformity means the same estimates on the good event for every choice, with a separate coupling for each choice.

We adapt the entropy argument of HHW Sections 2 and 4. We count with a growing number of coordinates and a subpolynomial palette, and amplify the input to the noise channel. We prove the estimates for this regime explicitly. Throughout these two sections a constant power of $m$ can have an exponent depending on $d$. Indeed $\log n$ is between $m^{1000}$ and $(m+2)^{1000}$.

### 3.1. Entropy from a coloring

Set

$$
\eta=\exp(-m^{850}),\quad \delta=\eta^2,\quad B_0=m^{160},
\quad x_{a,v}=B_0\sqrt n\,u_a(v).
$$

Use independent centered Gaussian noise blocks $\zeta^a$ of covariance

$$
Q_a=\sigma_{\lambda_a}^{-1}\Im(A-\lambda_a-i\eta)^{-1},\quad
\sigma_\lambda=\pi\rho_d(\lambda),\qquad
\rho_d(t)=\frac{d\sqrt{(4(d-1)-t^2)_+}}{2\pi(d^2-t^2)}
$$

on the support of the density, extended by zero outside. Write $\zeta$ for all blocks. The coordinate means are bounded by a power of $m$ by delocalization, and $\delta I\le \operatorname{Cov}(\zeta)\le\delta^{-1}I$ by the spectral theorem. For a uniform vertex with its $d$ neighbors in uniform random order write $S_*$ for this ordered star and $e$ for its first oriented edge. Differential entropies of restrictions average over the random star and noise **before** taking entropy. We claim

$$
h((x+\zeta)_{S_*})-\tfrac d2 h((x+\zeta)_e)
\ge n^{-1}h(\zeta)-O(\delta^{1/2}). \tag{5}
$$

Here are the dimension estimates for (5). Quantize each coordinate on a grid of step $\delta^4$, clipping the integer labels to $[-\lfloor\delta^{-5}\rfloor,\lfloor\delta^{-5}\rfloor-1]$. The number of vertex colors is $q\le(2\delta^{-5})^k$ and $q^{d+1}=\exp(O_d(m^{890}))=n^{o(1)}$. Let $\xi$ be the coloring and $\widehat p_S,\widehat p_e$ its empirical star and edge profiles. Use HHW Lemma 4.1 with deviation $n\delta$, taking a union bound over the possible $k$. There are at most $(n+1)^{q^{d+1}}$ profiles, and the coloring count for a profile has logarithm at most $n(H(\widehat p_S)-\tfrac d2H(\widehat p_e))+C_d q^{d+1}\log(n+1)+n\delta$. Conditioning on the profile gives

$$
n^{-1}H(\xi)\le \mathbb E[H(\widehat p_S)-\tfrac d2 H(\widehat p_e)]+O(\delta).
$$

Here $H$ is discrete entropy. The untruncated grid entropy in dimension $\ell$ exceeds differential entropy minus $4\ell\log\delta$ by a nonnegative amount. For a Gaussian mixture as above that amount is at most $2^\ell\ell\delta^7$. Indeed Jensen's inequality on each cell and symmetrization bound the gap by $1/(2\delta^{4\ell})$ times the integral over $[-\delta^4,\delta^4]^\ell$ of the two relative entropies between the law and its translate by $y$. Their sum is at most $|y|^2/\delta$ by mixture convexity. Clipping loses at most $C\ell\delta^{-5}e^{-c/\delta}$ by summing one-coordinate conditional entropies. For instance the probability of a far cell of index $j$ is at most $C\delta^{7/2}\exp(-c j^2\delta^9)$ for $|j|\ge\lfloor\delta^{-5}\rfloor-1$. Sum the square roots of these bounds, using $-p\log p\le C\sqrt p$. Use only the lower grid bound and clipping loss in dimension $kn$, and both bounds in dimensions $(d+1)k$ and $2k$.

Passing to expected profiles increases star entropy. The edge entropy increase is $O(\delta^{1/2})$. To see this, soften each grid transition by linear interpolation over distance $\delta^7$ on either side, and use products of the resulting weights. The expected $\ell^1$ change is $O(k\delta^{3/2})$ by the one-coordinate density bound $C\delta^{-1/2}$ and the number of boundaries. Each softened edge frequency has squared gradient at most $Ck/(n\delta^{14})$ since a coordinate occurs on only $2d$ oriented edges. Gaussian Poincaré bounds its variance by $Ck/(n\delta^{15})$. Summing standard deviations over $q^2$ cells gives $n^{-1/2+o(1)}$. Thus the expected total variation from the mean is $O(\delta)$, and the entropy difference is bounded by binary entropy of the mean distance plus that distance times $\log(q^2)$, by coupling. Substitution gives (5) since the grid dimensions satisfy $(d+1)k-(d/2)2k=k$.

### 3.2. Comparison to Gaussian stars

Write $X$ for the star array of rescaled eigenvectors before multiplication by $B_0$. Its $a$-th block lies on the hyperplane with normal $(-\lambda_a,1,\ldots,1)$. Let $Z$ be a centered Gaussian on the product of these hyperplanes, independent of $X$, with the same covariance. Distinct blocks are uncorrelated, and each has diagonal one, root-neighbor entry $\lambda_a/d$ and distinct neighbor entry $(\lambda_a^2-d)/(d(d-1))$. These identities follow by orthogonality, averaging on an edge and summing the neighbor coordinates. The eigenvalues of the covariance on its support are bounded above and below by positive constants. Let $\mathcal F$ be intrinsic star entropy minus $d/2$ times edge entropy. Put $s_0=B_0^2/(1+B_0^2)$. We show

$$
\mathcal F(Z)-\mathcal F(\sqrt{s_0}X+\sqrt{1-s_0}Z)
\le \exp(-c m^{850}). \tag{6}
$$

For clarity, HHW's fixed-exponent star local law suffices at our height. Use it first at $y_0=n^{-1/4}$ on a slightly larger compact bulk interval, uniformly on the same good roots. Convolve the imaginary part in energy with the Poisson kernel of height $\eta-y_0$. This gives the imaginary part at $\eta$ by the spectral theorem and the Poisson semigroup identity. Outside the larger interval the kernel costs $O(\eta)$ and the absolute energy integral of an imaginary resolvent entry at height $y_0$ is at most $\pi$ by Cauchy–Schwarz for spectral measures, also on the tree. The tree values on a star divided by $\sigma_{\lambda_a}$ at height $\eta$ agree with the covariance just given to $O(\eta)$ by the bulk tree formula (HHW Section 4, covariance comparison). Consequently on each good star the covariance of the tangential noise is within $O(n^{-1/128}+\eta)$ in operator norm of that of $Z$, and the same estimate holds on the edge. The variance in the unit normal direction of block $a$ is at most $\eta/(\sigma_{\lambda_a}(d+\lambda_a^2))$ since

$$
(A-\lambda_a)\Im(A-\lambda_a-i\eta)^{-1}(A-\lambda_a)\le\eta I .
$$

At most $n^{1/2}$ roots are exceptional. Restricting a mixture to the good roots, or restoring them to the full mixture afterwards, changes the entropies in question by $O(n^{-1/2}(k|\log\delta|+\log n))$. This follows by conditioning on the good-root indicator, since all component entropies on the relevant spaces are $O_d(k(1+|\log\delta|))$ in absolute value and mixing adds at most $\log(nd!)$. On good roots, replacement of covariance on the tangent space and edge costs $O_d(k(n^{-1/128}+\eta))$ by HHW Lemma 4.3, whose bound is dimension times operator error divided by twice the lower covariance bound.

Upper bound the noisy star entropy by the sum of tangent and normal entropies, using the Gaussian entropy maximum in each normal coordinate. The signal has zero normal projection. Equation (5) now gives

$$
\mathcal F(B_0 X+Z)\ge
\frac{h(\zeta)}n
-\frac12\sum_a\log\frac{2\pi e\eta}{\sigma_{\lambda_a}(d+\lambda_a^2)}
-O(e^{-c m^{850}}).
$$

By the Gaussian entropy formula, the contribution of block $a$ to $h(\zeta)/n$ is

$$
\tfrac12\log(2\pi e\eta/\sigma_{\lambda_a})-L_d(\lambda_a)
+O(n^{-c_1}/\eta+(\log n)/n+\eta),
\qquad L_d(v)=\int \rho_d(t)\log|t-v|\,dt.
$$

Indeed polynomial rigidity with exponent $c_1>0$ applies to the logarithm at height $\eta$ with Lipschitz constant $\eta^{-1}$. Summing by quantiles costs at most its total variation divided by $n$, with the top eigenvalue handled separately. Removing the height in the integral costs $O(\eta)$ by scaling the integrable function $\log(1+u^{-2})$. This derives the estimate at the varying height. By HHW Lemma 2.3 the remaining sum $\sum_a(\frac12\log(d+\lambda_a^2)-L_d(\lambda_a))$ equals $\mathcal F(Z)$. Dilation cancels in $\mathcal F$ by the dimensions $dk$ and $2k$. This proves (6).

## 4. From entropy to the coupling

We give the stability argument since a qualitative compactness assertion would lose the rate. Use the whitening coordinates of HHW Section 2. Let $e_1,\ldots,e_d$ now denote unit regular simplex vectors in $\mathbb R^{d-1}$ with mutual product $-1/(d-1)$ and sum zero. Write $y=(x,z)$ with $x\in\mathbb R^k$ and $z$ a list of $k$ vectors in $\mathbb R^{d-1}$. Define $T_i z=(e_i\cdot z_a)_a$, $P_i y=(x,T_i z)$, $c_a=\lambda_a/d$, $r_a=\sqrt{1-c_a^2}$. In these coordinates the star has root $x_a$ and neighbor $i$ equal to $c_a x_a+r_a(T_i z)_a$. This linear parametrization has bounded norm and bounded inverse on its image. Let $Y$ be the parameter for $X$. It has mean zero, covariance identity, and

$$
\mathbb E|Y|^4\le C_d k^2
$$

by the fourth moment input and Cauchy–Schwarz. The Gaussian $Z$ corresponds to a standard Gaussian $G$ in dimension $dk$.

For $Y_s=\sqrt s\,Y+\sqrt{1-s}\,G$ write $p_s$ for its Lebesgue density and $p_{s,i}$ for the density of $P_iY_s$. In this section $s$ is a smoothing parameter only. Let $I$ denote Fisher information relative to standard Gaussian measure. The entropy deficit at parameter $s$ is relative entropy of $Y_s$ minus $d/2$ times relative entropy of its first projection, by covariance matching. Its derivative with respect to $s$ equals

$$
\frac1{2s}\left(I(p_s)-\tfrac12\sum_i I(p_{s,i})\right).
$$

This follows from Gaussian heat flow with drift (or differentiation and integration by parts in the Gaussian mixtures). The deficit tends to zero at $s=0$. The bracket dominates a positive constant times

$$
\sum_i\int p_s(y)
\left|P_i\nabla\log p_s(y)-\nabla\log p_{s,i}(P_i y)\right|^2dy. \tag{7}
$$

Here the Gaussian reference scores cancel. For detail, in the $a$-th root-neighbor plane let $w,v$ represent the root and actual neighbor linear forms, with inner product $c_a$. The vectors
$u_\pm=(w+v)/(2\sqrt{1+c_a})\pm(w-v)/(2\sqrt{1-c_a})$
are orthonormal and exchanged by edge reversal. Give them weights $(r_a-1+2/d)/(2r_a)$ and $(r_a+1-2/d)/(2r_a)$ respectively. Summed over neighbors and blocks the weighted rank-one projections give the identity, by $\sum_i e_i=0$ and $\sum_i e_i e_i^\top=dI/(d-1)$. The weights are bounded below, and sum to one in each plane. Projection of the score followed by conditional expectation gives the marginal score. Subtract the squared marginal scores using conditional variance. Their two expectations in these directions coincide by edge reversal, giving (7). This is the frame argument of HHW, with constants uniform in $k$.

Integrate over $[1-3B_0^{-2},1-2B_0^{-2}]$, below $s_0$. By (6) and nonnegativity there is a parameter there for which (7) is at most $e^{-c m^{850}}$, with a possibly smaller $c$. Freeze it and abbreviate $X'=Y_s$, $p=p_s$, $W=\nabla\log p$, and $(f,g)=\nabla\log p_{s,i}$ in root and transverse coordinates. The latter functions do not depend on $i$.

### 4.1. An affine score on a ball

Let $R_0=m^{180}$. On $|y|\le 10R_0$, the density is at least $\exp(-C_d m^{680})$. Indeed at least half the unsmoothed mass has norm at most $\sqrt{2dk}$, and the Gaussian variance is between $2m^{-320}$ and $3m^{-320}$. The scores and their first two derivatives on this ball and the projected balls are bounded by powers of $m$. To see this, every component mean has polynomial norm by delocalization, and derivatives of the mixture divided by its density are posterior averages of derivatives of Gaussian densities divided by those densities. The same bounds hold for logarithmic derivatives through order three.

It follows from the small integral in (7) that on $|y|\le 8R_0$ we have, in value and first derivative,

$$
P_i W(y)=(f(x,T_i z),g(x,T_i z))+O(m^{-10000}). \tag{8}
$$

In fact each fixed inverse power is possible. A discrepancy larger than such a power in value persists at half size on a ball of inverse polynomial radius by the derivative bound. That ball has volume at least $\exp(-C_d m^{40}\log m)$ with a constant depending on the power. This contradicts (7) and the density lower bound. First derivatives follow by finite differences using the second derivative bound, first taking the value error sufficiently small on the ball of radius $9R_0$. Polynomial dimension factors can be absorbed throughout.

Here are details of the constraints imposed by (8).

1. For $i\ne j$, the two prescriptions for the root score agree up to this error. The pair $(T_i z,T_j z)$ has a right inverse of norm at most $\sqrt2$ because $|e_i\cdot e_j|\le1/2$. Set the pair to $(t,0)$. Thus $f(x,t)$ equals $f(x,0)$ to arbitrary inverse polynomial accuracy in value and first derivatives for $|x|,|t|\le 3R_0$.
2. Reversal on the projected variables acts blockwise by the orthogonal involution with rows $(c_a,r_a)$ and $(r_a,-c_a)$. It differs from the swap by $O(m^{36}/n)$. The marginal density is invariant under it, so its score is equivariant. Using the polynomial derivative bounds, $g(x,t)$ equals $f(t,0)$ with the same accuracy for $|x|,|t|\le2R_0$.
3. Put $b(t)=f(t,0)$. The transverse score projected by $T_i$ thus equals $b(T_i z)$ up to the stated errors. Differentiate along $T_j^\top$ and compare to the transposed derivative with $i,j$ exchanged. Symmetry of the Hessian of $\log p$ gives

$$
(e_i\cdot e_j)\,[Db(T_i z)-Db(T_j z)^\top]=O(m^{-9000}).
$$

Take $x=0$, $T_i z=t,T_j z=0$ and also $t=0$. Since the inner product is nonzero, $Db(t)$ is uniformly close to $Db(0)$ for $|t|\le R_0$. Integrate and use the simplex frame to reconstruct the transverse score from its projections.

In particular for some matrix $B$ and vector $a$, $W(y)=a+By+O(m^{-8000})$ on $|y|\le R_0$. This reasoning uses $d\ge3$ and no dimension-dependent compactness theorem.

### 4.2. Fixing the covariance and removing the noise

Let $\chi$ be a smooth cutoff equal to one on the half ball, zero outside radius $R_0$, with gradient $O(1/R_0)$. Set $v=(1,X'^\top)^\top$. We have $\mathbb E vv^\top=I$ and $\mathbb E|X'|^4=O(m^{80})$. Hence $\|\mathbb E[\chi vv^\top]-I\|=O(m^{-280})$. Integration by parts gives

$$
\mathbb E[\chi W(X')v^\top]=-[0,\ I]\mathbb E\chi-\mathbb E[(\nabla\chi)v^\top].
$$

The last term has norm $O(m^{-280})$ or smaller by the same tail bound. Substitution and inversion yield $\|[a,\ B]-[0,-I]\|=O(m^{-280})$. On $|y|\le m^{60}$, integration along rays shows that $\log p$ differs from $-|y|^2/2$ plus a constant by $O(m^{-160})$. Both $X'$ and the standard Gaussian put only $O(m^{-160})$ mass outside this smaller ball by fourth moments. Normalizing on the ball proves a total variation bound $O(m^{-160})$.

Couple the smoothed vector to a standard Gaussian by maximal coupling and restore the joint law with $Y$. Since $\mathbb E|Y_s-Y|^2\le C k B_0^{-2}=O(m^{-280})$, the coupling error exceeds any fixed positive multiple of $m^{-120}$ with probability $O(m^{-40})$. Pass to the root and first neighbor. Replacing $(c_a,r_a)$ by $(0,1)$ in the Gaussian representation adds mean square $O(k(m^{36}/n)^2)$. This proves the coupling claimed at the start of Section 3.

## 5. Orthogonal invariance at the pole

We prove (3). Set $T=m^{36}$, $x_j=n\lambda_j$, $y_j=\sqrt n\,Q^\top u_j$ and use the orthonormal eigenbasis with first vector constant. Then $M=\sum_j y_jy_j^\top/x_j$. Work on the good graph events above and require

$$
|g(i/n)|+|g(iT/n)|\le m^{1/4}.
$$

The extra failure probability decays faster than every inverse power of $m$ by Section 1. Since $\Im g(iu/n)=\sum_j u/(x_j^2+u^2)$, we have

$$
\#\{|x_j|\le T\}\le 2Tm^{1/4}\le m^{40},\quad
r:=\#\{|x_j|<1\}\le 2m^{1/4},\qquad
\sum_{|x_j|>T}x_j^{-2}\le 2m^{1/4}/T. \tag{9}
$$

### 5.1. The exterior sum

Write $\mathbb E_e$ for conditional expectation over the tuple. For $j\ne1$ we have $\mathbb E_e y_j y_j^\top=I+(\lambda_j/d)J$, including possible repeated endpoints. For $j=1$ this is the all-ones matrix. Thus with $\kappa=\sum_{|x_j|>T}1/x_j$,

$$
\mathbb E_e\sum_{|x_j|>T}y_jy_j^\top/x_j
=\kappa I+J/d+O_d((m^{40}+m)/n).
$$

Also $|\kappa|\le C m^{1/4}$ by comparison with $\Re g(iT/n)$, since on the exterior the error per term is at most $T/x_j^2$, and on the interior the real part per term is at most $1/T$.

The difference between the exterior sum and its conditional mean has operator norm at most $m^{-11}$ except with probability $O(m^{-11})$. We give the error estimates. Use a fixed smooth cutoff $\psi$ equal to one near zero and supported inside the bulk. For the part with $\psi$, the conditional variance per entry is at most

$$
C\sum_{|x_j|>T} x_j^{-2}
+C n^{-\chi_0}\left(\sum_{|x_j|>T,\ \lambda_j\in\operatorname{supp}\psi}|x_j|^{-1}\right)^2
$$

by HHW Lemma 6.2 with some $\chi_0>0$. Each entry involves at most two sampled edges. The last sum is $O(n^\varepsilon)$ for any sufficiently small fixed $\varepsilon>0$ on the mesoscopic density event of HHW Proposition 2.5. Indeed there are $O(n^\varepsilon)$ points within $|x_j|\le n^\varepsilon$, and dyadic shells beyond that contribute $O(1)$ each. Choose $2\varepsilon<\chi_0$. For the other part use the smooth function $(1-\psi(t))/t$ on $[-d,d]$. Approximate it by a polynomial of degree $\lfloor\log_{d-1}(n)/16\rfloor$ with uniform error $O((\log n)^{-2})$ by truncating the cosine series after $t=d\cos u$ and integrating by parts. On tree neighborhoods of this radius and with the sampled edges farther apart than this radius, the corresponding polynomial entries are deterministic walk counts combined with the polynomial coefficients. The exception probability for each entry is polynomially small by HHW Proposition 2.5 and bounded degree. All entries are bounded by the uniform polynomial norm. Thus the exterior centered squared Frobenius norm has expectation $O(m^2 m^{1/4}/T)=O(m^{-33.75})$. Markov's inequality gives the claimed error.

### 5.2. Keeping arbitrarily small denominators

Use Sections 3–4 independently on each sampled edge for the modes with $|x_j|\le T$, extending the coupling to full edge choices by conditioning on their marks. If there are no such modes, use empty matrices. The matrix $Y$ of these columns $y_j$ can be coupled to a matrix $Z$ of independent real standard normals with $\|Y-Z\|_{\mathrm F}\le m^{-119}$ except with probability $O(m^{-34})$. Compare $K$ to the conditionally orthogonally invariant matrix

$$
K_*=\sigma^{-1}\left(\kappa I+\sum_{|x_j|\le T} Z_j Z_j^\top/x_j\right).
$$

Keep $D$ unchanged and define $U_*,P_*,R_*,p_*$ by (1) with this matrix. The joint law of these variables given the graph is invariant under real orthogonal congruence on the first coordinate alone.

With failure probability $O(m^{-20})$, $\|Z\|_{\mathrm F}\le m^{23}$ and the submatrix $Z_0$ of the $r$ columns with $|x_j|<1$ has least singular value at least $\sqrt m/2$ if $r>0$. The first bound follows from the Gaussian square norm exponential moment. For the second, for each fixed unit vector the squared image norm is chi-square with $m$ degrees of freedom, so the norm lies between $0.8\sqrt m$ and $1.2\sqrt m$ except with probability $O(e^{-cm})$. A $1/8$-net of size at most $17^r$ and the triangle inequality first bound the operator norm by $1.2\sqrt m/(1-1/8)$ and then give the lower bound.

Set $B=I+(Y_0-Z_0)Z_0^\dagger$, where the dagger is the left pseudoinverse and $B=I$ for $r=0$. Then $BZ_0=Y_0$ and $\|B-I\|\le C m^{-119}$. Crucially,

$$
K=BK_*B^\top+E,\qquad \|E\|\le C m^{-11}. \tag{10}
$$

The terms with $|x_j|<1$ match exactly under the congruence. The remaining diagonal weights have norm at most one, the change caused by $Y-Z$ there is $O(m^{23-119})$, and the change caused by $B-I$ on this part and the scalar term is $O_d(m^{46-119})$. The exterior estimate completes (10).

For any real symmetric $K_*$ the resolvent $(I-iK_*)^{-1}$ has norm at most one. Factor

$$
I-iK=B(I-iK_*+H)B^\top,\qquad H=B^{-1}(I-iE)B^{-\top}-I,\quad \|H\|=O(m^{-11}).
$$

The inverse identity and $U=2(I-iK)^{-1}-I$ give $\|U-U_*\|=O(m^{-11})$. Moreover $P/P_*=\det(B)^2\det(I+(I-iK_*)^{-1}H)$ has a logarithm of modulus $O(m^{-10})$ by the trace series for $\log(I+X)$ at $\|X\|<1/2$. Thus $|R-R_*|+|p-p_*|=O(m^{-10})$. All failures together cost $O(m^{-11})$ in bounded tests. Comparing twice to the invariant law proves (3), with no cutoff on the least nonzero eigenvalue.

## 6. The special unitary average

Set $\widehat U=VUV^\top$ as in (4), conditioning here on $(U,R,p)$. Its law is the invariant probability on symmetric unitaries of determinant $p^{-2}$. Indeed the real and imaginary parts of any symmetric unitary are commuting real symmetric matrices. Simultaneous diagonalization and square roots give a factorization $TT^\top$ with $T$ unitary. A real reflection on the right switches the choice of determinant of $T$, so the special unitary action is transitive at fixed determinant. Uniqueness follows by Haar averaging.

### 6.1. A product representation with the phase constraint

We give a derivation to specify exactly what is being averaged. Start with the unrestricted law $U_j=TT^\top$ for Haar unitary $T$ of size $j$. Write

$$
U_j=\begin{pmatrix}A&b\\ b^\top&z_j\end{pmatrix},\qquad
U_{j-1}=A-bb^\top/(1+z_j).
$$

The Schur complement is symmetric unitary. Indeed applying $U_j$ to $(v,-b^\top v/(1+z_j))$ gives first block $U_{j-1}v$ and negates the last coordinate, proving norm preservation. Congruences on the first $j-1$ coordinates imply by uniqueness that $U_{j-1}$ has the unrestricted law independent of $z_j$. Also $F(U_j)=(1+z_j)F(U_{j-1})$.

For $j\ge2$, $z_j$ is rotation invariant with $|z_j|^2$ of beta law $(1,(j-1)/2)$. To check, the last row of $T$ has the law of a vector of independent standard complex Gaussians divided by its norm. With $\mathbb E|g_l|^2=1$, the $2k$-th absolute moment of $\sum_{l=1}^j g_l^2$ equals $(k!)^2$ times the coefficient of $x^k$ in $(\sum_{r\ge0}\binom{2r}{r}x^r)^j$, hence $4^k k!(j/2)_k$ with rising factorials. Divide by the independent radial moment $(j)_{2k}$ to get $k!/((j+1)/2)_k$, which determines the law on $[0,1]$. The last scalar $z_1$ is uniform on the circle. Thus no pivot equals $-1$ almost surely.

For $j\ge2$ put $a_j+i b_j=\log(1+z_j)$ with principal argument. Define $A_m=\sum_{j=2}^m a_j$, $B_m=\sum_{j=2}^m b_j$. Since $F/\bar F=\det U_m$, the determinant is $z_1 e^{2iB_m}$. Conditional on determinant $e^{2i\alpha}$, the $z_j$ for $j\ge2$ are still independent with their original laws, and $z_1=e^{2i(\alpha-B_m)}$. This disintegration works at **every** phase. For continuous tests of the product $F$ the formula is continuous in the phase, and so is Haar averaging on the fiber, by a continuous local choice of a scalar rotation. Equality almost everywhere therefore extends everywhere. The same reasoning holds for the joint law of $F$ and the last scalar Schur complement $z_1$ by using the following observation. At a fixed phase all required pivots are nonzero almost surely in the sense $1+z_j\ne0$. The relevant principal minors of $I+U_m$ are real analytic functions of the acting special unitary and are not identically zero, as seen by choosing a scalar unitary in the fiber different from $-I$. Their zero sets have Haar measure zero, so dominated convergence gives continuity for bounded continuous tests of the pivots.

Choose $\alpha$ with $p=e^{-i\alpha}$. We obtain

$$
\log|F(\widehat U)|= A_m+\log(2|\cos(\alpha-B_m)|),\qquad
p\,F(\widehat U)/|F(\widehat U)|=\operatorname{sgn}\cos(\alpha-B_m). \tag{11}
$$

In particular the last factor is a sign. Replacing the special unitary average by an unrestricted one would lose this identity.

### 6.2. A uniform cutoff estimate

We have uniformly in the phase

$$
\mathbb P\{s_{\min}(I+\widehat U)\le 3m^{-5}\}\le C m^{-2}. \tag{12}
$$

Indeed $b_3$ has bounded density because $z_3$ is uniform on the disk and the radial range of $1+z_3$ is at most two. Thus $B_m$ modulo $\pi$ has bounded density. The first diagonal entry of $(I+\widehat U)^{-1}$ is $1/(1+z_1)$ by elimination, and has absolute tail $O(1/t)$ above $t\ge1$. The same holds for its quadratic form in any fixed real unit vector by special orthogonal invariance. Polarization using the coordinate vectors and their normalized pair sums, followed by a union bound, controls all entries at threshold $c m^4$ with failure $O(m^{-2})$. Taking $c$ small gives (12) by the operator norm bound by $m$ times the maximum entry.

Transfer (12) to $U$ with threshold $2m^{-5}$ using (4) and a linear cutoff between the two thresholds. Fix $\gamma<\beta<1/2$. For $|t|\le m^\beta$ and $l=0,1$ we may consequently use (4) for the tests

$$
e^{it(R+\log|F(U)|)}
\left(p\,F(U)/|F(U)|\right)^l, \tag{13}
$$

also with $R$ omitted, at total error $O(m^{-2+\beta})$. To verify this multiply by a cutoff from zero to one as the least singular value rises from $m^{-5}$ to $2m^{-5}$. For matrices within distance $m^{-5}/2$ of each other with both least singular values at least $m^{-5}$, the segment keeps at least half that gap. Along it the logarithmic derivative of the determinant has norm at most $2m^6$. Larger distances cost at most $4m^5$ times the distance for bounded tests. The cutoff handles crossings below its lower endpoint. Thus the Lipschitz cost is $O((1+|t|)m^6)$, as required.

## 7. Fluctuations, signs and local probabilities

For the independent variables of Section 6, the logarithmic series and rotational invariance give zero means, zero cross covariance, and

$$
\mathbb E a_j^2=\mathbb E b_j^2
=\tfrac12\sum_{r\ge1}\mathbb E|z_j|^{2r}/r^2
=1/(j+1)+O(j^{-2}).
$$

The third absolute moments are $O(j^{-3/2})$. On $|z_j|\le1/2$ this follows from the beta moments. On the complement the disk density $(j-1)(1-|z|^2)^{(j-3)/2}/(2\pi)$ is exponentially small for large $j$ and the log singularity is integrable to every fixed power. The finitely many small indices also have finite log moments by the radial bound $|\log|1+z||\le \log 2+|\log(1-|z|)|$.

It follows that

$$
(A_m/s,\ B_m\bmod 2\pi)\ \Longrightarrow\ (G,\Theta)
$$

with $G$ standard normal independent of a uniform angle $\Theta$. Indeed for fixed real $u$ and integer $q$, expand the characteristic function of $u a_j/s+q b_j$ to order two. At $q=0$ the product tends to $e^{-u^2/2}$ by the variance sum and summable third moments. For $q\ne0$ the absolute values are at most $1-c_q/j$ for large $j$, so the product vanishes. These Fourier tests determine the joint limit by tightness. The same argument at any fixed nonzero frequency in $A_m$ without scaling gives vanishing for every angular mode.

By (11) the conditional characteristic functions of $\log|F(\widehat U)|/s$ with sign power $l$ tend at $u$ to $\mathbf{1}_{l=0}e^{-u^2/2}$, uniformly in $\alpha$. The logarithm of the cosine divided by $s$ vanishes in probability by the bounded angular density. The sign discontinuities have zero limiting mass. Uniformity follows by taking a convergent subsequence of any purported bad sequence of phases on the circle.

We need a bound away from zero frequency for the local result. For $|t|\le m^\beta$,

$$
\left|\mathbb E\left[e^{it\log|F(\widehat U)|}
\left(p\,F(\widehat U)/|F(\widehat U)|\right)^l\mid U,R,p\right]\right|
\le e^{-c t^2\log m}. \tag{14}
$$

Here are details. Condition on all angles $b_j$, so both the cosine term and sign are fixed. It suffices to multiply the expectations of $|\mathbb E[e^{it a_j}\mid b_j]|$. For large $j$ the joint Lebesgue density of $(a,b)=(a_j,b_j)$ on $|b|<\pi/2$ (zero elsewhere) is

$$
\frac{j-1}{2\pi}\, e^{2a}
\left(1-|e^{a+ib}-1|^2\right)_+^{(j-3)/2}.
$$

For $|b|\le j^{-1/2}$ and $|a|\le 2j^{-1/2}$ it is at least $c j$, while the marginal density of $b$ is at most $C\sqrt j$. For the upper bound use $|e^{a+ib}-1|\ge|e^a-1|$ and integrate with $r=e^a$ from zero to two, bounding the power by $e^{-cj(r-1)^2}$. Thus with probability at least $c$ over $b$, the conditional law gives mass at least $c$ to each of $[-2,-1]/\sqrt j$ and $[1,2]/\sqrt j$. For independent conditional copies $a,a'$ use $1-|\mathbb E[e^{it a}\mid b]|^2=\mathbb E[1-\cos(t(a-a'))\mid b]$. On the two separated intervals this costs at least $c t^2/j$ for $|t|\le\sqrt j/4$. Averaging gives a factor at most $1-c t^2/j$. Multiply over $m^\nu\le j\le m$ with $2\beta<\nu<1$ fixed to prove (14), with $c$ allowed to depend on $\beta,\nu$.

### 7.1. Returning to the graph

Taking $R$ out of (13) proves the asserted random-center limit by (11) and the small-frequency limit. With $R$ included, (14) and the transfer error give vanishing of every fixed nonzero Fourier mode of $L$ with either sign power. The signed zero mode tends to zero by (11). This gives the joint sign and fractional-part assertion by the circle Fourier criterion.

For any $f\in C_c^\infty(\mathbb R)$, Fourier inversion with $\widehat f(t)=\int f(v)e^{-itv}\,dv$ gives, uniformly in $x$ and the stated widths $h$,

$$
\frac{s}{h}\,\mathbb E[\epsilon^l f((L-x)/h)]
=\mathbf{1}_{l=0}\left(\int f\right)\mathbb E\,\phi((x-R)/s)+o(1). \tag{15}
$$

Indeed the inversion integral uses $s\,\widehat f(ht)e^{-itx}/(2\pi)$ times the sign-weighted characteristic function. Frequencies $|t|>m^\beta$ cost at most $C_N(s/h)(h m^\beta)^{-N}=o(1)$ for sufficiently large fixed $N$, since $\beta>\gamma$. On the rest use (13), whose integrated error is $O(s m^{-2+2\beta})=o(1)$. Substitute $u=st$. The factor $e^{iu(R-x)/s}$ has modulus one. The remaining conditional transform differs from $\mathbf{1}_{l=0}e^{-u^2/2}$ by a term tending to zero uniformly in phase at fixed $u$ and dominated by $e^{-cu^2}+e^{-u^2/2}$ by (14). Dominated convergence and $\widehat f(hu/s)\to\int f$ give (15), without any tightness assumption on $R/s$. Combine the two powers for each sign and sandwich the indicator of $[0,1]$ between smooth functions whose integral gap is arbitrarily small. This proves the local formula, including endpoints.

Finally for each fixed $u\ne0$, the same small-frequency calculation gives

$$
|\mathbb E e^{iu L/s}|\le e^{-u^2/2}+o(1).
$$

In fact if $(L-c_n)/a_n$ has a proper weak limit for deterministic $c_n$ and $a_n>0$, its limit is independent of the limiting sign and fractional part in the joint convergence. The interval bound forces $\liminf a_n/s>0$ by tightness. For the joint characteristic functions, every nonzero fractional-part frequency stays bounded away from zero after adding a fixed frequency divided by $a_n$, so (14) applies. For the zero fractional-part frequency with one sign power, the small-frequency limit applies along any subsequence where $s/a_n$ converges. The conditional transforms in (11) have the same limits for convergent sequences of scaled frequencies by tightness and the phase subsequence argument. Hence all the mixed modes required for independence vanish.

Returning to the variance bound, after centering at the conditional mean, the real part is at least $1-u^2\operatorname{Var}(L\mid D\ne0)/(2s^2)$ by the cosine inequality. Take the lower limit in $n$ and then $u\to0$. Since $s^2\sim(\log\log n)/1000$, this proves the variance bound.

### 7.2. Interpretation

For context the leading log magnitude is $n L_d(0)$, where $L_d(0)=((d-1)\log(d-1)-(d-2)\log d)/2$ by HHW Lemma 2.3. In fact the rigidity and point process inputs already give $L=nL_d(0)+O_{\mathbb P}(n^\varepsilon)$ for every fixed $\varepsilon>0$. To see this, HHW Theorem 1.1 gives $\min_j|\lambda_j|\ge n^{-2}$ with probability tending to one by first taking a fixed small microscopic interval about zero and then shrinking it. Truncate the logarithm below $n^{-2}$. In a fixed central bulk interval, rigidity with exponent $\varepsilon'\in(0,\min(\varepsilon,1)/2)$ costs $O(n^{-1+\varepsilon'})$ per eigenvalue in location after restoring the constant adjacency scaling. The $O(n^{\varepsilon'})$ central quantiles within twice this distance cost $O(n^{\varepsilon'}\log n)$ altogether. For the others the harmonic sum gives the same bound because the density is bounded. Outside the central interval, the log is Lipschitz locally and the edge rigidity errors sum to $O(n^{\varepsilon'})$ apart from the bounded trivial contribution. The quantile sum costs $O(\log n)$ by variation, and truncating the integral costs $O(1/n)$ after multiplication by $n$.

The new lower bound and local formula address the gap below that subpower error. They leave the distribution of the random location $R$ unspecified. In particular the theorem does not identify the coefficient of a possible $\log n$ variance or show that a deterministic centering leaves only the component isolated in (15).

## 8. Separate fixed-dimension check of the qualitative conclusions

There is a shorter way to check the sign, fractional-part and fixed-width nonconcentration results without the growing-dimensional estimate in Sections 3–4. First fix an even dimension $m\ge4$, independently of $n$. In Section 5 use cutoff $T>1$ fixed until after $n\to\infty$. On the trace events $|g(i/n)|,|g(iT/n)|\le T^{1/4}$, the inside count is at most $2T^{5/4}$, and the exterior conditional variance summed over entries is $O_m(T^{-3/4})+o_n(1)$. The limsup probability of leaving those events goes to zero with $T$ by HHW Proposition 6.4. At fixed $T$ discard $|x_j|<\delta$ for any $j$ at limsup cost at most $2\sigma\delta/\pi$ by the intensity and convergence in HHW Theorem 1.1. This is a probability bound on a bad graph event, with no deletion of terms on retained graphs.

Apply HHW Corollary 1.3 separately for every possible inside count up to the fixed cap. Its uniform Wasserstein convergence in probability on stars gives the independent normal coupling on the fixed number of edges, with error tending to zero in probability. On the retained event the weights are bounded by $1/\delta$, so the inside matrix error tends to zero for fixed $T,\delta$. The exterior scalar and $J/d$ centering are as in Section 5.1. Additive matrix errors alone now suffice since the Cayley transform and log determinant change by at most $C_m$ times a small additive error, as in (10) with $B=I$. Let $n$ tend to infinity, then $\delta$ to zero and $T$ to infinity. This proves (3) with right side $o_n(1)$ at fixed $m$ for bounded tests of fixed Lipschitz cost, uniformly in the rotation.

The word argument gives (4) with the same type of error. For any fixed frequency use the cutoff of Section 6.2 at this fixed $m$. Taking the upper limit in $n$ costs $O(m^{-2})$ for the discarded part. Now let $m\to\infty$ in (11) and (14). The signed zero mode and every fixed nonzero Fourier mode, with or without the sign, vanish for the original determinant. This yields the joint fair sign and uniform fractional part directly. For an interval of fixed width $h$, reduce $L$ modulo any fixed period $H>h$. Its image is contained in a circular arc of length $h$. Weak convergence to the continuous uniform law bounds the limsup probability uniformly in the arc position by $h/H$ (take a convergent subsequence of positions). Let $H\to\infty$. This proves qualitative nonconcentration independently of the explicit rate.
