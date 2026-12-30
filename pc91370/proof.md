# A flux penalty above the average uniform energy at the actual cycle phases

## 1. Statement

Use the hopping matrix $H$ of [Physics Commons PC-91370](https://openrsi.foundation/openrsi-physics/commons/p/PC-091370/), with positive-direction entries $e^{i\theta}$ and conjugate reverse entries. Write $L=4n$, $V=L^2$, and let $E$ be the **sum** of the bottom $V/4$ eigenvalues. Write $z_f=e^{i\Phi_f}$ for the counterclockwise face product and put

$$
 G=\langle(\Re z_f)^2\rangle,\qquad h=\langle 1+\Re(z_fz_g)\rangle_{f\sim g},
 \qquad d=G+h .
$$

Here and below averages are normalized. The edge average gives weight $1/(2V)$ to each unordered nearest-neighbor pair of faces.

Take $U_*$ with flux $+\pi/2$ on every face and with both straight cycle products equal to $\epsilon=(-1)^{n+1}$. Write $E_U=E(U_*)$. Conjugation gives the other orientation.

Write $R_y,C_x$ for the products of the positive bonds along row $y$ and column $x$ of the **given** field. Let $e(r,c)$ be the uniform quarter-flux energy per site with cycle products $r,c$. Put

$$
 e_{\rm cyc}=\frac1{L^2}\sum_{x,y} e(R_y,C_x),\qquad
 J=\frac{1}{2L}\left[\sum_y(1-\epsilon\Re R_y)+\sum_x(1-\epsilon\Re C_x)\right].
$$

**Theorem 1.** For every $n\ge4$ and all link phases,

$$
 \frac{E}{V}\ \ge\ e_{\rm cyc}+\gamma_n d
 \ \ge\ \frac{E_U}{V}+\frac72|S_n|J+\gamma_n d,
 \qquad
 \gamma_n=10^{-6}
 \begin{cases}
 100 & n=4,\\
 930 & n=5,\\
 1070 & n\ge6 .
 \end{cases}
 \tag{1}
$$

The coefficient $S_n\ne0$ is defined below. The first inequality keeps the actual distribution of straight cycle products. For example, when every row has the same product and every column has the same product, it compares to a uniform field with exactly those two products, even away from their optimizing values. The second inequality implies minimization precisely at the two uniform orientations with the optimal products, up to gauge. This covers 124 of the 126 requested sizes.

**Theorem 2.** For $L=8,12$, start at either uniform orientation $U$ with **any** two twists. Add a real bond increment $a$ with zero mean in each direction, orthogonal to periodic gradients in the Euclidean norm on the $2V$ positive bonds. If $\|a\|_\infty\le 10^{-3}$ radians then

$$
 E(U+a)\ \ge\ E(U)+0.006\|a\|_2^2\ \ge\ E_U+0.00025 Vd .
 \tag{2}
$$

In particular the twist-optimized uniform solution is strictly locally minimizing modulo gauge. Any lower-energy field at these two sizes must lie outside all the neighborhoods (2). We make no global assertion at these two sizes.

### Prior results and scope

The main input is Q. Zhang, [arXiv:2612.30156v1](https://arxiv.org/pdf/2612.30156v1), abbreviated Z. We use Z's interpolation and **intermediate** plane inequalities (3.2)–(3.6). We do not infer an inequality at a single twist from a twist average. Z's Theorem 1.1 gives the global conclusion for $4\mid L$, $L\ge512$. Section 4.2 there uses a small absolute error, followed by localization and convexity. Our global argument sorts each scalar winding under the trace. A commutator cancellation controls the cost of sorting in terms of the defect while retaining the entire distribution of axis products. Section 7 treats the two smallest sizes separately.

During this work Zongzheng Zhang posted [#14574](https://github.com/OpenRSI-Foundation/physics-commons/issues/14574), claiming the full classification, with [a winding proof](https://github.com/ZZongzheng0918/OpenRSI-Physics/blob/b7cf1e1e5d1a4bbc996dd3ee1781b477ed85ce3a/proof.md) giving $0.000038636d+0.148632|S_n|J$ above the best uniform energy density on $4\le n\le127$. We credit its sharper strip decomposition in Section 4. Equation (1) compares to an average of generally higher uniform energies and increases both explicit coefficients. The [local calculation there](https://github.com/ZZongzheng0918/OpenRSI-Physics/blob/b7cf1e1e5d1a4bbc996dd3ee1781b477ed85ce3a/local.md) treats the best twists at sides 8 and 12. Theorem 2 controls nonconstant modes at **every** twist. Their [separate global certificates](https://github.com/ZZongzheng0918/OpenRSI-Physics/blob/b7cf1e1e5d1a4bbc996dd3ee1781b477ed85ce3a/sos18/proof.md) for these sides are outside our proof. Neither theorem assumes acceptance or validity of that submission.

The exact uniform twist rule follows from Z's band formula and the divided difference argument in Z, Sections 5.2–5.3. We include it for every size. In the gauge with right links 1 and up links $i^x$, add phases $\alpha/L,\beta/L$. The cycle products are $e^{i\alpha},e^{i\beta}$ since $4\mid L$. Equal plaquettes and equal axis products imply gauge equivalence by integrating the flat quotient along paths. Fourier transforming the vertical coordinate and using a four-column cell gives the polynomial
$\lambda^4-8\lambda^2+4-2\cos(4k_x)-2\cos(4k_y)$
by expanding the four-by-four determinant. Consequently

$$
 E(U)/V=-\tfrac14\operatorname{avg}_{j,k=0}^{n-1}s(12+2\cos((2\pi j+\alpha)/n)+2\cos((2\pi k+\beta)/n)),
 \qquad s(z)=\sqrt{4+\sqrt z}.
$$

Each pair occurs four times in the occupied band. For fixed second argument the first cosine grid, including the factor 2, consists of the roots of $2T_n(x/2)-u$ with $u=2\cos\alpha$ and $T_n$ the Chebyshev polynomial. This polynomial is monic. For $-2<u<2$ implicit differentiation of the sum gives the divided difference of the shifted $s'$ on its $n$ distinct roots. Its sign is $(-1)^{n+1}$ by the mean value theorem and the strict alternating derivative signs of $s$, also proved in Section 6. The sum is continuous at the endpoints. Optimizing both variables separately therefore gives exactly the pair $\epsilon,\epsilon$. In particular the two zero twists would be incorrect at side 8 or 16.

## 2. A trace comparison with only winding terms left

We spell out which part of the plane proof is used. Let $\tau$ denote trace divided by $V$ on the torus, or mean diagonal for its periodic lift to the plane. Use $T$ for the four **length-four** straight transports added together, with all phases along each path. Set

$$
 K=H^2-4I,\quad D=12I+T,\quad R=K^2-D,\quad
 t=\sqrt z,\quad S(z)=(s(z)-a_0)/4,\quad
 c(z)=1/(16t s(z)),\quad b(z)=\frac{c(z)-S(z)/(2z)}{t}.
$$

Here $a_0=-\mu_4$ is Z's stationary parameter in $[1.7558798,1.7558800]$. For $F=S,c,b$ let $F_m$ be the coefficient of $w^m$ in $F(12+w)$. These series converge absolutely at $T$. Define

$$
 C=\tau\big[S(D)+c(D)R+b(D)K^3\big],\qquad
 Q=\sum_{ij}p_{ij}\tau\left[\left((K-4I)/8\right)^i R (T/4)^j R\right],
$$

where $p_{ij}$ are the coefficients of the bivariate polynomial in Z (3.2), also specified in the audit below. The extra term linear in $K$ in Z has zero trace against any power of $T$. Indeed the diagonal of $K$ is zero and its other displacements cannot be in $4\mathbb Z^2$.

The variational principle at chemical potential $-a_0$ gives $E/V\ge -a_0/4+\tau\min(H+a_0 I,0)$. Bipartite symmetry turns the negative of this last trace into $\tau g(K)$ for $g(x)=(\sqrt{4+x}-a_0)_+/2$. For $-4\le x\le12$, $8\le z\le16$, Z (3.2) majorizes $g$ by the interpolating cubic plus the residual polynomial times $(x^2-z)^2$. Integrate against the squared overlaps of eigenvectors of $K,D$, divided by $V$. In these two bases the mixed entry of $R$ equals $x^2-z$ times the overlap. This gives, without a commutation assumption,

$$
 E/V\ \ge\ -a_0/4-C_{\rm tor}-10^{-6}Q_{\rm tor}.
 \tag{3}
$$

At uniform flux $K^2=D$ by the same four-column identity, the chemical potential is in the first gap, and $K^3=KD$ has zero trace against functions of $D$. Thus (3) is exact there with $Q=0$.

The input from Z (3.5) and (3.6), in our notation, is

$$
 \bar S-C_{\rm pl}-10^{-6}Q_{\rm pl}\ge 0.0011d ,
 \tag{4}
$$

where $\bar S$ is the zero-displacement sum for $S$ at uniform flux. Equivalently this is the average of $S(12+2\cos x+2\cos y)$ over the two angles. Section 8 describes independent checks on the numerical ingredients of (4).

For $L\ge16$ we have **exactly** $Q_{\rm tor}=Q_{\rm pl}$. The maximum word length is $2i+4j+8\le16$. At equality and $L=16$, a walk with nonzero winding would have to be entirely straight. In each $R=H^4-8H^2+4I-T$ the straight fourth-order paths cancel before multiplication. This argument fails at 12. For example, in $RT^2R$ the displacements $(2,2),(4,0),(4,0),(2,-2)$ can wind once.

Write $W=C_{\rm tor}-C_{\rm pl}$ for the sum with nonzero winding only. Apply (3) and (4), then use equality for each uniform reference separately. Their lifted $C$ is always $\bar S$. With $W_{\rm cyc}$ denoting the same row-column average of the uniform winding sums as in $e_{\rm cyc}$, we have

$$
 E/V-e_{\rm cyc}\ge0.0011d-(W-W_{\rm cyc}).
 \tag{5}
$$

Only the scalar $S$ term of $W$ survives at a uniform field.

## 3. The winding words and a paired-cosine estimate

A coarse step has length four. For each word of $m$ coarse steps with net coarse displacement $n(p,q)\ne(0,0)$ let $Z$ be its link product. We average over base sites and the four rotations of the word, rotating any marked sites and edges with it. This leaves each total word sum invariant. Norms of random variables below are for this normalized average. Write $c_j=\cos\Phi_j$, $s_j=\sin\Phi_j$ when the index labels a face, using $c_m,b_m,S_m$ for series coefficients only in word weights.

Translating a loop by one fine lattice spacing in a coordinate direction changes its product by the flux of the swept strips. Steps parallel to translation have trivial contribution. Each perpendicular step sweeps four faces, which can be grouped into two adjacent pairs. Since $\|1+z_fz_g\|_2=\sqrt{2h}$ under rotations and translations, the $L^2$ change for one step is at most $2\sqrt{2h}$. In particular for a unit shift tied to the word we get

$$
 \|Z(\cdot+e)-Z\|_2\le4m\sqrt{h/2}.
 \tag{6}
$$

For the sum of squared differences in both coordinate directions the same bound squared applies. Use the gradient components along the two rotated axes, then the triangle inequality in the direct sum, since each step contributes to only one component.

**Pair lemma.** For a fixed adjacent pair placed relative to the word, let $u=(c_f+c_g)/2$. Then

$$
 \big|\langle u\Re Z\rangle\big|\le A_m d,\qquad A_m=1/6+(227/1000)mL,\qquad m\ge n,\ L\ge16.
 \tag{7}
$$

We have $\langle u\rangle=C_1=\langle\cos\Phi\rangle$ at each rotation, and $\|u\|_2^2\le\min(G,h/2)\le d/3$. The second bound follows by the cosine sum formula. The site Poincaré inequality has constant $1/(2\sin(\pi/L))$ by discrete Fourier transform. Subtract the site mean of $\Re Z$ separately at each rotation and use (6). The covariance has absolute value at most

$$
 \frac{4m\sqrt{Gh/2}}{2\sin(\pi/L)}\le (227/1000)mL d .
$$

Indeed $2L\sin(\pi/L)>6.24$ for $L\ge16$ by the cubic sine bound. This proves (7) when $|C_1|\le G/6$.

For the remaining possibility it suffices that $\sqrt{d/3}\le (227/4000)L^2d$ since $m\ge L/4$. This holds if $Vd\ge5/12$ by $L\ge16$. Otherwise every $c_f^2<5/12$ and every individual pair penalty is below $5/6$. Adjacent sines cannot have opposite signs, since then $1+\cos(\Phi_f+\Phi_g)>1-5/12+7/12$. Write $\Phi_f=\sigma(\pi/2+F_f)$ with a common sign and $|F_f|<0.71$. Then $c_f=-\sin F_f$ and $|F_f-\sin F_f|\le c_f^2/6$ by $|F_f|^3/6$ and $|\sin F_f|\ge |F_f|(1-F_f^2/6)$. The product of all plaquettes is one and $4\mid V$, so $\sum F_f\in2\pi\mathbb Z$. A zero sum gives the previously handled mean. Otherwise

$$
 |C_1|\ge (2\pi-5/72)/V>4000/(681V).
$$

Together with $d\ge3C_1^2$ this gives the required $\sqrt{d/3}\le (227/4000)Vd$. This proves the pair lemma including nonzero total flux sectors.

## 4. Diagonal and marked contributions

Only entries at displacements in $4\mathbb Z^2$ can contribute. For clarity, the following local expansions from Z Section 3.2 can also be obtained by enumerating at most six steps, as in the path check in the verifier.

* $R$ contributes on the diagonal only, twice the sum of the four incident face cosines.
* On the diagonal $K^3$ contributes eight times each incident cosine and twice each of the eight outer cosines across the exterior edges of the incident square of faces. The remainder is a nonnegative sum of domino penalties of mean $24h$ (twice each of the twelve dominoes with the vertex on their boundary).
* In addition $K^3$ can supply the last coarse step. After dividing by its straight transport the resulting factor is $B=P_++\overline{P_-}$, one four-face strip on each side with orientations chosen accordingly. On either side $P$ equals 2 plus the sum of all ten nonempty consecutive interval products.

For example these identities follow by expanding $H^6-12H^4+48H^2-64I$. For an axial displacement the transverse detour can enclose any such interval. The paths with empty detour or longitudinal reversal leave the constant 4 after subtraction. On the diagonal the nontrivial loops enclose one face or a domino. Pair the four incident faces among themselves and the eight outer faces in the four outer side pairs. Thus for a winding word of length $m$, the diagonal terms of $c(D)R+b(D)K^3$ cost at most

$$
 \left[(|8c_m+32b_m|+16|b_m|)A_m+24|b_m|\right]d .
 \tag{8}
$$

There is one marked contribution $b_{m-1}\Re\langle Z B\rangle$ per word, with the final step marked. This indexing includes every shifted contribution exactly once.

**Strip estimate.** We claim

$$
 |\Re\langle ZB\rangle|\le (4A_m+17+4m)d .
 \tag{9}
$$

Use the four-face rearrangement in Zongzheng Zhang, [#14574, winding proof Section 3](https://github.com/ZZongzheng0918/OpenRSI-Physics/blob/b7cf1e1e5d1a4bbc996dd3ee1781b477ed85ce3a/proof.md). With $w_j=z_jz_{j+1}$ on one side, direct multiplication gives

$$
 P=-\bar z_2-\bar z_3+(1+w_2)
 +(1+w_1)(1+w_3)+(z_1+\bar z_2+z_4+\bar z_3)(1+w_2).
$$

The two products cost at most $2h,4h$ in mean absolute value by Cauchy–Schwarz, since both $\|1+w_j\|_2$ and $\|z_j+\bar z_{j+1}\|_2$ equal $\sqrt{2h}$. The real part of $1+w_2$ costs $h$. The contributions of the two middle cosines on both sides together cost at most $4A_m d$ by (7). The two middle sines occur with opposite signs across the step. Each cross-strip difference costs at most $h+\sqrt{2Gh}$ in mean absolute value, using

$$
 s_f-s_g=s_f(1+\cos(\Phi_f+\Phi_g))-c_f\sin(\Phi_f+\Phi_g).
$$

The two $\Im w_2$ terms occur with opposite signs too. They are translates by one fine unit perpendicular to the step. Move that translation onto $Z$ in the site average and use (6) with $\|\Im w_2\|_2\le\sqrt{2h}$, at cost at most $4mh$. Altogether the extra cost is bounded by $16h+2\sqrt{2Gh}+4mh\le(17+4m)d$. The translation estimate avoids spending any of the uniform twist penalty.

## 5. Comparing with the actual row and column products

**Sorting under a trace.** Let $X,Y$ now denote the two positive **coarse** transports (unitary matrices). Allow either choice of axes and signs. Use the normalized Hilbert–Schmidt norm $\|M\|_\tau^2=\tau(M^*M)$. Write $\eta=\|[X,Y]\|_\tau$. Then

$$
 \eta^2\le128h .
 \tag{10}
$$

Indeed a coarse plaquette is the product of sixteen face phases. Tile it with eight dominoes parallel to the axis having smaller mean pair penalty. Compare each domino product with $-1$ and apply the triangle inequality. This works without rotating the word.

A closed lifted coarse walk $P$ of length $s$ and zero net displacement has absolute area $A(P)$, the sum of absolute values of its plaquette winding numbers. Then

$$
 \|P-I\|_\tau\le A(P)\eta,\qquad A(P)\le s^2/16 .
$$

The phase is a product of translated coarse plaquettes with those exponents, including on projecting the lift to the torus. For the area bound, if there are $u$ horizontal and $v$ vertical steps, use vertical crossings at each height to compute winding. The total absolute winding on that row is bounded by the number of upward crossings times the horizontal width. That width is at most $u/2$. Indeed each upward crossing can be paired to a downward one spanning at most that width. Summing gives $uv/4\le s^2/16$.

Consider any winding word, choosing axes and signs so the coarse displacement is $(a,b)$ with $a>0$, $b\ge0$. For a single interchange of adjacent perpendicular letters the trace change up to sign is

$$
 \tau([X,Y]D)
$$

where $D$ is a word of length at most $m+2$ and displacement $(a-1,b-1)$. To see this, rotate the pair to the front under the trace and denote the rest by $Z_0$. For letters $X^s,Y^t$ ($s,t=\pm1$), put $U=X^{(s-1)/2}$, $V'=Y^{(t-1)/2}$. Then $[X^s,Y^t]=st\,UV'[X,Y]V'U$ and $D=V'UZ_0UV'$.

The cancellation that makes this a **quadratic** estimate is

$$
 D_j=X^{a-1-j}Y^{b-1}X^j,\quad
 \sum_{j=0}^{a-1}\tau([X,Y]D_j)=\tau([X^a,Y]Y^{b-1})=0.
$$

It also works when $b=0$. Subtract their mean, apply Cauchy–Schwarz and close each difference by $D_j^{-1}$. The absolute trace change is bounded by

$$
 128h\,\frac1a\sum_{j=0}^{a-1} A(DD_j^{-1}).
 \tag{11}
$$

Since $|D_j|\le m$, each of these areas is at most $(2m+2)^2/16$. Group the steps into two axis blocks in the cheaper order. At most $m^2/8$ interchanges suffice, since the two orders together charge every mixed pair once. Cancel inverse pairs within each group and use cyclicity. The total cost per word is at most $4m^2(m+1)^2h$.

In the original axes a sorted word of displacement $n(p,q)$ contributes the normalized trace of $X^{np}Y^{nq}$. This equals

$$
 \frac1{L^2}\sum_{x,y} R_y^p C_x^q .
$$

The two factors are separately diagonal. This is exactly what the same word contributes at uniform flux averaged over the specified pairs of cycle products, since the two coarse transports then commute. In particular sorting compares directly to $W_{\rm cyc}$ and does not discard unfavorable winding signs or fix twists.

**Small-order refinement.** For $m\le10$ the verifier sums (11) instead of using the worst-case estimate. It enumerates all words in the four directions with nonzero winding, cancels consecutive and cyclic inverse pairs, and chooses axes so $a\ge b\ge0$. It groups the resulting words up to cyclic shift with multiplicity. For each cyclic start it moves every horizontal letter left over the preceding vertical letters by insertion sort. Each swap uses the current word in (11). Winding numbers are evaluated by counting signed vertical crossings between abscissa zero and the step. Taking the least cost over starts is valid because each trace and sorted target is unchanged. Write $D_{n,m}$ for the total coefficient of $h$ so obtained. At $n=4$ the values for $m=4,6,8,10$ are respectively $0,16896,1172480,42767360$.

## 6. Summing the estimate

Let $N_m^e,N_m^o$ count nonzero windings of even and odd $p+q$. Use $u=p+q$, $v=p-q$. Sum

$$
 {m\choose(m+nu)/2}{m\choose(m+nv)/2}
$$

over $(u,v)\ne(0,0)$ of the same parity, even for $N_m^e$ and odd for $N_m^o$. Invalid lower indices contribute zero. For $m>10$ take $D_{n,m}=4m^2(m+1)^2(N_m^e+N_m^o)$. By (8), (9) and Section 5,

$$
 W-W_{\rm cyc}\le d\sum_{m\ge n} B_{n,m},
$$

$$
\begin{aligned}
 B_{n,m}={}&(N_m^e+N_m^o)\big[(|8c_m+32b_m|+16|b_m|)A_m+24|b_m|\\
 &\qquad + |b_{m-1}|(4A_m+17+4m)\big]+D_{n,m}|S_m|.
\end{aligned}
$$

The calculation in `verify.py` uses intervals on a $10^{-100}$ grid, with exact integer arithmetic and both endpoints rounded out. It covers the full interval for $a_0$. The series of $t,s$ are obtained by equating squares coefficient by coefficient, then $S,c,b$ by subtraction and division. For division by a series $g$, each new quotient coefficient is obtained by subtracting the products with earlier quotient coefficients and dividing by $g_0$. The calculation checks $S'=c$ and independently counts all the walks at these orders by a displacement recurrence.

| $n$ | Upper bound on $10^6\sum_{m=n}^{52} B_{n,m}$ |
|---|---:|
| 4 | 990.735059 |
| 5 | 166.365047 |
| 6 | 24.215765 |
| 7 | 5.293730 |
| 8 through 52 | 25 |
| 53 or larger | 0 |

For $m\ge53$ and $n\le m$, $A_m\le m^2$. On $|z-12|=11$ the functions $S,c,b$ have modulus below 2 by $1\le |z|\le23$, $\Re\sqrt z>0$ and $|s|\ge2$. With $N_m^e+N_m^o\le4^m$, Cauchy's estimate gives $B_{n,m}\le1000m^4(4/11)^m$. The successive ratio is below $1/2$ and the sum of these bounds is less than $10^{-13}$. The table and (5) prove the first inequality of (1).

### Explicit twist penalty

The coefficients of $S$ satisfy

$$
 \operatorname{sgn} S_m=(-1)^{m+1},\qquad |S_m|\le12^{n-m}|S_n|\quad(m\ge n\ge1).
$$

To see this use $S'=c$ and put $r=\sqrt{1-x}$. The Taylor coefficients of $c(12-12x)$ are strictly positive by the binomial series for $1/r$ and $(4+\sqrt{12}r)^{-1/2}$ expanded in $1-r$. They are nonincreasing because $(1-x)c(12-12x)$ is a positive constant times $r/\sqrt{4+\sqrt{12}r}$, whose negative derivative in $x$ equals

$$
 \frac{4/r+\sqrt{12}/2}{2(4+\sqrt{12}r)^{3/2}}
$$

and has nonnegative coefficients. Integrating proves the claims. The same positivity after replacing 12 by any positive center gives the signs used in Section 1.

At $U_*$ the phase of each winding word is $\epsilon^{p+q}$ and $m\equiv n(p+q)\pmod 2$. Thus for odd $p+q$ the scalar trace contribution is maximized term by term. The four straight words at order $n$ alone give $4|S_n|J$ to $e_{\rm cyc}-E_U/V$. For even $p+q$ the phase at $U_*$ is one. The loss in the energy comparison is at most $(m/n)^2J|S_m|$ per word, averaged over rotations. Indeed telescope the product of at most $m/n$ axis factors against their targets, each with RMS error $\sqrt{2J}$ under sampling and rotation, and use $1-\Re z=|1-z|^2/2$.

The total loss is at most $|S_n|J/2$. A nonzero even winding has at least one of $|p+q|,|p-q|$ at least two. Each of the two coordinates can be chosen with either sign. For a given positive endpoint $k$ the generating function of sign strings ending there is $r(x)^k/\sqrt{1-4x^2}$, where $r(x)=(1-\sqrt{1-4x^2})/(2x)$. Indeed, first passage up one unit has series $r=x+xr^2$ by conditioning on the first step. First hit $k$ and then append any return. The latter series is the central binomial series. Summing over $k=2nj$ for positive $j$ and allowing the unused coordinate to be arbitrary gives
$$
 \sum_m N_m^e y^m\le
 \frac{4}{\sqrt{1-16y^2}}\frac{r(2y)^{2n}}{1-r(2y)^{2n}},\qquad 0<y<1/4.
$$
For $m\ge2n\ge8$, $(m/(2n))^2\le(3/2)^{m-2n}$ by successive ratios. With the coefficient ratio bound, the sum $\sum_{m\ge2n}2(m/n)^2N_m^e|S_m|/|S_n|$ is at most $8\cdot12^n(3/2)^{-2n}\sum_m N_m^e(1/8)^m$. At $y=1/8$ we have $r(1/4)=2-\sqrt3<0.27$ and $(2/\sqrt3)/(1-0.27^8)<6/5$. This bounds the ratio by $32(6/5)[12(0.18)^2]^n<1$, as required. This proves the second inequality in (1).

If $d=0$, all faces are $\pm i$ with a common sign by connectivity. If also $J=0$, the two straight cycle products have the required values. Conversely both orientations with those products give equality in the minimum. This completes the global argument.

## 7. Transverse response on the two remaining squares

This section is independent of the plane inequality. We give details of the finite check in `small.py` because the assertion involves a continuum of twists. Norms on real increments are unnormalized. Use the positive orientation, since conjugation gives the other. Write $X,Y$ for the two positive transports at $U$. They satisfy $XY=iYX$, $X^L=e^{i\alpha}I$, $Y^L=e^{i\beta}I$. Let $P$ be the occupied projector. The four-band dispersion gives the gap
$(-\sqrt{4+\sqrt8},-\sqrt{4-\sqrt8})$
for every twist.

Translation of $U$ preserves its gauge class. Thus the first variation is constant within each direction, and the Hessian is block diagonal in ordinary Fourier modes of the bond increments. Gauge invariance kills gradients, including mixed terms with them. At each nonzero momentum $k\in(2\pi/L)(\mathbb Z/L)^2$ this removes a one-dimensional subspace from a Hermitian two-by-two matrix. The other eigenvalue equals its trace. We will show it exceeds $0.033$ for every pair $(\alpha,\beta)$.

### 7.1. Projector expansion and tail

Put $W_0=H^4-8H^2+4I$. At uniform flux this is $X^4+X^{-4}+Y^4+Y^{-4}$ by the Chambers relation. In a neighborhood of the field the occupied projector is the function of $H$ given by

$$
 P=\tfrac14\left(I+\frac{K}{\sqrt{12+W_0}}\right)
      \left(I-\frac{H}{s(12+W_0)}\right)
   =\sum_{i=0}^3 H^i A_i(12+W_0).
$$

Indeed $12+W_0=K^2$, the first factor selects $K>0$ and the second then selects negative $H$. With $a(z)=1/\sqrt z$, $u(z)=1/s(z)$, the four functions are
$(1-4a,\,4au-u,\,a,\,-au)/4$.
The implementation computes their series about 12 by the same interval recurrences as in Section 6. Under differentiation $W_0$ must be treated as the quartic polynomial, including its short paths.

For direction $j$ take the complex mode with value $e^{ik\cdot x}$ on the positive $j$-bond at $x$ and zero on the others. Call the first hopping derivatives for this mode and its conjugate $B_+,B_-$ and the mixed second derivative $C_j$. The trace of the Hessian block is

$$
 \sum_{j=1,2}\tau\big[C_jP+B_-\,DP[B_+]\big].
 \tag{12}
$$

This follows by differentiating $\operatorname{Tr}(P\,\delta H)$, with division by $V$ for the squared norm of each mode. Complex directions use bilinear extension.

At the reference $\|W_0\|\le4$, $\|B_\pm\|,\|C_j\|\le2$, $\|DW_0[B_+]\|\le640$ by telescoping and $\|H\|\le4$. On $|z-12|=11$ all four functions have modulus at most 2. Hence the trace contribution at Taylor order $m$ is bounded by

$$
 4\sum_{i=0}^3 4^i(2+i+320m)(4/11)^m
 \le 100000(m+1)(4/11)^m .
$$

This includes both directions. Termwise differentiation holds in a neighborhood by norm convergence. The omitted sum for $m\ge25$ is at most $2\cdot100000\cdot26(4/11)^{25}<10^{-4}$.

### 7.2. Exact finite path rule

Here are reproducible details for computing (12) through order 24. Write a word in the four directed steps, starting at $(0,0)$. If its displacement is $(x,y)$ the ordered transport equals $i^{-\sum y_{\rm before}\Delta x}X^xY^y$. Only multiples of $L$ in both coordinates survive the trace, contributing also the phase $e^{i(w_x\alpha+w_y\beta)}$ for winding $w=(x,y)/L$. The expansion has an additional factor $e^{ik\cdot r}$ for the separation $r$ of the positive-bond tails of two marked steps. For a negative step use its end as the positive-bond tail. A single second derivative has factor $-1$, separation zero. Two first derivatives require the same axis and give minus the product of their orientation signs. Summing the choice of the first step over all four directions includes both axes of (12).

For each coefficient of $H^i W_0^m$ use the following list, with zero-based mark indices.

1. The $C_j$ term has fine word length $i+1$ and a single mark at zero. For differentiation of $H^i$ the same length has marks at zero and $1+j$ for $0\le j<i$. Append $m$ coarse steps.
2. For differentiation of $W_0^m$ take each split $a+b=m-1$ and each monomial of degree $d'=4,2$ in the quartic with weight $1,-8$, respectively. The fine word has length $i+d'+1$ and marks at zero and $i+1+j$ for $0\le j<d'$. Insert $a$ coarse steps after the first $i+1$ fine steps and append $b$ coarse steps. Add four times the first coarse displacement to $r$.

Coarse steps commute with all transports and introduce no extra fourth-root phase. Their multiplicities are ordinary walk counts. Only fine displacements divisible by four need be listed. After assembly a finite Laurent polynomial in the two twists remains for each momentum. For a uniform lower bound take the real part of its constant coefficient and subtract the sum over nonzero windings of the absolute real plus absolute imaginary parts of their coefficients. No sampling in twist space occurs.

The code uses lower endpoints for the projector series coefficients and charges their full interval widths times the absolute integer weights to a common error. The real and imaginary parts of $e^{ik\cdot r}$ require only $0,1,1/2,\sqrt2/2,\sqrt3/2$ up to sign. An integer square root bounds the component errors by $10^{-20}$. The charge for these errors is twice this times the sum of absolute real and imaginary input coefficients. Both rounding charges together are below $10^{-10}$. Subtracting them and the full tail gives

| $L$ | nonzero momenta | lower bound on the block trace |
|---|---:|---:|
| 8 | 63 | 0.038011 |
| 12 | 143 | 0.033741 |

As a cross-check, for $k=(\pi,\pi)$ at the best twists the trace is $-32s''(12)$ for side 8 and $-32s''(10)$ for side 12. In Z (5.1) set both stripe variables to zero and take the checkerboard parameter $\eta=\sin(2\theta)$. The argument of $s$ changes by $-8\eta\sin u\sin v$ in the two-site momentum grids. For side 8 both squared sines are $1/2$. For side 12 both are $3/4$ on $4/9$ of the grid and the product vanishes elsewhere. Differentiating $-s/4$ twice and adding the two axes gives the displayed values.

### 7.3. From curvature to finite increments

On the entire segment to $U+a$, the distance of the spectrum from $-1.85$ is at least $\rho=3/4$, by the gap above and $\|\Delta H\|\le4\delta$, $\delta=\|a\|_\infty\le10^{-3}$. For any real direction $v$, put $B=H'[v]$ and $C=H''[v,v]$. Then $\|B\|_{\rm HS}\le\sqrt2\|v\|_2$, $\|C\|_1\le2\|v\|_2^2$ in trace norm for the latter. Differences from the reference satisfy the same bounds multiplied by $\delta$.

For completeness, compare resolvents on the vertical line $-1.85+it$. Their norms are bounded by $g(t)=(\rho^2+t^2)^{-1/2}$ and their differences by $4\delta g(t)^2$. In the contour integrals for projector differences and derivatives we can close to the left and let the outer radius tend to infinity since the integrands decay at least quadratically. The integrals of $g^2,g^3$ with measure $dt/(2\pi)$ are $1/(2\rho),1/(\pi\rho^2)$. Thus $\|\Delta P\|\le2\delta/\rho$ and

$$
 \|\Delta(DP[B])\|_{\rm HS}
 \le\sqrt2\|v\|_2\delta\left(\frac1{2\rho}+\frac8{\pi\rho^2}\right).
$$

This uses one changed $B$ or either changed resolvent. Also $\|DP[B]\|_{\rm HS}\le\sqrt2\|v\|_2/(2\rho)$. Telescoping $\operatorname{Tr}(PC+B\,DP[B])$ now bounds the Hessian change by

$$
 \left(2+6/\rho+16/(\pi\rho^2)\right)\delta\|v\|_2^2<20\delta\|v\|_2^2
$$

for nonzero $\delta,v$. Apply this to $v=a$. The linear term is zero by the two mean constraints, so Taylor's integral formula gives at least $(0.033-0.020)\|a\|_2^2/2$. Finally for the real curl $F$ of $a$, $Vd\le3\|F\|_2^2\le24\|a\|_2^2$ by $|\sin x|\le |x|$, $1-\cos x\le x^2/2$ and Cauchy–Schwarz on four edges. This proves (2).

## 8. Auditing the inputs from Z

Equations (3) and (4) use the preprint proof ingredients of Z. In addition to citing them, we include independent implementations of their arithmetic checks. These scripts are separate from the verification of our winding and curvature bounds.

**Scalar and long walks.** In Z's notation $u=(x-4)/8$, $v=(z-12)/4$. The coefficient array used here is specified by

$$
 100p=3267+8692u-12549u^2+7273u^3-1813u^4
       +(-4541-3078u+3134u^2)v+3468v^2 .
$$

For clarity the cubic in Section 2 is $S+c(x^2-z)+bx^3+(2tc-3zb)x$. The auxiliary check follows the two factorizations on page 6 of Z, substituting $x=y^2-4$, $t=s^2-4$, then removing the contact squares. The resulting polynomials have degrees at most 14 in $y$ and 21 in $s$. Exact interpolation by forward differences followed by conversion to a tensor Bernstein basis and midpoint subdivision checks nonnegativity on both stated boxes at both endpoint slopes. The entire slope interval follows by affinity.

For Z (3.4) and (3.5) we recompute the two absolute-area moments by enumerating returns through order 10, then use the bound $m^2/16$ on area and the exact return count $\binom{m}{m/2}^2$ at even orders. The same coefficient intervals as in Section 6 and the majorant $20000m^4(4/11)^m$ from Z for all remaining weighted summands after order 52 check opposite signs in the slope equation and the four bounds for $B_0,b_*,F_0,N_0$. The checks at both slope endpoints extend by affinity or convexity of the absolute values. The analytic strip and area implications are those of Z Section 3.2.

**Gram identity.** We use the [integer data](https://raw.githubusercontent.com/wildfew/square-lattice-flux/49819e9a358c808b685ae2ab2a181737b80f5c7f/verification/quarter-eight.json) of Qiwei Zhang. Our verifier builds the left side of Z (3.6) by pairing open paths for $R,(K-4I)R,(K-4I)^2R,RT$. For example the last two pair to the term with indices $(2,1)$ up to its stated normalization. It independently generates the path basis on the right in last-step-first order, expands all lower triangles and compares all coefficients modulo translations, square symmetries and conjugation. Balanced base 32 suffices for the exponents because at most eight upward or eight downward steps can occur in any closed comparison of length at most sixteen. Shifting a packed exponent list by its lowest occupied digit removes translations uniquely here. A closed walk has coordinate spans at most eight, so with stride 19 the relative horizontal offsets are unambiguous. The 14 real matrices pass the integer Schur lower-bound test described in Z Section 3.3. At each pivot the entrywise rounding error has row sums in absolute value at most the remaining dimension. Subtracting that dimension times the identity therefore gives a lower bound on the exact Schur complement.

These checks confirm the polynomial and numerical inputs. The mathematical implications of the cited inequalities and the new analytic steps are for reader review.
