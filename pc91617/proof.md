# How the four-entropy minimum rises above four bits

## 1. Result and prior work

Use base-two logarithms except for $\ln$. Let $a,b,c,d,e$ have modulus one, independently. In addition to $I=I_4$, the measurement bases are the columns of

$$
2F=\begin{pmatrix}
1&1&1&1\\1&1&-1&-1\\1&-1&a&-a\\1&-1&-a&a
\end{pmatrix},\quad
2J=\begin{pmatrix}
1&1&1&1\\b&-b&c&-c\\-1&-1&1&1\\b&-b&-c&c
\end{pmatrix},\quad
2K=\begin{pmatrix}
1&1&1&1\\d&-d&e&-e\\d&-d&-e&e\\-1&-1&1&1
\end{pmatrix}.
$$

Write $S(\rho)$ for the sum of the four Shannon entropies of $\mathrm{diag}(B^\dagger\rho B)$, with $0\log 0=0$, and $q$ for its minimum. Pure states suffice for the minimum by concavity. We use zero-based column indices.

[Scacchetti](https://arxiv.org/html/2612.00039v1), Proposition 4.2 and Conjecture 4.3, asks for $q\ge4$. Indeed the largest squared overlap of $F,J$ is $(1+|\Im a|\max(|\Im b|,|\Im c|))/4$ by multiplication, and likewise for $F,K$ with $d,e$. Pairing either of these pairs with the remaining unbiased pair gives four bits when either maximum is $1/4$, but only three when all phases are $i$. The latter refers to that estimate. The exact minimum there is four.

[Seven Bits, Appendix C](https://github.com/huangliangmengdie/seven-bits-mubs/blob/156ee2bb6664441c9cda2acfefb94ffc65d6c08e/Manuscript/angles.tex) already proves the four-bit inequality. Its [Chinese §20](https://github.com/huangliangmengdie/seven-bits-mubs/blob/156ee2bb6664441c9cda2acfefb94ffc65d6c08e/Chinese/more.typ) also gives the pure equality list. We use both results as starting points. The five-measurement estimate in [Chinese §§17–18](https://github.com/huangliangmengdie/seven-bits-mubs/blob/156ee2bb6664441c9cda2acfefb94ffc65d6c08e/Chinese/stability.typ) motivates tracking the cost of outcomes of small probability. Here the four-measurement problem has several competing types of equality, including one with no real phase.

A parallel submission by [Yaolong Shen, #16058](https://github.com/OpenRSI-Foundation/physics-commons/issues/16058) also addresses the same matrices and arbitrary density matrices. Its [fixed proof](https://github.com/Brandon3555-ops/pc91617-four-bits/blob/b7597e3ec579a7669be24db66f3c74e44335de69/proof.md) gives a state-dependent inequality in terms of three computational biases in §3, a Bernstein certificate in §5 and a finite equality test in §6. The earlier *Seven Bits* proof and pure equality list are credited above. The present proof was developed independently of #16058 and does not use its certificate. An equality test, together with compactness, implies strictness away from equality. Here we give a lower bound in terms of the phases alone, determine the leading coefficient of the gap and prove part of the critical curve.

**Theorem 1.** Define the explicit phase function $D$ below. With $f(z)=z\log_2(4/z)$ and $f(0)=0$, for every choice of the phases and every density matrix,

$$
 S(\rho)-4\ \ge\ q-4\ \ge\ 2^{-26} f(D),\qquad q-4\ \le\ 6 f(D).
 \tag{1}
$$

The constants in (1) are conservative. The sharp leading term, uniformly even at intersections of equality sets, is

$$
 q-4=D\log_2(1/D)+O(D)\qquad (D\downarrow0).
 \tag{2}
$$

Section 6 gives a finite prescription with error $O(D/\log(1/D))$. Section 7 proves an exact formula on a segment of the critical line.

### Computing D

Use the four columns of Scacchetti's vertex matrix (Eq. 18)

$$
 V=\tfrac12\begin{pmatrix}1&1&1&1\\-1&1&1&-1\\-1&-1&1&1\\-1&1&-1&1\end{pmatrix}
   =(v_A,v_B,v_C,v_D).
$$

The $J$ edges $AB,CD$ carry $b,c$ respectively, and the $K$ edges $AC,BD$ carry $d,e$. The remaining two edges are $AD,BC$. For each of the following 18 unit vectors $R$ use its indicated list of constrained phases. Their target is real except in the last case, where it is imaginary. Each signed displacement is the argument of the phase relative to its target $1$ or $i$, reduced modulo $\pi$ into $[-\pi/2,\pi/2)$, in radians. Changing a phase sign just exchanges columns. Denote the displacement vector by $\delta$. Free phases have no entries in $\delta$.

Compute $Q_R$ by the rules below and take $D=\min_R Q_R$. In each rule the displayed expression is **96 times** $Q_R$. The sign $\sigma$ ranges over $+1,-1$.

1. **Vertices.** For $R=v_P$, use the two incident $J,K$ phases, with displacements $u,v$. Use $12(u^2+v^2)$.
2. **Midpoints on $J$ or $K$.** For $R=(v_P+\sigma v_Q)/\sqrt2$ on a $J$ edge, use $a,d,e$ in this order. On a $K$ edge use $a,b,c$. For displacements $x,u,v$ use
   $7x^2+8(u^2+v^2)-4\sigma x(u+v)$.
3. **Other midpoints.** For the same signed combination on $AD$ use $b,e,c,d$, and on $BC$ use $b,d,c,e$. For displacements $u,v,w,z$ use
   $8(u^2+v^2+w^2+z^2)-8\sigma(uv+wz)$.
4. **Last two columns of $F$ at $a=i$.** For $R=(1,-1,\sigma i,-\sigma i)^T/2$ use all five imaginary targets, in order. With $\delta=(x,u,v,w,z)$ use

$$
 16x^2+7(u^2+v^2+w^2+z^2)-2(uv+wz)+4(u-v)(w-z).
$$

In particular $D=0$ precisely on the union of the indicated target sets. The matrices of $96Q_R$ have spectra $(12,12)$, $(8,(15\pm\sqrt{33})/2)$, $(4,4,12,12)$, and $(16,6,6,4,12)$ respectively. Thus

$$
 \|\delta\|^2/24\le Q_R\le\|\delta\|^2/6,\qquad 0\le D\le\pi^2/16<1,
 \tag{3}
$$

where the last bound uses a vertex. For the last matrix, pass to sums and differences within $(u,v)$ and $(w,z)$. The sums have eigenvalue six and the differences give the block with diagonal eight and off-diagonal four. For instance if all phases are real, multiple rays contribute. On approaching this intersection one must minimize the quadratic costs, including their cross terms.

## 2. A quantitative consequence of the four-bit proof

We show directly that for a pure state $\psi$ with $\epsilon=S(\psi)-4\le2^{-24}$ one of the 18 fixed rays satisfies

$$
 t=1-|\langle R,\psi\rangle|^2\le 2^{14}\epsilon.
 \tag{4}
$$

This step uses the sector argument of *Seven Bits*, Appendices A–C. We give the details because a strict fraction of its surplus is needed. Here $h(z)=h_2((1+z)/2)$ for the binary entropy $h_2$. Set $\Phi(y)=1-h(\sqrt y)$, $\phi(z)=\Phi(z^2)$ and $G(z)=1-\Phi(1-z^2)$ for $|z|\le1$. Integration of the logarithmic series and continuity at the endpoints give

$$
 \Phi(y)=\sum_{n\ge1}w_n y^n,\quad w_n=\frac{1}{(2n-1)2n\ln2},\quad \sum_nw_n=1.
$$

Hence $\Phi$ is increasing and convex, $\Phi(y)\le y$, and

$$
 \Phi(y)\le y-\tfrac{11}{40}y(1-y)-\tfrac3{20}y^2(1-y).
 \tag{5}
$$

Indeed $w_1\le29/40$ and $w_2\le1/8$, and powers from the third onward are bounded by $y^3$. One can use $\ln2>2(1/3+1/81)>20/29$. Also $G$ is convex. For $v=\sqrt{1-z^2}$ its second derivative in the interior away from zero is $(\ln((1+v)/(1-v))-2v)/(2v^3\ln2)\ge0$, with evenness and monotonicity on the positive half giving convexity across zero.

In vertex coordinates ordered $00,01,10,11$, let $X_j,Y_j,Z_j$ be Pauli matrices on factor $j$. Write $C=X_1X_2,\ E=Z_1Z_2,\ T=CE=-Y_1Y_2$. Use capital letters $A_1,A_2,C_0,T_0,E_0$ for the biases (expectations) of $Z_1,Z_2,C,T,E$ and $\xi,\eta$ for those of $X_1,X_2$. We may reverse the labels of $X_1,C,T$ together to make $C_0\ge0$. The physical sectors are unchanged. For anticommuting involutions the sum of the squared biases is at most one, by squaring their real linear combination.

The standard measurement reads $X_1,X_2$. Measurement $J$ reads $Z_1$ and then an axis perpendicular to $X_2$ in each block. For $K$ exchange factors. Measurement $F$ reads $T$ and then an axis perpendicular to $E$ in each sector. To see these facts, multiply the displayed matrices by $V^\dagger$ on the left. For example $J$ on $AB$ has columns with coefficients $(1\mp b,1\pm b)/2$ up to order. The $F$ amplitudes in vertex coordinates $(A,B,C',D')$ are in column order

$$
 \tfrac12\begin{pmatrix}
 -A+B+C'+D'\\
 A+B+C'-D'\\
 A+D'+\bar a(C'-B)\\
 A+D'-\bar a(C'-B)
 \end{pmatrix}.
$$

The first two outputs form one sector and the last two the other. The two paths within either pair have opposite $E$ labels. A conditional bias $z$ on the perpendicular axis costs at least $G(z)$ in the measured binary entropy. Jensen's inequality therefore yields the nonnegative remainders

$$
 \begin{aligned}
 U_F&=H_F-h(T_0)-\phi(E_0)\ \ge\ G(E_0)-\phi(E_0),\\
 U_J&=H_J-h(A_1)-k(\eta)\ \ge\ 0,\\
 U_K&=H_K-h(A_2)-k(\xi)\ \ge\ 0,
 \quad k(z)=z^2+\tfrac4{15}z^2(1-z^2).
 \end{aligned}
$$

Here $G\ge k$ follows from (5). A sector with zero weight contributes zero. Put $p=(1+C_0)/2,\ l=1-p$. In the two $C$ sectors denote the conditional biases of $X_2$ by $u,v$ and of $E$ by $s,r$. Then

$$
 \begin{gathered}
 u^2+s^2,\ v^2+r^2\le1,\qquad
 (\eta,\xi)=(pu+lv,pu-lv),\qquad (E_0,T_0)=(ps+lr,ps-lr),\\
 H_I=h(C_0)+p h(u)+l h(v).
 \end{gathered}
$$

With $M=1-C_0^2$, we have $A_j^2\le M$ and

$$
 A_1^2+A_2^2+C_0^2+T_0^2\le1+E_0^2.
 \tag{6}
$$

Indeed in the two $E$ sectors the pairs $(A_1\pm A_2,C_0\pm T_0)$ have lengths at most $1\pm E_0$, by anticommutation of $Z_1,C$. Add the squared inequalities.

Write

$$
 \begin{aligned}
 \Lambda&=1+\phi(E_0)-\phi(A_1)-\phi(A_2)-\phi(C_0)-\phi(T_0),\\
 W&=p\phi(u)+l\phi(v)-k(pu+lv)-k(pu-lv).
 \end{aligned}
$$

The chain rule gives $\epsilon=U_F+U_J+U_K+\Lambda-W$. We claim

$$
 W\le R_0(1-r^2)\le\tfrac{99}{100}\Lambda,\quad
 R_0=\max(0,(1-C_0)(6C_0-1)/10).
 \tag{7}
$$

For the first bound replace $\phi(u),\phi(v)$ by $u^2,v^2$. The resulting polynomial in $u^2,v^2$ is separately convex since its pure quadratic coefficients are $8p^4/15,8l^4/15$. Its corner values at $(0,0),(1,0),(1,1),(0,1)$ are $0,p-2k(p),-k(C_0),l-2k(l)$. Only the last can be positive, and it is at most $l-12l^2/5\le R_0$. Interpolation gives $W\le(1-u^2)v^2R_0$.

For the second let $L=1-\Phi(C_0^2)-\Phi(M)$ and $N=\Phi(M)-w_1M$. By (5),

$$
 L\ge\tfrac7{10} C_0^2 M,\qquad L+N\ge\tfrac{11}{40}(1+C_0^2)M.
$$

Multiplying these bounds by $99/100$ gives at least $R_0,2R_0$ respectively. For a rational check put $z=C_0$ and cancel $1-z$ for $z<1$. The two cubics to bound below by zero are

$$
 6.93(z^3+z^2)-6z+1,\qquad 10.89(z^3+z^2+z+1)-48z+8 .
$$

All decimals are exact. Substitute the lower bound $z^3\ge3t_0^2z-2t_0^3$ with $t_0=3/10,3/4$ respectively. Both resulting quadratics have positive leading coefficient and negative discriminant.

If $T_0^2\le E_0^2$, convexity, (6) and the cap $M$ give
$\phi(A_1)+\phi(A_2)\le\Phi(M)+\Phi(E_0^2-T_0^2)$. This follows by moving mass to the larger argument until it reaches the cap or the other vanishes. Also $\Phi(E_0^2-T_0^2)+\Phi(T_0^2)\le\Phi(E_0^2)$. Hence $\Lambda\ge L$.

Otherwise $T_0^2-E_0^2=-Msr>0$. Put $b_0=-sr$. By (6) the sum of the first two squared biases is at most $M(1-b_0)$. Thus

$$
 \phi(A_1)+\phi(A_2)\le\Phi(M(1-b_0))
 \le (1-b_0)\Phi(M)-b_0(1-b_0)N .
$$

In $T_0^{2n}-E_0^{2n}$ only terms with odd powers of both $|s|,|r|$ survive, with positive coefficients. Factor out $b_0$ and bound the remaining powers by one to obtain at most $b_0(1-C_0^{2n})$. Sum with weights $w_n$. This gives
$\Lambda\ge(1-b_0)(L+b_0N)$, which after multiplication by $99/100$ is at least $(1-b_0^2)R_0\ge(1-r^2)R_0$. This proves (7). In particular

$$
 0\le U_F,U_J,U_K\le\epsilon,\qquad 0\le\Lambda\le100\epsilon .
 \tag{8}
$$

## 3. Locating a low-entropy state

Assume $\epsilon\le2^{-24}$. With $y=E_0^2$, (5) and (8) imply

$$
 \epsilon\ge1-\Phi(y)-\Phi(1-y)\ge\tfrac{11}{20}y(1-y).
$$

Thus $y$ lies within $4\epsilon$ of zero or one. For $z_j$ the four numbers $A_1^2,A_2^2,C_0^2,T_0^2$ we have

$$
 \sum_j z_j\ge1-100\epsilon,\qquad
 \tfrac{11}{40}\sum_j z_j(1-z_j)
 \le\sum_j(z_j-\Phi(z_j))\le\Lambda+y-\Phi(y)\le101\epsilon .
$$

Here we used (6) and $\Phi(1-y)\le1-y$. Some $z_j$ is above $1/2$, so it is at least $1-736\epsilon$. Consequently one of $Z_1,Z_2,C,T$ has a chosen eigenspace with outside probability at most $368\epsilon$.

* If $y\ge1-4\epsilon$, also select the more probable $E$ sector. The observables commute with $E$, and the joint eigenspace is a ray. For $Z_1,Z_2$ it is a vertex, and for $C,T$ it is a signed midpoint on $AD$ or $BC$. The union bound gives $t\le370\epsilon$.
* If $y\le4\epsilon$, the conditional entropy $H_F-h(T_0)$ is at most $5\epsilon$ by (8). In particular the less probable outcome of the first pair of $F$ has probability at most $5\epsilon$, since $h_2(p)\ge\min(p,1-p)$. Denote its column by $f_j$.

In the latter case, if the selected observable is $Z_1,Z_2$ or $C$, project $f_j$ onto the selected two-plane. Its norm there is $1/\sqrt2$. The perpendicular ray in that plane is one of the signed midpoints. Indeed the $Z$ planes are the respective edges with equal absolute entries of $f_j$. The $C$ planes in standard coordinates are the first two or last two coordinates, where the perpendicular rays are the real sum or difference, hence midpoints on $AD,BC$. By the triangle inequality the squared distance to this ray is at most

$$
 368\epsilon+2(\sqrt5+\sqrt{368})^2\epsilon .
$$

Here and below the squared distance to a ray means the residual squared norm after orthogonal projection.

It remains to consider a selected $T$ sector in this low-$y$ case. One column $f$ of $F$ has probability at least $1-373\epsilon$, by the sector mass and the conditional entropy bound. Since $T$ anticommutes with $X_2$, $\eta^2\le736\epsilon$. Hence $H_J-h(A_1)\le\epsilon+k(\eta)\le1000\epsilon$. Choose the less probable outcome in each $J$ block. Their total probability in $f$ is at most

$$
 (\sqrt{1000}+\sqrt{746})^2\epsilon\le3600\epsilon ,
$$

since a phase of $f$ can be chosen within norm $\sqrt{746\epsilon}$ of $\psi$. For either of the first two $F$ columns this total is $1/2$. For either of the last two it is at least $(1-|\Im a|)/2$ by the overlap formula. Thus $1-|\Im a|\le7200\epsilon$. Replacing the phase in $f$ by the nearer of $\pm i$ changes its squared vector norm difference by at most $7200\epsilon$, since this difference is exactly $1-|\Im a|$. This gives $t\le(\sqrt{746}+\sqrt{7200})^2\epsilon<2^{14}\epsilon$. This proves (4) in all cases.

## 4. Leakage and its quadratic cost

For a ray $R$ fix the free phases at their actual values and set the constrained phases to target, using column exchanges to absorb signs. Call these the base measurements. In each basis let the support of $R$ at base have size $n_B$. For a normalized state the **leakage** is the sum over the four bases of probabilities outside these supports, evaluated at the actual phases. Use $L_\psi,L_R$ for the leakages of $\psi,R$.

The following observations follow by multiplying the matrices in Section 1.

* For a vertex the sizes in order $I,F,J,K$ are $(4,4,1,1)$. For a midpoint they are $(2,2,2,2)$, and for a last-column ray they are $(4,1,2,2)$. Each base distribution is uniform on its support.
* At the actual phases the outcomes can still be grouped into $n_B$ groups of equal mass for $R$, with one base support outcome per group. Within each group at most two outcomes have positive mass for $R$. Where only the original support occurs, assign the unused zeros arbitrarily to those groups. For a vertex the affected measurements each split one outcome on its incident edge. For a midpoint in either of the other two matchings of an edge measurement, the two occupied endpoints are on separate edges, each of mass $1/2$. On its own edge a real midpoint always has equal probabilities. For a $J$ or $K$ midpoint in $F$, one of the first two outcomes has mass $1/2$ and the last pair shares $1/2$. For the last-column rays the last $F$ pair carries all mass and each $J,K$ edge has mass $1/2$.
* Each constrained phase displacement $\delta_j$ splits a mass $\omega_j$ into fractions $\cos^2(\delta_j/2),\sin^2(\delta_j/2)$ in one group. Here $\omega_j=1$ for a vertex and for the $a$ displacement of a last-column ray, and $\omega_j=1/2$ otherwise. In particular the base support outcomes remain most probable within their groups in $R$. We have

$$
 L_R=\sum_j\omega_j\sin^2(\delta_j/2),\qquad
 \frac{\|\delta\|^2}{2\pi^2}\le L_R\le\frac{\|\delta\|^2}{4}.
 \tag{9}
$$

For any $\psi$ let $L'_\psi$ count the leakage when a largest outcome in each group is retained instead. The entropy of the group labels is at least $\log_2 n_B-2n_B t/\ln 2$. Indeed their probabilities $p$ differ from uniform by total variation at most $\sqrt t$. This follows by diagonalizing the difference of the two pure projectors, whose nonzero eigenvalues for distinct rays are $\pm\sqrt t$. Thus $\sum(p_i-1/n_B)^2\le2t$ and $\ln x\le x-1$ gives the claimed bound. Conditional entropy in a group bounds below one minus its largest conditional probability. Since $\sum n_B\le10$ and $\sum\log_2 n_B=4$,

$$
 L'_\psi\le\epsilon+32t,\qquad
 \sqrt{L_R}\le\sqrt{L'_\psi}+2\sqrt t.
 \tag{10}
$$

For the second inequality use the same retained outcomes as for $\psi$, decompose $R$ along $\psi$ plus an orthogonal vector of norm $\sqrt t$, and stack the four projected vectors. Optimizing the retained outcomes for $R$ can only reduce the leakage.

### The local least squares problem

For a given $R$ write $\psi=\sqrt{1-\|w\|^2}R+w$ with $w\perp R$, after a phase choice. Let $M$ stack the rows of the four base adjoints **outside** the supports. Let $N$ have column $j$ equal to the derivative of those rows applied to $R$ when displacement $j$ increases from zero. Set $G_0=M^\dagger M$ and $Z=\|w\|^2+\|\delta\|^2$. The following formulas use the full complex tangent space $R^\perp$ and real angle displacements:

$$
 \begin{aligned}
 (G_0-2I)(G_0-3I)&=6RR^\dagger,\qquad G_0R=0,\\
 w_*&=-\tfrac16(5I-G_0) M^\dagger N\delta,\\
 L_0=\|Mw+N\delta\|^2&=Q_R+\|M(w-w_*)\|^2.
 \end{aligned}
 \tag{11}
$$

Here is a direct way to check the finite algebra. Free phases do not affect the forbidden projectors. On a vertex only its two incident columns are retained in $J,K$, and both $I,F$ have full support. On a $J$ or $K$ midpoint the entire same-edge block is retained. On $AD,BC$ the retained $F$ pair is one whole sector, with fixed span. Thus in every case the free phases may be set to one when computing $M^\dagger M,M^\dagger N,N^\dagger N$. Derivatives occur only in bases with a displaced phase.

Use the unnormalized integer ray $r$ given by twice the vertex, the sum or difference of two doubled vertices, or twice a last-column ray. Let $s=r^\dagger r$, $m=2M$, $n=2\sqrt s\,N$, $g=m^\dagger m$ and $u=m^\dagger n$. Each entry lies in the Gaussian integers. To obtain column $j$ of $n$, set that phase to zero in the scaled rows, apply them to $r$ and multiply by $i$. This works because the original row annihilates $r$ and the phase is conjugated. Multiplication gives

$$
 s(g-8I)(g-12I)=96rr^\dagger,\qquad
 96Q_R=\frac{1}{4s}\delta^T\Re\!\left[96 n^\dagger n-u^\dagger(20I-g)u\right]\delta .
 \tag{12}
$$

For example the $AB$ midpoint gives the matrix with diagonal $(7,8,8)$ and off-diagonals $(-2\sigma,-2\sigma,0)$ in order $12,13,23$. The [integer check](verify.py) evaluates both identities for all 18 rows of the list, including both signs. The first identity ensures $G_0$ has eigenvalues in $\{2,3\}$ on the tangent space. Its inverse there is $(5I-G_0)/6$. Completing the square now gives (11) and the second formula of (12).

By (9) or direct differentiation, $\|N\delta\|^2=\sum_j\omega_j\delta_j^2/4$. Thus $\|w_*\|^2\le\|\delta\|^2/8$ by orthogonal projection and the lower singular value bound. Consequently

$$
 Z\le2\|w-w_*\|^2+\tfrac54\|\delta\|^2\le30 L_0,\qquad
 |\sqrt{L_\psi}-\sqrt{L_0}|\le 3Z .
 \tag{13}
$$

For the last inequality the normalization term costs at most $2\|w\|^2$. The stacked change in the adjoints applied to $w$ costs at most $\|\delta\|\|w\|$. The exponential Taylor remainder on $R$ costs at most $\|\delta\|^2/2$. Indeed within each basis the changing pieces are phase factors on orthogonal input and output subspaces, directly visible in the displayed matrices by separating the two columns in each pair into sum and difference. These estimates also follow using the Frobenius norm, as each phase coefficient matrix has norm one in that norm and disjoint entries from the others.

## 5. Global bounds

For the upper bound take $R$ attaining $D$. Equation (9) gives $L_R\le6D$. By the grouping above and concavity of binary entropy, $S(R)-4\le4h_2(L_R/4)$. If $6D\le2$, use $h_2(p)\le p\log_2(\mathrm e/p)$ and $\mathrm e<6$. Otherwise $6 f(D)>4$ by monotonicity on $[0,1]$ and $S\le8$. This proves the upper side of (1).

For the lower side take a pure state. When $\epsilon\le2^{-24}$ choose $R$ by (4). Equations (9)–(10) give

$$
 t\le2^{14}\epsilon,\quad L_R\le2^{20}\epsilon,\quad
 D\le Q_R\le2^{22}\epsilon,\quad Z\le2^{25}\epsilon .
 \tag{14}
$$

If $\epsilon=0$ then $D=0$ and $\psi$ is one of the listed rays with all its constraints satisfied. For $\epsilon\ge2^{-24}$ use $f(D)\le2$. For $2^{-36}\le\epsilon\le2^{-24}$ monotonicity gives
$f(D)\le f(2^{22}\epsilon)\le 16\cdot2^{22}\epsilon$.

Suppose now $0<\epsilon<2^{-36}$. Then $Z<2^{-11}$, so $3Z\le\sqrt{L_0}/2$ by (13), and $L_\psi\ge L_0/4\ge D/4$. At the actual phases, each base support outcome in $R$ has probability at least $1/8$ by the equal-mass grouping and $\cos^2(\delta_j/2)\ge1/2$. Each excluded outcome has probability at most $2^{-16}$ by (14). Each probability changes by at most $\sqrt t<2^{-11}$ in $\psi$. Thus the retained outcomes are still largest, $L_\psi=L'_\psi\le(1+32\cdot2^{14})\epsilon<2^{-16}$, and each group has mass at least $1/8$ by total variation from its uniform label distribution. An excluded outcome of probability $p$ contributes at least $p\log_2(1/(8p))$ to conditional entropy. Therefore, treating zero leakage by continuity,

$$
 (1+32\cdot2^{14})\epsilon\ge
 L_\psi\big(\log_2(1/L_\psi)-3\big)
 \ge \tfrac12 L_\psi\log_2(1/L_\psi)
 \ge \tfrac18 D\log_2(4/D).
 \tag{15}
$$

This finishes (1) for pure states. Concavity gives the same lower bound for arbitrary mixtures. At equality $S=4$, every pure component must attain four with identical distributions by strict concavity in probabilities. Distinct eligible rays have distinct supports. Vertices are identified by the two deterministic outcomes, the last-column rays by $F$, and midpoints by their two standard coordinates and the relative sign, which changes the $F$ support. Thus no mixed state attains four.

## 6. The sharp asymptotic and a finite refinement

For each ray calculate $w_*$ from (11) using its own displacements. When $\|w_*\|<1$, form the trial vector

$$
 \widehat\psi_R=\sqrt{1-\|w_*\|^2}\,R+w_* .
$$

Let $\widehat q$ be the smallest actual entropy sum at these vectors, including the uncorrected rays as additional trials. We prove

$$
 0\le\widehat q-q=O\!\left(\frac{D}{\log_2(1/D)}\right).
 \tag{16}
$$

Take $D$ positive and tending to zero, and put $\ell=\log_2(1/D)$. For a true pure minimizer, (1) ensures $\epsilon=O(D\ell)$, so (14) gives $Z=O(D\ell)$ and (10), (15) give $L_\psi=O(D\ell)$ and $L_\psi\log_2(1/L_\psi)=O(D\ell)$. Since $\log_2(1/L_\psi)\ge\ell/2$ for sufficiently small $D$, we obtain $L_\psi=O(D)$ and $Z=O(D)$ by (13). This conclusion applies to some ray in the list even if the nearest equality type changes along the sequence. For the trial from a ray minimizing $Q_R$ one also has $Z=O(D)$ by (3) and (11).

For any fixed bound on $Z/D$ write the entropy in the chart of Section 4 as

$$
 S(\psi)-4=\ell L_0+B(w,\delta),\qquad
 |B|=O(D),\quad \|\nabla_w B\|=O(\sqrt D).
 \tag{17}
$$

The derivative is taken in the real coordinates of the complex tangent space. To verify (17), a forbidden amplitude $z$ has size $O(\sqrt D)$ and bounded first derivatives. Its entropy is $\ell |z|^2-D\,|z/\sqrt D|^2\log_2|z/\sqrt D|^2$. The second term and its gradient have the stated bounds because $|u|^2\log_2|u|^2$ is continuously differentiable on bounded disks, including the origin. Replacing the total leakage by $L_0$ costs $O(D^{3/2}\ell)$ and derivative $O(D\ell)$ by Taylor expansion of the amplitudes, whose linear parts are $Mw+N\delta$ and whose second derivatives are bounded. The remaining outcomes are bounded away from zero. Their combined entropy has constant term four and zero first differential at base, since within each basis the positive probabilities there are equal and their sum has zero first differential. Taylor's theorem gives the remaining estimates. All bounds are uniform by the finite list, compact free phase circles and fixed base support sizes.

Equation (17) at the true minimizer gives the lower side of (2) by $L_0\ge Q_R\ge D$. Taking the trial for a ray attaining $D$ gives the upper side. For (16) use the ray found for the true minimizer. The segment from its $w$ to $w_*$ stays in $Z=O(D)$. By (11) and (17),

$$
 S(\widehat\psi_R)-S(\psi)
 \le -2\ell\|w-w_*\|^2+O(\sqrt D)\|w-w_*\|
 \le O(D/\ell).
$$

This yields (16) without a separation hypothesis on the competing quadratic costs.

## 7. An exact segment of the critical line

**Theorem 2.** Suppose $b=c=d=e=i$ and $a=i\exp(ix)$ with $|x|\le 2^{-20}$ radians. Write $g(u)=h_2(\sin^2(u/2))$. Then

$$
 q=4+\min_{y\in\mathbb R}\{g(x-y)+2g(y)\}.
 \tag{18}
$$

There is a unique minimizing $y$ modulo $\pi$, represented on the segment joining $0$ and $x$. Exactly two rays minimize the entropy sum, represented by

$$
 \psi_y^\sigma=(1,-1,\sigma i\exp(iy),-\sigma i\exp(iy))^T/2,\qquad \sigma=\pm1 .
$$

The result is unchanged by independent sign changes of the phases. This proves a segment of the numerical curve in Scacchetti §6.2, with a deliberately small explicit interval. In particular (2) gives $q-4=(x^2/6)\log_2(1/x^2)+O(x^2)$ there as $x\to0$. No claim about the entire line or the five-measurement conjecture is needed.

**Localization.** Direct substitution gives $S(\psi_y^\sigma)=4+g(x-y)+2g(y)$. The trial $y=0$ gives $\epsilon=q-4\le g(x)\le 2^{-42}\log_2(\mathrm e\,2^{42})<2^{-36}$. By (14) the ray in (4) has $L_R\le2^{-16}$. Any vertex or midpoint has an imaginary phase constrained to be real, hence $L_R\ge1/4$ by (9). The pure minimizer is therefore in a projective ball of angular radius $1/512$ around a last-column ray $R$ at $x=0$, because $\sqrt t\le2^{-11}$. Angular distance between rays is $\arccos|\langle u,v\rangle|$.

**Stationary points.** The function $g$ is even, $\pi$-periodic and increasing on $[0,\pi/2]$. A scalar minimizer must have distance to $0$ modulo $\pi$ at most $|x|$, by comparison with $y=0$. A representative on the opposite side from $x$ cannot improve the value at zero. Thus a scalar minimizer lies between $0$ and $x$, and its derivative vanishes by unrestricted minimization. The corresponding vectors lie inside the two balls.

They are stationary in the full state space of pure rays. To see this, let $U$ be spanned by $u=(1,-1,0,0)^T/\sqrt2$ and $v=(0,0,1,-1)^T/\sqrt2$. In $U$ take the state $\cos s\,u+\sigma i\exp(iy)\sin s\,v$. The four entropies there are

$$
 1+h_2(\cos^2s),\quad h(\sin(2s)\cos(x-y)),\quad
 1+h(\sin(2s)\cos y),\quad 1+h(\sin(2s)\cos y).
$$

At $s=\pi/4$ the derivative in $s$ vanishes by reflection symmetry and differentiability in amplitudes, and the derivative in $y$ vanishes by choice. In a direction perpendicular to $U$, the first variation of $H_I$ vanishes by uniformity. For $F$ the only possibly occupied columns are in $U$. For $J,K$ the two rays $\psi_0^+,\psi_0^-$ have disjoint pairs of support outcomes, each uniform on its pair. At $\psi_y^\sigma$ the probabilities are constant within each pair, and projecting onto either pair gives a multiple of the corresponding ray in $U$. Thus the first variations of both entropies in such a direction also vanish. An outcome of zero amplitude has zero first derivative of entropy.

**Uniqueness in each ball.** Join any two distinct rays in one ball by the shorter projective geodesic. Choose unit representatives with real positive inner product. The path has a unit-speed lift $v(s)$ in their complex span with $v''=-v$ and $\langle v,v'\rangle=0$. To check that the arc stays inside the ball, let $P$ project onto the complex span of the endpoints. The function $|\langle R,v(s)\rangle|^2$ is a sinusoid of frequency two with mean $\|PR\|^2/2\le1/2$. Its superlevel intervals above $\cos^2(1/512)>1/2$ are separated by gaps greater than $\pi/2$, so the endpoints are in the same interval.

Write $p_j,q_j$ for the probabilities of $v,v'$ over the stacked four measurements. Wherever the active probabilities are positive,

$$
 (\ln2)S''=2\sum_j q_j\ln(1/p_j)-2(\ln2)S-\sum_j(p'_j)^2/p_j .
$$

The last sum is at most $4\sum q_j=16$. In the forbidden rows at the center, each actual amplitude of $v$ is at most $1/512+2^{-20}$ by a phase choice and the operator norm change of $F$. Thus $p_j<\exp(-10)$ there. By (11), the sum of the corresponding $q_j$ at the actual phases is at least

$$
 2(1-|\langle R,v'\rangle|^2)-2|x|
 \ \ge\ 2\cos^2(1/512)-2|x|>1.9 .
$$

The subtraction bounds the change in the forbidden $F$ projector. Since $S\le8$, the lower bound $2\cdot10\cdot1.9-16\ln2-16$ for $(\ln2)S''$ is positive. Identically vanishing amplitudes have $q_j=0$ and may be omitted. The other zeros are isolated along this arc, and the first derivative is continuous there. Strict convexity along every such arc follows.

Hence each ball has at most one stationary ray. The two constructed stationary rays have equal value and the global pure minimum must occur in one ball. This proves (18), uniqueness modulo $\pi$ in the scalar problem, and the pure-state assertion. Strict concavity excludes mixtures of the two since their $F$ distributions differ.

## Reproduction and scope

The [verification script](verify.py) checks the finite matrix reductions, the rational constants and two deliberately corrupted inputs. Its [output](check_output.txt) is supplementary. The arguments above cover arbitrary phases, including vanishing sector weights, and arbitrary density matrices. The original four-bit result and pure equality classification are prior work. The additional claims here are the quantitative four-measurement bound, its sharp local form, the finite refinement and the exact critical segment.
