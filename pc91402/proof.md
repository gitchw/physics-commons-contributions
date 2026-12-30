# A real-zero obstruction and five quantitative memory gaps

## 1. Setting and results

Use the normalization of [Physics Commons PC-91402](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91402).
The real, axisymmetric scalar radiation derivative is $\sum_{i=1}^r h_i(u)p_i(x)$ with $x=\cos\theta$, real orthonormal $h_i$ in $L^2(\mathbb R,du)$, and real polynomials $\deg p_i\le J$. Integration of its square over time gives $f=\sum_i p_i^2$. Conversely, any such tuple is realized by taking orthonormal real time functions, for example normalized functions supported on disjoint time intervals. Impose

$$
 M_0(f)=1,\qquad M_1(f)=1/2,\qquad M_i(g)=\int_{-1}^1 x^i g(x)\,dx.
$$

Only the scalar null contribution to electric displacement memory is included. Write $n=2J$, $\rho=(2+3x)/4$, $a_\ell=\ell+1/2$, $d_\ell=(\ell-1)\ell(\ell+1)(\ell+2)$ and $D_\ell=a_\ell d_\ell$. For the Legendre expansion $g=\sum c_\ell(g)P_\ell$ with $P_\ell(1)=1$, the problem's quadratic form is

$$
 \mathcal E(g)=\sum_{\ell=2}^{n}\frac{c_\ell(g)^2}{D_\ell},
 \qquad c_\ell(g)=a_\ell\int_{-1}^1 P_\ell g.
$$

Use $\langle\cdot,\cdot\rangle_E$ for its polarization and $\|\cdot\|_E$ for its square root. This is a norm on differences with both moments zero. Every feasible $f$ has $c_0=1/2$ and $c_1=3/4$.

We use the reduction of [Zhang and Cui, pp. 2 and 6](https://github.com/DelicateNorman/scalar-memory-pulses/blob/cf66b1a18d1e03291778faee506432c599fac7ca/proof.tex). For two time functions the densities are precisely the globally nonnegative real polynomials of degree at most $n$ on the fixed moment slice. Indeed the real roots have even multiplicities, and splitting half of each real multiplicity and one side of each complex conjugate pair gives $f=|p+iq|^2$ with $\deg p,\deg q\le J$. This includes zeros outside the physical interval. Both minima exist by compactness of the amplitude coefficients under the mass constraint. The density $3(1+x)^2/8$ witnesses feasibility for $J\ge1$. Strict convexity on the slice makes the two-function minimizer $F$ unique. Thus equality of the minima holds exactly when $F$ is a polynomial square.

**Theorem 1.** For every integer $J\ge1$, let $k$ count the distinct finite real roots of $F$ on the whole line and let $m$ count those in $(0,1)$. Then

$$
 E_1(J)=E_2(J)\quad\Longrightarrow\quad J-k\le 2m+4.
$$

In particular, equality would require $k\ge\lceil(J-4)/3\rceil$. The converse of the displayed implication is not asserted.

**Theorem 2.** For each of the following five cutoffs, $E_1(J)-E_2(J)>10^{-11}$. All real roots of $F$ are double. The table gives the complete counts, one northern zero per row, and the integer part of the scaled two-function minimum. The southern count is on $(-1,0)$. There are no roots at $-1,0,1$.

| $J$ | $\lfloor 10^{18}E_2\rfloor$ | $k$ | South | Exterior | Northern zero |
|---:|---:|---:|---:|:---|:---|
|21|243656942906446|13|12|none|$(0.163,0.164)$|
|22|243656705518012|14|12|one above $1$|$(0.163,0.164)$|
|23|243566794157344|14|13|none|$(0.149,0.150)$|
|24|243565580315373|15|13|one below $-1$|$(0.149,0.150)$|
|25|243504554164038|15|14|none|$(0.137,0.138)$|

Here $J-k>6=2m+4$, so the counts alone suffice for strictness by Theorem 1. The numerical lower bound on the difference has a separate proof in Section 4. The table extends the [proposers' certified range](https://github.com/OpenRSI-Foundation/physics-commons/issues/13959) of strictness from $3\le J\le20$ to $3\le J\le25$ when the results are combined. We do not settle all $J\ge26$.

## 2. Proof of Theorem 1

Assume $F=p^2$, with $1\le d=\deg p\le J$. Let $e$ count the distinct real roots outside the **open** interval $(-1,1)$, including the endpoints. Set $\eta=1$ if $d<J$ and $\eta=0$ otherwise. Let $A$ be the monic product of the $k$ distinct real linear factors of $p$, with empty product one.

### Stationarity and sign changes

Set $T=\sum_{\ell=2}^n c_\ell(F) P_\ell/d_\ell$. Then $\int Tq=\langle F,q\rangle_E$, where integrals without limits are on $[-1,1]$. If $q$ is divisible by $A$, has degree at most $n-\eta$, and has both moments zero, we claim $\int Tq=0$.

For this step use the strictly positive, feasible, full-degree polynomial

$$
 B(x)=\frac{5+12x+9x^2}{16}+\frac1{16}\left(P_J(x)^2-\frac1{2J+1}\right).
$$

The quadratic part has minimum $1/16$ and the two prescribed moments. Legendre orthogonality and parity show that the correction has zero moments. Its lower bound $-1/[16(2J+1)]$ preserves strict positivity. For each $\epsilon>0$, the directions $\pm q+\epsilon(B-F)$ are strictly positive at every real zero of $F$. For either direction $v$, $F+sv$ is globally nonnegative for sufficiently small $s>0$. On a compact interval this follows by continuity near the finitely many zeros and a positive minimum elsewhere. At infinity divide by $(1+x^2)^J$. If $d=J$ the normalized $F$ has positive limit. If $d<J$ the normalized direction has positive limit because $\deg q<n$. Thus the same conclusion holds on the tails. Differentiating at $s=0$ for both directions and letting $\epsilon$ decrease to zero proves the claim.

On the space $A\,\mathbb R[x]_{\le n-\eta-k}$ the functional $q\mapsto\int Tq$ consequently factors through $(M_0,M_1)$. Extending the linear functional on the image to $\mathbb R^2$ gives an affine correction $W=T+\alpha+\beta x$ such that

$$
 \int W A h=0\qquad(\deg h\le n-\eta-k).
$$

The polynomial $W$ has degree $2d$ and is nonzero. Orthogonality forces $WA$ to change sign at least $n-\eta-k+1$ times in $(-1,1)$. Otherwise multiplying by the product of the sign-changing linear factors gives a nonzero integral of constant sign. Since $A$ contributes at most $k-e$ such changes, $W$ has at least $s=2J-2k+e+1-\eta$ distinct interior zeros.

### The angular operator shifts oscillations north

Write $Y=(1-x^2)^2W''$. The Legendre identity $((1-x^2)^2P_\ell'')''=d_\ell P_\ell$ follows by differentiating the Legendre equation. Thus $Y''=p^2-\rho$ and $Y=Y'=0$ at both endpoints. For $-1<x\le0$ direct integration gives

$$
 Y(x)=\int_{-1}^x(x-u)p(u)^2\,du-\frac{x(1+x)^2}{8}>0 .
$$

The integral is strictly positive even at $x=0$. Rolle's theorem gives at least $s-2$ distinct zeros of $W''$ in $(-1,1)$, hence that many zeros of $Y$ in $(0,1)$. The double endpoint condition at $1$ preserves this lower bound upon differentiating twice. Indeed $r$ interior zeros of $Y$ give $r$ interior zeros of $Y'$ using $Y(1)=0$, then $r$ of $Y''$ using $Y'(1)=0$. A nonpositive lower bound is vacuous. Consequently the number $L$ of distinct solutions of $p^2=\rho$ in $(0,1)$ satisfies

$$
 L\ge 2J-2k+e-1-\eta .
$$

### The square limits the number of crossings

The derivative of $p/\sqrt{|\rho|}$ away from $-2/3$ vanishes exactly at the zeros of $H=2\rho p'-\rho' p$, of degree $d$. Let $l$ and $b$ count the distinct roots of $p$ on $(-\infty,0]$ and $[1,\infty)$, respectively. They satisfy $l+b=k-m$. Splitting the first interval at $-2/3$ and using Rolle between successive roots on each side gives at least $l-2$ zeros of $H$ there. A root exactly at the splitting point is itself a zero of $H$. The right interval gives at least $b-\mathbf 1_{b>0}$ more.

Within $(0,1)$ the $m$ zeros of $p$ split the interval into $m+1$ pieces of fixed sign. On each, the crossings solve just one of $p/\sqrt{\rho}=1$ or $p/\sqrt{\rho}=-1$. Hence Rolle gives at least $L-m-1$ distinct zeros of $H$ in $(0,1)$. Adding the three disjoint counts yields

$$
 L\le d-k+2m+3+\mathbf 1_{b>0}.
$$

Combining both bounds and using $d+\eta\le J$ and $\mathbf 1_{b>0}\le e$ proves Theorem 1. The proof permits multiple roots, zero leading coefficients at the prescribed cutoff, and exterior zeros.

## 3. Exact energy brackets from approximate sites

Take arbitrary real sites $t_i$ with positive weights $w_i$. In the spirit of the proposal's contact kernel, form

$$
 K(x,t)=\sum_{\ell=2}^n D_\ell P_\ell(x)P_\ell(t),\qquad
 U(x)=\rho(x)+\sum_i w_i K(x,t_i).
$$

We do **not** require $U$ to be feasible or the sites to be exact zeros. For any moment-free polynomial $q$ of degree at most $n$, $\langle U,q\rangle_E=\sum_i w_i q(t_i)$ by expansion. For every feasible $g$ this gives the identity

$$
 \mathcal E(g)-L_0=\|g-U\|_E^2+2\sum_i w_i g(t_i),
 \qquad L_0=-\mathcal E(U)-2\sum_i w_i\rho(t_i).
$$

Indeed apply reproduction to $g-\rho$ and expand the square. Global positivity gives a lower bound $L_0$. In each row the verifier constructs a feasible $V$ satisfying

$$
 0\le\mathcal E(V)-L_0=\|V-U\|_E^2+2\sum_iw_i V(t_i)<\delta=10^{-41}.
 \tag{1}
$$

In particular $\mathcal E(V)-\delta<E_2\le\mathcal E(V)$, which certifies every displayed energy bin by rational comparisons. Both $\|V-U\|_E$ and $\|F-U\|_E$ are smaller than $\sqrt{\delta}$.

### Integer witness format

In `witnesses.json` put $B_0=2^{158}$. For an interior integer pair $(a,b)$ use $(t,w)=(a/B_0,b/B_0)$. For an exterior pair use $t=B_0/a$ and $w=(b/B_0)(a/(2B_0))^n$. These are exact real-line evaluations. The second encoding stores a small weight and a large argument efficiently. The field `coefficients` stores integers $b_\ell$ in order from $2$ through $n$. Define

$$
 V=(1-\epsilon)\left(\rho+\sum_{\ell=2}^n (b_\ell/B_0) P_\ell\right)
 +\epsilon\left(\frac{5+12x+9x^2}{16}+P_J^2-\frac1{2J+1}\right),
 \qquad \epsilon=2^{-136}.
$$

This small correction lifts the rounded candidate near contacts while preserving the moments. The actual $V$ is tested on the entire line. All inputs used in the proof are integers or explicit rationals. Search precision has no role in (1).

The code expands the Legendre polynomials by Rodrigues' formula, integrates monomials for both moments and projects $V$ back onto every Legendre mode. Independently it evaluates the Legendre polynomials at the sites with their three-term recurrence. Thus the squared residual in (1) is computed as

$$
 \sum_{\ell=2}^n\frac{\big(c_\ell(V)-D_\ell\sum_i w_iP_\ell(t_i)\big)^2}{D_\ell}.
$$

## 4. A quantitative exclusion of every single square

Suppose $g=p^2$ were feasible with $\mathcal E(g)\le\mathcal E(V)+\gamma$, $\gamma=10^{-11}$. The identity in Section 3, the triangle inequality and positivity imply

$$
 |p(t_i)|\le\sqrt{\frac{\gamma+\delta}{2w_i}},\qquad
 \|g-V\|_E^2\le(\sqrt{\gamma+\delta}+\sqrt\delta)^2<\tau=\frac{101}{100}\gamma.
$$

Cauchy–Schwarz gives $|g(x)-V(x)|\le\sqrt{\tau K(x,x)}$. Write $Q=1/4$ and $S=\sum_{\ell=2}^n D_\ell$. The verifier proves $V>Q$ on $[Q,1]$ and $\tau S<Q^2$. By $|P_\ell(x)|\le1$ on the physical interval, $g>0$ on $[Q,1]$. Choose the overall sign of $p$ positive there.

Use all interior sites together with the integers in `north` divided by $10^5$. There are $J+2$ distinct abscissae $x_i$. At the interior sites allow both signs within the first displayed bound. At the additional points take the square roots of the interval

$$
 [\max(0,V(x)-\sqrt{\tau K(x,x)}),\,V(x)+\sqrt{\tau K(x,x)}].
$$

All these additional points belong to $[Q,1]$ except the last, $x=0$, where both signs are tested separately. The leading coefficient of the interpolant of degree at most $J+1$ through the amplitude values must vanish since $\deg p\le J$. Equivalently

$$
 \sum_i\frac{p(x_i)}{\prod_{h\ne i}(x_i-x_h)}=0.
$$

For both choices of the sign at zero, interval summation excludes zero in every row. The rational square root enclosures use $s=10^{32}$ and $m=\lfloor\sqrt{\lfloor s^2 y\rfloor}\rfloor$ for $y\ge0$, yielding $[m/s,(m+1)/s]$. No sign restriction is placed on a region containing a possible contact. This contradiction proves $E_1>\mathcal E(V)+\gamma\ge E_2+\gamma$, using attainment of $E_1$. This argument uses only (1), feasibility, the sign interval and the interpolation checks.

## 5. Proving the real zero counts for the exact minimizer

### Exclusion and curvature

Put $e_0=10^{-15}$. By (1), $\|F-V\|_E<2\sqrt\delta$ and $4\delta S<e_0^2$ in every row. Cauchy–Schwarz on the coefficients gives $\sum_{\ell=2}^n |c_\ell(F-V)|<e_0$. Consequently on $[-1,1]$,

$$
 |F-V|<e_0,\qquad |F''-V''|< e_0\, d_n/8 .
$$

For the derivative bound, iterating $P'_{\ell+1}-P'_{\ell-1}=(2\ell+1)P_\ell$ expresses $P_\ell''$ as a nonnegative combination of Legendre polynomials with coefficient sum $P_\ell''(1)=d_\ell/8$. On $|x|\ge1$ the corresponding bounds are $e_0 P_n(x)$ and $e_0 P_n''(x)$. Indeed $n$ is even, and for $z\ge0$ the coefficients in

$$
 P_\ell(1+z)=\sum_{h=0}^\ell \binom{\ell}{h}\binom{\ell+h}{h}(z/2)^h
$$

increase weakly with $\ell$. The same comparison holds after differentiation twice, and parity handles the other side.

Around each interior site take a window of radius $10^{-6}$ and around each exterior site one of radius $10^{-3}$. The verifier checks disjointness and strict positivity of $V-e_0$ on the physical complement of these open windows and of $V-e_0P_n$ on the exterior complement. It checks $V''-e_0 d_n/8>0$ in the interior windows and $(V-e_0P_n)''>0$ in the exterior windows. Therefore a real zero of $F$ must be inside a window. There is at most one in each by strict convexity and nonnegativity, and such a zero is double by the curvature bound. The terminal ray tests also give a strictly positive leading coefficient of $V-e_0 P_n$, so $F$ has full degree.

### Forcing a contact in each window

Let $T_0$ be the set of sites, $k_0$ its size, and $t$ a designated site. Let $I_t=(a,b)$ be centered at $t$ with radius $10^{-3}$ for an interior site or $1$ for an exterior one. This enlarged interval misses every other window, as checked by rational comparisons. Define

$$
 H_t(x)=(x-a)(b-x)
 \left[(1-x)^{J-k_0-1}\prod_{s\in T_0\setminus\{t\}}(x-s)\right]^2 .
$$

Positive rescalings clear denominators. Choose $R(x)=x^2+c x+d$ with $M_0(H_t R)=M_1(H_t R)=0$. The code solves this two by two system exactly, checks the determinant is nonzero, and rechecks both moments for the rescaled polynomial $q=H_t R$ of degree at most $2J$. It verifies $R(Q),R(1)>0$ and $Q<-c/2<1$. Monicity then gives $R>0$ off $[Q,1]$. Thus $q\le0$ outside $I_t\cup[Q,1]$.

The decisive tested inequality for every site is

$$
 w_t q(t)>0,\qquad (w_t q(t))^2>\frac{\delta}{24}\int_{-1}^1 q^2.
$$

At all other sites $q$ vanishes. Since $d_\ell\ge24$ for $\ell\ge2$, Legendre orthogonality gives $\mathcal E(q)\le\int q^2/24$. By (1) and reproduction,

$$
 \langle F,q\rangle_E
 \ge w_t q(t)-\|F-U\|_E\|q\|_E>0 .
$$

If the window of $t$ contained no zero, $F$ would be strictly positive on the closure of $I_t$ by the exclusion tests and separation of windows. It is also strictly positive on $[Q,1]$ by $V>Q$ and the uniform bound. Hence $F-\lambda q$ would be feasible for all sufficiently small $\lambda>0$, using compactness on these two closed intervals and $q\le0$ elsewhere. Its cost would decrease to first order, a contradiction. This proves existence in every window, including those outside the physical interval. The zero counts and northern brackets in Theorem 2 follow.

## 6. How positivity is certified

The verifier uses ascending coefficient lists. It clears denominators by positive multipliers. On a ray $x\ge0$, nonnegative coefficients with strictly positive constant and leading terms suffice. Otherwise it tests both transformed polynomials, where $d$ is the list degree,

$$
 (2+t)^d p(t/(2+t)),\qquad p(1+2t),\qquad t\ge0 .
$$

Their images cover $[0,1]$ and $[1,\infty)$ including the limiting endpoint. The reversed coefficient list, translation by one and powers of two implement the first transformation. Each branch must pass, and reaching the depth cap fails the proof. A closed interval $[a,b]$ uses $x=a+(b-a)/(1+t)$ with the denominator cleared. The constant and leading terms check the two endpoints. Reflection and translation give the remaining rays. Thus no minimum is inferred from sampling.

The attached `verify.py` implements these tests with integers and rational fractions. The eight rejection tests exercise weights, a displaced site, a bad leading mode, repeated or out-of-range interpolation points, two interior sign failures and a missing forcing signal. The inputs in `witnesses.json` and the full output in `check_output.txt` suffice for a replay.
