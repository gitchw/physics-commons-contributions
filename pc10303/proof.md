# Recovering a generic finite Fourier perturbation of a disk from grazing maxima

## 1. Result

Write $h$ for support as a function of the outward normal angle, $R=h+h''$ for the radius of curvature and $\langle\cdot\rangle$ for angular mean. Fix **any integer $N\ge9$**. Work in the class $\mathcal P_N$ of tables with $R>0$ and support a real trigonometric polynomial of degree at most $N$. Normalize by translation and by setting the perimeter to $2\pi$. Thus

$$
 h_z(x)=1+f_z(x),\qquad
 f_z(x)=\sum_{2\le |n|\le N} z_n e^{inx},\qquad z_{-n}=\overline{z_n}.
$$

The omitted first harmonics are translations. The perimeter is $\int R=\int h$. Equivalently one may impose the cutoff on $R$, since its coefficients in these modes are $(1-n^2)z_n$. Put $\|z\|^2=\sum_{n=2}^N |z_n|^2$. Rotations and reflections act by $z_n\mapsto e^{in\alpha}z_n$ and conjugation. All congruence claims allow both. Write $M_q=M_\Omega(1/q)$ with the sign convention of [PC-10303](https://openrsi.foundation/openrsi-physics/commons/p/PC-010303/).

**Theorem.** Set $J=24N(2N+1)$.

1. There is an open dense full-measure subset $U_N$ of the unit sphere of directions, specified in Section 6. For every compact $K\subset U_N$ there exists $\eta_K>0$ such that if $z=\lambda v$, $v\in K$, $0<\lambda<\eta_K$, then the table is determined up to congruence **among all of $\mathcal P_N$** by its grazing maxima. The competitor need not be close to this table or to a circle, have degree exactly $N$, or satisfy any genericity condition.
2. At almost every normalized table in $\mathcal P_N$, without a smallness assumption, the same data give local uniqueness up to congruence and only finitely many congruence classes in $\mathcal P_N$ globally. Here measure is Lebesgue measure in the real and imaginary coefficients. These conclusions hold on an open dense set of full measure.

In both parts it suffices that along **any common unbounded sequence** of integers $q$ the two maxima differ by $o(q^{-J})$. In particular exact equality on the interval in PC-10303 suffices. The perimeter before normalization is recovered by taking the limit, as follows by scaling Section 2. The proof uses finitely many asymptotic coefficients as necessary consequences of the data. It makes no inference from a shared formal series to equality of functions on an interval.

The result gives families of arbitrarily large dimension. It leaves open comparison with unrestricted smooth tables, and gives no uniform smallness threshold over the exceptional directions. The second assertion allows more than one isolated class.

## 2. From actual maxima to analytic coefficient functions

We give the details to justify differentiating **coefficients** in the table parameters. Throughout this section $h$ is normalized. Use the positive perimeter version of the Bialy–Mironov generating function, as in [Baranzini, Bialy and Sorrentino, §3.1.1, (12)](https://arxiv.org/pdf/2509.06915), with the action sign reversed.

For $x\le y\le x+2\pi$ put

$$
 S(x,y)=2\sin((y-x)/2)\,h((x+y)/2),\qquad
 L(x,y)=\int_x^y h(s)\,ds-S(x,y).
$$

For $q\ge3$ the maximum of $\sum S(x_j,x_{j+1})$ over nondecreasing lists with $x_q=x_0+2\pi$ equals $M_q$. Here is a direct check. Put $e(x)=(\cos x,\sin x)$ and let $T=e'$. Choose the support points $X_j$ at the mid-angles of $(x_{j-1},x_j)$ in cyclic order. Then

$$
 \sum S=\sum X_j\cdot(T(x_{j-1})-T(x_j))
       =\sum (X_{j+1}-X_j)\cdot T(x_j).
$$

This is bounded by the maximal inscribed ordered perimeter. Conversely such a maximal polygon exists and has distinct vertices, since inserting a vertex strictly increases length on a nontrivial arc. Its oriented edge directions $T(x_j)$ turn once and are ordered. Replacing its vertices by the support points in the displayed projection can only increase that projection. Finally the maximizing polygon satisfies specular reflection by tangential stationarity and convexity, and every single-winding trajectory gives an ordered polygon. This proves the claim, including the comparison with periodic rays.

Write $\delta=2\pi/q=2t$. Then $2\pi-M_q$ is the minimum total $L$. We construct formal increasing lifts $u(x+2\pi)=u(x)+2\pi$ stationary for

$$
 \mathcal E_\delta(u)=
 \langle L(u(x-\delta/2),u(x+\delta/2))\rangle .
$$

The signed formula for $L$ extends across the diagonal. In midpoint $b$ and gap $l$,

$$
 L= R(b)l^3/24+(R''(b)-R(b))l^5/1920+O(l^7).
$$

Put $A=\langle R^{1/3}\rangle$ and $H'=R^{1/3}/A$, choosing $\langle H(x)-x\rangle=0$. Use $V=H\circ u$. The leading term of $\delta^{-3}\mathcal E_\delta$ is $A^3\langle (V')^3\rangle/24$ and the expansion has only even powers. At $V=x$ the first variation is zero and the linearized gradient for angular mean pairing is $-(A^3/4)\partial_x^2$. It is invertible on periodic mean-zero functions.

Consequently the projected gradient equation has a unique formal solution
$V=x+\sum_{j\ge1}\delta^{2j}V_j$ with $\langle V_j\rangle=0$. At each order subtract the mean of the known forcing and invert this same second derivative, using two periodic integrations. The remaining constant in the gradient vanishes to each order because replacing $V(x)$ by $V(x+c)$ preserves the functional, and $\langle V'\rangle=1$. The change back to $u$ is invertible. In particular, no solvability condition on the shape is being imposed. Each finite coefficient is real analytic in the finite table parameters on $R>0$. Indeed the operations are differentiation, integration on a compact circle, positive real powers, composition and inversion of the analytic lift $H$ with derivative bounded locally away from zero. The analytic inverse function theorem on finitely many overlapping arcs gives local analytic dependence uniformly on the circle.

**Comparison for a truncated lift.** Truncate to sufficiently high order for any prescribed $B$, using $u=H^{-1}\circ V$. For small $\delta>0$ this is increasing and $F(u(x))=u(x+\delta)$ defines a lift with $0<F(a)-a<2\pi$. The unscaled first variation gives, uniformly,

$$
 L_y(F^{-1}(a),a)+L_x(a,F(a))=O(\delta^B).
$$

This follows by Taylor expansion of the two shifted terms in the gradient, with smooth remainders. Choose a primitive $P$ of the periodic function $a\mapsto L_y(F^{-1}(a),a)$. Its increment over a turn is constant. For fixed $a$, $L(a,b)-P(b)+P(a)$ has its minimum on $[a,a+2\pi]$ at $b=F(a)$. In fact

$$
 L_{xy}(a,b)=-\tfrac12 R((a+b)/2)\sin((b-a)/2)<0
$$

in the interior, so $L_y(a,b)-L_y(F^{-1}(b),b)$ changes from negative to positive there. The minimum as a function of $a$ has derivative equal to the displayed first variation and hence oscillation $O(\delta^B)$. More explicitly, if the minimum ranges from $c$ to $c+e$ with $e=O(\delta^B)$, every list costs at least $qc+P(2\pi)-P(0)$, and the list from the lift costs at most $q(c+e)+P(2\pi)-P(0)$. The increments of $P$ telescope for every list. The latter list attains each individual minimum and closes after $q$ steps. Averaging these lists over the initial $x$ therefore gives

$$
 (2\pi-M_q)/q=\mathcal E_\delta(u)+O(\delta^B).
$$

This proves the expansion for the true maximum to any fixed order. No invariant annulus or convergence of an infinite normal form is needed.

For later use its first terms are

$$
 \mathcal E_\delta=
 \frac{A^3\delta^3}{24}
 -A^4\delta^5\left(
   \frac{\langle R^{-1/3}\rangle}{1920}
   +\frac{\langle (R')^2 R^{-7/3}\rangle}{2160}
 \right)+O(\delta^7). \tag{1}
$$

Indeed the correction to $u_0=H^{-1}$ first enters beyond order five by stationarity. For $u=u_0$ the coefficient at order five before integration by parts is

$$
 \left\langle
 \frac{R'(u)u''(u')^3+R(u)(u')^2u'''}{192}
 +\frac{(R''(u)-R(u))(u')^5}{1920}
 \right\rangle .
$$

The first numerator averages to $-2\langle R(u)u'(u'')^2\rangle$. Use $u'=A R(u)^{-1/3}$ and change variables to $u$. The derivative-square coefficient is $-1/864+1/1440=-1/2160$ after taking out $A^4$.

Define $\mathcal J(z)$ to be the Taylor coefficients through degree $J$ in $t$ of the formal series
$$
 W(z,t)=\frac{2t-\mathcal E_{2t}}{2\sin t}\sim\frac{M_q}{2q\sin(\pi/q)},\qquad t=\pi/q .
$$
Here $\sim$ denotes the full asymptotic prescription. At the disk $W=1$. Since $2q\sin(\pi/q)\to2\pi$, the hypothesis on the differences implies equality of $\mathcal J$ by successive coefficient comparison. In particular (1) is shared. This construction uses no differentiation of maxima at a fixed rational rotation.

## 3. Meromorphic weights of the shape derivatives

Write $z=\lambda v$, $f=f_v$ and $u=x+w$. Use the centered difference and mean
$$
 Dw=(w(x+t)-w(x-t))/2,\qquad Bw=(w(x+t)+w(x-t))/2.
$$

Their multipliers are $i\sin(nt)$ and $\cos(nt)$. Set $C=\cot t$, $Y_n=\cot(nt)$, $d_n=C-nY_n$ for $n\ne0$. Since the integral of $h$ over the moving interval averages to $2t$ (use a primitive with periodic part), $W$ is the stationary value of

$$
 \left\langle(\cos D w+C\sin D w)\,[1+\lambda f(x+B w)]\right\rangle.
$$

This identity is formal in $t$ with coefficients analytic in the shape. Total degrees two, three and four in $(w,\lambda)$ have the following integrands, writing $U=Dw$, $V=Bw$ and suppressing the angular argument of $f$.

$$
 \begin{aligned}
 L_2&=-U^2/2+\lambda(CUf+Vf'),\\
 L_3&=-CU^3/6+\lambda(-U^2 f/2+CUV f'+V^2 f''/2),\\
 L_4&=U^4/24+\lambda(-CU^3 f/6-U^2V f'/2+CUV^2 f''/2+V^3 f'''/6).
 \end{aligned}
$$

At zero shape the formal lift is the identity by uniqueness. The constant is 1 and the linear mean vanishes. In $w=\lambda w_1+\lambda^2 w_2+\cdots$, $w_1$ has mean zero since the first variations of both $H$ and $H\circ u$ in Section 2 have mean zero. The Hessian of the quadratic mean is $-\sin^2(nt)$ on mode $n$. Thus, for $n\ne0$,

$$
 (D w_1)_n=d_n v_n,\qquad (B w_1)_n=-i Y_n d_n v_n ,
$$

where absent modes have coefficient zero. Indeed the linear forcing is $-i\sin(nt)d_n v_n$. Write $U_1=Dw_1$, $V_1=Bw_1$, evaluate $L_j$ and its partial derivatives below at $(U_1,V_1,1)$, and put
$$
 G=-D(\partial_U L_3)+B(\partial_V L_3).
$$

On nonzero modes $(w_2)_k=G_k/\sin^2(kt)$ and $G_0=0$ by stationarity. Stationarity also cancels all terms linear in $w_3$ at order four. Therefore the coefficients in $W=1+\lambda^2 Q+\lambda^3 T+\lambda^4 E+\cdots$ are

$$
 Q=\sum_{n=2}^N d_n^2|v_n|^2,\qquad T=\langle L_3\rangle,\qquad
 E=\langle L_4\rangle +\frac12\sum_{0<|k|\le2N}\frac{G_kG_{-k}}{\sin^2(kt)} . \tag{2}
$$

Here the last term is the linear contribution of $G$ against $w_2$ minus half of the same quantity from the Hessian. A possible constant in $w_2$ drops out. Solving each nonzero mode in formal Laurent series is unique, since the sine squared has nonzero leading coefficient there. Only finitely many modes occur at each of these orders. This proves that the Taylor series of the meromorphic expressions (2) at zero are the corresponding homogeneous parts of the actual coefficient functions of Section 2. Their apparent singularities at zero are removable, as follows from the formal calculation. For example $d_n=O(t)$, so $U_1=O(t)$ and $V_1=O(1)$. In the forcing, $\partial_U L_3=O(t^{-1})$ but $D$ contributes a factor $O(t)$. The constant term of $G$ vanishes by the stationary equation $G_k=\sin^2(kt)(w_2)_k$ and the regular formal lift.

**A finite jet suffices.** Each expression in (2) is polynomial of total degree at most 12 in $\cot(nt)$, $1\le n\le2N$. Indeed $U_1,V_1$ use at most one and two factors respectively. In $G_k/\sin(kt)$ use $-i(\partial_U L_3)_k+Y_k(\partial_V L_3)_k$, with at most six factors. For negative indices take care of $\sin(-kt)=-\sin(kt)$, which leaves the degree bound unchanged. Multiplication by $\prod_{n=1}^{2N}\sin^{12}(nt)$ gives a trigonometric polynomial of degree at most $12N(2N+1)$. A nonzero trigonometric polynomial of degree $b$ has vanishing order at most $2b$ at zero, by multiplication by $e^{ibt}$. Thus the jet through $J$ is injective on this finite-dimensional space of weights regular at zero. Any Laurent coefficient of the weights at any specified angle is a real linear functional of the jet on that space. Extend it linearly to the whole jet space.

This is continuation of finite-order **shape coefficients at the circle** only. At a general table these extended linear functionals of $\mathcal J$ need not coincide with any evaluation of its action away from grazing.

## 4. Three measurements at leading order

A pole coefficient below means the coefficient of $(t-t_0)^{-s}$ of the stated order $s$. In each case apply the specified linear functional to $\mathcal J(\lambda v)-\mathcal J(0)$. Terms of lower shape degree than the stated one vanish under it.

**Quadratic.** The order-two pole of $Q$ at $\pi/m$, $2\le m\le N$, gives $\sum_{m\mid n}|v_n|^2$ over positive modes. Indeed the residue of $d_n$ is $-1$ at such a pole. Descending subtraction recovers every $|v_n|^2$.

**Cubic.** At $\pi/m$, $m=2,3$, take the order-four pole. It annihilates $Q$ and gives
$$
 3\operatorname{Re} S_m,\qquad
 S_m=\sum_{\substack{a,b\ge2,\ a+b\le N\\m\mid a,\ m\mid b}}
 v_a v_b\overline{v_{a+b}}. \tag{3}
$$
All sums over pairs here and in (4) are ordered. Only $V_1^2 f''/2$ can contribute. For $m\mid a$ the leading coefficient of $(V_1)_a$ at order two is $i v_a/a$. A triple $a+b+c=0$ then has factor $c^2/(2ab)$ if all indices are divisible by $m$. Cyclic averaging replaces this by $1/2$ since $a^3+b^3+c^3=3abc$. Grouping by signs gives (3), including repeated indices.

**Quartic.** For $N<k\le 2N$, $\gcd(r,k)=1$, $0<r<k$, set $t_0=\pi r/k$. The order-two pole of $E$ equals
$$
 \frac14\left|\sum_{\substack{2\le a,b\le N\\a+b=k}}
 d_a(t_0)d_b(t_0)v_av_b\right|^2. \tag{4}
$$
In fact $Q,T,\langle L_4\rangle$ are regular there. In the sum in (2) only $k,-k$ can contribute, since $2k>2N$. At $t_0$, $G_k=(-1)^r(C U_1 f'+V_1 f'')_k$. Each pair contributes $(-1)^r i b d_a(C+b Y_a)v_av_b$, and $Y_b=-Y_a$. Symmetrizing replaces $b$ by $k/2$ and $C+bY_a$ by $d_b$. Now $\sin^2(kt)$ has leading coefficient $k^2$, and $G_{-k}=\overline{G_k}$ on the real axis. This proves (4).

The multiplier $d_n$ and the quadratic convolution inside (4) have a direct precedent. In [Koudjinan and Ramírez-Ros, (2) and Theorem 1(b)](https://arxiv.org/pdf/2503.07488), $d_n$ is $\nu_n$ and the resonant coefficient of $\theta_1^2/2$ for a linear support deformation is half this convolution. Their criterion tests persistence of a specified resonant caustic. Here a pole of the fourth-order shape coefficient of the grazing series gives its squared modulus, with no persistence assumption. Angles outside $(0,\pi/2)$ in the algebra are redundant under $t\mapsto\pi-t$.

## 5. Rank at primitive angles

For $k>N$, denote the real weight of the pair $a,k-a$ in (4) by $P(a)=d_a d_{k-a}$, before the multiplicity of two for unequal indices. Each such weight is nonzero at every primitive angle in (4). At $\pi/k$ both factors are positive because $x\cot x$ decreases strictly on $(0,\pi)$, as its derivative has numerator $\sin x\cos x-x<0$. At the other primitive angles use conjugacy of primitive roots of unity, writing
$$
 \cot(nt)=i\,\frac{Z^n+1}{Z^n-1},\qquad Z=e^{2it}.
$$
The product is a rational function of $Z$ over $\mathbb Q$, with no denominator zero there.

For $m=\lfloor k/2\rfloor$ write $P_j=P(m-j)$. We need two elementary ranks, with rows indexed by primitive angles.

* For $k\ge11$, the two columns $P_0,P_1$ are independent.
* For even $k\ge14$, the three columns $P_0P_1,P_0P_2,P_1P_2$ are independent.

For even $k=2m$, $r$ is odd. At $t=\pi r/k$ put $y=\tan^2 t$. From $Y_{m-j}=\tan(jt)$,

$$
 P_0=C^2,\qquad X=P_1/P_0=1+2y-(m^2-1)y^2,\qquad
 Y=P_2/P_0=1+\frac{8y}{1-y}-\frac{4(m^2-4)y^2}{(1-y)^2}.
$$

There are $\varphi(k)/2$ distinct $y$, by taking $r<k/2$, where $\varphi$ is Euler's totient. For $k\ge 12$ there are at least two. On $y\ge\tan^2(\pi/k)$ the polynomial $X$ strictly decreases since $(m^2-1)(\pi/k)^2>1$. For the second rank the three columns reduce to $X,Y,XY$. These are independent as rational functions. At $y=1$, $Y$ has a double pole and $X'(1)\ne0$, so cancellation of both pole orders in $aX+(b+cX)Y$ requires $b=c=0$. After clearing denominators the degree is at most four. Thus five distinct $y$ suffice.

For odd $k$ choose the odd representative of $r,k-r$ and put $u=\tan^2(t/2)$. There are again $\varphi(k)/2$ distinct arguments. Using $Y_m=\tan(t/2)$ and $Y_{m-1}=\tan(3t/2)$ gives
$$
 \begin{aligned}
 4uP_0 &=1-k^2u^2,\\
 4uP_1 &=(1-u)^2+
 \frac{6u(1-u)(3-u)}{1-3u}
 -\frac{(k^2-9)u^2(3-u)^2}{(1-3u)^2}.
 \end{aligned}
$$
These are independent by the pole at $1/3$. Clearing denominators again gives degree at most four. None of the displayed singular denominators occur for the primitive angles in these ranges.

**Small totients.** The only $k\ge11$ with $\varphi(k)\le8$ are $12,14,15,16,18,20,24,30$. Indeed every prime divisor has $p-1\le8$, so use $2,3,5,7$ with exponents at most $4,2,1,1$ and the product formula for $\varphi$. The even case $12$ needs only the first rank. Here are exact witnesses for the others. Replace $\cot(nt)$ by $(z^{rn}+1)/(z^{rn}-1)$ in the field modulo $p$, with $z$ of order $k$. This omits the common $i$ and changes the pair columns by a common sign. Use the columns in their stated order, the three products for even $k$ and the two single pairs for odd $k$.

| $k$ | $p$ | $z$ | rows $r$ | determinant mod $p$ |
|---:|---:|---:|:---|---:|
| 14 | 29 | 4 | 1,3,5 | 24 |
| 16 | 17 | 3 | 1,3,5 | 1 |
| 18 | 19 | 2 | 1,5,7 | 10 |
| 20 | 41 | 2 | 1,3,7 | 35 |
| 24 | 73 | 7 | 1,5,7 | 42 |
| 30 | 31 | 3 | 1,7,11 | 2 |
| 15 | 31 | 7 | 1,2 | 5 |

If the complex determinant vanished, its numerator after clearing denominators would be divisible by the monic cyclotomic polynomial $\Phi_k$ over the integers. A root of exact order $k$ modulo $p$ annihilates $\Phi_k$ by the factorization of $X^k-1$ and $p\nmid k$. The denominators are units. Thus the nonzero reductions certify the ranks in characteristic zero. See [verify.py](verify.py).

## 6. Recovery from the leading measurements

Let $\mathcal F(v)$ consist of the recovered squares, (3), and (4) for $k=2N-j$, $2\le j\le N-2$, at all primitive angles. The following is a statement about this finite polynomial map on coefficient vectors.

First factor out the auxiliary action
$$
 v_n\longmapsto e^{i(n\alpha+\gamma)}v_n\qquad(n>0).
$$
It preserves the squares and (4). When $v_N v_{N-1}\ne0$ it uniquely makes both highest coefficients positive since the indices are consecutive. Call the result $b$. This normalization by two angles is used only for the algebra of (4). In general $\gamma$ changes the shape.

Here are the conditions defining $U_N$ on the unit sphere.

1. All modes are nonzero. Set $\theta=\arg b_{N-2}$ and $\psi=\arg b_{N-3}-\theta$. Require $\sin\theta\sin\psi\sin(\psi-\theta)\ne0$.
2. For every $5\le j\le N-2$ let $k=2N-j$ and put
$$
 D_r=\sum_{\substack{a+c=k\\N-j<a,c<N}}
 P(a)b_a b_c ,
$$
where $P(a)$ is evaluated at $\pi r/k$. Require the $D_r$ to span $\mathbb C$ over $\mathbb R$ as $r$ varies.
3. Require $\operatorname{Im}(S_2\overline{S_3})\ne0$, evaluated on $v$ or on $b$.

These conditions define an open dense set of full measure. The first can be imposed by free choices of the phases. In the second, every product acquires the same phase under the auxiliary action, so the condition can be tested on $v$ by real polynomial minors. The two central unordered pairs $(m,k-m)$ and $(m-1,k-m+1)$ are included for $j\ge5$ and have disjoint indices. One can retain just these pairs by setting all other modes to zero and make the two products $1$ and $i$, including when one is a square. Section 5 gives the required nonzero minor. In the third condition the monomial $v_2^2\overline{v_4}\,\overline{v_3}^2 v_6$ occurs in $S_2\overline{S_3}$ and its conjugate cannot occur there, since only $S_2$ can supply index 2 and has just one conjugated factor. This proves nontriviality. All exclusions are homogeneous under positive scaling, and the phase conditions in the first item can equally be tested by clearing the nonzero moduli. Proper real polynomial zero sets have measure zero.

**Uniqueness.** Take $v$ in this set and any vector with the same $\mathcal F$. Their moduli agree. Use the above two-angle normalization separately.

* For $j=2$, the unordered pairs in (4) are $(N,N-2)$ and $(N-1,N-1)$. Subtracting the two diagonal terms gives $\cos\theta$ after division by known nonzero factors. For $j=3$ the pairs $(N,N-3)$ and $(N-1,N-2)$ similarly give $\cos\psi$.
* For $j=4$ the pairs are $(N,N-4),(N-1,N-3),(N-2,N-2)$. Subtract their diagonal terms. The second rank in Section 5 at $k=2N-4$ determines all three real pairwise inner products, since the multiplicities are known. In particular we know $\cos(\psi-\theta)$. This determines the relative signs of $\sin\theta,\sin\psi$. Thus $b_{N-2},b_{N-3}$ are fixed up to simultaneous conjugation. The last two pair products are real-linearly independent by the last sine in condition 1. Their two real inner products with the first pair product determine $b_{N-4}$.
* Inductively for $5\le j\le N-2$ the unknown term is $2P(N)b_N b_{N-j}$. The remaining sum is $D_r$ and is known. Subtract the squared moduli of both terms from four times (4) and divide by $4P(N)b_N$. This gives $\operatorname{Re}(b_{N-j}\overline{D_r})$. Condition 2 determines $b_{N-j}$ uniquely.

To restore the physical shape, (3) gives two real parts of $S_m$ after a common unit phase multiplication, since under the auxiliary action $S_m$ is multiplied by $e^{i\gamma}$. Condition 3 makes the two real equations invertible for the real and imaginary parts of that unit phase. Explicitly, solve $\operatorname{Re}(\xi S_m(b))=\operatorname{Re}S_m(v)$ for $m=2,3$ and return $\xi b$, where $\xi=e^{-i\gamma}$. The only remaining ambiguities are a rotation and, from the earlier conjugation, a reflection.

**Rank.** This recovery is smooth locally on the image modulo rotation. Indeed take a local sign choice for the first sine and use the nonzero sines to recover the two phases smoothly. At each later step use a fixed nonsingular minor in a neighborhood. All these operations extend smoothly to a neighborhood of the measured vector, choosing local branches where needed. For example one may use the slice with $v_N/v_{N-1}$ real positive to remove the physical rotation, then restore the common phase from (3). Hence the differential of $\mathcal F$ is injective on that slice, including its radial variable. This statement applies on the full positive cone over $U_N$.

## 7. From leading measurements to exact uniqueness

The measurements in Section 6 need not be known exactly for a fixed nonzero deformation. We now use their different orders in shape to prove exact injectivity.

Apply the **fixed linear functionals** of Sections 3–4 to $\mathcal J(\lambda v)-\mathcal J(0)$, including descending subtraction for the squares. Divide the three groups by $\lambda^2,\lambda^3,\lambda^4$ respectively. Denote the resulting map by $\mathcal F_\lambda(v)$. All lower orders vanish in the corresponding groups, so this is analytic across $\lambda=0$ locally in $v$ with $\mathcal F_0=\mathcal F$. In particular we have $C^1$ convergence on compact sets. For two equal jets use the **same scale** $\lambda$ on both sides, even if the norms differ.

Suppose the first assertion failed on some compact $K\subset U_N$. There would be $\lambda_i\downarrow0$, $v_i\in K$ tending on a subsequence to $v\in K$, and noncongruent competitors $z'_i$ with equal jets. The Fourier coefficients of the competitor radii $R_{z'_i}$ are bounded by their mean 1 in modulus, by positivity. Thus the radii are precompact in the fixed finite-dimensional space, with possibly nonnegative limits. By (1), their means of the cube root tend to 1. Strict concavity forces every limit to be the constant 1. Hence $z'_i\to0$.

More precisely, near zero, with $g=R-1$,
$$
 1-A=\tfrac19\langle g^2\rangle+O(\|g\|_\infty\langle g^2\rangle),
 \qquad \langle g^2\rangle=2\sum_{n=2}^N(n^2-1)^2 |z_n|^2 .
$$

Thus $v'_i=z'_i/\lambda_i$ is bounded. Passing to a subsequence, $\mathcal F_\lambda$ at $\lambda_i$ gives $\mathcal F(v')=\mathcal F(v)$ for the limit $v'$. Section 6 makes them congruent. After a fixed orthogonal change, and rotating each sequence into the same smooth local slice, both converge to the same representative. This uses invariance of the original jets under orthogonal changes.

On the slice choose $2N-3$ components giving an invertible minor of $d\mathcal F$ at this point. The map consisting of $\lambda$ and those components of $\mathcal F_\lambda$ is locally invertible at $(0,v)$ in slice coordinates, by the inverse function theorem. The two sequences have identical images for each $i$, hence eventually coincide in the slice. This contradicts noncongruence and proves part 1. In particular, the argument does not require access to the spectra of other members of a deformation.

## 8. Almost-everywhere finiteness away from the disk

For clarity we prove compactness here within the cutoff. The coefficient map $\mathcal J$ is proper on the normalized open domain $R>0$. In fact if the jets stay bounded, the radii are uniformly bounded above by $2N-1$ by their coefficient bounds. Also
$A\ge(2N-1)^{-2/3}\langle R\rangle=(2N-1)^{-2/3}$.
Bounded jets control (1), so $\langle (R')^2 R^{-7/3}\rangle$ is bounded. This bounds the squared $L^2$ norm of the derivative of $R^{-1/6}$, up to a fixed factor. Since $R=1$ somewhere, integration and Cauchy–Schwarz give a uniform upper bound on $R^{-1/6}$. Every subsequential coefficient limit therefore stays inside the domain. Preimages of compact sets are closed there, proving properness.

Let $d=2N-3$. On the slice $z_N>0$ real, the parameter domain is convex and connected. By the rank argument of Section 7 at small nonzero scales, the jet map has rank $d$ somewhere on the slice. Indeed the scaled map is a linear projection and rescaling of the jet and changing local rotation slices is a local diffeomorphism. Some $d$-row minor of the jet on the slice is consequently a nonzero real analytic function, with a zero set of measure zero. One can see the null-set assertion by covering the zeros by countably many regular hypersurface patches of derivatives of the function, using the first nonvanishing Taylor order at each zero.

Let the bad set in the full normalized space consist of $z_N=0$ and the points where the differential has rank less than $d$. This set is closed relative to the domain, and its image is closed by properness. The image has zero $d$-dimensional Hausdorff measure. Indeed $z_N=0$ has dimension $2N-4$, and every other bad point rotates to a bad point on the preceding slice, by invariance. On that slice the bad set is Lebesgue null in dimension $d$ and the jet is locally Lipschitz. These image estimates follow by covering with countably many bounded Lipschitz patches.

On the regular part of the slice, projecting onto any locally invertible set of $d$ coordinates shows that the preimage of this bad image has measure zero, using the locally Lipschitz inverse. Adding back the rotation parameter preserves the full-measure conclusion in the ambient coefficient domain. Thus outside a closed null set every point in a common fiber has $z_N\ne0$ and full slice rank. Each orbit is isolated in the fiber modulo rotations by local inversion. The fiber is compact, hence there are only finitely many orbits, and allowing reflection can only reduce their number. This proves part 2.

## 9. Relation to earlier results

* [Sorrentino, Question I (ter) and Theorem 1](https://arxiv.org/pdf/1309.1008) pose the interval rigidity question and give low-order formal invariants. [Vig, Theorems 1.1 and 1.3, Example 1.4](https://arxiv.org/pdf/2310.05426) develops compactness and the structure of local invariants. Compactness alone gives no finite fiber. The finite-dimensional rank and phase recovery above supply additional information.
* [Buhovsky and Kaloshin, Theorem 1](https://arxiv.org/pdf/1801.00952) exhibit nonisometric smooth tables with equal Marvizi–Melrose invariants and matching periodic lengths along a sequence. Those shared lengths need not certify maxima over an interval. Our hypothesis on the model excludes unrestricted smooth rearrangements.
* [Bialy, Theorems 2.3 and 8.1](https://arxiv.org/pdf/2209.12765) treats ellipse recognition under specific hypotheses. [Baranzini, Bialy and Sorrentino, §§3–4](https://arxiv.org/pdf/2509.06915) study pointwise comparisons with circles and the equality cases. Neither circular comparison nor recognition within ellipses handles the generic multimode pairs here. [Fierobe, Kaloshin and Trujillo, Theorem 3.4 and Corollary 3.5](https://arxiv.org/pdf/2608.15401) propagate action data on a KAM set and deduce coincidence of invariants. Our step goes from finitely many invariants to shapes in a prescribed class.
* [Koudjinan and Ramírez-Ros](https://arxiv.org/pdf/2503.07488) provide the earlier resonant weight explicitly credited in Section 4. We use several primitive angles per denominator to recover real parts of products with the conjugate and then individual phases. We neither assume nor conclude persistence of a specific caustic.
* In the Commons, [PC-8245, #5519](https://raw.githubusercontent.com/fykuang02/PC-8245/v1/README.md) addresses drums with at most two unknown frequencies, using Dirichlet spectral inputs including heat and area data. Here arbitrary fixed cutoffs are allowed, the reference direction is generic with all modes present, and only maximal perimeters enter. [PC-8134, #11256](https://raw.githubusercontent.com/bochencs/pc8134-formal-mather-series-ellipse-recognition/78231c3101e8fac6b083b697acc4da852f667fd5/README.md) concerns convergence and ellipse recognition. Neither convergence nor an ellipse reference is used here.
* [PC-13455, #14361](https://raw.githubusercontent.com/gitchw/physics-commons-contributions/60b222fc7ac611f52c9aa594d72db8919d327e61/pc13455/README.md) uses unmarked lengths, including a rigidity application with a fixed repeated curvature profile. The data here already carry a rotation label, and the Fourier magnitudes and relative phases vary independently. No unmarked recovery claim or deformation hypothesis enters this proof.
