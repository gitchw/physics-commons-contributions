# A simple-zero theorem for the force of a floating sheet

## 1. Result and scope

Use the exact model of [Physics Commons PC-91599](https://openrsi.foundation/openrsi-physics/commons/p/PC-091599/). Throughout, $K=[1/2,2]$, $0<\mu\le 1/10$, $u(k,0)=g(k)>0$ is smooth on the closed band, $\int_K g^2\,dk=1$ and $u_t(k,0)=0$. Both $\mu$ and $g$ stay fixed.

**The answer is no.** For every such release,

$$
 \lim_{t\to\infty}\frac{t(P(t)-2)}{\mu}
 \ \in\ \left\{\frac12,\frac32\right\}.
$$

The new estimate is the following. Put $y(t)=e^{\mu t}u(1,t)/g(1)$. Whenever $y$ is square integrable,

$$
 \boxed{\quad
 \frac{\int_0^\infty y'(t)^2\,dt}{\mu^2\int_0^\infty y(t)^2\,dt}
 >\frac{67}{200}>\frac13 .
 \quad} \tag{1}
$$

Xinglang Zhang and Zhiqing Cui, in the [proof accompanying proposal #15800](https://github.com/DelicateNorman/wrinkle-force-relaxation/blob/f67f0819b206e51445d470ae75cdf0c5847b9f56/proof.md), established the half-integer force law and the two conditions for reaching $5/2$. The second condition would require $\mu^2\int y^2=3\int (y')^2+\mu$, contrary to (1). Their existence theorem for some order at least one now gives **exactly** order one, so the upper endpoint $3/2$ is sharp.

Sections 2–4 prove (1) directly. Section 5 checks the derivative test and Section 6 gives the link to the instantaneous force for completeness. These last two sections build on the proposal's spectral argument. With (1), a first derivative suffices to exclude disappearance of an entire interval of growing modes.

## 2. Pressure identities and a lower bound

Use $v=u_t$, $p=P-2$ and the wavenumber functions

$$
 b=k^3,\qquad d=k^2,\qquad L=\lambda-2=(k-k^{-1})^2,
 \qquad \omega=\sqrt{k}(k^2-1),\qquad \omega^2=bL.
$$

Write $\langle f\rangle=\int_K f\,dk$. A prime on a time function denotes time differentiation. The equations are

$$
 v_t=-2\mu d v-\omega^2u+bpu,\qquad
 \langle u^2\rangle=1,\qquad
 p=\frac{\langle bLu^2+2\mu d uv-v^2\rangle}{\langle bu^2\rangle}.
$$

The last formula makes the second derivative of $\langle u^2\rangle$ vanish. Define

$$
 D=\langle v^2/b\rangle,\quad V=\langle Lu^2\rangle,\quad E=D+V,
 \qquad M=\langle uv/b+\mu u^2/k\rangle .
$$

Multiplication by $v/b$ and by $u/b$, using $\langle uv\rangle=0$, gives

$$
 E'=-4\mu\langle v^2/k\rangle,\qquad E\le E(0)\le9/4,
 \qquad p=V-D+M'. \tag{2}
$$

In particular $p$ is bounded since $\langle bu^2\rangle\ge1/8$. These estimates also give global existence. The right hand side is locally Lipschitz on pairs of continuous functions where the denominator is positive. The constraint persists from the initial data, and bounded pressure gives a uniform bound on $(u,v)$ on each finite time interval by the linear mode equations. At fixed realized pressure the linear mode equations depend smoothly on $k$ on every such interval.

At the center,

$$
 y''=(p+\mu^2)y,\qquad y(0)=1,\qquad y'(0)=\mu. \tag{3}
$$

Suppose $I=\int_0^\infty y^2\,dt<\infty$. Then $y''\in L^2$ by (3), so $y'\in L^2$ and $y,y'\to0$. For instance, integrate by parts against $\chi_R^2 y$, with $\chi_R$ equal to one on $[0,R]$, zero beyond $R+1$ and of uniformly bounded derivative. Absorb half of $\int\chi_R^2 (y')^2$ when bounding $2\int \chi_R\chi_R' yy'$. The two limits follow from the $H^1$ tail estimates for $y$ and $y'$.

Write $\overline f=I^{-1}\int_0^\infty f(t)y(t)^2\,dt$ and $S=\int_0^\infty (y')^2\,dt/(\mu^2 I)$. Assume for contradiction that $S\le67/200$. Testing (3) by $y$ gives $\overline p=-\mu/I-\mu^2(1+S)<0$. In (2) subtract $M(0)$ before integrating the derivative by parts. This gives

$$
 \overline V-\overline D
 =\overline p+\frac{2}{I}\int_0^\infty yy'(M-M(0))\,dt
 \le 2\mu\sqrt S\left(\sqrt{8\cdot9/4}+\tfrac32\mu\right)
 <\frac{11}{20}.
$$

Indeed $|\langle uv/b\rangle|\le\sqrt{8D}$, the initial velocity is zero, and $\langle u^2/k\rangle$ stays in $[1/2,2]$. For the strict inequality use $\sqrt S<3/5$ and $\sqrt{18}<17/4$. Combining this with $\overline V+\overline D\le9/4$ yields $\overline V<7/5$.

For $q=d/(1+b)$ we have the band inequality

$$
 q\ \ge\ \frac29+\frac1{21}\left(\frac94-L\right).
$$

To check it, set $x=2k-1\ge0$. Multiply the difference by $8064 k^2(1+k^3)$ to obtain

$$
 30x+1449x^2+1195x^3+x^4(98-44x+21x^2)+3x^7\ge0.
$$

The quadratic in parentheses has negative discriminant and positive leading coefficient. Consequently

$$
 \boxed{\quad \overline{\langle qu^2\rangle}>
 \frac29+\frac{17}{420} .\quad} \tag{4}
$$

The pressure identity matters here. The pointwise bound $q\ge2/9$ alone would be too weak.

## 3. A product energy in which the pressure cancels

Put $r=v+\mu d u$. For $k\ne1$ define

$$
 X=yu,\qquad Z=\frac{yr-b y'u}{\omega}.
$$

At $k=1$ we have $r(1,t)=g(1)e^{-\mu t}y'(t)$, so the numerator of $Z$ vanishes. The signed $\omega$ has a simple zero there. The quotient extends continuously on every compact time interval by smooth dependence on $k$, also for its time derivative. There is no division by $y$.

Using $r_t=-\mu d r+(\mu^2d^2-\omega^2+bp)u$ and (3), one obtains

$$
 \begin{aligned}
 X_t&=-\mu d X+\omega Z+(1+b)y'u,\\
 Z_t&=-\mu d Z-\omega X+J,\\
 J&=\frac{1-b}{\omega}y'r+
       \frac{\mu^2 b(k-1)}{\omega}yu .
 \end{aligned} \tag{5}
$$

In the numerator of $Z_t$, the terms $bpyu$ and $-bpyu$ cancel, and $d^2-b=b(k-1)$. Both coefficients in $J$ have removable singularities at one.

Use the energy $F=\langle (X^2+Z^2)/(1+b)\rangle$. The weight converts the remaining $X$ forcing to $yy'\langle u^2\rangle=yy'$. Hence

$$
 \frac{F'}2=-\mu\langle q(X^2+Z^2)\rangle+yy'
                  +\left\langle\frac{JZ}{1+b}\right\rangle .
$$

At release, $X=g$ and $Z=\mu(d-b)g/\omega$, so

$$
 F(0)=\left\langle\frac{1+\mu^2 b/(1+k)^2}{1+b}g^2\right\rangle
 \le1=y(0)^2 .
$$

Complete the square using $JZ-\mu d Z^2\le J^2/(4\mu d)$. Integrating through time $T$ leaves the boundary term $(F(0)-1+y(T)^2-F(T))/2\le y(T)^2/2$. Letting $T\to\infty$ gives

$$
 \overline{\langle q u^2\rangle}
 \le \frac1{\mu^2 I}\int_0^\infty
           \left\langle\frac{J^2}{4d(1+b)}\right\rangle dt . \tag{6}
$$

Only finite-time regularity of $Z$ and $F(T)\ge0$ are needed. We bound the integral next.

## 4. Upper bound and contradiction

The two squared coefficients for the right side of (6) satisfy

$$
 \begin{aligned}
 A_1&=\frac{b(1-b)^2}{4d(1+b)\omega^2}
     =\frac{(1+k+k^2)^2}{4(1+b)(1+k)^2}\le\frac5{16},\\
 A_2&=\frac{b^2(k-1)^2}{4d(1+b)\omega^2}
     =\frac{b}{4(1+b)(1+k)^2}\le\frac1{25}.
 \end{aligned} \tag{7}
$$

For the first bound put $z=3k-2\ge-1/2$. The polynomial $243[5(1+b)(1+k)^2-4(1+k+k^2)^2]$ is

$$
 43+58z+z^2(481+317z)+z^4(68+5z),
$$

which is positive on this range. For the second bound,

$$
 \frac{(1+b)(1+k)^2}{b}
 =1+(k^2+2k^{-2})+(2k+k^{-1})+k^{-3}
 \ge 1+4\sqrt2>25/4 .
$$

For the shifted velocity, use $\langle uv\rangle=0$ once more to get

$$
 \begin{aligned}
 \langle r^2/b\rangle
 &=D+2\mu\langle(k^{-1}-1)uv\rangle+\mu^2\langle k u^2\rangle\\
 &\le D+2\mu\sqrt{DV}+2\mu^2\\
 &\le (1+\mu^2)(D+V)+2\mu^2<23/10 .
 \end{aligned}
$$

Here $b(k^{-1}-1)^2=bL/(1+k)^2\le L$ since $k^3\le 2k^2\le(1+k)^2$ on the band. Also $(1+\mu^2)(D+V)-(\sqrt D+\mu\sqrt V)^2=(\mu\sqrt D-\sqrt V)^2$.

Take square roots in (6) and use the triangle inequality in space and time for the two terms of $J$. After division by $\mu^2 I$, their separate squared norms with weight $1/(4d(1+b))$ are bounded by $(5/16)S\sup_t\langle r^2/b\rangle$ and $\mu^2/25$ respectively, by (7) and normalization. Thus

$$
 \sqrt{\overline{\langle qu^2\rangle}}
 \le \sqrt{\frac5{16}\frac{23}{10}S}+\frac{\mu}{5}
 <\frac{491}{1000}+\frac1{50}=\frac{511}{1000}.
$$

Indeed $(5/16)(23/10)(67/200)<(491/1000)^2$. But $(511/1000)^2<2/9+17/420$, contradicting (4). This proves (1) for every square-integrable central solution selected by the release, including those with time zeros.

## 5. Why every central cancellation is simple

We give the details connecting (1) to the spectral order. In this section $k$ varies with the same realized pressure $P(t)$ in every mode.

**Limiting pressure.** By (2), $v$ is square integrable in time with values in $L^2(K)$. The equation bounds $v_t$ uniformly in this space. Differentiating the pressure quotient bounds $p'$ by the same uniform bounds on $u,v,v_t$ and the positive denominator, hence $v_{tt}$ is bounded too. Uniform continuity implies $\|v\|_2\to0$. Comparing $v_t$ with a forward difference of step $h$ gives $\limsup_{t\to\infty}\|v_t\|_2\le C h$ for each small $h>0$. Thus $v_t\to0$ and $(L-p)u\to0$ in $L^2(K)$. Pair with $u$ to conclude $p-V\to0$. It follows that $p\to p_\infty=\lim E\ge0$.

**Two time solutions.** The transformed release $Y=e^{\mu d t}u/g$ satisfies

$$
 Y''=H(t,k)Y,\qquad H=b(p-L)+\mu^2 d^2,\qquad
 (Y,Y')(0,k)=(1,\mu d).
$$

On a compact neighborhood of one take $\gamma(k)=\sqrt{b(p_\infty-L)+\mu^2d^2}\ge\gamma_0>0$. For sufficiently large $T$ take two solutions $f_\pm$, both equal to one at time $T$, with logarithmic derivatives $\pm\gamma+w_\pm$ on the tail. They are obtained by putting $h=b(p-p_\infty)$ and solving

$$
 \begin{aligned}
 w_+(t)&=\int_T^t e^{-2\gamma(t-s)}(h(s)-w_+(s)^2)\,ds,\\
 w_-(t)&=-\int_t^\infty e^{-2\gamma(s-t)}(h(s)-w_-(s)^2)\,ds .
 \end{aligned}
$$

For clarity, on continuous time functions tending to zero these maps preserve a small closed sup norm ball of radius $\epsilon<\gamma_0/2$ once $(\sup|h|+\epsilon^2)/(2\gamma_0)\le\epsilon$. Their Lipschitz constants are at most $\epsilon/\gamma_0$. They are continuously differentiable in $k$ and the unknown function in this norm, by the integrable exponential kernel and its first parameter derivative. Differentiating the fixed point is justified by the convergent Neumann series for the linearization. In particular $w_\pm\to0$ uniformly in $k$ by compactness, and $f_-,\partial_k f_-$ and their time derivatives decay exponentially (a factor $1+t$ is harmless). Continue the solutions to zero by the linear equation. The different slopes at $T$ ensure independence.

Write $Y=A(k)f_++B(k)f_-$. These coefficients are $C^1$. At $k=1$, $Y=y$, and $A(1)=0$ exactly when $y\in L^2$. Suppose this holds. Normalize $f_-$ locally to $f(0,k)=1$, possible since $Y(0,1)=1$ and $Y(\cdot,1)$ is proportional to $f_-(\cdot,1)$. Then $f(\cdot,1)=y$ and

$$
 C(k)=\mu d-f'(0,k)
$$

is $A(k)$ times the nonvanishing Wronskian $f f_+'-f'f_+$ at zero. Here $f'$ differentiates time. At one, $\partial_k H=3H+\mu^2$ since $L(1)=\partial_k L(1)=0$. With $\dot f=\partial_k f|_{k=1}$ the derivative in time of $y\dot f'-y'\dot f$ is $(3H+\mu^2)y^2$. Its limit at infinity is zero and $\dot f(0)=0$. Integration gives

$$
 \left.\frac{dC}{dk}\right|_{1}
 =2\mu+\int_0^\infty (3H(t,1)+\mu^2)y^2\,dt
 =\mu^2 I-3\int_0^\infty (y')^2\,dt-\mu<0 . \tag{8}
$$

In fact (1) gives $dC/dk|_1<-\mu-\mu^2 I/200$. Thus a zero at one is simple. This uses no positivity of a half-line quadratic form. In particular the order $m$ is zero or one, with $A(k)=(k-1)^m a_0(k)$ for continuous $a_0$ nonzero near one.

If $p_\infty>0$, the growth exponent $\gamma-\mu d$ is positive near one. There is a closed subinterval of positive length there with $|A|$ bounded below, so $u$ grows uniformly in absolute value on it since $g>0$ and $w_\pm\to0$. This contradicts normalization. Hence $p_\infty=0$ and $E\to0$.

## 6. From the order to the observable force

Here is a derivation with just the first-order information on $A$ above. Norms below are in $L^2(K)$ unless stated otherwise. Outside a small closed interval $J$ about one, the limiting time matrices for $(u,v)$ have eigenvalues with strictly negative real parts because $L>0$. Exponential decay there is uniform. Indeed the exponential bound for each fixed stable matrix persists under small perturbations by variation of constants and Gronwall's inequality. A finite cover and $p(t)\to0$ give the claim even at a repeated eigenvalue.

Choose $J$ inside the neighborhood of the two time solutions. On $J$, set $\rho=\gamma-\mu d=-bL/(\gamma+\mu d)$, so $\rho=-2(k-1)^2/\mu+O(|k-1|^3)$. For $t\ge T$ the growing transformed branch contributes to $u$ the term

$$
 U=g(k)A(k)e^{-\mu d T}\exp R,\qquad
 R=\rho(t-T)+\int_T^t w_+(s,k)\,ds.
$$

The other contribution is uniformly exponentially small with its time derivative. In particular $\|U\|_{L^2(J)}\to1$. Write $w=w_+$, $H_0(t)=\int_T^t p(s)\,ds$ and $\alpha=b/(2\gamma)$. Integration of the Riccati equation with $w(T)=0$ gives

$$
 R=\rho(t-T)+\alpha H_0(t)
   -\frac{w(t,k)+\int_T^t w(s,k)^2\,ds}{2\gamma}. \tag{9}
$$

We justify the control of $H_0$ and the last term. By (2), boundedness of $M$ and integrability of $D$,

$$
 H_0(t)=\int_T^t E(s)\,ds+O(1),\qquad
 p^2\le C_0(E^2+D).
$$

The inequality follows from the pressure quotient by Cauchy–Schwarz. On each $[T,t]$ the convolution formula gives $\int_T^t w^2\le C_1\int_T^t p^2$ uniformly in $k$, using the $L^1$ kernel bound $1/(2\gamma_0)$ and absorbing $\epsilon\|w\|_{L^2(T,t)}$ times that bound. Since $E\to0$, (9) then implies, for some $c>0$,

$$
 R\ge\rho(t-T)+c\int_T^t E(s)\,ds-O(1).
$$

Indeed the integral of $E^2$ after a sufficiently late fixed time costs at most an arbitrarily small multiple of the integral of $E$, and $\min_J\alpha>0$. On $t^{-1/2}\le k-1\le 2t^{-1/2}$ the first term is bounded below and $|A|\ge c_1 t^{-m/2}$. The bounded squared norm of $U$ therefore forces $\int_T^t E=O(\log t)$. Monotonicity gives $E(t)=O((\log t)/t)$ and $p\in L^2(T,\infty)$.

Now $W(t)=\sup_J |w(t,k)|$ itself belongs to $L^2(T,\infty)$ by the same truncated convolution estimate with $|b p|\le8|p|$ and $|w|^2\le\epsilon W$. Thus $\int_T^t w^2$ converges uniformly to a continuous function of $k$, and the last term in (9) has a continuous uniform limit. This also shows why no parameter derivative of that term is needed.

For $z=\sqrt t(k-1)$ the difference $(\alpha(k)-\alpha(1))H_0(t)$ is bounded by $O((\log t)/\sqrt t)|z|$. The squared leading term $U^2\,dk$ in this variable, divided by

$$
 e^{2\alpha(1)H_0(t)}t^{-m-1/2},
$$

therefore has density tending to a positive constant times $z^{2m}e^{-4z^2/\mu}$. For domination shrink $J$ so $\rho\le-c_2(k-1)^2$ and use a bound $C(1+|z|^{2m})e^{-c_3 z^2}$, extending by zero outside the rescaled interval. This works with every fixed polynomial moment. The mass of $U^2\,dk$ tends to one and the exponentially small terms stay negligible even with moment weights. Consequently the limiting law for $u^2\,dk$ is the normalized density just found.

Write $x=k-1$. Integration by parts in the Gaussian moments gives

$$
 t\langle x^2u^2\rangle\longrightarrow \mu(2m+1)/8,\qquad
 \langle |x|^j u^2\rangle=O(t^{-j/2})
$$

for fixed nonnegative integers $j$ in the second estimate. To pass to the **instantaneous** pressure, replace $d$ by $d-1$ in $\langle d uv\rangle$. The quotient gives $|p|\le C/t+C t^{-1/2}\|v\|+C\|v\|^2$. In the equation $v_t+2\mu d v=b(p-L)u$, the right side has norm at most $C(|p|+1/t)$ by the fourth moment. Since $\|v\|\to0$ and $2\mu d\ge\mu/2$, the norm inequality for all sufficiently large times is $(d/dt)\|v\|\le-(\mu/4)\|v\|+C/t$ (use the upper right derivative at zero). Integration gives $\|v\|=O(1/t)$. Finally $bL=4x^2+O(|x|^3)$ and $\langle bu^2\rangle=1+O(t^{-1/2})$, so

$$
 p=4\langle x^2u^2\rangle+O(t^{-3/2}),
 \qquad \lim_{t\to\infty}tp/\mu=m+1/2 .
$$

Together with (8) this excludes the requested threshold. The argument applies to the specified continuum model at fixed release data. No approximation of the infinite-time motion by a finite grid is used.
