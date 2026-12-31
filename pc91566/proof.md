# A uniform interval beyond the first magnetic Neumann crossing

## 1. Result and strategy

Write $D$ for the unit disk. For a bounded simply connected planar domain with $C^\infty$ boundary $\Omega$ of area $\pi$, let $s$ be its maximum conformal radius, namely the maximum of $|\Phi'(0)|$ over Riemann maps from $D$ onto $\Omega$. Put $h^2=1-s^2$. Use the field and Rayleigh quotient of [Physics Commons PC-91566](https://openrsi.foundation/openrsi-physics/commons/p/PC-091566/), with $A_b=b(-y,x)/2$.

**Theorem.** The first angular crossing satisfies $3.8475387<b_*<3.8475388$. Throughout the closed interval

$$
 b_* \le b\le 3.8476
 \qquad\text{one has}\qquad
 E_b(D)-E_b(\Omega)\ \ge\ \frac{1-s^2}{500}.
 \tag{1}
$$

In particular the disk is the unique maximizer up to translation. All decimals used as bounds are exact rationals. There is no common perimeter, curvature, boundary chart or conformal derivative bound in the hypotheses.

We give two trials. A logarithmic derivative in the level-line method of Colbois, Léna, Provenzano and Savo gives a quantitative gain relative to the **radial** branch. It pays for the gap to the **active** branch when $h\ge0.0095$. For smaller $h$ we use the active branch in conformal coordinates. Only degrees three and four of the map need a correction. In particular the estimate for the remainder must work even when the derivative of the map has large spikes. It uses an area inequality for a holomorphic map which need not be injective.

[check.py](check.py) verifies the finite rational inequalities in this proof. Section 7 gives the bounds for truncation and rounding. The argument uses no previously computed crossing values, shape derivatives or external numerical certificates.

### Normalization

A map maximizing the conformal radius exists. Indeed, starting with one Riemann map $\phi$, maximize $(1-|z|^2)|\phi'(z)|$ over the disk, using the disk automorphisms. This expression tends to zero at the boundary. We use the standard smooth boundary extension of Riemann maps for smooth Jordan domains. It also follows by writing the logarithm of the modulus of the inverse map as a Dirichlet Green function up to sign, then using boundary regularity, a local harmonic conjugate and the Hopf lemma. Translate the domain and rotate the disk parameter so that the maximizing map is

$$
 \Phi(z)=s z+g(z),\qquad g(z)=\sum_{n\ge3}a_n z^n,\qquad
 \sum_{n\ge3} n|a_n|^2=h^2.
 \tag{2}
$$

The coefficient of degree two vanishes by stationarity of $(1-|z|^2)|\Phi'(z)|$ at zero. The last equality is the area formula. This proves $0<s\le1$ and characterizes $h=0$. Translations of the physical domain only add a constant vector potential after pullback, removable by a phase.

All planar integrals and norms below use $d\mu=dx\,dy/\pi$, unless a different measure is displayed. Write $t=r^2$, so the disk measure is $dt\,d\theta/(2\pi)$. Use $J(v_1,v_2)=(-v_2,v_1)$. On any simply connected domain we may change the vector potential by a gradient and the trial by the corresponding phase.

## 2. Disk data

Let $\lambda_m$ be the lowest sector energy for $e^{im\theta}$, with radial potential $(m/r-br/2)^2$. Negative indices are higher than their positive counterparts. For $m\ge0$ the radial energy with measure $r\,dr$, less $b$ times the radial mass, is

$$
 \int_0^1 |f'-(m/r-br/2)f|^2r\,dr+(m-b/2)|f(1)|^2 .
$$

Thus for $0<b<4$ sectors $m\ge2$ are excluded, and $m=1$ is excluded up to $b=2$. The radial branch lies below $b$ by testing the constant. For $2<b<4$ the first sector also lies below $b$ by testing $r e^{-br^2/4}$. Both eigenvalues are positive, as is clear from their radial forms.

For $m=0,1$ and $0<\nu<b$ the regular solution with leading coefficient one is $r^m P_m(t)$, where

$$
 P_m(t)=\mathbb E\exp\{(b/4)(2X-1)t\},\qquad
 X\sim\operatorname{Beta}((1-\nu/b)/2,\ m+1-(1-\nu/b)/2).
 \tag{3}
$$

For example, substituting $P_m=e^{-bt/4}Y(bt/2)$ gives the equation
$wY''+(m+1-w)Y'-((1-\nu/b)/2)Y=0$. Integrating the derivative of $x^\alpha(1-x)^{m+1-\alpha}e^{wx}$ on $[0,1]$, with $\alpha=(1-\nu/b)/2$, proves (3). In particular $P_m$ is positive and log-convex. Write $R_m(b,\nu)=mP_m(1)+2P_m'(1)$. Its sign is that of $\lambda_m-\nu$ whenever $\lambda_m<b$. This follows by the radial Green identity against the positive Neumann ground state, whose boundary value multiplies $R_m$.

At the eigenvalue, $P_m'(1)/P_m(1)=-m/2$. The derivative of $\log P_m$ lies between $-b/4$ and $0$. Differentiating the simple radial eigenvalue gives

$$
 \lambda_m'=(b/2)\langle t\rangle_m-m,
$$

where the weight is $t^mP_m(t)^2$. Simplicity follows from the regular radial equation, and the Green identity gives a simple zero of the boundary residual. Relative to $t^m e^{-2t}$ the weight has increasing ratio, and relative to $t^m$ it has decreasing ratio. Comparing means by the sign of the covariance with $t$ gives

$$
 \langle t\rangle_0\ge \tfrac12-\frac1{e^2-1}>\tfrac13,\qquad
 0.54<\frac{e^2-5}{e^2-3}\le\langle t\rangle_1\le\tfrac23 .
$$

The comparisons use $e^2>7.38$. Consequently $\lambda_0-\lambda_1$ increases on $(2,4)$ and $\lambda_1$ increases on $[3.8475387,3.8476]$.

The following are the residual signs checked in Section 7. A blank indicates an unused entry.

| $b$ | $\nu$ | $R_0$ | $R_1$ |
|---|---|---|---|
| 3.8475387 | 1.777119171 | $-$ | $+$ |
| 3.8475388 | 1.77711922 | $+$ | $-$ |
| 3.8475387 | 1.777119 | | $+$ |
| 3.8476 | 1.77717341 | $-$ | |
| 3.8476 | 1.77712805 | | $+$ |
| 3.8476 | 1.777129 | | $-$ |

This proves the asserted bracket for $b_*$. From now on $b_*\le b\le3.8476$ and

$$
 \lambda=E_b(D)=\lambda_1\in[1.777119,1.777129],\qquad
 0\le\lambda_0-\lambda<0.00004536,\qquad \lambda_0<1.78 .
 \tag{4}
$$

## 3. Area and torsion

For any holomorphic $G$ smooth on the closed disk define $T_G$ by

$$
 -\Delta T_G=|G'|^2,\qquad T_G|_{\partial D}=0 .
$$

If $M=\int_D |G'|^2\,d\mu$, then

$$
 \|\nabla T_G\|_2^2=\int_D T_G |G'|^2\,d\mu\ \le\ M^2/8.
 \tag{5}
$$

Here multiplicity is allowed. To see this, put $V(y)=\int_{\{T_G>y\}}|G'|^2\,d\mu$. For a regular positive level below the maximum, the divergence theorem, coarea and Cauchy-Schwarz give

$$
 \pi^2 V(y)(-V'(y))\ge
 \left(\int_{\{T_G=y\}} |G'|\,d\ell\right)^2\ge 4\pi^2 V(y).
$$

For the last inequality, Green's formula gives total signed image area $\pi V(y)$. Each image loop of length $L$ has absolute signed area at most $L^2/(4\pi)$, by centering an arclength parametrization and applying the periodic Wirtinger and Cauchy-Schwarz inequalities. Sum over loops. The constant-map case is immediate. Otherwise the critical set has area zero by interior real analyticity, so coarea gives absolute continuity of $V$. Hence $V(y)\le(M-4y)_+$ for $y\ge0$ and integration proves (5).

Let $T$ solve $-\Delta T=1$ on $\Omega$ with zero boundary values. Then $T\circ\Phi=T_\Phi$. Set

$$
 A(y)=\mu\{T>y\},\qquad \tau=A^{-1},\qquad
 p(t)=-4\tau'(t),\qquad \mathcal T=\int_\Omega T\,d\mu .
$$

The same argument gives $-A'\ge4$ almost everywhere below the maximum. Thus $\tau$ is Lipschitz and $0\le p\le1$. The distribution is continuous and strictly decreasing on its support, and $A(T)$ is uniform on $[0,1]$. In particular

$$
 \mathcal T=\int_0^1 \tau(t)\,dt=\tfrac14\int_0^1 t p(t)\,dt,\qquad
 I:=\int_0^1 t(1-p(t))\,dt=4(1/8-\mathcal T).
 \tag{6}
$$

Two lower bounds on $I$ will be useful. Choose a separate Riemann map $\Psi$ taking zero to a maximum of $T$. As $4T_\Psi$ is the harmonic extension of the boundary values of $|\Psi|^2$ minus $|\Psi|^2$, its value at zero is $\sum_{n\ge1}|[z^n]\Psi|^2\le(1+s^2)/2$ by the area formula. Thus $\int_0^1(1-p)\,dt=1-4\max T\ge h^2/2$. Concentrating that deficit at the left endpoint minimizes its first moment, giving

$$
 I\ge h^4/8 .
 \tag{7}
$$

For the sharper bound write $T_\Phi=s^2T_z+sT_L+T_g$, where
$T_z=(1-t)/4$ and $T_L=(1-t)\operatorname{Re}\sum_{n\ge3}a_n z^{n-1}/2$ solves $-\Delta T_L=2\operatorname{Re}g'$. Orthogonality and integration by parts give

$$
 \|\nabla T_L\|_2^2=\sum_{n\ge3}\frac{n|a_n|^2}{2n(n+1)}
 \le h^2/24,\qquad
 2\langle\nabla T_z,\nabla T_g\rangle
 =\sum_{n\ge3}\frac{n|a_n|^2}{2(n+1)}\le h^2/8 .
$$

The $T_z,T_L$ cross term is zero. By (5), $\|\nabla T_g\|_2\le h^2/\sqrt8$. Expanding
$\mathcal T=\|\nabla T_\Phi\|_2^2$ and bounding the remaining cross term by Cauchy-Schwarz gives

$$
 \mathcal T\le s^4/8+s^2h^2/6+sh^3/\sqrt{48}+h^4/8,\qquad
 I\ge4h^2\left((1-h^2)/12-h/\sqrt{48}\right).
 \tag{8}
$$

## 4. The radial comparison with a deficit

Use $-bJ\nabla T$ as potential on $\Omega$. Let $\ell=P_0'/P_0$ at $\nu=\lambda_0$, in the variable $t$. From (3) and the radial equation,

$$
 -\lambda_0/4=\ell(0)\le\ell\le0,\qquad \ell(1)=0,\qquad
 \lambda_0=-4(t\ell)'-4t\ell^2+b^2t/4 .
$$

Define $v(1)=1$, $v'/v=p\ell$, and use the real trial $v(A(T))$. This composition is admissible even if $A'$ is unbounded. Indeed $v(A(y))=\exp(-4\int_0^y \ell(A(u))\,du)$ by change of variables. Coarea and $\int_{T=y}|\nabla T|\,d\ell_{\rm arc}=\pi A(y)$ give its energy less $\lambda_0$ times its mass as

$$
 \begin{aligned}
 &\int_0^1 [tp(4\ell^2+b^2/4)-\lambda_0]v^2\,dt\\
 &\qquad =-\int_0^1 t(1-p)(b^2/4-4\ell^2)v^2\,dt .
 \end{aligned}
 \tag{9}
$$

The identity follows by integrating $4(t\ell)'v^2$ by parts. This choice of logarithmic derivative makes the deficit explicit. We have $1\le v(t)^2\le e^{0.89(1-t)}$, so $\int_0^1 v^2<5/3$. Since $0.6(3.8475^2-1.78^2)/4>1.74$, (9) yields

$$
 E_b(D)-E_b(\Omega)\ge 1.74 I-0.00004536 .
$$

For $0.0095\le h\le0.02$ use $I\ge0.32h^2$ from (8). For $0.02\le h\le0.15$ use $I\ge0.20h^2$ from (8). For $h\ge0.15$ use $I\ge0.15^2 h^2/8$ from (7). In each case division by $h^2$ and substitution of the left endpoint in the cost $0.00004536/h^2$ gives more than $0.002$. This proves (1) for $h\ge0.0095$.

## 5. The active trial for small $h$

Assume $0<h\le0.0095$. In disk coordinates set

$$
 \begin{aligned}
 A_0&=bJ(x,y)/2,\quad L=-bJ\nabla T_L,\quad B=-bJ\nabla T_g,\\
 W&=|\Phi'|^2=1+w_1+w_2+(s-1)w_1,\quad
 w_1=2\operatorname{Re}g',\quad w_2=|g'|^2-h^2,\\
 \mathcal A&=-bJ\nabla T_\Phi=A_0+L+P+R,\quad
 P=B-h^2 A_0,\quad R=(s-1)L .
 \end{aligned}
$$

The pulled-back potential has curl $bW$, as does $\mathcal A$. They differ by a gradient. Conformality cancels the Jacobian in the kinetic term. The excess of energy over $\lambda$ times mass, before division by mass, is therefore

$$
 \mathcal Q[V]=\int_D \left(|(-i\nabla-\mathcal A)V|^2-\lambda W |V|^2\right)d\mu .
 \tag{10}
$$

Let $F=P_1/P_1(1)$ at $\nu=\lambda$, $f(r)=rF(t)$, $u=zF(t)$. We have

$$
 t(2-t)\le f^2\le1.
 \tag{11}
$$

Indeed $F$ is convex and its tangent at one is $1+(1-t)/2$. For the upper bound, $(rf')'=r((1/r-br/2)^2-\lambda)f$ changes sign once from positive to negative since $(b/2-1)^2<\lambda$. Both endpoint values of $rf'$ are zero, so $f$ increases.

Take $V=u+H$, with

$$
 H=\sum_{n=3,4}\left(a_n z^n p_{n,+}(t)+\overline{a_n}\,\bar z^{n-2}p_{n,-}(t)\right).
$$

| $n$ | $p_{n,+}$ | $p_{n,-}$ |
|---|---|---|
| 3 | $2.05-2.42t+0.86t^2$ | $0.70t-0.47t^2$ |
| 4 | $1.1-0.8t$ | $0.27-0.09t$ |

For all higher degrees both polynomials are zero. These trials need no boundary condition. Define the low and high sizes

$$
 a^2=\sum_{n=3,4}n|a_n|^2,\qquad d^2=\sum_{n\ge5}n|a_n|^2,\qquad a^2+d^2=h^2.
$$

### 5.1. Quadratic part

Write $\mathcal D=-i\nabla-A_0$, $U=\mathcal D u$, $X=\mathcal D H-Lu$ and use the real part of the complex inner product for pairings. The constant term of (10) vanishes by the eigenvalue equation, the linear part by angular integration. Its quadratic part is

$$
 \begin{aligned}
 Q_2={}&\|X\|_2^2-2\langle U,Pu+LH\rangle\\
 &-\lambda\left(\|H\|_2^2+2\langle w_1u,H\rangle+\int_D w_2 |u|^2\,d\mu\right)
 =\sum_{n\ge3}n|a_n|^2 C_n .
 \end{aligned}
 \tag{12}
$$

We detail the coefficients to specify the finite check completely. Put $k=n-1$, $A=1-bt/2$, $D_k=(k+2)t-k$. With no correction for that degree the coefficient is

$$
 C_n^0=\int_0^1 t F^2
 \left[bA(1-t^k)+\lambda(1-nt^k)
 +\frac{b^2}{8n}t^{k-1}\big(D_k^2+k^2(t-1)^2\big)\right]dt .
 \tag{13}
$$

For a single real coefficient $a_n$, the radial and tangential components of $L$ divided by $a_n$ are
$(b/2)r^{k-1}(k(t-1)\sin k\theta,D_k\cos k\theta)$.
The angular mean of the tangential component of $P$ divided by $n|a_n|^2$ is $br(t^k-1)/2$, by integration of the curl over the concentric disk. The angular mean of $w_2$ in the same units is $nt^k-1$. These identities give (13). Complex coefficients just shift the phases. Distinct positive frequencies are orthogonal, and the mean of a product with a conjugate only pairs equal degrees in $|g'|^2$.

For $\sigma=\pm1$, set $j=1+\sigma k$, $v=|j|$, $p=p_{n,\sigma}$ and write

$$
 \begin{aligned}
 Y_\sigma&=\sigma\,\frac{bk}{2}(t-1)(F+2tF')
          -\frac b2 A D_k F-\lambda n t F,\\
 K_\sigma&=\int_0^1 t^{v-1}
  \left[(vp+2tp')^2+(j-bt/2)^2p^2\right]dt,\qquad
 M_\sigma=\int_0^1 t^v p^2\,dt .
 \end{aligned}
$$

Then

$$
 C_n=C_n^0+\frac1n\sum_{\sigma=\pm1}
 \left[K_\sigma-\lambda M_\sigma+
 2\int_0^1 t^{(k-1+v)/2}pY_\sigma\,dt\right].
 \tag{14}
$$

In fact $L$ is divergence free and tangential on the circle. The two kinetic mixed terms in (12) combine to $-4\langle L\cdot U,H\rangle$ by integration by parts. Projecting $-2L\cdot U-\lambda w_1u$ onto modes $1\pm k$ gives $r^{k-1}Y_\sigma$ times $a_n$ or its conjugate, respectively. The other terms are the radial kinetic and mass integrals shown above.

The interval check gives $C_3,C_4<-0.043$ and $C_5<-0.124$. For $n=3,4$ it also gives
$\sum K_\sigma/n<0.49$ and $\sum M_\sigma/n<0.0529$, whence

$$
 \|\mathcal D H\|_2\le0.70 a,\qquad \|H\|_2\le0.23a,\qquad \|H\|_\infty\le0.50a .
 \tag{15}
$$

For the last bound, maximizing $t^{v/2}|p|$ by differentiation gives upper bounds $0.49,0.24$ for degree three and $0.31,0.18$ for degree four. Use $0.73^2/3+0.49^2/4<0.25$.

### 5.2. Infinite tail

Let $x=b/2-1$. The radial equation and $f(1)=1$ give

$$
 \int_0^1 f(\sqrt t)^2\,[b(1-bt/2)+\lambda]\,dt=\lambda-x^2 .
$$

For a direct verification, differentiate the energy minus $\lambda$ times mass of the same extended function $u$ on disks of radius $\rho$ at $\rho=1$, with measure $dx\,dy/\pi$. The boundary term is $2(x^2-\lambda)$. After rescaling to $D$, the field becomes $b\rho^2$, the mass multiplier becomes $\lambda\rho^2$, and the variation of the function drops out by the weak eigenvalue equation. This gives minus twice the displayed integral.

In (13) the last term is at most $b^2/(2n(n+1))$ by $f^2\le1$ and direct integration. The remaining mass error is at most $2\lambda/((n+1)(n+2))$ by (11). Use
$-bA=bx-b^2(1-t)/2$ with $f^2\le1$ on the positive part $bx$ and $f^2\ge t$ on the subtracted term. Thus for $n\ge6$,

$$
 C_n\le -x^2+\frac{bx}{n}
 +\frac{2\lambda}{(n+1)(n+2)}
 +\frac{b^2}{n(n+1)(n+2)}<-0.124 .
$$

The last bound follows at $n=6$ using $0.9237<x<0.924$, $b<3.848$, $\lambda<1.78$. This proves

$$
 Q_2\le-0.043a^2-0.124d^2 .
 \tag{16}
$$

## 6. Controlling all higher terms

The following estimates use only $a,d$ and the field bracket. In particular there is no factor $\|g'\|_\infty$. From (5), (11) and (15),

$$
 \|U\|_2\le1.34,\quad \|B\|_2\le1.37h^2,\quad
 \|L\|_2\le0.79h,\quad \|X\|_2\le1.5h.
$$

Here $\|U\|_2^2=\lambda\|u\|_2^2$. Also $\langle B,A_0\rangle\ge0$ by the torsion identity in Section 3, so
$\|P\|_2^2\le b^2h^4/4$. Since $1-s\le h^2$,

$$
 \|R\|_2\le0.79h^3,\qquad \|P+R\|_2\le2h^2 .
$$

### 6.1. Terms of degree at least four

The magnetic derivative in (10) is $U+X+Z$ with

$$
 Z=-(P+R)u-(L+P+R)H,\qquad \|Z\|_2\le2.5h^2 .
$$

The cubic term is

$$
 \begin{aligned}
 Q_3={}&-2\langle U,BH\rangle-2\langle X,Bu+LH\rangle\\
 &-\lambda\left(2\langle |g'|^2u,H\rangle+\int_D w_1|H|^2\,d\mu\right).
 \end{aligned}
 \tag{17}
$$

In extracting it one can drop the radial field $-h^2 A_0$ from $P$ in the cubic pairings, and the constant $-h^2$ from $w_2$ there, by angular orthogonality. Also $\langle U,Ru\rangle=0$ and $\int_D w_1|u|^2\,d\mu=0$.

The remaining kinetic terms are $-2\langle U,RH\rangle$, $-2\langle X,Ru+(P+R)H\rangle$ and $\|Z\|_2^2$. Their absolute values sum to at most

$$
 [1.34\cdot0.79+3(0.79+1)+6.25]h^4 .
$$

The remaining mass terms before multiplication by $\lambda$ are
$2(s-1)\langle w_1u,H\rangle$ and $\int_D(w_2+(s-1)w_1)|H|^2\,d\mu$. Use $\|w_1\|_2\le2h$, $\|w_2\|_1\le2h^2$, (15) and $h\le0.0095$ to bound the sum by $(0.92+0.50+0.23h)h^4$. Thus

$$
 |\mathcal Q[V]-Q_2-Q_3|\le16h^4 .
 \tag{18}
$$

### 6.2. Missing cubic interactions

Split $g=g_l+g_h$ into degrees $3,4$ and degrees $\ge5$. Use these subscripts for linear expressions, assigning $H$ entirely to the low part. By the exact norm formula in Section 3,

$$
 \|L_l\|_2\le0.79a,\quad \|L_h\|_2\le0.50d,\qquad
 \|X_l\|_2\le1.5a,\quad \|X_h\|_2\le0.50d .
$$

Split $B=B_{ll}+B_{lh}+B_{hh}$ by the analogous expansion of $|g'|^2$, with the middle term containing both cross products. We claim

$$
 \|B_{hh}\|_2\le1.37d^2,\qquad \|B_{lh}\|_2\le1.11ad .
 \tag{19}
$$

The first is (5). For $i\in\{3,4\}$ and $j\ge5$, the mixed torsion term is
$\tfrac12(1-t^i)\operatorname{Re}(\bar a_i a_j z^{j-i})$. Integrate its product with its negative Laplacian to see that its gradient times $b$ has squared norm

$$
 b^2\,i|a_i|^2\,j|a_j|^2\,\frac{i}{2j(i+j)} .
$$

For fixed $i$ these gradients are orthogonal over $j$. Sum their squares, then use the triangle inequality over $i$ and Cauchy-Schwarz, observing $b^2(3/80+4/90)<1.11^2$.

All angular frequencies here can be read in polar components, relative to $e^{i\theta}$ for the wave functions and their magnetic derivatives. The shifts of $H,X_l$ are $\pm2,\pm3$. Those of $X_h$ have magnitude at least four. The field $B_{ll}$ and $|g_l'|^2$ have frequencies only $0,\pm1$, so they give zero in (17). The absolute value of a sum or difference of two shifts from $\{\pm2,\pm3\}$ lies in $\{0,1,4,5,6\}$. Thus $\langle X_l,L_l H\rangle$ and $\int_D 2\operatorname{Re}g_l' |H|^2\,d\mu$ vanish. In particular the coefficient of $a^3$ in the bound below is zero.

Here are the absolute bounds for the remaining terms of (17). Entries multiply the indicated monomial.

| Term | $a^2d$ | $ad^2$ | $d^3$ |
|---|---:|---:|---:|
| $2\langle U,BH\rangle$ | $1.34(1.11)$ | $1.34(1.37)$ | $0$ |
| $2\langle X,Bu\rangle$ | $3(1.11)$ | $1.11+3(1.37)$ | $1.37$ |
| $2\langle X,LH\rangle$ | $0.50(0.79)+1.5(0.50)$ | $0.25$ | $0$ |
| Both mass terms | $1.78(2+0.23)$ | $1.78$ | $0$ |

For example the mixed part of $|g'|^2$ has $L^1$ norm at most $2ad$. The contribution of $2\operatorname{Re}g_h'$ against $|H|^2$ is bounded by $2d\|H\|_\infty\|H\|_2$. The kinetic entries follow from (15) and (19) by Cauchy-Schwarz. Hence

$$
 |Q_3|\le 10a^2d+9.2ad^2+1.4d^3 .
$$

Set $y=d/h\in[0,1]$ and $q=0.0095$. By (16) and (18), using $\sqrt{1-y^2}\le1-y^2/2$,

$$
 -\mathcal Q[V]/h^2-0.003\ \ge\
 0.040-16q^2-10qy+(0.081-9.2q)y^2+8.6qy^3+4.6qy^4>0 .
$$

Indeed the degree-four Bernstein coefficients taken together over $[0,1/2]$ and $[1/2,1]$ have minimum $923/8000000$. Finally $V$ is nonzero by orthogonality and $\int_D W|V|^2\,d\mu\le(1+0.5h)^2$ since $\int_D W\,d\mu=1$. Dividing the negative excess by this mass proves (1) also in the small-$h$ range.

## 7. Finite verification and error budget

Run `python -B check.py` from this folder. See [check_output.txt](check_output.txt). The script uses integer endpoint intervals with scale $10^{22}$. Products are rounded outwards by integer floor and ceiling. Division by a positive interval uses an outward reciprocal. All checks raise on failure independently of Python assertion settings.

1. In (3), $P_m=\sum c_jt^j$, where $c_{-1}=0$, $c_0=1$, and substitution into the radial equation gives

$$
 c_{j+1}=\frac{(b^2/4)c_{j-1}-(\nu+mb)c_j}{4(j+1)(j+1+m)} .
$$

Since $b<4$, (3) gives $|c_j|\le1/j!$. After degree 24, the tails of both $P_m$ and $mP_m+2tP_m'$ have absolute value below $2\cdot51/25!<10^{-19}$ on $[0,1]$. This bound is included in the boundary signs and in the normalizing denominator $P_1(1)$.

2. For (13) and (14) the normalized degree-24 numerator is used with that enclosed denominator. The numerator tail changes either $F$ or $F+2tF'$ by less than $3\cdot10^{-19}$ since $P_1(1)\ge e^{-1}$. To check the margin, the exact and truncated normalized functions have absolute values below $10$ for $F$ and $30$ for $F+2tF'$ by (3) or the exponential majorant. For $3\le n\le5$ the bracket in (13) is bounded by $100$, the absolute coefficients of the two functions in $Y_\sigma$ by $40$ each, and $|p_{n,\sigma}|\le6$. Substitution bounds the change in each $C_n$ by less than $10^{-12}$, added in both directions. The polynomial kinetic and mass checks use no series.

3. The script covers the full rectangle $[3.8475387,3.8476]\times[1.777119,1.777129]$ in $(b,\lambda)$ by closed cells. There are respectively $48,4,16$ subdivisions in $b$ for $n=3,4,5$ and eight in $\lambda$. It integrates polynomial intervals term by term using $\int_0^1t^j\,dt=1/(j+1)$. The scalar checks also use a geometric bound on the exponential tail. For a quartic $\sum r_j z^j$ rescaled to $0\le z\le1$, coefficient $i$ in the Bernstein basis is $\sum_{j\le i} r_j\binom{i}{j}/\binom4j$. Positivity implies the stated lower bound by the nonnegative partition of unity.

4. Negative controls remove each low correction separately at a test point and reverse an endpoint sign. Each intentionally false test is rejected. These controls test the verifier. They make no assertion about the spectrum of a deformed domain.

## Scope and attribution

The interval above the first crossing is short. The proof leaves the general question for $b>3.8476$ open. Combined with [Colbois, Léna, Provenzano and Savo, Theorem 1.6](https://arxiv.org/abs/2403.11336), strict disk maximality holds throughout $0<b\le3.8476$. Section 4 adapts their torsion level lines with a prescribed logarithmic derivative. [Fournais and Helffer](https://arxiv.org/abs/1706.01950) give the fixed-domain asymptotic context and torsion gauge. [Duncan, Theorems 1–3](https://zenodo.org/records/24760329) treats directional second variations and the full ellipse family. The choice of two low corrections here was informed by that shape-variation problem. The estimates (10)–(19) are direct trial bounds for the entire conformal series. Neither the sign checks in that preprint nor any large-field asymptotics are needed for (1).
