# Analytic appendix · From the radial orbit to two phase speeds

This appendix proves the inputs to [Section 2 of the pair argument](proof.md). It follows the radial reduction, frequency iteration and Weber matching of Xinglang Zhang and Zhiqing Cui in their [main note, Sections 3–9](https://github.com/DelicateNorman/bubble-floquet-edge/blob/9870acf7c2055736f34df2116267ffcdb6eee324/proof.md) and [addendum, Sections 2–5](https://github.com/DelicateNorman/bubble-floquet-edge/blob/9870acf7c2055736f34df2116267ffcdb6eee324/edge-law.md). We give the details needed for the different cut, moving thresholds, signed mixed derivative and square-integrable discarded count. The phase differentiated below is an explicit smooth comparison phase. No derivative of a transfer error is taken.

Use $X\le E\le 2X$, $L=1+\log X$, and write $\mathcal L$ for a fixed power of $L$ which may differ at each occurrence. In Sections B–D suppose
$$
 c_0 L\le s=(n-\sqrt2 E)/\sqrt E\le C\log E,
$$
for fixed $c_0>0,C<\infty$, with $w_n=e^{-cs}\ll X^{-3/10}$ when estimating the width. These restrictions follow from (4) of the pair argument with $p\le X^{1/5}$ and a suitable $c_0$. Interpolation between two retained degrees respects the same inequalities.

## A. Coordinates and frequency estimates

The conserved potential $R^{-2}+R^2+R^3$ is strictly convex, with minimum 3 at 1. The two simple turning points give a periodic solution, continued by reflection. Differentiation of the energy gives the radial equation in the question by continuity at the turns. Set
$$
 r=\sqrt E R,\quad x=\log r,\quad d\tau=\sqrt{2E}\,R^{-5/2}dt,\quad y=r^{1/4}f,
$$
taking the minimum at $\tau=0$ and the maximum at $\tau=T_0$. With dots now denoting $\tau$ derivatives, direct substitution yields
$$
\begin{aligned}
 \dot x^2&=F(r)=1-r^{-2}-r^2/E^2-r^3/E^{5/2},\\
 \ddot x&=r^{-2}-r^2/E^2-\tfrac32 r^3/E^{5/2},\\
 \ddot y+Qy&=0,\qquad Q=\frac{\beta(n)r^2}{2E^2}
            +\frac{24n-25}{16}F(r)-(n-3/4)\ddot x.
\end{aligned}\tag{A}
$$
Indeed before removing the first derivative the damping term is $\dot x\,\dot f/2$ and the acceleration term is $-(n-1)(\ddot x-3\dot x^2/2)f$. All changes of state are periodic and invertible. Thus the trace is unchanged and the determinant is one.

For a positive frequency $v$ define
$$
 \mathcal D(v)=-\ddot v/(2v)+3(\dot v/v)^2/4,\quad
 Z_v=(\sqrt v\,y,(\dot y+\dot v\,y/(2v))/\sqrt v)^t.
$$
In the phase variable $\int v$, the first component has derivative the second and oscillator coefficient $1+(Q-v^2+\mathcal D(v))/v^2$. Variation of constants about the rotation
$\mathcal P(b)=\left(\begin{smallmatrix}\cos b&\sin b\\-\sin b&\cos b\end{smallmatrix}\right)$
therefore bounds the transfer error by
$$
 \exp\left(\int |Q-v^2+\mathcal D(v)|/v\,d\tau\right)-1.           \tag{B}
$$
In any time coordinate use $v_0[q]=\sqrt q$, $v_{i+1}[q]=\sqrt{q+\mathcal D(v_i[q])}$ with derivatives in that coordinate and the positive real branches. Write $v[q]=v_3[q]$.

Here are the local bounds used with (B). On a complex time disk of radius comparable to $\ell$ suppose $q$ stays within half of its central positive value of order $P_*^2$. Use $N+1$ nested losses of radius comparable to $\ell/(N+1)$, leaving half the initial radius. For frequencies within a small fixed fraction of $P_*$ of $\sqrt q$, Cauchy's inequalities bound $\mathcal D$ by $O((N/\ell)^2)$ and its Lipschitz constant by $O((N/\ell)^2/P_*)$ from one disk to the next. This follows by subtracting the quotients after bounding the first two derivatives and using the common lower modulus. Taking the square root after adding $q$ costs $O(1/P_*)$. For $1\le N\le\kappa\ell P_*$ with small absolute $\kappa$, the iteration stays in the ball and contracts by at most $1/2$. The first step has relative size $O((N/(\ell P_*))^2)$. The residual is $\mathcal D(v_N)-\mathcal D(v_{N-1})$, so
$$
 |v_N-\sqrt q|\ll P_*(N/(\ell P_*))^2,\qquad
 |q-v_N^2+\mathcal D(v_N)|\ll P_*^2 2^{-N}.                      \tag{C}
$$
With $N=3$ keep the contraction factor $O((\ell P_*)^{-2})$ at each step to obtain residual divided by frequency $O(P_*(\ell P_*)^{-8})$. The same bounds hold throughout any parameter polydisk on which the original disk comparison holds. Time reflection preserves the iteration because $\mathcal D$ contains a second derivative and a squared first derivative. Under a constant rescaling $z=d_0\tau$ the frequency in $\tau$ is $d_0$ times that in $z$, at every step.

### Radial sections

Put $B=E^{5/6}$ and split at $r=2$. The inner and outer turning radii are $1+O(E^{-2})$ and $B(1+O(E^{-1/3}))$ by (A) and simple roots. On the inner section the analytic equation for $x$ with even initial data gives $r=\cosh\tau+O(E^{-2})$ in a fixed complex neighborhood up to the section time $t_i$. Indeed its parameters are $E^{-2},E^{-5/2}$, the limiting trajectory is regular on this compact segment and the crossing of 2 is transverse. This also gives analytic $t_i$ on relative energy disks of small fixed radius.

For the outer section use reverse time $u=T_0-\tau$, with length $t_o$. For $v=r/B$ the squared logarithmic speed is
$$
 G(v)=1-v^3-E^{-1/3}v^2-E^{-5/3}v^{-2}.
$$
Near the upper root $v_+$ down to $1/2$ the equation in $\log v$ is analytic on a bounded time interval, with regular even data at the simple root. Below $1/2$ the time from that section is
$$
 \int_{\log v}^{-\log 2} G(e^y)^{-1/2}\,dy .
$$
On the real path to $2/B$ the subtracted terms total at most $1/8+E^{-1/3}/4+1/4$. In a thin complex neighborhood in $y$ and $\log E$ this is still bounded away from 1 in modulus. The $\log E$ derivative of the integrand is bounded by a constant times $E^{-1/3}e^{2y}+E^{-5/3}e^{-2y}$ on the real path, with the corresponding modulus bound nearby. Its integral is uniformly bounded. The derivative of the time map in the lower limit is bounded away from zero and its second derivative is bounded. Local analytic inversion thus gives fixed small disks in time and $\log E$ with uniformly small relative variation in $r$ (the linear term dominates on a sufficiently small circle). Consequently $t_o=O(L)$ and its variation on the parameter disk is bounded, including the moving endpoint.

Write $J=\int_0^{t_o}r\,du$. Uniformly on a smaller complex relative disk in $E$,
$$
 J/B=I_0+O(E^{-1/3}+B^{-1}),\qquad I_0=\int_0^1(1-v^3)^{-1/2}\,dv. \tag{D}
$$
Indeed integrate $G(v)^{-1/2}$ from $2/B$ to $v_+$. Above $1/2$ substitute $v=v_+-z^2$ to get analytic parameter dependence. Below it the difference from the limiting integrand is bounded by $O(|E|^{-1/3}|v|^2+|E|^{-5/3}|v|^{-2})$ along the real segment and its short endpoint deformation, with missing lower length $O(1/|B|)$. This proves (D) and allows fixed-order logarithmic derivatives of its error by Cauchy's inequalities.

## B. The matching cut and the growth test

Take the cubic comparison of the addendum with the modified cut
$$
 \epsilon_0=E^{-1/2},\quad d_0=(AE)^{1/4},\quad z=d_0\tau,\quad
 K=E^{1/20},\quad \tau_c=K/d_0,\quad \lambda=2s/\sqrt A .
$$
On $|z|\le3K$, expansion of (A) gives
$$
 V=Q/d_0^2=z^2+\lambda+\epsilon_0(C_4 z^4+C_2 z^2+C_0)
       +O(E^{-1}\mathcal L(1+|z|)^6),
$$
where
$$
 C_4=-4\sqrt2/(3A^{3/2}),\quad C_2=11s/(2A),\quad
 C_0=(11/4+3\sqrt2 s^2/2)/\sqrt A .
$$
For instance the terms in $Q$ of orders $E\tau^2,\sqrt E\,s\tau^2,E\tau^4$ have coefficients $A,11/2,-4\sqrt2/3$ from $r^2=1+\tau^2+\tau^4/3+O(\tau^6+E^{-2})$ and its reciprocal. At zero the surviving terms through constant order are $2s\sqrt E+11/4+3\sqrt2 s^2/2$. The analytic remainders give the displayed bound.

Set
$$
 \alpha=C_4/8,\quad b=(C_2-6\alpha\lambda)/4,\quad
 T(z)=z+\epsilon_0(\alpha z^3+bz),\quad
 \nu=\lambda+\epsilon_0(C_0-2b\lambda-3\alpha),\quad k_0=T(K).
$$
Pulling $Y''+(t^2+\nu)Y=0$ back by $Y(T)/\sqrt{T'}$ gives coefficient
$$
 \widehat V=(T')^2(T^2+\nu)+T'''/(2T')-3(T''/T')^2/4 .
$$
Its first-order coefficients before the change of $\nu$ are $8\alpha,4b+6\alpha\lambda,2b\lambda+3\alpha$. Thus the same remainder bounds $V-\widehat V$. In states $(m^{1/2}y,m^{-1/2}y_z)$, $m=(1+z^2+\lambda)^{1/2}$, the comparison transfers are bounded uniformly. For the Weber equation use (B) with $\sqrt{t^2+\nu}$ and integrated error $O(\int_{\mathbb R}(t^2+\nu)^{-3/2}dt)=O(1/\nu)$. Its shear is bounded, and $T'\sim1$, $T(z)/z\sim1$ with bounded pullback shear. Variation of constants in these states costs
$$
 O\left(\int_{-K}^K |V-\widehat V|/m\,dz\right)
      =O(E^{-1}\mathcal L K^6).                                   \tag{E}
$$

At the cuts compare $v[V]$ with $T'W(T)$. Here $W(t)=v[t^2+\nu]$. The pulled frequency gives exactly the Weber state by differentiation. Moreover
$$
 \mathcal D(T'v(T))=T'^2\mathcal D(v)(T)-T'''/(2T')+3(T''/T')^2/4.
$$
Hence after the initial root the pulled iteration uses $\widehat V$. On disks of radius a small multiple of $K$ at the cuts, both coefficients have scale $K^2$. The initial relative difference is $O(\mathcal L(\epsilon_0 K^{-2}+E^{-1}K^4))$ including the Schwarzian term. Each step contracts the previous difference by $O(K^{-4})$ and adds $O(E^{-1}\mathcal L K^4)$ by the coefficient mismatch. After three steps the relative error is $O(\mathcal L(\epsilon_0 K^{-14}+E^{-1}K^4))$. Cauchy on one more nested disk bounds the derivative error by the absolute error divided by $K$, so the change of states costs at most the same relative order. Rescaling between $\tau$ and $z$ contributes a common scalar at both cuts.

For the Weber tails and for the physical segment $K\le z\le d_0 t_*$, $t_*$ a small fixed positive time, take $\ell\asymp P_*\asymp |z|$ in the scaled coordinate (use $|t|$ on Weber tails). For the physical segment this follows from the analytic quadratic minimum and $z^2\gg L$. Beyond $t_*$ use fixed time disks and $P_*\asymp\sqrt E r$, by (A) and the radial sections. The residual bound after (C) integrates to $O(K^{-14}+E^{-7/2}L)$. Our choice of $K$ balances $K^{-14}$ with $E^{-1}K^6$ in (E). The total transfer error is $O(E^{-7/10}\mathcal L)$.

### Connection and phase

Let $W(t)=v[t^2+\nu]$ and use the continuous log Gamma on $1/2+i\mathbb R$ real at $1/2$. Define
$$
\begin{aligned}
 \chi&=k_0^2/2+(\nu/2)\log(\sqrt2 k_0)+\pi/4
    +\tfrac12\Im\log\Gamma(1/2-i\nu/2)\\
 &\qquad-\int_{k_0}^\infty (W(t)-t-\nu/(2t))\,dt,\\
 P(n,E)&=2\int_{\tau_c}^{T_0}v[Q]\,d\tau+2\chi .
\end{aligned}\tag{F}
$$
The integral converges by $W(t)=t+\nu/(2t)+O(\mathcal L t^{-3})$. To check the signs use the Weber functions of [DLMF 12.2.3](https://dlmf.nist.gov/12.2#E3) and [12.14.5, 7, 17–23](https://dlmf.nist.gov/12.14#viii) with $a_W=-\nu/2$, argument $\sqrt2 t$. At $+\infty$ the two columns with arguments $\pm\sqrt2 t$ have cosine and sine factors and relative amplitudes $\sqrt l,1/\sqrt l$, where $l=\sqrt{1+e^{-\pi\nu}}-e^{-\pi\nu/2}$. In rotating coordinates the integrable residual gives limits of both rows. The first row along sequences of phase 0 and $\pi/2$ modulo $2\pi$ identifies the two limiting columns. This uses fixed-parameter asymptotics only at infinity. Propagating backwards by (B) gives the subtraction in (F) and a uniform $O(K^{-14})$ error at the cut.

Up to a common scalar the positive matrix of columns is thus $\mathcal P(\chi)\operatorname{diag}(\sqrt l,1/\sqrt l)$. At the negative cut swap columns and negate the derivative row. Multiplication including the exterior rotation gives, within the total error above,
$$
 \mathcal P(P-\chi)
 \begin{pmatrix}0&-l\\1/l&0\end{pmatrix}
 \mathcal P(\chi).
$$
For a real transfer written as $Z\mapsto uZ+v\overline Z$ on the complex plane, determinant one means $|u|^2-|v|^2=1$ and the half-trace is $\Re u$. Growth is exactly $\operatorname{dist}(\arg u,\pi\mathbb Z)<\arctan|v|$. In the comparison matrix $u=i e^{-iP}\sqrt{1+e^{-\pi\nu}}$, $|v|=e^{-\pi\nu/2}$. The angle and width both change by at most the order of the matrix error, since $|u|\ge1$ and both the modulus and arctangent are Lipschitz. Replacing the width by $w_n$ costs $O(w_n E^{-1/2}\mathcal L+w_n^3)$, which is $o(X^{-2/3})$ even for $w_n\ll X^{-3/10}$. This proves (5) with strict tests, including the case of an empty inner arc.

## C. Separating the smooth radial contribution

Put $B_n=\sqrt{\beta(n)/2}$ and
$$
 P(n,E)=B_n F_0(E)+R(n,E),\qquad F_0(E)=2J/E.
$$
In the rest of this appendix subscripts on $R$ indicate partial derivatives. We prove
$$
\begin{aligned}
 |R_E|&\ll X^{-1/2}\mathcal L,\qquad
 |R_{EE}|+|R_{nE}|\ll X^{-1}/L,\\
 R_{nEE}&=\frac{2+o(1)}{\sqrt A\,E^{3/2}s^2}.
\end{aligned}\tag{G}
$$
A bound on $R$ with no derivative control would not suffice for neighboring degrees.

**Outer part.** On the section $2\le r\le r_+$ the term $B_n^2r^2/E^2$ has size comparable to $Xr^2$ and the remaining terms in (A) are $O(X)$. For a lower bound use $F\ge0$ and $\ddot x\le r^{-2}$. The negative term is smaller than a fixed fraction of the capillary term for $r\ge2$. These bounds persist on small fixed time disks and small relative parameter disks in $n,E$ by Section A. Subtracting squares and using (C) with three steps gives
$$
 v[Q]-B_n r/E=O(\sqrt X/r)
$$
throughout smaller disks. After integration the error has size $O(\sqrt X L)$ there. For moving endpoints extend the real path by a short segment at the endpoint using the same analytic integrand. Thus any mixed derivative of total order $j=1,2,3$ costs $O(X^{1/2-j}L)$. By (D),
$$
 B_n F_0'(E)=-\tfrac13 B_n E^{-7/6}(I_0+o(1)),\qquad
 B_n F_0''(E)=O(X^{-2/3}).                                       \tag{H}
$$

**Inner integral outside the cut.** At real time $\tau_c\le\tau\le t_*$ use time radius $c_1\tau$ and radii $c_1 X\tau^2$ in both $n,E$, with small fixed $c_1$. Indeed $Q\asymp X\tau^2$ since $X\tau_c^2\asymp\sqrt X K^2\gg\sqrt X L$. On fixed relative parameter disks, $Q/X$ and its derivatives in the relative parameters are bounded by (A) and the compact inner solution. Evenness gives time derivative $O(\tau)$ for $Q/X$ on the small disks. The chosen radii therefore preserve the comparison, and (C) applies since $\sqrt X\tau^2\gtrsim K^2$. By Cauchy an order $j$ parameter derivative of the integrand is
$$
 O(\sqrt X\,\tau (X\tau^2)^{-j}).
$$
For $t_*\le\tau\le t_i$ use fixed relative parameter disks. Integrating the bounds gives $O(X^{-1/2}L)$ for $j=1$, and
$$
 O(X^{-j/2}K^{2-2j})\qquad (j=2,3).                              \tag{I}
$$
For clarity, when differentiating at a parameter center first keep the lower limit fixed at its central value. The extra short integral to the moving cut has modulus $O(\sqrt X\tau_c^2)=O(K^2)$ on the polydisk of radii $c_1 X\tau_c^2$, because $\tau_c$ is a constant times $E^{-1/5}$. Cauchy gives the same bounds for this piece. At the upper limit $t_i$ the corresponding bound is $O(X^{1/2-j})$ by transversality. This avoids differentiating a singular radial quadrature.

**Connection phase.** Define $g(s)=\Im\log\Gamma(1/2-i s/\sqrt A)$. Formula (F) gives
$$
 2\chi=K^2+\lambda\log(\sqrt2 K)+\pi/2+g(s)+\mathcal E,\qquad
 |\partial^j\mathcal E|\ll X^{-j/2}K^{-2}\mathcal L,\quad 0\le j\le3, \tag{J}
$$
where $\partial^j$ is any mixed derivative in $n,E$ of total order $j$. To verify the error use complex radii $c_2\sqrt X$ in both parameters. Then $s$ changes by $O(c_2)$, $\nu-\lambda=O(X^{-1/2}\mathcal L)$, and $k_0-K=O(X^{-1/2}K^3\mathcal L)$. The square and logarithm replacements cost $O(X^{-1/2} K^4\mathcal L)$. For the Gamma phase continue the imaginary part as the difference of the two log Gamma branches with opposite imaginary arguments divided by $2i$, agreeing on real parameters. On these disks the log derivative is $O(\log(2+s))$ by [DLMF 5.11.2](https://dlmf.nist.gov/5.11#E2). Finally, the Weber integrand with the two leading terms removed is $O(\mathcal L |t|^{-3})$ uniformly on the ray and the short deformation to the varying lower endpoint, by the root expansion and (C). Its integral costs $O(K^{-2}\mathcal L)$. These estimates and Cauchy prove (J).

The first two explicit terms in (J) have mixed derivatives of order $j\ge1$ bounded by $O(K^2 X^{-j}+X^{1/2-j}\mathcal L)$, using $s=n E^{-1/2}-\sqrt{2E}$. By the sectorial Stirling expansion in [DLMF 5.11](https://dlmf.nist.gov/5.11#i),
$$
 g'(s)=O(\log(2+s)),\quad g''(s)=-\frac1{\sqrt A\,s}+O(s^{-3}),
 \quad g'''(s)=\frac1{\sqrt A\,s^2}+O(s^{-4}).
$$
For example $g'=-(1/\sqrt A)\Re\psi(1/2-i s/\sqrt A)$, and the real part is $\log(s/\sqrt A)+O(s^{-2})$. The remainder can be differentiated using the symmetric analytic continuation on disks of radius a small multiple of $s$ inside the two Stirling sectors. Since $\partial_n s=E^{-1/2}$ and $\partial_E s=-\sqrt2 E^{-1/2}-s/(2E)$, the leading term in $\partial_n\partial_E^2 g(s)$ is $g'''(s)(\partial_n s)(\partial_E s)^2$. All terms involving higher derivatives of $s$ are $O(X^{-2}\mathcal L)$. Together with (I) and (J) this proves (G).

## D. The speed ratio

Equations (G) and (H) prove the single-speed bounds of Section 2. For $m=n+h$ set $\rho=B_m/B_n=1+d$ and
$$
 U(E)=P(m,E)-\rho P(n,E)=R(m,E)-\rho R(n,E).
$$
The radial term cancels exactly, including all its energy derivatives. Integrating (G) in the degree, with $s\asymp L$ along the whole segment, gives
$$
 |U'|\ll h X^{-1}/L,\qquad U''\asymp h X^{-3/2}/L^2>0.
$$
Indeed the corrections from $dR_E$ and $dR_{EE}$ are respectively $O(hX^{-3/2}\mathcal L)$ and $O(hX^{-2}/L)$. Now
$$
 \theta=d+\frac{U'}{P_n'},\qquad
 \theta'=\frac{U''-U' P_n''/P_n'}{P_n'} .
$$
The second term in the numerator is $O(hX^{-2}/L)$ and the denominator is negative of order $X^{1/3}$. This proves (6) even when $h=1$.

## E. The infinite tail in mean square

We detail the strengthening of the summation in the main note, Sections 7–9. Take $s_n>C\log E$ with fixed large $C$, now allowing arbitrarily large $n$. Put $H_0=n^{3/2}/E$ and $\delta=\min(1,n/E-\sqrt2)$. At fixed $n$ the allowed energy set is an interval. On the inner section
$$
 Q\asymp H_0^2(\delta+\tau^2).
$$
In fact at the inner turn $Q/H_0^2=1/2-(E/n)^2+O(1/E)$, and its derivative in $r$ along the section is bounded above and below by positive constants. The latter follows on expanding (A) as
$$
 Q=j-(j+k)/r^2+(\beta/2-j+k)r^2/E^2+7r^3/(16E^{5/2}),
 \qquad j=(24n-25)/16,\quad k=n-3/4.
$$
Also $r-r_-\asymp\tau^2$. The comparison extends to disks of small constant times $\ell=(\delta+\tau^2)^{1/2}$ in time and small constant times $\delta$ in $\log E$ by bounded relative parameter derivatives of $Q/H_0^2$ and time evenness as in Section C. There $P_*=H_0\ell$. On the outer section take $\ell=1$, $P_*=H_0 r$ and fixed small time and log-energy disks as before, since $n=O(H_0^2)$.

For a fixed integer $1\le N\le\kappa' H_0\delta$, (C) now holds throughout the cycle. Let $\Theta=2\int_0^{T_0}v_N[Q]\,d\tau$. Equation (B) and periodicity give
$$
 |D_n-\cos\Theta|\ll H_0 B\,2^{-N}
$$
when the right side is small. Applying $\partial_{\log E}$ to the whole inner integral gives $O(H_0/\delta)$ by Cauchy on the parameter disks and the endpoint bound. On the outer section $v_N[Q]-B_n r/E=O(H_0/r)$ by (C), $N\ll H_0$ and subtraction of squares. Its integrated error and log-energy derivative are $O(H_0 L)$ by the fixed disks. Since $\delta B\to\infty$, (D) gives
$$
 \partial_{\log E}\Theta=-\tfrac13 B_n E^{-1} B (I_0+o(1)).
$$
In particular $-\Theta'\asymp P_0/X$ with $P_0=n^{3/2} X^{-1/6}$. This derivative uses one iteration count across the whole allowed interval.

For $n\le6X$ choose $N=\lfloor\kappa_1 C\log X\rfloor$, and for $n>6X$ choose $N=\lfloor\kappa_1 n^{3/2}/X\rfloor$. Both are admissible for small fixed $\kappa_1>0$ since $H_0\delta\gtrsim C\log X$ in the first range and $\delta=1$ in the second. For sufficiently large $C$ the error is small uniformly. Growth requires $\operatorname{dist}(\Theta,\pi\mathbb Z)\ll (P_0 2^{-N})^{1/2}$. There are $O(1+P_0)$ turns and the lower speed bound applies even on a partial turn. The probability on $[X,2X]$ of this degree growing in the discarded region is thus $O((P_0 2^{-N})^{1/2})$.

Use the triangle inequality in $L^2$ for finite partial counts before passing to the limit. The sum of the individual norms up to $6X$ is
$$
 O\left(X^{4/3-\kappa_1 C(\log 2)/4}\right).
$$
Beyond $6X$ it is bounded by a sum of a polynomial in $n$ times $\exp(-c_3\sqrt n)$ for some $c_3>0$, since $n^{3/2}/X\ge6\sqrt n$. This part decays faster than every power of $X$. Choosing $C$ large and using monotone convergence for the squares gives $\mathbb E T^2\ll X^{-10}$, as required.
