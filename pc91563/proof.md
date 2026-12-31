# Speed energy and simultaneous instability in one-branch Love-wave inversion

## 1. Statement and scope

Use the transformed coordinate of [Physics Commons PC-91563](https://openrsi.foundation/openrsi-physics/commons/p/PC-091563/). A model $f=(s,W)$ has real $s-1,W$ smooth and compactly supported in $(0,1)$, $s>0$, $W>-1/2$, $Q=s''/s$ and $\|Q\|_{H^1}+\|W\|_{H^1}\le\eta$. Here $\|g\|_{H^1}^2=\int_0^1(g^2+g'^2)$. Outside this interval extend $Q,W$ by zero and $s$ by one. Set $\lambda=p^2$ and write
$$
 y''=(\kappa^2+Q-\lambda W)y,\qquad y=e^{-\kappa x}\quad(x\ge1),
 \qquad F_f=p\sin(p)y(0)+\cos(p)y'(0).
$$
The fundamental root $p_f\in(0,\pi/2)$ of $F_f=0$ for $1\le\kappa\le2$ is the only observation. Throughout,
$$
 \|p_A-p_B\|_{L^\infty[1,2]}\le\delta,\quad
 q=Q_A-Q_B,\quad w=W_A-W_B,\quad X=\|q\|_2+\|w\|_2,
 \qquad D=\log(1/\delta),\quad L=(\log D)/D .
$$
The question asks whether the supremum of $X$ is $O_\eta(L)$ at every sufficiently small fixed radius.

For $0\le \nu\le2$ let $u_f(x;\nu)$ be the solution at $(\kappa,\lambda)=(\nu,0)$ normalized by $u_f(0;\nu)=1$ and satisfying $u_f'(1;\nu)=-\nu u_f(1;\nu)$. This auxiliary parameter $\nu$ denotes a real value of $\kappa$ throughout the proof. Define
$$
 E_f(\nu)^2=\int_0^1 \frac{1}{u_f(x;\nu)^2}
 \left(\int_x^1 W(t)u_f(t;\nu)^2\,dt\right)^2 dx,\qquad
 E(\nu)=\max(E_A(\nu),E_B(\nu)).
$$
In particular $u_f(x;0)=s(x)$. These are quantities of the unknown models used to describe the result. No measurement at $\lambda=0$ is required.

**Theorem 1 (necessary condition and sharp regime).** For every fixed integer $h\ge0$ there are $\eta_h>0$, $C_h\ge1$, $\gamma_h>0$ such that for all $0<\eta\le\eta_h$ and all sufficiently small $\delta$, every pair as above satisfies, uniformly in $\nu\in[0,2]$,
$$
 \boxed{\left|E_A(\nu)^2-E_B(\nu)^2\right|
 \le C_h\left(\delta^{\gamma_h}+D^{-2} E(\nu)^{h+2}\right).} \tag{1}
$$
If at **even one** such $\nu$ the left side is at least $2C_h D^{-2}E(\nu)^{h+2}$, then for some $\beta_h>0$
$$
 \|W_A\|_2+\|W_B\|_2\le C'_h\delta^{\beta_h},\qquad X\le C'_h L. \tag{2}
$$
The order $L$ for $X$ in this regime is sharp. The case $h=0$ already allows a relative energy gap tending to zero on the scale $D^{-2}$. In particular (2) holds if either $W$ vanishes identically, with **both** $Q$ profiles arbitrary. More generally, for any fixed $a>0$ the sharp upper rate holds as soon as one model has $E_f(\nu)\le\delta^a$ at one $\nu$, with constants also depending on $a$. The constants and the small ball can depend on $h$. One cannot send $h$ to infinity at a fixed radius in this argument.

**Theorem 2 (simultaneous lower bound).** At any sufficiently small fixed radius, for all sufficiently small $\delta$ there are admissible pairs with the stipulated data accuracy such that
$$
 \boxed{\|\alpha q+\beta w\|_2\ge c_\eta L\sqrt{\alpha^2+\beta^2}
 \quad\text{for every real }\alpha,\beta.} \tag{3}
$$
The differences are orthogonal and can be supported in the same interval. The full transfer matrices can be made $\delta$-close on any prescribed fixed bounded complex parameter set, with constants allowed to depend on that set. Section 6 gives two separate versions of (3).

- **Nonnegative profiles.** A common positive plateau on the insertion interval gives $W_A,W_B\ge0$.
- **Localization near an arbitrary interior reference.** For any prescribed model strictly inside the ball, both members of the pair approach it in the problem distance. This version uses no plateau. The $W$ profiles may change sign, and the lower constant may depend on the reference. The speed lower bound concerns the two moving models. We make no such claim with one member fixed at the prescribed reference.

A further speed-only example has $Q_A=Q_B=0$ and the same order of separation in $W$.

[Zhang and Cui, #15718](https://github.com/OpenRSI-Foundation/physics-commons/issues/15718) gave the continuation, Fourier reduction, the sharp two-known-speed estimate and a lower bound from varying $Q$. [Soga, PCR-15919](https://openrsi.foundation/openrsi-physics/commons/r/PCR-15919/) proved the general $O_\eta(D^{-1/2})$ upper estimate, sharp order against the unperturbed substrate and a lower obstruction at every interior reference. In both earlier lower constructions $w=0$. Equation (3) strengthens the obstruction in the speed coordinate and in joint directions. It does not raise the known lower rate for the sum. Equations (1)–(2) restrict the pairs that could violate the proposed rate. **The upper bound for general pairs with nearly equal energies remains open.**

## 2. What continuation supplies

We recall the fixed-path argument of [Zhang and Cui, §§2–3](https://github.com/DelicateNorman/love-wave-two-profile-stability/blob/1dfaba4d5052cb1f1632daf720f9b3401dbedb8f/proof.md) and specify the extra sheets used here. For $U=Q-\lambda W$, $Y=e^{\kappa x}y$ solves
$$
 Y(x)=1+\int_x^1\frac{1-e^{-2\kappa(t-x)}}{2\kappa} U(t)Y(t)\,dt .
$$
The kernel is regular at zero. Ordered iteration on compact parameter sets has a factorial majorant. The solution and its depth derivative are entire in $(\kappa,\lambda)$ and converge uniformly on compacts to the free ones when $\eta\to0$, also with parameter derivatives by Cauchy's formula. The real fundamental root is unique for small $\eta$ by separation from zero of the free determinant away from the simple root, and a uniform derivative bound near it.

In the free equation write $b(\lambda)=\sqrt\lambda\tan\sqrt\lambda$, a single-valued meromorphic function with $b'(0)=1$. For $0\le \nu\le2$ take the first $m=h+5$ free solutions of $b(\lambda)=\nu$, beginning in the intervals $[(j\pi)^2,((j+1/2)\pi)^2)$ for $0\le j<m$. They are simple, uniformly separated and avoid poles. Each can be reached from the fundamental root at $3/2$ by a path in the $\lambda$ plane to the desired root there avoiding the discrete poles and critical points of $b$, followed by the real branch to the target. The image under $b$ is followed in order, using local inverse disks even at self-intersections. A finite covering of the paths and real segments suffices. Compact convergence and simple-root uniqueness preserve the chain for all models in a sufficiently small ball.

For each model call the resulting roots $\lambda_{j,f}(\nu)$. Since the initial difference of squared roots is $O(\delta)$ on the observed segment, there exist fixed $C,\gamma>0$ with
$$
 |\lambda_{j,A}(\nu)-\lambda_{j,B}(\nu)|\le C\delta^\gamma . \tag{4}
$$
Indeed on a half-disk at $3/2$ with diameter in the segment the harmonic measure of the diameter is bounded below on an interior subdisk. The two-constants theorem gives a positive power there. Pass through finitely many overlapping disks by three circles, with uniform bounds on the larger disks, taking the minimum exponent over the finite cover. The same reasoning applies to the first two sheets on a small closed disk about any fixed large positive $c$ chosen below. Only finitely many paths are used, independently of $\delta$.

For $\Re\kappa\ge0$, $|\kappa|\ge1$ and bounded $\lambda$, the integral equation gives $Y=1+O(\eta/|\kappa|)$, $Y'=O(\eta)$. Thus in $\Re\kappa>K$ for fixed large $K$ the first two sheets have simple holomorphic roots
$$
 \lambda_{j,f}(\kappa)=a_j^2+O(|\kappa|^{-1}),\qquad a_j=(j+1/2)\pi,\quad j=0,1 .
$$
On small circles about $p=a_j$ use Rouché on $F_f/(\kappa Y(0))=-\cos p+O(1/|\kappa|)$. Identification at $c$ follows by the free limit and uniqueness. All constants in these half-plane estimates can be taken independent of $c>K+2$.

## 3. A weak estimate for arbitrary pairs

We prove
$$
 \|q\|_{(H^3(0,1))^*}+\|w\|_{(H^3(0,1))^*}\le C D^{-2}. \tag{5}
$$
The dual here tests against all of $H^3$, including functions with nonzero traces. We adapt [Soga, §§1–2](https://github.com/gawakkyu0603-bit/physics/blob/831d8a31fd6963c839d781750dc0f62fffd068b6/OpenRSI-Physics/physics-commons-pc91563/proof.md) to a third primitive.

For $g=q,w$ put
$$
 P_g(x)=\tfrac12\int_0^x (x-t)^2 g(t)\,dt\quad(x\ge0),\qquad
 Z_d=\sum_{g=q,w}\|e^{-2dx}P_g\|_{L^2(0,\infty)} .
$$
Keep the quadratic tails for $x>1$. For fixed $c>b>K+1$, $Z_b\le C_{b,c} Z_c$ by norm equivalence for degree at most two on the weighted half-line beyond 1 and direct comparison on $[0,1]$. Also the left side of (5) is at most $C_c Z_c$. Extend an $H^3$ test function past 1 using its quadratic Taylor polynomial there times a smooth cutoff equal to one near 1 and zero near 2. Traces bound the extension norm. Integrate three times by parts on $[0,2]$, using $P_g(0)=P_g'(0)=P_g''(0)=0$.

Use the common parameter $\lambda=\lambda_{j,A}(\kappa)$ in both media and set
$$
 G_j=\int_0^1(q-\lambda w)y_A y_B\,dx,\qquad T_j=G_j/(2\kappa)^3.
$$
The derivative of $y_A'y_B-y_A y_B'$ is the integrand, and the Wronskian vanishes at 1. Thus $G_j=y_A(0) F_B/\cos p$ at this root of $A$. On the fixed disk about $c$, (4) and a uniform lower bound for $|\cos p|$ there give $|T_j|\le C_c\delta^\gamma$, decreasing the disk or exponent if needed.

Write $R=Y_A Y_B$ and $\mathcal L g=\int_0^\infty e^{-2\kappa x}g(x)\,dx$. For $\Re\kappa=d\ge b$,
$$
 T_j=\mathcal L(P_q-a_j^2P_w)+O(Z_d/|\kappa|). \tag{6}
$$
Indeed, with $P=P_q-\lambda P_w$ three integrations by parts give the exact integral
$$
 T_j=\int_0^\infty e^{-2\kappa x}P
 \left(R-\frac{3R'}{2\kappa}+\frac{3R''}{(2\kappa)^2}-\frac{R'''}{(2\kappa)^3}\right)dx.
$$
Here $R=1$ beyond 1 and the exponential controls the polynomial tails. On $[0,1]$ we have
$$
 \|R-1\|_\infty\le C/|\kappa|,\quad
 \|R'\|_\infty\le C,\quad \|R''\|_\infty\le C|\kappa|,\quad
 \|R'''\|_2\le C|\kappa|^2 ,
$$
by $Y''=2\kappa Y'+UY$, $\|U\|_\infty+\|U'\|_2\le C\eta$ and the product rule. This gives the claimed error by Cauchy–Schwarz. In replacing $\lambda$ by $a_j^2$ on the whole half-line, the weighted $L^1$ norm of each $P_g$ is at most a constant times its weighted $L^2$ norm (both weights multiply $P_g$ before taking the norm). On $[1,\infty)$ rescale $v=d(x-1)$ and use finite dimensional norm equivalence for a quadratic times $e^{-2v}$, gaining $d^{-1/2}$. Thus the error constant in (6) is independent of $c$.

With $\kappa=d+i\tau$, Plancherel gives $\|\mathcal L P_g\|_{L^2_\tau}=\sqrt\pi\|e^{-2dx}P_g\|_2$. In particular $\|T_j(b+i\cdot)\|_2\le C Z_b$. On $d=c$ the $L^2$ error in (6) is at most $C Z_c/\sqrt c$. The rows $(1,-a_j^2)$ are independent. Choose $c>b+2$ so large that matrix inversion and Plancherel allow absorption of this error, then fix the paths and small radius. For $|\tau|>N\ge1$ the $L^2$ tails of $\mathcal L P_g$ are at most $C_c\eta N^{-4}$, since $(2\kappa)^4\mathcal L P_g=\mathcal L g'$ by the zero endpoint traces of $g$. Consequently
$$
 Z_c\le C_c\left(\sum_j\|T_j(c+i\cdot)\|_{L^2(-N,N)}+\eta N^{-4}\right). \tag{7}
$$

For completeness choose a fixed radius $0<\rho<1$ for the disk above, and let
$$
 B(\kappa)=\frac{\kappa-c}{\kappa-(2b-c)},\quad
 l=\lfloor\theta D\rfloor,\qquad H=T_j/B^l.
$$
On $\Re\kappa=b$ the boundary norm of $H$ is that of $T_j$. On each circle of radius $\rho$ or $\rho/2$ around $c$, $|B|$ has a fixed positive minimum, so $|H|\le C_c\delta^{\gamma/2}$ for sufficiently small fixed $\theta>0$. Cauchy's formula outside the excised circle represents $H$ by the boundary-line integral and a circle term. The closing semicircle vanishes for fixed $l$ because $G_j$ is bounded and $B\to1$. On the line through $c$ the boundary integral has $L^2$ norm at most $C Z_b$, by the one-sided Fourier multiplier of modulus $e^{-(c-b)|\xi|}$ on its supporting half-line. Equivalently use the Laplace integral of the Cauchy kernel $1/(c-b+i\tau)$. For $|\tau|\ge\rho$ use the circle of radius $\rho/2$, whose contribution is bounded by $C_c\delta^{\gamma/2}/|\tau|$. Inside $|\tau|<\rho$ use the direct disk estimate for $T_j$. Since $|B(c+i\tau)|^2=\tau^2/(\tau^2+4(c-b)^2)$, multiplication back gives
$$
 \|T_j(c+i\cdot)\|_{L^2(-N,N)}
 \le C_c e^{-c_1D/(1+N^2)} Z_c+C_c\delta^{\gamma/2},\qquad c_1>0 .
$$
Take $N=\epsilon\sqrt D$ with $\epsilon>0$ fixed small enough to absorb the first term in (7). This proves (5).

## 4. A positive coefficient and its stability

Fix real $\nu\in[0,2]$. Suppress $\nu$ in the notation. Normalize the decaying solution by its value at zero, writing $u_f(\lambda)=y_f(\cdot;\nu,\lambda)/y_f(0;\nu,\lambda)$ and $m_f(\lambda)=-u_f'(\lambda)(0)$, with the prime denoting depth derivative. Write $u_{f,0}=u_f(0)$ for the whole profile at $\lambda=0$. On any fixed bounded parameter disk required in this section the normalization is regular for small enough $\eta$ by compact convergence. The zero-parameter profile is uniformly bounded above and away from zero, with bounded $H^3$ norm by the equation.

Put $V=\{v\in H^1(0,1):v(0)=0\}$ and let $R_f$ invert the form
$$
 a_f(v,z)=\int_0^1\left(v'z'+(\nu^2+Q_f)vz\right)dx+\nu v(1)z(1)
$$
on $V$. We use real bilinear forms and complexify for power series. The form is uniformly coercive by the boundary condition at 0, Poincaré and smallness of $Q_f$. With $u=u_{f,0}$, direct integration gives $a_f(uv,uz)=\int u^2 v'z'$ on $V$, using $u'(1)=-\nu u(1)$. In particular for $\xi=R_f(W_f u)$,
$$
 u(x)^2(\xi/u)'(x)=\int_x^1 W_f(t)u(t)^2\,dt,\qquad
 a_f(\xi,\xi)=E_f^2.
$$
The forward map on $V$ given by multiplication by $u$ and its inverse are uniformly bounded. Equivalently by duality and the form identity,
$$
 E_f\asymp\|W_f\|_{V^*}\asymp
 \left\|\int_x^1 W_f(t)dt\right\|_{L^2_x},\qquad
 \|W_f\|_2^2\le C\eta E_f. \tag{8}
$$
The second equivalence follows since $v'$ runs through $L^2$ and $\|v\|_{H^1}\asymp\|v'\|_2$ on $V$. The last inequality tests against $W_f\in V$.

We have the convergent expansion
$$
 u_f(\lambda)=\sum_{i\ge0}\lambda^i u_{f,i},\qquad
 u_{f,i}=R_f(W_f u_{f,i-1})\quad(i\ge1).
$$
Indeed the equation for $u_f(\lambda)-u_{f,0}$ in $V$ gives this recursion. For $z\in H^1$, the product bound in $H^1$ and (8) imply $\|R_f(W_f z)\|_{H^1}\le C E_f\|z\|_{H^1}$ since the test product lies in $V$. Also $\|R_f(W_f z)\|_{H^3}\le C\eta\|z\|_{H^1}$ by solving for the second derivative in the equation and taking its $H^1$ norm. Thus, with $E=\max E_f\le C\eta\le1$,
$$
 \|u_{f,i}\|_{H^3}\le C^{i+1} E^{\max(i-1,0)} . \tag{9}
$$
Zero powers mean one. This proves convergence on the fixed disk after shrinking the ball. The Wronskian at $\lambda$ and zero gives
$$
 m_f(\lambda)-m_f(0)=-\lambda\int W_f u_{f,0}u_f(\lambda)\,dx,\qquad
 [\lambda^2]m_f=-\int W_f u_{f,0}\xi\,dx=-E_f^2. \tag{10}
$$

Now use a *common* spectral argument in the two models. The normalized Wronskian gives
$$
 H(\lambda)=m_A(\lambda)-m_B(\lambda)
 =\int_0^1(q-\lambda w)u_A(\lambda)u_B(\lambda)\,dx .
$$
For $n\ge m=h+5$ each product in $[\lambda^n]H$ has indices summing to $n$ or $n-1$. By (9) its $H^3$ norm is at most $C^{n+2}E^{n-3}$, using the algebra property of $H^3$ in one dimension. Testing against (5) and absorbing the number of terms in the exponential constant gives
$$
 |[\lambda^n]H|\le C_0^{n+1} D^{-2} E^{n-3}. \tag{11}
$$
Choose a fixed disk $|\lambda|\le R$ containing all $m$ real nodes $\lambda_{j,A}(\nu)$ and their $B$ counterparts. We can ensure $C_0 R E\le1/2$ by the fixed smallness choice. At each node of $A$, $|H|\le C_h\delta^{\gamma_h}$ by (4), since $m_f=b$ at its own node, and the nodes stay away from poles with bounded derivatives of both the impedance and $b$ in their neighborhoods. The degree $m-1$ Taylor polynomial of $H$ therefore has values bounded by
$$
 C_h(\delta^{\gamma_h}+ D^{-2} E^{m-3})
$$
at all $m$ nodes by (11). The inverse Vandermonde matrix is uniformly bounded by separation and compactness. Read off degree two using (10) to obtain (1). All choices can be made with $h$ fixed first, then the disk, half-plane lines and paths, then a sufficiently small $\eta_h$.

## 5. Consequences for recovery

Under the gap hypothesis of (2), (1) implies $E^{h+2}\le D^2\delta^{\gamma_h}$. By (8) both speed profiles are $O_h(\delta^{\beta_h})$ in $L^2$, for instance with $\beta_h=\gamma_h/(4(h+2))$. The two data curves change by $O_h(\delta^{\beta_h})$ when the two speeds are replaced by zero in the model parameter $W$. This follows from the Volterra equation on the measured compact and the uniform simple-root derivative bound. Both replacement models remain admissible.

Apply the known-speed theorem of [Zhang and Cui, §4](https://github.com/DelicateNorman/love-wave-two-profile-stability/blob/1dfaba4d5052cb1f1632daf720f9b3401dbedb8f/proof.md) with error $C\delta^{\beta_h}$. For clarity, at $W_A=W_B=0$ the unnormalized Wronskian integral $\int q y_A y_B$ is entire in $\kappa$, of growth at most $C e^{C|\kappa|}$ by propagating $(y,y'/(1+|\kappa|))$. It is $O(\delta^{\beta_h})$ on $[1,2]$. The same fixed disk propagation as in §2 bounds it by $C\delta^{\beta'}$ on a fixed circle $|\kappa|=c$ for some $\beta'>0$. On $c\le|\kappa|\le 2N$ the annulus with outer radius $4N$ gives a log-modulus upper bound $C(1+N)-\beta'D\log 2/\log(4N/c)$. This is at most $-N$ for $N=\epsilon D/\log D$ with $\epsilon$ small. On $c+i[-N,N]$ the integral differs from $\mathcal L q$ by at most $C\|e^{-2cx}q\|_2/|\kappa|$. Choose $c$ large before propagation, absorb the error by Plancherel as in §3 and use the $O_c(\eta/N)$ transform tail from $H^1$. This proves (2).

A useful unconditional corollary of (1) is
$$
 E(\nu)^2\le (1+C D^{-2})\min(E_A(\nu)^2,E_B(\nu)^2)+C\delta^{\gamma_h}
$$
for large $D$, by moving the error proportional to $E^2$ to the left. Thus if even one $E_f(\nu)\le\delta^a$ for fixed $a>0$, (8) again gives power smallness for **both** speed perturbations. The same known-speed comparison proves $X=O_{h,a}(L)$, without a gap assumption in this case.

For sharpness in (2) one may use the known-speed lower bound of [Zhang and Cui, §5](https://github.com/DelicateNorman/love-wave-two-profile-stability/blob/1dfaba4d5052cb1f1632daf720f9b3401dbedb8f/proof.md) at radius $\eta/2$ and error $\delta/2$. Even if both $W$ must be nonzero, take a fixed nonzero smooth sign-changing interior bump $g$ and set $W_A=\delta^2 g$, $W_B=\delta^3 g$. The spare budgets suffice, the $Q$ difference is unchanged and (8) gives $E_B/E_A=O(\delta)$ uniformly. This use of a previous lower bound is only to match (2). The substantial speed difference in (3) requires a separate construction.

## 6. Simultaneous instability with smooth coefficients

The trigonometric cancellation below adapts the ordered-integral argument of [Yang and Liu, equations (11)–(12), (20)](https://arxiv.org/pdf/0807.4058) and [Uhrig and Lidar, Appendix B](https://arxiv.org/pdf/1002.1484). We need a smooth endpoint-flat oscillation, a depth envelope for the Sobolev budget, and a first-order equation that is affine in the sign even with the physical constraint on $Q$.

Choose a closed interval $I=[a,a+2b]\subset(0,1)$ with $b>0$. For $0\le\theta\le\pi$ write
$$
 x=a+b(1-\cos\theta),\qquad
 f_n(x)=\sin^4\theta\, S(n\theta).
$$
Here $S$ is a nonzero real smooth odd $2\pi$-periodic function, $S(t+\pi)=-S(t)$, vanishing near $\pi\mathbb Z$. For example take $S(t)=\sin t\,\psi(\sin^2 t)$ for a smooth nonzero bump $\psi$ inside $(1/4,3/4)$. Extend $f_n$ by zero off $I$. For positive integer $n$ it is smooth and zero on neighborhoods of both endpoints. Its oscillatory factor has an absolutely convergent sine series with frequencies odd multiples of $n$. For $n>5$,
$$
 \int f_n\,dx=b\int_0^\pi \sin^5\theta\,S(n\theta)\,d\theta=0
$$
by sine orthogonality. For all large $n$,
$$
 \|f_n\|_2\asymp1,\quad \|f_n'\|_2\asymp n,\quad
 \|f_n''\|_2\le C n^2,\qquad \|f_n\|_\infty\le C. \tag{12}
$$
Indeed $d/dx=(b\sin\theta)^{-1}d/d\theta$. The first derivative times $b$ is $4\sin^2\theta\cos\theta\,S(n\theta)+n\sin^3\theta\,S'(n\theta)$. Applying the operator again gives bounded coefficients multiplying $S,nS',n^2S''$. On $[\pi/4,3\pi/4]$ the squared $L^2$ masses of $S(n\theta)$ and $S'(n\theta)$ are bounded below by counting complete periods, proving both lower estimates.

Choose a fixed small $\epsilon>0$ and $\sigma=\pm1$. Define
$$
 v_\sigma=\sigma\epsilon n^{-2}f_n,\qquad
 s_\sigma(x)=\exp\left(\int_0^x v_\sigma(t)\,dt\right),\qquad
 W_\sigma=W_*+\sigma\epsilon n^{-1} f_n.
$$
Here $W_*$ can be zero, or a common nonnegative smooth compactly supported function equal to a positive constant $d$ on $I$. In the zero case set $d=0$. The mean cancellation gives $s_\sigma=1$ beyond $I$ on both sides. Also
$$
 Q_\sigma=v_\sigma'+v_\sigma^2,\qquad
 q=2\epsilon n^{-2} f_n',\qquad w=2\epsilon n^{-1} f_n.
$$
By (12) and the product rule the ball cost is at most $\|W_*\|_{H^1}+C(\epsilon+\epsilon^2)$. Choose the plateau and $\epsilon$ small in terms of the prescribed radius, independently of $n$. For positive $d$ both $W$ profiles are nonnegative for large $n$. We have $\int qw=0$ by integration of $(f_n^2)'$, and both $L^2$ differences are bounded below by $c\epsilon/n$.

**Transfer estimate.** On $I$ propagate the vector $(y,y'-v_\sigma y)^t$. It coincides with $(y,y')^t$ at the endpoints and satisfies
$$
 \frac{d}{dx}\binom{y}{y'-v_\sigma y}=
 (A+\sigma f_n B_n)\binom{y}{y'-v_\sigma y},\qquad
 A=\begin{pmatrix}0&1\\ \kappa^2-\lambda d&0\end{pmatrix},
 \qquad B_n=\begin{pmatrix}\epsilon n^{-2}&0\\-\lambda\epsilon n^{-1}&-\epsilon n^{-2}\end{pmatrix}.
$$
The quadratic term in $Q$ cancels exactly. Both matrices are uniformly bounded on a prescribed compact parameter set. Expand the forward propagator by ordered integrals from $\theta=0$ to $\pi$. Each word of length $r$ has a constant ordered matrix product and scalar factors, apart from $b$,
$$
 A\mapsto \sin\theta,\qquad B_n\mapsto \sin^5\theta\,S(n\theta).
$$
Words with an even number of $B_n$ agree for the two signs. **Every word with an odd number vanishes if $5r<n$.**

To see this, first truncate the sine series of $S$. Integrate from the innermost variable outwards, always from 0 to the next variable. After $j$ integrations with an even count of $B_n$ the primitive is a sum of cosines (including constants) of frequencies $ln+t$, with $l$ even, $|t|\le5j$. For an odd count it is a sum of sines with $l$ odd and the same shift bound. Start with the constant one. The $A$ factor is a sine of shift one and the $B_n$ factor a sum of cosines with odd $l$ and shifts at most five. Product-to-sum gives a sine integrand when the new count is even, and a cosine integrand when it is odd. In the latter case frequency zero is impossible since $5j<n$. Thus integration produces exactly the asserted types, with integration constants allowed in the even case. The final sines vanish at $\pi$. Uniform convergence passes this finite-word assertion to $S$ itself.

The ordered simplex bound therefore gives, for the two transfers across $I$ and $r_0=\lceil n/5\rceil$,
$$
 \|T_+-T_-\|\le 2\sum_{r\ge r_0} C^r/r!
 \le C_1(C_2/r_0)^{r_0}. \tag{13}
$$
The full forward transfers have the same bound up to a fixed constant because the outside factors are common and bounded. Backward transfers do too by the inverse difference identity and bounded inverse propagators. Use a compact containing $1\le\kappa\le2$, $0\le p\le\pi/2$ as well as any further prescribed bounded set. The common terminal vector and boundary row are bounded there. On the observed segment both roots lie in a uniform simple-root neighborhood of the free root, so the mean value theorem transfers (13) to their difference.

For $n=\lceil 15D/\log D\rceil$ the log of the resulting upper bound is at most $-(3-o(1))D$, hence the data tolerance holds. Orthogonality and (12) prove (3). Omitting $v_\sigma$ (zero diagonal in $B_n$) gives the same speed obstruction at $s_A=s_B=1$.

**Localization.** Fix a reference $(s_*,W_{\rm ref})$ strictly inside the ball. Choose $I$ inside a terminal open interval on which $s_*=1$ and $W_{\rm ref}=0$, as in the insertion argument in [Soga, §5](https://github.com/gawakkyu0603-bit/physics/blob/831d8a31fd6963c839d781750dc0f62fffd068b6/OpenRSI-Physics/physics-commons-pc91563/proof.md). Here take $W_*=0$ and $d=0$, so there is no common positive plateau. Replace the pair by $(s_*s_\sigma,W_{\rm ref}+W_\sigma)$. On $I$ the two speed perturbations are $\pm\epsilon n^{-1}f_n$ and each changes sign because $f_n$ is nonzero with zero mean. Disjoint supports add the two $Q$ profiles exactly, and the common external propagation is bounded. Choose $\epsilon$ within the spare ball budget. By (12) each model is within $O(1/n)$ of the reference in the problem distance. Equation (3) holds with a reference-dependent constant. Both members move as $n$ grows. The order-$L$ speed separation is between these two models. Keeping one model fixed at an arbitrary prescribed reference is outside this claim. For the free reference, (2) rules out such a fixed-reference speed lower bound.

## 7. What remains

A sequence with $X/L\to\infty$ would have to fail the gap test at **every** $\nu\in[0,2]$ for each fixed $h$ applicable at its radius. The argument gives no way to distinguish general profiles of nearly the same energy using (1) alone. In particular large relative changes of the oscillatory part of $W$ can coexist with that constraint. The simultaneous examples establish an obstruction at order $L$ and leave the possibility of a worse modulus unresolved.
