# A Cantor family of bounded escaping components at every real order above three

**Theorem.** For every real $\rho>3$ there is a real-symmetric transcendental entire function $f$ with

$$
\log M(R,f)=100R^\rho-\gamma+o(1) \qquad(R\to\infty)
$$

for a constant $\gamma>0$, and a topological embedding

$$
\Psi:\{1,2\}^{\mathbb N_0}\times[-1/20,1/20]\longrightarrow I(f).
$$

Each interval fiber lies in a bounded connected component of the **full** escaping set $I(f)=\{z:|f^n(z)|\to\infty\}$. Different fibers lie in different components. In particular one function of the prescribed exact order has continuum many bounded components containing nondegenerate arcs. No assertion that a component equals its arc is needed.

**Attribution and scope.** This is an extension of [Ali Uyar's order-eight construction, §§2–6](https://github.com/aliuyar1234/eremenko-conjecture-finite-order-lean4/blob/104620231588f760e10136cba188b8160c6cfbbc/PAPER.tex) (December 28, 2026). His preprint already answers the existence question in PC-14993. We use his Möbius fold, rational filters with regularized poles, intervening power iterations, middle-curve exclusion and relative openness argument. We give the estimates here because both the analytic realization and the dynamics change. The new ingredients are a sector construction for arbitrary real $\rho>3$, barriers mapped into a small-value sector, two selectable folds per scale, and convergence with separation of a whole interval of inverse itineraries. The proof is analytic and does not depend on a formal verification of the earlier example.

**Outline.** At each distinguished visit the orbit is high in the upper half-plane. The map folds a region there onto a neighborhood of the negative axis. A long block approximating a power map then returns it to the upper half-plane. A single small-value sector around the positive axis excludes both the sides of each fold and the boundaries of the narrow angular interval used during every power step. This lets us fit the required regions into the plane even when the order is just above three. The two folds can be chosen independently at each visit. Their inverse branches preserve distances up to summable relative errors after normalization. This yields arcs, while a separate connectedness argument confines everything attached to an arc inside the escaping set.

## 1. Scales and angular room

Fix $\rho>3$. Put $k=32$, $d=\pi/32$, $\theta_1=\pi/8$, $\theta_2=\pi/4$. Thus $k\theta_m$ is a multiple of $2\pi$ and $kd=\pi$. Choose

$$
0<h<\min\left(\frac{\pi}{100\rho},\frac{\pi/2-3\pi/(2\rho)}{16}\right),
\quad p\in\mathbb N,\quad p>10\pi/h .
$$

Choose a sufficiently large fixed $\gamma$ and then $a_0$ sufficiently large, with $b_0=a_0^{3/2}$. Set $\lambda=e^{-(p-1)\gamma}$ and $C=e^{\gamma+100}$. Suppress the stage index $j\ge0$ and write primes for the next stage. Use

$$
A=e^a,\quad D=e^b,\quad H=A/100,\quad
P=p^N,\quad N=\min\{n\ge1:p^n\ge a^{20}\},\quad
\phi=-\frac{\pi}{2P},
$$

$$
a'=50\rho P,\qquad b'=\rho P\big(100+k(b-3a/2)\big). \tag{1}
$$

Then $a^{20}\le a'\le a^{21}$, $b/2\le b'/a'\le b$ and hence

$$
2^j\sqrt{a_0}\le b_j/a_j\le a_j .
$$

Indeed the formula for $b'/a'$ gives the two bounds when $b/a\ge 10^3$. The lower bound at least doubles $b/a$, and $b\le a^2\le a'$. All estimates with large $a$ below are uniform over stages and labels. The parameters $\rho,h,p$ and the angular cutoffs of §2 are fixed before $\gamma$. We choose $\gamma$ for the smallness requirements in §§2 and 4. All subsequent large-stage estimates hold on increasing $a_0$ with these parameters fixed. In particular $P\le p a^{20}$ and any fixed power of $a$ times $e^{-c a}$ tends to zero for fixed $c>0$.

On the upper half-plane use

$$
\zeta=i(-iz)^\rho=x+iy,\qquad r=|\zeta|=|z|^\rho,\quad s=\log r,
$$

with $|\arg(-iz)|<\pi/2$. The **sheet** $|\arg(-iz)|<\pi/\rho$ maps bijectively to the plane slit down the negative imaginary axis. There $\alpha=\pi/2+\rho(\arg z-\pi/2)\in(-\pi/2,3\pi/2)$ is the argument of $\zeta$. Define

$$
U=\frac{\zeta+A+iH}{D-\zeta-iH},\quad
\zeta=\frac{(D+A)U}{1+U}-A-iH,\quad
G=-Ce^{i\phi}(U^k+U^{-k}),\quad B=|U|^k+|U|^{-k},
\quad W=e^{-\gamma+100i\zeta}. \tag{2}
$$

A cap of label $m$ has $y\ge0$ and $|\arg U-\theta_m|\le d$. Write $U=e^{t+i(\theta_m+\beta)}$. Throughout these caps $3\pi/32\le\arg U\le9\pi/32$. The two labels use the same $G$.

## 2. Realization by an entire function

We construct $f$ with the stated maximum modulus and with the following estimates. Write $\epsilon=h/1000$ and $Y=a^{50}$. Globally we need

$$
|f(z)|<1\quad (|z|\le1\ \text{or}\ |\arg z|\le4h),\qquad
|f(z)+\lambda(-z)^p|<\epsilon\quad (|z|\ge1,\ |\arg(-z)|\le4h). \tag{3}
$$

On the sheet we need, for each stage,

$$
\begin{aligned}
|f-G-W|&\le P^{-2}(B+|W|) &&(A/20\le r\le3D,\ y\ge-Y),\\
|f-W|&\le P^{-2}|W| &&(|x|\le2D,\ y\le-Y).
\end{aligned} \tag{4}
$$

### 2.1. The rational part

Here we adapt the filters of Uyar §3.1. Put $n=\lceil a^4\rceil$, $\nu=1/(100n^2)$, $l=A/1000$. Start with

$$
G\left(1-\left(\frac{il}{\zeta+il}\right)^n\right)^n
\left(1-\left(\frac{\zeta}{\zeta+iD}\right)^n\right).
$$

Use $U=-(D+A)/(\zeta-D+iH)-1$, $U^{-1}=(D+A)/(\zeta+A+iH)-1$ and $\zeta/(\zeta+iD)=1-iD/(\zeta+iD)$. Replace every reciprocal $1/v$ in these expressions and the inner filter by

$$
E_\nu(v)=(1-e^{i\nu v})/v=-i\int_0^\nu e^{itv}\,dt.
$$

Call the resulting entire function of $\zeta$ $R_j$. With $u=\max(0,-y)$ we have

$$
\begin{array}{ll}
|R_j|\le e^{a^{11}+u} &\text{everywhere},\\
|R_j|\le e^{-a^5/5} & r\le\sqrt A,\\
|R_j|\le r^{-1}e^{a^{11}+u}&r\ge4D,\\
|R_j-G|\le e^{-a}&A/20\le r\le3D,\ y\ge-Y .
\end{array} \tag{5}
$$

For the first bound the sum of absolute polynomial coefficients in the four reciprocal variables is at most $(10CD)^{2n^2+100}$ by expansion. Its logarithm is $O(a^{10})$. The degree is at most $n^2+n+k$ and each replacement is bounded by $\nu e^{\nu u}$. For $r\ge4D$ use $4e^{\nu u}/r$ for one occurrence of the last reciprocal in every monomial, possible since the outer filter vanishes at zero reciprocal.

For $r\le\sqrt A$ or on the last region in (5), the imaginary parts of all denominators are at least $l/2$, giving relative changes at most $e^{-\nu l/2}$. On the small disk $|il E_\nu(\zeta+il)-1|\le 3000/\sqrt A$. Thus the inner filter is bounded by $(6000n/\sqrt A)^n\le e^{-an/3}$. Both regularized Möbius expressions are at most $2D$ in modulus and the outer filter is at most 2, which proves the second bound. On the last region, $|il/(\zeta+il)|<1/10$ and $|\zeta/(\zeta+iD)|<0.98$ by $|\zeta+iD|^2=r^2+D^2+2Dy$. The regularized ratios are still below $0.11$ and $0.99$. Thus the combined filter differs from one by $O(n(0.99)^n)$. Errors from the Möbius replacements are bounded by $e^{O(b)-\nu l/2}$ after taking the fixed powers, and $|G|\le e^{O(b)}$. This proves (5).

### 2.2. Localizing the upper model

Let $S(w)=1/2+\pi^{-1/2}\int_0^w e^{-v^2}\,dv$. For $\Re w\ge0$,

$$
|1-S(w)|\le \frac{2e^{-\Re(w^2)}}{1+|w|},\qquad S(-w)=1-S(w).
$$

Indeed $1-S(w)=\pi^{-1/2}e^{-w^2}\int_0^\infty e^{-2wv-v^2}\,dv$ by analytic continuation. Bound the integral directly or integrate once by parts against $e^{-2wv}$. In particular $|S(w)|\le 3e^{\max(0,-\Re(w^2))}$ everywhere. Form on the upper half-plane

$$
F_+(z)=W+\sum_{j\ge0}S(w_j)R_j(\zeta),\qquad
w_j=(-iz)^{\rho/2}/A_j^{1/8},\quad \Re(w_j^2)=y/A_j^{1/4}.
$$

All powers in this half-plane use the logarithm of $-iz$ with imaginary part between $-\pi/2$ and $\pi/2$. The series converges locally uniformly. More precisely, if $r\ge\sqrt{A_j}$ then $a_j^{11}+a_j\le r$ and the summand is at most $3e^{3r-a_j}$ by (5). Otherwise it is at most $3e^{-a_j^5/5+u/A_j^{1/4}}$. The sum is $O(e^{3r})$.

Use a smooth angular cutoff equal to 1 for $|\arg(-iz)|\le3\pi/(2\rho)+h$ and 0 for $|\arg(-iz)|\ge3\pi/(2\rho)+2h$, with values in $[0,1]$. On its transition bands $y\ge r\sin(\rho h)$ and $\Re w_j<0$. There $|W|\le e^{-\gamma-100r\sin(\rho h)}$. For $r\ge\sqrt{A_j}$ the summand is bounded by

$$
2\exp(a_j^{11}-\sin(\rho h)r^{1/2})
\le 2e^{-a_j-c r^{1/2}}
$$

with some $c>0$, using $r/A_j^{1/4}\ge r^{1/2}$. For $r<\sqrt{A_j}$ use $|S|\le 3$ there and (5), even after multiplying by $(1+|z|)^4\le(1+e^{a_j/(2\rho)})^4$. Consequently the supremum of $(1+|z|)^4|F_+|$ on the transition bands can be made arbitrarily small by first taking $\gamma$ large and then taking $a_0$ large. The same smallness holds on $1\le |z|\le2$ in the upper half-plane by the small-disk estimate. Reflect the cutoff model to the lower half-plane by complex conjugation.

### 2.3. A transition for the power term

We want a power near the negative axis without adding the power to the caps. The gap from the cap sector to the negative axis exceeds $\pi/\rho$. We put the exponential growth of a transition function inside this gap, overlapping one of the growth sectors of $W$.

In the upper half-plane let $\vartheta=\arg z$ and put

$$
m_0=\pi/2+\pi/\rho+4h,\quad
L=m_0-\pi/(2\rho),\quad R_*=m_0+\pi/(2\rho).
$$

On $L-2h\le\vartheta\le R_*+2h$ use $v=-\kappa(ze^{-im_0})^\rho$, with argument $\pi+\rho(\vartheta-m_0)$, where $0<\kappa<\sin(2\rho h)$. Write

$$
J(v)=\int_0^v\frac{1-e^{-t}}{t}\,dt,\qquad
c_0=\lim_{x\to+\infty}(J(x)-\log x),\qquad
T(v)=\frac{J(v)-\log v-c_0}{-2\pi i}
$$

with $0<\arg v<2\pi$. The limit exists since the derivative of the difference on the positive axis is $-e^{-x}/x$. In the right half-plane, with the principal logarithm, the corresponding numerator equals $\int_0^\infty e^{-(v+t)}/(v+t)\,dt$ by continuation from the positive axis. Thus $T=O(e^{-c r})$ in the first collar $[L-2h,L-h]$ for $|z|\ge1$. In the last collar $[R_*+h,R_*+2h]$ the chosen logarithm adds $2\pi i$, so $T=1+O(e^{-c r})$. Here $c>0$ can depend on $\rho,h,\kappa$. Everywhere in the band $|T|=O((1+r)e^{\kappa r})$ for $|z|\ge1$, by direct integration, using $(1-e^{-t})/t=\int_0^1e^{-ut}\,du$.

Smoothly blend 0 to $T$ in the first collar and $T$ to 1 in the last by angular cutoffs. Extend by 0 towards the positive axis and by 1 towards the negative axis. Multiply by $-\lambda(-z)^p$ and reflect to the lower half-plane. This gives an analytic power near the negative axis. The only failures of holomorphicity away from the origin are in the collars. There its $\bar\partial$ derivative is $O(\lambda |z|^{p-1}e^{-c r})$ for $|z|\ge1$.

### 2.4. Correction and growth

Add these models and multiply by a smooth radial cutoff equal to 0 on $|z|\le1$ and 1 on $|z|\ge2$. Call the result $F$. The angular choices leave $|\arg z|\le4h$ empty and $|\arg(-z)|\le4h$ free of the upper and lower terms. All cutoffs are smooth with constant extensions at their ends. For any small $\eta>0$ we can ensure

$$
|\bar\partial F(z)|\le\eta(1+|z|)^{-4}.
$$

Indeed the angular derivatives cost a fixed multiple of $1/|z|$ times the transition errors just estimated, and on the radial collar all models are uniformly small. Define, using planar area,

$$
f(z)=F(z)-\frac1\pi\int_{\mathbb C}\frac{\bar\partial F(\xi)}{z-\xi}\,dA(\xi).
$$

The integral solves the inhomogeneous Cauchy–Riemann equation by the Cauchy–Pompeiu formula (apply locally with a compact cutoff, leaving a holomorphic tail). Its size is $O(\eta/(1+|z|))$. For large $|z|$ split at $|z-\xi|=|z|/2$, integrating the locally integrable kernel directly inside and using the total mass outside. For bounded $z$ split at distance one. Thus $f$ is entire and real-symmetric by reflection of the integral. Taking $\eta$ small and $\lambda2^p<\epsilon/2$ gives (3), including the radial collar.

At most one of the two reflected exponential terms is active at any point. Its modulus is at most $\exp(100|z|^\rho-\gamma)$, attained before adding the other terms on $\arg z=\pi/2+\pi/\rho$ for $|z|\ge2$. All remaining terms together are $O(e^{4|z|^\rho})$ as $|z|\to\infty$. The upper bound and reverse triangle inequality give the claimed $o(1)$ error in $\log M$, so the order is exactly $\rho$ and the function is transcendental.

### 2.5. Errors on the sheet

In the first region of (4), $|\arg(-iz)|\le\pi/(2\rho)+o(1)$ since $Y/A\to0$. Thus the power term is absent and the upper model is fully active. We have $\Re w_j>0$, $|w_j|\ge A^{3/8}/\sqrt{20}$ and $\Re(w_j^2)\ge-Y/A^{1/4}$. By (5) the current summand differs from $G$ by $O(e^{-a}+A^{-3/8}CB)$. For $i<j$ we have $r\ge4D_i$ and $a_i^{11}\le a^{11/20}$. Their sum in modulus is at most $e^{-a/2+2u}$ by (5), since $j\le a$. For $i>j$ we have $r\le\sqrt{A_i}$ and the sum is at most $e^{-a+u}$. Now $e^{2u}=O(1+|W|)$ with $\gamma$ fixed, and the Cauchy correction is $O(e^{-a/\rho})$. Since $P\le p a^{20}$ these bounds give the first part of (4).

In the second region $u\ge a^{50}$ and $r\le2D+u$. For all indices with $r\ge\sqrt{A_i}$ we have $a_i\le2\log r$ and $(2\log r)^{11}=o(u)$ uniformly, because $\log r\le b+\log(3+u)$ and $b\le a^2$. There are at most $2\log r$ such indices. Using (5) and summing the small-disk tail bounds the whole perturbation series by $e^{3u}$ for large $a$. If the power term is present then $\arg(-iz)\ge\pi/(2\rho)+2h$ on this sheet, so $u\ge r\sin(2\rho h)$. Its size is at most $e^{2u}$ for large $a$ by the choice of $\kappa$. Comparison with $|W|=e^{100u-\gamma}$ proves (4).

## 3. Separating the two bands

Fix one label $m$. Let $\theta$ run through $\theta_m-d,\theta_m,\theta_m+d$, denoted by subscripts $-,0,+$. In $y\ge0$ set

$$
g_\theta=(x+A)(D-x)-(y+H)^2-(D+A)(y+H)\cot\theta .
$$

Its sign is the sign of $\theta-\arg U$, by multiplying the fraction in (2) by the conjugate denominator. At $y=0$ its roots are $-A+H\cot\theta+O(A^2/D)$ and $D-H\cot\theta+O(A^2/D)$. Move each root by at most 1 to a number $X$ with

$$
e^{100iX}=
\begin{cases}
1 & \theta=\theta_m\pm d,\\
-e^{i\phi}& \theta=\theta_m .
\end{cases}
$$

This uses $2\pi/100<1$. For $-1\le y\le0$ interpolate the roots linearly from their actual positions at 0 to their chosen positions at $-1$, holding them constant below that. For $y<0$ define $g_\theta=(x-X_L(y))(X_R(y)-x)$ using these roots. This is continuous. The intervals between roots strictly expand as $\theta$ increases since the spacings are bounded below by a positive constant times $A$.

Write $\mathcal B_m=\{g_-<0<g_+\}$ and $\mathcal B_m^+=\mathcal B_m\cap\{g_0<0\}$ in the $\zeta$-plane at this stage. Below the real axis the bands are contained in $-A<x<-A/2$ or $D-A/2<x<D$. In particular their closures avoid the slit and zero ($g_->0$ on the slit). Above and on the real axis the two strict angular ranges are $-d<\beta<d$ and $0<\beta<d$ respectively.

For clarity, $\mathcal B_m$ denotes a band in the coordinate plane. The following estimates concern that plane throughout.

* On a cap $A/10\le r\le3D$. For the lower bound, if $r<A/10$, the product $(x+A)(D-x)$ exceeds $0.89AD$, whereas $(y+H)^2+(D+A)(y+H)\cot(\arg U)<0.4AD$. The upper bound follows from (2) and $\Re U>0$. For $r\ge e^6 A$, the argument $\alpha$ on the cap is at most $9\pi/32+0.02$. Indeed the unshifted term in (2) has argument between 0 and $\arg U$, and the shift has size less than $2A$.
* For $|\beta|\le d$ and $-b+5a/4\le t\le0$, (2) yields $y>0$, $|s-b-t|\le2$ and $0<\alpha\le9\pi/32+0.02$. Before the shift the imaginary part is at least $De^t/16$ and the modulus lies between $De^t/2$ and $2De^t$. Conversely, for $2A\le r\le D/2$ on a cap, $|t-(s-b)|\le3$ by comparing the two distances in $U$.
* Consequently for either label,

$$
\begin{aligned}
\zeta\in\mathcal B_m,\ s\ge a+6
&\ \Longrightarrow\ |\alpha-\pi/2|>1/2,\\
\zeta\in\mathcal B_m^+,\ 2a+10\le s\le b-110,\ \alpha\le\pi/2+0.1
&\ \Longrightarrow\ y>0,\quad -b+2a<t<-100 .
\end{aligned} \tag{6}
$$

In the first implication the lower ends have $\alpha\notin(0,\pi)$. For the second implication the left lower end has $\alpha\ge\pi$ and the right lower end has $s>b-1$, also at their endpoints.

On the lifted zero curves $g_\theta=0$ we claim

$$
\begin{aligned}
|\arg f(z)|&<4h &&(\theta=\theta_m\pm d),\\
|f(z)|&\ge C,\qquad |\arg(-f(z))-\phi|=O(P^{-2}) &&(\theta=\theta_m).
\end{aligned} \tag{7}
$$

Below $-Y$ this follows from the second estimate in (4) and the chosen phases. For $-Y\le y<0$ each zero is within $Y+1$ of its endpoint at $y=0$. The distances to the zero and pole of $U$ remain at least $H/2$, so $\arg U=\theta+O(Y/A)=\theta+o(P^{-2})$. All remaining points of the curves are in the first region of (4). Hence $G$ is $CBe^{i\phi}$ on the sides and $-CBe^{i\phi}$ in the middle up to $o(P^{-2})CB$. For $y\le-1$ the wave points along the positive axis on the sides and along $-e^{i\phi}$ in the middle. For $y\ge Y$ it is negligible. For $-1\le y\le Y$ use

$$
|\zeta+A+iH|\,|D-\zeta-iH|\sin(\arg U)=(D+A)(y+H).
$$

The larger distance is at least $D/2$, the smaller is $O(A)$, and thus $B\ge A$ for large stages. This absorbs even $|W|\le e^{100}$ in the indicated error. Since $B\ge2$ and $\phi\to0$, (7) follows. In particular (3) rules out escape on both side curves.

## 4. Intervening power iterations

From a sheet point $z$ put $v_0=f(z)$, $v_{\ell+1}=f(v_\ell)$ and $v_N=z'$. A central passage means $|v_\ell|>1$ and $|\tau_\ell|\le\pi/p$, where $\tau_\ell=\arg(-v_\ell)$, for $0\le\ell<N$, with $z'$ on the sheet and $|z'|>1$. Put $\tau_N=\arg z'-\pi$ and $L_\ell=\log|v_\ell|-\gamma$. Thus $|\tau_N|<\pi/2+\pi/\rho<5\pi/6$. Let $s',\alpha'$ be the sheet coordinates of $z'$.

By (3), $L_{\ell+1}\le\max(0,pL_\ell)+1$ and

$$
s'/\rho\le\gamma+P(\max(0,L_0)+1). \tag{8}
$$

For $\Re w\ge\gamma+20$, $|\Im w|\le2h$ define

$$
E(w)=\operatorname{Log}\frac{f(-e^w)}{-\lambda e^{pw}} .
$$

This principal logarithm satisfies $|E(w)|+|E'(w)|\le e^{-\Re w}$ and $|\Im E(w)|\le e^{-\Re w}|\Im w|$. Indeed on disks of radius $h$ the relative error is at most $\epsilon e^{(p-1)\gamma-p(\Re w-h)}$ by (3). Cauchy's estimate gives the first bound since $p>10\pi/h$. The second follows by integration from the real axis, where $E$ is real by symmetry.

If $L_0\ge20$, then $L_{\ell+1}\ge2L_\ell$ and with $w_\ell=\log |v_\ell|+i\tau_\ell$ we have

$$
w_{\ell+1}=\gamma+p(w_\ell-\gamma)+E(w_\ell).
$$

Indeed the real identity gives the size induction, and $|p\tau_\ell|\le\pi$, $|\tau_{\ell+1}|\le5\pi/6$ exclude a nonzero multiple of $2\pi$ in the angle. Summing the size errors and multiplying the angular factors $p(1+\delta_\ell)$ with $|\delta_\ell|\le e^{-\gamma-2^\ell L_0}/p$ gives

$$
\left|\frac{s'/\rho-\gamma}{P}-L_0\right|<10^{-3},
\qquad |\tau_N-P\tau_0|<10^{-3}/\rho . \tag{9}
$$

For the second estimate the sum of the bounds for $|\delta_\ell|$ is at most $2e^{-\gamma-L_0}/p$. Divide the bounded final angle by the product of the $1+\delta_\ell$ and take $\gamma$ sufficiently large. This works for arbitrarily long passages.

By (7), a central passage starting on a middle curve has $L_0\ge100$. Therefore $s'\ge a'+6$ and $|\alpha'-\pi/2|<0.01$, since $\alpha'=\pi/2+\rho(\tau_N+\pi/2)$ and $P\phi=-\pi/2$. This excludes membership of $\zeta'$ in **either** next band by (6).

There are two more consequences for central passages from a cap with $-b+5a/4\le t\le0$ and $0\le\beta\le d$. The wave there is negligible by the lower bound for $y$ in §3. We have

$$
-G e^{-i\phi}/C=2\cosh(kt)\cos(k\beta)+2i\sinh(kt)\sin(k\beta).
$$

For $t\le-100$ the imaginary part is nonpositive. Factoring the larger power in (2) and using (4) gives

$$
|L_0-(100-kt)|\le1,\qquad \alpha'\le\pi/2+0.1. \tag{10}
$$

Indeed the positive part of $\sin(\tau_0-\phi)$ is $O(P^{-2})$, since $|f(z)|\ge CB/2$ there, and $|\tau_0-\phi|<0.1$. Apply (9). For $t=0$ and $L_0\ge20$ the model is real after the same rotation and $B=2$. Hence $|\sin(\tau_0-\phi)|=O(P^{-2})$ by $|f(z)|\ge e^{\gamma+20}$. In this case $|\alpha'-\pi/2|<0.01$.

## 5. Inverse branches for a Cantor family of arcs

For each label use the complex coordinate $\xi=t+i\beta$ and let $Z_{j,m}(\xi)$ be the lift of (2) with $U=e^{\xi+i\theta_m}$. Work on the closed rectangles

$$
\mathcal R_j=\{\xi:|\Re\xi/b_j+1/2|\le e_j,\quad 0\le\Im\xi\le d\},
\qquad e_j=\frac1{16}+\frac{2^{-j}}{32}.
$$

Since $1/20<1/16<e_j\le3/32<1/10$, these rectangles accommodate a fixed interval in the normalized real coordinate at every stage. Their successive half-width differences are $e_j-e_{j+1}=2^{-j}/64$. They lie strictly within the radial range of §3. The lifts are holomorphic and injective on neighborhoods of these rectangles. For any two successive labels $m,m'$ we construct a holomorphic inverse branch $D_j^{m,m'}$ from a neighborhood of $\mathcal R_{j+1}$ taking that rectangle into the interior of $\mathcal R_j$. It is expressed in the $\xi$ coordinates and realizes a central passage. The estimates we need for $\xi=D_j^{m,m'}(\xi')$ are

$$
\left|\frac{\xi}{b}+\frac{\xi'}{b'}+1\right|\le K a/b,\qquad
\left| \frac{b'}{b}(D_j^{m,m'})'(\xi')+1\right|\le K a/b \tag{11}
$$

with a uniform constant $K$.

### 5.1. Existence and location

Start with $z'=Z_{j+1,m'}(\xi')$ and $w_N=\log|z'|+i(\arg z'-\pi)$. The geometry in §3 gives

$$
s'=b'+\Re\xi'+O(1),\quad 0<\alpha'\le 9\pi/32+0.02,\quad
\tau_N=-\pi/2+(\alpha'-\pi/2)/\rho .
$$

Solve for $w_\ell$ backwards with the equation in §4 on disks of radius $1/(10p)$ centered at $\gamma+(w_{\ell+1}-\gamma)/p$. Each disk is within $|\Im w|<\pi/p$ since $|\tau_N|<5\pi/6$. For the real parts, (1) gives $10b<(\Re w_N-\gamma)/P<22b$. The sum of the errors in successive affine inversions is bounded by $\sum_{q\ge1}1/(10p^q)<1$. Thus every disk is in $\Re w>\gamma+20$ and $\Re w_\ell\ge\gamma+9bp^\ell$. On the boundary the affine difference $p(w-\gamma)+\gamma-w_{\ell+1}$ has modulus $1/10$, larger than $|E|$. Rouché's theorem gives a unique simple perturbed root in the disk. Its displacement is strictly less than half the radius by the bound on $E$. These choices depend holomorphically on the target by local uniqueness. Now (9) gives

$$
\Re w_0=\gamma+(s'/\rho-\gamma)/P+O(1),\qquad
0.5/\rho<P(\phi-\Im w_0)<2/\rho . \tag{12}
$$

For the folded step put $\xi_*=(\log C+i\phi-w_0)/k$. Its imaginary part is between $0.5/(k\rho P)$ and $2/(k\rho P)$. Substituting (1) and (12) gives

$$
\Re\xi_*=\frac{100}{k}
-\left(b-\frac32a+\frac{100}{k}\right)
  \left(1+\frac{\Re\xi'}{b'}\right)+O(1).
$$

In particular the real part divided by $b$ differs from $-1-\Re\xi'/b'$ by $O(a/b)$. This error is less than $(e_j-e_{j+1})/2$ uniformly for large $a_0$, since $a_j/b_j\le 2^{-j}/\sqrt{a_0}$. The closed disk of radius $1/(10k\rho P)$ about $\xi_*$ lies inside $\mathcal R_j$.

On this disk and on a fixed larger disk of radius $d/4$ about $\xi_*$,

$$
-f(Z_{j,m}(\xi))=Ce^{i\phi-k\xi}(1+q(\xi)),\qquad
|q(\xi)|=O(P^{-2}).
$$

Indeed $|\beta|<d$ there, $-0.7b<t<-0.3b$, the wave is exponentially small, the other power has relative modulus $e^{2kt}$, and (4) applies. On the small circle $|\operatorname{Log}(1+q)|=O(P^{-2})<1/(10\rho P)$. Rouché's theorem therefore gives a unique simple root of $-k(\xi-\xi_*)+\operatorname{Log}(1+q(\xi))=0$. It solves $f(Z_{j,m}(\xi))=-e^{w_0}$. Again the root varies holomorphically, since the displacement is $O(P^{-2})$ and the disk varies continuously. The equation is holomorphic in both variables near each solution, with nonzero derivative in the unknown. Thus the local holomorphic choices agree wherever the prescribed disk selects the same root. These strict disk estimates persist on a neighborhood of the closed target rectangle. This proves the branch assertion and the first bound of (11), the imaginary contributions being $O(1/b)$.

### 5.2. Derivative and convergence

Differentiating the inverse Möbius formula at the next rectangle gives

$$
\frac{dw_N}{d\xi'}=\frac1\rho\frac{(D'+A')U'}{(1+U')^2\zeta'}
=\frac1\rho\left(1+O(e^{-b'/4})\right).
$$

Here $U'$ denotes the next value, of size between $e^{-0.6b'}$ and $e^{-0.4b'}$. The relative shift $(A'+iH')/((D'+A')U')$ is $O(e^{-b'/4})$. The central inverse derivative is

$$
\frac{dw_0}{dw_N}=\prod_{\ell=0}^{N-1}(p+E'(w_\ell))^{-1}
=P^{-1}(1+O(e^{-8b})),
$$

by the real-part bounds. Cauchy's estimate on the larger disk gives $|q'|=O(P^{-2})$ on the small disk. Thus the last inverse has derivative $-k^{-1}(1+O(P^{-2}))$ with respect to $w_0$. Multiplication and $b'/(k\rho P b)=1-3a/(2b)+100/(kb)$ give the second part of (11).

Normalize by $X_j=\xi_j/b_j+1/2$. For a fixed sequence $\sigma\in\{1,2\}^{\mathbb N_0}$ denote the normalized inverse for labels $\sigma_j,\sigma_{j+1}$ by $F_j$. Its source and target rectangles are convex. By (11),

$$
|F_j(X)+X|,\quad |F_j'(X)+1|\ \le\delta_j:=K a_j/b_j,\qquad \sum_{j\ge0}\delta_j<1/10
$$

after increasing $a_0$. Consequently on its source each $F_j$ has upper and lower distance bounds $1+\delta_j$ and $1-\delta_j$. Integrate the derivative of $F_j(X)+X$ on the segment between two points to obtain both bounds. Products over any finite string lie between $1/2$ and 2.

At a finite terminal stage $J$ set $X_J=(-1)^J v$ for $v\in[-1/20,1/20]$. This lies on the lower edge of the normalized rectangle since $e_J>1/20$. Pull back successively. In comparing terminations at $J$ and $J+1$, the discrepancy at stage $J$ is at most $\delta_J$ and hence at most $2\delta_J$ at any earlier stage. For each fixed stage the limit is uniform in $(\sigma,v)$. It is continuous since the finite functions depend on only finitely many labels and continuously on $v$. For fixed $\sigma$ the limiting stage-zero coordinate separates parameters by at least $|v-\tilde v|/2$. Each limiting coordinate lies in its closed rectangle, and by the inverse relation actually in its interior. Define

$$
\Psi(\sigma,v)=Z_{0,\sigma_0}\big(b_0(X_0-1/2)\big)
$$

using these limits. It is continuous and injective on each interval. By the defining equations, its visits at times $T_0=0$, $T_{j+1}=T_j+1+N_j$ lie in the specified rectangles with $0<\beta<d$. All intermediate times are central. The visit sizes tend to infinity by §3, and the intermediate logarithmic moduli are at least $\gamma+9b_j$ by §5.1. Hence every image point escapes. Different codes have different labels at some visit, where their lifted rectangles are disjoint. This proves global injectivity and therefore the embedding assertion by compactness.

## 6. The connected components in the full escaping set

Fix any embedded point of code $\sigma$ and let $Q$ be its connected component in $I(f)$. Each image of $Q$ is connected, consists of escaping points and avoids the closed unit disk. At each intermediate time of a block, every point of the image satisfies $|\arg(-v_\ell)|<\pi/p$. Indeed for $|v_\ell|>1$ on the two boundary rays the model value $-\lambda(-v_\ell)^p$ is positive real, so (3) puts the next image within $\epsilon$ of the positive real half-axis. If its modulus exceeds 1, its argument has modulus at most $\arcsin(\epsilon)<4h$ and it cannot escape by (3). The embedded point satisfies the strict angular bounds, so the whole connected image stays between the rays.

At visit $j$ all points of the image are on the sheet in the lift of $\mathcal B_{\sigma_j}$. To see this, that lift is open and contains the reference visit. No finite boundary point can lie on a sheet edge or at zero, since the inverse coordinate would approach the slit or zero, where $g_->0$. All other boundary points lie on one of the side curves excluded by (7) and (3). Connectedness therefore gives the assertion at every visit. In particular all passages are central, and no other code's fiber meets $Q$.

Now the middle curve at each visit is excluded by §4 using the next band's first inequality in (6). Thus the continuous sign of $g_0$ is fixed by the embedded point. Every visit lies in the lift of $\mathcal B_{\sigma_j}^+$. This reasoning uses only connectedness, including for sets with no paths between some of their points.

At stage $j$ let $K_j$ be the lift under $Z_{j,\sigma_j}$ of

$$
-b+5a/4\le t\le0,\qquad 0\le\beta\le d .
$$

It is compact by §3. Let $V_j$ be its open subregion with $-b+2a<t<-100$ and $0<\beta<d$. Write $z_j=f^{T_j}(z)$ for $z\in Q$.

1. **Forward persistence in $Q$.** If $z_j\in V_j$, (9)–(10) yield $2a'+10<s'<b'-110$. For the lower bound $L_0\ge99+100k$. For the upper bound $L_0\le101+k(b-2a)$, with slack $ka/2-1$ before the error of (9) and the additive term $\gamma/P$ in the normalized size $s'/(\rho P)$. The angle bound in (10) and the second implication in (6) put $z_{j+1}$ in $V_{j+1}$.
2. **No boundary on consecutive trapped visits.** If $z_j\in K_j$ and $z_{j+1}\in K_{j+1}$ then $z_j\in\operatorname{int} K_j$. The angular edges were already excluded. At $t=-b+5a/4$, (9)–(10) give $s'>b'+2$ by the slack $ka/4-1$, contradicting §3. At $t=0$, the next rectangle gives $s'\ge5a'/4-2$, forcing $L_0\ge20$ by (8). The last conclusion of §4 contradicts (6).
3. **Eventual entry.** If all visits lie in $K_j$, then for this point $t<-100$ at every sufficiently late visit. Otherwise (2) and (4) bound $|f(z_j)|$ on a subsequence by a fixed constant, since $B\le 2e^{100k}$ there and $y>0$. This contradicts pointwise escape. Now (9)–(10) give $s'>2a'+10$ at each sufficiently late step, so $t'>-b'+2a'$ by §3. Thus eventually $z_j\in V_j$.

Finally,

$$
Q_*=\{z\in Q:z_j\in K_j\ \text{for every }j\}
$$

is relatively closed and contains the reference point. For any of its points choose a visit in $V_j$ by item 3. By item 2 all earlier visits are interior to their compact sets. Continuity preserves this finite list of conditions in a relative neighborhood, and item 1 preserves the later memberships. Hence $Q_*$ is relatively open. We conclude $Q=Q_*\subset K_0$, which is bounded. Each interval fiber is connected and so lies in this component. At the first differing label the other reference visit has $y>0$ and its angle belongs to the disjoint interval of the other cap. Thus the band separation gives distinct components for distinct codes. This proves the theorem.

The restriction $\rho>3$ enters through the open angular margins in §1. This proof makes no claim at or below three, or about the shapes of the full components beyond the stated properties.
