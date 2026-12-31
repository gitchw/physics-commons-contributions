# The normalized hidden shear has no limit

## 1. Result and mechanism

Use exactly the sphere, belt, even 1-Lipschitz class, two raw moments and absolute errors of [PC-91597](https://openrsi.foundation/openrsi-physics/commons/p/PC-091597/). Write $A(f)$ for the objective and put

$$
 R(\delta)=\delta^{-p}(\log(1/\delta))^\beta M(\delta).
$$

**Theorem.** There are constants $0<\sigma<\rho<1$, $d_0,d_1>0$ and $K>0$, specified below, such that for $e_N=N^{-7}(\rho\sigma)^N$,

$$
 \limsup_{\delta\downarrow0}R(\delta)=K,\qquad
 R(d_0 e_N)\longrightarrow K,\qquad
 \limsup_{N\to\infty}R(d_1 e_N)<K .
$$

One can take $d_1=d_0\sqrt{\rho\sigma}$. The lower bound attaining $K$ uses profiles with $D_2\equiv0$. The upper bounds allow the full error in both channels. This answers the question in the negative.

The starting point is Zhang and Cui's [rate proof](https://github.com/DelicateNorman/zonal-wind-line-moments/blob/b1b98d8a3ba9beabb7c04da89ae4e32363193e31/proof.md) and [spectral inverse](https://github.com/DelicateNorman/zonal-wind-line-moments/blob/b1b98d8a3ba9beabb7c04da89ae4e32363193e31/spectral.md) for [proposal #15798](https://github.com/OpenRSI-Foundation/physics-commons/issues/15798). We use their geometry and endpoint cancellation. The new steps are a sharp limiting norm on the outer circle, a factor of two from real data on the inner circle, and a nonlinear realization of an annular extremal. Integer winding restricts equality for **all** admissible profiles. A restriction on the integer powers used in a particular construction alone would not imply the theorem.

Throughout, angular integrals use $dm(t)=dt/(2\pi)$ on the full circle. Logs are natural.

## 2. Physical data and annular coordinates

Here are the reductions with the constants used in the proof. Define

$$
 H(s)=\int_0^{1/2}\frac{f(q)(1-sq^2)^{3/2}}{(1+q^2)^3}\,dq,\qquad
 m_j(u)=\int_0^{1/2}\frac{q^{2j}u(q)}{(1+q^2)^{7/2}}\,dq
 \quad (0\le j\le2).
$$

With $a=\sqrt2\cot\alpha$, $s=(1+a^2)^{-1}$, the two signs of $a$ give

$$
 \max_{\pm}|D_1|=\frac23\sqrt{\frac{s}{1+s}}
       \left(|H(0)|+\sqrt{1-s}\,|H(s)|\right),\qquad
 \|D_2\|_\infty\asymp |m(2f+f^2)|. \tag{1}
$$

For verification, set $n=(\sqrt{1-r^2},r,q)/\sqrt{1+q^2}$. After pairing latitudes the kernel against $[(1+f)^j-1]\,dq/(1+q^2)^{(5+j)/2}$ is $K_j/\sqrt{a^2+2}$ with

$$
 K_j=\sum_{t=\pm q}\int_{-1}^1 r^j(a\sqrt{1-r^2}+r+t)_+\,dr.
$$

The positive part starts at $r=(-t-a\sqrt{1+a^2-q^2})/(1+a^2)$. Integration gives $K_1=\frac23[1+a\sqrt{s}(1-sq^2)^{3/2}]$. At $a=0$, $K_2=1/2+q^4/6$ and $\partial_a K_2=\pi/8$. Differentiating at the moving cutoffs gives, with $v=a^2$,

$$
 \partial_a^2 K_2=\frac{2}{(1+v)^5}
 \left[v(1+v)^2+(1+v)(1-8v+3v^2)q^2+(-1+10v-5v^2)q^4\right].
$$

Thus the kernels span the three monomials (already by the three jets at zero), and the normalized coefficients are bounded by evaluating at three distinct latitudes. This proves (1) by finite dimensionality. Endpoint phases follow by continuity.

For any input $u$ in place of $f$, the triple $(H(-1),H'(-1),H''(-1))$ has rows $(1,2,1),(0,-3/2,-3/2),(0,0,3/4)$ against $m(u)$. In particular $H_{f^2}(-1)=A(f)^2$. Put

$$
 s(w)=\frac{16w}{(1+w)^2},\qquad
 B_f(w)=(1+w)^3H(s(w))=\int_{-1}^1\mu(x)(1-2xw+w^2)^{3/2}\,dx,
$$

$$
 x=8q^2-1,\qquad \mu(x)=\frac{f(q)}{16q(1+q^2)^3},\qquad
 A(f)^2=\int_{-1}^1 J(x)|\mu(x)|^2\,dx,\qquad
 J(x)=16q(1+q^2)^{9/2}.
$$

The branch is taken from $w=0$ and $B_f$ is continuous on the closed disk. Let $a_*=(2-\sqrt3)/(2+\sqrt3)$ and $w_*=(2-\sqrt5)/(2+\sqrt5)$. The observed interval is $[0,a_*]$ and $s(w_*)=-1$.

Let $W$ map $\mathcal A=\{\sigma<|z|<1\}$ conformally onto the disk slit along $[0,a_*]$, with $W(1)=1$ and outer circle going to outer circle. Write $b=W^{-1}$, $z_0=b(w_*)=-\rho$, and $b(e^{i\theta})=e^{i\psi(\theta)}$. Then $\psi'>0$, $W$ commutes with conjugation, $W(\sigma)=a_*$, $W(-\sigma)=0$ and $\rho=\sigma^\omega$.

For the boundary details one can first open the slit by the inverse of $w=a_*(2+v+v^{-1})/4$ on $|v|>1$. The resulting ring has two analytic Jordan boundaries. The standard annulus mapping theorem and Schwarz reflection give an analytic diffeomorphism of its boundary circles with the two curves, preserving orientation on the outer circle. Uniqueness with the normalization at 1 gives the real symmetry and fixes the positive real interval. Composing back yields $W$ analytic through both circles, with simple critical points at $\pm\sigma$ and a double covering of the slit by the inner circle. The harmonic function in the question pulls back to $\log|z|/\log\sigma$. These coordinates agree with the modulus construction in the rate proof.

Define the factors

$$
 T(z)=1-\sigma^2/z^2,\qquad
 V(t)=\frac{2}{3(1+w)^3}\sqrt{\frac{s(w)(1-s(w))}{1+s(w)}},
 \quad w=W(\sigma e^{it}),\qquad
 v_0(t)=\frac{V(t)}{2|\sin t|}.
$$

The quotient extends to a positive smooth even function, by the quadratic contacts at both ends and $s'(w)>0$ there. By (1),

$$
 V(t)|B_f(W(\sigma e^{it}))|\le\delta. \tag{2}
$$

When $B_f(0)=0$, the supremum of the left side is exactly $\|D_1\|_\infty$.

Write $C_f(z)=B_f(W(z))$, $\kappa=(1+w_*)^3/2$. Since $W'(z_0)s'(w_*)\ne0$, the first three jets of $C_f$ at $z_0$ are an invertible linear function of $m(f)$. For allowed errors,

$$
 C_f(z_0)=-\kappa A(f)^2+O(\delta),\qquad
 C_f^{(j)}(z_0)=O(A(f)^2+\delta)\quad (j=1,2). \tag{3}
$$

The same jet map applied to $f^2$ is bounded by a constant times $A(f)^2$.

## 3. Rescaled compactness and the inner boundary

Use the scales

$$
 S_N=N^{-9/2}\rho^N,\qquad U_N=N^{-5/2}S_N,\qquad
 e_N=\sigma^N U_N,\qquad U_N\rho^N=N^2 S_N^2.
$$

Take $\delta_N=d_N e_N$ with $d_N\to d>0$. For arbitrary feasible $f_N$ put $a_N=A(f_N)/S_N$, $\epsilon_N=(-1)^{N+1}$,

$$
 F_N(z)=\epsilon_N T(z)z^{-N} C_{f_N}(z)/U_N .
$$

We first show $a_N=O(1)$ and subsequential convergence of $F_N$ locally uniformly, with weak $L^2$ convergence on each boundary circle.

**Coefficient identity.** Let $b_n$ denote the Taylor coefficients of $B_f$ (distinct from the map $b$). Put $h=(1-x^2)\mu$, $\lambda_n=(n-3)(n-2)(n-1)n$. For $n\ge4$, the coefficients of $h$ in the orthonormal basis proportional to $(1-x^2)P_{n-2}''(x)$, with positive normalization and $P_j(1)=1$ for Legendre polynomials, are

$$
 h_n=\frac{1}{3}\sqrt{\frac{(2n-3)\lambda_n}{2}}\, b_n . \tag{4}
$$

Indeed the kernel coefficient $[w^n]\,(1-2xw+w^2)^{3/2}$ equals $3(1-x^2)^2P_{n-2}''/\lambda_n$. Both sides have second derivative $3P_{n-2}$ by the generating function and the Legendre equation, and vanish with their first derivatives at the endpoints. Integrating by parts twice gives squared basis normalization $2\lambda_n/(2n-3)$ before dividing to unit norm. Completeness follows from density of polynomials and the factor $1-x^2$ being nonzero almost everywhere. Here $h\in L^2$ since

$$
 Q(x)=J(x)/(1-x^2)^2
$$

is bounded below by a positive constant. Also $\int|\mu|\le C A(f)$ by the original $q$ integral. Consequently $\sum (1+n)^5 |b_n|^2\le C A(f)^2$.

**Bounds.** On the inner circle $|F_N|\le d_N/v_0$ by (2). To bound the outer circle, split the Laurent series of $T C_{f_N}/U_N$ at frequency $N$. For $k<N$ its coefficients are at most $C d_N\sigma^{N-k}$ in modulus by the inner estimate. For $k\ge N$ the outer $\ell^2$ norm is $O(a_N)$. In fact the Taylor tail of $B_{f_N}/U_N$ for $n\ge c_0 N$ already has this $L^2$ bound by (4), preserved up to a constant by composition with $W$ and multiplication by $T$. For smaller $n$, write $W(e^{it})=e^{i\theta(t)}$ and choose $c_0\max\theta'<1/2$. Four integrations by parts with phase $n\theta(t)-kt$ bound each kernel coefficient by $O(k^{-4})$ uniformly, since the phase divided by $k$ has derivative separated from zero and bounded higher derivatives. The sum of absolute Taylor coefficients after scaling is $O(N^{5/2}a_N)$. This proves the asserted bound.

Thus the outer norm of $F_N$ is $O(1+a_N)$. The two boundary bounds control all fixed interior derivatives by Cauchy's formula. Differentiating $F_N$ at $z_0$ using (3) gives

$$
 F_N(z_0)=O((a_N^2+\eta_N)/N^2),\qquad
 F_N'(z_0)=O((a_N^2+\eta_N)/N),\qquad
 F_N''(z_0)=2c\,a_N^2+O(a_N^2/N+\eta_N),
$$

$$
 \eta_N=\delta_N/S_N^2=d_N N^2(\sigma/\rho)^N\to0,\qquad
 c=\frac{\kappa T(z_0)}{2z_0^2}>0. \tag{5}
$$

Comparing $|F_N''(z_0)|\le C(1+a_N)$ with (5) and absorbing the $O(a_N^2/N)$ term proves that $a_N$ is bounded. Pass to a subsequence with $a_N\to a$ and both traces weakly convergent in $L^2$. Laurent coefficients identify the weak limits as the traces of a single analytic $F$ and give locally uniform convergence with derivatives. Indeed the two coefficient lists differ by the factors $\sigma^k$ for Laurent index $k$, and their square summability gives strong radial $L^2$ traces by dominated convergence. We have

$$
 F(z)=(z-z_0)^2 G(z),\qquad G(z_0)=c a^2 . \tag{6}
$$

The quotient has the same trace regularity since its denominator stays away from zero near both boundary circles.

**Sharp inner estimate.** We claim that almost everywhere

$$
 2v_0(t)|F(\sigma e^{it})|\le d. \tag{7}
$$

To see the extra factor, consider the real functions

$$
 Y_N(t)=\epsilon_N\,2\sin t\,C_{f_N}(\sigma e^{it})/(U_N\sigma^N).
$$

They satisfy $|Y_N|\le d_N/v_0$ and $e^{-iNt}Y_N=-i e^{it}F_N(\sigma e^{it})$. Thus the weak limit after this modulation is $L(t)=-i e^{it}F(\sigma e^{it})$. For any integer $j\ge2$, $e^{-ijNt}Y_N$ tends weakly to zero. Testing against a fixed Fourier mode uses an inner coefficient of $F_N$ at index $(j-1)N+O(1)$, exponentially small by the outer bound. Negative indices follow by reality.

For detail, pass further so $Y_N$ itself has weak limit $Y$. Test $Y_N(t)$ against $\Phi(t,Nt)$ for any trigonometric polynomial on the two-torus. The limiting density against $\Phi(t,u)$ with measure $dm(t)dm(u)$ is

$$
 Y(t)+L(t)e^{iu}+\overline{L(t)}e^{-iu}.
$$

This density is bounded in absolute value by $d/v_0(t)$, since for continuous tests the same bound follows by uniform approximation and $\int \Phi(t,Nt)\,dm(t)\to\iint\Phi(t,u)\,dm(t)dm(u)$. For almost every $t$, the range in $u$ has length $4|L(t)|$. This proves (7) even in the presence of low frequency offsets.

## 4. Sharp outer norm, including recovery

Set $t=\psi(\theta)$ on the outer boundary. Define

$$
 \mathcal B(F)^2=
 \int Q(\cos\theta)\,\frac{\psi'(\theta)^5}{9}
       \left|\frac{F(e^{it})}{T(e^{it})}\right|^2 dm(\theta).
 \tag{8}
$$

We prove $\mathcal B(F)\le a$ and then realize this norm exactly in the limit for a dense enough family. The singular factors in $Q$ make the recovery step relevant.

### Two coefficient facts

For either the basis in (4) or the ordinary orthonormal Legendre basis, encode coefficients $u_j$ by $\sum_j u_j e^{ij\theta}$ using the displayed indices (starting at 4 or 0), extending the list by zeros. If vectors $u^{(N)}$ are bounded in $L^2(dx)$ and each fixed coefficient tends to zero, then for every continuous $g$ on $[-1,1]$,

$$
 \int g(x)|u^{(N)}(x)|^2dx
 =\int g(\cos\theta)\left|\sum_j u_j^{(N)}e^{ij\theta}\right|^2dm(\theta)+o(1). \tag{9}
$$

Indeed multiplication by $x$ is tridiagonal with zero diagonal and off-diagonal entries tending to $1/2$. For degree $\ell$ and associated order $m=0,2$ the entry towards $\ell+1$ is
$\sqrt{((\ell+1)^2-m^2)/((2\ell+1)(2\ell+3))}$, by orthogonality, parity and the ratio of leading coefficients after removing the common factor. For a polynomial $g$ the two matrices therefore differ by a finite-band matrix with entries vanishing at infinity, hence a compact operator. The missing initial indices only change finitely many rows. This proves (9) by uniform approximation.

For $D=-i\partial_\theta$, let $L_N^+$ denote the Fourier multiplier $(j_+/N)^{5/2}$, $j_+=\max(j,0)$. For smooth periodic $P$,

$$
 \left\|L_N^+(e^{iN\psi}P)-e^{iN\psi}(\psi')^{5/2}P\right\|_2\longrightarrow0. \tag{10}
$$

For polynomials in $D/N$ this follows by differentiation. Outside a fixed interval $0<c_1\le j/N\le c_2$ strictly enclosing the range of $\psi'$, integration by parts any fixed number $k$ of times gives Fourier coefficients $O_k((N+|j|)^{-k})$. Hence polynomial approximation of $x^{5/2}$ on the interval proves (10). The same estimate works for $e^{-iN\psi}$ with the frequency interval reflected and symbol zero there.

### Necessity

Use (4) for $h/S_N$ and encode its coefficients by $u_N(\theta)$. The functions $B_{f_N}/U_N$ on the circle are bounded in $L^2$ since $T$ does not vanish there and $F_N$ has bounded outer norm. Thus each fixed coefficient of $h/S_N$ tends to zero. By (4),

$$
 \left\|u_N-\tfrac13 L_N^+(B_{f_N}/U_N)\right\|_2=o(1).
$$

Indeed the multiplier ratio for $n\ge4$ tends to one, the weighted sums are bounded, and finitely many low terms vanish. By weak convergence of $F_N$ and the change of angle, $\epsilon_N e^{-iN\psi} B_{f_N}/U_N$ tends weakly to $F(e^{i\psi})/T(e^{i\psi})$. Moving the self-adjoint multiplier to smooth tests and using (10) proves

$$
 \epsilon_N e^{-iN\psi}u_N
 \rightharpoonup \tfrac13(\psi')^{5/2} F(e^{i\psi})/T(e^{i\psi}).
$$

Use (9) with the continuous truncations $\min(Q,M)$, extended by $M$ at the ends, and weak lower semicontinuity. Since $a_N^2=\int Q|h/S_N|^2$, letting $M$ increase proves $\mathcal B(F)\le a$.

### Realization for finite Laurent polynomials

Put $E(w)=w(1-w^2)^6$. For any fixed real-coefficient Laurent polynomial $P(z)=\sum_j p_j z^j$ prescribe

$$
 B(w)=\epsilon_N U_N E(w)\sum_j p_j
       \left[b(w)^{N+j}+\sigma^{2(N+j)} b(w)^{-(N+j)}\right]. \tag{11}
$$

Take $N$ large enough that every $N+j>0$. The bracket has matching continuous values on the slit, hence extends analytically by Morera's theorem and removability at the ends. It extends past the outer boundary as well. The target has real Taylor coefficients and $B(0)=0$. The normalized annular function in §3 is

$$
 T(z) E(W(z))\left[P(z)+(\sigma/z)^{2N}P(\sigma^2/z)\right]
 \ \longrightarrow\ F_P(z)=T(z)E(W(z))P(z) \tag{12}
$$

locally with all derivatives. On the inner circle the two summands before demodulation are conjugates, so (1) gives

$$
 \|D_1\|_\infty/e_N\le 2\sup_t v_0(t)|F_P(\sigma e^{it})|. \tag{13}
$$

Here and below these data refer to the exact inverse of (11).

For clarity, that inverse from Zhang and Cui is

$$
 \mu=\tfrac16\sum_{n\ge4}(2n-3)b_n P_{n-2}'',\qquad
 f(q)=16q(1+q^2)^3\mu(8q^2-1)\quad(0\le q\le1/2).
$$

Analyticity gives smooth convergence, and (4) recovers indices $n\ge4$. For the four remaining indices, every transform $B$ satisfies at $1$ the relations $B'=3B/2$, $B'''=3B''/2-3B/2$, also for $B(-w)$ at $1$. They follow by differentiating the kernel along real radii, using $|w-x|/\sqrt{1-2xw+w^2}\le1$ for domination through order three. Our target satisfies them by its zeros. A cubic satisfying these homogeneous conditions vanishes, as seen separately on its even and odd parts. Also $P_{n-2}''(\pm1)=(\pm1)^n\lambda_n/8$, so the zeros through order five at $\pm1$ give $\mu(\pm1)=0$. Even reflection and extension by zero are continuous. Each fixed order of angular differentiation of $B/U_N$ costs at most a polynomial in $N$ by (11). Parseval and the polynomial bounds for fixed derivatives of Legendre polynomials then give a Lipschitz bound $U_N$ times a polynomial in $N$, eventually below one. These assertions are uniform for bounded coefficients with fixed support.

We now prove the sharp identity

$$
 \lim_{N\to\infty} A(f)^2/S_N^2=\mathcal B(F_P)^2. \tag{14}
$$

Using only (9) for $h$ with truncated weights could lose endpoint mass. Instead expand $\mu$ itself in ordinary Legendre polynomials. Write $B/U_N=(1-w^2)^6 L(w)$, $L=\sum l_m w^m$, taking $l_m=0$ for $m<0$. The coefficient of the unnormalized $P_j$ in $\mu/U_N$ is

$$
 \frac{2j+1}{12}
 \sum_{n=j+4,j+6,\ldots}(2n-3)
 [(n-2)(n-1)-j(j+1)]\, [w^n]\,((1-w^2)^6 L).
$$

This follows by applying twice $P_k'=\sum_{i<k,\ k-i\ {\rm odd}}(2i+1)P_i$. For $l_{j+k}$ with even $k\ge4$ the multiplier cancels by a sixth difference of a cubic. The surviving shifts are $k=-8,-6,\ldots,2$. Their multipliers have leading terms

$$
 \frac23 j^3\sum_{\substack{0\le i\le6\\k+2i\ge4}}
      (-1)^i\binom6i(k+2i-2),
$$

with errors $O((1+j)^2)$. The sums in order are $2,-8,12,-8,2,0$. Passing to orthonormal coefficients multiplies by $\sqrt{2/(2j+1)}$. Consequently the Fourier encoding of $\mu/S_N$ differs in $L^2$ by $o(1)$ from

$$
 \tfrac43(1-e^{2i\theta})^4 L_N^+ L(e^{i\theta}). \tag{15}
$$

Indeed replacing $j^{5/2}$ by $(j+k)_+^{5/2}$ costs $O((1+j)^{3/2})$ per shift before division by $N^{5/2}$. The squared errors are bounded by $C N^{-5}\sum_m(1+m)^3|l_m|^2=o(1)$ by the angular derivative bounds through order two. Fixed coefficients vanish after scaling. On the outer circle $L$ equals $\epsilon_N e^{iN\psi} e^{i\theta}P(e^{i\psi})$ plus a term exponentially small even after any fixed number of derivatives. Apply (10) to (15) and then (9) with continuous $g=J$. The resulting integral is (8) for $F_P$, since

$$
 \frac{|1-e^{2i\theta}|^{12}}{9(1-\cos^2\theta)^2}
     =\frac{16}{9}|1-e^{2i\theta}|^8 .
$$

This proves (14), also as convergence of quadratic forms on any fixed finite set of Laurent modes by polarization.

## 5. Equality and winding

We give the weighted annulus argument explicitly. It is related to [Akopyan's two-boundary inequality](https://www.mathnet.ru/eng/timm1764). Let $\Pi_o(t),\Pi_i(t)$ be the harmonic measure densities at $z_0$ on the outer and inner circles with respect to $dm$. They are positive smooth even functions of masses $1-\omega,\omega$. For example, in the strip $0<-\log|z|<L=-\log\sigma$ at depth $x_0=-\log\rho$ the kernels relative to angular Lebesgue measure are

$$
 \frac{\sin(\pi x_0/L)}
 {2L\,[\cosh(\pi(t-\pi)/L)\mp\cos(\pi x_0/L)]}
$$

with the minus sign for the outer boundary. These follow by mapping the strip to a half-plane. Periodize by $2\pi$ and multiply by $2\pi$ for the stated densities. The masses follow by linear interpolation of constants.

Using $t=\psi(\theta)$ on the outer circle, set

$$
 B_o(t)=\frac{Q(\cos\theta)\psi'(\theta)^4 |e^{it}-z_0|^4}{9|T(e^{it})|^2},
 \qquad B_i(t)=2v_0(t)|\sigma e^{it}-z_0|^2 .
$$

By (6)–(8) every nonzero limiting size $a$ requires

$$
 G(z_0)=c a^2,\qquad
 \int B_o |G_o|^2\,dm\le a^2,\qquad B_i|G_i|\le d,
$$

where subscripts on $G$ denote its two traces. Define

$$
 r_o(t)=\sqrt{\frac{\Pi_o(t)}{(1-\omega) B_o(t)}},\qquad
 r_i(t)=1/B_i(t),\qquad
 C_*=\exp\left(\int\Pi_o\log r_o\,dm+\int\Pi_i\log r_i\,dm\right).
$$

These logarithms are integrable. More precisely $r_i$ is smooth and positive and $r_o$ is a smooth positive factor times
$|1-e^{it}|^2|1+e^{it}|^{3/2}$, since $q=\sqrt{(1+\cos\theta)/8}$ and the change of angle is a smooth diffeomorphism fixing $0,\pi$.

Subharmonicity and Jensen's inequality give

$$
 \log(c a^2)\le\int\Pi_o\log|G_o|\,dm+\int\Pi_i\log|G_i|\,dm
 \le \log C_*+(1-\omega)\log a+\omega\log d. \tag{16}
$$

For the first step apply the harmonic majorant principle to $\log(|G|+\varepsilon)$ on smaller concentric rings, take the radial limits using strong $L^2$ traces and the smooth convergence of the kernels, then let $\varepsilon\downarrow0$. The argument works at every interior point. For the second step take the logarithmic mean of $|G_o/(a r_o)|^2$ under the probability $\Pi_o\,dm/(1-\omega)$, whose arithmetic mean is at most one. The inner estimate is pointwise.

It follows that

$$
 a\le A_* d^p,\qquad A_*=(C_*/c)^{1/(1+\omega)}.
$$

In case of equality, $|G_o|=a r_o$ and $|G_i|=d r_i$ almost everywhere. Also $\log|G|$ must be the harmonic extension of these two logarithms of moduli. Indeed their extension majorizes $\log|G|$ everywhere and equality at $z_0$ forces equality throughout by the strong maximum principle. In particular $G$ has no zero in the ring. Put $\langle h\rangle=\int h\,dm$. The circular mean of this harmonic extension is affine in $\log|z|$, with slope

$$
 \chi(d)=\frac{(1-p)\log d-\log A_*+\langle\log r_i\rangle-
                              \langle\log r_o\rangle}{\log\sigma}. \tag{17}
$$

The slope for the log modulus of a zero-free single-valued analytic function is its integer winding number, by the Cauchy–Riemann equations on any intermediate circle. Hence equality requires $\chi(d)\in\mathbb Z$.

Choose the unique $d_0>0$ with $\chi(d_0)=0$ and put $a_0=A_* d_0^p$. At this choice the harmonic extension admits a single-valued harmonic conjugate, since its period is $2\pi\chi(d_0)=0$. Exponentiating with phase fixed to be zero at $z_0$ gives an analytic $G_*$ real under conjugation, with $G_*(z_0)=c a_0^2$ by (16) evaluated at the prescribed moduli. It is continuous on the closed ring. To check this, subtract from the harmonic extension

$$
 2\log|1-z|+\tfrac32\log|1+z|.
$$

These functions are the harmonic extensions of their traces, for instance by approximating with $1\pm r z$, $r\uparrow1$, and $L^1$ convergence of the logs. The remainder has smooth boundary data and zero period. Its conjugate is smooth up to the boundary (also immediate from Fourier series). The removed analytic factors use branches from the open disk and extend continuously with zeros at the two outer endpoints. Thus

$$
 F_*=(z-z_0)^2G_*,\qquad \mathcal B(F_*)=a_0,\qquad
 2v_0 |(F_*)_i|=d_0.
$$

For $d_1=d_0\sqrt{\rho\sigma}$, equation (17) gives $\chi(d_1)=1/2$, since $(1-p)(1+\omega)=1$. Equality is impossible there. The compactness in §3 will make this a strict asymptotic gap.

## 6. Realizing the extremal with exact second moments

### Approximation

Write $D_0(z)=T(z)E(W(z))$. We need real Laurent polynomials $P$ with a double zero at $z_0$, for which $F_P=D_0 P$ satisfies, along the approximating sequence,

$$
 \mathcal B(F_P)\to a_0,\quad
 g_P:=F_P''(z_0)/2\to c a_0^2,\quad
 2\sup v_0 |(F_P)_i|\le d_0+o(1). \tag{18}
$$

To construct them, multiply $G_*$ by the product of
$[(1-\xi)/(1-r\xi)]^6$ for $\xi=z,-z,\sigma/z,-\sigma/z$, with $0<r<1$ tending to one. Each unfactored ratio has modulus at most $2/(1+r)$ on $|\xi|\le1$. The product tends to one on the open ring and almost everywhere on the boundary. The desired norm convergence for the damped $F_*$ follows by dominated convergence in (8), the inner upper bound by the uniform ratio estimate, and the derivative convergence by interior analyticity.

For fixed $r$ the damped $G_*$ divided by $D_0$ is continuous on the closed ring and analytic inside. Indeed $D_0$ has no interior zeros, zeros of order six at the two outer endpoints and zeros of orders one and three at $\sigma,-\sigma$, respectively. The rational factors cancel all of them. Approximate the quotient uniformly by real-coefficient Laurent polynomials (angular Fejér means converge uniformly by uniform continuity, and conjugation symmetry gives real coefficients). Multiply these polynomials by $(z-z_0)^2$ to obtain $P$. Uniform errors after multiplying back by $D_0(z)(z-z_0)^2$ cost a bounded multiple in (8) because of the outer zeros. This proves (18).

### Three equations

Fix one such $P$ with $g_P>0$ and $b_P=\mathcal B(F_P)>0$. In (11) replace $P$ by

$$
 P_y(z)=\lambda P(z)+u+v(z-z_0),\qquad y=(u,v,\lambda)\in\mathbb R^3.
$$

Call its inverse $f_{N,y}$. For a function near $z_0$ use the jet vector $\mathcal J h=(h(z_0),h'(z_0),h''(z_0)/2)$. Solve

$$
 \Phi_N(y)=\mathcal J\left[
 \epsilon_N T(z)z^{-N}
 \frac{C_{f_{N,y}}(z)+C_{f_{N,y}^2}(z)/2}{U_N}
 \right]=0. \tag{19}
$$

Multiplication by the nonzero factor preserves vanishing of all three jets. By the linear moment map of §2 this is exactly $m(2f_{N,y}+f_{N,y}^2)=0$.

On bounded sets the maps in (19) converge in $C^1$ to

$$
 \Phi(y)=\mathcal J F_{P_y}-(0,0,c\,\mathcal B(F_{P_y})^2).
$$

For the linear term use (12). For the quadratic term the value of $C_{f^2}/2$ is $+\kappa A(f)^2$ at $z_0$ and its first two derivatives are $O(A(f)^2)$. The sign after multiplication is negative because $\epsilon_N z_0^{-N}=-\rho^{-N}$. As in (5) only the twice differentiated power contributes in the limit. Apply (14) and use that all maps are polynomials of degree at most two in $y$ with converging coefficients.

The first two limiting equations are triangular in $u,v$ with diagonal $D_0(z_0)\ne0$, so $u=v=0$. The remaining equation is

$$
 \lambda g_P-c\lambda^2 b_P^2=0.
$$

At the nonzero root $\lambda_P=g_P/(c b_P^2)$ the derivative of the left side is $-g_P$. The full Jacobian is therefore invertible there. It follows that (19) has real roots $y_N\to(0,0,\lambda_P)$ for all large $N$. Explicitly, on a sufficiently small closed ball about that root subtract $\Phi_N$ multiplied by the inverse limiting Jacobian from the identity. The derivative norm is below $1/2$ and the center moves by $o(1)$, giving a contraction into the ball.

These inverses are admissible in the original even Lipschitz class for all sufficiently large $N$, by §4. Their second channel vanishes identically. Equations (13) and (14) give

$$
 A(f_{N,y_N})/S_N\to\lambda_P b_P,\qquad
 \limsup_N\|D_1\|_\infty/e_N\le 2\lambda_P\sup v_0 |(F_P)_i|.
$$

### Keeping the multiplier exactly fixed

While (18) gives $\lambda_P\to1$, convergence alone could leave the data just above $d_0 e_N$. To obtain strict room, use

$$
 H_1(z)=\sigma^2/z-z,\qquad F_\tau=F_*\exp(\tau H_1),\qquad \tau>0.
$$

Here $H_1$ is purely imaginary on the inner circle and $h_0=H_1(z_0)=\rho-\sigma^2/\rho>0$. Thus $F_\tau$ still has inner bound $d_0$. Write $b_\tau=\mathcal B(F_\tau)$ and $g_\tau=F_\tau''(z_0)/2=c a_0^2\exp(\tau h_0)$. By outer equality in §5,

$$
 b_\tau^2=a_0^2\int\exp(2\tau\operatorname{Re} H_1(e^{it}))
             \frac{\Pi_o(t)}{1-\omega}\,dm(t).
$$

Harmonic measure gives $\int\Pi_o\operatorname{Re}H_1\,dm=h_0$ from the outer boundary alone. Jensen therefore yields

$$
 \lambda_\tau=\frac{g_\tau}{c b_\tau^2}
 \le \exp\left(\tau h_0\left[1-\frac{2}{1-\omega}\right]\right)<1 .
$$

Apply the approximation in (18) to $F_\tau$ instead of $F_*$, which only adds a fixed analytic multiplier near the closed ring. For each fixed $\tau>0$, the products $2\lambda_P\sup v_0 |(F_P)_i|$ are strictly below $d_0$ for all sufficiently good approximants. For each such fixed polynomial, the roots in (19) therefore give feasible profiles at exactly $d_0 e_N$ for all sufficiently large $N$. First taking the lower limit in $N$, then improving the approximation, gives
$\liminf_N M(d_0 e_N)/S_N\ge\lambda_\tau b_\tau$. Letting $\tau\downarrow0$ gives $a_0$ as a lower bound. This order of limits needs no estimate uniform in the degree of the approximating polynomials.

## 7. Separation for the optimum

Let $\Lambda=-\log(\rho\sigma)>0$. For any $d_N\to d>0$,

$$
 S_N(d_N e_N)^{-p}\big(\log(1/(d_N e_N))\big)^\beta
 \longrightarrow \Lambda^\beta d^{-p}
$$

because $(\rho\sigma)^p=\rho$ and $\beta=9/2-7p$. Choose maximizers at each error (compactness by the common support and Lipschitz bound, with continuous data and objective). Every subsequential limit of their size ratios $a_N$ is at most $A_* d^p$ by §§3–5. Hence the normalized limsup is at most

$$
 K=\Lambda^\beta A_*.
$$

This also bounds the unrestricted limsup, since any small error can be written as $d_N e_N$ with $e_N\le\delta<e_{N-1}$, and those multipliers stay in a compact subinterval of $(0,\infty)$. One may extract convergent multipliers along any sequence. Section 6 attains $K$ in the limit at the fixed multiplier $d_0$. At the fixed multiplier $d_1$, a limsup of $K$ would give, by the same compactness, an actual limiting $G$ attaining equality in (16). Its winding would be $1/2$, a contradiction.

For completeness the separated values remain positive. Monotonicity gives $M(\delta)\ge M(d_0 e_{N+1})$ for $d_0e_{N+1}\le\delta\le d_0e_N$. The ratio of the logarithms at the endpoints tends to one and $(e_{N+1}/e_N)^p\to\rho$. Hence $\liminf_{\delta\downarrow0}R(\delta)\ge \rho K>0$. This completes the proof.
