# Sharp large-exponent asymptotics and concentration at a point

Use the full complex plane, gauge and notation of [Theorems 1 and 2](proof.md).
Write the optimal energy at a prescribed point value as

$$
K_p=\inf\{E(u):u\in X_p,\ u(0)=1\}.
$$

The constants below are specified by an ordinary differential equation
and convergent integrals. No numerical fit or spectral computation is used.

## 1. Main results

Let $F$ be the unique positive decreasing solution on $[0,\infty)$ of

$$
F'=-\sqrt{1-r^2F^2/4},\qquad 0<rF(r)/2<1\quad(r>0).
\tag{9}
$$

Put $M=F(0)$, $a=-F'$, $w=rF/2$ and define

$$
\beta(r)=\exp\left(-\int_0^r\frac{s^2 F(s)}{4a(s)}\,ds\right),\qquad
m(x)=\frac{\beta(r)}{2\pi M r a(r)},\quad r=|x|,\qquad H=\int m\log m.
\tag{10}
$$

Here $m$ is a probability density relative to planar Lebesgue measure.
In particular $H$ uses the sign displayed in (10).

**Theorem 3.** As real $p\to\infty$,

$$
K_p\sim e^{-H} M^{-p},\qquad
\boxed{\displaystyle \lambda_p\sim\frac{p^2}{2\pi M^2}\,e^{-H}M^{-p}.}
\tag{11}
$$

The same family of trials realizes both equivalents up to relative
error tending to zero. Every $p>2$ also satisfies
$\lambda_p\ge M^{-p}$, with $\sqrt e<M<\sqrt{2\pi}$. This gives an explicit
improvement on $(2/p)^{p/2}$ for $p\ge4\pi$ and an exponentially sharper
asymptotic upper bound than the Gaussian trial. For any choice of
bounded entire weak threshold solutions with $U_p(0)=1$, $|U_p|\le1$ as in Theorem 1,

$$
U_p(x)\longrightarrow F(|x|)/M\quad\text{locally uniformly}.
\tag{12}
$$

**Theorem 4.** Use point strength $\alpha_p=\theta K_p$. Uniformly
for $0<\theta\le1$ and every choice of mass-one minimizer $u_p$ of
$L_p(\alpha_p)$,

$$
\frac{L_p(\alpha_p)}{\lambda_p}=1-\theta+o(1),\qquad
\frac{E(u_p)}{\lambda_p}=1+o(1).
\tag{13}
$$

If $\liminf_{p\to\infty}\theta>0$, we also have
$|u_p(0)|^p/p^2\to1/(2\pi M^2)$ and concentration at two different
spatial scales. Both convergences below hold in $L^1(\mathbb R^2)$,

$$
p^{-2}|u_p(y/p)|^p\longrightarrow
        \frac{\exp(-|y|/M)}{2\pi M^2},
\qquad
\frac{|Du_p(x)|^p}{E(u_p)}\ \longrightarrow\ m(x).
\tag{14}
$$

In particular the full, unperturbed minimization problem has an
asymptotically optimal family with tight mass after dilation, and with
the stated energy distribution. Theorem 4 selects that family by
a point attraction. Translated copies with widely separated supports
preclude a claim of tightness for all near-minimizers. The uniform error
in (13) is additive. Dividing that error by arbitrarily small $\theta$
is unjustified, so (13) gives no interchange with the derivative at
zero strength in Theorem 1.

## 2. The radial profile and an exact complex evaluation formula

For $T>0$ solve (9) backwards from $F_T(T)=0$. On the interval where
$0<rF_T/2<1$ the derivative is between $-1$ and $0$. The upper barrier
cannot be met going backwards. At a contact at positive radius the
right derivative of $rF_T/2$ would be $1/r>0$, placing it above one
immediately to the right. Thus the solution extends to zero. Uniqueness
away from contact orders these solutions increasingly in $T$.
They are bounded by $2/r$ for $r>0$ and bounded at zero by the
Lipschitz estimate from $r=1$ for $T>1$. The locally uniform limit
satisfies the integral form of (9), stays positive and again cannot
touch the upper barrier. Two such solutions starting at different
heights separate by at least that initial difference, since the
right side of (9) is increasing in $F$. Both must tend to zero.
This proves existence and uniqueness.

In fact $w'>0$. The identity $w'=w/r-ra/2$ shows that at a stationary
point $w''=-w/r^2-a/2<0$, since $a'=0$ there. If $w'$ ever became
negative, $w$ would stay decreasing and $a$ would be bounded below
by a positive constant, contradicting positivity of $F$ at infinity.
Thus $w\uparrow1$, $a\downarrow0$ and $a<2/r^2$. For large $r$,
$r a(r)\ge F(r)-F(2r)\ge c/r$. Consequently $a$ is comparable to
$r^{-2}$ at infinity, $\beta\le C e^{-c r^4}$ and
$|\log\beta|\le C(1+r^4)$. At zero
$a=1+O(r^2)$, $F=M-r+O(r^3)$ and $\beta=1+O(r^3)$.
These estimates give integrability of $m$ and $m|\log m|$, and
$m\in L^q$ for $1\le q<2$, even with an exponential weight at infinity.
Set $\xi(x)=DF(|x|)=-a e_r+iw e_\vartheta$, with $e_r,e_\vartheta$
the radial and counterclockwise unit vectors. Then $|\xi|=1$. If
$\langle u\rangle_s$ is the circular average on radius $s$, direct
integration gives, for every $s\ge0$,

$$
\beta(s)\langle u\rangle_s
=M\int_{|x|>s}m(x)\,\overline{\xi(x)}\cdot Du(x)\,dx .
\tag{15}
$$

At $s=0$ use $u(0)$. Indeed the tangential derivative has mean zero,
and the radial integrand after angular integration is

$$
-\beta(r)\langle u\rangle_r'
 +\frac{\beta(r)r^2 F(r)}{4a(r)}\langle u\rangle_r
=-(\beta(r)\langle u\rangle_r)' .
$$

This proves (15) first for smooth tests. It extends by density to $X_p$
since $p/(p-1)<2$. It also holds for bounded locally Sobolev $u$ with
bounded $Du$ by integration on annuli and passage to the endpoints.
Apply it to $F$ at zero to get $\int m=1$. Recenter by $S_z$ from
[§2 of the fixed-exponent proof](proof.md). Taking absolute values
bounds $|u(z)|$ by $M\int m(x-z)|Du(x)|\,dx$. Jensen and integration
give $N(u)\le M^p E(u)$ for every $p>2$.

For an elementary upper bound, integrate the derivative of
$e^{-r^2/4}F(r)$ and use $a^2+w^2=1$. This gives

$$
M=\int_0^\infty e^{-r^2/4}(a+w)\,dr<\sqrt{2\pi},
$$

since $a+w<\sqrt2$ near zero.
In the other direction use (15) with $u=e^{-r^2/4}$.
Here $|Du|=r e^{-r^2/4}/\sqrt2$ attains its maximum $1/\sqrt e$
only on a circle, so $1<M/\sqrt e$. Thus $1/M^2>1/(2\pi)\ge 2/p$
for $p\ge4\pi$. The Gaussian quotient has $p$-th root tending to
$1/\sqrt e$, by the $L^p$ norms of this fixed Gaussian and its
magnetic gradient.

With $q=p/(p-1)$, Hölder at zero gives

$$
K_p\ge M^{-p}\left(\int m^q\right)^{-(p-1)}
      =M^{-p}\exp(-H+o(1)).
\tag{16}
$$

The expansion follows by differentiating at $q=1$ using the preceding
bounds. A single evaluation cannot alone give the factor $p^2$ in (11).

## 3. Joint upper bounds

Choose a smooth real radial-coordinate function $\psi(r)$, bounded
near zero, equal to $-r+a(r)F(r)$ for all sufficiently large $r$.
Define

$$
b(r)=\frac1{\beta(r)F(r)}\int_r^\infty\frac{\beta(s)}{a(s)}\psi(s)\,ds .
$$

Since $(\beta F)'=-\beta/a$, this gives
$b-aF b'=\psi$, $b(0)=\int m\psi$, and $b=-r$ on the terminal interval
by differentiation of $-r\beta F$. In particular $b'$ is bounded for
each fixed choice of $\psi$. Take $f_p=F\exp(b/p)$. These radial
functions belong to $X_p$ by the tail factor and local Lipschitz
regularity. Their possible cusp at zero is allowed. Pointwise a.e.,

$$
|Df_p|^p=e^b\left(1-\frac{2aF b'}p+
                       \frac{F^2(b')^2}{p^2}\right)^{p/2}
\longrightarrow e^\psi.
$$

The integrand is bounded by $C_\psi e^b$, which is integrable. Also

$$
p^2 M^{-p}N(f_p)\longrightarrow 2\pi M^2 e^{b(0)}.
\tag{17}
$$

To see this, substitute $r=s/p$ near zero and use
$F(r)/M=1-r/M+O(r^3)$ there. A bound by $e^{-cs}$ follows on a small
fixed interval in $r$. Beyond that interval $F/M$ is bounded strictly
below one and $e^b$ is integrable.

Thus the upper constants for $M^p K_p$ and $2\pi M^2 M^p\lambda_p/p^2$
are both at most $\exp(-\int m\psi)\int e^\psi$. Take smooth cutoffs
$0\le\chi_j\le1$ supported in $(0,\infty)$, compactly supported and
tending to one there. Use
$\psi_j=\chi_j\log m+(1-\chi_j)(-r+aF)$, writing $m$ in radial
coordinates. Dominated convergence applies to $m\psi_j$ and to
$e^{\psi_j}\le m+e^{-r+aF}$. The constants tend to $e^{-H}$. Taking
$j$ to infinity sufficiently slowly with $p$ gives a common trial
family. This proves the first equivalent and the upper half of the
second in (11).

## 4. A local mass estimate uniform over complex functions

Fix a closed square $S$ of side $\ell>0$ and $\varepsilon>0$.
Use $W(x)=\exp(-\varepsilon\,\operatorname{dist}(x,S))$,
$H_\varepsilon=H+\varepsilon\int |x|m(x)\,dx$. We prove

$$
\limsup_{p\to\infty}
\sup_{\int W|Du|^p\le1}
\frac{p^2}{M^p}\int_S |u|^p
\le 2\pi M^2 e^{H_\varepsilon}.
\tag{18}
$$

It suffices throughout (18) to take complex smooth compactly supported
tests. The constants in preliminary bounds may depend on $\ell$ and
$\varepsilon$. The estimate is independent of the position of the
square by magnetic translation.

### 4.1. A two-point estimate

Write the recentered evaluation as
$u(z)/M=\int k_z(x)\cdot Du(x)\,dx$, where

$$
k_z(x)=m(x-z)e^{iA(z)\cdot(x-z)}\overline{\xi(x-z)} .
$$

For $z,t\in S$, put $d=|z-t|$. For arbitrary complex phases
$|\gamma|=|\delta|=1$ we claim

$$
\left\|(\gamma k_z+\delta k_t)/2\right\|_1\le 1-c_\ell d .
\tag{19}
$$

For small $d>0$, take a disk of radius $\eta d$ centered at the
midpoint plus a perpendicular displacement of length $d/2$.
At its center the two radius directions are perpendicular. Choose
$\eta>0$ small. Throughout this disk both distances are comparable
to $d$ and the absolute Hermitian inner product of the two unit
directions $\xi$ is at most $1/2$ for sufficiently small $d$, since
$\xi=-e_r+O(r)$. Both densities are comparable to $1/d$. Squaring
the norm with this inner product bound gives a loss of at least
$c/d$ relative to the average of norms. Integration gives the
claimed linear loss.

For separations in a compact subset of $(0,\sqrt2\,\ell]$ there is
a uniform positive loss as well. One may first replace the real part
of the cross inner product by its absolute value when squaring the
norm, thereby removing all phases. The resulting integrated upper
bound depends continuously on the displacement, by translation
continuity in $L^1$ (equivalently, take the pointwise maximum over
relative phases, a Lipschitz function of the two vectors). It is
strictly below one at each nonzero displacement. In fact, approaching
$z$ along the line of centers, the limiting absolute inner product
is $a(d)<1$ because $w(d)>0$. An open set therefore gives strict
loss. Compactness proves (19), decreasing $c_\ell$ if necessary.

For $k=(\gamma k_z+\delta k_t)/2$ and $q=p/(p-1)$,

$$
\left(\int |k|^q W^{-1/(p-1)}\right)^{1/q}
\le \|k\|_1+C/p .
\tag{20}
$$

Here and below these estimates concern sufficiently large $p$.
Indeed $|k|\le(m(x-z)+m(x-t))/2$. With $s=1/(p-1)$,
the positive increment of $|k|(|k|/W)^s$ over $|k|$ is bounded by
$Cs |k|^{3/2} W^{-1/2}$ for $s\le1/4$, by the elementary exponential
increment estimate on $|k|/W\ge1$. Its integral is $O(s)$ by (10)
and $\operatorname{dist}(x,S)\le \min(|x-z|,|x-t|)$. Taking the $1/q$
power costs at most another $O(s)$ uniformly on a bounded interval,
including zero. Weighted Hölder with the phases chosen to align
the two values gives

$$
\frac{|u(z)|+|u(t)|}{2M}\le1+C/p-c_\ell |z-t|.
\tag{21}
$$

In particular, if $z_p$ maximizes $|u|$ on $S$, then for $x\in S$

$$
(|u(x)|/M)^p\le C' e^{-c_\ell p |x-z_p|}.
\tag{22}
$$

This estimate only compares points in a fixed square. No global
one-peak assumption enters.

### 4.2. The rescaled peak and the sharp coefficient

Consider an arbitrary sequence of tests as in (18). Take a subsequence
realizing the upper limit of its scaled mass. If this is positive,
(22) and the bound by the maximum imply, after further extraction,
$p(|u(z_p)|-M)$ is bounded above and below. Indeed a subsequence
tending to $-\infty$ gives zero scaled mass by dominated convergence
in $y=p(x-z_p)$. Recenter at $z_p$ and multiply by a constant
phase, writing the result as $v_p$ with $v_p(0)=|u(z_p)|$.
Then $\int e^{-\varepsilon |x|}|Dv_p|^p\le1$.

On every fixed ball the functions
$g_p(y)=p(v_p(y/p)-M)$ have a locally uniformly convergent subsequence.
The limit $g$ is complex valued and $h=\operatorname{Re}g$ is
1-Lipschitz. Here are the estimates. On $B_R$ in the $y$ variable,

$$
\|Dv_p(\cdot/p)\|_{L^p(B_R)}\le (p^2 e^{\varepsilon R/p})^{1/p}.
$$

The evaluations (15) and weighted Hölder give a uniform bound on
$|v_p(y/p)|$ there, using the exponential moments of $m^q$.
Thus $\nabla_y g_p=Dv_p(y/p)-iA(y/p)v_p(y/p)$ has limiting upper
$L^k(B_R)$ norm at most $|B_R|^{1/k}$ for any fixed $k>2$.
Use the bounded value at zero, compact Morrey embedding, a diagonal
subsequence and then $k\to\infty$ to get the assertion.
In particular $p(|v_p(y/p)|-M)\to h(y)$ locally uniformly.

Apply (15) outside radius $R/p$ and weighted Hölder. For fixed $R$,

$$
\begin{aligned}
\beta(R/p)\operatorname{Re}\langle v_p\rangle_{R/p}
&\le M\left(\int_{|x|>R/p}m^q e^{\varepsilon |x|/(p-1)}\,dx\right)^{1/q}\\
&= M+\frac{M H_\varepsilon-R}{p}+o(p^{-1}).
\end{aligned}
\tag{23}
$$

The corresponding full-plane integral inside parentheses is
$1+H_\varepsilon/(p-1)+o(p^{-1})$ by differentiation. The deleted
disk contributes $R/(Mp)+o(p^{-1})$, since near zero
$m=(1+O(r^2))/(2\pi M r)$ and $p^{1/(p-1)}\to1$.
Since $\beta(R/p)=1+O_R(p^{-3})$, it follows that

$$
\langle h\rangle_R+R\le M H_\varepsilon=:B\quad(R>0).
\tag{24}
$$

For clarity, the geometric consequence of (24) needs no radial
symmetry of $h$. For any $y$, $h(Rn)\ge h(y)-|Rn-y|$ on the unit
circle of directions $n$. Letting $R\to\infty$ after averaging gives
$h(y)\le B$. For any finite set of points $y_j$ in $\{h\ge t\}$
take the maximum of the same bounds. Uniform expansion for this
finite set gives

$$
t+\frac1{2\pi}\int_0^{2\pi}\max_j n(\varphi)\cdot y_j\,d\varphi
\le B .
$$

Here $n(\varphi)=(\cos\varphi,\sin\varphi)$. The integral is the
perimeter of the convex hull, with a segment
counted twice. Indeed, for a convex polygon twice its width in a
direction equals the sum of the absolute projections of its edges
in that direction. Integrate over a half-circle. Thus these hulls
have perimeter at most $2\pi(B-t)$ for $t\le B$, and area at most
$\pi(B-t)^2$ by the planar isoperimetric inequality. The latter
also follows for a centered arclength parametrization from the area
formula, Cauchy–Schwarz and the periodic Wirtinger inequality.
Two-point hulls first bound the diameter. Approximating the closed
convex hull by finite hulls then gives
$|\{h\ge t\}|\le\pi(B-t)^2$ for $t\le B$. Consequently

$$
\int e^{h/M}\le\frac{\pi}{M}\int_{-\infty}^B
                e^{t/M}(B-t)^2\,dt=2\pi M^2 e^{H_\varepsilon}.
$$

The integrand of the scaled mass converges on compact sets to
$e^{h/M}$ before restriction to the recentered square. After restriction
it is bounded by (22), and its pointwise upper limit is at most
$e^{h/M}$. This proves (18), including the case of a peak at a corner.

### 4.3. Summing over the plane

Tile by squares of side $\ell$ and average the grid shift uniformly
over one cell. For every $x$ the mean of the sum of their weights is

$$
\frac1{\ell^2}\int_{\mathbb R^2}
 e^{-\varepsilon\,\operatorname{dist}(y,[0,\ell]^2)}\,dy
=1+\frac4{\varepsilon\ell}+\frac{2\pi}{\varepsilon^2\ell^2}.
$$

Apply (18) by homogeneity on every square, with its uniform error
for fixed $\ell,\varepsilon$. Sum and average using Tonelli, then
use density. This bounds
$\limsup_{p\to\infty}p^2/(M^p\lambda_p)$ by $2\pi M^2e^{H_\varepsilon}$
times the displayed factor. First let $\ell\to\infty$, then
$\varepsilon\downarrow0$. Together with §3 this proves (11).

## 5. Consequences for actual whole-plane solutions

First prove (12). For a bounded solution $U_p$ as stated, take a cutoff
$\eta$ as in (5) of the [fixed-exponent proof](proof.md), with radius
$s=p^2$. The test there, retaining the dependence on $p$, gives

$$
\|\eta DU_p\|_p
\le \lambda_p^{1/p}\|\eta U_p\|_p+p\|U_p\nabla\eta\|_p
\le (\lambda_p^{1/p}+2p/s)(4\pi s^2)^{1/p}.
$$

For the first inequality use $X^p\le Y^p+ZX^{p-1}\Rightarrow X\le Y+Z$.
By (11) the upper limit is at most $1/M$. On fixed disks the same compactness
argument as in §4.2, now without dilation, yields locally uniform
subsequential limits $U$ with $|DU|\le1/M$ a.e. and $U(0)=1$.
In (15) at zero equality forces $DU=\xi/M$ almost everywhere,
since $m>0$ a.e. and equality in the real part of the Hermitian
pairing fixes the whole complex vector. Thus $D(U-F/M)=0$.
The distributional commutator $[D_1,D_2]=i$ implies $U=F/M$.
Every subsequence has the same limit. This finishes Theorem 3.

For Theorem 4, first note that the infimum defining $K_p$ is attained.
Indeed (15) controls the $L^p$ norm by the gradient norm, and point
evaluation is weakly continuous. Strict convexity of the energy and
injectivity of $D$ give uniqueness under the constraint $u(0)=1$.
Rotations preserve this constraint and the energy, so this particular
minimizer is radial. Taking its modulus cannot increase the energy,
since for a radial complex function the two squared contributions are
$|u'|^2$ and $r^2|u|^2/4$. This convex point problem supplies a trial
for the full quotient without imposing symmetry on that quotient.

We first show that *any* sequence $v_p$ with $E(v_p)=1$, $v_p(0)>0$
and $K_p|v_p(0)|^p\to1$ satisfies

$$
N(v_p)\lambda_p\to1
\quad\text{and (14) holds for }u_p=v_p/N(v_p)^{1/p}.
\tag{25}
$$

By (11),
$(v_p(0)/M)^p\to e^H$, so $p(v_p(0)-M)\to MH$. The local
compactness calculation in §4.2 applies with weight one. For every
subsequential limit its real part satisfies
$h(y)\ge MH-|y|$ by the Lipschitz bound. Equation (24) holds with
$B=MH$, so equality holds on every circle by continuity. This
identifies the full limit of the moduli. By (11),

$$
\frac{\lambda_p}{p^2}|v_p(y/p)|^p
=\frac{\lambda_p M^p}{p^2}\left|\frac{v_p(y/p)}M\right|^p
\longrightarrow \frac{\exp(-|y|/M)}{2\pi M^2}.
$$

The left integral is $\lambda_p N(v_p)\le1$. The right integral is
one, so Fatou gives convergence of the integrals. Integrating the
pointwise minimum and using dominated convergence gives $L^1$
convergence, which persists upon dividing by $\lambda_p N(v_p)$.

Finally let $\rho_p=m^q/\int m^q$, $\sigma_p=|Dv_p|^p$.
Both have mass one. From (15), (16) and the point asymptotic,

$$
1\ge\int \rho_p^{1-1/p}\sigma_p^{1/p}
=\frac{\int m |Dv_p|}{\|m\|_q}
\ge\frac{v_p(0)}{M\|m\|_q}=1-o(1/p).
$$

Indeed the $p$-th power of the last ratio tends to one. Convexity
of $s\mapsto\int\rho_p^{1-s}\sigma_p^s$ between $0$ and $1/2$
bounds its value at $1/p$ above by
$1-(2/p)(1-\int\sqrt{\rho_p\sigma_p})$. At zero use value one,
also on the zero set of $\sigma_p$. Hence
$\|\sqrt{\rho_p}-\sqrt{\sigma_p}\|_2\to0$, giving
$\|\rho_p-\sigma_p\|_1\to0$ by Cauchy–Schwarz. Since $\rho_p\to m$
in $L^1$, this proves the second convergence in (14).

To finish, denote a mass-one minimizer at strength $\theta K_p$ by
$u_\theta$ for the moment, and put $E_\theta=E(u_\theta)$,
$T_\theta=K_p|u_\theta(0)|^p$. We have $T_\theta\le E_\theta$.
At $\theta=1$ the normalized minimizer of the convex point problem
gives zero objective, so $T_1=E_1$ for every minimizer. Apply (25)
after normalizing the energy and phase to obtain $E_1/\lambda_p\to1$.
Comparing the two minimizers in each other's objectives gives

$$
\theta(T_1-T_\theta)\le E_1-E_\theta\le T_1-T_\theta .
$$

For $0<\theta<1$ this forces $T_1\ge T_\theta$ and
$\lambda_p\le E_\theta\le E_1$. Also
$(1-\theta)\lambda_p\le L_p(\theta K_p)\le(1-\theta)E_1$.
This proves the uniform assertions, including the endpoint.
If $\theta$ stays bounded below by a positive constant, subtraction
now yields $T_\theta/\lambda_p\to1$. The peak asymptotic follows from
(11), and (25) gives both claimed densities. This proves Theorem 4.

## 6. Limit of the argument

The large-exponent law constrains the threshold response, but the
order of limits matters. For example, the convex functions
$f_j(t)=\max(0,t-1/j)$ converge uniformly to $t$ on $[0,1]$ and all
have zero right derivative at zero. Even strict positivity away from
zero would not resolve this, as shown by $t^2/(t+1/j)$. Thus the
fixed-fraction asymptotic for $d_p(\theta K_p)/\lambda_p$ alone cannot
supply the missing slope in Theorem 1. Likewise, (12) is local and
does not rule out further peaks at distances diverging with $p$.
