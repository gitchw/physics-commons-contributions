# Sublinear boundary nodal length on a smooth Steklov three-ball

## 1. Statement and strategy

**Theorem.** Let $\omega:[2,\infty)\to(0,\infty)$ tend to infinity, however slowly. There is a single smooth Riemannian metric $g$ on the closed unit three-ball with the standard round induced metric on its boundary, and a sequence of real Steklov modes $u_i$ with $\sigma_i\to\infty$, such that zero is a regular value of each boundary trace and

$$
\mathcal H^1_g\{x\in\partial M:u_i(x)=0\}
=o\!\left(\sqrt{\sigma_i\log\sigma_i}\,\omega(\sigma_i)\right).
$$

The sequence can be chosen with lengths at least $\sqrt{\sigma_i\log\sigma_i}$ and equal to $\sigma_i^{1/2+o(1)}$. In particular the answer to PC-91391 is negative. The known general lower bound of Huang, Sire, Wang and Zhang [4, Theorem 2] is sharp in the **power** of $\sigma$ in this dimension. The argument leaves room for logarithmic improvements.

The trace of an ordinary sectoral harmonic is tiny at high latitudes, yet its zero meridians run all the way to the poles. We use a thin internal layer to add a very small correction with a definite sign on both sides of the equator. The sign comes from differentiating the ball Poisson kernel. The correction closes the meridians inside a shrinking band. The estimates below cover the entire zero set, including the turning points.

We use the idea of isolating a mode by reflection and retaining a sequence of stable examples in a smooth limit, as in Xie and Zhang [2, §4] for **interior** nodal length on surfaces. Here separation of the three-dimensional spectrum, generation of the boundary correction and control of its zeros require different arguments. Sections 2–6 treat one step, with the old metric fixed while the integer $m$ tends to infinity. Constants in those steps may depend on the old metric. Section 7 chooses the successive integers.

## 2. A base metric with a separated sectoral mode

Use Cartesian coordinates in the unit ball $M$. Write $r=|x|$, $\theta=x/r$, $z=\theta_3$ and $\phi$ for longitude. A smooth symmetric positive definite conductivity matrix $A$, equal to $I$ on the boundary, determines a metric

$$
g=(\det A)A^{-1}.
$$

Indeed $\sqrt{\det g}\,g^{-1}=A$ in three dimensions and $g=I$ at $r=1$. Thus the $A$-harmonic extension $H_A f$ solves $\operatorname{div}(A\nabla H_A f)=0$ with trace $f$, and the outward Dirichlet-to-Neumann operator $T_A f=\partial_r H_A f|_{r=1}$ is precisely the Steklov operator for $g$. Its form is

$$
\langle T_A f,v\rangle=\int_M A\nabla H_A f\cdot\nabla H_A v\,dx .
\tag{1}
$$

We use real pairings, with complexification for spectral contours. All our tensors respect reflection in $x_2=0$ (equivariance by conjugation on matrices). Work on the even boundary subspace for spectral arguments. Each eigenvector in it is an eigenvector of the full operator.

Put $X=(-x_2,x_1,0)$ and

$$
A_b=I+(1-r^2)X\otimes X,\qquad B=T_{A_b}.
$$

Use $L^2(S^2,dS)$-orthonormal real spherical harmonics, with degree $\ell$ and absolute azimuthal order $k\le\ell$. Since $X\cdot\nabla=\partial_\phi$ and $\operatorname{div}X=0$, the extra differential term is $(1-r^2)\partial_\phi^2$. The extension of such a harmonic $Y$ is $R(r)Y$ with $R(1)=1$ and the regular solution at zero. Its eigenvalue is

$$
b_{\ell k}=R'(1)=\min_{v(1)=1}\int_0^1
\left[r^2(v')^2+\ell(\ell+1)v^2+k^2r^2(1-r^2)v^2\right]\,dr ,
\tag{2}
$$

using finite radial energy. In particular $b_{\ell0}=\ell$. Testing with $r^\ell$ and dropping the last term for the reverse estimate gives

$$
\ell\le b_{\ell k}\le \ell+\frac{2k^2}{(2\ell+3)(2\ell+5)}<\ell+\tfrac12 .
\tag{3}
$$

For $\ell\ge1$, the equation $(r^2R')'=[\ell(\ell+1)+k^2r^2(1-r^2)]R$ gives $0\le R\le r^\ell$ by comparison with zero and the supersolution $r^\ell$. Hence $0\le r^2R'\le b_{\ell k}$. In particular $R\ge 1/2$ on $1-c_0/\ell\le r\le1$ for a fixed small $c_0>0$, for instance $1/32$. Therefore

$$
\int_0^1 r^2(1-r^2)R^2\,dr\ge c_1\ell^{-2}.
$$

Using the minimizer at $k=\ell$ as a competitor at each smaller $k$ shows $b_{\ell\ell}-b_{\ell k}\ge c_1(\ell^2-k^2)/\ell^2$. In the even space the vector

$$
h_m(\theta)=a_m(z)\cos(m\phi),\qquad a_m(z)=(1-z^2)^{m/2}
$$

thus spans the eigenspace at $b_{mm}$ with gap at least $c/m$ for a fixed $c>0$. Indeed reflection removes the sine partner and (3) separates different degrees. No simplicity in the full space will be needed.

## 3. Previous layers and the spectral window

At a finite step let $A$ be any fixed smooth positive reflection-invariant matrix coinciding with $A_b$ outside a compact subset of the open ball. Set $T=T_A=B+K$. We record the estimates that allow the previous layers to be kept.

For any normalized harmonic $Y$ of degree $\ell$, the extension $H_{A_b}Y$ on a fixed smaller ball decays faster than any power of $\ell$ in every fixed $C^j$ norm. Indeed $R\le r^\ell$, and interior elliptic estimates on a slightly larger ball and Sobolev embedding give this assertion. The zero-boundary difference $H_A Y-H_{A_b}Y$ satisfies

$$
\operatorname{div}\big(A\nabla(H_A Y-H_{A_b}Y)\big)
=\operatorname{div}\big((A_b-A)\nabla H_{A_b}Y\big).
$$

Its right side has that rapid decay everywhere. The energy estimate and higher Dirichlet regularity give the same decay for the difference up to $r=1$, in every $C^j$ norm. Here and below the standard regularity estimates used are the interior and zero-Dirichlet estimates for smooth uniformly elliptic divergence form operators [6, Theorems 4.28 and 4.31]. Applying the latter to an extension after subtracting a smooth lifting of the boundary values also gives polynomial growth of each fixed norm of $H_A Y$ on the closed ball. A lifting is a fixed radial cutoff times $Y$ away from the origin. Fixed derivatives of $Y$ have polynomial bounds by the sphere Sobolev norms.

Consequently $H_A-H_{A_b}$ has a smooth kernel on the closed ball times the sphere, by summation over $2\ell+1$ harmonics per degree. In particular $K$ has a smooth kernel. We impose one smallness condition, maintained in Section 7,

$$
\sup_{x,y\in S^2}|K(x,y)|<1/(64\pi).
\tag{4}
$$

This is true initially with $K=0$. Write $O(m^{-\infty})$ for a bound by every inverse power in the indicated norm.

Use the sphere Sobolev spaces $H^s$ defined by weights $(1+\ell)^s$ on coefficients. The self-adjoint realization of $B+K$ on $L^2$ has domain $H^1$ and compact resolvent by (3) and bounded symmetric perturbation. On $H^s$ its domain is $H^{s+1}$ and the same spectral contours can be used. For large $m$ in the even space there is one simple eigenvalue $\lambda$ near $b_{mm}$ with orthogonal projection $P$. Put $Q=I-P$ and let $S$ be the inverse of $\lambda-T$ on $Q$, extended by zero on $P$. We have

$$
\lambda=b_{mm}+O(m^{-\infty}),\qquad
f=P h_m=h_m+O(m^{-\infty}),\qquad
\|S\|_{H^s\to H^s}\le C_s m .
\tag{5}
$$

Here the vector estimate holds in each fixed $H^s$. To see this, first keep only the block of $K$ with both degrees below $m/2$. That block added to the corresponding part of $B$ has norm at most $m/2+O_s(1)$ on $H^s$. On the remaining block $B$ is unchanged. On the circle of radius $c/(3m)$ about $b_{mm}$ the resolvent is therefore $O_s(m)$, by a geometric series on the low block and diagonality on the high one. The discarded terms are $O(m^{-\infty})$ in operator norm by smoothness. The resolvent identity and a Neumann series preserve the bound and change the contour projection by $O(m^{-\infty})$. The rank stays one. Applying $T-b_{mm}$ to $h_m$ gives $K h_m=O(m^{-\infty})$, and $\|h_m\|_2\asymp m^{-1/4}$ by integration in $z$, proving the eigenvalue estimate. The reduced resolvent bound follows by taking the regular part of $(\zeta-T)^{-1}$ at $\lambda$ using the same circle. This proves (5).

## 4. Making a prescribed first variation

Choose a nonnegative smooth function $w$ supported in $(-1,1)$ with $2\pi\int w=1$. The axisymmetric density

$$
w_m(z)=\sqrt m\,w(\sqrt m\,z)
$$

has mass one and $\|w_m\|_{H^j}\le C_j m^{j/2+1/4}$ for integers $j\ge0$, by the coordinate formula $dS=dz\,d\phi$ and differentiation near the equator. We build a symmetric matrix $F_m$ supported in

$$
D_m=\{1-2\delta<r<1-\delta,\quad |z|<m^{-1/2}\},\qquad
\delta=m^{-20}.
$$

Take $m$ so large that the layer lies in the unmodified collar. Let $\chi_m$ be a rescaled nonnegative smooth bump in this radial interval with $\int\chi_m\,dr=1$. On $D_m$ set

$$
p=\nabla H_A f,\qquad q=r^{-2}\chi_m(r)w_m(z)\theta .
$$

We claim $|p|\ge c_2m$ there. By Section 3 and (5), $H_A f$ differs from $R_{mm}(r)h_m$ by $O(m^{-\infty})$ in every fixed $C^j$, where $R_{mm}$ denotes the radial factor of Section 2. We have $R_{mm}\ge1/2$ and $R'_{mm}\ge m/2$ on the layer for large $m$, since $(r^2R'_{mm})'=O(m^2)$ near the boundary and $b_{mm}\ge m$. Also $a_m$ is bounded below on this band. The radial and unit longitude components of the base gradient have magnitudes $R'_{mm}a_m|\cos(m\phi)|$ and $m R_{mm}a_m|\sin(m\phi)|/(r\sqrt{1-z^2})$. This proves the claim.

Define, with zero extension,

$$
F_m=\frac{q\otimes p+p\otimes q}{|p|^2}
-\frac{(p\cdot q)p\otimes p}{|p|^4}.
\tag{6}
$$

It is smooth and reflection-invariant, $F_m p=q$, and $\|F_m\|_{C^j}\le C_j m^{d_j}$ for finite exponents at every fixed $j$. The last assertion follows by differentiating (6) using the gradient lower bound and the polynomial estimates of Section 3. No division near a pole is involved.

### 4.1. A uniform perturbation estimate

Let $T(t)=T_{A+tF_m}$ and let $L$ be defined by

$$
\langle L v,b\rangle=\int_M F_m\nabla H_A v\cdot\nabla H_A b\,dx.
$$

For $|t|\|F_m\|_\infty$ sufficiently small (depending on ellipticity), for each fixed integer $j\ge0$ and some finite $d'_j$,

$$
\|L\|_{H^{-j}\to H^j}\le C_j m^{d'_j},\qquad
\|T(t)-T-tL\|_{H^{-j}\to H^j}\le C_j t^2 m^{d'_j}.
\tag{7}
$$

Here is the dependence on depth in this estimate. For smooth $v$,

$$
\|\nabla H_A v\|_{L^2(D_m)}\le C_j m^{e_j}\|v\|_{H^{-j}}
\tag{8}
$$

for some finite $e_j$. The difference from the base extension has a smooth kernel. For a normalized degree $\ell$ base input, the interior energy estimate on $r<1-\delta$ with a cutoff in $r<1-\delta/2$ bounds the gradient norm there by $C\delta^{-1}\exp(-\ell\delta/2)$, using $R\le r^\ell$. This estimate follows by testing the harmonic equation with the extension times the squared cutoff and absorbing the cross term. Summation by Cauchy–Schwarz costs at most

$$
C\delta^{-1}\left(\sum_{\ell\ge0}(2\ell+1)(1+\ell)^{2j}e^{-\ell\delta}\right)^{1/2}
\le C_j\delta^{-j-2}.
$$

This gives (8). Write $U_t=H_{A+tF_m}v$ and $U_0=H_A v$. Testing the difference equation against $U_t-U_0$ gives

$$
\|\nabla(U_t-U_0)\|_2\le C |t|\|F_m\|_\infty\|\nabla U_0\|_{L^2(D_m)} .
$$

In (1) one may replace the second extension by any extension with its trace. Using harmonicity of $H_A b$ against $U_t-U_0$ gives exactly

$$
\langle(T(t)-T)v,b\rangle=t\int_M F_m\nabla U_t\cdot\nabla H_A b\,dx .
$$

Subtract the term at $U_0$ and apply (8) to both data. This proves (7) by duality. In particular the layer can be made small in any prescribed finite list of smoothing norms by taking $t=m^{-N}$ with a sufficiently large **fixed** $N$ for this step. A norm $H^{-j}\to H^j$ with $j>1$ bounds the kernel supremum up to a constant, by testing against point masses in $H^{-j}(S^2)$.

### 4.2. The response on the chosen mode

By (6), for smooth $v$,

$$
\langle L f,v\rangle
=\int\chi_m(r)\int_{S^2} w_m(\theta)\,\partial_r H_A v(r,\theta)\,dS\,dr .
\tag{9}
$$

In $H^4$ we have

$$
L f=T w_m+O(m^{-16}).
\tag{10}
$$

In fact the adjoint of the radial evaluation in (9) at $r=1$ is $T$ by symmetry. For the difference extension from Section 3, changing $r$ from 1 costs $O(\delta)$ in this adjoint applied to $w_m$, by smoothness of the kernel and unit mass. For the base extension, only $k=0$ occurs in the pairing with $w_m$, and the multiplier is $\ell r^{\ell-1}$ for $\ell\ge1$, zero for $\ell=0$. Its change is bounded by $2\delta\ell^2$. Thus the error is at most $C\delta(1+\|w_m\|_{H^6})=O(m^{-16})$.

Let $P(t)$ be the contour projection of $T(t)$ in the even space on the circle used for (5). For $t=m^{-N}$ and $N$ sufficiently large, (7) and the resolvent bound give rank one and

$$
f_t=P(t)f=f+t S L f+O_{H^4}(t^2 m^{d})
\tag{11}
$$

for a finite exponent $d$ independent of $N$. Indeed the Neumann series on this circle converges on $L^2$ and $H^4$ when the norm of $(T(t)-T)(\zeta-T)^{-1}$ is below $1/2$. Its linear term acting on $f$ is $t(\zeta-T)^{-1}L f/(\zeta-\lambda)$. The double pole integrates to zero and the simple pole has residue $t S L f$. For example, with $d'_4$ in (7) enlarged to be nonnegative, the error from one quadratic remainder is bounded by $C t^2 m^{1+d'_4}\|f\|_{H^4}$ after integration. Terms with two or more perturbation factors together cost at most $C t^2 m^{2+2d'_4}\|f\|_{H^4}$. These bounds include the contour length $O(m^{-1})$ and $\|f\|_{H^4}=O(m^4)$. Thus $f_t$ is a nonzero real trace of an exact mode with eigenvalue inside that circle. The sign in (11) corresponds to the inverse of $\lambda-T$.

## 5. A sign off the equator

For $J=24$ the finite resolvent identity on the range of $Q$ gives

$$
S T w_m=\sum_{j=1}^{J}\lambda^{-j}Q T^j w_m
+\lambda^{-J} S T^{J+1} w_m .
\tag{12}
$$

The last term in $H^4$ is $O(m^{1-J+(J+5)/2+1/4})=O(m^{-8})$ by (5), the bounds on $w_m$ and $T:H^{s+1}\to H^s$. In the sum one can replace $Q$ by $I$ at a cost $O(m^{-\infty})$. Indeed $w_m$ is orthogonal to $h_m$, so (5) implies $P w_m=O(m^{-\infty})$, and $P T^j w_m=\lambda^j P w_m$.

Fix $N$ sufficiently large that $t m^d\le m^{-9}$ in (11), in addition to all previous requirements. Since $N$ is fixed while $m$ grows, the error $f-h_m$ divided by $t$ is still rapidly decreasing. Using (10)–(12) and $H^4(S^2)\subset C^2(S^2)$ gives

$$
f_t=h_m+t V_m,\qquad
V_m=\sum_{j=1}^{24}\lambda^{-j}T^j w_m+O_{C^2}(m^{-8}).
\tag{13}
$$

We may and do require $\|t V_m\|_{C^2}\le m^{-5}$ by increasing $N$, since the sum is polynomially bounded. All estimates are for the actual trace.

Write $s=|z|$. Let $D$ be the ordinary unit ball Dirichlet-to-Neumann operator, with multiplier $\ell$. For each fixed $j$,

$$
T^j w_m=D^j w_m+K_j w_m,
$$

where $K_j=T^j-B^j$ is smoothing and $K_1=K$. Indeed $B^j w_m=D^j w_m$ on axisymmetric data and each term of the telescoping difference contains a smooth kernel composed with finite powers of $B$ or $T$. Such compositions are smoothing by the Sobolev bounds at all orders. Hence $K_j w_m$ is uniformly bounded in each fixed $C^a$ norm by the mass normalization.

For $s\ge2/\sqrt m$, differentiating the Poisson kernel $(1-r^2)/(4\pi|r x-y|^3)$ in the outward direction at 1 gives

$$
D w_m(x)=-\frac1{2\pi}\int_{S^2}|x-y|^{-3} w_m(y)\,dS_y .
\tag{14}
$$

Here $x,y$ are unit vectors. In this region

$$
-Tw_m(x)\ge c_3 s^{-2},\qquad
|\nabla^a T^j w_m(x)|\le C_{a,j}s^{-j-1-a}
\quad (0\le a\le2,\ 1\le j\le24),
\tag{15}
$$

where derivatives are on the sphere. For $s\le1/2$ and $y$ in the support, squared chordal distance is comparable to $s^2+\beta^2$, with $\beta\in[-\pi,\pi]$ the longitude difference. In fact the height difference is between $s/2$ and $3s/2$ and both planar radii are bounded below. Integration of $(s^2+\beta^2)^{-3/2}$ in longitude is comparable to $s^{-2}$. For $s\ge1/2$ the support stays a fixed distance away for large $m$. Everywhere in (14) we have $-D w_m\ge 1/(16\pi)$ since $|x-y|\le2$. Condition (4) therefore preserves at least three quarters of its magnitude and its sign.

For higher powers, $D^2=-\Delta_{S^2}-D$ on spherical harmonics, with $\Delta$ nonpositive. Consequently $D^j$ is a polynomial in $-\Delta_{S^2}$ plus a polynomial of degree at most $\lfloor(j-1)/2\rfloor$ in $-\Delta_{S^2}$ times $D$. This follows by multiplying once more by $D$ and reducing (or by the recurrence $D^j=(-\Delta_{S^2})D^{j-2}-D^{j-1}$). The purely local terms vanish off the support. Each derivative of order $b$ of the kernel in (14) is bounded by $C_b|x-y|^{-3-b}$. Integrating in longitude costs at most $C_b s^{-2-b}$. This proves the remaining estimates in (15), including at the poles by smooth coordinates there.

Since $\lambda\asymp m$, the sum of the terms with $j\ge2$ in (13) is bounded relative to the magnitude of the first by $C\sum_{j=2}^{24}(ms)^{1-j}=o(1)$ uniformly on this region. The error is smaller too. Thus $b_m^*=-V_m$ satisfies

$$
\frac{c_4}{m s^2}\le b_m^*\le \frac{C_4}{m s^2},\qquad
|\nabla^a b_m^*|\le\frac{C_4}{m s^{2+a}}\quad(a=1,2),
\qquad s\ge2/\sqrt m .
\tag{16}
$$

The negative correction away from the band is compatible with zero mean. In fact $T(t)1=0$ throughout, $f_t$ has positive eigenvalue and every $T^j w_m$ in (13) has integral zero.

## 6. Length, including all turning points

In the coordinates $(z,\phi)$ the round metric is $dz^2/(1-z^2)+(1-z^2)d\phi^2$. For $s\le1/2$ it is uniformly comparable to the flat cylinder metric. On either side of the equator, (16) gives

$$
|\partial_s\log b_m^*|\le C/s,\qquad
|\partial_\phi^2\log b_m^*|\le C/s^2
\qquad (2/\sqrt m\le s\le 1/2).
\tag{17}
$$

Choose a fixed $L_0>2$ with $L_0^2>2C$. Take the outer height

$$
W_m=\sqrt{2(N+3)\log m/m}.
$$

For large $m$, $L_0/\sqrt m<W_m<1/2$. Whenever $s\ge W_m$, we have $a_m\le\exp(-ms^2/2)\le m^{-N-3}$, whereas $t b_m^*\ge c_4 m^{-N-1}$. So the entire trace is strictly negative there, including at both poles.

In the central band $s\le L_0/\sqrt m$, $a_m$ is bounded below by a positive constant depending on $L_0$. Dividing the trace by $a_m$ gives $\cos(m\phi)$ plus an error tending to zero in $C^1$ by (13) and $\|tV_m\|_{C^2}\le m^{-5}$, since $|a_m'/a_m|=O(\sqrt m)$ there. At each height there is exactly one simple zero in each of the $2m$ intervals where $|\cos(m\phi)|<1/2$ and none elsewhere. Indeed the endpoints have opposite signs and the main angular derivative has size at least $\sqrt3\,m/2$ in those intervals. Each graph $\phi(z)$ has bounded slope by implicit differentiation. The total central length is $O(\sqrt m)$.

On each of the two remaining bands $L_0/\sqrt m\le s\le W_m$, put

$$
R_*(s,\phi)=t b_m^*/a_m .
$$

The zero equation is $\cos(m\phi)=R_*>0$. By (17),

$$
\partial_s\log R_*\ge ms/(1-s^2)-C/s\ge ms/2 .
$$

There is at most one zero for fixed longitude on each side and the height derivative of the trace is nonzero at every such point. For fixed height on each positive lobe of the cosine we have

$$
\partial_\phi^2\big(\log\cos(m\phi)-\log R_*\big)
\le -m^2+C/s^2<0 .
$$

Thus there are at most two roots per positive lobe, even when one is a tangency. There are $m$ such lobes on the longitude circle. The regular arcs have flat length bounded by the sum of the total variations of their two coordinates. By the one-dimensional change of variables formula with multiplicity, this sum is at most

$$
2\pi+2m(W_m-L_0/\sqrt m)
$$

on each side. Equivalently one can integrate the counts of intersections with the meridians and parallels. The central seam has just finitely many points of the zero set, and the outer seam has none. All zeros have been accounted for and are regular. We conclude

$$
\mathcal H^1\{f_t=0\}\le C_{A,N}\sqrt{m\log m}.
\tag{18}
$$

A direct lower check is also possible for these particular modes. For $|z|\le\sqrt{\log m/m}$ we have $a_m\ge e^{-m z^2}\ge m^{-1}$ for large $m$, using $\log(1-z^2)\ge-2z^2$. At the $2m$ alternating extrema in longitude of the unperturbed cosine, $\|tV_m\|_\infty\le m^{-5}$ leaves the signs unchanged. Every such parallel therefore meets the zero set at least $2m$ times. Height is 1-Lipschitz in the round metric. Integration of this count in height gives length at least $4\sqrt{m\log m}$. This lower check only concerns the constructed modes.

## 7. A single smooth metric

Here are details of the diagonal choice. Fix the given $\omega$ and put $\eta(x)=\min(\omega(x),\log x)$ for $x\ge 2$. This function still tends to infinity. Consider pairs $(A,K)$ of smooth symmetric matrices and smooth symmetric kernels, with the common reflection symmetry. Use the complete product topology given by $C^j$ norms on matrices and $H^{-j}\to H^j$ norms on kernels for integers $j\ge0$. The latter describe smooth kernel convergence. Indeed sufficiently high Sobolev norms bound all prescribed kernel derivatives by pairing with derivatives of point masses. Conversely integration by parts, or expansion in spherical harmonics, bounds each such operator norm by finitely many kernel derivatives. A metric for this topology is the sum over $j$ of $2^{-j-1}$ times the minimum of 1 and the sum of the two difference norms at $j$.

Start at $(A_b,0)$. At finite steps the pairs are $(A,T_A-B)$ with $A=A_b$ in a collar. Use a sufficiently small initial closed ball about the starting pair to ensure uniform positive definiteness and (4). Every finite pair can be changed by an arbitrarily small distance to a new finite pair of the kind constructed above with a new, arbitrarily large $m$. In fact only finitely many seminorms have to be made small for any given distance. Choose $N$ large enough for those seminorms by (6)–(8) and for (11)–(13), then send $m$ to infinity with that $N$ fixed. At every step the new layer has positive distance from the boundary and may be placed beyond all previous layers. All previously fixed constants, however large, are allowed in this choice.

For step $i\ge1$ choose such an $m=m_i$ sufficiently large and more than twice the preceding integer. Require that $m_i/2\ge2$ and

$$
C_{A,N}\sqrt{m_i\log m_i}
<\frac{1}{2i}\sqrt{m_i\log m_i}\,
\inf_{x\ge m_i/2}\eta(x).
\tag{19}
$$

This is possible after fixing $A,N$ because the infimum diverges. By (3), (5) and (11) the new even simple eigenvalue is in $(m_i-1/2,m_i+1)$. The following is an open property of the kernel for $B+K$ in the even space. There is a simple eigenvalue in this interval whose trace has regular zeros and length strictly between $3\sqrt{m_i\log m_i}$ and the right side of (19). Indeed a small isolating contour still has a rank-one projection under small kernel perturbations on $L^2$ and $H^4$ by the resolvent identity. Applying the projection to the chosen vector gives real eigenvectors converging in $C^2$. For a regular zero set on a compact surface, a small $C^1$ perturbation gives a normal graph converging in $C^1$ by the implicit function theorem in a tubular neighborhood. Away from that neighborhood compactness excludes new zeros. This proves length continuity.

Choose each new pair in the interior of the preceding closed ball. Center a closed ball of positive radius at the new pair, contained in that interior and in the open property just described, with radius at most $2^{-i}$. The nested balls determine a limit $(A_\infty,K_\infty)$. The matrix is smooth, uniformly positive and equal to $I$ on the boundary. In fact all its boundary jets agree with $A_b$. The limiting kernel is the correct one. For any fixed smooth traces, (1) is continuous under uniform convergence of uniformly elliptic matrices, as follows by the energy estimate on the zero-boundary difference of extensions used in Section 4.1. Passing to the limit on these traces gives $T_{A_\infty}=B+K_\infty$. In particular the limiting eigenvectors extend to genuine smooth harmonic modes. Smoothness also follows directly by bootstrapping the boundary equation with (3) and the smooth kernel, then using Dirichlet regularity.

Every prescribed open property holds at the limit by containment of the closed balls. The eigenvalues $\sigma_i$ lie in the stated disjoint intervals, so $\sigma_i/m_i\to1$. Equations (18)–(19) and the retained strict bounds give

$$
\frac{\mathcal H^1\{u_i|_{S^2}=0\}}
{\sqrt{\sigma_i\log\sigma_i}\,\eta(\sigma_i)}
\longrightarrow 0 .
$$

Since $\eta\le\omega$ this proves the theorem. Since $\eta\le\log x$, the lengths are at most $\sigma_i^{1/2+o(1)}$, and the retained lower check gives the same power from below. The general lower bound [4] applies with boundary dimension two and potential zero. In particular the length divided by $\sigma_i$ tends to zero on one fixed smooth geometry. The metric in the theorem is $(\det A_\infty) A_\infty^{-1}$. No change of the boundary measure occurs in the limit. $\square$

## 8. Scope and sources

The question concerns **every** mode, so the sequence in Section 7 suffices to disprove it regardless of any coincident odd eigenvalues. All selected traces have regular zeros. The construction allows a smooth interior metric, as in the question. It gives no counterexample for Euclidean domains with the Euclidean metric or for the jointly real-analytic metric and boundary setting. The induced boundary metric here is itself analytic. The linear analytic result [5] is an upper bound. The linear boundary estimate in [2, Proposition 5.1] counts zeros on a one-dimensional boundary. The small examples in [2, Theorem 1.2] concern interior length. Wang and Zhu [3] gave the boundary lower bound for regular zeros, and [4] removed that restriction. We use [4] only to compare powers.

1. B. Colbois, A. Girouard, C. Gordon and D. Sher, [Some recent developments on the Steklov eigenvalue problem](https://arxiv.org/pdf/2212.12528v2#page=132), Open Question 10.7, (10.4).
2. G. Xie and C. Zhang, [Sharp Bounds for Nodal Sets of Steklov Eigenfunctions on Smooth Surfaces](https://arxiv.org/pdf/2610.28391v2), Problem 1, (1.4), Theorem 1.2, §4 and Proposition 5.1.
3. X. Wang and J. Zhu, [A lower bound for the nodal sets of Steklov eigenfunctions](https://arxiv.org/pdf/1411.0708v2), Theorem 1.
4. X. Huang, Y. Sire, X. Wang and C. Zhang, [Sharp Lp estimates for generalized Steklov eigenfunctions with an application to nodal sets](https://ems.press/content/serial-article-files/52776), Theorem 2, (1.8).
5. S. Zelditch, [Measure of nodal sets of analytic Steklov eigenfunctions](https://arxiv.org/pdf/1403.0647), analytic boundary upper estimate.
6. J. K. Hunter, [Elliptic PDEs](https://www.math.ucdavis.edu/~hunter/pdes/ch4.pdf), §§4.11–4.12, Theorems 4.28 and 4.31.
7. Physics Commons, [PC-91391](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91391), [original proposal by Xiaotian Li](https://github.com/OpenRSI-Foundation/physics-commons/issues/13670).
