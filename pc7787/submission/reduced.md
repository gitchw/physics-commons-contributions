# A stability calculation inside the reduced truncation

The test in [the density proof](proof.md) uses only the proposed
exponents. Here we ask a separate question. Is there an attracting
solution of the **reduced** limiting equations to which one could
apply that test? We compute the previously implicit longitudinal
correction on the proposed scaling trajectory and the complete
six-variable spectrum of one branch.

## 1. Equations taken as input

All numbers in this note refer to the **PDF** of
[Jentsch and Lee, arXiv:2402.01316v1](https://arxiv.org/pdf/2402.01316v1).
SM means its supplement, beginning on PDF page 7. We use the
expanded, real two-bracket bubble in SM (58) with its displayed
positive prefactor, the projection SM (39) or (47), and the
limiting system SM (89)–(99). These choices matter. The compact
main-text (19) as printed has inconsistent dummy indices, e.g.
$j$ occurs only once. The calculation below is specified by **SM
(58)**, independently of that shorthand. The HTML and PDF numbers
also differ. The corresponding [HTML expression](https://arxiv.org/html/2402.01316v1)
is in section IV, ending at (61).

This is a result for the indicated equations. We take the other
limiting beta functions as given, without assuming their derivation
is exact for the physical system. In particular the projection of
some couplings in SM (42)–(43) involves the ordered direction even
though that component is constrained. No result below requires that
prescription outside the displayed reduced system.

Use SM (66)–(69) units. Write $l_i=\bar\lambda_i$,
$m=\bar\mu_\perp^L>0$, $K=\bar\kappa_1>0$,
$v=|\bar\lambda_g|$, $P=\eta_\perp$, $X=\eta_x$.
Reflect the integration and external longitudinal coordinates if
necessary to take the advection positive. Put

$$
 H=(K/v)^{1/3},\qquad
 r_0=v^2 H^{-7}=(v^{13}/K^7)^{1/3}.
$$

In the limit $H\to\infty$ with $r_0$ in a compact subinterval of
$(0,\infty)$, bounded $l_i$ and $m$ in a compact subinterval of
$(0,\infty)$, the bubble gives

$$
 \boxed{X=C_d(l_1-l_2)(l_2-l_3)\,r_0+o(1)}
 \qquad (d>2), \tag{1}
$$

where $C_d>0$ is fixed by the shell normalization below. This
establishes the power in the JL crossover and fixes its dependence
on the three vertices. Its sign is not universal. For instance
$(l_1,l_2,l_3)=(4,1,2)$ from SM (82) has a negative coefficient
with the real brackets as printed. The positive branch studied
below has the opposite sign. We make no inference about the sign
used in any separate implementation of the flow.

## 2. Reduction to a single integral

Set external transverse wave number and external frequency to zero,
and call the dimensionless external parallel wave number $Q$.
On the shell let $e$ be the transverse unit vector along the
internal transverse momentum. Write $L=ee^T$ and $T=I-L$ on the
$d-1$ dimensional transverse space. Both internal lines use the same
two projectors. With the indices of SM (58), the two brackets reduce to

$$
 (l_1-l_2)(e_k\delta_{im}-e_m\delta_{ik}),\qquad
 -l_1e_j\delta_{ln}-l_2e_n\delta_{lj}-l_3e_l\delta_{nj}.
$$

Here $m$ in a tensor subscript is a summation index. Contracting
with the correlation projector on $mn$ and the response projector
on $kl$ gives, after extracting $l_1-l_2$,

| Correlation | Response | Remaining tensor |
|---|---|---|
| $L$ | $T$ | $l_2 T_{ij}$ |
| $T$ | $L$ | $-l_3 T_{ij}$ |
| $L$ | $L$ | $0$ |
| $T$ | $T$ | $0$ |

For example, take $e$ along the first axis. The two surviving
choices have $m=n=1,\ k=l\ne1$ and $k=l=1,\ m=n\ne1$ respectively.
The normalized angular average of $T$ is $(d-2)I/(d-1)$. This
allows the external projection to be taken in any fixed transverse
direction. The other graph SM (57) is independent of $Q$.

In both assignments let $h$ label the parallel momentum of the
$T$ line and $Q-h$ that of the $L$ line. This change of variable
uses the full real parallel integral. Put

$$
 A=1+h^2,\qquad B=m+(Q-h)^2,\qquad
 Z=A+B+i vQ+\frac{K}{A+i v h}.
$$

The retarded scalar propagators obtained from SM (19) in these
units are

$$
 T(\omega)=[A+i(vh-\omega)]^{-1},\qquad
 L(\omega)=[B+i(v(Q-h)-\omega+K/\omega)]^{-1}.
$$

We reuse the letters for the scalar factors only in this frequency
calculation. The density propagator has already been included by
the Schur complement $iK/\omega$. There is a zero of $L$ at zero
frequency. For $\operatorname{Im}\omega>0$ the real part of the
inverse is positive, so there is no upper half-plane pole. Then

$$
 \int_{\mathbb R}\frac{d\omega}{2\pi}|T(\omega)|^2L(-\omega)
 =\frac{1}{2AZ},\qquad
 \int_{\mathbb R}\frac{d\omega}{2\pi}|L(-\omega)|^2T(\omega)
 =\frac{1}{2BZ}.
$$

For the first integral close below at $vh-iA$. For the second,
use $2B|L(-\omega)|^2=L(-\omega)+\overline{L(-\omega)}$ on the
real axis. The conjugated term times $T$ is analytic above and
falls as $\omega^{-2}$. Close the remaining term below at the
same pole. These contour steps are at fixed $h$.

Consequently, with $W=l_2/B-l_3/A$,

$$
 X=N_d(l_1-l_2)
 \operatorname{Re}\int_{\mathbb R}
 \left.\partial_Q^2(W/Z)\right|_{Q=0}\,dh. \tag{2}
$$

Using the literal measure SM (60) and surface area SM (64),
$N_d=(d-2)/[2(d-1)(2\pi)^d]$. Indeed the factor $2$ from
SM (58) cancels the $1/2$ in the frequency integral, the projection
contributes $1/2$, and SM (69) absorbs the surface area.
To check the units, set $M=\mu_\perp k^2$.
The two vertices supply $k^2$, the shell $k^{d-1}$, the parallel
measure $k\sqrt{\mu_\perp/\mu_x}$, the frequency and propagators
$1/(\gamma M^2)$, and the projection onto $\mu_x$ divided by
$\mu_x$ supplies $1/M$ apart from its half. Their product times
$DS_{d-1}$ is precisely the common factor in $l_i l_j$.
Absorbing Fourier factors into couplings changes the constant used
in the ratio coordinate below. We give the spectrum in coordinates
which do not require its numerical value.

## 3. The nonuniform limit

At fixed $K,v$, differentiation of the one-dimensional integral
is justified by smoothness and integrable large-$|h|$ tails locally
uniform in $Q$. At zero $Q$ the exact integrand before taking its
real part is

$$
 \frac{W''}{Z}-\frac{2W' Z'+2W}{Z^2}
       +\frac{2W(Z')^2}{Z^3},
 \qquad Z'=-2h+i v. \tag{3}
$$

Write $s_h=1+|h|$. We have $|W^{(j)}|\lesssim s_h^{-2-j}$ for
$j=0,1,2$. At $Q=0$,

$$
 |Z|\gtrsim s_h^2+H^3/s_h .
$$

In fact the real summands and $K/(A+i v h)$ have nonnegative
scalar product in the complex plane. For $|h|\le v$, the modulus of
the latter term is at least a constant times $K/(v s_h)$.
For $|h|>v$ the first bound $s_h^2$ suffices because $v\asymp H^{7/2}$.

Only $-2v^2W/Z^3$ can contribute a nonvanishing limit. For clarity,
the following are bounds on the integrated errors from (3), obtained
by using $\lvert Z\rvert^{-1}\lesssim s_h/H^3$ up to $s_h=H$ and
$\lvert Z\rvert^{-1}\lesssim s_h^{-2}$ thereafter.

| Numerator bound | Denominator | Integral bound |
|---|---|---|
| $s_h^{-4}$ | $\lvert Z\rvert$ | $O(H^{-3})$ |
| $s_h^{-2}$ | $\lvert Z\rvert^2$ | $O(H^{-5})$ |
| $v s_h^{-3}$ | $\lvert Z\rvert^2$ | $O(vH^{-6}\log H)$ |
| $1$ | $\lvert Z\rvert^3$ | $O(H^{-5})$ |
| $v s_h^{-1}$ | $\lvert Z\rvert^3$ | $O(vH^{-6})$ |

In the leading term put $h=Hy$. At each nonzero $y$,
$Z/H^2\to2y^2-i/y$ and $H^2W-(l_2-l_3)/y^2\to0$.
For bounded couplings the absolute integrand $H^8 |W/Z^3|$
is bounded by a constant for $|y|\le1$ and by a constant times
$|y|^{-8}$ outside. The bounds also justify subtracting the
leading expression with varying couplings, or one may first pass
to convergent subsequences. Hence

$$
 \operatorname{Re}\int W/Z^3\,dh =
 H^{-7}[(l_2-l_3)J+o(1)],\qquad
 J=2\operatorname{Re}\int_0^\infty\frac{y\,dy}{(2y^3-i)^3}.
$$

Substituting $t=2y^3$ gives

$$
 J=\frac{2}{3\,2^{2/3}}\operatorname{Re}
 [(-i)^{-7/3}]\ \mathrm B(2/3,7/3)
 =-\frac{\sqrt 3}{3\,2^{2/3}}\mathrm B(2/3,7/3)<0.
$$

For the complex power, first evaluate
$\int_0^\infty t^{-1/3}(t+a)^{-3}dt$ by scaling for positive
$a$. Both sides are analytic in the cut plane
$\mathbb C\setminus(-\infty,0]$ by compact domination, which gives
the principal branch at $a=-i$. Thus (1) holds with
$C_d=-2N_d J$. This calculation takes the large-parameter limit
*after* resolving the moving region $h\sim H$.

## 4. The three-dimensional branch

Now work strictly in the **limiting vector field** given by (1)
and SM (89)–(99), with $\eta_D=\eta_\gamma=0$. Let

$$
 a=l_2/l_1,\quad b=l_3/l_1,\quad s=l_1^2,\quad
 t=\bar\beta,\quad M_1=m^{3/2},\quad R=C_3r_0.
$$

The letter $b$ here is a ratio of couplings. Take $s,m,t,R>0$.
Substitution of $d=3$ in the stated equations gives

$$
 P=\frac{s}{128M_1}[3M_1+5(1+b)a-3a^2],\qquad
 X=s(1-a)(a-b)R.
$$

With dots denoting derivatives in log length, the system is

$$
 \begin{aligned}
 \dot b&=-\frac{t}{8}(1+b)(1+1/M_1),\\
 \dot m&=-Pm+\frac{s}{256M_1}
 \left[4(1+b)^2+46(1+b)a-6a^2+M_1(10+32ba+4b+32a)\right],\\
 \dot a&=-\frac{t}{32}
 \left[\frac12+4b+\frac{1+b+9a}{2M_1}\right],\\
 \dot s/s&=(2-5P-X)/2,\\
 \dot R/R&=(-1+15P/2-13X/2)/3,\\
 \dot t/t&=1-3P/2-X/2-t(1+1/M_1)/2 .
 \end{aligned} \tag{4}
$$

In particular the factor $1/3$ in the fifth equation comes from
the cube root of the ratio in SM (99). The two log derivatives for $s$ and $R$
and the sign conditions give $P=7/20$ and $X=1/4$ at equilibrium.
The first equation forces $b=-1$. At that value $\dot m=P(1-m)$.
Thus $m=1$, then $a=7/9$, and substitution gives the unique solution
in these coordinates

$$
 (b,m,a,s,R,t)=(-1,1,7/9,189/5,15/896,7/20).
$$

The simultaneous sign of the three $l_i$ is immaterial.
The assumptions on $H$ are self-consistent on this branch since
$v$ grows as the length to power $7/10$ and $K$ to power $13/10$.

To compute stability, use $(b,m,a,\log s,\log X,t)$ as local
coordinates, permissible since $X>0$ and $(1-a)(a-b)>0$ there.
The first three rows are triangular at equilibrium, with diagonal
$-7/80,-7/20,-63/1280$. In particular their derivatives with
respect to the final three coordinates vanish. In the next two rows
hold $b,m,a$ fixed, so $P$ is proportional to $s$ and
$\dot X/X=\dot s/s+\dot R/R$ for this diagonal block. Terms from
$\dot a,\dot b$ have zero derivatives within the block. It equals

$$
 \begin{pmatrix}-7/8&-1/8\\0&-2/3\end{pmatrix}.
$$

The last diagonal derivative is $-7/20$. All six eigenvalues
therefore have negative real part. The field is smooth near the
solution, giving local exponential attraction within (4). For
example, put its Jacobian in Jordan form and scale successive
basis vectors so the off-diagonal entries are smaller than half
the least absolute decay rate. The derivative of the squared norm
in this basis is negative by a fixed multiple of that norm squared
in a sufficiently small neighborhood, since the remainder is
quadratic. No differentiability of the asymptotic error in (1) is
needed for this conclusion about (4).

The result for (4) is compatible with a growing current projection
in the enlarged problem. The former contains no such coupling.
We have not assumed that the full finite-cutoff equations have the
same spectrum, or that the evolution on $t=0$ or $R=0$ is governed
by this interior equilibrium.

## 5. Two dimensions

At $d=2$ one cannot simply divide by $d-2$ in SM (39). Instead use
the longitudinal prescription SM (47) directly at transverse rank
one. At $q_\perp=0$ the first real bracket of SM (58) is then
identically zero. The tadpole is constant in $Q$. Thus this
particular projection gives $X=0$ at every finite $K,v$ in the
displayed ansatz. With $\eta_\gamma=0$, a finite nonzero rescaled
parallel diffusivity at the proposed exponents would require
$X=2\zeta-z=5/8$. These statements are incompatible within that
projection. This is a direct rank-one obstruction, distinct from
continuing a transverse projector from $d>2$ or inferring a
two-dimensional result from an unstable numerical integration.
Higher graphs outside the ansatz, including ones involving the
cubic potential, are not ruled out. The $1/40$ current exponent
in the main proof tests the proposed scaling even if the rank-one
truncation does not realize it.
