# Fixed-factor exponential confinement near all nine elliptic planar orbits

## 1. Statement, data and extent of certification

Consider [Physics Commons PC-14359](https://openrsi.foundation/openrsi-physics/commons/p/PC-014359/).
One iteration below means one iteration of $F=P^K$. The bounds concern the
successive section points at these times. No claim concerns distances at
intermediate syzygies or in the unreduced flow.

**Main result, extending [Luciano Lilloy, #15294](https://github.com/OpenRSI-Foundation/physics-commons/issues/15294).**
In the original linear canonical norm, under the prior data specified
below, let $0<r\le10^{-10^{14}}$. Every initial point of norm at most
$r$ stays strictly inside $(1+10r^{1/20})r$ for at least
$\lceil\exp(r^{-a})\rceil$ full returns. Take $a=5500$ on the eight
and $a=7$ on each other row. Thus a fixed enlargement such as $2r$
works. Section 8 proves this with a highly conservative explicit
onset. With just the finite normal-form input of #15294, Section 8
also gives $a=2$ for all nine for all sufficiently small $r$, without
a numerical onset. The accepted result gives $\exp(c r^{-2/3})$
inside $\max(2r,Cr^{1/3})$ with much larger starting radii. Our
increment is the shrinking relative allowance, including at
indefinite twist, and the exponent at very small radii.

**Additional bounds.** For butterfly III and bumblebee Section 7 gives
$a=10$ for any fixed enlargement above one for sufficiently small $r$,
without a numerical onset. The separate elementary polynomial bound
below needs no twist data, and its figure-eight case includes an
independent check of the orbit and linearized map. No asymptotic
exponential conclusion follows from a finite divisor test alone.

**Finite-time result.** The following certificate uses only small integers
and powers of ten in its specification. The radii are in the linear rotation
coordinates of Section 2. Put $t=\min(R,2r)$ for $0<r<R$. Use these constants.

| Orbit | Catalogue item | $K$ | $D$ | $m_0$ | $L$ | $\log_{10} H$ |
|---|---:|---:|---:|---:|---:|---:|
| Figure-eight | 1 | 3 | 50000 | — | — | — |
| Moth I | 5 | 8 | 64 | 4 | 15 | 4250 |
| Moth II | 6 | 14 | 64 | 5 | 29 | 10200 |
| Butterfly III | 7 | 12 | 64 | 12 | 14 | 11810 |
| Bumblebee | 4 | 33 | 64 | 10 | 64 | 44850 |
| Hristov 9 | 20 | 24 | 4 | 6 | 47 | 19790 |
| Hristov 10 | 22 | 24 | 64 | 2 | 74 | 10410 |
| $m=97/80$ | 46 | 8 | 64 | 4 | 14 | 3970 |
| $m=31/16$ | 45 | 7 | 64 | 5 | 13 | 4600 |

- On the eight take $s=10^{-57}$ and $b=6$.
- Elsewhere take $H=10^{50+70m_0 L}$, $s=10^{-14}H^{-11}$ and $b=1$.

For $2t\le s$, a certified number is
$$
 N(r,R)=\left\lfloor
 \frac{[t^2-r^2-t^3/(4s)]_+}{32 b s^2}
 \left(\frac{s}{t}\right)^{D+1}\right\rfloor,\qquad
 [v]_+=\max(0,v).
$$
Every initial point of norm at most $r$ has norm strictly below $R$
through iterate $N$. Outside the specified range we offer only the trivial
zero steps for points of the chart. The fixed point stays forever.
For any fixed $R/r>1$ this gives a lower bound of order $r^{-(D-1)}$
as $r\downarrow0$. In particular at $r=10^{-60},R=2r$ on the eight,
$N\ge10^{130000}$ since $s/t=500$ and the bracket exceeds $t^2/2$.
The radii are extremely conservative.

**Inputs and scope.**

1. For the figure-eight, Sections 4–5 and `eight.py` verify the orbit, crossing,
energy scale, analyticity and linear data independently. The catalogue
digits are search seeds and identifiers only. The one-sixth symmetry was
also used by [Q. Qian, #10783](https://github.com/OpenRSI-Foundation/physics-commons/issues/10783)
for PC-14358. That result is about measure, at another energy.
2. For the other eight the finite result relies on the reported existence, separation and
monodromy enclosures of Sonny, [Zenodo 24593127 v1.0.0](https://zenodo.org/records/24593127),
and the crossing counts in the question. Specifically, take the periodic
orbits in the indicated rational catalogue boxes and the fields
`vx_certified`, `vy_certified`, `T_certified`, `collision_clearance_lower`,
`stability.c1`, `stability.c2` of `data/three_body_arb_certificates.json`.
We only require $0<u<1$, $1/5<w<1$, $1<T<L$ and all pair distances
$>m_0^{-2}$, plus the widened cosine intervals in `verify.py`.
Its table also gives floors of $10^{12}(u,w,T)$, componentwise.
These intervals concern the unit-separation scale. The full centre-of-mass
monodromy loses four unit multipliers on fixing angular momentum and energy
and quotienting rotation and the flow. Indeed the two independent integral
differentials give the identity on the normal quotient, and the two symmetry
generators give the identity on their span within the joint level. The
remaining quotient is the section derivative. We use the reported bounds
as prior computer-assisted results, without rerunning this integration.
3. The exponential applications use Lilloy's pinned full-period
quadratic and cubic coefficient enclosures, detailed in Section 8.1.
For the two definite applications of Section 7 only the positive
determinants are needed. Those signs are also reported by Sonny,
[Zenodo 24634224 v1.0.0](https://zenodo.org/records/24634224).
The explicit Hristov 9 exponential bound additionally uses that
supplement's tighter linear enclosure. The [GCY record](https://gocheckyourself.org/work/gcy-p75-3body-dual-kam-v1/)
notes the absence of its integration programs. Checking recorded
numbers does not establish the underlying ODE inputs anew.
The separate asymptotic result with $a=2$ does not require that
supplement. All exponential applications rely on earlier numerical
results, including for the eight.

## 2. Chart and norms

Label the right, left and middle bodies $A,B,C$, with masses $1,1,m$.
In the centre-of-mass frame put $U=A-C,V=B-C$. Positions also denote
position vectors. Translation reduction gives the canonical one-form
$p_A\cdot dU+p_B\cdot dV$. Orient the frame along $U$ and reduce at
zero angular momentum. At a syzygy near the given start write
$U=(a,0), V=(d,0)$, $p_A=(p,-d v/a),p_B=(l,v)$.
The frame-angle term is angular momentum times the angle differential.
The section form is therefore $p\,\mathrm{d}a+l\,\mathrm{d}d$, with coordinates $(a,d,p,l)$.
Choose the increasing crossing of $g=\det(U,V)$.
With $\xi=d/a$, put
$$
 D_m=1+\xi^2+(1-\xi)^2/m,\qquad
 v=\sqrt{\frac{2E+2(m/a-m/d+1/(a-d))-p^2-l^2-(p+l)^2/m}{D_m}} .
$$
Direct substitution gives $\dot g=aD_m v>0$. At the centre
$(a,d,p,l)=(1,-1,u,u)$, $v=w$ and
$$E=(1+2/m)(u^2+w^2)-(1/2+2m).$$
The fixed-energy return is symplectic since the additional variable-time
terms in the pulled-back symplectic form contain $dE$.
Reflection applied simultaneously to positions and momenta is symplectic
and interchanges the crossing directions. Thus the other sign convention
gives the same statement in the reflected chart.

A collision-free real crossing cannot be tangent along any trajectory here.
At collinearity, zero angular momentum and zero area derivative force both
transverse momenta to vanish by the displayed positive coefficient (the
same momentum argument works in every ordering). The motion would remain
rectilinear by uniqueness, contradicting the transverse start. Thus, along
a connected real input ball with collision-free continuations to a
transverse final zero, the number of intervening zeros is locally constant,
hence constant. This follows by simplicity, compactness away from the
zeros and the same argument at both endpoints.

Translate the exact centre to zero, then use a real linear symplectic
matrix $S$ from Euclidean rotation coordinates to this chart.
For a symplectic derivative $M$ with four distinct unit eigenvalues,
only reciprocal eigenspaces pair under the symplectic form, and they
pair nondegenerately. Real and imaginary parts, scaled and oriented,
give such a basis. Plane permutations and rotations preserve the ball.
With $\eta$ a lower bound on pairwise spectral distances,
$$
 \|S^{-1}\|_2=\|S\|_2\le 2\left(\frac{\|M\|_2+1}{\eta}\right)^{3/2}.
$$
Indeed a complex spectral projector has norm at most
$((\|M\|_2+1)/\eta)^3$ by the three-factor interpolation formula.
For a unit complex rotation eigenvector $e$ in a coordinate plane it
equals $S e e^* S^{-1}$, of norm $\|Se\|_2^2$ by symplecticity and
$Je=\pm i e$ for the standard symplectic matrix $J$. Sum over the
orthonormal complex basis to bound the Frobenius norm.

Group the canonical pairs and apply the unitary change
$z_j=(Q_j+iP_j)/\sqrt2$, $\bar z_j=(Q_j-iP_j)/\sqrt2$,
taking these four complex coordinates as independent for estimates.
The squared Euclidean norm on the real slice is
$B=2\sum_j z_j\bar z_j$. All complex polydiscs below use the sup norm.


## 3. A scalar invariant with a bounded defect

Use the one-sixth map $G$ on the eight and $F$ elsewhere. Call this map
$f$ in rotation coordinates, and its diagonal linear part $\Lambda$.
Suppose $f$ is holomorphic on the polydisc of radius $A_0$, bounded
componentwise by $B_0$. These sufficient data will be proved below.

| Case | $A_0$ | $B_0$ | $\gamma$ |
|---|---:|---:|---:|
| Eight | $10^{-27}$ | $10^{-18}$ | $10^{-11}$ |
| Other rows | $H^{-4}$ | $H^3$ | $10^{-6}$ |

For the two signed rotation angles $\omega$ in radians the divisor
assumption is
$$
 |e^{i k\cdot\omega}-1|\ge\gamma,\qquad
 k\in\mathbb Z^2,\quad 0<|k|_1\le D .
$$
Define $C_0=64 B_0/A_0^2$. The table and Section 1 give
$s\le A_0/4$ and $1024D C_0s\le\gamma$.

We give the finite normal-form argument to specify exactly where
symplecticity enters. Up to vector degree $D-1$, a near-identity
symplectic conjugation gives a rotation by angles depending only on
$I_j=z_j\bar z_j$, generated after the linear rotation by a real polynomial
in the actions. Indeed, after factoring out the integrable part already
obtained, the first homogeneous displacement of degree $j\ge2$ is
Hamiltonian. Its contraction with the symplectic form is closed by
the first symplecticity equation and has a homogeneous primitive of
degree $j+1$ by radial integration. Conjugating by a homogeneous
Hamiltonian time-one map changes that degree of the primitive by
$\chi-\chi\circ\Lambda$ (or its negative with inverse conjugation).
Only equal powers of each conjugate pair survive division, since
$j+1\le D$. Conjugate coefficients give a real generator. The surviving
action polynomial is added to the integrable generator, whose flows
commute. All neglected cross terms enter higher degrees. Finite
composition gives an analytic germ with the stated jet.

Hence the pullbacks of polynomials in $I$ are scalar invariants modulo
degrees above $D$ for polynomials without constant term. The vector
remainder begins in degree $D$ and the scalar begins in degree two.
Projection onto the equal-power monomials, after pullback and truncation,
is unit triangular on this space. There is thus a real polynomial
$W=B+V$ of degree at most $D$, with $V$ of order at least three
having zero equal-power projection, and $W\circ f-W$ of order at least
$D+1$. This proves compatibility of the resonant equations before
estimating the other equations.

Write $\|p\|_s=\sum |p_\alpha|s^{|\alpha|}$ for the absolute coefficient
norm. Cauchy and the four-variable monomial count give
$\|f_i-(\Lambda z)_i\|_s\le C_0s^2$, since
$\sum_{j\ge2}\binom{j+3}{3}4^{2-j}<64$.
On degree at most $D$ the operator $U p=p\circ f-p\circ\Lambda$
has norm at most $(1+C_0s)^D-1\le2D C_0s$ by monomial expansion,
including all output degrees. Projecting away equal powers and
dividing the nonresonant equations gives
$$
 \|V\|_s\le \frac{2D C_0s}{\gamma}(4s^2+\|V\|_s)
 <s^2/64 .
$$
The last inequality follows by solving the first one.
Also $\|W\circ f-W\|_s\le16s^2$ by the same composition bound.
At real norm $u\le s$ the correction is at most $u^3/(64s)$
and the drift at most $16s^2(u/s)^{D+1}$.

At first exit from norm $<t$, the exit point has norm at most $2t$,
because the nonlinear error is at most $2C_0t^2$ in Euclidean norm.
Thus the change of $W$ from the start is at least
$t^2-r^2-(8t^3+r^3)/(64s)$. When the bracket of Section 1 is
positive, summing the drift for $bN$ steps costs at most half that
bracket. This rules out exit. When the bracket vanishes, zero steps
are immediate. No numerical construction of a high-order jet is used.

## 4. Independent verification of the eight

### 4.1 A five-variable equation

Use the unit-mass lift of Section 2 at the exact auxiliary energy
$$
 E_0=3(0.3471168881189269382427769^2+
        0.5327249453880302292620280^2)-5/2 .
$$
Here terminating decimals are rational. The unknown $y=(a,d,p,l,\tau)$
includes time. At time $\tau$ put $D'=C-B$, $E'=A-B$,
$\nu=\sqrt{D'\cdot D'}$ and
$$
 \mathcal R(y)=
 \left(\nu,\frac{D'\cdot E'}{\nu},
 \frac{D'\cdot p_C}{\nu},\frac{D'\cdot p_A}{\nu},
 \det(D',E')\right)-(a,d,p,l,0).
$$
This is the section equation obtained by relabelling to $(C,A,B)$
and reflecting in a line after the first crossing. Reflection keeps
these longitudinal projections and flips the area sign. The last
component is the original signed area determinant. Let $Y$ be the
exact rational vector specified in `eight.py`.

### 4.2 Verified point evaluations

The program evaluates $\mathcal R$ at $Y$ and $Y\pm10^{-24}e_i$.
Each integration uses 64 equal steps of duration $h=\tau/64$ with
$1/64<h<1/60$. On the local variable $0\le z\le1$, the polynomials
$X$ for the six Cartesian positions have degree 44 and each inverse
cube guess $U$ has degree 42. Coefficients are stored as integers
divided by $Q=10^{88}$. Only the following checked properties of
the proposals matter. Here $|\cdot|_1$ denotes sum of absolute
univariate coefficients. For a pair write $d_{ij}=X_i-X_j$ and
$S_{ij}=d_{ij}\cdot d_{ij}$, abbreviated $S$. With $\epsilon=10^{-61}$,
integer products in `check_piece` check
$$
 0.4<S<9,\qquad U(0)>0,\qquad |S(0)^3 U(0)^2-1|\le\epsilon,\qquad
 |2S U'+3S'U|_1\le\epsilon ,
$$
$$
 \left|X_i''+h^2\sum_{j\ne i} d_{ij}U_{ij}\right|_1\le\epsilon
$$
componentwise. The lower bound for $S$ subtracts the entire
nonconstant norm. All coordinate positions and physical velocities
are bounded by 2 and 3 respectively. The degree lengths of the two
products in the inverse residual agree, as do those of the force
products. Acceleration coefficients are zero-padded.

Since $(S^{3/2}U)'=\sqrt S(2SU'+3S'U)/2$, it follows that
$|U-S^{-3/2}|<11\epsilon$. Thus the physical acceleration residual
has Euclidean norm below $10^4\epsilon$ per body. Initial lift and
coordinate rounding errors are below $100/Q$, using square roots
rounded down within $1/Q$. Each splice preserves position and
changes each velocity component by at most $65/Q$ by the checked
linear coefficient and the preceding endpoint rounding.

For clarity, use the maximum over bodies of Euclidean position
error and Euclidean velocity error divided by 10. Even for complex
perturbations of position up to $0.005$ per body, the acceleration
row derivative has norm below 80. For a real pair length $d>0.63$
the derivative with respect to its difference vector has norm bounded by
$$
 \beta^{-3/2}(1+3(d+0.01)^2/\beta),\qquad
 \beta=d^2-0.02d-0.0001 .
$$
This is below 20 by using $d\ge0.63$ in the relative factors.
The row has two differences, each costing a factor two. The state
Lipschitz bound in this norm is 10. Gronwall with $e^{11}<60000$
therefore keeps the real error below $10^{-52}$ in that norm,
closing the tube by continuation. The final projection has
$0.99<\nu<1.01$ on the polynomial endpoint as checked with rounded
root, up to $1/Q$. Its quotients and determinant have componentwise
error below $10^{-49}$, using the position and speed bounds above
and $\nu>0.98$. This includes square-root rounding.

`orientation` verifies the signed determinant is greater than
$0.01$ on the middle steps and its derivative in $z$ is greater
than $0.02$ on the first four and less than $-0.02$ on the last
four. These inequalities with half the margins hold on the true
trajectory and near the root below. They show the endpoint zero
there is the first new syzygy.


### 4.3 Analytic control, Newton test and symmetry

On the complex polydisc of radius $\rho=10^{-9}$ about $Y$,
$\|\mathcal R\|_\infty\le20$. Here are details to justify the
Cauchy estimates. Use bilinear dot products for holomorphic
continuation. In the lift the numerator of $v^2$ in the simplified
unit-mass formula
$(E_0+1/a-1/d+1/(a-d)-p^2-pl-l^2)/(1-d/a+(d/a)^2)$
changes by at most $6\rho$ and its denominator by at most $7\rho$,
by direct differences. The central denominator is 3, $0.53<v<0.54$,
and $v$ changes by less than $4\rho$. The initial change in the
weighted state norm is below $4\rho$. Use time scaled to $[0,1]$.
The extra forcing from varying $\tau$ is at most $6\rho$ since
speeds stay below 5 and acceleration norms below 20 in the tube.
Gronwall from the real solution bounds displacement in weighted
norm by $10\rho e^{11}<0.0006$, within the preceding margins.
Thus the analytic branches persist, the endpoint pivot remains
above 0.98 in modulus and the output bound follows by substitution.
For orientation near the actual zero one can restrict to input
changes of $10^{-22}$ and use the same estimate with that radius.

At all points of the real $10^{-40}$ box about $Y$, each entry of
$D\mathcal R$ differs from the computed centred-difference matrix
$J_0$ by less than $10^{-18}$. Indeed at the centre the error with
$\delta=10^{-24}$ is bounded by
$$
 10^{-49}/\delta+
 20\delta^2/(\rho^3(1-(\delta/\rho)^2))+10^{-26}.
$$
On the box each second partial is bounded by $160/\rho^2$ by
Cauchy on half-radius discs, adding at most $800\cdot10^{-40}/\rho^2$.
The program checks $\|J_0^{-1}\|_\infty<3$ and computed residual
below $10^{-47}$. Thus $y-J_0^{-1}\mathcal R(y)$ has row norm
of the derivative below $15\cdot10^{-18}$ and centre displacement
below $4\cdot10^{-47}$. It contracts the box strictly into itself.
This proves existence and uniqueness there. The time partial of
the last equation is strictly between $-4$ and $-3$ (the checked
bounds have ample slack).

Let $\mathcal S$ denote the cyclic relabelling above followed by a
fixed spatial reflection. It commutes with the flow, exchanges
orientations of crossing and has sixth power identity. If $\Phi$
is the next syzygy irrespective of sign, then $G=\mathcal S\Phi$
on the reduced section and $G^6=P^3$. The solution just certified
is a fixed point of $G$. To see that it has exactly the desired
symmetric start, take the reversing symmetry consisting of central
inversion, interchange of $A,B$ and velocity reversal. On the
positive chart it acts as $J_r(a,d,p,l)=(-d,-a,l,p)$.
It conjugates $\mathcal S$ to its inverse and the next crossing to
the previous one. Thus reversing a segment from $x$ to
$\mathcal S^{-1}x$ and applying the appropriate relabelling
($\mathcal S^{-1}$ after reversal) gives a segment of the same
duration from $J_r x$ to $\mathcal S^{-1}J_r x$ on the quotient.
The box is invariant under $(J_r,\mathrm{id})$, so uniqueness gives
$d=-a,l=p$. In unreduced space the relative rotation composed
with the reflection is still a reflection. Its sixth power and
that of the relabelling are identity, so the six segments also
close in the inertial frame.

Rescale lengths by $1/a$, momenta by $\sqrt a$ and time by
$a^{-3/2}$. The unit-scale $(u,w,T)=(\sqrt a\,p,\sqrt a\,v,6\tau a^{-3/2})$ differ respectively by less than $10^{-24}$ from
$$
 (0.3471168881189269382427769,\quad
 0.5327249453880302292620280,\quad 6.325913982926211677589000).
$$
The code tests these targets at the centre to within $5\cdot10^{-25}$. For the box, the lift
and scaling above add less than $100\cdot10^{-40}$. The final energy is $aE_0$.
The coordinate dilation is conformally symplectic, with factor
$a^{-1/2}$. In rotation coordinates it changes radii by $a^{-1/4}$,
since dividing the chart dilation by that scalar makes it symplectic.

### 4.4 Rotation spectrum and analytic ball

Eliminating time by the last equation gives $M=DG$ at the root.
Its approximation is $M_0=I+J_{xx}-J_{x\tau}J_{\tau x}/J_{\tau\tau}$
using the blocks of $J_0$. All entries of $J_0$ have magnitude below
6 and the pivot exceeds 3 in magnitude, hence each entry error in
$M_0$ is below $10^{-17}$. Put $s_1=\mathrm{tr}(M)/2$ and
$z_1=(\mathrm{tr}(M^2)+4)/4$. By reciprocal pairing the cosines
are roots of
$$2x^2-2s_1x+s_1^2-z_1=0.$$
This factorization works before assuming ellipticity, with $x$
half the sum of a multiplier and its inverse. The polynomial error
on $[-1,1]$ is below $7\cdot10^{-16}$ by the checked bounds
$|s_{1,0}|<1$ and $\sum |(M_0)_{ij}|<24$. Opposite signs with
this margin isolate roots in intervals of half-width
$7\cdot10^{-16}$ around the two computed values.
The positive turns are within $2\cdot10^{-16}$ of
$(0.216348754834125020,0.334737120784688563)$.
They give four simple eigenvalues separated by at least $0.7$
(use the real parts for different pairs). Simplicity of their
sixth powers also follows from Section 5. Thus the same rotation
coordinates work for the full period.

For chart displacement at most $10^{-24}$ the endpoint time
equation has a unique zero within $10^{-22}$ of the exact time.
Indeed on that time circle the pure linear time term exceeds
$3\cdot10^{-22}$, the other linear terms cost at most
$24\cdot10^{-24}$, and the remainder is below $10^{-24}$
by the one-variable Cauchy bound along the displacement with
radius $\rho/2$ in the sup norm. Rouché gives a simple zero and
holomorphic dependence. The first four output displacements are
below $10^{-21}$, by the same estimates on the linear terms and
remainder. From $\|M\|_2\le12$ and Section 2 we have both basis
norms below 200. The input polydisc $10^{-27}$ in rotation complex
coordinates therefore costs at most $2\cdot200\cdot 2\cdot10^{-27}$
in the auxiliary chart, including a factor 2 for scaling.
The output costs at most $2\cdot200\cdot2\cdot10^{-21}<10^{-18}$.
This proves the first analytic row.

## 5. Arithmetic certificates

For the eight let $\theta$ be the positive turns of Section 4. For
each of the three integer rows $(p_1,p_2,q)$ in `DUAL`
the verifier checks
$$50000\|q\theta-p\|_\infty+|q|10^{-11}<1.$$
If $|k|_1\le50000$ and $|k\cdot\theta-n|\le10^{-11}$, each
integer $p\cdot k-q n$ would have modulus below one. The rows have
nonzero determinant, forcing $(k,n)=0$. Thus no enumeration up
to this degree is needed.

For the other rows the verifier encloses positive turns in intervals
of units $10^{-9}$ from the cited cosines, and exhausts the small
diamond up to the indicated $D$, omitting the redundant global sign.
It subtracts the full interval error from the distance of the midpoint
to an integer. Turns are independent up to sign for this test.
All inverse-cosine checks use monotonicity, rational Taylor bounds for
cosine on $[0,\pi]$ through degree 44 (degree-45 coefficient zero),
and Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$ with
alternating remainders. Finally $|e^{2\pi ix}-1|\ge4\,\mathrm{dist}(x,\mathbb Z)$, so the stated divisor bounds follow with slack.

## 6. A conservative analytic ball for the remaining eight rows

Let $d(t)$ be the minimum pair distance on the reference period,
$V$ the positive potential sum and $K_{\rm kin}$ the kinetic energy.
The integral of the derivative of $\sum m_i x_i\cdot v_i$ vanishes,
so $\int V=2|E|T$ and $E<0$, with $|E|<5$ by the start. Also
$V\le5/d$ and each speed is at most $\sqrt{10/d}$.
The following estimate uses the actual reference motion only through
these facts, $d>m_0^{-2}$ and $T<L$.

Measure complex perturbations by the maximum over bodies of
$|\delta x_i|$ and $d^{3/2}|\delta v_i|/6$. As long as position
errors stay below $d/100$, a pair force without mass factor has
derivative bounded by $5/d^3$, by the bilinear estimate of Section 4
with relative perturbation $0.02$. The acceleration row bound is
$30/d^3$ since the two other masses sum to at most 3. The weight
contributes at most $3\sqrt{10}\,d^{-3/2}$ to the growth rate
since $|d'|\le2\sqrt{10/d}$ almost everywhere. Thus the weighted
norm grows at rate at most $16d^{-3/2}$ times itself, and
$$
 16\int_0^T d^{-3/2}\,dt\le16m_0\int_0^T V\,dt
 <160m_0L<70m_0L\log 10 .
$$
The minimum of finitely many smooth distances is Lipschitz, so
the almost-everywhere differential estimate suffices.

An input polydisc $H^{-1}$ in the raw chart gives initial error
below $10^4/H$. For instance $|\xi+1|\le3/H$, the changes of
the numerator and denominator of $v^2$ are below $100/H$ and
$30/H$ respectively, $D_m\ge4$ at the centre, and $v>1/5$.
The centre-of-mass reconstruction is linear in the two positions.
Thus throughout the period position errors stay below $10^{-46}$
and velocity errors below $10^{-41}$, closing the tube. This
also gives holomorphic dependence by continuation of the analytic
ODE. At $T$ all reference pair lengths are at least 1. Extend to
complex $|\tau-T|\le10^{-8}$. Positions remain within $10^{-6}$
and velocities within $10^{-6}$ of the reference endpoint, by
integrating with speeds below 5 and accelerations below 20 in that
neighborhood. The determinant has initial error below $10^{-40}$
at $T$, nominal slope $D_m w>0.8$, and its derivative changes
by less than $10^{-3}$ there and on the time disc by the product
rule. Rouché again gives the analytic root. Simplicity of real
syzygies as in Section 2 secures the index $K$.

Project using the unit frame along $U$, continuing its length
by the analytic square root near 1. The four centred outputs have
modulus below 10. Cauchy gives $\|DF\|_2\le40H$. The raw cosine
intervals give separation $\eta\ge0.001$ from real-part differences
between pairs and twice the absolute sine within each pair.
Section 2 gives both basis norms below $H^2$. Thus a rotation
polydisc $H^{-4}$ fits in the chart ball and the output is bounded
by $20H^2<H^3$, proving the second analytic row.


## 7. A sufficient exponential criterion including both action axes

Here the sole external interpolation theorem used is Theorem 5.1,
especially (16), of [Gelfreich and Vieiro, Nekhoroshev theory and
discrete averaging](https://arxiv.org/pdf/2411.02190). We use their
periodic approximation idea with different scales at an elliptic
point. We give the chart argument because action-angle coordinates
alone would omit initial conditions on the axes.

**Lemma.** A real analytic symplectic germ in four dimensions with the
linear rotations above, nonresonance through degree 64 and definite
quadratic action term in its Birkhoff Hamiltonian has the exponential
bound in Section 1.

**Proof.** Use the finite symplectic normalization of Section 3 through
vector degree 63 and divide the resulting real coordinates by $r$.
The conjugated map in these scaled Cartesian coordinates is symplectic,
and on any fixed complex bounded ball is the integrable rotation map
of frequencies $\Omega(I)=\nabla h_r(I)$ plus $O(r^{63})$,
uniformly as $r\to0$. Indeed the unscaled remainder starts at degree
64. Choose angle signs and the Hamiltonian convention consistently so
the integrable step is its time-one flow. Here
$$
 h_r(I)=\omega\cdot I+\tfrac12 r^2 I^\top B_2 I+O(r^4),
 \qquad I_j=(Q_j^2+P_j^2)/2.
$$
The error and its derivatives on bounded action sets satisfy the same
order estimate. $B_2$ is a fixed symmetric definite matrix. We use
the scalar sign $\sigma=\pm1$ such that $\sigma B_2$ is positive.
All constants below may depend on the germ but are uniform for initial
scaled norms at most 2. The conjugacy tangent to identity takes original
norm $\le r$ to scaled norm $\le1+O(r)$.

Fix the initial action $I^0$. By dividing the unit square into
$\lceil r^{-21/2}\rceil^2$ boxes and comparing multiples of
$\Omega(I^0)/(2\pi)$ choose integers $q\ge1$ and $p\in\mathbb Z^2$
such that
$$
 q\le4r^{-21},\qquad
 |q\Omega(I^0)-2\pi p|_\infty\le 2\pi r^{21/2}.
$$
Set $\mu=r^{41/4}$ and $\ell=\mu/(q r^2)$.
Then $r^{117/4}/4\le\ell\le r^{33/4}$ and
$$
 q r^{63}/\ell\le16r^{51/4}=o(\mu).
$$
The detuning is also $o(\mu)$. These choices leave a strict exponent
margin in the final time estimate.

For each real mode independently, use one of the following charts.

- If $I^0_j\ge 10\ell$, take $J_j=(I_j-I^0_j)/\ell$ and the usual
canonical angle on its universal cover. Work on $|J_j|<4$ and a fixed
complex angle strip, say $|\Im\phi_j|<1$. The square root has no branch
ambiguity there. The Cartesian change forward has bounded image, and
the local inverse costs at most $O(1/\ell)$ in derivative on a smaller
domain because the radius is at least a constant times $\sqrt\ell$.
- Otherwise divide that Cartesian pair by $\sqrt\ell$, writing it as
$(X_j,Y_j)$, and set
$J_j=(X_j^2+Y_j^2)/2-I^0_j/\ell$.
Use the complex Euclidean ball of radius 10 for that pair.

Both pull back the form by the same factor $\ell$.
Use as real core $|J_j|\le2$ in the angular charts and radius at most
6 in the Cartesian charts. This contains every real point with
$|J|_2\le2$ in the mixed coordinates. All domains may be shrunk by
fixed margins around this core. In particular, $J$ and its derivatives
are uniformly bounded in the working domains.

In these coordinates a step differs from its integrable counterpart
by $O(r^{63}/\ell)$. The inverse estimate can be used at the integrable
image, as the Cartesian error is $o(\ell)$ and the angle lift is
chosen close to the integrable increment. To compose $q$ steps,
remove the constant rotation $\Omega(I^0)$ at step $k$ by passing to
the frame rotating by $k\Omega(I^0)$. Those real rotations and angle
translations preserve the domains. The integrable one-step displacement
in that frame is $O(r^2\ell)=O(\mu/q)$ because $I=I^0+\ell J$,
and its derivative has the same bound on smaller domains by Cauchy.
The sum of both displacement bounds over $q$ steps is $O(\mu)$, so
all frames stay in the larger domains when started in a fixed
neighborhood of the core. The comparison error after $q$ steps is
$O(e^{O(\mu)}q r^{63}/\ell)=o(\mu)$ by the one-step Lipschitz bound.
In particular, at intermediate steps the action changes by $O(\ell)$.

Subtract $2\pi p$ in the lifted angles of the $q$-step map $f_q$.
In Cartesian pairs these full turns already act trivially. Its
integrable counterpart is the time-one flow of
$$
 K=\frac{q}{\ell}\big(h_r(I)-h_r(I^0)
       -(2\pi p/q)\cdot(I-I^0)\big).
$$
This normalization accounts for the common symplectic factor.
Uniformly in the working domains
$$
 K/\mu=\tfrac12 J^\top B_2J+o(1)
$$
with first derivatives, by Taylor expansion at $I^0$ and the
detuning estimate. Consequently on a complex neighborhood of fixed
width, $f_q-\mathrm{id}=X_K+o(\mu)$, using the $O(\mu^2)$ flow
expansion. Real and complex estimates here apply to the lifted
map, allowing periodic dependence in the angle variables.

We detail the hypotheses of the interpolation step. The original
symplectic germ on a ball is exact since its primitive difference
is closed there. In each angular chart the symmetric Cartesian
primitive pulls back, after division by $\ell$, to the canonical
primitive plus a constant multiple of $d\phi_j$. The contribution
of this extra term to a pullback difference is exact with periodic
primitive, since the lifted angle increment is periodic. In a
Cartesian chart the symmetric primitive differs from the canonical
one by an exact differential. Thus $f_q$ is exact also on the mixed
cylinders. Writing old and new canonical coordinates as $(p',x)$
and $(P',X)$, solve for $p'$ in terms of $(P',x)$ by contraction
on a slightly smaller fixed complex neighborhood. This works
uniformly since the displacement and its derivative are $O(\mu)$.
The form
$$
 (p'-P')\,dx+(X-x)\,dP'
 =d[P'\cdot(X-x)]-(P'\,dX-p'\,dx)
$$
has a periodic primitive $S_q$ and
$\|\nabla S_q\|_\infty=O(\mu)$ there. This is precisely the mixed
generating function correction in the cited theorem, with
$X_{S_q}=X_K+o(\mu)$ after identifying the mixed input variables
with the old ones, by Cauchy and the $O(\mu)$ shift.

Apply Theorem 5.1 with a fixed positive complex width inside this
neighborhood and two degrees of freedom. For sufficiently small $r$
it supplies a Hamiltonian $\widehat K$ with
$$
 X_{\widehat K}=X_{S_q}+O(\mu^2),\qquad
 f_q=\Phi^1_{\widehat K}+O(\mu e^{-c_0/\mu})
$$
for some uniform $c_0>0$. The zero-displacement case is immediate.
The Hamiltonian is periodic in the lifted angles, as in Section 6.2
and Appendix C there. Equivalently, in their expansion using the
generating function correction multiplied by a formal parameter, the
interpolating vector field coefficients have zero flux one by one.
Indeed after matching lower orders by flows of periodic Hamiltonians,
the first unmatched displacement of the exact symplectic composition
has exact contraction with the form, by taking the first unmatched
coefficient of the primitive difference. This is precisely the next
generator coefficient, by uniqueness of formal flow matching.
This argument works with any subset of angular pairs.

Integrating on a bounded fundamental domain of the core and choosing
the additive constant gives
$\widehat K/\mu=\tfrac12 J^\top B_2 J+o(1)$ there.
Each block changes $\widehat K$ by $O(\mu^2 e^{-c_0/\mu})$,
since its time-one flow conserves it and its gradient is $O(\mu)$
on a neighborhood. This totals $o(\mu)$ even over
$\lceil\exp(r^{-10})\rceil+1$ blocks since $41/4>10$.
At first block exit from $|J|_2<1$, displacement $O(\mu)$ keeps
the endpoint within $|J|_2\le2$. Its signed normalized energy
$\sigma\widehat K/\mu$ is separated from the initial $o(1)$ by
a fixed positive amount, a contradiction. The intermediate-step
estimate then gives $I=I^0+O(\ell)$ throughout, so original
norm is at most $r(1+o(1))$ uniformly. This proves the lemma.

For each of the two positive-determinant inputs, real symmetry
and positive determinant imply definiteness. The sign of the
determinant is unchanged by angle units, consistent simultaneous
reordering, inversion of the map, or the common action scaling.
The order-64 tests were made on the full-period maps themselves.
Here only the two positive determinant signs and degree-64 nonresonance are needed.
For the eight the opposite diagonal signs reported in
[Kapela and Simó, Section 5.2](https://arxiv.org/pdf/1105.3235)
are consistent with indefiniteness. The energy barrier in this
last proof then fails. Section 8 uses a different argument.

## 8. Fixed-factor exponential bounds, including indefinite twist

### 8.1 Result and prior inputs

Write $f=G$ for the one-sixth map on the eight and $f=P^K$ otherwise.
The following statement concerns the original linear canonical balls,
with $N$ counting **full** returns as in Section 1. Take
$$
 r_* = 10^{-10^{14}},\qquad
 a=5500\ \text{on the figure-eight},\quad a=7\ \text{on the other eight}.
$$
For $0<r\le r_*$, put
$$
 R_r=(1+10r^{1/20})r,\qquad
 N_r=\left\lceil\exp(r^{-a})\right\rceil .
$$
Then every point of the closed $r$-ball stays strictly inside the
$R_r$-ball through $N_r$. In particular for any $\kappa>1$ take
$r\le\min(r_*,((\kappa-1)/10)^{20})$. This extremely small threshold
makes the claim explicit. No estimate of practical flight times is
intended. The proof combines the finite divisor and analytic bounds
of Sections 2–6 with **imported** normal-form coefficients as follows.

Use the full-period coefficients of
[L. Lilloy, #15294, Table of quadratic and cubic twists](https://github.com/PythonSwapCoin/figure-eight-stability/blob/819e316eec7e7185aafad97afed57c4b257641a6/paper/tab_twist.tex).
We cite the enclosures, including identification of the orbits, as prior
computer-assisted results. We use neither their confinement conclusion
nor a new computation of the fifth-order return jets. The coefficient
hypotheses are precisely the widened intervals in **geometry.py**.
The comparison checks the printed entries at the pinned version.
For a printed decimal we allow three units of its last place, treating
trailing integer zeros as padding. For a magnitude bound we double it.
This accounts for the rounding convention in
[the table generator](https://github.com/PythonSwapCoin/figure-eight-stability/blob/819e316eec7e7185aafad97afed57c4b257641a6/src/tables.py).
For $d$ significant digits the reported error before formatting is at
most $10^{-d}$ times the magnitude, hence at most one last-place unit,
with at most another half for rounding. The intervals allow further
slack. The reported small common length rescaling can also be handled
separately below.

In Lilloy's chart near this crossing,
$(Q_1,Q_2,P_1,P_2)=(a-d,-d,p,-p-l)$ with the notation of Section 2.
This is a linear symplectic change. The opposite sign of the area
convention is immaterial by reflection. Both norms are the real
Euclidean norm of the rotation coordinates. The complex notation of
Section 2 uses the extra $1/\sqrt2$ in each of four components and
thus the same actions $I_j=(Q_j^2+P_j^2)/2$ in rotation pairs.

For the map $f$ write its integrable normal form as rotations with
frequencies $\nabla h(I)$ in turns, where
$$
 h(I)=\alpha\cdot I+Q(I)+C(I)+\cdots
$$
and $Q,C$ are homogeneous of degrees two and three. They agree with
the table up to permutation, energy scaling and division by six on
the eight. Indeed the normal form of $G$ raised to the sixth power
gives a normal form for $P^3$, with the nonlinear angle increments
multiplied by six. Through the required low degrees the full-period
coefficients are unique. To see this, compare two normal forms in
the same linear basis using their tangent-to-identity conjugacy.
At each successive degree through vector degree five the lower
equivariant terms generate only equivariant terms under composition.
The non-equivariant part of the conjugacy then vanishes by division
by its linear rotation divisor. A vector monomial of degree $j$
has a divisor index equal to its weight minus the output weight.
Thus for $j\le5$ the full-period test needs $0<|k|_1\le6$.

For the explicit bound, Section 5 supplies this test on seven rows
directly and on the figure-eight by testing $6k$ for $G$.
For Hristov 9 the base $D=4$ is insufficient. Use the independent
linear input H9COS and H9TURNS specified below in Section 8.1.
Applying the Section 5 test to these boxes gives $D=64$ without
using any twist coefficient.

For the asymptotic $a=2$ version below, use instead the finite
nonresonance input of [#15294](https://github.com/PythonSwapCoin/figure-eight-stability/blob/819e316eec7e7185aafad97afed57c4b257641a6/paper/proof.tex#L196)
through the [listed orders](https://github.com/PythonSwapCoin/figure-eight-stability/blob/819e316eec7e7185aafad97afed57c4b257641a6/paper/tab_param.tex),
including $n_0=18$ for Hristov 9 on $P^{24}$. For the figure-eight
one can check the sixth power directly from the [reported turns of $G$](https://github.com/PythonSwapCoin/figure-eight-stability/blob/819e316eec7e7185aafad97afed57c4b257641a6/paper/main.tex#L101).
Modulo integers, the absolute full-period turns are within $10^{-6}$
of $0.298093$ and $0.008423$. The first six positive multiples of
$0.298093$ are each more than $0.1$ from integers, while the second
turn contributes less than $0.051$ in magnitude and its first six
positive multiples are nonintegral. This covers both signs.

Thus the truncated conjugacy commutes with each plane rotation.
By symplecticity it preserves their momentum functions through
degree six, as seen by pulling back their differentials. It therefore
commutes to the needed order with action-dependent rotations too.
This proves the assertion. A length change $\lambda$ divides the
quadratic and cubic coefficients by $\sqrt\lambda$ and $\lambda$,
respectively. Even $1/2\le\lambda\le2$ suffices for the margins below.

For a full-period row in the printed scale, the verifier proves
$$
 |\det Q''|>1,\qquad
 \max(|Q(e)|,|C(e)|)>10^{-6}\quad(\|e\|_\infty=1).
$$
It covers both projective charts $(1,t),(t,1)$ for $-1\le t\le1$
by closed dyadic subintervals and interval Horner evaluation.
This includes directions of opposite signs, even for moth I and
$m=31/16$ where the quadratic form has a fixed sign on the positive
quadrant. For the actual $f$ it follows, with slack, that
$$
 \|(Q'')^{-1}\|_\infty<10^7,\qquad
 \max(|Q(e)|,|C(e)|)>10^{-8}.
$$
Here the matrix norm is maximum row sum. The printed-scale quadratic
coefficients have modulus below 2000 and the cubic ones below $10^9$.

One extra linear input is used for the explicit Hristov 9 result.
For this row only, take the tighter full-period cosine enclosures in
the Darboux record of [Sonny 24634224](https://zenodo.org/records/24634224).
They are in H9COS, in the same units as ROWS. The widened turn boxes
in H9TURNS give the degree-64 divisor bound by the test of Section 5.
This use of the supplement is separate from the base degree-four
finite estimate. The original integration of this row is not replayed. The two new
turn intervals are $(279761681,279762024)$ and $(289996612,289996960)$
in units of $10^{-9}$, with endpoints included.

There is also a result using **only the normal-form input of #15294**.
For all nine one may take $a=2$ and the same $R_r,N_r$ prescription
for all sufficiently small $r$, **without** the above numerical onset.
For this version use the finite normalization already obtained there,
with vector error of order at least 18, and the same directional tests.
The proof below indicates exactly which inequalities have to become
small. In particular this version needs no tightened Hristov 9
cosines and no order-50000 or order-64 computation.

### 8.2 A quantitative finite normalization and suspension

We give deliberately coarse bounds to specify an onset. Work in the
four independent complex coordinates of Section 2, with maximum norm.
Use $D=50000$ on the eight and 64 elsewhere. The Section 3 construction
can be performed on a final polydisc of radius
$\sigma=10^{-2000000}$. Here are details so that no unspecified
high-degree Birkhoff estimate is needed.

Start at radius $\rho=10^{-80}$ on the eight and
$\rho=10^{-20}H^{-11}$ elsewhere. The bounds of Section 3 imply
$|f|\le2\rho$. At the beginning of each step assume this bound for
the current conjugate and the same bound for the current integrable
part $U$ and its inverse, including the intermediate times of its
nonlinear rotation flow. Initially $U$ is linear. The displacement
of $U^{-1}f$ begins at vector degree $j$, starting at 2. Its degree
$j$ coefficients have modulus at most $2\rho(8/\rho)^j$, since
on radius $\rho/8$ the inner map has size at most $\rho/4$ by
Schwarz. The resonant field and the field solving the homological
equation are obtained by projection and division on this degree.
Equivalently apply these operations to the Hamiltonian primitive
and then differentiate. For each component this is the same
monomial projection and division, because differentiating removes
one variable and the vector divisor includes the output multiplier.
All inverse divisors cost at most $10^{11}$ and each component has
fewer than $10^{15}$ monomials. Both fields on radius $x$ are
therefore bounded by
$$
 10^{27}\rho(8x/\rho)^j.
$$
Pass to $\rho'=10^{-37}\rho$. For $x\le8\rho'$ this is less than
$10^{-6}\rho'$. Their flows for times of modulus at most one from
radius $4\rho'$ thus stay within radius $8\rho'$ with displacement
below $10^{-6}\rho'$. The old maps differ from their linear parts
on radius $3\rho'$ by at most $3\rho(3\rho'/\rho)^2$ by Schwarz
on complex lines. Composing the conjugacy and its inverse about
$f$, and adjoining the commuting resonant flow to $U$, preserves
the induction bounds on $\rho'$. This covers $j=2,\ldots,D-1$.
The final radius exceeds $\sigma$ for every row. On radius $\sigma$
each conjugating flow or inverse has displacement bounded at
arguments $|z|\le 2\sigma$ by $10^{-6}\sigma(|z|/\sigma)^2$
by the same field bound and a factor two enlargement along the flow.
Summing over fewer than 50000 maps gives displacement of either
composition at $|z|\le\sigma/2$ at most $|z|^2/\sigma$
(use the bootstrap radius $2|z|$). The maps are real on the real slice.

Write the final conjugate as $U\circ\Phi$, with
$\Phi-\mathrm{Id}$ of order $D$. On radius $\sigma/8$ its
displacement is at most $3\sigma$ by the induction bounds and
Schwarz, and vanishes through degree $D-1$. The coefficient of
each nonlinear frequency monomial of action degree $j$ is bounded
by $(10/\sigma)^{2j}$. Indeed the corresponding resonant field has vector
degree $2j+1$, coefficients bounded by $2\rho(8/\rho)^{2j+1}$ at
its step, and a rotation in turns contributes a factor $2\pi$.
Here $\rho\ge10^{37}\sigma$ at any such step. No summation over
different degrees changes that coefficient.

Now scale the normal-form coordinates by $r$ (divide positions and
momenta in rotation coordinates by $r$). Use $I$ henceforth for
the **scaled** actions. Define
$$
 h_r(I)=r^{-2}h(r^2 I),\qquad \Omega(I)=\nabla h_r(I).
$$
With the Poisson convention $\{Q_j,P_j\}=1$, the integrable
Hamiltonian is $-2\pi h_r$. Its flow rotates $Q_j+iP_j$ by
$2\pi\Omega_j$ per unit time. On $|I|_\infty\le1000$,
$$
 h_r=\alpha\cdot I+r^2 Q(I)+r^4 C(I)+E_r(I),
 \qquad \|E_r\|_{C^3}\le B r^6,\qquad B=10^{200000000000}.
$$
The norm includes all partial derivatives through degree three.
Indeed each term of action degree $j\ge4$ has coefficient at most
$r^{2j-2}(10/\sigma)^{2j-2}$, with at most $j+1$ terms and
derivative factors at most $j^3 1000^j$. Summing to $D/2$ costs
less than $B$ after removing $r^6$. In particular on this box
$\|\Omega'\|_\infty\le10^6 r^2$, and on real line segments therein
$$
 \|\Omega(I)-\Omega(I')\|_\infty
 \ge 10^{-8}r^2\|I-I'\|_\infty
$$
by subtracting the fixed linear map $r^2 Q''$ and using Section 8.1.

Use the time-periodic suspension of [#15294, suspension lemma](https://github.com/PythonSwapCoin/figure-eight-stability/blob/819e316eec7e7185aafad97afed57c4b257641a6/paper/proof.tex).
For clarity, put $W_t(z)=\Phi(trz)/(tr)$, with $W_0=\mathrm{Id}$.
It is symplectic because the dilations cancel, and $U_t W_t$
in scaled coordinates gives the required time-one map. On the
complex polydisc of radius 100 for $|t|\le2$,
$$
 |W_t-\mathrm{Id}|\le 3\sigma (1600/\sigma)^D r^{D-1}.
$$
This follows by order-$D$ Schwarz. Cauchy in time gives the same
bound for $\partial_t W_t$ on $0\le t\le1$. The inverse exists on
radius 80 by contraction using spatial Cauchy estimates. Its
Eulerian velocity is Hamiltonian there by symplecticity, with a
primitive bounded by 1000 times the velocity bound by radial
integration. Compose that primitive with $U_{-t}$, which sends
radius 20 into radius 80 since the nonlinear frequencies there
are tiny and the linear angles real. Thus the scaled map is the
time-one map of
$$
 -2\pi h_r(I)+F(t,z),\qquad |F|\le B r^{D-1}
$$
on radius 20. Indeed $10^4\sigma(1600/\sigma)^D<B$.
Periodically repeat on unit intervals. The possible jumps in time
are harmless below. For the version with $D=18$ from Lilloy, the
same statements hold with finite germ-dependent constants and a
sufficiently small domain, by the same suspension. The analytic
changes tangent to the identity then give scaled errors $O(r)$.


### 8.3 Selecting a point outside double resonances

In this proof $K$ still denotes the number of positive syzygies per
period. Use a separate Fourier cutoff $M$. The following choices
work for $(D,a)=(50000,5500),(64,7)$ and also $(18,2)$ in the
asymptotic version. Set
$$
 X=r^{-a},\quad M=\lceil10^5 X\rceil,\quad
 g=2a+1/10,\quad b=3a-2+1/5,\quad u=D-1-b,\quad
 \gamma=r^g,\quad \ell=r^b,\quad \epsilon=10^6 B r^u .
$$
The following five quantities are each at least $1/10$.
$$
 g-2a,\qquad g-a-2,\qquad 2+b-a-g,\qquad
 u-2a-g,\qquad u-4-2b .
$$
These control, respectively, disjointness, diameter, variation of
divisors, the Lie iteration and energy oscillation. In numerical
comparisons below $M\le 2\cdot10^5 X$ and even
$10^{100}B^2 r^{1/10}<10^{-100}$ at the stated onset.
For the result with no numerical onset, the positive differences
absorb all fixed constants. The excursion test below spends $1/20$
of the second margin and therefore still has a strict power saving.

Suppose the continuous suspended motion reaches
$\|I-I(0)\|_\infty=d=r^{1/20}$ by time $6\lceil e^X\rceil$.
Until first attainment it lies in $0\le I_j\le1$ by the initial
bound and Section 8.2. Existence to this time or an earlier first
attainment follows by continuation on the compact real region.

Call $k\in\mathbb Z^2$, $0<|k|_1\le M$, active at a frequency
$\omega$ if $|k\cdot\omega-n|<\gamma$ for an integer $n$.
Where two independent vectors are active, their two exact equations
determine a rational point $v$ with $D_v v\in\mathbb Z^2$, taking
$D_v$ to be the absolute determinant of those rows. Cramer's rule puts
$\omega$ in the closed cube of radius $2M\gamma/D_v$ around $v$.
For coincident centres keep the smallest available determinant.
For two different centres $v,w$, at least one defining equation for
$w$ fails at $v$ by at least $1/D_v$, and conversely. Thus
$$
 \|v-w\|_\infty\ge\frac{1}{M}\max(D_v^{-1},D_w^{-1}).
$$
The cubes are disjoint since $4M^2\gamma<1$.
This denominator-dependent separation is important when the cutoff
is large. There are finitely many relevant cubes in the bounded
frequency region. Every connected subset of their union has diameter
at most $4M\gamma$.

Consider the segment of the motion from the last attainment of action
distance $d/2$ before the first attainment of $d$ to that first
attainment. Its frequency image is connected and has diameter at
least $10^{-8}r^2 d/2>4M\gamma$, using $g-a-2\ge1/10$.
Choose a time $t_c$ on it outside the cubes, and put
$I^c=I(t_c)$, $\omega=\Omega(I^c)$. All active vectors are now
collinear or absent. In the former case, writing them as integer
multiples $j k_*$ of one primitive vector, their ratios $n/j$
coincide by $2M\gamma<1$ and integrality of cross-products.
There exists $\beta$ with $k\cdot\beta=n$ for all active pairs
and $\|\beta-\omega\|_\infty\le\gamma$, by changing one component
along a largest component of one active row. In the empty case use
$\beta=\omega$.

Since $d/2>\ell$, there is a last time $t_b<t_c$ at which
$\|I-I^c\|_\infty=\ell$ before arrival. Work only on $[t_b,t_c]$.
No control on the residence time in the double resonances is required.

### 8.4 A local chart valid also on the axes

Set $J=(I-I^c)/\ell$. For $I^c_j\ge10\ell$ use $(J_j,\phi_j)$
with $z_j=\sqrt{I^c_j+\ell J_j}\,e^{i\phi_j}$ and the corresponding
opposite phase for the independent conjugate variable. For the other
pairs use complex Cartesian variables $(v_j,w_j)$ obtained by dividing
the two independent unitary coordinates by $\sqrt\ell$. Here
$J_j=v_j w_j-I^c_j/\ell$. The forms in each pair acquire the same
factor $\ell$, so divide the Hamiltonian by $\ell$. Dropping constants,
its integrable part is
$$
 H(J)=-2\pi\,\frac{h_r(I^c+\ell J)-h_r(I^c)}{\ell}.
$$
In either chart $\{f_k,J_j\}=-ik_j f_k$ for the component of weight
$k$ under phase rotations. In angular pairs the symplectic form is
$dJ_j\wedge d\phi_j$, in Cartesian pairs $\{v_j,w_j\}=-i$.

For $0\le s\le1$ define nested complex domains $U_s$ by
$$
 |J_j|<3+s,\quad |\Im\phi_j|<(1+s)/8
 \quad\text{or}\quad |v_j|,|w_j|<6+s
$$
as appropriate. The first conditions refer only to angular pairs.
Every real point with $|J|_\infty\le 2$ lies well inside $U_0$.
Throughout, $|J|_\infty\le60$, and the variation of the frequencies
from $\omega$ is at most $10^8 r^2\ell$. Hence
$10^8 M r^2\ell<\gamma/10$.

Let $A_\theta$ add the angles $\theta$ or multiply the Cartesian
pair by $e^{\pm i\theta_j}$. Project any analytic function onto
the characters of this real torus, writing $P=\sum_k P_k$, with
$P_k(A_\theta z)=e^{ik\cdot\theta}P_k(z)$. Use the norm
$$
 \|P\|_s=\sum_{k\in\mathbb Z^2} e^{s|k|_1/8}
       \sup_{U_s,\,0\le t\le1}|P_k(t,\cdot)|.
$$
Allow piecewise continuous time dependence and use both one-sided
limits. The perturbation $F/\ell$ has norm at most $\epsilon$ on
$U_1$. Indeed evaluating at $A_\theta$ for $|\Im\theta_j|\le1/2$
keeps the original scaled coordinates inside radius 20, and
shifting the Fourier contour gives the summable factors
$e^{-3|k|_1/8}$ after weighting. This uses a torus action on the
functions and requires no angle at a zero Cartesian pair.
Products obey the norm algebra inequality by convolution.
Brackets of modes have the sum of their weights because the
rotations are canonical. For $0<h\le s$, Cauchy on the nested
domains therefore gives
$$
 \|\{U,V\}\|_{s-h}\le 10^3 h^{-2}\|U\|_s\|V\|_s .
$$
Each of the four derivative products costs at most $(8/h)^2$.
In an iterated bracket with the same $\chi$, estimate its first
derivatives using loss $h/2$ once and those of the successive
arguments using $h/(2n)$ per step on the remaining domains.
With $L_\chi V=\{V,\chi\}$ and $n^n/n!\le e^n$, this gives
$$
 \|L_\chi^n V/n!\|_{s-h}\le
 (10^5 h^{-2}\|\chi\|_s)^n\|V\|_s .
$$

### 8.5 Rank-one normalization on the selected passage

The following is a local version of the mode elimination in
[#15294, proof.tex](https://github.com/PythonSwapCoin/figure-eight-stability/blob/819e316eec7e7185aafad97afed57c4b257641a6/paper/proof.tex).
We spell out the estimates because the centre, the scale and the
mixed domains have changed. Start with $H+Z+P$, initially $Z=0$,
$\|P\|_1\le\epsilon$. Use $m=\lfloor M/100\rfloor$ steps,
each losing $h=1/m$ in $s$. For $P^{\le}$ of weights $|k|_1\le M$
solve
$$
 \partial_t\chi+\{\chi,H\}=P^{\le}-\Delta Z .
$$
For active $k$ keep in $\Delta Z$ the term
$e^{-2\pi i n t}\int_0^1 e^{2\pi i n v}P_k(v)\,dv$.
Do the same at $(0,0)$. All other terms of $\Delta Z$ vanish.
Thus $\|\Delta Z\|_s\le\|P\|_s$.
On weight $k$ the operator on the left is
$\partial_t+2\pi i k\cdot\Omega(I^c+\ell J)$.
For a nonactive low weight, freeze first at $\omega$.
The periodic inverse has norm at most $1/(4\gamma)$ by integration
over one period and $|1-e^{2\pi ix}|\ge4\,\mathrm{dist}(x,\mathbb Z)$.
The perturbation has norm at most $2\pi\gamma/10$ on that mode and
can be inverted by a Neumann series. For active or zero weight,
multiply by $e^{2\pi i n t}$ and work on functions of mean zero.
The inverse of $\partial_t$ there costs at most 2 by integration
and subtraction of the mean. The additional coefficient is bounded
by $2\pi(1.1)\gamma$ and preserves the mean-zero space.
Hence a real periodic generator exists with
$\|\chi\|_s\le 10\|P\|_s/\gamma$. These inverses preserve weights
and analyticity since the multipliers depend only on $J$.
The generator is continuous and piecewise differentiable in time.

Use its time-one canonical flow, holding the physical time parameter
fixed. The transformed perturbation after updating $Z$ by $\Delta Z$
is exactly
$$
 P^{>}+\sum_{n\ge1} L_\chi^n
 \left(\frac{Z+P}{n!}-\frac{P^{\le}-\Delta Z}{(n+1)!}\right).
$$
Indeed the time-dependent change adds
$-\int_0^1 e^{vL_\chi}\partial_t\chi\,dv$ to the pulled-back
Hamiltonian, and the homological equation cancels the integrable
brackets. These identities hold between the time seams and extend
by continuous changes of variables. The flows are defined on the
shrunk domains since the vector field is bounded there and halfway
through the margin by $100\|\chi\|_s/h<h/100$.
The Lie series converges there by the iterated estimate (or by the
same flow estimate for complex auxiliary times of modulus up to two).

Inductively at step $j$ take $\|P\|_s\le e^{-j}\epsilon$ and
$\|Z\|_s\le2\epsilon$. The high tail costs a factor
$e^{-Mh/8}\le e^{-12}$. In the series the ratio is at most
$10^6 m^2\|P\|_s/\gamma$, with $10^6m^2\epsilon/\gamma<10^{-6}$
by the fourth power margin. The series costs at most
$10^7m^2\epsilon\|P\|_s/\gamma$. This gives contraction by
$e^{-1}$ and the claimed sum bound for $Z$. Finally
$$
 \|Z\|_0\le2\epsilon,\qquad \|P_*\|_0\le e^{-m}\epsilon.
$$
The total movement in the local coordinates in either direction
on the real passage is at most $10^4m\epsilon/\gamma$ by summing
the flow bounds. The change of $J$ costs at most
$10^6m\epsilon/\gamma<10^{-6}$, since the Cartesian variables
are bounded by 7. This also justifies composing the inverse maps
along the passage since the real core $|J|_\infty\le1$ has fixed spare
room to $|J|_\infty=2$, including at the axes.


### 8.6 A line segment and a contradiction

Use $J$ now for the actions of the transformed trajectory. They stay
inside $|J|_\infty\le 2$, and the two endpoints differ in sup norm by
at least $1-2\cdot10^{-6}$. Every weight of $Z$ has
$k\cdot\beta=n$ with the matching time phase. Thus
$$
 \mathcal E=H(J)+2\pi\beta\cdot J+Z
$$
is conserved for $H+Z$ alone because $\partial_t Z+\{Z,-2\pi\beta\cdot J\}=0$.
Also $\{J,Z\}$ is everywhere parallel to the common active direction.
If no nonzero active weight exists it vanishes. The omitted field
from $P_*$ changes each component of $J$ and the energy by at most
$10^8e^{-m}\epsilon$ per unit of time. Indeed each partial of $P_*$
or $Z$ on the real core costs at most 16 times its norm by Cauchy,
each partial of $J$ has magnitude at most 7, and the partials of
$H+2\pi\beta\cdot J$ are bounded by $10^4$ since
$\|\Omega-\beta\|_\infty<1$ there. The accumulated error in each is
below $\epsilon$, since $m\ge 900X$ and the duration is at most
$6\lceil e^X\rceil$.

An empty active set is now impossible. Otherwise take a real vector
$e$ spanning the active direction with $\|e\|_\infty=1$. By integration,
$$
 J(t)=J(t_b)+v(t)e+\eta(t),\qquad
 \|\eta(t)\|_\infty\le\epsilon,
$$
where $v$ is continuous, starts at zero and reaches absolute value
greater than $1/2$. Along a segment of $v$ of length $1/2$ starting
at zero, the oscillation of
$$
 L(v)=H(J(t_b)+ve)+2\pi\beta\cdot(J(t_b)+ve)
$$
is at most $10^3\epsilon$. This follows from the energy bound,
$|Z|\le2\epsilon$ and the derivative of the integrable expression
in $J$, of norm at most $4\pi$ on the segment and the joining
error intervals. These comparisons only evaluate polynomials in
the actions, so they remain valid if the projected segment leaves
the nonnegative quadrant.

Write $I=I^c+\ell(J(t_b)+ve)$. Then
$$
 L''(v)=-2\pi\ell\,\partial_e^2 h_r(I),\qquad
 L^{(3)}(v)=-2\pi\ell^2\,\partial_e^3 h_r(I).
$$
If $|Q(e)|>10^{-8}$ we get $|L''|\ge10^{-8}r^2\ell$
throughout. Otherwise $|C(e)|>10^{-8}$ gives
$|L^{(3)}|\ge10^{-8}r^4\ell^2$. Indeed the respective leading
derivatives before the prefactors are $2r^2Q(e)$ and $6r^4 C(e)$.
The quadratic test loses at most $10^{13}r^4+4Br^6$ and the cubic
test at most $8Br^6$ on $|I|_\infty\le2$. On a segment of length
$1/2$, second or third finite differences imply oscillation at
least the corresponding lower bound divided by 32 or 864,
respectively. To see this, use equally spaced points and the
mean-value formula for differences. The positive coefficients
sum to 2 or 4 and the mesh is $1/4$ or $1/6$.
Hence oscillation exceeds $10^{-12}r^4\ell^2$, contradicting
$10^3\epsilon$ by the last power margin.

This excludes first attainment of $d$. Initially the normal-form
norm divided by $r$ is at most $1+10r/\sigma$ by Section 8.2.
The squared scaled norm changes by less than $4d$ since it equals
twice the sum of the actions. Undoing the normalization adds at
most $10r/\sigma$ to the scaled norm. Thus the original norm is
strictly below $(1+10d)r$ for the stated times. On the figure-eight, six
steps give one full return. This proves Section 8.1.

### 8.7 Scope of the strengthening

[Lilloy's accepted solution](https://github.com/OpenRSI-Foundation/physics-commons/issues/15294)
gives all nine an exponential time at outer radius
$\max(2r,Cr^{1/3})$ and much stronger practical lap counts than
the conservative finite estimates here. It already uses a scalar
approximate integral, a periodic suspension, rank-one resonant
energy and the cubic test on relevant null directions. It observes
that qualitative stability of the eight is expected from existing
three-jet theory. We claim none of these ingredients separately.

The extra step is to localize **during** a proposed small excursion
using separated rational cubes with their individual denominators.
This replaces a global rank-two escape argument by a rank-at-most-one
passage even when the desired action displacement goes to zero on
the scaled domain. It requires checking all projective directions,
and the mixed charts make the passage uniform up to the axes.
The finite degree test controls which powers of $r$ pay for this
localization. The implication is one way. No claim concerns optimal
exponents, spatial perturbations, a larger useful physical radius,
or a proof of infinite-time Lyapunov stability.
