# Nonlinear replica splitting in scalar-curvature gradient gravity

**PC-10686 · partial result · local, Euclidean, classical.**

## 1. Result and conventions

Take the original metric action with Euclidean bulk density
−√g F(R,X)/(16πG), X = |∇R|², in D ≥ 3 bulk dimensions.
The sphere has positive scalar curvature. Work in a smooth patch of a
codimension-two surface with orthonormal normals. Write Dᵢ for its intrinsic
derivative and use Kₐᵢⱼ = (∂ₐgᵢⱼ)/2 in adapted coordinates, Kₐ = tr Kₐᵢⱼ.
All variations of the surface have compact support away from the anchor.
All couplings in F are held fixed.

The following data are evaluated in the original q = 1 geometry:

    φ = R,    χ = F_R − 2 div(F_X ∇R),    Y = |Dφ|²,    P = |∇⊥φ|,
    a(s) = F_X(φ,Y+s²),    κ(s) = 1 + s a′(s)/a(s).                 (1)

Assume χ > 0 and a common compact interval 0 ≤ s ≤ S with S > P.
This interval must contain **all actual normal gradient magnitudes**
in the local degree-one sector at q near one, including any index-zero
angular profile and the matching layer. For the frozen data (φ₀(q),Y(q))
and their limits require F real analytic near this set, |a| bounded
away from zero and κ bounded below by a positive constant throughout
the interval. Here a and κ at q > 1 are defined by (1) with these
frozen data. Ellipticity only between 0 and the unsplit P would not
control a possible excursion outside that segment. Both signs of a
are allowed. The remaining assumptions on the replica branch are
specified in §2. In particular this is a result for a bounded-gradient
branch with separated radial degrees and regular matching. No solution
of the global replica boundary value problem is assumed to be unique.

**Splitting theorem.** On that branch, in the split limit t = (r/L)^{2(q−1)}
held fixed as q decreases to one, the degree-zero gradient invariant and
the direction of its normal part are fixed by

    X(t) = Y + s(t)²,      log t = 2 ∫[P to s(t)] √κ(v) dv/v,
    ∇⊥φ(t) = s(t) ∇⊥φ/P.                                           (2)

Use s = 0 throughout for P = 0. Here r is proper normal radius to leading
order on the cover and L is any fixed reference length. The endpoints t = 0
and 1 represent the continued tip and the matched unsplit coefficient.
A constant change of L does not affect this limit. The integral is strictly
increasing in its upper endpoint, with range from −∞ to 0 for P > 0.
Formula (2) is an implicit quadrature in one real variable. Sections 4–5
give an exact finite-q construction of the nonlinear normal sector and
a separate derivation of the limiting law.

Section 6 gives the induced profiles of the symmetric mixed and purely
normal curvature contractions and the tip trace of the normal Hessian of R.
For the polynomial F = U(R) − α X − β X² with α, β > 0 and P > 0,
even the mixed curvature contraction requires infinitely many powers of t.
This is an obstruction to a finite split on this branch. It does not require
an infinite polynomial in the action.

With the usual on-shell replica variation, the entropy and the local
fixed-locus condition are

    S[E] = (1/4G) ∫_E √h χ,            χ Kₐ + ∂ₐχ = 0.                 (3)

Extremality here is equivalent to the shape constraint from the singular
equations. It is necessary for a replica saddle. It gives no criterion for
which saddle dominates, nor a guarantee that every stationary surface lifts.

**Attribution.** The replica prescription is due to Lewkowycz and
Maldacena [1]. Dong and Lewkowycz [2] give the split-Wald prescription
and extremality argument, including two-dimensional examples. The
multiplier action below is a specialization of Naruko, Yoshida and
Mukohyama [3]. Weighted area in (3) also follows from Einstein-frame area
on this regular branch. No novelty is claimed for that observation, the
generalized Wald derivative, the hodograph method or extremality in general.
The proposed advance is (2), its derivation from a nonlinear replica
equation, the resulting geometric splits and the nontruncation result.
These concern curvature derivatives explicitly admitted by [0]. They do
not settle the derivative-free general cubic Riemann problem.

## 2. Local hypotheses and equations

Use a punctured quotient, with ordinary locally Cartesian coordinates x¹,
x² on an unwrapped flat normal plane, polar angle θ of period 2π/q on the
quotient and r = |x|. A scalar is periodic under this identification.
Set ε = q−1 > 0, ρ = r/L. A term of degree d means a power ρ^{d+jε}
times an angular coefficient, j a nonnegative integer. Each transverse
derivative lowers d by one. A degree is a collection of powers, even
when some exponents exceed those of the next degree. Equate separate
powers at irrational q close to 1 and continue, as opposed to identifying
powers that happen to coincide at one integer. This assumption about
continuation is important.

We use the following local branch.

1. In normal gauge the normal block is δₐᵦ plus degrees ≥ 2. The cross
   block starts with a smooth infinitesimal rotation of the normal plane
   linear in x (the normal connection), with remainder of degrees ≥ 2.
   The tangential block is hᵢⱼ + 2Hᵢⱼ + degrees ≥ 2, H of degree one.
   The connection can be set to zero at the point. The surface metric h
   may depend smoothly on q. The curvature scalar has a tip value plus
   degree one u and degrees ≥ 2, with bounded first derivatives. This
   excludes an order-one change of R in an arbitrarily thin layer.
2. The expansions through the orders used can be differentiated in the
   equations. They have no logarithms at fixed generic q at those orders.
   The degree-one scalar sector is analytic in ρ^ε near zero with
   coefficients periodic in qθ, continued on its regular branch up to
   matching. The coefficients and resummed profiles match the smooth
   q = 1 data by degree. For (2) one can either use the convergent
   degree-one germ and its continuation in §4, with a finite continuous
   leading amplitude, or the differentiable two-scale expansion in §5.
   In the latter case assume the leading degree-one profile is C¹ in
   log(ρ^ε) and has a first correction in ε with two angular derivatives
   and the differentiable expansion used there. Matching includes the
   first derivatives and tangential derivatives used below.
3. For entropy, assume the on-shell replica family and the usual
   differentiable quotient variation with fixed outer data, no extra
   defect action and no entropy from a varying outer boundary term.
   In particular the q variation of the subleading fields at fixed q > 1
   respects the indicated falloffs up to logarithms.

These are local assumptions on a family, not a theorem of its existence.
The independent construction in §4 solves an entire degree, not a
truncation in ε or in the coupling. Sections 8–9 test compatibility with
metric backreaction and give an exact local q = 1 example.

Introduce φ and χ in the density by replacing F by

    χ (R − φ) + F(φ, |∇φ|²).

As in [3, Eq. (2.4)], vary all fields. This leaves the following exact
system, with F_R denoting the first partial derivative:

    φ = R,     χ = F_R − 2 ∇μ(F_X ∇^μ φ),
    Eμν = χ Ricμν − gμν F/2 + (gμν Δ − ∇μ∇ν)χ
                         + F_X ∂μφ ∂νφ = 0,                         (4)
    (D−1) Δχ = D F/2 − χ φ − F_X X.

Here Δ is div grad. The metric equation uses φ = R after variation.
Direct metric variation of F gives the same equations by integrating
2 F_X ∇R · ∇δR once by parts. This integration also gives the boundary
current considered in §7. Neither fixing R to an Einstein value nor
discarding the dynamics of χ is permitted.

## 3. All negative degrees in the coupled second-order system

The expression for χ in (4) starts no lower than degree −1. Its possible
degree −1 piece obeys the flat normal Laplace equation from the trace
at degree −3. A harmonic scalar term r^b exp(ikqθ) requires b = ±kq.
With b = −1 + jε and j ≥ 0 there is no such identity at generic q.
The potential degree zero piece next obeys the same Laplace equation at
degree −2, so it is constant on the normal plane. In particular χ cannot
hide a sum of positive powers of t at degree zero. This derives continuity
of the combined Wald coefficient, even though its constituents can jump.
Write χ = χ₀ + v + degrees ≥ 2, with v of degree one. At degree −1
the trace now gives Δ⊥v = 0.

At this point the vanishing degree −1 term of the defining equation for
χ is precisely

    div⊥( a(|∇⊥u|) ∇⊥u ) = 0.                                      (5)

Here a is frozen in its surface arguments at the tip for that q. Indeed
X has degree-zero part Y + |∇⊥u|². Tangential derivatives, connection
terms and the variation of the volume element enter only at higher
degrees. In (5) one must differentiate a as well as u. For the trial
u = A r^q cos(qθ), s = |A| q r^ε. Its residual is
a′(s) ε s ∂ᵣu/r. Even for small ε this term belongs to the singular
system. It generally invalidates transporting a single Einstein harmonic.

The degree −1 Ricci terms in the chosen gauge are

    Ricᵢⱼ = −Δ⊥Hᵢⱼ,    Ricₐᵦ = −∂ₐ∂ᵦ tr H,    Ricₐᵢ = 0.

These follow from the linear second derivatives of the metric. Products
of first derivatives have degree ≥ 0. The normal connection linear in x
has zero second normal derivatives. The tangential equations imply
Δ⊥Hᵢⱼ = 0 since χ₀ ≠ 0. This also removes the negative degree of R.
The remaining normal equations reduce to

    ∂ₐ∂ᵦ (χ₀ tr H + v) = 0.                                         (6)

Degree-one harmonic scalars on this continuation have only the pair
r^q cos(qθ), r^q sin(qθ). A nonzero linear function of Cartesian x does
not descend for q close to and above 1. Hence (6) sets the two amplitudes
of χ₀ tr H + v to zero. By matching, the gradients of H and v in the
split limit are √t times Kₐᵢⱼ and ∂ₐχ, respectively, and (6) gives (3).
Conversely at this singular order any data obeying (3) admit those harmonic
amplitudes satisfying (6). The constraint from u is solved next. This
converse concerns the degree equations only.

## 4. Exact solution of the nonlinear normal equation

Set L = 1 by using x/L and u/L simultaneously. Rotate the axes so the
leading harmonic is positive along the first axis. Use the classical hodograph
(inverse gradient) method, cf. [14] for planar elliptic equations. Write p = ∇u = s (cos γ, sin γ) and
seek a generating function V(p) with x = ∇ₚV, u = x·p − V.
This constructs solutions wherever the map is locally invertible.
In the polar frame of p, the flux derivative divided by a is
diag(κ,1). Since the Hessians of u and V are inverse matrices, (5)
is equivalent there to

    V_ss + κ (V_s/s + V_γγ/s²) = 0.

Put m = q/(q−1), V = H(s) cos(mγ), with H now a scalar radial function
unrelated to the metric coefficient in §2. Then

    s² H″ + κ (s H′ − m² H) = 0,      H ~ C s^m,    C > 0.           (7)

The regular solution exists near zero. Substitution gives a series in
s² multiplying s^m, with indicial denominators (m+2j)²−m² for j ≥ 1
and analytic coefficients. Convergence also follows by the regular
singular point theorem. Define h = sH′/(mH), b = mH/s, δ = −mγ.
In complex notation for a Cartesian vector, the full parametric solution
is

    x = b exp(−iδ/m) (h cos δ + i sin δ),
    p = s exp(−iδ/m),        u = (sH′−H) cos δ.                     (8)

Increasing δ by 2π rotates x and p by 2π/q modulo 2π and preserves u.
Near s = 0, b ~ m C s^{m−1}, h = 1 + O(s²), and arg x ~ δ/q.
Thus s ~ (r/(m C))^ε. Inverting the radius and angle after factoring
these leading powers gives real analytic corrections in r^{2ε} by
the implicit function theorem. In particular the leading coefficient
of r^q cos(qθ) in u is (m C)^{−ε}/q.

The construction respects smooth integer covers locally. For integer
q ≥ 2 let ζ = s^{1/(q−1)} exp(iδ/q). The two terms in x obtained by
expanding the trigonometric functions are ζ and the complex conjugate of
ζ^{2q−1}, each multiplied by a function analytic in s². Indeed the second
coefficient contains h−1 = O(s²). The first multiplier is nonzero at
the origin. Also u is Re(ζ^q) times an analytic function of s². This
gives a smooth local graph at integer q. Continuation through q is
an assumption on the physical family, not inferred from integer data.

**Why a single mode of V suffices.** Expand a degree-one solution of
(5) as r times a series in r^ε. The gradient tends to zero at the tip
for the positive-index terms. A possible index-zero term r f(θ) satisfies
the angular equation in §5 with period 2π/q at that fixed q. Indeed,
taking index zero in (5) gives

    [a(s) + a′(s) f′²/s] (f + f″) = 0,    s² = f² + f′².

For s > 0 the bracket divided by a is (f² + κ(s) f′²)/s².
At s = 0 this ratio extends to 1. It is strictly positive by the
hypothesis in §1 on the actual gradient range, independently of P.
Consequently f is a linear combination of cos θ and sin θ. No nonzero
combination has period 2π/q for q > 1. This excludes the zero-index
mode without assuming its coefficient small.

For a boundary test take Y = 0 and kinetic term X − X²/2. At P = 1/4
the interval [0,P] is elliptic, but u = r solves (5) on the punctured
cone because a(1) = 0. This is an excluded zero-index solution of the
normal equation only. It is not claimed to match those P data or to
satisfy the metric equations. It illustrates why one cannot use just
the small interval to divide the angular equation.

At the first positive index the linear operator is
a(0) Δ⊥. Only index 1 admits a homogeneous periodic solution, the
prescribed harmonic. For each j > 1 the inhomogeneous equation for
the coefficient is linear with angular operator

    a(0) [∂²_θ + (1+jε)²].

All nonlinear sources use smaller indices, because a is even and the
gradient has positive index. There is no kernel for irrational q.
This proves uniqueness of the analytic germ given the leading amplitude
and phase. Formula (8) supplies that germ, including all its angular
corrections. Additional unconstrained positive-degree modes such as
r^{2q} are outside this degree. If the degree-one germ vanishes,
the recurrence has the identically zero solution.

**Control up to matching.** A dot denotes d/d log s. From (7),

    ḣ = m(κ−h²) + (1−κ)h,     h(0) = 1.                            (9)

On any compact segment from zero with 0 < inf κ ≤ sup κ < ∞, take
fixed positive lower and upper barriers strictly bracketing 1 and the
range of √κ. For sufficiently large m the right side points inward.
This prevents zeros of the positive solution H and bounds h away from
zero and infinity. Subtracting √κ gives a linear damping coefficient
m(h+√κ) on the difference and bounded forcing
(1−κ)h − d√κ/d log s. Integration from log s = −∞ gives a uniform
O(1/m) error. Near zero the forcing is O(s²) uniformly, so the error
there is O(s²/m). Bounds hold uniformly under smooth small variations
of the frozen data.

At fixed s the derivative of arg x with respect to δ is

    h/(h² cos² δ + sin² δ) − 1/m > 0

for m sufficiently large. The determinant of the Hessian of V is
−κ V_tt² − V_st² in an orthonormal radial and transverse frame
(the subscript t here labels that transverse direction only).
The entries V_tt and V_st are respectively proportional to
(h−m) cos δ and (mh−1) sin δ, with nonzero prefactors.
They cannot vanish simultaneously. Thus the radius at fixed angle
increases strictly with s, by continuity from small s. These facts
give a single inverse on each ray over the segment, with the angular
identification in (8).

Let A_q = (m C)^{−ε}. Taking log radius in (8) gives

    ε log r = log(s/A_q) + q ∫[0 to s] (h(v)−1) dv/v
                         + ε log |h cos δ + i sin δ|.                (10)

For q decreasing to one the last term tends uniformly to zero and
the integral converges by the bounds above. On a fundamental angular
interval γ tends to zero. If A_q tends to A > 0, matching at t = 1
requires

    A = P exp(∫[0 to P] (√κ(v)−1) dv/v).

This is also a prescription to construct the normal branch from q = 1
data. Taking A_q = A suffices for its limiting split. The positive
extension beyond P ensures that any fixed compact matching radius in
the patch is covered for small ε. A_q tending to zero gives P = 0,
as is seen by bounding the integral near zero. Restoring L, subtract
(10) at matching from (10) at fixed t. The result is (2). The
coefficient A is generally different from the normal gradient P.
Neither the q derivative of the free amplitude nor a choice of L is
needed.

## 5. Independent check by angular monodromy

This derivation uses no inverse gradient map. Put τ = ε log(r/L) and
write the degree-one solution as r times a two-scale angular profile.
At fixed τ the leading profile f satisfies

    [a + (a′/s) (f′)²] (f + f″) = 0,     s² = f² + (f′)²,

where the derivatives of f are angular. This follows by writing the
flux in the polar frame as (a f, a f′) and taking its divergence.
The bracket has the sign of a by the same full-range condition as in §4.
Thus at each τ the
leading field is p(τ)·x. Freeze τ and rotate axes so p = (s,0).
To compute its first correction locally, replace x by r₀ ξ about a
radius r₀ with ε log(r₀/L) = τ and divide u by r₀. Write ξ = (x,y)
within this paragraph. The correction at order ε has the form

    w = (ṗ₁ x + ṗ₂ y) log |ξ| + |ξ| g(θ),

where the dot now means d/dτ. Linearizing (5) around the constant
gradient gives κ w_xx + w_yy = 0. Changes of the frozen material data
with q only give constant fluxes at this order. The period 2π/q
requires the increment of w around 2π to be −2π s y, by expanding
the shifted angle of the leading field.

Set Z = x/√κ + i y. Subtract the harmonic function

    Re[(√κ ṗ₁ − i ṗ₂) Z log Z]

from w. The difference is harmonic and homogeneous of degree one
on the unwrapped plane, hence linear in the stretched coordinates
by the angular equation for the Laplacian. It has zero increment.
The subtracted function has increment
2π (ṗ₂ x/√κ − √κ ṗ₁ y). Thus ṗ₂ = 0 and √κ ds/dτ = s.
The vector equation extends continuously to p = 0 with a locally
Lipschitz right side. Integrating from τ = 0 yields exactly (2).
This argument uses expansion in the replica angle to extract its
limit. It makes no expansion in a gravitational coupling.

## 6. Reading off the curvature split

Use h again for the induced metric. Denote by Tᵢⱼ the tangential
contraction h^{kl} R_{kilj}, by Bᵢⱼ the symmetric mixed contraction
Σₐ R_{aiaj}, and by N the normal sectional curvature R_{1212}.
This fixes the contractions corresponding to the real symmetric mixed
curvature and the pure normal curvature in the splitting problem
of [4, §2]. It does not determine all higher jets of the metric.

All scalars F, F_R, F_X in the next display are evaluated at
(φ, X(t)). Bare φ, χ, their surface derivatives and the K tensors
are unsplit q = 1 data. The result is

    Z(t) = (D F/2 − χ φ − F_X X(t))/(D−1),
    Tᵢⱼ(t) = Ric(h)ᵢⱼ − t Σₐ (Kₐ Kₐᵢⱼ − Kₐᵢₖ Kₐ^k_j),
    Jᵢⱼ(t) = [(F/2−Z(t)) hᵢⱼ + DᵢDⱼχ + t Σₐ Kₐᵢⱼ ∂ₐχ
                                    − F_X Dᵢφ Dⱼφ]/χ,
    Bᵢⱼ(t) = Jᵢⱼ(t) − Tᵢⱼ(t),
    N(t) = [φ − tr T(t) − 2 tr B(t)]/2.                            (11)

Indeed, the trace of (4) fixes Δχ at degree zero to Z(t).
By the Gauss equation the full tangential curvature is intrinsic
curvature minus the antisymmetrized product of the second fundamental
forms. Each such form contributes √t from §3. The same factor
occurs for the normal gradient of χ, hence the product t in the
tangential Hessian of χ. In particular the plus sign follows from
Γᵃᵢⱼ = −Kₐᵢⱼ at q = 1. The tangential equations of (4) now give
Jᵢⱼ = Ricᵢⱼ. No negative-degree term of Ricᵢⱼ survives. Finally
R = tr T + 2 tr B + 2 N by contraction. There is no multiplication
of a discarded normal tidal singularity by a degree-one metric
perturbation in this reasoning. In the tangential Ricci equation
the only potentially singular normal Hessian is already inside the
full trace Δχ, and the inverse normal block has no linear change.
All identities can equivalently be taken in adapted orthonormal
projections before extracting degree zero.

The entropy-relevant combination div(F_X ∇R) at degree zero equals
(F_R(φ,X(t))−χ)/2 by (4). For the separate normal Hessian trace of
R at the tip one obtains the following additional split:

    H_tip = [F_R(φ,Y) − χ − 2 Dᵢ(F_X(φ,Y) Dⁱφ)] / [2 F_X(φ,Y)].     (12)

Here H_tip is the coefficient of degree zero and index zero in
tr⊥ ∇²R, continued to q = 1. Take that coefficient in the scalar
equation. The normal gradient at index zero vanishes for q > 1.
At degree zero the products from differentiating a normal flux
other than a(0) times the Hessian trace carry a positive index if
they contain normal gradients. Terms with a degree −1 derivative
of u also carry positive index. The tangential divergence at index
zero is intrinsic. This proves (12). In particular one must not
just remove the normal gradient from a q = 1 expression while
keeping the original normal Hessian.

**Weights.** At the tip these formulas use the constant term, whereas
the smooth contraction uses the matched value at t = 1. For an
analytic scalar contraction C(t) one reads the split coefficients
from its Taylor germ at t = 0. In fact if W = s² and
J(W) = ∫[0 to W] (√κ(√v)−1) dv/v, then

    W exp J(W) = P² exp J(P²) t.                                   (13)

Thus the inverse is analytic at zero and continues along the real
interval. When the series converges absolutely at 1, the usual
monomial operation with weights 2/(j+1) on Σ cⱼ t^j equals
2∫[0 to 1] C(t) dt. No global Taylor convergence is required for
(11)–(12). In this action the total entropy has no independent
Dong extrinsic anomaly to which such weights should be applied.
Its operative projection is precisely the tip value of the combined
coefficient in (4), as shown in §7. Formula (13) does not justify
inserting derivative invariants into a derivative-free anomaly rule.

**Nontruncation for a finite polynomial.** Let F = U(R) − αX − βX²,
α, β > 0, and P > 0. Here κ = (A + 6βs²)/(A + 2βs²) with
A = α + 2βY. The mathematical continuation of (2) to t > 1 exists
for all positive t and has W(t) asymptotic to a positive constant
times t^{1/√3}, since √κ−√3 = O(s^{−2}) at infinity. This continuation
tests an analytic identity only. It makes no physical assumption at
r > L. In (11),

    F/2 − Z = [χ φ − U/2 − α X/2 − 3β X²/2]/(D−1).

For any unit tangent vector, the X² term contributes a nonzero
multiple of t^{2/√3} to the contracted J at large t. All other terms
are O(1+t), including those in T. The real analytic identity theorem
excludes a polynomial for that contraction of B on any open subinterval
of (0,1). The same argument by tracing excludes a polynomial for N.
At β = 0 the split instead has W = P² t and (11) is affine for this
action. At P = 0 there is no nonlinear normal gradient profile.

**Solvable nonlinear comparison.** For F = U(R) + c √(1+λX),
λ > 0 and c ≠ 0, put d² = λ/(1+λY) and
b = dP/(1+√(1+d²P²)). Then κ = 1/(1+d²s²). Integration gives

    W(t) = 4 b² t / [d²(1−b² t)²]
         = (4/d²) Σ_{j≥1} j b^{2j} t^j.                            (14)

For finite P, b < 1. There is a second, finite-q construction
independent of the hodograph ODE. Use the higher-order Enneper
parametrization [15] with the power continued to q−1. In units L = 1
parametrize a graph by

    x¹ + i x² = ζ − b² conjugate(ζ^{2q−1})/(2q−1),
    d u = 2 b Re(ζ^q)/q,                                           (15)

where d is the positive square root of d² and d u denotes d times u. Its three coordinates are harmonic
and their complex derivatives have sum of squares zero. Indeed
the two horizontal derivatives have sum of squares −b² ζ^{2q−2}
and the vertical one has square b² ζ^{2q−2}. The graph is conformal,
with nonzero horizontal Jacobian for b |ζ|^ε < 1. Taking its
area variation gives precisely (5), the minimal graph equation for
height d times u. Its slope is 2 b |ζ|^ε/(1−b² |ζ|^{2ε}).
In the limit |ζ|^{2ε} and t agree since the two radii have bounded
positive ratio on compact regular patches. This recovers (14).

## 7. Entropy and shape

Use the quotient variation of [1] and [2, Eqs. (2.13)–(2.14)].
For clarity the hypotheses allowing its use here can be checked
directly at the inner tube. At fixed q > 1 the field gradients are
bounded, the surface has a well-defined metric and χ has a constant
normal limit. Use angular coordinate θ̂ = qθ with period 2π. The leading
metric is dr² + r² dθ̂²/q² + h. In the multiplier action the scalar
flux is proportional to F_X ∇φ δφ. It gives zero on a shrinking tube
because its measure is O(r). The same is true in the metric action
for F_X ∇R δR after one integration by parts. This uses the variation
along the replica family with bounded δR up to logarithms, rather than
an arbitrary off-shell smoothing. Terms involving ∇χ times a bounded
orthonormal metric variation likewise vanish. Derivatives of subleading
metric variations give at most terms vanishing after multiplication
by r. The only surviving gravitational boundary current is the leading
angular variation multiplied by χ₀.

Explicitly, for a covariant metric variation k the Einstein current
is ∇ν k^{μν} − ∇^μ tr k with indices raised after variation. Per unit
change of q, k_{θ̂θ̂} = −2r²/q³ gives radial component 2/(qr) at leading
order. The inner outward normal is −∂ᵣ, and the Euclidean action has
a minus sign. Integration gives ∫√h χ₀/(4G q²) for the derivative
of the action per sheet. Taking q down to 1 gives (3). This order
of limits uses exactly the assumed replica variation. Equivalently
the Einstein-frame metric χ^{2/(D−2)} g has induced area density √h χ.
The auxiliary representation and the absence of an additional surface
term explain why nontrivial constituent splits can coexist with this
simple entropy.

At fixed ambient geometry the variation under displacement fᵃ is
δ(√h χ) = √h (χ Kₐ + ∂ₐχ) fᵃ. This gives precisely the two equations
from (6), including their relative sign. No independent equivalence
with global saddle selection is claimed.

## 8. Backreaction through degree zero on a transverse patch

Here is an explicit local compatibility check beyond the singular
equations. It solves (4) in its coupled variables through degree zero
at finite q, without solving for a full replicated metric. Work with
D = 4 and F = R + 2 − X − X² in fixed length units. There are two
flat translation directions y. Introduce ψ = log χ and ḡ = χ g.
The conformal transformation of the multiplier action, up to a
divergence used only for the equations, gives

    R̄ − c |∇̄ψ|² + V(ψ,φ,W),    c = 3/2,
    V = exp(−2ψ) [F(φ,exp(ψ)W) − exp(ψ) φ],    W = |∇̄φ|².

Direct variation gives the equivalent system

    Ric̄ = c dψ ⊗ dψ − V_W dφ ⊗ dφ + ḡ (V_W W−V)/2,
    Δ̄ψ = −V_ψ/(2c),       div̄(V_W ∇̄φ) = V_φ/2.

Take the metric exp(2Ω) dx² + exp(2B) dy² on the two transverse
and two tangential directions, where each square denotes a flat
two-plane. Take Ω, B, ψ to start at degree two and
φ = φ₀ + u with constant φ₀ and zero degree-two term. Here u is (8)
for Y = 0. All quantities on the right of the following equations
are evaluated at ψ = 0, φ = φ₀ and W = |p|², p = ∇⊥u. Put
A = V_W and M = (A W−V)/2. At these arguments V_φ = 0 and
V_W is independent of φ. Thus (5) solves the φ equation through
degree zero. Multiplication by a degree-two perturbation before one
derivative of a degree-zero flux can first contribute at degree one.

At degree zero the tangential Ricci component is −Δ⊥B times the
identity and the transverse Ricci tensor is −I Δ⊥Ω − 2 Hess⊥ B.
The equations are solved by

    Hess⊥ B = [A p ⊗ p − (A W−V/2) I]/2,
    Δ⊥Ω = A W/2,                  Δ⊥ψ = −V_ψ/3.                     (16)

The trace of the first expression is −M. Its divergence is the
gradient of its trace, since div⊥(A p) = 0 and
A (p·∇⊥) p = ∇⊥V/2. In two dimensions those two divergence identities
are exactly the two curl conditions for a symmetric matrix to be
a Hessian. One can integrate twice from zero along rays with zero
affine data. The matrix is bounded at fixed q and equivariant under
the cone identification, so this prescription descends to the
quotient. More explicitly for that matrix S the potential is
∫[0 to 1] (1−v) xᵀ S(vx) x dv. The identities permit differentiation
under the integral, or one may integrate each homogeneous component.

For the two Poisson equations, the invariant sources are functions of
W alone and have convergent local expansions in r^{2ε} with angular
modes exp(ikqθ). Divide each coefficient at index j by
(2+jε)²−k²q² and multiply its radial term by r². The only possible
identity resonance is j = 2, |k| = 2, absent because the leading
coefficient of W at index 2 is angle independent. This constructs
degree-two jets at generic q. For an actual convergent local series
at fixed q one may, for example, take q = 1 + √2/n with sufficiently
large integer n. The denominators away from zero are bounded below
by an inverse polynomial in j+|k|. To see this, multiply each linear
factor by n, take the product with its algebraic conjugate and use
the nonzero integer norm. The angular coefficients have exponential
decay locally by the analytic inverse in §4, so these divisors preserve
convergence on a smaller patch. At integer q smooth local Poisson
solutions also follow by integrating smooth Taylor monomials on the
cover and averaging over the rotation group.

This construction tests the trace-free as well as the trace equations.
It neither controls matching of every higher jet uniformly as q tends to
one, nor proves that the finite-order auxiliary solution already solves
the eliminated sixth-order metric equation at all regular orders.

## 9. A local metric solution with nonzero mean curvature

Use the same polynomial F as in §8. It admits the constant-curvature
vacuum R = −4, although the following local example uses varying R.
In q = 1 geometry take

    g = dx² + exp(2B(x)) (dz² + dy₁² + dy₂²),     H = B′,
    E = {x = z = 0}.

The initial data at x = 0 are

    B = 0,    H = 1/2,    φ = −27/2,    φ′ = 1,
    χ = 1/2,  χ′ = −1/2.

With a = −1−2(φ′)², solve the scalar constraint, scalar equation
and one tangential metric equation as the analytic ODE system

    H′ = −φ/6 − 2 H²,
    (−1−6(φ′)²) φ″ = (1−χ)/2 − 3H a φ′,
    χ″ = F/2 + χ(H′+3H²) − 2H χ′.                                  (17)

Indeed R = −6H′−12H², Ric_xx = −3(H′+H²) and the other diagonal
Ricci entries in an orthonormal frame equal −H′−3H². The remaining
xx equation is

    χ (φ/2 + 3H²) − F/2 + 3H χ′ + a (φ′)² = 0.

Substitution verifies the constraint at zero. It propagates since
the divergence of the metric equation vanishes upon imposing the
two scalar equations by diffeomorphism invariance. Explicitly,
E_xx′ + 3H(E_xx − exp(−2B) E_zz) = 0. Mixed components vanish by
symmetry. Analytic ODE existence and the nonzero divisor in (17)
give an actual local solution, and elimination in (4) returns the
original metric theory.

The kinetic factor has |a| ≥ 1 and κ ≥ 1 on the whole nonnegative
gradient axis. The square-root case in §6 has |a| and κ strictly
positive on every compact interval for λ > 0 and c ≠ 0. Thus both
examples satisfy the gradient ellipticity requirement for bounded
profiles. Positivity of χ is a separate geometric restriction.

At the displayed point H′ = 7/4, φ″ = −19/28 and χ″ = −5.
The surface has K_x = 1 and K_z = 0. Thus the area alone is not
stationary, but (3) holds in both directions. Here P = 1, Y = 0,
κ(s) = (1+6s²)/(1+2s²). The unsplit normal Hessian trace is
φ″ + H φ′ = −5/28, whereas (12) requires −1/4 on a matching replica
branch. The two differ despite continuity of χ. The example supplies
local unsplit data satisfying the equations. It is not a construction
of an asymptotically AdS replica family or a proof of a boundary dual.

## 10. Context, limitations and references

The problem's review reference [5] gives background. The anomaly
prescription of [6] concerns algebraic Riemann contractions. Miao and
Guo [7] discuss curvature derivatives, including cases of zero extrinsic
curvature, and flag the splitting question. The two cubic choices of
[8], the Einstein splitting used perturbatively in [9], and the test
using stress-tensor data in [10] do not supply the kinetic equation
(5). The result above makes no selection between cubic prescriptions
outside its domain. Field redefinitions [11] and coupling expansions
with matter [12] provide useful comparisons. The brane-world approach
of [13] addresses a different class of effective actions. In particular
the nontrivial terms in (11) here arise from curvature gradients in
the bulk theory itself.

The method assumes separated degrees and regular matching with
ellipticity on the entire actual gradient range,
which exclude singular-gradient branches, degeneracy of the principal
symbol and unsuppressed logarithmic terms. The calculation determines
the normal gradient profile, the contractions (11), (12), the combined
Wald coefficient and the local shape equation. It leaves other jets
and global continuation open. An off-shell assignment of (11) at a
nonstationary surface is unnecessary. Equation (3) is evaluated as
a functional of general candidate surfaces in the q = 1 geometry,
and the splitting identities are required on a replica branch.

The mathematical comparisons [14,15] are for attribution of established
methods. Equations (7)–(10) and the graph check (15) were derived above
so the reader need not invoke a theorem about a different elliptic
operator or about global minimal surfaces.

- [0] [Physics Commons, PC-10686. Official statement, expert review, settled cases and sources](https://openrsi.foundation/openrsi-physics/commons/p/PC-010686/)
- [1] [Lewkowycz and Maldacena, Generalized gravitational entropy](https://arxiv.org/abs/1304.4926)
- [2] [Dong and Lewkowycz, Entropy, Extremality, Euclidean Variations, and the Equations of Motion, §2.3 and Appendix A](https://arxiv.org/pdf/1705.08453)
- [3] [Naruko, Yoshida and Mukohyama, Gravitational scalar-tensor theory, §II](https://arxiv.org/pdf/1512.06977)
- [4] [Kastikainen and Svesko, Cornering gravitational entropy, §§1–2](https://arxiv.org/pdf/2312.13357)
- [5] [Rangamani and Takayanagi, Holographic Entanglement Entropy](https://arxiv.org/abs/1609.01287)
- [6] [Dong, Holographic Entanglement Entropy for General Higher Derivative Gravity](https://arxiv.org/abs/1310.5713)
- [7] [Miao and Guo, Holographic Entanglement Entropy for the Most General Higher Derivative Gravity](https://arxiv.org/abs/1411.5579)
- [8] [Cáceres, Castillo Vásquez and Vilar López, Entanglement entropy in cubic gravitational theories](https://arxiv.org/abs/2009.11595)
- [9] [Bueno, Camps and Vilar López, Holographic entanglement entropy for perturbative higher-curvature gravities](https://arxiv.org/abs/2012.14033)
- [10] [Anastasiou, Araya, Argandoña and Olea, CFT correlators from shape deformations in Cubic Curvature Gravity](https://arxiv.org/abs/2208.00093)
- [11] [Mohammadi Mozaffar et al., Holographic Entanglement Entropy, Field Redefinition Invariance and Higher Derivative Gravity Theories](https://arxiv.org/abs/1603.05713)
- [12] [Dong et al., Holographic entanglement from the UV to the IR, §3.2](https://arxiv.org/pdf/2308.07952)
- [13] [Miao and Xie, Holographic Entanglement Entropy for Brane-World Higher Derivative Gravity](https://arxiv.org/abs/2410.18314)
- [14] [Lindqvist, Notes on the p-Laplace equation, §7](https://lqvist.folk.ntnu.no/p-laplace.pdf)
- [15] [Minimal Surfaces, Higher Order Enneper Surfaces, Weierstrass data](https://minimalsurfaces.blog/home/repository/symmetrizations/higher-order-enneper-surfaces/)
