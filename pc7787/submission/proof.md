# A protected perturbation of the conserved current

## Statement and scope

Consider the proposed Jentsch–Lee (JL) scaling of the **physical** density
fluctuation $r$ and perpendicular momentum $u$ in the ordered phase. The
unit of parallel distance grows as $b^\zeta$, that of perpendicular distance
as $b$, the time unit as $b^z$, and both field units as $b^\chi$. We use
[JL, main text (1)–(2), supplement (66)–(70)](https://arxiv.org/pdf/2402.01316v1).
In particular we keep the coefficient of $\partial_t r$ equal to one.

**Result.** In the tangent flow obtained by restoring a longitudinal
current $c r^2+F(u)$, the coefficient of $\partial_x r^2$ in continuity
is multiplied by exactly $b^{z+\chi-\zeta}$, with no shell correction. Here and below a tangent coefficient is the
derivative of a coupling with respect to the strength of the restoration.
The result allows concurrent perturbations of the momentum equation,
including nonlinear pressure and terms induced by eliminating the
parallel momentum. Precise hypotheses and a geometric completion follow
below. At the proposed scaling the multiplier is

$$
 b^{(d-1)/40}
 =
 \begin{cases}
 b^{1/40}&d=2,\\
 b^{1/20}&d=3 .
 \end{cases}
$$

Thus this scaling fails a linear attraction test in the enlarged
space of couplings in **both** dimensions. There is a growing quotient
of the tangent flow. We do not require the bare monomial by itself to
be a right eigenvector. We give an independent test in terms of a
density harmonic for which the same growth occurs pathwise.

The conclusion concerns the proposed normalization and infinitesimal
perturbations. It assumes neither existence of a continuum fixed point
nor that the published truncation is exact. [The separate calculation](reduced.md)
resolves a stability test *within* the reduced limiting equations in
three dimensions and a projection issue in two.

## 1. Which perturbation is being tested?

Write $x$ along the order, $y$ in its orthogonal complement, and
$g=(g_0+w,u)$ for momentum density. The exact continuity equation is

$$
 \partial_t r+\nabla_y\cdot u+\partial_x w=0.
$$

In the dry flock there is no second conservation law for total
momentum. The reduced model sets $w=0$ and keeps only linear dependence
on $r$ in the transverse equation. In units with the bare kinetic
coefficient divided out this has the form

$$
 \partial_t u+\mathcal A[u]+\kappa\nabla_y r=f,\qquad \kappa>0.
$$

Here $\mathcal A$ includes advection along $x$, transverse quadratic
advection, diffusion and the allowed momentum self-interactions in
[JL, supplement (2), (6)](https://arxiv.org/pdf/2402.01316v1#page=7).
We keep the additive Gaussian forcing, with positive strength. The
argument works for any such $\mathcal A$ independent of $r$. Use bulk
Fourier modes or periodic boxes with fixed total particle number, as
appropriate to the homogeneous problem. No wall condition is imposed
by the problem. The zero mode of $r$ is removed. We retain the
nonconstant modes with zero transverse wave number.

The restoring force $-U(\rho,|g|)g$ in JL (4) can have a stable positive
root $G(r)=g_0+a r+c r^2+\cdots$ with freely variable $c$. For example,
$U=\alpha(|g|^2-G(r)^2)$ gives radial relaxation rate
$2\alpha G(r)^2>0$ for $\alpha>0$. On the forward ordered branch the
zero-derivative slaving law is

$$
 w=\sqrt{G(r)^2-|u|^2}-g_0
   =a r+c r^2-\frac{|u|^2}{2g_0}+O((|r|+|u|)^3).
$$

This follows from the norm constraint, even for infinite radial
relaxation rate. In particular $c$ and the geometric term are both
present without adding a source of particles. A constant change of
frame removes $a$ and shifts the momentum advection speed. One may
also take $a=0$ throughout.

In two dimensions [Chen et al., (IV.5), (IV.17), (IV.19e), (IV.20e)](https://arxiv.org/pdf/2503.17064v2)
already include this curvature as $w_2$, with $s_0=-w_2$ on their
right-hand side, and give its rescaling **plus unspecified graphs**.
Their $w_2$ multiplies a direction vector. The leading longitudinal
term agrees on changing from angle to transverse momentum. We use
their allowed current, without assuming any conservation law for the
angle. The point to prove is the fate of the graphs at the *reduced*
theory, where an exclusion of density interactions holds.

## 2. Shell identity

Take the derivative at $\epsilon=0$ of the following family of slow
equations. All terms shown on the left have the same sign convention
as continuity above.

$$
 \begin{aligned}
 E_r &=\partial_t r+\nabla_y\cdot u+
 \epsilon\{\partial_x[c r^2+F[u]+L[u]r]+\nabla_y\cdot J_y\},\\
 E_u &=\partial_t u+\mathcal A[u]+\kappa\nabla_y r+\epsilon B[r,u].
 \end{aligned}
$$

The equations are $E_r=0,\ E_u=f$. For the whole-momentum identity
take $J_y=0$, as in momentum variables, or let it have at most one
density field. $L$ and $F$ are independent of $r$. For the axial
projection below, $J_y$ can be arbitrary. The perturbation $B$ can
include arbitrary density powers. It can, for example, contain
$\nabla_y r^2$, $r\partial_xu$ and $u\partial_x r$ simultaneously.
A perturbation to the noise in the momentum equation alone is also
allowed, provided the fast law remains normalized and differentiable
at zero restoration. All arguments are to first order in the restoration, to all
orders in the reduced interactions.

Use a translation invariant Fourier cutoff and split spatial modes
into slow and fast sets, symmetric under sign reversal and the same for
all fields. We can first keep finitely many modes, a finite time interval,
fixed initial data and forward Itô steps. Products are projected Fourier
products without aliasing. Response fields $\hat r,\hat u$ multiply
$E_r,E_u$ in the dynamical action, with the usual quadratic
$\hat u$ noise term. With subscripts $<,>$ denoting the two sets, the
unperturbed action has the form

$$
 S_0=S_{\rm lin,<}+S_{\rm lin,>}+
       S_{\rm int}[u_<+u_>,\hat u_<+\hat u_>].
$$

All occurrences of $r,\hat r$ are in diagonal-in-wave-number
bilinears. In particular the **normalized** fast integration at given
slow fields is independent of $r_<,\hat r_<$. It still contains the
coupled fast density and momentum propagators. The first variation
of the effective action is the normalized fast average of the single
insertion $\partial_\epsilon S|_0$. This follows by differentiating
the logarithm of the shell integral. It also holds as a formal
identity of response vertices.

For a direct finite-cutoff interpretation, enforce fast continuity
step by step and evolve the fast momenta with their projected noises,
holding the slow history fixed. At zero slow response, the fast
constraints with a prescribed past have triangular Jacobian with
constant diagonal. The slow residuals enter through their Fourier
characteristic function, equal to one at zero slow response. Its
first derivative gives the mean slow residual. The unperturbed slow
density residual is deterministic given the slow fields. Varying the
normalized fast law against that constant gives zero. This proves the
one-response statement without requiring an absolutely integrable
response-field measure. Finite polynomial recursions with Gaussian
increments have all needed moments. Smooth functions of polynomial
growth with polynomially bounded derivatives work here as well.

Project onto one slow $\hat r$ and two slow $r$ fields. No insertion
in $E_u$ can supply the slow $\hat r$. Within $E_r$ the external
response must already be slow, and both density legs must come
from the insertion. In particular

$$
 \left\langle(r_<+r_>)^2\right\rangle_>
 =r_<^2+2r_<\langle r_>\rangle_>+\langle r_>^2\rangle_>.
$$

Only the first term survives two slow density derivatives. The
remaining averages can be nontrivial functions of slow momentum
and its response. The coefficient of the symmetrized vertex is
therefore exactly $2 i c (p_x+q_x)$, with Fourier derivative $i k_x$
and incoming density momenta $p,q$. This holds at **any** retained
external momenta with retained sum for the whole-momentum case.
For unrestricted $J_y$ it holds when $(p+q)_y=0$ by the divergence
factor. The same reasoning applies to a single elimination of the
union of all shells. It consequently controls feedback from all the
new vertices generated in intermediate steps.

One can equivalently use a quadratic, field-independent regulated
Legendre transform at fixed mean fields. The unperturbed dependence
on $r,\hat r$ is bilinear, so shifts of these fields are compensated
by linear source shifts. Connected fluctuations at fixed other mean
fields are independent of the two means. In the density response
equation the regulator contribution cancels by subtraction, leaving
the mean of $E_r$. Its variation again gives the identity above.
The Wilson argument alone suffices.

## 3. Exponent and mixing

After restoring the cutoff, divide by the coefficient of
$\partial_t r$. The ratio of the nonlinear term's scale to that
kinetic scale is $b^{2\chi-\zeta}/b^{\chi-z}$. First-order changes
of normalization cannot multiply a nonzero background curvature
because the latter vanishes. In particular the large **linear**
sound and advection parameters of JL have not been used to divide
away the perturbation.

More generally, in a current whose highest density power is a
pure $c_p r^p$ with $p\ge2$, and all other longitudinal terms of
lower density degree, the same top coefficient has exponent

$$
 y_p=z+(p-1)\chi-\zeta
     =\frac{(d-1)(1-13(p-2))}{40}.
$$

The bound is sharp on that projection. Higher powers have negative
top exponents but can feed lower powers. For a pure transverse
pressure insertion $\hat u\cdot\nabla_y r^2$ the two density legs
also exhaust the insertion. Its response must be slow by momentum
conservation when their sum is slow. With the JL choice of zero
kinetic anomalous dimension $\eta_\gamma$ for momentum, the
corresponding exponent for this insertion alone is $z+\chi-1=0$. This says nothing
about nonlinear marginal flow or mixing from vertices with two
density legs **and** extra fields.

For precision, at a fixed rescaled reduced theory let $T_b$ be the
linearized shell map and $\Pi$ extract the normalized axial quadratic
coefficient. For a perturbation $v$ above, simultaneous elimination
gives $\Pi T_b^n v=b^{ny_2}\Pi v$ for every $n$. This also gives a
left eigenfunctional on the invariant linear span of its iterates.
In any norm controlling that projection, the growth rate on this
span is at least $y_2$ per logarithmic scale. Even if the reduced
theory is described by a trajectory with diverging linear couplings,
the unrescaled identity holds at each cutoff. Power-law field and
time units as in JL give the same asymptotic exponent. There is no
assumption about exchange of limits in a loop integral here.

## 4. A completion and an observable

The quadratic slaving expansion by itself would leave a question
about tied higher terms in a rotation-covariant current. Here is an
explicit completion which avoids truncating the angular dependence.
Choose $a=0$, $c>0$, $G=g_0+c r^2$ and introduce a transverse chart
$u$ equal to perpendicular momentum at linear order. Put

$$
 F_0(u)=\frac{g_0|u|^2}{2g_0^2+|u|^2},\qquad
 j_x=G-F_0(u),\qquad
 j_y=u\sqrt{\frac{g_0(2G-F_0(u))}{2g_0^2+|u|^2}} .
$$

Then $|j|^2=G^2$ identically. The chart is smooth, real and locally
invertible at the ordered state, with $j_y=u+O(|u|^3+r^2|u|)$.
It parametrizes the forward ordered branch locally. Equivalently
start from the covariant vector $j=G n$, $|n|=1$, and solve
$F_0=G(1-n_x)$ for the radial coordinate of $u$ along $n_y$.
This recovers the stated chart. In two dimensions it is just a
coordinate choice for the direction in (IV.5). In three dimensions
the argument uses the same norm equation. A regular change of chart
can alter the momentum equation and the transverse current. Both
are allowed in the axial test.

Use the difference between this slaved current and $(g_0,u)$ as
the insertion, including the full $j_y-u$. Keep all accompanying
changes to the transverse dynamics in $B$. The longitudinal
difference $c r^2-F_0(u)$ satisfies the identity exactly. Here
$\epsilon$ multiplies the omitted terms to define a tangent at the
constrained JL model. The endpoint current is rotation covariant
in physical variables. Interpolation away from a model with a
frozen component need not itself be a family of fully isotropic
microscopic flocks. In particular this test provides an allowed
restoration direction, without claiming that every chart, every
slaving law or every microscopic path projects identically. A
regular infinitesimal transverse coordinate change at the reduced
point contributes a transverse divergence to continuity and cannot
cancel its axial projection.

There is a direct way to observe the coefficient. Use the same
initial transverse momentum, noise realization and baseline density
$r_*$ in three runs, adding $0,+A\cos(kx),-A\cos(kx)$ to $r_*$.
Take $k\ne0$ with $2k$ retained and periodic, and denote the half
sum of the two displaced runs minus the baseline by $\Delta_A$.
At zero restoration the histories of $u$ coincide in all three
runs, since the added profile has zero transverse gradient. Each
density difference stays equal to its initial profile even in a
nonlinear fluctuating background. Let $P_0$ average over $y$.

Differentiate continuity at zero restoration. The momentum
variation in the linear current disappears under $P_0$, and
$\Delta_A$ removes the $F,L$ terms and the cross term with $r_*$.
For fixed initial conditions in the chart this gives

$$
 \left.\partial_\epsilon\Delta_A P_0 r(x,t)\right|_0
   =-ct\,\partial_x(A^2\cos^2(kx))
   =c k t A^2\sin(2kx).
$$

The calculation is pathwise whenever the first variation exists,
including the finite Itô scheme. Alternatively a difference quotient
of the projected continuity equation only requires continuity of
the paths in the restoration parameter at zero. No unforced
or zero-noise solution is substituted for the reduced flock. A
constant change of frame can shift the phase but cannot generate
this second harmonic. A finite linear relaxation lag in the restored
longitudinal flux, $\tau\partial_t w+w=c r^2+F+Lr$ with matched
zero initial half-difference, replaces $t$ by
$t-\tau(1-e^{-t/\tau})$. Such a lag leaves the long-time exponent
unchanged. This is a specific fast-mode extension.

In particular, the axial calculation uses no density source and
does not integrate over the zero mode. It compares initial conditions
of identical total mass. The preceding shell identity also probes
couplings at nonzero transverse momenta in momentum variables.

Taking $A=A_0 b^\chi$, $k=k_0 b^{-\zeta}$ and $t=t_0 b^z$ in
commensurate boxes and dividing the harmonic by $b^\chi$ gives
the claimed multiplier. The order of operations matters. This is
a derivative at zero restoration followed by a large-scale limit.
It supplies a physical check on the vertex even though the
unperturbed axial density modes alone have no decay.

## 5. What remains open

This instability is against an infinitesimal longitudinal flux
curvature in the stated enlarged dynamics. It does not determine
the asymptotic density structure factor, the ultimate exponents at
fixed nonzero restoration, or the complete spectrum on the
zero-curvature subspace. Currents with coefficients of $r^2$ that
depend on other fluctuating fields can acquire genuine vertex
corrections. Establishing the basin of a fully rotation-invariant
microscopic flow with all such terms would require additional work.
The sign of the projected growth alone also cannot exclude a
different fixed point with some of the same exponents.
