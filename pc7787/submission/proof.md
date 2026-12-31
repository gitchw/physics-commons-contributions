# Longitudinal current curvature at the proposed Toner–Tu scaling

## Result and scope

We study an infinitesimal restoration of a quadratic term $c r^2$ in
the longitudinal particle current. Here $r$ is the physical density
fluctuation. With the coefficient of $\partial_t r$ held at one,
the **tree-level rescaling** of $c$ in the units proposed by
[Jentsch and Lee (JL), main text (1)–(2), supplement (66)–(70)](https://arxiv.org/pdf/2402.01316v1)
is $b^{z+\chi-\zeta}$. Its power is $1/40$ in two dimensions and
$1/20$ in three. Section 2 explains why a particular unrescaled
one-insertion projection keeps its bare coefficient. Section 3
shows why the tree power **does not decide stability**. The
sound and advection coefficients in these units both diverge
faster. The stability inference in the first version is withdrawn.

An explicit [second-order calculation](noise.md) with both internal
density lines at nonzero transverse wave numbers shows the role of
external momentum. For a Gaussian contraction with the JL propagators,
the coefficient of parallel wave number squared in the additional
density noise depends on $\bar c^2 v^2/K$ in a local expansion,
and on $\bar c^2 v/K$ at fixed nonzero transverse and parallel
wave numbers. Here $K=\bar\kappa_1$ and $v=|\bar\lambda_g|$.
These combinations have opposite scaling trends. This is a result
for one graph at zero external frequency.

A [separate calculation](reduced.md) treats a graph and a Jacobian
in the printed reduced equations with the current absent. It
places no constraint on the flow of $c$.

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
angle. The next section concerns a single vertex projection at the
reduced theory with no nonlinear density terms.

## 2. A single insertion before rescaling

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
at zero restoration. This section treats the first variation only.
It uses no expansion in the reduced momentum interactions.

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
union of all shells before rescaling. This argument isolates the
coefficient of one monomial in a constrained action. It gives no
bound on the effects of that monomial inside a correlation or
response function.

## 3. Tree-level rescaling at nonzero transverse wave number

Use the JL transverse cutoff $k$, parallel wave number unit
$k_{\parallel}=k\sqrt{\mu_\perp/\mu_x}$ and time unit
$\tau=\gamma/(\mu_\perp k^2)$. Let $U_{0}$ and $R_{0}$ be the
momentum and density units of JL supplemental (67), so that
$R_{0}/U_{0}=\sqrt{\gamma/\kappa_1}$. In this paragraph the dimensional
momentum equation has coefficients $\gamma,\lambda_g,\kappa_1$
before division by $\gamma$. For $r=R_{0} r'$ and $u=U_{0} u'$, divide
each equation by its time-derivative prefactor. The two off-diagonal
derivatives have equal coefficients,

$$
 \tau k U_{0}/R_{0}=\tau k\kappa_1 R_{0}/(\gamma U_{0})=\sqrt K,
 \qquad K=\frac{\kappa_1\gamma}{\mu_\perp^2 k^2}.
$$

The parallel coefficients are

$$
 v=\tau k_{\parallel}|\lambda_g|/\gamma
   =\frac{|\lambda_g|}{k\sqrt{\mu_\perp\mu_x}},
 \qquad \bar c=\tau k_{\parallel} R_{0} c .
$$

For completeness, with physical covariance $2D$ times the
space-time delta function, the rescaled momentum forcing has
strength $2D_{\rm s}$, where

$$
 D_{\rm s}=\frac{D k^{d-1} k_{\parallel}}{\tau(\mu_\perp k^2 U_{0})^2}
     =\frac1{S_{d-1}},\qquad
 U_{0}^2=\frac{k^{d-2}D S_{d-1}}{\gamma\sqrt{\mu_\perp\mu_x}} .
$$

Here $S_{d-1}$ is the sphere area factor of the supplement.
The Jacobian in the first expression converts the delta function.
This checks that the noise normalization introduces no extra power.

For a Fourier mode with $P$ the transverse wave vector and $Q$
the parallel wave number, keep $P\ne0$. Use a positive advection
coefficient, reflecting $x$ and hence also changing the sign of
$c$ if required. The dimensionless two-field part of
the JL inverse response, in the density and the momentum along $P$,
and the indicated restored term are

$$
 \begin{pmatrix}
 -i\omega&i\sqrt K\,|P|\\
 i\sqrt K\,|P|&-i\omega+m|P|^2+Q^2+i v Q
 \end{pmatrix}
 \binom{r'}{u'_L}
 +\binom{i\bar c Q\,[(r')^2]_{P,Q,\omega}}{0},
 \qquad m=\mu_\perp^L/\mu_\perp.
$$

The square denotes a convolution. Other nonlinearities and forcing
are suppressed in this display only. Its linear determinant is
$(-i\omega)(-i\omega+m|P|^2+Q^2+i vQ)+K|P|^2$.
The two large parameters thus enter the internal frequencies and
the weights with which density noise is transmitted.

Set $\delta=(d-1)/40$. JL propose
$\chi=-13\delta$, $z=1+13\delta$, $\zeta=1-\delta$ and equal
field exponents. Under their power laws, on increasing the
transverse length by $b$, the following factors result for fixed
dimensional $c$ and the proposed reduced scaling of the linear terms.

| Quantity | Power of $b$ | $d=2$ | $d=3$ |
|---|---|---|---|
| $\bar c$ relative to $\partial_t r$ | $z+\chi-\zeta=\delta$ | $1/40$ | $1/20$ |
| $\sqrt K$ in the two sound terms | $z-1=13\delta$ | $13/40$ | $13/20$ |
| $v$ in parallel advection | $z-\zeta=14\delta$ | $7/20$ | $7/10$ |
| $\bar c/\sqrt K$ | $-12\delta$ | $-3/10$ | $-3/5$ |
| $\bar c/v$ | $-13\delta$ | $-13/40$ | $-13/20$ |

In particular $v^{13}/K^7$ has zero power. JL use a limit at
diverging $v,K$ in main text (19)–(24). A component of a vertex
normalized to the kinetic term can increase while both ratios
in the last rows decrease. No fixed linearized map with a bounded
projection controlling the physically relevant corrections has
been constructed here. The tree power alone cannot determine how
a perturbation changes this limit.

For a direct example, [the noise note](noise.md) evaluates the
order-$\bar c^2$ connected Wick contraction of two residuals on
a finite transverse band. With $Q^2$ factored out, at zero frequency
the local coefficient scales as $b^{4\delta}$ under this substitution.
For fixed $0<|P|<1$ and fixed $Q\ne0$, the corresponding power
is $-10\delta$. The limits in external momentum and the large
linear parameters cannot be interchanged in this example. Neither
power incorporates the other graphs of the restored theory.

## 4. A slaved current and an axial identity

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
constant change of frame only shifts the phase of a harmonic. A finite linear relaxation lag in the restored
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
the tree-level factor in section 3. The derivative here is taken at
zero restoration **before** the large-scale limit. This is a special
$P=0$ test. For a modulation with $P\ne0$ the pressure gradient
changes the momentum history already at zero restoration, so the
three-run cancellation does not extend to such a modulation.

## 5. What remains open

We have a first-variation identity, its tree-level rescaling and
a calculation for one two-insertion contraction. The large linear
parameters enter differently in different momentum regimes. To
determine stability would require control of the interacting density
and momentum response, including feedback and mixing of the restored
couplings. The results here do not determine attraction or repulsion
in either dimension, the asymptotic structure factor, or the
universality class of a generic number-conserving flock.
