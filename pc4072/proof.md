# From the trapped spectrum to the imaginary axis

## 1. Result and scope

Write n = (p,q), N = p+q, M = p m↑ + q m↓, α = m↑/m↓, β = 1/(k_B T),
t = βℏω and D(t) = [2 sinh(t/2)]⁻³. Both species see the same frequency.
Take separate Fermi statistics and infinite scattering length. Use the
scale-invariant contact realization with the regular many-body radial
branch, including the no-log branch at zero, and the **irregular** unitary
s wave for a single unlike pair. See [Castin, (17)–(23), (28)–(33) and
note 20](https://comptes-rendus.academie-sciences.fr/physique/item/10.5802/crphys.244.pdf).
The two laws used below are the contact condition at each isolated plane
and Friedrichs closure away from multiple contacts, detailed in §2. We assume noncollapse at each
suborder through n, equivalently nonnegativity on the flat contact cores
below. We do not determine mass thresholds. All assertions are at fixed
order. The pressure coefficient is the thermodynamic limit of the
coefficient in the log grand partition function per volume, in the stated
units. No convergence of the infinite fugacity series is needed.

**Theorem 1 (any finite order).** For positive masses and the preceding
stable model, the Dirichlet cube coefficients exist in the limit. If
Z_n(t) are trapped canonical partition functions and

    B_n(t) = [z^n] log(Σ_m Z_m(t) z^m) / D(t),    Z_0 = 1,

then B_n extends analytically and evenly through t = 0 and

    b_n = (M/m̄)^(3/2) B_n(0).                                      (1)

For mixed n with N ≥ 3 form the signed angular spectrum in §6 by removing
the graded ideal assembly of *proper* packets from the full spectrum.
It uses the zero-energy exponents and their multiplicities at n and
below. Its heat trace K_n(u) is O(exp(−c/u)) at zero. Its relative
spectral determinant L_n(s), defined in §7, is even and meromorphic
with only real divisor. For g_n(S) = d log L_n(iS)/dS,

    B_n(t) = ∫_ℝ sin(tS) g_n(S) dS / (4π sinh t) + C_n(t),           (2)
    B_n(0) = ∫_ℝ S g_n(S) dS / (4π) + C_n(0).                       (3)

The total density decays exponentially at infinity. A threshold zero
can give a 1/S pole, handled explicitly below. C is the exchange of
identical proper packets, given by (11) below. In particular C₃₁ = 0,
C₂₂(0) = 1/32. Equations (1)–(3) give a spectral version and a criterion
for the proposed formula. Section 10 proves uniqueness in a finite-order class for this divisor.

**Theorem 2 (identification with the actual fourth-order kernels).** Use
[Chen, #6366](https://github.com/OpenRSI-Foundation/physics-commons/issues/6366)
at its [fixed revision](https://github.com/Schuture/physics-commons-solutions/tree/2d6d318084463b13ce49a2b95f8db9cc31c66cdf/PC-90799-virial4).
For 3+1 with 0 < α ≤ 9/2, 1+3 with 0 < 1/α ≤ 9/2, and 2+2 with
5/68 < α < 68/5, g_n equals almost everywhere the degeneracy-weighted
sum of the cutoff logarithmic derivatives of Endo and Castin. Thus (1)
and (3) hold with **their** imaginary-axis density, with an absolutely
integrable first moment of the summed density. This also gives its
meromorphic representative. There is no further cut or discrete term in
this observable. No assertion about separate channel continuations or
absolute summation of their individual first moments is required.

Chen proved the nonzero-frequency trapped identities on those intervals.
The separate trap-to-homogeneous issue is also flagged under “Beyond”
in [Ma’s proposal #5275](https://github.com/OpenRSI-Foundation/physics-commons/issues/5275).
The new steps are the homogeneous limit, the relative angular heat
cancellation and normalized continuation, and the identification and
first moment for the sum. Beyond these identifications (in particular
N ≥ 5) equality to an independently regularized Skorniakov–Ter-Martirosian
(STM) determinant is left open. Castin (21) leaves the general function
formal. Theorem 1 specifies exactly which spectral determinant the
calculation controls. It does not infer an STM normalization from roots.

## 2. Contact form, locality and tensor products

Use mass-scaled Cartesian coordinates x_i = √(2m_i/ℏ²) r_i, so the
kinetic energy is −Δ. The trap is (ℏω)² |x|²/4. Translation of the
center C corresponds to X = √(2M/ℏ²) C, orthogonal to internal
coordinates y of dimension d = 3(N−1). Thus |y|² = 2MR²/ℏ² with
Castin's hyperradius. Use the Euclidean volume in these variables,
transforming wave functions unitarily. An unlike contact plane has
orthogonal normal w of dimension three and tangential coordinates h.

Use compactly supported functions away from simultaneous contacts,
smooth off the planes, locally a(x)/|w| near each plane with smooth
numerator, and project onto the required antisymmetry. The energy Q is
the finite part of the gradient integral. Exclude |w| ≤ ε at each plane
and subtract 4π/ε times the integral of |a(h,0)|² there. For a function
supported in a one-plane chart,

    Q(a/|w|) = ∫ |∇a|² / |w|² dx.                                  (4)

Indeed integrate the cross term using Δ(1/|w|) = 0 away from zero.
The remaining boundary average of |a|² differs from its central value
by O(ε²). Smooth regular functions near a plane enter the completion by
cutting them off within distance ε, at O(ε) squared H¹ cost on bounded
smooth pieces. In (4) one may replace the numerator near the plane by
a(h,0) using a shrinking cutoff with the same O(ε) error. Thus the form
is generated by the smaller core of exact A(h)/|w| near a plane plus
smooth pieces away from all planes. On this core Q is the form of
the symmetric operator −Δ off the planes by Green's formula. In
particular the semibounded form is closable by Friedrichs' construction.
The enlargement in (4) has the same closure by the chart approximation
and polarization (the finite-part integrals converge for the mixed
terms as well, by (4) with smooth cutoffs). Homogeneous scaling makes
any negative core value unbounded below. Throughout we take the closure
from this core, also for Dirichlet restrictions to open regions.

For smooth real invariant multipliers J_b with Σ J_b² = 1 and bounded
gradients, expansion before subtraction gives

    Σ Q(J_b f) = Q(f) + ∫ Σ |∇J_b|² |f|².                            (5)

By nonnegativity this extends to the form domain. A bounded smooth
Lipschitz multiplier can first be divided by twice its sup norm and
completed to a two-element partition using the square root. This proves
boundedness on the form domain. Cutoffs supported inside a chart
therefore map to its Dirichlet domain by core approximation. This is
the localization identity used here. For an earlier impurity version
see [Moser and Seiringer, Prop. 3.1](https://arxiv.org/pdf/1807.00739).

Two facts about this closure will be useful.

* On an open region where particles are confined to two disjoint
  spatial opens with fixed occupation numbers and positive gap, the
  Dirichlet operator is the tensor sum of the two group operators.
  In the antisymmetric space, restriction to one assignment of labels
  followed by multiplication by the square root of the number of
  assignments is unitary. The inverse is signed extension to disjoint
  copies. This gives no extra degeneracy.
* The center separates as a free three-dimensional factor. Rotating
  coordinates, all planes are products with this factor. Smooth
  separated functions are a core by smooth tensor approximation on
  compact charts. This works also with the trap, whose potential adds.

Here are details for the first fact. In the chosen assignment there
are no crossing contact planes. On a compact product patch with at
most one plane met, tensor sums approximate the smooth numerator and
its first derivatives (extend with cutoffs and take Fourier series
on a larger rectangle). Equation (4), or ordinary H¹ off the planes,
gives form convergence. Use a finite partition into such rectangles
on the core support, then antisymmetrize within groups. In the other
direction products of group cores may meet two planes. Near that set
the singular product has numerator a and denominator r₁ r₂, with
r_j the two disjoint normal lengths. In the tensor form the energy
there is the integral of |∇a|² with weight (r₁r₂)⁻² by applying (4)
in each factor. This holds first for separated numerators, then for
smooth compact numerators by the same approximation. Cut out
ρ = √(r₁²+r₂²) ≤ ε², let the cutoff rise to one at ε with derivative
bounded by 2/(ρ |log ε|). The radial measure after weighting is a
constant times dr₁ dr₂. Thus the added squared gradient costs
O(1/|log ε|), while the other errors vanish by absolute continuity.
A finite chart partition and symmetrization give the claimed density.
The argument uses a product of two groups at a time. It also covers
a plane at which the numerator vanishes. This step prevents imposing
an artificial extra condition at a double pair.

## 3. Counting and the harmonic heat kernel

We give the estimates behind the limiting procedure. They require no
Weyl asymptotics. Nonnegativity of the flat core passes to the internal
one by using arbitrarily broad normalized center factors. For N ≥ 3
the internal origin is excluded on the mixed core since all contacts
meet there. In a pure sector it can be excised at vanishing H¹ cost.
Put r = |y| and write an internal function as r^(-(d−2)/2) F(r,Ω).
Its squared norm uses r dr dΩ. The energy on annuli is

    ∫₀^∞ [‖∂r F‖² r + A[F(r)]/r] dr,     A = −Δ_Ω + (d−2)²/4,      (6)

with the corresponding angular finite part and separate antisymmetry.
Here and below A denotes also the associated form. For a plane the
angular normal length is |w|/r. At fixed r the removed radius is ε/r,
so after multiplication by dr/r the angular subtraction is exactly
the Cartesian one. In fact the plane volume in the radial variable
is r^(d−4)dr times its angular volume, and the Cartesian residue is
r^(1−(d−2)/2) times the angular residue. The smooth spherical measure
in these normal coordinates has even Jacobian at zero. The radial
integration by parts giving the shift in (6) is on compact annuli
and its first derivatives have integrable square there. Finite tensor
sums of radial tests and angular core functions are dense on annuli,
by the numerator approximation of §2 in polar charts.

The angular form is nonnegative by taking a radial test arbitrarily
wide in log r in (6), and closable by multiplying an angular Cauchy
sequence by one fixed radial test and using flat closability. Formula
(6) thus takes the closure of the separated form on the punctured
cone. The same construction with a compactly supported center function
justifies internal closability. At N = 2 the free modes have exponents
ℓ+1/2, with the required parity for identical particles. For an unlike
pair, (4) in the s wave gives the half-line Neumann form on r times
the wave function, replacing +1/2 by −1/2. Other partial waves keep
the free form, since their numerator vanishes at zero and smooth
cutoff approximation applies.

We prove by induction polynomial counting of trapped levels at unit
frequency, including compactness. The one-particle oscillator and the
two-particle radial problems start the induction. For the angular
form at order N multiply by a fixed normalized radial test in 1 < r < 2
and a fixed normalized compact center test. This gives an isometry
into a compact shell with energy bounded above by c₁ A + c₂. At every
configuration there are at least two distinct sites. Choose two
separated bounded spatial opens covering the sites in nonempty groups.
Small neighborhoods of the unordered configurations with these
occupations give a finite cover of the compact shell. Take a smooth
invariant square partition subordinate to the cover on the shell
(average nonnegative bumps over permutations and normalize in ℓ²).
By (5) the pieces give an isometry into a finite direct sum of products
of lower-order systems with energy at most c₁ A + c₃, even after adding
the unit traps since the shell is bounded. Use extension by zero into
the unrestricted lower-order trapped forms. By induction the target
has compact form embedding and polynomial counting. The isometry
and min-max principle give the same properties for A. This proves
the angular step without presupposing compactness at the collision
strata.

For A eigenvalue s² take s ≥ 0. The Friedrichs radial oscillator in
(6) at frequency one has energies 1+s+2j, j ≥ 0. Direct substitution
of r^s exp(−r²/4) times a polynomial in r²/2 gives the Laguerre
equation of degree j and parameter s. These solutions belong to the
form domain by cutoff at zero (a logarithmic cutoff as in §2 for
s = 0). Integration against the core gives the eigenvalue equation.
Completeness follows by polynomial density with weight x^s exp(−x)
on the half-line, for example by uniqueness of the Laplace transform
of a function orthogonal to all powers. The same energies with
s = −1/2 on the Neumann pair follow from the even one-dimensional
oscillator. Thus tensoring with the center oscillator gives the
polynomial count needed for the induction. The construction also
explains the noncollapse hypothesis in angular terms. Inductively a
negative angular value would give an imaginary exponent and collapse
by (6), and nonnegative angular forms suffice. No extension parameter
is inserted at a many-body collision.

In the scaled coordinates let H be the full flat operator and set
η = ℏω > 0. For β > 0 put a = (η/4) tanh(t/2), b = sinh(t)/η.
For the unrestricted space we have the lens identity

    exp[−β(H + η² |x|²/4)] = exp(−a|x|²) exp(−bH) exp(−a|x|²).      (7)

For clarity, the radial flat kernel with measure r' dr' is

    exp[−(r²+r'²)/(4b)] I_s(rr'/(2b)) / (2b).

Here I_s(z) = Σ_{j≥0} (z/2)^(2j+s)/(j! Γ(j+s+1)). One verification
avoiding a kernel limit is to apply it to r'^s exp(−h r'²), h > 0.
Termwise integration gives r^s (1+4bh)^(-1−s) exp[−h r²/(1+4bh)].
This solves the flat heat equation with the given initial datum by
direct differentiation and the same boundary conditions. The data
span a dense set by Laplace uniqueness. Inserting the two Gaussians
in (7) gives on these data the same prefactor with h replaced by h+a
and exponent coefficient a+(h+a)/(1+4b(h+a)). Calling that coefficient
v and the prefactor P, one gets v' = η²/4 − 4v² and
P'/P = −4(1+s)v with derivatives in β. These are exactly the trapped
heat equation and P(0) = 1, v(0) = h. For the center the same check
uses ordinary Gaussian convolution. This proves (7), including the
pair branch, by density and the orthogonal sum. Chen also uses a
lens identity for the four-body systems (proof guide §2).

## 4. A local trace bound and cancellation in the logarithm

This section proves the decay needed to remove the trap. Fix flat heat
time 1 (general time follows by scaling). We work on unordered
configurations within each species with the quotient mass-scaled
Euclidean metric, equivalently on antisymmetric functions. Write μ_m
for the diagonal trace measure of exp(−H_m) on this space, in a cube
with Dirichlet boundary or in all space. For a set U its mass is the
trace of the compression by 1_U. In bounded domains this is a positive
measure by spectral expansion. We explain the infinite volume definition
and uniform estimates, including near walls.

**Local comparison.** For configurations in a bounded patch, cutting
the physical domain down to a neighborhood with buffer R ≥ 1 changes
the compressed heat operator by at most a polynomial times exp(−cR²)
in trace norm. More precisely, suppose the physical sites under
consideration lie in a ball of radius κR about any one point, κ fixed,
and impose additional Dirichlet walls at distance at least δR from all
those sites, δ > 0 fixed. Original walls can remain arbitrarily close.
Then the bound is C exp(−cR²), uniformly over the original domain,
with constants allowed to depend on κ, δ, masses and order.

Here is a proof.

1. For a bounded smooth real invariant function φ, expansion as in
   (5) gives

       Re Q(e^φ f, e^(−φ) f) = Q(f) − ∫ |∇φ|² |f|².

   The heat equation and Gronwall therefore give
   ‖e^φ exp(−uH) e^(−φ)‖ ≤ exp(u‖∇φ‖∞²). Take a multiple of truncated
   distance to an invariant set, mollified in ambient coordinates
   invariantly, and optimize the multiple. This gives the
   Davies–Gaffney bound exp(−dist²/(4u)) between supports. The scalar
   proof of [Coulhon–Sikora, Theorem 3.4, pp. 11–13](https://arxiv.org/pdf/math/0609429)
   gives propagation speed at most one for cos(v√H). It applies to
   this subspace since it uses only scalar matrix elements between
   supported data, nonnegative self-adjointness and the bound just
   proved. No positivity of the wave functions is needed.
2. Until the wave reaches a new wall it agrees with the restricted
   wave. Indeed for smooth initial displacements supported away from
   contacts and the walls, with zero velocity, the full solution on
   any shorter time interval is supported inside the common region
   with positive buffer to the new walls. Multiplication by a fixed
   invariant cutoff there puts it in the restricted form domain by
   (5). Testing the full equation with the zero extensions of restricted
   form tests gives the same weak wave equation, which is unique by
   the spectral theorem. Approximation gives the compressed identity
   for L² data (use a slightly enlarged initial patch). Existing walls
   are shared. Passing from a physical buffer to configuration distance
   costs only fixed mass constants.
3. In a domain contained in a physical ball of radius L ≥ 1 the number
   of eigenvalues below E ≥ 0 is at most C(1+E+L²)^k. Indeed extend by
   zero, center the unit oscillator there and use §3 and min-max. In
   the Gaussian representation

       exp(−H) = (4π)^(-1/2) ∫ exp(−v²/4) cos(v√H) dv,

   insert a smooth even cutoff equal to one up to half the available
   propagation time and zero past that time. For a buffer proportional
   to R, the discarded multiplier at λ ≥ 0 is at most
   C_j exp(−cR²)(1+λ)^(-j) for every fixed j, by integrating by parts
   2j times in v for λ ≥ 1. The count above makes its trace norm
   O(exp(−c'R²)) for L = O(R) on choosing j large. The retained terms
   agree after compression.
4. For an arbitrarily large domain first intersect it with a ball of
   radius (κ+δ+2)R and compare successively to doubles of that ball.
   Newly imposed spherical walls have buffers proportional to the
   radii. The trace-norm errors sum to the stated bound, also for the
   domain with additional walls. The limits are the desired
   compressions by strong convergence under Dirichlet exhaustion
   (the union contains the compact core, so resolvent minimizers
   converge by form-norm projection). Inside the first ball apply
   step 3 to the extra walls. This proves the assertion and local
   trace class. Compressed trace norm controls total variation of the
   diagonal measures by duality with bounded multiplication operators.

Here and in the patch estimates below, diameter means the diameter
in physical three-space of the **union of all particle positions over
all configurations in the patch**. In particular a single configuration
can already have large diameter. On a patch of bounded diameter the
mass is uniformly bounded even at walls, by comparison with a fixed
larger ball. On patches of diameter O(R) it grows at most polynomially.

To keep all factorials, lift μ_m to ordered coordinates by uniformly
distributing it over the labelings and multiplying by m₁! m₂! for the two species
counts in m. Call this measure W_I for
a set I of labels of those colors, and put W_empty = 1. Equivalently,
integrate a test function by summing it over all labelings. For two
nonempty groups of labels A,B whose sites range over two separated
opens with gap proportional to R and total diameter O(R), the local
comparison and §2 imply on such a patch

    W_I = W_(I∩A) ⊗ W_(I∩B) + O_TV(exp(−cR²))                        (8)

for every subset I of the labels. Indeed enlarge the two opens by a
small fraction of the gap and keep just their union intersected with
the physical domain. In the occupation sector the trace measure is
the product for these restricted groups. For labeled tests supported
on the prescribed assignment, only labelings within each group
contribute, giving precisely the two factors. Apply local comparison
to both factors to remove the artificial walls. Polynomial losses
are absorbed by reducing c. This proof applies to arbitrary measurable
subpatches by the total variation estimate.

For the full set J of labels use the connected measure

    U_J = Σ_{partitions π of J} (−1)^(|π|−1) (|π|−1)! ⊗_{I∈π} W_I.

Its mass divided by p!q! is the coefficient in the log partition
function when the latter is finite, by expanding the logarithm.
Whenever (8) holds, U_J has variation O(exp(−cR²)) on that patch.
Indeed the exact products give zero, since the generating series in
commuting square-zero label variables then factors across A and B,
and no mixed term survives in its log. This is an identity of measures
by tensor products on disjoint label sets. The error terms obey the
same bound by the polynomial local estimates.

For explicit uniformity, tile physical space by unit cubes and fix
the first particle's tile. At maximum separation R ≫ 1 of tile
centers, join centers with distance less than R/(2N). There are at
least two components by the triangle inequality. One component and
its complement have separated tile neighborhoods as in (8). The
number of tile tuples up to distance R is polynomial, hence the
variation summed over separations ≥ R is O(exp(−c'R²)). This includes
Dirichlet domains of arbitrary size.

## 5. Removing the trap at fixed order

In all space at heat time 1 write, in orthogonal center and internal
coordinates,

    U_J/(p! q!) = (4π)^(-3/2) d³X dν_n(y).

Translation invariance gives this disintegration directly by uniqueness
of Haar measure applied to each bounded internal test. The signed
measure ν_n has ∫ exp(c |y|²) d|ν_n| < ∞ for some c > 0. Indeed for
X in a unit cube and internal radius in [R, R+1], the first particle
can occupy only polynomially many tiles, and maximum separation is
comparable to R at large R. Use §4. Dilation gives the time-β formula
with (4πβ)^(-3/2) and ν_n pushed forward by y ↦ √β y. Products over
blocks obey the same dilation since every particle is scaled once.

For the Dirichlet cube limit, first discard separations larger than a
fixed R. Per unit volume the discarded variation is exponentially
small uniformly for large cubes. At fixed R discard also first sites
within a fixed distance L ≫ R of the wall, at vanishing cost per volume
as the cube grows, by the uniform local mass bound. On the remaining
tiles §4 compares every factor to its infinite-space counterpart with
error per volume O_R(exp(−cL²)). Send the side to infinity, then L and
R to infinity. For the infinite-space measure the allowed center
volume for each fixed internal configuration divided by physical
volume tends to (2M/ℏ²)^(3/2) and is bounded by it. Thus the coefficient
per physical volume is (M/(2πβℏ²))^(3/2) ν_n(1), where ν_n(1) denotes
total signed mass. Multiplying by λ̄³ gives (M/m̄)^(3/2) ν_n(1).

In the trap, (7) multiplies every diagonal product measure at time b
by the **same** exp(−2a |x|²), since the sums of squares add. This
follows first on bounded patches by cyclicity of trace and then by
exhaustion. The center Gaussian integral is (8ab)^(-3/2) = D(t).
Since 2ab = (cosh t − 1)/2, division by D(t) yields

    B_n(t) = ∫ exp[−(cosh t − 1) |y|²/2] dν_n(y).                    (9)

This is even and holomorphic near zero by the Gaussian moment. This
proves (1), including the arbitrary reference mass. In particular a
factor proportional to a species' thermal volume must not be inserted
in the exchange term.

## 6. Which real spectrum is to be summed?

We now specify a relative angular spectrum in terms of levels, without
using an integral on the imaginary axis. Use dimensionless oscillator
energies E (in ℏω units). The character of a discrete multiset is
Σ_E a_E exp(−tE), with signed integer multiplicities allowed. Tensor
products add energies. For each nonempty composition n define a virtual
packet character T_n recursively. For one particle use its full
oscillator character. At each subsequent order take the full canonical
spectrum Z_n minus all assemblies of two or more previously constructed
packets of total composition n, with symmetric powers for even-size
packets and exterior powers for odd-size packets. Negative multiplicity
means division of generating functions. More explicitly, if a state
has weight w = z^m exp(−tE), multiplicity a and parity h = |m| mod 2,
its assembly factor is

    (1 − (−1)^h w)^(−(−1)^h a).

This counts each exchange once. A transposition of equal packets
exchanges m₁ up labels and m₂ down labels, hence the parity h. For
signed spectra this prescription is integral by the binomial theorem.
The product of all factors is Σ Z_n z^n by triangular construction.
It is an exact subtraction of ideal assemblies in the representation
ring, with no hypothesis that actual high-energy eigenvectors can be
individually assigned to packets. All manipulations at fixed order
are locally finite by §3. Pure higher packets vanish since the pure
gas already is the exterior assembly of singletons.

Define P_n = T_n / D. Taking the log of the product gives

    B_n(t) = P_n(t) + C_n(t),                                       (10)
    C_n(t) = Σ_{k|p, k|q, k≥2} (−1)^((k−1)N/k)
                  D(kt) P_(n/k)(kt) / [k D(t)].                     (11)

Here n is mixed. In particular C_n(0) replaces the ratio including 1/k
by 1/k⁴, with the displayed sign. This is the ideal exchange correction
for these recursively subtracted packets, not a sum of exchanges of
unsubtracted canonical gases. Even analyticity of P_n and C_n at 0
follows by induction from (9), since D(kt)/D(t) is even and regular
there. The single unlike pair has

    P₁₁(t) = [exp(−t/2) − exp(−3t/2)] / [1 − exp(−2t)]
            = 1/[2 cosh(t/2)]

by §3. Thus C₂₂(t) = 1/[32 cosh t cosh³(t/2)] and C₃₁ = 0, precisely
[Endo and Castin (2022), (4)–(5)](https://comptes-rendus.academie-sciences.fr/physique/item/10.5802/crphys.108.pdf).
For instance C₄₂(0) = −P₂₁(0)/16, reflecting the odd trimer, and
C₃₃(0) = P₁₁(0)/81.

Strip the total center and the radial ladder. The signed spectrum
of exponents σ is defined by

    F_n(t) = 2 sinh(t) P_n(t) = Σ_{σ≥0} d_σ exp(−σt).                (12)

This is a concrete prescription on **real levels**. From Z_n itself,
division by D and multiplication by 2 sinh t give exactly one copy of
each angular exponent by §3, with its multiplicity. Each reference
assembly is subjected to the same finite differences
exp(5t/2)(1−exp(−t))³(1−exp(−2t)). These are integer shifts with a
common offset. The assembly energies before this step are at least 3
since every packet energy is at least 3/2 by induction. Thus reference
exponents are strictly positive. No negative exponent remains for
mixed N ≥ 3. In particular d_0 counts genuine threshold modes. The pair
must be handled separately as above. The number of terms up to a
given exponent counted with absolute multiplicity has a polynomial
bound by the same induction and §3. Cancellations in this signed
spectrum are allowed. Specifying it uses only the zero-energy angular
problems at n and lower orders and the known oscillator degeneracies.

## 7. Heat cancellation, continuation and imaginary-axis integral

Suppress n and put

    K(u) = Σ d_σ exp(−uσ²),       W(v) = Σ d_σ cos(vσ).

The second sum is a tempered distribution by the absolute counting
bound. Its restriction to a neighborhood of zero is **zero**, including
any point-supported distributions there. Indeed W is the distributional
limit of Re F(ε+iv) as ε decreases to zero by testing against Schwartz
functions. But (9)–(12) continue F holomorphically and oddly through
zero with real Taylor coefficients. Hence on a smaller interval the
same limit is locally uniform and has zero real part. This is where
the thermodynamic localization estimate enters the spectral argument.

The Fourier transform of a Gaussian gives

    K(u) = ⟨W, (4πu)^(-1/2) exp(−v²/(4u))⟩.

Multiply the test by a smooth cutoff vanishing near zero and equal to
one outside the interval where W vanishes. Each fixed Schwartz seminorm
is bounded by a polynomial in 1/u times exp(−c/u). Consequently K is
exponentially small at zero. At infinity K(u) = d_0 + O(exp(−c' u))
by discreteness and polynomial counting. In particular, for S ≠ 0 set

    log L(iS) = −∫₀^∞ K(u) exp(−uS²) du/u,
    g(S) = 2S ∫₀^∞ K(u) exp(−uS²) du.                               (13)

This is a convergent relative heat determinant of the signed squared
angular levels. The logarithm tends to zero as |S| grows. Both it
and its derivative decay exponentially there, using
c/u + uS² ≥ 2√c |S| with half of the exponential retained for
integrability. Near zero g(S) = 2d_0/S + O(S). There is no arbitrary
polynomial subtraction at short heat time.

For continuation use z = −s². The derivative with respect to z of the
logarithm of the determinant is

    J(z) = ∫₀¹ K(u) exp(−uz) du
           + Σ d_σ exp[−(σ²+z)] / (σ²+z).                           (14)

It is meromorphic on the plane by normal convergence away from the
poles. Residues are the **integers** d_σ, so exponentiating a primitive
from z = 1 with the value in (13) gives a single-valued meromorphic
function of z. Composing with −s² gives L(s). The orders at ±σ are
d_σ for σ > 0 and the order at 0 is 2d_0. This construction excludes
both an off-real divisor and a branch-cut term for the determinant
specified here. A logarithm itself can of course be multivalued.

To verify the spectral replacement, for t > 0 Gaussian subordination
gives

    F(t) = t/(2√π) ∫₀^∞ u^(−3/2) exp[−t²/(4u)] K(u) du
         = ∫_ℝ sin(tS) g(S) dS / (2π).                              (15)

For the first equality integrate each term, using
∫₀^∞ u^(−3/2) exp[−t²/(4u)−uσ²] du = (2√π/t) exp(−tσ).
This elementary identity follows by substituting v = t/(2√u)
and differentiating the resulting Gaussian integral with respect to
tσ (then v ↦ tσ/(2v) gives the first-order equation). The sum with
absolute multiplicities converges for t > 0. For the second equality
insert (13), differentiate the Gaussian Fourier transform and use
|sin(tS)| ≤ t|S|. The absolute bound is a constant times
t ∫ |K(u)| u^(−3/2) du, finite at both ends. Dividing by 2 sinh t
and using dominated convergence gives (2) and (3), including

    P_n(0) = (1/(4√π)) ∫₀^∞ K_n(u) u^(−3/2) du.                     (16)

If d_0 ≠ 0 its contribution to F is the constant d_0 in the first
representation of (15), and is already included in (13). For example
the isolated 2d_0/S sine transform, taken symmetrically, gives d_0 for
t > 0. One must not separate that tail in the first-moment integral.
The full integrand S g(S) has the finite limit 2d_0 at the origin.
There is no additional half-residue to insert.

## 8. Matching the fourth-order contact form

We spell out the domain comparison since control only on particles
away from contact would not justify applying Chen's theorem.
The source for the following conventions is
[Virial4.lean, parts 1–2](https://github.com/Schuture/physics-commons-solutions/blob/2d6d318084463b13ce49a2b95f8db9cc31c66cdf/PC-90799-virial4/Virial4.lean).
Take ℏ = k_B T = 1 and m↑ = 1/2 by scaling. For each pair plane i
let Γ_i ξ_i denote the distribution whose unitary Fourier transform in
orthogonal mass coordinates is ξ_i(h∗) independent of the normal
momentum w∗. Stars here denote momenta. Thus in position
space it is (2π)^(3/2) times the inverse tangential transform times
δ(w). Include the Fermi signs in ξ_i. Set R = (−Δ+1)⁻¹,
Gξ = R Σ Γ_i ξ_i, v = f − Gξ. The untrapped form plus ‖f‖² is

    ‖v‖²_H¹ + Σ_i 2π² ∫ √(1+|h∗|²) |ξ_i(h∗)|² dh∗
            − Σ_{i≠j} Re ⟨Γ_i ξ_i, R Γ_j ξ_j⟩.                     (17)

On the small operator core of §2 choose the residues to match f.
In the partial tangential transform, the i-th singular part equals

    √(π/2) ξ_i(h∗) exp(−κ|w|)/|w|,      κ = √(1+|h∗|²).

This follows from the three-dimensional Green function exp(−κr)/(4πr)
by the flux at r = 0. Its constant term is −√(π/2) κ ξ_i, and v is
H¹ (indeed H² here, since (−Δ+1)v is the ordinary off-plane
(−Δ+1)f in L²). In ⟨f,(−Δ+1)v⟩ the second argument is the off-plane
operator applied to f. Moving R from Gξ yields the extra pairing of
Σ Γ_i ξ_i with v. At a plane the constant term of f is zero, so the
trace of v there is the negative regular part of Gξ. This gives the
positive diagonal (2π)^(3/2) √(π/2) = 2π² and the ordered negative
off-diagonal terms in (17). Only smooth residues away from intersections
are needed for this calculation.

To check the other coordinates, write k for the up momentum, l for
the down momentum. In the cited units the normal and tangential
orthogonal variables for the pair are

    w∗ = (k−αl)/√(1+α),       H∗ = √(α/(1+α)) (k+l).

They come from (k,√α l). With P = k+l the measure dk dl equals
(1+α)^(-3/2) dP dw∗. Thus converting the unitary wave function and
tangential charge together contributes exactly (1+α)^(-3/2) to the
diagonal integral in P and the other unscaled momenta. The weight
contains α|P|²/(1+α) and the spectator energy. The cross terms simply
revert to the full momentum integrals of the two contracted charges
over kinetic energy plus one. This is precisely the cited form with
the multiplicity pq and signs (−1)^(i+j). The Fourier convention
exp(−2πi p·y) there uses physical positions 2πy and hence gives the
same trap as §2.

**Density for min-max.** On the space of v in H¹ and charges in H^(1/2)
(in position variables), (17) is continuous. For the off-diagonal
bound, split off the common tangent momentum of the two distinct
planes. In the remaining six dimensions their two tangential
three-projections give independent linear coordinates x,y because
the two normal subspaces intersect only at zero. The Jacobian is a
fixed constant. After extracting the two square roots of the charge
weights the absolute kernel is bounded by a constant times

    1 / [√(|x||y|) (|x|²+|y|²)].

Schur's test with weight |x|^(−3/2) works since the remaining radial
integral is ∫₀^∞ dr/(|x|²+r²) = π/(2|x|). The bound is uniform in the
common momentum. Also G maps L² charges to L² by integrating
(|w∗|²+κ²)⁻² in three normal dimensions.

Here are the approximation details including the trap norm ‖ |x|f ‖.

1. Multiply f by a smooth invariant ball cutoff χ_R equal to one
   inside radius R and zero beyond 2R, with derivatives of orders one
   and two bounded by constants times R⁻¹ and R⁻². The new charges
   are the restrictions of χ_R times the old position charges and
   converge in H^(1/2) by interpolation and density. The new v is
   χ_R v plus R₁ [−Δ,χ_R] Gξ, writing R₁ for the resolvent R of (17).
   The commutator is O(R⁻¹) from L² to H⁻¹ by putting the first
   derivative in divergence form. The resolvent maps H⁻¹ to H¹.
   The trap error tends to zero directly by dominated convergence.
2. With compact charges, approximate them in H^(1/2) by smooth compact
   ones away from every intersection, in a fixed larger ball. Smooth
   first, then remove tubes of radius ε about the codimension-three
   subplanes within a plane. The squared H¹ cutoff error on a smooth
   charge is O(ε). Project onto the finite permutation symmetry.
   The changes of Gξ converge also in the trap norm, since differentiating
   ξ_i(h∗)/(|w∗|²+κ²) and integrating in w∗ bounds that norm by a
   constant times the L² norms of each position charge and its first
   position moment. Compact support makes these moments continuous.
3. For smooth separated residues pick compact disjoint thin collars
   of their supports and realize each residue by A(h)/|w| times a
   smooth radial cutoff equal to one at small radii. Their signed sum
   f₀ is in the small core and f₀ − Gξ is H¹ by the preceding Green
   function calculation. Thus f − f₀ is H¹ with finite trap norm
   for the approximated data. Approximate the difference by smooth
   compact functions and then cut away all planes at O(ε) squared
   H¹ cost on each smooth function. Symmetrize with the Fermi signs.

Consequently the core is dense in the norm controlling all terms
of the cited min-max forms. Conversely the small core is in their
domain. Approximating bases of finite-dimensional trial spaces and
using convergence of both Gram matrices gives equality of min-max
values, also when the initial charge norm is stronger than the closed
energy norm. No uniform lower bound by the entire charge norm is used.

On the intervals of Theorem 2 the required flat nonnegativity on
every subcore follows already from the trapped finiteness in Chen's
theorem. A negative compact flat test, shrunk by a factor λ → 0, has
energy λ⁻² times that negative value plus a trap cost O(λ²).
The first min-max level would be −∞. Pure species are free. Thus the
hypotheses of §§2–5 hold here without extrapolating a stability range.

## 9. Identification, with order of limits

Let d_{ℓε,X} be Chen's Fredholm determinant of the diagonal-normalized
matrix in a channel of [Endo and Castin (2022), (14)–(17), (34)–(36)](https://comptes-rendus.academie-sciences.fr/physique/item/10.5802/crphys.108.pdf).
As in the [acceptance discussion of #5275](https://github.com/OpenRSI-Foundation/physics-commons/issues/5275),
for 3+1 use 0 < x ≤ X, and for 2+2 use |x| ≤ X **and**
u + cosh x ≥ exp(−2X). In both cases −1 ≤ u ≤ 1. Define

    G(S) = Σ_{ℓ,ε} (2ℓ+1) lim_{X→∞} d log d_{ℓε,X}(S)/dS.            (18)

The limit is taken within each channel at each S. Use the sum as
an L¹ density. In particular no bounded inverse is postulated at the
uncut double-pair singularity.

Precisely the following inputs are used from
[Chen's fixed Solution.lean](https://github.com/Schuture/physics-commons-solutions/blob/2d6d318084463b13ce49a2b95f8db9cc31c66cdf/PC-90799-virial4/Solution.lean).

* The theorem `virial4_full` with the definitions `EndoCastin`,
  `FourthCluster31`, `FourthCluster22` in Virial4.lean gives finiteness
  and the sine formula for every t > 0 with the correction in §6.
  The frequency variable is t and α is m↑/m↓. Channel limits are
  unique, so choosing them in this statement at different t gives
  the same functions.
* The stronger estimate Σ (2ℓ+1) ∫ |g_{ℓε}(S)| dS < ∞ for the limits
  is used **before** insertion of S. The statement of `HasTraceIntegral` alone
  would be insufficient. See the local bound `hF` in
  `casm_main`, lines 122289–122324 (using `MT.fin31_rest` and
  `MT.fin31_aux_t_sum`), and `hF` in `NV.traceFormula22`, lines
  130540–130564 (using `asm3_uniform` and Fatou). The general parameter
  hypotheses are instantiated in the same proof, including
  `NC.stab_full` and `fourthCluster22_full` for the indicated open
  interval. The cutoff derivative convention in these bounds is the
  one in `HasLogDeriv`.

Evenness of each determinant follows directly by complex conjugation
and reversing every magnetic index. The real spin matrix L_x commutes
with reversal. Conjugation of its rotation is compensated by
φ ↦ 2π−φ in the integral (integer spin), leaving the denominators
unchanged. The zero projection is real and reversal invariant. Phases
with magnetic indices are restored by reversal, those with S by
S ↦ −S, also in the reflected terms for 3+1. The determinants are
real positive by the cited result. Thus G is odd.

With the factor 2ℓ+1 in (18) the prior formula reads exactly

    ∫ sin(tS) G(S) dS / (2π) = 2 sinh(t)[B_n(t) − C_n(t)] = F_n(t).

The left side tends to zero as t → ∞ by Riemann–Lebesgue. Hence
d_0 = 0 by (12). Now g of (13) is in L¹ as well. By (15) the odd
L¹ functions g and G have identical sine transforms at every positive
frequency, so they agree almost everywhere by Fourier uniqueness.
This proves the asserted continuation of the **summed** density and
its exponential bound up to null sets. In particular the ordinary
integral ∫ S G(S) dS is absolutely convergent. This inference avoids
interchanging a small-t limit with an unbounded weight in the
original estimates. Together with (1) this proves Theorem 2.
Exchanging species gives the stated 1+3 range.

## 10. What the real divisor alone cannot decide

There is a useful uniqueness criterion which does not assume the
sine identity. Say a meromorphic function is in the finite-order class
here if it is a quotient of entire functions each bounded in modulus
by exp(C(1+|s|)^k) for some C,k. Then L is in this class. Any other
member having exactly the divisor in §7 and an integrable logarithmic
derivative on the tails of the imaginary axis differs by a constant
factor only.

To prove membership first work in z. Take an integer m ≥ 1 so large
that Σ |d_σ|/(1+σ²)^(m+1) converges. Differentiating J in (14) m
times at Re z > 0 and using the full heat integral gives

    J^(m)(z) = (−1)^m m! Σ d_σ /(σ²+z)^(m+1).

Absolute convergence follows by integrating each absolute term with
the factor u^m. Put w_σ = (z−1)/(1+σ²). Form the product with
multiplicities d_σ of

    (1+w_σ) exp[Σ_{j=1}^m (−1)^j w_σ^j/j].

Positive and negative parts separately give entire products with
growth at most exp(C |z−1|^(m+1)), since the log modulus of each
factor is bounded above by C_m |w_σ|^(m+1), by Taylor expansion for
|w_σ| ≤ 1/2 and directly elsewhere. Its logarithmic derivative has
the same m-th derivative as J. Hence the determinant differs from
this quotient by the exponential of a polynomial of degree at most
m, first on Re z > 0 and then throughout by continuation. Substitution
of −s² preserves the class.

For uniqueness the ratio of the two determinants is entire and
nonvanishing, so equals exp(H) for an entire H. It is also a quotient
A/B of entire functions of the indicated growth. Cancel common powers
at zero. On circles avoiding zeros, the mean of log|A| is bounded
below by log|A(0)| by subharmonicity, and its positive part is bounded
by a polynomial in the radius. Thus the mean of |log|A|| grows at
most polynomially, and likewise for B. The circular mean of |Re H|
therefore grows at most polynomially. Extracting positive Fourier
coefficients on circles of arbitrarily large radius forces all high
Taylor coefficients of H to vanish. Integrability of the difference
of the logarithmic derivatives on the imaginary tails now forces
H to be constant. A common limiting normalization fixes the constant
factor.

Alternatively,
the argument in §9 works for any odd L¹ total density with the same
all-frequency sine identity. Neither the required finite-order divisor information nor the
all-frequency identity is assumed for a higher-order STM determinant.

The normalization issue is substantive. Multiplication by
exp(c exp(s²)) preserves every root and pole, evenness and the limit
one on the imaginary axis, but changes (3)'s integral by −c/(4√π).
This is an ambiguity test, not a physical counterexample. A square
root of (s²−a²)/(s²−b²) for 0 < a < b instead gives half the
corresponding logarithmic derivative and a cut, precluded here by
integer residues. An isolated genuine factor (s²−a²)/(s²−b²) changes
F by exp(−at)−exp(−bt) and the homogeneous integral by (b−a)/2.
Thus neither a cut nor a missing discrete factor could be discarded
on the basis of the real zeros alone. The heat normalization in §7
and independent identification in §9 perform different jobs.
