# A polynomial upper window at the bottom of the positive spectrum

## 1. Statements

Let X be closed, connected, oriented, of curvature −1 and genus g, sampled from Weil–Petersson volume divided by V_g. Use the nonnegative Laplacian, with multiplicities. Write

    A = 4π(g−1),    0 = λ₀ < λ₁ ≤ λ₂ ≤ ⋯ ,
    N(t) = #{ j ≥ 1 : λⱼ ≤ 1/4 + t },
    I(t) = ∫₀ᵗ tanh(π√u) du      (t ≥ 0).

**Theorem.** There are absolute b > 0, t₀ > 0 and C < ∞ such that for all sufficiently large g,

    P{ sup_{0 ≤ t ≤ t₀} | N(t) − (A/(4π)) I(t) | > C A^(1−2b) }
        ≤ exp(−A^b).                                                (1)

In particular, for A^(−b) ≤ t ≤ t₀, simultaneously on the complementary event,

    N(t) = (A/(4π)) I(t) (1 + O(A^(−b/2))).

The same additive estimate, with twice the error, holds for the count in (1/4, 1/4+t] by subtraction. At t tending to zero in this range both counts are asymptotic to A t^(3/2)/6. Thus

    P{ λ₁ > 1/4 + A^(−b) } ≤ exp(−A^b).                            (2)

The exponent is existential and may be taken small, say b < 1/10. This is a one-sided upper bound on the gap, even though (1) is a two-sided estimate for counts. The large additive error in (1) cannot rule out individual exceptional eigenvalues below 1/4.

**Consequences with earlier work.** For some M ≥ 1 and every 0 < t < 1/4,

    P{ λ₁ ≤ 1/4 − t } ≤ C/(A t^M).                                (3)

For each fixed such t the probability is of order 1/A. This side follows from Anantharaman–Monk (AM) and Hide–Macera–Thomas (HMT). Combined with (2), it gives a two-sided polynomial window with probability tending to one. For all sufficiently large fixed real p,

    E |λ₁ − 1/4|^p ≍ₚ A^(−1).                                      (4)

These statements distinguish typical control from high moments. They leave open the optimal typical exponent, tightness at exponent 2/3 and the proposed weak limit. Section 7 proves the consequences and discusses the sign in PC-15247.

The new step is a moment estimate uniform in both degree and moment order for the **unnormalized** trace with the identity contribution subtracted. We give the details because an approximation to its expectation alone need not control an empty interval. Source keys refer to [the bibliography](README.md#sources).

## 2. A family of trace polynomials

As in HMT §2, take an even nonnegative smooth probability density φ supported in [−1,1], positive inside, with nonnegative Fourier transform on the real axis. Fix the convolution of the normalized bump proportional to exp(−1/(1−4u²)) on |u|<1/2, zero elsewhere, with itself. Put

    f(z) = ∫ exp(−izu) φ(u) du,    B = f(i/2) > 1,
    F(λ) = f(√(λ−1/4)),           0 ≤ F(λ) ≤ B   (λ ≥ 0).

Evenness removes the choice of square root. On the real axis f(0)=1 and f(r)<1 for r≠0 by strictness in the triangle inequality. On the positive imaginary axis f(is) increases strictly, by the integral of cosh(su). For h(x)=xP(x) a real polynomial, let

    J(h) = ∫₀^∞ h(f(√u)) tanh(π√u) du,
    R(h) = Σ_{j≥0} h(F(λⱼ)) − (g−1) J(h).

The integral of f(√u) is finite by rapid decay. The trace includes the zero mode. HMT Theorem 2.1 (Selberg trace formula), with their Fourier convention, gives for integers d ≥ 1

    R(x^d) = Σ_{γ primitive, oriented} W_d(ℓγ),
    W_d(l) = Σ_{k≥1} [ l / (2 sinh(kl/2)) ] φ^{*d}(kl).             (5)

Only lengths l ≤ d occur. Young's inequality bounds the convolution by the fixed sup norm of φ. The bracket is at most 1/k, so

    0 ≤ W_d(l) ≤ C (1 + log d + log⁺(1/l)) 1_{l≤d}.                (6)

Here log⁺ is the positive part of the natural logarithm. When a polynomial variable appears as an argument, J(x) and R(x) refer to the function x ↦ x.

**Moment lemma.** There is an absolute D such that for every even p ≥ 2, d ≥ 1, Q = pd, and every real h=xP of degree ≤ d with sup over [0,B] of |P| at most one,

    ( E |R(h)|^p )^(1/p) ≤ (D Q)^D      for g ≥ (D Q)^D.          (7)

Sections 3–5 prove the lemma. Throughout, C may increase by absolute factors. Bounds of the form (C Q)^(C Q) can absorb a fixed number of factors of that form. They cannot in general absorb Q such factors.

## 3. Exact cuts for a product of orbital sums

Take positive integers d₁,…,dₚ with sum ≤ Q. We prove that for g ≥ (C Q)^C there is a polynomial L in one variable, independent of g, of degree ≤ Q, with

    | E ∏ᵢ R(x^{dᵢ}) − L(1/g) | ≤ (C Q)^(C Q) g^(−Q−1).          (8)

The use of total degree controls the cost of all the geodesics together. We explain the geometric decomposition before estimating its terms.

### 3.1. Recovering the cutting curves

In the expansion of (5), partition the p positions by their underlying unoriented primitive geodesic, with blocks ordered by least position. The orientations give the factor 2^p even for a repeated entry. Each distinct curve has length at most the minimum dᵢ over its block. The sum of these bounds is at most Q.

Use the intrinsic filled surfaces of Guan Huang (GH, proof of Proposition 5.2 and Lemma 6.1) and the simultaneous cuts of Tian Huang (TH, §3.1). GH's proposition is phrased for figure-eights and TH's Lemma 3.2 for distinct simple curves. Here the following argument covers a mixture.

Take the connected components of the union of the distinct geometric curves. Set aside each component consisting of one simple geodesic. Each other component Γ is a finite geodesic graph. Fill the disk holes of a small regular neighborhood. A null-homotopic boundary circle bounds a disk outside the neighborhood since Γ contains an essential loop. No other component can be in that disk, since each contains an essential closed geodesic. The remaining circles are essential. Straighten each of them to its geodesic. To justify the result even at identifications of boundary circles, observe the following.

* A lift of a component of the complement of Γ is convex, being cut out by geodesic half-planes. The deck transformation for a lifted essential boundary path preserves that component. Its axis lies in the closure, by taking limits of segments between opposite iterates. An intersection with a bounding geodesic line would force coincidence. This would make the simple boundary geodesic one of the constituent geodesics of Γ. A nonsimple primitive cannot equal it. Any simple constituent meets another constituent transversely and so cannot be a bounding line containing this axis in the closed component. Thus the axis is in the open component. Interpolation to the axis gives a free homotopy there.
* The neighborhood can now be shrunk to miss these finitely many geodesics. A boundary circle and its geodesic cobound an annulus in the complement of Γ, by the elementary annulus criterion for disjoint homotopic simple circles. The annulus extends outwards since Γ cannot lie in an annulus. Parallel boundary copies run to the same geodesic from opposite sides. Indeed the region between parallel copies is annular and cannot contain Γ. Nonparallel circles have disjoint geodesic representatives and the collars to them have disjoint interiors, since a nested essential circle in an annulus would be parallel.
* Consequently, after cutting once along each distinct representative, the piece containing Γ is filled by Γ. The complementary faces in this piece are disks and peripheral annuli, each annulus containing one cuff. This includes the possibility of two cuffs representing one cut. If there were no cuffs, the piece would be the whole surface.
* All these cuts can be taken at once. The original neighborhoods were disjoint, so the straightened boundaries are disjoint or identical. No other constituent crosses a straightened boundary, since geodesic representatives realize zero intersection with a simple class whenever disjoint representatives exist. Coincidence is possible for a simple geodesic set aside above. No further distinct cut can lie inside a filled piece away from its graph, since a disk contains no closed geodesic and in a peripheral annulus the only possible one is the cuff. For the same reason no other graph component lies inside it.

Include also every simple geodesic set aside, taking a coincident cut only once. Call the pieces carrying graphs active. All other pieces are passive. Each cut either borders an active piece or is a selected simple geodesic, possibly both. Conversely these conditions recover exactly the cuts after gluing, provided each active piece contains a connected filling union of the indicated distinct interior primitive geodesics and each selected edge supplies the indicated simple curve. In fact a small regular neighborhood of a filling union has one essential boundary class for each peripheral annulus before identifications. Interior closed geodesics persist under gluing with unchanged minimal periods, since gluing is isometric on the interiors. Distinct interior geodesics remain distinct. This gives the inverse construction for every twist.

For a piece of signature (h,n) write m=2h−2+n for its complexity. GH Lemma 6.1 gives 2πm ≤ 2 length(Γ) and boundary length ≤ 2 length(Γ) in each active piece. Its hypotheses hold by the face description, with edges counted once. In particular, its area estimate uses a unit-bounded field of divergence one on disk lifts and the radial field tanh(r) ∂ᵣ with zero cuff flux on the cyclic cover of an annulus. Both estimates count the two sides of each graph edge. Thus total active complexity is ≤ Q/π. There is no closed active piece for g in (8). The number e of distinct cuts is O(Q), since n ≤ 3m on stable pieces and at most p simple components were set aside. The sum of cut lengths is at most 2Q, using the disjoint length budgets of the graphs and the simple components. There is at least one cut.

### 3.2. Integration and its size

Temporarily order and orient the e cuts, labelling their sides (j,+) and (j,−). Partition the sides into vertices of the dual graph, ordered by least label. Require connectedness, stability and total complexity N=2g−2. Allow loops and parallel edges. Specify which vertices are active and assign each curve block to an active vertex or a selected edge, injectively for edge assignments. The conditions of §3.1 are imposed. Side labels, pairing and genera determine one orbit of ordered oriented cuts by classification of oriented surfaces. Each occurrence of an unoriented tuple in the original sum admits 2^e e! such choices of orders and orientations. This labels actual geodesics on the surface, independently of any symmetries of an abstract graph.

With V_{h,n}(y) for labelled boundaries, use the orbifold convention of AM §2.3 and Remark 2.7, in particular the half-volume for (1,1). Write x for the e edge lengths and x_v for the incident lengths including both ends of a loop. Define U_v(x_v) on an active vertex as the integral over its bordered moduli space of the sum over assignments of distinct unoriented nonperipheral primitive geodesics to its blocks, with connected filling union, weighted by the product of W_{dᵢ} over its positions. Use the same orbifold factor as for volume. Let W_E be the product of W_{dᵢ} on positions assigned to selected edges. With the combinatorial factor 2^p/(2^e e!), the term for the data is

    ∫ W_E(x) (∏_{active v} U_v(x_v)) (∏_{passive v} V_{hᵥ,nᵥ}(x_v))
           (∏_{j=1}^e xⱼ dxⱼ) / V_g .                             (9)

This is Mirzakhani integration in the ordered oriented convention (AM Theorem 2.5, compare the proof of Theorem 5.7 and TH (3.17)). To see the version with the U factors, unfold the orbit to metrics with the marked cuts. The stabilizer fixes every side. Modulo the twists about the cuts, the remaining changes of marking are those of the individual pieces fixing the boundary labels. In Fenchel–Nielsen coordinates the volume splits into the piece volumes and one length and twist pair per edge (AM (2.3)). Integration of the twist modulo a Dehn twist gives xⱼ. Finite stabilizers are counted with the same weights as for the length-only formula, including the torus convention. The inserted sums are invariant functions of the piece metrics alone, so this disintegration integrates them against precisely those piece measures. The sums are measurable, for example by enumerating free homotopy classes on marked pieces and testing the finite geodesic graph. For nonnegative weights one can truncate and use monotone convergence. No conditional independence of intersecting curves is assumed.

Here are uniform size bounds used below.

1. Before assigning passive genera there are at most (C Q)^(C Q) choices. Indeed partitions of s labels cost at most s^s, there are O(Q) vertices and slots, and active genera are O(Q). The combinatorial factor has the same bound.
2. AM Lemma 2.2 bounds the number of eligible primitives of length ≤ L on a piece by C m exp(L). Multiplying over distinct interior blocks costs at most (C Q)^p exp(Q), by their individual length budgets. An interior simple geodesic must meet another geodesic of length ≤ Q, since a single simple component was set aside. The collar of half-width arcsinh(1/sinh(l/2)) forces log⁺(1/l) ≤ C(1+Q) for such a geodesic, since the crossing has length at least twice that width (collar formula as in AM p. 64). A nonsimple primitive has a universal positive lower length bound (HMT p. 20). Thus by (6) the total interior weight per assignment costs at most (C Q)^p. We may bound the product of all U factors by (C Q)^(C Q) times the active volume product, with the total length constraint retained.
3. Each edge length is integrated only up to 2Q. An edge with s assigned positions contributes at most

       ∫₀^{2Q} x [ C(1+log Q+log⁺(1/x)) ]^s dx ≤ (C Q)^{C(s+1)}.

   Indeed the integral of x log(1/x)^s on (0,1] is s!/2^(s+1). Summing s over edges gives at most p. This handles the logarithmic singularity even when all positions repeat one curve. On the retained domain the sum of all incident lengths is ≤ 4Q, so replacing any subset of piece volumes by the bound V_{h,n} exp(∑x_v/2) of AM (2.9) costs at most exp(2Q) in total.

These estimates are for the entire configuration, apart from the volume products and passive genus sums.

## 4. Summing genera with an effective remainder

For stable pieces the following bounds suffice, with K=4π² and m=2h−2+n,

    V_{h,n} ≤ C K^(m−1) (m−1)! ,
    V_g ≥ c K^(N−1) (N−1)! / √N .                                (10)

For m≥2 the upper bound follows from TH (2.8) with one factor, then (3.11) with zero or one boundary. The latter also gives the lower bound. Increase C for m=1. This uses only bounds with uniform constants in n.

### 4.1. No component of almost full size

Set H=2Q+4 and assume N ≥ 4H. First consider configurations with every m_v ≤ N−H. Some subset of the vertices has total size a in [H,N−H]. Take a single such vertex if possible, otherwise accumulate sizes less than H until first reaching H. For each choice of subset and a we may sum over all ordered positive sizes on either side, dropping parity and other restrictions. For s≥1, a≥s,

    Σ_{m₁+⋯+mₛ=a, mᵢ≥1} ∏ (mᵢ−1)! ≤ (a−1)! / (s−1)! .

Indeed each product is at most (a−s)! and there are binom(a−1,s−1) compositions. Each size fixes at most one genus for a specified valency. The power of K in the volume product divided by V_g is one minus the number of vertices, hence nonpositive. Hence (10) bounds the normalized volume sum for that split by

    C^{O(Q)} √N (a−1)! (N−a−1)! / (N−1)!
       ≤ 2 C^{O(Q)} √N / binom(N,H).

There are at most 2^{O(Q)} subsets and N choices of a. Since binom(N,H) ≥ (N/H)^H, the result including §3.2 is bounded by (C Q)^(C Q) g^(−Q−1). This argument pays the cost of summing all genera, including many small pieces.

### 4.2. One component of almost full size

Otherwise the unique vertex of size N−r with 0 ≤ r < H is passive, because the total active size is ≤ Q/π. Its valency n is positive and O(Q). The other sizes sum to r, so there are at most (C Q)^(C Q) possible assignments, all independent of g. The large genus is a=g−s with s=(r+n)/2. Nonintegral s is excluded, independently of g. For large g every remaining choice satisfying the graph conditions is admissible as far as this genus is concerned.

We need a polynomial in z=1/g through degree Q for

    V_{a,n}(y) / V_g ,   n=O(Q),   |y|₁ ≤ 4Q,

with absolute error at most (C Q)^(C Q) g^(−Q−1). In HMT Corollary 4.1(1) the restriction n ≤ 3r need not hold. For example a torus cut off by one selected curve and two further nonseparating cuts in the large piece give r=1 and n=5. We give the factor argument, following HMT p. 59, without that restriction.

Start with V_{a,n}(y)/V_{a,n}. Multiply by the r successive ratios V_{a,n+j}/V_{a,n+j+1} for 0 ≤ j < r. This reaches denominator V_{a,2s}. Then multiply by the s ratios

    V_{a+j,2s−2j} / V_{a+j+1,2s−2j−2},   0 ≤ j < s.

They telescope to the required quotient. For each of the first r ratios use A3(Q) of HMT Theorem 4.2 after extracting

    1/[4π²(2a+n+j−2)] = z/[4π²(2−(r+2−j)z)] .

For each of the last s use A4(Q) at genus a+j+1 and boundary count 2s−2j−2. All local genera differ from g by O(Q), and the boundary counts are nonnegative and O(Q). The genus hypotheses in A3 and A4 therefore hold for g ≥ (C Q)^C. The normalized factors have constant term one and their order-i coefficients are bounded by (C Q)^(Ci), 1 ≤ i ≤ Q, in inverse local genus. Their remainders are at most (C Q)^(C Q) g^(−Q−1).

For the boundary-dependent factor use HMT Lemma 4.18 at a, n and order Q. Its hypothesis holds at the same threshold. Its remainder has the same bound since |y|₁ ≤ 4Q. The constant term is ∏ sinh(yᵢ/2)/(yᵢ/2) and the absolute coefficient bounds needed here are exp(C Q)(C Q)^(Ci). For clarity, these bounds also follow directly from HMT (4.20) and A1(i). In the majorant for a boundary multi-index d, the sum of d^t/t! over |t|≤2i is at most exp(∑dⱼ). Summing against the factorial weights ∏(yⱼ/2)^(2dⱼ)/(2dⱼ+1)! costs at most exp(√e |y|₁/2), with e here Euler's number. This large prefactor occurs only once.

To make the multiplication uniform, replace each normalized factor by its order-Q polynomial evaluated at z/(1−uz), where the local genus is g−u, and keep the extracted rational factors. On |z|≤(C Q)^(−C), with C sufficiently large, each normalized length-free polynomial is at most two in modulus by a geometric series. The extracted factors are at most one and the boundary polynomial is bounded by exp(C Q). Their product is analytic and bounded by exp(C Q) on that disk. On the positive real axis at most half that radius, decreasing the radius first if necessary, all individual errors are ≤ 1. Telescoping the product of O(Q) factors thus gives error ≤ (C Q)^(C Q) g^(−Q−1). Cauchy's estimate for the Taylor tail of the analytic product gives the same error through degree Q. This works also for r=0, with no first ratios. The coefficients depend on the fixed shifts and lengths, without any dependence on g. In particular repeated lengths at different ends of the same edge are allowed by the uniform bound.

Insert this polynomial into (9). By (10) the remaining zero-length volume product costs at most (C Q)^(C Q) since the sizes sum to r. Section 3.2 bounds the length integrals and multiplicities by that same form, also for the integrated error. These remaining data have a fixed domain for all sufficiently large g. This proves (8).

## 5. From a genus expansion to uniform moments

For the polynomial in (7), the sum of the absolute monomial coefficients of h is at most C^d. Indeed expand P in the Chebyshev basis on [0,B]. The coefficients are bounded by two by cosine orthogonality, and the recurrence for the basis after the fixed affine change of variables gives an exponential bound for each monomial norm. Expanding the pth power by linearity and applying (8), with Q=pd, now gives a polynomial L_h of degree at most Q such that

    | E R(h)^p − L_h(1/g) | ≤ (C Q)^(C Q) g^(−Q−1) .               (11)

The cost C^(dp) has been absorbed. This alone allows very large polynomial coefficients. We adapt the reciprocal-genus interpolation of HMT Lemma 3.1 to bound the whole polynomial.

First we have the crude bound

    (E |R(h)|^p)^(1/p) ≤ C p g .                                   (12)

Indeed |h(x)|≤x on [0,B], so |R(h)| ≤ Tr F(Δ) + (g−1)J(x). By (5) and (6) at degree one, the random contribution to Tr F(Δ) is bounded by a constant times the sum of 1+log(1/l) over simple geodesics with l ≤ 1. All primitives that short are simple. There are at most Cg by AM Lemma 2.2. By TH Lemma 2.4, the expected sum of the pth powers of those weights is at most

    C ∫₀¹ x (1+log(1/x))^p dx ≤ (C p)^p .

The intensity bound applies to nonnegative Borel weights, including the singularity by monotone convergence. The inequality for the pth power of a sum of at most Cg terms proves (12).

Choose an integer G=ceil((C Q)^C) large enough for the error in (11) to be ≤1 at every integer g≥G and for G≥32 Q². Let S be the maximum of |L_h| on [0,1/G]. The classical Markov polynomial inequality, after rescaling, gives

    sup |L_h'| ≤ 2 Q² G S.

Take the grid 1/k, G ≤ k ≤ 32 Q² G. Every point of the interval, including zero, lies within 1/(32 Q² G) of the grid, since adjacent gaps are ≤ 1/G². Evaluating near a maximizer gives S ≤ 2 max |L_h(1/k)|. By (11)–(12),

    S ≤ 2 [1 + (C p Q² G)^p].

In particular the potentially large moments for huge g are controlled by those at polynomially bounded genera. Apply (11) again and use evenness of p to obtain (7), increasing D once. No approximation to a higher-order coefficient or sign condition on L_h is used.

## 6. An upper window and counts

Write H(u) = f(√u) for u≥0. Its derivative at zero is −∫ v²φ(v)dv/2 < 0. It decreases with derivative bounded away from zero in some interval [0,u₀]. Outside that interval its supremum is strictly below one by strictness and decay. Choose 0<t₀<u₀ so small that H(t₀)>1/2 and H(t₀) strictly exceeds that exterior supremum. For 0≤t≤t₀ and y=H(t),

    1_{λ≤1/4+t} = 1_{F(λ)≥y}     (λ≥0).                            (13)

For w>0 sufficiently small, the plane measure tanh(π√u) du of |H(u)−y|≤w is O(w), uniformly in t, by that derivative bound and the strict exterior margin.

Choose q=floor(g^ρ), with ρ>0 so small that (D·2(q+1)²)^D ≤ g^(1/4) for all large g. Put p=2 ceil(q/2), w=q^(−1/4). Consider the grid of multiples of w in [0,t₀], adjoining t₀. For each grid threshold y use two continuous ramps on [0,B]. The lower one rises linearly from zero at y to one at y+w. The upper rises from zero at y−w to one at y. Extend by constants. They bracket the closed threshold indicator, even at y itself. Write each ramp as xP₀(x), defining the quotient as zero near zero. These quotients are uniformly bounded with Lipschitz constant ≤ C/w because y>1/2.

Let P be the degree-q Bernstein polynomial of P₀ on [0,B]. In probabilistic form it is the expectation of P₀(BY/q) for Y binomial with q trials and success probability x/B. Thus

    sup |P| ≤ C,      sup |P−P₀| ≤ CB/(2w√q) = O(w).

For h=xP this means an error at most Cwx in the ramp, including all the small x from the unbounded spectrum. Apply (7) by scaling to each h and to h=x. Here Q=p(q+1)≤2(q+1)². Markov's probability inequality and a union bound show that simultaneously

    |R(h)| ≤ g^(1/2)

except on an event of probability at most C(1+1/w)(C g^(−1/4))^p ≤ exp(−c g^ρ log g). In particular Tr F(Δ)=O(g) on this event of success. The total error in replacing each ramp by h in the trace is O(gw), and in the plane integral it is O(w) since J(x)<∞. By the plane measure bound, each ramp has integral I(t)+O(w). Hence, at every grid point,

    | 1 + N(t) − (g−1)I(t) | ≤ C(gw + g^(1/2)) .

The additional one on the left counts λ₀. Monotonicity of N and the 1-Lipschitz property of I extend this bound to the whole interval with an additional O(gw). Take b=ρ/10 with ρ<1/2. Since A=4π(g−1), absorbing the zero mode and constants gives (1). Finally

    I(t) = (2π/3)t^(3/2) + O(t^(5/2))

and I(t) is bounded below by c t^(3/2) throughout [0,t₀]. At t≥A^(−b) the relative error is O(A^(−b/2)). This proves the asserted asymptotics and (2).

## 7. Lower events, high moments and weak convergence

Here we make explicit which conclusions come from earlier work. Use AM Theorem 9.2 at a fixed sufficiently small a>0. It bounds P{λ₁≤a} above and below by positive multiples of 1/g. For a≤λ₁≤1/4−t use the smooth master inequality of HMT Proposition 3.2. The cutoff matters here because the trace includes λ₀.

In the x=F(λ) variable the interval lies between f(i√t) and F(a)<B. The lower endpoint is at least 1+c t by the cosh integral. When the interval is nonempty choose a smooth nonnegative cutoff h_t equal to one there, rising from zero between 1+c t/3 and 1+2c t/3 and falling to zero between F(a) and (F(a)+B)/2. Use fixed smooth transitions after affine rescaling. The test h_t/x extends smoothly by zero near x=0. The identity integral vanishes. So does the first correction in HMT, since the proof of their Lemma 3.3 (pp. 25–26) locates its support in [−1,1] together with {B}, for our f(0)=1. This support conclusion in their proof is what allows an arbitrary fixed a>0 in place of the numerical cutoff in the statement of that lemma. The order-M derivative of (h_t/x)(B cos θ) is O_a(t^(−M)) by the chain rule for the fixed differentiation order in Proposition 3.2. That proposition bounds the expectation of the trace divided by g by C_a g^(−2)t^(−M). The unnormalized nonnegative trace is at least one on the indicated event. Together with the AM estimate this gives (3), increasing M to at least one. For the lower bound at any fixed 0<t<1/4 use AM with a smaller fixed a<1/4−t. No asymptotic constant for these probabilities is asserted.

For any 0<κ<min(b,1/M), (2)–(3) imply

    P{|λ₁−1/4| > A^(−κ)} ≤ exp(−A^b) + C A^(−1+κM).

The defect (1/4−λ₁)₊ is bounded by 1/4. Integrating (3) against p t^(p−1) dt bounds its pth moment by Oₚ(1/A) for p>M. AM gives a matching lower bound. The excess (λ₁−1/4)₊ is bounded by a constant for all sufficiently large genera by Huber's deterministic limsup bound as recalled in HMT p. 2. Otherwise a sequence violating that bound could be chosen. Equation (2) bounds this side's pth moment by A^(−bp)+Oₚ(exp(−A^b)). This proves (4) for p>max(M,1/b).

Finally let Z=A^(2/3)(1/4−λ₁) as in PC-15247. Already the AM event λ₁≤a gives

    E (Z₊)^p ≥ cₚ A^(2p/3−1)    for each fixed p>0.

Thus for p>3/2 these moments diverge. At p=3/2 they fail uniform integrability, since for any fixed truncation level the same event eventually lies above it and contributes a fixed positive lower bound. Also Var Z ≥ c A^(1/3), by comparing independent copies on λ₁≤a and λ₁′≥1/8, using a<1/8 and (3). These obstructions follow from earlier lower-tail results. Events of vanishing probability need not affect a weak limit. Neither a limiting law nor a value of the proposed positive Tracy–Widom multiplier follows from these estimates. In particular the count asymptotic of §6 cannot be extrapolated to t of order A^(−2/3).
