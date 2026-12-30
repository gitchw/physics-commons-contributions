# Four parameters suffice for functional moduli on the sphere

## 1. Statement and mechanism

**Theorem.** There is a nonempty open class of smooth four-parameter families on $S^2$ with a distinguished bifurcation in the interior of the parameter window. The position of the bifurcation is allowed to move. At it the local families have an invariant under moderate topological equivalence taking **every smooth real function germ at zero** as a value. In particular the minimum in [PC-14980](https://openrsi.foundation/openrsi-physics/commons/p/PC-014980/) satisfies $k\le 4$.

Here smooth means jointly $C^\infty$. Openness is in the smooth topology on a compact control window, using restrictions from a neighborhood. The problem asks for an open occurrence of functional moduli, so we work on the explicit open class below. One can equivalently work with transverse germs recentered at the bifurcation. The theorem gives a necessary invariant. It leaves open whether fewer parameters suffice.

The four independent equations are two saddle loops and two double limit cycles. When both cycles disappear, a separatrix can pass through their two annuli in succession. With the loops kept, the parameters giving a connection between the saddles form ordered arcs. On each arc there is a known numerical invariant $J$ of the unfolding at **each point**. This is the essential use of the saddles.

The total winding label $n$ of the arc is determined up to translation. On the scale $n^{-2}$ the change in $J$ has a simple limiting profile. On the decreasing part of that profile, the actual function can still rise over short intervals. We use the largest such rises on scale $n^{-3}$. Their dependence on the height in the first profile measures the distribution of the derivative of a circle map in the annulus between the cycles. In particular, the shape of this distribution can be recovered without identifying the two individual turn counts under an equivalence.

The external dynamical input for invariance is [Goncharuk, Kudryashov and Solodovnikov, Theorem 5 and §4.1](https://arxiv.org/pdf/1908.02693) (GKS). The passage estimates in §3 below are proved here. They use the incoming and outgoing phase idea of [Goncharuk, Ilyashenko and Solodovnikov, §§1.4 and 2](https://arxiv.org/pdf/1707.09779), with an extra parameter that must be controlled when the two passages have very different lengths.

## 2. The central field and the observable

Use the following configuration, with time running from left to right in the intervening annulus.

* On the left a hyperbolic saddle $L$ has a simple homoclinic loop $\ell$, attracting on its inside. Its characteristic number $\lambda$ (absolute stable eigenvalue divided by unstable eigenvalue) is greater than one. Inside is a hyperbolic saddle $I_L$ with an unstable separatrix winding onto the loop. The exterior stable branch of $L$ comes from a hyperbolic source. Write $u$ for the exterior unstable branch.
* On the right use the time reverse, with saddle $R$, loop $r$, characteristic number $\rho<1$, interior saddle $I_R$, and exterior stable branch $w$. The exterior unstable branch goes to a hyperbolic sink.
* Between the caps are two nested semistable cycles $C_1,C_2$, each of multiplicity two. Both turn in the same angular direction in a common annular coordinate system. The branch $u$ winds onto $C_1$, and $w$ winds backwards onto $C_2$. From the outgoing side of $C_1$ to the incoming side of $C_2$ there is an ordinary annulus of through orbits. Use transverse circles on both sides of each cycle. Outside the two passage neighborhoods the relevant maps to, between and from these circles are regular.

We use only fields with these two central loops and cycles, with no other saddle connections or cycles, and with a unique interior saddle in each loop. The construction in §6 specifies the caps, including which branches wind. All statements below can be restricted to that construction and its open continuations.

Use the two loop splittings and two fold parameters as smooth coordinates, requiring full rank. On the surface $E$ where both loops persist, denote the fold parameters by $e,d$. Use positive signs for disappearance, normalized in §3. The positive quadrant $Q$ of $E$ is the only region on $E$ where $u$ can connect to $w$. Define the smooth function on $E$

$$
J=-\frac{\log\rho}{\log\lambda},\qquad J_0=J(0,0).
$$

At a point of $Q$ where $u=w$ and the connection is transverse as a parameter equation on $E$, the field has the GKS graph with two loops and a bridge. The three splittings have rank three in the **full** four parameters. The winding branches persist inside the loops, and the other two exterior branches still go to the specified source and sink. GKS Theorem 5 thus makes $J$ a numerical invariant there, for weak equivalence respecting the indicated branches throughout a neighborhood of that parameter. We use their equation (6). Its reciprocal is also used in the literature.

Here is why an unmarked moderate equivalence of the original germs suffices.

1. The central oriented portraits identify the loop attracting from within and the loop repelling from within, hence also the caps and the order of the two cycles. The interior of each loop is the disc on the side without the other local branches of that saddle. The two winding branches, if both wind on one side, can be interchanged in the application of GKS.
2. Hyperbolic continuations are tracked on an entire sufficiently small parameter neighborhood by continuity at the central singularities. Local separatrix branches are tracked there as well. Indeed, take a short closed local half-branch including its saddle, whose central image is inside a local saddle box. Its continuations have images staying in that box by compactness and joint continuity at the central segment. The image runs to or from the saddle inside the box and the image of its outer endpoint selects the half-branch. Apply this to the finitely many branches, then use orbital equivalence. This argument uses only continuity at the central marks. GKS Definition 2 also requires preservation of the surface orientation. Even if only time orientation is specified here, the cyclic order of the four tracked local branches at $L$ shows that the orientation sign of every nearby sphere map is the same as at the center. If necessary conjugate the entire target by one fixed reflection for the GKS comparison. This leaves $J$ unchanged.
3. Thus $E$ and the bridge set on it are preserved. For the caps used here, a loop between the specified branches cannot be recreated by a long detour when the short loop breaks, as detailed in §6. The fold axes and the sides on $E$ are preserved individually. Cycles born from a fold converge into that central cycle, and their images remain in its corresponding annulus by continuity there. Apply the same argument to the inverse. In each annulus the counts are two, one and zero on the split side, on the fold and on the disappearance side.
4. At any sufficiently near bridge parameter we can restrict the original parameter homeomorphism and sphere maps to get the **weak**, branch-preserving equivalence required in GKS. This step needs no assumption of moderate continuity recentered at the bridge. Consequently the two functions $J$ agree pointwise under the parameter homeomorphism on the transverse bridge set.

In particular additional central accumulation-boundary continuity in the problem does not weaken the conclusion. For a formulation of that condition see [Bakiev and Ilyashenko, §2.1](https://arxiv.org/pdf/2510.07036).

## 3. A uniform passage estimate

Consider one cycle, with a section coordinate increasing in the through direction. Near the double fixed point translate the minimum of the return displacement to zero and multiply the coordinate by the positive quadratic coefficient at that minimum. These operations depend smoothly on the controls. The new minimum value of the displacement is our fold parameter $e$. Write $p$ for the other parameter on $E$. The map is

$$
P(z)=z+D(z),\qquad D(z)=e+z^2+z^3 b(z,e,p),\qquad X=\pi/\sqrt e .
\tag{1}
$$

Use only $e>0$ for passage. Fix small reference sections at $-a$ and $a$ in this coordinate, meaning that orbits on each side are represented by points on the return section near the respective reference value, modulo $z\sim P(z)$. These quotient circles are smoothly identified with the physical transverse circles. In a flow tube a fundamental interval $[z,P(z)]$ labels the orbits crossing once through a transverse loop, with endpoints identified by return. Equivalently, one flows short pieces to the transverse loop in local charts, related at overlaps by the return. One can take the loops within regular collars away from zero. All identifications there are smooth in the controls, also at $e=0$.

**Passage lemma.** There are fixed smooth phase coordinates on the input and output circles in which the passage has a real lift $T$ satisfying

$$
T(t;X,p)=t+X+c+o(1) \quad(X\longrightarrow\infty,\ p\longrightarrow0).
\tag{2}
$$

The error is uniform in phase. For all large $X$ and small $p$ there are fixed positive bounds

$$
0<c_1\le T_t,T_X\le c_2,\qquad |T_p|\le c_2 .
\tag{3}
$$

The phases at the central field depend continuously, in any fixed finite smooth norm, on the smooth data with the fold recentered. Phases increase in the direction of angular travel, so their sign on the return section is **minus** the increasing time coordinate for the return map.

### 3.1. Step estimates and phases

All estimates below are uniform after making the section small. We have $D\asymp e+z^2$, $D'=O(\sqrt D)$, where a prime denotes $z$ differentiation, and

$$
D(P(z))/D(z)=P'(z)+O(D(z)).
\tag{4}
$$

For successive iterates $z_i$ between the reference intervals put $D_i=D(z_i)$. Then $\sum D_i=O(a)$ by telescoping. Hence products of $P'(z_i)$ from index $i$ to $j-1$ are comparable to $D_j/D_i$ by (4). All constants here can be taken uniform as $a$ decreases and $e\ll a^2$.

At the central field let $D_0,P_0$ denote the displacement and return. On the negative side define

$$
U_-'(z)=\lim_{m\to\infty}\frac{(P_0^m)'(z)}{D_0(P_0^m z)}
$$

and on the positive side use $P_0^{-m}$ in the same formula for $U_+'$. Normalize $U_\pm(\pm a)=0$. To verify these limits, the forward product after extracting $1/D_0(z)$ has factors $P_0'(z_i)D_0(z_i)/D_0(P_0 z_i)$. Their logarithms are smooth and $O(z_i^2)$ by (4). The backward product uses reciprocal factors at the preceding points. Both converge and $U_\pm'D_0\to1$ at zero. Invariance of this density under return follows by shifting the limit, whence $U_\pm(P_0 z)-U_\pm(z)=1$ by taking the limit towards zero.

For smoothness and continuity on a compact reference interval, the iterates towards zero are $O((1+i)^{-1})$, by increments of $1/|z_i|$ bounded below. Every positive order derivative of $z_i$ with respect to the initial point is $O_r(D_0(z_i))$. For order one use (4). In order $r>1$ the recurrence has the same linear part and all forcing terms contain at least two lower derivatives, hence are $O_r(D_0(z_i)^2)$. Divide by $D_0(z_{i+1})$, use the bounded products and sum. This works for the inverse map as well. Thus the differentiated log products converge uniformly in every fixed order, also for nearby smooth central data, proving the asserted continuity. Use $-U_\pm$ modulo one as phases at the center, transported by the regular collars. Keep these coordinates fixed on the physical loops. In a local chart the section representatives of phase are smooth functions of the parameters, with negative phase derivative bounded away from zero on the finite cover used for each fixed $a$.

### 3.2. The shift to accuracy $o(1)$

Use the compensated density and its one-step error

$$
W=\frac{1+D'/2}{D},\qquad
E_1(z)=\int_z^{P(z)} W(s)\,ds-1 .
$$

The substitution $s=z+tD(z)$ makes the integrand on $[0,1]$ equal to

$$
\frac{1+D'(z+tD)/2}{1+tD'(z)+O(D(z))}.
$$

The remainders here are smooth multiples of $D$. The linear term $(1/2-t)D'$ integrates to zero. Thus $E_1$ is a sum of smooth multiples of $D$ and $(D')^2$, and

$$
|E_1|+|\partial_p E_1|\le C D,\qquad |E_1'|\le C\sqrt D .
\tag{5}
$$

The passive derivative is taken at fixed $e,z$. The integral $\tau=\int_{-a}^a W$ is $X+c_0+o(1)$ and $\partial_p\tau=O(1)$. Indeed the derivative term gives half a log ratio at the endpoints. With $D_* = e+z^2$, subtract from $1/D$ the terms $1/D_*$ and $-b(0,e,p) z^3/D_*^2$. The latter integrates to zero. The remainder and its passive derivative are bounded by a constant times $z^4/D_*^2+z^6/D_*^3$. Use dominated convergence and $2\arctan(a/\sqrt e)/\sqrt e=X-2/a+o(1)$.

Take a section representative $z_0$ on the incoming side and $z_N=P^N(z_0)$ in the outgoing reference interval. The identity

$$
N=\tau+\int_a^{z_N} W-\int_{-a}^{z_0}W-\sum_{i=0}^{N-1} E_1(z_i)
\tag{6}
$$

implies (2). Here are details about the endpoint corrections. At the center let $B_-(z)$ be the sum of central errors along the forward orbit from $z$, including $z$, and $B_+(z)$ the sum at the strictly backward iterates from $z$. The actual sum in (6) differs from $B_-(z_0)+B_+(z_N)$ by $o(1)$, uniformly. Keep a fixed number of terms at both ends, which converge by finite iteration, then bound the remaining sum by (5) times the length of the remaining section interval. This length can be made arbitrarily small by increasing the number retained.

Writing $W_0$ for the central density, the corrected primitives on the two sides are

$$
\int_{-a}^z W_0+B_-(z),\qquad \int_a^z W_0-B_+(z).
$$

Both increase by one under $P_0$ and differ from $U_-,U_+$ respectively by constants. To see the last assertion, compare increments between two points iterated towards zero. Their $U$ distance stays fixed, $W_0/U'\to1$, and the error tails tend to zero. Therefore (6) gives $N=X+c+U_+(z_N)-U_-(z_0)+o(1)$. Reducing modulo one gives (2) with the stated sign. The circle estimate selects a continuous real lift within $o(1)$ of $t+X+c$ on the whole small parameter region.

### 3.3. Derivative bounds, including very unequal passage times

In a local representative the integer $N$ is fixed. Work in slightly overlapping intervals if an endpoint crosses a cut. The phase derivative bound follows from (4) and regular endpoint charts. For variation of $e$ at fixed starting point the recurrence has positive forcing $D_e=1+O(z^3)$. Thus the derivative of $z_N$ divided by $D_N$ is comparable to

$$
\sum_{i<N}D_i^{-1}\asymp\int_{z_0}^{z_N}\frac{dz}{(e+z^2)^2}\asymp e^{-3/2}.
$$

The integral comparison uses step length $D_i$ and comparability of $D$ within a step. The endpoint charts contribute only bounded terms for fixed $a$. Since $de/dX=-2e^{3/2}/\pi$ and the output phase decreases with the section coordinate, the $X$ derivative satisfies (3).

For the passive derivative a one-sided estimate over the entire passage would lose a logarithm. Put $a_i=|\partial_p z_i|/D_i$, following the trajectory at fixed input phase. On the negative half use the forward recurrence with $D_p=O(|z|^3)$. On the positive half solve it backwards from $z_N$. By (4), on the respective halves,

$$
a_i\le C\left(a_{\rm end}+1+\log\frac{2a}{|z_i|+\sqrt e}\right),
\qquad a_{\rm end}=a_0\ \text{or}\ a_N .
\tag{7}
$$

Indeed, the accumulated forcing after division is bounded by a constant times the sum of $|z_j|^3/D_j$ between the point and that end. Compare by step lengths with the integral of $1/(|z|+\sqrt e)$ on that half. The step across zero costs a bounded term. The constants multiplying $a_{\rm end}$ are uniform for small $a$.

Differentiate (6) at fixed $N,e$. The incoming derivative is bounded for fixed $a$, and the passive derivatives at fixed endpoints of the two short integrals are bounded. The outgoing endpoint term has absolute value $(1+D'(z_N)/2)a_N$. By (5) and (7) the derivative of the error sum is at most

$$
C\sum D_i+C\sum D_i^{3/2}a_i\le C_a+C a^2 a_N .
$$

Here $\sum D_i^{3/2}=O(a^2)$ and the logarithmic term is integrable with the same weight, since $r\log(2a/r)$ is bounded on $0<r\le 2a$. Choose $a$ small to absorb $C a^2 a_N$. This proves $a_N=O_a(1)$ and the passive bound in (3). This completes the lemma.

## 4. Ordered arcs and their labels

On $Q$ use

$$
x=\pi/\sqrt e,\qquad y=\pi/\sqrt d.
$$

Compose the two passages with the map $M_{e,d}$ across the middle annulus. In the phases of §3 it is an increasing degree-one diffeomorphism of circles, smooth with parameters up to the corner. The common angular orientation is important. Let $t_{e,d},w_{e,d}$ be the phases where the two exterior branches meet the first input and last output circles. They too are regular. Choosing lifts, the bridge equation is

$$
\begin{aligned}
P_b(x,y)&=T_2\big(M_{e,d}(T_1(t_{e,d};x,d));y,e\big)-w_{e,d}\in\mathbb Z,\\
P_b(x,y)&=y+F(x)+o(1),\qquad F(x+1)=F(x)+1,\quad F'>0 .
\end{aligned}
\tag{8}
$$

In fact $F$ is a lift of the central middle map with input and output translations. All errors are uniform as $\min(x,y)\to\infty$. By (3), both partial derivatives of $P_b$ are bounded above and bounded away from zero on $x,y>M$ for sufficiently large $M$. For instance the direct $x$ derivative through $T_1$ is multiplied by two positive phase derivatives. All other terms cost $O(x^{-3})$ from $de/dx$, including the passive effect in $T_2$. The same argument works for $y$. Derivatives of degree-one lifts in phase and regular parameters are periodic in phase.

Thus for every large integer $n$ the set $\Gamma_n=\{P_b=n\}$ in this quadrant is a single decreasing graph $y=y_n(x)$, running from the side $x=M$ to $y=M$ in the closure. This follows by strict increase in each variable and $P_b=x+y+O(1)$. The nonzero derivative gives the transverse bridge splitting in §2, since the two points are compared on the same transverse circle. The change from phase difference to a local separatrix splitting at each such connection has nonzero derivative. Along any sequence on these graphs tending to the parameter origin we have

$$
x+y=n+O(1),\qquad y=n-F(x)+o(1).
\tag{9}
$$

The graph orientation used below is increasing $x$. Both the tail numbering up to **one additive integer** and this order are preserved on sufficiently small representatives. We give the domain details because a base homeomorphism need not preserve any straight line.

Take a small open square $0<e,d<\delta$ whose closure maps inside the closure of a target square where the graph description holds. Make the same choice of cut on both source coordinates, so $M=\pi/\sqrt\delta$. The homeomorphism is defined on a neighborhood of the closed square. A source arc therein maps into a single target arc, with label $m(n)$, by connectedness. For each fixed bound on the target label, that bounded part stays away from both fold axes in the target square, by the bounded difference from $x+y$. Hence $m(n)\to\infty$ by compactness and preservation of the axes. In the target choose a still smaller square mapping back inside the source square. All sufficiently large target arcs meet it, and their restrictions to it are connected. Likewise every sufficiently large source arc has a point mapping into this smaller square, by taking $x=y$ on that arc. The inverse image of a restricted target arc is connected and lies in the source bridge set, so can meet only one source arc. This gives injectivity on the tail. Conversely each large target label is hit, since its restricted arc has an inverse image in the source square. There are only finitely many initial source labels, each with a connected graph and hence one image label. This gives surjectivity up to finite initial exceptions.

For $n<j$ sufficiently large one can join a point of $\Gamma_n$ to a fixed point of lower phase in the source square without crossing $\Gamma_j$, by monotonicity in both variables (move down in both coordinates in the $x,y$ chart to a common lower point, taking the point of $\Gamma_n$ on the diagonal). If the image path met the target arc with label $m(j)$, its preimage would be a bridge point in the source square. For large $j$ only $\Gamma_j$ there can have this image label, a contradiction. The fixed point maps below $m(j)$, so $m(n)<m(j)$. Consequently $m(n)=n+c_*$ eventually for some integer $c_*$. Finally take $x$ fixed and large on one end of $\Gamma_n$, and $y$ fixed and large on the other. These two sequences approach respectively the open sides $d=0$ and $e=0$. Their images approach the corresponding open sides, and so have the same order of target $x$ for large $n$. A continuous injection of an interval into a graph preserves or reverses order everywhere. This proves preservation on these arcs. The same reasoning applies to the inverse on smaller representatives.

## 5. Extracting a function from ordered rises

Impose the open conditions

$$
A=\pi^2 J_e(0,0)>0,\qquad B=\pi^2 J_d(0,0)>0.
$$

The use of the normalized displacement parameters in these derivatives is understood. Taylor's theorem gives

$$
J=J_0+\frac{A}{x^2}+\frac{B}{y^2}+O\big((x^{-2}+y^{-2})^2\big).
\tag{10}
$$

In particular $J_0$ is preserved by taking limits on the bridge arcs. For points on $\Gamma_n$ approaching the corner put $Z_n=n^2(J-J_0)$. Bounded $Z_n$ forces both $x,y$ to be at least a positive multiple of $n$, by positivity in (10). If $x/n\to s\in(0,1)$, then

$$
Z_n\to H(s)=A/s^2+B/(1-s)^2.
$$

Let $s_*$ be the unique minimum point of $H$, and $z_*=H(s_*)$. For $z>z_*$ let $s=s(z)$ be the smaller root of $H(s)=z$ and set

$$
K(s)=\frac{2B}{(1-s)^3},\qquad q(s)=\frac{A(1-s)^3}{B s^3}>1,\qquad f=F'.
\tag{11}
$$

**Intrinsic definition.** Use triples of ordered points $p_n\le b_n<r_n$ on the same arc $\Gamma_n$, all tending to the corner. Allow arbitrary subsequences $n\to\infty$. Require

$$
Z_n(p_n),Z_n(b_n)\to z,\qquad \limsup Z_n(r_n)<z .
\tag{12}
$$

Let $\mathcal D(z)$ be the supremum over these choices of

$$
\limsup n^3\big(J(b_n)-J(p_n)\big)_+,\qquad t_+=\max(t,0).
\tag{13}
$$

The height and the rise here use no free choice of coordinate along an arc. In particular the two normalizations use the same integer label, without a continuous rescaling of either height or rise. By §§2 and 4 an equivalence preserves (12) and (13) in both directions, since $(n+c_*)/n\to1$. In particular it preserves $\mathcal D$ on any common interval where we use it. This also shows independence of auxiliary charts by applying the argument to the identity equivalence.

Condition (12) selects the decreasing side. Indeed, along every convergent subsequence of the three scaled abscissas the first two solve $H(s)=z$, and the third is no smaller than either and has strictly smaller height. Thus both of the first two converge to the smaller root.

**Evaluation.** With $s=s(z)$,

$$
\mathcal D(z)=K(s)\sup_{\xi\in\mathbb R,\ h\ge0}
       \big(F(\xi+h)-F(\xi)-q(s)h\big).
\tag{14}
$$

To see this, put $h_n=x(b_n)-x(p_n)\ge0$. Both abscissas divided by $n$ converge to $s$. By (9) the ordinate drop is $F(x(p_n)+h_n)-F(x(p_n))+o(1)$. Apply the mean value theorem separately to the two leading terms of (10). After multiplication by $n^3$ the result for the signed difference is

$$
-\left(\frac{2A}{s^3}+o(1)\right)h_n
 +\left(K(s)+o(1)\right)\big(F(x(p_n)+h_n)-F(x(p_n))\big)+o(1).
$$

The Taylor remainders here cost $O(1/n)$. Since $F(x)-x$ is bounded, diverging $h_n$ gives a negative difference eventually by $q>1$. For bounded $h_n$ take subsequences of the length and the starting phase modulo one. This proves the upper bound. Conversely choose $x(p_n)=sn+O(1)$ with any prescribed phase modulo one, take the fixed length $h$, and use $x(r_n)=s_*n$. All three points exist on the graph for large $n$ and realize the stated limit. This proves (14).

Suppose near the level $q=q(s(z))$ the set $\{f>q\}$ on the circle is a single nonempty proper arc with regular endpoints. Then

$$
\boxed{\displaystyle
\mathcal D(z)=K(s)\,L_f(q),\qquad L_f(q)=\int_0^1(f(t)-q)_+\,dt .}
\tag{15}
$$

In (14) each full period contributes $1-q<0$, and the entire positive arc can be included with no negative part. The level regularity makes this a smooth function of $z$. The restriction $q>1$ is essential. The argument does not apply on the increasing side or at the minimum. A rigid translation $F$ gives zero on the decreasing side, as expected.

## 6. Realization and persistence

### 6.1. Caps and controls

Here are details of one smooth construction of the left cap. They also give a local check that the loop equation has the intended topological meaning.

Use a saddle square with equations $\dot X=X,\ \dot Y=-\lambda Y$, where $\lambda>1$. Connect a short exit interval on $X=1$ near $Y=0$ to an entrance interval on $Y=1$ near $X=0$ by a flow strip taking $Y$ to $X=Y$. Use the untwisted planar attachment around the positive quadrant. The positive-axis branches form the loop. On the inside the return on $Y=1$ is $t\mapsto t^\lambda$ for small $t>0$. A small smooth transverse circle on that side bounds a disc to be filled with an outward-flowing field. Such a circle is obtained by joining a point to its next section representative in the return tube, moving transversely across orbits. For example, in coordinates following the orbits from the section, start the transverse graph at $t^\lambda$ and end at $t$ in one turn. At the seam the return sends $t$ to $t^\lambda$. Choose compatible increasing end germs by this identification and interpolate with positive derivative in between. The part nearer the loop approaches it in forward time.

Fill the disc by a rescaled copy of

$$
\dot X=X(X^2-1),\qquad \dot Y=Y
$$

on a round disc of radius greater than two. The radial derivative has the sign of $X^4-X^2+Y^2$, positive on that boundary. The saddle at the origin has its two stable branches from the sources at $(\pm1,0)$, and both unstable branches leave and wind onto the loop. Smooth transverse collars identify the boundaries.

For clarity, the outside of the saddle block has an entrance on $Y=-1$ and exit on $X=-1$. Cut it along two ordinary orbits, one starting at small negative $X$ on the entrance and going directly to the exit, the other starting at small positive $X$, going once through the attached strip on the negative side of its central orbit, and then to the exit. The selected block between them includes the saddle and loop. Complete the two transverse intervals to circles by a complementary product strip along those two orbits. This gives the outside passage from an incoming to an outgoing circle, with the free stable and unstable branches meeting them respectively. Cap the incoming circle with a radial source. The outgoing circle faces the first parabolic cycle. All gluings may be made in flow coordinates, matching along open collars. On a product strip adjust the positive speed to match the travel times on its two regular edge collars, then interpolate in the interior. This constructs a disc with outward flow. The right disc uses the reversed construction with saddle ratio before reversal $1/\rho>1$. Gluing the two discs by the intervening annulus gives $S^2$. As an index check there are six nodes and four saddles.

The ordinary regions of these caps persist by transversality on compact flow strips and hyperbolicity at the nodes and saddles. To see the local loop behavior also for smooth perturbations, straighten the saddle axes and use the quotient of contraction and expansion rates in a small saddle box. In coordinates $\dot X=X a,\ \dot Y=-Y b$ we can arrange $b/a>1+\eta$ for a fixed $\eta>0$ at the left. Thus the inside passage is increasing with size $O(t^{1+\eta})$. Its derivative tends uniformly to zero. Indeed with $\log X$ as time, the equation for $Y$ is $dY/d\log X=-Y b/a$. The derivative in the initial time is the negative initial right hand side times the variational multiplier, bounded by $C t^{1+\eta/2}$ since $\partial_Y(Y b/a)>1+\eta/2$ in a sufficiently small box. Changing from $\log t$ to $t$ costs $1/t$. Regular return strips preserve this contraction estimate.

The return is therefore the signed splitting plus a strictly increasing contraction vanishing at zero. If the loop branch comes back on the inside with positive splitting, it stays inside and tends to the small attracting cycle. For negative splitting it goes through the exit, from which there is no return to this cap. The zero splitting gives the short loop. The corresponding reversed assertion holds at the right. This proves the local detection used in §2. It also ensures persistence of the interior winding on the loop surface. No other local recurrence is needed. The caps have regular transverse boundaries toward the annulus, which trajectories cross only in the specified direction. The remaining annular pieces between passage tubes have strict through flow, so there is no additional return circuit.

Take two disjoint annular tubes with angular speed one (angle modulo one), and in each use $\dot z=z^2+\epsilon_i$ near the central cycle, with $z$ increasing along the common through direction. Continue to regular collars. The section displacement has quadratic coefficient one at the center and derivative one with respect to $\epsilon_i$ there. Thus the two normalized fold values are independent controls. Two further controls translate the loop return strips near their central orbits. All four equations have independent differentials. These constructions use local speed and direction changes supported in disjoint regions, which can be made smooth by cutoffs.

In the saddle blocks one can vary the characteristic numbers smoothly with the fold controls, keeping the axes fixed, by changing the coefficients near the singular points and interpolating to the original field along the axes and nearby. This keeps the zero-splitting connections on the axes and in the strips, and does not affect the folds. For example keep $\lambda>1$ fixed and take

$$
\rho=\lambda^{-J_0-(e+d)/\pi^2},\qquad J_0>0.
$$

Then $A=B=1$ in (10). Only first derivatives at the center matter. This choice imposes no equality condition on the open class below.

### 6.2. Free middle map and an open window

In the middle annulus realize any orientation-preserving smooth circle diffeomorphism between the two central phase circles. For an increasing lift $G$ in ordinary angular coordinates use the isotopy $G_\tau(t)=(1-\tau)t+\tau G(t)$ with a smooth increasing cutoff of the radial coordinate for $\tau$, constant near both ends. With radial speed one take angular velocity $\partial_r G_{\tau(r)}\circ G_{\tau(r)}^{-1}$. Work after identifying collars by their flows, composing with fixed coordinate changes at the two ends. This realizes any specified middle map in the phases of §3 and hence any positive smooth $f$ of integral one in (8), up to translation of the argument. The translations do not affect (15). The insertion is independent of the four local controls.

Fix once and for all

$$
q_0=5/4,\quad s_0=(1+q_0^{1/3})^{-1},\qquad
z_0=s_0^{-2}+(1-s_0)^{-2}.
$$

Use the open inequalities $A,B>0$, $z_0>z_*$ and require that $f$ crosses $q(s(z_0))$ exactly twice, transversally, enclosing a single positive arc above that level. At $A=B=1$ the level is $q_0$, since $s_0<1/2$. The choice $f_0(t)=1+\tfrac12\cos(2\pi t)$ satisfies all requirements, with minimum $1/2$ and maximum $3/2$.

These conditions persist in a neighborhood in the **full space of families**. The four equations and full rank locate an interior center in all sufficiently close families by the inverse function theorem, uniquely in a smaller window. The loop separatrices and regular flow maps vary smoothly on the finite pieces used for their splittings. The minimum and quadratic coefficient in (1) vary smoothly by nondegeneracy. The order of the cycles, the signs of the folds and the cap properties persist as above. Section 3.1 gives continuity of the central phase charts through the derivatives needed for regular crossings. The crossing condition is open in $C^1$ of $f$ by compactness. We take the union of these open neighborhoods for the models satisfying these conditions. Each neighborhood can use its own small control window or a common one by rescaling. There is no prescribed relation between the controls of the two cycles under perturbation.

In these windows the central configuration can also be recognized by the two specified homoclinic loops together with the two double cycles. Indeed the latter are the only possible semistable cycles, and the cap argument excludes any other homoclinic loops. One can shrink about a model so the four splitting equations have at most one common zero throughout the window, by closeness of their Jacobian to an invertible constant on a convex box. Thus taking the indicated germ is compatible with allowing the distinguished parameter to move.

### 6.3. Realizing arbitrary germs

Define the invariant at the distinguished parameter to be

$$
\mathcal I(t)=\mathcal D^{(3)}(z_0+t)\quad\text{as a germ at }t=0.
\tag{16}
$$

The derivative is taken in the numerical height coordinate recovered in §5. In particular there is no differentiation of a topological parameter change. In fact the undifferentiated $\mathcal D$ already carries the free smooth germ, even with its first three Taylor coefficients fixed.

Keep $A=B=1$ and start from $f_0$ in §6.2. Let $\psi$ be any smooth real germ at zero. Choose a smooth germ $D_{\rm tar}$ at $z_0$ agreeing with $\mathcal D_0$ there through order two and satisfying $D_{\rm tar}^{(3)}(z)=\psi(z-z_0)$, by three integrations. Here $\mathcal D_0$ denotes (15) for $f_0$. The height $z$ is a smooth function of $q$ near $q_0$ with nonzero derivative, since $s<s_*$ there. Set locally

$$
\Delta(q)=\frac{D_{\rm tar}(z(q))-\mathcal D_0(z(q))}{K(s(z(q)))}.
$$

It vanishes through order two at $q_0$. Multiply it by a smooth cutoff equal to one close to $q_0$ and supported within radius $\varepsilon$ there. The resulting $\Delta$, extended by zero, can be arbitrarily small in $C^2$, since derivatives of orders $j\le2$ before cutoff are $O(\varepsilon^{3-j})$ on this interval and a rescaled cutoff costs $O(\varepsilon^{-j})$ in order $j$.

Use a lift of the superlevel arc of $f_0$ around the maximum. Write its endpoints at level $q$ as $\ell(q),r(q)$, the latter on the decreasing branch. Keep the left endpoint and replace the right inverse branch by

$$
r_{\rm new}(q)=r(q)-\Delta'(q).
$$

This remains strictly decreasing by smallness in $C^2$ and agrees with the old inverse branch off the support. Invert it to obtain a positive smooth periodic $f$, unchanged elsewhere, with the same extrema. Its superlevel length changes by $-\Delta'(q)$, including zero change outside the level interval. Integration of superlevel lengths gives

$$
L_f(q)-L_{f_0}(q)=\int_q^\infty -\Delta'(v)\,dv=\Delta(q).
$$

At $q=0$ this gives $\int_0^1 f=1$ exactly. Thus the modified derivative integrates to a lift of an allowed diffeomorphism, realized by the middle annulus. We obtain $\mathcal D=D_{\rm tar}$ as germs and $\mathcal I=\psi$. In particular a flat change of a germ is retained. Small smooth variations supported near the regular inverse branch also give nonconstant variation within arbitrarily small smooth neighborhoods of the baseline model.

Equivalently one can use the curve germ $t\mapsto(J_0+t,\mathcal I(t))$ up to homeomorphism of its source. Its first component fixes the coordinate, and any positive $J_0$ and any smooth graph germ over it are possible.

There is also a direct two-coordinate version covering **all** smooth map germs into $\mathbb R^2$, including nonimmersions. This addresses the realization clause in [Goncharuk and Kudryashov, Definition 8](https://arxiv.org/pdf/2003.01269) without relying on graph germs alone. Take $q_1=4/3$ and fix $z_1$ by the same formula as $z_0$, replacing $q_0$ by $q_1$. Impose the same open level conditions for both heights. They still hold at $f_0$, since $1<q_0<q_1<3/2$. Use the germ

$$
t\longmapsto\big(\mathcal D^{(3)}(z_0+t),\ \mathcal D^{(3)}(z_1+t)\big).
$$

For the model $A=B=1$ the two cutoff modifications of the inverse branch have disjoint supports in the level variable. Adding their $\Delta$ functions gives independent realization by the same integral identity. Equivalent germs of families give equal maps in this height coordinate, hence equivalent maps under source homeomorphisms. If a source submanifold in the control space is desired, put the map on a coordinate line through the recentered origin using its coordinate $t$. The identification between two such lines is by equal $t$. There is no assertion that the original parameter homeomorphism is linear or preserves this line.

The invariant concerns whole-sphere families and requires only the comparison allowed in PC-14980. This proves the theorem.

## 7. Relation to previous bounds

* [Ilyashenko, Kudryashov and Schurov, Theorem 2 and Problem 3](https://arxiv.org/pdf/1506.06797) give a six-parameter construction and ask for the minimum.
* [Goncharuk and Kudryashov, §2.4, Corollary 1, Theorems 5 and 8 and §5.1](https://arxiv.org/pdf/2003.01269) give five parameters for functional invariants. Their one-parabolic-cycle construction with a pair of lenses gives a sequence tail for three parameters. We use their lenses and the GKS ratio. A second independently disappearing cycle turns isolated bridge parameters into ordered arcs. The new step is the scale-dependent rise on each arc and its realization by the smooth middle transition. The entire function is recovered from ordered pairs of points varying along the arcs, even under unrestricted parameter homeomorphisms. The slice issue also arises in [Goncharuk and Kudryashov, §6.2](https://arxiv.org/pdf/1808.07459).
* [Bakiev and Ilyashenko, Examples 1, 6 and 7](https://arxiv.org/pdf/2510.07036) discuss two parabolic cycles without the two lenses. [PC-4693, issue 14466](https://github.com/OpenRSI-Foundation/physics-commons/issues/14466) concerns a joint $C^3$ instability and includes a [synchronized-fold example](https://github.com/gitchw/physics-commons-contributions/blob/e35d666a74c67cbb36fc623ee290c75d062ff24f/pc4693/classification.md). Here the fold equations are independent and the smooth modulus uses the bridge values of $J$. No synchronized unfolding or finite-regularity pathology is used.
* The three-parameter strong-equivalence result discussed in the [2025 survey](https://www.mathnet.ru/php/archive.phtml?jrnid=rm&option_lang=eng&paperid=10227&wshow=paper) is for a different equivalence. Recent [numerical invariants](https://arxiv.org/pdf/2511.03062) and [Diophantine classification of a standard subfamily](https://arxiv.org/pdf/2603.05753) concern the tears of the heart. They do not establish the lower bound needed to determine the minimum here.
