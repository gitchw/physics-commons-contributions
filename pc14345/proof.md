# How long can a polygonal billiard remember a rational direction grid?

## 1. Result and scope

Let $P$ be a bounded simple planar polygon with nonempty interior. Use unit speed, normalized area times normalized angular measure $\mu$, and specular reflection. Write $U_t f=f\circ\Phi^t$. Discard the null set of singular trajectories. Choose the first side as the horizontal axis and let $\pi\alpha_i$ be the unoriented side angles modulo $\pi$, with $\alpha_0=0$. Define

$$
\Delta_m=\max_i \operatorname{dist}(m\alpha_i,\mathbb Z).
$$

An irrational interior angle implies $\Delta_m>0$ for all positive integers $m$. All constants denoted by $C_P$ may change between lines and depend only on this fixed table. Time uses fixed length units. All logarithms are natural.

Let $\mathcal B$ consist of the sets $(P\cap R)\times I$ where $R$ is an axis-parallel rectangle and $I$ an arc of the direction circle, allowing the whole position or angle range. Define

$$
F_A=1_A-\mu(A),\qquad C_{AB}(t)=\langle U_t F_B,F_A\rangle,\qquad
D(t)=\sup_{A,B\in\mathcal B}|C_{AB}(t)|.
$$

Inner products are linear in the first argument. **Strong mixing in PC-14345 is equivalent to $D(t)\to0$.** Indeed these boxes span a dense subspace of $L^2$. Conversely they are totally bounded in indicator $L^1$ distance by discretizing four endpoints in a bounding square and two arc parameters. The correlations are uniformly Lipschitz in that distance at every time. A finite net proves the converse. Thus the supremum includes position and velocity jointly.

For an integer $q\ge1$, let $G_A$ be obtained from $F_A$ by integrating over position and averaging the angular function over $\theta\mapsto\pm\theta+2\pi k/q$, $0\le k<q$. This definition uses a reference grid even on an irrational table. Write

$$
K_q(A,B)=\langle G_B,G_A\rangle,\qquad
D_q(t)=\sup_{A,B\in\mathcal B}|C_{AB}(t)-K_q(A,B)|.
$$

The dependence of $G_A$ on $q$ is implicit.

**Theorem 1 (finite-time estimate).** Take integers $J\ge2$, $q\ge1$, and $0<d\le1/2$ with

$$
\Delta_m\ge d\qquad (1\le m\le J,\ q\nmid m). \tag{1}
$$

Put $N=\log T$ for $T$ sufficiently large depending only on $P$, and set

$$
E(T,J,d)=J^{-1}+(1+\log J)^2 d^{-1/2}N^{-1/8}.
$$

For every real interval $W$ of length $T$, $0<u\le1$ and $L\ge0$, the fraction of centers $t\in W$ for which

$$
\sup_{|h|\le L}\sup_{A,B\in\mathcal B}
\left| C_{AB}(t+h)-\langle U_{t+h}G_B,G_A\rangle\right|>u
\tag{2}
$$

is at most $C_P(1+L)u^{-15}E(T,J,d)$. The following two conclusions hold outside that same exceptional set, simultaneously for every $|h|\le L$.

* Always, $D(t+h)\le 1/(4q^2)+u$.
* If $\max_i\operatorname{dist}(\alpha_i-p_i/q,\mathbb Z)\le\delta$ for integers $p_i$, then
  $D_q(t+h)\le u+C_P\delta |t+h|$ and
  $|D(t+h)-1/(4q^2)|\le u+C_P\delta |t+h|$.

All the bounds use normalized Lebesgue length for the exceptional fraction. A bound larger than one is vacuous. No separation assumption concerns modes beyond $J$.

**Corollary 2 (all irrational polygons).** Put $d=N^{-1/12}$, $J=\lfloor N^{1/12}/4\rfloor$ and $Q=\min\{m\ge1:\Delta_m\le d\}$. Then

$$
\frac{|\{t\in W\mid \sup_{|h|\le L}D(t+h)>1/(4Q^2)+u\}|}{T}
\le C_P(1+L)u^{-15}(1+\log N)^2 N^{-1/12}. \tag{3}
$$

The minimum exists by putting multiples of the direction vector into finitely many torus boxes of side at most $d$ and subtracting two in the same box. It tends to infinity for an irrational table. If $Q>J$, (1) holds with $q=Q$. Otherwise write $Q\alpha_i=p_i+e_i$, $|e_i|\le d$. Minimality gives $\gcd(Q,p_0,\ldots,p_{s-1})=1$ for $s$ sides. For $m\le J$ not divisible by $Q$, some $mp_i/Q$ has distance at least $1/Q$ from the integers. Consequently $\Delta_m\ge(1-Jd)/Q\ge d$. Apply Theorem 1. In particular if $\Delta_m\ge c m^{-\tau}$ for all positive $m$ with $c,\tau>0$, the term $1/(4Q^2)$ is at most $(d/c)^{2/\tau}/4$.

**Corollary 3 (sharp profile on long blocks).** Suppose infinitely many odd $q$ admit primitive simultaneous approximations ($\gcd(q,p_0,\ldots,p_{s-1})=1$) with

$$
\delta< \exp(-3q^{512}).
$$

For each such sufficiently large $q$, in **every** interval $W$ of length at least $\exp(q^{512})$ inside $[0,\exp(2q^{512})]$, all but an $O_P(q^{-13})$ fraction of centers satisfy, at **every** $|h|\le q^4$,

$$
D_q(t+h)\le q^{-3},\quad
\left|D(t+h)-\frac1{4q^2}\right|\le q^{-3},\quad
\left|C_{AA}(t+h)-\frac3{16q^2}\right|\le q^{-3},
\tag{4}
$$

where the single fixed set is $A=P\times\{|\theta|<\pi/4\}$ with angle taken modulo $2\pi$. There is no averaging in (4).

The strict approximation condition defines a dense $G_\delta$ in the space of labeled simple polygons with any fixed number of sides and no straight vertices, in particular among triangles. For any prescribed positive function $r(t)\to0$, a dense $G_\delta$ subfamily has $\limsup_{t\to\infty} C_{AA}(t)/r(t)=+\infty$. The proof in Section 7 also gives a version for right triangles. The large powers are convenient choices, with no claim of optimality.

**Limit of the result.** (3) allows sparse exceptional times. The main terms in (4) shrink as $q\to\infty$. These results give a quantitative obstruction to rates and an estimate on exceptional times for the exact discrepancy in the question. They do not decide whether even one such flow is strongly mixing.

## 2. Angular energy on the double

We use the angular cancellation and orbit cutoff of OpenAI [3], with the two-radius formulation of Hu [4,5]. We give the details used below. The quantitative step is to average over a finite family of radii with square summable interactions.

Glue two copies of the closed table along corresponding edges. In the oriented flat surface so obtained only the vertices can be singular. On the second face use the original coordinates reflected in the horizontal axis. Across side $i$ the change of parallel frames is a rotation by $2\pi\alpha_i$ up to sign. Straight motion on the double projects to billiard motion, and reflection preserves speed. Liouville probability on the unit bundle gives each face mass $1/2$ and projects to $\mu$. The pullback is an isometric intertwining. Locally the flow preserves volume by Euclidean translation. The usual null-set convention follows also by developing finite side words, for which vertex hits have measure zero. Infinitely many hits in finite time would have to accumulate at a vertex, impossible by unfolding the last part inside a wedge (a straight segment has angular sweep at most $\pi$ unless it hits the tip). Here and below use the conull two-sided flow. Its Koopman group is strongly continuous by local continuity almost everywhere and density.

In a parallel disk use coordinates $x=(x_1,x_2)$ and direction $\theta$. Put

$$
X=\cos\theta\,\partial_1+\sin\theta\,\partial_2=P_++P_-,
\qquad P_\pm=\tfrac12 e^{\pm i\theta}(\partial_1\mp i\partial_2).
$$

These formulas respect the chart rotations. Denote the $j$th angular projection of $v$ by $v_j$ (including the exponential), and set $x_j=\|\nabla_x v_j\|_2$, $b_j=\|v_j\|_2$. Use the same symbol $U_t$ for the lifted flow. Let $D_\lambda=X-i\lambda$ for real $\lambda$, and

$$
A_m=\Pi_{\ge m+1}(P_+-P_-)
$$

with $\Pi$ the angular projection. For functions with square integrable horizontal first derivatives supported away from the tips,

$$
2\|P_\pm v_j\|_2=x_j,\qquad
\|1_E A_m v\|_2\le\|1_E\nabla_x v\|_2
$$

for every base set $E$. The first equality follows by integration by parts since $P_+^*=-P_-$ and $4P_+P_-=\Delta_x=4P_-P_+$. The second uses the perpendicular unit derivative before projection. All integrations by parts take place on the regular surface. Chart partitions and smooth approximation, or angular truncation followed by horizontal approximation, justify the identities in this domain.

The key identity, in the notation here, is

$$
x_m^2+x_{m+1}^2
=4\operatorname{Re}\langle D_\lambda v,A_m v\rangle
 +4\operatorname{Re}\langle i\lambda v_{m+1},P_+v_m\rangle. \tag{5}
$$

Indeed the real part for $Xv$ telescopes as the sum over $j\ge m$ of $\|P_+v_j\|^2-\|P_-v_{j+2}\|^2$. For the spectral term the summands are $c_j-c_{j+1}$ with $c_j=\operatorname{Re}\langle i\lambda v_{j+1},P_+v_j\rangle$, by the same integration by parts. Both sums converge absolutely.

## 3. A square function and finite-scale averaging

Write $r$ for distance to the set of tips (including marked vertices). Fix $K$ large enough that if $r>K\epsilon$, disks of radius $4\epsilon$ are embedded and Euclidean for all sufficiently small $\epsilon$. This follows from compactness away from vertices and scaling the finite list of cone neighborhoods. Write $B_\epsilon=\{r\ge (K+6)\epsilon\}$. Let $S_\epsilon$ denote averaging with a smooth radial nonnegative unit-integral kernel of radius $\epsilon$, scaled from a fixed kernel supported strictly inside the unit disk, transporting directions in parallel. Evaluate it for $r>K\epsilon$, extending the output by zero elsewhere. Its $L^2$ norm as an operator is at most one by Jensen and reversal of the short segments. For inputs supported in $B_\epsilon$ this extension creates no derivative at the artificial boundary. In particular,

$$
\|\nabla_x S_\epsilon g\|_2\le C_P\epsilon^{-1}\|g\|_2,\qquad
D_\lambda S_\epsilon g=S_\epsilon D_\lambda g
$$

for such inputs in the generator domain. The derivative identity follows in distributions in the flat charts, where the generator is the local transport derivative. On functions horizontally regular and supported off the tips the two derivatives agree also in the generator sense, by smooth approximation. For arbitrary $v$ with horizontal derivatives, moving the kernel between factors and commuting the local operators gives

$$
\langle D_\lambda S_\delta g,A_m v\rangle
=\langle D_\lambda g,A_m S_\delta v\rangle_{B_\delta}
\tag{6}
$$

if $g$ is supported in $B_\delta$. Here $D_\lambda g$ has the same support and only the interior derivative on the right is used.

For any finite collection of distinct dyadic radii in this range we claim

$$
\sum_\delta \delta^2\|\nabla_x S_\delta v\|_{L^2(B_\delta)}^2
\le C_P\|v\|_2^2. \tag{7}
$$

To see this put $T_\delta=1_{B_\delta}\delta\nabla_x S_\delta$. For $\epsilon\le\delta$, the kernel of $T_\epsilon T_\delta^*$ vanishes outside base distance $2\delta$. For contributing pairs the entire calculation takes place in the parallel disk of radius $4\delta$ at the larger-scale output point (the input point of the composition). In this disk the smaller scaled derivative kernel has zero integral, bounded $L^1$ norm and first absolute moment $O(\epsilon)$. The larger scaled derivative kernel has Lipschitz constant $O(\delta^{-3})$. Subtract its value at the smaller center to bound their convolution by $C\epsilon\delta^{-3}$. The cutoffs constrain the two endpoints only. Angular transport is a single isometry between the two fibers, independent of the integration point. Applying the scalar Schur bound to fiber norms, using the $O_P(\delta^2)$ area of the support in either variable, gives $\|T_\epsilon T_\delta^*\|\le C_P\epsilon/\delta$. By adjoints this holds with radii exchanged. The block matrix of the operator $v\mapsto(T_\delta v)_\delta$ times its adjoint has summable row and column bounds by geometric series. This proves (7), including near the cone neighborhoods.

Fix a box $A$ and take $f=(F_A-G_A)/2$, pulled back to the double. Then $|f|\le1$. On each face the position dependence is constant away from the four rectangle cuts, with possibly different angular functions on the faces. For $\lambda\in\mathbb R$ put

$$
V_t=e^{-i\lambda t}U_t,\quad B=T^{-1}\int_0^T V_t\,dt,\quad
w=B^*B f,\quad M=\|B f\|_2^2=\langle w,f\rangle.
$$

The use of $B$ as an operator here is separate from the base regions $B_\delta$. We have $\|w\|_\infty\le1$, $\|w\|_2\le\sqrt M$, and $\|D_\lambda w\|_2\le 2/T$ by differentiating the interval average at its endpoints. Assume $M\ge N^{-1}$, the other case already giving the desired bound. Choose $s=c_P M$ with a sufficiently small fixed positive $c_P<1$.

Use all dyadic radii $T^{-1/2}\le\epsilon\le T^{-1/4}$, numbering $n\asymp N$. For $\ell=s/\epsilon$, let $H_\epsilon$ be the set staying in $B_\epsilon$ throughout $[0,\ell]$ and put

$$
g_\epsilon=\ell^{-1}\int_0^\ell V_{-a}(1_{H_\epsilon}w)\,da,\qquad
v^\epsilon=S_\epsilon g_\epsilon,\qquad v=n^{-1}\sum_\epsilon v^\epsilon.
$$

A mesh of spacing $\epsilon$ and invariance bound the discarded measure by $C_P(2+\ell/\epsilon)\epsilon^2\le C_P s$, since the area of a tip neighborhood of radius $(K+7)\epsilon$ is $O_P(\epsilon^2)$. The negative sign in $V_{-a}$ makes $g_\epsilon$ supported in $B_\epsilon$. Indeed, if $\Phi^{-a}z$ belongs to $H_\epsilon$ for any such $a$, the segment tested at time $a$ contains $z$ in $B_\epsilon$. From the endpoint formula $D_\lambda g_\epsilon=(1-V_{-\ell})(1_{H_\epsilon}w)/\ell$,

$$
\|g_\epsilon\|_2,\ \|v^\epsilon\|_2\le\sqrt M,\qquad
\|D_\lambda g_\epsilon\|_2,\ \|D_\lambda v^\epsilon\|_2
\le 2/T+C_P\epsilon/\sqrt s\le C_P\epsilon/\sqrt s.
\tag{8}
$$

Indeed the endpoint difference for the uncut $w$ has norm at most $2\ell/T$ and the removed part has norm at most $C_P\sqrt s$. In $L^1$ one has $\|g_\epsilon-w\|_1\le C_P s+2\ell/T$. Moving the smoothing to $f$ in the inner product costs at most $C_P\epsilon$ since only strips along the seams and box cuts contribute and $|g_\epsilon|\le1$. Thus by choosing $c_P$ small and then $T$ large, uniformly in all other parameters,

$$
|\langle v,f\rangle|\ge M/2,\quad
\|v\|_2\le\sqrt M,\quad
\|D_\lambda v\|_2\le C_P T^{-1/4}\sqrt N. \tag{9}
$$

For every $m$ we now have the uniform estimate

$$
|\langle D_\lambda v,A_m v\rangle|\le C_P N^{-1/2}. \tag{10}
$$

In the double sum, terms with the derivative $D_\lambda$ on the finer or equal scale $\epsilon\le\delta$ cost at most $C_P(\epsilon/\delta)\sqrt{M/s}$ by (8) and the derivative bound. Their total before division by $n^2$ is $O_P(n)$. For the opposite ordering fix the finer input $v^\epsilon$. By (6), the sum of absolute pairings with $D_\lambda v^\delta$ over $\delta>\epsilon$ is at most

$$
\frac{C_P}{\sqrt s}\sum_{\delta>\epsilon}
\delta\|\nabla_x S_\delta v^\epsilon\|_{L^2(B_\delta)}
\le C_P\sqrt{n M/s}
$$

by Cauchy–Schwarz and (7). Dividing the combined sums by $n^2$ gives (10). This step avoids assuming that a single scaled derivative tends to zero in operator norm.

## 4. Uniform estimates at every temporal frequency

Use $x_j,b_j$ for the averaged $v$ of (9), and put $\eta=N^{-1/2}$. Substituting (10) into (5) at $m=j-1$ and completing the square gives

$$
x_j^2+\|2P_+v_{j-1}-i\lambda v_j\|_2^2
\le \lambda^2 b_j^2+C_P\eta. \tag{11}
$$

Alternatively, substitute $i\lambda v_j=P_+v_{j-1}+P_-v_{j+1}-(D_\lambda v)_j$ in (5). The $x_{j-1}^2$ term cancels. Hence

$$
x_j^2\le x_{j-1}x_{j+1}+2\|D_\lambda v\|_2 x_{j-1}+C_P\eta
\le \tfrac12(x_{j-1}^2+x_{j+1}^2)+C_P(1+\lambda^2)\eta. \tag{12}
$$

Here (11) and (9) control the error even for unbounded $\lambda$. For any integer $k\ge1$, add $C_P(1+\lambda^2)\eta (i-j)^2$ to $x_i^2$ with a sufficiently large constant. By (12) this gives a convex sequence in $i$. Its value at $j$ is bounded by its symmetric average over $[j-k,j+k]$. By (11) the sum of $x_i^2$ there is at most $\lambda^2 M+C_P(2k+1)\eta$. We obtain

$$
x_j\le C_P\left(|\lambda|\sqrt{M/k}+(1+|\lambda|)k N^{-1/4}\right).
\tag{13}
$$

We next quantify the role of the reference seam. Identify a single angular mode with its two complex coefficient functions on the faces. Their $L^2$ gradient norms combined in probability normalization give $x_j$. Denote their face means by $a_1,a_2$. Poincaré's inequality on the fixed connected Lipschitz polygon and its $H^1$ trace inequality bound the $L^2$ distances to these means, both on the faces and along every side, by $C_P x_j$. Traces on side $i$ match up to the phase $e^{\pm 2\pi i j\alpha_i}$ because the bundle coordinates differ by a rotation. Consequently

$$
|a_1-a_2|\le C_P x_j,\qquad
|1-e^{2\pi i j\alpha_i}|\,|a_2|\le C_P x_j.
$$

For $|j|\le J$, $q\nmid j$, (1) gives $b_j\le C_P x_j/d$. For $q\mid j$, including $j=0$, the sum of the two face means of the coefficients of $f_j$ vanishes. Indeed the second face reverses $\theta$, so the two original means are the coefficients at $j$ and $-j$ of the position average. The dihedral projection subtracts their arithmetic mean on each face at these indices. Thus pairing with $f_j$ kills the common constant pair, and subtracting $(a_1,a_1)$ costs at most $C_P x_j$ in norm. In both cases

$$
|\langle v_j,f_j\rangle|\le C_P\|f_j\|_2\, x_j/d. \tag{14}
$$

When $|\lambda|\le d$, use (13) in (14). When $|\lambda|>d$, instead use $|\lambda| b_j\le(x_{j-1}+x_{j+1})/2+\|D_\lambda v\|_2$ together with (13). The same bound follows in either case,

$$
|\langle v_j,f_j\rangle|
\le C_P\|f_j\|_2\left(\sqrt{M/k}+kN^{-1/4}/d\right)\qquad (|j|\le J).
$$

The arc Fourier coefficients and their group projections satisfy $\|f_j\|_2\le C/(1+|j|)$ uniformly. Write $l=1+\log J$. Using (9), Parseval for the tail, and then Young's inequality gives

$$
M\le C_P\left(l\sqrt{M/k}+lkN^{-1/4}/d+\sqrt{M/J}\right)
\quad\Longrightarrow\quad
M\le C_P\left(l^2/k+lkN^{-1/4}/d+J^{-1}\right).
$$

Take $k=\lceil\sqrt d\,N^{1/8}\rceil$ when $\sqrt d\,N^{1/8}\ge1$. Otherwise $E(T,J,d)\ge1$. Including also the initially discarded small $M$ case proves

$$
\sup_{\lambda\in\mathbb R}
\left\|T^{-1}\int_0^T e^{-i\lambda t}U_t(F_A-G_A)\,dt\right\|_2^2
\le C_P E(T,J,d). \tag{15}
$$

## 5. From spectral mass to a uniform estimate on time blocks

Let $a=F_A-G_A$. For the spectral resolution $\mathsf P$ of $U_t$ with multiplier $e^{it\xi}$, (15) bounds $\|\mathsf P(I)a\|^2$ by $C_P E(T,J,d)$ on every frequency interval $I$ of length $1/T$. Indeed the averaging multiplier centered at the midpoint has modulus bounded below by $1/2$ throughout $I$. For $|\xi-\lambda|\le 1/(2T)$, the real part of every integrand in the multiplier is at least $\cos(1/2)$.

For any $b\in L^2$ and any interval $W$ of length $T$,

$$
T^{-1}\int_W|\langle U_t a,b\rangle|^2\,dt
\le C_P E(T,J,d)\|b\|_2^2. \tag{16}
$$

To verify this, write the correlation as the Fourier transform of $\sigma=\langle\mathsf P(\cdot)a,b\rangle$. On $I_j=[j/T,(j+1)/T)$ its total variation is at most $\|\mathsf P(I_j)a\|\,\|\mathsf P(I_j)b\|$ by Cauchy–Schwarz on partitions. Majorize the interval indicator by a translated Gaussian of scale $T$ times an absolute constant. The Fourier kernel after division by $T$ is bounded on $I_j\times I_k$ by $C(1+|j-k|)^{-2}$, independently of the translation. Summation gives an upper bound $C\sum_j|\sigma|(I_j)^2$ as asserted. By time reversal (16) also works with $a$ in the second slot.

Subtracting the correlation of the two projected functions from $C_{AB}$ leaves the sum of the correlations for $(F_B-G_B,F_A)$ and $(G_B,F_A-G_A)$ in moving and test order. Both satisfy (16) with uniformly bounded other factor. Their sum has mean square at most $C_P E(T,J,d)$ on every $W$.

The box indicators have an $L^1$ net of size at most $C_P u^{-6}$ at tolerance a sufficiently small constant times $u$. Each coordinate strip has area bounded by a constant times its width. Two further parameters fix the arc. Centering, positional averaging and group averaging change the $L^1$ distance by at most fixed factors. Correlations are Lipschitz in this distance since every factor is bounded by one. The time dependence is uniformly Lipschitz too. Over a short time $h$, a box indicator can change only starting in a strip of width $|h|$ along a rectangle cut or the polygon boundary. For $G_B$ only boundary strips matter. Invariance transfers these $O_P(|h|)$ estimates to every starting time. Thus use two box nets and at most $C_P(1+L)/u$ shifts to cover $[-L,L]$ with sufficiently small mesh. If (2) holds, at a net pair and a mesh shift the deviation exceeds $u/2$. Apply (16) on the translated windows, Chebyshev's inequality and a union bound. The exponent is $12+1+2=15$. Continuity also allows all suprema to be taken over countable dense parameters.

## 6. The finite grid and reflection error

For an arc occupying fraction $\beta$ of the circle, a randomly shifted regular $q$-grid counts either $\lfloor q\beta\rfloor$ or $\lceil q\beta\rceil$ points in the arc, up to null endpoints. Its expected count is $q\beta$. The variance of the normalized count is

$$
q^{-2}\{q\beta\}(1-\{q\beta\}),
\tag{17}
$$

where braces denote fractional part. The extra average under $\theta\mapsto-\theta$ contracts $L^2$, with equality for an arc symmetric about zero. The position factor is the area fraction of the rectangle. Hence $\|G_A\|_2^2\le1/(4q^2)$, attained with full position range and a symmetric arc of fraction $1/(2q)$. It follows that

$$
\sup_{A,B}|K_q(A,B)|=1/(4q^2),\qquad
|\langle U_tG_B,G_A\rangle|\le 1/(4q^2).
$$

For the specified quarter-circle sector the value of $K_q(A,A)$ is $3/(16q^2)$ for odd $q$, $1/(4q^2)$ for $q\equiv2\bmod4$, and zero for $4\mid q$.

To control an imperfect grid, $G_B$ is unchanged under reflection about any line of angle $\pi p_i/q$. If the true side angle differs by at most $\pi\delta$ modulo $\pi$, the reflected arguments differ by at most $2\pi\delta$ modulo $2\pi$. In normalized angular $L^1$ the difference of these two reflected values is at most $2\delta$, by the symmetric difference of two translated arcs and averaging. Write $\mathbf n_i$ for the exterior normal and $\mathbf e_\theta=(\cos\theta,\sin\theta)$. The expected sum of absolute jumps over $0<t'\le t$ for $t>0$ is

$$
\frac{t}{|P|}\sum_i |s_i|
\int_{S^1}(\mathbf e_\theta\cdot\mathbf n_i)_+
\,|G_B(2\pi\alpha_i-\theta)-G_B(\theta)|\,\frac{d\theta}{2\pi}
\le C_P t\delta,
$$

where $s_i$ is the side. Indeed the incoming flux formula follows by parametrizing initial states backwards from a collision by side arclength, incoming angle and elapsed time. In a free-flight chart the absolute Jacobian is the displayed normal speed. Earlier reflections preserve volume, and partitioning by finite side words counts each collision with its multiplicity. This argument requires neither independence of impacts nor a uniform bound on their number. Between impacts $G_B$ is constant. Invariance handles negative times, giving $\|U_tG_B-G_B\|_1\le C_P |t|\delta$. Combining this with (2), and using the attaining arc for the reverse bound on $D$, finishes Theorem 1.

## 7. Consequences for fixed sets and parameter families

For the approximants of Corollary 3 take $J=q^{64}$, $d=1/(2q)$. Primitivity gives, for nonmultiples up to $J$, $\Delta_m\ge 1/q-J\delta\ge d$. For $\log T\ge q^{512}$ the error $E$ is at most $C(1+\log q)^2 q^{-63.5}$. Take $L=q^4$ and $u=q^{-3}/2$. The exceptional fraction is bounded by

$$
C_P(1+\log q)^2 q^{4+45-63.5}=O_P(q^{-13}).
$$

The drift over the enlarged window is bounded by $C_P(\exp(2q^{512})+q^4)\exp(-3q^{512})<q^{-3}/2$ for large $q$. This proves (4) by (17). The choice $512$ leaves room for the box nets, the continuum of shifts and the squared-error estimate. No assertion of a polynomial observation time is intended. In particular, entire time intervals of length $2q^4$ with the stated estimates exist arbitrarily far out.

Here are the parameter details. Use the open space of labeled simple polygons with a fixed number of sides, positive lengths and no straight vertices, in vertex coordinates. For each lower bound on $q$, the union of the **strict** approximation neighborhoods over larger odd primitive denominators is open and dense. To see density, approximate the relative edge directions by multiples of $\pi/q$ with $q$ an arbitrarily large odd prime, retaining the oriented lifts of the edge directions. At least one edge stays nonparallel to the first, ensuring primitivity for prime $q$. Fix all lengths except two belonging to nonparallel edges. Solve the two linear closure equations for those two lengths. The solution stays positive and close to the original by continuity of the invertible two-column system. Simplicity and the vertex conditions persist. Thus even the exact grid centers are dense. Intersect over all lower bounds on $q$ and apply Baire's theorem. No rational table remains, since a fixed rational direction vector of least denominator $b$ would differ in at least one coordinate by at least $1/(bq)$ from any distinct grid vector, while equality of primitive vectors forces $q=b$.

For any prescribed $r(t)>0$ tending to zero choose $S_q\ge\exp(q^{512})$ such that $r(t)\le q^{-4}$ for all $t\ge S_q$. Further shrink the strict radius for denominator $q$ to the minimum of $\exp(-3q^{512})$ and $q^{-5}/(3S_q+q^4)$. The same density proof works. Apply Theorem 1 on $[S_q,2S_q]$ with the same $J,d,L,u$. The new drift is $O_P(q^{-5})$ even when $S_q$ exceeds the horizon in (4). The fixed sector has covariance at least $3/(16q^2)-q^{-3}$ at good centers. The ratio to $r$ is unbounded. This is a separate residual family for each prescribed rate.

For right triangles take a leg as reference side. The two remaining line angles are $\pi/2$ and an angle determined by one free acute angle, up to sign modulo $\pi$. Use $q=2p$ with $p$ an arbitrarily large odd prime. The perpendicular side has numerator $p$ and the acute angle can be approximated by $a\pi/(2p)$ with $0<a<p$. This gives a primitive vector on a dense set in the one-parameter family. The preceding argument applies with the fixed-sector coefficient $1/4$ in place of $3/16$. The arithmetic distinction matters because the same fixed sector has zero projected variance for denominators divisible by four.

## 8. Relation to prior work

1. [Dettmann, *Recent advances in open billiards with some open problems*, Open problem 6](https://arxiv.org/pdf/1007.4166). This asks the existence question posed in [PC-14345](https://openrsi.foundation/openrsi-physics/commons/p/PC-014345/).
2. [Chaika and Forni, *Weakly mixing polygonal billiards*, Annals of Mathematics 203 (2026), 695–735](https://annals.math.princeton.edu/2026/203-3/p01), DOI [10.4007/annals.2026.203.3.1](https://doi.org/10.4007/annals.2026.203.3.1). The journal abstract states dense $G_\delta$ weak mixing on the unit tangent bundle. The mixing question is in [preprint v2, Section 1.2, Question 1.6](https://arxiv.org/pdf/2003.00890v2). The all-irrational triangle assertion belongs to the next source.
3. [OpenAI, *Weak mixing of triangular billiards with an irrational angle*, October 5, 2026](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Weak-mixing-of-triangular-billiards-with-an-irrational-angle-October-5-2026/weak-mixing-triangular-billiards.pdf). Theorem 1.1 concerns every nondegenerate irrational triangle. Sections 3–4 supply the angular energy cancellation and whole-segment cutoff used here.
4. [Xiyu Hu, *Holonomy and invariant functions on Euclidean cone surfaces with an application to polygonal billiards*, v2](https://hexagonmath.org/pdf/2612.02169v2). The finite holonomy projection and the obstruction to a uniform single-scale smoothing estimate (Proposition 4.2) are relevant here.
5. [Xiyu Hu, *Weak Mixing of Polygonal Billiards and Spectral Rigidity of Euclidean Cone Surfaces*, v2](https://hexagonmath.org/pdf/2612.05241v2). Corollary 1.2 gives the weak-mixing criterion for simple polygons. Sections 3–5 develop the two-radius energy method and discrete convexity from [3]. Equations (5) and (6) above implement these ingredients.
6. [Dave Goel, *Almost Every Billiard Path Fills Its Polytope Evenly, in Every Dimension*, v1](https://hexagonmath.org/pdf/2612.09052v1). This broader weak-mixing theorem leaves strong mixing in Open Question 7.2.
7. [R. B. do Carmo and T. Araújo Lima, *Mixing Property of Symmetrical Polygonal Billiards*](https://arxiv.org/pdf/2308.06251). Their evidence concerns finite numerical correlations. The present bounds involve the full phase space and do not infer a limiting property from a power-law fit.

The specific additions here are (7) and the finite averaging leading to (10), the uniform spectral bound (15) after subtracting a finite angular projection even on an irrational table, and the resulting exceptional-time estimate and two-sided block profiles. The qualitative existence of a residual obstruction to a prescribed rate can also be approached by continuity from rational tables. The quantitative estimates give explicit scales and errors in terms of angle approximations on the actual table.
