# From fast Hofer returns to smooth periodic graphs

## 1. Results

Let $(Y^{2n+1},\omega,\theta)$ be a closed conformal Hamiltonian manifold as in [PC-8133](https://openrsi.foundation/openrsi-physics/commons/p/PC-008133/). Thus $\ker\omega=\operatorname{span}\{R\}$, $\theta(R)=1$, $d\omega=0$ and $d\theta=c\omega$, $c\ge0$. Write $\phi^t$ for the flow of $R$. Fix a metric and define

$$
\begin{aligned}
E_k(T)&=T\inf\{\|u\|_{C^k(Y)}:\ \phi_{Y_u}^{T}=\mathrm{id}\},\\
B(T)&=2+T+\max_{|s|\le T}\|D\phi^s\|_\infty,\\
\lambda&=\lim_{t\to\infty}t^{-1}\log\max(1,\|D\phi^t\|_\infty,\|D\phi^{-t}\|_\infty).
\end{aligned}
$$

An empty infimum is infinite. The limit exists by subadditivity. A period need not be primitive. Since isomorphisms preserve periods, taking the infimum over all $T$-periodic structures in the question and then over their graph identifications gives exactly $E_0(T)$ after multiplying by $T$. All estimates below concern one fixed reference structure. They do not bound derivatives of the given periodic witnesses.

**Theorem 1 (same-period approximation).** Suppose $T_i\to\infty$, $0<\epsilon_i\to0$ and $E_0(T_i)\le\epsilon_i$. Assume

$$
\log B(T_i)=o(\log(1/\epsilon_i)). \tag{1}
$$

There are smooth functions $u_i$ for which $Y_{u_i}$ is $T_i$-periodic and, simultaneously for every fixed integer $k\ge0$ and $0<p<1$,

$$
T_i\|u_i\|_{C^k}+\|\phi^{T_i}-\mathrm{id}\|_{C^k}
=O_{k,p}(\epsilon_i^p). \tag{2}
$$

Map differences are taken in a fixed smooth embedding. The same conclusion holds if (1) is replaced by the single exponential condition

$$
\liminf_i T_i^{-1}\log(1/\epsilon_i)>\lambda. \tag{3}
$$

In fact (3) forces $\lambda=0$. In particular, super-exponentially accurate Hofer near-periodicity suffices with no given derivative bound. For polynomial derivative growth, accuracy faster than every inverse power of the period suffices.

**Theorem 2 (Hamiltonian returns alone).** Let $f$ be a Hamiltonian diffeomorphism of a closed symplectic manifold $(M,\sigma)$, and let $Y=([0,1]\times M)/((1,x)\sim(0,f(x)))$ carry the forms induced by $\sigma$ and $dt$. In Theorem 1 one can replace the entire hypothesis on $E_0$ by

$$
T_i=q_i\in\mathbb N,\qquad \|f^{q_i}\|_{\mathrm{Hofer}}\le\epsilon_i .
$$

Use (1) or (3), with the derivative bounds and exponent computed from the integer iterates of $f$. In addition to (2), there are Hamiltonian diffeomorphisms $g_i$ with $g_i^{q_i}=\mathrm{id}$ and $q_i\|g_i-f\|_{C^k}=O_{k,p}(\epsilon_i^p)$ for all fixed $k,p$ as above. No periodic approximant is required as input here. The same conclusions hold for a connected fiber with the spectral norm $\gamma(f^{q_i})$ in place of the Hofer norm, in the convention of [Joksimović–Seyfaddini, Section 2.2](https://arxiv.org/pdf/2207.11813v3).

For instance, this applies to the super-exponentially Hofer-rigid maps in [Joksimović–Seyfaddini, Theorem 8](https://arxiv.org/pdf/2207.11813v3). Their Corollary 4 gives uniform recurrence of iterates. Constructing nearby finite-order maps and periodic graphs requires a further step. Section 6 gives an example showing why replacing $B(T)$ in (1) by $2+T$ would fail for the return estimate.

### Scope of the question

For $c>0$ the literal product-only implication already follows from the rescaling in [Qian, PC-6600, #9888](https://github.com/OpenRSI-Foundation/physics-commons/issues/9888) and its [fixed proof](https://github.com/QingyunQian/OpenProblemHunter/blob/838644c78803e974a8a6d6e6f6fb07c7fa19f99d/problems/PC-006600-solution/proof.md). Indeed, one periodic graph $Y_v$ of period $P$ gives graphs $v+c^{-1}\log(T/P)$ of period $T$. Their weighted norms tend to zero in every order as $T\downarrow0$. These labels diverge in uniform norm. Our result for $c>0$ keeps the prescribed large periods and gives actual smooth convergence.

For $c=0$, possible graph periods lie in a discrete subgroup of $\mathbb R$ by the flux argument in Section 5. For either $c$, periods in a compact subinterval of $(0,\infty)$ with $E_0(T_i)\to0$ have a subsequence limiting to an actual period of $Y$, by (5) below. The unrestricted question for $c=0$ therefore reduces to large periods.

[Alizadeh–Shelukhin, Theorem C and Theorem 7.8](https://arxiv.org/pdf/2610.12279v1) exclude spectral recurrence for the non-affine moment-map Hamiltonians under their monotone toric hypotheses. By (15) below and domination of the spectral norm by the Hofer norm this rules out even the premise on their unit mapping tori. Our estimates concern the recurrent regime. We leave open large-period witnesses with only $E_0(T_i)\to0$ and no suitable rate. The noncollapsing version for $c>0$ also remains open in this range.

## 2. Displacement from the graph cost

The proof first makes the reference return small, then changes the vector field to close up exactly. Section 4 constructs the action without any symplectic hypothesis. Section 5 is essential because the new vector field must be the Reeb field of a graph, up to conjugacy.

We use the conventions of [Chaidez–Tanny, Definitions 2.30, 2.34, 2.41 and 5.13, Remark 5.14](https://arxiv.org/pdf/2312.17211v1). The defining Lie derivative and initial value give

$$
\Omega=e^{cr}(dr\wedge\theta+\omega),\qquad
\theta_v=e^{cv}\theta,\qquad \omega_v=e^{cv}(\omega+dv\wedge\theta).
$$

Indeed $d\theta=c\omega$ makes $\Omega$ closed. Write $\iota_{X_H}\Omega=-dH$ and let $F(0)=0$, $F'(r)=e^{cr}$. For $H_v=F(r-v(y))$ the flow is

$$
\Phi_v^t(r,y)=
\big(r+v(\phi_v^t y)-v(y),\ \phi_v^t y\big), \tag{4}
$$

where $\phi_v^t$ is the Reeb flow of $Y_v$. To check this, put $Z=R_v$. Then $\theta(Z)=e^{-cv}$ and $\iota_Z\omega=e^{-cv}dv-dv(Z)\theta$. Contracting $\Omega$ with $Z+dv(Z)\partial_r$ gives $-dH_v$. Thus a period of the graph is a period on the entire cylinder.

Suppose $E_0(T)\le\epsilon$ and $2\epsilon/T$ is small. For $\epsilon>0$ choose a witness $v$ with $T\|v\|_\infty\le2\epsilon$. The relative path $(\Phi_0^t)^{-1}\Phi_v^t$, $0\le t\le T$, is generated by $(H_v-H_0)\circ\Phi_0^t$. Multiply this Hamiltonian by a cutoff equal to one on $|r|\le2$ and zero on $|r|\ge3$. By (4) all relative trajectories starting at $|r|\le1$ stay in the unmodified region. The mean value theorem bounds the resulting Hofer length by $C\epsilon$. Its time-$T$ map on the inner slab is $(r,y)\mapsto(r,\phi^{-T}y)$. Inverting, we obtain a compactly supported Hamiltonian map agreeing there with the positive return. Every positive $m$-th power therefore agrees there with the time-$mT$ return and costs at most $Cm\epsilon$.

We use the energy-capacity inequality of [Lalonde–McDuff, Theorem 1.1(ii) and Remark 2.3](https://arxiv.org/pdf/math/9306216v1). Displacing a compact set containing a symplectic ball of radius $a$ in its interior costs at least $\pi a^2/2$ in ordinary Hofer norm. This version allows the open cylinder. By finitely many Darboux charts, a small closed metric ball of radius $\rho$ centered on $r=0$ contains such a ball of radius $b\rho$ for a uniform $b>0$. We use a product metric.

Let $d_T=\max_y d(\phi^T y,y)$ and $L_\pm=\max(1,\|D\phi^{\pm T/2}\|_\infty)$. Assume $d_T>0$ and choose a maximizing point $y$. Center a ball at $(0,\phi^{T/2}y)$ of radius $\rho=b' d_T/(L_++L_-)$. Take $b'>0$ small enough for the chart bound and the slab. The forward and backward half-time images are disjoint since their radii about the two endpoints sum to at most $b'd_T$. The return displaces the backward image, which contains a symplectic ball of unchanged capacity. Hence

$$
d_T\le C(L_++L_-)\sqrt{\epsilon}. \tag{5}
$$

The zero-cost case follows by taking arbitrarily small $\epsilon$. This argument uses a ball at the midpoint in place of the initial-point ball of the displacement estimate in [Joksimović–Seyfaddini, Theorem 1 and Claim 13](https://arxiv.org/pdf/2207.11813v3).

For Theorem 2 use the same argument on $M$ with $f^{q}$ itself and split $q$ into $\lfloor q/2\rfloor$ and $\lceil q/2\rceil$. Center the ball at the first intermediate iterate, then use the inverse of the first segment and the forward second segment. The cost of $(f^q)^m$ is at most $m\epsilon$. These are exactly the two displacement inputs used below. For the spectral version, $\gamma((f^q)^m)\le m\gamma(f^q)$ and displacing a symplectic ball of radius $a$ gives $\gamma\ge\pi a^2$ by [Joksimović–Seyfaddini, (4)](https://arxiv.org/pdf/2207.11813v3). The ball estimate also follows from [Usher, Propositions 3.1 and 4.1](https://arxiv.org/pdf/0808.1592v1) by testing with negative slow radial bumps supported inside the ball, of depth approaching $\pi a^2$ and absolute slope less than one in the coordinate $\pi|z|^2$. Such slopes exclude every nonconstant orbit of period at most one. Take the infimum of the sum of the forward and inverse spectral invariants over generators of the displacing map.

## 3. From displacement to smooth return

We give the estimates for the flow. They apply verbatim to the integer-time bounds for $f$ using the split specified above. Work componentwise if needed. A compact manifold has finitely many components.

**Derivative bounds.** Each fixed spatial derivative of $\phi^s$, $|s|\le T$, is bounded by a fixed power of $B(T)$ times a constant depending on its order. Also, for each $a>\lambda$,

$$
\|D^2\phi^{\pm T}\|_\infty\le C_a e^{2aT}. \tag{6}
$$

Here and below we can use covariant derivatives for a fixed connection. For details, split the interval into unit steps and one remainder. All fixed jets of individual steps are uniformly bounded. In the order-$j$ chain rule the highest derivative of the partial composition is transported linearly by the derivative of the next step. All other terms are products of lower derivatives of the partial composition and bounded derivatives of the step. Unroll this linear recurrence. Each transport from an intermediate step to the end is a single first derivative over a subinterval, bounded by $B(T)$. Summing at most $T+1$ terms proves the polynomial bound by induction. At order two the summands are bounded by $C_a e^{a(T-l)}e^{2al}$ at step $l$, since first derivatives are at most $C_a e^{a|s|}$. The geometric sum gives (6). Fixed embedding or coordinate changes preserve these bounds.

**Exponential threshold.** Suppose (3) holds. Choose $\beta>\lambda$ with $\epsilon_i\le e^{-\beta T_i}$ eventually. Equations (5) and (6) give, for $\lambda<a<\beta$,

$$
d_{T_i}\le C_a e^{-(\beta-a)T_i/2},
\qquad
\max_{\pm}\|D\phi^{\pm T_i}\|_\infty
\le C_a\big(1+e^{(a-(\beta-a)/4)T_i}\big).
$$

The second inequality follows by first-derivative interpolation on the difference from the identity, using the same displacement for the inverse. If $\lambda>0$, taking $a$ sufficiently close to $\lambda$ gives an upper exponential rate strictly less than $\lambda$ on a subsequence, contradicting the defining limit. Thus $\lambda=0$, and $\log B(T_i)=o(T_i)$ gives (1). In particular, if $\lambda>0$, then for each $\eta>0$ and all sufficiently large $T$ we have $E_0(T)\ge e^{-(\lambda+\eta)T}$. The same lower bound holds for the return norms of Theorem 2 at integer times if the derivative growth exponent of $f$ is positive.

**Rate convention.** From now on suppress $i$. Call a nonnegative bound *subpower* if it is $O_\eta(\epsilon^{-\eta})$ for each $\eta>0$. Write $\mathcal S$ for errors that are $O_p(\epsilon^p)$ for every $0<p<1$. For smooth maps, the indicated bounds apply in every fixed derivative order unless an order is specified. Products of finitely many subpower bounds are subpower, and multiplying an $\mathcal S$ error by any such bound preserves $\mathcal S$. In particular $T$ and all the above jet bounds are subpower. On the fixed compact domain, a function with subpower jets and $\mathcal S$ values has $\mathcal S$ jets. Indeed, for $0<k<m$ use

$$
\|h\|_{C^k}\le C_{k,m}
\left(\|h\|_\infty^{1-k/m}\|h\|_{C^m}^{k/m}+\|h\|_\infty\right)
$$

and then take $m$ sufficiently large for each desired $p$. This interpolation estimate follows in finite charts by Taylor expansion at a variable step size and balancing the two terms. It holds uniformly for Euclidean targets of varying dimension by testing against unit linear functionals.

**Improving the square root.** Let $P=\phi^T$ (or $P=f^q$), fix an embedding $j$ into Euclidean space and put

$$
w=j\circ P-j,\qquad d=\|w\|_\infty,\qquad h=d+\|Dw\|_\infty.
$$

Intrinsic distance and chord distance are uniformly comparable on the embedded compact manifold. By (5) and interpolation, $h\to0$. If $d=0$ there is nothing to prove. Otherwise take $m=\lfloor b/h\rfloor$ with a sufficiently small fixed $b>0$. At a maximizer $x$ for $|w|$, all $P^l x$, $0\le l<m$, lie within intrinsic distance $Cld$ of $x$. Therefore $|w(P^l x)-w(x)|\le Chld\le d/2$. Telescoping in the embedding gives displacement at least $md/2$ in chord distance. Moreover the chord Lipschitz constant of $P$ is at most $1+Ch$ by the definition of $w$. Thus $P^m$ has uniformly bounded Lipschitz constant. It displaces a small ball of radius $b''md$ at $x$, with a uniform $b''>0$. In the flow case use the corresponding product metric ball at $(0,x)$ in the inner slab. Since $md\le b$, the chart and cutoff restrictions hold.

The energy bound on powers now gives $(md)^2\le C m\epsilon$ and hence $d^2\le C\epsilon h$. Interpolation with any fixed order $l\ge2$ gives $h\le C_l d^{1-1/l} B(T)^{A_l}$ for finite $A_l$. Consequently

$$
d^{1+1/l}\le C_l\epsilon B(T)^{A_l}. \tag{7}
$$

Taking $l$ large proves $d\in\mathcal S$. Interpolation gives $\mathcal S$ in all fixed orders. Thus using powers improves the initial square-root estimate to every exponent below one.

For a mapping torus, $\phi^q$ in the usual product strips is $(t,x)\mapsto(t,f^q x)$. In strips crossing the seam one uses the same formula, since $f^q$ commutes with $f$. For all other $|s|\le q$, the derivatives are controlled by the corresponding integer powers up to $q$ and a bounded number of extra factors $f^{\pm1}$. Conversely, restricting to a section recovers the integer estimates. Thus the return and growth bounds just proved for the map give exactly the inputs needed for the flow in the next section.

## 4. Making the return exact

We prove the following smooth statement. Suppose all fixed jets of $\phi^s$, $|s|\le T$, and the time scale $T\to\infty$ have subpower bounds, and $\phi^T-\mathrm{id}\in\mathcal S$ in all orders. Then there is a genuine smooth action $a_b$ of $\mathbb R/\mathbb Z$ on $Y$ such that

$$
a_b-\phi^{Tb}\in\mathcal S\quad(0\le b\le1),\qquad
V-R\in\mathcal S,\quad V=T^{-1}\partial_b a_b|_{b=0}. \tag{8}
$$

For the first estimate all spatial derivatives are uniform in $b$. In particular $V$ is $T$-periodic. We use the normal-projection idea of [Weinstein, Section 4 and Appendix A](https://arxiv.org/pdf/math/9908133v2), giving the estimates here because the orbit embeddings and their ambient dimensions vary.

### 4.1. A finite-dimensional orbit embedding

With a fixed embedding $j:Y\longrightarrow\mathbb R^D$, take the Fourier projection of the segment
$h_x(t)=j(\phi^{Tt}x)$, $0\le t\le1$, onto the modes $|l|\le N$, where $N=\lceil B(T)^{10}\rceil$. Denote the resulting map by $J(x)$ in the real Euclidean space of vector-valued trigonometric polynomials with the $L^2$ norm. The segment need not match at its ends. Let $S_b$ be the orthogonal shift by $+b$ of the argument and $A$ its infinitesimal generator, with $\|A\|\le2\pi N$.

All fixed jets of $J$ are subpower by orthogonal projection. The full segment separates any two points by at least $c_0 d(x,y)/B(T)$ in $L^2$, by the inverse derivative bound for the flow and the embedding's chord bound. Integration by parts bounds the spatial derivative of each nonzero Fourier coefficient by $C B(T)^2/|l|$, including the endpoint term. Indeed $\partial_t D_x h_x=T D(dj(R))_{\phi^{Tt}x}D\phi^{Tt}_x$. Thus the discarded tail has first spatial derivative of $L^2$ norm at most $C B(T)^2/\sqrt N$. Integrating the tail derivative along a minimizing geodesic bounds the lost separation by $C B(T)^{-3}d(x,y)$. Hence for large $T$

$$
|J(x)-J(y)|\ge b_0 B(T)^{-1}d(x,y). \tag{9}
$$

The estimate is within a connected component, which suffices since we can perform the construction separately. It also bounds the smallest singular value of $DJ$ from below.

The identities needed for the circle action are

$$
S_b J(x)-J(\phi^{Tb}x)\in\mathcal S,\qquad
AJ-T\,DJ\,R\in\mathcal S. \tag{10}
$$

For the first, shift the original segment modulo one before projecting. Only the wrapped portion differs from the longer flow, by inserting $\phi^T$ at the end of a flow of duration at most $T$. The error is $\mathcal S$ in spatial derivatives uniformly in $b$. For the second, integrate $\partial_t h_x$ by parts in each Fourier coefficient. Indeed $\partial_t h_x=T D_xh_x R(x)$ by flow invariance of $R$. With Fourier coefficients defined using $e^{-2\pi i l t}$, each coefficient of $AJ-T\,DJ\,R$ is $j(x)-j(\phi^T x)$, of total norm at most $\sqrt{2N+1}$ times the jump. This controls the generator without differentiating a discontinuous periodic extension as an ordinary smooth function.

### 4.2. An invariant normal graph with all jet estimates

Let $K=J(Y)$ and let $\Pi$ be nearest-point projection to $K$. We give details on uniformity. There is a tube of radius $r$ with $1/r$ subpower on which $\Pi$ is single-valued, smooth and has subpower bounds on every fixed derivative, in operator norm. To see this, write $m_0=b_0/B(T)$ and let $M_0\ge1$ bound the first two coordinate derivatives of $J$ in fixed charts, absorbing the chart constants. For $z$ within $r$ of $J(x)$, any minimizer lies within $2r/m_0$ of $x$ by (9). Use a convex coordinate ball about $x$ of radius $C r/m_0$ containing all such points. There the Hessian of $\tfrac12|J(y)-z|^2$ is

$$
(DJ)^*DJ+\langle J(y)-z,D^2J\rangle.
$$

The first term is bounded below by a fixed multiple of $m_0^2 I$, and the second has norm at most $C' M_0^2 r/m_0$. Taking $r$ a sufficiently small constant times $m_0^3/M_0^2$ proves strict convexity and uniqueness. Implicit differentiation of $(DJ)^*(J(y)-z)=0$ gives the claimed bounds because each differentiation only uses a finite number of subpower factors and the inverse Hessian. For a normal displacement of size less than $r$, the foot point is already a critical point, so strict convexity makes it the nearest point. The same implicit estimates bound the coordinate map $J^{-1}\Pi$. At $J(x)$, $D\Pi$ is the tangent projection $P_x$. Throughout the tube $D\Pi$ is symmetric since $z-\Pi(z)$ is the gradient of half the squared distance.

On the invariant open set where every $S_bz$ lies in this tube define

$$
U(z)=\int_0^1 S_{-b}\Pi(S_bz)\,db.
$$

This set contains the tube of radius $r/2$ for all large $i$ by (10). The map $U$ is equivariant and $DU$ is symmetric. We claim

$$
U(J(x))-J(x)\in\mathcal S,\qquad DU(J(x))-P_x\in\mathcal S \tag{11}
$$

in values, uniformly in $x$. The first follows from (10) and the projection bound. For the second, $D\Pi(S_bJ(x))$ differs from $P_{\phi^{Tb}x}$ by an $\mathcal S$ error using the second derivative bound for $\Pi$. By spatial differentiation of (10) the two injections $S_bDJ_x$ and $DJ_{\phi^{Tb}x}D\phi^{Tb}_x$ differ by $\mathcal S$. Each has a left inverse of subpower norm by (9) and the inverse flow bound. The orthogonal projections to their ranges therefore differ by $\mathcal S$, by the formula $L(L^*L)^{-1}L^*$. Conjugate by $S_{-b}$ and integrate to obtain (11).

On a smaller tube, still of reciprocal subpower radius, $DU(z)$ is within $1/10$ of $P_x$ at every $z=J(x)+v$ with $v$ normal. This follows from (11) and the subpower bound for $D^2U$. Let $Q(z)$ be its spectral projection for the cluster about zero. It is smooth and equivariant wherever this separation holds. For example, integrate $(\zeta I-DU(z))^{-1}$ on $|\zeta|=1/2$ with the factor $1/(2\pi i)$. The resolvent has uniformly bounded norm there, so the derivatives of $Q$ are subpower. At $J(x)$, $Q$ differs from $I-P_x$ by $\mathcal S$ in values. Shrink the radius once more so that $\|Q(J(x)+v)-(I-P_x)\|<1/3$.

Consider the equivariant equation

$$
Q(z)(z-U(z))=0. \tag{12}
$$

On the normal fiber over $J(x)$ this is equivalent to the vanishing of

$$
H_x(v)=(I-P_x)Q(J(x)+v)\big(J(x)+v-U(J(x)+v)\big).
$$

Indeed $I-P_x$ is injective on the range of $Q$ there. By (11), $H_x(0)\in\mathcal S$ and $D_v H_x(0)$ differs from the fiber identity by $\mathcal S$. The term with $DQ$ here is multiplied by $J-U(J)$. The second derivative is subpower. Thus on a uniform ball of radius $\rho$ with $1/\rho$ subpower one has $\|D_vH_x-I\|\le1/2$ and $|H_x(0)|<\rho/4$. The contraction $v\mapsto v-H_x(v)$ gives a unique zero $v(x)$ there with $|v(x)|\le2|H_x(0)|$.

For clarity about derivatives on varying fibers, replace the equation by $P_x w+H_x((I-P_x)w)=0$ on the entire ambient vector space. Its derivative in $w$ at the zero has inverse norm at most two. The derivatives of $P_x$ are subpower by the same injection formula. Implicit differentiation now gives subpower spatial jets of $v(x)$ in all orders. Interpolating its values gives $\mathcal S$ in all orders. All tube and contraction choices used only finitely many low-order bounds. No choice of graph depends on the final derivative order.

Set $\widetilde J=J+v$. This is an embedding by the tubular projection, or by (9) and the small first derivative of $v$. Its image is invariant. Indeed every shift of $\widetilde J(x)$ is within $\mathcal S$ of $J(\phi^{Tb}x)$ by (10), so is strictly inside the uniqueness tube. It solves (12) by equivariance and therefore belongs to the normal graph. The inverse shift gives equality of the images.

Pull the shifts back by $\widetilde J$ to obtain $a_b$. By (9) and (10), $a_b-\phi^{Tb}$ is $\mathcal S$ in values. The relation $a_b=J^{-1}\Pi S_b\widetilde J$ gives subpower spatial jets, hence the full spatial estimate by interpolation. Finally

$$
T D\widetilde J(V-R)
=A\widetilde J-TD\widetilde J R\in\mathcal S
$$

by (10) and the subpower bound on $A$. Apply the left inverse $(L^*L)^{-1}L^*$ of $L=D\widetilde J$, whose jets are subpower by (9) and the smallness of $Dv$. This proves (8).

## 5. Returning to the graphical class

An action close to the Reeb flow still needs to be realized by a graph. We address this separately for the two types of structures.

**Contact case, $c>0$.** Average $\theta$ over $a_b$ to obtain $\bar\theta$. Since $\phi^s$ preserves $\theta$, (8) gives $\bar\theta-\theta\in\mathcal S$. The invariant form $\beta=\bar\theta/\bar\theta(V)$ is well-defined, contact and $\mathcal S$-close to $\theta$. Its Reeb field is $V$ by Cartan's formula. For $\beta_s=(1-s)\theta+s\beta$, solve

$$
Z_s\in\ker\beta_s,\qquad
\iota_{Z_s}d\beta_s|_{\ker\beta_s}=-\dot\beta_s|_{\ker\beta_s}.
$$

The inverses are uniformly bounded with all fixed derivatives, so $Z_s\in\mathcal S$. Its isotopy $\chi_s$ satisfies $\chi_1^*\beta=e^h\theta$, where $h$ is the integral of $\dot\beta_s(R_{\beta_s})\circ\chi_s$. Thus $h\in\mathcal S$ by the ordinary finite-time flow estimates. This is the contact form of the graph $u=h/c$. Its Reeb flow has period $T$.

**Closed stabilizing form, $c=0$.** On $X=S^1_r\times Y$ with $\Omega=dr\wedge\theta+\omega$, let $\Gamma\subset H^1(X;\mathbb R)$ be the group of fluxes of loops of symplectomorphisms. This group is discrete by [Ono, ICM 2006, Section 2.2, Conjecture 2.3 and Theorem 2.13, pp. 1065–1068](https://www.mathunion.org/fileadmin/ICM/Proceedings/ICM2006.2/ICM2006.2.ocr.pdf#page=1075). We use this theorem only on the fixed closed symplectic manifold $X$.

Each periodic graph $v$ gives a loop on $X$ by (4), since the formula descends modulo one. Its generator contracts $\Omega$ to $-dr+dv$, so

$$
-T[dr]\in\Gamma. \tag{13}
$$

Only the differential of $r-v$ is used on $X$. Since $[dr]\ne0$, (13) proves the discreteness assertion on possible periods. In the following argument (13) alone suffices in place of an input periodic graph.

Lift $a_b$ trivially in $r$ and denote its physical-time generator by $V_0=(0,V)$. Average $\Omega$ over the action to get $\bar\Omega$. This form is symplectic for large $i$ and $\bar\Omega-\Omega\in\mathcal S$ by (8). An explicit primitive of the difference is

$$
\xi=\int_0^1\int_0^b a_l^*\big(T(\iota_{V_0}\Omega+dr)\big)\,dl\,db .
$$

Indeed $d(dr)=0$ and Cartan's formula differentiates $a_l^*\Omega$. Since $\iota_{(0,R)}\Omega=-dr$, the integrand is $\mathcal S$ even after the pullback and factor $T$. It is independent of $r$. Solve $\iota_{Z_s}(\Omega+s\,d\xi)=-\xi$ and let $F_s$ be its isotopy. Then $F_1^*\bar\Omega=\Omega$, $F_1-\mathrm{id}\in\mathcal S$, and $F_s$ commutes with $r$-translations by uniqueness. For both isotopies here the jet estimates follow by differentiating the flow equation on $0\le s\le1$, starting with the uniformly small first derivative of the vector field and inducting on order.

The conjugated action $F_1^{-1}a_b F_1$ is symplectic for $\Omega$. Its physical generator $W$ is independent of $r$ and $W-(0,R)\in\mathcal S$. Its loop flux is $T[\iota_W\Omega]\in\Gamma$. By (13),

$$
T[\iota_W\Omega+dr]\in\Gamma,\qquad
T[\iota_W\Omega+dr]\longrightarrow0.
$$

The class is eventually zero by discreteness. Thus $\iota_W\Omega=-dr+du$ for a smooth real function $u$ on $X$. Averaging this primitive over the auxiliary circle makes it a function on $Y$. Fixing its additive constant on each component gives $u\in\mathcal S$, since $du\in\mathcal S$. Write $W=b\partial_r+Z$. Comparing coefficients gives $\theta(Z)=1$, $\iota_Z\omega=du-b\theta$ and, by evaluation on $Z$, $b=du(Z)$. Hence $\iota_Z(\omega+du\wedge\theta)=0$. The projected field is exactly $R_u$, and its time-$T$ map is the identity.

In both cases $T$ is subpower, so $T u\in\mathcal S$. This proves Theorem 1. If finitely many initial indices are excluded by the smallness requirements, take any periodic graph at those indices.

**Completion of Theorem 2.** On the mapping torus of a Hamiltonian $f$ there is always a period-one graph. Choose a Hamiltonian path generating $f^{-1}$ on the fiber, stationary with Hamiltonian zero near the ends. With our sign convention the negative of this Hamiltonian as graph label produces the path before gluing by $f$. Its return is the identity. Thus (13) holds for every integer $q$. The estimates in Sections 2–3 from the Hofer or spectral norm of $f^q$ supply the smooth return required in Section 4, and the flux argument applies. For the resulting graph, $dt(R_u)=1$. Its first return $g$ is $f$ composed with the fiber Hamiltonian flow of $-u$ over one unit of time. It satisfies $g^q=\mathrm{id}$ and $\|g-f\|_{C^k}\le C_k\|u\|_{C^{k+1}}$ for small labels by the same unit-time flow estimates. This proves all assertions.

## 6. Exact graph cost and a limit of the return argument

On the round sphere with area rescaled to one let $R_\alpha$ be rotation by $\alpha$ turns, and let $G$ be a smooth limit of smooth area-preserving conjugates of this **fixed** rotation. For its unit mapping torus we have the following formula at *every* integer $q\ge1$.

$$
\boxed{\quad E_0(q)=\tfrac12\|G^q\|_{\mathrm{Hofer}}
=\tfrac12\operatorname{dist}(q\alpha,\mathbb Z).\quad} \tag{14}
$$

The upper bound requires periodic graphs, even when only the norm of an iterate is given by the rotation formula.

**Graph normalization.** For any Hamiltonian monodromy $f$ on a closed connected fiber, the graph equation and gluing give

$$
E_0(q)=\frac q2\inf_{g\in\mathrm{Ham},\ g^q=\mathrm{id}}
d_{\mathrm{Hofer}}(f,g)
\ \ge\ \frac12\|f^q\|_{\mathrm{Hofer}}. \tag{15}
$$

Indeed the return of a graph $v$ costs at most $2\|v\|_\infty$ relative to $f$. Conversely choose a path to $f^{-1}g$ of length $L$ arbitrarily close to the distance. Here the Hofer norm is the infimum of time-integrated oscillations. Reparametrize first to be stationary with Hamiltonian zero near the endpoints, preserving length. Subtract a smooth time function uniformly approximating the midpoint of the two extrema, also zero near the endpoints. This gives a generator $K$ with $\int_0^1\|K_t\|_\infty dt\le L/2+\delta$ for arbitrary $\delta>0$. Take a smooth positive majorant $b(t)$ of $\|K_t\|_\infty$ with integral at most $L/2+2\delta$ and change time by $s(t)=\int_0^t b/\int_0^1 b$. The new generator is bounded by $L/2+2\delta$ and still vanishes near the ends. Its negative descends to a graph giving the return $g$. Since $dt(R_v)=1$, a $q$-th power identity on the section is equivalent to global $q$-periodicity, by flowing from the section. Taking infima proves the equality. Bi-invariance and telescoping give the inequality.

**Passage to the limit.** Write $G_j=H_jR_\alpha H_j^{-1}\to G$ smoothly. Then $d_{\mathrm{Hofer}}(G_j,G)\to0$. Indeed $G$ preserves the area form by smooth convergence, so it is a local diffeomorphism and a degree-one covering by total area. For completeness, a map $P=G_j^{-1}G$ close to the identity admits a smooth small isotopy $\psi_s$ from the identity by short geodesics, through diffeomorphisms by $C^1$ closeness. Here $P$ is close to the identity because inversion and composition are continuous under smooth convergence to a diffeomorphism. Put $\tau_s=\psi_s^*\sigma$, $\eta_s=\int_0^s\psi_t^*\iota_{\dot\psi_t\circ\psi_t^{-1}}\sigma\,dt$. Then $\eta_s-s\eta_1$ is a small primitive of $\tau_s-\sigma$ vanishing at both ends. Apply the Moser equation of Section 5 to $\sigma+l(\tau_s-\sigma)$ in $0\le l\le1$ with this primitive at fixed $s$. Its endpoint $K_s$ has $K_s^*\tau_s=\sigma$ and $K_0=K_1=\mathrm{id}$. All these corrections converge smoothly to the identity including the $s$ derivatives by smooth dependence of the flow. Thus $\psi_s K_s$ is a small symplectic isotopy. Since $H^1(S^2;\mathbb R)=0$, its velocity has a Hamiltonian of vanishingly small oscillation, by integrating the contraction along bounded-length paths. This proves the continuity used here and also $G\in\mathrm{Ham}$.

For fixed $q$, conjugation invariance and telescoping now yield $\|G^q\|_{\mathrm{Hofer}}=\|R_{q\alpha}\|_{\mathrm{Hofer}}$, as in [Joksimović–Seyfaddini, Lemma 15](https://arxiv.org/pdf/2207.11813v3). Set $\delta_q=\operatorname{dist}(q\alpha,\mathbb Z)$. Rotation through $\delta_q$ turns has norm at most $\delta_q$ by the height Hamiltonian, of oscillation one for a full turn. For the reverse inequality when $\delta_q>0$, the rotation in either direction displaces the open longitude strip of width $\delta_q\le1/2$ away from the poles. In longitude measured in turns and normalized height, this is a Euclidean area rectangle of area $\delta_q$. It contains an area-preserving image of any open disk of area less than $\delta_q$. Indeed, on a disk with vertical sections $(-a(x),a(x))$, take coordinates $\int_{-r}^x 2a(s)\,ds$ and $(y+a(x))/(2a(x))$ for disk radius $r$. Their Jacobian is one and they give a rectangle of height one. By [Usher, Theorem 1.1 and the width comparison preceding it](https://arxiv.org/pdf/0808.1592v1), displacement costs at least the Gromov width on a closed symplectic manifold. Therefore the norm is $\delta_q$.

Finally take $p$ nearest to $q\alpha$. The maps $H_jR_{p/q}H_j^{-1}$ have $q$-th power the identity and distance at most $\delta_q/q$ from $G_j$. Take $j\to\infty$ **at fixed $q$** in (15). This proves (14) without any control on derivatives of $H_j$.

**Application and limitation.** [Wang–Yu–Zhou, v2, Theorem C and Section 9.1](https://arxiv.org/pdf/2612.39671v2) construct such a $G$ that is mixing, for angles satisfying their (1.1). We use the preprint's existence theorem as an external input only for this example. Their condition (1.1) is nonempty. For instance one may choose continued-fraction partial quotients $a_{j+1}=q_j^j$ for $j\ge1$ after $a_1=2$. Then $q_{j+1}=q_j^{j+1}+q_{j-1}$, so $\log q_{j+1}/\log q_j=j+1+o(1)$, which also meets the polynomial upper bound in (1.1) with consecutive indices. In general their condition includes a subsequence with $\log q_{j+1}/\log q_j\to\infty$ for continued-fraction denominators. Thus (14) gives $E_0(q_j)\le1/(2q_{j+1})$ there, smaller than every fixed power of $1/q_j$ eventually. Yet $\max_x d(G^m x,x)$ tends to the spherical diameter. Indeed mixing sends some points from any fixed small ball into an antipodal ball for all sufficiently large $m$. The same section then obstructs uniform recurrence of the suspension at integers.

Consequently even superpolynomial decay in the period alone cannot give the return estimate in (2). In this example (5) forces a half-iterate derivative of size at least a constant times $\sqrt{q_{j+1}}$ along that subsequence, using the two adjacent splitting times for odd denominators. The obstruction concerns the **iterates of the original map**. The estimates above give no implication from a weighted smooth approximation by different periodic maps to uniform recurrence without further derivative control. This example does not decide PC-8133 negatively.

For comparison, (14) with $G=R_\alpha$ and irrational $\alpha$ also rules out a general replacement of $p<1$ by $p>1$ in (2) when $\epsilon_i=E_0(q_i)$ and the denominators have superpolynomial accuracy. Here the suspension has bounded first derivatives in the product strips, so (1) holds. The lower bound follows already from the definition of $E_0$. We make no claim about the endpoint $p=1$.
