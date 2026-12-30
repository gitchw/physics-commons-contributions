# A volume gap from marked lengths on negatively curved three-manifolds

## 1. Statement

Fix a smooth negatively curved metric $g$ on a closed connected three-manifold $M$.
In the notation of Physics Commons PC-15665, $g=h'$.
Write $V_k=\mathrm{Vol}(M,k)$ and let $L_k(c)$ be the minimum length in a nontrivial free homotopy class.
Fix $B>0$. Throughout the main theorem assume that $h$ is smooth and

$$
-B\le K_h<0,\qquad L_h(c)\ge L_g(c)\quad\text{for every }c. \tag{1}
$$

The common-plane hypothesis of the problem allows $B=-\min K_g$. We use only this consequence of the curvature order.

Here are two ways to measure proximity. Write $d_{GH}$ for the Gromov–Hausdorff distance between the compact metric spaces. For a smooth diffeomorphism $F:(M,g)\to(M,h)$ homotopic to the identity, put

$$
a_F(x)=\int_{S_x^g M}|dF_x v|_h\,d\sigma_x(v),\qquad
\rho_F=(J_F)^{1/3},\qquad
\mathcal A_g(h)=\inf_F\int_M (a_F-\rho_F)\,d\nu .
$$

Here $\sigma_x$ is uniform probability on the unit sphere, $\nu=dV_g/V_g$ is normalized volume and $F^*dV_h=J_F dV_g$ uses positive densities. For singular values $\sigma_1\ge\sigma_2\ge\sigma_3>0$ of $dF$, one has

$$
a_F\ge(\sigma_1+\sigma_2+\sigma_3)/3\ge\rho_F. \tag{2}
$$

Indeed, the norm of a positive linear map on a unit vector bounds its quadratic form there. Apply this to the positive factor of the polar decomposition and then use AM–GM. Thus $\mathcal A_g$ measures an average departure from conformality. Any one admissible map gives an upper bound. No uniform control of the common scale is required.

Define the two errors

$$
D=\inf_P\log\max\{\mathrm{Lip}(P),\mathrm{Lip}(P^{-1})\},\qquad
R=\sup_c\log\frac{L_h(c)}{L_g(c)} .
$$

In this definition $P:(M,g)\to(M,h)$ ranges over all smooth diffeomorphisms, with no marking restriction. Put $d=\min\{1,\max(D,R)\}$ and

$$
\omega(t)=\frac{t^{5/2}}{\log(e/t)}\quad(0<t\le1),\qquad \omega(0)=0.
$$

**Theorem.** There exist $\epsilon,c_0>0$, depending only on $g,B$, such that under (1) either of the conditions

$$
d_{GH}((M,g),(M,h))<\epsilon
\qquad\text{or}\qquad
\mathcal A_g(h)<\epsilon \tag{3}
$$

implies

$$
\frac{V_h}{V_g}-1\ \ge\ c_0\,\omega(d). \tag{4}
$$

Equality of volumes implies an isometry and equality of all marked lengths. We make no assertion that the isometry realizes the identity marking. The thresholds are existential. In particular, a counterexample to PC-15665 with fixed $g$ must stay away both from $g$ in Gromov–Hausdorff distance and from its conformal class in the sense of (3).

One sufficient condition involving only distortion is
$\|\sigma_1/\rho_F-1\|_{L^{3/2}(\nu)}<\epsilon/2$ for some admissible $F$, after decreasing $c_0$ if needed. Indeed, if $V_h/V_g\le 8$, Hölder gives $\int(a_F-\rho_F)\,d\nu\le 2\|\sigma_1/\rho_F-1\|_{3/2}$. Larger volumes already give (4) for $c_0\le1$.

All proximity conditions in this statement are sufficient. The proof first gives a $C^{1,\alpha}$ comparison with no curvature bound on the competing metric. A localized test gives the modulus in (4). Curvature compactness, control of changes of marking and a measure argument then give (3). Bracketed source keys refer to the [source notes](README.md#sources).

## 2. Two estimates for a tensor with nonnegative periods

Use the geodesic flow $\phi_t$ of $g$ on $SM=S^g M$, with generator $X$, Liouville probability $\mu=d\nu\,d\sigma_x$, and write $Ef(x,v)=f_x(v,v)$ for a symmetric 2-tensor. Let $\mathcal D$ be the symmetrized covariant derivative and $\mathcal D^*$ its formal adjoint. In this section $f$ is smooth, $\mathcal D^* f=0$ (solenoidal), and the integral of $u=Ef$ on every periodic orbit is nonnegative. Set

$$
m=\int u\,d\mu=\tfrac13\int\mathrm{tr}_g f\,d\nu .
$$

**Dual testing identity.** The positive Livšic theorem gives $b=u+Xw\ge0$ with $b,w$ Hölder and $w$ differentiable along the flow. For some fixed $\eta>0$, $\|b\|_{C^\eta}\le C\|u\|_{C^{1/2}}$ by [GL, Proposition 4.5] or [GoL, Theorem 1.1]. In particular $\int b\,d\mu=m\ge0$. Only the fixed flow occurs in these estimates. For the smooth inputs here one can alternatively use [ST, Theorem 1.3] on the whole connected unit tangent bundle. Its minimizing average is nonnegative by periodic approximation [DK, Remark 3.2(2)], and the Lipschitz version with $C^1$ on the right suffices below.

For observables set $\bar v=\int v\,d\mu$ and
$\mathrm{Cov}_t(v,z)=\int(v\circ\phi_t-\bar v)z\,d\mu$.
For every fixed $0<\beta<1$ we have

$$
|\mathrm{Cov}_t(v,z)|\le C_\beta e^{-\lambda_\beta |t|}
\|v\|_{C^\beta}\|z\|_{C^\beta}. \tag{5}
$$

This is exponential mixing for smooth contact Anosov flows [Liv, Theorem 2.4 and the paragraph following it]. The Hölder form also follows by smoothing both functions at exponentially decreasing scale with a sufficiently small exponent. Negative times follow by invariance.

Use the augmented normal operator $N$ on 2-tensors in [GoL, (4.8)] and [GKL, §2, (2.4)], characterized in our normalization by

$$
\langle Nf,q\rangle_{L^2(\nu)}
=\bar u\,\overline{Eq}+\int_{\mathbb R}\mathrm{Cov}_t(u,Eq)\,dt .
$$

This includes the rank-one mean term. With probability on $SM$, switching from base volume to base probability just rescales the adjoint of $E$ and the inverse by reciprocal constants. The correlation formula is the zero-frequency centered resolvent pairing, absolutely convergent by (5). Solenoidal injectivity holds by the Croke–Sharafutdinov theorem as recorded in [GL, Proposition 2.2(3)]. We take real operators throughout, taking real parts on real tensors if necessary. By [GoL, Theorem 4.7] there is an order-one pseudodifferential operator $Q$ with $QN$ the orthogonal solenoidal projection. Thus for **any** smooth symmetric test tensor $p$, with $z=E Q^*p$, we have

$$
\langle f,p\rangle_{L^2(\nu)}
=m\bar z+\int_{\mathbb R}\mathrm{Cov}_t(b,z)\,dt . \tag{6}
$$

Indeed $QNf=f$. Replacing $u$ by $b$ changes the integral over $[-T,T]$ by $\int (w\circ\phi_T-w\circ\phi_{-T})z\,d\mu$, which tends to zero by mixing. This argument differentiates only along the flow. In particular no transverse derivative of the Livšic transfer is used.

For $T\ge1$, $0<\beta<\min(1,\eta)$, (5) and positivity give

$$
|\langle f,p\rangle|
\le m\left((1+2T)|\bar z|+
  \sup_{\xi\in SM}\int_{-T}^T |z(\phi_t\xi)|\,dt\right)
+C e^{-\lambda T}\|b\|_{C^\eta}\|z\|_{C^\beta}. \tag{7}
$$

For the finite interval, move the flow onto $z$ using invariance and integrate against $b\,d\mu$. This is where one-sided information becomes useful.

**Quadratic error estimate.** For each fixed $0<\alpha<1$ we claim that

$$
\|f\|_2^2\le C_\alpha\,m\,\|f\|_{C^{1,\alpha}}. \tag{8}
$$

Use $p=f$ and fix $0<\beta<\min(\alpha,\eta)$. Put $H=\|f\|_{C^{1,\alpha}}$ and $x=\|f\|_2/H\in(0,1]$, enlarging the norm if necessary and omitting $f=0$. An order-one operator sends $C^{1,\beta}$ to $C^\beta$ [GoL, §4, Hölder–Zygmund estimates after Lemma 4.8]. Hence for some $\theta>0$

$$
\|z\|_{C^\beta}\le C\|f\|_{C^{1,\beta}}\le C H x^\theta .
$$

For instance, the dyadic blocks of $f$ in a fixed finite atlas have sup norms at most $C\min(2^{3j/2}Hx,2^{-j(1+\alpha)}H)$ by the kernel $L^2$ bound and Taylor cancellation. Multiplying by $2^{j(1+\beta)}$ and splitting where the two bounds cross gives $\theta=(\alpha-\beta)/(5/2+\alpha)$. The same dyadic bounds give the stated operator estimate by the usual order-one mapping rule on nonintegral Hölder spaces.

In (7) the tail is bounded by $C e^{-\lambda T}H^2$. Choose $T=C_1+C_2\log(1/x)$ so it is at most $H^2x^2/2$. The remaining right side, after absorbing the tail, is bounded by $C m H x^\theta(1+\log(1/x))\le C' m H$, proving (8). Here $C_1,C_2$ are fixed once the constants in (5) are fixed. The norm on the right of (8) needs only one derivative and an arbitrarily small positive Hölder exponent.

**Localized estimate.** Suppose $H\le1$ and put $s=\|f\|_\infty>0$. Assume also

$$
\|\nabla f\|_\infty\le C_*\sqrt{s}. \tag{9}
$$

Then, for small $s$,

$$
m\ge c\,s^{5/2}/\log(e/s), \tag{10}
$$

where constants may also depend on $C_*$. Choose $y$ maximizing $|f|$, extend $f(y)/s$ by radial parallel transport, and multiply by a nonnegative smooth bump of integral one for $\nu$ in $B_g(y,r)$, $r=\kappa\sqrt{s}$. Use a rescaled fixed bump in normal coordinates. By (9), for $\kappa$ fixed sufficiently small the resulting tensor $p$ satisfies $\langle f,p\rangle\ge s/2$, and $|\nabla^j p|\le C_j r^{-3-j}$.

For this test

$$
|z(x,v)|\le C(r+d_g(x,y))^{-4},\qquad \|z\|_{C^\beta}\le C r^{-5}. \tag{11}
$$

For clarity, an order-one symbol localized at frequency $2^j$ in three dimensions has kernel bounded by $C_N 2^{4j}(1+2^j d_g(x,x'))^{-N}$ by integration by parts in frequency. Summing away from the diagonal gives $C d_g(x,x')^{-4}$, which suffices outside $B(y,2r)$ since $\|p\|_1$ is bounded. In a local symbol formula the input Fourier transform is bounded by $C_N(1+r|\xi|)^{-N}$ by the bump derivative bounds. Integration against an order-one symbol gives $Cr^{-4}$ everywhere and one more spatial derivative costs at most $r^{-1}$. Smooth kernel remainders are harmless. Evaluation on unit vectors preserves these bounds.

In particular $|\bar z|\le C r^{-1}$. A unit-speed geodesic on any interval shorter than half the injectivity radius spends at most $2a$ units of time inside a ball of radius $a$, since any two such times differ by the distance between the corresponding points. Subdivide $[-T,T]$ into $O(1+T)$ such intervals and sum (11) on the ball of radius $r$ and shells with radii $2^j r$. This gives

$$
\sup_{\xi}\int_{-T}^T |z(\phi_t\xi)|\,dt\le C(1+T)r^{-3}.
$$

In (7) take $T=C_3+C_4\log(1/s)$ to make $Ce^{-\lambda T}r^{-5}\le s/4$. It follows that $s/4\le C m (1+T)r^{-3}$. This proves (10). The orbit estimate saves a full power of $r$ over the sup norm bound alone.

## 3. Local comparison and the curvature scale

**Choice of coordinates.** For any $0<\alpha<1$, if a smooth metric $k$ is close to $g$ in $C^{1,\alpha}$, a smooth pullback by a diffeomorphism isotopic to the identity gives $g+f$ with $\mathcal D_g^* f=0$ and

$$
\|f\|_{C^{1,\alpha}}\le C\|k-g\|_{C^{1,\alpha}} .
$$

Here are details at the lower regularity used here. Solve for the *inverse* change of coordinates $\psi$ by setting

$$
\mathcal D_{\psi^*g}^* k=0.
$$

In a $C^{2,\alpha}$ exponential chart for $\psi$ near the identity, the left side is a smooth Banach-space map into $C^{0,\alpha}$ one-forms, with $k$ in $C^{1,\alpha}$. Only the fixed smooth $g$ is composed with $\psi$. Its derivative in the first variable at $(\mathrm{id},g)$ is $-2\mathcal D_g^*\mathcal D_g(V^\flat)$, by differentiating $\mathcal D_{\psi^*g}^*(\psi^*g)=0$. This elliptic self-adjoint operator is invertible by the absence of Killing fields (negative Ricci curvature) and elliptic Fredholm and Schauder theory. Thus the implicit function theorem bounds the chart norm of $\psi-\mathrm{id}$ by $C\|k-g\|_{C^{1,\alpha}}$. Smooth inputs give smooth solutions by elliptic bootstrapping of this quasilinear system, whose principal symbol stays elliptic near the identity. Now
$f=(\psi^{-1})^*(k-\psi^*g)$ has the desired divergence by naturality and the claimed bound by the uniform $C^{2,\alpha}$ bound on the inverse. This avoids taking a Banach-space derivative of composition with a varying $C^{1,\alpha}$ metric.

**Sign and volume.** Suppose $L_k\ge L_g$. On a unit-speed closed $g$-geodesic of period $\ell$ in class $c$,

$$
\ell\le L_k(c)\le\int_0^\ell\sqrt{1+Ef(\phi_t\xi)}\,dt
\le \ell+\tfrac12\int_0^\ell Ef(\phi_t\xi)\,dt .
$$

Here $L_k$ is unchanged by the gauge since the diffeomorphism is isotopic to the identity. The integral on the right is nonnegative by subtraction, so every hypothesis for (8) holds. Taylor's theorem for the square root of the determinant gives

$$
\left|\frac{V_k}{V_g}-1-\frac32m\right|\le C\|f\|_2^2 .
$$

The factor $3/2$ uses normalized volume and the sphere average $1/3$. For sufficiently small $C^{1,\alpha}$ distance, (8) bounds the right side by $m/2$, so

$$
V_k/V_g-1\ge m\ge 0. \tag{12}
$$

If $m=0$, (8) gives $f=0$. This proves the asserted low-regularity comparison independently of any curvature control on $k$.

**Derivation of (9).** Now also impose $|\mathrm{sec}_k|\le B$. Fix, for example, $\alpha=1/2$. Write $\tilde k=g+f$ and $s=\|f\|_\infty$. For $s>0$ small, in fixed coordinate patches the expression

$$
2\big(\mathrm{Ric}(\tilde k)-\mathrm{Ric}(g)\big)+2\mathcal D_g\mathcal D_g^* f
$$

is bounded in sup norm by the curvature bound and the gauge. Its second order part is $A^{ij}(x)\partial_i\partial_j f$ with matrix coefficients depending smoothly on $g,\tilde k$ and their inverses. All remaining terms are uniformly bounded using the fixed $g$ and the $C^1$ bound. At $\tilde k=g$ the principal symbol, with $\partial\mapsto i\xi$, is

$$
t\longmapsto |\xi|^2t+(\xi\otimes\xi)\mathrm{tr}_g t.
$$

Indeed the two mixed divergence terms of twice the linearized Ricci tensor cancel against $2\mathcal D_g\mathcal D_g^*$. Taking the trace shows invertibility for $\xi\ne0$. The normalized symbol remains invertible by compactness of the unit cosphere. Thus the system is uniformly elliptic for small $s$ and the leading coefficients are uniformly Lipschitz.

On a chart ball of radius $r=\sqrt{s}$ centered at $y$, set $U(z)=f(y+rz)$ in components. We have $\|U\|_\infty\le C s$ and $\|A^{ij}(y+r z)\partial_{ij}U\|_\infty\le C r^2$ on the unit ball. The interior $W^{2,4}$ estimate and Morrey embedding give

$$
|\partial U(0)|\le C\big(\|U\|_{L^4(B_1)}+
\|A^{ij}(y+r z)\partial_{ij}U\|_{L^4(B_1)}\big)\le C s.
$$

For detail on uniformity, the frozen operator bounds the $L^4$ norm of second derivatives of compactly supported tests by the $L^4$ norm of its output. The Fourier multipliers are the inverse symbol times $-\xi_i\xi_j$, smooth homogeneous of degree zero with uniform bounds on the sphere [Mur, Theorem 7.1.1]. The $O(r)$ oscillation of the coefficients is absorbed on the left. For $1/2\le a<b\le1$, applying this estimate to a cutoff equal to one on $B_a$ and supported in $B_{(a+b)/2}$ costs at most
$C(b-a)^{-1}\|\partial U\|_{4,B_{(a+b)/2}}+C(b-a)^{-2}\|U\|_{4,B_b}$.
Use the difference quotient with step $\delta(b-a)$ in each coordinate to bound the gradient term before multiplication by
$C\delta(b-a)\|\partial^2 U\|_{4,B_b}+C[\delta(b-a)]^{-1}\|U\|_{4,B_b}$.
Choose $\delta$ so the resulting second derivative coefficient is below $1/8$ and iterate on radii $1-2^{-j}$ starting at $j=1$. The series converges since the cutoff cost grows by a factor four. This proves the required interior estimate, with first derivatives on smaller balls controlled by the same difference quotient. Scaling back and allowing for the fixed connection proves (9).

Consequently (10) and (12) give the gap $c\omega(s)$ when $k$ is sufficiently close. The comparison map given by the gauge has both Lipschitz constants at most $\exp(Cs)$ and preserves the marking. Thus $D$ and $R$ for this pair are at most $Cs$. For $s=0$ both vanish. Since $\omega$ is increasing and $\omega(Cs)\le C'\omega(s)$ for small $s$ and fixed $C\ge1$, this gives (4) locally.

## 4. Passing to unmarked distance

Under (1) the systole of $h$ is at least that of $g$. By Cartan–Hadamard, the injectivity radius is at least half this fixed systole. Indeed each nontrivial deck displacement is at least the translation length of the deck element. The Ricci tensor is uniformly bounded in the metric $h$. When $V_h$ is bounded, so is the diameter, by packing disjoint balls of fixed radius smaller than the injectivity radius along a minimizing geodesic. Each ball has at least its Euclidean volume by nonpositive curvature. A diameter bound also follows directly for a Gromov–Hausdorff convergent sequence.

Consider any sequence satisfying (1) with $d_{GH}((M,g),(M,h_j))\to0$. By Cheeger–Gromov compactness [And, Theorem 2.2] we can pass to a subsequence and pull back by diffeomorphisms to obtain $C^{1,3/4}$ convergence to a metric $k_\infty$. The limit distance space is isometric to $(M,g)$ by uniqueness of the Gromov–Hausdorff limit. The isometry from $g$ to $k_\infty$ is $C^{2,3/4}$ by [MT, Theorem A]. Composing the pullbacks with this isometry gives convergence to $g$ in $C^{1,1/2}$. We may use smooth maps $P_j$ here. Approximate the isometry in $C^{2,1/2}$ by smooth diffeomorphisms using local smoothing, and use the uniform $C^{1,3/4}$ bound on the metrics to pass to $C^{1,1/2}$ pullbacks (uniform convergence of the first derivatives and interpolation suffice). Thus

$$
k_j=P_j^*h_j\longrightarrow g\quad\text{in } C^{1,1/2}.
$$

**The marking needs a separate argument.** The outer automorphism group of the fundamental group of a closed negatively curved manifold in dimension three is finite, as used in [GL, p. 340, proof of Theorem 4]. Pass to a further subsequence with the same action $\tau$ of $P_j$ on free homotopy classes. For each $c$,

$$
L_g(\tau c)\le L_{h_j}(\tau c)=L_{k_j}(c)\longrightarrow L_g(c).
$$

The convergence follows from uniform comparison of metrics, and the action has finite order. Iterating around each cycle gives $L_g(\tau c)=L_g(c)$ for every $c$. Hence $L_{k_j}\ge L_g$, and the supremum defining $R$ is unchanged since $\tau$ is a bijection preserving $L_g$. The unmarked $D$ and the volume are also unchanged. We can now apply Section 3, with the same constants for all sufficiently large $j$.

If no Gromov–Hausdorff threshold worked with the local constant and the equality assertion, a sequence of failures tending to $g$ would contradict this subsequence conclusion. This proves the first alternative of (3), including the claim about equality. No assertion about isometric realization of an arbitrary symmetry of $L_g$ was used.

## 5. Small average departure from conformality

It suffices to show that whenever (1) holds and

$$
\mathcal A_g(h_j)\to0,\qquad \limsup_j V_{h_j}/V_g\le 1, \tag{13}
$$

one has $d_{GH}((M,g),(M,h_j))\to0$. In threshold form this implication supplies $\epsilon_1,\delta>0$ such that $\mathcal A_g(h)<\epsilon_1$ and $V_h/V_g<1+\delta$ imply the proximity required in Section 4. If there were no such thresholds we could take both thresholds tending to zero and contradict the implication. In the complementary volume range choose $c_0\le\delta$ since $\omega(d)\le1$.

Choose admissible $F_j$ for which $\int(a_j-\rho_j)\,d\nu\to0$, suppressing the map in subscripts. Every closed unit-speed $g$-geodesic has nonnegative integral of $|dF_j v|_{h_j}-1$ by (1) and the marking of $F_j$. Integrating its positive Livšic decomposition as in Section 2 gives $\int a_j\,d\nu\ge1$. Therefore

$$
1-o(1)\le\int\rho_j\,d\nu\le
\left(\int\rho_j^3\,d\nu\right)^{1/3}
=(V_{h_j}/V_g)^{1/3}\le 1+o(1).
$$

In particular the volumes converge to $V_g$. Integrating
$(\rho_j-1)^2(\rho_j+2)=\rho_j^3-3\rho_j+2$
shows $\rho_j\to1$ in $L^3$ and $J_j=\rho_j^3\to1$ in $L^1$.

Also, with $\sigma_{1,j}$ the largest singular value,
$\|\sigma_{1,j}-1\|_{L^1(\nu)}\to0$.
To see this, normalize any triple by its largest entry. On the compact set of ordered nonnegative triples with largest entry one, the arithmetic minus geometric mean is strictly positive away from $(1,1,1)$. Thus, for each $\tau>0$, on $\sigma_{1,j}-\rho_j\ge\tau\sigma_{1,j}$ the difference $\sigma_{1,j}-\rho_j$ is bounded by $C_\tau(a_j-\rho_j)$ by (2). On the rest it is at most $\tau\sigma_{1,j}$, whose integral is at most $3\tau\int a_j\,d\nu$. Let $j\to\infty$ and then $\tau\downarrow0$.

By the compactness argument in Section 4, after a subsequence and diffeomorphisms $\Psi_j$, the metrics $k_j=\Psi_j^*h_j$ converge in $C^{1,1/2}$ to $k$. Write $G_j=\Psi_j^{-1}F_j$. Take a weak limit $\gamma$ of the probabilities $(\mathrm{id},G_j)_*\nu$ on $M\times M$. The marginals are $\nu$ and $dV_k/V_g$, the latter because $(G_j)_*(J_j\nu)=dV_{k_j}/V_g$ and $J_j\to1$ in $L^1$.

We claim that for any $(x,y),(x',y')$ in the support of $\gamma$,

$$
d_k(y,y')\le d_g(x,x'). \tag{14}
$$

Put $e_j=(\sigma_{1,j}-1)_+$. For a minimizing $g$-segment from $x$ to $x'$ the positive part of the excess
$d_{k_j}(G_jx,G_jx')-d_g(x,x')$
is at most the integral of $e_j$ on the segment. Its average over $\nu\times\nu$ is $o(1)$. Indeed, integrate in polar coordinates about $x$ up to the cut time, ignoring the null cut locus. The polar volume density is uniformly bounded for lengths up to $D_g=\mathrm{diam}_g M$ by compactness of the exponential-map domains at these bounded radii. Extending both radial integrations to $D_g$ bounds the average by

$$
C_g\int_{SM}\int_0^{D_g} e_j(\pi\phi_t \xi)\,dt\,d\mu(\xi)
=C_gD_g\int e_j\,d\nu .
$$

Here $\pi$ is the footpoint map. Since $d_{k_j}\to d_k$ uniformly, weak convergence of the product probabilities yields zero integral of the continuous positive part of the limiting excess against $\gamma\times\gamma$. This proves (14).

Full support of both marginals and compactness now show that the support is the graph of a surjective 1-Lipschitz map $G:(M,g)\to(M,k)$ preserving volume. We give the short rigidity argument to account for possible loss of invertibility in the limit. Volumes of radius $r$ balls for either metric are uniformly $(1+o(1))\omega_3 r^3$ as $r\downarrow0$, where $\omega_3$ is the volume of the Euclidean unit ball. This follows from continuity and uniform local comparison with the metric frozen at the center. Two distinct points cannot have the same image, since two disjoint small balls of the same radius would lie in the preimage of one target ball of that radius. Thus $G$ is a homeomorphism.

Moreover, for every $0<\tau<1$, sufficiently close points a distance $2r$ apart have images a distance at least $2(1-\tau)r$ apart. Otherwise the two target balls of radius $r$ overlap in at least a ball of radius $\tau r$ centered at a midpoint. Their union then has strictly smaller volume than the two disjoint open source balls for small $r$, again impossible. By uniform continuity of the inverse, subdividing a minimizing target segment gives $\mathrm{Lip}(G^{-1})\le(1-\tau)^{-1}$. Letting $\tau\downarrow0$ proves isometry.

Thus every subsequence has a further subsequence with this same isometry class as limit. This proves the implication from (13) and finishes the theorem.

## 6. Scope and a separating family

For $h=t^2g$, the lengths, sectional curvatures and volumes scale by $t,t^{-2},t^3$, respectively. Thus (1)'s length order requires $t\ge1$. For two constant negative curvatures, normalization to curvature $-1$ and Mostow rigidity reduce the comparison to scaling. With only the shorter metric hyperbolic, the entropy comparison and the Besson–Courtois–Gallot inequality already suffice. With arbitrary metrics, the latter inequality compares both normalized entropies to a locally symmetric minimum when such a reference is chosen. The two lower bounds do not order their volume factors. None of these rigidity theorems is used to derive (4).

Here is a family illustrating the regularity difference. It satisfies the original hypotheses, including strict pointwise curvature order, yet even after diffeomorphisms and constant rescalings it cannot approach the reference in $C^2$. We use it to separate assumptions only. Its volume sign can also be read off directly.

Start with a closed hyperbolic three-manifold and a smooth nonconstant conformal change $g$ supported in a small ball. Choose the change small enough that $-1.1<K_g<-0.9$ and so $g$ has some anisotropic sectional curvatures at a point, for example by prescribing a small nonscalar Hessian at a stationary point of the conformal exponent. Thus $g$ is conformally flat and is hyperbolic on two further disjoint coordinate balls $U,W$. Use hyperbolic distance $r$ to the center in $U$. For small $\delta>0$ choose a fixed smooth radial cutoff $0\le\chi\le1$ equal to one near zero and supported in $r<R<1/2$. Put

$$
u_\delta(r)=\frac{a\delta^2}{2}\chi(r)\log\frac1{\delta^2+r^2},\qquad a=\frac15,
$$

extended by zero. It is nonnegative and tends uniformly to zero, with gradient $O(\delta)$. Where $\chi=1$ near the center the radial and tangential eigenvalues of its Hessian are

$$
u_\delta''=a\delta^2\frac{r^2-\delta^2}{(\delta^2+r^2)^2},
\qquad u_\delta'\coth r=-a\delta^2\frac{r\coth r}{\delta^2+r^2}.
$$

Their sum is nonpositive since $r\coth r\ge1$, and the tangential eigenvalue is negative. Every plane trace is therefore nonpositive. Both eigenvalues are at least $-a$ there for small $\delta$ (use $r\coth r\le1+C r^2$). On the fixed transition annulus all derivatives through order two are $O(\delta^2)$. The formula

$$
K_{e^{2u}g}(P)=e^{-2u}
\left(K_g(P)-\mathrm{tr}_P\nabla^2u-|\mathrm{proj}_{P^\perp}\nabla u|^2\right)
$$

shows $K_{e^{2u_\delta}g}\ge K_g-C\delta^2$, with sectional curvatures uniformly bounded above by a negative constant. At the center all curvatures tend to $-1+2a=-3/5$.

To leave the conformal class even modulo diffeomorphisms, put a fixed symmetric tensor $T$ in $W$, given near its center in $g$-normal coordinates by $T_{22}=(x^1)^3$ with all other entries zero, and cut off smoothly. Let

$$
h_\delta=(1+A\delta^2)^2(e^{2u_\delta}g+\delta^2 T).
$$

The tensor changes sectional curvature by $O(\delta^2)$ on $W$. For a fixed sufficiently large $A$ and small $\delta$, the sectional curvature inequality $K_{h_\delta}>K_g$ holds on every plane and $h_\delta-g$ is positive definite. For the curvature sign, before scaling the curvature is at least $K_g-C'\delta^2$, and $-K_g\ge0.9$, so $1.8 A>C'$ suffices. In particular all marked lengths strictly increase.

At the center of $W$, before the last constant scaling, the change in $\partial_1\mathrm{Ric}_{22}$ is $-3\delta^2$, and the change in $\partial_1\mathrm{Scal}$ is $-6\delta^2$. Only the third jet contributes, via the Euclidean linearization at that point. Explicitly, the Ricci terms for entries 11 and 22 each have principal change $-\partial_{11}(\delta^2 T_{22})/2$, and entry 33 has zero principal change. For $S=\mathrm{Ric}-\mathrm{Scal}\,g_{\mathrm{new}}/4$ in the perturbed metric, $\nabla_1 S_{22}-\nabla_2 S_{12}$ thus changes by $-3\delta^2/2$. The original Cotton tensor vanishes by conformal flatness [Bei, §2], while this component is nonzero and unaffected by constant scaling. This rules out a conformal pullback of $g$.

Uniform metric convergence gives both smallness conditions in (3). The ratio $\max|K|/\min|K|$ of $h_\delta$ has limit inferior at least $5/3$ by the center of $U$ and an unchanged hyperbolic patch. For $g$ it is at most $11/9$. This invariant rules out $C^2$ convergence even with arbitrary rescaling and diffeomorphisms. The curvature ranges overlap. Also the least Lipschitz constant from $h_\delta$ to $g$ in the identity class tends to one by uniform convergence and degree, while $\min K_{h_\delta}/\max K_g$ stays strictly above one in the limit inferior. Thus the strict test [DK, (23)] fails. Even the test of [DK, Corollary 6.12] fails for small $\delta$. By Arzelà–Ascoli, we may pass to a uniformly convergent subsequence. Any such uniform limit of optimal maps is a surjective 1-Lipschitz self-map of $g$, hence an isometry. Indeed it has mod-two degree one, and the volume argument in Section 5 applies since a 1-Lipschitz surjection between equal-volume spaces here preserves volume by the Hausdorff measure inequality. At the fixed anisotropic point outside $U,W$ the source minimum sectional curvature tends to the minimum there, strictly below the limiting target maximum at its isometric image. This contradicts the strict test along any putative sequence.

The general case in which both quantities in (3) stay away from zero is unresolved by this argument.

## 7. Test of the power under (1)

The power $5/2$ cannot be decreased in the theorem with the uniform lower curvature bound (1), even allowing a fixed power of a logarithm in the denominator. We do not establish optimality for the stronger common-plane order, or necessity of the logarithm.

Take a closed hyperbolic $g$ of curvature $-1$. Fix a point $o$ and a smooth nonnegative radial profile $\Phi$ equal to $1-t^2$ for $0\le t\le1/2$ and zero for $t\ge1$. For small $\delta$ put

$$
h_\delta=\exp\big(2a\delta^2\Phi(d_g(o,\cdot)/\delta)\big)g
$$

with $a>0$ fixed sufficiently small. The first and second derivatives of the exponent are $O(a\delta)$ and $O(a)$, uniformly, including the tangential Hessian term because $\Phi'(0)=0$. Thus $-2\le K_{h_\delta}\le-1/2$ by the formula in Section 6. The metric dominates $g$, has $\mathcal A_g(h_\delta)=0$, and tends uniformly to $g$. The fractional volume increase is bounded above and below by positive constants times $\delta^5$ because the exponent is $O(\delta^2)$ on a ball of volume $O(\delta^3)$ and at least $a\delta^2$ on its half-radius ball.

We check that a change of coordinates cannot remove an order-$\delta^2$ length distortion. Put $s=\delta/3$ and $q=\int_0^s e^{a(\delta^2-t^2)}dt$. The $h_\delta$-ball of radius $q$ centered at $o$ is the $g$-ball of radius $s$, since radial segments minimize by integration of the radial part of the line element. Write $W(r)$ for the volume of a hyperbolic ball of radius $r$. All radii used below are smaller than the injectivity radius of the reference manifold. Taylor expansion at zero gives

$$
\begin{aligned}
q&=s+a\delta^2s-a s^3/3+O(\delta^5),\\
W(q)/(4\pi)&=s^3/3+s^5/15+a\delta^2s^3-a s^5/3+O(\delta^7),\\
\mathrm{Vol}_{h_\delta}(B_{h_\delta}(o,q))/(4\pi)
&=\int_0^s e^{3a(\delta^2-t^2)}\sinh^2 t\,dt\\
&=s^3/3+s^5/15+a\delta^2s^3-3a s^5/5+O(\delta^7).
\end{aligned}
$$

The normalized ball volumes differ by $4a s^5/15+O(\delta^7)$, with the perturbed ball smaller. For any diffeomorphism from $g$ to $h_\delta$ with both Lipschitz constants at most $e^l$, the perturbed ball contains the image of the $g$-ball of radius $e^{-l}q$ at the preimage of $o$, and thus has volume at least $e^{-3l}W(e^{-l}q)$. For $0\le l\le1$, this lower bound differs from $W(q)$ by at most $C l q^3$ by differentiation. It follows that $D\ge c\delta^2$, and the identity gives $D,R\le C\delta^2$. This proves the claimed power obstruction.

To see explicitly why this example falls outside the common-plane order, the function $t\Phi'(t)$ is negative at $1/2$ and zero at $1$. Somewhere in between, $\Phi''(t)+\Phi'(t)/t>0$. At $r=\delta t$ the radial plane trace of the Hessian of the conformal exponent $a\delta^2\Phi(r/\delta)$ tends to this positive number times $a$. The radial sectional curvature there is strictly below $-1$ for small $\delta$.
