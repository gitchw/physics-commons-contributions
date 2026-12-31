# Three electric ends with area constraints

## 1. Result and conventions

We give a sufficient geometric test for a strict gap below the third-cumulant target, together with two obstructions to constructing a splitting core. Existence outside these classes is open. No estimate of the unrestricted gravitational path integral is claimed.

Use the action and fixed-charge prescription of [Di Ubaldo, Iliesiu and Maskalaniec](https://arxiv.org/pdf/2611.33415) (DIM), §§3, 5 and 6. Write

$$
n=D-2\ge2,\quad p=n-1,\quad \Omega=|S^n|,\quad
C=\frac{n\Omega}{8\pi G},\quad
q_i=\frac{1}{\Omega}\sqrt{\frac{8\pi G}{np}}\,Q_i,\quad
\Phi_{\rm ext}=\sqrt{\frac{n}{8\pi Gp}} .
$$

Thus $\Phi_{\rm ext}Q_i=Cq_i$. Each of the three asymptotically flat ends has boundary $S^1_\beta\times S^n$ at a large radius, with the same inverse temperature $\beta$ at infinity. Use charge conjugation to set $\phi=\Phi/\Phi_{\rm ext}>1$. The common potential enters the exponent as

$$
L=\beta C\phi\sum_i q_i-I_Q .
$$

Here $I_Q$ is the canonical Euclidean action. This is the fixed-flux sum in DIM (5.38)–(5.39). A stationary point at prescribed Dirichlet holonomies on each fixed-charge geometry is not required by that sum.

Work on an oriented filling with positive definite real metric and imaginary electric field. Put $F=i\sqrt{np/(8\pi G)}\,f$ for a real two-form $f$. Choose the section orientations to give $q_i=\Omega^{-1}\int_{S_i} *f$ with the thermodynamic signs. Across any two-sided area constraint the metric is continuous and smooth on each side up to the surface. There is no electric or magnetic sheet. The equations $df=d{*f}=0$ give matching tangential traces of both forms, hence full continuity of $f$ in a common normal frame. The area multiplier gives a constant pure-trace jump in the second fundamental form, as in DIM (3.18).

Oriented homologous sections have the same flux. The three boundary components themselves have dimension $n+1$, so their union does not give a relation among the $n$-spheres by Stokes' theorem alone. For instance, the sphere fibres of a pair of pants times $S^n$ are homologous. In contrast, in $S^1$ times a spatial manifold with three balls removed from $S^{n+1}$, the three spatial boundary spheres have just one relation, their outward sum, as follows by excision or the exact sequence of the pair. A spatial slice there gives $\sum_i\epsilon_i q_i=0$ with the appropriate time-orientation signs. These examples concern topology only. The estimates allow all signed triples and do not presume either filling.

### Theorem 1. An action bound and its consequence

Take a compact smooth core with three disjoint closed constraint hypersurfaces, each bounding one exterior, and no other internal boundaries. No staticity, foliation, symmetry or homology assumption is made on the core. For the action bound take $f$ globally exact with the canonical Maxwell term at infinity, or more generally require the integration identity in §2. Use the exterior slicing and mass comparison in §3. All the hypotheses in §§2–3 apply, including the ADM comparison at infinity. Impose DIM (5.37) **per exterior**, with the same $K_c$ as for the two-ended comparison,

$$
z_i=\frac{\zeta_i}{\beta\Omega}\ \ge
z_c(q_i)=\frac{K_cG^{1/D}}{\beta\Omega}
|q_i|^{(n+2/D)/p}.
$$

Applying this prescription to nonspherical cuts is an explicit hypothesis. It need not by itself ensure small local radiation everywhere.

The measured quantities $R_i,T_i,\mathcal D_i$ are given in §§3–4. The first two depend only on section areas. The last is an integral of the boundary mismatch, core mean curvature and deviations on the slices. For any fixed positive $c_i$ satisfying

$$
\sum_i\mathcal D_i\ \le
\sum_i z_i^2\left(\frac1{T_i}-\frac{c_i}{R_i^{n+1}}\right), \tag{1}
$$

one has

$$
\frac{I_Q}{\beta C}\ \ge
\frac12\sum_i\left(R_i^p+\frac{q_i^2}{R_i^p}
                   +\frac{c_i z_i^2}{R_i^{n+1}}\right),\qquad
L\ \le\ \frac{B}{2}\sum_i c_i^{-Dp/4}. \tag{2}
$$

$B$ is the continuous classical two-end maximum in DIM (5.51)–(5.58), derived in §5. In particular $c_i=1$ gives $3B/2$. A common $c>(3/4)^{4/(Dp)}$ still gives a strict gap below $2B$.

**A simpler four-dimensional test.** Take static electrostatic exteriors with outward-minimizing spatial cuts in the ball-exterior setting of §3. No roundness or constancy of the lapse on a cut is required. Let $r$ be the area radius, $N$ the lapse normalized to one at infinity, $H$ the spatial mean curvature toward infinity and $K_-$ the trace of the core second fundamental form with the same normal. If on each cut

$$
\left\langle (rH/2-N)^2\right\rangle
 \ \le\ -r\langle N K_-\rangle +(1-c)\langle N\rangle^2, \tag{3}
$$

then (2) holds with this $c$. Angle brackets denote area average. For example $K_-\le0$ and $|rH/2-N|\le0.4\langle N\rangle$ suffice for $c=0.84$, giving $L\le(25/14)B$. No assumption about $I_Q$, the ADM masses or the relative sizes of the charges occurs in (3).

The bound on a sum or integral requires the weight condition in §5. The comparison to $2\log\kappa_2^{\rm IR}-\log\kappa_1$ uses DIM's classical rates. Section 6 gives a separate exclusion for exact Reissner–Nordström (RN) ends attached to a common smooth core. Section 7 excludes compact junctions between an RN end and a genuine multicentre Brill region even for tilted cuts. Those exclusions do not use (1) or any growth assumption.

## 2. Canonical action and the sign at a junction

Use $K(X,Y)=g(\nabla_X\nu,Y)$ and the normal $\nu$ from the core to the exterior. For a nonzero area multiplier let $K^+_{ab}-K^-_{ab}=a h_{ab}$, using $K_\pm$ for traces. Equality of normal stress gives equality of $K^2-|K_{ab}|^2$ by the Gauss constraint. Subtraction gives $na(K_++K_-)=0$. Thus $K_-=-K_+$ for an active constraint. For a zero multiplier use $K_-$ directly. These identities explain why a mean-convex active cut as seen toward infinity helps (3).

At the constrained value the multiplier term vanishes. Include the Gibbons–Hawking–York terms on **both** sides of every cut. With $F^2=F_{\mu\nu}F^{\mu\nu}$ the canonical Maxwell term obeys

$$
-\int_{\partial_\infty M} n_\mu A_\nu F^{\mu\nu}\,dS
=-\frac12\int_M F^2\,dV_g .
$$

This follows by integration by parts for a global potential using Maxwell's equation, cancellation at the cuts and the regulated limit. Here $n_\mu$ denotes the outer unit conormal. We do not discard patch terms for nontrivial bundles where the identity is unavailable. The combined Maxwell bulk density is now $-F^2/4$. In the smooth core, Einstein's trace equation is $\mathrm{Scal}_g=8\pi G(D-4)F^2/(2n)$. Thus its full bulk density is $-pF^2/(2n)\ge0$. Its remaining boundary action is $-\sum_i\int K_-\,dS/(8\pi G)$, with no sign assumption needed so far.

In each exterior suppose a smooth slicing by $t$ modulo $\beta$, with lapse $N>0$, spatial metric $\gamma$, and the unit time normal $u$ tangent to the inner and regulating outer tubes. There are no bolts in an exterior. Tangential shift is allowed. Use the usual asymptotically flat falloff and subtraction for which the outer spatial boundary term at time $t$ tends to $C m(t)$, the ADM energy. Explicitly require

$$
\lim_{\infty}\frac1{n\Omega}\int N(H_{\rm ref}-H)\,dA=m(t).
$$

Here $H$ denotes spatial mean curvature toward infinity. Require all slice integrals below to converge and the regulated boundary limits to commute with time integration. Let $\Pi$ be the slice second fundamental form, $P=\operatorname{tr}\Pi$, $E=\iota_u f$ and $b=f|_{\rm slice}$, with $|b|^2=b_{jk}b^{jk}/2$. Define

$$
W=|\Pi|^2-P^2+np|b|^2 .
$$

Since $G_{uu}=(P^2-|\Pi|^2-\mathrm{Scal}_\gamma)/2$, the imaginary-field Einstein constraint gives

$$
\mathrm{Scal}_\gamma=np|E|^2-W. \tag{4}
$$

Indeed $8\pi G T_{uu}=-np(|E|^2-|b|^2)/2$. In the scalar curvature decomposition the bulk terms are $\mathrm{Scal}_\gamma+P^2-|\Pi|^2$ and the divergence is $-2\operatorname{div}(Pu-\nabla_u u)$. Its time boundaries cancel by periodicity. At the tubes $\nabla_u u=-\nabla_\gamma\log N$ cancels the normal lapse derivative in the extrinsic curvature term, leaving only spatial mean curvature. Combining the remaining bulk terms gives

$$
\frac{-\mathrm{Scal}_\gamma-P^2+|\Pi|^2+np(|E|^2+|b|^2)}{16\pi G}
=\frac{W}{8\pi G}.
$$

Write $\overline{v}=\beta^{-1}\int_0^\beta v(t)\,dt$ independently on each end. Suppressing end indices inside the sum, we have proved

$$
\frac{I_Q}{\beta C}\ \ge
\sum_i\overline{\left[
 m+\frac{1}{n\Omega}\int_{\rm cut} N(H-K_-)\,dA
 +\frac1{n\Omega}\int_{\rm slice} NW\,dV_\gamma\right]} . \tag{5}
$$

The inner exterior normal points toward the core, accounting for the plus sign on $H$. For a static pure electric RN end $W=0$ and the exterior alone gives $m+r^p N^2$, as in DIM (5.12).

## 3. Mass comparison on an exterior slice

At fixed $t$ write $r=(A/\Omega)^{1/n}$ for the initial area radius. First assume a smooth exhaustive inverse mean curvature flow of connected closed homologous sections toward infinity, of speed $1/H$ with $H>0$. Use flow time $s$, radius $\rho=r e^{s/n}$, spatial second fundamental form $k$, trace-free part $k^\circ$, and induced scalar curvature $\mathcal R$. Require the limiting upper mass of these leaves to be at most $m(t)$ for the mass function

$$
M(s)=\frac12\left(\rho^p+\frac{q^2}{\rho^p}\right)
      -\frac{\rho}{2n^2\Omega}\int H^2\,dA .
$$

Only a sequence tending to infinity with this upper comparison is needed. This is a hypothesis in higher dimensions. Every section has $\int E(\nu)\,dA=\pm\Omega q$ by Maxwell's equation, with $\nu$ now the spatial outward normal to the section.

For $J=\int H^2\,dA$, the first variations $\partial_s dA=dA$ and $\partial_s H=-\Delta(1/H)-(|k|^2+\operatorname{Ric}_\gamma(\nu,\nu))/H$ yield, by the Gauss equation and integration by parts,

$$
J'=\int(\mathcal R-\mathrm{Scal}_\gamma-|k|^2-2|\nabla\log H|^2)\,dA .
$$

In $M'$ the term $J/n$ cancels the trace part of $|k|^2$. The electric term in (4) satisfies $\int|E|^2dA\ge\Omega q^2/\rho^n$. Thus

$$
M'(s)\ge -\frac{\rho}{2n^2\Omega}\left(\int W\,dA+U(s)\right),
$$

where $[x]_+=\max(x,0)$ and

$$
U(s)=\left[\int
\left(\mathcal R-\frac{np}{\rho^2}-|k^\circ|^2-2|\nabla\log H|^2\right)dA\right]_+ .
$$

For $n=2$, Gauss–Bonnet gives $U=0$. In higher dimensions the formula keeps the error from the intrinsic scalar curvature. Write $v=|\nabla_\gamma s|=H$ in the flow region. Integration and coarea give

$$
m(t)\ \ge\ M(0)-\frac1{2n^2\Omega}
\left(\int_{\rm slice}\rho v W\,dV_\gamma+\int_0^\infty \rho U(s)\,ds\right). \tag{6}
$$

**Weak alternative for $D=4$.** Take a slice diffeomorphic to the exterior of a ball in $\mathbb R^3$ with a smooth outward-minimizing initial sphere and a complete asymptotically flat end as in [Huisken–Ilmanen](https://math.jhu.edu/~js/Math646/huisken-ilmanen.pdf) (HI), (0.1). For definiteness assume in the asymptotic chart $\gamma-\delta=O_2(|x|^{-1})$ (decay with two derivatives), integrable scalar curvature and finite ADM mass. Extend the metric smoothly across the cut to fill in a ball for the auxiliary flow only. No extension of the electric data through that ball is used. The filled space is complete and simply connected. Use HI's proper weak solution (Theorem 3.1), connectedness (Lemma 4.2), area growth (Lemma 1.6) and Geroch inequality (5.24). Smoothness gives the starting regularity of (5.21). For the weak flow time $s$ set $v=|\nabla_\gamma s|$, zero almost everywhere in jump regions, and require

$$
\int_{\rm slice}\rho v|W|\,dV_\gamma<\infty,\qquad \rho=r e^{s/2}.
$$

For time-dependent slices assume measurability and absolute integrability also after time averaging. Static electrostatic exteriors have $W=0$ and nonnegative spatial scalar curvature.

Here are the details needed for the **signed** term. Denote a weak leaf by $S_s$, the uncharged Hawking mass by $m_H=M-q^2/(2\rho)$ and set

$$
J_W(s)=\frac1{32\pi}\int_0^s \rho(\sigma)\int_{S_\sigma} W\,dA\,d\sigma .
$$

Coarea gives finite total variation and a finite limit of $J_W$. In particular (4) yields $\int \rho v(\mathrm{Scal}_\gamma)_-\,dV_\gamma\le\int\rho v|W|\,dV_\gamma$, where the negative part is nonnegative. In HI (5.24) the scalar integral has coefficient $\rho/(32\pi)$ and the topology term is nonnegative for connected leaves. Substitute (4). Gauss–Green on the region between the cut and almost every leaf gives $\int |E|^2dA\ge4\pi q^2/\rho^2$. The resulting electric contribution is at least $q^2/(4\rho)$ per unit flow time, canceling the derivative of $q^2/(2\rho)$. Thus on each interval $[s_1,s_2]$,

$$
\begin{aligned}
\widehat M&=m_H+\frac{q^2}{2\rho}+J_W,\\
\widehat M(s_2)-\widehat M(s_1)&\ge
 c_0\int_{s_1}^{s_2}\rho\int_{S_\sigma}
 (|k^\circ|^2+|\nabla\log H|^2)\,dA\,d\sigma
\end{aligned}
$$

for a universal $c_0>0$, with the weak curvature terms of HI. This is the charged argument reviewed in [McCormick §3](https://arxiv.org/pdf/1907.07967), retaining $J_W$. The monotone quantity is $\widehat M$. Plain $m_H$ need not be monotone.

For clarity, we detail the change to the proof of HI Lemma 7.4 so that the asymptotic comparison uses only this compensated monotonicity.

1. The blow-down and gradient estimates HI (7.5), (7.12) under the stated falloff give convergence of the rescaled leaves to the unit sphere in $C^1$ and $H\le C'/\rho$ almost everywhere at late times. These estimates precede the use of mass monotonicity. Consequently $\int H^2\,dA$ is bounded and $|m_H|\le C''\rho$ at almost every late time.
2. On unit time intervals starting at large regular times, the increase of $\widehat M$ is at most a constant times the initial $\rho$ by that bound and boundedness of $J_W$ (take endpoints where the estimates hold). The preceding inequality therefore bounds the unweighted integral of $\int|k^\circ|^2dA$ over each such interval. Select a sequence going to infinity with $\int|k|^2dA$ bounded. HI's metric comparison (7.11) gives $\int H^2dA\ge16\pi-O(1/\rho)$ on this sequence, hence a uniform upper bound for $m_H$ there. Boundedness of the correction and monotonicity now bound $\widehat M$ above everywhere.
3. The weighted shear and gradient integral is thus finite on the tail. Choose a second sequence on which both unweighted leaf integrals tend to zero. This is exactly the input to the rescaling and compactness step of HI Lemma 7.4, step 3. It gives (7.13)–(7.14), namely $H-2/\rho$ and $k-g_{S_s}/\rho$ tend to zero in leaf $L^2$. HI step 4, through the ADM flux comparison after (7.15), gives $\limsup m_H\le m(t)$ **along this sequence**. The expansion and integration by parts there do not use a scalar curvature sign.
4. Since $\widehat M$ converges and its correction tends to $J_W(\infty)$, the same upper limit holds for $m_H$ along the flow. In particular $M(0)=\widehat M(0)\le m(t)+J_W(\infty)$. This yields (6) with $U=0$ by coarea. No bound on the supremum of the uncorrected mass by ADM is used.

## 4. Combining the two estimates

With $\langle\cdot\rangle$ the normalized spatial cut average at time $t$, define

$$
\begin{aligned}
R^p&=\overline{r^p},\qquad T=\overline{r^{n+1}},\qquad
z=\overline{r^n\langle N\rangle},\\
\mathcal D&=\overline{r^p\left\langle
\left(\frac{rH}{n}-N\right)^2+\frac{2r}{n}NK_-
\right\rangle}\\
&\quad+\frac{1}{n^2\Omega}\overline{\left[
\int_{\rm slice}(\rho v-2nN) W\,dV_\gamma
+\int_0^\infty \rho U(s)\,ds\right]} .
\end{aligned} \tag{7}
$$

The formula for $z$ is the actual tube volume divided by $\beta\Omega$ because the slices meet it orthogonally. $\mathcal D$ is signed. The test needs no knowledge of the on-shell action. One may replace the integrand $(\rho v-2nN)W$ by its positive part for a more restrictive test. For instance maximal slices ($P=0$) with $\rho v\le 2nN$ give no positive loss from that term.

Combine (5) with (6) and complete the square using $2Nw-w^2=N^2-(w-N)^2$ for $w=rH/n$. This gives

$$
\frac{2 I_Q}{\beta C}\ge\sum_i\left[
 R^p+q^2\overline{r^{-p}}+\overline{r^p\langle N^2\rangle}-\mathcal D
\right].
$$

Cauchy–Schwarz gives $\overline{r^{-p}}\ge 1/R^p$ and $z^2\le T\overline{r^p\langle N^2\rangle}$ since $2n-p=n+1$. This proves the first inequality in (2) under (1). With time-independent $r$, $T=R^{n+1}$, so that (3) follows directly for static electrostatic four-dimensional exteriors with the weak comparison. Time variation can also be tolerated, for example if every $\mathcal D_i\le0$ and $T_i\le R_i^{n+1}/c_i$.

## 5. Optimization, charge sum and scope of the gap

It suffices to maximize the one-end exponent with $q\ge0$, since reversing a negative charge only increases the chemical contribution. For $q=0$ the upper bound is nonpositive. For $q>0$, put $R_0=q^{1/p}$ and $x=R/R_0$. The least cost for fixed $q$ in (2) occurs at $z=z_c(q)$. Minimizing in $R$ gives

$$
\frac{p}{n+1}(x^{2n}-x^2)
   =c\left(\frac{K_c}{\beta\Omega}\right)^2(GR_0^2)^{2/D} . \tag{8}
$$

Indeed the derivative with respect to $\log R$ has sign given by $p(R^p-q^2/R^p)-(n+1)c z_c^2/R^{n+1}$. It is negative for $x\le1$ and changes sign exactly once above one. Substitution gives the minimum cost in units $\beta C$,

$$
h_c(q)=q\frac{n x^p+x^{-p}}{n+1},\qquad
h_c'(q)=\frac{(n+2/D)x^p+(1-2/D)x^{-p}}{n+1} .
$$

The derivative follows by differentiating the cost at fixed minimizing radius and including $z_c'(q)$. It grows strictly from one to infinity. The unique $x_*>1$ at which it equals $\phi$ is independent of $c$. For $c=1$ the cost equals half the RN two-end cutoff action in DIM (5.52)–(5.53) in these units. Equality of the relaxed minimum with the comparator also follows by inserting $N^2=p(1-x^{-2p})/(n+1)$ for the symmetric RN junction. Define

$$
\begin{aligned}
q_*&=G^{-p/2}\left(\frac{\beta\Omega}{K_c}\right)^{Dp/2}
 \left[\frac{p}{n+1}(x_*^{2n}-x_*^2)\right]^{Dp/4},\\
B&=2\beta C\,[\phi q_*-h_1(q_*)]
=\frac{4\beta C q_*}{D(n+1)}(x_*^p-x_*^{-p})>0 .
\end{aligned}
$$

For general $c$ the maximizing charge is $c^{-Dp/4}q_*$ by (8) and the one-end maximum is $c^{-Dp/4}B/2$. This gives (2) with no need to assume that the three independently maximizing charges can be realized. A fixed charge lattice can only lower an upper bound. For the comparator, lattice rounding at fixed $G$ costs $o(B)$ by continuity after scaling $q$ by $q_*$.

**Sharper bound when a spatial Gauss relation exists.** Suppose all $c_i=c$ and $\sum_i\epsilon_i q_i=0$, with $\epsilon_i=\pm1$. For a common sign the chemical term vanishes and $L\le0$. Otherwise the largest absolute charge $s$ is the sum of the other two magnitudes. Convexity of $h_c$ (extended continuously by zero) gives

$$
L\le\beta C\max_{s\ge0}\{2\phi s-h_c(s)-2h_c(s/2)\}
    <\frac32 c^{-Dp/4}B. \tag{9}
$$

The maximum is attained at the unique solution to $h_c'(s)+h_c'(s/2)=2\phi$. The strict inequality follows since the three one-end maxima require $s=s/2=c^{-Dp/4}q_*>0$, which is impossible. Scaling by the maximizing one-end charge shows the gap is a fixed fraction at fixed $D,\phi,c$. This is the exact optimum of the relaxed split-charge bound, attained algebraically for magnitudes $s,s/2,s/2$ with the lone opposite orientation on $s$ and all thermodynamic charges positive. It is no assertion of geometric attainment.

**From an exponent to a sector.** Let $G,K_c,\phi$ and the charge unit be fixed, $\ell_{\rm Pl}=G^{1/n}$ and $\beta/\ell_{\rm Pl}\to\infty$. Then $B$ grows as $(\beta/\ell_{\rm Pl})^{n(n+1)/2}$. Suppose the whole selected sector obeys (1) with fixed $c_i$. Include all factors beyond $\exp L$ in a possibly complex measure $\mu_\beta$. One sufficient condition is that in each unit box in the six dimensionless coordinates

$$
a_i=|q_i|/q_*,\qquad b_i=z_i/q_*^{n/p},
$$

the projected **total variation** is at most $\exp(o(B))(1+\sum_i(a_i+b_i))^k$, uniformly with fixed $k\ge0$. This allows polynomial counting and integration factors. It includes multiplicities at fixed charges and areas. It is an assumption on the actual weight, not a prediction of a determinant.

To check tails, scale $R=q_*^{1/p}y$. The cost per end in (2) divided by $q_*$ is $(y^p+a^2/y^p+c b^2/y^{n+1})/2$. Minimizing just the first and third terms gives a lower bound $d_c b^{p/n}$ with $d_c>0$. The cutoff enforces $b\ge d\,a^{(n+2/D)/p}$ with $d>0$ independent of $\beta$, by (8) at $q_*$. Thus half the lower bound controls $a^{1+2/(Dn)}$, which eventually dominates the linear chemical term. Outside a fixed bounded box the total exponent is bounded above by $-d' B\sum_i(b_i^{p/n}+a_i^{1+2/(Dn)})$ for some $d'>0$, enlarging the box to absorb the bounded positive part. The polynomially weighted tail is summable. On the bounded box apply (2) and the triangle inequality. Therefore

$$
\log\left|\int_{\rm sector} e^L\,d\mu_\beta\right|
\le \frac{B}{2}\sum_i c_i^{-Dp/4}+o(B). \tag{9a}
$$

At the classical rates of DIM, $\log\kappa_2^{\rm IR}=B+o(B)$ and $\log\kappa_1=O((\beta/\ell_{\rm Pl})^n)=o(B)$. Hence (9a) excludes restoration from this sector alone when $\sum_i c_i^{-Dp/4}<4$. For a sector with one charge uniformly $o(q_*)$ and $c_i=1$ the uniform bound improves to $B+o(B)$ since that end adds at most $\beta C\phi |q_i|=o(B)$.

DIM footnote 19 permits one-loop effects of order $B$ at fixed $K_c$. If the weight bound instead costs $\exp(\delta B+o(B))$ and the comparator has $\liminf\log\kappa_2^{\rm IR}/B\ge1-\eta$, the same argument gives a gap when $\tfrac12\sum c_i^{-Dp/4}+\delta<2(1-\eta)$ and $\log\kappa_1=o(B)$. Verifying such inputs for the unrestricted theory is a separate question.

## 6. Theorem 2. One locally spherical junction forces equal flux magnitudes

Suppose a connected smooth electrovac core is joined directly across the three disjoint area constraints to exact electric RN exteriors. There is no other seam inside the core. The RN parts are regular up to the cuts. At just **one** cut suppose there is an open patch swept out by patches of RN sphere orbits along a curve in the two-dimensional base. A constant-radius patch suffices. Alternatively, one cut may have zero jump, with arbitrary shape. Then

$$
|q_1|=|q_2|=|q_3| .
$$

In the charged case every active cut is locally swept out by sphere orbits. We impose neither a sphere bundle nor homology of the spheres in the core. The conclusion concerns magnitudes. With arbitrary orientation choices it does not exclude a sign flip. The following argument uses local electrovac regularity, not the mass comparison above.

### Transmitting spherical data through one cut

First record two continuation facts. In Gaussian distance $w$ from a hypersurface write $g=dw^2+h(w)$ and $K=\partial_w h/2$. The tangential trace-reversed Einstein equations solve for $\partial_w K_{ab}$ since

$$
\operatorname{Ric}^g_{ab}=\operatorname{Ric}^h_{ab}
-\partial_w K_{ab}-(\operatorname{tr}K)K_{ab}+2K_{ac}K^c{}_b .
$$

The $wab$ components of $df=0$ and the tangential divergence equations $\partial_\mu(\sqrt{\det h}\, f^{\mu a})=0$ solve for all normal derivatives of $f$. These evolution equations recursively determine all jets from $h,K,f$ on the surface. In particular, matching those data at a zero jump makes the union smooth by matching jets.

In a smooth electrovac region the fields are real analytic in harmonic coordinates. To see this, impose local Coulomb gauge on a potential of $f$ by solving a scalar Poisson equation. Use the harmonic-coordinate Ricci equation and the Hodge Laplace equation for that potential. The latter can contain second derivatives of the metric, while the former contains at most first derivatives of the potential. The principal symbol is triangular with diagonal blocks scalar multiples of $g^{ab}\xi_a\xi_b$ times identities. The coefficients are analytic functions of the unknowns and their jets for $g>0$. Apply the interior elliptic analyticity theorem of Morrey as stated in [Tod, Theorem 1.1](https://arxiv.org/pdf/0704.2508). We use this theorem for the Euclidean system, without a stationarity hypothesis.

For an active spherical patch $K_+$ is constant by §2 and the constant jump. With arclength on the generating curve, this trace is its signed geodesic curvature (in the convention $g(\nabla_T\nu,T)$) plus $n\,\nu(\log r_{\rm RN})$. This prescribes an analytic second-order ODE for the curve in the regular RN base, hence the data on the patch are analytic. The core-side $K$ differs by a constant multiple of $h$, and the field matches. All core Cauchy data inherit the local rotation symmetry.

For precision, extend the **core data** a short distance to the other side in place of the physical exterior. The Gaussian evolution system above has analytic coefficients and is solved for normal derivatives. Adjoining first tangential derivatives of $h$ as unknowns puts it in first-order normal form. The [Cauchy–Kovalevskaya theorem](https://encyclopediaofmath.org/wiki/Cauchy-Kovalevskaya_theorem) supplies an analytic local extension. All unused equations have zero jets there at the cut by the recursion and the actual smooth one-sided solution. Analyticity makes them hold on the extension. The jets also show that the new union is smooth. Analytic uniqueness of the extension gives local spherical symmetry on its added side, with the base field purely electric. For $n=2$ an invariant angular two-form could occur, but its coefficient vanishes initially and is constant by closure. For a zero jump we can instead use the actual RN patch on the other side. The construction needs analytic data only on the added side, with smoothness up to the cut on the given core side.

### A local invariant that detects the charge

On the added patch the metric has form $g_B+r^2d\Omega_n^2$, and $f$ is a multiple of the base volume form. Maxwell's equation there gives $V=|f|^2=q_1^2/r^{2n}$ using the form norm, after labeling this end 1. This follows by continuity of both the sphere metric and the field, including for a moving cut. If $q_1=0$, analytic continuation gives $f=0$ throughout the core and continuity proves the result. Otherwise $f$ is simple wherever nonzero in the connected union since $f\wedge f=0$ continues analytically.

Where $V>0$, let $L_0=\ker f$ and $\mathcal P=L_0^\perp$ (dimensions $n$ and two). Their orthogonal projections are analytic, since the projection to $\mathcal P$ is $-(f^\sharp)^2/V$ using the skew endomorphism. Define $B_L(X,Y)=(\nabla_XY)_{\mathcal P}$ for vectors in $L_0$, $b_L=\operatorname{tr}_{L_0}B_L/n$, and let $\mathcal K_L$ be the average ambient sectional curvature over the coordinate two-planes of any orthonormal frame in $L_0$ (a normalized trace). On the warped patch,

$$
\begin{gathered}
(\nabla_XY)_{L_0}=0\quad (X,Y\in\mathcal P),\qquad
B_L=g|_{L_0}\,b_L,\qquad b_L=-\nabla\log r=\frac{\nabla\log V}{2n},\\
\mathcal K_L+|b_L|^2=\frac1{r^2}
                  =\left(\frac{V}{q_1^2}\right)^{1/n}. \tag{10}
\end{gathered}
$$

These identities follow from the warped metric connection and the Gauss equation for a sphere fibre. All extend by analyticity on the component of $V>0$ containing the patch. No path of finite length in a compact smooth neighborhood can reach a first zero of $V$ from this component. Indeed $\mathcal K_L$ stays bounded by the curvature norm even if the plane varies. Equation (10) bounds $|b_L|$, hence $|\nabla\log V|$, preventing such a zero. Piecewise smooth paths and smooth one-sided collars therefore extend (10) throughout the connected core and up to every cut.

### What happens at a cut of arbitrary shape

The planes agree across a cut by Maxwell transmission. For $X$ tangent to the cut and $Y$ any common vector field along it, the connection difference in the common normal frame is

$$
(\nabla^+_X-\nabla^-_X)Y
   =a\big(\langle Y,\nu\rangle X-\langle X,Y\rangle\nu\big). \tag{11}
$$

This follows by decomposing $Y$ into tangential and normal parts and using the jump of $K$. Pick a unit $X\in\mathcal P$ tangent to the cut, available by dimension, and use a section $Y$ of $\mathcal P$ with $Y=X$ at this point. The $L_0$ projection of the left side vanishes by (10) and the RN connection. If $a\ne0$ this forces $\nu\in\mathcal P$ everywhere. Thus $L_0$ is tangent and the RN sphere patches are integral leaves within the cut. Their intrinsic curvature is the same on both sides. By (10) and the Gauss equation it equals $(V/q_1^2)^{1/n}$ on the core side and $(V/q_i^2)^{1/n}$ on the RN side. This gives the desired equality. At a zero jump smooth matching gives equal values of the ambient expression in (10) directly. This completes the proof.

## 7. Theorem 3. Obstruction to attaching a multicentre throat

The [Brill instanton](https://arxiv.org/pdf/hep-th/9202037) mentioned in DIM footnote 22 motivates a different attempt. In four dimensions the local form in [Maldacena, Michelson and Strominger, (4.14)–(4.16)](https://arxiv.org/pdf/hep-th/9812073) has a real magnetic field. Its imaginary electric dual has the same stress tensor, since Euclidean duality alone reverses the Maxwell stress in four dimensions. Consider the following local electric data, allowing any $n\ge2$,

$$
g=U^{-2}dw^2+U^{2/p}d\mathbf x^2,\qquad
f=\pm \frac1p d(U^{-1})\wedge dw,\qquad
U=u_0+\sum_{j=1}^k\frac{\mu_j}{|\mathbf x-\mathbf a_j|^p}
$$

on the regular region $U>0$ in a product of a time direction (possibly periodic) with a domain in $\mathbb R^{n+1}$, with distinct centres and positive $\mu_j$. For the normalization in §1, the factor $1/p$ follows by taking $U=1+\mu/|\mathbf x|^p$ and $r^p=|\mathbf x|^p+\mu$, so that $U^{-1}=1-\mu/r^p$ and the flux magnitude is $\mu$. For $k\ge2$ **no compact closed regular hypersurface** in this region can be joined to an electric RN exterior by the source-free pure-area conditions. The hypersurface may be tilted and the identification may mix the time and spatial coordinates. Only the displayed local form and a single-valued $U$ on the cut are used.

First suppose the RN field is nonzero. Then $\nabla_{\mathbf x}U\ne0$ everywhere on the cut by transmission. Write $u=U\partial_w$, $e$ for the spatial unit vector along the gradient of $U$, and use $\mathcal P=\operatorname{span}(u,e)$ and $L_0=\ker f$ as before. For every $X$ in $\mathcal P$, $(\nabla_X u)_{L_0}=0$ on this side. In fact $\nabla_e u=0$ and $\nabla_u u$ is along $e$. On the RN side $\mathcal P$ is totally geodesic, so the same projection vanishes for the matched vector $u$ along a tangent direction $X\in\mathcal P$ on the cut.

For a nonzero jump, $U$ achieves a maximum on the compact cut and there $\nu=\pm e$. In a neighborhood with $\langle\nu,e\rangle\ne0$, take $X=\langle\nu,e\rangle u-\langle\nu,u\rangle e$, which is tangent. Project (11) with $Y=u$ onto $L_0$. It gives $a\langle\nu,e\rangle\nu_{L_0}=0$. Hence $L_0$ is tangent throughout an open patch. Its integral leaves are pieces of RN spheres on one side and pieces of constant-$w$, constant-$U$ hypersurfaces in space on the other.

On each such leaf the form norm $|f|$ is constant by the RN formula. Moreover the leaf is totally umbilic in the full metric on the multicentre side. Indeed its RN second fundamental form as a normal-vector-valued tensor is a vector times the induced metric, and (11) changes it only by a normal vector times the same metric. At zero jump the smooth continuation argument of §6 gives the same umbilicity and constancy of $V$ along $L_0$ in an open collar of the multicentre region, so it suffices to take a leaf there.

Constant-$w$ slices are totally geodesic. Umbilicity of a spatial hypersurface is invariant under a conformal change of its ambient metric, since the correction to the second fundamental form apart from scaling is pure trace. Thus in flat $\mathbf x$ space the leaf is locally part of a sphere or a hyperplane. Indeed flat Codazzi makes its common principal curvature constant for $n\ge2$, and integrating the normal derivative yields the alternatives. On the leaf, $U$ and $|\nabla_{\mathbf x}U|$ are both constant since $|f|=p^{-1}U^{-1-1/p}|\nabla_{\mathbf x}U|$. On a connected patch this fixes the signed normal derivative too.

A harmonic function with those data is locally radial about that sphere's centre or affine normal to the plane. Match the two constants with $A+B|\mathbf x-\mathbf a|^{-p}$ or an affine function. The difference has zero Cauchy data. The Laplace equation recursively sets every normal derivative to zero and harmonic analyticity gives equality locally. The explicit multicentre function would then equal that comparison function everywhere off the finitely many poles and the possible comparison centre, a connected domain. Its distinct nonremovable poles contradict this. If the RN field vanishes, $\nabla_{\mathbf x}U=0$ on the cut. Spatial projection has rank at least $n$, giving a patch of spatial hypersurface or an open set of critical points. In the hypersurface case the constant value and zero derivative extend harmonically as that constant (extend the difference by zero to one side and use the weak Laplace equation). This is again impossible.

The result concerns a **direct** attachment without charged or anisotropic sheets. It does not exclude a distorted electrovac transition region. The original splitting geometry has different ends and is not contradicted.

## 8. Remaining question

The action test does not cover arbitrary complex metrics, unconstrained topology sums, interiors with unaccounted boundary terms, or exteriors that fail its geometric hypotheses. The two matching obstructions leave open geometries with sufficiently deformed ends and core. In particular we do not know whether a contributing unequal-flux saddle exists, or whether contributions outside (9a) can restore positivity. The finite magnetic cavity considered in [Herderschee and Remmen, §VII, footnote 15](https://arxiv.org/pdf/2612.02568) provides no estimate for this missing electric sector.
