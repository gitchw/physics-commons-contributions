# Sharp Cartesian convergence domains for normalizing the quartic oscillator

This note corrects [the original proof for PC-15850](https://github.com/gitchw/physics-commons-contributions/blob/a67583ced4bab2681bd7b1810309514c750c40b2/pc15850/proof.md). The qualitative normalization of a direct product is classical. The scalar energy radius is also known [MV, Eq. (2.19)]. The question addressed here is how far the **forward symplectic coordinates themselves** can converge in the original Cartesian variables. See [sources and attribution](sources.md).

## 1. Result and conventions

Write

$$
 h_\varepsilon(q,p)=\frac{q^2+p^2}{2}+\frac{\varepsilon q^4}{4},
 \qquad H=h_{\varepsilon_1}(q_1,p_1)+\sqrt2\,h_{\varepsilon_2}(q_2,p_2),
 \qquad \varepsilon,\varepsilon_j>0.
$$

Use $dq\wedge dp$ and $\dot q=h_p,\ \dot p=-h_q$. Let $A_\varepsilon(E)$ be the area inside a small real oval divided by $2\pi$, and $B_\varepsilon=A_\varepsilon^{-1}$ at zero. Write $I_j=(Q_j^2+P_j^2)/2$ and $B(I)=B_{\varepsilon_1}(I_1)+\sqrt2 B_{\varepsilon_2}(I_2)$. A forward normalizer here is a real analytic symplectic germ $\Phi:(q,p)\mapsto(Q,P)$ fixing zero with $H=B(I)\circ\Phi$, using this ordering of the frequencies.

**Theorem.** Put

$$
 \mathcal D_\varepsilon=\{(q,p)\in\mathbb C^2:
        \varepsilon |q|^2+\sqrt{2\varepsilon}\,|p|<1\}.
$$

There is a single forward normalizer whose coordinate Taylor series have common open domain of absolute convergence exactly $\mathcal D_{\varepsilon_1}\times\mathcal D_{\varepsilon_2}$. Every forward normalizer has its common open domain contained in that product, even if the map is allowed to mix the two oscillators. Equivalently, for positive radii $a_j,b_j$, a normalizer with holomorphic components on the entire open polydisc $|q_j|<a_j,\ |p_j|<b_j$ exists **if and only if**

$$
 \varepsilon_j a_j^2+\sqrt{2\varepsilon_j}\,b_j\le 1
 \qquad(j=1,2).                                                    \tag{1}
$$

The same assertion holds for one factor. Its largest equal radius is $\sqrt{(2-\sqrt3)/\varepsilon}$. The open-domain statement makes no assertion about pointwise summability on the boundary. It concerns the Taylor series of a map that is a symplectic conjugacy near zero. It does not require global complex injectivity, or give the domain of its inverse map.

For comparison, the exact Taylor radius of the scalar $B_\varepsilon$ is

$$
 R_\varepsilon=\frac{2\sqrt2}{3\pi\varepsilon}.                     \tag{2}
$$

McRae and Vrscay [MV] use a term $\lambda q^4$ and give the radius in $\lambda$ at fixed action $J$. With unit mass and frequency and $\lambda=\varepsilon/4$, their formula is $|\lambda|J=\sqrt2/(6\pi)$. The scaling $B_\varepsilon(I)=B_1(\varepsilon I)/\varepsilon$ follows from the area integral below. Thus (2) is the same threshold. We include an independent proof, especially the exclusion of closer complex singularities.

The quadratic part of $H$ is positive definite. For every nonzero integer pair $k$, the nonzero integer $k_1^2-2k_2^2$ gives $|k_1+\sqrt2 k_2|\ge 1/(2|k|_1)$. The Hessian of $B$ at zero is $\operatorname{diag}(3\varepsilon_1/4,3\sqrt2\,\varepsilon_2/4)$ by Section 2. Integrability here already follows from the two separate energies. These results give no implication for general coupled Hamiltonians in PC-15850.

## 2. The area integral

Suppress the index $\varepsilon$ for one oscillator. Use angular average $\langle f\rangle=(2\pi)^{-1}\int_0^{2\pi} f(\alpha)\,d\alpha$ and put $c=\cos^4\alpha$. In ordinary polar coordinates $q=\sqrt{2J}\cos\alpha,\ p=\sqrt{2J}\sin\alpha$, the radial equation is $E=J+\varepsilon cJ^2$. Solve for the root near zero and average the enclosed area. This gives

$$
 A(E)=\left\langle\frac{2E}{1+\sqrt{1+4\varepsilon c E}}\right\rangle,
 \qquad A'(E)=\left\langle(1+4\varepsilon c E)^{-1/2}\right\rangle.   \tag{3}
$$

All roots are principal unless indicated otherwise. Both formulas are holomorphic for $E$ off $(-\infty,-1/(4\varepsilon)]$, by uniform bounds on compact subsets. On this slit plane both $A'$ and $A(E)/E$ have positive real part, with the quotient filled in at zero. Since $\langle c\rangle=3/8$, we get $A(E)=E-3\varepsilon E^2/8+O(E^3)$ and $B_\varepsilon(I)=I+3\varepsilon I^2/8+O(I^3)$.

### The singular energy

Let $z=-4\varepsilon E$ and $F(z)=-4\varepsilon A(-z/(4\varepsilon))$ on $S=\mathbb C\setminus[1,\infty)$. Then

$$
 F(z)=\left\langle\frac{2z}{1+\sqrt{1-cz}}\right\rangle,
 \qquad F'(z)=\langle(1-cz)^{-1/2}\rangle.                       \tag{4}
$$

For $0<\delta<1/2$, $F'(1-\delta)$ is bounded above and below by positive constant multiples of $\log(1/\delta)$ as $\delta\downarrow0$. Indeed, near the maxima of $c$, $1-c$ is comparable to squared distance $s^2$ from the maximum, and $c$ is bounded below there. Integrate $(\delta+s^2)^{-1/2}$ on a fixed short interval. Away from these neighborhoods the integrand is uniformly bounded. In particular $A'$ diverges as $E$ decreases to $E_*=-1/(4\varepsilon)$ along the real line.

The continuous limit $r=F(1)$ follows directly from (4). To evaluate it, consider the auxiliary real oval of $(p^2+q^2)/2-q^4/4$ at energy $z/4$ for $0<z<1$. The smaller radial root in the same polar calculation shows that its area divided by $2\pi$ is $F(z)/4$. As $z\uparrow1$ the enclosed regions increase to the central region bounded by $p=\pm(1-q^2)/\sqrt2$ for $|q|\le1$, up to its boundary. Thus

$$
 \frac r4=\frac{1}{2\pi}\int_{-1}^1\sqrt2(1-q^2)\,dq
          =\frac{2\sqrt2}{3\pi}.
$$

This auxiliary area only evaluates the analytic continuation of (3). The Hamiltonian in the theorem retains positive quartic coefficients.

## 3. The scalar inverse and the correction to the earlier bound

**Excluding nearer singularities.** On $S$, $\operatorname{Re}F'>0$. Hence $F$ is injective on each open half-plane, by integrating the derivative along a segment. For $c>0$ the integrand for $F$ equals $2(1-\sqrt{1-cz})/c$ and preserves the sign of the imaginary part. The same holds for its limit at $c=0$. The two images are disjoint and avoid the real line, where $F$ is strictly increasing on $(-\infty,1)$. Thus $F$ is univalent throughout $S$.

Two estimates control the boundary of $F(S)$.

* In (4) the reciprocals $1/(1+\sqrt{1-cz})$ occupy one closed quadrant for any fixed $z$. Projection onto its bisector gives $|F(z)|\ge \sqrt2 |z|/(1+\sqrt{1+|z|})$, which tends to infinity with $|z|$.
* If $z\to t\ge1$ in $S$, then $\liminf\operatorname{Re}F(z)\ge r$. Indeed for each fixed real $s<1$ and nonreal $z$ sufficiently near $t$, compare along the horizontal segment from $s+i\operatorname{Im}z$ to $z$, using $\operatorname{Re}F'>0$. Take the lower limit, then let $s\uparrow1$. For real approaches to $1$ use continuity from the left.

Every finite boundary point of the image arises from a sequence leaving compact subsets of $S$, since $F$ is open. By the two estimates it must have real part at least $r$. The connected half-plane $\operatorname{Re}w<r$ contains $F(0)$ and no image boundary, so lies in $F(S)$.

**Sharpness.** The logarithmic estimate in Section 2 gives

$$
 \Delta=r-F(1-\delta)\asymp\delta\log(1/\delta)
$$

by integration. If $F^{-1}$ were holomorphic at $r$, its value would be $1$ and its derivative zero because $\delta/\Delta\to0$. Taylor's theorem would imply $\delta=O(\Delta^2)$, contradicting $\Delta^2/\delta\to0$. This proves (2). In the product each axis restriction already has the indicated obstruction.

**Repair of the original Section 3.** The original, smaller bound $1/(200\varepsilon)$ now follows from (2). For a direct check of the earlier estimate put $a=\varepsilon E$, $\sigma=\sqrt{1+4a}$ and $b=(\sigma-1)/(\sigma+1)$. The estimate $|\sigma-1|<1/40$ alone did not yield the claimed bound by the triangle inequality. Use

$$
 \operatorname{Re}\sigma=\sqrt{\frac{|1+4a|+\operatorname{Re}(1+4a)}{2}}
 \ge\sqrt{1-4|a|},\qquad
 |b|=\frac{4|a|}{|1+\sigma|^2}.
$$

For $|a|\le1/100$ use $\operatorname{Re}\sigma>97/100$, giving $|b|<400/197^2<1/96$. For $|a|\le1/50$ use $93/100$, giving $|b|<800/193^2<1/46$. Then $|\sqrt{1-b}-1|\le |b|/(1+\sqrt{1-|b|})$ gives the required $1/190$ and $1/90$ bounds respectively. The sharper result above does not use these small-disc estimates.

## 4. A Cartesian construction through the equilibrium

**Time convention.** With the stated convention $\iota_{X_h}(dq\wedge dp)=dh$. If $\theta$ increases in positive Hamiltonian time from the positive turning point, $\dot\theta=1/A'(E)$ and $dq\wedge dp=d\theta\wedge dA$. In fact, differentiating the oval area gives $2\pi A'(E)$ equal to the period, or one may integrate the time element in the coordinates below. Thus the correct pair is $Q=\sqrt{2A}\cos\theta,\ P=-\sqrt{2A}\sin\theta$. In the harmonic case the trajectory starting at $(r,0)$ is $(r\cos t,-r\sin t)$. The old positive sine with a positive-time angle reversed the orientation. We now use an increasing **geometric** angle in the plane, which decreases in positive time, and eliminate angles from the final formula.

Set
$$
 x=q\sqrt{1+\varepsilon q^2/2},\quad X=x^2,\quad T=x^2+p^2=2h_\varepsilon,
 \quad \lambda=2\varepsilon\cos^4\alpha,\quad
 D(T)=A'(T/2)=\langle(1+\lambda T)^{-1/2}\rangle .
$$

For real $q$ the substitution $q\mapsto x$ is an increasing diffeomorphism. Its inverse derivative has a useful integral representation

$$
 g(X)=\frac{dq}{dx}
 =\frac{\sqrt{(1+\sqrt{1+2\varepsilon X})/2}}{\sqrt{1+2\varepsilon X}}
 =\left\langle\frac{1}{1+\lambda X}\right\rangle.                \tag{5}
$$

The first equality after the derivative follows from $1+2\varepsilon X=(1+\varepsilon q^2)^2$. For the average put $v=\sqrt{2\varepsilon X}$ for real $X\ge0$. Split $1/(1+v^2\cos^4\alpha)$ as the half-sum of $1/(1\pm iv\cos^2\alpha)$. The average of $1/(1+a\cos^2\alpha)$ is $(1+a)^{-1/2}$ by substituting $\tan\alpha$ on a quadrant, first for $a\ge0$ and then by holomorphic continuation off $(-\infty,-1]$. Taking the real part of $(1+iv)^{-1/2}$ gives (5).

**A primitive with no angle or energy denominator.** Define
$$
 K_\lambda(x,p)=
 -\frac{xp}{2\sqrt{1+\lambda T}}
 \int_0^\lambda \frac{ds}{\sqrt{1+sT}\,(1+sX)},
 \qquad \beta(x,p)=\frac{\langle K_\lambda(x,p)\rangle}{D(T)}.       \tag{6}
$$

On real circles write $(x,p)=\sqrt T(\cos\phi,\sin\phi)$ and let $L=x\partial_p-p\partial_x=\partial_\phi$. Then

$$
 LK_\lambda=\frac{1}{1+\lambda X}-\frac{1}{\sqrt{1+\lambda T}},
 \qquad 1+L\beta=\frac{g(X)}{D(T)}.                               \tag{7}
$$

To verify the first identity, on an arc with $x\ne0$ differentiate $\arctan(p/(x\sqrt{1+sT}))$ with respect to $s$ at fixed $x,p$. The result is $-xp/(2\sqrt{1+sT}(1+sX))$. The $\phi$ derivative of the same arctangent at fixed $T$ is $\sqrt{1+sT}/(1+sX)$. Subtract the value at $s=0$ and divide by $\sqrt{1+\lambda T}$ to obtain (7), which extends by continuity. Average and apply (5) to get the second identity.

With $\mathrm{Rot}_u$ the matrix with rows $(\cos u,-\sin u)$ and $(\sin u,\cos u)$, define the forward map by

$$
 \binom{Q}{P}=\sqrt{\frac{A(T/2)}{T/2}}\ \mathrm{Rot}_{\beta(x,p)}\binom{x}{p}.       \tag{8}
$$

The quotient at zero has value $1$. On the real punctured plane $(Q^2+P^2)/2=A(T/2)$ and the geometric output angle is $\phi+\beta$. Hence

$$
 dQ\wedge dP=dA\wedge d(\phi+\beta)
   =\tfrac12 D(T)(1+L\beta)\,dT\wedge d\phi
   =g(X)\,dx\wedge dp=dq\wedge dp.
$$

In particular $\dot\phi=-1/g(X)$ for the original energy $T/2$, so the output angle has velocity $-1/D(T)$ as required. The next paragraph proves analyticity at zero independently of polar coordinates. The map is tangent to the identity, since $\beta=O(xp)$, and is a local real analytic symplectic diffeomorphism. The defining action identity gives the claimed normalization. Taking the product of (8) preserves the symplectic form, and the factor $\sqrt2$ just rescales the second energy. Nonresonance identifies the resulting action series as the Birkhoff normal form.

**Holomorphy throughout $\mathcal D_\varepsilon$.** The branch defining $x$ is regular there. Crucially,

$$
 1+2\varepsilon X=(1+\varepsilon q^2)^2,\qquad
 1+2\varepsilon T=(1+\varepsilon q^2+i\sqrt{2\varepsilon}\,p)
                   (1+\varepsilon q^2-i\sqrt{2\varepsilon}\,p).    \tag{9}
$$

Each factor on the right of either identity has positive real part since $1-\varepsilon|q|^2-\sqrt{2\varepsilon}|p|>0$. A product of two such factors avoids the nonpositive real axis. The segments from $1$ to either product also avoid that axis. Therefore $1+sX$ and $1+sT$ stay off the cut for $0\le s\le2\varepsilon$. On each compact subset the avoidance is uniform in $s,\alpha$. This proves holomorphy of the integrals in (6), with $D(T)$ nonvanishing by (3). The remaining square root in (8) is holomorphic by the positive real part of the quotient in (3), including on $T=0$. This proves the full lower bound in (1). The symplectic identity also extends holomorphically. No assertion about joint convergence is inferred from the mere regularity of an angle on a punctured real oval.

## 5. Why even another normalizer cannot enlarge the polydiscs

First the actions of **any** such normalizer agree as germs with $A_{\varepsilon_j}(h_{\varepsilon_j})$. To see this, conjugate by the explicit product map $\Phi_0$ of Section 4. If $\Phi$ is another normalizer, $\Psi=\Phi\circ\Phi_0^{-1}$ preserves $B(I)$. Each $G_j=I_j\circ\Psi$ is an analytic first integral of $B$.

In complex oscillator variables $z_\ell=(Q_\ell+iP_\ell)/\sqrt2$ and $w_\ell=(Q_\ell-iP_\ell)/\sqrt2$, group the convergent Taylor series by the weights $k=\mu-\nu$ of $z^\mu w^\nu$. The bracket with $B$ multiplies each weight by $\pm i\,k\cdot\nabla B(I)$. For $k\ne0$ the constant term is nonzero, so this factor is a unit in formal series. Only weight zero survives. Consequently $G_j=f_j(I)$, with $f_j$ analytic by absolute convergence of the diagonal subseries.

The flow of $G_j$ has time-$2\pi$ map equal to the identity near zero, by conjugacy to a coordinate rotation. Shrink the neighborhood so the original coordinate circles remain in the conjugacy chart for that time. On every sufficiently small torus with both actions positive, this requires $\nabla f_j(I)\in\mathbb Z^2$. Continuity on the connected positive action box makes the gradient constant. At zero the quadratic part is precisely $I_j$: the linear symplectic map $d\Psi(0)$ preserves the quadratic Hamiltonian, hence commutes with its linear flow. The two different rotation frequencies force it to preserve the two coordinate planes (use the square of the linear generator), and it preserves the quadratic norm on each. Since $f_j(0)=0$, we get $G_j=I_j$. This also proves the corresponding single-factor assertion by the same periodicity argument.

Now suppose a polydisc violates (1) for one factor, with radii $a,b$. We can choose $0<u<a$, $0<v<b$ with $\varepsilon u^2+\sqrt{2\varepsilon}v=1$ by scaling both radii by the same factor in $(0,1)$. Set the other oscillator to zero and take $(q,p)=(itu,itv)$, $0\le t\le1$. Along this line

$$
 h_\varepsilon(t)=-\tfrac12t^2(u^2+v^2)+\tfrac{\varepsilon}{4}t^4u^4,
 \qquad h_\varepsilon(1)=E_*,\qquad
 h_\varepsilon'(1)=-u^2(1-\varepsilon u^2)-v^2<0.
$$

The energy decreases strictly for $0<t\le1$. If both normalized coordinates of this oscillator were holomorphic on the polydisc, half the sum of their **squares** would be analytic through $t=1$. On $0\le t<1$ it must equal $A_\varepsilon(h_\varepsilon(t))$ by the germ identity and analytic continuation along the line. Its derivative diverges as $t\uparrow1$ by Section 2. This contradiction proves necessity.

Every point in $\mathcal D_\varepsilon$ lies inside a slightly larger centered bidisc whose closure is still in $\mathcal D_\varepsilon$. Cauchy's formula therefore gives absolute Taylor convergence throughout the stated product. Conversely an interior point of common absolute convergence gives a slightly larger vector of coordinate moduli with absolute convergence, hence holomorphic sums throughout the corresponding open polydisc. Necessity excludes every such point outside the product, including its boundary. Solving (1) for equal radii gives the value in Section 1.

## 6. The two convergence tests are different

For a single real factor take $p=0$ and $\varepsilon q^2=3/4$. The map series converges by (1), yet the oval contains the disk of radius $|q|$ since the potential is largest on the $q$-axis at fixed polar radius. Thus $A(h)\ge3/(8\varepsilon)>R_\varepsilon$. The scalar Taylor series at that action diverges. Conversely at $q=0,\ \varepsilon p^2=9/16$, $0<A(h)\le h=9/(32\varepsilon)<R_\varepsilon$ by (3), but the point lies outside the map's open Taylor domain. The comparisons follow, for example, from $3<\pi<22/7$.

These examples distinguish the germ identity from evaluation by two successive Taylor sums far from zero. The sharp obstruction in (1) is a statement about complex Cartesian convergence. It does not imply real nonintegrability, divergence of the scalar normal form at zero, or failure of local analytic conjugacy.
