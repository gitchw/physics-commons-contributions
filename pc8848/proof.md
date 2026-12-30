# Asymmetric convex billiards determined by unmarked lengths

## 1. Results

Use the convention of [Physics Commons PC-8848](https://openrsi.foundation/openrsi-physics/commons/p/PC-008848/). Write $P$ for perimeter, $\Lambda$ for the **set** of periodic lengths with all positive integer multiples of those lengths and of $P$, and $M_q$ for the largest perimeter of a once-around inscribed $q$-gon. In particular $M_2$ is twice the diameter. Tables below are bounded, planar, convex, with positive curvature. A $C^r$ boundary has a regular $C^r$ parametrization. Congruence allows reflection. Asymmetric means trivial Euclidean symmetry group.

**Theorem A.** For every $k\ge3$, in every $C^4$ neighborhood of the unit disk there is a continuous family indexed by a closed $k$-dimensional box of pairwise noncongruent asymmetric tables $D$, all of perimeter $2\pi$. Their boundaries are $C^{4,1}$ and piecewise real analytic. For each such $D$ there are $k$ reflected lengths $\ell_i(D)$, all below $2\pi$, with the following property. For **any** $C^3$ table $B$, let $\mathcal Q$ be a set of integers $q\ge2$ containing infinitely many pairs $q,q+d$ for some fixed positive integer $d$. Then the two tests

$$
 \operatorname{dist}(M_q(B),\Lambda(D))=o(q^{-4})
 \quad(q\to\infty,\ q\in\mathcal Q),
 \qquad
 \ell_i(D)\in\Lambda(B)\quad(1\le i\le k)
 \tag{1}
$$

imply congruence. Every set of positive upper density meets the pair condition. In the absence of a recurring fixed difference the consecutive gaps tend to infinity, forcing density zero. Even a union of isolated consecutive pairs with zero density works. In particular equality of the unmarked sets suffices, with $\mathcal Q$ all integers from 2 on. No bound on derivatives, symmetry, Fourier cutoff or proximity is imposed on $B$.

**Theorem B.** Each of the examples in A admits the following extension. Use its signed polygon functional $J$ from (10). For any nonnegative summable sequence $(b_q)_{q\ge2}$ of sufficiently small sum, the minimizer near the example, up to isometry, of

$$
 J(u)+\sum_{q\ge2} b_q M_q(u)
 \tag{2}
$$

at perimeter $2\pi$ is well defined, asymmetric, $C^{4,1}$ and deformationally rigid. Every continuous path of $C^3$ tables in the $C^3$ topology through this minimizer with fixed $\Lambda$ consists of congruent tables. The minimizer depends continuously on the sequence. Every nonzero such sequence supported sufficiently far out changes the congruence class from the unpenalized one. This includes sequences of infinite support. We do not assert injectivity in arbitrary sequences or pairwise uniqueness for this extension.

Both statements allow all the other tables of a deformation to lie outside the construction. The starting shapes are special. This does not settle rigidity at arbitrary initial tables or give asymmetric $C^\infty$ examples.

Here is the argument. A ratio of the first two curvature integrals in the grazing expansion controls three support-function derivatives. At a $C^3$ comparison boundary we only need a one-sided estimate on that energy. We couple the energy to two upper and one lower critical length at three different bounce counts. The signs and parities exclude simultaneous pairwise alignment while leaving a unique optimum modulo rotations and reflection. Additional periods give extra parameters. The last step in A identifies what an unmarked comparison can see. In B, continuity on a path replaces part of that identification.

## 2. Curvature energy and an averaged mesh

Use outward normal angle $\theta$, support $h$, radius $\rho=h+h''>0$ and $ds=\rho\,d\theta$. A $C^3$ boundary gives $\rho\in C^1$ and $h\in C^3$ by inversion of normal angle. Conversely one recovers the curve as $hN+h'T$, with $N=(\cos\theta,\sin\theta)$, $T=N'$ and derivative $\rho T$. In arclength its tangent is $T$, so $\rho\in C^{2,1}$ gives a $C^{4,1}$ boundary. Set

$$
 dx=\rho^{1/3}d\theta,\qquad L=\int dx,\qquad
 v=\frac{d\theta}{dx}=\rho^{-1/3},\qquad y=\rho^{-1/6},
$$
$$
 A=\int_0^L \left(v^2+8(v_x/v)^2\right)dx
   =\int_0^{2\pi}(y^2+32 y_\theta^2)\,d\theta .
 \tag{3}
$$

In particular dilation by $s$ multiplies $P,L,A$ by $s,s^{1/3},s^{-1/3}$ respectively. These are normalizations of classical grazing invariants. We derive the particular estimates needed here.

For $C^3$ tables,

$$
 M_q=P-\frac{L^3}{24q^2}+o(q^{-3}),\qquad
 \liminf_{q\to\infty} q^4\left(M_q-P+\frac{L^3}{24q^2}\right)
 \ \ge\ \frac{L^4 A}{1920}.
 \tag{4}
$$

For $C^4$ the second expression converges to the right hand side. More generally, for a $C^4$ table the maximum total chord sum with fixed $p$ forward turns in $n$ links, allowing increments between zero and one perimeter, is

$$
 pP-\frac{p^3L^3}{24 n^2}
       +\frac{p^5 L^4 A}{1920 n^4}+o_p(n^{-4}).
 \tag{5}
$$

No coprimality is required.

To prove these facts, use an interval in $x$ of length $a$ centered at $x$. Write $V=v^{-2}$, the speed, $\phi(t)=\theta(x+t)-\theta(x)$, and integrate in $t$ from $-a/2$ to $a/2$. Its arc-minus-chord deficit is

$$
 D=\int V(x+t)(1-\cos\phi(t))\,dt
        -\frac{(\int V(x+t)\sin\phi(t)\,dt)^2}{2aV(x)}
        +o(a^5).
$$

Indeed the tangent component is $aV(x)+o(a)$ and the normal component up to sign is $-a^3v_x/(8v^2)+o(a^3)$, by expanding through $t^2$. All small-step errors are uniform on this fixed boundary. Odd terms cancel in the first integral to give $D=a^3/24+o(a^4)$.

For the next coefficient average the starting phase. In the quadratic term of $1-\cos\phi$, change variable to $z=x+t$ and use $W_t(z)=\int_0^1v(z-st)\,ds$. Then

$$
 \int_0^L (W_t/v)^2 dz
   = L+\frac7{12}t^2\int_0^L(v_x/v)^2 dx+o(t^2).
$$

In fact $(W_t-v)/t\to-v_x/2$ uniformly. For the linear part use

$$
 \int \frac{v(z-d)-v(z)}{v(z)}dz
   =-\int_0^d\int \frac{v_x(z)}{v(z+r)}dz\,dr
   =\frac{d^2}{2}\int(v_x/v)^2dx+o(d^2)
$$

by periodicity and a first derivative only. Averaging $d=st$ gives $1/3$ after doubling, and the square contributes $1/4$. Since $\int t^4dt=a^5/80$, the integrated quadratic, quartic and normal corrections at order $a^5$ are respectively $7\int(v_x/v)^2$, $-\int v^2$, and $-15\int(v_x/v)^2$, in units of $1/1920$. Thus

$$
 \int_0^L D(x,a)dx=La^3/24-a^5 A/1920+o(a^5).
 \tag{6}
$$

The best polygon has deficit no larger than the mean over translates of the equal mesh, proving the inequality in (4). This averaging avoids any assumption about a fifth-order pointwise expansion at $C^3$.

For clarity, in an optimal partition of $pL$ let $a_j$ be the steps and $m=pL/n$. The equal trial forces maximal step $H=o(1)$ by strict arc excess at every nonzero step, and $\sum a_j^3=O(n^{-2})$. The identity

$$
 \sum a_j^3-nm^3=\sum(a_j-m)^2(a_j+2m)
$$

and the uniform $o(a^4)$ error bound the right side by $o(H n^{-2})$. If $H\ge 2m$ the largest-step contribution on the right is at least $H^3/4$, impossible for large $n$. Thus $H=O(n^{-1})$, proving the first estimate of (4). For $C^4$, Taylor expansion with $v\in C^2$ gives $D=a^3/24+f(x)a^5+o(a^5)$ with $f$ continuous and $\int f=-A/1920$ by (6). The same cubic excess is now $O(n^{-4})$, giving $\max_j|a_j-m|=O(n^{-3/2})$. Hence $\sum f(x_j)a_j^5=m^4(p\int f+o(1))$ at the midpoints, just as on the equal mesh. Nonnegativity of the excess and the equal trial squeeze the optimum to (5). For the unit disk the expansion agrees with $2n\sin(\pi p/n)$. As a check on signs, direct multiplication of the midpoint expansions at $C^4$ gives $f=-v_{xx}/(240v)-v^2/1920$. Its integral agrees with (6) by integration by parts.

## 3. A signed selection of polygon lengths

At $P=2\pi$ center by eliminating the first harmonic. Write $h=1+u$, with $u$ in the real Hilbert space $X=H^3(\mathbb R/2\pi\mathbb Z)$ restricted to modes $|n|\ge2$. Denote angular mean by brackets. On a small ball of $X$, $\rho=1+u+u''$ is positive and

$$
 U=A/(2\pi)=\langle y^2+32 y_\theta^2\rangle,\qquad
 W=L/(2\pi)=\langle\rho^{1/3}\rangle,\qquad
 E(u)=U/W^2-1=2\pi A/L^2-1
$$

are smooth, since $H^1$ on a circle is an algebra embedded in continuous functions. Dividing by $W^2$ will cancel a rational rescaling of the reflection count in Section 7. With Fourier coefficients defined using the mean and $e^{in\theta}$,

$$
 E(0)=DE(0)=0,\qquad
 D^2 E(0)[z,z]=\sum_{|n|\ge2} d_n |z_n|^2,\qquad
 d_n=\frac49(n^2-1)^2(2+4n^2).
 \tag{7}
$$

Indeed for $r=u+u''$ the linear means vanish. The quadratic terms of $U$ and $W$ are $\langle 2r^2/9+8r_\theta^2/9\rangle$ and $-\langle r^2\rangle/9$, giving $\langle 4r^2/9+8r_\theta^2/9\rangle$ for $E$. In particular the Hessian is uniformly coercive on a small ball. Conversely $E\ge U-1\ge 32\langle y_\theta^2\rangle$ at this perimeter by Jensen applied to $\rho^{1/3}$ and $\rho^{-1/3}$. If $E=o(1)$ then $\|u\|_{H^3}=O(\sqrt E)$, even without prior closeness. In fact $y$ takes value 1 somewhere and $\|y_\theta\|_2=O(\sqrt E)$, giving the assertion by $\rho=y^{-6}$ and inversion of $1+\partial_\theta^2$ off the translation modes.

For $q\ge 2$, put $c_q=2q\sin(\pi/q)$. Use ordered lifts of the right normals to oriented edges, $x_{j+q}=x_j+2\pi$, $x_{j+1}\ge x_j$. Write

$$
 S_q(u,x)=\frac2{c_q}\sum_{j=0}^{q-1}
   h((x_j+x_{j+1})/2)\sin((x_{j+1}-x_j)/2).
 \tag{8}
$$

This is the positive-length convention for the support generating function in [Baranzini, Bialy and Sorrentino, §3.1.1](https://arxiv.org/pdf/2509.06915). Here $x_j$ are angles, independent of the coordinate in Section 2.

We have $c_q\max_x S_q=M_q$. Indeed the summand times $c_q$ is the support value in direction $T(x_j)-T(x_{j+1})$, including the magnitude. Using the support vertices $Z_j$ at the midangles, the sum is $\sum_j (Z_j-Z_{j-1})\cdot T(x_j)$, bounded by the ordered perimeter. Conversely take a longest ordered inscribed polygon, which exists by compactness and has distinct vertices by strict gain on splitting a chord. Its oriented edges turn once and replacing vertices in their projected sum by the respective support points cannot lower the sum. This includes the degenerate two-edge convention. Tangential stationarity gives specular reflection. Thus $M_q$ belongs to the unmarked set and is convex in $u$, with Lipschitz bound $2\pi\|\Delta u\|_\infty$ since $2\sum_j\sin((x_{j+1}-x_j)/2)\le c_q\le2\pi$ by concavity.

Near the regular polygon write
$x_j=\alpha+(2j-1)\pi/q+w_j$, $\sum w_j=0$.
At $u=0$ strict concavity in the gaps gives negative definite transverse Hessian in $w$. For each fixed $q$ eliminate $w$ by transverse stationarity for small $u$, uniformly in phase. Write $g_q(u,\alpha)$ for the resulting normalized value, of phase period $2\pi/q$ by relabeling. It is $C^2$ jointly. Indeed (8) is $C^2$ by $H^3\subset C^{2,1/2}$, the transverse solution is $C^1$, and the first derivatives of the value ignore derivatives of that solution. Define

$$
 F_{q,\sigma}(u)=\max_{\alpha}\sigma(g_q(u,\alpha)-1),
 \quad
 D_u g_q(0,\alpha)z=l_{q,\alpha}(z)
    =\frac1q\sum_{j=0}^{q-1} z(\alpha+2\pi j/q).
 \tag{9}
$$

Here $\sigma=+1$ selects a maximum and $\sigma=-1$ selects a minimum **after** transverse maximization. For each fixed $q$, all global maximizers of (8) are near the regular polygons for sufficiently small $u$, by compactness and strict concavity of the sine sum at the disk. Thus the upper selection has length $M_q$. In both cases the chosen value of $c_q g_q$ is a reflected length. At full stationarity the derivative in $x_j$ of the projected sum is $(Z_j-Z_{j-1})\cdot T'(x_j)$ since the supporting vertices already maximize their terms. Hence the oriented edge is parallel to $T(x_j)$ with the correct sign by proximity. The difference of the incident and outgoing unit velocities is a positive multiple of the normal, giving reflection. Conversely any once-around orbit close to regular has these midangle normals by reflection, hence is among the stationary configurations by transverse uniqueness. Rotation translates phases and reflection reverses them.

We shall minimize, in a small fixed $X$ ball, the following function for small $\epsilon>0$, with fixed positive $a_i$ and distinct integers $q_i$,

$$
 J(u)=E(u)-\epsilon\sum_{i=1}^k a_i F_{q_i,\sigma_i}(u).
 \tag{10}
$$

Equivalently minimize jointly in $u$ and the phases by replacing each $F$ by $\sigma_i(g_{q_i}-1)$. In particular each phase at a joint minimum selects the indicated extreme. We use $\sigma_1=\sigma_2=+1$, $\sigma_3=-1$, and positive signs thereafter.

## 4. Choosing the phases at leading order

Put $u=\epsilon z$ and divide the joint objective by $\epsilon^2$. The limit is

$$
 \tfrac12 D^2 E(0)[z,z]-\sum_i \sigma_i a_i l_{q_i,\alpha_i}(z).
 \tag{11}
$$

Completing the square gives the unique minimizing vector

$$
 z_n=\frac1{d_n}\sum_{i:q_i\mid n}\sigma_i a_i e^{-in\alpha_i}
 \quad(|n|\ge2).
 \tag{12}
$$

After eliminating it, minimization over phases is equivalent to maximizing

$$
 \sum_{i<j} \sigma_i\sigma_j a_i a_j K_{m_{ij}}(t_{ij}),
 \quad
 m_{ij}=\operatorname{lcm}(q_i,q_j),\quad
 t_{ij}=m_{ij}(\alpha_i-\alpha_j),\quad
 K_m(t)=\sum_{h\ge1}\frac{\cos(ht)}{d_{hm}}.
 \tag{13}
$$

We omitted a common factor and phase-independent terms. The following facts will be useful. For $m\ge2$,

$$
 \frac{d_m}{d_{hm}}\le h^{-6},\qquad
 \sum_{h\ge2} h^2\frac{d_m}{d_{hm}}\le\frac1{16}+\frac1{24}<\frac18 .
$$

The first follows since $d_n/n^6$ increases. Up to a positive factor it equals $4-6t+2t^3$ at $t=1/n^2\le1/4$, decreasing in $t$. The second uses integral comparison. Hence $K_m$ decreases strictly on $(0,\pi)$ by $|\sin(ht)|\le h\sin t$. Its maximum is at zero and minimum at $\pi$, both nondegenerate. Measured from the appropriate optimum, each signed loss times $d_m$ is between $(7/8)(1-\cos t)$ and $(9/8)(1-\cos t)$ for displacement $t$, using $1-\cos(ht)\le h^2(1-\cos t)$. Its second derivative is positive for $|t|\le\pi/3$.

### Three periods

Choose $q_1=N$, $q_2=N-1$, $q_3=N+1$, for a sufficiently large even $N$. These are pairwise coprime since the two odd numbers differ by 2. Use, for instance, weights near $(10,1,1)$. The three angles in order $12,13,23$ range over exactly the subtorus

$$
 q_3t_{12}-q_2t_{13}+q_1t_{23}=0\pmod{2\pi},
 \tag{14}
$$

and determine the phases modulo common rotation. Indeed, in coordinates $\beta_i=q_i\alpha_i\bmod 2\pi$ the map is $\beta\mapsto(q_j\beta_i-q_i\beta_j)_{i<j}$. Its kernel consists of common rotations, since integers $b_i$ with $\sum b_iq_i=1$ give $\beta_j=q_j\sum b_i\beta_i$ in the kernel. The image has dimension two and fills (14), which is connected because the relation is primitive (complete its coefficient row to a unimodular matrix by the Euclidean algorithm).

The desired angles $(0,\pi,\pi)$ miss (14) by $\pi$. Write $s$ for displacements from these targets reduced to $[-\pi,\pi]$. Then

$$
 q_3s_{12}-q_2s_{13}+q_1s_{23}\in\pi(2\mathbb Z+1).
$$

One can take $s=(\pi/q_3,0,0)$. All three weights $a_i a_j/d_{m_{ij}}$ are comparable uniformly in $N$, so the loss estimates force every optimum to have $|s|=O(1/N)$. Within this box the loss is strictly convex and even. If the displayed value has magnitude greater than $\pi$, scaling $s$ down to the nearest allowed plane improves it. There is therefore exactly one optimum on each of the two nearest planes, exchanged by reflection, with definite Hessian modulo rotation.

One explicit choice is $(q_1,q_2,q_3)=(24,23,25)$ at $(a_1,a_2,a_3)=(10,1,1)$. Indeed $d_{600}/d_{552}<21/10$ by (7), so the ratio of largest to smallest pair weight is below 21. Comparing with the trial gives $1-\cos s_{ij}\le (9/7)\cdot21\cdot 5/25^2<1/2$ using $\pi^2<10$. This puts every optimum strictly within the convexity box $|s_{ij}|<\pi/3$, also for nearby weights. This explicit choice is for the phases. The amplitude threshold remains qualitative.

The resulting $z$ has no symmetry. At frequencies $q_i$ its coefficients in (12) come only from the respective term. A rotation fixing them is trivial. Reflection around angle $\gamma$ would require $q_i(\alpha_i-\gamma)\in\pi\mathbb Z$ for all three. Then all $t_{ij}$ would be multiples of $\pi$, impossible in this box by (14).

### Extra parameters

For each additional period take a proper multiple of the least common multiple of all preceding periods, for example twice that number. Give it a sufficiently small positive weight, one addition at a time, keeping $a_1>4\sum_{i>1}a_i$. If the new period is $Q$, the extra part of (13) divided by its weight is

$$
 \sum_{i\ {\rm old}}\sigma_i a_i K_Q(Q\alpha_i-t),\qquad t=Q\alpha_{\rm new}.
$$

For any old phases it has a unique nondegenerate maximum. After multiplication by $d_Q$ its first harmonic has amplitude at least $a_1-\sum_{i>1}a_i$. The tail has first and second derivatives bounded by $\sum_i a_i/8$, less than half that amplitude. Around the first harmonic maximum and minimum within $\pi/3$ the second derivative has fixed strict sign, and elsewhere the first derivative cannot vanish. The series for $K_Q$ is $C^4$ by absolute convergence through four derivatives. Eliminate the new phase by the implicit function theorem at its maximum. The old function receives a perturbation tending to zero in $C^2$ with the new weight, so compactness and nondegeneracy preserve exactly the two maximizing rotation classes, exchanged by reflection. Their base angles stay close enough to retain asymmetry, and the three base coefficients still have no new contributions. The full Hessian transverse to rotation is definite by completing the square in the new phase. This proves the assertion for any fixed $k$ and throughout some small open box of weights.

## 5. From the quadratic model to actual shapes

Use a closed small ball in $X$ on which all the transverse eliminations are defined. For fixed phases the joint objective is uniformly strongly convex in $u$ for sufficiently small $\epsilon$ by (7) and boundedness of the second derivatives of the finitely many $g_q$ there. The critical point exists by the implicit function theorem at zero, uniformly by compactness of the phase torus, has norm $O(\epsilon)$ and is the unique minimum on the ball. One can also obtain the bound from the uniform gradient estimate at zero. It remains to minimize the resulting value on the torus.

Here the convergence to (11) is in $C^2$ on bounded $z$ balls, uniformly in the phases. For the possibly delicate phase derivatives, write (8) with $u=\epsilon z$ as $S_0(w)+\epsilon S_1(z,\alpha,w)$, with $S_0$ independent of phase and $S_1$ linear in $z$. The eliminated $w$ and its first derivatives in $(z,\alpha)$ are $O(\epsilon)$ by the invertible transverse Hessian. The value at $w=0$ gives the limit after subtracting 1 and dividing by $\epsilon$, since $S_0(w)-1=O(\epsilon^2)$. The first derivatives of the scaled optimized value are the partial derivatives of $S_1$ at the eliminated $w$. Differentiating once more gives the second partials there plus terms $O(\epsilon)$. The second partials converge uniformly to those at zero by the uniform Hölder control of $z''$. For $E$ the claim follows directly from (7) and continuity of the Hessian. Thus the minimizing $z$ for fixed phases converges uniformly to (12) by coercivity, and the reduced Hessian converges by the Schur complement formula (differentiate the stationarity equation and substitute).

On the quotient by common rotations the minima are therefore exactly two, exchanged by reflection, for small $\epsilon$. Indeed there is a compact positive gap outside small neighborhoods of the two limit minima and strict convexity in local coordinates inside them. One can fix $\alpha_1$ locally, retaining the finitely many equivalent representatives from the period of that phase. The joint second variation in $(u,\alpha_2,\ldots,\alpha_k)$ on this slice is coercive at each minimum by the positive $u$ block and the positive reduced Hessian, for each fixed $\epsilon>0$. We make no lower-bound claim uniform as $\epsilon\to0$.

The minimizing support remains asymmetric. Its coefficients in the three base modes, divided by $\epsilon$, converge to the nonzero coefficients of (12), so no nonidentity rotation fixes it. A sequence of reflections fixing such shapes as $\epsilon\to0$ would have a subsequence converging to a reflection fixing (12). The centering excludes displaced axes or centers, since the first harmonic transforms by the orthogonal map and the translation. These arguments are uniform on a smaller compact weight box. For a fixed minimizing shape, each optimizing phase in (9) is unique modulo its period. Otherwise changing just that phase gives another joint minimizer, but all joint minimizers are related by isometries and this shape has trivial stabilizer.

The weights genuinely vary the shape. The $k$ functionals $l_{q_i,\alpha_i}$ are independent on $X$ for every phase choice. Test a real linear combination on the complexified modes $q_i$ in increasing order. Only the diagonal and earlier periods contribute and the diagonal has modulus one. Compactness preserves independence for $D_u g_{q_i}$ at sufficiently small $u$. If two shapes were congruent, align them. Their signed extreme phases must agree because these depend only on the shape. Subtracting the two $u$-stationarity equations now gives equality of all weights for fixed $\epsilon$. Local continuous representatives follow from the implicit function theorem on the slice. Shrink to a closed box with interior so one representative works throughout.

### Boundary regularity

The $u$ derivative of each $g_q$ at its chosen phase is integration against a finite atomic measure, by (8) and transverse stationarity. More generally suppose $DE$ on $X$ equals integration against a finite signed measure $\mu$. The equation in distributions, with constant factors absorbed into $\mu$, is

$$
 (1+\partial_\theta^2) Z=\tilde\mu+f_0,\qquad
 Z=y^7(y-32y_{\theta\theta})+2(U/W)y^4,
 \tag{15}
$$

where $\tilde\mu$ is a nonzero constant multiple of $\mu$ and $f_0$ has only modes $0,\pm1$. Indeed $\delta y=-y^7(1+\partial_\theta^2)\delta u/6$ and $\delta W=\langle y^4(1+\partial_\theta^2)\delta u\rangle/3$. Thus $\delta E=-\langle Z(1+\partial_\theta^2)\delta u\rangle/(3W^2)$ and the restriction to $X$ leaves just the stated low modes undetermined. The product with the $H^{-1}$ distribution uses the $H^1$ algebra. When $\|u\|_{H^3}$ and the measure norm are $O(\epsilon)$, $Z-3=O(\epsilon)$ in $H^{-1}$ and $f_0-3=O(\epsilon)$ in every fixed smooth norm, by testing the low modes.

Inverting on $|n|\ge2$ gives a continuous $Z$ by absolute convergence, with the low coefficients already controlled. Then $Z''$ is a finite measure, so $Z$ is Lipschitz (its derivative has bounded variation). In the small case $\|Z-3\|_{C^{0,1}}=O(\epsilon)$. The equation $32y''=y+2(U/W)y^{-3}-Zy^{-7}$ gives $y\in C^{2,1}$ by first obtaining continuous second derivative and then Lipschitz control. Thus $u\in C^{4,1}$, with norm $O(\epsilon)$ in the small case. For the finite construction, $\|\mu\|=O(\epsilon)$ and on the complement of finitely many atoms the ODEs for $Z,y,h$ are analytic. Each piece extends analytically past each endpoint separately by the analytic ODE initial value theorem, using the one-sided initial data there and $y>0$. In particular the representatives above vary continuously in $C^4$ by the uniform $C^{4,1}$ bound, compactness and their $H^3$ continuity. The forcing has a nonzero atom since the functionals are independent. The jump of $Z'$ rules out $C^5$ support, so these examples do not have finite Fourier support.

## 6. Bounded lengths and growing periods

We give the compactness details because (1) supplies no labels. Use total bounce count, including repeats. Suppose a sequence of closed rays has bounded lengths, on a fixed $C^3$ table or on tables with $\rho\to1$ in $H^1$. The radii are bounded above and below, have a common modulus of continuity and bounded total variation. If a shortest angular step tends to zero, then after reversal if needed all steps go forward by small angles, with maximum tending to zero and all steps comparable. The total turn is $2\pi p$ with positive bounded integer $p$, and the length is $pP+o(1)$ with the corresponding table's perimeter.

Here are details. Give each chord the shorter normal-angle arc of size $d\le\pi$. Projection on the midpoint tangent shows that length is at least $2\min\rho\sin(d/2)$, so $\sum d$ is bounded. For a short forward step the chord direction differs from the midpoint tangent by at most $C d\,\operatorname{osc}_{\rm arc}\rho$. To see this, subtract the midpoint radius in the component integrating $\rho\sin t$ about the midpoint and use the lower bound on the tangent projection. Thus the two acute grazing angles at the ends are $d/2+O(d\,\operatorname{osc}_{\rm arc}\rho)$ and their logarithms differ by at most $C\operatorname{Var}_{\rm arc}\rho$. The same holds in reverse. An outgoing ray sufficiently close to forward tangency has to take a short forward step. Indeed a step of size bounded away from zero stays uniformly off tangency, by the inward normal projection at the initial point, at least $\min\rho(1-\cos d)$, and a short backward step points the wrong way.

Fix a small step threshold for these estimates. On any run of short forward steps the accumulated variation is bounded by a constant times the variation on the circle, since the sum of their angular sizes is bounded. Reflection transfers the grazing angle exactly. Starting at the shortest step, oriented forward, the logarithmic bound therefore keeps the angles within a bounded factor of the initial one until the end of the run, precluding a first exit for sufficiently small initial step. This proves the assertion, with the length estimate following from uniform arc-to-chord convergence. In particular unbounded counts at bounded length force this behavior, and for fixed counts no step can collapse.

Two consequences will be used.

1. For the piecewise analytic reference of Section 5 there are finitely many lengths at each bounded count. Otherwise take distinct critical values of the polygon perimeter, pass to a fixed count and a limiting configuration, and choose a fixed analytic piece at each vertex along a subsequence. Consecutive vertices stay distinct by the preceding argument. The separate analytic extensions give an analytic function near that configuration. The actual tangential derivatives agree there at the joins to first order. Critical points approaching a critical point have its value locally by the finite dimensional analytic gradient inequality (see [Colding and Minicozzi, (0.2)](https://arxiv.org/pdf/1402.5087v3)). This is a contradiction. Consequently the only positive accumulation points of its unmarked set are $mP$, $m$ a positive integer. Each occurs by the increasing one-turn maxima and repeats.
2. As $\rho\to1$ in $H^1$, lengths strictly separated below $2\pi$ have bounded counts. After passing to limits at fixed count they are circle lengths $2n\sin(\pi p/n)$, $1\le p\le n/2$ after reversal, since the reflection equations converge and the circle has constant angular step. They are at least $4p$, and $c_n$ increases strictly to $2\pi$. In particular there is eventually no length at most $\pi$, and a length tending to a fixed $c_q<2\pi$ must eventually come from a near-regular one-turn $q$-gon up to reversal. Perimeter multiples give no exception.

For a fixed $C^4$ table we need also the following estimate for **every** bounded-length orbit of growing count $n$ after fixing $p$ as above,

$$
 \operatorname{length}=pP-\frac{p^3 L^3}{24 n^2}+O_p(n^{-4}).
 \tag{16}
$$

In the $x$ coordinate of Section 2 all steps $a_j$ are comparable to $1/n$. The two endpoint derivatives of a short-interval deficit are $-a^2/8+O(a^4)$ and $a^2/8+O(a^4)$. To verify the cancellation, in the midpoint frame the chord direction has signed offset $-a^2v_x/8+O(a^3)$ from the middle tangent by the sine integral in Section 2. The positive terminal and initial angular differences from the chord are respectively $av/2+a^2v_x/4+O(a^3)$ and $av/2-a^2v_x/4+O(a^3)$. Multiplying one minus the cosine by the endpoint speed $v^{-2}(1\mp av_x/v+O(a^2))$ cancels each cubic term. Stationarity of the total deficit yields $|a_{j+1}-a_j|=O(n^{-3})$, so $a_j=pL/n+O(n^{-2})$. The cubic excess identity and $D=a^3/24+O(a^5)$ now give (16).

## 7. Proof of Theorem A from unmarked data

Let $D$ be a minimizing table from Section 5 and take $\ell_i$ to be its selected $c_{q_i}g_{q_i}$ at the optimizing phase. They tend to distinct $c_{q_i}<2\pi$ as $\epsilon\to0$ for the fixed list, so are below $2\pi$ for small enough $\epsilon$.

Choose $s_q\in\Lambda(D)$ with $s_q=M_q(B)+o(q^{-4})$ along $\mathcal Q$ (take an extra $q^{-5}$ in the distance infimum). By (4) these approach $P_B$ strictly from below, making it an accumulation point. Section 6 gives $P_B=mP_D$ for some integer $m\ge1$. For every large $q$ in $\mathcal Q$, represent $s_q$ by a ray on $D$ with total count $n_q$. The adjoined perimeter multiples form a discrete progression and cannot account for lengths strictly below and tending to the limit. The counts must tend to infinity, and the number of turns after orientation is eventually $m$. Applying (4) and (16) first gives $n_q\asymp q$, then

$$
 n_q=\lambda q+o(1),\qquad
 \lambda=(mL_D/L_B)^{3/2}.
$$

Indeed the ratio $n_q/q$ differs from $\lambda$ by $o(1/q)$ after multiplying the deficit comparison by $q^2$. Along the repeated pairs, $n_{q+d}-n_q\to\lambda d$, so $\lambda d$ is integral. Since $n_q-\lambda q$ now lies in the discrete group $d^{-1}\mathbb Z$, it vanishes eventually throughout $\mathcal Q$. We need only rationality, with no denominator bound in the construction. The fixed-difference argument already appears in [Chen, #11186, Section 4](https://github.com/bochencs/pc8850-dirichlet-spectrum-ellipse-recognition-arbitrary-eccentricity/blob/6b268d18932e4f9ce8eca49f1e0634b44873fdd6/modules/ELLIPSES-8850.md), and the consecutive-label case in [Chen, #11207, Section 4](https://github.com/bochencs/pc10300-unmarked-length-spectrum-ellipse-determination/blob/265a62313edd0801969c8b278b55733c0d7e4786/modules/ELLIPSES-10300.md). Here different lengths at the same labels are allowed.

The representative on $D$ is bounded above by the $m$-turn maximum at $\lambda q$. By (4) on $B$ and (5) on $D$, after canceling the common first two terms and multiplying by $q^4$ along $\mathcal Q$, the matching error disappears and

$$
 L_B^4 A_B\le m^5\lambda^{-4} L_D^4 A_D,\qquad
 A_B\le m\lambda^{-4/3}A_D .
 \tag{17}
$$

Set $C=B/m$, of perimeter $2\pi$. Since $L_C=m^{-1/3}L_B$ and $A_C=m^{1/3}A_B$,

$$
 L_C=(m/\lambda)^{2/3}L_D,\qquad
 A_C\le (m/\lambda)^{4/3}A_D,\qquad
 \frac{A_C}{L_C^2}\le\frac{A_D}{L_D^2}.
 \tag{18}
$$

Thus $0\le E(u_C)\le E(u_D)=O(\epsilon^2)$ by (7). So $C$ is $O(\epsilon)$ close to the unit disk in centered $H^3$ support by Section 3, uniformly even in $m$. If $m\ge2$, the second test of (1) would give a length $\ell_1/m<\pi$ on $C$, excluded by Section 6. Thus $m=1$. In particular $E(u_B)\le E(u_D)$, without having to prove $\lambda=1$ in advance.

Finally, each $\ell_i$ on $B$ must come from a near-regular one-turn $q_i$-gon by Section 6. The smallness assertions here are uniform for fixed periods and a compact weight box, as a contrary sequence with $\epsilon\to0$ would contradict the circle limit. It follows directly from (9), for **either sign**, that

$$
 F_{q_i,\sigma_i}(u_B)\ge
 \sigma_i(\ell_i/c_{q_i}-1)=F_{q_i,\sigma_i}(u_D).
$$

We only used membership of the value, without assuming a matching maximum or minimum. Therefore $J(u_B)\le J(u_D)$. The shape of $B$ is already inside the ball of minimization by (18). Uniqueness there up to isometry proves A. Every use of (4)–(5) or (16) at a possibly large $m$ was for a fixed comparison pair, before (18) removed the dependence on $m$.

## 8. The path result with additional penalties

Fix a seed from A, its weights and a sufficiently small fixed $\epsilon$. Put $R_b(u)=\sum b_qM_q(u)$. This converges uniformly on the ball, is convex, invariant under rotations and reflection, and is Lipschitz in the uniform norm with constant at most $2\pi\sum b_q$ by Section 3.

Consider the joint objective in Section 5 on the slice with $\alpha_1$ fixed near one chosen representative. On a sufficiently small closed ball there in $(u,\alpha_2,\ldots,\alpha_k)$, with local lifts of the phases, its Hessian has a strictly positive uniform lower bound. Adding $R_b$ preserves strong convexity. For small $\|b\|_1$ a unique minimizer exists in the interior. Indeed a minimizing sequence is Cauchy by the strong midpoint inequality, and quadratic growth from the seed for the original objective excludes the boundary. The minimizer varies continuously, even Lipschitz in the product norm on this slice, by adding the two quadratic growth inequalities for different minimizers and using the Lipschitz bound for $R_b-R_{b'}$.

This is also a minimum among nearby shapes for (2), unique there up to isometry. To see this, at the seed the optimizing phases are unique, so every optimizing tuple for a nearby shape lies near that tuple by compactness. Rotate by the small angle fixing its first phase, carrying the tuple and shape into the slice ball. Rotations act continuously on $H^3$. Conversely the slice minimizer approaches the seed, and choosing any better phases for its shape and then rotating into the ball would contradict minimality (use an optimizing tuple). This also gives local joint minimality without fixing a phase, so we may vary $u$ with every phase held fixed. Asymmetry persists by the same three Fourier coefficients and compactness of the possible reflections.

The derivative of the smooth part of the joint objective in $u$ at this minimum is bounded on $X$ by $2\pi\|b\|_1$ times the uniform norm of the variation. This follows from minimality in opposite directions and the Lipschitz estimate. By Hahn–Banach and the representation of continuous linear functionals on continuous functions by measures, this derivative is a signed measure on the circle restricted to $X$. Adding back the finite atomic terms proves (15) for a finite measure, hence the reference $D_b$ is $C^{4,1}$. No differentiability of a maximum with respect to shape is assumed.

For a $C^3$ table the unmarked set has measure zero. We recall the two-variable Sard argument in [Fierobe, Kaloshin and Sorrentino, proof of Theorem 10](https://arxiv.org/pdf/2511.20062v3). Use an initial ordered pair of distinct impacts and iterate reflection to form the $q$ vertices. Locally near any periodic configuration the resulting perimeter including the closing chord is $C^2$ in the two initial arclengths, since all impacts are transverse and the closing chord is nonzero. Its derivative vanishes there by stationarity in all vertices. Sard's theorem in dimension two and a countable cover suffice, also for $q=2$. Countably many counts and multiples preserve nullity. We need only this inclusion of periodic lengths among critical values.

Consequently, along a continuous $C^3$ path with fixed $\Lambda$, perimeter and each $M_q$ are constant, since they are continuous members of that set. Near $D_b$ the selected critical lengths from (9) are continuous as extrema of continuous functions over compact circles, even at ties, so these too are constant. The path of centered supports is continuous in $H^3$ by inversion of normal angle and the curvature formula. Equation (4) for any nearby path member compared with (5) for $D_b$ gives equality of $L$ and the inequality $A\le A(D_b)$. Hence (2) cannot increase. Local uniqueness forces congruence. The set of parameters giving a congruent table is open by the same argument at any congruent copy and closed by compactness of the centered orthogonal orbit. This proves rigidity throughout the interval.

Finally $L_D<2\pi$ by strict Jensen for the noncircular seed. By (4), $M_q(D)>M_q(0)$ for all large $q$, where $0$ denotes the unit disk. If $b\ne0$ is supported there, convexity gives $R_b((1-t)u_D)\le R_b(u_D)-t(R_b(u_D)-R_b(0))$ for $0<t<1$. At the fixed optimal phases of the seed the smooth joint part changes only by $O(t^2)$ by stationarity. Thus the unperturbed shape cannot still minimize. In particular along small positive multiples of any such sequence continuity produces uncountably many congruence classes, by applying the $H^3$ distance to the initial compact orthogonal orbit. This finishes B.

## 9. Scope and earlier results

- [De Simoi, Kaloshin and Wei](https://arxiv.org/pdf/1606.00230v3) use the augmented length set and obtain deformational rigidity near a circle with reflection symmetry. [Fierobe, Kaloshin and Sorrentino, journal version](https://link.springer.com/article/10.1007/s00039-026-00760-2) pose Question 2 and prove their Main Theorem near ellipses for dihedrally symmetric families. Their [preprint v3](https://arxiv.org/pdf/2511.20062v3) and journal Theorem 10 differ in wording. The journal gives the implication from isospectral deformation to constant Mather function. Only the forward critical-value argument is used here. In particular no converse from maximal marked lengths to unmarked isospectrality is needed.
- [Kaloshin and Sorrentino, Corollary 14(ii)](https://arxiv.org/pdf/1612.09194) concern deformations starting at ellipses. [Koval, Theorem 3](https://link.springer.com/article/10.1007/s00222-025-01397-y) gives local uniqueness under eccentricity and smoothness conditions. [Fierobe, Theorem 1](https://arxiv.org/pdf/2603.09439) treats two marked measurements within ellipses. [Chen, accepted #11207](https://github.com/OpenRSI-Foundation/physics-commons/issues/11207) addresses global recognition of ellipses. We credit the consecutive-label argument in its [fixed module, Section 4](https://github.com/bochencs/pc10300-unmarked-length-spectrum-ellipse-determination/blob/265a62313edd0801969c8b278b55733c0d7e4786/modules/ELLIPSES-10300.md). Theorem A uses nonelliptic references with possibly split bands. Its one-sided fourth-order comparison needs neither an integrability theorem nor a smoothness bootstrap.
- [Chen, #11186](https://github.com/OpenRSI-Foundation/physics-commons/issues/11186) uses positive upper density, with the ellipse's maxima sought in a smooth comparison spectrum. We use its fixed-difference arithmetic and adapt the short-step control to sequences with only uniform radius bounds, equicontinuity and bounded variation. [#11256](https://github.com/OpenRSI-Foundation/physics-commons/issues/11256) treats convergence of formal Mather series and ellipse recognition. Here the unknown table supplies the maxima. Repeated pairs suffice for rational scaling, the energy ratio in (18) removes that scaling, and the finite reverse memberships identify the asymmetric reference. No convergence of a formal series is assumed.
- The energy method has a classical precedent in [Marvizi and Melrose, §§8–9](https://projecteuclid.org/journals/journal-of-differential-geometry/volume-17/issue-3/Spectral-invariants-of-convex-planar-regions/10.4310/jdg/1214437138.pdf) and their [spectral isolation result](https://pmc.ncbi.nlm.nih.gov/articles/PMC347276/). See also [Sorrentino, Theorem 1](https://arxiv.org/pdf/1309.1008) on formal coefficients and [Vig, Theorem 1.1](https://arxiv.org/pdf/2310.05426) on compactness. We combine the energy with actual signed polygon extrema to force asymmetry, using (4) in place of a full smooth expansion on the unknown table. The additional information matters. [Buhovsky and Kaloshin, Theorem 1](https://arxiv.org/pdf/1801.00952) exhibit noncongruent tables sharing all the asymptotic invariants and some periodic lengths. [Fierobe, Kaloshin and Trujillo, Theorem 3.4 and Corollary 3.5](https://arxiv.org/pdf/2608.15401) address continuation of KAM data and equality of invariants in an analytic setting.
- The earlier [PC-13455 #14361](https://github.com/OpenRSI-Foundation/physics-commons/issues/14361) studies flat points, fixed-winding recovery and determination within repeated curvature profiles ([fixed proof](https://github.com/gitchw/physics-commons-contributions/blob/60b222fc7ac611f52c9aa594d72db8919d327e61/pc13455/proof.md)). Section 6 uses related short-chord and analytic critical-value arguments. Here the initial table is asymmetric and only finitely smooth. The comparison class in A is unrestricted within $C^3$ positive curvature.
- [PC-10299 #14692](https://github.com/OpenRSI-Foundation/physics-commons/issues/14692) uses a variational construction with Dirichlet heat invariants and eigenvalue gaps ([fixed proof](https://github.com/gitchw/physics-commons-contributions/blob/1085bef61ee7073b59787fbb6c01437d72c81bcb/pc10299/proof.md)). The present construction uses periodic lengths and does not infer one spectrum from the other. [PC-10303 #14693](https://github.com/OpenRSI-Foundation/physics-commons/issues/14693) uses the support action and grazing maxima under a common finite Fourier cutoff ([fixed proof](https://github.com/gitchw/physics-commons-contributions/blob/8d7f4751fb9dab7bb87389299364eb74ff720503/pc10303/proof.md)). The new phase selection uses both signs, including a lower critical value. Its references in A have a jump in a derivative, and B allows a summable collection of further convex penalties. Neither result requires paths to remain in a finite-dimensional class.

The ingredients used for the proofs from outside this text are standard analysis results, including the finite-dimensional analytic gradient inequality cited in Section 6. The other comparisons identify precedents and the specific information used. The finite tests in the accompanying script are supplementary.
