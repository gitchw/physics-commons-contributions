# Prescribing a solitary wave as a long-period limit of finite-depth gravity waves

**Correction to [the original proof](https://github.com/gitchw/physics-commons-contributions/blob/9277e463b022ee0104e4c1ce3673cead5e798dab/pc12213/proof.md).** We thank [u9lyfish for the review of #14252](https://github.com/OpenRSI-Foundation/physics-commons/issues/14252#issuecomment-8201815726). The inverse-coordinate correction, two-ended comparison, distinction between centered and translated limits, index argument and bed-current check below incorporate that review. We retain the regular-target theorem. The reviewer's further proposal for singular parameters along a global curve is separate.

## 1. Regular-target theorem

[PC-12213](https://openrsi.foundation/openrsi-physics/commons/p/PC-012213/) concerns two-dimensional incompressible, inviscid, irrotational Euler flow over a flat impermeable bed, with gravity $g>0$, constant atmospheric surface pressure and zero surface tension. Use a right-going solitary wave of speed $c$ in water at rest at infinity, of limiting depth $d>0$. Reflection treats left-going waves.

Fix $0<\beta<1$, $a=gd/c^2\in(0,1)$ and $S=\mathbb R\times(0,1)$. In the dimensionless conformal coordinates of §2 suppose $Y=y+w$, where $w\in C_b^{3,\beta}(\overline S)$ is even in $x$, harmonic, zero at $y=0$, and tends to zero together with its first two derivatives uniformly at both ends. Suppose $Y_y>0$ on the closed strip, $w_x(x,1)<0$ for $x>0$, and

$$
 (1-2aw)\big(Y_y^2+w_x^2\big)=1\quad\text{on }y=1.                    \tag{1}
$$

Assume **regularity at fixed $a$** in the sense that the even decaying linearization $A:\mathcal X_0\to\mathcal Y_0$ in §3 is an isomorphism. In fact we only need its kernel to vanish.

**Theorem.** For every sufficiently large conformal period $T$ there is an even periodic strip solution at the same $a$ with period $T$. On the centered cell it differs from $w$ by $O(e^{-\sigma T})$ in $C^{3,\beta}$ for some $\sigma>0$. After fixing physical mean depth $d$ and zero average horizontal laboratory velocity at the bed, these give classical periodic Euler waves whose least physical wavelengths tend to infinity, whose speeds tend to $c$, and whose crest-centered surface profiles converge uniformly on every fixed horizontal interval to the prescribed solitary profile.

The constants and threshold may depend on the wave. This is a partial answer to [Haziot et al., §5.7(3)](https://arxiv.org/pdf/2109.09208v1#page=40). The role of the fixed parameter and the limitation at singular targets are discussed in §6.

## 2. Physical coordinates and relative potential

Take $Z=X+iY$ holomorphic in the strip, with $X_x=Y_y$, $X_y=-Y_x$ and $X(0,1)=0$. Write $(q,r)=d(X,Y)$ for **dimensional** coordinates in the moving frame. For the solitary wave, $\inf Y_y>0$ by continuity and the limits at infinity. We use the same construction for periodic solutions with this lower bound. At fixed $y$, $x\mapsto X$ increases onto the line. At fixed $X$, the derivative of $Y$ with respect to $y$ is $J/Y_y>0$, where $J=Y_y^2+Y_x^2=|Z'|^2$. Hence the map is globally one-to-one and fills the region between the bed and the surface graph.

Let $x$ now be evaluated at the inverse image of $(q,r)$. The dimensional relative potential and its physical gradient are

$$
 \Phi(q,r)=-cd\,\operatorname{Re} Z^{-1}((q+ir)/d)=-cd\,x,\qquad
 \nabla_{q,r}\Phi=-\frac{c}{J}(Y_y,Y_x).
$$

Indeed the forward Jacobian matrix has rows $d(Y_y,-Y_x)$ and $d(Y_x,Y_y)$, so the first row of the inverse is $(Y_y,Y_x)/(dJ)$. The factor $d$ cancels in the gradient. This velocity is parallel to the image of a horizontal strip line and is both curl-free and divergence-free since $\Phi$ is harmonic. In the periodic case the potential on the covering strip can have a constant increment, while its gradient is periodic.

For pressure above atmospheric divided by density and by $c^2$, put

$$
 P=\tfrac12+a(1-Y)-\frac{1}{2J}.
$$

This gives the steady momentum equations by differentiation of Bernoulli's identity, and $P=0$ at the surface is exactly (1). For the solitary wave the relative velocity tends to $(-c,0)$, giving the required resting far field in the laboratory. This agrees with [Haziot and Wheeler (HW), (2.11)–(2.13)](https://arxiv.org/pdf/2110.04901v1#page=9) at zero vorticity after reversing their positive relative flow for our right-going convention.

## 3. Linear problem and comparison

### Spaces and derivative

Take the even parts of the bounded Hölder spaces

$$
 \mathcal X_b=\{v\in C_b^{3,\beta}(\overline S):v(x,0)=0\},\qquad
 \mathcal Y_b=C_b^{1,\beta}(\overline S)\times C_b^{2,\beta}(\mathbb R).
$$

Here and below parity means reflection in $x=0$ in both domain and data. All functions in these spaces are real-valued. For $\mathcal X_0$ additionally require decay through order two. For $\mathcal Y_0$ require the bulk datum to tend to zero and the top datum to tend to zero through order one. All decay is uniform at both ends. These closed subspaces inherit the bounded norms. For $\mathcal X_T,\mathcal Y_T$ use even $T$-periodic lifts with the bounded norms and no decay condition. Hölder norms can equivalently be taken as suprema of local norms over translates of fixed-width patches, with uniform equivalence constants since distant differences are controlled by suprema.

With zero bed trace built in, define

$$
 F(u,a)=(\Delta u,G(u,a)),\qquad
 G(u,a)=1+u_y-\sqrt{(1-2au)^{-1}-u_x^2}\quad(y=1).
$$

At $w$ the radicand is $Y_y^2$ and $1-2aw=1/J$ on top. Both are bounded away from zero. The positive root makes $G=0$ equivalent to (1) near $w$. Differentiation gives

$$
 Av=(\Delta v,Bv),\qquad Bv=v_y+bv_x-mv,\qquad
 b=\frac{w_x}{Y_y},\qquad m=\frac{a}{(1-2aw)^2Y_y}.
$$

Thus $b$ is odd and $m$ even, with $(b,m)\to(0,a)$. Differentiating the equation in $x$ gives the odd translation mode $w_x$. Its higher regularity follows from the same local oblique estimates applied to the differentiated equation. Restricting to even functions excludes this mode. All top operators below have normal coefficient one. We use the standard local elliptic Schauder estimate, with $Q$ a unit-width strip patch, $Q'$ enlarged by one unit on each side, and $I'$ its top,

$$
 \|v\|_{3,\beta;Q}\le C\big(\|v\|_{0;Q'}+
 \|\Delta v\|_{1,\beta;Q'}+\|Bv\|_{2,\beta;I'}\big).
$$

Here $\|\cdot\|_0$ denotes the sup norm. The Dirichlet and oblique estimates apply on disjoint neighborhoods of the two straight boundaries, with the interior estimate between them. The patch constant depends on $\beta$ and the $C^{2,\beta}$ bounds of the coefficients, uniformly on periodic lifts for $T\ge6$. For the harmonic strip estimate compare [HW, Lemma A.1](https://arxiv.org/pdf/2110.04901v1#page=31), taking the second component zero with Dirichlet data and the first oblique. The displayed local estimate uses the usual inhomogeneous scalar version.

### Two-ended comparison

For any coefficients sufficiently close in value to $(0,a)$ put $\epsilon=(1-a)/10$ and $D(y)=\epsilon+y-\epsilon y^2$. Then $D\ge\epsilon$, $D''=-2\epsilon$ and $D'(1)-aD(1)=4(1-a)/5>0$. For some fixed small $\nu>0$ the functions $D(y)e^{\pm\nu x}$ and $D$ have negative Laplacian and positive top boundary operator, with uniform strict margins after removing the exponential. Indeed the weighted expressions are $D''+\nu^2D$ and $D'(1)+(\pm\nu b-m)D(1)$.

On $[l,r]\times[0,1]$ where these bounds hold, let $v=0$ on the bed, $\Delta v=f$ and $Bv=h$. One has

$$
 |v(x,y)|\le C D(y)\left[
 \|f\|_0+\|h\|_0+
 \|v(l,\cdot)\|_0 e^{-\nu(x-l)}+
 \|v(r,\cdot)\|_0 e^{-\nu(r-x)}
 \right].                                                        \tag{C}
$$

Choose $C$ so the right side $W$ dominates both end traces and $-\Delta W\ge |f|$, $BW\ge |h|$. For $z=\pm v-W$, $\Delta z\ge0$ and $Bz\le0$. A positive maximum of $z/D$ is impossible inside since there $\Delta z\le (z/D)D''<0$. On the top it would give $Bz\ge (z/D)BD>0$ by the outward derivative test. The other sides have $z\le0$. This proves (C).

For bounded homogeneous solutions on a half-strip send just the remote end to infinity. For the homogeneous flat operator $(\Delta,\partial_y-a)$ on the whole strip send both ends to infinity. This proves bounded flat uniqueness **without parity, decay or finite energy**. The forcing terms in (C) remain for general bounded data. We use exponential decay only on homogeneous tails.

To apply this to $w$ itself, subtract the flat boundary equation. For $|x|$ large the whole segment $sw$, $0\le s\le1$, stays in the square-root chart by $C^1$ decay. On these tails

$$
 0=G(w,a)-G(0,a)=\int_0^1 D_uG(sw,a)[w]\,ds.
$$

The averaged operator has coefficients tending to $(0,a)$ and uniformly bounded in $C^{2,\beta}$, by the formula for $G$ and bounded $C^{3,\beta}$ regularity. Equation (C) on each end followed by the local Schauder estimate gives exponential decay of $w$ in local $C^{3,\beta}$ norms. The same argument with $B$ applies to every bounded Hölder kernel vector of $A$. Hence these vectors belong to the decaying space, and $(b,m)-(0,a)$ decays exponentially in local $C^{2,\beta}$ norms.

### Fredholm index on the line and the cylinders

For any pair $(b,m)$ as above join the top operator to the flat Robin operator by

$$
 A_\theta v=(\Delta v,B_\theta v),\qquad
 B_\theta v=v_y+\theta b v_x-[a+\theta(m-a)]v,\qquad 0\le\theta\le1 .
$$

On a fixed cylinder allow any periodic $C^{2,\beta}$ pair of the indicated parity. In particular the argument applies to the coefficients of the derivative at a periodization in §4. On the line we assume the stated limits. This path is continuous in operator norm on the even spaces.

At $\theta=0$ the cylinder problem is invertible. For functions with zero bed trace, integration in $y$ gives $\int_{\rm top}|v|^2\le\int_{\rm cell}|v_y|^2$ and a Poincaré inequality. Thus the form $\int_{\rm cell}|\nabla v|^2-a\int_{\rm top}|v|^2$ is coercive. The weak solution for $(f,h)$ has right side $-\int_{\rm cell} f v+\int_{\rm top} h v$ on test functions $v$. For smooth data it is smooth by elliptic boundary regularity. Comparison with a constant multiple of $D$ on the cylinder bounds the sup norm by $C(\|f\|_0+\|h\|_0)$ without end traces. The patch estimates then bound the full norm uniformly for $T\ge6$. For Hölder data, approximate by smooth data converging in lower exponents with uniformly bounded original norms, by extension and mollification. Compactness and passage of the Hölder inequalities to the limit give the claimed regularity. Reflection and uniqueness preserve evenness.

For bounded data on the line, use even cutoffs equal to one on $[-n,n]$ and zero outside $[-n-1,n+1]$ with bounded derivatives, then repeat with period $4n+8$. The flat cylinder bounds give a locally convergent diagonal subsequence in $C^{3,\beta'}$ for $0<\beta'<\beta$. Its limit solves the line problem with the full global bound by passage of the Hölder inequalities. Flat uniqueness follows from (C). If the data are in $\mathcal Y_0$, the bounded solution is in $\mathcal X_0$. Otherwise a sequence of translates escaping to infinity would converge locally along a subsequence to a bounded flat homogeneous solution with a nonzero derivative of order at most two, including order zero. Here the translated data tend to zero in value and no symmetry is needed. This proves invertibility at the start of the path on both line spaces.

On the line choose a fixed $R$ so (C) applies on $|x|>R$ throughout the path. Send the remote endpoints to infinity, retaining the forcing terms. Combining with the patch estimates yields

$$
 \|v\|_{3,\beta}\le C\big(\|A_\theta v\|_{\mathcal Y_b}
                 +\|v\|_{C^0([-R,R]\times[0,1])}\big).              \tag{F}
$$

On a fixed cylinder the patch estimates give (F) with the whole cylinder as compact set. In either case the restriction into the last sup norm is compact. Thus the kernel has compact unit ball, hence finite dimension. On a closed complement of the kernel the operator is bounded below, since otherwise a unit sequence with images tending to zero would have a Cauchy subsequence by compact restriction and (F), contradicting the choice of complement. This also proves closed range.

Here is the remaining cokernel argument. The set of index-zero Fredholm points on the path is open by splitting off kernel and cokernel and eliminating the invertible block. It is also closed. At a limit point of index-zero parameters write the domain as $K\oplus H$, with $K$ the limit kernel of dimension $j$. The restriction to $H$ is bounded below as just proved. If the limit range had codimension greater than $j$, choose $j+1$ vectors independent modulo that closed range. Adjoining these vectors as extra columns to the restriction on $H$ gives a bounded-below map on $H\oplus\mathbb R^{j+1}$, by the bounded inverse theorem on its closed image. This persists for nearby parameters. But at nearby index-zero points the restriction to $H$ is injective with range of codimension exactly $j$. Indeed, if the nearby operator has nullity $k$, its kernel projects injectively into the $j$-dimensional domain quotient by $H$. The range loses $j-k$ dimensions upon restriction, in addition to its original codimension $k$. The extra columns cannot be independent modulo that range. Thus the limit cokernel is finite, and local constancy of the Fredholm index gives index zero there. Connectedness completes the proof. Intermediate operators may have kernels.

In particular $A$ has index zero and its bounded even kernel equals its decaying even kernel. Under the theorem's hypothesis both vanish. On a cylinder an injective derivative of this type is consequently onto as well.

## 4. Periodization and persistence

Define the centered periodic approximate solution by

$$
 w_T(x,y)=\sum_{n\in\mathbb Z}w(x+nT,y).                              \tag{2}
$$

On $|x|\le T/2+2$ the shifts with $n\ne0$ have arguments of modulus at least $(|n|-1/2)T-2$. Summing their local exponential $C^{3,\beta}$ bounds gives $w_T-w=O(e^{-\sigma T})$ there for some $\sigma>0$. The extra width covers patches crossing either seam. The sum is harmonic, even, periodic and zero on the bed. The lower bounds on $1+(w_T)_y$, the radicand and $1-2aw_T$ are uniform for large $T$. In particular the lifted maps $F_T$ have uniformly bounded first and second derivatives on balls of a common positive radius around $w_T$, by the Hölder product and composition estimates in the fixed positive chart. Since $F(w,a)=0$,

$$
 \|F_T(w_T,a)\|_{\mathcal Y_T}\le C e^{-\sigma T}.                    \tag{3}
$$

Let $A_T=D_uF_T(w_T,a)$. Its boundary coefficients are obtained by differentiating $G$ with the actual square root in the denominators. At the approximate solution this root need not equal $1+(w_T)_y$. The coefficients are uniformly bounded in $C^{2,\beta}$ and exponentially close to $(b,m)$ on the enlarged centered cell. We claim

$$
 \|v\|_{\mathcal X_T}\le C\|A_Tv\|_{\mathcal Y_T}\quad(T\text{ large}). \tag{4}
$$

Otherwise take $T_j\to\infty$ and even unit vectors $v_j$ with data tending to zero. The patch estimate implies a uniform positive lower bound for $\|v_j\|_0$. Select points $(x_j,y_j)$ with $|v_j(x_j,y_j)|\ge\delta>0$ in the centered cells. In both cases below take subsequences with $y_j$ convergent and use local compactness in $C^{3,\beta'}$ on the lifts. The limits retain the bounded $C^{3,\beta}$ norm.

* If $x_j$ stays bounded, pass to a subsequence with $x_j$ convergent and **keep the origin fixed**. The limit is a nonzero even element of $\ker A$. Its decay follows from (C), contradicting regularity.
* Otherwise pass to $|x_j|\to\infty$. Translate the lifts by $x_j$. Their distances from the nearest copy of the core tend to infinity on every fixed patch, including across the seam. The summed tail bounds give convergence of the coefficients there to $(0,a)$. This produces a bounded nonzero flat homogeneous solution. The translated limit need not be even. Two-ended comparison in §3 excludes it.

This proves (4). The cylinder index calculation now gives inverses with $\|A_T^{-1}\|\le M$ independent of large $T$.

Write $R_T=F_T(w_T,a)$ and $N_T(v)=F_T(w_T+v,a)-R_T-A_Tv$. On a ball of small radius $\rho$ the common second derivative bound gives

$$
 \|N_T(v)-N_T(z)\|_{\mathcal Y_T}\le C\rho\,\|v-z\|_{\mathcal X_T}.
$$

Take $\rho=2M\|R_T\|_{\mathcal Y_T}$, with zero correction if $R_T=0$. For large $T$, $MC\rho<1/2$, so $v\mapsto-A_T^{-1}(R_T+N_T(v))$ maps this closed ball into itself and contracts. Its fixed point gives

$$
 u_T=w_T+v,\qquad F_T(u_T,a)=0,\qquad
 \|v\|_{\mathcal X_T}\le C e^{-\sigma T}.                             \tag{5}
$$

This proves the centered-cell bound and preserves $1+(u_T)_y>0$ uniformly. The reconstruction in §2 therefore applies to the exact solution.

## 5. Physical wavelength, mean depth and current

Use $Y_T=y+u_T$ and $X_T(0,1)=0$ as in §2. Write $I_T=[-T/2,T/2]$. The change in $X_T$ over one period is independent of $y$ since $(X_T)_y=-(Y_T)_x$ is periodic. Denote it by $\ell_T$. Equations (2) and (5) give

$$
 \int_{I_T}\sup_{0\le y\le1} (|u_T|+|\nabla u_T|)\,dx=O(1),\qquad
 \ell_T=\int_{I_T}(Y_T)_y(x,1)\,dx=T+O(1).
$$

The integral is bounded by the integrable solitary tails and an error $O(T e^{-\sigma T})$. No compact support is assumed. Before rescaling, spatial averaging in physical horizontal distance gives the mean depth

$$
 D_T=\frac{d}{\ell_T}\int_{I_T}Y_T(x,1)(Y_T)_y(x,1)\,dx
     =d\big(1+O(T^{-1})\big).
$$

At the bed $(Y_T)_x=0$. The relative horizontal velocity is $-c/(Y_T)_y$ and the physical length element is $d\,(Y_T)_y\,dx$. The relative bed average is therefore exactly $-cT/\ell_T$. Dilate lengths by $\chi_T=d/D_T$, velocities by $\sqrt{\chi_T}$ and pressure above atmospheric by $\chi_T$. These scalings preserve the steady Euler equations at fixed $g$ and set the mean depth to $d$. Adding the wave velocity to the rescaled relative field gives zero mean laboratory bed velocity precisely for the speed

$$
 c_T=c\sqrt{\chi_T}\,T/\ell_T\longrightarrow c,\qquad
 \Lambda_T=d\chi_T\ell_T\sim dT .
$$

Here $\Lambda_T$ is a physical period. We verify that it is the least period of the surface for large $T$ without requiring a derivative sign for the small periodic tails.

The solitary top has a strict global maximum at zero. For each $\delta>0$ its value there exceeds the supremum on $|x|\ge\delta$ by a positive amount, by monotonicity and evenness. By the whole-cell bound all maxima on $I_T$ lie in $|x|<\delta$ for large $T$. In physical distance modulo $\Lambda_T$ all maxima thus lie in an arc of length tending to zero since $(X_T)_x$ is uniformly bounded. A continuous nonconstant periodic function has a least positive period (its period group is a proper closed subgroup of the line). If $\Lambda_T$ were $n\ge2$ times that period, translating a maximum by $\lfloor n/2\rfloor$ least periods would produce a maximum at circular distance at least $\Lambda_T/3$. This is impossible. The wave fields already have period $\Lambda_T$, so it is fundamental for the wave as well.

Finally, the surface maps $x\mapsto d\chi_T X_T(x,1)$ converge locally uniformly to $dX(x,1)$ by integrating their derivatives from zero. Those derivatives have a common strictly positive lower bound. The inverses consequently converge uniformly on compact physical intervals, since their arguments there stay in a bounded strip interval. Composing with $d\chi_T Y_T(x,1)$ gives the desired profile convergence. Centering at an actual maximum changes the origin by $o(1)$ by the preceding paragraph and leaves this limit unchanged. This completes the proof.

## 6. Scope, sources and the singular example

The survey [Haziot et al., §§5.6–5.7](https://arxiv.org/pdf/2109.09208v1#page=39) describes the large-wave construction by [Amick and Toland](https://doi.org/10.1098/rsta.1981.0231). [Kozlov and Kuznetsov, Theorem 2.2 and Corollary 2.3](https://doi.org/10.1007/s00205-009-0279-9) already give a near-critical approximation. The present theorem starts from a prescribed regular target without a smallness hypothesis. It does not classify the solitary set.

To connect the hypothesis with [HW, (2.11), (5.4) and Theorem 7.1(i,iii)](https://arxiv.org/pdf/2110.04901v1#page=24), take $\gamma=0$ and $\alpha=a$. Their $\zeta-y=w_2$ is harmonic with zero bed and top traces and decays, hence vanishes. Their $w_1=w$. Smallness gives $Y_y>0$, and the nodal sign is (4.1). For an even scalar kernel vector $v$, the pair $(v,0)$ belongs to their decaying harmonic space by §3. The first linearized top residual vanishes and the second is

$$
 -2(1-2aw)Y_y\,Bv,
$$

as follows by differentiating $1-(1-2aw)(Y_y^2+w_x^2)$ and using (1). Hence the small-wave even injectivity in HW forces $v=0$. This uses the symmetry in (2.11h) and their exclusion of the odd translation mode in the proof of Theorem 7.1(iii). Section 3 supplies the index for our scalar problem with bulk data. No assertion of invertibility everywhere on the global continuation is needed.

The example $p(z)=z^2$, $p_T(z)=z^2+e^{-T}$ shows only that a zero of a limiting scalar equation can disappear under small perturbations at a fixed parameter. These polynomials are illustrative and no reduction of a singular Euler wave to them is asserted. For example, with the extra parameter $\mu$, $z^2+e^{-T}-\mu=0$ has $z=0$ at $\mu=e^{-T}\to0$. PC-12213 allows converging speeds, so the fixed-parameter example gives no obstruction to the requested limit. If a target is already a limit of regular targets in speed and local crest-centered profile, a diagonal choice suffices. For each integer $j$ first take a regular target within $1/j$ in speed and on $[-j,j]$, then a periodic approximant within the same tolerances of that wave with wavelength greater than $j$. This observation, pointed out in the [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14252#issuecomment-8201815726), requires no degree test at that limit. We make no claim here that such density holds for all targets or that the reviewer's proposed whole-curve extension is part of this result.
