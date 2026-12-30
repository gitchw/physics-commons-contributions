# Phase recovery and rigidity in families of centrally symmetric symplectic billiards

**Physics Commons PC-13457. Partial solution.**

A window theorem recovers all simple critical action sets of periods at least three, with a uniform stability bound in the full near-ellipse class. Its first application gives local quantitative recovery in a concrete radial model at each bandwidth $N\ge4$. It uses only maximal polygon actions and area. The second gives rigidity for generic **families**, including families with infinitely many parameters. It uses other critical actions as well. A final result on individual tables gives a local estimate for differences of bounded relative smoothness and an obstruction to Hölder-regular isospectral velocities. The shape estimates use once-winding orbits after resolving possible spectral coincidences. There is no assumption about the location of any impact.

These results do not establish rigidity in an entire neighborhood of an ellipse. In particular, genericity of maps from a parameter space into a space of tables does not give generic rigidity of individual tables against arbitrary deformations.

## 1. Observables and stability in the full near-ellipse class

Write $[x,y]=\det(x,y)$, $e(t)=(\cos t,\sin t)$, and $A$ for ordinary area. Center a centrally symmetric, positively curved table at the origin. Use an increasing boundary parameter of period $2\pi$ with antipodes separated by $\pi$. Write $\Gamma$ for the boundary. For $q\ge3$, put $h=2\pi/q$ and use the action and its dimensionless normalization

$$
 S_q=\sum_{i\bmod q}[\Gamma(t_i),\Gamma(t_{i+1})],
 \qquad J_q=\frac{\pi S_q}{Aq\sin h}.
$$

We call a configuration simple here if the lifted increments are in $(0,\pi)$ and sum to $2\pi$. A critical configuration satisfies

$$
 [\Gamma'(t_i),\Gamma(t_{i+1})-\Gamma(t_{i-1})]=0.
 \tag{1}
$$

It is a periodic orbit by strict convexity and the angle condition. Its action is positive. Count configurations modulo cyclic change of initial vertex. The maximum of $J_q$ over all weakly cyclically ordered inscribed polygons winding once is denoted $M_q$. We use it where a maximizer is simple. The action is twice polygon area, including the orientation sign. Translations cancel in the cyclic sum, and $J_q$ is unchanged by every positive determinant affine map. For the actual problem the final linear maps have determinant one. A homothety of ratio $c>0$ multiplies affine perimeter by $c^{2/3}$ since its element is $[\Gamma',\Gamma'']^{1/3}dt$. We always rescale the constructed tables to affine perimeter one, which leaves $J_q$ unchanged.

**Path principle.** The unmarked set in PC-13457 has measure zero. Consequently along a continuous path preserving it, ordinary area and any continuous choice of a positive periodic action are constant. This applies to the maximum above whenever simple, and to the ordered list of simple critical values on any open region with a fixed finite number of nondegenerate simple configurations. It therefore applies to the corresponding normalized quantities too.

Here is a proof valid at the requested regularity. Locally propagate an admissible pair of initial impacts to form $q$ vertices by the billiard rule, without requiring closure. The second intersection varies smoothly enough ($C^2$ suffices) by transversality at a secant. Close the list by the edge back to the first vertex and compute $S_q$ as a function of the initial pair. At a periodic pair it is critical by (1) and the chain rule. Sard's theorem in two variables gives a null set for each period, even for high winding numbers. A countable union, including integer dilates and the multiples of area, remains null. A connected subset of it is a point. This argument uses the set specified in the problem, with no closure operation.

For fixed $q$ simple critical configurations cannot escape through the boundary of the gap constraints in a converging family of positively curved symmetric tables. If one gap tends to zero, the tangent line at the repeated point meets the limiting curve only there, so (1) propagates zero gaps. If one tends to $\pi$, the parallel tangent at the antipode forces the next gap to be $\pi$ as well. Both alternatives contradict the total $2\pi$ for $q\ge3$. Compactness and the implicit function theorem now give persistence and continuity of finite nondegenerate lists, including the absence of extra orbits. Maximum values are continuous by compact maximization. These arguments need no lifting of an isospectral path to a choice of polygon vertices or shape parameters.


### 1.1. Reading the simple action sets from the unmarked spectrum

There is a stronger fact that does not require a path. Let $D$ be the disk of affine perimeter one, of radius $R=(2\pi)^{-3/2}$ and area $A_0=\pi R^2$. Denote the exact unmarked set in the question by $\Sigma$. Write $E_q$ for the **set** of unnormalized actions of all simple critical configurations of period $q$. There is no multiplicity information here. Define

$$
 \Sigma_*=\Sigma\cap(0, 2.05 A_0],\qquad
 b_q=2A_0-qR^2\sin(2\pi/q),\quad q\ge4.
$$

**Window theorem.** In a sufficiently small neighborhood of the normalized disk in the topology of PC-13457, among its centrally symmetric tables, the following hold simultaneously.

1. $A=\max(\Sigma_*\cap(0,1.1A_0])$ and $E_3=\Sigma_*\cap(0,0.88A_0]$.
2. For every $q\ge4$, $E_q$ is exactly the part of $\Sigma_*$ whose deficit $2A-S$ lies in $I_q$, the open interval with endpoints $(b_q+b_{q+1})/2$ and $(b_{q-1}+b_q)/2$. For $q=4$ replace the upper endpoint by $(b_4+A_0)/2$.
3. With $d_H$ the ordinary Hausdorff distance on the line, there is a uniform $C$ such that any two such tables satisfy

$$
 |A-A'|+\sup_{q\ge3}d_H(E_q,E'_q)\le C\,d_H(\Sigma_*,\Sigma'_*).
 \tag{W}
$$

The same assertions hold near any normalized ellipse by affine invariance. They recover the simple critical action sets in this range, without resolving higher windings in general.

**Gap estimates.** Use normalized affine angle $t$ of period $2\pi$, so $[\Gamma',\Gamma'']=K=(2\pi)^{-3}$ and $\Gamma(t+\pi)=-\Gamma(t)$. If one gap $a$ is sufficiently small, the next gap $b$ is small too. Indeed the chord's other end tends to the tangency point by strict convexity. This is uniform near the disk by the local quadratic graph at tangency and separation away from it. Equivalently, the normal distance from the tangent at $t$ of $\Gamma(t\pm d)$ is uniformly comparable to $d^2$ for $0\le d\le\pi$, by Taylor expansion at zero and closeness elsewhere. Expanding (1) there gives

$$
 0=\tfrac K2(b^2-a^2)+c(t)(b^4-a^4)+O(a^5+b^5).
$$

The cubic term vanishes by differentiation of $K$. Thus $b=a+O(a^4)$. In particular one gap at most $C_0/q$ forces all gaps $O(q^{-1})$ with variation $O(q^{-3})$ for large $q$. Until a gap first exceeds $2C_0/q$, the sum of the possible changes in $q$ steps is at most $Cq(2C_0/q)^4<C_0/q$. For a simple orbit this yields $d_i=h+O(q^{-3})$ for its gaps. Put

$$
 F(t,d)=\int_t^{t+d}[\Gamma,\Gamma']\,dt'-
             [\Gamma(t),\Gamma(t+d)] ,
$$

where the integrand is evaluated at $t'$. Integrating $[\Gamma(t+u)-\Gamma(t),\Gamma'(t+u)]$ gives
$F(t,d)=K d^3/6+O(d^5)$, again with zero quartic term by constancy of $K$. Therefore

$$
 2A-S_q=\sum_i F(t_i,d_i)=\frac1{6q^2}+O(q^{-4})=b_q+O(q^{-4}).
 \tag{G}
$$

All these bounds are uniform under the stated $C^6$ control. The gap and leading deficit estimates are standard in spirit. We will also use them for smooth compact families, with the corresponding constant $K$.

**Excluding other actions.** Positive integer multiples of orbit actions are already actions if repeated lists are allowed. Let $p$ be the winding number of such a list, $0<2p<q$, and $\ell=\min(2p,q-2p)$. There is an exact transformation on the bi-infinite periodic sequence of centered vertices,

$$
 y_i=(-1)^i x_{-i}.
$$

It preserves (1), since the two neighbors receive the same sign and antipodes have parallel tangents. Its gaps are the reversed complementary gaps $\pi-d_{-i-1}$, and $[y_i,y_{i+1}]=[x_{-i-1},x_{-i}]$. The transformed list repeats in $q$ steps for even $q$ and is antipodal after $q$ steps for odd $q$. Thus if $\ell=1$, the transformed $2q$-gon winds once, and $S_q<A$ by strict inscribed area inequality. If $\ell=2$, the original list winds once or the transformed list is a simple $q$-gon of identical action. This includes possible coincidences with doubled odd periods. For $q=3$ only $\ell=1$ occurs.

For $\ell\ge3$ the action is above $2.05A_0$ in a uniform neighborhood. Otherwise take tables tending to the disk and lists violating this bound. At bounded periods compactness as in Section 1 (with total gap $2\pi p$) leaves a constant-gap disk orbit. Its ratio $S_q/A_0=q\sin(\pi\ell/q)/\pi$ is at least $2\ell/\pi$ for $\ell\ge4$. For $\ell=3$ the period is odd and at least seven, giving a minimum at seven by monotonicity of $\sin x/x$ on $(0,\pi/2]$. The value $7\cos(\pi/14)/\pi$ exceeds $2.05$ by $\cos x\ge1-x^2/2$.

At unbounded periods each centered determinant is bounded below by a uniform positive constant times $\min(d_i,\pi-d_i)$, by central symmetry, strict convexity and the endpoint derivatives. Hence some such minimum is $O(1/q)$. If necessary apply the alternating reversal, after which one gap is $O(1/q)$ and all $q$ successive gaps are small by the gap estimate. Their sum is an integer multiple of $\pi$ and, since small gaps now predominate, is exactly $\pi\ell$. The integral of $[\Gamma,\Gamma']$ over that many half-turns is $\ell A$. Subtracting the segment errors $O(q^{-2})$ gives $S_q=\ell A+O(q^{-2})$, a contradiction. This also proves uniform separation for the cutoff. Among the multiples of area only $A$ and $2A$ are below it after shrinking the neighborhood.

**Locating the intervals.** Every $E_q$ is compact and nonempty here. For nonemptiness a maximal ordered polygon has no repeated vertices since splitting a nontrivial edge increases area (and positive area is attainable). At a vertex (1) holds, and the two distinct neighbors must lie on opposite sides of that vertex in the two arcs cut by its parallel-tangent antipode. Indeed the projection normal to the tangent is strictly monotone on each arc. Thus each gap is less than $\pi$. Compactness follows as in Section 1.

The centers $b_q$ decrease strictly to zero, with adjacent spacings asymptotic to $1/(3q^3)$ by the sine expansion. By (G), all large periods lie inside the specified intervals with distance to either endpoint at least $c_0 q^{-3}$ for some $c_0>0$. For the finitely many smaller periods, compactness and uniqueness of the disk gap give the same assertion after reducing $c_0$ and the neighborhood. All simple actions for $q\ge4$ are above $1.2 A_0$ after shrinking, since the least disk value is $4A_0/\pi$ and (G) controls the tail. The interval for $q=4$ ends below $A$ in deficit. The actions at or below $A$ and the value $2A$ cannot enter any window. To identify $E_3$, only $\ell=1$ remains below $A$. At bounded period the disk values there have ratio $q\sin(\pi/q)/\pi$ with odd $q\ge3$. For $q=3$ this is $3\sqrt3/(2\pi)<0.87$, while for $q\ge5$ it is at least $1-\pi^2/150>0.93$. Unbounded periods of this type converge in ratio to one by the small-gap argument, or by applying (G) to the transformed $2q$-gon. Compactness therefore gives a uniform gap at $0.88A_0$, with exactly period three below it. This proves parts 1 and 2. The truncated spectra are compact as well. For unbounded periods below the cutoff the only possible limits are $A$ and $2A$ by the same small-gap argument, and fixed-period lists have compact action sets.

**Stability.** Write $\eta=d_H(\Sigma_*,\Sigma'_*)$. For small $\eta$ the fixed gap around $1.1A_0$ gives $|A-A'|\le\eta$. The gap at $0.88A_0$ likewise gives $d_H(E_3,E'_3)\le\eta$. For $q\ge4$, matching actions within $\eta$ changes deficits by at most $3\eta$. Whenever $3\eta<c_0 q^{-3}$ this preserves the window in either direction. Otherwise every pair of actions in the two nonempty period-$q$ sets differs by at most $2\eta+C_1 q^{-4}$ by (G), increasing $C_1$ for the finitely many initial periods. This too is $O(\eta)$. For larger $\eta$ boundedness suffices. This proves (W). In particular $M_q=\pi\max E_q/(Aq\sin h)$ is uniformly Lipschitz in the truncated unmarked data since $q\sin h\ge 3\sqrt3/2$ for $q\ge3$.

## 2. Quantitative theorem for arbitrary finite bandwidth

Fix $N\ge4$. For $z=(z_2,\ldots,z_N)\in\mathbb C^{N-1}$ put

$$
 f_z(t)=\sum_{2\le |a|\le N} z_a e^{2iat},\qquad z_{-a}=\overline{z_a},
 \qquad \Gamma_z(t)=(1+\varepsilon f_z(t))e(t).
 \tag{2}
$$

The missing constant and second angular harmonic fix the scale and remove the two infinitesimal symmetric linear strains at the disk. This is a specified class of tables. No assertion that every table can be put in (2) is needed. For bounded coefficients and small $\varepsilon>0$ these are smooth, embedded and positively curved. A shift of angle acts by $z_a\mapsto e^{ia\theta}z_a$ up to the convention for the rotation direction. Use a local slice fixing $\arg z_N$.

**Theorem 1.** There is a list $Q_N$ of $2N-3$ even periods depending only on $N$, and an open dense set of coefficient directions, specified below, with the following property. About each such coefficient vector on the slice there is a convex neighborhood $U$ and there are $c,C,\varepsilon_0>0$ such that for $0<\varepsilon<\varepsilon_0$ and $z,w\in U$,

$$
 c\varepsilon^2\|z-w\|
 \ \le\ \max_{q\in Q_N}|M_q(z)-M_q(w)|
 \ \le\ C\varepsilon\|z-w\|.
 \tag{3}
$$

A sharper estimate uses weight $\varepsilon^{-1}$ at one period and $\varepsilon^{-2}$ at all others, giving upper and lower Lipschitz bounds independent of $\varepsilon$. By (W) we also have $\varepsilon^2\|z-w\|\le C' d_H(\Sigma_*(z),\Sigma_*(w))$ after affine-perimeter normalization. In particular **two tables** in this chart with the same unmarked spectrum have the same coefficients. Thus any path in the class obtained from this chart by normalization, translations and determinant-one linear maps which preserves the unmarked spectrum is equi-affine. The parameters in the chart need not be given continuously along the path, by Section 1 and (3).

The same lower estimate holds with an additive error for **arbitrary** small centrally symmetric radial remainders $r,s$ added to the two radii before normalization. With $\widetilde M_q$ evaluated at the perturbed tables, it reads

$$
 c\varepsilon^2\|z-w\| \le
 \max_{q\in Q_N}|\widetilde M_q(z,r)-\widetilde M_q(w,s)|
 +C_N(\|r\|_\infty+\|s\|_\infty).
 \tag{4}
$$

Here and below the scale $\varepsilon$ is fixed in a chart, and coefficient norms are ordinary finite-dimensional norms. The constants may depend on the chart. Estimate (4) follows from (3) since each determinant and the polar area integral are uniformly Lipschitz in the bounded radii, area stays away from zero and the list is finite. This controls low coefficients to within the displayed error even along paths leaving the exact model, provided the same chart description with remainders holds. It gives no claim of exact rigidity for unrestricted remainders.

### 2.1. The reduction at fixed period

At the disk the maximum is attained only at regular polygons. Indeed a gap at least $\pi$ leaves a sine sum at most $\pi$, whereas $q\sin h\ge4$. On $[0,\pi]$ use strict concavity of sine. For each of the finitely many periods considered below, all maxima thus lie near the regular family for small $\varepsilon$. Write

$$
 t_i=u+ih+v_i,\qquad \sum_i v_i=0,
 \qquad \Delta v_i=v_{i+1}-v_i,\quad L=\Delta^*\Delta,
$$

and let angle brackets denote a discrete average. Divide $S_q$ by $q\sin h$. On the zero-mean subspace its Hessian at the regular polygon is $-L$ in the average inner product. By the implicit function theorem there is a unique small constrained critical mesh, a strict constrained maximum, smooth in $u,z,\varepsilon$. Cyclic relabeling makes the reduced function $h$-periodic in $u$. Maximizing it gives the global maximum. Differentiating in $u$ at a reduced critical point gives the remaining critical equation. The same reduction holds for simple critical configurations near the disk since at the disk (1) gives equality of successive gap cosines, and the compactness argument of Section 1 excludes escape.

In formulas below $f_i=f_z(u+ih)$ and $f'_i$ is the angular derivative at the same point. Up to the quadratic terms in $\varepsilon,v$, the objective before area normalization is

$$
 1+2\varepsilon\langle f_i\rangle+
 \varepsilon^2\langle f_i f_{i+1}\rangle+
 \varepsilon\langle G_i v_i\rangle-\tfrac12\langle(\Delta v_i)^2\rangle,
 \qquad
 G_i=2f'_i+\cot h\,(f_{i-1}-f_{i+1}).
$$

Indeed the mixed sine term is $\varepsilon\cot h\,\langle(f_i+f_{i+1})\Delta v_i\rangle$. With $\Pi$ the mean-subtraction projection, elimination of $v$ adds $\frac12\langle\Pi G,L^{-1}\Pi G\rangle$ to the quadratic coefficient. The final area divisor is $A/\pi=1+2\varepsilon^2\sum_{a=2}^N |z_a|^2$. All remainders after reduction at order two are $O(\varepsilon^3)$ with any fixed finite number of $u,z$ derivatives on compact charts. Only fixed periods are involved in this assertion.

For $q=2k$ with $k>N$ the first-order term vanishes. Each mode $a$ has Laplacian eigenvalue $4\sin^2(ah)$ and mixed multiplier $2i d_a$, where

$$
 d_a=2a-\cot h\,\sin(2ah).
$$

Only ordered products with $k\mid a+b$ survive the mesh average. Symmetrizing the direct product between $a,b$ gives $\cos(2ah)$ because $2(a+b)h$ is a multiple of $2\pi$. The reduced quadratic coefficient, before subtracting the area correction, is

$$
 \sum_{k\mid a+b} B_{ab}(h)z_a z_b e^{2i(a+b)u},
 \qquad B_{ab}(h)=\cos(2ah)-\frac{d_a d_b}{2\sin^2(ah)}.
 \tag{5}
$$

The indices have $2\le |a|,|b|\le N$. In particular the sign reverses in the second term when $b=-a$.

### 2.2. Magnitudes from high periods

For $k>2N$ only $b=-a$ occurs. The second-order coefficient of $J_{2k}$ is independent of $u$ and equals

$$
 D(h,z)=2\sum_{a=2}^N \left(\cos(2ah)-1+
              \frac{d_a^2}{2\sin^2(ah)}\right)|z_a|^2,\qquad h=\pi/k.
 \tag{6}
$$

These $N-1$ coefficient functions of $h$ are independent. In any nonzero linear relation take the largest index $a$ present and examine $h=\pi/a$. Its double pole has nonzero numerator since $d_a=2a$ there. Smaller indices are regular. More explicitly, with $x=\cos h$, $\cot h\sin(2ah)=x U_{2a-1}(x)$ and $2\sin^2(ah)=1-T_{2a}(x)$ for the Chebyshev polynomials. Clearing all denominators gives degree at most $B=N(N+1)-2+2N$. Hence the first $B+1$ integer values $k>2N$ give full column rank by the polynomial root bound. Select the first $N-1$ independent rows in increasing order. Their periods $2k$ are the high part of $Q_N$.

At these periods $(M_{2k}-1)/\varepsilon^2=D(h,z)+E(z)$ with $\operatorname{Lip} E=O(\varepsilon)$. Indeed the residual maximum is the maximum over $u$ of remainders with that uniform Lipschitz bound. No uniqueness of high-period maximizers is used.

### 2.3. Relative phases from sums of two frequencies

For $j=N-2,N-3,\ldots,2$ include period $2k$ with $k=N+j$. Besides the constant term only the pair of frequencies $\pm k$ in the half-turn indexing can occur. Define

$$
 H_j(z)=\sum_{\substack{a+b=N+j\\2\le a,b\le N}}
 B_{ab}(\pi/(N+j)) z_a z_b
 =2B_{jN}z_j z_N+R_j(z_{j+1},\ldots,z_{N-1}),
 \tag{7}
$$

where the argument of $B_{jN}$ is the same. The leading maximum after subtracting one and dividing by $\varepsilon^2$ is $D(h,z)+2|H_j|$. When $H_j\ne0$ the leading phase sinusoid has a unique nondegenerate maximum modulo $h$, so convergence to this expression is in $C^1$ with error $O(\varepsilon)$ by the implicit function theorem.

All coefficients in (7) are strictly negative. To see this take $a\le b$ and $x=2ah\in(0,\pi]$. Since $\cot h<1/h$,

$$
 d_a\ge 2a(1-\sin x/x)\ge (4a/3)\sin^2(x/2),
 \qquad d_b=2b+\cot h\sin x\ge2b .
$$

The middle bound follows from $x(2+\cos x)-3\sin x\ge0$. This function and its first two derivatives vanish at zero and its third derivative is $x\sin x$. Thus $d_a d_b/(2\sin^2(ah))\ge4ab/3>1$. In particular $R_j$ contains a nonzero term from $(j+1,N-1)$, also when the two indices coincide.

Impose the open conditions

$$
 z_a\ne0\quad(2\le a\le N),\qquad
 \operatorname{Im}\big(z_j z_N\overline{R_j}\big)\ne0
 \quad(2\le j\le N-2).
 \tag{8}
$$

They are dense since each excluded equation is a nontrivial real polynomial equation. For the imaginary parts one can take all higher coefficients positive real and $z_j$ imaginary to test each polynomial separately. Then $H_j\ne0$ and the derivative of $|H_j|$ in $\arg z_j$ is nonzero. After the magnitudes are fixed, these rows are triangular in descending $j$. Their phase kernel has dimension two, exactly the span of the vectors $(a)_a$ and $(1)_a$. Both belong to the kernel since each summand in a given $H_j$ has the same total index and degree.

### 2.4. The last phase, the estimate and the scope

Put $m=\lfloor N/2\rfloor$. Add period $2m$ to complete $Q_N$. The first-order coefficient of its reduced objective is

$$
 4\operatorname{Re}(z_m e^{it}+z_{2m}e^{2it}),\qquad t=2mu,
$$

because $2m\le N<3m$. Require

$$
 \operatorname{Im}(z_{2m}\overline{z_m}^{\,2})\ne0 .
 \tag{9}
$$

This is again open dense. The maximum $P(z)$ of the displayed expression is unique modulo $2\pi$ in $t$ and nondegenerate. Indeed after shifting and dividing by four we maximize $a\cos t+b\cos(2t+\delta)$ where $a,b>0$ and $\sin\delta\ne0$. Choosing the sign of $\sin t$ and then the sign of $\cos t$ reduces this to maximizing, for $0\le x\le1$,

$$
 ax+b(2x^2-1)\cos\delta+2b x\sqrt{1-x^2}\,|\sin\delta|.
$$

The derivative starts positive and tends to $-\infty$. It is strictly concave inside since the third derivative of $x\sqrt{1-x^2}$ is $-3(1-x^2)^{-5/2}$. Its sole zero is simple with negative slope, and the maximizing sign choices are unique there. Consequently $(M_{2m}-1)/\varepsilon=P+O(\varepsilon)$ in $C^1$. A common phase variation of all $z_a$ has nonzero derivative on $P$. Otherwise stationarity in $t$ and vanishing of that derivative would give both $\operatorname{Im}(z_m e^{it})=0$ and $\operatorname{Im}(z_{2m}e^{2it})=0$, contradicting (9).

The limiting weighted map therefore has kernel only the rotation direction in its differential. On the slice it has invertible derivative $T$ at the chosen point. Shrink the convex chart so its derivative differs from $T$ by at most one quarter of the least singular value of $T$. Shrink $\varepsilon_0$ so all weighted errors together have Lipschitz constant at most another quarter. Integration on segments and the triangle inequality yield the weighted estimate, hence (3) for $\varepsilon_0\le1$. In Euclidean output norm one can take half the least singular value for the weighted lower constant, and divide by $\sqrt{2N-3}$ for the maximum norm. These conclusions hold on the stated open dense directions, since (8) and (9) are invariant under rotation and positive radial scaling. The order $\varepsilon^2$ in the lower bound for this list cannot be increased to order $\varepsilon$. Indeed two distinct fixed nearby coefficients on one regular level of $P$ have all the listed differences $O(\varepsilon^2)$.

These patches genuinely go beyond the previously imposed geometries.

* A Euclidean reflection axis would make all $z_a$ real after an angular shift, contrary to (9). Even an affine reflection is excluded for sufficiently small $\varepsilon$ on a sufficiently small closed chart. The centered area second-moment matrix is a scalar multiple of the identity up to $O(\varepsilon^2)$ since the constant and angular frequency two are missing from $f_z$ in the polar integral of $(1+\varepsilon f_z)^4 e(t)e(t)^T$. Whitening by its inverse square root, up to scalar, changes the radius by $O(\varepsilon^2)$ and turns any affine reflection symmetry into an orthogonal reflection. A sequence as $\varepsilon\to0$ would give a reflection of a limiting $f_z$ by compactness of the chart and the axes, contradicting (9).
* At period $2N$, the first-order reduced objective is a single nonzero sinusoid, with one maximum and one minimum modulo $h$. These persist with no other simple critical configurations. The maximizing polygon is centrally symmetric by uniqueness up to cyclic order and the half-turn symmetry of the table. Hence it is also the unique maximizing simple centrally symmetric polygon. The infinitely many prescribed points for that fixed period in Nardi's Definition 4.3.3(b) cannot all be vertices.
* If desired one may impose the further open dense condition that the period-four first-order profile $\operatorname{Re}\sum_{\ell=1}^{m}z_{2\ell} e^{i\ell t}$ have only simple critical points. The discriminant of its derivative after clearing negative powers is nontrivial, as the highest harmonic alone shows. This gives just finitely many four-periodic orbits, since four gaps in $(0,\pi)$ can wind only once. It excludes even-rational integrability. These exclusions persist under sufficiently small smooth perturbations of any fixed such table, by compactness and nondegeneracy (for the symmetry exclusion use the whitened coordinates).

The affine-arclength topology in the question is respected. Positive curvature gives a strictly positive affine speed. For boundaries converging in $C^7$ the normalized arclength changes and their inverses converge in $C^6$. A fixed determinant-one linear map and translation transfer the unit-perimeter disk limit to any fixed normalized ellipse.

## 3. Generic families with no bound on the parameter dimension

Let $\mathcal X$ be the space of positive $\pi$-periodic $C^7$ radial functions with positive boundary curvature, centered at zero by construction, normalized to affine perimeter one, in a sufficiently small open neighborhood of the normalized disk. Use the radial $C^7$ topology for genericity, chosen small enough for the window theorem. One can also use any open subset of this neighborhood. The normalized radial functions form a Baire space. Dividing by radial mean gives a chart on an open subset of the mean-one affine hyperplane, with inverse given by perimeter normalization. The chart changes are smooth in the radial Banach space by the affine speed formula.

**Theorem 2.**

* For every finite $d\ge1$ and every cutoff $Q$, an open dense subset of $C^1([0,1]^d,\mathcal X)$ has the following property. There is a single even period $q>Q$ such that the increasing list of distinct simple normalized actions at that period, after subtracting its least entry, is a bi-Lipschitz function of the parameter onto its image. In particular
$$
 \|p-p'\|\le C_{\mathcal F}\,d_H(\Sigma_*(\mathcal F(p)),\Sigma_*(\mathcal F(p')))
 \tag{10}
$$
for the family $\mathcal F$. The period and the constant can depend on the family.
* For any compact metric space $P$, a residual subset of $C(P,\mathcal X)$ in the uniform $C^7$ topology consists of families for which distinct parameters have distinct truncated unmarked spectra. More precisely, for each $\rho>0$ one even period suffices to separate all pairs at distance at least $\rho$ by their simple action sets.

Thus in either case, within the union of all translates and determinant-one images of the family members, **any two tables with equal unmarked spectra are equi-affine**. In particular all isospectral paths in this union are trivial modulo the transformations in the problem. This applies for instance to the Hilbert cube $\prod_{j\ge1}[0,1]$ with its compact product metric. It supplies infinite-dimensional classes in arbitrarily small neighborhoods, including open regions of tables excluded by the older hypotheses as in Section 2.4. Genericity is in the indicated function spaces. This theorem alone makes no assertion of genericity in the ambient space of tables.

### 3.1. Controlling one high even period

Take a compact family of centered symmetric tables smooth in the boundary variable, with uniform bounds on every fixed number of those derivatives. Allow continuous dependence on parameters, or $C^1$ dependence with the same bounds also on one parameter derivative. Parametrize by affine angle $t$ starting on the positive horizontal ray. We have $[\Gamma',\Gamma'']=K>0$ constant in $t$ and $\Gamma(t+\pi)=-\Gamma(t)$. For a smooth real profile $P_0(t,X)$ of periods $\pi$ in $t$ and $2\pi$ in $X$, allow the same parameter dependence. For large even $q$ set

$$
 V(t)=\frac{A}{\pi}\frac{\Gamma(t)}{[\Gamma(t),\Gamma'(t)]},
 \quad \lambda=q^{-20},\quad
 \Gamma_\lambda(t)=\Gamma(t)+\lambda V(t)P_0(t,qt).
 \tag{11}
$$

Here $A$ is the background area. The denominator is positive by convexity and centering. This radial perturbation preserves half-turn symmetry. In the original polar angle the change tends to zero in $C^7$, also with one parameter derivative when requested. Indeed the angle of the ray is unchanged and differentiating the composition with affine angle costs at most $O(q^8)$ through these derivatives. Perimeter normalization afterwards preserves this convergence and does not change $J_q$.

We claim the simple critical configurations of the perturbed table are exactly the critical points, modulo $2\pi$, of a reduced normalized action $W_\lambda(X)$ satisfying

$$
 \frac{W_\lambda(X)-\overline W_\lambda}{2\lambda}
    =P_*(X)-\overline P_*+o(1),\qquad P_*(X)=\frac1{2\pi}\int_0^{2\pi}P_0(t,X)\,dt.
 \tag{12}
$$

Bars here are phase averages. Formula (12) also holds for $q^{-20}\le\lambda\le q^{-7}$. For approximation with a parameter derivative we use $q^{-20}$, and for approximation of a single table we use $\lambda=o(q^{-7})$. The convergence is uniform with two phase derivatives and also with one parameter derivative when requested. Nondegenerate critical points of the reduced action are nondegenerate configurations. We give estimates since high-period implicit-function radii alone would not justify (12).

**Constrained mesh.** As in Section 2.1 set $t_i=u+ih+v_i$ with zero-mean $v$, and now use the norm

$$
 \|v\|_h=h^{-2}\|v\|_\infty+h^{-3}\|\Delta v\|_\infty.
$$

First use the unperturbed smooth table. Its exact deficit is $\sum_i F(t_i,h+\Delta v_i)$ where $F(t,d)=Kd^3/6+d^5 B(t,d)$ with $B$ smooth, by Section 1.1 and Taylor's formula with integral remainder. Take the gradient of the sum in the ordinary unaveraged Euclidean inner product and project off constants. Writing $d_i=h+\Delta v_i$, the zero equation is

$$
 KhLv+\Delta^*g+\Pi r=0,\qquad
 g_i=\tfrac K2(\Delta v_i)^2+\partial_d(d^5B)(t_i,d_i),
 \qquad r_i=d_i^5 B_t(t_i,d_i).
 \tag{13}
$$

On any fixed $\|\cdot\|_h$ ball, $g=O(h^4)$, $r=O(h^5)$. Their derivatives in unit mesh directions are $O(h^6)$ and $O(h^7)$, respectively, since the changes of $t_i,d_i$ are $O(h^2),O(h^3)$. These bounds are valid with any fixed number of $u$ derivatives and one allowed parameter derivative, and the mesh derivative bounds also hold for higher fixed positive mesh derivative orders. This follows by differentiating the displayed products. In particular the quadratic difference term costs $O(h^6)$ even after two mesh derivatives.

If $w=(KhL)^{-1}(\Delta^*g+\Pi r)$ on zero-mean vectors, then

$$
 \|w\|_h\le C(h^{-4}\|g\|_\infty+h^{-5}\|r\|_\infty).
 \tag{14}
$$

Indeed a zero-mean cyclic primitive costs at most $2q$ in sup norm. Solve first for $Kh\Delta w$, subtracting the constant from $g$ and taking a primitive of $\Pi r$, then integrate once more for $w$. Thus the fixed point map for (13) has bounded value at zero and Lipschitz constant $O(h^2)$ on any fixed ball. Choose a sufficiently large fixed ball and then $q$ sufficiently large. This gives a unique constrained mesh in the ball, with uniformly bounded $\|\cdot\|_h$ derivatives of any fixed order in $u$ and up to one in the parameters. Differentiation of the fixed point equation proves this inductively since the inverse of identity minus its mesh derivative is bounded by two.

By cyclic relabeling the reduced background action $W_0$ has period $h$ in $u$. Its derivatives of every fixed order in $u$ are $O(q)$, even with one parameter derivative, directly from the sum of $q$ determinants and $q\sin h\ge4$. Subtracting the phase mean and repeatedly using the bound of a periodic mean-zero function by its period times the supremum of its derivative gives decay faster than every inverse power of $q$ for the oscillating part, also in these fixed derivatives. We henceforth use $X=qu$.

**Perturbation estimates.** Vary the coefficient in (11) from zero to $\lambda$, writing it as $\mu$. Keep the original coordinates. The change in the projected deficit gradient is $O(\mu q)$ componentwise, using the vertex expression (1) with the sign for the deficit. This remains true with any fixed number of $X$ derivatives and mesh derivatives in unit $\|\cdot\|_h$ directions, and up to one parameter derivative. Indeed $q t_i=X+2\pi i+qv_i$, so the phase derivatives cost at most one and the mesh directions change the argument by $O(qh^2)$. The one explicit angular derivative in (1) costs $O(q)$. The gradient is at most quadratic in $\mu$ and its first and second $\mu$ derivatives are $O(q)$ with the same bounds.

Applying (14) to this change as an $r$ term gives an $O(\mu q^6)$ perturbation of the fixed point map, with its derivatives in $X$, mesh and parameters. Contraction persists. The meshes remain bounded in scaled norm with the same external derivative bounds in $X$ and parameters, by differentiated contraction. All simple critical configurations are covered. In affine angle for the perturbed curve the gap estimate gives gaps $h+O(h^3)$ with uniform constants since the curves remain bounded in $C^7$ with uniformly positive curvature. Its normalized affine-angle change from the original $t$ has derivative $1+O(\mu q^2)$ by the affine speed formula. Thus the same gap bound holds in $t$, giving $\|\Delta v\|_\infty=O(h^3)$ and $\|v\|_\infty=O(h^2)$ upon centering. The original fixed ball can be chosen large enough for these bounds. Conversely its mesh has admissible gaps. Cyclic label shifts correspond exactly to $u\mapsto u+h$. Differentiation in the remaining mean variable tests stationarity as before. The projected Hessian is invertible by contraction and (14), so the scalar second derivative is its Schur complement up to a nonzero coordinate factor. This gives the asserted nondegeneracy correspondence.

**Computing the profile.** Use temporarily the divisor $A$ of the background table in $J_q$. The derivative of the reduced value with respect to $\mu$ receives no contribution from mesh motion by constrained stationarity. At the constrained mesh for $\mu$ it is

$$
 \frac{\pi}{Aq\sin h}
 \sum_i [V(t_i),\Gamma_\mu(t_{i+1})-\Gamma_\mu(t_{i-1})] P_0(t_i,qt_i)
 =2P_*(X)+O(q^{-1}).
 \tag{15}
$$

Indeed the background chord is $2h\Gamma'(t_i)+O(h^3)$, the added chord is $O(\mu)$, $[V,\Gamma']=A/\pi$, and $qv_i=O(q^{-1})$. Thus the phase argument modulo $2\pi$ is $X+O(q^{-1})$. The uniform mesh quadrature of the smooth envelope in the slow argument has error $O(q^{-1})$. All these estimates hold with the indicated external derivatives by the differentiated mesh bounds, including the $O(q^{-1})$ change of the slow angle per unit $X$. Integrate (15) from zero to $\lambda$. Restoring the actual area multiplies the expression for the whole reduced action by $A/A_\lambda=1+o(1)$ independent of $X$, also in the applicable parameter norm. Subtracting its mean removes the background constant. This proves (12).

### 3.2. Prescribing differences of critical values

For any $m\ge1$ consider real trigonometric polynomials of degree at most $m$ and mean zero. Start near $\cos(mX)$, fix the sine coefficient of frequency $m$ at zero, and retain a positive top cosine coefficient. There are $2m-1$ free parameters. The $2m$ critical points near those of $\cos(mX)$ remain simple and exhaust the circle. The map to their values minus the first value (omit the zero entry, initially index by location) has invertible differential. Indeed a variation $H$ in its kernel is constant at all $2m$ critical points, since the motion of a critical point contributes zero to first order. Then $H-c$ is proportional to the derivative of the profile. After multiplication by $e^{imX}$ these two functions are polynomials of degree at most $2m$ in $e^{iX}$ sharing $2m$ distinct roots, with the derivative of full degree. The missing top sine coefficient forces the proportionality constant to vanish, and zero mean forces $H=0$.

The inverse function theorem thus allows arbitrarily close profiles with all critical values distinct. Around one such profile we can use the **increasingly ordered** values minus the least one, excluding the zero, as smooth coordinates $y$ in a small ball in $\mathbb R^{2m-1}$. Sorting here is a fixed permutation followed by a linear change of differences. On a smaller closed ball the critical points and the value gaps are uniformly separated. Use the corresponding profiles independent of $t$ in (11). By (12) the ordered differences of normalized simple actions divided by $2\lambda$ are $y+o(1)$ uniformly and also in $C^1$ for $C^1$ parameter dependence. To see this, use uniform nonvanishing of the phase derivative away from the simple zeros and persistence of one zero near each. At critical points the derivative of the value is just the explicit parameter derivative. This proves convergence without any ordering ambiguity.

### 3.3. Density and passage to compact parameter spaces

Approximate any given family by one smooth in the angular variable by convolution of its radial functions with a smooth periodic approximate identity, followed by normalization. This converges in the required norms since the ranges of the radii and, when used, their parameter derivatives are compact in $C^7$. The smoothed family has the uniform higher angle bounds used in Section 3.1, also after the affine reparametrization by integration and inversion of a positive speed. All approximations can stay in $\mathcal X$ by compactness of the parameter space.

For the cube choose $2m-1\ge d$ and take $y=y_*+\tau(p,0)$ in the coordinate ball for some fixed $\tau>0$. At large even $q>Q$ the divided difference map has derivative within $\tau/2$ in operator norm of this affine embedding. Integration on segments gives lower and upper Lipschitz constants $\tau/2$ and $3\tau/2$. The resulting property persists on a neighborhood in the family space. Indeed at fixed $q$ the compact parameter set, nondegenerate meshes and distinct values give uniform continuation in $C^1$ with no extra simple orbits by Section 1. Taking the union of such neighborhoods proves open density.

For (10), the normalized simple action sets vary by at most a constant times $d_H(\Sigma_*,\Sigma'_*)$ in Hausdorff distance by (W) and the area bound. Within this compact family the distinct values have a positive minimum spacing. For Hausdorff distance less than one third that spacing, matching is in increasing order and subtracting the least value costs at most a factor of two in maximum norm. Otherwise bounded parameter diameter gives (10) by increasing the constant. No uniformity over all families or all chosen periods is claimed.

Finally, fix $\rho>0$ and a compact metric $P$. Choose a finite $\rho/4$-net and use the vector of distances to its points. Points at distance at least $\rho$ differ in one coordinate by at least $\rho/2$. Rescale and translate this vector into a small coordinate ball, increasing $m$ and padding with zeros as needed. Uniform convergence in Section 3.2 separates all such pairs at one sufficiently large even period. This is open in the uniform family topology by compactness of the set of pairs and the same continuation argument. For each $\rho=1/j$ the union of these open neighborhoods is dense. The intersection over $j\ge1$ is residual by the Baire theorem, since the family space is an open subset in the continuous-map chart described above. Part 2 of the window theorem distinguishes all distinct parameters in this intersection. This completes the proof of Theorem 2.

## 4. A residual set of individual tables and a regularity obstruction

Here the topology for genericity is again radial $C^7$ on $\mathcal X$. Directions are in a **fixed polar frame** with the center removed. For $0<\alpha<1$ put $\|v\|_{6,\alpha}=\|v\|_{C^6}+[v^{(6)}]_\alpha$, where the last term is the Hölder seminorm.

**Theorem 3.** There exists a residual set $\mathcal G\subset\mathcal X$ with the following property. For each $r\in\mathcal G$, $\alpha>0$ in the above range and $M<\infty$, there are a neighborhood $U$ of $r$ and a constant $c>0$ such that for any two radii $r_1,r_2\in U$,

$$
 \|r_1-r_2\|_{6,\alpha}\le M\|r_1-r_2\|_\infty
 \quad\Longrightarrow\quad
 d_H(\Sigma_*(r_1),\Sigma_*(r_2))\ge c\|r_1-r_2\|_\infty .
 \tag{16}
$$

Moreover at $r$ every radial velocity of class $C^{6,\alpha}$ of an isospectral path is zero. For this last assertion differentiability of the centered radial path in $C^2$ at the given time is sufficient. It need not be differentiable in the stronger norm. The conclusion also applies after any differentiable choice of determinant-one frame that puts the table in $\mathcal G$ and the resulting radial velocity in $C^{6,\alpha}$. In particular, if such zero velocities occur in a fixed centered frame at a dense set of times for a $C^1$ radial path in $C^2$, that centered path is constant.

There is no contradiction with rotations. The radial velocity of a rotating table involves the angular derivative of its radius, only $C^6$ in general. A path in the problem need not have the extra Hölder regularity or meet the residual set. Estimate (16) excludes bounded relative smoothness of nonzero differences approaching a generic base along an isospectral set, without a universal lower bound over all differences.

### 4.1. Detecting a radial direction by the affine angle

Fix a smooth background radius $r$ in $\mathcal X$, write $\theta$ for the polar angle, and set

$$
 k=r^2+2(r')^2-rr'',\qquad
 \phi(\theta)=2\pi\,\frac{\int_0^\theta k^{1/3}}{\int_0^{2\pi} k^{1/3}} .
$$

This is its normalized affine angle, with primes here taken in $\theta$. For a real $\pi$-periodic radial direction $v$ let

$$
 \psi_v(t)=D\phi[r](v)(\phi^{-1}(t)).
$$

It is $\pi$-periodic and vanishes at zero. The map is continuous from $C^2$ to $C^0$. If $\psi_v$ is constant, then $Dk[v]/k$ is constant by differentiating the normalized speed. For $w=v/r$,

$$
 Dk[v]=2wk+2rr'w'-r^2 w'' .
$$

Subtract half the constant ratio from $w$. The resulting homogeneous equation has only zero solution by the signs at a positive maximum or negative minimum since $k>0$. Thus $\psi_v$ constant forces $v$ to be a multiple of $r$, and $DA[r]v=\int_0^{2\pi}rv\,d\theta$ then detects every nonzero such direction.

Fix $\alpha,M$ and let $\mathcal B$ consist of real $\pi$-periodic $v$ with $\|v\|_\infty=1$ and $\|v\|_{6,\alpha}\le M$. It is compact in $C^6$ by equicontinuity and closedness of the bound. If empty there is nothing to prove. The preceding observation and compactness give finitely many smooth mean-zero $\pi$-periodic functions $g_1,\ldots,g_L$ such that

$$
 |DA[r]v|+\max_l\left|\langle g_l\psi_v\rangle_t\right|\ge c_*>0
 \quad(v\in\mathcal B).
 \tag{17}
$$

Here $\langle\cdot\rangle_t$ denotes angular average. For each nonconstant $\psi_v$ some nonconstant Fourier mode pairs nontrivially, so finitely many tests suffice by a finite subcover. Extra tests may be added.

### 4.2. A perturbation that realizes the tests

Take a profile $P(X)$ of the kind in Section 3.2 with $2m\ge L+1$ simple critical points $X_0,\ldots,X_{2m-1}$ of distinct values. Choose smooth periodic $B_l(X)$ with $B_l'(X_i)=\mathbf 1_{i=l}$, $1\le l\le L$, $0\le i<2m$. Local linear functions times cutoffs on disjoint arcs suffice. In (11) use

$$
 P_0(t,X)=P(X)+\sum_{l=1}^L g_l(t)B_l(X),
 \qquad \lambda=q^{-7-\alpha/2}
 \tag{18}
$$

with $q$ large and even. The mean profile is $P$, so (12) gives exactly $2m$ simple critical configurations, nondegenerate with distinct values, indexed by their limiting phases $X_i$. Here only $C^7$ approximation of one table is needed and $\lambda q^7\to0$. Work first with the unscaled perturbed radius $r_\lambda$.

For use in this section let $T_i$ be the **raw** action $S_q$ of the continued configuration with index $i$. We prove the uniform formula

$$
 \frac{D(T_l-T_0)[r_\lambda]v}{\lambda q}
       =-4A\langle g_l\psi_v\rangle_t+o(1)
 \qquad(1\le l\le L,\ v\in\mathcal B).
 \tag{19}
$$

The derivative is for an additive displacement in the original polar radius. The distinction between fixed polar angle and moving affine angle is essential.

**An auxiliary moving perturbation.** Let $r_s=r+s v$ and vary the background in (11), recomputing affine angle, $A$ and $V$ from $r_s$ and keeping $P_0$ fixed in those coordinates. Denote the resulting polar radius by $r_{s,\mu}$. At $s=0$ its velocity, at fixed $\theta$, is

$$
 \partial_s r_{s,\lambda}\big|_0
 =v+\lambda q\,U_v+O(\lambda),\qquad
 U_v(\theta)=|V(t)|\,\partial_X P_0(t,qt)\,\psi_v(t),
 \quad t=\phi(\theta).
 \tag{20}
$$

The remainder is uniform in sup norm. Indeed $V$ points along the radius, and only differentiation of the fast phase brings a factor $q$.

We bound the variation of raw critical **differences** for this moving family by
$O(q^{-6-\alpha}+\lambda)$ uniformly. Here are details to check regularity and the powers in this step. At fixed mean affine phase $u$ write $Z_{s,\mu}(u)$ for the constrained raw action. Derivatives below involving $s$ are taken at zero. One may first use smooth $v$ with the given bounds and then approximate by angular convolution in $C^6$, with the Hölder norms uniformly bounded. All fixed-period first variations are continuous in that limit.

* At $\mu=0$ the mesh response contributes zero by stationarity at fixed mean. The velocity of the affine parametrization is the polar velocity $v(\theta)e(\theta)$ plus a tangential term $-\Gamma'(t)\psi_v(t)$. For the latter, all components of the background mesh gradient equal $\partial_u Z_{0,0}/q$ by constrained stationarity. Its contribution is smaller than every power of $q^{-1}$ by Section 3.1 at the smooth background. The polar term is the sum
$$
 \sum_i [v(\theta_i)e(\theta_i),\Gamma(t_{i+1})-\Gamma(t_{i-1})],
 \qquad \theta_i=\phi^{-1}(t_i).
$$
It is $h$-periodic in $u$ by relabeling, with uniformly bounded $C^{6,\alpha}$ norm. Indeed the background mesh has all the fixed derivative bounds of Section 3.1 and the chord is $O(h)$ also through seven $u$ derivatives, by the gap bounds with derivatives in that section. Composition with $v$ uses only the stated Hölder norm, and $qh=2\pi$. Its oscillation is $O(h^{6+\alpha})$ by bounding the mean-zero sixth derivative over a period by its Hölder seminorm times $h^\alpha$ and integrating six times.
* Uniformly for $0\le\mu\le\lambda$, $\partial_s\partial_\mu Z_{s,\mu}=O(1)$. To verify this with only the indicated norms of $v$, the first background variation at fixed affine angle is bounded in $C^5$. Indeed $D\phi[v]$ is bounded in $C^5$ by the speed formula and integration. In (13) the partial $s$ derivatives of $g,r_i$ at fixed mesh are $O(h^4),O(h^5)$. For clarity, the identity
$$
 F(t,d)=\int_0^d\int_0^u [\Gamma'(t+a),\Gamma'(t+u)]\,da\,du
$$
allows one to replace the second vector by $\int_a^u\Gamma''(t+b)\,db$. Rescaling the three integration variables factors out $d^3$. The remaining smooth integral has zero first $d$ derivative at zero for every affine parametrization. Its second-order Taylor remainder, also after one $t$ derivative and a first background variation, uses at most five angular derivatives. This gives exactly the two bounds above, allowing $K$ to vary. For the extra perturbation gradient the same first variation costs $O(\mu q)$ at fixed affine coordinates as in Section 3.1, since the profile is fixed there. By (14) and differentiated contraction the first mesh variation is uniformly bounded in scaled norm. In the unnormalized version of (15) the perturbed chord and its first background variation are $O(h)$, by smooth background bounds, $O(h^2)$ mesh variation and $\mu q=O(h)$. Differentiating the fast argument via mesh motion costs $q\,O(h^2)=O(h)$. The sum of $q$ terms is therefore $O(1)$ as asserted.

Integration in $\mu$ proves the claimed oscillation bound on $\partial_s Z_{s,\lambda}|_0$. At the reduced critical phases this is the full action derivative, since the remaining phase derivative vanishes. Thus on the left side of (20) the raw difference derivative is $O(q^{-6-\alpha}+\lambda)=o(\lambda q)$.

**Returning to fixed polar angle.** At a genuine critical configuration the first variation on any radial displacement $U$ is the same determinant sum as above evaluated at that configuration on the perturbed table. Its operator norm on sup norms is bounded independently of $q$ by the chord estimate. Evaluated on $U_v$ it tends, uniformly in $\mathcal B$, to

$$
 4A\left\langle\partial_X P_0(t,X_i)\psi_v(t)\right\rangle_t .
$$

Indeed $[V,\Gamma']=A/\pi$, each chord has leading term $2h\Gamma'(t_i)$, $qh=2\pi$, and the phase arguments converge uniformly modulo $2\pi$ to $X_i$. The slow factors are uniformly equicontinuous, so mesh averages converge uniformly. At $X_0$ the expression vanishes and at $X_l$ it equals $4A\langle g_l\psi_v\rangle_t$. Subtracting the extra term in (20) proves (19).

### 4.3. Residual set and the two consequences

By (17), (19) and continuity of the area differential, the finite derivative list consisting of area and $T_l-T_0$ has norm bounded below on $\mathcal B$ for all sufficiently large chosen $q$, with a bound allowed to depend on $q$. Perimeter normalization does not spoil this property. For any fixed homothety of ratio $c$, each raw quantity is homogeneous of degree two, so its differential on the same additive radial direction at the scaled radius is multiplied by $c$. We use ambient radial differentials here, without projecting velocities by a normalization map.

For fixed $\alpha,M$ the condition that **some** even period have a finite nondegenerate simple list with distinct actions and that area together with the action differences have differential bounded below on $\mathcal B$ is open. We can use all ordered differences from the least entry, since they linearly determine any pairwise differences. The finite branches continue by Section 1. Their raw values are $C^1$ functions of the radius in a $C^2$ neighborhood by (1) and the implicit function theorem. The derivatives are continuous in that operator norm and $\mathcal B$ is bounded in $C^2$. Density follows from smoothing and (18) at each smooth background. Intersect these open dense sets for integer $M\ge1$ and $\alpha=1/j$, $j\ge2$. The result covers every positive Hölder exponent below one by inclusion with a change of bound.

At a base in this residual set, write $T$ for the finite vector of area and differences given by the corresponding test. For radii sufficiently close to the base its derivative differs from the base differential by less than half the lower bound when applied to $\mathcal B$. Integrate along a straight segment in the ambient radial space, which need not have constant perimeter along its interior. For a nonzero difference as in (16), dividing by its sup norm puts its direction in $\mathcal B$. Hence the difference of the $T$ vectors bounds that sup norm from below up to a positive factor. At the normalized endpoints it is bounded above by a constant times the truncated spectral distance by (W) and the positive spacing argument of Section 3.3. This proves (16).

Finally, along an isospectral path through the base, $T$ has zero derivative by Section 1. A nonzero $C^{6,\alpha}$ radial velocity divided by its sup norm belongs to one of the test sets, contradicting the derivative bound. This proves the velocity assertion.

## Scope and sources

* [Physics Commons PC-13457](https://openrsi.foundation/openrsi-physics/commons/p/PC-013457/) specifies an unmarked set, affine perimeter one, and no prescribed impacts. The window theorem concerns this entire local class. Theorems 1–3 give additional conclusions with the stated restrictions.
* [Nardi, Advances in symplectic billiards, Chapter 4](https://dottorato.math.unipd.it/sites/default/files/tesi_Alessandra_Nardi_def_0.pdf), especially the question on p. 63, Definitions 4.2.1 and 4.3.3, and Theorem 4.3.5. The path principle is standard there. The theorem imposes the special maximizing points. Section 2.4 above verifies that the present finite charts actually violate that condition.
* Baracco, Bernardi and Nardi, [J. Modern Dynamics 22 (2026), 469–488](https://www.aimsciences.org/article/doi/10.3934/jmd.2026012), DOI 10.3934/jmd.2026012, and [arXiv v4](https://arxiv.org/pdf/2410.12644v4) treat axial symmetry. The earlier [v1](https://arxiv.org/pdf/2410.12644v1) and [v3](https://arxiv.org/pdf/2410.12644v3) include a central case under even-rational integrability. Those versions and the thesis have different auxiliary hypotheses. The present argument needs neither of them.
* Fierobe, Sorrentino and Vig, [Nonlinearity 38 (2025), 105010](https://art.torvergata.it/bitstream/2108/438683/1/Fierobe_2025_Nonlinearity_38_105010.pdf), DOI 10.1088/1361-6544/ae0c4f, Theorems 1.1 and 1.3 and Appendix C. They give axial rigidity near ellipses and a finite-dimensional constraint in their axial class, using the closure of periodic actions. The gap estimates here reflect the same affine geometry. We use the problem's precise set and separate the complementary windings.
* Albers and Tabachnikov, [Introducing symplectic billiards](https://arxiv.org/pdf/1708.07395), Section 2.5, discuss maximal inscribed polygon areas and their expansion. For a classical analogue of interval separation see Hezari and Zelditch, [One can hear the shape of ellipses of small eccentricity](https://par.nsf.gov/servlets/purl/10558107), Lemma 4.6, for ordinary billiard lengths. Here both ends of the annulus can contribute to bounded action, and the proof of (W) accounts for their exact coincidences.
* Baranzini, Bialy and Sorrentino, [Theorem 4.2](https://arxiv.org/pdf/2509.06915), give a single-value equality criterion for ellipses. Our comparison can involve two nonellipses. Baracco, Bernardi and Gaivão, [Generic properties of planar symplectic billiards](https://arxiv.org/pdf/2607.21223), study generic orbit properties including nondegeneracy. Our residual conclusions concern spectral separation in families and the differential on regular radial directions in a central class.
* The adjacent Physics Commons [issue 8855](https://github.com/OpenRSI-Foundation/physics-commons/issues/8855) by Bo Chen and its [fixed proof](https://github.com/bochencs/pc12152-symplectic-billiard-marked-area-counterexample/blob/23f24e6e169fa5bd49cb815cd76262148308736e/PROOF.md) concern equality of all maximal simple polygon areas for a pair of ovals. This is different from an unmarked-isospectral path. The use of paired harmonics and the importance of separating a background from a fast perturbation are related themes. No result of that construction is assumed here. Theorem 1 is local within a chart, and Sections 3–4 also use nonmaximal critical values.

All the estimates needed for the conclusions are derived above. The finite checks in the accompanying script are supplementary.
