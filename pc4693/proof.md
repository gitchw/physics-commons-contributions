# Two collapsing cycles and instability in joint $C^3$

## 1. Question and quantifiers

Consider a compact control rectangle $K=[-d,d]^2$, with coordinates $(a,b)$. Work in the space of jointly $C^3$ families on $K\times S^2$, with the usual uniform norm on derivatives through **total** order three in charts. One can take fields extending across the edges, or equivalently use derivatives continuous up to the edges. All distinguished parameters below are interior. The construction also applies inside a larger control domain by restricting to a compact window and using a cutoff for perturbations on a slightly larger window.

We use the equivalence in [PC-4693](https://openrsi.foundation/openrsi-physics/commons/p/PC-004693/). A homeomorphism $h$ between control neighborhoods takes the distinguished value $p$ to $q$. Each $H_u$ maps the sphere homeomorphically, taking trajectories at $u$ onto trajectories at $h(u)$ in their time orientation. Both the total map $(u,x)\mapsto (h(u),H_u(x))$ and its inverse must be continuous at the prescribed central marks, including equilibria, limit cycles, separatrices and the specified accumulation boundary. Throughout, a cycle means a nonconstant periodic orbit. No clock is prescribed. For example a positive change of speed keeps the orbits, even if it changes periods.

The bifurcation question concerns the germs **occurring** in a generic family, as in [Filimonov–Ilyashenko, Remark 2](https://arxiv.org/pdf/2410.11465v2). We allow a perturbed family to choose *any* new distinguished value in the window. Say that a germ survives if such a moderately equivalent germ exists. The question about sampling a control fixed independently of the family has different quantifiers. An open set of families having a bad germ somewhere need not have a bad germ at that one control.

**Theorem A.** There is a nonempty open set $\mathcal U$ of two-control families on the whole sphere, with exactly two equilibria per slice, with the following properties.

1. Every $X\in\mathcal U$ has an interior $p$ and arbitrarily small joint $C^3$ perturbations $Y\in\mathcal U$ such that $(X,p)$ is moderately equivalent to **no** $(Y,q)$ in the window. The perturbations can be smooth with a uniform finite bound on the number of periodic orbits per slice (the bound may depend on $Y$). Every such orbit in the chosen perturbations has return multiplicity at most three.
2. The assertion in 1 therefore holds also relative to the subclass with finitely many periodic orbits in each slice. This subclass meets $\mathcal U$. Moreover, the perturbations in 1 can retain a double collapse of periodic orbits at $p$ itself, as defined in §4. See §7 for a fixed-control refinement.
3. On a residual subset of $\mathcal U$ the controls with infinitely many periodic orbits form a nonempty Cantor set. At each of them all the cycles are hyperbolic and accumulate only at one equilibrium. The germs there fail to survive even for weak equivalence, which drops the joint continuity conditions.

In particular, the property that all occurring germs survive sufficiently small perturbations is not dense. The companion [classification](classification.md) gives a necessary and sufficient test for moderate equivalence of all germs in a residual part of this open set. These statements address joint $C^3$ and leave the general classification and higher-regularity stability problem open.

## 2. A window on the sphere

Use the one-point compactification of the complex plane, write $J$ for rotation by $\pi/2$ and start with
$$
\dot z=Jz+f_{a,b}(|z|^2)z,\qquad
f_{a,b}(s)=a+bs+s^2\quad(s\le1).
$$
Join this formula smoothly to $f=1$ for $s\ge 2$ by a convex cutoff. Take $0<d<1/16$. In the chart $w=1/z$ near infinity the field is $\dot w=(-1-i)w$. Both zeros have invertible linearization, even at $a=0$. In a sufficiently small full joint $C^3$ neighborhood they continue uniquely, by the implicit function theorem and compactness. The complement of fixed small disks stays free of zeros.

Here and below take coordinates depending continuously on the field. First return the two moving zeros to $0,\infty$ by local translations cut off in disjoint disks. Near zero also reduce the real linearization $A$ to $\alpha I+\omega J$, with $\alpha=\operatorname{tr}(A)/2$ and $\omega=(\det A-\alpha^2)^{1/2}>0$. Use the basis $e_1,(A-\alpha I)e_1/\omega$, close to the original one, and cut off this near-identity linear change in the disk. These changes are smooth for smooth input. For $C^3$ input only continuous dependence of their spatial jets and $C^1$ dependence of $\alpha$ on the controls will be needed.

In the resulting coordinates the angular speed is strictly positive, uniformly bounded above and away from zero. This follows by $C^1$ closeness on the compact middle annulus and the estimate $|\Delta X(z)|\le\|\mathrm D\Delta X\|_\infty|z|$ at a fixed zero, with angle reversed in the $w$ chart. The radius increases strictly towards infinity near the outer pole uniformly, since the radial component in the $w$ chart is strictly contracting. Every trajectory off the poles therefore makes a full turn forwards and backwards in bounded time. The increasing return homeomorphism $P$ of a ray compactifies by fixing both endpoints. Periodic orbits correspond exactly to interior fixed points, since increasing interval maps have no longer periodic orbits. All cycles are bounded away from the outer pole. These statements hold without radial symmetry.

Shrink the neighborhood so $\partial_a\alpha>1/2$ and the signs at $a=\pm d$ are opposite. Thus $\alpha=0$ is a graph $a=A_X(b)$ in the interior in the $a$ direction. It varies continuously in the uniform norm.

## 3. The signed section and the cubic coefficient

Here $r$ is signed distance along a line near zero. For $e=e(\theta)=(\cos\theta,\sin\theta)$ set
$$
B=e\cdot X(re),\qquad C=Je\cdot X(re),\qquad
\frac{dr}{d\theta}=\frac{B}{C/r}.
$$
At zero $C/r$ extends with value $\omega$. The right hand side is $C^3$ in $r$, continuously with respect to the field, angle and controls through those three radial derivatives. Indeed $g=C/r=\int_0^1 C'(tr)\,dt$ is $C^2$, and for $r\ne0$,
$$
r g'''=C'''-3g''\longrightarrow0.
$$
In $(B/g)'''$ the potentially singular term contains $B g'''$, which tends to zero because $B=O(r)$. All other terms extend continuously. The mean value theorem applied to the second derivative proves differentiability at zero. The estimates are uniform locally by continuity of the third derivatives. This cancellation matters at the stated regularity.

The signed full-turn map $P$ is consequently $C^3$ in $r$ with continuously dependent derivatives. In detail, differentiating the scalar equation with right side $F$ gives the successive variational equations with linear part $F_r$ and inhomogeneous terms $0$, $F_{rr}u_1^2$, $F_{rrr}u_1^3+3F_{rr}u_1u_2$ for the three derivatives $u_j$ of the solution. Their initial values are $1,0,0$. Integration on one turn gives the asserted continuity. For smooth input all radial derivatives exist.

Write $D=P-\mathrm{id}$. Its linear coefficient is $\exp(2\pi\alpha/\omega)-1$. On the zero-trace graph the quadratic coefficient vanishes. Indeed the signed map $Q$ to the next intersection with the line (half a turn and sign reversal) satisfies $P=Q\circ Q$ by $(r,\theta+\pi)\equiv(-r,\theta)$, and $Q'(0)=-1$ there. Commutation of $P$ and $Q$ forces the first nonzero nonlinear term of $P-\mathrm{id}$, if present in its Taylor jet, to be odd. At degree $j$ its coefficient $c$ satisfies $(-1)^j c=-c$.

Let $L_X(b)$ be the coefficient of $r^3$ in $D$ on this graph. It depends continuously on $X,b$. For the model it is $2\pi b$, so in a nonempty open neighborhood $\mathcal U$ satisfying the preceding conditions we also have $L_X(-d)<0<L_X(d)$. Write
$$
Z_X=\{(A_X(b),b):L_X(b)=0\}.
$$
This nonempty compact set lies in the interior. For smooth fields at these controls $D(r)=M_X r^5+O(r^6)$, by the same parity argument.

## 4. A topological obstruction

Call a pair $(p,x)$ with $x$ an equilibrium a **double collapse** if there are controls $u_n\to p$ with two distinct nonconstant periodic orbits in the same slice $u_n$, both contained in balls about $x$ of radii tending to zero. We allow $u_n=p$. Periodic orbits here include those in a period annulus. The property is preserved in both directions by moderate equivalence. Compact circular orbits map to compact circular orbits, and joint continuity at $(p,x)$ sends every sequence of points from the shrinking balls to the image equilibrium. The same proof applies to the inverse. Whether $x$ is a local attractor or a local repeller is also invariant, by oriented orbital equivalence of the central slice.

A double collapse must be at the inner equilibrium and at a control in $Z_X$. The outer pole has a uniform contracting disk. At the inner pole two distinct small cycles give **five** distinct zeros of $D$ on the signed section, including zero. Each cycle crosses each ray once, and its opposite-ray crossing is a negative fixed point of the signed map. Rolle's theorem and continuity force $D'(0)=D'''(0)=0$ in the limit.

Conversely every family in $\mathcal U$ has at least one double collapse. On the trace graph, for each sufficiently small $\rho>0$ take the two relatively open subsets of $[-d,d]$ where $D(r)$ takes, respectively, a positive or negative value somewhere in $0<r<\rho$. Both are nonempty by the endpoint signs. If they fail to cover, some slice has $D=0$ on this whole interval. Otherwise connectedness gives a slice with opposite signs at $0<r_1<r_2<\rho$. Vary $a$ by an arbitrarily small amount preserving those signs, giving $D'(0)$ the sign opposite to $D(r_1)$. There are now zeros in both $(0,r_1)$ and $(r_1,r_2)$. Throughout a turn a small initial radius grows by at most a uniform factor, since $|F|\le C_0 |r|$. Let $\rho\downarrow0$, taking the changes in $a$ to zero, and pass to a converging subsequence. This gives a double collapse and hence an interior control, even when the zero set of $L_X$ has intervals.

## 5. Dense perturbations of either sign with finitely many cycles

First approximate in joint $C^3$ by a smooth family. This is ordinary smoothing in finitely many charts with a partition of unity, convolving the coefficient functions of local tangent frames on slightly larger domains. For a closed rectangle one can first extend across a side by a sum of four reflected values at scaled distances $j t$, $j=1,\ldots,4$, with weights satisfying $\sum c_j(-j)^k=1$ for $0\le k\le3$, and do the same at the other sides. The coefficient system is Vandermonde. Work in the coordinates of §2 for this smooth approximation.

If a particular double collapse control $p$ of $X$ is to remain in $Z_Y$, first restore $\alpha(p)=0$ by adding a small scalar linear radial term near the moving zero. Then restore $L(p)=0$ by a small cubic radial term. These corrections can be made in a fixed phase chart centered at the original equilibrium $x$ at $p$. More explicitly, first subtract the constant error in the field value there using a cutoff equal to one near $x$. Then add a multiple of $z-x$ to correct the trace and a multiple of $|T^{-1}(z-x)|^2(z-x)$ to correct the cubic coefficient, where $T$ is the normalizing basis at this one control. All these corrections are independent of the controls in that chart. Their coefficients tend to zero by §3 and the coefficient calculation below. Hence no control derivative of a varying normalizing basis needs to be bounded along the smoothing sequence. Omit the corrections if no control is prescribed.

For a smooth family in its normalized coordinates $y$, adding $c|y|^{j-1}y$ near zero for $j=3$ or $5$ shifts the degree-$j$ return coefficient at trace zero by exactly $2\pi c/\omega$ and leaves all lower coefficients unchanged. Indeed the angular equation is unchanged and the added term in $dr/d\theta$ is $(c/\omega)r^j+O(r^{j+1})$. The unperturbed linear radial equation at trace zero has zero right side. Subtraction of the two equations at order $j$ and integration give the formula.

Fix $\sigma\in\{-1,1\}$. Add
$$
\sigma B_0\, |y|^4 y\,\chi(y/\delta)
$$
with a smooth compactly supported cutoff equal to one near zero. The entire trace graph and its cubic function remain unchanged. Choose the finite constant $B_0>0$ large enough that the new fifth return coefficient has strict sign $\sigma$ everywhere on $Z$, using compactness. **Then** take $\delta$ small. The perturbation in the original charts is $O(B_0\delta^2)$ in joint $C^3$, with constant allowed to depend on the fixed smooth approximation. Indeed it is $\delta^5$ times a fixed profile with a smooth moving argument divided by $\delta$ and smooth coordinate factors. Each derivative costs at most $\delta^{-1}$. Thus at every possible double collapse in the new family the equilibrium repels for $\sigma=1$ and attracts for $\sigma=-1$. This follows from the sign on a punctured positive ray and bounded radial distortion during one turn.

We detail how to ensure finite multiplicity of periodic orbits, including those away from the equilibrium. At every control at least one of $D'(0),D'''(0),D^{(5)}(0)$ is nonzero. By compactness, on a common small signed interval around zero, for each control one of these derivatives stays nonzero throughout the interval. This persists under sufficiently small smooth perturbations in $C^5$. Rolle's theorem bounds the number of zeros on that interval by five, counting multiplicities. The signed roots of one small cycle have equal multiplicities, since the half-return is a smooth diffeomorphism commuting with $P$. Taking a smaller positive radius ensures both roots lie in that interval. Thus each such cycle has multiplicity at most two. In the outer collar there are no cycles.

**Section perturbation.** On any remaining compact interval of positive radii, take a short angular sector just after the section, away from the poles. For a smooth family use as coordinates the initial radius $r$ on the ray and angle along the original trajectory. In these coordinates the original equation is $dr/d\theta=0$. One can insert the change
$$
\psi_t(r)=r+\eta(r)\sum_{j=0}^3 t_j r^j
$$
with $\eta=1$ on the interval and supported in a slightly larger compact interval. In fact interpolate from the identity to $\psi_t$ with a smooth increasing step in angle, constant near both ends, and use its angular derivative composed with its inverse as the new right side. Keep the original positive angular speed. This gives a smooth perturbation tending to zero in every fixed smooth norm as $t\to0$, supported away from both poles. It has return map $P\circ\psi_t$, depending on the controls through $P$ and the sector charts. One can keep the same coordinates around the equilibria.

A fixed point of order at least four on the interval requires that the polynomial $\sum t_j r^j$ agree through order three with $P^{-1}(r)-r$ at that radius. This is because applying a smooth diffeomorphism to the two sides preserves order of contact. Thus $t\in\mathbb R^4$ would be the coefficient vector of a specified cubic Taylor polynomial depending smoothly on only $(a,b,r)$. This image has four-dimensional measure zero. On compact boxes the map is Lipschitz, so subdivision at scale $\epsilon$ covers its image by $O(\epsilon^{-3})$ balls of radius $O(\epsilon)$. We can therefore avoid it with arbitrarily small $t$. Choose the interval overlapping the inner and outer collars, and the perturbation small enough to preserve the collar conclusions. There is a uniform bound on the number of roots on the compact middle interval too. At each point some derivative of order zero through three is nonzero on a product neighborhood. A finite cover and Rolle's theorem suffice. This completes the finite-cycle construction.

Now choose $p$ by §4 and choose the sign for which the type at every possible image conflicts with the type at $p$. An equilibrium surrounded by arbitrarily small periodic orbits is neither attracting nor repelling, so either sign works in that case. This proves the instability and finiteness assertions of parts 1 and 2 of Theorem A. In the prescribed-control variant the perturbed slice still has zero trace and zero cubic coefficient there, irrespective of where an equivalence might try to send $p$.

## 6. What occurs residually in this window

The following properties hold together on a countable intersection of open dense subsets of $\mathcal U$. We use the Baire property of the joint $C^3$ space. Conditions quantified over compact controls and closed radial intervals below are open whenever their failure is given by a closed incidence condition, by subsequence compactness.

### 6.1. The cubic zero set

Smooth approximations can be chosen with finitely many simple zeros of $L$ by adding a small constant to $L$. In the normalized smooth family this is realized with the cubic correction $c=\omega\,\mathrm{constant}/(2\pi)$ near zero. Regular values of a smooth real function on an interval are dense. Indeed intervals of mesh $h$ meeting its critical set have image lengths bounded by $h$ times the modulus of continuity of its derivative at scale $h$, so the critical values have measure zero.

For each integer $n\ge1$ require that within distance $1/n$ of every zero in the $b$ coordinate there be three increasing arguments with strictly alternating signs of $L$. This is open since strict witnesses persist and any sequence of new zeros has limit points among the old zeros. It is dense. Start with the smooth simple-zero approximation. About each zero choose disjoint intervals of diameter less than $1/n$ with $|L|$ as small as desired. By a smooth additive change $f(b)$ supported there with arbitrarily small sup norm, prescribe three alternating signs in each interval, for instance by bumps at three distinct points. All new zeros are in these intervals. To implement the change, add
$$
\frac{\omega(a,b)}{2\pi} f(b)|y|^2y\,\chi(y/\delta).
$$
The joint norm is bounded by $C(\|f\|_\infty+\delta\|f\|_{C^3})$ for $0<\delta<1$, by the product rule. A derivative falling on $f$ leaves one more power of $\delta$ in the radial factor. First choose the amplitude and then the radius. This does not differentiate a merely continuous $L$.

In the intersection over $n$, no zero is isolated, since two distinct zeros lie between the three witnesses. There is no interval of zeros either. Thus $Z_X$ is a nonempty compact perfect totally disconnected set on the trace graph, a Cantor set.

### 6.2. Cycles away from zero

On each compact radial band $[1/m,m]$ require that no root have its first three radial derivatives of displacement all zero. This condition is open in joint $C^3$ by ordinary ODE dependence away from the poles. It is dense by smoothing and the section perturbation in §5. Also require no multiple root on the band at any control in $Z_X$. This is open by the same compactness argument. For density start with the smooth simple-zero approximation of §6.1. There are only finitely many controls in $Z_X$. At each, matching the value and first derivative of $P^{-1}-\mathrm{id}$ imposes two independent conditions on $t$. Solving for $t_0,t_1$ leaves the three variables $r,t_2,t_3$. Their smooth images have measure zero in four dimensions by the same covering argument on bounded boxes. The sector perturbation leaves $Z_X$ unchanged. These requirements for all $m$ imply that all cycles are isolated, with no interior accumulation on the section, and all are hyperbolic at controls in $Z_X$.

### 6.3. Cycles accumulating at the equilibrium

For every $n$ require that each control in $Z_X$ have a hyperbolic cycle meeting the positive section at $0<r<1/n$. Simplicity gives persistence at nearby controls and fields, and compactness of $Z_X$ gives openness as in §6.1. For density start with a smooth approximation. Choose a smooth function $\nu$ supported in $(1,2)$ with a simple zero in that interval. Add the radial field
$$
\delta^4 \nu(|y|/\delta)\frac{y}{|y|}
$$
extended by zero near zero. Its joint $C^3$ cost is $O(\delta)$, and $Z_X$ is unchanged. Uniformly at the old controls in $Z_X$, writing $r=\delta s$ for $1\le s\le2$, the new displacement satisfies
$$
\delta^{-4}D_{\rm new}(\delta s)=\frac{2\pi}{\omega}\nu(s)+O(\delta)
\quad\text{in } C^1_s .
$$
Here the old displacement is $O(\delta^5)$ in $C^1_s$ by §3 and smoothness. To check the change, the scaled old equation for $s$ has right side of size $O(\delta)$ in $C^2_s$ on a larger compact band, since the trace is zero. The added right side is $\delta^3(\nu(s)/\omega+O(\delta))$ in $C^1_s$. Both solution maps are the identity plus $O(\delta)$ in $C^1_s$ for a turn. In the difference of their integral equations the old right side contributes at most $O(\delta)$ times the $C^1_s$ difference of the maps, by the $C^2_s$ bound. Absorbing this term first gives difference $O(\delta^3)$, then integration gives $2\pi\delta^3\nu(s)/\omega+O(\delta^4)$. Multiplying back by $\delta$ proves the display. The simple zero now gives the required hyperbolic orbit for all controls in $Z_X$ at once.

Outside $Z_X$ the linear or cubic term prevents accumulation at zero. Combining §§6.1–6.3 with the outer collar proves part 3. In fact the property of having infinitely many circular orbits at the base already rules out weak equivalence to any slice of the dense finite-cycle approximations. The residual assertion uses the unrestricted space. It is separate from the relative finite-cycle assertion of §5.

## 7. Keeping the bifurcation at a prescribed control

Fix an interior $p=(a_*,b_*)$ and work in $\mathcal H_p=\{X\in\mathcal U:p\in Z_X\}$ whenever nonempty. This is a relatively closed subspace of $\mathcal U$ and is Baire. For instance the model belongs to $\mathcal H_{(0,0)}$. We record two consequences.

**The perturbation can keep the double collapse.** After the prescribed corrections in §5 one can make $b_*$ a simple zero of the smooth cubic function before choosing the fifth coefficient. Add $\epsilon(b-b_*)$ to $L$ by the cubic correction of §6.1, with $\epsilon$ arbitrarily small. In fact we can make all its zeros simple. The quotient $L(b)/(b-b_*)$ extends smoothly, so choose $-\epsilon$ a regular value of the quotient different from its value at $b_*$. This leaves $p$ in $Z$.

For the resulting family with definite fifth sign at $p$, fix successively smaller $r_2>0$ where $D_p(r_2)$ has that sign. On the trace graph arbitrarily near $p$, choose $b$ where $L$ has the opposite sign but $D(r_2)$ keeps its sign. Then some $0<r_1<r_2$ has displacement of the opposite sign to $D(r_2)$. Apply the small transverse change of $a$ from §4, choosing all control distances to $p$ to tend to zero. This proves double collapse at $p$ in the perturbation. The sector change preserves all these local jets and the argument. Thus loss of the moderate class in Theorem A occurs even when a double collapse persists at its original location.

**Relative genericity at $p$.** The residual conclusion of §6 also holds within $\mathcal H_p$. Smooth families in this space are dense by the fixed-chart corrections in §5, which used only $p\in Z_X$. Use the quotient construction above in place of a constant shift in §6.1. Put the three sign witnesses away from $b_*$, taking bumps with supports avoiding $b_*$ even within the interval containing it. The changes in §§6.2–6.3 preserve $Z$. All openness arguments restrict to this subspace, proving the assertion. In particular the germ at this specified degeneracy is residually unstable even allowing recentering in the entire window. This does not assert residual instability at a control chosen in advance in the unrestricted space.

As a concrete check at $p=(0,0)$, the model has two cycles at $a=2t^2$, $b=-3t$ with squared radii $t,2t$ for $t>0$ small. The central equilibrium repels. Changing $s^2$ in §2 to $s^2(1-2\chi_0(s/\delta^2))$ with $\chi_0=1$ near zero and supported in $[0,1)$ on the positive half-line reverses its type at joint $C^3$ cost $O(\delta^2)$. The only zero of the cubic coefficient on the trace graph is still $b=0$. Two shrinking cycles now occur for $a=-2t^2$, $b=3t$ when $t$ is sufficiently small compared with $\delta^2$. An additional cycle can occur in the cutoff region. Only the two inner cycles are used in the test. The neighborhood and density proofs above are needed to cover general perturbations of the model.

**For comparison, fix $p$ without imposing degeneracy.** In $\mathcal U$ the families whose $p$-slice has hyperbolic equilibria and only hyperbolic cycles are open and dense. Indeed smooth first and use a small linear radial perturbation to make $\alpha(p)\ne0$. This excludes cycles in a uniform inner collar for nearby controls and fields by §3. Use the compact middle band perturbation of §5 with the two-equation avoidance in §6.2 at the single control $p$. The outer collar excludes all remaining cycles. Openness follows from simple-root persistence, compactness off the collars, and persistence of both collars. For these families, on a small control disk about $p$ and for all small perturbations, each central cycle has a unique continuation, with no other cycles. The signs are unchanged, so [Theorem B](classification.md) applies over the identity with no turn counts to compare. These fixed-control germs are stable. They illustrate why selecting the bifurcation value as part of the problem matters.
