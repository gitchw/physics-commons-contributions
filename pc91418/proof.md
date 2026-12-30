# Certified amplitudes of homogeneous convex rockers

## 1. Results and relation to the problem

Write $\sigma(b)=b/\sqrt{1+b^2}$. The physical coordinates and periods use the units of [Physics Commons PC-91418](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91418). A working interval is open at its outer end.

**Theorem 1 (all heights).** For every $a>0$ there is a number $B(a)\in(0,\sqrt{6}]$ with
$$
 S_*(a)=\sigma(B(a)).
$$
The following characterization gives terminating certified approximation to arbitrary accuracy.

* For a positive rational $b$, search for a polygonal continuation certificate as in §5. It exists **exactly** when $b<B(a)$.
* Independently, search for a finite exclusion certificate as in §4. It exists **exactly** when $b>B(a)$.

Thus one can compute arbitrarily tight bounds for every positive rational $a$. The same algorithms work with an approximation oracle for a positive real $a$, and $B$ is continuous. Section 6 gives the schedule. No decision about exact equality of computable real numbers is needed.

**Theorem 2 (an explicit chord regime).** For every $0.848\le a\le0.852$, solve the two chord equations $M=N=0$ of (5) below in
$$
 2.31\le b\le2.33,\qquad 0\le e\le 0.1.
$$
There is exactly one solution. Its $b$ equals $B(a)$ and its $e$ is strictly positive. The optimal lamina is the prescribed arc closed by a horizontal chord. This is the only optimal shape in the specified centroidal equilibrium frame. In particular,
$$
 \sigma(2.32043)<S_*(17/20)<\sigma(2.32044).
$$
Theorem 2 uses verified interval inequalities. Theorem 1 is independent of these calculations.

Patrick Glaschke [1] derived the inverse rolling equations for a given height and inertia. Xinglang Zhang and Zhiqing Cui [2] posed the uniform convex problem. Their note gives the equal-scale result, a sharp universal bound and large-height limit, and a chord solution for all sufficiently small heights without an explicit range. I use their horizontal normalization and the horizontal slices also used in their small-height argument. My additions are a closed feasibility test, a proof that shortening releases enough freedom to correct **both** moments even at infinite inertia, two complete finite certificate searches, and the quantified interval in Theorem 2. That interval makes no claim about where the small-height branch ends or whether it connects to this interval.

## 2. Mechanics and horizontal sections

Put the centroid at the origin at equilibrium, with $y$ upwards. The symmetric kinetic coordinate makes the energy per mass $\dot s^2/2+h$. For $v=h-a$ the time to equilibrium from $v=E$ is
$$
 2^{-1/2}\int_0^E \frac{s'(v)}{\sqrt{E-v}}\,dv=\pi/2,
$$
where $s(v)$ denotes the positive inverse branch. Multiply by $(U-E)^{-1/2}$ and integrate from zero to $U$. Interchanging the nonnegative integrals gives the inner beta integral $\pi$, hence $s(U)=\sqrt{2U}$. Conversely $h=a+s^2/2$ gives $\ddot s=-s$. With $h_\phi=s\,ds/d\phi$, the kinetic identity in the question gives
$$
 (1-s^2)(ds/d\phi)^2=\Theta+h^2,\qquad
 w=\frac{s}{\sqrt{1-s^2}},\qquad h=a+\frac{w^2}{2(1+w^2)}. \tag{1}
$$
In particular $s<1$. The support normal is $(\sin\phi,-\cos\phi)$ and the contact is $h$ times this normal plus $h_\phi$ times its angular derivative. Its curvature radius is positive since $h_\phi=w\sqrt{\Theta+h^2}$ increases. The minimum is nondegenerate. The normal force per mass is $1+\ddot h=1+\dot s^2-s^2>0$ on each allowed motion. No fixed coefficient of friction is imposed.

Set $e=1/\Theta$ and $X=\sqrt e\,x$ for a physical plate. The change of variables has constant Jacobian. In the scaled body the required **area** integrals (over either half by reflection) are
$$
 \int y\,dX\,dy=0,\qquad \int(X^2+e y^2-1)\,dX\,dy=0. \tag{2}
$$
We extend the formulas to $e=0$ as a limit only. Define
$$
\begin{aligned}
 d&=\sqrt{1+eh^2}, &g&=(1+w^2)^{-2}/d,& A&=\int_0^w g(v)\,dv,\\
 z&=\sqrt e\,A,& c&=\cos z,& p&=A\,\mathrm{sinc}(z),\\
 X&=wdc+ehp,&Y&=wdp-hc,& Q&=d+\frac{eh}{d(1+w^2)} .
\end{aligned} \tag{3}
$$
Here $\mathrm{sinc}(z)=\sin(z)/z$ with value one at zero. Equation (1) gives $\phi=z$ for $e>0$ and the contact formulas in (3). At $e=0$ they give $X=w$, $Y=-a+(w/2)\arctan w$. Differentiation in $w$ gives
$$
 c'=-epg,\quad p'=cg,\quad X'=Qc,\quad Y'=Qp,\quad
 X^2+eY^2=w^2+e(1+w^2)h^2. \tag{4}
$$

For a physical working arc, $z<\pi$ in its interior by reflection and periodicity of the support function. Otherwise the two angles equally spaced about $\pi$ would have equal support despite strict increase. Also $X\ge0$, since reflection of a negative abscissa would improve the support. At a positive limiting endpoint $b$, equality $z(b)=\pi$ is impossible as (3) then gives $X(b)=-bd(b)<0$. These restrictions pass to the limit of contacts in the closed body.

Use $L=X(b)$, $Y_b=Y(b)$, with analogous subscripts on other functions. For $z_b<\pi$ and $L\ge0$, $X(w)>0$ on $0<w<b$ because $c$ changes sign at most once, from positive to negative. Also $p>0$ on $0<w\le b$, including at $e=0$. Thus $Y$ increases from $-a$ to $Y_b$. The prescribed right half-width $r(Y(w))=X(w)$ has
$$
 \frac{dr}{dy}=\frac{c}{p},\qquad \frac{d}{dw}\frac{c}{p}=-\frac{g}{p^2}<0 .
$$
This graph in height stays strictly concave even after a vertical tangent in the usual drawing of the lower outline. For a true plate the two supporting contacts fix each such horizontal section exactly. A larger width at its height would violate the support inequality because the horizontal normal component is positive. At the bottom use unique contact, or the limiting widths.

A symmetric compact convex completion has a continuous nonnegative concave half-width on its full height interval. Interior continuity follows by concavity, and at the endpoints the chord inequality and closedness give the two opposite bounds on the one-sided limit. Conversely such a width defines a convex region. Any concave continuation with starting slope at most $c_b/p_b$ preserves the strict supporting contacts at all interior working angles. Indeed every interior tangent strictly separates the rest of the prescribed graph and stays strictly above the continuation in half-width. The bottom is unique. In physical coordinates the analytic contacts then give the required smooth support and positive curvature throughout the open arc.

## 3. The closed model

Some useful bounds require only the area moments and convexity. Write $T$ for the top and $D$ for the maximum absolute scaled abscissa. In normalized height $v=(y+a)/(T+a)$ the slice density is concave and nonnegative, so its ratio to $1-v$ is nondecreasing. Its mean of $v$ is at least $1/3$, the mean under density proportional to $1-v$. This follows from nonnegative covariance of increasing functions, by integrating paired differences. Thus $T\le 2a$. Apply the same argument to the lengths of vertical slices on the right half, with $v=X/D$ and test function $v^2$, to get $\mathbb E X^2\ge D^2/6$. By (2), $D\le\sqrt6$.

The copy of the body scaled by $1/6$ about its bottom point lies inside the body and below $y=-a/2$ up to equality. Its area fraction is $1/36$, hence $\mathbb E y^2\ge a^2/144$ and $e\le144/a^2$. Finally (4) gives
$$
 6\ge L^2\ge b^2+e\big((1+b^2)h_b^2-4a^2\big).
$$
If $b^2>6$ the coefficient is positive, which is impossible. Thus every interior endpoint has $b\le\sqrt6$, and so does the limit. The sharper strict bound at fixed height in [2] is not needed here.

For $a,b>0$ call the following a **closed completion**. Choose $0\le e\le144/a^2$ with $z_b\le\pi$ and $0\le L\le\sqrt6$. These conditions already imply $z_b<\pi$. Use the prescribed width up to $Y_b$, then allow a further height $\ell\in[0,3a]$ with $T=Y_b+\ell\le2a$. For $\ell=0$ close by a chord. For $\ell>0$ choose a continuous concave $R(t)\in[0,3]$ on $0\le t\le1$, giving the right half-width at $y=Y_b+\ell t$, with
$$
 R(0)=L,\qquad p_b(R(t)-L)\le\ell c_b t .
$$
The loose bound 3 is convenient. The sharper bound $\sqrt6$ follows from the moments. Define the two residuals of the portion below the chord by
$$
 M=\int_0^b X Y Qp\,dw,\qquad
 N=\int_0^b X\left(\frac{X^2}{3}+eY^2-1\right)Qp\,dw . \tag{5}
$$
Require
$$
 \mathcal F=(M,N)+\ell\int_0^1
       \left(yR,\ R^3/3+(ey^2-1)R\right)dt=(0,0). \tag{6}
$$
The second term is zero for a chord. This is exactly integration of (2) over horizontal half-sections. In particular $X^2/3$ here is a slice average. The unaveraged $X^2$ enters a **variation** of the width below.

Every true endpoint gives such a completion. Every closed completion with $e>0$ gives a physical plate by $x=X/\sqrt e$, with positive area already supplied by the prescribed arc. Its true centroid and inertia are the ones used in (1). At $e=0$ we still have a well-defined convex region and the two residuals, but no finite plate has been inferred. Restriction to any shorter endpoint preserves a closed completion, by the same concavity and the width and height bounds.

## 4. Upper certificates and compactness

For a positive integer $n$ replace $R$ by its polygonal interpolant $P$ at $i/n$, with nodes $r_0=L,r_1,\ldots,r_n$ in $[0,3]$. Retain all the scalar restrictions in §3 and require
$$
 2r_i\ge r_{i-1}+r_{i+1}\quad(1\le i<n),\qquad
 n p_b(r_1-L)\le \ell c_b . \tag{7}
$$
For a chord one may use all nodes equal to $L$. Let $\mathcal F_P$ be (6) evaluated with $P$. Instead of exact zeros impose
$$
 |\mathcal F_{P,1}|\le \frac{6\ell}{n}\,2a,\qquad
 |\mathcal F_{P,2}|\le \frac{6\ell}{n}(10+4ea^2). \tag{8}
$$
Indeed the total variation of a nonnegative concave function bounded by 3 is at most 6. On each mesh interval the interpolation error is bounded by the variation there, giving integrated absolute error at most $6/n$. The two constants multiplying it bound the absolute width derivatives in (6). Thus every closed completion passes every mesh.

**Limit argument.** Suppose there are feasible mesh points along $n\to\infty$. Even $a,b$ may vary with the mesh and tend to positive limits. Take a subsequence on which $e,\ell$ converge. The continuous contact data pass to the limit, with $z_b<\pi$ by (3). If $\ell\to0$, bounded cap integrands give the two chord equations. Otherwise the bounded concave polygons have a locally uniformly converging subsequence in $(0,1)$ by interior slope bounds and a diagonal argument. For example, on $[\epsilon,1-\epsilon]$ the absolute slopes are bounded by $3/\epsilon$. Inequality (7) and concavity give
$$
 (1-t)L\le P(t)\le L+\ell c_b t/p_b .
$$
Since the limiting $p_b$ is positive, the limit extends at zero with the exact width $L$ and the required supporting slope. At one take the one-sided limit, which exists by boundedness and concavity. A possible change of the last point has no effect on the integrals. Bounded convergence in (8) now gives (6). This proves equivalence between a closed completion and passage of arbitrarily fine meshes. It also proves closedness under limits of positive $a,b$ by sampling the corresponding completions on increasing meshes.

**Finite exclusion test.** A certificate for a given $b$ is one $n$ and a finite cover of the bounded box for $(e,\ell,r_1,\ldots,r_n)$ on which at least one required inequality per box is strictly violated. Use dyadic subdivisions of the original intervals and outward enclosures. The formulas are continuous on the full box, without dividing by $p_b$ in (7). For implementation one may replace $z_b\le\pi$ by $z_b^2\le10$ and $p_b\ge0$ together, since $\pi<\sqrt{10}<2\pi$ and $p_b>0$ at $e=0$. If no completion exists, some finite mesh is infeasible. At that mesh the maximum of the signed violations has a positive minimum by compactness. Therefore subdivision and increasing arithmetic precision eventually give this finite certificate. Conversely (7)–(8) protect all true completions against exclusion.

## 5. Lower certificates and the infinite-inertia limit

Here we prove that **any** closed completion through $b_0>b>0$ gives a finite certificate for $b$, even when its parameter is $e=0$. We keep the original body and shorten its required working interval. This distinction supplies two independent shape variations at no cost to the retained contacts.

### A finite test

Choose rational $e>0$, $\ell>0$, an integer $n\ge1$ and rational affine functions
$$
 r_i(u,v)=\alpha_i+\beta_i u+\gamma_i v,\qquad 1\le i\le n,\quad -1\le u,v\le1.
$$
Keep $r_0=L$ from the exact arc at $a,b,e$. Require $z_b<\pi$, $L>0$ and, at the four corners of the parameter square, strict positivity of all nodes and strict versions of (7). These affine tests apply throughout the square. No a priori width or height cutoffs are needed for this inner test. Evaluate the **exact** residuals $(F_1,F_2)=\mathcal F_P$ of the resulting polygons.

1. At each $v=\pm1$ require $F_1(-1,v)<0<F_1(1,v)$.
2. Put $u(v)=-(F_1(1,v)+F_1(-1,v))/(F_1(1,v)-F_1(-1,v))$. Require $F_2(u(-1),-1)<0<F_2(u(1),1)$.

Since $F_1$ is affine in the pair $(u,v)$, $u(v)$ is well-defined and continuous for all $v$ in the interval, lies strictly inside $(-1,1)$ and centers the body. The intermediate value theorem for $F_2$ on this path gives exact inertia. This yields an actual uniform plate. All tests are strict and hence verifiable by finite enclosures whenever true. With the same rational data they also persist for slightly larger $b$ by continuity of (3)–(6). Thus success puts $b$ strictly below the supremum.

### Why two corrections always exist

Use the closed completion at $b_0$, including its parameter $e$, and consider its portion above $Y_b$. Its height $\ell$ is positive. On the open height interval traced by $b<w<b_0$ its width is smooth, positive and has strictly negative second derivative. Vary this width by a smooth function $\psi$ compactly supported there. The derivative of (6) in this direction, in the unscaled height coordinate, is
$$
 \int \psi(y)\big(y,\ r(y)^2+ey^2-1\big)\,dy. \tag{9}
$$
On the released arc the two components of the weight are
$$
 Y(w),\qquad H(w)=w^2+e(1+w^2)h^2-1 .
$$
They are linearly independent on **every** open subinterval. Both are real analytic on the real $w$ axis by (3), with the positive square root and the removable limit at $e=0$. A constant linear relation would extend to all real $w$. But $A$ stays bounded, $Y=O(1+|w|)$, and $H/w^2\to1+e(a+1/2)^2>0$ at positive infinity. Finally $Y(0)=-a$. This argument analytically continues only formulas, without assuming a plate can roll through those angles.

Consequently two point values span the plane. Narrow nonnegative smooth bumps of unit integral around the two heights give independent vectors in (9), by continuity. Take linear combinations of these bumps so their response vectors are the two coordinate vectors. With changes $\rho(u\psi_1+v\psi_2)$ for a sufficiently small fixed $\rho>0$, all widths remain nonnegative and concave, since on the union of the compact supports the original width and the magnitude of its negative second derivative have positive lower bounds. Outside these supports nothing changed. The first residual is exactly $\rho u$ and the second is $\rho v+O(\rho^2)$ uniformly on the square by the cubic formula (6). In particular the strict moment tests hold, with the second sign even uniform over each of the two faces $v=\pm1$.

### Making the certificate strict, polygonal and rational

Work in $t=(y-Y_b)/\ell$. All perturbed widths equal the original near the join and top. Let $m=\ell c_b/p_b$. The endpoint secant has slope strictly less than $m$ because the width has a strictly curved initial interval, so $L+m>0$ even if the top width is zero. Hence for small $\delta>0$ the function
$$
 J(t)=L+(m-\delta)t-\delta t^2
$$
is positive on $[0,1]$, strictly concave and has a strict join. Mix the whole family with the same small positive fraction of $J$. This keeps the starting value and gives strict concavity and positive widths everywhere, as well as a strict join. The strict moment signs persist by uniform continuity. Polygonal interpolation at sufficiently many equally spaced nodes preserves these strict shape inequalities and converges uniformly for the entire family, as it is affine in $(u,v)$ with continuous coefficient functions. The signs therefore persist for a **finite** number of nodes.

Now there are only finitely many strict continuous tests. Perturb $\ell$ and the affine coefficients to rationals and perturb $e$ to a **positive** rational, recomputing the arc, its integrals and $r_0=L$ with the new $e$. All strict tests survive. This proves the asserted existence and handles even a plate limit that cannot itself be attained at finite inertia. Merely discretizing (6) with small residuals would not justify this step.

## 6. Termination, real heights and evaluation details

For completeness, positive amplitudes exist for every $a>0$. Here is the short-arc argument of [2, §10] in the present notation. For small $b,e>0$ extend the lower graph at its endpoint by its tangent out to $X=D\in[2,3]$. On $u=X/D$ denote this graph by $f$ and put $V=f(1)$. Uniformly in $D$, $f\to-a$ as $(b,e)\to(0,0)$ since the endpoint slope $p_b/c_b\to0$. Use the roof $U=V+C(1-u)$, with the positive solution near $3a$ of
$$
 V^2+VC+C^2/3=\int_0^1 f^2\,du .
$$
It depends continuously on the data since the limiting derivative in $C$ is $a>0$. The reflected plate is convex and centered. The second residual divided by $D$ tends uniformly to
$$
 \int_0^1 (D^2u^2-1)3a(1-u)\,du=\frac{3a}{2}(D^2/6-1).
$$
Its opposite endpoint signs give a true plate for some $D$.

Define $B(a)$ as the largest positive endpoint with a closed completion. Existence follows from positivity, the bound in §3 and closedness in §4. Every physical endpoint is covered, and §5 realizes every strictly shorter positive endpoint. Therefore $S_*(a)=\sigma(B(a))$, including when a maximizing completion has $e=0$. The attainment criterion is existence of **some** maximizing completion with $e>0$.

Here is an explicit schedule. Store initial bounds 0 and 3 for $B$.

1. Enumerate positive rational trials $b<3$ and all finite rational lower data of §5, and separately all triples $(b,n,j)$ for the upper test, where $j$ specifies a uniform subdivision depth in every coordinate. At depth $j$ use all the resulting closed boxes.
2. Interleave these finite tests fairly, for example by increasing total binary description length including an integer working precision and integration subdivision count. At each trial evaluate with that finite precision. If division is unresolved or a strict sign is inconclusive, give no certificate on this trial. A later trial can use greater precision. Raise the lower bound on a successful inner test and lower the upper bound on a successful exclusion.
3. Stop when the difference of the stored bounds is below the requested tolerance (allow extra precision for the final square roots). The map $\sigma$ has derivative at most one. Rationals on either side arbitrarily close to $B$ have certificates by §§4–5, so this search terminates.

For example, evaluate (3) and (5) by interval Riemann sums. On each cell enclose $A$ by the sum over preceding cells plus the current integrand enclosure times the interval from zero to the cell length. Evaluate $c$ and $\mathrm{sinc}$ by their even series in $eA^2$, truncating after terms decrease with the next term bounding the alternating remainder. All arguments on each compact search domain are bounded. Positive square roots use rational bracketing. On polygon segments substitute $t=(i+v)/n$ and integrate polynomials by replacing $v^k$ by $1/(k+1)$ for $0\le v\le1$. These rules converge as boxes and integration cells shrink, using exact rational interval operations with shrinking elementary-function errors, or sufficiently increasing precision. In particular all formulas for outer tests are regular even off the feasible set. This supplies the convergent evaluations used in the compactness argument.

For real $a>0$ one can first obtain positive rational bounds $a_-<a<a_+$ and use $144/a_-^2$ and $3a_+$ as fixed box limits, retaining the actual scalar inequalities. Evaluate the same tests with successively tighter rational enclosures of $a$. Finite strict certificates persist on a neighborhood, including an upper certificate on its fixed enclosing box. Equivalently, §4 gives upper semicontinuity under converging heights and §5 gives lower semicontinuity by its strict witnesses. Thus the characterization extends continuously to every positive real height. This is a computability result with potentially large searches, without an efficiency claim.

## 7. Optimality on an explicit height interval

Throughout this section take $a\in[0.848,0.852]$, $b\in[b_0,b_1]=[2.31,2.33]$. Use the chord residuals (5) and define
$$
 F=N-\tfrac52 M .
$$
Any closed completion through $b$ has $0\le e<1/10$ by §3. Indeed the smallest $b^2$ and the conservative coefficient $(1+b_0^2)h_{b_0}(0.848)^2-4(0.852)^2$ already give a sum above 6 at $e=1/10$, where $h_{b_0}(0.848)$ means (1) at the smaller height. Throughout $0\le e\le 1/10$, $z_b\le\sqrt{e}\,b<1$, so the right arc has $X>0$ for $w>0$.

The interval checks detailed in §8 give, over this entire three-dimensional box,
$$
 M_e>0,\qquad F_e>0,\qquad Y_b>9/20 . \tag{10}
$$
Here subscripts $e$ mean partial derivatives at fixed $a,b$. In particular $N_e>0$. The following additional signs hold for every height in the interval.

| $b$ | $e$ | $M$ | $N$ if needed |
|---|---|---|---|
| 2.33 | 0 | negative | |
| 2.31 | 0.05 | positive | |
| 2.31 | 0.026 | negative | positive |
| 2.33 | 0.0154 | positive | negative |

Since $M_b=X(b)Y_b Q_b p_b>0$, the first two rows and (10) give a unique continuous $e(b)\in(0,0.05)$ making $M=0$ for each $b$. By the last two rows and $N_e>0$, $N(b,e(b))$ is positive at $b_0$ and negative at $b_1$ (suppressing $a$). Thus there is a common zero $(b_*,e_*)$. It gives a true uniform lamina with the chord as top.

**Global comparison at this contact.** Take any closed completion reaching $b_*$, with parameter $e$. All material above the chord has $9/20< y\le2a$ and half-width $R\le\sqrt6$. Its contribution per unit horizontal half-section area to $N$ divided by that to $M$ satisfies
$$
 \frac{R^2/3+e y^2-1}{y}\le\frac1y+e y
 \le\frac{20}{9}+\frac{2(0.852)}{10}<\frac52 .
$$
Here the expression at $R=0$ is just an extension of the slice average. Hence any completion requires $M\le0$ and $F\ge0$ **below** the chord. By (10) and vanishing at $e_*$ these two conditions force $e\le e_*$ and $e\ge e_*$, respectively. The remaining cap must have zero first moment and therefore zero area. Since $L>0$, any positive extra height would give positive area by convexity. Thus the chord is forced.

A longer working arc would continue to strictly higher $Y$ immediately after $b_*$ and is impossible. This proves optimality and uniqueness of the plate, and also uniqueness of the common zero in the box, since each such zero would have to be optimal. At $a=17/20$ the same argument brackets the unique zero using $(b,e)=(2.32043,0.0205276)$ with signs $(-,+)$ and $(2.32044,0.020520)$ with signs $(+,-)$.

## 8. Audit of the interval computation

Run `python -B -I -S check.py` from this directory. The checker uses integers for endpoints in units of $2^{-80}$, rational input data and integer square roots. Products round the minimum down and maximum up, and reciprocals use a positive lower endpoint. Integer division rounds outwards also for negative numerators. Printed enclosures in [check_output.txt](check_output.txt) are further rounded outwards in units of $10^{-7}$. The preceding section only needs the signs, the height lower bound, and the rational geometry comparisons.

### Uniform derivatives

For a fixed $w$ write
$$
 B_1=\int_0^w g/d^2\,dv,\qquad J_1=\int_0^w h^2g/d^2\,dv .
$$
The integrands use the variable $v$. Thus $\partial_e A=-J_1/2$ and $A+2e\partial_e A=B_1$. Differentiating (3), with continuous limits at zero, gives
$$
 \partial_e c=-pB_1/2,\qquad
 \partial_e p=-\tfrac12\left(J_1\,\mathrm{sinc}(z)
     +A^2 B_1\int_0^1 t^2\,\mathrm{sinc}(tz)\,dt\right).
$$
The second formula follows by differentiating $\mathrm{sinc}(z)=\int_0^1\cos(tz)\,dt$. All integrands are smooth in the parameter up to zero by the even series.

The function `derivatives` integrates interval ranges over 128 equal cells through 2.31 and a final arbitrary prefix of $[2.31,2.33]$. It accumulates $A,B_1,J_1$ with the partial-cell enclosure in §6. It uses
$$
 1-z^2/2\le c\le1-z^2/2+z^4/24,\qquad
 1-z^2/6\le\mathrm{sinc}(z)\le1-z^2/6+z^4/120
$$
and bounds the last integral by $[\mathrm{sinc}(z),1]/3$, since sinc decreases on $[0,1]$. With $W=XQp$ and $f=X^2/3+eY^2-1-5Y/2$, the derivatives are integrated as $(W_eY+WY_e,W_ef+Wf_e)$. The final cell also gives a uniform enclosure of $Y_b$. Eight equal inverse-inertia intervals cover $[0,1/10]$ and the height interval is kept intact. The lower bounds obtained for $M_e,F_e,Y_b$ exceed $0.52,0.40,0.45$, respectively.

### Chord signs

At the specified pairs $(b,e)$ the code uses a real Taylor method for the states $c,p,M,N$ with initial values $1,0,0,0$. The rates are (4) and the integrands in (5). If $r_j$ denotes the $j$th derivative of a rate divided by $j!$, a step of length $h_s$ has increment
$$
 \sum_{j=0}^{m-2}\frac{r_j(w)}{j+1}h_s^{j+1}
 +\frac{r_{m-1}(\xi)}{m}h_s^m,\qquad w\le\xi\le w+h_s
$$
componentwise. The last coefficient is evaluated on the **whole** cell. There $|p'|\le1$ and $|c'|\le\sqrt e$ bound the two input states from their left enclosures. The rates have no dependence on previous $M,N$. Truncated series multiplication uses convolution. Division and the positive square root solve the coefficient identities for the product and square, and the rates of $c,p$ recursively give their next coefficients. This justifies the enclosures by induction over coefficients and steps. The four broad test pairs use 24 steps and $m=6$. The two fine signs use 36 steps and $m=8$.

### Additional finite construction and negative controls

For a separate finite lower check, take $a=17/20$, $b=463/200$, $e=9/400$ and $R(t)=L+(P-L)t$ with $1\le P\le2$. The checker verifies $L>2$, $Y_b>0$, $M<0$ and $z_b<1$, so every cap decreases from the endpoint and obeys the join restriction. The unique positive height $\ell$ solves
$$
 M+\ell Y_b(L+P)/2+\ell^2(L+2P)/6=0 .
$$
The total second residual is
$$
 N+\ell\left[
 \frac{(L^2+P^2)(L+P)}{12}
 +(eY_b^2-1)\frac{L+P}{2}
 +eY_b\ell\frac{L+2P}{3}
 +e\ell^2\frac{L+3P}{12}\right].
$$
It is negative at 1 and positive at 2. Continuity gives a centered finite design with exact inertia. This check is redundant for Theorem 2. The negative controls exercise physicality, moment signs, insufficient parameter coverage, an insufficient cap multiplier, and invalid arithmetic domains. They test the implementation. Neither theorem depends on the negative controls.

### Replaying the general certificates

The companion program `certificates.py` implements individual tests of §§4–5. It uses the same Taylor integration, adding $A'=g$ to evaluate $z_b^2$. For the outer box it can tighten $e$ by the radial inequality in §3 and discard a box with $M>0$ and $Y_b>0$ immediately. The latter is valid since no cap could supply a negative first moment there. The mesh error is used for the remaining boxes. The program checks finite trials. The termination proof in §6 uses arbitrary refinement and does not rely on a fixed precision or a fixed mesh.

At $a=17/20$, $b=463/200$, $e=9/400$, a second inner certificate uses $\ell=19/5000$ and two segments, with affine widths
$$
 r_1=238/125+u/25+v/10,\qquad r_2=7/10-v/5 .
$$
The test verifies all four corner conditions and both centered signs. The upper example excludes $b=47/20$ using one segment and subdivision depth five. These two examples exercise the finite tests independently of the sharper bracket in §7. The program also rejects four damaged inner certificates and checks the radial identity at zero inverse inertia, after crossing the vertical tangent, and beyond $\pi$. The latter computation checks rejection geometry only.

## References

1. Patrick Glaschke, [Tautochrone and Brachistochrone Shape Solutions for Rocking Rigid Bodies](https://arxiv.org/pdf/1604.03021), 2016, §§6–7 and 10, in particular Eqs. (37)–(40) and (48).
2. Xinglang Zhang and Zhiqing Cui, [Physics Commons proposal #14037](https://github.com/OpenRSI-Foundation/physics-commons/issues/14037) and [How far can a uniform rocker swing in equal time?](https://github.com/DelicateNorman/uniform-rocker-amplitude/blob/cda42edb8b205f213ea2c66162ead307fcc6025c/proof.md), fixed version, especially §§2–3 and 9–11. See also the [checks and scope](https://github.com/DelicateNorman/uniform-rocker-amplitude/blob/cda42edb8b205f213ea2c66162ead307fcc6025c/audit.md).
