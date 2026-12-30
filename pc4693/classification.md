# A section criterion for moderate equivalence on the sphere

## 1. Scope and statement

Consider families on $S^2$ with two continuously moving equilibrium poles. Suppose that off the poles there are cylindrical coordinates depending continuously on the controls, extending after collapsing the two end circles, in which the angular speed is positive and bounded above and below by positive constants. Require the charts and their inverses to be jointly continuous in this sphere model. Use angle in turns, and write $s\in[0,1]$ on the angle-zero section. The family of increasing full-turn homeomorphisms is denoted by $P_u$, with $u=0$ the distinguished control. We assume the usual continuous dependence of fractional turns, including at both poles. These conditions hold in [the open set of Theorem A](proof.md) with $s=r/(1+r)$, by its angular estimates, smooth ODE dependence and the bound on the time of a turn.

Assume the interior fixed points on each nearby section are isolated and can accumulate only at an endpoint. We consider either of the following cases.

- **F.** All slices sufficiently near and including the central one have finitely many cycles. No uniform bound or multiplicity hypothesis is needed.
- **I.** The central cycles form an infinite sequence accumulating at just one pole. Each persists uniquely nearby in a small section interval about it (as for a simple root). Each nearby slice has either finitely many cycles or a sequence accumulating only at the same pole. There is a uniform cycle-free collar at the opposite pole.

These cases cover every germ in the residual set of Theorem A. Indeed the infinite locus is closed there, and §6 of that proof gives simplicity on it. The two cases cannot be equivalent to each other.

We assume there are no additional separatrix marks. In Theorem A there are no saddles or hyperbolic sectors. On either side of an isolated cycle and in a pole collar free of cycles, the regular orbits in a given complementary annulus have the same limiting sets in each time direction. At the pole surrounded by infinitely many cycles no regular orbit approaches that pole. The marked set at the central slice consists just of the poles and cycles. To see that the accumulation boundary adds nothing, take a convergent sequence of points on periodic orbits as the controls tend to zero. Away from the poles, passing to the section by a bounded angular advance gives a fixed point of $P_0$ by continuity. This argument also covers the closure in the total space intersected with the central slice.

Data are read separately from each family. Try the possible identifications of poles once at the base and keep the identification for nearby controls. A reversal of the section coordinate on the target implements a swap, leaving angular direction unchanged. The problem requires preservation of time orientation. If preservation of the ambient orientation is additionally imposed, only identifications with the appropriate orientation of the cylinder charts are allowed.

At a control record the ordered list of interior fixed points **without their locations**, with the sign of $P_u(s)-s$ on each complementary interval. Equivalently record the ordered intervals with their signs, separated by a symbol for each fixed point. Call this the signed list. In case I order from the nonaccumulating end, matching the accumulation poles to one another. Thus an infinite list has ordinary successive entries and no last interval at the accumulation pole. Match the central lists first.

**Finite case.** Choose one reference point on the section $x_i$ in each gap of the central fixed set, endpoints included in the fixed set. Number these points from left to right, $0\le i\le k$, where $k$ is the number of central cycles. Insert their labels into the signed lists at nearby controls in their actual order, in the intervals in which they lie. Several labels can lie in a single interval. No label meets a fixed point for sufficiently small controls. Choose the corresponding $y_i$ independently for the second family, whose return maps are $R_v$.

When adjacent labels $x_i,x_{i+1}$ lie in the same interval of the nearby section, let
$$
N_i(u)=\min\{n\ge1:T_u^n(x_i)\ge x_{i+1}\},
\qquad
T_u=\begin{cases}P_u&\text{on a positive gap},\\
P_u^{-1}&\text{on a negative gap}.\end{cases}
$$
Use the map indicated by that common interval. Define $\widetilde N_i$ similarly. This is a count of turns through a region whose central cycle has disappeared. It does not measure physical time.

**Theorem B.** For a proposed homeomorphism germ $h$ of the controls sending $0$ to $0$, a moderate equivalence over $h$ with the chosen pole identification exists if and only if the following tests pass.

1. The signed lists agree at all sufficiently close controls $u,h(u)$, including zero. In case F include the inserted labels.
2. In case F, for each adjacent pair whenever its count is defined,
   $$
   |N_i(u)-\widetilde N_i(h(u))|=O(1)\qquad (u\to0).
   $$

In case I there are no labels or count tests. Existence of some such $h$ and identification classifies the germs in this class. This reduces the problem to a control plane carrying integer data and signs. It involves no search over maps of phase space. It need not give a finite algorithm for arbitrary input functions.

## 2. A useful sphere model

Normalize a fractional turn as follows. For a point reached after fraction $t\in[0,1]$ of a turn from $s$ on the section, assign the coordinates
$$
(\xi,t\bmod 1),\qquad \xi=I_{u,t}(s)=(1-t)s+tP_u(s).
$$
At the seam the two descriptions coincide. The radial interpolation is an increasing homeomorphism for each $t$, and the two endpoint circles are collapsed. Together with fractional-turn dependence this gives sphere homeomorphisms continuous in both directions with the controls. Cycles are now horizontal circles at fixed radii. On any complementary annulus $\xi$ varies strictly monotonically along regular orbits with the sign on its gap. The angular coordinate always advances.

Two useful facts follow directly.

- In a compact subinterval of a central gap a passage takes boundedly many turns for all nearby controls. Each complete section-to-section step there moves by an amount bounded below, by compactness and the nonzero displacement. Allow two partial steps. The same estimate holds in reverse.
- For adjacent labels in one gap the number of turns between their latitudes along any crossing orbit differs from $N_i$ by at most a fixed constant. Travel in the direction of increasing radius. The first section radius after starting at latitude $x_i$ lies between $x_i$ and $T_u(x_i)$, by interpolation and monotonicity. Iteration brackets the remaining steps between the counts from these two radii, with at most two fractional turns. Replacing either endpoint by any point in a fixed compact part of its central gap changes the count by a bounded amount by the first fact.

## 3. Necessity

Continuity at the poles fixes their matching for nearby controls. The circles separating them must be matched in order. The direction of travel between consecutive circles or a circle and a pole is an orbital invariant. The images of the central marked latitudes, viewed at the same radii in a nearby slice, lie uniformly close to their matched latitudes by joint continuity at the central marks and compactness. The analogous statement holds for the inverse.

In case F every compact subannulus inside a central gap maps into a fixed compact subannulus of the corresponding target gap for sufficiently small controls. Indeed, the images of the two bounding latitudes (or poles) separate it from the other gaps, up to arbitrarily small collars of those boundaries. A limit on either target boundary is excluded by inverse continuity there. Also, every nearby cycle approaches the union of central marked latitudes uniformly as a set inclusion, by compactness and continuity of $P_u$. Consequently a mapped label point lies in the same nearby target gap as the chosen target label. This proves the assertion about inserted labels.

Suppose a central cycle between adjacent labels has disappeared. Follow an orbit between those latitudes in the direction of increasing radius. Its image crosses between compact parts of the matched gaps, using the same time direction, forward or backward. On a sufficiently small closed tube about the central cycle the angular coordinate of the image is uniformly within less than $1/4$ turn of $g(t)$ for small controls, where $g$ is the central circle map in angular coordinates. This follows from continuity at the whole central circle. The map $g$ has degree $+1$ since orbits are oriented. For any connected segment in the tube the difference between the lifted angular increments of the image and the original is bounded independently of its length. Indeed a lift of $g(t)-t$ is bounded and periodic, and the additional angular error has a continuous representative in $(-1/4,1/4)$. An arbitrary integer in a choice of lift cancels between the endpoints.

The orbit crosses this tube in one segment by monotonicity. The two outside pieces lie in compact parts of the adjacent central gaps, as do their images in the corresponding target gaps. Their turn counts are bounded by §2. Hence the total counts differ by a bounded amount, giving test 2. This is where continuity of the inverse is essential.

## 4. Sufficiency

Use $R=R_{h(u)}$ and $P=P_u$ for a fixed control. Match fixed points in order. On each open interval between them (including intervals ending at poles), an increasing conjugacy $f_u P=R f_u$ can send one arbitrarily chosen interior point $x$ to a prescribed $y$ in the corresponding target interval. Map the fundamental interval between $x$ and $P(x)$ increasingly to the one between $y$ and $R(y)$ with matched endpoints, then extend by all integer iterates. These intervals fill the gap since the iterates tend to its endpoints in the two directions. The maps glue at fixed points and at any accumulation pole by order. They give an increasing homeomorphism of $[0,1]$.

**Choice in case F.** In a gap containing labels send its leftmost label to its counterpart. In a gap without labels use any interior pair. For every label $x_i$, the images $f_u(x_i)$ remain in a compact part of the corresponding central target gap. To verify this, proceed from left to right within any block of labels in the same gap. If $f_u(x_i)$ is in such a compact part it is bracketed by a bounded number of positive and negative iterates of $y_i$ for $R$, by the first fact in §2 or by convergence of fixed iterates. For the next label,
$$
T_u^{N_i-1}(x_i)<x_{i+1}\le T_u^{N_i}(x_i).
$$
Conjugate this inequality. The bounded difference of counts and the corresponding target bracket put $f_u(x_{i+1})$ between bounded positive and negative iterates of $y_{i+1}$. More explicitly, if the bracket at $i$ has exponents $\pm B$ in the increasing direction and the count difference is at most $E$, the bracket at $i+1$ can use $\pm(B+E+1)$. This follows by comparing $N_i-1-B,N_i+B$ to $\widetilde N_i-1,\widetilde N_i$. Each fixed iterate converges to an interior point of the central gap, proving the induction. There are only finitely many possible blocks.

**Choice in case I.** Take one reference point per central gap in each family, enumerating from the nonaccumulating pole. Every fixed finite initial string of gaps persists with the same indices for sufficiently close controls. This follows from unique persistence of the bounding cycles and absence of extra fixed points on the compact intervening parts, including a uniform empty collar at the nonaccumulating pole. For applications here the collar is provided by the outer sink in Theorem A. Choose decreasing control radii tending to zero on which successively longer finite strings of reference points in both families remain in the corresponding distinct gaps. For $u\ne0$ use the longest such initial string provided by these radii, matching those points exactly. Match other gaps arbitrarily as above. At zero use all reference points. Each fixed reference point is thus matched for all sufficiently close controls.

**The continuity check.** At a central fixed point $c$ with a neighboring central gap, iterates of that gap's reference point tend to $c$ in one time direction. The target iterates of its images tend uniformly towards the corresponding endpoint in the following sense. For any tolerance, a fixed sufficiently large signed iterate of the central target map takes the compact set of possible images into the required endpoint neighborhood, by monotonicity and convergence at the extremes. The same holds for nearby controls by finite-iterate continuity. On the source side the chosen fixed iterate stays strictly inside the gap at a positive distance from $c$ for close controls. Taking such barriers on both sides squeezes $f_u(s)$ to the matched $c'$ whenever $(u,s)\to(0,c)$. At an isolated pole only one barrier is needed. At the accumulation pole use any sufficiently far reference point in the persistent sequence as a barrier, then let its index increase. This argument is symmetric. In case F the inverse images of $y_i$ also stay in compact parts of their central gaps, by pulling back the bounded-iterate brackets around $f_u(x_i)$. Thus the inverse has the required limits too.

Finally send the point with coordinates $(I_{u,t}(s),t)$ to
$$
\big((1-t)f_u(s)+t R(f_u(s)),\ t\big).
$$
Conjugacy identifies the seam. The map preserves oriented orbits, and each slice map is a sphere homeomorphism. At a marked radius $c$, convergence of $I_{u,t}(s)$ to $c$ forces $s\to c$ by compactness, since every $I_{0,t}$ fixes $c$ and is strictly increasing. The limits just proved give joint continuity at the marks, also in the inverse direction. This proves Theorem B and shows why the independent choices of labels do not affect the criterion.

## 5. Exact classification for simultaneous disappearance along a curve

Consider smooth rotational families on the punctured sphere with angle speed one turn per unit time. Write $z=\log r$ in the plane chart. Fix two disjoint bands $|z-c_j|\le e$, $c_1<c_2$, $e>0$. Inside them set
$$
\dot z=k_j(b)\big((z-c_j)^2+a\big),\qquad k_1=1,\quad k_2=\kappa(b)>0 ,
$$
where $\kappa$ is any smooth positive function germ at zero. Use smooth convex cutoffs in slightly wider disjoint bands to join to $\dot z=1$ outside. For $|a|<e^2/2$ and $|b|$ small the speed in the joining regions is uniformly positive. At both ends the formula extends smoothly in the plane and reciprocal charts, with a source at zero and a sink at infinity.

**Corollary.** All these two-control families represent the same weak class. Two are moderately equivalent at $(0,0)$ exactly when
$$
\kappa(b)=\widetilde\kappa(\phi(b))
$$
for a homeomorphism germ $\phi:(\mathbb R,0)\to(\mathbb R,0)$.

At $a=0$ there are two semistable cycles. They both split for $a<0$ and both disappear for $a>0$. The signed lists agree under the identity on controls for every $\kappa$, so the per-slice construction of §4 gives weak equivalence. Any control homeomorphism $h(a,b)=(a',b')$ for moderate equivalence must preserve the three strata by counting cycles. In particular $h(0,b)=(0,\phi(b))$. The poles cannot be exchanged, by their types. For labels outside the bands, one on each of the three complementary regions, the counts on $a>0$ satisfy
$$
N_{j-1}=\frac{1}{k_j(b)}\int_{-e}^e\frac{dw}{w^2+a}+O(1)
=\frac{\pi}{k_j(b)\sqrt a}+O(1).
$$
The joining and intervening regions cost boundedly many turns, and rounding costs at most one. The integral equals $2\arctan(e/\sqrt a)/\sqrt a$. The errors are uniform in a small control rectangle.

By Theorem B the two pairs of counts differ entrywise by bounded amounts throughout a sufficiently small positive half-rectangle. For each fixed sufficiently small $b$, take $a\downarrow0$ there. Both counts diverge, so their ratio $N_0/N_1$ has the same limit as the corresponding target ratio evaluated at $h(a,b)$. These limits are $\kappa(b)$ and $\widetilde\kappa(\phi(b))$. The use of fixed $b$ is legitimate because the bounded-error estimate is uniform on a neighborhood. No joint continuity of the phase maps at other controls is assumed. Conversely take $h(a,b)=(a,\phi(b))$. With common cutoffs the fields then coincide, proving sufficiency.

In particular, distinct positive constants give a continuum of moderate classes. Even $\kappa=1$ and $\widetilde\kappa=1+b$ differ, despite the same limiting ratio along every approach to the origin from $a>0$. The speed here is radial **per turn**. A positive time change multiplying the entire vector field cannot change this quantity.

The two fold curves coincide in this example. It illustrates the invariant in a nongeneric family and plays no part in the open-set instability proof. The simultaneous disappearance scenario occurs already in [Bakiev–Ilyashenko, Example 7](https://arxiv.org/pdf/2510.07036v1). The distinction here is the turn comparison and the classification by the function along the common fold.
