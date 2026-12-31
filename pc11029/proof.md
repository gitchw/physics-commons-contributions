# Uncountably many transverse recurrent spike sheets in one vacuum spacetime

## 1. Statement and scope

Here is a local affirmative construction for [Physics Commons PC-11029](https://openrsi.foundation/openrsi-physics/commons/p/PC-011029/). A spatial patch suffices. No boundary forcing, matter, or sequence of replacements of the Cauchy data is used.

**Main result (Theorem 2, §9).** A single aperiodic solution has two Cantor families of fixed recurrent spike sheets. Every sheet of one family crosses every sheet of the other. The two corresponding Kasner transitions occur infinitely often along the very same normal at a crossing. For the precise local limit criterion in §9 the exceptional labels have Hausdorff dimension two. We first prove the periodic model that supplies the two transverse coordinates.

**Theorem 1.** There is a smooth four-dimensional Ricci-flat spacetime with a spacelike Killing field, spatially inhomogeneous even locally near the transitions, with the following properties.

* It has a spacelike singular end. In a fixed product chart the spacelike slices approach the end in finite proper time, causal cones collapse in spatial coordinates, and the Kretschmann scalar tends uniformly to infinity along a sequence of entire patch slices.
* There are two smooth fixed surfaces of spatial labels meeting transversely. Every normal timeline on either surface has infinitely many narrowing spike transitions of that family. A single normal timeline in the intersection sees both families, in alternation. The two pulses occur at different times. It is the **recurrence loci** that intersect transversely.
* At each return the smooth rescaled spacetime on compact sets tends to an explicit inhomogeneous Kasner inversion with nonvanishing spatial terms at its centre. The centre connects the unordered Kasner parameters
  $$
  U=\frac{3+\sqrt{13}}2 \quad\longrightarrow\quad U-2.
  $$
  Fixed nearby labels outside the returning surface see the intermediate parameter $U-1$ for an increasingly long epoch. Their two bounding curvature transitions are replaced at the centre by the single spatially dependent transition. The transverse label width goes to zero. The centre is within a vanishing fraction of that width of the instantaneous twist zero.
* The solution can be restricted to the causal development near the middle of one smooth spatial data patch. The central observer is timelike. No assumption that the normal congruence is geodesic is needed.

A Kasner regime here means local metric convergence after constant changes of scale and spatial coordinates to $-dt^2+\sum t^{2p_j}dx_j^2$, with $\sum p_j=\sum p_j^2=1$. For ordered exponents the parameter is the ratio of the larger positive exponent to the smaller one. In particular permutations of axes are immaterial. We prove convergence on compact time windows, identify the two Kasner ends of each pulse, and control the intervening regimes. One can take windows of diverging log duration by diagonal selection.

**Priority.** The [prior submission #16137](https://github.com/OpenRSI-Foundation/physics-commons/issues/16137) [13] already gives the periodic type VIII inversion construction, a quadratic estimate and a return theorem on a sheet away from the other zero sets. We give a derivation here because the uniformity in the itinerary and the behaviour at other zeros are essential to §9. Li's two Hexagon preprints [9,10] already report infinite spike behaviour. In particular [9] gives a radial construction with two exceptional labels, and [10] describes alternating quadratic and cubic orders of the incoming twist and a construction along circles. We make no first-existence claim and do not use either proof. The additions here are the transverse recurrence loci, their simultaneous realization in uncountable families in an aperiodic spacetime, and the dimension estimate. Stiff-fluid crossings [11,12] have a different source and asymptotic behaviour. Related exact transformations and singularity results are discussed in §10.

## 2. Variables and exact vacuum seed

Use a local Lie group of type VIII, with left invariant frame $E_i$, dual forms $\sigma_i$, and

$$
 [E_j,E_k]=\epsilon_i E_i,\qquad \epsilon=(1,-1,1)
$$

for cyclic $(i,j,k)$. Write the seed as

$$
 g=-dt_0^2+\sum_i a_i^2\sigma_i^2,\quad V=a_1a_2a_3,\quad
 H=\dot V/V>0,\quad D=VH,\quad \tau=-\log V .
$$

A dot is $d/dt_0$, a prime is $d/d\tau$. Thus $\tau$ increases towards the past and $dt_0=-d\tau/H$. Here $H$ is the full expansion. Set

$$
 p_i=\frac{\dot a_i}{Ha_i},\quad n_i=\frac{a_i^2}{D},\quad
 N_i=\epsilon_i n_i,\quad
 r_i=\tfrac12[N_i^2-(N_j-N_k)^2],\quad R=\sum r_i .
$$

The diagonal vacuum system is

$$
 \sum p_i=1,\qquad \sum p_i^2=1+R,\qquad
 p_i'=r_i-Rp_i,\quad n_i'=(-2p_i-R)n_i,\quad
 D'=RD,\quad H'=(1+R)H . \tag{1}
$$

Indeed the orthonormal spatial commutators are $HN_i$. Substitution in the Koszul formula gives diagonal spatial Ricci entries $H^2r_i$ and zero momentum constraint for diagonal expansion. The spatial evolution is $\frac{d}{dt_0}(V\dot a_i/a_i)=-VH^2r_i$, with the Hamiltonian constraint as displayed. This gives (1), or see the class A system in [7, §2]. For propagation, first $(\sum p_i-1)'=-R(\sum p_i-1)$. On its zero set, use $R=\sum_{j<k}N_jN_k-\frac12\sum_i N_i^2$ and $N_i\partial_{N_i}R=R-r_i$ to obtain

$$
 \begin{aligned}
 R'&=\sum_i(-2p_i-R)(R-r_i)
      =-2R+2\sum_i p_i r_i-2R^2,\\
 C&=\sum_i p_i^2-1-R,\qquad
 C'=2\sum_i p_i(r_i-Rp_i)-R'=-2RC .
 \end{aligned}
$$

Thus both constraints propagate. For direct reconstruction take $D=(V^2/(n_1n_2n_3))^{1/3}$ and $a_i=\sqrt{Dn_i}$. Then $3D'/D=-2-\sum_i n_i'/n_i=3R$, $a_i'/a_i=-p_i$, and $H=D/V$ has the derivative in (1). In proper time $\dot H=-H^2(1+R)=-\sum_i(\dot a_i/a_i)^2$, giving the remaining temporal vacuum equation. In this octant

$$
 -2R=(n_1-n_3)^2+n_2^2+2n_2(n_1+n_3).
$$

In particular $D$ is bounded towards the past and $H'/H\ge 1/3$.

On a single wall only $n_i$ is nonzero. Then $R=-n_i^2/2$, $p_i'=(1+p_i)n_i^2/2$, and

$$
 J_i(p)=\frac{p_j-p_k}{1+p_i}
$$

is constant. The arc joins a Kasner point $P$ with $P_i<0$ to $T_iP$ where

$$
 (T_iP)_i=\frac{-P_i}{1+2P_i},\qquad
 (T_iP)_j=\frac{P_j+2P_i}{1+2P_i}\quad(j\ne i). \tag{2}
$$

On the Kasner circle one has

$$
 J_i^2=\frac{(1-P_i)(1+3P_i)}{(1+P_i)^2}.
$$

The line of constant $J_i$ cuts out the two points in (2). Along the interior arc $p_i$ increases, and $n_i^2=2(1-\sum p_l^2)$ vanishes simply as a function of $p_i$ at each end. This also proves the arc description by integration. The absolute derivative of (2) in circle arclength is $1/(1+2P_i)>1$ on the incoming side, by differentiation on $\sum P_l=\sum P_l^2=1$. The projection by $J_i$ onto either nearby branch is smooth, since its derivative on the circle is nonzero there (we only use points with distinct exponents and $P_i\ne0$).

Start with $P^0=(-U,1+U,U(1+U))/(1+U+U^2)$ and always reflect the negative index. Put $d=\sqrt{13}$. The first three rows are

$$
 \begin{array}{c|ccc}
 0&(1-d)/12&(7-d)/12&(2+d)/6\\
 1&(1+d)/12&(2-d)/6&(7+d)/12\\
 2&(1-d)/8&(1+d)/8&3/4
 \end{array}
$$

and $P^{l+3}=(P^l_3,P^l_1,P^l_2)$. This gives period nine. The unordered parameters repeat $U,U-1,U-2$. At phases 1 and 4 the preceding wall $h$ has the smaller positive exponent, the next wall $i$ has negative exponent and the remaining direction $k$ has the largest exponent. The triples $(h,i,k)$ are $(1,2,3)$ and $(2,3,1)$.

## 3. An infinite orbit with the accuracy needed at a spike

Here we give the shooting argument, including the error relative to the shrinking width. Existence of type VIII orbits shadowing periodic chains also follows from the graph construction in [7, Theorem 4.2 and §5]. Qualitative shadowing alone would leave a centring problem.

**Lemma 1.** There is a solution of (1) with all $n_i>0$ visiting the above nine neighbourhoods cyclically for all late $\tau$. In a visit at phase $l$, between the decreasing crossing $n_h=\delta$ and the increasing crossing $n_i=\delta$, one has

$$
 |p-P^l|\le C M^2,\qquad M=\max n_j. \tag{3}
$$

Here and below $h$ denotes the previous wall, $i$ the next one. The constant $\delta>0$ is fixed small enough once. Visit lengths tend to infinity and the connecting wall excursions have uniformly bounded duration. At phases 1 and 4 there is one balance $n_h=n_i=\rho$, with $\rho\to0$, $n_k=o(\rho)$, and both ends of the visit receding to infinite time from the balance.

**Proof.** Use the increasing section $n_i=\delta$ near the outgoing edge of each visit. Its coordinates are the two inactive magnitudes and the signed arclength error $x$ of the incoming Kasner projection by $J_i$ relative to $P^l$. These are smooth coordinates by the constraint and transversality of the line of constant $J_i$ to the circle. More precisely, in the plane $\sum p_j=1$ the pair $(J_i,\sum p_j^2-1)$ is a coordinate system near the vertex. The distance to the projected Kasner point is at most $C|R|\le C M^2$, and the same argument applies with the preceding wall index. Write $b$ for the maximum inactive magnitude on the section.

The estimates below are uniform over the nine phases. Near each vertex the growing magnitude $a$ satisfies $0<A_0\le(\log a)'\le A$, while each decreasing magnitude satisfies $(\log n_j)'\le-B$ with $B>A$. One can take these bounds separately at each vertex since both positive exponents exceed the absolute value of the negative one. Use a common $\eta>0$ smaller than every $B/A-1$. Choose these neighbourhoods first, then $\delta$ small. In a visit with $a\le\delta$ and decreasing maximum $s$ initially at most $\delta$,

$$
 \int (a^2+s^2)\,d\tau\le \delta^2(1/(2A_0)+1/(2B)).
$$

Since $|p'|\le C(a^2+s^2)$, entries sufficiently close to the vertex stay in its neighbourhood until exit. This is a first-exit argument using a smaller entry neighbourhood and choosing $\delta^2$ times the bound smaller than the distance from the entry neighbourhood to the outer boundary.

The intervening trip along a single wall from the increasing to the decreasing $\delta$ section is a compact transverse flow segment. For small $|x|$ and $b$, smooth dependence gives uniformly bounded duration, inactive magnitudes at most $Cb$, and error $O(b)$ at entry relative to the single-wall segment of the same $x$. The latter ends within $O(\delta^2)$ of its outgoing vertex at $x=0$ by the constraint and $J_i$. At the next visit the new growing magnitude thus starts at most $Cb$, and the exit inactive maximum $b_+$ satisfies

$$
 b_+\le C_\delta b^{1+\eta}. \tag{4}
$$

Indeed the visit lasts at least $A^{-1}\log(\delta/a_{\rm in})$.

For the projection belonging to the growing wall of any visit, the exact single-wall cancellation gives

$$
 |J'|\le C(as+s^2).
$$

The crude integral estimate for $s^2$ alone would lose the accuracy needed at entry, where the preceding wall is still of size $\delta$. Use the preceding wall's projection until the new growing magnitude and the preceding one balance. At entry the other two magnitudes besides the preceding wall are $O(b)$, where $b$ refers to the previous increasing section. Write $v$ for the preceding wall and $w$ for the remaining inactive magnitude. Then $v\le\delta e^{-Bt}$, $w\le Cb e^{-Bt}$, $a\le Cb e^{At}$ at elapsed time $t$. If $t_*$ is the crossing $a=v$, then $v(t_*)^2\le C\delta b$ since $av\le C\delta b e^{-(B-A)t}$. The crossing exists because $v$ decreases from $\delta$ and $a$ increases to $\delta$.

Up to this crossing, project by the preceding wall onto its outgoing Kasner point. The drift is bounded by the integral of $C[v(a+w)+(a+w)^2]$, which is $O(b)$ using $a\le v$ and $B>A$. At the crossing both projections differ from $p$ by $O(M^2)=O(b)$ by the constraint and transversality. From the crossing to exit the new projection drifts by $O(b)$, integrating $C[a(v+w)+(v+w)^2]$. Thus, with $f_l$ the arclength version of (2) centred at the two successive vertices,

$$
 |x_+-f_l(x)|\le C_\delta b. \tag{5}
$$

Choose the common radius $e>0$ of the $x$ intervals small enough for the preceding bounds and $|f_l(x)|\ge \Lambda |x|$ there with $\Lambda>1$. Allow slightly larger target charts for the overshoots in (5). Finally choose the initial upper bound on $b$ making (4) at most $b/2$ and the error in (5) less than $(\Lambda-1)e/2$.

Fix two strictly positive initial inactive magnitudes below that bound and vary $x$ across $[-e,e]$. The next coordinate is continuous and crosses the entire target interval. Restrict to a closed subinterval mapping across it with image inside it, taking successive boundary hits in the appropriate order. Repeat on this subinterval. All finite passages exist and are continuous since no positive component can vanish in finite time. The nested compact intervals have a common point. For these one-time data (4) gives $b_m\to0$ at successive exits $m$, the visit lengths diverge, and the bounded orbit exists to $\tau=\infty$. Iterating $|x_m|\le\Lambda^{-1}(|x_{m+1}|+C_\delta b_m)$ gives $|x_m|\le C b_m$.

Finally, from **any** time of a visit to its own exit, the integral of $as+s^2$ is at most $C(a s+s^2)$ evaluated at that time by $B>A$. The exit inactive maximum is at most $s(a/\delta)^{1+\eta}$. Thus $|x_m|$ and the drift back to that time are both $O(M^2)$. The constraint gives (3). At phases 1 and 4, $n_k/n_h$ starts at $O(b_{m-1}/\delta)$ and decreases since $p_k>p_h$ throughout. The estimate at the crossing and bounded logarithmic rates give the remaining balance assertions. $\square$

Along every visit $\int M\,d\tau$ is uniformly bounded by the same growth and decay estimates. Across each wall trip $D$ decreases by at least a fixed factor below one for all late visits, since $\int R\,d\tau$ on the limiting trip is strictly negative. Consequently

$$
 \int^\infty D^2 M\,d\tau<\infty,\qquad
 \max_i\frac1{Ha_i}=\max_{j\ne k}\sqrt{n_j n_k}\le C e^{-\gamma\tau} \tag{6}
$$

for some $\gamma>0$. For the latter estimate $(\log(n_jn_k))'=-2(1-p_i+R)$ is uniformly negative in the small vertex neighbourhoods, and the bounded wall trips occupy an asymptotically zero fraction of time.

## 4. One fixed inversion and two fixed surfaces

Let $X$ be the right invariant Killing field of the seed whose components $v_j$ in the left invariant frame at the identity are the **positive** square roots of the absolute values of

$$
 m_*=( (1+d)/3,\; -(1+d)/6,\; (5-d)/6 ).
$$

At other points write $m_j=\epsilon_j v_j^2$. The equations $[E_i,X]=0$ give $E_i v_j=\epsilon_j v_k$, $E_i v_k=-\epsilon_k v_j$, $E_i v_i=0$ for cyclic indices. Consequently $\sum m_j=1$, and $m$ has rank two near the identity with fibres the $X$ orbits. Work on a small transverse disk and the real line along the flow, extending the flow-box metric by translation if necessary. For example $E_i m_j=2v_jv_k=-E_i m_k$ and $E_i m_i=0$ for cyclic indices, giving the rank and constancy along $X$. All $|v_j|$ are bounded above and below there. Spatial labels are kept constant in seed time.

Use orientation $dt_0\wedge\sigma_1\wedge\sigma_2\wedge\sigma_3>0$, $\theta=g(X,\cdot)$ and $\alpha=\theta/\lambda$. The norm and twist with one particular additive constant are

$$
 \lambda=g(X,X)=D\sum n_j v_j^2,\qquad
 \omega=D\sum(p_j-1)m_j,\qquad
 d\omega=-\iota_X {*d\theta}. \tag{7}
$$

Indeed the spatial component on $E_i$ is $2D(p_j-p_k)v_jv_k$. The temporal component is $\sum_i a_i^2 v_i^2(\epsilon_j a_j^2+\epsilon_k a_k^2-\epsilon_i a_i^2)/V$, by expanding $d\theta$ in the invariant frame. Differentiating (7) gives the same expression by $R-r_i=N_i(N_j+N_k-N_i)$.

We use the classical spacelike Geroch inversion, in the conventions of [4, §2.2, (20)–(25), (31)–(33)]. In a contractible flow box it gives the exact vacuum metric

$$
 F=\lambda^2+\omega^2,\qquad
 \widehat g=F(g-\lambda\alpha^2)+\frac{\lambda}{F}\eta^2,\qquad
 \eta=F\alpha-\beta,\quad
 d\beta=2\lambda\,d\theta+2\omega\,{*d\theta},\quad
 \beta(X)=F-1. \tag{8}
$$

The curvature two-form $d\eta$ is basic. In fact the right side for $d\beta$ is closed by the Killing vacuum identity $d{*d\theta}=0$ and $d\lambda\wedge d\theta+d\omega\wedge {*d\theta}=0$ (contract the two squares of $d\theta$ and its dual). Contraction with $X$ gives $-dF$. Thus $d(F\alpha)-d\beta$ descends to the time interval times the disk. Choose $\eta=d\psi+A$ in a flow coordinate $X=\partial_\psi$, first solving for the spatial primitive on one disk, then integrating the mixed components with $A_\tau=0$. Closedness propagates the spatial equation. This fixes a single smooth zero-shift metric on the whole interval, since $\lambda>0$. Any remaining spatial gauge change translates the fibre by a function of the disk coordinates.

Define the sheets by $W_l=0$ for $l=1,4$, using the functions

$$
 W_l=(P^l-\mathbf{1})\cdot m,\qquad 0\le l\le8.
$$

Indeed $(\mathbf{1}-P^1)\times(\mathbf{1}-P^4)=m_*$ and $\mathbf{1}\cdot m_*=1$, so these are transverse at the identity, and $W_1,W_4$ are coordinates on the quotient disk. At $m_*$ the nine values of $-W_l$ are

$$
 (4/3,\,0,\,(7+d)/6,\,-2/3,\,0,\,(2-d)/3,\,4/3,\,2,\,(1+d)/6).
$$

Shrink the disk so the other seven remain bounded away from zero throughout its closure. During either selected visit,

$$
 \omega/D=W_l+O(M^2),\qquad c M\le\lambda/D\le C M. \tag{9}
$$

The error holds also in every fixed spatial derivative by (3). At balance and on bounded $\tau$ translates, $M\asymp\rho$. The strip $|\omega|\le\lambda$ has width comparable to $\rho$ in $W_l$, uniformly on a smaller disk. Its zero curve lies at distance $O(\rho^2)$ from the fixed sheet by the implicit function theorem. This argument fixes the spatial labels for the entire infinite history.

## 5. The end and the choice of observers

The lapse in $\tau$ is $\sqrt F/H\le C D/H=CV$. Thus every causal curve going to infinite $\tau$ has finite remaining proper length. The curves with fixed disk coordinates and fixed $\psi$ are the normal timelike trajectories.

The projected velocity of a causal curve has a seed spatial lift, horizontal for $\alpha$, of length at most $1/H$. In fixed flow coordinates its components are bounded by $C e^{-\gamma\tau}$ by (6), since the fixed frame has bounded coordinate components locally, uniformly by translation. The fibre estimate is

$$
 |\eta(dx/d\tau)|\le F/(H\sqrt\lambda)\le C e^{-\gamma\tau}.
$$

Here $\lambda\ge c\min a_i^2$. To pass from this to coordinate speed, $A$ stays bounded. Indeed $\alpha$ has bounded spatial coefficients since $\lambda\asymp\max a_i^2$. In the seed orthonormal frame all components of $d\theta$ are $O(H\sqrt\lambda)$ by the expansion bound and the spatial formula in §4 (use $a_i^2/(a_j a_k)=Hn_i a_i$ and $\max a_i\asymp\sqrt\lambda$). Thus the mixed $\tau$ and fixed spatial components of $d\beta$ are $O(D\sqrt\lambda\max a_i)=O(D^2M)$, integrable by (6). Since $\beta_\tau=0$ this bounds $\beta$ and hence $A$.

In the end coordinate $u=e^{-\gamma'\tau}$ with $0<\gamma'<\gamma$, all causal slopes $|dx/du|$ tend uniformly to zero. This gives the spacelike character in the causal sense. Distinct limiting interior labels are causally separated sufficiently far down the end, and the slices $u=\mathrm{const}$ are spacelike. By starting sufficiently late one may keep the entire causal past towards increasing $\tau$ of an inner patch inside the chart. Equally, from the late inner patch no causal signal back to a sufficiently late fixed starting slice can reach the lateral boundary. The curvature singularity is proved in §6. No smooth extension of the metric to $u=0$ is assumed.

## 6. Smooth limits and spatial width

The following scaling rule makes it possible to take limits even when $\lambda$ and $F$ vanish. Stars in this section denote values at the event under study.

**Lemma 2 (local scaling).** Scale the seed by $H_*^2$. Choose any $L>0$ comparable to $\lambda_*$ and put

$$
 \bar X=X/(H_*\sqrt L),\quad
 \bar\lambda=\lambda/L,\quad \bar\theta=H_*\theta/\sqrt L,\quad
 \bar\alpha=H_*\sqrt L\,\alpha.
$$

Take a positive constant $B$ comparable to $F_*$. The output scaled by $H_*^2/B$ has horizontal factor $f=F/B$ multiplying the normalized seed quotient and vertical term $(\bar\lambda/f)\bar\eta^2$ where

$$
 \bar\eta=(H_*\sqrt L/B)\eta,\qquad
 d\bar\eta=d(f\bar\alpha)
   -2(L^2/B)\bar\lambda\,d\bar\theta
   -2(L\omega/B)\,{*d\bar\theta}. \tag{10}
$$

The fibre coordinate is rescaled separately on the output so its coefficient in $\bar\eta$ is one. Formula (10) follows from (8) since the star on two-forms in dimension four is unchanged by constant positive metric scaling. All quotient comparisons use the same transverse section. There are two cases.

1. If $\omega_*/L$ has a finite limit, take $B=L^2$. Smooth convergence of the seed and normalized field with positive limiting norm gives the inversion of their limit, with twist fixed by the limiting value at the event.
2. If $|\omega_*|/L\to\infty$, take $B=F_*$. The limit is the seed itself in its normalized units.

Indeed $d(\omega/L)=-\iota_{\bar X}{*d\bar\theta}$, so the variation of $\omega/L$ is bounded smoothly on compact sets of convergence. In case 2, $f\to1$, the last two terms of (10) go to zero and $d\bar\eta\to d\bar\alpha$. For either case take a transverse disk in the limiting coordinates and radial primitives of the spatial curvature forms on the reference slice, then use the mixed components in temporal gauge. This gives smooth convergence of the connections, up to time-independent fibre translations. It also identifies the fixed normal lines. All convergence statements apply on compact subsets where the limiting field and quotient chart are regular. $\square$

**Seed charts.** At any chosen event, translate the group chart to its spatial point. Use the basis $E_i/(H_*a_{i*})$ in exponential coordinates and time $s=\tau-\tau_*$. The brackets in this basis are $N_{i*}$, and the normalized metric has time coefficient $-(H_*/H)^2$ and diagonal invariant spatial factors $(a_i/a_{i*})^2$. On convergent data (1) gives smooth convergence on each compact time interval of the limiting solution. The same holds in space because the exponential-coordinate Maurer–Cartan form is $\int_0^1\exp(-r\,\mathrm{ad}_x)\,dr$ applied to the coordinate differential. The right invariant field is determined by its initial components $a_{i*}v_i/\sqrt L$ and the adjoint exponential. The charts stay local by (6). For the abelian limit every fixed compact coordinate box is available, using a section transverse to the nonzero limiting translation. With only one surviving bracket the limiting group is Heisenberg, for which the same exponential formula is polynomial and nonsingular. In both cases flow coordinates and transverse sections converge by the smooth flow equation (or the adjoint formula). The real output fibre can be used without a period restriction.

Whenever $M_*\to0$ within a visit, (3) gives a Kasner seed limit of exponents $P^l$ in time $t=e^{-s}$. If $W_l$ is nonzero at a fixed label, take $L=\lambda_*$. By (7) this is case 2 of Lemma 2. Any subsequence of normalized fields has a further convergent subsequence with a unit constant translation as limit, so the limiting geometry is unambiguous.

**Curvature blow-up.** Choose mid-visit times at phase 0, for example halfway in $\tau$ between the two sections. All $n_j$ tend to zero there by the uniform rates and diverging durations. Since $|W_0|$ is uniformly positive, the Kasner limit holds uniformly over the closed smaller disk by the same subsequence argument. The normalized Kretschmann scalar at $t=1$ tends to $-16P^0_1P^0_2P^0_3>0$ (by the diagonal Kasner curvature). Undoing the normalization multiplies it by $H_*^4/F_*^2\to\infty$ uniformly. Every curve reaching the end encounters these slices. This proves the singularity assertion together with §5.

**The returning pulse.** At a balance on $W_l=0$, $l=1,4$, take $L=D_*\rho$. Then $\omega_*/L=O(\rho)$ by (3). The normalized field tends to a translation with two nonzero components by Lemma 1. Use the ordering $(i,h,k)$ and denote the exponents by $(a,b,c)$, where $a<0<b<c$, and the first two field components by $A_1,A_2$. The limiting seed and inversion data are

$$
 \begin{aligned}
 g_0&=-dt^2+t^{2a}dx_1^2+t^{2b}dx_2^2+t^{2c}dz^2,\\
 X_0&=A_1\partial_{x_1}+A_2\partial_{x_2},\\
 \lambda_0&=A_1^2 t^{2a}+A_2^2 t^{2b},\qquad
 \omega_0=\nu z,\qquad |\nu|=2|b-a|A_1A_2 .
 \end{aligned} \tag{11}
$$

The sign depends on orientation. This follows by differentiating the twist or directly from (7), with its constant fixed at $z=0$. All $A_j$ in (11) are positive on the chosen patch. Lemma 2 gives the full spacetime (8) of (11), smoothly on every bounded box with $0<t<\infty$ bounded away from the endpoints. The coordinate step in direction $E_k$ is $1/(H_*a_{k*})=\rho$. Also $E_kW_l=\pm2(a-b)v_iv_h\ne0$. Thus the smooth limit resolves the shrinking direction identified by (9). There is also a proper-length estimate across the layer. A bounded crossing segment in the $z$ direction at $t=1$ reaching both edges has rescaled length bounded above and below by positive constants. For this, choose a large enough fixed interval in (11) and use transversality of $|\nu z|=\lambda_0(1)$ at the edges. The original length of this crossing is comparable to $L/H_*=V_*\rho\to0$.

At the centre of (11), as $t\to\infty$ the $h$ component dominates, and as $t\to0$ the $i$ component dominates. To see the metric ends, normalize the Kasner seed at any such time by its expansion $1/t$ and take $L=\lambda_0$ at the event. The field tends to the corresponding single unit translation and the twist value is zero. Inverting a pure Kasner axis of exponent $p$ with zero twist multiplies the horizontal metric by $t^{4p}$ and replaces the axial factor by $t^{-2p}$. Proper time is proportional to $t^{1+2p}$ and the exponents are exactly (2). Hence the ends are $T_hP^l=P^{l-1}$ and $T_iP^l=P^{l+1}$. The sign convention on $s$ makes this the order towards the singularity. These states and the missed $P^l$ are distinct even as unordered triples.

The same result holds for actual centre times escaping the balance window while $M\to0$ in that visit. The ratio $n_i/n_h$ then goes to zero or infinity by the uniform rates, $n_k/n_h\to0$, and $\omega/\lambda=O(M)$ by (9). If labels depend on the visit but $|W_l|/M\to\infty$ in this regime, case 2 gives the missed $P^l$. In particular fixed off-sheet labels see that Kasner state throughout the deep part of the visit. The endpoints describe real time intervals. For each integer $j$ first take an end of (11) far enough out to see its Kasner limit on a log window of radius $j$ to accuracy $1/j$ in $C^j$ on a fixed spatial box. Then for all sufficiently late returns use compact convergence on the corresponding finite interval. Choosing $j$ increasing sufficiently slowly gives diverging windows on both sides, disjoint and still inside the visit. This also gives an order-one spatial distinction arbitrarily close to the central label.

## 7. What happens to the two bounding walls

On each increasing section the inactive magnitudes and projection errors tend to zero. The translated seed limit is the corresponding single-wall solution with central Killing field. Both inactive components of the normalized field vanish. Take $L=D_*$ with the star on that section. Write $D$ for the ratio $D/D_*$ in the limiting system and $j$ for the surviving wall index. The normalized squared norm and twist are the limits of (7) divided by $D_*$. With $q=Dp_j$, (1) gives

$$
 q'=D n_j^2/2,\quad D'=-q',\quad
 (D p_m)'=-q'\ (m\ne j),\quad
 (D n_j)^2+4q^2=4C^2
$$

for some $C>0$. Consequently $q$ runs from $-C$ to $C$, with finite strictly positive endpoint values of $D$ since $D(1+p_j)$ is constant. We have

$$
 \lambda=D n_j v_j^2,\quad
 \omega=2\epsilon_j v_j^2(q-q_0)
$$

for a real constant $q_0$, since only the $j$ term in (7) varies. The twist endpoints are the two limiting positive $D$ values times the corresponding $W$'s. Both cannot vanish.

The seed connection is time independent because the field is central. In (8), $d\theta$ has only a temporal-axial and a transverse spatial component, so $d\eta$ has only a transverse spatial component after the vertical terms cancel. It is a constant multiple of the invariant horizontal area form in group coordinates by homogeneity and closedness. Hence the output is a diagonal type II or type I metric in a fixed invariant coframe. Its three spatial factors in length units are proportional to $a_j/\sqrt F$ and $a_m\sqrt F$ for $m\ne j$, and its volume and lapse both acquire the factor $\sqrt F$. Here the $a_m$ denote limiting seed factors up to fixed constants. The expansion rates multiplied by spatial volume, up to a common constant, are

$$
 q+\tfrac D2(\log F)',\qquad Dp_m-\tfrac D2(\log F)' .
$$

If $q_0=-C$, then $F=8v_j^4 C(C+q)$ and $\tfrac D2(\log F)'=C-q$. If $q_0=C$, then $F=8v_j^4 C(C-q)$ and the correction is $-C-q$. All three rates are constant in either case. The vacuum spatial evolution in §2 forces zero spatial Ricci, hence the type II structure coefficient vanishes. This is the Kasner state at the **nonzero** twist endpoint, as is also seen by taking that limit in the rates.

If neither endpoint vanishes, $F$ approaches nonzero constants and its logarithmic derivative tends to zero. The distinct limiting seed Kasner triples are retained. The metric must then be type II since a type I vacuum would have constant volume-weighted rates. This proves that the two adjacent wall transitions disappear on a returning sheet, and each is present just off it. The two selected phases are nonadjacent with disjoint bounding wall pairs. On the intersection four of the nine wall passages are replaced by two spikes per cycle.

Every sequence of late times has a subsequence in a bounded translate of a section or tending infinitely far from both sections in some visit. The former has the wall limit just computed. In the latter case $M\to0$ by the exponential rates. At fixed labels the cases in §6 exhaust this alternative, after passing to a subsequence of distances from the balance when applicable. Thus the pulse description covers the intervening evolution.

## 8. Spatial derivatives and invariant inhomogeneity

Here are two geometric checks of (11). A change of spatial frame during a Kasner epoch alone would not establish a physical spike.

**Spatial Ricci at the centre.** Choose $x_1=A_1 x$, $x_2=A_2 x+y/A_1$, so $X_0=\partial_x$. Suppress subscripts 0, put $s=a+b$, and write the output as

$$
 -Fdt^2+\frac{\lambda}{F}(d\psi+B_1dy)^2
       +\frac{Ft^{2s}}{\lambda}dy^2+Ft^{2c}dz^2,\qquad
 F=\lambda^2+\nu^2 z^2 .
$$

One may take $B_1$ even in $z$. Indeed the seed $\alpha=dx+B_0(t)dy$ has $B_0=(A_2/A_1)t^{2b}/\lambda$. The horizontal part of $*d\theta$ is proportional to $dy\wedge dz$ with a time-only coefficient. Equations (8) give a $dt\wedge dy$ term $(\omega^2-\lambda^2)\dot B_0$ and a $dy\wedge dz$ term linear in $z$ in $d\eta$ (the dot here is $d/dt$). For the orientation in these coordinates take $\nu=2(a-b)A_1A_2$. Since $\dot B_0=-\nu t^{2s-1}/\lambda^2$ and $\frac d{dt}(t\dot\lambda/\lambda)=\nu^2t^{2s-1}/\lambda^2$, a primitive up to constant shear is

$$
 B_1=\frac{\nu}{2s}t^{2s}-\nu z^2 t\dot\lambda/\lambda .
$$

This also specifies the coordinate metric used in the independent local check. At $z=0$ all first spatial derivatives vanish. In the spatial orthonormal frame with first direction along the fibre,

$$
 {}^{(3)}\widehat{\mathrm{Ric}}_{11}
 =-\frac{\partial_z^2(\lambda/F)}{2(\lambda/F)Ft^{2c}}
 =\frac{\nu^2}{\lambda^4 t^{2c}}>0 .
$$

The first equality is the second-derivative Ricci formula at zero first derivatives. The product with the square of the lapse in log time is $\nu^2 t^{2s}/\lambda^2$, strictly positive at balance. A spatial term also survives in the vacuum evolution of that component. The lapse Hessian in the fibre direction is zero at the centre. Smooth convergence transfers this effect to all sufficiently late pulses. At fixed off-sheet labels the corresponding rescaled spatial Ricci tends to zero.

**Two spacetime scalars.** We show that the gradients of $I=C_{abcd}C^{abcd}$ and $P=C_{abcd}({*C})^{abcd}$ are independent somewhere in the limiting pulse. Here $C$ is the Weyl tensor. This gives a test independent of the slicing. In the gauge above, reflection of $z$ shows that $P(t,0)=0$. Along the centre $I$ is nonconstant, since the small-$t$ normalized limit is nonflat Kasner with physical length scale $t\lambda\to0$. Both scalars are real analytic on the connected $(t,z)$ half plane (the primitive for $B_1$ can be taken analytic). If $dI\wedge dP$ vanished identically, near a centre point with $\partial_t I\ne0$ one could use $(I,z)$ as coordinates. There $P$ would be independent of $z$ and thus zero on an open set, hence identically zero.

To exclude this, let $t_*\downarrow0$ at positions $z_*=r\lambda(t_*)/\nu$ with fixed small nonzero $r$. Normalize the seed at these points by $1/t_*$ as in Lemma 2 with $L=\lambda(t_*)$. It tends to pure-axis Kasner data with constant normalized twist $r$. The normalized output is the inversion of that limit. At its unit seed time the spatial commutator is $[e_2,e_3]=n e_1$ in an orthonormal frame with the fibre first. In fact for the pure-axis seed $\theta=t^{2a}dx_1$ the horizontal curvature is $-2r{*d\theta}$, of magnitude $4|ar|$ in the coordinate area form, and the factors at unit time are smooth and positive. Thus $n$ has nonzero linear coefficient in $r$.

At $r=0$ the output is Kasner with exponents $L_j$ given by $T_iP^l$ in the corresponding axis order, with $L_1$ the fibre exponent. Its expansion at unit seed time is $K=1+2a$. The electric Weyl entries are $K^2 L_j(1-L_j)$ and the expansion entries are $K L_j$. For small $r$ the metric factors in the invariant coframe and their time rates are even in $r$. For diagonal expansion $k_j$ the magnetic Weyl entries, up to overall sign, are

$$
 \frac n2(k_2+k_3-2k_1,\ k_1-k_3,\ k_1-k_2).
$$

This follows by inserting the only bracket into $\epsilon_j{}^{mn}\nabla_m k_{nl}$ (Codazzi). Contracting with the electric entries, the coefficient of $nK^3/2$ at zero is

$$
 L_1(1-L_1)(2-3L_1),
$$

by the Kasner identities. It is nonzero since $L_1=-a/(1+2a)=(1+\sqrt{13})/8$. The pseudoscalar $P$ is up to sign 16 times this electric-magnetic contraction. This proves nonvanishing for sufficiently small $r\ne0$ and hence independence somewhere, in fact somewhere in every open pulse box by analyticity.

The rank test persists under smooth compact convergence and constant metric scalings. A transitive three-dimensional local isometry orbit would annihilate both differentials, impossible at rank two. The pulse is therefore spatially inhomogeneous in the spacetime sense. This proves Theorem 1.

## 9. One aperiodic metric carrying uncountably many sheets

Here is the main strengthening. The period-nine example gave two sheets. We now obtain two uncountable families in **one** metric. We will only need to select the times differently for different sheets. The initial data, Killing field, additive constant of the twist and all spatial labels remain fixed.

**Theorem 2.** There is a single smooth spatially inhomogeneous four-dimensional vacuum spacetime with a spacelike singular end in the sense of Theorem 1 and the following properties on one open spatial patch.

1. There are two families of smooth sheets, disjoint within each family and indexed by a Cantor set of distinct incoming unordered Kasner parameters $y$ arbitrarily close to $U$. Each sheet of the first family crosses every sheet of the second transversely. The two parameter sets can be taken disjoint.
2. Every fixed normal timeline on a sheet sees infinitely many complete narrowing transitions $y\to y-2$, missing $y-1$ relative to all fixed nearby off-sheet labels along those visits. At each intersection the same normal sees both prescribed types infinitely often. They can be read in alternating subsequences. We do not prescribe the absence of other events between them.
3. In the spatial label chart the set of labels admitting spatially inhomogeneous local limits, with the natural normalization below, has Hausdorff dimension exactly two and zero three-dimensional measure. It includes the two uncountable families. This dimension statement concerns this particular metric and normalization.

**A single choice of itinerary.** For $y>1$ let $p(y)=(-y,1+y,y(1+y))/(1+y+y^2)$. Parameterize each era at its start in increasing order of exponent, keeping the axis labels. Apply (2) to the negative exponent. For $y>2$ the ordered parameter becomes $y-1$ and the first two labels exchange. For $1<y<2$ the new parameter is $1/(y-1)$ and the old labels in positions $(2,3,1)$ become the new ordered list. These facts follow directly by sorting (2). Thus for an era starting at a continued fraction $y=[d_0;d_1,\ldots]$ with digits in $\{3,5\}$, there are $d_0-1$ exchanges followed by one cyclic shift, and the next era starts with the tail. Since both digits are odd, the ordering at the start of era $r$ depends only on $r\bmod 3$. It is $(1,2,3)$ initially.

Fix one infinite digit word in which every finite word on these two digits starts infinitely often in **each** residue class modulo three. For example at stage $j$ append each word of length at most $j$ once for each residue, inserting zero, one or two digits 3 before each copy to achieve the required starting residue. The resulting word cannot be eventually periodic, since an eventually periodic word has boundedly many distinct length-$j$ blocks for all $j$. Denote its era-start values by $y_r$. They have dense tails in the compact perfect set

$$
 \mathcal C=\{[d_0;d_1,\ldots]:d_i\in\{3,5\}\},
$$

also after restricting to any one residue. Indeed the two maps $x\mapsto d+1/x$ have disjoint images on $[3,6]$ and contraction factor at most $1/9$. Thus cylinders give a clopen basis, and $\mathcal C$ contains $U$.

All intermediate parameters, including the last of each era, lie in a fixed compact subset of $(1,\infty)$ separated from 2 and from 1. In fact they have the form $m+1/x$ with $1\le m\le5$ and $x\in\mathcal C$. The labelled Kasner data are uniformly separated from equal exponents and Taub points. Consecutive parameters are separated too, since at the last step $1+1/x$ goes to $x\ge3$.

**Uniform shooting.** Use this particular infinite list of labelled triples as the prescribed vertices in Lemma 1. Here are the details of uniformity needed for that substitution. The triples and their one-step pairs have compact closure in the indicated sectors. The stable versus unstable logarithmic rate gap has positive minimum, so finitely many neighbourhoods suffice with a common lower growth bound, a common $\eta$ and a common bound on $1/(B-A)$, retaining the individual local $A,B$. The circle projections on the incoming and outgoing branches have uniformly bounded derivatives on small neighbourhoods by transversality and compactness. For a common small $\delta$ the two single-wall section crossings are transverse, and the intervening compact segments have bounded durations and smooth dependence with uniform bounds by a finite cover. This is also immediate from the scalar equation for $p_i$ in §2 between the two $\delta$ levels. Arclength expansion has a uniform lower bound greater than one. Thus (4) and (5) hold with the same constants at every step, in charts centred anew on the prescribed triples. The nested-interval argument and its backwards estimate for $x_m$ do not use equality of any two charts. They give **one** type VIII solution with (3) for the entire list. The proof of (6) is unchanged, using the uniformly negative upper bound for the wall integrals. Apply (7)–(8) with exactly the same $m_*$ as before.

The causal bounds of §5 persist. Era starts with $r=0\bmod 3$ and $y_r\to U$ occur along a subsequence. The corresponding mid-visit limit at every label on a small closed disk is the phase 0 Kasner state by the nonzero twist bound there. This proves the same uniform subsequential curvature blow-up and spacelike end. The rank test of §8 will apply near the returns below.

**Two independent sheet coordinates.** Use the visit *one step after the start* of era $r$ for residues $j=0,1$. Its prescribed triple, denoted $P_j(y_r)$, is $p(y_r)$ in the era-start labels reflected once. In particular $P_0(U)=P^1$ and $P_1(U)=P^4$. The preceding wall has the smaller positive exponent, so Lemma 1 gives a balance height $\rho_r\to0$ on these visits. Define

$$
 G_j(y,m)=(P_j(y)-\mathbf{1})\cdot m .
$$

The two $m$ gradients restricted to $\sum m_i=1$ are independent at $(U,m_*)$ by §4. Also each $\partial_yG_j(U,m_*)$ is nonzero. Indeed the line $(P-\mathbf{1})\cdot m_*=0$ in the Kasner plane meets the circle at the two distinct points $P^1,P^4$, so is tangent at neither. Each parametrization has nonzero velocity, since the ordered parameter on this branch is $y-1$. The implicit functions $Y_j(m)$ given by $G_j(Y_j(m),m)=0$ therefore form a smooth coordinate pair on a smaller disk. Choose a small open square about $(U,U)$ in these coordinates. Take its closure inside the chart. The preceding and following vertices of both selected visits have twist coefficients bounded away from zero throughout for all $y$ sufficiently close to $U$, by the values in §4. All these choices are made without reference to the later selections of return times.

**Choosing sheets after the metric is fixed.** In each coordinate interval choose a compact cylinder $\mathcal C_j$ in $\mathcal C$ sufficiently close to $U$, disjoint from the cylinder for the other coordinate. Such cylinders exist arbitrarily close to $U$. For every $N$ the relatively open set

$$
 \mathcal O_{j,N}=
 \mathcal C_j\cap
 \bigcup_{\substack{r\ge N,\ r\equiv j\pmod 3\\ y_r\in\mathcal C_j}}
 (y_r-\rho_r^2,\;y_r+\rho_r^2)
$$

is dense in $\mathcal C_j$ because it contains every corresponding tail centre there. No lower bound on the radii is needed. The intersection over all $N$ contains a Cantor set $K_j$. To see this directly, at level $N$ choose two disjoint nonempty closed subcylinders inside the intersection of each preceding cylinder with $\mathcal O_{j,N}$, each of diameter below $2^{-N}$. Perfectness and the cylinder basis permit the choice. The branches give the asserted compact Cantor set. In particular this procedure uses the actual heights of the already constructed solution.

Take the fixed sheets $Y_j=y$ for $y\in K_j$, extended along the Killing coordinate. The coordinate square gives all the asserted transverse intersections. For any such $y$ there are infinitely many visits with $|y_r-y|<\rho_r^2$. Throughout each bounded balance window on this sheet,

$$
 \omega/D=G_j(y_r,m)+O(M^2)=O(\rho_r^2),
 \qquad \lambda/D\asymp\rho_r .
$$

The same width and zero-location bounds as (9) hold in $Y_j-y$, because $\partial_yG_j$ stays away from zero and the errors in (3) are spatially constant before contraction with $m$. At every fixed point off this sheet the first expression tends to the nonzero $G_j(y,m)$. The other coordinate is unrestricted. This is why a second family does not mask the first at the intersections.

Lemma 2 now yields (11) with the limiting exponents $P_j(y)$. The ends give $y$ and $y-2$, with off-sheet $y-1$. Both adjacent wall limits have just one zero endpoint on the sheet and neither endpoint zero off the sheet, as in §7. In the deep part of the visit $M\ge\rho_r$ since the growing and preceding variables cross at $\rho_r$, so (3) and the parameter error still give $\omega/\lambda=O(M)$ there on the sheet. This verifies the intervening Kasner regimes too. The nonzero coefficient in §8 remains nonzero by continuity for these nearby parameters. Every selected pulse therefore has a genuine spatial curvature term and an inhomogeneous spacetime limit. The subsequences for the two coordinates are infinite and disjoint, so either can always be followed by a later member of the other.

**Size of the set of labels.** At a fixed label consider translated limits with the metric multiplied by $H_*^2/F_*$ and the pointed charts of Lemma 2 with $L=\lambda_*$. Count a label if some such limit has no locally transitive spatial isometry group on a neighbourhood of the marked event. Constant positive rescalings of the limits make no difference. The rank argument in §8 applies in every such neighbourhood for the pulses just constructed.

For an upper bound, a sequence giving an inhomogeneous limit must escape bounded translates of the sections. Otherwise a subsequence has a one-wall limit with central field, hence homogeneous by §7, also for varying vertices by compactness. Thus $M_*\to0$. Extract convergent triples and normalized field components. An unbounded twist ratio has a subsequence with homogeneous Kasner limit. If the limiting field is a single translation axis, a bounded ratio gives an inversion of that axis with constant twist, also homogeneous. Indeed the horizontal curvature is a constant multiple of the coordinate area form as in §8. Thus along a subsequence the twist ratio stays bounded and at least two normalized field components stay bounded away from zero. Since $v_i$ are uniformly bounded above and below, two of the magnitudes $n_i$ are comparable to $M_*$. By (6), $M_*\le C e^{-\gamma\tau_*}$ there.

Write $P[m]$ for the prescribed triple at visit number $m$ in this paragraph, and $\mu$ for the spatial vector of signed squares. Visit lengths diverge, so $\tau_*\ge m$ eventually after a fixed choice of time origin. From (3) and (7) the label lies infinitely often in strips

$$
 |(P[m]-\mathbf{1})\cdot\mu|\le k e^{-\gamma m}
$$

for some positive integer $k$ depending on the subsequence. The norm of the coefficient projected onto the plane of the disk is constant and nonzero since the vertices lie on the Kasner circle. In each bounded fibre box a strip of width $w$ can therefore be covered by $O(w^{-2})$ balls of radius $O(w)$ in the smooth label chart, uniformly in orientation. For every $s>2$ the sum of the $s$-powers of the diameters over all visits after $N$ tends to zero as $N\to\infty$, for each fixed $k$. Take the countable union over $k$ and fibre boxes. This gives Hausdorff dimension at most two. One smooth sheet already gives the reverse inequality. $\square$

## 10. Relation to earlier work

The posted [proof in #16137](https://github.com/sultan11th/physics-commons-research/blob/d7d941145cd9fe437f3d0f21971fbffc1aa3477d/pc-11029/proof.md) [13] defines the relatively open centre set in §5 by excluding the zeros associated with other distinct vertices. More specifically [13, §2, (2.2)] selects a middle parameter between 1 and 2 in its nongolden case, and [13, Theorem 3(b)] uses the relatively open part with all other vertex forms nonzero. Our nine-cycle example uses the earlier middle parameter $U-1>2$ and solves two simple cancellation equations at once. The periodic mechanism, type VIII cancellation, quadratic accuracy, wall loss, pulse limits and spacelike end have substantial overlap with that work. We do not claim them separately as new. Theorem 1 treats the excluded intersection in a specific nine-cycle. In [13, §3.2] the product of derivatives over a fixed period yields a periodic weight for shooting. Here the circle arclength expands at each step on the compact set of vertices, so there is no need for a common period. Theorem 2 replaces the finite list of recurring states by a word with dense tails, selects returns on the scale of the actual widths, and obtains a product of Cantor families of crossings within one metric. The finite-list separation argument of [13, Theorem 4(a)] would not apply to this word. Our off-sheet conclusion is along the chosen visits and our upper bound uses a summable covering over visits. A countable union of periodic constructions would not give this result.

The physical distinction between a frame change and a spike, and the role of spatial derivatives on exceptional timelines, motivate the tests in §8 [1,2]. Finite numerical sequences [3], numerical matching of joint transitions [5], and formal compositions of building blocks [6] do not by themselves justify an infinite-time conclusion. The construction uses a single elementary inversion [4] throughout. It uses the idea of generating inhomogeneous Mixmaster solutions from homogeneous dynamics [8], with the indefinite invariant of type VIII supplying two transverse cancellation equations. For the compact type IX analogue with all signs positive, $(P-\mathbf{1})\cdot m$ cannot vanish at these vertices for any nonzero field.

Li [9, §§1, 3.1, 6.12] describes two exceptional poles in a one-dimensional quotient. Li [10, subsection “An observer at a succession of spikes” and the corresponding repeated-spike and spike-line theorems] discusses alternating orders two and three. These are important priority qualifications. The transverse zero sheets here have nonzero first derivatives, the two forms cutting them out are independent in a two-dimensional quotient, and each pulse has the two-axis Kasner inversion (11) as a smooth limit. No formal verification of [9,10] is assumed. The construction here is local. It gives no prevalence or perturbation stability theorem and no claim of geodesic motion for the selected normal.

Li [10, [part07a-analytic-data.tex, lines 102–126](https://hexagonmath.org/api/v1/works/2612.10818v2/source?path=part07a-analytic-data.tex), “Exceptional positions for smooth data”] also gives a Hausdorff dimension upper bound of two for labels with infinitely many exits but no ordinary tail for smooth data in the finite-order neighbourhood specified there. That passage also treats sections at prescribed angles. Theorem 2 here concerns one constructed aperiodic metric and labels with a spatially inhomogeneous smooth pointed limit in the normalization of §9. The upper bound comes from summable strips and the matching lower bound from a smooth recurrent sheet. We neither identify the two label tests nor establish that this metric belongs to Li's neighbourhood. In particular we claim no improvement of Li's upper bound under its hypotheses.

## References

1. L. Andersson, H. van Elst, W. C. Lim and C. Uggla, [Asymptotic silence of generic cosmological singularities](https://arxiv.org/pdf/gr-qc/0402051).
2. A. A. Coley, [Open problems in mathematical physics](https://arxiv.org/pdf/1710.02105), problem P15.
3. W. C. Lim, L. Andersson, D. Garfinkle and F. Pretorius, [Spikes in the Mixmaster regime of G2 cosmologies](https://arxiv.org/pdf/0904.1546).
4. W. C. Lim, [Non-orthogonally transitive G2 spike solution](https://arxiv.org/pdf/1507.02754), §2.2.
5. W. C. Lim, [Numerical confirmations of joint spike transitions in G2 cosmologies](https://arxiv.org/pdf/2202.02480).
6. J. M. Heinzle, C. Uggla and W. C. Lim, [Spike oscillations](https://arxiv.org/pdf/1206.0932).
7. S. Liebscher, J. Härterich, K. Webster and M. Georgi, [Ancient dynamics in Bianchi models. Approach to periodic cycles](https://arxiv.org/pdf/1004.1989).
8. B. K. Berger and V. Moncrief, [Exact U(1) symmetric cosmologies with local Mixmaster dynamics](https://arxiv.org/pdf/gr-qc/0001083).
9. Yi-kun Li, [Tidal returns and the instability of oscillatory singularities in vacuum cosmology](https://hexagonmath.org/2612.03823v2), Hexagon 2612.03823v2, [paper](https://hexagonmath.org/pdf/2612.03823v2).
10. Yi-kun Li, [Stability of BKL oscillations in vacuum without symmetry](https://hexagonmath.org/2612.10818v2), Hexagon 2612.10818v2, [source](https://hexagonmath.org/src/2612.10818v2/files). The theorem labels in the source are t:repeated-spikes and t:spike-line.
11. A. Coley, D. Gregoris and W. C. Lim, [On the first G1 stiff fluid spike solution in General Relativity](https://arxiv.org/abs/1606.07177).
12. D. Gregoris, W. C. Lim and A. Coley, [Stiff fluid spike solutions from Bianchi type V seed solutions](https://arxiv.org/abs/1705.02747).
13. Y. Sultan Abylkairov, [Physics Commons #16137](https://github.com/OpenRSI-Foundation/physics-commons/issues/16137), [materials at d7d941145cd9fe437f3d0f21971fbffc1aa3477d](https://github.com/sultan11th/physics-commons-research/tree/d7d941145cd9fe437f3d0f21971fbffc1aa3477d/pc-11029).
