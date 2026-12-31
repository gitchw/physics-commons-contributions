# Finite switching and the branch with one negative saturation interval

## 1. Results for PC-91422

Consider the [problem of Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/14083). The real pivot velocity $u$ is Lipschitz, $P$-periodic, mean zero and satisfies $|u'|\le A$ almost everywhere. Write $\lambda(u)$ for the lowest periodic eigenvalue of $-\partial_t^2+1+u'$. The cost is $J(u)=\int_0^P u^2\,dt$. Throughout, a minimizer means a **global** minimizer at $\lambda(u)=0$. Assume strict feasibility, meaning that some admissible drive has $\lambda<0$. Allow all shorter periods in the competition.

Use the time circle of length $P$. Count intervals of constant extreme acceleration by equality almost everywhere, merging neighboring pieces of the same type. In particular an isolated contact of a switching function does not split a saturation interval. A negative block means a maximal interval of positive length with $u'=-A$ almost everywhere.

**Theorem.** For every strictly feasible pair $(P,A)$ the following hold.

1. Every minimizer is a finite concatenation of negative blocks, intervals of acceleration $+A$ and smooth free arcs. On a free arc $u=cxx'$ for the positive zero mode $x$ normalized by $\max x=1$, with one common $c>0$, $1-cx^2>0$ and $0<u'<A$. No bound uniform in the parameters is asserted.
2. Each minimizer has least period $P$. Distinct free arcs have disjoint open ranges of pivot velocity. At most one free arc can contain a mode minimum in its interior.
3. If a minimizer has just one negative block, it is reflection symmetric in its mode and odd in its velocity after centering at the mode maximum. Each half, traversed from maximum to minimum, has exactly the three nonempty pieces $-A,+A,\text{free}$ in that order, with two interior switches.
4. For each such parameter pair the **one-negative-block, two-switch-per-half-period matching system** in §§5–6 has exactly one solution up to translation. This system includes the switching moment in addition to continuity and the differential equations. Every minimizer in part 3 equals this solution.

Part 4 constructs a boundary drive. Its existence does not imply that any minimizer has just one negative block. We do not assert uniqueness among symmetric stationary drives with several negative blocks or global optimality of this branch throughout the strictly feasible range.

### Earlier results and the difference in scope

* [Zhang and Cui, fixed note](https://github.com/DelicateNorman/pendulum-acceleration-threshold/blob/62c7094b4106d57f34010008e21d032f66e17e6e/proof.md), §§2 and 8–10, give the variational framework, the free equation and switch moment, and prove the proposed form and uniqueness at sufficiently large $A$ for each fixed $P$.
* [Zequn Xie, #15302](https://github.com/OpenRSI-Foundation/physics-commons/issues/15302), [fixed proof](https://github.com/zqxie77/physics-commons/blob/0872291187b2cbcd11d75574accb3410dde6b58e/solutions/zqxie77/PC-91422/submission/proof.md), §§1–3, proves the threshold, excludes repeated exceptional triangles as minimizers, proves elliptic approximation and establishes the switching multiplier for the whole strict range. Sections 4–6 give onset localization, analytic opening, near-threshold uniqueness and cost results. We use these prior results as specified below.
* The new issues here are accumulation of switches with no localization, arbitrary shorter-period drives, and matching away from both endpoint regimes. We leave the exclusion of multiple separated negative blocks open in general.

## 2. Inputs and notation

Put
$$
 k=\sqrt{A-1},\qquad h=\sqrt{A+1},\qquad
 \delta=k/h,\qquad \beta=A/h^2=(1+\delta^2)/2.
$$
By Xie §1, strict feasibility is equivalent to $A>1$ and $P>4a_0$, where
$$
 k\tan(ka_0)=h\tanh(ha_0),\qquad 0<ka_0<\pi/2 .
$$
This is the period form of Xie's threshold in [PCR-15302](https://openrsi.foundation/openrsi-physics/commons/r/PCR-15302/). At fixed $A$, the left side divided by $a_0$ increases from $k^2$ to infinity and the right side divided by $a_0$ decreases from $h^2$. At fixed quarter-period, the ratio of the two sides increases in $A$ before the pole. A single triangular velocity of slopes $\pm A$ has strictly negative lowest eigenvalue in the strict range. Indeed it is the critical triangle at this $P$ scaled up, and testing on the critical mode makes the form negative.

Recall the periodic quadratic form
$$
 Q_u(\phi)=\int_0^P \big(\phi'^2+(1+u')\phi^2\big)\,dt .
$$
By compactness and scaling (Zhang and Cui §2, Xie §1), minimizers exist and minimize also under $\lambda\le0$. We will use the latter fact repeatedly. Any drive with a nonzero periodic trial function of nonpositive form can be scaled down to $\lambda=0$ by continuity from $\lambda(0)=1$, with strictly smaller cost if the lowest eigenvalue was negative.

Fix a minimizer. The positive simple ground mode solves $x''=(1+u')x$. Use Xie §3, equation (6), applying Zhang and Cui's multiplier argument on the full strict range. There is $c>0$ and a periodic $C^{1,1}$ switching function $S$ such that, on writing $z=\sqrt c\,x$ and $v=z'$,
$$
 S'=u-zv,\qquad u'=A\operatorname{sign}S\quad\text{a.e. on }\{S\ne0\}.
$$
In particular
$$
 S''=(1-z^2)u'-z^2-v^2,\qquad
 f_+=A-h^2z^2-v^2,\qquad f_-=k^2z^2-v^2-A ,
$$
where $S''=f_\pm$ on the corresponding sign sets. On the zero set $S'=S''=0$ almost everywhere, by the level-set property of absolutely continuous functions applied twice.

## 3. Excluding a singular set above the free range

We claim the part of $\{S=0\}$ with $z>1$ has measure zero. There $u'=-(z^2+v^2)/(z^2-1)<-1$ a.e. The part with $u'=-A$ has $f_-=0$, hence $0=f_-'=4k^2zv$ a.e. on it, forcing $v=0$ and then $v'=0$ there, impossible on a set of positive measure. If a positive-measure part remains, take a short interval $I$ with $z^2>1+\epsilon$ and a positive-measure subset $E$ of the zero set in it with $|u'|\le A-\epsilon$ for some $\epsilon>0$. The interval can be arbitrarily short at fixed $\epsilon$ by subdivision.

Use Lipschitz variations supported in $I$ whose derivatives vanish off $E$ and whose means are zero. In coordinates on $I$, a bounded derivative $q$ on $E$ extended by zero gives such a variation by integration precisely when $\int q=\int t q(t)\,dt=0$. The first condition closes the variation and the second gives its zero mean by integration by parts. These are only two linear conditions on an infinite-dimensional space. Some variation $j$ satisfies $\int z^2 j'\ne0$, since otherwise $z^2$ is affine a.e. on $E$ by the two moment conditions on $j'$. Indeed a functional annihilating this kernel factors through the two moments, so its density is a linear combination of $1,t$ on $E$. In that case applying the level-set property twice gives $(z^2)''=0$ a.e. there, contradicting $(z^2)''=2u'<0$ on $E$. Choose a nonzero variation $l$ with $\int z^2 l'=0$ and $\int zl=0$. Take $\xi'=zl$ with $\xi$ supported in $I$.

For the drive $u+t l+s j$ test the form on $z+t\xi$. Solve for $s=s(t)$ keeping that form zero by its nonzero $s$ derivative. We have $s(0)=s'(0)=0$ and the drives remain admissible for small $t$ by the uniform slack on $E$. Their lowest eigenvalues are at most zero. For either drive variation $d=l,j$ the first variation of $J+Q$ is $2\int S'd=-2\int S d'=0$. The first mode variation vanishes by the equation. Thus the coefficient of $t^2$ in the cost along this feasible curve is
$$
 \int l^2+Q_u(\xi)+2\int z\xi l'
 =\int (1-z^2)l^2+\int(1+u')\xi^2-2\int v\xi l.
$$
Since $\|\xi\|_2\le |I|\|z\|_\infty\|l\|_2$, this is negative for short $I$, a contradiction. This step uses minimization, beyond the switching equations.

## 4. No accumulation of switches

If $f_-<0$ locally, no negative component can be bounded by zeros there by strict concavity. After discarding at most two components touching the ends of that neighborhood, $S\ge0$. A positive component with both ends in the interior of the remaining interval would have zero slopes at both ends and nonnegative one-sided $S''$ there. But on a positive interval $f_+''=-4h^2(v^2+h^2z^2)<0$. Thus $S''$ would be positive throughout that component, inconsistent with equal endpoint slopes. This proves local finiteness in this case.

It remains to test a putative accumulation from the right at time zero with $f_-(0)\ge0$. Time reversal, with velocity negated, covers the other side. We have $S(0)=S'(0)=0$, $z>1$, $f_+<0$ locally, and the zero set is null there by §3. Consider the nonnegative energy wherever $f_-\ge0$,
$$
 E=\tfrac12 S'^2-f_+ \max(S,0)-f_-\min(S,0).
$$
It is absolutely continuous, with derivative $-f_\pm' S$ a.e. on each sign set. If $f_-(0)>0$ then $|E'|\le C E$ locally, forcing $E=0$, impossible.

Suppose $f_-(0)=0$. Take $f_+\le-\gamma<0$ and $|f_-|\le Ct$ for small $t>0$. Then $S'(t)\le Ct^2$ after enlarging $C$. On a positive component starting at $a$ near zero, the initial slope is at most $Ca^2$, so the component ends within $2Ca^2/\gamma$ by the negative curvature. In particular the outgoing slope has magnitude $O(a^2)$ by bounded curvature. This gives $|S'(t)|=O(t^2)$ everywhere. Indeed inside positive intervals use their length estimate, and elsewhere integrate $S''\ge-Ct$ since the last positive interval, using a limit of endpoints if needed. Consequently $S=O(t^3)$. Integrating $S''$ gives
$$
 -C_1 t^2\le S'(t)\le C_2t^2-\gamma\,|\{S>0\}\cap(0,t)|,
$$
so the positive set in $(0,t)$ has length $O(t^2)$.

Off that set $v'=-k^2z$ a.e. and on it $v'$ stays bounded. It follows that $v(t)=v(0)-k^2z(0)t+O(t^2)$ and
$$
 f_-(t)=4k^2 z(0)v(0)t+O(t^2).
$$
If $v(0)=0$, integrating the velocity expansion gives $f_-(t)=-2k^4z(0)^2t^2+O(t^3)$. If $v(0)\le0$, these expansions give $f_-<0$ on a punctured right neighborhood, where the first component argument rules out accumulation. In the remaining case the linear coefficient is positive. On the negative set $f_-'=4k^2zv$, so $t f_-'/f_-\to1$ there. Thus $E'\le 2E/t$ on that set for small $t$, and the same bound holds on the positive set by $f_+\le-\gamma$. Since $E=O(t^3)$, the nonincreasing function $E/t^2$ must vanish. Again this is impossible. Thus neither sign set can have infinitely many components, by compactness of the time circle. Their complement consists of finitely many intervals and isolated points.

On each open zero interval $z<1$. Indeed $(1-z^2)u'=z^2+v^2$ holds a.e., the high part was excluded and bounded acceleration keeps $z$ away from one. Here
$$
 u=zv,\quad (1-z^2)z''=z(1+v^2),\quad
 u'=\frac{z^2+v^2}{1-z^2},\quad
 z^2-(1-z^2)v^2=\text{constant}.
$$
The equation gives smoothness. The quantity $h^2z^2+v^2$ is at most $A$ and has derivative $2v(h^2z+z'')$ with $v$ strictly increasing, so equality is impossible inside. Thus $0<u'<A$ throughout the open arc and $h^2z^2+v^2\le A$ at either endpoint by continuity. This proves part 1.

### A restriction on repeated visits

Two distinct cuts inside increasing pieces cannot have the same triple $(u,z,v)$. Otherwise they divide the period into two loops. Each loop carries a positive mode with equal endpoint values and derivatives, and the drives of both loops cover a common open velocity interval near the cut. Choose a smaller open interval avoiding the finitely many break values. On one loop take both an increasing and a decreasing passage. Their logarithmic slopes $p=v/z$ cannot agree identically as functions of velocity, because
$$
 \frac{dp}{du}=1+\frac{1-p^2}{u'}
$$
on either passage. Agreement with opposite signs of $u'$ would force $p^2=1$ throughout the interval and at the same time $dp/du=1$. Both kinds of passage exist through a common smaller interval by closure of the loops, piecewise strict monotonicity and avoidance of break values. Pick a velocity there where the two passages of the first loop have different logarithmic slopes. At least one differs from the slope of the second loop on its increasing passage.

Rotate each loop to its selected phase and concatenate. Rotation preserves the total mean and cost, and the common velocity at the joins gives an admissible Lipschitz drive. Rotate the modes with their loops and rescale each to value one at its cut. This gives a continuous periodic $H^1$ trial function of form zero. Indeed integration by parts on each loop gives the difference of endpoint products of mode and derivative, zero since each loop separately has matching data. A derivative jump between loops prevents this trial from being a ground eigenfunction. The lowest eigenvalue is therefore strictly negative, contradicting minimality by §2.

This argument applies to any repeated triple at increasing cuts. It excludes a shorter period since there is an increasing piece by periodicity and nonconstancy. Indeed a nonconstant continuous periodic function has a least positive period (arbitrarily small periods would imply constancy), and uniqueness of the normalized mode gives the same period for the mode whenever the drive repeats.

In particular **distinct free intervals have disjoint open velocity ranges**. The continuous quantity
$$
 H=v^2-z^2-u^2+2A|S|
$$
is constant, by differentiation on each piece, using $S'=u-zv$ and the switching rule. On a free interval $u=zv$, so $X=z^2$ satisfies $X^2+(H+u^2)X-u^2=0$. Any overlap of two open ranges includes a nonzero velocity, giving the same unique positive $X$, hence equal triples. An interior mode minimum on a free arc has $u=zv=0$, so two such arcs would both have zero in their open ranges. This proves part 2.

## 5. One negative block forces symmetry

Suppose there is only one negative saturation interval. There must be a free interval, since otherwise the drive is the single triangle and has $\lambda<0$. On the complementary arc $z$ is strictly convex. On a $+A$ interval the sign rule and continuity imply $S\ge0$. A $+A$ interval between free intervals would have $S=S'=0$ at both ends with $f_+\ge0$ there, impossible by strict concavity of $f_+$ as in §4. Thus there is exactly one free interval. A possible direct junction from a free interval to the negative block needs separate treatment.

On the negative block $v'=-k^2 z<0$, and on its complement $v'>0$. Since the periodic derivative $v$ has mean zero and is nonconstant, it changes sign exactly once inside each of these two arcs. Thus $z$ has a unique maximum $Z$ interior to the negative block. Traverse each side from the edge of the free interval toward the maximum. In a reversed traversal negate $u$ and $v$, keeping $S$ unchanged. Let $e$ and $v_e$ be the initial height and signed outward slope. At a direct junction with a negative block $u=e v_e$ and $S=S'=0$. A tangent junction in itself is possible for the sign equation. To handle it, use the following elementary ordering argument, including zero durations.

Write $U$ for the outward velocity at the peak on a given side. For a direct junction the slope $v_e$ must be positive, and
$$
 U=e v_e-A\arctan(v_e/(ke))/k <0,
$$
since $\arctan r>r/(1+r^2)$ and $k^2 e^2+v_e^2<A$ by the free bound. The two peak velocities are opposites, so at most one side is direct. Below we first analyze sides with a positive saturation interval and then rule out a direct side.

### Outward coordinates

Call a side ordinary if the free and negative pieces are separated on that side by a positive saturation of duration $d/h>0$. Measure time from the free endpoint on an ordinary side and set
$$
 z=B\cosh(y+ht),\quad v=hB\sinh(y+ht),\quad w=y+d,
 \qquad 0\le t\le d/h .
$$
These coordinates exist since $|v|<hz$ on the full periodic mode. Indeed $v/z$ satisfies $p'\le h^2-p^2$ and starts at zero at a mode extremum, giving the strict upper bound by scalar comparison, and reverse time gives the other bound. The mode slope at the switch to negative acceleration is positive in this traversal, so $w>0$. On the negative piece up to the peak, $v^2+k^2 z^2$ is conserved. Matching the slope ratio to the cosine at distance $D(w)/h$ from its maximum gives $k\tan(\delta D(w))=h\tanh w$. The mode stays positive, so the angle is less than $\pi/2$. Thus
$$
 D(w)=\delta^{-1}\arctan(\tanh w/\delta),\qquad
 G(w)^2=\cosh^2 w+\delta^{-2}\sinh^2 w,\qquad Z=B G(w).
$$
Both switches have $S=0$. Since $u$ starts at $e v_e$ and grows at rate $A$, the zero integral of $S'$ is precisely
$$
 e v_e\,d/h+A d^2/(2h^2)=\tfrac12 B^2(\sinh^2 w-\sinh^2 y).
$$
This is the switching moment used by Zhang and Cui (20) and Xie (10), written in reversed propagation coordinates. Hence
$$
 N(w,y)=\frac{\sinh^2 w-\sinh^2 y-(w-y)\sinh(2y)}{(w-y)^2}
       =2\int_0^1(1-t)\cosh(2y+2t(w-y))\,dt,
 \quad B^2=\frac{\beta}{N(w,y)} .
$$
In particular
$$
 e^2=\frac{\beta\cosh^2y}{N},\qquad
 N\ge\cosh(2y),\qquad
 \frac{hU}{A}= w-y+\frac{\sinh(2y)}{2N}-D(w).
$$
The inequality is the free bound $h^2 e^2+v_e^2\le A$.

### Height ordering at fixed peak

For $y\ge0$ and $w>y$, the quantity $Z=\sqrt{\beta/N}\,G(w)$ increases strictly in $w$ from $\sqrt\beta G(y)/\sqrt{\cosh(2y)}$ to infinity. In fact
$$
 \tanh(2w)<G'/G<\coth w,\qquad N_w/N<2\tanh(2w)
$$
by direct differentiation and the integral for $N$. Indeed $G^2=1+(1+\delta^{-2})\sinh^2w$ with $1+\delta^{-2}>2$. Also $N\sim\sinh^2w/(w-y)^2$ at fixed $y$ as $w\to\infty$. The lower endpoint is strictly increasing in $y$ since $G'/G>\tanh(2y)$ at $w=y>0$. At fixed $Z$ we may therefore decrease $y$ down to zero. We claim $e$ strictly decreases as $y$ increases along this curve. Differentiation of $Z$ and $e=Z\cosh y/G(w)$ reduces this to
$$
 N_y+\frac{\tanh y}{G'/G}N_w>2N\tanh y .
$$
It suffices to replace $1/(G'/G)$ by $\tanh w$. Put $d=w-y$ and $Y=y+td$. The resulting left side minus the right side, multiplied by $\cosh y\cosh w/2$ equals
$$
 \int_0^1(1-t)\big[(1-t)\sinh(2Y+d)-t\sinh(2Y-d)
                       +\sinh((2t-1)d)\big]\,dt .
$$
At $y=0$ this is positive since $N_y>0$. Its derivative with respect to $y$ at fixed $d$ is positive. Indeed $\cosh(2Y+d)\ge\cosh(2y+d)$ and $\cosh(2Y-d)\le\cosh(2y+d)$ throughout, and $\int_0^1 (1-t)^2dt>\int_0^1 t(1-t)dt$. This proves the claim.

For $y=-a<0$ on an ordinary side the initial height is strictly **above** the value at $y=0$ for the same $Z$. Here are the details. The integral and $N\ge\cosh(2a)$ imply $w>a$. Define $t_0>0$ by $G(t_0)=G(w)/\cosh a$ and put $c_0=\delta^2/(1+\delta^2)$, $r=\tanh a$, $d=w+a$. Then
$$
 \sinh^2w=\cosh^2a\,\sinh^2t_0+c_0\sinh^2a,\qquad
 w^2\ge t_0^2+c_0a^2 .
$$
For the inequality, $s\mapsto\sinh^2\sqrt s$ is convex by its series, and $\cosh\sqrt{t_0^2+a^2}\le\cosh t_0\cosh a$ by the series and $\binom{2n}{2j}\ge\binom nj$. Interpolating with weight $c_0$ gives
$$
 \sinh^2\sqrt{t_0^2+c_0a^2}
 \le (1-c_0)\sinh^2t_0+c_0(\cosh^2t_0\cosh^2a-1)
 \le \cosh^2a\,\sinh^2t_0+c_0\sinh^2a .
$$
Thus, with $M=N(w,-a)/\cosh^2a\ge1$,
$$
 M(d^2-t_0^2)\ge 2da-(1-c_0)a^2>2dr-(1-c_0)r^2.
$$
But $Md^2=\sinh^2t_0+2dr-(1-c_0)r^2$. Hence $M<N(t_0,0)$ and $Z=eG(t_0)>\sqrt{\beta/N(t_0,0)}G(t_0)$. The $y=0$ solution at this $Z$ has $w>t_0$, proving the height comparison.

### Comparing the two sides

A direct side has $y=\operatorname{artanh}(v_e/(he))>0$ and $w=y$ with $Z=eG(y)/\cosh y$. Thus $Z\le\sqrt\beta G(y)/\sqrt{\cosh(2y)}$. If the other side is ordinary, we have $Z>\sqrt\beta$ by the comparisons just proved. There is a unique $y_c\in(0,y]$ with $Z=\sqrt\beta G(y_c)/\sqrt{\cosh(2y_c)}$. Since $\cosh y/G(y)$ decreases, the direct side has $e$ at most the limiting ordinary height at $y_c$, strictly below every ordinary height at this $Z$. Its $y$ exceeds every nonnegative ordinary $y$ there. These statements extend the ordering to include the direct case.

The outward slopes at the ends of a strictly convex free piece cannot both be nonpositive. If one is negative, the other end has greater height by strict monotonicity along that piece, contrary to the ordering. For nonnegative $y$ on both sides the free piece contains its minimum $b>0$, possibly at an endpoint. Its first integral gives
$$
 b^2=e^2[1-(1-e^2)h^2\tanh^2 y].
$$
The bracket is positive. Thus a larger $y$ and smaller $e$ would give a strictly smaller $b^2$. Both sides must be ordinary and have equal $y$, necessarily positive. Equal $w,B$ and opposite peak velocities now force $U=0$. Uniqueness of the elementary propagation and of the free ODE yields reflection symmetry of $z$ and oddness of $u$. The negative block is centered at the maximum, the free arc at the minimum. Both sides have strictly positive durations of each of the three pieces. This proves part 3.

## 6. Matching for one negative block and two switches per half-period

We now fix the branch precisely. Start with a peak and zero pivot velocity, follow $-A$ and $+A$ for positive times, then follow $u=zv$ with $0<z<1$ and $0<u'<A$ to the trough, again with zero velocity. Require a positive mode, continuity of $u,z,v$, the zero integral of $S'=u-zv$ on the $+A$ piece, and total elapsed time $P/2$. Reflect as in §5. Both endpoint mode slopes are zero. The switch integral imposes more than continuity. The trough is strictly inside the reflected free interval, so $y>0$ in the outward coordinates. The peak and switch conditions are the equations of §5 with $U=0$. We use $y=0$ only as a limit.

For $y\ge0$ write $s=\sinh(2y)/(2N)$. Solve
$$
 F(w,y)=w-y+s-D(w)=0,\qquad w>y .
$$
At $w=y>0$ this is negative, since $D(y)>\tfrac12\tanh(2y)$ by $\delta<1$ and $\arctan r>r/(1+r^2)$. As $w\to\infty$ it is positive. At $y=0$ the positive root is $w_0=ha_0$. Here $D(w_0)=w_0$ is exactly the critical equation of §2. Since $D'$ decreases strictly from $\delta^{-2}$ to zero and $s\le y$, any root has $w\ge w_0$.

Here are estimates to prove monotonicity without a numerical cutoff. Denote the mean with density $2(1-t)$ on $[0,1]$ by brackets. Set $Y=y+t(w-y)$ and
$$
 M=\langle\cosh(2Y)\rangle/\cosh(2y),\qquad
 M_1=\langle t\cosh(2Y)\rangle/\cosh(2y).
$$
Then $3M_1\le M^2$. In the series in $2(w-y)$ the coefficients of $M$ are $a_n=2/(n+2)!$ times $1$ for even $n$ and $\tanh(2y)$ for odd $n$. Those of $3M_1$ are $3(n+1)a_n/(n+3)$. The constant terms agree and $2a_n$ suffices for $1\le n\le3$. For $n\ge4$ the convolution also contains $a_2 a_{n-2}=(n+2)(n+1)a_n/12$, which suffices.

Because $N_w=2\langle t\sinh(2Y)\rangle$, this gives
$$
 \frac{sN_w}{N}\le\tanh(2y)\tanh(2w)\frac{M_1}{M^2}
 \le \tfrac13\tanh^2(2w).
$$
For $w\ge w_0$ we have $D(w)/w\le1$. Since $D'(t)=1/(2\beta\cosh^2t-1)$, the arithmetic-harmonic mean inequality and $\sinh t\le(t/w)\sinh w$ on $[0,w]$ give
$$
 1\le \frac{w}{D(w)}
 \le \frac{1}{w}\int_0^w(2\beta\cosh^2t-1)\,dt
 \le 2\beta(1+\sinh^2 w/3)-1 .
$$
For $X=\sinh^2w$ this yields
$$
 1-D'(w)\ge\frac{4X}{3+5X}>\frac{\tanh^2(2w)}3 .
$$
It follows that $F_w=1-D'-sN_w/N>0$ on this range. Existence follows by the endpoint signs for $y>0$ and by $w_0$ at $y=0$. The root is unique and smooth, and $w'(y)>0$ since $-F_y=1-\cosh(2y)/N+sN_y/N>0$.

Along the root curve $e^2=\beta\cosh^2 y/N$ decreases strictly. To check this, multiply $dN/dy-2N\tanh y$ by $F_w$. The result is
$$
 (1-D')(N_y-2N\tanh y)+N_w(1-1/N).
$$
If the first parenthesis involving $N_y$ is negative, a lower bound results from replacing $1-D'$ by one. This lower bound is positive, since
$$
 N_y+N_w-N_w/N
 =2\langle(1-t/N)\sinh(2Y)\rangle
 \ge 2\tanh(2y)\left(N-\frac{M_1}{M}\right)
 > 2N\tanh y
$$
for $y>0$. Here $1-t/N$ is positive and $Y\ge y$. The last inequality uses $M_1/M\le M/3<N/(1+\cosh(2y))$. At zero use $N_y>0$ directly.

Consequently $r=h\tanh y\sqrt{1-e^2}$ grows strictly from zero to beyond one, since $e^2\le\beta\cosh^2 y/\cosh(2y)$ and $h^2(1-\beta/2)>1$. Stop at its first value one, $y_*>0$. For $0<y<y_*$ use $b=e\sqrt{1-r^2}$ and free time
$$
 L=\int_b^e\sqrt{\frac{1-z^2}{z^2-b^2}}\,dz
   =\int_0^{\operatorname{artanh} r}\sqrt{1-b^2\cosh^2 t}\,dt .
$$
The half-period is determined by
$$
 hP/2=D(w)+w-y+hL .
$$
Here $b$ decreases, so in the second representation of $L$ the integrand increases at fixed $t$. Hence $hL'\ge h\sqrt{1-e^2}\,r'/(1-r^2)\ge h^2(1-e^2)\operatorname{sech}^2 y/(1-r^2)>1$ because $h^2(1-e^2)>1$. The right side of the period equation increases strictly from $2w_0$ to infinity (the integrand is at least $\sqrt{1-e^2}$). This proves unique solvability of the specified one-block system at every strictly feasible pair. No winding or repeated half-period is included in this parametrization.

### Reconstruction and checks

Start at $z=Z$, $v=u=0$. For time $D(w)/h$ use $u'=-A$, $z=Z\cos(kt)$. Continue for $(w-y)/h$ with $u'=A$, reversing the outward hyperbolic formulas of §5. These states agree at the first switch by the definitions of $G,D$. At the second switch the velocity is $-As/h=-hB^2\sinh y\cosh y$, exactly $zv$. Continue with the free equation to $b$, ending with $u=v=0$. Reflect to make $z$ even and $u$ odd. The mode is positive, so division by $Z$ gives the required normalized ground state and $c=Z^2$. The first integral fixes the incoming free slope as $-\sqrt{(e^2-b^2)/(1-e^2)}=-he\tanh y$, as required. The free bound is strict even at the join because $N>\cosh(2y)$ and on the free part $h^2z^2+v^2$ is largest at the outer endpoints. In particular $1-z^2>0$ there.

Take $S=0$ on the free part. Outward on the positive saturation, $S''=A-h^2z^2-v^2$ starts positive and decreases strictly. Since $S=S'=0$ initially and $S=0$ at the other end by the $N$ equation, $S>0$ inside with strictly negative terminal slope. Measured from the peak on the negative saturation, $S'/t=-A+Z^2 k\sin(2kt)/(2t)$ decreases and is positive at the first switch by the preceding sign. Thus $S<0$ inside. The primitive extends by reflection about the peak and is periodic since it is zero on the free interval. The positive periodic solution gives $\lambda=0$ and trace two by simplicity of the lowest mode and the unit Wronskian determinant. The odd periodic velocity has zero mean. Its derivative integrates to zero, so neither saturation occupies more than half the period and zero is a median of $S$. This proves part 4.

## 7. Remaining question

These results reduce the proposed universal assertion to the exclusion of minimizers with more than one negative block. If all minimizers have one block, existence and parts 3–4 give the claimed uniqueness and form. Conversely the form in the problem has only one negative block on the time circle. Its free acceleration is positive by the free equation and its negative interval is nonempty. Finiteness alone does not settle this remaining alternative. No inference about general symmetric multi-block stationary solutions is needed.
