# The least bending energy at an odd multiple point

## 1. Result and prescription

Let $\beta_r$ be the infimum of $\int_0^1|\gamma''|^2\,ds$ for periodic unit-speed planar $W^{2,2}$ curves with at least $r$ visits to one point on the parameter circle. Fix any odd $r\ge3$. We give an exact finite minimum, with each entry specified by quadratures and unique scalar roots. This also describes all the minimizers. No assumption on intersections, injectivity of individual pieces, or total turning enters the calculation.

**Two functions independent of $r$.** For $-1<t<1$ put $t_+=\max(t,0)$. Find $0<h<1/(1-t_+^2)$ by solving

$$
 A(h)=
 \begin{cases}
 \int_t^1 B(h,u)\,du & t\ge0,\\
 \int_0^1 B(h,u)\,du+\int_0^{-t}B(h,u)\,du & t<0,
 \end{cases} \tag{1}
$$

where

$$
 A(h)=\int_0^1\frac{2(1-u^2)}{\sqrt{(2-u^2)(h+1-u^2)}}\,du,\qquad
 B(h,u)=\frac{2\sqrt h\,h(1-u^2)}{\sqrt{1-h^2(1-u^2)^2}}.
$$

The left side decreases strictly, and the right side increases strictly. In the stated open domain every integrand is real on its integration interval. Define

$$
 X(t)=2\arccos[-h(1-t^2)],\qquad y=X(t)/2,\qquad
 q(\theta)=\sqrt{1+\cos\theta/h}.
$$

Define an ordered path of angles $\mathcal P_t$ by the following successive monotone traversals.

* For $t\ge0$, go from $-y$ to $y$.
* For $t<0$, set $a=\arccos(-h)$ and go from $-y$ to $-a$, then to $a$, then to $y$.

Use positive angular measure on each traversal, counting repetitions. Set

$$
 F(t)=\int_{\mathcal P_t} q(\theta)\,|d\theta|,\qquad
 x_0=X(0),\qquad f_0=F(0).
$$

The function $X$ increases continuously from $\pi$ to $2\pi$. The free-arc constant in the question is $b=f_0^2$.

**Theorem.** Use each positive odd $d\le r$ and put $k=(r+d)/2$, $l=(r-d)/2$. Use the integers $n$ with

$$
 (k-2l)\pi < 2\pi n < (2k-l)\pi. \tag{2}
$$

For each such pair find the unique $-1<t<1$ satisfying

$$
 D_d(t):=kX(t)-lX(-t)=2\pi n,\qquad C_{d,n}=kF(t)+lF(-t). \tag{3}
$$

Then the answer is

$$
 \boxed{\displaystyle\beta_r=\left(\min_{d,n} C_{d,n}\right)^2.} \tag{4}
$$

For a shorter list it suffices for each $d$ to test the floor and ceiling of $d x_0/(2\pi)$, discarding any outside (2). Retain all ties. In particular the formula requires at most $r+1$ scalar branch comparisons. It makes no assumption about ties across different pairs.

For each least entry write $C=C_{d,n}$. Take **every** cyclic order of $k$ plus and $l$ minus signs. Start at a common point with any tangent. For a plus use $\mathcal P_t$, for a minus use the pointwise negative of the angle path $\mathcal P_{-t}$, with its own $h$. On each piece rotate the angle frame so that its initial tangent continues the preceding tangent. In that frame set

$$
 ds=\frac{|d\theta|}{Cq(\theta)},\qquad
 \frac{d\gamma}{ds}=(\cos\theta,\sin\theta). \tag{5}
$$

Use no waiting time at the zeros of $q$. The lengths are $F(t)/C$ for plus and $F(-t)/C$ for minus. These curves exhaust the minimizers. With $d>0$ as chosen, two descriptions are equivalent under planar isometry, translation of the parameter and parameter reversal exactly when their pairs agree and their words agree up to cyclic shift and reading backwards.

For $r=3$ there is a single shape, with turns $4\pi/3,4\pi/3,4\pi/3$ and lengths $1/3,1/3,1/3$. It has threefold rotational symmetry. Its energy is $9 F(X^{-1}(4\pi/3))^2$. Section 7 certifies this branch selection separately. Sections 2–6 establish (4) and the general classification without numerical tests.

## 2. Cutting the loop and keeping the real turn

On any unit-speed arc of length $L$, the tangent has a real $W^{1,2}$ angle lift $\theta$. Indeed one may integrate $\det(\gamma',\gamma'')$ from an initial angle and use the unit tangent equation. The signed turn is $\theta(L)-\theta(0)$, with no reduction modulo $2\pi$. Write $x$ for its absolute value. The scale invariant cost we use is

$$
 c=\left(L\int_0^L |\theta'|^2\,ds\right)^{1/2}.
$$

Between successive chosen visits to the same point, $\int e^{i\theta}\,ds=0$. Cut at any $r$ visits in circular order. The signed turns sum to some $2\pi n$ and

$$
 \sqrt{\mathcal E}=\left(\sum_j c_j^2/L_j\right)^{1/2}
 \ge \sum_j c_j,\qquad \sum_j L_j=1. \tag{6}
$$

Equality requires and suffices that $L_j=c_j/\sum_i c_i$. All costs are positive by closure. Conversely one can scale any such returning arcs to these lengths, rotate to match tangents and concatenate at the point. The integer sum condition matches the last tangent. A continuous piecewise $W^{1,2}$ tangent on this finite partition is globally $W^{1,2}$. Repeated arcs, other visits and contacts are all admissible.

We prove that on $[\pi,2\pi]$ the sharp cost of a returning arc of absolute turn $x$ is a strictly convex function $f(x)$, with $f(X(t))=F(t)$ and $f'(X(t))=t$. Only turns in the open interval will survive in a minimizing loop.

## 3. A bound using the full angular range

Reflect if needed to make the signed turn nonnegative. By rotation take the range of the lift to be $[-a,a]$. Positional closure forces $a>\pi/2$, since otherwise $\cos\theta$ is nonnegative and positive on a set of positive length. Always $c\ge\int|\theta'|\,ds\ge2a\ge x$. The case $a\ge\pi$ thus costs at least $2\pi$.

Suppose $\pi/2<a<\pi$. For any $\lambda\ge0$ such that $q_\lambda(\theta)=\sqrt{1+\lambda\cos\theta}$ is real on the range, put $I_\lambda(v)=\int_0^v q_\lambda(\theta)\,d\theta$ and $y=x/2$. By Cauchy–Schwarz and closure,

$$
 c\ \ge\ \int q_\lambda(\theta)|\theta'|\,ds\
 \ge\ 4 I_\lambda(a)-2 I_\lambda(y). \tag{7}
$$

Indeed $\int q_\lambda^2\,ds=L$. The primitive of $q_\lambda$ evaluated along the path visits both ends of $[-I_\lambda(a),I_\lambda(a)]$. Its variation is at least twice this width less the difference between its final and initial values, by splitting at visits to the extrema in either order. That difference is the integral of $q_\lambda$ over an interval of width $2y$ and is largest on the centered interval by evenness and monotonicity.

For $\lambda>0$ and $x>0$, equality requires centered endpoints and going first to the minimum, then to the maximum, then to the end, monotonically on each part (zero parts allowed). This follows by equality in the three variation bounds, since the primitive is strictly increasing. The opposite order costs strictly more. Equality in the first step requires $|\theta'|=(c/L)q_\lambda(\theta)$ almost everywhere.

We will often take the largest admissible $\lambda=1/h$, where $h=-\cos a\in(0,1)$. Write $a(h)=\arccos(-h)$ and

$$
 H(h,y)=4I_{1/h}(a(h))-2 I_{1/h}(y),\qquad
 J(h)=\int_0^{a(h)}\frac{\cos\theta}{\sqrt{h+\cos\theta}}\,d\theta.
$$

For $y\ge\pi/2$ put $p=-\cos y$, so $h\ge p$ in this use of (7). Define $g(z)=z/\sqrt{1-z^2}$ and

$$
 T(h,p)=\int_p^h\frac{g(z)}{\sqrt{h-z}}\,dz
       =\int_0^{h-p}\frac{g(h-v)}{\sqrt v}\,dv .
$$

For $p<h<1$, differentiation at fixed $y$ gives

$$
 \partial_h H(h,y)=-h^{-3/2}\big[J(h)-T(h,p)\big]. \tag{8}
$$

In fact $\int_0^y\cos\theta/\sqrt{h+\cos\theta}\,d\theta=J(h)+T(h,p)$. The moving endpoint of the full integral has zero weight. To justify the derivative, one can substitute $z=-\cos\theta$ on $[\pi/2,a(h)]$. The integral there before the factor $h^{-1/2}$ is $\int_0^h\sqrt{h-z}\,(1-z^2)^{-1/2}dz$, whose derivative has an integrable inverse square-root kernel. The values in (8) extend by a one-sided limit when $h=p>0$.

The function $J$ is strictly decreasing from a positive limit to $-\infty$. Indeed its positive part is $A(h)$ by $\cos\theta=1-u^2$, and its negative part in magnitude is $T(h,0)$, strictly increasing and divergent at 1 by the second integral for $T$. Write $h_0$ for the unique zero and put $x_0=2a(h_0)$. The substitution $\sin(\theta/2)=\sqrt m\sin v$, $m=(1+h)/2$, gives $J(h)=\sqrt2(2E(m)-K(m))$ in complete elliptic integrals with parameter $m$. Thus $h_0=2m^*-1$ in Miura's notation [M]. By [M, Lemmas 3.10–3.11 and proof of Proposition 3.9],

$$
 4\pi/3<x_0<3\pi/2,\qquad x_0/(2\pi)\ \text{is irrational}. \tag{9}
$$

Here $x_0=2\pi-2\phi^*$ with $\cos\phi^*=h_0$. The angle in (9) is the actual positive turn of a free leaf.

## 4. Sharp returning arcs and strict convexity

First work with $a<\pi$.

**Shorter turns, $\pi\le x\le x_0$.** Fix $p=-\cos(x/2)\in[0,h_0]$. The minimum of $H(h,y)$ for $0<h<1$, $h\ge p$, occurs at the unique solution

$$
 J(h)=T(h,p),\qquad p\le h\le h_0. \tag{10}
$$

This follows from (8) because $T$ increases strictly with $h$, starting at zero, and $J$ decreases. For $p=0$ use the positive limit of $J$ at zero. For $p=h_0$ the minimum is at $h=p$. Set $f(x)=H(h,y)$ there. The path $-y,-a(h),a(h),y$ with angular speed in absolute value $q_{1/h}$ closes in position. Its sine moment vanishes by symmetry and its cosine moment with respect to arclength is $2\sqrt h\,(J(h)-T(h,p))=0$. The endpoint singularities of $1/q_{1/h}$ are integrable because $h<1$. This path attains (7).

For $0<p<h_0$ the root is smooth by strict derivative signs, and (8) gives

$$
 f'(x)=-\sqrt{1-p/h}.
$$

It increases strictly from $-1$ to $0$. Indeed $h$ increases with $p$ since $T$ decreases with $p$. Meanwhile $h-p$ decreases strictly, since otherwise the second expression for $T$ would increase while $J$ decreases. This proves the assertion about $(h-p)/h$. The roots are continuous also at the endpoints by monotonicity and (10). If $x<\pi$, inequality (7) with $\lambda=1/h$ gives $c\ge H(h,\pi/2)\ge f(\pi)$ by monotonicity of $I_{1/h}$ in its endpoint.

**Longer turns, $x_0<x<2\pi$.** Here $h_0<p<1$. Take the unique $0<\lambda<1/p$ solving

$$
 \int_0^y \frac{\cos\theta}{\sqrt{1+\lambda\cos\theta}}\,d\theta=0. \tag{11}
$$

This integral decreases strictly in $\lambda$, is positive at zero, and tends to $\sqrt p\,J(p)<0$ at $1/p$ by integrability at the endpoint. Set $f(x)=2I_\lambda(y)$. The monotone path from $-y$ to $y$ at angular speed $q_\lambda$ closes by (11) and symmetry. If $\lambda$ is admissible on the actual range, (7) gives $c\ge f(x)$, strictly if $a>y$.

The case when the range is too wide for this weight is important. It requires $\lambda>1$ and $-\cos a>h_b=1/\lambda>p$. By (8), $H(h,y)$ is increasing for $h\ge p$ because $J(p)<0$. Applying (7) with the weight vanishing at the actual extrema therefore gives

$$
 c\ge H(-\cos a,y)> H(h_b,y)>2I_\lambda(y).
$$

This rules out every larger excursion even in this case.

The root in (11) is smooth in the interior by the strictly negative derivative in $\lambda$. The derivative of $2I_\lambda(y)$ with respect to $\lambda$ vanishes there, hence

$$
 f'(x)=\sqrt{1-\lambda p}.
$$

To check strict increase write $w=\lambda p$. Splitting (11) at $\pi/2$ gives

$$
 \int_0^1\frac{z\,dz}{\sqrt{1-z^2}\sqrt{1+wz/p}}
 =
 p^2\int_0^1\frac{v\,dv}{\sqrt{1-p^2v^2}\sqrt{1-wv}}. \tag{12}
$$

For fixed $w$ the left side divided by $p^2$ decreases strictly with $p$ (the factor is $p^{-3/2}/\sqrt{p+wz}$), and the right side divided by $p^2$ increases. Increasing $w$ decreases the left and increases the right. Thus the root $w$ decreases strictly. At $p\downarrow h_0$ it tends to $1$ by (12) and $J(h_0)=0$. At $p\uparrow1$ it tends to zero, since at $p=1$ the unique equality is at $w=0$. These limits follow by dominated convergence, using $p$ bounded away from 1 near the first end and $w$ bounded away from 1 near the second. This gives the endpoint derivatives $0,1$. The values join continuously to the short branch and to $f(2\pi)=2\pi$, attained by a circle.

**All ranges.** We have constructed a continuous strictly convex $f$ on $[\pi,2\pi]$ with continuous derivative (one-sided at the endpoints), $|f'|\le1$, and unique minimum $f_0=f(x_0)<2\pi$. If $a\ge\pi$ the same variation argument as in (7), now with constant weight, gives $c\ge4a-x\ge4\pi-x$. For $x_0\le x\le 2\pi$ this is at least $2\pi$. For $\pi\le x<x_0$ we have $f(x)\le f_0+x_0-x<4\pi-x$. For $x<\pi$ we get $c\ge3\pi>f(\pi)$. For $x>2\pi$, $c\ge x$ always suffices. In particular the short-turn exclusion holds with no restriction on range. At the free optimum,

$$
 f_0=2\sqrt{h_0}\int_0^{a(h_0)}\frac{d\theta}{\sqrt{h_0+\cos\theta}}
     =2\sqrt{2h_0}\,K(m^*),
$$

by $J(h_0)=0$. This recovers Miura's $b=32h_0E(m^*)^2$.

**Equality and parametrization.** For $\pi<x<2\pi$, equality in our bound requires precisely the indicated path, up to rotation and the reflection for a negative turn. In the short branch (10) fixes the range, and in the long branch the range must have $a=y$. Equality in (7) prescribes the ordered traversals and absolute angular speed up to scale. Off the zeros of the weight, separation of variables determines the arclength on each monotone leg. A level set at an extreme on such a leg is an interval or a singleton. Any positive time spent at a zero of the weight would add strictly negative cosine moment, since the moving parts already close and the cosine at both zeros is $-h<0$. Hence there is no waiting. Conversely the constructed paths have bounded angular derivative and attain equality. By closure the unscaled length $\int |d\theta|/q$ equals $\int q\,|d\theta|$, since $q^2-1$ is proportional to the cosine.

To recover (1), let $t=f'(x)$ and $h=1/\lambda$ on the long branch. On both branches $p=h(1-t^2)$. In the cosine moment divided by $\sqrt h$, the positive part on a half path is $A(h)$. On the negative part substitute $z=-\cos\theta=h(1-u^2)$. The integral of $g(z)/\sqrt{h-z}$ becomes the integral of $B(h,u)$ in reverse limits. The traversals give exactly the two cases in (1). Since $f'$ increases continuously from $-1$ to $1$, this constructs a solution for every interior $t$, unique by strict monotonicity in $h$ in (1). Thus $X=(f')^{-1}$ and $F=f\circ X$ as claimed.

## 5. Excluding the boundary and solving the cycle

There are two independent comparisons. In both, opposite free turns may be appended in pairs. By (6) the cost below refers to the square root of energy with lengths optimized.

1. Three turns $4\pi/3$ and $(r-3)/2$ free pairs cost strictly less than $(r-1)f_0+f(\pi)$. Indeed strict convexity and (9) give
   $$
   3\big(f(4\pi/3)-f_0\big)
   \le \frac{3x_0-4\pi}{x_0-\pi}\big(f(\pi)-f_0\big)
   < f(\pi)-f_0.
   $$
2. Start with a circle and $(r-1)/2$ free pairs, as in [P]. Replace the positive turns $2\pi,x_0$ by $2\pi-\epsilon,x_0+\epsilon$. This preserves their sum. The derivative of the cost with respect to $\epsilon$ at $0+$ is $-1+0<0$. Hence the optimum is strictly below $(r-1)f_0+2\pi$.

Consequently any curve of cost at most the better of these two improved competitors has every $x_j$ in $(\pi,2\pi)$, whatever the chosen $r$ visits. This argument also works directly at the infimum, since both comparisons use actual curves.

Reflect to have more positive than negative turns, possible since $r$ is odd. The sign counts then give $k,l,d$ in Section 1. The signed sum requires (2). For every such pair $D_d$ is continuous strictly increasing with the two endpoints in (2) as its limits. The solution in (3) assigns $X(t)$ to every positive magnitude and $X(-t)$ to every negative magnitude. For any other assignment with the same signed sum, use the supporting lines of $f$ at these two values, with slopes $t,-t$. Their linear terms cancel after summation. This proves the lower bound $C_{d,n}$ with equality only for the stated assignment. The argument includes $l=0$ and does not require $n$ to be positive.

Each entry is attained by (5) and (6). The list includes both comparison patterns after optimization within their signs and winding, so curves excluded by the comparisons cannot lower its least entry. This proves (4) and existence, and all equality requirements are necessary. For fixed $d$ the optimized cost is strictly increasing as the target moves away from $d x_0$ on either side. Indeed the supporting-line argument applied to two targets $z_1,z_2$ bounds the cost difference from below by $t_1(z_2-z_1)$, strictly for distinct targets, with $t_1$ of the sign of $z_1-d x_0$. This proves the floor and ceiling rule.

**Identifying the common point.** Every minimizing curve has exactly $r$ visits there. An extra visit would cost at least $(r+1)f_0$ by (6), larger than the circle comparison since $f_0\ge x_0>\pi$. To see uniqueness of the point, on each piece the local tangent angle satisfies

$$
 \theta''=-\frac{C^2}{2h}\sin\theta. \tag{13}
$$

This follows from (5) by differentiation. At an internal reversal $\theta'$ tends to zero from both sides and the same continuous second derivative extends across, giving smoothness by the equation. The equation also holds in the reflected frame with the angle sign reversed. For a positive piece the one-sided derivatives of signed curvature are positive at the start and negative at the end, with signs reversed on a negative piece. Thus at a junction of like signs the derivative of curvature jumps. Such a junction exists in every odd cyclic word. All pieces are smooth away from cuts. Cutting at another point with at least $r$ visits would force smoothness at that same junction, a contradiction.

It follows that an equivalence of loops must carry the cut set to the cut set. Reflections and parameter reversals each switch all turn signs, and the latter also reverses the cyclic order. Once the majority sign is fixed, reversing the word is realized by combining the two. The signed turns fix $d,n$, and uniqueness of each oriented piece with initial tangent fixed proves the converse in the equivalence statement. As a check, the signed curvature on either end of a plus piece is $Ct$, and on a minus piece it is $-C(-t)=Ct$ as well. No curvature matching was assumed in the admissible class.

## 6. Size of the gap for large odd multiplicity

Define the least angular mismatch and a local constant by

$$
 \delta_r=\min_{1\le d\le r,\ d\ \mathrm{odd}}
     \operatorname{dist}(d x_0,2\pi\mathbb Z),\qquad
 \alpha=X'(0)=-\frac{4\sqrt{h_0}\,g(h_0)}
                       {\sqrt{1-h_0^2}\,J'(h_0)}>0 .
$$

Then as $r$ tends to infinity through odd integers,

$$
 \boxed{\displaystyle \beta_r-br^2
    =\frac{f_0}{\alpha}\,\delta_r^2\left(1+O(\delta_r/r)\right).} \tag{14}
$$

In particular the additive gap tends to zero. This is compatible with the strict positive gap at every fixed odd multiplicity [M]. Irrationality in (9) makes $\delta_r>0$ and the odd multiples are dense modulo $2\pi$ by irrational rotation.

To prove (14), near $(h_0,0)$ write (1) as $J(h)+\int_0^t B(h,u)\,du=0$, using the even extension of the integrand. All terms are smooth there and $J'(h_0)<0$ by differentiating $A$ and $B$ on the compact integration intervals. Implicit differentiation gives the displayed $\alpha$. Hence $X(t)=x_0+\alpha t+O(t^2)$ and $F(t)=f_0+\alpha t^2/2+O(|t|^3)$ by $F'(t)=tX'(t)$ locally. Uniformly in $d$, if $e=2\pi n-dx_0$ has $|e|/r$ sufficiently small, (3) has its solution near zero since $D_d(t)=dx_0+r\alpha t+O(rt^2)$. In particular

$$
 t=\frac e{r\alpha}+O(e^2/r^2),\qquad
 C_{d,n}-rf_0=\frac{e^2}{2r\alpha}\big(1+O(|e|/r)\big).
$$

This applies to an entry realizing $|e|=\delta_r\le\pi$ for all large $r$ and yields an upper bound. A winning entry must then have $t\to0$, since both $F(t)$ and $F(-t)$ are uniformly separated above $f_0$ away from zero. Its cost excess is at least a fixed positive multiple of $rt^2$ for small $t$, so $|t|=O(\delta_r/r)$ and $|e|=O(\delta_r)$. The same expansion with $|e|\ge\delta_r$ gives the matching lower estimate. Squaring proves (14) without assuming that the least mismatch always wins.

## 7. A finite certificate for the three-visit shape

Here is a separate, small comparison. It also bounds the slopes needed in a numerical implementation for general $r$. Only this section uses the rational table below.

For a target $z$ in (2), let $C_d(z)$ denote the cost from (3) with $2\pi n$ replaced by $z$. For any $-1<t<1$,

$$
 C_d(z)-rf_0\ \ge\ \int_0^t (z-D_d(v))\,dv, \tag{15}
$$

with equality when $D_d(t)=z$. Indeed the supporting-line intercept satisfies $f(X(t))-tX(t)=f_0-\int_0^t X(v)\,dv$. Its derivative is $-X(t)$ by the two supporting inequalities and continuity of $X$, so this identity does not require differentiating $X$. Sum the lines for plus and minus signs.

The following strict bounds use exact terminating decimals. Columns for $h$ refer to (1) at the indicated $t$.

| $t$ | lower $h$ | upper $h$ | lower $X$ | upper $X$ |
|---:|---:|---:|---:|---:|
| $-0.5$ | .499 | .507 | 3.90 | 3.93 |
| $-0.3$ | .542 | .547 | 4.16 | 4.19 |
| $-0.2$ | .570 | .576 | 4.29 | 4.32 |
| $-0.1$ | .605 | .612 | 4.42 | 4.45 |
| $0$ | .649 | .656 | 4.55 | 4.58 |
| $0.1$ | .703 | .711 | 4.68 | 4.71 |
| $0.2$ | .772 | .780 | 4.81 | 4.84 |
| $0.3$ | .862 | .872 | 4.94 | 4.98 |
| $0.5$ | 1.155 | 1.164 | 5.23 | 5.27 |

Also $X(-0.3)<4\pi/3$ since $.547(1-.3^2)<1/2$. For $r=3$ the only pairs in (2) are $(3,2)$ and $(1,1)$.

* In the first case $t=-s$ with $0<s<.3$. By (15) the excess is $3\int_0^s(X(-v)-4\pi/3)\,dv$. Use the left endpoints of three intervals of width $.1$, with the positive part of the integrand extended to $.3$. The upper bounds at $0,-.1,-.2$ all exceed $4\pi/3$, so the excess is less than $.3(4.58+4.45+4.32-4\cdot3.14)=.237$.
* For the second case evaluate (15) at $t=.3$ and use right endpoints. The excess is greater than $.1(6\cdot3.14-2(4.71+4.84+4.98)+4.42+4.29+4.16)=.265$.

This proves the stated $r=3$ shape. Rotation through $4\pi/3$ sends each piece to the next. More generally the first competitor with free pairs gives excess less than $.237$ for every odd $r$. In contrast, for $|t|\ge.5$ each cost $F(\pm t)$ exceeds $f_0$ by more than $.108$. Indeed

$$
 F(\pm .5)-f_0=\int_0^{.5}|X(\pm .5)-X(\pm v)|\,dv.
$$

Keeping just $[0,.3]$ and using right endpoints gives lower bounds $.1(3\cdot5.23-4.71-4.84-4.98)=.116$ and $.1(4.42+4.29+4.16-3\cdot3.93)=.108$. Monotonicity away from zero gives the claim. Thus all winning entries have $|t|<.5$.

**How to check the table.** The file `verify.py` implements these finite operations with integers and fractions. For each endpoint $h$ bound both sides of (1) by left and right rectangles on 1024 equal subdivisions of each integration interval. Both integrands are nonnegative and decreasing in $u$. For $A$ this follows because $z/\sqrt{(1+z)(h+z)}$ increases for $z\ge0$. For $B$ it follows from the increase of $g$. For each integrand value $\sqrt{a/b}$, use the lower integer $\lfloor\sqrt{\lfloor10^{18}a/b\rfloor}\rfloor$ divided by $10^9$ and add $10^{-9}$ for an upper bound. The lower $h$ gives strictly positive left minus right and the upper $h$ strictly negative. Compare $-\cos(X/2)=h(1-t^2)$ to the values at the proposed angular endpoints by the cosine Taylor sums through degrees 18 and 20 (lower and upper for cosine by the alternating tail). Use $3.14<\pi<22/7$. Corrupted brackets are also tested.

The script additionally checks the angle estimate in [M] independently. In $(2/\pi)(2E(m)-K(m))=1-\sum_{j\ge1}a_jm^j$ the coefficients from binomial expansion and integration of $\sin^{2j}$ are $a_j=(2j+1)\binom{2j}{j}^2/((2j-1)16^j)$. These are decreasing. After eight terms the omitted magnitude is bounded by $a_8m^9/(1-m)$. This gives opposite signs at $3/4$ and $17/20$.

## 8. Relation to earlier work

* [P] [Physics Commons PC-91383](https://openrsi.foundation/openrsi-physics/commons/p/PC-091383/) and [Xiaotian Li's proposal #13558](https://github.com/OpenRSI-Foundation/physics-commons/issues/13558). The proposal gives the circle comparison. Section 5 improves it strictly with the same allowed contacts and free winding.
* [M] T. Miura, [Li–Yau type inequality for curves in any codimension](https://link.springer.com/article/10.1007/s00526-023-02559-7) (2023), especially Theorem 1.3, Proposition 3.9, Lemmas 3.10–3.11 and Proposition 3.17. The free constant, odd obstruction, strict gap, existence and common-multiplier piecewise elastica structure are prior results. We use the angle bounds and irrationality from this paper. The weighted bound for prescribed lifted turns and the optimization of the compatible pieces are the steps giving (4).
* [S] T. Miura, [Elastic curves and self-intersections](https://arxiv.org/pdf/2408.03020#page=22), Theorems 1.1 and 4.1 and Problem 4.2. See also the [MATRIX version, p. 363](https://www.matrix-inst.org.au/wp_Matrix2016/wp-content/uploads/2024/2024_Du/Miura.pdf#page=27). The unit-length problem here is equivalent by scaling and arclength parametrization.
* [Y] T. Miura and K. Yoshizawa, [Pinned planar p-elasticae](https://arxiv.org/pdf/2209.05721), §5, and F. Gruen and T. Miura, [Regularity and structure of non-planar p-elasticae](https://arxiv.org/pdf/2501.07987), Theorems 1.8, 5.9 and 5.10. These address sharp free-leaf equality for varying powers and the latter includes nonattainment gaps. We keep the power equal to two and determine the constrained minimum above the free-leaf value.
* [E] [Optimal thresholds for preserving embeddedness of elastic flows](https://arxiv.org/pdf/2106.09549), in particular Definition 2.11. Its embedded cuspidal pieces have opposite endpoint tangents. Here the proof treats arbitrary returning arcs, and turns of magnitude at most $\pi$ are excluded at the loop optimum.
