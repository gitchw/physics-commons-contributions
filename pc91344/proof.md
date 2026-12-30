# Survival, last particles and the speeds of survivors

## Results

Use the unit delays and independent uniform speeds of [PC-91344](https://openrsi.foundation/openrsi-physics/commons/p/PC-091344/). Write $\theta(v)$ for survival of a leader with fixed speed $v$ and $m=\int_0^1\theta(v)\,dv$. All finite experiments below run until all collisions are over. In the experiment on labels $0,\ldots,n$, set the **last** speed to $w$ and let

* $L_n(w)$ be the probability the last particle survives,
* $B_n(w)$ be the probability the last particle is the **only** survivor.

Both terms at $n=0$ equal one. Put $L=\sum_{n\ge0}L_n$, $B=\sum_{n\ge0}B_n$ and $A(v)=\int_v^1B(w)\,dw$. A potential survivor is a label that survives the experiment stopped just after its emission, using the same speeds as in the infinite process. Write $Z_v$ for their number with speed strictly above $v$.

**Theorem 1.** For $0<v<1$,
$$
\theta(v)>0\quad\Longleftrightarrow\quad
\mathbb E Z_v<\infty\quad\Longleftrightarrow\quad A(v)<\infty.
$$
Quantitatively,
$$
A(v)\le\mathbb E Z_v\le e^{A(v)}-1,\qquad
1-A(v)\le\theta(v),\qquad \theta(v)(1+A(v))\le1
$$
where the last inequality is asserted for finite $A(v)$. In particular $v_c=\inf\{v\in(0,1]:A(v)<\infty\}$, with $A(1)=0$. The question $m>0$ is equivalent to the existence of a **single** $w<1$, $w>0$, with $B(w)<\infty$. Conditional on $m>0$,
$$
\lim_{v\uparrow1}\frac{1-\theta(v)}{1-v}=B(1)<\infty .
$$

**Theorem 2.** With an independent geometric number $N$ of particles, $\Pr(N=n)=(1-z)z^n$ for $n\ge0$ and $0<z<1$, the surviving speeds form a Poisson point process. Its intensity is given in Section 2. In the infinite process, on $(v,1)$ whenever $\theta(v)>0$, the speeds of actual survivors form a finite Poisson point process with intensity $\theta(w)L(w)\,dw$.

**Theorem 3.** In the original infinite process,
$$
m\le\frac{419298616095}{10^{12}}<\frac{21}{50}.
$$
This bounds a probability. It gives neither $v_c<1$ nor a proof of extinction. The only computer-assisted part of the theorems is the integer enclosure in Section 4.

## 1. A criterion using finite stopped experiments

As in [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/13101), use $x$ for distance and $y=t-x$. Viewed with $x$ increasing, a trajectory is $y=i+a x$ where $a=1/V_i-1$. Smaller slopes mean faster original particles. All slopes are nonnegative. Any bounded range of $y$ sees only finitely many labels, and no later influence can travel to smaller $y$. On each finite configuration the chronological descriptions agree, since on any one path the order by $x$ agrees with the order by $t$. Collisions of disjoint pairs can be processed in either order when independent. We ignore null ties throughout.

Removing the last trajectory from an experiment in which it survived alone leaves a completely annihilating configuration. Conversely, if the earlier particles all vanish, the last survives alone precisely when it avoids their paths up to removal. Increasing its slope moves it away from all these paths. Hence $B_n(w)$ and $B(w)$ are nonincreasing in $w$.

**The first actual survivor.** The probability that the first surviving label is $n$ and has speed in $dw$ is
$$
B_n(w)\theta(w)\,dw.
$$
Indeed its path separates all earlier particles from all later ones for its whole lifetime. Conditional on $w$, the prefix condition and survival from behind involve independent speeds. Conversely the two separated systems fit together along this same path. Actual survivors have decreasing speeds in label order. In a fresh tail, let $P(v)$ be the probability there is no actual survivor faster than $v$. Then
$$
P(v)=1-\sum_{n\ge0}\int_v^1B_n(w)\theta(w)\,dw,\qquad
\theta(v)\le P(v). \tag{1}
$$
A surviving extra leader leaves the original tail unchanged and cannot be slower than any of its survivors. Compare leaders of speeds $0<v<u\le1$ using the same tail sample. If the leader at speed $v$ survives, every follower in the unchanged tail stays strictly behind $vt$ throughout its lifetime. Since $ut>vt$ for $t>0$, the faster leader also avoids every encounter. Thus $\theta(v)\le\theta(u)$. Using this monotonicity in (1) proves that $\theta(v)>0$ implies $A(v)<\infty$ and gives the stated upper inequality. The series version of (1) avoids any product of zero and infinity.

**Counting potential survivors.** By Tonelli,
$\mathbb E Z_v=\int_v^1 L(w)\,dw\ge A(v)$. To bound this from above, sort the survivors of each prefix that ends in a potential survivor faster than $v$. Say their speeds are $1>w_1>\cdots>w_k>v$ in label order. Write $n_1$ for the number of labels preceding the first and $n_i$ for the number between survivors $i-1$ and $i$. All gaps are completely cleared. In each gap keep its right survivor and discard its left boundary, if present. The discarded boundary never interacted, so the right survivor survives alone in this smaller experiment. These $k$ necessary events use disjoint blocks of labels. Summing over all gap sizes and $k$, with the terminal label determined by them, gives
$$
\mathbb E Z_v\le\sum_{k\ge1}
\int_{1>w_1>\cdots>w_k>v}\prod_{i=1}^k B(w_i)\,dw_i
=e^{A(v)}-1 .
$$
If this expectation is finite, $Z_v$ is almost surely finite. [Meisel, Theorem 6 and Lemma 9](https://arxiv.org/pdf/2501.14219v2#page=6) now give $\theta(v)>0$. The independent constant delays and atomless speeds satisfy his hypotheses. This uses his implication from slow speed to infinitely many potential survivors. The integrability conclusion requires the preceding bounds. By monotonicity of $B$, integrability on $(v,1)$ implies finiteness at every $w>v$, and finiteness at $w$ gives $A(w)\le (1-w)B(w)$. This proves the single-speed test.

**A threat bound and the derivative.** In the tail starting at label 1, a particle killing the leader must have speed $w>v$. If its label is $n+1$, the $n$ intervening particles must already have annihilated one another. The killer would survive alone in that tail prefix with the leader absent and no subsequent emissions. Indeed, until contact both bounding trajectories isolate the intervening particles. A union bound gives $1-\theta(v)\le A(v)$.

For the matching asymptotic, let $C_n(v,w)$ be the probability the $n$ intervening particles, run alone, all disappear strictly inside the wedge between the leader and label $n+1$ of speed $w>v$, before the bounding lines meet. If in addition the latter survives from behind forever it kills the leader. The resulting events are disjoint by killer label, so
$$
\sum_{n\ge0}\int_v^1 C_n(v,w)\theta(w)\,dw\le1-\theta(v)\le A(v).
$$
For fixed $n$, as $v,w\to1$ with $w>v$, $C_n(v,w)\to B_n(1)$. The boundaries approach the two horizontal lines at $0,n+1$ and their meeting distance diverges. For a cleared finite configuration, avoidance up to its finite last collision is stable except at a boundary tie, a null event. A noncleared configuration always fails. The lower boundary at zero imposes no restriction in the limit. If $m>0$, take $w_0<1$ with $B(w_0)<\infty$. Then $A(v)\to0$, so $\theta(v)\to1$, and $A(v)/(1-v)\to B(1)$ by the same finite-configuration continuity for $B_n$ and domination by $B_n(w_0)$ for $v\ge w_0$. Divide the lower bound by $1-v$ and first take any finite number of terms, then increase that number. This proves the derivative claim.

## 2. A Poisson law for the speeds

Here positions and boundaries refer to the sheared picture. We index fixed particles by their original speed. Let $R_n(v,x)$ and $L_n(v,x)$ be probabilities that a fixed particle avoids a hit through distance $x$ from $n$ particles on the right (later) or left (earlier), respectively. Thus $L_n(v,\infty)=L_n(v)$. For $v\ge w$ let $H_n(v,w,x)$ be the probability that neither of two boundaries with speeds $v,w$ is hit through $x$ with $n$ random particles between them. Their lines never intersect. In this section a hat means $\widehat F=\sum_{n\ge0} z^n F_n$, with the same arguments as $F_n$.

We first prove
$$
\widehat H(v,w,x)=(1-z)\widehat R(v,x)\widehat L(w,x). \tag{2}
$$
For $j\ge1$ let $D_j(v;du,ds)$ be the measure of speed $u$ and meeting distance $s$ for a hit on the left boundary by the particle $j$ places to its right, with just these two particles and the $j-1$ intervening ones present. Let $E_j(w;du,ds)$ be its reflection in the sense of a hit on the right boundary from $j$ places to its left, using the original speed law. These subprobability measures have $u>v$ and $u<w$, respectively. The meeting distance has no finite atoms since the attacker's speed has a density.

Write $\widehat D=\sum_{j\ge1}z^jD_j$ and similarly for $\widehat E$. The following differentials denote measures in $s$, the distance variable. All products can be read coefficient by coefficient.
$$
\begin{aligned}
-d\widehat R(v,s)&=\int\widehat D(v;du,ds)\widehat R(u,s),\\
-d\widehat L(w,s)&=\int\widehat E(w;du,ds)\widehat L(u,s),\\
-d\widehat H(v,w,s)&=\int\widehat D(v;du,ds)\widehat H(u,w,s)
 +\int\widehat E(w;du,ds)\widehat H(v,u,s).
\end{aligned}
$$
For example, for a first boundary hit on the left, the attacking particle separates the removed block from the remaining interval until $s$. The hit in the small block must occur and both the attacker and the right boundary must have avoided hits from the remaining interval up to $s$. Given the attacking speed, these requirements use independent sets of random particles. Conversely these conditions join to give the first hit. The other splits follow by the same separation. Only ordered boundary speeds occur in the new intervals. The two prospective attackers for simultaneous boundary hits must be distinct and have independent continuous speeds, so their free meeting distances with the respective boundaries coincide with probability zero.

At zero distance all three hatted functions equal $1/(1-z)$. The product on the right of (2) satisfies the third equation by the product rule for continuous functions of bounded variation applied to each coefficient. That equation has a unique solution by induction in the power of $z$, since both kernels have zero constant term. This proves (2), also at infinity by taking the limit for each coefficient.

Now mark $k$ distinct survivors in increasing label order, without requiring them to be consecutive. Their speeds are $w_1>\cdots>w_k$. Suppress the distance argument $\infty$. Summing over the two outer gaps and the $k-1$ inner gaps, their expected counting measure has density on this ordered simplex
$$
(1-z)z^k\widehat L(w_1)
\left(\prod_{i=1}^{k-1}\widehat H(w_i,w_{i+1})\right)
\widehat R(w_k)
=\prod_{i=1}^k\lambda_z(w_i),
\qquad
\lambda_z(w)=z(1-z)\widehat R(w)\widehat L(w).
$$
Each marked line separates its adjacent gaps. The factor $z^k$ accounts for the marked particles themselves. Permuting the marks gives the full factorial moment densities. These determine the Poisson law, since expanding the expectation of $\prod_{\rm survivors}(1+f(w))$ for bounded nonnegative $f$ gives $\exp(\int_0^1 f(w)\lambda_z(w)\,dw)$ by Tonelli. The intensity is finite for each $z<1$.

**Check via a circle.** On the diagonal (2) gives $\lambda_z(w)=z\widehat H(w,w,\infty)$. On a circle of circumference $n+1$ with the $n+1$ sites at unit spacing and i.i.d. slopes, a designated site of speed $w$ survives with probability $H_n(w,w,\infty)$. Cut along its moving path until the first hit. Its two copies are precisely the parallel boundaries and no other particle can cross the cut before a hit. Distinct slopes force another meeting whenever at least two particles remain. Triple meetings have probability zero, also accounting for all integer windings. Parity and cyclic symmetry then give
$$
\int_0^1 H_n(w,w,\infty)\,dw
=\frac{\mathbf 1_{\{n\ {\rm even}\}}}{n+1},
\qquad \int_0^1\lambda_z(w)\,dw=\operatorname{atanh} z.
$$
In particular the empty probability is $\sqrt{(1-z)/(1+z)}$, consistent with the finite count law of [Broutin and Marckert, Theorem 1](https://arxiv.org/pdf/1709.00789v3#page=3) after geometric mixing. The circle average alone gives no localization near speed one.

For the infinite-process claim fix $v$ with $\theta(v)>0$. By Theorem 1 the set of faster potential survivors is finite almost surely. It contains every survivor above $v$ in every prefix. By [Meisel, Theorem 8](https://arxiv.org/pdf/2501.14219v2#page=7), their indicators stabilize almost surely as the prefix grows. Couple $N$ to increase to infinity as $z\uparrow1$ by a common independent uniform quantile. Thus the restricted survivor configuration stabilizes. Also $(1-z)\widehat R(w)$ tends to $\theta(w)$ for almost every $w$ by the same theorem conditioned on the first speed, and $\widehat L(w)\uparrow L(w)$. The bound $\lambda_z(w)\le L(w)$ is integrable on $(v,1)$. Convergence of Poisson counts on disjoint sets now proves the assertion. There is no assumption of monotonicity in the stopping index.

## 3. Bounding the survival probability in the original model

This part uses (1), independently of the Poisson result. A random slope has density $f(x)=(1+x)^{-2}$ for $x>0$. For two independent slopes $p,q$, define
$$
T(x)=\Pr(p>x,\ p>2q)
=\int_x^\infty\frac{p\,dp}{(p+2)(1+p)^2}
=2\log\frac{x+2}{x+1}-\frac1{1+x},\qquad h=T(0).
$$
This identity follows by differentiation and the zero limit at infinity. A pair starting at levels 1 and 2 meets below level 3 exactly if $p>2q$. It then clears before any subsequent trajectory can interfere.

### Blocks that clear before the next release level

Call a block of $n$ particles starting at levels $1,\ldots,n$ clear if they all disappear below level $n+1$. Such blocks can be concatenated freely because $y$ increases. We select blocks where no shorter nonempty prefix is clear. Odd prefixes cannot clear by parity. The two-particle choice has probability $h$.

For $1\le k\le4$, use the two disjoint choices below at length $2k+2$.

* **First pair together.** The first two slopes $p,q$ satisfy
  $$
  (1+1/(2k+1))q<p<(1+1/(2k-1))q .
  $$
  Each of the next $k$ successive pairs has slopes $r,s$ satisfying $r>2s$ and $r>2q/3$. They clear below their respective next levels. Indeed, if $q>r$, then $q-r<r/2<r-s$, so particle 2 cannot hit the first such pair before it clears. For more distant pairs the initial separation is larger. Successive pairs do not interfere by the level condition. The first two meet at $y=2+q/(p-q)$, strictly between $2k+1$ and $2k+3$. Hence every proper even prefix still has the first pair at its cutoff.
* **Outer pair together.** The first slope is $p$, the last is $s<p/(2k+2)$, and each of the $k$ inner successive pairs has slopes $r,u$ with $r>2u$ and $r>2p/3$. The same relative-speed comparison keeps the first trajectory from meeting an inner pair before it clears. Each inner pair clears below the next particle's starting level. The outer pair meets at $y=2k+2+(2k+1)s/(p-s)<2k+3$. No proper prefix can clear because the first particle lasts until it meets the last one.

In both cases any shorter clear prefix would also clear in the longer block, by level separation. The two cases have different first partners. Thus these choices across all lengths are mutually exclusive initial events. A concatenation of selected blocks has a unique parsing by successive first clears.

Writing $r_*$ for the sum of their probabilities and $x=t/(1-t)$ for $0<t<1$, independence gives
$$
r_*= h+\sum_{k=1}^4\int_0^1
\left(
\frac{2t(1-t)}{(2k+1+t)(2k-1+t)}
+\frac{t}{(2k+2)(1-t)+t}
\right)T(2x/3)^k\,dt. \tag{3}
$$
In the first term $x=q$ and the fraction is the difference of the tails at the lower and upper cutoffs for $p$. In the second $x=p$ and the fraction is the probability of the condition on $s$. In either case $f(x)\,dx=dt$. Section 4 verifies $r_*\ge481/1000$ and $386/1000\le h\le387/1000$.

### A lower bound on the series for a last particle surviving alone

Let $a=1/v-1$, $t=1-v=a/(1+a)$. After any concatenation, including the empty one, append either just the fixed last particle or a pair $p,q$ followed by it. In the second option require $p>q$ and $0\le 2q-p<a$. The pair meets at or above the last starting level but before the last trajectory could reach it, so the last particle survives alone. The condition at or above that level makes the extra pair distinguishable from a clear pair. More explicitly, the first-clear parsing consumes the selected blocks and then stops at the nonclear remainder of length two or at the empty remainder, excluding the fixed particle. The weight of this extra option is
$$
\begin{aligned}
\Delta(t)
&=\Pr(p>q,\ 2q-p<a)-h\\
&=\int_0^a\frac{dq}{(1+q)^3}
+\int_a^\infty\frac{dq}{(1+q)^2(1+2q-a)}-h\\
&=(1/2-h)(2t-t^2).
\end{aligned}
$$
The second integral is $h/(1+a)^2$ by $q=a+(1+a)u$. Summing concatenations in $B(v)$ gives
$$
B(1-t)\ge \frac{1+\Delta(t)}{1-r_*}
\ge b(t):=\frac{1000+113(2t-t^2)}{519}. \tag{4}
$$
Here $r_*<1$ since some samples of the first ten particles have strictly increasing slopes and no selected block.

### A loss even when the tail has no faster survivor

Use the first two slopes $p,q$ in the tail without the leader. If $p>2q$ and $p<a/2$, this pair clears below level 3 and the remaining tail is unaffected. In the presence of the leader, the first follower instead meets it at $y=a/(a-p)<2$, before the second can interfere. The event has probability $h-T(a/2)$. Its intersection with the event of no faster survivor in the unmodified tail therefore has probability $(h-T(a/2))P(v)$, by independence of the fresh tail after the pair. Subtract this loss in (1). With $Y(t)=\theta(1-t)$ one obtains
$$
Y(t)\le g(t)\left(1-\int_0^t b(u)Y(u)\,du\right),
\quad
g(t)=1-h+T\left(\frac{t}{2(1-t)}\right). \tag{5}
$$
Indeed (4) can be applied to the nonnegative sum in (1) even where $\theta$ vanishes. The bracket is nonnegative. The function $g$ decreases from 1 and $b$ increases. Endpoint values use limits.

## 4. Integer enclosure

Run `python -B verify.py` in this directory. The certificate uses $N=2048$ equal bins and scale $S=10^{12}$. It checks deterministic inequalities only.

* To enclose $T(x)$ use $u=1/(3+2x)$ and expand $4\operatorname{atanh}u-1/(1+x)$. The eleven positive terms through $u^{21}$ are rounded down separately at scale $S$. For the upper endpoint add eleven rounding units and round up the tail bound $4u^{23}/(23(1-u^2))$. The subtracted fraction is rounded outward. The limit $x=\infty$ uses $u=0$.
* In (3), on $[l,r]$ use $2l(1-r)$ for the first numerator, evaluate both first denominator factors at $r$, and evaluate the second fraction at $l$. Use the lower enclosure of $T$ at $x=2r/(3(1-r))$ as the base of the power. All these lower bounds are nonnegative. The resulting total lower bound on $r_*$ is $482294003917/S$.
* In bin $i$ starting at $l=i/N$, let $y_i$ be the integral of $Y$ on the bin, $b_i$ the downward rounding of $b(l)$, and $g_i$ an upper bound on $g(l)$ obtained with $h\ge0.386$ and the upper enclosure of $T$, capped at one. All are in real units here. Equation (5) gives
  $$
  y_i\le (g_i/N)D_i,\qquad D_i=1-\sum_{j<i}b_j y_j.
  $$
  Thus $D_{i+1}\ge D_i(1-b_i g_i/N)$. Starting with $D_0=1$, equality throughout gives the smallest possible residual at every step. It maximizes the sum of the $y_i$, since
  $$
  \sum_{i=0}^{N-1} y_i=\frac1{b_0}
  +\sum_{i=1}^{N-1}D_i(1/b_i-1/b_{i-1})-D_N/b_{N-1}
  $$
  and the costs are nondecreasing. The script checks the ordering and nonnegative multipliers. It rounds each residual and each contribution of this equality recursion **up**, which bounds the exact maximizing sum from above.

The upper numerator is $419298616095$. This proves Theorem 3. The code also checks a two-bin example and rejects invalid slopes, descending costs, an excessive bin cap, a weakened block certificate and an unsupported stricter conclusion. These checks concern the arithmetic. The verifier separately compares 20 coefficients in (2) with exact intersection enumeration on short words drawn from three diagnostic slopes. This checks the indexing and orientation of the boundary split. The continuous law and the infinite-process arguments require the proofs above.
