# Stationary restart cost on growing rings at critical density

## 1. Result and scope

Let $N\ge2$ cars occupy $3N$ cells, with initial spacing three and speed two as in [Physics Commons PC-91421](https://openrsi.foundation/openrsi-physics/commons/p/PC-091421/).
Use the **old** number $g_i$ of empty cells up to car $i+1$ and the **old** speed $v_i$ to propose $\min(2,g_i,v_i+1)$ in A and $\min(2,g_i)$ in F. Independently at each car and time, subtract a Bernoulli-$p$ mark from the proposal, flooring at zero. In particular both rules can brake from one to zero. Move simultaneously and keep the resulting speeds. Take time to infinity at fixed $N,p$ before varying either parameter. Write $D_X$ for the stationary per-car delay $2-v_i$ averaged over cars, $X=A,F$.

**Theorem.** Put $L=N\sqrt p$. Along every sequence with

$$
 L\longrightarrow\infty,\qquad \delta=L^4/N=N^3p^2\longrightarrow0,
 \tag{1}
$$

we have

$$
 D_F=d_N+p+o(p),\qquad D_A=d_N+4p+o(p),
 \qquad D_A-D_F=3p+o(p).
 \tag{2}
$$

Here $d_N$ is the **finite-ring** rate in (5) below. The per-cell current loss is $(D_A-D_F)/3$. The theorem leaves open sequences outside (1) in the question. It covers, for example, $p=N^{-7/4}$. At $p=N^{-3/2}$ the second parameter in (1) already equals one.

Xinglang Zhang and Zhiqing Cui [proposed the problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/14069). Their [fixed note](https://github.com/DelicateNorman/traffic-restart/blob/8e5bbb9297b96930dd27dc255ed06facf0dea906/proof.md) gives the common leading law in the full regime, the difference for $N^2p\to\infty$ with $N^2p=o(\log N)$, and fixed and crossover limits. We use their height and speed-one comparison, the two time directions, and their near-maximum bridge calculation. We extend the diverging window to $N^2p=o(\sqrt N)$ and separate both corrections. The main new estimates are a coupling trial of polynomial duration, a one-row projection of the restart constraint, and control of the accumulated perturbations in cyclic total variation. No independence of the traffic gaps is assumed.

Throughout, constants in bounds are absolute unless indexed or stated otherwise, for all sufficiently large parameters along (1). We use $x\lesssim y$ for $x\le C y$.

## 2. Heights, stationary inputs and projection

Write the unwrapped position as $3i+2t-h_i(t)$, so $g_i=2+h_i-h_{i+1}$. All car indices are cyclic. Set $s_i=h_{i+1}-h_i$, let $a_i$ be the previous-stop indicator in A and zero in F, and use $B_i=B_i(t)$ for the current marks. With primes denoting the next time,

$$
 d_i=\min(2,\max(a_i,s_i)+B_i),\qquad
 h'_i=h_i+d_i,\qquad a'_i=\mathbf1_{\{X=A,\ d_i=2\}} .
 \tag{3}
$$

Indeed the spacing identity gives $s_i\le2$, and $h'_i\ge h_{i+1}$ preserves that bound. A rise $s_i=2$ requires a previous delay two at $i+1$, since $h_i(t)\ge h_{i+1}(t-1)$. In A this implies $a_{i+1}=1$.

With $y=h+a$ one has $h'_i\ge\max(y_i,h_{i+1})$ and $y'_i\le\max(y_i,y_{i+1})+2B_i$. For the latter, a blank stop uses the rise-two implication, while a mark can add one delay and one flag. Thus $N$ blank rows leave both heights and augmented heights flat at the old maximum of $y$. The first step attains this value in $h$ at a maximizing site and the next $N-1$ propagate it. One more blank row restores speed two everywhere. The same argument works after a first update from arbitrary legal gap-speed states, since the gaps sum to $2N$ and the rise-two implication then applies. This proves uniqueness for the finite chains. We can and do couple both models and the comparison below in stationarity using common two-sided marks and past blank runs. Heights are only stationary modulo additive constants.

For any vector $x$ write

$$
 (T_B x)_i=\max(x_i+B_i,x_{i+1}),\qquad Y(t+1)=T_{B(t)}Y(t).
 \tag{4}
$$

A path at $i$ may stay and earn $B_i$ or move to $i-1$ earning zero. Paths maximize accumulated reward. The map commutes with additive shifts and is nonexpansive in the sup norm. Its stationary slopes are as in Section 4 of the fixed note. For completeness, the quantities $q_i=1+Y_i-Y_{i+1}$ are nonnegative from flat start, with sum $N$. They update to $q_i-u_i+u_{i+1}$, where $u_i=(1-B_i)\mathbf1_{\{q_i>0\}}$. Give sites independent weights proportional to $w(k)z^k$, $w(0)=p$, $w(k)=1$ for $k>0$, with $0<z<1$. The weights for residual $j=q_i-u_i$ and outputs zero and one are $p z^j$ and $(1-p)z^{j+1}$. Thus outputs are independent of residuals and shifting them preserves the product law. Conditioning on the conserved sum preserves invariance. Blank runs give uniqueness. If $r$ counts rises of one, choosing the zero gaps and distributing the excess gives

$$
 \Pr(r=j)\ \propto\ \binom Nj\binom{N-1}j p^j,\qquad
 d_N=p+(1-p)\mathbb E r/N .
 \tag{5}
$$

This is the mean growth per site and step of $Y$. Backward scores evolve by
$(T_B^* V)_i=\max(V_i+B_i,V_{i-1})$. Their stationary slopes have the reflected law (5). One has $\max_i((T_B x)_i+V_i)=\max_i(x_i+(T_B^*V)_i)$. With a stationary backward profile independent of fresh $B$, the mean change at a fixed backward coordinate is also $d_N$.

Call a site active if $s_i>0$ or $a_i=1$. Put $C_{t,i}=B_i(t)\mathbf1_{\{\text{active}\}}$ and $C_t=\sum_i C_{t,i}$. We project one row ahead by defining

$$
 b_{t,i}=\max(h_i+a_i+B_i,h_{i+1}),\quad
 e_{t,i}=B_i\mathbf1_{\{s_i=1,\ a_i=0\}},\quad
 h(t+1)=b_t+e_t .
 \tag{6}
$$

The equality follows by checking (3), including the cap when $s_i=2$. In particular $b_t$ is independent of all rows strictly after $t$ modulo shifts. With $B'=B(t+1)$,

$$
 b_{t+1,i}=\max(b_{t,i}+e_{t,i}+a'_i+B'_i,\ b_{t,i+1}+e_{t,i+1}),
 \qquad 0\le b_{t+1}-T_{B'}b_t,\quad
 \|b_{t+1}-T_{B'}b_t\|_1\le3C_t+C_{t+1}.
 \tag{7}
$$

Each $e$ costs at most two across the two outputs. A fresh flag without rise two costs at most one and requires an active mark. For a flag from $s_i=2$, we have $b_{t,i}=h_{i+1}$ and $b_{t,i+1}\ge h_{i+1}+1$ in A. Hence this flag can increase the projected output only by at most $B'_i$, then at an active site. This is why propagation of a stop does not incur a new charge at every step.

## 3. Stationary shape estimates

Write $\operatorname{osc}x=\max x-\min x$. For each fixed positive integer $m$,

$$
 r/L\ \xrightarrow{\Pr}\ 1,\qquad
 \mathbb E r^m\lesssim_m L^m,\qquad
 \operatorname{Var}r\gtrsim L,\qquad
 \|\operatorname{osc}Y\|_{L^m}\lesssim_m \sqrt L .
 \tag{8}
$$

The consecutive mass ratio in (5) is $p(N-j)(N-1-j)/(j+1)^2$. The mode $j_*$ satisfies $j_*/L\to1$ by this ratio. The tails outside $(1\pm\epsilon)L$ vanish by geometric bounds starting at $(1\pm\epsilon/2)L$, and the ratio is at most $1/4$ beyond $2L$. For the variance, within $\sqrt L+2$ of the mode the logarithm of the ratio changes by $O(1/L)$ per index. Since it crosses zero at the mode, at least order $\sqrt L$ masses are within a constant factor of the largest mass. Hence the largest is at most $C/\sqrt L$. An interval of radius $c\sqrt L$ around the mean contains at most half the mass for small enough fixed $c$ and large $L$.

Conditional on $r$, the $r$ positive slopes are ones and $r$ negative units are distributed uniformly as a weak composition into $N-r$ remaining positions. Let $H$ count units beyond the first in occupied positions. In the word of $r$ stars and $N-r-1$ bars, this counts the consecutive pairs of stars without a bar between them. Prescribing $k$ such joins between consecutively numbered stars and contracting the joins shows that

$$
 \mathbb E\left[\binom Hk\mid r\right]
 =\binom{r-1}k\frac{(r)_k}{(N-1)_k}
 \quad(1\le k<r)
$$

with falling factorials, and the moment is zero for $k\ge r$, $k>0$. Thus $\mathbb E H^m=O_m(1)$ since $L^2/N=o(1)$. Remove those $H$ repeated units and a uniformly chosen $H$ positive slopes. After deleting zero steps the remainder is a uniform simple bridge of $2(r-H)$ steps by exchangeability. The deleted part has oscillation at most $H$. For a bridge of length $2j$ the upper tail of its maximum at integer $u>0$ is $\binom{2j}{j+u}/\binom{2j}j\le \exp(-u^2/(2j))$ for $j>0$, by reflection and the product of ratios. The same applies to the negative minimum. This proves (8).

## 4. A polynomial coupling trial for the comparison rule

For $t$ fresh rows write $W_t(i,j)$ for the best path score from $i$ to $j$, taking $-\infty$ for impossible connections. Let

$$
 Z_t=\max_{i,j}W_t(i,j),\qquad U_t=\min_i\max_j W_t(i,j).
$$

Thus $Z_t$ has free endpoints and $U_t$ is the worst starting score with free end. We use a prime on these scores for a fresh following interval. We will prove the following two statements with absolute $A_0<\infty$, $\gamma>0$.

* For $b\ge\sqrt L$, a block of $\lceil A_0 b^2\rceil N$ rows with probability at least $\gamma$ sends **all** inputs of oscillation at most $b$ to one output modulo constants.
* A block of $\lceil A_0 L^2\rceil N$ rows with probability at least $\gamma$ does so for **all** inputs, without an oscillation bound.

The events depend only on the block. They also work in longer blocks, by using a prefix and then preserving equality modulo constants.

### 4.1. Fluctuations from the exact stationary rate

The flat output has expected oscillation $O(\sqrt L)$ at every time, since its distance in sup norm to the evolution from stationary heights normalized at one coordinate is bounded by the original stationary oscillation. The same comparison works backward, so $\mathbb E(Z_t-U_t)\lesssim\sqrt L$. Comparing the terminal maximum with the stationary terminal maximum also gives

$$
 |\mathbb E Z_t-t d_N|\lesssim\sqrt L .
 \tag{9}
$$

Indeed the stationary terminal maximum differs in mean from its specified coordinate by at most the expected oscillation.

Use stationary forward and backward boundary profiles $P,V$, each normalized to zero at coordinate zero, independent of each other and of the interior. Set

$$
 G_t=\max_{i,j}(P_i+W_t(i,j)+V_j),\qquad M_t=\sum_{s=0}^{t-1}\sum_i B_i(s).
$$

We claim the exact identity

$$
 \operatorname{Cov}(G_t,M_t)=t p(1-p)d_N'(p).
 \tag{10}
$$

For fixed $N,p$, the expectation of $G_t$ is $t d_N+\mathbb E\max_i(P_i+V_i)$ by stationarity. Differentiate first in the interior probabilities alone, holding both boundary laws fixed. Each row contributes the same derivative $\kappa$, independent of $t$ and of the row. In fact the preceding forward profile and the following backward profile have independent stationary slopes, and their offsets cancel from the difference when that row is varied. The interior derivative is also $\operatorname{Cov}(G_t,M_t)/(p(1-p))$ by differentiating the Bernoulli mass. On differentiating all laws, the two boundary contributions are bounded independently of $t$ for fixed $N,p$. These laws have finite support and differentiable masses by (5), with derivatives summing to zero. Changing a normalized boundary changes $G_t$ by a bounded amount independent of $t$. Comparing derivatives, dividing by $t$ and sending $t$ to infinity gives $\kappa=d_N'(p)$, proving (10) for **every** $t$.

Equation (5) gives $d_N'=1-\mathbb E r/N+(1-p)\operatorname{Var}(r)/(Np)\gtrsim 1/\sqrt p$. By (10), $\operatorname{Var} M_t=Ntp(1-p)$ and Cauchy-Schwarz, the standard deviation of $G_t$ is at least $c\sqrt{t/N}$. Since $|G_t-Z_t|\le\operatorname{osc}P+\operatorname{osc}V$, (8) implies

$$
 \operatorname{sd}(Z_t)\ge c\sqrt{t/N}-C\sqrt L .
 \tag{11}
$$

### 4.2. The fluctuation is visible with positive probability

Fix a horizon $T$. Put $d=d_N$ and $H_T=\sqrt L+\max_{s\le T}\mathbb E|Z_s-sd|$. The same first moments for $U_s$ are at most $C H_T$. We show

$$
 \max_{s\le T}\|Z_s-sd\|_{L^2}\lesssim H_T .
 \tag{12}
$$

For a split into lengths $u,v$ we have

$$
 Z_u+U'_v\le Z_{u+v}\le Z_u+Z'_v,\qquad
 U_u+U'_v\le U_{u+v}\le U_u+Z'_v.
$$

These follow by concatenation, using for the last upper bound a worst start for the prefix. Stop at the first $s\le T$ with $Z_s-sd\ge a$. Given this prefix, $U'_{T-s}-(T-s)d\ge-a/2$ with probability at least $1-2C H_T/a$. Thus for $a=C_1 H_T$ sufficiently large the chance of a hit is at most $1/2$ by Markov's inequality on $|Z_T-Td|$. Stopping at $sd-U_s\ge a$ instead and using $U_{u+v}\le U_u+Z'_v$ gives the same conclusion for the negative excursion. The bounds hold also for any shorter horizon. Each stopped excess overshoots by at most one because both scores increase by zero or one per step. For a further increase of $a$ beyond this overshoot one needs a new excursion in fresh rows, by subadditivity of $Z$ and superadditivity of $U$. More explicitly, for either process $X_s=Z_s-sd$ or $X_s=sd-U_s$ we have $X_{s+v}\le X_s+X'_v$. At the first hit of $a$, the remaining process must therefore reach $(k-1)(a+1)$ if the original reaches $k(a+1)$. Independence of fresh rows gives a running tail at $k(a+1)$ bounded by $2^{-k}$ by induction. Since $U_s\le Z_s$, this proves (12).

Take $T=\lceil A_0 b^2\rceil N$ for $b\ge\sqrt L$. By (11) and (12), $H_T\gtrsim\sqrt{A_0}\,b$ for large $A_0$. Choose a deterministic $t\le T$ maximizing the first moment in $H_T$. By (9), for an independent copy $\bar Z_t$,

$$
 \mathbb E|Z_t-\bar Z_t|\ge\mathbb E|Z_t-\mathbb E Z_t|
 \ge H_T-C\sqrt L\ge H_T/2 .
 \tag{13}
$$

### 4.3. Disjoint witnesses and coupling

Let $J_t$ be the largest possible lesser score of two vertex-disjoint paths in the block of length $t$. There are at least two disjoint constant paths. For every positive integer $k$, the event $J_t\ge k$ provides two disjoint sets of marked stays certifying $Z_t\ge k$. By the van den Berg–Kesten inequality for increasing events ([Theorem 2.11](https://probability.dmi.unibas.ch/cerny/teaching/percolation.pdf)), $\Pr(J_t\ge k)\le\Pr(Z_t\ge k)^2$. Thus $J_t$ is stochastically bounded by $\min(Z_t,\bar Z_t)$.

For clarity, only the elementary $p\le1/2$ case of this inequality is needed. Write $A\square B$ for the existence of disjoint sets of ones forcing increasing events $A,B$. Split on the last bit with sections $A_i,B_i$ of probabilities $a_i,b_i$. The zero section is $A_0\square B_0$, while the one section is the union of $A_1\square B_0$ and $A_0\square B_1$, with intersection containing the zero section. Induction from zero bits therefore bounds the probability by $(1-2p)a_0 b_0+p(a_1 b_0+a_0 b_1)$. The product of the two marginal probabilities exceeds this bound by $p^2(a_1-a_0)(b_1-b_0)\ge0$.

Clip scores to $[td-C_2 H_T,td+C_2 H_T]$ with the increasing 1-Lipschitz map $f$. By (12) the mean absolute clipping loss for $Z_t$ is at most $C H_T/C_2$. Taking $C_2$ large, (13) yields

$$
 \mathbb E[f(Z_t)-f(J_t)]\ge \tfrac12\mathbb E|f(Z_t)-f(\bar Z_t)|\ge H_T/8 .
$$

The integrand lies in $[0,2C_2H_T]$. Hence with probability at least an absolute $\eta>0$, $Z_t-J_t>H_T/16$.

For an initial profile of oscillation at most $b$, every optimizer to any terminal site has path score at least $Z_t-b-O_t$, where $O_t$ is the oscillation of the flat output. Indeed the input can change the preference between two paths by at most $b$. Since $\mathbb E O_t\lesssim\sqrt L$, increasing $A_0$ ensures $b+O_t<H_T/16$ except with probability less than $\eta/2$. On the intersection of the good events every two such optimizers meet. For two inputs $x,y$ and output sites $i,j$, swap the tails of optimizers for $(x,i),(y,j)$ at a meeting. This gives $x'_i+y'_j\le x'_j+y'_i$ for the two output vectors. Exchanging the terminal sites gives equality, hence equality of slopes.

For arbitrary inputs use $b=L$ to choose the time. Then $t\ge2N$ for large $A_0$, since (5), (8), (9) imply $\mathbb E|Z_s-sd|\lesssim L$ for $s\le2N$. Every pair of endpoints can be joined with score at least $Z_t-Z_N^{\rm first}-Z_N^{\rm last}$ by keeping the middle of a free optimizer and using the first and last $N$ rows for connections. Here each subtracted free maximum has mean $O(L)$. This lower bound also holds for every optimizing path from an arbitrary profile to a specified site, by comparison with a path starting at an input maximum. Increasing $A_0$ again and applying Markov's inequality gives the same meeting argument. This proves both trials with $\gamma=\eta/2$.

## 5. Counting perturbations

Let $A_t$ denote the number of active sites (for either fixed rule). On a slab of $N$ rows let $Z^+$ count the most marks a path can collect when **either** type of step earns the arrival mark. For $1\le k\le N$,

$$
 \Pr(Z^+\ge k)\le\binom Nk\binom{2N+k}k p^k
 \le(C L^2/k^2)^k .
 \tag{14}
$$

Indeed, lift the starting index into $[0,N-1]$. At any $k$ chosen rows the arrival indices are weakly decreasing in $[-N,N-1]$, and the chosen bits are independent even after reduction modulo $N$ because the times differ. The tail is zero for $k>N$. Consequently $\mathbb E\exp(Z^+)\le \exp(C L)$, by summing beyond a sufficiently large multiple of $L$.

The maximum of $y$ increases by at most $2Z^+$ on a slab by Section 2, and the terminal minimum of $h$ reaches at least the initial maximum of $y$ by propagation. Thus over a slab the gain at each car in $h$ is at most twice the sum of $Z^+$ on this slab and its predecessor. Each active site incurs at least one delay. Writing $S=\sum A_t$ over $K$ successive slabs and $J=\sum C_t$ over the same rows, we obtain

$$
 S\le4N\sum_{j=0}^K Z^+_j,\qquad
 \mathbb E A_t\lesssim L,\quad
 \mathbb E J\lesssim K L^3/N,\quad
 \mathbb E A_t^2\le N\mathbb E A_t .
 \tag{15}
$$

Here $j=0$ is the preceding slab and stationarity gives the one-row estimate. Activity is determined before the row marks. In particular, for $v\ge1$ and $1\le K\le C_0 L v$, for each fixed $\epsilon>0$ and all sufficiently large parameters in (1),

$$
 \Pr(J>\epsilon v)\le C_\epsilon e^{-c_\epsilon v}.
 \tag{16}
$$

In fact (14) and independence across slabs give $\Pr(S>C_3 N L^2 v)\le e^{-L^2 v}$ for sufficiently large $C_3$ depending on $C_0$. Iterated conditional expectation gives $\mathbb E\exp(J-(\exp(1)-1)p S)\le1$. On the retained range for $S$, the compensating term is $O(\delta v)$, which proves (16). These bounds also apply if the time interval is covered by the stated number of slabs, with arbitrary deterministic initial row for the cover.

In A the number of current flags is at most the number of active marks in the preceding $N$ rows. To see this, trace a flag backward. Each step either finds an active mark or has incoming rise two and traces to the next car's previous flag, at the same post-update height since the delay was two. A chain of $N$ such transfers would return to the same car at the same height despite a delay two, impossible by monotonicity in time. Distinct flags at one time trace to distinct marks, since the transfers follow distinct $i+t$ diagonals modulo $N$. In F the same argument with the indicator of a previous delay two works even though the rule discards it. In particular the expected numbers of flags and of rises two are $O(L^3/N)=o(1)$, and each of those counts tends to zero in every fixed positive moment by (15)–(16).

## 6. Comparison in cyclic variation

For a vector $w$ let $\mathcal V(w)=\tfrac12\sum_i|w_{i+1}-w_i|$. This is the sum of positive increments and dominates the oscillation. Under a common mark row, $(T_B x-T_B z)_i$ lies between $(x-z)_i$ and $(x-z)_{i+1}$. Inserting these intermediate values in cyclic order and deleting the original entries shows contraction of $\mathcal V$. Also $\mathcal V(w)\le\|w\|_1$.

For each traffic rule define $R_t=\mathcal V(b_t-Y(t+1))$ in the stationary coupling. Over $m$ subsequent rows the projected state differs from an unperturbed run of (4) from the **same** $b_t$ in variation by at most

$$
 E_{t,m}=4\sum_{j=t}^{t+m} C_j,
 \qquad R_{t+m}\le R_t+E_{t,m}.
 \tag{17}
$$

This follows by iteration of (7). If the comparison trial synchronizes the two initial vectors $b_t,Y(t+1)$, we have $R_{t+m}\le E_{t,m}$ even if perturbations occurred. The trial uses rows $t+1,\ldots,t+m$, independent of those initial slopes. No independence from $E_{t,m}$ is needed.

We prove $R_t\to0$ in every fixed positive moment. Write $F(v)=\Pr(R_t>v)$, independent of $t$. For $1\le v\le L$ choose $b=3\sqrt{Lv}$ and $m=\lceil A_0 b^2\rceil N$. When $R_t\le2v$ and $\operatorname{osc}Y(t+1)\le\sqrt{Lv}$, both inputs have oscillation at most $b$. For $v>L$ choose the unrestricted trial instead. Either way, $E_{t,m}$ is covered by (16) with a fixed $C_0$. For fixed $0<\epsilon<1/2$ and arbitrary positive integer $k$, use (8) at moment $2k$ to bound the oscillation exception by $O_k(v^{-k})$. With (16) and (17) this gives

$$
 F(v)\le (1-\gamma)F((1-\epsilon)v)+\gamma F(2v)
             +C_{\epsilon,k}v^{-k},\qquad v\ge1 .
 \tag{18}
$$

Indeed, outside $E_{t,m}>\epsilon v$, a final value over $v$ requires an initial value over $(1-\epsilon)v$. In the band up to $2v$ a successful trial excludes this outcome except for the stated oscillation tail. This proves (18) including the error events by union bounds.

For each $j\ge1$ take $k>j$ and then $\epsilon$ small enough that $(1-\gamma)(1-\epsilon)^{-j}+\gamma 2^{-j}<1$. Integrate against $j v^{j-1}$ from one to infinity. All moments are finite at fixed $N$ because the relative states are finite. Including the part below one gives $\mathbb E R_t^j=O_j(1)$ uniformly.

Finally use $b=B\sqrt L$ with $B\ge2$ fixed. The trial works when $\operatorname{osc}Y(t+1)\le b/2$ and $R_t\le b/2$. By (15) the probability of any perturbation in (17) is $O_B(\delta)$. Independence of the trial from the inputs and stationarity now give

$$
 \gamma\Pr(R_t>0)\le\Pr(\operatorname{osc}Y(t+1)>b/2)+\Pr(R_t>b/2)+O_B(\delta).
$$

First take the limit superior in (1), then send $B$ to infinity. This proves convergence in probability, hence in moments by the uniform bounds of higher order. Equation (6) and the one-row bound by (15)–(16) give the same conclusion for

$$
 R=\mathcal V(h(t)-Y(t)),\qquad \mathbb E R^j=o(1)\quad(j\ge1).
 \tag{19}
$$

## 7. Extracting a one-row correction

Let $W$ be a stationary backward profile from beyond row $t+1$, independent of the history through that row and normalized at zero. Put $V=T_{B'}^*W$. Here and below the backward vector is independent of the past, with internal correlations prescribed by (5). For any vector $x$ set

$$
 \Delta_i(x)=\max_j(x_j+V_j)-(x_i+V_i).
$$

With $b=b_t$ the exact drift identity is

$$
 D_X-d_N=\mathbb E\left[\max_i(b_{t+1,i}+W_i)-\max_i(b_i+V_i)\right].
 \tag{20}
$$

Indeed $b_{t+1}$ and $b_t$ have the same stationary slopes, with mean growth $D_X$ at coordinate zero by (6) and stationarity of $e$. The backward shapes at the two cuts have the same law, each independent of its corresponding projected input, and $V_0-W_0$ has mean $d_N$. Subtracting the offsets leaves equal expected shape terms. This accounts for the time average per car, with no further division by $N$.

Let $I_i=\mathbf1_{\{s_i=1,\ a_i=0\}}$ and $k_F=1,\ k_A=2$. We claim

$$
 \frac{D_X-d_N}{p}
 =\mathbb E\sum_i I_i(k_X-\Delta_i(b))_+ +o(1).
 \tag{21}
$$

First, in (7) retain all $e_i=B_i I_i$ but replace $a'_i$ by $\mathbf1_{\{X=A\}}e_i$. By the rise-two argument following (7) this changes the maximum in (20) by at most $\sum_{s_i=2} B'_i+\sum_{a_i=1} B_i$. Its expectation is $o(p)$ by Section 5. With this replacement the contribution for each $e_i=1$ competes against the unmodified maximum $\max_j(b_j+V_j)$ with a move worth $b_i+1+W_{i-1}$ or a stay worth $b_i+k_X+B'_i+W_i$. In F the better score is $b_i+k_X+V_i$. In A it differs from that score by at most one, and only when $W_{i-1}>W_i+B'_i$. This has probability at most $\mathbb E r/N=O(L/N)$ by the reflected stationary slopes, independently of $e_i$. Summing costs gives $O(p L^2/N)=o(p)$.

If multiple tags fire, the maximum of their positive gains differs from their sum by at most $2 C_t(C_t-1)$. By conditional independence of marks given the past, its mean is at most $2p^2\mathbb E A_t^2=o(p)$ by (15). Finally, whenever $I_i=1$, equation (6) gives $b_i=h_{i+1}$ for either value of $B_i$, and other $b_j$ do not use $B_i$. We can replace $B_i I_i$ by $p I_i$ in the expected sum, proving (21).

## 8. Uniform integrability at the cut and evaluation

Write $z=Y(t+1)$ and $T_i=\mathbf1_{\{z_i-z_{i-1}=1\}}$. The tags in (21) can be replaced by $T_i$ at cost $o(1)$. First change to $\mathbf1_{\{Y_{i+1}(t)-Y_i(t)=1\}}$. At most $2R+\sum_i a_i$ indices differ by integrality, so use (19) and Section 5. Next, the incoming rise tag agrees with $T_i$ unless $B_i$ or $B_{i-1}$ is one or both neighboring incoming slopes at $i$ are nonzero, by (4). With at most $2r$ nonzero slopes in exchangeable positions, the expected number of exceptions is bounded by $2Np+4\mathbb E r^2/(N-1)=o(1)$.

We also need to replace $\Delta_i(b)$ by $\Delta_i(z)$, without multiplying a small error probability by the growing number of tags. For integer $u\ge0$ let

$$
 K_u=\sum_i T_i\mathbf1_{\{\Delta_i(z)\le u\}}.
$$

The slopes of $z,V$ are independent across the two vectors with forward and reflected laws. Let $r_1,r_2$ be their counts in (5), $n=r_1+r_2$. Denote by $\mathcal G$ the event of no repeated negative units in either original forward profile and no common nonzero edges after reflection. The join count of Section 3 and independent exchangeable locations give

$$
 \Pr(\mathcal G^c\mid r_1,r_2)\lesssim n^2/N,\qquad
 \mathbb E[n\mathbf1_{\mathcal G^c}]\lesssim L^3/N=o(1).
 \tag{22}
$$

On $\mathcal G$, conditional on counts, deleting flat steps leaves a uniform simple bridge of $2n$ steps for $z+V$, with a uniform subset of $r_1$ of its up-steps tagged, by exchangeability. We use the additional estimate

$$
 \mathbb E[K_u^2\mathbf1_{\mathcal G}]\lesssim (u+1)^5.
 \tag{23}
$$

Here are details. Bound $K_u$ by the number of cyclic vertices in the reduced bridge lying within $u$ of its maximum, excluding the duplicate terminal vertex. For $n=0$ the tagged count is zero. For $n>0$, rotate the bridge at the first of a pair of vertices, making its value zero. If both vertices qualify, the maximum is at most $u$ and the second value $x$ lies in $[-u,u]$. For simple symmetric walk let $P_\ell^u(a,b)$ be the probability of ending at $b$ from $a$ in $\ell$ steps and staying at most $u$. Reflection gives

$$
 P_\ell^u(0,x)=P_\ell^u(x,0)
 =p_\ell(|x|)-p_\ell(2u+2-x)
 \lesssim (u+1)^2(\ell+1)^{-3/2}
$$

for the free walk mass $p_\ell$. Indeed $p_\ell(y)-p_\ell(y+2)=p_\ell(y)2(y+1)/(\ell+y+2)$ for admissible $y\ge0$, and $\max p_\ell\lesssim(\ell+1)^{-1/2}$ by the central binomial estimate. Telescope up to $2u+2-x$ with impossible masses zero. Summing the two killed kernels multiplied together over $x$ and cyclic separations $\ell=0,\ldots,2n-1$, the second moment is at most

$$
 \frac{C(2n)(u+1)^5}{p_{2n}(0)}
 \sum_{\ell=0}^{2n-1}
 \frac{1}{(\ell+1)^{3/2}(2n-\ell+1)^{3/2}}
 \lesssim (u+1)^5 ,
$$

since $p_{2n}(0)\gtrsim n^{-1/2}$ and the sum is $O(n^{-3/2})$ by splitting at $n$. This proves (23).

Now $|\Delta_i(b)-\Delta_i(z)|\le R_t$. For $R_t=0$ the gains agree. For $R_t=j\ge1$ the error in the tagged sum is at most $2K_{j+2}$. On $\mathcal G^c$ use (22). On $\mathcal G$ use Cauchy-Schwarz and (23), yielding a bound

$$
 C\sum_{j\ge1}(j+3)^{5/2}\Pr(R_t=j)^{1/2}=o(1)
$$

by Section 6, for example by bounding each probability by $\mathbb E R_t^{10}/j^{10}$. This step requires no independence between the variation error and the near-maximum count.

It remains to compute $\mathbb E K_0$ and $\mathbb E K_1$. On $\mathcal G$ with $n>0$, rotate to immediately after a uniformly tagged up-step, when one exists. The remaining $2n-1$ steps are uniform from zero to $-1$. By reflection at $u+1$ the chance that the maximum is at most $u$ is

$$
 1-\binom{2n-1}{n+u+1}\big/\binom{2n-1}{n-1}.
$$

This gives $2/(n+1)$ at $u=0$ and $6n/((n+1)(n+2))$ at $u=1$, as in the proposers' one-level test for the latter. Multiply by $r_1$, taking zero contribution when $r_1=0$. Removing the separation condition costs $o(1)$ by (22), and symmetry gives

$$
 \mathbb E K_0=\mathbb E\frac{n}{n+1}+o(1)\longrightarrow1,
 \qquad
 \mathbb E K_1=\mathbb E\frac{3n^2}{(n+1)(n+2)}+o(1)\longrightarrow3
$$

by (8) and boundedness. The integer gain in (21) counts $K_0$ for F and $K_0+K_1$ for A, up to the errors just proved. This establishes (2).

## 9. Remaining limitation

The coupling uses a typical trial of order $N L$ rows. The estimate for the expected number of perturbations there is $O(L^4/N)$. Once this does not vanish, the proof of small stationary variation in Section 6 no longer follows. The argument gives neither necessity of (1) nor a violating sequence for the full conjecture. All finite checks supplied alongside this proof are diagnostics only.
