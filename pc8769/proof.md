# A logarithmic weakening of the exponential moment in planar curvature

## 1. Statement and use of prior work

Give the unoriented nearest-neighbour edges of the square lattice independent nonnegative finite weights with a common atomless law. Put $L(t)=\log(e+t)$ and $P_\beta(t)=t/L(t)^\beta$. Assume, for some $b>0$ and $0<\beta<1/4$,

$$
\mathbb E\exp\{bP_\beta(\tau)\}<\infty. \tag{H}
$$

Write $\mu$ for the time constant and $g(t)=\mu(1,t)$.

**Partial result for PC-8769.** With the unchanged intermediate arguments of [A](https://github.com/scottnarmstrong/FPP-fluctuations/blob/963cdb40fa18cdf38e3c0b30d5dfa6d30d15770d/paper/planar/planar.tex) as specified below, $g$ is twice continuously differentiable and $0<c\le g''(t)\le C$ on $[-1,1]$. In particular there is $c_F>0$ such that for all $\mu(z_i)=1$ and $0\le\lambda\le1$,

$$
1-\mu((1-\lambda)z_1+\lambda z_2)
\ \ge\ c_F\lambda(1-\lambda)\mu(z_1-z_2)^2. \tag{1}
$$

Here and throughout, positive constants may depend on the law and on fixed parameters. The coefficient of the squared distance in (1) implies the minimum-of-two-distances formulation in [Question 11](https://arxiv.org/pdf/1511.03262#page=31).

For example take the atomless survival function $\exp[-2P_\beta(t)]$ for $t\ge0$. The increasing function $P_\beta$ maps $[0,\infty)$ onto itself, so $P_\beta(\tau)$ is exponential of rate two. Yet $\exp(at)\Pr(\tau>t)\to\infty$ for every $a>0$. Thus (H) includes laws outside the scope of the formal theorem. It leaves stretched exponential tails of fixed power below one, power tails and all higher dimensions open here.

**Scope of the argument.** A is the pinned 117-page planar manuscript of the FPP-fluctuations project. Line numbers and source labels refer to that file. This is a proof by modification, conditional on the validity of the cited unchanged arguments in that manuscript, especially its record-scale, pinning, strip and response arguments. The upstream formal theorem assumes an exponential moment. Its conclusion cannot be applied directly under (H). No uniform estimate in a family of capped shape theorems is assumed. In particular the log moment in (H) is used for finite sums and finite-box concentration only. We prove the changed estimates below and indicate precisely where the weaker versions suffice. Sections 2–5 below also give an argument for the contact and flat-price bounds without using the curvature or response results. Corrections follow the [planar findings](https://github.com/scottnarmstrong/FPP-fluctuations/blob/963cdb40fa18cdf38e3c0b30d5dfa6d30d15770d/lean/ledger/PLANAR-FINDINGS.md).

## 2. One-sided estimates replacing the probability inputs of A

Write $n=|z|\ge1$ in Euclidean distance and $a(z)=\mathbb E T(0,z)$. The replacements for `b:pres`, `b:tail` and `b:mean` in A 240–270 are, for a deterministic sum of $m$ distinct edge weights, $v\ge0$ and $u\ge1$,

$$
\begin{aligned}
\Pr\left(\sum_{i=1}^m\tau_i>Cm+v\right)&\le C\exp[-cP_\beta(m+v)],\\
\Pr(T(0,z)<a(z)-C\sqrt{nu})&\le e^{-u},\\
\Pr(T(0,z)>a(z)+C(\sqrt{nu}+uL(u)^\beta))&\le e^{-u},\\
0\le a(z)-\mu(z)&\le C\sqrt{nL(n)} .
\end{aligned} \tag{2}
$$

**Length and a supply of edges that can be lowered.** Write $t_*=\inf\operatorname{supp} F$. Choose $v_*>t_*$ with $p=\Pr(\tau<v_*)$ so small that $6\sqrt p<1$. The probability that **some** simple path of length $j$ from a fixed site has fewer than half its edges heavy ($\tau\ge v_*$) is at most $4\cdot3^{j-1}2^jp^{j/2}$. Summing over $j\ge r$ costs $Ce^{-cr}$. This proves the cheap long path bound of A and existence of minimizing paths by finiteness of sublevels, also in connected subgraphs. It gives positivity of the subadditive norm. If heavy weights increase by one, test an increased minimizer in the old environment. Except on the preceding event it uses at least $|z|/2$ heavy edges. Taking expectations and scaling yields

$$
\mu^+(z)-\mu(z)\ge |z|/2,\qquad
\mu(z)-t_*|z|_1\ge (v_*-t_*)|z|/2 .
$$

The second inequality uses an original minimizer. Every walk $\pi$ from $x$ to $y$ uses at least $T^+(x,y)-T(\pi)$ heavy traversals by direct comparison. This proves `b:strict` in the present class and avoids any pattern theorem qualification. The increased law still satisfies (H), possibly with smaller $b$. Both free metrics obey the estimates below.

**Upper bounds.** For $X=\tau\wedge B$ and $0\le\theta\le b/(2L(B)^\beta)$,

$$
\mathbb E[X^2 e^{\theta X}]\le C,\qquad
\log\mathbb E e^{\theta X}\le\theta\mathbb E\tau+C\theta^2.
$$

Indeed $\theta X\le bP_\beta(X)/2$, and the rest of the moment absorbs the polynomial. Take $B=m+v$ and $\theta=c/L(B)^\beta$. A union bound for the truncations and the exponential Markov inequality give the first line of (2), absorbing the factor $m$ and treating bounded $B$ by constants.

Minimize over simple paths of length at most $C_0 n$ to obtain $Y$, and denote the capped version by $Y_B$. Choose $C_0$ large. Comparing to a coordinate path and using the cheap long path estimate gives

$$
0\le\mathbb E Y-a(z)\le C n\exp[-cP_\beta(n)]
$$

by Cauchy–Schwarz. In particular this is uniformly bounded. For $Z=e^{\theta Y_B}$, entropy tensorization on the finite box gives

$$
\operatorname{Ent}(Z)
\le \theta^2\sum_e\mathbb E[Z\,{\bf1}_{e\in\pi_B}(X'_e)^2e^{\theta X'_e}]
\le Cn\theta^2\mathbb E Z .
$$

Here $\pi_B$ is a selected minimizer, $X'_e$ an independent copy. Indeed conditional entropy is bounded by conditional covariance with the logarithm. Symmetrize by a fresh coordinate and keep the orientation in which the cost increases. The increase is at most $X'_e{\bf1}_{e\in\pi_B}$. Integration of $(\theta^{-1}\log\mathbb E Z)'$ gives a centered log moment bound $Cn\theta^2$. Optimizing up to the allowed endpoint gives an upper error $C(\sqrt{nu}+uL(B)^\beta)$ outside probability at most $e^{-2u}/2$ upon adjusting constants. With $B=D(n+u)^2$ and $D$ large, the probability of any cap in the box is at most $C n^2 e^{-bP_\beta(B)}\le e^{-2u}/2$. Use $T\le Y$ and $\mathbb E Y_B\le\mathbb E Y$. For $u\le\sqrt n$, $uL(B)^\beta\le C\sqrt{nu}$, and otherwise $L(B)\le C L(u)$. This proves the upper line uniformly.

**Lower bound.** With $Z=e^{-\theta Y}$, $\theta>0$, the same oriented difference now contains $1-e^{-\theta(Y'-Y)}\le\theta(Y'-Y)$ on $Y'>Y$. Only $\mathbb E\tau^2$ is needed. Thus $\Pr(Y<\mathbb E Y-s)\le\exp(-c s^2/n)$ with no cutoff on $\theta$. A path of more than $C_0n$ edges costing at most $a(z)\le Cn$ has probability at most $Ce^{-cC_0n}$ for $C_0$ sufficiently large. For $u\le n$ increase constants to absorb it, and for $u>n$ use nonnegativity with a sufficiently large threshold. Since $\mathbb E Y\ge a(z)$ this proves the lower line. This asymmetry is essential for the lower large-deviation rate.

**Mean.** Use the chord argument of A 268–270. Any continuous path $\eta$ from $0$ to $2z$ has two points in order with difference $z$. Otherwise $\eta(t)-\eta(s)-z$ on the triangle $0\le s\le t\le1$ avoids zero, while its boundary follows an arc from $-z$ to $z$, its negative and a constant, of odd winding. The length estimate and the first line of (2) confine a geodesic to a ball of radius $Cn$ outside probability $O(n^{-4})$. Simultaneously all pairs there cost at least their means minus $C\sqrt{nL(n)}$ by the lower line. Cut at vertices within one step of the chord ends. The middle displacement and the sum of the other two are each $z+O(1)$. Subadditivity and the bounded cost in mean of a unit correction give $a(2z)\ge2a(z)-C\sqrt{nL(n)}$. Divide by $2n$ and iterate on doubles. The resulting series proves (2).


## 3. Optimizing the initial rate bound

Use the ordinary and oblique coordinates of A 293–305. Distances, unless indicated, are physical. For rational $v$ of coordinate maximum norm one, let

$$
I_v(a)=\lim_{m\to\infty}-m^{-1}\log\Pr(T(0,mv)\le m(\mu(v)-a))
$$

along multiples of the denominator. On a fixed interval $a<2a_*$ about zero, this is finite uniformly by requiring weights on a shortest path within a fixed tolerance of $t_*$, using Section 2. Positive association and concatenation give the limit by subadditivity and convexity first for rational mixtures, then by local boundedness and monotonicity. By (2) and continuity $I_v(0)=0$ and $I_v(a)\ge c a^2$ for $0<a<a_*$. Uniformity in the charts follows from comparability of lengths. We will prove the following stronger initialization of A 515–569, simultaneously for all such $v$ at large $s$,

$$
\frac{I_v(y)-I_v(x)}{y-x}
\le C\frac{\log\log s}{(\log s)^{1/4}}
\quad (0\le x<y\le 1/s). \tag{3}
$$

Take $n=s^4$ for integer $s$, $z$ nearest to $nv$. With probability at least $1/2$, some path from zero to $z$ has at most $C_0 n$ edges, at least $cn$ heavy edges and cost at most $\mu(z)+n^{3/5}$ by (2) and Section 2.

Here are the details of the thin cover used in A. Parametrize any such length-bounded path at constant speed on $[0,n]$. For a dyadic interval $H$, denote by $e_H$ the maximum distance from the chord interpolant divided by $|H|$ and by $d_H$ the corresponding midpoint error. The successive dyadic conditional averages of velocity have orthogonal differences of magnitude $2d_H$ on $H$. Thus $\sum_H |H|d_H^2\le Cn$. Interpolating successively gives $e_H\le\sum_{j\ge0}2^{-j}\max_{H'\subset H,\,|H'|=2^{-j}|H|}d_{H'}$. Squaring by Cauchy–Schwarz with summable weights $2^{-j/2}$ bounds the square by the sum of $C2^{-3j/2}d_{H'}^2$ over descendants. Summing with weight $|H|$ costs $2^j$, so $\sum_H |H|e_H^2\le Cn$ too.

There are order $\log n$ dyadic lengths $l$ between $n^{1/10}$ and $n^{1/5}$. Some level has average $e_H$ at most

$$
\eta=D_0(\log s)^{-1/2}
$$

with $D_0$ fixed sufficiently large. Round the consecutive endpoints on mesh $\eta l$. Record the integers $\lceil e_H/\eta\rceil$, of sum at most $2n/l$. Starting at zero there are at most $C\eta^{-2}$ choices per next rounded endpoint. The integer lists cost at most $\exp(Cn/l)$ by counting compositions. Thicken the rounded chords by $(\lceil e_H/\eta\rceil+4)\eta l$ including incident edges. Since $e_H$ is bounded, the total number of edges covered is at most $C n\eta l$. Thus at some level a deterministic set of size $V\le Cn\eta l$ contains a witnessing path with probability at least $e^{-H_0}$ where $H_0\le C(n/l)\log\log s$, including the choice of level.

Independently on this set, with probability $\alpha=(\log s)^{1/4}/l$ replace the weight by the smaller of it and a fresh copy. Along the selected old path each heavy edge independently saves at least $(v_*-t_*)/2$ with probability at least $c\alpha$. With conditional probability at least $1/2$ the total saving exceeds $c_1 n\alpha$, which dominates $n^{3/5}$ since $l\le s^{4/5}$. The density of a minimum of two copies relative to the original law is bounded by two by a union bound. The likelihood ratio of the product change has second moment at most $\exp(V\alpha^2)$ because its individual densities are $1+\alpha(f-1)$, $\mathbb E f=1$, $0\le f\le2$. Cauchy–Schwarz therefore gives probability at least $\exp(-2H_0-V\alpha^2)/4$ in the original field for saving $c_2 n\alpha$ below $\mu(z)$. Concatenate $k$ translates using positive association, with $k$ a multiple of the denominator. Correct the displacement $k(nv-z)$ at cost $O(k)$ with probability tending to one using (2). Reducing $c_2$ to $c_3>0$ absorbs this and the norm rounding. Letting $k$ tend to infinity gives

$$
I_v(c_3\alpha)\le C(1+H_0+V\alpha^2)/n\le C(\log\log s)/l .
$$

Now $c_3\alpha\ge 2/s$. Bound all the secants in (3) by $I_v(c_3\alpha)/(c_3\alpha-1/s)$. The gain comes from using the full square-sum bound for the mesh, together with a tilt of size $\eta^{-1/2}/l$. In particular A's `r:flat` holds for every $K<1/4$ with $K>0$.

## 4. The two crossing probabilities and the contact count

Fix once and for all

$$
\beta<a<K<1/4 . \tag{4}
$$

The following details check the contact argument of A 348–755 under (H). Write $B(x,r)$ for a coordinate square clipped to a strip of width $N\ge2$. In the ordinary chart the face-parallel edges on the faces are omitted. In the oblique charts the steps are $\pm(1,0)$ and $\pm(1,\epsilon)$ with $\epsilon=\pm1$. Rectangles used for connections have transverse room and longitudinal width at least two. Replacing a missing vertical step via the neighbouring column costs a bounded number of steps. Denote the time constant of a transverse unit by $\mu_v$.

### 4.1. A quantitative crossing test

For large $h$, take $b_h=(\log h)^{-a}$, $L_0=h^\xi$, $\ell=\lceil h L_0\rceil$ with $\xi>0$ sufficiently small. Given a fixed large $M$ and $\|z\|_\infty=\ell$ in strip coordinates, put $v=z/\ell$. From (3) with $s=\lfloor L_0^{1/4}\rfloor$ and $I_v(1/s)\ge c/s^2$, choose $\tau_0\in(0,1/s)$ such that $I_v(\tau_0)=b_hh/\ell$. Every secant on this interval is at most $b_h/(100(M+C_2))$ for large $h$, for any fixed geometric constant $C_2$. Thus $S=\tau_0\ell\ge100(M+C_2)h$ and $S=o(\ell)$.

The probability of a path from zero to $z$ in the radius-$h$ tube of its chord costing at most $\mu(z)-S+h$ is at least $\exp(-1.1 b_hh)$. To see the finite-size step in A 578–596, use $\delta=b_h/(100 L_0)$ and $m=\lceil C\delta^{-3}\rceil$. At length $k\ell=n$ the rate event has probability at least $\exp[-n(I_v(\tau_0)+\delta/10)]$ for large $k$. Discard lengths greater than $C_0 n$, losing at most half by Section 2. Cut the simple path at successive first exits to distance $m$ in maximum norm, retaining the last piece. The list of displacements and upward integer rounded costs has at most $\exp(C(n/m)\log(2m))$ possibilities, by counting compositions of total cost $O(n)$. Each list uses disjoint witnesses for crossings inside the corresponding radius-$m$ squares.

Use the product bound for disjoint occurrence of decreasing events as in A 289–291, by dyadic quantization of independent uniforms and passage to the limit. For some list the sum of negative log crossing probabilities is at most $n(I_v(\tau_0)+\delta/3)$ and the total rounded cost at most $n(\mu(v)-\tau_0+\delta/4)$. The displacement, cost and negative log probability form a vector in four dimensions. Carathéodory's theorem preserves these sums with at most five types of pieces of multiplicities $n\lambda_i$ and $\sum_i\lambda_i\le C/m$. At the times $0,m,2m,\ldots,\ell$ including the last partial step, use cumulative counts $\lfloor t\lambda_i\rfloor$ in a fixed order between cuts. At cuts the error from $tv$ is $O(m)$ and each batch has bounded size. The final correction costs $O(m)$ in both weight and negative log probability by requiring bounded weights. Positive association suffices even on overlaps. Since $m=o(\delta h)$ for $\xi<1/4$, the tube fits and the total slack in both budgets is at most $\delta\ell$. This gives the claimed probability.

Conversely the probability of two disjoint paths between potentially different tube endpoints $u,w$, each costing at most $\mu(w-u)-S+Mh$, is at most $\exp(-1.7 b_hh)$. Order each pair by projection along the chord. Then $q=w-u$ satisfies $\mu(q)+\mu(z-q)\le\mu(z)+C_2h$. Concatenate $k$ translates of the indicated event and correct by $k(z-q)$ at cost at most $k\mu(z-q)+k\varepsilon$ with probability tending to one. By positive association and continuity as $\varepsilon\downarrow0$, the probability for a single pair is at most

$$
\exp[-\ell I_v((S-(M+C_2)h)/\ell)]\le\exp(-0.98 b_hh).
$$

Use disjoint occurrence and sum over $O(\ell^8)$ choices. No upper large-deviation estimate at speed $\ell$ was used.


### 4.2. Contacts selected by paths

Take two ordered singleton starts on the initial face, or let both families offer prices on the same finite integer interval $I$ there. In the latter case $G_1-G_2$ is strictly increasing and each offer function has Lipschitz constant at most $\mu_v-\kappa$, for fixed $\kappa>0$. The terminal price $f$ satisfies the same Lipschitz bound in both cases. Add a real lag $c$ to family two. Write $d$ for the strip metric, $D(x)$ for the cheapest priced arrival, $V(x)$ for the cheapest continuation including $f$, and $U=\min(D+V)=\min(u_1,u_2+c)$, where $u_i$ omit the lag. Strict type means the uniquely cheaper family. Each minimizing prefix to such a vertex has that strict type throughout. Ignore countably many exceptional lags per field.

Let $E_x(h,c)$ mean $D(x)+V(x)\le U+h$ and both strict types occur within metric distance $h$ of $x$. Define

$$
J(h)=\int_{\mathbb R}\sum_x\Pr(E_x(h,c))\,dc .
$$

Each witness can continue via $x$ within $3h$ of optimal, so $|u_1-u_2-c|\le3h$. From any one start a competing route remains within distance $C(N+h+Y)$ of that start with $\Pr(Y>s)\le C\exp[-c_1 P_\beta(s)]$. Indeed compare to a horizontal path, use the unchanged lower tail at transverse separation $r\gg N$ to obtain a lower cost $(\mu_v-\kappa/2)r-CN$ before prices, and then use the length bound on loop-erased prefixes to control the range. Sum over the remote heights, using (2) for the horizontal comparison. This also gives attainment and all fixed moments for the priced minima. Counting the area and integrating the lag band gives $J(h)\le C_{N,I_1,I_2}(1+h)^3$ initially.

We use the planar ordering lemma of A 402–416,

$$
d(x,y)\le |D(x)-D(y)|+10h \quad\text{at two contacts at the same lag.} \tag{5}
$$

In brief, take two strict prefixes to witnesses and a minimizing continuation at each center. On a prefix $D(w)\le D(x)+2h-d(x,w)$ and on the continuation $D(w)\ge D(x)+d(x,w)-h$. Violation of (5) separates the radius-$2h$ balls, keeps the arms out of the other ball and precludes intersections of prefixes with continuations outside the balls. Opposite prefixes are disjoint. Join the respective starts of each type in order outside the initial face, and the two ends outside the terminal face, extending the face points first. Stop the three connected sets at the balls. The three sets touch both balls and the outer face. Contracting and adjoining an exterior vertex gives a forbidden planar $K_{3,3}$ minor.

At a dyadic radius $r$ impose the tests on every pair in $B(x,r)$

$$
\mu(w-u)-\epsilon_*r\le d(u,w)\le C r .
$$

Test the upper bound by prescribed connections inside the square. For the lower bound test inside $B(x,C_*r)$, also excluding paths from the smaller square to its enlarged boundary at cost below the smaller norm diameter. For $C_*$ large (2) and Section 2 give failure probability at most $C\exp[-c_1P_\beta(r)]$ after all polynomial counts. Fix $\epsilon_*$ small compared to $\kappa$ and the lower norm constant. Regularity from $r$ means success at all dyadic radii at least $r$.

For any lag-independent event $\mathcal E_x$ of probability at most $\varepsilon$ internal to $B(x,C_*r)$, $r\ge h$ large dyadic, the replacement inequality remains

$$
\int\sum_x\Pr(E_x(h,c),\ x\text{ regular from }2r,\ \mathcal E_x)\,dc
\le C\varepsilon(r^3+J(Cr)). \tag{6}
$$

Here are details to guard against a selection bias. Within $C_4 r$ of singleton starts or interval ends use the lag band directly. Else fix the lag and exterior. If one filling satisfies the conditions, a fresh filling connects all pairs of the enlarged square internally at cost at most $C_5r$ with probability at least half by (2). The old regularity gave this bound allowing excursions. Between first and last visits one may therefore exchange fillings at cost $C_5 r$ in either direction. This controls changes of $D,V,U$ and distances. Old witnesses are within coordinate distance $Cr$ by lower tests at dyadic multiples of $r$. First entry into the changed square in either field cannot precede old $D(x)-C_5r$, since the entering prefix is unchanged.

If the two witnessing prefixes start farther than $Br$ from $x$, stop each at distance $Br/2$ up to rounding. For $B$ large the lower tests show that these arrivals precede any such entry. They retain their strict types and lie within new time $O_B(r)$ of $x$. Otherwise take $C_4>B$. This is the interval case. At the nearest allowed initial height $i_*$ to $x_2$, the better offer plus $C_Br$ bounds old $D(x)$. Both witnessing starts are then within $C'_B r$ of $i_*$, since travelling height $l$ costs at least $(\mu_v-2\epsilon_*)l-C_B r$ while offers can save only $(\mu_v-\kappa)l$. The preference switches between the two starts. For $B'\gg C'_B$ and then $C_4$ large, the heights $i_*\pm\lceil B'r\rceil$ are allowed. At either one, a competing preferred offer of the opposite type would have to travel $l\ge B'r/2$ at new cost at least $(\mu_v-8\epsilon_*)l-C_5r>(\mu_v-\kappa)l$. Thus these starts are strict witnesses within new time $O(r)$. This proves an enlarged contact in every such fresh filling. The conditional probability on the left is at most $\varepsilon$ and the enlarged contact has probability at least half whenever needed. This gives (6), also for any fixed enlargement of $C_*$.

### 4.3. Redrawing and summing

We give the details of how (2) affects A 642–755. In $B_x=B(x,K_0\ell)$, for $N\ge10\ell$, require all internal upper costs at most the norm plus $C_0h$, and all strip costs at least the norm minus $h$, localized as in Section 4.2. Also require conditional probability of the lower test at least $0.99$ given the edges outside the internal edges of $B_x$. Call this good. For all sufficiently small fixed $\xi$,

$$
\Pr(x\text{ not good})\le C\exp(-c_1 h/L_0^3). \tag{7}
$$

For the upper test move endpoints inward by $O(h)$, leave margin $h$ and use $O(L_0)$ rounded steps of size at most $c_2h$. The error budget per step is $h/L_0$. With $u=c_3 h/L_0^3$, each of $\sqrt{hL(h)}$, $\sqrt{hu}$ and $uL(u)^\beta$ is $o(h/L_0)$ for $\xi<1/4$. For $c_2$ small the cheap path length bound prevents escape given this cost. Rounding costs $O(L_0)$ in the norm. The two prescribed end connections use (2) at allowance of order $h$. The lower test on distances $O(\ell)$ uses only the lower side of (2), and the conditional test uses Markov's inequality. Polynomial counts are absorbed. Marking tiles of side $\ell$ containing a failure, a path of bad vertices of diameter at least $R/2$ in $B(p,2R)$ gives a chain of $j\ge cR/\ell$ distinct touching marked tiles. There are at most $C(R/\ell)^2 8^j$ chains and a fixed fraction of the marks are independent by finite range. For $R\ge100\ell$ this gives a local failure bound $C\exp(-c_1R/L_0^4)$.

Choose a dyadic $e^{b_h h}\le R<2e^{b_h h}$. Consider a contact $p$ regular from $R$, at least $4R$ from the terminal face, with no such bad path. On its minimizing continuation from radius $R$ to $2R$ choose a good $x$ and then the first $y$ at distance $\ell$ from $x$. Translate the segment by at most $2h+3$ longitudinally to fit its radius-$h$ tube strictly inside the strip. Redraw the internal edges of $B_x$. Require the fast crossing of Section 4.1, the new upper test and the new lower test for paths avoiding internal tube edges. Conditional on the exterior the latter uses no tube edges and its probability is at least $0.99$. The upper test is positively associated with the fast crossing. Exclude two disjoint fast crossings wholly inside $B_x$ by Section 4.1. The success probability given the old field is at least $\exp(-1.2 b_hh)$.

For clarity, the deterministic marking argument of A 681–738 uses just these outcomes.

1. Distances change by $O(\ell)$ using the two upper tests. Since $D(x)\ge D(p)+d(p,x)-h$, every arrival at the changed square is later than $D(p)+c_1R$ in either field. This preserves the witnesses and arrival at $p$. The old continuation between first and last visits to $B_x$ pays at least the sum of the norms of the three pieces cut at $x,y$ minus $3h$. The new crossing and its two connections thus give $D'(p)+V'(p)\le U-S+C_7h$.
2. Any new route of cost at most $U-S+(C_7+5)h$ must visit the tube. A subwalk avoiding the tube edges transfers to the old field at extra cost at most $(C_0+1)h$ by the old upper and new restricted lower tests. Transfer before the first and after the last tube visit and join these visits in the old field. The intervening new cost is at most the norm of their difference minus $S$ plus $(C_7+7+3C_0)h$. Take $M$ larger than this coefficient. This middle portion cannot exit $B_x$, since a passage from the tube to the boundary avoiding tube edges costs at least $(K_0-3)\ell\min_{\|v\|_\infty=1}\mu(v)-h$. Choose $K_0$ before $C_0,C_7,M$, using the diameter of the tube in norm units and $S\ge2Mh$. All tube visits occur by $D'(p)+O(R)$ by comparing their remaining costs to $V(p)$. Two opposite strict prefixes ending later on such routes would contain two disjoint middle crossings.
3. Set $m=\lfloor U-S+(C_7+2)h-U'\rfloor$, between $h$ and $C_{13}\ell$. In the new field list all sites with route slack at most $m$ and both witnesses at distance at most $h$. The list contains $p$. Every listed site's witnesses give routes with slack at most $m+2h$, so its arrival is at most $D'(p)+C_{10}R$ by step 2. Mark sites this close to the latest listed arrival whose metric ball of radius $C_{11}R$ lies inside coordinate radius $C_{12}R$. For $C_{11}>C_{10}+10C_{13}$ and $C_{12}$ large, $p$ qualifies by old regularity and the distance comparison. By (5) there are at most $CR^2$ marked sites at fixed lag and level. Integration over the lag band and summation over levels give $CR^4$. Summing over the $O(R^2)$ relative positions of the redraw and dropping the old conditions costs at most $CR^6\exp(1.2b_hh)$ in $J(h)$, since each fixed redraw preserves the product law.

Regular contacts near the terminal face contribute $O(hR^2)$. There $|V(p)-f(p_2)|\le CR$ by horizontal comparison and the lower tests against the price slope. For two such contacts (5) bounds their distance by $(\mu_v-\kappa)|p_2-q_2|+CR$ while regularity bounds it below by $(\mu_v-2\epsilon_*)|p_2-q_2|-CR$. This covers narrow strips as well.

Apply (6) at the largest failing coarse radius, or at $R$ for the bad chain. The resulting replacement for `d:rec` is

$$
\begin{aligned}
J(h)\le {}&e^{C_{14}b_h h}+C e^{-c_1R/L_0^4}(R^3+J(CR))\\
&+C\sum_{r\ge R\ {\rm dyadic}}e^{-c_1P_\beta(r)}(r^3+J(Cr)).
\end{aligned} \tag{8}
$$

Let $F_0(u)=\exp(Du/(\log u)^a)$ for large $u$, with $D>C_{14}+1$. Take $4\xi<a/2$. Since $(\log R)^a/L_0^4\to\infty$ and $a>\beta$, the last two terms with $F_0$ substituted for $J$ are $o(1)$. For fixed strip and offers $\sup_{u\ge h_0}J(u)/F_0(u)$ is finite by Section 4.2. Divide (8) by $F_0(h)$ and take this supremum. Above a uniform $h_0$ it is at most one plus half itself. Monotonicity handles smaller $h$. We have proved

$$
J(h)\le C\exp(C h/L(h)^a). \tag{9}
$$

More generally, given `r:flat` with any $K>\beta$, this proves (9) for every $\beta<a<K$ by taking $\xi$ small enough. The two terms in (8) play different roles. A fixed stretched exponential error in the last sum would fail this comparison.


## 5. The shift bound and the record-scale argument

For $H_x$ one plus the sum of weights internal to $B(x,10)$, one obtains

$$
\int_{\mathbb R}\mathbb E\sum_x H_x{\bf1}_{E_x(H_x,c)}\,dc\le C . \tag{10}
$$

Indeed at $h/2<H_x\le h$ with large dyadic $h$ use (6) at the largest failing coarse radius $r\ge 2h$, or at $h$ with the event $H_x>h/2$ otherwise. The bound is $Ch\sum_{r\ge h\ {\rm dyadic}}\exp(-c_1P_\beta(r))(r^3+J(Cr))$, summable in dyadic $h$ by (4) and (9). Bounded $h$ uses (9) directly.

For example, an immediate consequence is the flat-price estimate of A 325–330 under (H). Write $s_i,z_j$ for sites of heights $i,j$ on the two faces and $F(i)=\min_j(d(s_i,z_j)-q(j-i))$, $|q|\le\mu_v-\kappa$. Then

$$
\mathbb E(F(i)-F(j))^2\le C_\kappa|i-j| . \tag{11}
$$

To see this, start the two families at $i<j$ with offers $qi,qj+c$ and price $-q$ times final height. Explore arrivals in increasing order. The first finalized endpoint of each edge has known type before its weight is read, and sublevels are finite. Give each edge the destination one height higher for type one, unchanged for type two. Read an independent destination field on first requests, fresh independent values on repeated requests. The old field is product by predictability. The translated winning path, or the unchanged one if family two wins, loses its weight only at a conflict. An endpoint of the conflicting edge has opposite type within passage time $H_x$ of the old traversal start $x$, which satisfies $D(x)+V(x)=U$. The conflicting weight is also at most $H_x$. Each $x$ is charged at most once. The price changes cancel. Consequently the increase in expected minimum integrated over any bounded lag interval is at most (10). Integrating over $[-M,M]$ and sending $M$ to infinity gives half the difference of the squared-increment expectations for $(i,j)$ and $(i+1,j)$. Indeed use $\min(f,g+c)=f-(f-g-c)_+$, stationarity and $\int_{-M}^M (d-c)_+\,dc=((d+M)_+^2-(d-M)_+^2)/2$. The tails vanish by square integrability. Telescope to $j$. The same exploration with the two interval offers and either unit shift gives A's `c:cost` with its endpoint terms, since (10) is uniform in the offers.

### The first downstream use of A

We use the record argument in A 758–1211 for the scale determined by the symmetric difference of $g$. Denote this difference by $\Delta_t(u)=(g(t+u)+g(t-u))/2-g(t)$. Write $R(s,t)$ for the positive solution of $s\Delta_t(R^2/s)=R$, and $B(n,t)=\sup_{1\le s\le n}(n/s)^\rho R(s,t)$, $0<\rho<1/2$. The conclusion `u:tail` used below is

$$
\Pr\big(|T(0,(n,[nt]))-ng(t)|>C x^2 B(n,t)\big)\le e^{-x},\qquad x\ge1, \tag{12}
$$

on bounded slopes, with nearest integer rounding. The required changes in the record proof are as follows.

- **A 846–878.** The trial amplitude $B_{Ax}$ in A dominates $c n^\rho A^2x^2$ on $|t|\le1$. Since $x L(x)^\beta\le Cx^2$, (2) gives the same initial growth bound for $A(n)$. On a failing record with $Q=B_{Ax}(n,t)$, $A\to\infty$, we have

$$
c n^\rho A^2 x^2\le Q\le C(\sqrt{nL(n)}+\sqrt{nx}+xL(x)^\beta).
$$

The last term can be absorbed on the left. For $x\ge L(n)$ this implies $x^{3/2}\le Cn^{1/2-\rho}$. In all cases $x=O(n^{1/3})$ and $Q=o(n)$. In particular $x=o(P_\beta(n))$, the stronger comparison required below.

- **A 907–946.** At the last level of the anchor construction the maximum of polynomially many bounded-length connections is at most $C(v+\log n)^2$ except with probability $Ce^{-v}$ by (2). In A's notation $\Psi(u)=\max(u,u^2)$ and $Q\Psi(v/x)\ge c n^\rho A^2 v^2$. This absorbs that error and all rounding, even with the fixed cell factor $a_{\rm cell}^\rho$ for sufficiently large $n$ at fixed $a_{\rm cell}>0$. The preceding dyadic sum uses the defining trial tail, which has not changed.
- **A 950–982.** For each fixed number $k$ of pieces the probability of changing a minimum by restricting to the designated ball is at most $Ck\exp[-cP_\beta(n/k)]$. This is $o(e^{-Dx})$ for every fixed $D$ along the records. Use it at the finitely many rounded thresholds of A 963, before increasing $k$. The backwards displacement estimate at 975 is a lower deviation and retains speed $n$.
- **A 984–1211.** The remote endpoint estimate at 1044 and the control of discarded paths at 1085 are lower deviations. Free geodesic confinement in polynomial boxes follows from (2) and the cheap length bound. At 1204 the connections have length $O(Q)$ with polynomially many choices and $Q\ge c n^\rho$, so taking $u=C\log n$ in (2) gives error $o(Q)$ including the mean. The integrated shift cost used at 1153 is (10). With these inputs the endpoint balancing and contradiction in A apply without a change to their limiting identities.

In A 1213–1277 the covariance test uses many heavy edges in the middle of a path. At 1242 the two laws satisfy (2), and Section 2 gives the strict gap. Simultaneous estimates over polynomially many pairs at distance $O(n)$ cost $o(n)$ by (2). Thus the corner exclusion argument uses (12) with its original power and yields the same $C^{1,1/4}$ regularity used at A 1282–1300.

## 6. Direction tests and the second use of contacts

The random choice of the site prevents using an unweighted tail estimate directly. In A 1302–1313 impose, on a square of radius $r$, the lower norm test with slack $C\delta r$, prescribed connections costing at most $C(|u-w|+\delta r)$, the coarse tests, and the upper norm test with slack $C\delta r$ when strip width $n\ge10\delta r$. Use $r^{-1/10}\le\delta\le\delta_0$. The local failure estimate replacing `s:fail` is

$$
C\exp[-c_1\delta^4 P_\beta(r)]. \tag{13}
$$

For the upper estimate move inward by $O(\delta r)$ and divide into $O(1/\delta)$ chords of length at most $c_2\delta r$. With $u=c_3\delta^4 P_\beta(r)$ the errors in (2) are bounded by the budget $\delta^2 r$ per chord, taking $c_3$ small. Indeed the mean error is $O(\sqrt{r L(r)})=o(\delta^2 r)$, the square root term is $O(\sqrt{c_3}\delta^2 r)$ and the remaining term is $O(c_3\delta^4r)$. The cheap length test localizes the chords, and $O(1/\delta)$ rounding is absorbed. Short connections and the prescribed tests cost failure at most $C\exp[-c_1 P_\beta(\delta r)]$. This suffices also after polynomial counts. In the plane there is no width restriction.

Use any available contact exponent $a>\beta$, initially (4). Replace the choice in A 1328 by

$$
b_0=(a-\beta)/10,\qquad \delta_r=(\log r)^{-b_0},\qquad
d_0=\beta+4b_0<a .
$$

Let $\mathcal L_x(l)$ require the tests with this tolerance at $x$ and its strip neighbours at all dyadic radii at least $l$. Then for fixed $C_0$ and large $l$,

$$
\int\sum_x\Pr(E_x(C_0l,c),\mathcal L_x(l)^c)\,dc
\le C\exp[-c_1 l/L(l)^{d_0}]. \tag{14}
$$

Take a dyadic $l_1$ comparable to $(1+C_0)l$ and at least that large. Use (6) at the largest failing radius above $l_1$, or at $l_1$ for the union of earlier failures. The tests include the coarse ones. Enlarging the locality constant accommodates the neighbours. The exponential gain in (13) dominates (9) since $d_0<a$, giving (14) after dyadic summation. For $H_x$ a bounded constant plus a sum over at most $C_0 l$ deterministic distinct edges within $C_0l$ of $x$, one likewise has

$$
\int\sum_x\mathbb E[H_x{\bf1}_{H_x>C_1l}{\bf1}_{E_x(H_x,c)}]\,dc
\le C\exp[-c_1 l/L(l)^{d_0}] . \tag{15}
$$

For $h/2<H_x\le h$ dyadic use (14) at $h$ for failures from $h$ onward. On regularity use (6) with $H_x>h/2$, of probability at most $C\exp[-c_1P_\beta(h)]$ by (2) for $C_1$ large. Sum with factor $h$. This covers exactly the deterministic neighbourhoods at A 1412 and 1446.

Three other points are needed for A 1315–1806.

1. At $\delta=r^{-1/10}$, (13) is at most $C\exp(-c_1 r^{1/2})$ at large radii. The comparison `s:stripbd` therefore still holds with overwhelming probability (failure $O_D(n^{-D})$ for every $D$) by starting at $(\log n)^{D_1}$ for sufficiently large fixed $D_1$. For endpoints use (2). The radius variable of A 1367–1371 now has tail $C\exp[-c_1P_\beta(s)]$ as in Section 4.2. This gives the same polynomial second moments for counts at A 1417 and overwhelming confinement.
2. For growing $m=\lceil\log n/(\log\log n)^4\rceil$ take $r_0=(\log n)(\log\log n)^{10}$ and $\delta=(\log n/r)^{1/10}$ from $r_0$ upward. The exponent in (13) is at least a constant times $(\log n)(\log\log n)^{6-\beta}$, since $r^{3/5}/L(r)^\beta$ is eventually increasing. This beats every polynomial count in the box. The errors in supporting vectors above $r_0$ sum to $O((\log n/r_0)^{1/50})$. Between $m/100$ and $O(r_0)$ the sum is $O((1+\log\log\log n)(\log\log n)^{-b_0/5})=o(1)$. The outward shift loss uses (14) times $O(m)$ and (15), tending to zero. For the saving at a switch apply the same bounds at $\sqrt S$ as in A 1446. The deterministic construction at A 1450–1529 requires only these tests and positive mass arbitrarily close to $t_*$.
3. In pinning, at A 1572 the margin $c n/(\log n)^{15}$ dominates the simultaneous errors in (2) and `s:stripbd`. At 1593 and 1675 use the prescribed path second moment on the exceptional set. At 1604 the unchanged lower bound applies. Thus the first round of the width contraction, A 1627–1776, gives `f:angle` with every fixed logarithmic power. At 1785 the required $s^{3/4}$ error at distance $O(s)$ over a polynomial box follows from (2). With target $K$ take $J>K+2$, $M>2J$ and **a separate** angular exponent $K'>M+2$ as in finding PF-2. The tubes of radius $s/(\log s)^M$ give volume $O(Ns/(\log s)^M)$ and entropy $O((N/s)\log s)$ for $N=s^5$. Tilt by $(\log s)^J/s$ as in Section 3 to recover `r:flat` for every fixed $K$. Apply (8) again, now with $K>200$ and $a=200$. Then $b_0=(200-\beta)/10>5$ and the sum of $j^{-b_0/5}$ over dyadic indices $j\ge\log_2(m/100)$ tends to zero as the constant $m$ grows. This justifies the second, fixed-$m$ pass in A 1796–1806. It gives a finite power lower bound on $\Delta_t$ and a Hölder inverse support map. These intermediate facts alone would not imply (1).


## 7. From the intrinsic scale to the Brownian comparison

We detail the remaining inputs imported from A. The assumptions on the edge law under which A states its theorems include (U). Here the uses are of the **arguments** with the replacements in Sections 2–6. In particular (12) is a conclusion of the modified record argument, not an extra hypothesis on the weight law. This section identifies the remaining dependence on the long manuscript so that the extent of the conditional claim is clear.

**A 1808–2234 (intrinsic scale).** Use the crossing compactness, zero set and covariance arguments of Sections 14–17 of A with $\rho=1/10$. The shift at 1975–1987 has constant $m$, justified by Section 6. At 1865 polynomially many bounded connections cost $O(\log^2 n)$ with overwhelming probability by (2), negligible in units $B(n,t)\ge c n^\rho$. At 1902 and 1981 only the lower side of (2) is used. At 1979 the upper input on exceptions is a prescribed path moment, bounded by Minkowski's inequality. At 2222 the number of rounding connections is bounded for fixed concatenation parameter, each tight by (2). With (12), pinning and these inputs the conclusion used is `w:eqv`, `w:neg` and `w:growth` at 1812–1825. In particular, for $Q_s=R(s,t)$ and $W_s=Q_s^2$,

$$
B(s,t)\asymp Q_s,\qquad c s^{1/4}\le Q_s\le C\sqrt s,\qquad
Q_s/Q_r\le\sqrt{s/r}\quad(s\ge r\ge1). \tag{16}
$$

**A 2235–2424 (one-sided estimates and walks).** The rotation at 2239 costs a bounded number of tight corrections. At 2276 the minimizing height has all moments by the same comparison as in Section 4.2. Borel–Cantelli for the lower bound uses the lower side of (2). The positive part on exceptional events uses prescribed path moments again. Use the adjacent-interval doubling argument and the walk bound `d:amp` at 2325–2369. The latter is an exponential bound for *cheap* walks obtained by disjoint occurrence and counting. Its single-step estimates depend on (12) and the resulting cell estimates. It does not require an exponential moment for the cost of a prescribed path. In particular the exponential lower tail in `d:amp` is retained.

**A 2425–2596 (profiles).** Three places merit explicit changes.

- At 2459 begin the endpoint tests at radius $v$ with $\delta=r^{-1/10}$. The sum of (13) is $C\exp(-c v^{1/2})$ or smaller up to constants. For all $O(v^2)$ relevant joins use (2) with allowance $C v$. For length below $C_1v$ use the prescribed bound on the whole path. This proves the same type of stretched exponential estimate for strip minus free cost, uniform in the length. At 2488 a downward deviation of order distance still costs exponentially little. The rounding at 2500 uses only tightness.
- At 2529 replace the preliminary length error by $C\exp[-cP_\beta(N+v)]$ as in Section 4.2. This gives a stretched exponential error at radius $r>2C_0N$ by taking $v$ proportional to $r$. Below this range the proof at 2531 sums (13) starting at order $r$ with $\delta=l^{-1/10}$. Both suffice for the fixed angular tolerance and hence the later displacement argument.
- In `g:detour` at 2581–2584 use $C\exp[-cP_\beta(v)]$ on the right, by applying (2) to the connecting path and the two first edges. At width one use (H) directly. At 2590 only a stretched exponential tail, allowing a change of powers, is required. Thus `g:rootinc` and the Hölder profile bound `g:holder` are available with some positive tail exponent.

**A 2597–3140 (disjoint paths and response reduction).** The exponential moment at 2626–2632 is for the negative part of a reduced infimum. It follows from `d:amp`, while the positive side needs only a second moment. The disjoint path estimates and sparse changes in A Sections 20–21 use these inputs and product laws. In A 3010 the remote exit with a specified *low* cost still has probability $Ce^{-c(N+v)}$ by (2). Testing a price-zero start gives $O(N)$ in every fixed $L^p$ by a horizontal path. Thus the crude moment bound at 3044–3048 and polynomial moment estimates for the layer motion are unchanged. At 3071–3073 the required simultaneous errors $O(s^{3/4})$ on lengths $O(s)$ follow by taking $u=c s^{1/2}$ in (2) and using the length bound. The polynomial union and the allowance $L_{\rm layer}^{1/64}$ in the strip comparison require just a stretched exponential error.

**A 3334–5179 (proof of the response estimate).** We use A's motion through layers, nested interval estimates, disjoint encounters and exchange argument to obtain (R) at A 3034–3040. This is the largest external input. The hypotheses fed to those arguments are the original product field, the preceding strip and walk estimates, all finite cost moments and the deterministic scale and slope comparisons. In particular the exponential moment at A 3659 concerns a variable bounded by a constant times a positive logarithm of a stretched-exponential variable, so any positive tail power suffices. The exponential bounds for unusually cheap crossings in the exchange use the unchanged lower and disjoint bounds. All these couplings use the original continuous law.

For the independence issue PF-3 at A 4500 and 4922 one must specify **what is read**. For each fixed entry in the finite list, use only edges internal to its prescribed box, as in 4463 and 4483. The conditioning event is existence of the indicated crossing inside that box. In the sequential quantile coupling of 2210 use the ranks of those original coordinates and, if needed, fresh uniform tie variables. Given the previous conditioned coordinates, the conditional density of the next one relative to its original law is nonincreasing, by monotonicity of the event. The resulting weights decrease and the new law has density at most the reciprocal of the event probability by exact conditioning. This kernel reads only its box. Original-field tests, exterior data, curve choices and the test at 4491 are used to assess candidates, never to sample a fixed kernel. Construct all candidate changes with separate randomness. For each fixed combination on disjoint boxes the densities multiply, conditional on the untouched field, including any shared exterior variables. For a selection using full information, the probability of any output event is bounded by the sum over the finite list of its probabilities under fixed choices. This is the bounded density needed there. Simply having disjoint write sets would not suffice.

**Precise final input.** Put $h(p)=\inf_y(g(y)-py)$ and $p=g'(t)$, $|t|\le1$. By strict convexity and the preceding regularity the optimizer is unique in an open interval of tilts containing the compact range in use, and $h'(p)=-t$. With (R), use the Gaussian exchange and Brownian smoothing arguments of A 3076–3280, specifically `j:BM` and `j:CM`. The dependence on these arguments can be stated concisely. For every large $n=k^{20}$, $Q=Q_n$, there is a smooth comparison function $J_n$ (different from the contact count) such that, uniformly in $|t|\le1$ and $|x|\le1$,

$$
\begin{aligned}
\mathcal H_n(x)&=\frac nQ\left(h(p)-h(p+x/Q)-tx/Q\right),\\
|\mathcal H_n(x)-J_n(x)|&\le C n^{-\chi},\\
0<c\le J_n''(x)&\le C,\qquad |J_n'''(x)|\le C
\end{aligned} \tag{17}
$$

for some $\chi>0$. The tail inputs there are uniform stretched exponential profile and localization estimates and Gaussian moments. No $Q_n\asymp n^{1/3}$ or uniform curvature is presumed. The use of (16)–(17) here rests on the intermediate proof steps identified above. An independent verification of the whole upstream paper is outside this submission.

## 8. Recovering the quadratic inequality

Here we give the deterministic implication from (16)–(17) completely, accounting for PF-1. Define

$$
A(p,\lambda)=\frac{2h(p)-h(p-\lambda)-h(p+\lambda)}{\lambda^2}.
$$

It is strictly positive by strict concavity on the chosen tilt interval. For small $\lambda>0$ put $d=\min(1/4,\chi/4)$ and $u=\lambda^d$. Choose the first twentieth power $n$ with $Q_n\ge u/\lambda$. By (16) this is possible, and the previous twentieth power gives $u\le w=Q_n\lambda\le2u$ for small $\lambda$ uniformly. Also $n\ge c(u/\lambda)^2$. For every $1\le r\le2$,

$$
\frac n{Q^3} A(p,r\lambda)
=\frac{\mathcal H_n(-rw)+\mathcal H_n(rw)-2\mathcal H_n(0)}{(rw)^2}
=J_n''(0)+O(u+n^{-\chi}u^{-2}). \tag{18}
$$

The multiplier on the left is $n/Q^3$ because the tilt increment is $rw/Q$. The same $n,Q,J_n$ work for both $r$ and one. The error is $O(\lambda^d)$, since $2\chi(1-d)\ge3d$. The positive lower bound in (17) gives $|\log A(p,r\lambda)-\log A(p,\lambda)|\le C\lambda^d$. Compare any two small scales by doublings and a last factor in $[1,2]$. The geometric sum is controlled by the larger scale to power $d$. Compactness at one fixed band of scales bounds the logarithms absolutely. Thus $A$ converges uniformly to a continuous function $A_0$ bounded above and away from zero. Moving the second differences onto smooth test functions shows $-h''=A_0$ in distributions, hence classically on the interior by integration, with one-sided extension to the ends. The inverse slope $-h'$ has derivative $A_0$. Inverting gives $0<c\le g''\le C$ continuously on $[-1,1]$. At one the extension by $g(t)=t g(1/t)$ has second derivative $t^{-3}g''(1/t)$ for $t>1$, agreeing at one. Reflection handles minus one.

Finally put $f(x)=\mu(x)^2/2$. In a sector $x_1>0$, $|t|=|x_2/x_1|\le1$, for an increment $(u,v)$,

$$
D^2 f(x)[(u,v),(u,v)]
=(g(t)u+g'(t)(v-tu))^2+g(t)g''(t)(v-tu)^2 .
$$

This is positive definite. Compactness in $t$ and the square symmetries give $D^2 f\ge m I$ off the origin, with $m>0$. Along a line through zero $f$ is a quadratic by homogeneity and symmetry, so the same convexity estimate holds across zero. Taking any $M$ with $\mu(x)\le M|x|$, strong convexity on the chord yields

$$
1-\mu(z)^2\ge m\lambda(1-\lambda)|z_1-z_2|^2,\qquad
z=(1-\lambda)z_1+\lambda z_2 .
$$

Divide by $1+\mu(z)\le2$ to obtain (1) with $c_F=m/(2M^2)$. Since $\lambda(1-\lambda)\ge\min(\lambda,1-\lambda)^2$, this proves the required uniform quadratic deficit, including the degenerate chords.
