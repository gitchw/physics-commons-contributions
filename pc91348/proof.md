# Mixing bounds for the partially asymmetric exclusion process on a ring

## 1. Result and conventions

Use the continuous-time rates $p$ clockwise and $q=1-p$ counterclockwise, with fixed $1/2<p<1$. Write $a=p-q$, $m=\min(k,N-k)$ and

$$
T=N^2/\sqrt m,\qquad U=N^2/m^{1/3}.
$$

Let $\pi$ be uniform on the $k$-subsets of the $N$-cycle, let $\Pi f=\pi(f)$, and let $P_t$ act on functions. Write $d(t)$ for the maximum row total variation distance to $\pi$ and $t_\varepsilon=\inf\{t:d(t)<\varepsilon\}$.

**Theorem.** For every fixed $0<\varepsilon<1$, uniformly over $1\le k<N$ for all sufficiently large $N$,

$$
 c_{p,\varepsilon} T \ \le\ t_\varepsilon\ \le\ C_{p,\varepsilon} U . \tag{1}
$$

The contraction time $\inf\{t\ge0:\|P_t-\Pi\|_{L^2(\pi)\to L^2(\pi)}<\varepsilon\}$ is of order $T$ for every such $\varepsilon$. This norm measures the contraction of mean-zero observables. In particular a family of initial laws with uniformly bounded relative entropy mixes in $O_{p,\varepsilon,H_0}(T)$ if $H_0$ bounds those entropies.

For any sequence with $\liminf m<\infty$ there is no total variation cutoff in the sense of PC-91348. For bounded $m$ both orders in (1) coincide up to a constant depending on the bound on $m$. For $m\to\infty$ the factor $m^{1/6}$ in (1) remains, as does the cutoff question.

The main inputs are the worst-start **TASEP upper bound** and two estimates for last-passage percolation with independent exponential weights of Schmid and Sly [SS], and the interval logarithmic Sobolev inequality of Yau [Y]. Section 2 compares semigroups. Sections 3–4 construct a slow unlabelled observable in equilibrium and convert it to a worst-start lower bound. Sections 5–7 bound the entropy from an arbitrary start by combining a spatial estimate with a time-integrated current identity. Section 8 treats cutoff on a bounded subsequence.

We may take $k=m\le N/2$ throughout the proof. Exchanging particles and holes and reflecting the circle preserves the rates. Put $\rho=k/N$. We consider $N\ge3$, which suffices for all asymptotic claims. Each binary cyclic word has equally many $10$ and $01$ bonds. This verifies stationarity and identifies the time reversal by interchanging $p$ and $q$. All moves preserve $k$. We write $C,c$ for positive constants which may change at each use and indicate dependence on fixed parameters when needed.

## 2. A comparison after matching drift

Let $R$ be the generator with rate one to the right only, $S=(R+R^*)/2$, and $Q_t=e^{taR}$. Here and below adjoints are in $L^2(\pi)$. The ASEP generator is

$$
 L=pR+qR^*=aR+(1-a)S .
$$

For $\mathcal E(f)=-\langle f,Sf\rangle$, the squared norms of $P_t f$ and $Q_t f$ have derivatives $-2\mathcal E(P_t f)$ and $-2a\mathcal E(Q_t f)$, respectively. The same holds for each adjoint. Integrate the derivative of $\langle P_{t-s}^*g,Q_s f\rangle$ and use Cauchy–Schwarz in the form and in time. This gives

$$
 |\langle g,(P_t-Q_t)f\rangle|
 \le K_a
 \sqrt{\|g\|_2^2-\|P_t^*g\|_2^2}
 \sqrt{\|f\|_2^2-\|Q_t f\|_2^2},
 \qquad K_a=\frac{1-a}{2\sqrt a}. \tag{2}
$$

Interchanging the two semigroups gives the other pairing of the two losses. In consequence,

$$
 \|(P_t-Q_t)f\|_2\le K_a
 \min_{B=P,Q}\sqrt{\|f\|_2^2-\|B_t f\|_2^2}. \tag{3}
$$

By [SS, Theorem 1.1], at $t_0=C T/a$ the maximum row distance for $Q$ is at most $1/8$, uniformly for large $N$. Uniformity also follows from the sequence formulation by choosing a worst particle count for each $N$. The reversed walk is its reflection, so column absolute sums of $Q_{t_0}-\Pi$, like row absolute sums, are at most $1/4$. The matrix norm bound by the geometric mean of these maxima gives $\|Q_{t_0}-\Pi\|_{2\to2}\le1/4$.

For any mean-zero unit $f$, $x=\|P_{t_0} f\|_2$ satisfies $x\le1/4+K_a\sqrt{1-x^2}$. Hence $x\le r_a<1$ uniformly. Iterating and taking adjoints gives

$$
 \|P_t-\Pi\|_{2\to2}=\|P_t^*-\Pi\|_{2\to2}\le C_p e^{-c_p t/T}. \tag{4}
$$

For a law with density $f$ and entropy $H=\pi(f\log f)$, the mass of $\{f>e^b\}$ is at most $(H+1/e)/b$ since $u\log u\ge-1/e$. Truncate there, apply (4) to the remaining subdensity minus its mean (norm at most $e^{b/2}$), and bound the removed subprobability's distance from its own mass times $\pi$ by its mass. Taking $b=4(H+1)/\varepsilon$ shows that the additional time needed to reach distance strictly below $\varepsilon$ is at most

$$
 C_{p,\varepsilon} T (1+H). \tag{5}
$$

Directly substituting a point mass in (5) would be expensive. Section 7 gives a preliminary smoothing estimate.

## 3. A short-time estimate for stationary TASEP

In this section time $s$ is measured at rate one to the right. Denote that stationary chain by $\eta_s$. For

$$
 F(\eta)=\frac1{\sqrt k}\sum_{x=0}^{N-1}\eta_x e^{2\pi i x/N}
$$

we prove, for some deterministic phases $|\zeta|=1$ depending on $N,k,s$, that

$$
 \mathbb E_\pi |F(\eta_s)-\zeta F(\eta_0)|\le C\theta^{1/3},
 \qquad s=\theta T,\quad 0<\theta\le\theta_0 . \tag{6}
$$

### 3.1. Passage across a narrow band

For independent rate-one exponential vertex weights let $G(v,w)$ be the maximum weight over up-right paths, excluding the final vertex, between ordered lattice points. Thus path weights add at a join. Including both endpoints would only increase a lower bound on a physical hitting time. Write

$$
 g(n,j)=(\sqrt n+\sqrt j)^2,\qquad b(n,j)=n^{1/2}j^{-1/6}.
$$

We use [SS, Corollary 3.3, Remark 3.4, Lemma 3.5]. For $n\ge j$ with $j$ above an absolute constant,

$$
 \|G(0,(n,j))-g(n,j)\|_2\le C b(n,j),
 \quad
 \Pr\!\left(\max_{(u,v)\in\gamma}|v-(j/n)u|\ge x j^{2/3}\right)
 \le e^{-cx}\quad(x\ge x_0), \tag{7}
$$

where $\gamma$ is a maximizing path. The constants are uniform down to small slopes as specified there. A choice of which endpoint to omit has no effect on the geodesic and gives the same one-point law by reflection.

Let $G_W$ restrict the paths to $|v-(j/n)u|\le W$. For $W\ge C_0 j^{2/3}$, with a large absolute $C_0$, we will use

$$
 \mathbb E[(g(n,j)-G_W)_+]\le C b(n,j). \tag{8}
$$

Here are details of the restriction step to avoid converting a fixed exceptional probability into an error proportional to the whole travel time. Bisect the segment recursively using the points $(\lfloor hn/2^d\rfloor,\lfloor hj/2^d\rfloor)$ for integers $0\le h\le2^d$. Stop a segment when its vertical increment is at most $W/2$. Every up-right path for a stopped segment then stays in the band, since the endpoints are within two units of the center line. If the root already stops, apply (7). Otherwise all segments used, including the last children, have vertical lengths above the threshold in (7), by taking $j$ sufficiently large. Each length at level $d$ is within one of $j/2^d$ and analogously for the horizontal length. If rounding makes the vertical length larger, swap coordinates for the moment estimate. For the transversal estimate this swap changes deviations by a bounded factor since the lengths in this case are comparable.

For each internal segment let $\Delta$ be its unrestricted passage value minus the sum of the two unrestricted child values. This is nonnegative. From (7),

$$
 \|\Delta\|_2\le C 2^{-d/3} b(n,j).
$$

Indeed the shapes add for exact halves, and rounding costs $O(1+\sqrt{n/j})$ by differentiation, bounded by the local fluctuation scale. The probability that its unrestricted geodesic exits the original band is at most $\exp(-c W 2^{2d/3}/j^{2/3})$ by (7), since its own chord stays within two units of the center. Use the unrestricted path if it fits, otherwise concatenate recursively constructed child paths. The loss is at most the sum of $\Delta$ times the respective exit indicators over the tree. Cauchy–Schwarz bounds its expectation by

$$
 C b(n,j)\sum_{d\ge0}2^{2d/3}\exp(-c C_0 2^{2d/3}) .
$$

This proves (8) using (7). No independence between the exit and the passage values has been used.

### 3.2. Turning the band estimate into an unlabelled statistic

Mark a uniformly chosen particle in a uniform configuration, translate it to zero and label it 0. Use lifted positions $X_i$ decreasing with the integer label, $X_{i+k}=X_i-N$, with $X_0(0)=0$. The clockwise distances between successive particles are uniform over positive compositions of $N$ into $k$ parts, by the bijection with a marked configuration and its mark location. The gaps of holes remain uniform over weak compositions under the dynamics. A nonempty gap transfers one hole at rate one to the next gap and the number of incoming moves equals the number of outgoing moves. At a specified label the fraction of vectors with a nonempty gap equals $\binom{N-2}{k-1}/\binom{N-1}{k-1}=(N-k)/(N-1)$. The mean spacing is $N/k$, so for $k\ge2$,

$$
 \mathbb E X_i(s)=-i/\rho+s\frac{N-k}{N-1}. \tag{9}
$$

For $k=1$ the drift is one.

Put $h_i=X_i+i$. For $u>h_i(0)$ the first time $\tau(u,i)$ that $h_i$ reaches $u$ satisfies

$$
 \tau(u,i)=\max\{\tau(u-1,i),\tau(u,i-1)\}+\omega_{u,i},
$$

with time zero assigned to levels initially attained or exceeded. Indeed the particle must reach the previous level and the particle in front must clear the target. Once enabled, the jump stays enabled until it occurs. Assign a fresh exponential at enabling, using identical weights for copies of the same jump and independent weights otherwise. This is the exponential-clock construction, with period $(N-k,-k)$ in $(u,i)$. Equivalently one may presample independent weights on the quotient. Dependencies down to the initial interface are finite since $h_{i-k}(0)=h_i(0)+N-k$ and horizontal steps reduce $u$.

Take $n=\lfloor s(1-\rho)^2\rfloor$, $j=\lfloor s\rho^2\rfloor$, and first suppose $s\rho^2=\theta k^{3/2}$ exceeds a sufficiently large absolute threshold. All levels in the rectangle from $(1,1)$ to $(n+1,j+1)$ require new jumps since $h_i(0)\le0$ for $i\ge1$. Hence $\tau(n+1,j+1)$ dominates every path sum there. In the translated band of half-width $W=k/4$ the weights are independent, since a period changes the transverse coordinate by magnitude $k+(j/n)(N-k)>2W$. Also $W\ge C_0 j^{2/3}$ for sufficiently small $\theta_0$. We can extend these band weights to an independent plane for (8).

Write $D=n-j$. The target jump puts particle $j+1$ exactly at $D$. After hitting, its successful jumps have rate at most one. By the strong Markov property for the physical process and the distributional passage bound,

$$
 \mathbb E[(X_{j+1}(s)-D)_+]
 \le \mathbb E[(s-\tau(n+1,j+1))_+]
 \le C b(n,j)+C/\rho .
$$

The last term accounts for $|s-g(n,j)|\le C/\rho$ by rounding. From (9), $|\mathbb E X_{j+1}(s)-D|\le C/\rho+Cs/N$. Using $\mathbb E|Y|=2\mathbb E Y_+-\mathbb E Y$ now gives

$$
 \mathbb E |X_{j+1}(s)-D|
 \le C\big(b(n,j)+1/\rho+s/N\big).
$$

In the original coordinates this compares a particle with the initial location of the particle $j+1$ labels in front of it, plus $D$. Average over the uniformly chosen mark. The label shift permutes the $k$ particles even when it wraps many times. By the Lipschitz bound on the exponential, (6) follows with $\zeta=e^{2\pi i D/N}$, since

$$
 \frac{\sqrt k}{N}\big(b(n,j)+1/\rho+s/N\big)
 \le C(\theta^{1/3}+k^{-1/2}+\theta)\le C'\theta^{1/3}.
$$

When $\theta k^{3/2}$ is at or below the threshold, compare the same label to its initial location plus $s$. Its attempt count is Poisson with mean $s$ and its expected blocked count is $s(k-1)/(N-1)$. The corresponding error in (6) is at most $C\sqrt k(\sqrt s+\rho s)/N=C(\sqrt\theta\,k^{1/4}+\theta k)$, again $O(\theta^{1/3})$. This includes $k=1$ and completes (6).

## 4. From equilibrium to the worst-start lower bound

Under $\pi$ we have $\pi(F)=0$ and $\|F\|_2^2=(N-k)/(N-1)\ge1/2$ by sampling without replacement. Also $\pi(|F|^4)\le C$. Indeed, when the $k$ chosen sites are exposed in order, changing one choice can be coupled by transposing it with the alternative in the remaining draw. For either real coordinate of $F$ the martingale differences are bounded by $2/\sqrt k$. The bounded differences inequality gives the fourth moment.

Let $s=at=\theta T$, with the same phase as in (6). Interpolating the first and fourth moments gives

$$
 B_Q=\mathbb E_\pi^{Q}|F(\eta_t)-\zeta F(\eta_0)|^2\le C\theta^{2/9}.
$$

Define $B_P$ analogously. For $M=P,Q$,

$$
 B_M=2\|F\|_2^2-2\operatorname{Re}\langle\zeta F,M_t F\rangle ,
$$

with the inner product conjugate linear in the first argument. Both $\|F\|_2^2-\|M_t F\|_2^2$ and $\|F\|_2^2-\|M_t^*(\zeta F)\|_2^2$ are bounded by $B_M$ by conditional variance in the two time directions. Therefore (2) gives $B_P\le B_Q+2K_a\sqrt{B_P B_Q}$, so

$$
 B_P\le (K_a+\sqrt{1+K_a^2})^2 B_Q\le C_p\theta^{2/9}. \tag{10}
$$

This already proves the operator lower bound by the correlation formula, together with (4).

For $0<r<1/4$ we will use the uniform small-ball estimate

$$
 \sup_{z\in\mathbb C}\pi(|F-z|\le r)\le C\sqrt r+C/N. \tag{11}
$$

If $k\le1/r$, condition on the first $k-1$ sites in an ordered sample. The last root of unity must be in a disk of radius $r\sqrt k\le\sqrt r$. The length of the arc cut from the unit circle is $O(r\sqrt k)$. There are at least $N/2$ available choices, giving (11).

If $k>1/r$, form the disjoint pairs $(x,x+\lfloor N/2\rfloor)$ for $0\le x<\lfloor N/2\rfloor$ and retain those with real parts of the two roots differing by at least one. There are at least $cN$ such pairs for large $N$ (use, for instance, $0\le x\le N/12$). The number $Z$ of retained pairs with exactly one particle has mean at least $ck$, since a pair is split with probability $2k(N-k)/(N(N-1))$. A transposition changes $Z$ by at most two. The same exposure martingale gives $\Pr(Z<c'k)\le C e^{-c''k}$ for a smaller $c'$. Condition on the counts in all retained pairs and everything outside them. The split choices are independent fair signs. Before division by $\sqrt k$, changing any split choice from its smaller to its larger real coordinate increases the sum by at least one. Thus within an interval of length $1/2$ the subsets of larger choices form an antichain. A random maximal chain meets it at most once, so its probability under fair choices is at most $2^{-Z}\binom Z{\lfloor Z/2\rfloor}\le C/\sqrt Z$ for $Z\ge1$. Cover the required real interval by $O(1+r\sqrt k)$ such intervals. The result is $O(r+k^{-1/2}+e^{-c''k})$, proving (11).

For each initial state $\eta$ use the event $|F-\zeta F(\eta)|\le r$. Its probability under the transition law, averaged over the initial state under $\pi$, is at least $1-B_P/r^2$. Its stationary probability is bounded by (11) for every initial state. In particular

$$
 d(\theta T/a)\ge 1-C_p\theta^{2/9}/r^2-C\sqrt r-C/N. \tag{12}
$$

Choose $r$ small, then $\theta$ small and $N$ large. This proves the lower bound of (1) for every fixed accuracy. It uses a different event for each start, which is allowed in a maximum of row distances.

## 5. Entropy and the current

For any probability density $f$ relative to $\pi$ put $\nu=f\pi$ and define

$$
 H(f)=\pi(f\log f),\quad
 \mathcal D(f)=\sum_i\pi[(\sqrt{f(\eta^{i,i+1})}-\sqrt{f(\eta)})^2],
 \qquad A(\eta)=\sum_i\eta_i\eta_{i+1}.
$$

Here $\eta^{i,i+1}$ exchanges the two sites, indices are cyclic and $0\log0=0$. For the time-dependent law write $f_t,H_t,\mathcal D_t$. For $t>0$,

$$
 -H_t'\ge \mathcal D_t/2 . \tag{13}
$$

Indeed sum $x\log(x/y)-x+y\ge(\sqrt x-\sqrt y)^2$ with $x=f_t(\eta), y=f_t(\xi)$ against $\pi(\eta)L(\eta,\xi)$ over distinct states. The linear terms cancel by stationarity, and symmetrizing the squared differences gives (13). Integration can start at zero by continuity.

We detail a useful sampling estimate. For a uniform configuration of $h$ particles on an interval of size $b$, put

$$
 R_b=\max_{0\le i\le b}\left|\sum_{j=1}^i(\eta_j-h/b)\right|.
$$

For $h>0$ the uniform expectation of $\exp(cR_b^2/h)$ is bounded by an absolute constant. To see the mean bound, the centered partial sum divided by $b-i$ is a martingale up to $\lfloor b/2\rfloor$. The variance of the partial sum at that time is at most $h$ by hypergeometric sampling. The $L^2$ maximal inequality on this half and the reversed half gives $\mathbb E R_b^2\le C h$. Around the mean, expose the $h$ particle positions as in Section 4. A transposition changes $R_b$ by at most one, giving the asserted exponential moment. Hence under any law $\lambda$ of entropy $H_\lambda$ relative to this uniform law,

$$
 \mathbb E_\lambda R_b^2\le C h(1+H_\lambda). \tag{14}
$$

This follows by Jensen applied to the exponential divided by the density, and holds trivially at $h=0$.

For $v>u\ge0$ we claim

$$
 \int_u^v(\mathbb E A(\eta_s)-N\rho^2)\,ds
 \le \frac{C N}{a}\sqrt{k(1+H_u)} . \tag{15}
$$

At time $u$ start a stationary comparison chain and run both with the same directed bond arrows. Normalize both heights at zero at that time and let their differences along space be $h(x)-h(x-1)=-\eta_x$, extending by $h(x+N)=h(x)-k$. A right jump across bond $(x,x+1)$ raises $h(x)$ by one and a left jump lowers it by one. Periodic copies update together. Order of two such heights is preserved. At a contact, a possible upward jump of the lower height forces that of the upper by the neighboring slopes, and likewise for downward jumps of the upper. Integer vertical shifts commute with the evolution.

It follows that the difference at every site stays between its initial minimum and maximum. The initial oscillation is at most twice the sum of the two maxima $R_N$ from (14), since the linear slopes cancel. The drop in the sum of height differences over one period is at most $N$ times this oscillation. Its expected value is therefore at most $C N\sqrt{k(1+H_u)}$. The drift of the sum of heights of one chain is $a(k-A)$ since there are $k-A$ bonds in each orientation. The expected drop for the difference, first chain minus stationary, is therefore $a\int_u^v(\mathbb E A-\pi A)\,ds$. Since $\pi A=k(k-1)/(N-1)\le N\rho^2$, (15) follows. It is important here that this bounds a signed integral.

## 6. A spatial entropy bound

Use [Y] for the following local input. On an interval of $b$ sites, at fixed particle number $h$, let $\mu$ be uniform. For any density $g$ the entropy is bounded by $C b^2 D_b(g)$, where $D_b$ is the sum defining $\mathcal D$ in Section 5 restricted to internal bonds and taken under $\mu$. This is the capacity-one case of the canonical logarithmic Sobolev inequality, with absolute factors in the rate convention absorbed in $C$.

We use two consequences of conditioning. If disjoint intervals have their counts fixed and all remaining sites are fixed, the reference law inside is a product of canonical laws. The expected conditional entropy under $\nu$ is bounded by $C(\max_i b_i)^2\mathcal D(f)$ for interval lengths $b_i$ by the product entropy inequality and [Y]. Indeed the entropy chain rule and convexity bound product entropy by the sum of one-coordinate entropies given all other coordinates, where each coordinate is an interval. For each internal bond, dividing the density by its conditional normalization and then averaging the conditional form undoes the normalization, since that swap preserves the conditioning. This also explains all conditional uses of the form below. Conditions of zero probability are omitted.

Choose an integer $1\le\ell\le N/2$ and partition the ring into $B=\lfloor N/\ell\rfloor$ consecutive blocks of lengths $\ell\le b_i\le2\ell$ (as equal as possible), cutting at site zero. Write $h_i$ for their particle counts and set

$$
 M=\rho\ell,\qquad V=\sum_{i=1}^B\frac{(h_i-\rho b_i)^2}{b_i}.
$$

There are absolute constants $C_1,C_2>0$ and an absolute $M_0$ such that whenever $M\ge M_0$,

$$
 H(f)\le C_1(B+\ell^2\mathcal D(f))
        +\frac{C_2}{\rho}(\mathbb E_\nu A-N\rho^2). \tag{16}
$$

The coefficient of the signed term is fixed. We prove the estimate in two parts.

### 6.1. Recovering the entropy of the counts

We first show that

$$
 H(f)\le C\big(B+\ell^2\mathcal D(f)+\mathbb E_\nu V/\rho\big). \tag{17}
$$

The within-block conditional contribution has already been bounded. Write $\mathbf h=(h_i)$ and $\mathcal H$ for discrete Shannon entropy with natural logs. The remaining contribution is $\mathbb E_\nu[-\log\pi(\mathbf h)]-\mathcal H_\nu(\mathbf h)$. Stirling's bounds give

$$
 -\log\pi(\mathbf h)\le
 \tfrac{B-1}{2}\log M+C B+C V/\rho . \tag{18}
$$

In detail, write the probability as a product of binomial masses at the $h_i$ divided by the binomial mass at $k$ for size $N$, all with parameter $\rho$. For a block of length $b$ and count $h$, the mass is at least $c(1+h)^{-1/2}\exp[-b I(h/b\mid\rho)]$ with $I$ Bernoulli relative entropy. This follows from Stirling at parameter $h/b$ followed by a change of parameter, including $h=0,b$. The inequality $\log x\le x-1$ gives $I(z\mid\rho)\le(z-\rho)^2/(\rho(1-\rho))$. By concavity, $\sum_i\log(1+h_i)\le B\log(1+k/B)\le B\log M+CB$. The denominator is at most $C/\sqrt k\le C/\sqrt M$, yielding (18).

To avoid a logarithmic loss, split each block into left and right halves (lengths differing by at most one). Form the $B-1$ disjoint intervals joining the right half of block $i$ to the left half of $i+1$ for $1\le i<B$. Condition on the total in each of these intervals and the configurations on the two end pieces. Given this information, $\mathbf h$ corresponds bijectively to the vector of split counts of the joining intervals. Indeed $h_1$ determines the first split, and successively each $h_i$ determines the next. Under the conditional reference law these splits are independent hypergeometric variables.

Call a joining interval of length $b'$ good if its total $h'$ lies in $[\rho b'/2,3\rho b'/2]$. Its largest split probability is at most $C/\sqrt M$ under the reference law. To verify this, use independent binomials on its two pieces with parameter $h'/b'$, conditional on their sum. Each piece has size comparable to $\ell$, the parameter is at most $3/4$, and both variances are comparable to $M$. Stirling at a mode gives an upper bound $C/\sqrt M$ for each numerator factor and a lower bound $c/\sqrt M$ for the sum probability at its mean. For a bad interval we use only the trivial probability bound one.

Let $J$ count bad intervals. Conditional Shannon entropy equals the conditional cross entropy with this reference minus the relative entropy. The latter, averaged over the conditioning, is at most $C\ell^2\mathcal D(f)$ by the conditional form bound and marginalization. Since conditioning decreases Shannon entropy,

$$
 \mathcal H_\nu(\mathbf h)\ge
 \tfrac{B-1}{2}\log M-CB-\tfrac12(\log M)\mathbb E_\nu J-C\ell^2\mathcal D(f).
$$

For each block let $R_i$ be the maximum centered partial sum as in (14), centered at $h_i/b_i$. A bad join implies that in at least one participating block either $|h_i-\rho b_i|\ge cM$ or $R_i\ge cM$, since each half-count differs from its target by at most the sum of these two deviations. In the first case $\log M$ is bounded by $C(h_i-\rho b_i)^2/(\rho b_i)$. In the second case, if the first case fails then $h_i\le C M$. By (14), conditional on the exterior and $h_i$, the probability of the second case for such a count is at most $C(1+H_i)/M$, where $H_i$ is the conditional entropy inside that block. Each block participates at most twice and $\sum_i\mathbb E_\nu H_i\le C\ell^2\mathcal D(f)$. This controls $(\log M)\mathbb E_\nu J$ by the right-hand side of (17). Combining with (18) proves (17).

### 6.2. From adjacent pairs to block deviations

Consider one interval of length $b\ge2$ with $h$ particles and law $g\mu$. Let $u=h/b$, $F_i=\sum_{j\le i}(\eta_j-u)$ inside this interval, $F_0=0$, and $A_b=\sum_{i=1}^{b-1}\eta_i\eta_{i+1}$. Here $F_i$ denotes a partial sum, distinct from the Fourier observable in Section 3. Summation by parts gives the exact identity

$$
 A_b-h^2/b+(1-u)\eta_b+u\eta_1
 =\sum_{i=1}^{b-1}(\eta_i-\eta_{i+1})F_{i-1}. \tag{19}
$$

Indeed replacing $F_{i-1}$ by $F_i$ on the right gives $h(1-u)$ since $F_b=0$. Subtracting the added terms gives (19).

For any coefficients $c_i$ invariant under exchange at their own bond, write $\nabla_i\eta=\eta_i-\eta_{i+1}$. Antisymmetrize the expectation by the swap, factor the difference of densities as a difference of square roots times their sum, and use Cauchy–Schwarz. This gives

$$
 \left|\mathbb E_{g\mu}\sum_i c_i\nabla_i\eta\right|
 \le \sqrt{D_b(g)}\left(\mathbb E_{g\mu}\sum_i c_i^2(\nabla_i\eta)^2\right)^{1/2}.
$$

The sum of squared occupation differences is at most $2h$. With deterministic coefficients of modulus at most one this bounds the deviations of both endpoint means from $u$ by $\sqrt{2hD_b(g)}$ (telescope each endpoint minus the average). With $c_i=F_{i-1}$ the second factor is at most $\sqrt{2h\mathbb E_{g\mu} R_b^2}$. From (14) and [Y] this is at most $C h\sqrt{1+b^2D_b(g)}$. Thus

$$
 \mathbb E_{g\mu} A_b
 \ge h^2/b-C h/b-C h b D_b(g). \tag{20}
$$

Here we used $h\sqrt{D_b}\le h/(2b)+hbD_b/2$ for $h\ge1$, which also absorbs $\sqrt{hD_b}$ up to a constant. At $h=0$ the claim is immediate. A cruder second bound using $R_b\le h$ and Young's inequality is

$$
 \mathbb E_{g\mu} A_b
 \ge \tfrac34 h^2/b-C h/b-C h b D_b(g). \tag{21}
$$

In fact the error $C h^{3/2}\sqrt{D_b}$ costs at most $h^2/(4b)+C h b D_b$. For a singleton both bounds hold by increasing $C$.

Return to an original block of length $b$ and condition on its exterior, fixing its count $h$. If $h\le8\rho b$, (20) gives

$$
 \mathbb E A_b\ge
 2\rho h-\rho^2 b+\tfrac14(h-\rho b)^2/b
 -C\rho-C\rho b^2 D_b(g). \tag{22}
$$

For $h>8\rho b$ subdivide into $r=\lceil h/(\rho b)\rceil$ nearly equal subintervals. Since $\rho b\ge M_0$, $r\le b$ and their lengths $b_j$ lie between $b/(2r)$ and $2b/r$. Conditionally on their counts $h_j$ and the other sites, use (21) in each. Dropping adjacent pairs across the cuts is a lower bound. We have

$$
 \sum_j h_j^2/b_j\ge h^2/b,\qquad
 \sum_j h_j/b_j\le 2rh/b\le C h^2/(\rho b^2),\qquad
 h_j b_j\le 2hb/r\le 2\rho b^2 .
$$

After averaging the conditional forms, the lower bound is at least $h^2/(2b)-C\rho b^2D_b(g)$ by taking $M_0$ large enough. This implies (22), since $2x-1+(x-1)^2/4\le x^2/2$ for $x\ge8$. The subdivision depends only on the original block count. It does not change under any internal swap.

Sum (22), dropping the nonnegative pairs at original cuts. As $\sum_i h_i=k$,

$$
 \mathbb E_\nu A\ge N\rho^2+\tfrac14\mathbb E_\nu V
                   -C\rho(B+\ell^2\mathcal D(f)).
$$

Substitute this upper bound on $\mathbb E_\nu V$ into (17), proving (16).

## 7. From a point mass to bounded entropy per block

We prove for $0<s\le U$ and every starting distribution that

$$
 H_s\le C_p\left(\frac{N}{\sqrt s}+\frac{T^2}{s^2}\right). \tag{23}
$$

Use the time interval $[s/2,s]$ and $\ell=\lfloor\delta\sqrt s\rfloor$ for a small absolute $\delta<1/4$, so $\ell\le N/2$. If $\ell\ge1$ and $\rho\ell\ge M_0$, average (16) over this interval. Entropy is nonincreasing. Apply (13) and (15), using $N\sqrt k/\rho=T$, to get

$$
 H_s\le C\frac{N}{\delta\sqrt s}
       +C\delta^2 H_{s/2}
       +\frac{C T}{a s}\sqrt{1+H_{s/2}} . \tag{24}
$$

If $\ell\ge1$ but $\rho\ell<M_0$, the elementary conditional entropy bound alone suffices. Indeed $\pi(\mathbf h)=\prod_i\binom{b_i}{h_i}/\binom Nk$. The inequalities $\binom{b}{h}\ge(b/h)^h$ for $h>0$ and $\binom Nk\le(eN/k)^k$ give $-\log\pi(\mathbf h)\le k\log(eN/\ell)$, using $h_i\le k$. Hence $H(f)\le k\log(eN/\ell)+C\ell^2\mathcal D(f)$. In this regime $x=N/\sqrt s\ge1$ and $k\le(2M_0/\delta)x$. Consequently

$$
 k\log(eN/\ell)\le C_\delta x^4/k=C_\delta T^2/s^2,
$$

because $k^2\log(2ex/\delta)\le C_\delta x^4$. Averaging as before gives the same recursion with this term and $C\delta^2 H_{s/2}$. For $\ell=0$ use $H_s\le k\log(eN/k)\le C N$ and $\sqrt s<1/\delta$.

Choose $\delta$ sufficiently small, then apply Young's inequality to the last term of (24). Since $N/\sqrt s\ge1$, the result in all cases is

$$
 H_s\le C_p(N/\sqrt s+T^2/s^2)+\tfrac18 H_{s/2}.
$$

Iterate at halved times. The two geometric factors are $\sqrt2/8$ and $4/8$, and the remainder vanishes since $H_r\le\log\binom Nk$ for each fixed chain. This proves (23).

At $s=U$ the two terms are $k^{1/6}$ and $k^{-1/3}$. The additional time in (5) is at most $C_{p,\varepsilon}T k^{1/6}=C_{p,\varepsilon}U$. The bound holds for every starting state, proving the upper half of (1).

## 8. No cutoff along a bounded subsequence

Fix an integer $k\ge1$ and let $N$ tend to infinity. We show that for every fixed $b>0$,

$$
 \liminf_N d(b N^2)>0 . \tag{25}
$$

For $k=1$, the first Fourier character has transition eigenvalue of modulus $\exp[-b N^2(1-\cos(2\pi/N))]$ at that time, which gives (25) by testing against a function of modulus one.

For $k\ge2$, mark a particle and record the vector $y$ of hole gaps in label order. Write $n=N-k$. Under the uniform law with a uniform mark, $y$ is uniform on weak compositions of $n$ into $k$ parts. Its generator $G$ moves one hole from any nonempty bin to the next at rate $p$ and the preceding at rate $q$ (choose the order accordingly). Cyclically invariant functions of $y$ are well-defined on the unmarked configurations.

Write $E(g)=-\operatorname{Re}\langle g,Gg\rangle$ in this uniform gap space. For complex functions,

$$
 |\langle f,Gg\rangle|\le C_k\sqrt{E(f)E(g)} . \tag{26}
$$

Indeed for each composition $z$ of $n-1$, the states $z+e_i$, $1\le i\le k$, carry a biased $k$-cycle. Summing these cycles counts each labelled transfer exactly once, including parallel moves for $k=2$. On a cycle subtract the mean of $f$ since the output of the cycle generator sums to zero. The sum of squared deviations of $f$ is bounded by $C_k$ times the sum of squared consecutive differences by telescoping. Cauchy–Schwarz then bounds the pairing by $C_k$ times the product of the two difference norms. The cycle contribution to $E$ is half the sum of squared differences with the common uniform weight. Sum by Cauchy–Schwarz to obtain (26).

Take $f_N$ to be $\sum_i(y_i/n)^2$ minus its stationary mean. It has modulus at most one, $E(f_N)\le C_k/N^2$ by the change in one transfer, and its squared norm tends to a positive constant. The last fact follows by Riemann sums on the $(k-1)$-simplex, where the sum of coordinate squares is nonconstant. The analytic functions

$$
 \phi_N(w)=\langle f_N,e^{wN^2G}f_N\rangle
$$

have modulus at most one throughout the fixed open sector $\operatorname{Re}w>C_k|\operatorname{Im}w|$. In fact (26) makes $\operatorname{Re}\langle g,wGg\rangle\le0$ there, hence the norm along each ray is nonincreasing. For real $x>0$, integrate the derivative and apply (26) and the norm dissipation identity to obtain

$$
 |\phi_N(x)-\phi_N(0)|
 \le C_k\sqrt{xN^2 E(f_N)}\sqrt{\int_0^{xN^2} E(e^{sG}f_N)\,ds}
 \le C'_k\sqrt x .
$$

On the real axis $|\phi_N(x)|\le2d(xN^2)$ because this is a correlation of bounded centered observables of the **unmarked** chain. If (25) failed along a subsequence, monotonicity would force $\phi_N(x)\to0$ there for every real $x>b$. A further subsequence converges locally uniformly inside the sector by the normal family theorem. The analytic limit would vanish identically by the identity theorem, contradicting the estimate at a sufficiently small fixed $x>0$. This proves (25).

If $\liminf m<\infty$, choose a subsequence with constant $m=k$ after reflection and complementation if needed. By (1), $t_{1/4}\le B N^2$ there for some fixed $B>0$. Apply (25) at $2B$ and take $0<\delta<1/4$ smaller than the resulting lower limit. Eventually on this subsequence $t_\delta\ge2BN^2$ and $t_{1-\delta}\le BN^2$. Thus the ratio cannot converge to one along the original sequence.

The sector in (26) can shrink with $k$. This proof does not infer absence of worst-start cutoff from an $L^2$ contraction time.

## Sources and scope

- [PC] [Physics Commons PC-91348](https://openrsi.foundation/openrsi-physics/commons/p/PC-091348/) and [proposal 13165](https://github.com/OpenRSI-Foundation/physics-commons/issues/13165). The finite example in the proposal is independent of the proof.
- [SS] D. Schmid and A. Sly, [Mixing times for the TASEP on the circle](https://link.springer.com/article/10.1007/s00440-026-01466-0), 2026, [fixed version](https://arxiv.org/pdf/2203.11896v3). Theorem 1.1, Conjecture 1.3 attributed there to H. Lacoin, Sections 2 and 3. The discussion following Theorem 1.1 already describes the constant-particle behavior as well known in the TASEP setting. The main advances claimed here concern varying counts at fixed partial bias.
- [Y] H.-T. Yau, [Logarithmic Sobolev inequality for generalized simple exclusion processes](https://link.springer.com/article/10.1007/s004400050140), 1997, [author's abstract with the bound](https://web.ma.utexas.edu/mp_arc-bin/mpa?yn=96-205). We invoke the stated inequality and give all the block and conditioning arguments used here.
- [ACS] A. Aggarwal, I. Corwin and D. Schmid, [Periodic directed landscape](https://arxiv.org/pdf/2607.18104v1), 2026, discussion on p. 7, Theorem 5.9 and Remark 5.10. Their periodic height convergence has density and initial-law hypotheses. It does not supply the worst-row total variation upper bound here.
- [L] H. Lacoin, [The cutoff profile for the simple exclusion process on the circle](https://arxiv.org/abs/1502.00952v2), 2016, treats symmetric motion at half filling. [HN] D. A. Henriquez Bernal and P. Nejjar, [Limit profiles of ASEP](https://arxiv.org/abs/2512.14584v1), 2025, treats segment boundary conditions. These and [ACS] are context only.
