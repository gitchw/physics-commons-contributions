# The large-ring speed for ballistic deposition

## Results

On a cycle of $K\ge 3$ sites, start flat and at each independent uniform mark $j$ replace the height at $j$ by one plus the largest of the three heights at $j-1,j,j+1$. Let $M_n$ be the maximum after $n$ marks, $v_K=\lim_n M_n/n$, and $C_K=K v_K$. Throughout, a unit of continuous time has one expected mark **per site**.

Let $\rho_1$ be the speed in [Penrose, Theorem 2.1](https://arxiv.org/pdf/math/0608540), in dimension one with displacement $D=1$ on $\{-1,0,1\}$ and $-\infty$ elsewhere. We prove

$$
\lim_{K\to\infty} C_K=\rho_1=\sup_{K\ge3} C_K,\qquad
C_K<C_{rK}<\rho_1 \quad(r=2,3,\ldots).
$$

For every integer $m\ge1$ with $2m+1\le K$,

$$
0<\frac1{C_K}-\frac1{\rho_1}
\le \sqrt{\frac{2\log(2m+1)}{3m}} .
$$

These statements need no computation. A separate integer certificate gives

$$
\boxed{3.7448<C_K<\rho_1<4.445\qquad(K\ge12).}
$$

The upper bound also holds for every smaller cycle. The comparison is along multiples. We do not claim monotonicity between consecutive widths. The question whether $\rho_1=4$ remains open.

The speed conjecture appears in [Mansour, Rastegar and Roitershtein](https://arxiv.org/pdf/1903.12548). [Matijasevick, §7.2](https://arxiv.org/pdf/2610.21094) lists convergence and the identification with $\rho_1$ as outstanding, and reports simulations near $4.057$. For comparison see [Atar, Athreya and Kang, Theorem 1.1 and end of §2.2](https://www.maths.tcd.ie/EMIS/journals/EJP-ECP/article/download/1032/1032-3429-1-PB.pdf) for the strip bounds $3.21,5.35$ and a mention of a further lower bound $3.25$, with the width correction in [Braun, equation (4)](https://arxiv.org/pdf/2001.09836).

## 1. A block that can start anywhere

Give the sites independent rate-one Poisson clocks. On a cycle the total rate is $K$ and the mark labels are independent uniforms. Thus the fixed-width law of large numbers in [Matijasevick, Proposition 7.4](https://arxiv.org/pdf/2610.21094) gives speed $C_K$ at every site in continuous time. The maximum divided by time converges also in mean, by domination by the total count divided by time, bounded in second moment for times at least one.

Write $G$ for the cycle or $\mathbb Z$, and $c_G$ for $C_K$ or $\rho_1$, respectively. From a prescribed seed at site zero at time zero, take a path of marks in increasing time order. The first site must be within distance one of the seed. Each later site must be within distance one of the preceding one. A path may skip any marks. Let $T_m^G$ be the first time a path with $m$ marks exists, with no restriction on its last site. The seed contributes no mark. Put $\mu_m^G=\mathbb E T_m^G$.

For the line, paths of length $m$ use only $[-m,m]$. The probability of a path of length $m$ by time $t$ is at most $(3t)^m/m!$, by counting at most $3^m$ site words and integrating over ordered times, using Poisson factorial moments for repeated sites. Thus the maximum path length by a fixed time is finite almost surely. The same count works backwards from a given terminal site.

Unrolling the flat dynamics gives the height at a site as the longest path ending there, with unrestricted first site and with value zero allowed. Reversing time on $[0,t]$ therefore identifies the maximum length from our seed **in law** with the maximum of the three flat heights at the sites within distance one of zero. By the fixed-site speed results above and Penrose's Theorem 2.1, this length divided by $t$ tends in probability to $c_G$. Testing the events $T_m^G\le t$ at $t=m(1/c_G\pm\varepsilon)$ for small positive $\varepsilon$ gives $T_m^G/m\to 1/c_G$ in probability. The path taking each next available mark in the current triple has independent exponential waits of rate three. Its time dominates $T_m^G$, so the scaled times are uniformly integrable. Hence

$$
\lim_{m\to\infty}\frac{\mu_m^G}{m}=\frac1{c_G},
\qquad \mu_m^G\le m/3. \tag{1}
$$

Concatenating at a first completion and using the strong Markov property gives $\mu_{m+n}^G\le\mu_m^G+\mu_n^G$. In particular $1/c_G\le\mu_m^G/m$.

## 2. Controlling the loss from block concatenation

We first show, for every $s>0$,

$$
\mathbb E \exp(-s T_m^G)\le (1+s)^{-\mu_m^G}. \tag{2}
$$

Use the finite ball of radius $m$ about the seed. Record at each site the largest path length ending there, initially zero at the seed and $-\infty$ elsewhere. A mark acts by the same deposition rule, with $1+(-\infty)=-\infty$. Stop at maximum $m$. Restriction to this ball is exact up to the stopping time. Updates never decrease any entry and preserve pointwise order. This is a finite chain, including the possible null updates.

Let $U(h)$ be the expected remaining time from a reachable state $h$, zero at the target. Write $h^j$ for one update at $j$. From a larger field the same marks complete the target at least as soon. The time to the next mark has mean the reciprocal of the ball size, and its label is uniform on the ball. Thus at any nontarget state the first-step equation and monotonicity give

$$
\delta_j=U(h)-U(h^j)\ge0,\qquad \sum_j\delta_j=1.
$$

This use of mean remaining times is related to [Aldous, Lemma 1 and its proof](https://arxiv.org/pdf/1604.06418). Here unit rates give $\delta_j\le1$ directly. With $F=(1+s)^{-U}$ the chord bound $(1+s)^u\le1+su$ for $0\le u\le1$ gives

$$
\sum_j(F(h^j)-F(h))\le sF(h).
$$

Thus $e^{-s(t\wedge T)}F(h_{t\wedge T})$ is a bounded supermartingale for the target time $T$. Taking expectations and letting $t$ tend to infinity proves (2).

Let $T_{m,x}$ be the earliest completion of exactly $m$ marks at $x$, and write $L_n(s)=\mathbb E e^{-sT_n^G}$. There are at most $B=2m+1$ possible $x$. For each such endpoint one can continue from its earliest completion. Indeed, a suffix that worked after any later completion at $x$ can still be used by waiting. Conversely the earliest completion and any subsequent suffix concatenate. Consequently $T_{m+n}^G$ is the minimum over these endpoints of $T_{m,x}$ plus the time for $n$ new marks from $x$ after $T_{m,x}$. This is an endpoint-by-endpoint stopping-time construction. No independence between endpoints is required. Bounding a maximum by a sum and using the strong Markov property at each $T_{m,x}$ gives $L_{m+n}(s)\le L_n(s)\sum_x\mathbb E e^{-sT_{m,x}}$. Since $T_{m,x}\ge T_m^G$, we obtain

$$
L_{m+n}(s)\le B L_m(s)L_n(s),
\qquad
e^{-s\mu_{jm}^G}\le L_{jm}(s)\le B^{j-1}(1+s)^{-j\mu_m^G}.
$$

The lower bound on $L_{jm}(s)$ is Jensen's inequality. Taking logarithms, dividing by $sjm$ and passing to the limit using (1) yields

$$
\frac{\log(1+s)}s\frac{\mu_m^G}{m}-\frac{\log B}{sm}
\le\frac1{c_G}\le\frac{\mu_m^G}{m}. \tag{3}
$$

When $2m+1\le K$, the cycle and line have identical $T_m$ laws. Lift the path step by step from zero. The labels in $[-m,m]$ project injectively, so their clocks have the same joint law. Even at equality a path would need an extra step to cross the edge between the two extremes. Thus both inverse speeds lie in the same interval (3). Its length is at most $s/6+\log B/(sm)$ by $\log(1+s)\ge s-s^2/2$ and (1). Take $s=\sqrt{6\log B/m}$ to obtain the stated error in absolute value. Taking $m=\lfloor(K-1)/2\rfloor$ proves convergence. The sign follows next.

This also gives finite, converging brackets involving just $\mu_m^{\mathbb Z}$. The latter is rational and computable in principle by the finite first-step equations. All the large-time limits here are taken on a fixed graph.

## 3. Strict comparison along multiples

Fix $r\ge2$, let $N=rK$ and group the $N$ sites by their residue modulo $K$. Call each such group a fibre. Within a fibre, distinct sites have distance at least three. A common clock rings at every site of its fibre simultaneously, with commuting updates. Starting flat with a separate common clock for each fibre realizes exactly the periodic lift of the $K$-cycle. With independent clocks at all $N$ sites we obtain the $N$-cycle.

**Splitting a clock.** In any time interval replace one fibre's common rate-one clock by independent rate-one clocks at its sites. Assume these clocks are independent of the past, future and all other clocks on the interval. Conditional on those outside data, the expected final maximum cannot decrease.

To see this, use the other fibres' marks to cut the interval into gaps. In one gap, conditional on the other gaps, the maximum at the end of the entire experiment is a maximum of a constant and functions each depending increasingly on just one count from the chosen fibre. Indeed, within the gap the sites do not interact, and the fixed suffix sends any input $h$ to a terminal maximum of the form

$$
\max_x(h_x+b_x).
$$

This formula follows by composing maxima and additions of constants in the update rule. For any threshold, with a common count the events that the individual functions are below threshold are nested. Their intersection has probability the smallest marginal probability. For independent counts it has probability the product, which is no larger. Splitting one gap at a time proves the assertion. Within each gap, times matter only through the counts. There are almost surely finitely many gaps.

**A uniform strict gain.** Partition a time horizon $2n$ into $n$ blocks of length two. Compare successive experiments in which the first $i$ blocks use independent site clocks and the remaining blocks use common clocks, increasing $i$ from zero to $n$. Condition on everything outside the block being changed. Its input $h$ is arbitrary. The suffix coefficients $b_x$ are periodic modulo $K$, by invariance of the suffix under translation by $K$. Choose a residue $y$ maximizing $b_x$.

First split all clocks in the first unit of the block. Then split the fibre $y$ in the second unit, and finally the other fibres in that unit. Each change has nonnegative expected gain by the preceding argument. We quantify just the middle change.

Let $x$ maximize $h$ and put $a=\lfloor K/2\rfloor$, $b=\lceil K/2\rceil$. Choose $0\le d<K$ such that $z=x+d$ satisfies $z+a\equiv y\pmod K$. In the first unit prescribe the following ordered word modulo $N$, with no other marks in that unit.

1. Mark $x,x+1,\ldots,z$.
2. Mark $z+1,\ldots,z+a$ and repeat $z+a$ once if $b>a$.
3. Mark $z-1,\ldots,z-b$ in descending order.

At the end of step 1 the maximum is $A=\max h+1+d$ at $z$. The two arms in steps 2 and 3 are disjoint and nonadjacent to one another, since their combined span is $K$ in a cycle of length at least $2K$. They climb from $A$ to equal maxima $B=A+b$ at $z+a$ and $z-b$. These are distinct sites in fibre $y$. Earlier marks along the approach to $z$ do not interfere, since all those heights are at most $A$.

The prescribed word has length $L=1+d+2b\le K+2b$ and probability $e^{-N}/L!$. Also require no marks outside fibre $y$ in the second unit, of probability $e^{-(K-1)}$ since those fibres still use common clocks. Both requirements involve only data held fixed in the middle comparison. Given them, the common-clock final maximum is exactly $B+\max_x b_x+J$ for $J$ Poisson of mean one. With split clocks it is at least $B+\max_x b_x+\max(J_1,J_2)$ for independent counts of that law at the two maxima. The expected gain is at least $e^{-2}$, by comparing with $J_1$ on the event $J_1=0,J_2=1$ and using nonnegativity of $\max(J_1,J_2)-J_1$ everywhere. Outside the two requirements, conditional expected gain is still nonnegative by the gap comparison.

Thus the gain per changed block is at least $e^{-N-(K-1)-2}/(K+2b)!$. Sum over blocks, divide by $2n$ and use mean convergence on the fixed cycles. This proves

$$
C_{rK}-C_K\ge \frac{e^{-rK-K-1}}{2(K+2\lceil K/2\rceil)!}>0.
$$

Applying this to successive doublings and using Section 2 gives $C_K<\rho_1$ for every finite $K$.

**Finite witnesses for either strict alternative.** In particular,

$$
\rho_1>4\quad\Longleftrightarrow\quad
\exists K\ge3:\ C_K\ge4
\quad\Longleftrightarrow\quad
\exists m\ge1:\ \mu_m^{\mathbb Z}<m/4.
$$

The first equivalence uses convergence and strict comparison. The second follows from (1) and (3), and a block with the displayed strict inequality forces $C_K>4$ for every $K\ge 2m+1$. Likewise $\rho_1<4$ holds exactly when the left side of (3) on the line exceeds $1/4$ for some $m$ and rational $s>0$, since the brackets shrink and their endpoints depend continuously on $s$. Strict comparisons of the logarithms can be certified by rational series bounds. No such witness for either direction is claimed here.

## 4. Finite profiles for the numerical bounds

The rest of the proof uses [verify.cpp](verify.cpp). Work in discrete arrivals. For a true height field $H$, let

$$
g_i=\max(H_{i-1},H_i,H_{i+1}).
$$

We have $\max g=\max H$. A mark at $j$ acts on $g$ by replacing each of the three entries at $j-1,j,j+1$ by its maximum with $g_j+1$. Denote this map by $P_j$. It preserves pointwise maxima of fields, commutes with adding constants, and acts as the identity if $g_j=-\infty$. We may apply it to arbitrary auxiliary fields, even if they do not arise from any $H$.

An auxiliary piece consists of a finite interval and values there, absent entries denoted by $-\infty$. It is absent elsewhere. Its peak is $h$ and its shape $u$ is obtained by subtracting $h$ on finite entries, trimming absent ends, and taking the lexicographically smaller of the resulting vector and its reverse. At a tie either geometric orientation works. Positions and orientations are retained in the comparison, but uniform arrivals allow their omission in the tables. Each finite entry of a shape gives one mark in its row. Write $d(u)$ for their number.

In either construction start a transition by applying the triple update on the line, allowing extension into an absent cell on each side. Use the current orientation of the canonical shape. The output pieces have shapes $v$ and peak shifts $a=h_{\rm out}-h$. Every row sums over **all** active marks and, for each mark, over all resulting pieces, with multiplicities.

### Lower construction

Keep a single piece, initially one zero at a fixed site. Use this construction for $K\ge12$.

* After updating, delete entries more than five below the new peak and trim absent ends.
* If the span now exceeds 12, orient the interval to be lexicographically smaller than or equal to its reverse, delete its first entry, then trim absent ends. Absent entries rank below all finite values.

The span before the cut is at most 13, since a single mark extends at most one end unless the span was one. The maximum survives the cut, since the removed endpoint cannot be a unique maximum. The remaining interval projects injectively into the cycle. For $K=12$ a temporary extended cell can coincide modulo $K$ with the far end. Every individually retained value is still at most the updated true value at its residue, because it was either already bounded there or came from the marked site by the allowed triple update. By induction the piece is a lower field at every step.

The verifier finds a bounded rational $f$ on the reachable shapes such that on every row

$$
\sum_{\text{marks}}\big(a+f(v)-f(u)\big)>3.7448. \tag{4}
$$

Thus $h+f(u)$ has conditional mean gain greater than $3.7448/K$ per arrival. The finite table gives uniform positive slack. Summing the expected gains, using $h\le M_n$, boundedness of $f$, and $\mathbb E M_n/n\to v_K$ by $0\le M_n\le n$, yields $C_K>3.7448$.

### Upper construction

Work first with $K\ge15$. Start with $K$ singleton zero pieces, one at every site. The maximum of the pieces dominates the true field. At each arrival update every piece using that same mark, then replace each affected piece as follows. Since no incoming span exceeds 14, each intermediate interval of at most 15 cells projects injectively.

1. Let $p$ be the updated peak. At the left end, if the value is below $p-8$, peel off the maximal constant end run as a separate piece. Do the same at the right end. Raise any remaining entries below $p-8$ to $p-8$.
2. For a remaining interval $w$ of length $\ell$, require

$$
\ell\le14,\qquad \ell+\sum_{i=1}^{\ell-1}|w_{i+1}-w_i|\le21.
$$

While either condition fails, reverse the current orientation if the left value is greater than the right value, then peel off the maximal constant run at the left. Keep this orientation for the next test. If the whole interval is constant, peel just one site. Emit whatever interval remains when both tests pass.

The upper pieces have no internal absences. Each peel retains the removed part as a child. It has length at most 14 and zero variation. The first two end tests leave the orientation as it started. Reversals merely reindex intervals in place. Consequently the maximum of the children dominates the exact updated piece. Since $P_j$ preserves pointwise maxima, domination continues even when many pieces overlap and receive the same mark.

Set $q=29/20$ and $\lambda=1.6515$. The verifier finds positive weights $w(u)$ satisfying

$$
\sum_{\text{marks}}\ \sum_{(v,a)\text{ emitted}} q^a w(v)
< (d(u)+\lambda)w(u). \tag{5}
$$

Let $Z$ be the sum of $q^h w(u)$ over all current pieces. For a piece there are $K-d(u)$ inactive marks that leave it unchanged. Linearity of conditional expectation and (5) give $\mathbb E Z_{n+1}\le(1+\lambda/K)\mathbb E Z_n$. Also $Z_n\ge(\min w)q^{M_n}$. Jensen's inequality and the fixed-width limit give

$$
C_K\le\frac{K\log(1+\lambda/K)}{\log q}
\le\frac{\lambda}{\log q}<4.445 .
$$

The last strict margin is independent of $K$. Passing to the limit from Section 2 gives $\rho_1<4.445$, and Section 3 covers all the smaller widths.

## 5. Certificate audit

The standalone program generates the reachable shapes from a singleton by closing under the rules in Section 4. It checks all profiles for the indicated length and depth limits. Bytes encode the peak as 10, a deficit $d$ as $10-d$ and absence as zero. Edges retain the destination and peak shift. The initial singleton and closure suffice since the upper construction can repeat the same shape at any location.

| Table | Shapes | Output terms | Iterations |
| --- | ---: | ---: | ---: |
| Lower | 700,179 | 7,742,364 | 200 |
| Upper | 767,795 | 12,046,952 | 170 |

Let $S=10^7$. The vector search uses integer uniformization with row rates padded to 12 or 14 using idle transitions. For the lower search average the shifted potentials over these 12 choices and subtract the singleton's new value. For the upper search apply the weighted sum padded to 14 choices and rescale so that the singleton has weight $S$. The code specifies the truncations. Convergence of the search is immaterial. After the prescribed iteration count a separate pass checks (4) or (5) directly on the final integers, interpreted in units of $1/S$. The negative tests require constant vectors to fail these same row checks. At the singleton the lower constant yields only one. The upper constant is rejected as soon as a violating row is reached.

For (5) shifts are in $[-8,1]$. Use $A_1=29S/20$, $A_0=S$, and $A_{k-1}=\lceil20 A_k/29\rceil$ down to index $-8$. These integers satisfy $A_k\ge S q^k$. The upper test requires the sum of $A_a$ times the integer child weights to be strictly below $(d(u)S+16515000)$ times the integer parent weight. Thus rounding can only tighten the test. Finally $\log q=2\operatorname{atanh}(9/49)>0.37156$ using the first four positive terms, even rounding each down to units of $1/S$. The code checks $1.6515<4.445\cdot0.37156$.

For the arithmetic bounds, the program caps the number of states at a million. Each row contains at most $14\cdot15=210$ child terms, so all table offsets fit in a signed 32-bit integer. Lower vector entries have magnitude at most $100S$, upper entries lie in $[1,10S]$. The largest upper sums including padding are at most $224\cdot14500000\cdot10S<3.3\cdot10^{17}$. Before multiplying by $S$ in renormalization the sum has already been divided by $S$. Lower sums are bounded by $12\cdot201S$. In the log check the largest denominator power computed is $49^9$, and the numerator before division is at most $2S\cdot9^7$. These bounds fit signed 64-bit integers. The program uses no floating point or external data.

See [the build instructions](README.md) and [the complete output](check_output.txt).
