# The population in the critical window of mean-field frozen percolation

## 1. Result

Start with $n$ isolated vertices. Each missing edge between surviving vertices appears at rate $1/n$. Each surviving vertex receives strikes at rate $\lambda_n$. The clocks are independent and a strike removes the entire component permanently. Write $A_n(s)$ for the surviving population and $W_n(s)=sA_n(s)/n$.

**Theorem.** Fix $1<t_0\le T<\infty$ and $0<\rho_-\le\rho_+<\infty$. Put

$$
L=n^{1/3},\qquad N=L^2,\qquad \rho=L\lambda_n,\qquad
x_s(m)=\frac{m-n/s}{N},\qquad X_s=x_s(A_n(s)).
$$

For all sufficiently large $n$ with $\rho_-\le\rho\le\rho_+$, uniformly for deterministic $s\in[t_0,T]$ and integers $0\le m\le n$,

$$
\Pr(A_n(s)=m)\le \frac{C}{N}\exp(-a|x_s(m)|). \tag{1}
$$

Here $a,C>0$ depend only on the fixed bounds. For each fixed $R>0$, allowing the threshold on $n$ also to depend on $R$, there is $c_R>0$ such that

$$
|x_s(m)|\le R\quad\Longrightarrow\quad
\Pr(A_n(s)=m)\ge \frac{c_R}{N}. \tag{2}
$$

These are marginal bounds. No convergence of $\rho$, limiting distribution or stationarity is assumed.

**Answer to PC-91386.** We have $Z_s=L(W_n(s)-1)=sX_s$. Summing (1) on the lattice of spacing $1/N$ in $x$ gives, for $r,b\ge0$,

$$
\sup_{z\in\mathbb R}\Pr(|Z_s-z|\le r)\le C_1(r+N^{-1}),
\qquad
\Pr(|Z_s|>b)\le C_2e^{-ab/T}. \tag{3}
$$

Indeed there are at most $1+2rN/s$ points in the first interval, and the second sum is bounded by two geometric series. For the question take $t_0=T=t>1$ and choose fixed bounds bracketing the given liminf and limsup strictly. Choose $b$ large and $0<r<b$ small, then $n$ large, so that the two right sides sum to at most $\varepsilon$. This proves the requested conclusion with $c=r$ and $C=b$. The case $n/t$ integral is included. As a further consequence of (2), each fixed interval of positive length on either side of zero has probability bounded away from zero for $Z_t$.

We first prove an exponential moment bound from the empty start. To get (1), we compare the forward equation with a process that takes independent downward jumps at the rates for a critical population. Near the center both total rates are of order $L$. A cancellation in the **difference** of their rates allows the comparison to preserve the smoothing needed for (1). Section 7 proves (2) independently of that smoothing step.

## 2. Jump rates and coordinates

Use fast time $u=Ls$ and physical time $s$. For a population $m\ge1$, write $J$ for the size of the component of vertex 1 in $G(m,p)$, where $p=1-e^{-s/n}$. Its law and expectation below use $m,s,n$ at the stated point. The jump rate for a loss of $k$ vertices per unit of $u$ is

$$
q_s(m,k)=\frac{\rho m}{N}\Pr(J=k)
=\frac{\rho}{N} k\binom{m}{k}h_k(p)e^{-sk(m-k)/n},\qquad 1\le k\le m, \tag{4}
$$

where $h_k$ is the probability that $G(k,p)$ is connected. Set all other loss rates to zero, including at $m=0$. In particular the total rate is $\rho m/N\le \rho_+L$.

This uses the population Markov property in [1, Lemma 2.6 and Claim 3.5] and the jump formula in [P]. To see it directly, reveal the strike on the living set and explore only the struck component. The strike time and vertex up to that step use only the living set and strike clocks. The exploration reads no edge clock internal to the complement of that component. Thus by deferred decisions the edge clocks between survivors remain unexamined, with their original laws, also after waiting for the next strike. At time $s$ an edge is present if its clock rang by $s$. Choosing the other $k-1$ vertices of the struck component and forbidding crossing edges gives (4). In particular the conditioning is on population information, without exposing the whole living graph.

Write $x=x_s(m)$, $x_+=\max(x,0)$, $w=sm/n=1+sx/L$ and $y_k=k/N$. Between jumps $dx/du=1/s^2$, and a loss of $k$ changes $x$ by $-y_k$. The fast-time drift operator for a differentiable function of $x$ is

$$
\mathcal G_s f(x)=s^{-2} f'(x)+
\sum_{k\ge1}q_s(m,k)\big[f(x-y_k)-f(x)\big]. \tag{5}
$$

Throughout, positive constants may change between occurrences. Unless indicated, estimates are uniform for $1/2\le s\le T$, the allowed rates and all feasible populations. Inequalities with real cutoffs on integer indices use the integers satisfying them.

## 3. Estimates for the component of a struck vertex

### Exploration and large losses

Let $B_\mu$ be total progeny, possibly infinite, starting with one ancestor and Poisson offspring of mean $\mu$. Then

$$
\Pr(B_\mu\ge k)\le C\big(k^{-1/2}+(\mu-1)_+\big). \tag{6}
$$

By coupling it suffices to consider $\mu\ge1$. The finite progeny generating function solves $F=z\exp(\mu(F-1))$ by branching. Coefficient extraction by Lagrange inversion gives
$\Pr(B_\mu=j)=e^{-\mu j}(\mu j)^{j-1}/j!$.
For $\mu\ge1$ each such mass is at most its value at 1, bounded by $Cj^{-3/2}$ by Stirling's formula. Survival probability $r$ satisfies $1-r=e^{-\mu r}$, so $r\le2(\mu-1)$ by $-\log(1-r)\ge r+r^2/2$.

In breadth-first exploration the $i$th processed vertex has at most $m-i$ unseen candidates. For each candidate a fresh Poisson variable of mean $s/n$ gives the edge by its positivity. Padding to $m-i$ trials, including dummy trials after extinction if needed, gives independent counts $D_i$ of laws $\operatorname{Pois}((m-i)s/n)$ dominating the new discoveries. In particular $J$ is dominated by $B_w$, and

$$
\Pr(J\ge k)\le C\big(k^{-1/2}+x_+/L\big). \tag{7}
$$

We also need the factor $L^{-1}$ for unusually large losses. We claim

$$
\Pr(J\ge k)\le C L^{-1} y_k e^{-c y_k^3},
\qquad k\ge 4N(1+x_+). \tag{8}
$$

For $k\le m$ put $\ell=k-1$. On $\{J\ge k\}$ the dominating queue stays positive through step $\ell$, so $\sum_{i=1}^j D_i\ge j$ for every $j\le\ell$. The sum of its first $\ell$ offspring means is

$$
M=\ell\left(w-\frac{sk}{2n}\right)
\le \ell\left(1-\frac{k}{8n}\right).
$$

Here $x_+/L\le k/(4n)$ and $s\ge 1/2$. Multiply these means by $e^\theta$, with $\theta=k/(16n)$. On the event that all these partial sums are at least their step indices, the likelihood of the original counts divided by that of the tilted counts is at most

$$
\exp\big((e^\theta-1)M-\theta\ell\big)
\le e^{-\ell\theta^2}\le e^{-c y_k^3},
$$

using $e^\theta-1\le\theta+\theta^2$ and $\ell\ge k/2$. Under the tilted law the queue is dominated by one with constant offspring mean $we^\theta\le1+Ck/n$. Its probability of staying positive through step $\ell$ is at most $C(k^{-1/2}+k/n)\le Ck/n$ by (6). This proves (8), since $k/n=y_k/L$. For $k>m$ the probability is zero.

For any fixed $\alpha>0$, these bounds imply

$$
\sum_{k\ge1} q_s(m,k)
\left[e^{\alpha y_k}-1+(y_k+y_k^2)e^{\alpha y_k}\right]
\le C_\alpha e^{6\alpha x_+}. \tag{9}
$$

Indeed, for $Y=J/N$, (7) gives $L\Pr(Y\ge z)\le C(z^{-1/2}+x_+)$ for $z>0$. Integrating up to 1 bounds $L\mathbb E(Y\wedge1)$ by $C(1+x_+)$. On $1<Y\le 4(1+x_+)$, use $L\Pr(Y>1)\le C(1+x_+)$ and bound the integrand by its value at the right endpoint. The resulting polynomial in $1+x_+$ times $e^{4\alpha x_+}$ is absorbed by the right side of (9). Above this range split into intervals of length one starting at $4(1+x_+)$. Apply (8) at the ceiling of $N$ times each left endpoint. The resulting series is bounded uniformly because cubic exponential decay dominates the exponential and polynomial at the right endpoint. Multiply the expectation by $\rho m/N\le\rho_+L$.

### The subcritical and supercritical sides

If $d=1-w>0$ and $\eta=1/N\le d^2/2$, then

$$
\mathbb E e^{J/N}-1\le 2/(Nd). \tag{10}
$$

Indeed, put $z=2\eta/d$. Then $\log(1+z)-wz\ge dz-z^2/2\ge\eta$. Thus the recursion $v\mapsto\exp(\eta+w(v-1))$ maps $[1,1+z]$ into itself. Iterating from 1 and using monotone convergence gives the bound for $B_w$, hence for $J$. This argument works also at earlier times with $s<1/2$.

On the other side, for $x$ above a fixed positive constant and all sufficiently large $n$,

$$
\sum_{k\ge N}q_s(m,k)\ge c x. \tag{11}
$$

Put $h=\lceil N\rceil$. Until at least $h$ vertices have been discovered, there are at least $m-h$ unseen candidates at each active exploration step. Thus survival of a branching process with independent $\operatorname{Bin}(m-h,p)$ offspring forces discovery of at least $h$ vertices under the natural coupling. Its mean satisfies

$$
\beta=(m-h)p\ge 1+\frac{s}{L}(x-h/N)-\frac{T^2}{2n}
\ge 1+\frac{x}{4L}
$$

for the stated range, by $1-e^{-v}\ge v-v^2/2$. Its survival probability $r$ is positive since $\beta>1$ (the generating function has slope greater than 1 at 1). The first two terms of inclusion-exclusion give
$r=1-(1-pr)^{m-h}\ge\beta r-\beta^2r^2/2$.
Hence $r\ge2(\beta-1)/\beta^2\ge c x/L$ since $\beta\le T$. Finally $m\ge n/T$, giving (11).

## 4. Entry from the empty graph and exponential tails

Set $V(x)=e^{-x}+e^{7x}$. There are fixed $\gamma>0$ and $D<\infty$ such that

$$
\mathcal G_s V(x)\le D-\gamma V(x),\qquad 1/2\le s\le T. \tag{12}
$$

For large negative $x$ and $m\ge1$, $d=s|x|/L$ satisfies the hypothesis of (10). The relative jump contribution to $e^{-x}$ is bounded by $2\rho_+L/(Nd)\le 4\rho_+/|x|$, so

$$
\mathcal G_s e^{-x}\le
\left(-T^{-2}+4\rho_+/|x|\right)e^{-x}.
$$

At $m=0$ the jump term vanishes. Also $\mathcal G_s e^{7x}\le28 e^{7x}$ everywhere since all jumps decrease $x$. For large positive $x$, (11) improves this bound to
$(28-cx(1-e^{-7}))e^{7x}$, while (9) bounds $\mathcal G_s e^{-x}$ from above by $C e^{5x}$. These estimates give (12) outside a fixed compact interval, for instance with $\gamma=1/(4T^2)$. On the remaining interval use (9) and (5).

A fixed amount of time above 1 suffices, even though the centered coordinate is singular at zero. Let $t_*=(1+t_0)/2$. Choose $s_0\in(1/2,1)$ sufficiently close to 1 that

$$
1/s_0-1<\gamma(t_*-s_0).
$$

On $[0,s_0]$ consider $F(m)=\exp((n-m)/N)$. In **physical** time its relative drift is at most $2\rho_+/(1-s_0)$ by (10), because $w\le s_0$ and $m\lambda_n\le\rho_+N$. As $F(n)=1$, integration gives $\mathbb E F(A_n(s_0))\le C_{s_0}$. Since $X_{s_0}\le0$,

$$
\mathbb E V(X_{s_0})\le 1+C_{s_0}\exp(L(1/s_0-1)).
$$

Now integrate (12) in fast time. For $s\ge s_0$ the bound is
$\mathbb E V(X_s)\le D/\gamma+e^{-\gamma L(s-s_0)}\mathbb E V(X_{s_0})$.
All these drift calculations are for a finite-state population with time-dependent test functions on the indicated intervals. We have proved

$$
\sup_{t_*\le s\le T}\mathbb E e^{|X_s|}\le C. \tag{13}
$$

## 5. Comparing rates near and far from the center

From here on $1\le s\le T$. Let $m_*=\lfloor n/s\rfloor$ and $q_s^*(k)=q_s(m_*,k)$.

### A lower bound from trees

For fixed $S,B>0$ we have, for large $n$,

$$
|x_s(m)|\le S,\quad 1\le k\le BN
\quad\Longrightarrow\quad q_s(m,k)\ge c_{S,B} L k^{-3/2}. \tag{14}
$$

Indeed $m\ge n/(2T)$, $k\le m/2$ eventually and $|w-1|\le TS/L$. Counting just tree components using the $k^{k-2}$ labeled trees (equivalently, the Prüfer codes, with one singleton tree for $k=1$) gives

$$
\Pr(J=k)\ge \binom{m-1}{k-1} k^{k-2}p^{k-1}
\exp\left[-\frac{s}{n}\left(k(m-k)+\frac{(k-1)(k-2)}2\right)\right].
$$

Divide the right hand side by $b_k=e^{-k}k^{k-1}/k!$. The logarithm of the ratio is

$$
(k-1)\log(mp)+k(1-w)+
\sum_{i=1}^{k-1}\log(1-i/m)+\frac{s(k^2+3k-2)}{2n}.
$$

The first two terms together are bounded below by
$-C(k(w-1)^2+|w-1|+k/n)$ since $mp\ge we^{-s/n}$. The sum is at least $-k(k-1)/(2m)-Ck^3/m^2$. Combining its quadratic term with $sk^2/(2n)$ costs at most $|w-1|k^2/(2m)$ on the negative side. All these costs are bounded for $k\le BN$ because $N=L^2$ and $n=L^3$. Now $b_k\ge c k^{-3/2}$ by Stirling's formula and $\rho m/N\ge c L$.

### A summable bound on the rate differences

For every fixed $\alpha>0$, write $\epsilon_s(m,k)=q_s(m,k)-q_s^*(k)$. The crucial estimate is

$$
\sum_{k\ge1} e^{\alpha y_k}
\sup_{0\le m\le n}
\left(e^{-7\alpha |x_s(m)|}|\epsilon_s(m,k)|\right)\le C_\alpha. \tag{15}
$$

The supremum is **inside** the sum. To prove this, for $1\le k\le j\le n$ use (4) to obtain exactly

$$
q_s(j-1,k)=(1-k/j)e^{sk/n}q_s(j,k). \tag{16}
$$

This includes $k=j$. For $k>j$ both rates vanish. If $j\ge n/(2T)$, Taylor expansion on $[0,T]$ gives

$$
\begin{aligned}
N|1-(1-k/j)e^{sk/n}|
&\le N\left(|k/j-sk/n|+C(k/n)^2\right)\\
&\le C\big(|x_s(j)| y_k + y_k^2\big).
\end{aligned}
$$

Here $|k/j-sk/n|=(k/j)|1-sj/n|$. Thus, putting $\Delta_j(k)=q_s(j,k)-q_s(j-1,k)$, (9) gives

$$
\sum_k e^{\alpha y_k}|\Delta_j(k)|
\le \frac{C_\alpha}{N}(1+|x_s(j)|)e^{6\alpha(x_s(j))_+}.
$$

For $j<n/(2T)$, $x_s(j)\le-L/(2T)$ and a crude bound on the sum is $C_\alpha L$ by (9) and the total rates at $j,j-1$. It follows that

$$
\sum_{j=1}^n e^{-7\alpha |x_s(j)|}
\sum_k e^{\alpha y_k}|\Delta_j(k)|\le C_\alpha.
$$

For the large $j$ range this uses the mesh $1/N$ and the integrable bound $(1+|x|)e^{-\alpha|x|}$. For small $j$ use $nL e^{-7\alpha L/(2T)}=O_\alpha(1)$. Telescope from $m_*$ to $m$. Every index $j$ used satisfies $|x_s(j)|\le |x_s(m)|+1/N$. The last display therefore bounds the left side of (15) up to the factor $e^{7\alpha/N}$, as claimed.

## 6. Smoothing at a deterministic time

Use integer population coordinates on $\mathbb Z$, extending the true probability vector by zero. Use counting measure and set

$$
\|f\|_{p,\alpha;s}=
\left\| \big(e^{\alpha |x_s(m)|}f(m)\big)_{m\in\mathbb Z}\right\|_{\ell^p},
\qquad 1\le p\le\infty.
$$

In this section $p$ as a norm index is unrelated to edge probability. The reference process subtracts $k$ at rate $q_s^*(k)$ regardless of its current location. Time here is still $u=Ls$. Its forward generator on probability vectors is
$B_s f(m)=\sum_{k\ge1}q_s^*(k)[f(m+k)-f(m)]$.
The true forward generator differs from $B_s$ on vectors supported in $[0,n]$ by

$$
R_s f(m)=\sum_{k\ge1}
\big[\epsilon_s(m+k,k)f(m+k)-\epsilon_s(m,k)f(m)\big],
$$

where products with $f$ outside $[0,n]$ are zero. The reference terms sending mass below 0 cancel exactly in $B_s+R_s$ on such vectors.

By (15), for $1\le p\le\infty$,

$$
\|R_s f\|_{p,\alpha;s}\le C_\alpha\|f\|_{p,8\alpha;s}. \tag{17}
$$

Indeed, for a source $j$ and target $j-k$, the ratio of the weights is at most $e^{\alpha y_k-7\alpha|x_s(j)|}$. The same bound works for the diagonal term. Apply the triangle inequality in $\ell^p$ over shifts, with the supremum in (15) bounding each multiplier.

### The independent increments

Let $U(v,u)$ be the forward evolution under $B_{r/L}$ from fast time $u$ to $v$, where $1\le u/L\le v/L\le T$ and $0<h=v-u\le1$. Thus

$$
U(v,u)f(m)=\sum_{j\ge0}K(j) f(m+j),
$$

where $K$ is the law of the sum of the independent Poisson losses, of size $k$ with mean count $\int_u^v q_{r/L}^*(k)\,dr$. We show

$$
\|U(v,u)f\|_{q,\alpha;v/L}
\le C_\alpha (Nh^2)^{-(1/p-1/q)}
\|f\|_{p,\alpha;u/L},\qquad 1\le p\le q\le\infty. \tag{18}
$$

To prove it, let $K_\alpha(j)=e^{\alpha j/N}K(j)$. Its $\ell^1$ norm is bounded by $e^{C_\alpha h}$ by the Poisson exponential formula and (9) at $m_*$. The same formula gives the Fourier estimate

$$
\left|\sum_j K_\alpha(j)e^{ij\theta}\right|
\le e^{C_\alpha h}
\exp\left(-\int_u^v\sum_k q_{r/L}^*(k)(1-\cos(k\theta))\,dr\right).
$$

In the negative term we used $e^{\alpha y_k}\ge1$. Uniformly for $1/N\le|\theta|\le\pi$, (14) with $S=B=1$ gives

$$
\sum_k q_s^*(k)(1-\cos(k\theta))\ge c L\sqrt{|\theta|}.
$$

For $|\theta|\le1/2$ sum over the integers between $1/(2|\theta|)$ and $1/|\theta|$, of which there are at least $c/|\theta|$. For $1/2\le|\theta|\le\pi$ use $k=1$. Fourier inversion and $L^2=N$ yield

$$
\|K_\alpha\|_\infty\le C_\alpha\left(\frac1N+
\int_0^\pi e^{-chL\sqrt{\theta}}\,d\theta\right)
\le \frac{C_\alpha}{Nh^2}.
$$

For the norm estimate note
$|x_{v/L}(m)|\le |x_{u/L}(m+j)|+j/N+h$
since the deterministic speed is at most 1 for $s\ge1$. Interpolate the two bounds on $K_\alpha$ using
$\|K_\alpha\|_d\le\|K_\alpha\|_1^{1/d}\|K_\alpha\|_\infty^{1-1/d}$.
Young's convolution inequality with $1+1/q=1/p+1/d$ now gives (18).

### Three time intervals

Let $P_v$ be the law of $A_n(v/L)$ as a column vector. Variation of constants gives

$$
P_v=U(v,v-1)P_{v-1}
+\int_{v-1}^v U(v,r) R_{r/L} P_r\,dr. \tag{19}
$$

This follows by differentiating $U(v,r)P_r$ between changes of the reference population and integrating. For fixed $n$ the reference generators are bounded on $\ell^1$, with finitely many such changes. All terms admit the indicated weighted estimates even for the reference process on the full lattice.

Put $(p_0,p_1,p_2,p_3)=(1,3/2,3,\infty)$ and $\alpha_i=8^{-i}$. We prove successively

$$
\sup_{Lt_*+i\le v\le LT}
\|P_v\|_{p_i,\alpha_i;v/L}\le C_i N^{-(1-1/p_i)}
\qquad (0\le i\le3). \tag{20}
$$

The initial bound is (13). For each next step, (18) gains $N^{-1/3}h^{-2/3}$ since $1/p_{i-1}-1/p_i=1/3$. In the first term of (19) use $h=1$ and decrease the weight. In the integral apply (18) with $h=v-r$ after (17), using $8\alpha_i=\alpha_{i-1}$. Both inputs are bounded by the preceding step. The singularity is integrable, with $\int_0^1 h^{-2/3}\,dh=3$. This gives exactly (20). Since $L(t_0-t_*)\ge3$ for large $n$, the last step proves (1) with $a=8^{-3}$. This completes the proof required for PC-91386.

In fact the first step alone already yields anti-concentration. Hölder's inequality on any $M$ sites bounds their mass by $M^{1/3}\|P_v\|_{3/2,0;v/L}\le C(M/N)^{1/3}$. Together with (13) this would suffice for the two tails asked for in the question. The next two steps give the stronger linear bound in (3).

## 7. A matching lower bound in every bounded window

Fix $R>0$ and $s\in[t_0,T]$. Choose $K\ge1$ so that (13) gives $\Pr(|X_{s'}|\le K)\ge1/2$ for all $s'\in[t_*,T]$. Take

$$
H=T^2(K+R+3),\qquad s'=s-H/L,\qquad
B=K+H+R+2,\qquad S=K+H+B+3.
$$

For large $n$, $s'\ge t_*$. In this last interval of fast length $H$ the total deterministic displacement is
$D=L(1/s'-1/s)$, with $K+R+3\le D\le H$.
Start conditionally at any $m_0$ satisfying $|x_{s'}(m_0)|\le K$.

Until the process exits $|x|\le S$, split the loss rates per unit of fast time into three independent groups of proposal clocks. Here $\sigma$ denotes physical time in $[s',s]$ and $0<\delta<1$ will be fixed.

1. For $k\le\delta N$ use independent Poisson clocks with deterministic rates
   $b_\sigma(k)=\min_{j: \,|x_\sigma(j)|\le S}q_\sigma(j,k)$, taking feasible integer $j$. The set contains $\lfloor n/\sigma\rfloor$.
2. For each integer $N\le k\le BN$ use a clock of constant rate $\kappa/N$, with $\kappa>0$ small enough by (14), since $L(BN)^{-3/2}=B^{-3/2}/N$.
3. Use a further independent Poisson clock of constant rate $M$ with fresh uniform marks to realize the remaining rates by thinning. At a proposal assign intervals of lengths equal to the remaining rates divided by $M$, ignoring a mark in the unused portion.

A finite $M$ independent of $n$ suffices. For the small sizes, the total remaining rate is at most
$2\sum_k\sup_{j: \,|x_\sigma(j)|\le S}|\epsilon_\sigma(j,k)|\le C_S$
by (15). For all $k>\delta N$ the total original rate is at most $C(S+\delta^{-1/2})$ by (7). Thus the construction realizes (4) up to exit, after which one may continue with the true rates.

Run the independent proposal clocks over the whole interval, and let $J_0$ be the total number of vertices specified by the first group. At the reference population $x_\sigma(m_*)\le0$. Hence (7) gives

$$
\sum_{k\le\delta N}(k/N)b_\sigma(k)
\le \rho_+ L\int_0^\delta\Pr_{m_*,\sigma}(J/N\ge z)\,dz
\le C\sqrt\delta.
$$

Choose $\delta$ so small that $\mathbb E(J_0/N)\le CH\sqrt\delta\le1/2$. The event $J_0\le N$ has probability at least $1/2$. Independently the third clock stays silent with probability $e^{-MH}$.

For a target integer $m$ with $|x_s(m)|\le R$, on $J_0\le N$ the required single loss in the second group is

$$
k_0=m_0-m-J_0=N\big(x_{s'}(m_0)+D-x_s(m)\big)-J_0.
$$

It is an integer between $N$ and $BN$. Conditional on the first group, the probability of exactly one ring in the second group, of this particular size, is

$$
\frac{H\kappa}{N}
\exp\left(-\frac{H\kappa}{N}\#\{k\in\mathbb Z:N\le k\le BN\}\right)
\ge c_{K,R,T}/N,
$$

with the fixed rate bounds implicit. On these events the total scaled loss is at most $B+1$ and the deterministic motion is at most $H$ at every intermediate time. Thus the constructed path never exits $|x|\le S$, and its final population is $m$. Multiplying the bounds, including the initial probability at $s'$, proves (2).

## 8. Relation to earlier work

- [P] gives the problem, the two-sided interpretation in probability and the finite-population jump formula. We use that formula as the starting point. The result here consists of the population estimates (1)–(2) and their deterministic-time consequences (3).
- [1] supplies the conditional random graph law and generator. Remark 2.7 discusses the proposed scale. The fluid limit quoted in Theorem 2.10 gives no rate at the crossover. Assumption (3) there puts the fluctuation theorems above this regime. Our proof uses neither that assumption nor the fluctuation limits.
- [2, Proposition 1.9] and [3, Proposition 6.10] start the component process in a critical random graph. The time interval in that scaling is of order $n^{-1/3}$ in physical time. Here the process starts empty and must reach a fixed $t>1$. The expectation bound in Section 4 and the comparison in Sections 5–6 address that distinction.
- The 2013 abstract [4], [2, Remark 1.10(ii)] and [3, Remark 6.8 and reference 24] describe or point to work on stationary component limits. The 2023 slides [5] also flag the window scale as upcoming joint work. We credit those announcements. We did not locate a proof there of the single-population bounds above. We make no claim to have identified a limiting process or to have proved the scaling conjecture for the distribution of frozen component sizes.
- Large components and tilting of exploration processes are established topics. For example, [6, Theorem 2] treats a fixed vertex in a near-critical static graph, and [7, Section 1.1] describes a tilt used in work on exceptional times under edge refresh. The estimate (8) is a direct, non-sharp bound with explicit dependence on the population. The contribution here concerns the evolving population under permanent deletion.

### Sources

- [P] Physics Commons, [PC-91386](https://openrsi.foundation/openrsi-physics/commons/p/PC-091386/), proposed by Xiaotian Li in [issue 13623](https://github.com/OpenRSI-Foundation/physics-commons/issues/13623).
- [1] B. Ráth, M. Szőke and D. Yeo, [The Window Process of Slightly Subcritical Frozen Percolation](https://arxiv.org/pdf/2610.37320v1).
- [2] B. Ráth, [Feller property of the multiplicative coalescent with linear deletion](https://arxiv.org/pdf/1610.00021v2).
- [3] J. Martin and B. Ráth, [Rigid representations of the multiplicative coalescent with linear deletion](https://arxiv.org/pdf/1610.00891v2).
- [4] B. Ráth, [Critical mean field frozen percolation and the multiplicative coalescent with linear deletion](https://math.colorado.edu/spa2013/wp-content/uploads/2013/08/SPA_PDFProgram.pdf#page=58), SPA 2013 program, talk abstract.
- [5] B. Ráth, [The window process of slightly subcritical frozen percolation on $K_n$](https://www.crm.cat/wp-content/uploads/2023/10/Balazs_Rath_Frozen_Window.pdf), CRM, October 16, 2023, slides on fluctuations for $t>1$.
- [6] M. I. Roberts, [The probability of unusually large components in the near-critical Erdős–Rényi graph](https://arxiv.org/pdf/1610.05485).
- [7] J. Fernley, B. Kolesnik and M. I. Roberts, [The fractal dimension of the exceptional times of the critical dynamical Erdős–Rényi graph](https://arxiv.org/pdf/2612.13603v1).
