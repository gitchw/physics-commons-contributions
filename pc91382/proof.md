# An upper bound in a growing time window for once-reinforced walk

## 1. Result and scope

Fix an integer $d\ge2$. Start at $X_0=0$ on the nearest-neighbor lattice $\mathbb Z^d$. An undirected edge has weight one until its first traversal in either direction and weight $\beta\ge1$ thereafter. Each next step has probability proportional to the incident weights. Write $R_j$ for the visited vertices through step $j$, $E_j$ for the crossed undirected edges and $\mathcal F_j$ for the history. Direct the edge of first arrival at each new vertex from its parent to that vertex. These edges form a tree rooted at zero. Let $H_j$ be its maximum depth.

Set
$$
p=\frac d{d+1},\qquad F_d(m)=m+m^{(d-1)/2}\sqrt{\log(2m)}.
$$
Define the time scale
$$
T_d(\beta)=
\begin{cases}
\beta^4,&d=2,\\
\displaystyle\frac{\beta^{3+4/(d-1)}}{[\log(2\beta)]^{(d+1)/(d-1)}},&d\ge3.
\end{cases}
$$

**Theorem.** There are strictly positive constants $B,a,c,C$ depending only on $d$ such that for integers $m\ge8$ and $n\ge1$,
$$
\beta\ge B F_d(m),\qquad n\le a\beta m^{d+1}
\quad\Longrightarrow\quad
\mathbb P_\beta(H_n\ge m)\le C e^{-cm}. \tag{1}
$$
Consequently there are constants $c_0,c_1,C_1>0$ depending only on $d$ such that for $\beta\ge1$ and every integer $1\le n\le c_0 T_d(\beta)$,
$$
c_1[1+(n/\beta)^p]\ \le\ \mathbb E_\beta |R_n|
\le\ C_1[1+(n/\beta)^p]. \tag{2}
$$

The lower side of (2) follows from Bou-Rabee and Peres [BP, Theorem 1.1] and $|R_n|\ge1$. Their Proposition 7.1 gives the general upper bound $2+2dn/\beta$. Our contribution is (1) and the upper side of (2). The window includes $n/\beta\to\infty$. For example $n=\lfloor\beta^3\rfloor$ is included for all sufficiently large $\beta$ in each fixed dimension.

The time cutoff is essential to the argument. PC-91382 asks for arbitrarily large $n$ at each sufficiently large *fixed* $\beta$. That question remains open here.

## 2. Voltage changes on the crossed graph

Give every edge of $G_j=(R_j,E_j)$ **unit conductance** for the auxiliary electrical calculation. For a source $y\in R_j$ distinct from the root let $v_j$ solve
$$
v_j(0)=0,\qquad
\sum_{w : \{x,w\}\in E_j}(v_j(x)-v_j(w))
=\mathbf 1_{\{x=y\}}-\mathbf 1_{\{x=0\}}.
$$
Write $\rho_j(y)=v_j(y)$, the resistance to zero. The grounded Laplacian is positive definite by connectivity, and summation gives the equation at zero. The maximum principle gives $0\le v_j(x)\le \rho_j(y)$. Voltage differences on any edge have magnitude at most one. Indeed a strict intermediate level between the endpoint voltages gives a cut separating source and ground, with total outward current one and every term nonnegative on the high side. In particular $\rho_j(y)$ is at most the depth of $y$.

Keep $y$ fixed for a step adding the edge from $x=X_j$ to $w=X_{j+1}$. Put $D_j=\rho_j(y)-\rho_{j+1}(y)$. Let $w_j$ be zero for a new vertex. For an insertion between old vertices set $w_j=1+r_j$, where $r_j$ is the resistance between the endpoints in the graph **before** insertion. We claim
$$
D_j\ge0,\qquad
v_{j+1}(w)-v_j(x)\le\sqrt{w_j D_j}. \tag{3}
$$
If $w$ is new, it is a pendant vertex with voltage $v_j(x)$, and $D_j=0$. Otherwise let $G$ here denote the inverse grounded Laplacian before insertion, extended with a zero row and column at the ground. Use $b=e_w-e_x$, $u=Gb$, $r=b^\top G b$ and $z=v_j(w)-v_j(x)$. The insertion adds $bb^\top$ to the Laplacian with the ground coordinate omitted. Direct multiplication gives
$$
v_{j+1}=v_j-u\,z/(1+r),\qquad D_j=z^2/(1+r),
$$
using $u(y)=z$ by symmetry. The dipole $u$ has maximum at $w$, minimum at $x$ and $u(0)=0$, including when either endpoint is the ground. Thus
$$
v_{j+1}(w)-v_j(x)= z\,\frac{1-u(x)}{1+r}.
$$
Since $0\le -u(x)\le r$, this is at most $|z|=\sqrt{(1+r)D_j}$. This proves (3). The change across two different graphs can be larger than a voltage difference on the newly inserted edge.

For example, take the perimeter of a side-two lattice square with one edge missing. The root splits the remaining path into arms of lengths three (ending at $x$) and four (ending at $w=y$). Crossing from $x$ to $w$ closes the cycle. The pre-insertion resistance is seven. The old voltage at $x$ is zero and the new voltage at $w$ is two, while the source resistance decreases from four to two. The increment thus exceeds both one and $\sqrt{D_j}$. The example is reachable by walking out and back along the longer arm, then going out along the shorter arm.

For a step along an old edge put $D_j=w_j=0$. The voltage change then belongs to the ordinary random-walk drift in Section 4. For **any** step made with the same source before and after it, the increase is bounded by $\rho_j(y)$ since the maximum voltage is nonincreasing.

## 3. Total resistance before insertions

We give a deterministic estimate. Suppose the walk has visited $N\ge2$ vertices by a finite time $t$. Then
$$
\sum_{0\le j<t} w_j\le C_d N\log(2N). \tag{4}
$$

To see this, start with the final discovery tree $T$ on these $N$ vertices and insert just the non-tree edges in their original order. At any such insertion the extra tree edges present in advance are pendant subtrees attached at individual old vertices. The already visited vertices are closed under taking ancestors. Extending a voltage constantly onto each pending subtree shows that every pre-insertion resistance in question is unchanged.

For $s\ge1$, select the $k$ insertions having pre-insertion resistance at least $s$. Assume $k>0$. Starting again from $T$, insert only these edges, in order, each with conductance $1/s$. The resistance between the endpoints just before each selected insertion is still at least $s$. Indeed the grounded Laplacian has only decreased in positive definite order, so its inverse has increased. This also follows by maximizing $2b^\top f-f^\top Lf$ for grounded Laplacian $L$ and endpoint difference $b$. Each insertion multiplies the grounded determinant by at least two, since
$$
\det(L+bb^\top/s)/\det L=1+b^\top L^{-1}b/s .
$$

Use as coordinates for a grounded function its signed differences along the oriented edges of $T$. This is an invertible change of variables and the tree energy becomes the Euclidean squared norm. Let $A$ be the $k$ by $N-1$ matrix whose rows are signed tree paths for the selected endpoint pairs, so that each row computes their potential difference. The determinant ratio over all selected insertions therefore gives
$$
k\log 2\le \log\det(I+A^\top A/s). \tag{5}
$$

Here is a bound on the eigenvalues $\lambda_i$ of $A^\top A$ in decreasing order, extended by zeros. We have $\lambda_1\le kN$ by the trace. For $1\le l\le N-1$, cover the tree by at most $l$ centers at distance at most $3N/l$ from each vertex. Indeed partition the $2(N-1)$ steps of a traversal using each edge once in each direction into $l$ consecutive stretches of almost equal lengths, and use the starting vertices. Replace both endpoints of every row by their respective centers. The resulting matrix has rank at most $l$, since its rows are differences of root-to-center paths. Each row changes by a vector of squared norm at most $12N/l$, by adding the two short endpoint paths and using $\|u+v\|^2\le2\|u\|^2+2\|v\|^2$.

Thus $\sum_{i>l}\lambda_i\le 12kN/l$. In detail, projecting all original rows onto the approximating row space has at most the same squared error. A rank at most $l$ orthogonal projection captures at most $\sum_{i\le l}\lambda_i$ of the trace, as seen in an eigenbasis. Using $l=\lfloor i/2\rfloor$ gives $\lambda_i\le C kN/i^2$ for all $i$. With $h=\sqrt{CkN/s}$, (5) now implies
$$
k\log 2\le\sum_{i\ge1}\log(1+h^2/i^2)
\le\int_0^\infty\log(1+h^2/x^2)\,dx=\pi h.
$$
The integrand decreases, and integration by parts gives the last equality since both endpoint terms vanish and the remaining integrand is $2h^2/(x^2+h^2)$. Hence $k\le C' N/s$. All resistances are at most $N-1$ by comparison with $T$, and there are at most $dN$ crossed edges by the degree bound. Integrating the count above level $s$ over $[1,N]$, then including the terms below one and the unit terms in $w_j$, proves (4).

## 4. A prescribed next discovery

Fix $m\ge8$ and stop at $\tau=n\wedge\inf\{j:H_j\ge m\}$. Put
$$
\epsilon=(8d)^{-2},\qquad A_0=\epsilon/4,\qquad
D_0=8,\qquad W_0=\epsilon^2/(16D_0).
$$
Consider a stopping time $S$ on the event $S<\tau$ and $X_S=y\ne0$. Conditional on that history, specify an unvisited neighbor $z$ of $y$. We ask that $z$ first be reached directly from $y$ by $\tau$. On the interval starting at $S$ and ending with this first arrival, count
$$
U=\sum_j \mathbf 1_{\{X_j=0\}},\qquad
W=\sum_j w_j,\qquad
D=\sum_j D_j .
$$
Every sum here runs over departure indices, with fixed source $y$. Call such a discovery **restricted** if
$$
U\le A_0\beta,\qquad W\le W_0\beta^2,\qquad D\le D_0. \tag{6}
$$
We claim that for $\beta\ge8m/\epsilon$ the conditional probability of a restricted discovery is at most $\epsilon$.

Let $T$ be the earliest of $\tau$, first arrival at $z$ and the first time any partial sum strictly exceeds its bound. The step causing an excess is included. Put
$$
b_j=\deg_{G_j}(X_j)+(2d-\deg_{G_j}(X_j))/\beta .
$$
Here $j\ge S\ge1$, so $b_j\ge1$. A specified old edge has probability $1/b_j$ and a specified unused one has probability $1/(\beta b_j)$. With $V_j=v_j(X_j)$, the contribution of the old edges to the drift is exactly
$$
\mathbb E[(V_{j+1}-V_j)\mathbf 1_{\{E_{j+1}=E_j\}}\mid\mathcal F_j]
=\frac{\mathbf 1_{\{X_j=0\}}-\mathbf 1_{\{X_j=y\}}}{b_j}.
$$
On the new-edge steps before the last step of the stopped interval, (3), Cauchy-Schwarz and the unexceeded bounds give a total increment at most $\beta\sqrt{W_0D_0}$. If the last step is a new-edge step its increment is at most $m$ by Section 2, even with an overshoot. We also have $V_S\le m$, $V_T\ge0$, and at most $A_0\beta+1$ departures from zero. Summing the drift with the predictable indicators of $S\le j<T$ therefore yields
$$
\mathbb E\left[\left.\sum_{j=S}^{T-1}
\frac{\mathbf 1_{\{X_j=y\}}}{b_j}\right|\mathcal F_S\right]
\le 2m+A_0\beta+1+\beta\sqrt{W_0D_0}.
$$
The edge from $y$ to $z$ is unused before $T$. Dividing the left side by $\beta$ gives the conditional probability of taking it from $y$ in this interval, since it can occur at most once. A restricted discovery requires that crossing. The right side divided by $\beta$ is at most $\epsilon$, proving the claim. If the proposed neighbor is already visited, the required discovery is impossible.

## 5. Counting ancestral paths

Suppose $H_\tau=m$. The vertex discovered at time $\tau$ has an ancestral path $y_0=0,y_1,\ldots,y_m$, with successive first-visit times $S_0=0<S_1<\cdots<S_m=\tau$. For each $1\le i<m$, apply (6) on $[S_i,S_{i+1})$ with source $y_i$ and denote the three sums by $U_i,W_i,D_i$.

The last step of each interval adds a leaf at $y_i$. A unit flow from this leaf to the root first crosses the new edge, so
$$
\rho_{S_{i+1}}(y_{i+1})=\rho_{S_i}(y_i)-D_i+1 .
$$
Since $\rho_{S_1}(y_1)=1$, we obtain
$$
\sum_{i=1}^{m-1}D_i=m-\rho_\tau(y_m)\le m. \tag{7}
$$
Every visited vertex is in $[-m,m]^d$ through $\tau$. By (4),
$$
\sum_{i=1}^{m-1}W_i\le C'_d m^d\log(2m).
$$
Choose $B$ large enough that $\beta\ge B F_d(m)$ implies $\beta\ge8m/\epsilon$ and $C'_d m^d\log(2m)\le m W_0\beta^2/8$. If also
$$
\sum_{j<\tau}\mathbf 1_{\{X_j=0\}}\le A_0\beta m/8, \tag{8}
$$
each of the three bounds in (6) can fail on at most $m/8$ intervals. Thus at least $m-1-3m/8\ge m/2$ intervals are restricted.

To bound the probability, fix a deterministic self-avoiding candidate path and any subset of its last $m-1$ links. Require that the path be realized as specified, with restricted discoveries on the subset. At the first visit to each successive vertex, the completed prefix and all its counts are measurable. If it is reached too late or the prescribed next vertex is already visited, the extension fails. Otherwise Section 4 bounds the conditional probability by $\epsilon$ for a selected link and we use one for other links. Induction bounds the probability by $\epsilon$ to the number of selected links. This procedure never conditions on the future identity of a deepest vertex.

There are at most $(2d)^m$ paths and at most $2^m$ subsets per path. A union bound gives
$$
\mathbb P_\beta(H_\tau=m\ \text{and (8) holds})
\le (4d\sqrt{\epsilon})^m=2^{-m}. \tag{9}
$$

## 6. Occupation up to the depth cutoff

We show that the failure probability of (8) is at most $C e^{-cm}$ when $\beta\ge m$ and $n\le a\beta m^{d+1}$ for sufficiently small $a=a(d)>0$. We use the potential and first-crossing correction of [BP, Section 8]. The extra step here is a stopped exponential estimate.

Put $h=A_0/8$. We may work with $m$ sufficiently large in terms of $d$, increasing $C$ for bounded $m$. Define
$$
M=\lfloor h\beta m\rfloor,\qquad
L_t(x)=\sum_{j=1}^{t-1}\mathbf 1_{\{X_j=x\}},\qquad
\sigma=\tau\wedge\inf\{t\ge1:\max_x L_t(x)\ge M\}.
$$
In this section take $M\ge h\beta m/2\ge1$. The time-zero departure is omitted. If (8) fails then some $x\in[-m,m]^d$ has $L_\sigma(x)=M$, since a single departure increments just one count by one.

Fix such a candidate site $x$ deterministically. For an integer $l\ge1$, let $P$ be the simple random walk kernel, $Q=(I+P)/2$ and
$$
g=\sum_{u=0}^{l^2-1} Q^u(x,\cdot),\qquad f=-g,\qquad \nu=Q^{l^2}(x,\cdot).
$$
By symmetry and telescoping, $(P-I)f=2(\mathbf 1_{\{x\}}-\nu)$. Lemma 8.1 of [BP] gives
$$
\|\nu\|_\infty\le C_d l^{-d},\qquad
\sum_{e}|\nabla_e f|\le C_d l, \tag{10}
$$
where each undirected edge is counted once. Also $|\nabla_e f|\le4d$. Indeed $g$ has finite support, is nonnegative, and its lattice Laplacian in the sign convention of Section 2 is $4d(\mathbf 1_{\{x\}}-\nu)$. Summation over an upper level set strictly separating the endpoints bounds the total outgoing current by $4d$. Finally the oscillation of $f$ is bounded by the sum in (10).

For $j\ge1$ let $\eta_{j+1}$ indicate a first crossing and put
$$
Z_j=[1+(\beta-1)\eta_{j+1}]\,[f(X_{j+1})-f(X_j)],\qquad
a_j=\mathbb E[Z_j\mid\mathcal F_j].
$$
As in [BP, (23)], multiplication by $\beta$ on first crossings equalizes all coefficients, giving
$$
a_j=\frac{4d}{b_j}\big(\mathbf 1_{\{X_j=x\}}-\nu(X_j)\big).
$$
Since $1\le b_j\le2d$, on $L_\sigma(x)=M$ we obtain
$$
\sum_{j=1}^{\sigma-1}a_j\ge2M-C_d n l^{-d}. \tag{11}
$$
Over the same indices, pathwise,
$$
\sum_j Z_j\le C_d\beta l,\qquad
\sum_j Z_j^2\le C_d(\beta^2+2M)l\le C'_d\beta^2 l. \tag{12}
$$
For the first bound telescope the unweighted increments and use (10) on distinct first crossings. For the second, each edge occurs once at most with multiplier $\beta$ and at most $2M$ other times by the two departure counts. Use $\sum_e|\nabla_e f|^2\le 4d\sum_e|\nabla_e f|$ and $M\le\beta m\le\beta^2$.

Set $\lambda=1/(8d\beta)$. Since $|\lambda Z_j|\le1/2$ and $\exp(-u-u^2)\le1-u$ for $|u|\le1/2$ (differentiate $\log(1-u)+u+u^2$), we have
$$
\mathbb E[\exp(\lambda a_j-\lambda Z_j-\lambda^2 Z_j^2)\mid\mathcal F_j]
\le e^{\lambda a_j}(1-\lambda a_j)\le1.
$$
The product up to $\sigma-1$ has expectation at most one by conditioning, as $\sigma\le n$ and $\{j<\sigma\}\in\mathcal F_j$. By (11) and (12), on $L_\sigma(x)=M$ its logarithm is at least
$$
\frac{h m}{8d}-C''_d\big(l+n/(\beta l^d)\big).
$$
Take $l=\lceil\delta m\rceil$ with $\delta>0$ small enough that $2C''_d\delta\le h/(32d)$. For $m\ge1/\delta$ we have $l\le2\delta m$. Choose $a>0$ so that $C''_d a/\delta^d\le h/(32d)$. The logarithm is then at least $h m/(16d)$. Markov's inequality and a union bound over $(2m+1)^d$ candidates prove the asserted exponential estimate, absorbing the polynomial into the constants. Combining with (9) proves (1), since $H_\tau=m$ exactly when $H_n\ge m$.

## 7. From depth to expected volume

Let $s=(n/\beta)^{1/(d+1)}$. For $s<1$ the general upper bound of [BP, Proposition 7.1] suffices. For $s\ge1$ choose $K\ge\max\{8,a^{-1/(d+1)}\}$ and $m=\lceil Ks\rceil$. Then $n\le a\beta m^{d+1}$ and $m\le 2Ks$.

For $d=2$ we have $F_d(m)\le C m$, and $n\le c_0 T_d(\beta)$ gives $s\le c_0^{1/3}\beta$. For $d\ge3$ put $q=(d-1)/2\ge1$. In the same time window
$$
s\le c_0^{1/(d+1)}\beta^{1/q}[\log(2\beta)]^{-1/(2q)} .
$$
For $c_0\le1$ this implies $\log(2m)\le C_d\log(2\beta)$ with $K$ already fixed. Thus $F_d(m)\le C_d m^q\sqrt{\log(2m)}\le C'_d c_0^{q/(d+1)}\beta$. In both cases choosing $c_0$ sufficiently small ensures $\beta\ge B F_d(m)$.

On $H_n<m$ the volume is at most $(2m+1)^d$. For the exceptional event we need an estimate uniform even for very large $\beta$. After the initial step the conditional probability of a fresh edge is at most $2d/\beta$. Thus for $J=\sum_{j=1}^{n-1}\eta_{j+1}$, expanding the square and conditioning at the later index yields
$$
\mathbb E J^2\le 2dn/\beta+(2dn/\beta)^2,\qquad |R_n|\le 2+J .
$$
Using Cauchy-Schwarz and (1),
$$
\mathbb E|R_n|\le(2m+1)^d+C_d(1+n/\beta)e^{-cm/2}
\le C'_d(1+s^d).
$$
This proves (2). The restrictions on $\beta$ arise separately from the possible voltage at the current source in Section 4 and the total cost in (4). Neither estimate justifies extending (1) to arbitrarily large $m$ at fixed $\beta$.

## Reference

[BP] Ahmed Bou-Rabee and Yuval Peres, [Once-reinforced random walk on $\mathbb Z^d$ has range exponent at least $d/(d+1)$](https://arxiv.org/pdf/2610.00090v1), 2026. The only external estimate needed in the depth proof is Lemma 8.1. The lower bound, the comparison with Proposition 7.1 and the source of the occupation method are indicated above.
