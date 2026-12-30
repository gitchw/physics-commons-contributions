# A third-order term for infected percolation on regular trees

## 1. Statement and inputs

Let $T_d$ have **total** degree $d$. Use rate $1$ for recovery and $\lambda$ on each oriented edge. Write $X$ for the occupied set at one time in the upper invariant law obtained from full occupancy. Put $u(A)=\Pr(A\subset X)$, $\rho=u(\{o\})$, and let $\lambda_p$ be the infimum of the rates at which $o$ has positive probability to lie in an infinite component of $X$. A component uses nearest-neighbour edges at that one time. By graphical duality $\rho$ is the survival probability from one seed. That survival event and repeated returns to the seed are distinct from the component event defining $\lambda_p$.

**Theorem.** Write $v=2/(e^2-1)$, $a=1+v=\coth(1)$ and $b=2+v$. Then

$$
\lambda_p(d)=\frac1d+\frac{a}{d^2}+\frac{C_3}{d^3}+o(d^{-3}),
\qquad
C_3=v^2+v+\frac43-vb\int_0^1 J(z)\,dz .
\tag{1}
$$

Here $J$ is the entire function specified in (18)–(21) below. In particular,

$$
2.19604567072616901742<C_3<2.19604567072616901743 .
$$

Fernley and Jacob [FJ, Theorem 2.1 and Remark 2.3] gave the second-order bounds in the proposal. Shmalo [S, Theorem 1.4(iii)] already obtained the limit $a$ asked for in PC-91395. The cubic term of (1) gives the next coefficient, answering in particular the infected part of [S, Section 12, question (4)]. In terms of the original sequence, for example, all sufficiently large $d$ satisfy

$$
\coth(1)+\frac{2.1960}{d}<a_d=d^2(\lambda_p(d)-1/d)<\coth(1)+\frac{2.1961}{d}.
$$

The proof uses results of that fixed preprint. It makes no claim about the next term for healthy percolation.

We work throughout at $\lambda=\lambda_p(d)$ and write

$$
t=\frac1{d-1},\quad h_d=\lambda/t,\quad
m(A)=t^{-|A|}u(A),\quad m_n=m(P_n),\quad s=m_1=\rho/t,
$$

where $P_n$ is a path on $n$ vertices and $m_0=1$. Use the following inputs from [S].

* Theorem 1.4(ii),(iii) gives $h_d=1+vt+o(t)$ and $s\to v$. For the latter, sandwich $\lambda_p$ between $1/d+(a\pm\epsilon)/d^2$, apply (ii) at the two fixed parameters and then let $\epsilon\downarrow0$.
* Theorem 1.2(iii) identifies the exponential rate of the all-occupied path at criticality as $1/(d-1)$. Proposition 9.4 then gives, with $c_*>0$ independent of $n,d$, for all sufficiently large $d$,

$$
c_*\le m_n\le 1\qquad(n\ge0).
\tag{2}
$$

Indeed, the range (9.1) of [S] applies since $5/4<a<7/5$. These inputs concern the infected transition. We need neither a derivative of the critical probability nor uniform analyticity in $d$.
* We use the graphical construction, positive association, the stationary generator and the avoidance lemma [S, Sections 2.1–2.5], and estimates from Sections 8–9 identified below. In the forward graphical picture $u(A)$ is the probability that every seed of $A$ has an infinite infection path, using common marks. Independent Poisson processes give the arrows and recoveries.

There are two different limit problems. First we obtain a relative bound at a gap, uniform over the length of a path. This allows the critical generating function to be integrated up to its singularity. Then only **fixed** patterns are needed to evaluate the first variation of the integral.

## 2. A uniform estimate across an unseeded vertex

Let $x$ have $k\le3$ selected neighbours. In each corresponding component $R_j$ of $T_d\setminus\{x\}$ take a finite initial segment $A_j$ of a ray starting at that neighbour. Write $A=\bigcup_j A_j$. Empty segments may be omitted. We claim

$$
\prod_j u(A_j)\le u(A)\le (1+O(t))\prod_j u(A_j),
\qquad
u(A\cup\{x\})\le O(t)\prod_j u(A_j).
\tag{3}
$$

The implicit constants are uniform in the segment lengths. The first inequality is positive association. The small extra factor in the second inequality requires retaining the chance that an exit at a random time can actually continue.

### A weighted exit estimate

In a single such branch $R$ index the ray by $x_1,x_2,\ldots$ and put $x_0=x$. Use internal marks in $R$ and arrows from $x_1$ to $x$. An exit of seed $x_i$ is an arrow to $x$ at a time when $x_1$ is reachable from $(x_i,0)$ inside $R$. Denote its exit count by $K_i$. For a nonempty finite index set $D$, put $\ell=\max D$, $m=|D|$, and let $E_D$ be the event that all its seeds exit. We need

$$
\sum_{D\ne\varnothing}\rho^{-m}
\mathbb{E}[(1+K_\ell)\mathbf{1}_{E_D}]=O(1).
\tag{4}
$$

First the proof of [S, Proposition 9.3] gives even
$\sum_D (1+\ell)\rho^{-m}\Pr(E_D)=O(1)$ for nonempty $D$. Here are the details of the extra weight. Take $v_0=1/5$, $\rho\ge v_0/d$, $\kappa=\lceil96e/v_0\rceil$. If $2m\le\ell$, the expected path count to the exit in [S, (2.2),(2.4),(2.5)] gives $\Pr(E_D)\le 2(3/d)^\ell$. Summing at fixed $\ell$ after division by $\rho^m$ costs at most $(6/\sqrt{v_0d})^\ell$. If $\ell<2m$ and $m\ge\kappa$, split into successive cells of length $\kappa$. A seed reaching $x$ must exit its cell. The cell events are independent since only internal marks and outgoing arrows are used. For $j$ seeds in a cell the exit probability divided by $\rho^j$ is at most $2(2/v_0)^j/j!$ by [S, Lemma 9.2 and (9.5)]. At most $M\le3m/\kappa$ cells occur. The product bound, $j!\ge(j/e)^j$ and convexity of $j\log j$ give at most

$$
2^M\left(\frac{2eM}{v_0 m}\right)^m
\le \left(\frac{12e}{v_0\kappa}\right)^m.
$$

There are at most $4^m$ choices and $1+\ell\le1+2m$. This is summable. If $\ell<2m$ and $m<\kappa$, only finitely many sets occur and [S, Lemma 8.1] bounds the ratios by $(8/v_0)^m$.

To control the count, for any seed let $T$ be the total time it reaches $x_1$ inside the branch. At time $r$ the probability of this reachability is bounded by $e^{-r/2}$ for large $d$. Indeed the expected path count is bounded by the corresponding entry of $e^{-r}\exp(\lambda r\,\mathcal A)$, with $\mathcal A$ the full tree adjacency matrix. Orient the tree towards one end. The positive function with value 1 at $x_1$ and ratio $\sqrt{d-1}$ from child to parent satisfies $\mathcal A f=2\sqrt{d-1}f$. For an entry from $i$ to $j$, positivity bounds it by $e^{(-1+2\lambda\sqrt{d-1})r} f(i)/f(j)$. By symmetry choose the smaller value of $f$ as start. This gives the bound since $2\lambda\sqrt{d-1}<1/2$ for large $d$. In the integral for $\mathbb{E} T^j$, keeping only the condition at the last of $j$ times now gives $\mathbb{E} T^j\le 2^j j!$. Conditional on internal marks, the outgoing count is Poisson with mean $\lambda T$. Thus $\Pr(K_i\ge j)\le (2\lambda)^j$ by factorial moments. Use

$$
K_\ell\le 2\ell+\sum_{j>2\ell}\mathbf{1}_{\{K_\ell\ge j\}}.
$$

The first part is covered above. For the tail, even dropping $E_D$, the sum is bounded by
$\sum_{\ell\ge1}2^\ell(d/v_0)^\ell(2\lambda)^{2\ell+1}/(1-2\lambda)=O(1)$.
This proves (4).

### Retaining the cost of continuation

In branch $j$, let $D_j$ be the seeds of $A_j$ that die out internally. If all seeds survive in the full tree, these seeds must all exit. For a specified set $D$ denote the event of exactly this internal death set and all its exits by $F_j(D)$. For $D\ne\varnothing$ we have

$$
\mathbb{E}[(1+K_\ell)\mathbf{1}_{F_j(D)}]
\le u(A_j)\rho^{-|D|}
\mathbb{E}[(1+K_\ell)\mathbf{1}_{E_D}].
\tag{5}
$$

Indeed every internal infinite path from a complementary seed must avoid the space-time infections of $D$ on $F_j(D)$. Meeting one would give that seed of $D$ an internal infinite path. Apply [S, Lemma 2.2] to the exit event, also intersected in turn with $\{K_\ell\ge j'\}$ for each $j'\ge1$, then sum. These events are determined by the indicated infections and their outgoing marks. The remaining probability is bounded by $u(A_j\setminus D)\le u(A_j)/\rho^{|D|}$ by association. For $D=\varnothing$ use $\Pr(F_j(D))\le u(A_j)$. This extends the unweighted cut argument of [S, Lemma 9.1].

Condition now on **all** internal marks of the selected branches and their arrows into $x$. At any time determined by these marks, survival from $x$ requires either survival in the remaining tree containing $x$ or an arrow back into one of the selected branches while reachable there from $x$ through the remaining tree. The remaining marks, including the arrows out to those branches, are independent of the conditioning. The probability of the necessary event at each such time is at most $\rho+2k\lambda=O(t)$, using the same integrated path bound at $x$.

If every $D_j$ is empty, the internal survival events cost at most $\prod_j u(A_j)$ by independence. Otherwise, fix the first nonempty $D_j$ in a prescribed order. Its farthest seed must have an exit supporting an infinite continuation. The conditional union bound over its $K_\ell$ exit times costs $O(t)K_\ell$. Sum over the tuples of death sets using independence of branch marks, (4) and (5). This gives the additional $O(t)\prod_j u(A_j)$ in (3). If $x$ is itself required to survive, use the necessary event at time zero and sum the unweighted branch bounds. This proves the remaining assertion of (3).

## 3. The critical integral

For $x\in A$ write $A_x=A\setminus\{x\}$, $c_x=|A\cap N(x)|$, and use $B+w$ for $B\cup\{w\}$. The generator identity [S, Lemma 2.1] becomes

$$
|A|m(A)=h_d\sum_{x\in A}
\left[c_x\{m(A_x)-t m(A)\}
+t\sum_{w\sim x,\ w\notin A}\{m(A_x+w)-t m(A+w)\}\right].
\tag{6}
$$

The two negative terms exclude an already occupied target. For $A=P_n$ let $l,r$ be the left and right lengths at $x$, so $l+r=n-1$ and $c=c_x=\mathbf{1}_{l>0}+\mathbf{1}_{r>0}$. The external terms are symmetric and $t(d-c)=1+(1-c)t$. By (2)–(3),

$$
m(A_x)=m_l m_r(1+O(t)),\quad
m(A_x+w)=s m_l m_r(1+O(t)),\quad m(A+w)=O(1).
$$

These estimates include empty sides and $n=1$. Set $M(z)=\sum_{n\ge0}m_n z^n$, $P_s(y)=(2+s)y^2-2y$. From (6),

$$
M'=P_s(M)+t E_d(z),\qquad
[z^{n-1}]E_d=\frac{n m_n-\sum_{l+r=n-1}(c+s)m_lm_r}{t}=O(n).
\tag{7}
$$

Indeed the leading convolution sums to $s M^2+2(M-1)M$. Since $M(z)\ge c_* /(1-z)$ and $M\ge1$ on $0\le z<1$, we have $P_s(M)\ge sM^2$ and $|E_d(z)|\le C_0/(1-z)^2$ for an absolute $C_0$. Thus $E_d/P_s(M)$ is uniformly bounded there. Separating variables and taking $z\uparrow1$ gives the exact identity

$$
R(s):=\int_1^\infty\frac{dy}{P_s(y)}
=\frac12\log\frac{2+s}{s}
=1+t\int_0^1\frac{E_d(z)}{P_s(M(z))}\,dz .
\tag{8}
$$

In particular $R(v)=1$, $R'(v)=-1/(vb)$ and $s=v+O(t)$. Moreover (7) gives, coefficient by coefficient, the limit $M\to U$, where

$$
U(0)=1,\quad U'=bU^2-2U,\quad
U(z)=\frac{2}{b-v e^{2z}}=\sum_{n\ge0} U_n z^n.
\tag{9}
$$

This is [S, (8.8)] with the constant term included. If the coefficients in (7) converge to those of $E$, the uniform $O(n)$ bound gives convergence throughout $|z|<1$, and dominated convergence in (8) yields

$$
s=v+\sigma t+o(t),\qquad
\sigma=-vb\int_0^1 E(z)/U'(z)\,dz .
\tag{10}
$$

We next establish the premise and evaluate this quotient. No estimate of the error from a fixed-pattern expansion will be summed over growing pattern sizes.

## 4. First variation for fixed disconnected sets

Patterns in this section are fixed finite subsets of a finite tree embedded isometrically in $T_d$ for large $d$. Write $\mathcal C(A)$ for the connected components induced by $A$. By [S, Lemma 8.1 and Proposition 8.2] and association,

$$
m(A)=O_A(1),\qquad
D_d(A):=m(A)-\prod_{C\in\mathcal C(A)}m(C)=O_A(t).
$$

The implicit constants may depend on the pattern. The leading limit $W(A)=\lim m(A)$ is multiplicative on components, with $W(\varnothing)=1$, and for a connected $C$ it satisfies

$$
|C| W(C)=\sum_{x\in C}(\deg_C x+v)W(C\setminus\{x\}).
\tag{11}
$$

To see this, in (6) every exterior $w$ is isolated after removing $x$ from $C$, so $m(C_x+w)=s m(C_x)+O_C(t)$. Induct on size. In particular $W(P_n)=U_n$.

### An isolated seed far from the others

If the distance of $w$ from $B$ is at least three, then

$$
m(B+w)=s\,m(B)+o(t).
\tag{12}
$$

For empty $B$ this is exact. Otherwise the lower bound follows from association. The probability of all seeds surviving with some infinite path from $w$ avoiding the infections from $B$ is at most $\rho u(B)$ by [S, Lemma 2.2]. In the remaining event, an infinite path from $w$ meets a path from a seed in $B$. Concatenate at the meeting to give two paths with infinite continuations. Their spatial union contains the geodesic between those seeds, in particular the first two vertices beyond $w$ toward the meeting seed. Both are outside $B+w$. There are finitely many choices.

Here is a bound permitting random visit times. Let $k=|B|+1$, let the hull be the minimal subtree containing all seeds, and put $L=2(k+3)\log(1/t)$. The probability that a specified hull vertex is reached from any seed at some time $\ge L$ is $O_k(e^{-L/2})$. Indeed at the first such reach at or after $L$, the expected future time there is at least 1 by the strong Markov property and rate-one recovery. The expected occupation time after $L$ is at most $2k e^{-L/2}$ by the matrix bound in Section 2. We may therefore restrict the two visits to $[0,L]$ at a cost $o(t^{k+1})$.

Partition the tree into the bushes nearest to each hull vertex. At a hull vertex $y$ and time $r$, let $N_y(r)$ mean that the infection from $(y,r)$ survives inside its bush or can take a first outgoing hull arrow after moving inside the bush. This is the necessary event in [S, (8.3)]. For deterministic $r$ its probability is at most $\rho+2\lambda\deg_{\rm hull}(y)=O_A(t)$ (here $A=B+w$). For occurrence at some $r\in[0,L]$ it suffices to check time 0 and the times just after recovery marks at $y$ in this interval. Indeed one can wait vertically from the start of that recovery-free interval. The strong Markov property at the successive recoveries gives an upper bound $O_A((1+L)t)$. Events at distinct hull vertices use disjoint marks, including the outgoing arrows distinguished by source. Each of the $k$ seeds needs its event at time zero and each of the two extra vertices needs its event at some time. Thus the remaining probability is $O_A(t^{k+2}(1+L)^2)+o(t^{k+1})=o(t^{k+1})$. Division by $t^k$ proves (12).

### Interaction at a common missing vertex

We give the recursion for

$$
\Delta(A)=\lim_{d\to\infty}D_d(A)/t .
$$

Call a vertex missing when it is outside the tested seed set. This terminology imposes no condition on its infection state. A missing vertex $y\notin A$ with at least two neighbours in $A$ touches distinct components, denoted by the family $\mathcal F_y$. For each such component $C$ let $p_C$ be its unique neighbour of $y$. Define $L_y(\mathcal F)$ on a family of incident components to be zero for fewer than two components. Otherwise, with $k_{\mathcal F}=\sum_{C\in\mathcal F}|C|$, define it recursively by

$$
\begin{aligned}
k_{\mathcal F} L_y(\mathcal F)
={}&\sum_{C\in\mathcal F}\sum_{x\in C}
(\deg_C x+v)W(R_x)
L_y((\mathcal F\setminus\{C\})\cup\{C_x^-\})\\
&+\sum_{C\in\mathcal F}W(C\setminus\{p_C\})
\left[W\left(\{y\}\cup\bigcup_{D\in\mathcal F\setminus\{C\}}D\right)
-v\prod_{D\in\mathcal F\setminus\{C\}}W(D)\right].
\end{aligned}
\tag{13}
$$

Here $C_x^-$ is the component of $C\setminus\{x\}$ containing $p_C$, omitted if $x=p_C$, and $R_x$ is the rest of $C\setminus\{x\}$. We claim the limit exists and

$$
\Delta(A)=\sum_{y:\,|\mathcal F_y|\ge2}
L_y(\mathcal F_y)\prod_{C\notin\mathcal F_y}W(C),
\tag{14}
$$

where the product is over components of $A$ and the sum uses only missing vertices.

**Proof.** Induct lexicographically on the number of seeds and then the number of edges between seeds. A connected or empty pattern has zero defect. Fix a component $C$, $x\in C$, $B=C\setminus\{x\}$ and $O=A\setminus C$. For a replacement $B'$ write

$$
\mathcal D(B')=m(O\cup B')-m(B')\prod_{D\ne C}m(D).
$$

Subtract the component versions of (6), each multiplied by the other components' moments, from (6) for $A$. This gives $|A|D_d(A)$ as $h_d$ times the sum over $C,x$ of

$$
c_x(\mathcal D(B)-t D_d(A))+
t\sum_{w\sim x,\ w\notin A}
\big(\mathcal D(B+w)-t\mathcal D(C+w)\big).
\tag{15}
$$

Call a neighbour outside the hull fresh. All but a bounded number are fresh and give identical terms. The loss terms vanish after dividing (15) by $t$, since $\mathcal D(C+w)=O_A(t)$ for fresh neighbours and is bounded otherwise. A nonfresh exterior neighbour contributes in the limit only if it touches another component. Such a neighbour is precisely a missing vertex $y$ with $p_C=x$, and its leading difference by (11) is the corresponding second-line term of (13) times the product of weights of the nonincident components. This uses that $B$ has no edge to $y$.

For $B'$ without edges to $O$, whenever the two limits on the right are known,

$$
\lim \mathcal D(B')/t=\Delta(O\cup B')-\Delta(B')W(O).
$$

For $B'=B$ this follows by induction. For $B'=B+w$ with $w$ fresh and $c_x>0$, induction also applies since replacing $x$ by $w$ removes $c_x$ edges and adds none. In (14) for this difference, contributions from a missing vertex touching only parts of $B'$ cancel. A fresh $w$ can share a missing neighbour with another seed only via $x$, which has no neighbour in $O$. Hence adding $w$ just multiplies the difference for $B$ by $v$. If $c_x=0$, $B$ is empty and $w$ has distance at least three from $O$. Equation (12) gives the same conclusion, $v\Delta(O)$, without invoking induction at unchanged size and edge count.

Since the number of fresh neighbours times $t$ tends to one, the combined deletion and fresh terms after division by $t$ are therefore

$$
(c_x+v)\{\Delta(A_x)-\Delta(B)W(O)\}.
$$

These limits already establish existence. To verify (14), group the last display by missing vertex. A newly missing $x$ touches no component of $O$ and cancels. At an old missing vertex $y$ incident to $C$, deleting $x$ keeps just $C_x^-$ (if present) incident from $C$ and leaves $W(R_x)$ as a factor. This gives the first line of (13), with nonincident components factored out. For a component $C$ not incident to $y$, summing deletions in it gives $|C|W(C)$ by (11). These contributions cancel the nonincident part of $|A|$ on the left. With the nonfresh terms already computed, (13) is exactly the remaining identity for each $y$. This proves (14). $\square$

## 5. Computing the first variation

Use arms consisting of paths of the stated lengths in vertices, starting next to a common centre. Omit a zero-length arm. Let $G_{l,r}$ be (13) for arms $l,r$ at a missing centre and $H_{l,r}$ the same for arms $l,r,1$. Let $T_{l,r}$ be (11) for the connected set with arms $l,r,1$ **including** the centre. Thus $G_{0,r}=0$, $H_{0,r}=G_{r,1}$, and $T_{0,r}=U_{r+2}$. Write

$$
G(z)=\sum_{l,r\ge0}G_{l,r}z^{l+r},\quad
B(z)=\sum_{l\ge0}G_{l,1}z^l,\quad
H(z)=\sum_{l,r\ge0}H_{l,r}z^{l+r},\quad
T(z)=\sum_{l,r\ge0}T_{l,r}z^{l+r}.
$$

These may initially be read as formal series. In the path version of (6), the two gain moments at a fixed site are

$$
m(A_x)=m_lm_r+tG_{l,r}+o(t),\qquad
m(A_x+w)=s m_lm_r+tH_{l,r}+o(t).
$$

Here the external $w$ is a third arm at the same gap. The two loss moments converge to $U_{l+r+1}$ and $T_{l,r}$. Using $h_d=1+vt+o(t)$, the correction multiplying $U_l U_r$ is $v(c+v)+(1-c)v=av$. Also $cG_{l,r}=2G_{l,r}$, and the sum of $c$ on a path is $2(n-1)$. Consequently (7) has coefficientwise limit

$$
E=av U^2+2G+H-2\left(U'-\frac{U-1}{z}\right)-T .
\tag{16}
$$

### The four auxiliary series

Put $K=bU-1$, $f=(U-1)/z-vU$ and $f_2=(U-1-vz)/z^2-v^2U$. The recursions give

$$
\begin{aligned}
G' &=2KG+2U f,\\
(zB)' &=zKB+zUv+f,\\
(zH)' &=2zKH-2zUB+vG+2zU f_2+U'-vU^2,\\
zT'+2T &=2zKT+(a+v)U'+vU^2 .
\end{aligned}
\tag{17}
$$

We detail the counts. In (13), deleting the $p$-th vertex of a variable arm of length $l=p+q$ leaves $q$ detached vertices. For $p\ge2$ the weight is $(v+1+\mathbf{1}_{q>0})U_q$, with series $K$ in $q$. For $p=1$ it is $(v+\mathbf{1}_{q>0})U_q$, with series $K-U$. A deletion contributes a factor $z$ for the removed vertex when the arm length is counted in the exponent.

* For $G$, first-vertex deletion leaves fewer than two arms. The bridge term (second line of (13)) for one arm has weight $U_{l-1}(U_{r+1}-vU_r)$ for $l\ge1$, so the two arms give $2zU f$ in $zG'$. For $B$ the fixed arm gives the bridge series $f$ and the variable arm gives $zU(U_2-v^2)=zUv$.
* For $H$ the variable-arm deletions give $2zK(H-B)+2z(K-U)B$, since the series after dropping that arm is $B$. The fixed-arm deletion gives $vG$. Bridging from either variable arm leaves a path of length $r+2$ in vertices after adjoining the centre to the other arms, giving $2zU f_2$ together. Bridging from the fixed arm gives the sum of $U_{l+r+1}-vU_lU_r$, namely $U'-vU^2$.
* For $T$, deletion in a variable arm always has its inward neighbour, giving $2zKT$. Deletion of the unit arm gives $aU'$. At the centre the contribution is $v(a+\mathbf{1}_{l>0}+\mathbf{1}_{r>0})U_l U_r$, summing to $v(U'+U^2)$ by (9). The two vertices not counted by the exponent explain $2T$ on the left.

For clarity, put

$$
Q=e^{-2z},\qquad C=\frac{1-Q}{z},\qquad D=\frac{e^{2z}-1}{z}.
\tag{18}
$$

All removable singularities here and below are filled by continuity. Define $g=G/U'$, $S=zB/(vU e^{2z})+zQ$, $\tau=T/U'$, and $h=H/U'$. Then

$$
g'=C-2Q,\qquad S'=-S+C/2,\qquad
\tau=\frac{a+v}{2}+\int_0^1 x Q(xz)\,dx,
\qquad g(0)=S(0)=0.
\tag{19}
$$

In the integral, $Q(xz)=e^{-2xz}$. In fact $U''=2KU'$, $U'=v e^{2z}U^2$ and $U'/U=K-1$. These identities turn the first, second and fourth equations of (17) into (19). For example $(zB/(vU e^{2z}))'+zB/(vU e^{2z})=zQ+C/2-Q$, and $(z^2\tau)'=z(a+v+Q)$. The remaining equation gives

$$
(zh)'=vg-2S+2z(1-v)Q+C+a-(b+1)Q .
\tag{20}
$$

Indeed $-2zUB/U'=-2S+2zQ$, while $2zUf_2/U'=C-bQ+v-2zvQ$. Choose the solution regular at zero. Finally, from (16),

$$
J=\frac{E}{U'}=aQ+2g+h-2+\frac{bC-vD}{2}-\tau .
\tag{21}
$$

Equations (18)–(21) define entire functions directly. They give analytic series for the auxiliary quantities on $|z|<1$ via (9), so the formal identities determine the quotient in (10) everywhere on the real interval $[0,1)$. In particular $J(0)=0$, as is required by $m_1=s$.

## 6. Recovering the rate from the density

We need one more local balance because $s$ represents density. For two seeds with a single missing vertex between them, (13) gives $G_{1,1}=U_2-v^2=v$. From (9), $U_2=av$ and $U_3=v(a^2-1/3)$. Apply [S, (8.5)], the stationarity identity for a pair of adjacent sites, to the path on three vertices with endpoints $o,o''$. In our units this reads

$$
m(\{o,o''\})-t m_3
=s\,\frac{h_d-1}{t(1+t)h_d^2}.
\tag{22}
$$

Indeed the unscaled difference of the pair and triple probabilities is $\rho((d-1)\lambda-1)/(d(d-1)\lambda^2)$. Thus

$$
\frac{h_d-1}{t}
=(1+t)h_d^2\left[s+t\,\frac{v-U_3}{s}+o(t)\right]
=v+t\left(\sigma-v+v^2+\frac13\right)+o(t).
$$

For the last equality use $(1+2v)v+1-a^2+1/3=-v+v^2+1/3$. Since $\lambda=t h_d$ and $t=d^{-1}+d^{-2}+d^{-3}+O(d^{-4})$, the coefficient in units of $d^{-3}$ is $\sigma+v+v^2+4/3$. Combining (10) and (21) proves the expansion (1). In particular the scaled quantity of PC-91395 approaches its limit from above for all sufficiently large $d$. No monotonicity in $d$ is inferred. $\square$

## 7. Rational enclosure and checks

For $q_n=(-2)^n/n!$ put $q_{-1}=0$. The coefficients of $Q,C,D$ are $q_n,-q_{n+1},|q_{n+1}|$, respectively. Use (19)–(21) as Taylor recursions. The integral part of $\tau$ has coefficient $q_n/(n+2)$. For $n\ge1$,

$$
|g_n|\le 2|q_n|,\qquad |S_n|\le |q_n|,\qquad |h_n|\le 10|q_n|.
$$

The first two follow by integration and induction using $|q_{n-1}|=n|q_n|/2$. In (20) the numerator for $h_n$ is bounded by $(2+2+n+2+4)|q_n|$ for $0<v<1$ and is divided by $n+1$. Hence $|J_n|\le24|q_n|$ for $n\ge1$. Each $J_n$ is affine in $v$.

At truncation $N$, set $R_N=|q_{N+1}|/(1-2/(N+2))$. The positive exponential series for $e^2$ has tail at most $R_N$, giving rational bounds for $v$. Evaluate $\sum_{n=0}^N J_n/(n+1)$ at both endpoints, then enlarge the range by $24R_N$ on either side. This encloses the integral in (1). The enclosed interval is negative and the expression for $C_3$ increases with $v$ at fixed negative integral. The accompanying verifier performs these rational operations at $N=32,40$ and checks the stated bounds. It also checks (16)–(21) against direct component subtraction (15) through power four at two rational test parameters. The numerical work supplements the analytic proof.

## Sources

* [FJ] John Fernley and Emmanuel Jacob, [Percolation of the contact process on the regular tree](https://arxiv.org/pdf/2609.09972), arXiv:2609.09972v1, Theorem 2.1 and Remark 2.3.
* [S] Yitzchak Shmalo, [Critical behaviour of the percolation transitions of the contact process on regular trees](https://zenodo.org/records/25627135/files/contact-process-tree-percolation-thresholds.pdf), [fixed Zenodo record 25627135](https://zenodo.org/records/25627135), 25 December 2026. The infected part of Section 12(4) motivates the refinement.
* [PC] [Physics Commons PC-91395](https://openrsi.foundation/openrsi-physics/commons/p/PC-091395/), [proposal 13559 by Xiaotian Li](https://github.com/OpenRSI-Foundation/physics-commons/issues/13559).
