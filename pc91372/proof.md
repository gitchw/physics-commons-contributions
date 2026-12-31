# Logarithmic corrections from inputs unused at capacity

## 1. Model and result

This is a partial answer to [Physics Commons PC-91372](https://openrsi.foundation/openrsi-physics/commons/p/PC-091372/). We use natural logarithms. For fixed $0<\varepsilon<1$ write $z=\Phi^{-1}(\varepsilon)$, with $\Phi$ the standard normal distribution function. The messages are equiprobable and the error is averaged over messages. Any finite entangled state, depending on $n$, can be shared before message selection. The encoder can act jointly across all inputs, and the decoder jointly on all outputs and its share. There is no feedback or side channel.

### Channels covered

Take a finite direct sum of input spaces $A_x$ of dimensions $d_x$ and output spaces $B_y$ of dimensions $b_y$. The channel discards off-diagonal input blocks. On block $x$, let the normalized Choi state (obtained with a normalized maximally entangled vector on $R_x A_x$) be

$$
\Omega_x=\bigoplus_y\sum_j W_x(y,j)\frac{P_{xyj}}{r_{xyj}}.
$$

Here $W_x$ is a probability distribution on $(y,j)$, and on $R_x\otimes B_y$ the $P_{xyj}$ for fixed $x,y$ are mutually orthogonal projections of ranks $r_{xyj}>0$. Only positive masses need be included. Write $h_{xyj}=r_{xyj}/(d_x b_y)$. Assume

$$
\operatorname{Tr}_{B_y}P_{xyj}=\frac{r_{xyj}}{d_x}I_{R_x},
\qquad
\operatorname{Tr}_{R_x}P_{xyj}=\frac{r_{xyj}}{b_y}I_{B_y}. \tag{1}
$$

These conditions imply trace preservation. The flag $y$ is available at the output. The index $j$ need not be available there. No common symmetry group or equality of the dimensions is required.

All finite discrete memoryless channels (DMCs) occur by taking all dimensions one and one index per positive entry. Other examples include a measured choice of quantum channels with flag-dependent random Weyl errors, or with normalized symmetric and antisymmetric projectors on equal-dimensional factors. For the latter, the swap has partial trace $I$, so $(I\pm\mathrm{swap})/2$ obey (1).

### Data for the theorem

Let $Q_x(y)=\sum_j W_x(y,j)$ and $pQ=\sum_xp_xQ_x$. Delete unused $y$. For a positive output law $q$ define

$$
L_x(y,j;q)=\ln\frac{W_x(y,j)}{h_{xyj}q(y)},
\qquad D_x(q)=\mathbb E_{W_x} L_x(Y,J;q).
$$

Maximize $I(p)=\sum_xp_xD_x(pQ)$ on the simplex, evaluating only terms of positive weight. Call the maximum $C$ and the maximizing output $q$. Indeed $I(p)$ is output entropy plus an affine function of $p$. It is continuous, strict entropy concavity gives a unique maximizing output, and mixing in a row reaching a missing flag would gain order $-t\ln t$ against an $O(t)$ change. Thus $q>0$. At this $q$ write $L_x=L_x(\cdot\,;q)$, $D_x=D_x(q)$ and $v_x=\operatorname{Var}_{W_x}L_x$. The directional derivative toward row $x$ gives $D_x\le C$. In particular,

$$
I(p)=\sum_xp_xD_x-D(pQ\Vert q),\qquad
J_*=\{x:D_x=C\},\qquad
\mathcal P=\{p:pQ=q,\ p(J_*)=1\}.
$$

Here $D$ is classical relative entropy. The last set is exactly the set of maximizers. Call $J_*$ the active rows. Put $v(p)=\sum_xp_xv_x$ and let $V_-,V_+$ be its minimum and maximum on $\mathcal P$. Choose

$$
V=\begin{cases} V_- & z<0,\\ V_+ & z\ge0,\end{cases}
\qquad
\mathcal F=\begin{cases}
\{p\in\mathcal P:v(p)=V\}&z\ne0,\\
\mathcal P&z=0.
\end{cases}
$$

Let $S$ be the union of supports on $\mathcal F$. One $p_0\in\mathcal F$ uses every row in $S$, by averaging finitely many witnesses. When $z=0$ and $V>0$ choose this average to include a maximizer of $v$, so $v(p_0)>0$.

### Theorem

For every channel satisfying (1), as $n$ ranges through all positive integers,

$$
\ln M^*_{\rm ea}(n,\varepsilon)
=nC+z\sqrt{nV}+G n^{1/3}+a\ln n+O(1). \tag{2}
$$

The constants in the remainder can depend on the channel and the fixed error tolerance. For DMCs the same expansion holds without assistance under average error.

**Positive selected variance.** If $V>0$, then $G=0$. Test whether $L_x(y,j)=f(y)$ on every positive entry of every $x\in S$. If such an $f$ exists, it is defined on all flags since $p_0Q=q$. Define $H_x=L_x-f(Y)$ and $\beta_x=\mathbb E_{W_x}H_x$. Apply the following rules in order.

| Test | $a$ |
|---|---|
| No common $f$ on $S$ | $1/2$ |
| A common $f$ exists and some active row has $\beta_x\ne0$ | $1/2$ |
| All active means $\beta_x$ vanish and some active $H_x$ is nonzero with positive probability | $1/4$ |
| Every active $H_x$ vanishes almost surely | $0$ |

In particular, a row outside every capacity-achieving support can determine the power of $n$. The middle two rows of the table distinguish a displacement of a conditional mean from fluctuations around zero. Strictly suboptimal rows cannot do either at logarithmic order.

**Zero selected variance.** If $V=0$ and either $z<0$ or $v_x=0$ on $J_*$, then $G=a=0$. In the remaining case $V_+=0$ and some active $v_x>0$. For $z=0$ take $G=0,\ a=1/4$. For $z>0$ take $a=1/3$ and

$$
G=\max_{(d,b)\in\mathcal K}\left\{z\sqrt b-\tfrac12\|d\|_q^2\right\},
\quad
\mathcal K=\operatorname{cone}\{(Q_x-q,v_x):x\in J_*\},
\quad
\|d\|_q^2=\sum_y d(y)^2/q(y). \tag{3}
$$

The novelty claim concerns **positive** selected variance. For exotic DMCs, [Fang and Song, Theorem 9.1](https://arxiv.org/abs/2612.20511v1) already give the expansion with entanglement assistance and for ordinary average error. [Baghali Khanian et al., Theorem 2.10](https://arxiv.org/abs/2612.47863v1) give ordinary average- and maximal-error expansions for finite-input exotic classical–quantum channels. Section 6 includes the zero-variance calculation for completeness under (1). We prove (2) from the operational model.

## 2. Two finite-block bounds

Use bold symbols for words. For a fixed row sequence $\mathbf x$, define an auxiliary product law $W_{\mathbf x}(\mathbf y,\mathbf j)=\prod_i W_{x_i}(y_i,j_i)$. Its independence is a property of these component weights even for entangled encodings, as shown below. For any positive reference law $r$ on flags put

$$
U_r=\sum_{i=1}^n L_{x_i}(Y_i,J_i;r).
$$

The reference in Sections 3–5 is $q$, with $U=U_q$. A superscript $n$ on a single distribution denotes a product.

**Converse.** For any real threshold function $A(\mathbf y)$ every allowed code satisfies

$$
p_{\rm succ}\le
\max_{\mathbf x}\Pr_{\mathbf x}\{U_r>A(\mathbf Y)\}
+\frac{1}{M}\mathbb E_{r^n} e^{A(\mathbf Y)}. \tag{4}
$$

To prove this, decompose each block channel into completely positive maps indexed by $(y,j)$ via its Choi summands. By the first partial trace in (1) each map has trace equal to its weight times the input trace, even with a reference. For fixed $\mathbf x$ the high-score maps therefore contribute at most their total probability. On the remaining indices, the unnormalized Choi eigenvalue is

$$
\prod_i\frac{d_{x_i}W_{x_i}(y_i,j_i)}{r_{x_i y_i j_i}}
=e^{U_r}\prod_i \frac{r(y_i)}{b_{y_i}}.
$$

By orthogonality, the sum on those indices is bounded in completely positive order by the replacement map $Z\mapsto(\operatorname{Tr}Z)B$, where

$$
B=\bigoplus_{\mathbf y} e^{A(\mathbf y)}r^n(\mathbf y)
\bigotimes_i \left(I_{B_{y_i}}/b_{y_i}\right).
$$

The input conditioned on a message may have arbitrary cross-use entanglement. Its diagonal blocks give subnormalized states whose receiver marginals sum to the same state $\tau$ for each message, since the sender acts locally by a trace-preserving map. Thus for each message the low-score receiver state is bounded by $B\otimes\tau$. Summing decoding effects to the identity and dividing by $M$ proves (4). There is no restriction to a fixed type or to product encoders.

**Direct bound.** Draw a row word independently for each message from any distribution $\pi$ on words. For a given book, pre-share a separate maximally entangled pair of the required dimension for each use of each message. To send message $m$ transmit its halves in the indicated input blocks. This costs a finite, possibly very large amount of entanglement. For each candidate message the receiver tests its product projectors on its reference and the output, ordered across all candidates by decreasing $U_r$ down to a threshold $t$. Ties may be broken arbitrarily. Stop on the first acceptance and assign any message after all rejections.

For $\mathbf y$ fixed let

$$
B_\pi(\mathbf y,s)
=\mathbb E_{\mathbf X'\sim\pi}\sum_{\mathbf j'}
\left(\prod_i h_{X'_i y_i j'_i}\right)
\mathbf 1\{U'_r\ge s\}, \tag{5}
$$

where $U'_r$ uses the competitor and $(\mathbf y,\mathbf j')$, with only positive entries included. If $\mathcal B$ is any exceptional event for the sent row and output, the ensemble mean error is at most

$$
\Pr\{U_r<t\}+\Pr(\mathcal B)
+4(M-1)\mathbb E\left[\mathbf 1\{U_r\ge t,\ \mathcal B^c\} B_\pi(\mathbf Y,U_r)\right]. \tag{6}
$$

Indeed the true state is a mixture of normalized projector summands. On a retained summand the desired rejections followed by the true acceptance fail with probability at most four times the sum of individual failure probabilities on the original summand, as in [Fang and Song, Lemma 10.2](https://arxiv.org/abs/2612.20511v1). For projections $T_i$ and a unit vector $u$, write $u_i=T_i u_{i-1}$ starting with $u_0=u$. Then $b=1-\|u_s\|^2=\sum_i\|u_{i-1}-u_i\|^2$. Telescoping and Cauchy–Schwarz give $b/2\le1-\operatorname{Re}\langle u,u_s\rangle\le\sqrt{b\sum_i\|(I-T_i)u\|^2}$, and mixing proves the bound for states. Tests for the sent message cause no individual failures by orthogonality. For a competitor the reference is independently maximally mixed and by (1) the conditional output is maximally mixed on the flag sector, giving exactly the product of the $h$'s. This proves (6). Some deterministic book achieves the average bound. For a DMC the tests are just classical comparisons.

When $\pi$ is a mixture of $p^n$, denote the mixing law by $\nu$. Write $r_p=pQ$. Conditional on $\mathbf y$ under $p^n W$, the letters $(X'_i,J'_i)$ are independent with probabilities $p_x W_x(y_i,j)/r_p(y_i)$. The identity

$$
B_\pi(\mathbf y,s)=\int
\frac{r_p^n(\mathbf y)}{r^n(\mathbf y)}
\,\mathbb E_p[e^{-U'_r}\mathbf 1\{U'_r\ge s\}\mid\mathbf y]\,d\nu(p) \tag{7}
$$

follows by cancellation. Our choices have $r_p>0$. The integral uses the original mixing measure, with the output likelihood ratio kept inside. We will use unit intervals starting at $s$ in (7), summing the geometric weights $e^{-s-k}$.

## 3. Uniform estimates for positive selected variance

In Sections 3–5 let $V>0$ and $T=nC+z\sqrt{nV}$. Constants written $K,c$ may change, with $c>0$ and all constants independent of the word and $n$. Use Euclidean norms on flag counts. We use the classical Berry–Esseen inequality for independent summands in the form used in the [proof of Lemma 5 by Tomamichel and Tan](https://arxiv.org/abs/1212.3689). At total standard deviation $s>0$ the CDF error is at most a universal constant times the sum of third absolute centered moments divided by $s^3$. For uniformly bounded summands this is at most $K/s$, since each third moment is at most a constant times the variance. Thus every interval of length $l$ has probability at most $K(1+l)/s$, including endpoints by left limits. No nonlattice assumption enters.

For bounded independent summands and fixed $z$, we also use, for small enough $\delta>0$,

$$
\Pr\{U_r>\mu+(z+K_1\delta)s+K_2\}
\le 1-\varepsilon-2\delta,\qquad
\mu=\mathbb E U_r,\quad s^2=\operatorname{Var}U_r. \tag{8}
$$

Indeed choose $K_1$ and a preliminary $K_2$ so that the minimum normal density on $[z,z+2]$ times the two constants respectively exceeds $2$ and the Berry–Esseen constant. This works for $s$ at least the preliminary $K_2$ and $K_1\delta\le1$. For smaller $s$, enlarging the additive constant suffices by Chebyshev, also for $s=0$. This is the bounded-summand estimate used in [Fang and Song, Eq. (101)](https://arxiv.org/abs/2612.20511v1).

For a row distribution $p$ put

$$
g=C-\sum_xp_xD_x,\quad d=\|pQ-q\|,\quad u=p(S^c),
\qquad R=ng+nd^2+\sqrt n\,u .
$$

Here and below complements are in the finite row set. We need

$$
z(\sqrt{v(p)}-\sqrt V)\le K(d+g)-c u. \tag{9}
$$

To see this, first note an elementary polyhedral bound. For a polytope and a nonempty section given by affine equalities, the distance to the section is at most a constant times the sum of the absolute residuals. Cut the polytope by all residual sign hyperplanes. On each closed piece the sum is affine and nonnegative. In a convex combination of vertices, total weight on vertices with positive residual is at most the sum divided by the smallest positive vertex value over the finite subdivision. Replace those vertices by one point of the section. This proves the bound, including pieces disjoint from the section. If all values vanish it is immediate.

Apply this to $g=0,\ pQ=q$ in the simplex, obtaining $p'\in\mathcal P$ within $K(d+g)$ of $p$. For $z\ne0$, on $\mathcal P$ the nonnegative affine objective $\operatorname{sign}(z)(V-v(p'))$ vanishes on $\mathcal F$, where $u=0$. Comparing values at the finitely many vertices shows it dominates $c\,p'(S^c)$ for some $c>0$ (also if this latter quantity is identically zero). Transfer the inequality to $p$ by linearity, then divide by $\sqrt{v(p)}+\sqrt V$, bounded above and away from zero. For $z=0$ use $u\le K(d+g)$ directly. This proves (9).

Fix any $\alpha>0$. For a row sequence of type $p$, $\mu=\mathbb E U=nC-ng$ and $s=\sqrt{nv(p)}$. Hence (9) implies, for all large $n$,

$$
T+\tfrac{\alpha}{4}nd^2-\mu-zs\ge c_0 R-K_0. \tag{10}
$$

In fact $K\sqrt n\,g$ is absorbed by $ng/2$ and $K\sqrt n\,d$ by $\alpha nd^2/8$ plus a constant.

## 4. Converse with a localized output reference

Set $w=n^a$ according to the table. When $w=\sqrt n$ put $P(\mathbf y)=0$. Otherwise the common $f$ exists, and put

$$
F(\mathbf y)=\sum_i f(y_i),\qquad
P(\mathbf y)=2\ln(1+|F(\mathbf y)-T|/w).
$$

For flag counts $N(\mathbf y)$ write $Z=(N-nq)/\sqrt n$. Use in (4) the function

$$
A(\mathbf y)=T+B+\alpha\|Z\|^2-P(\mathbf y), \tag{11}
$$

with $\alpha>0$ sufficiently small and $B>0$ a large fixed constant. We prove separately that

$$
\mathbb E_{q^n}\exp(\alpha\|Z\|^2-P)\le K w/\sqrt n,\qquad
\sup_{\mathbf x}\Pr_{\mathbf x}\{U>A\}\le1-\varepsilon-1/\sqrt n. \tag{12}
$$

**Reference cost.** Under $q^n$, $Z$ has uniformly sub-Gaussian tails by Hoeffding's inequality applied coordinatewise. This proves the first estimate for $w=\sqrt n$. Otherwise $\mathbb E_q f=C$ and $\operatorname{Var}_q f=V>0$, since the scores under any $p\in\mathcal F$ are $f(Y)$ and all used rows have mean $C$. When $z=0$, this also proves that $v$ is constant on $\mathcal P$ in this case. Split the samples into two nearly equal halves, writing $Z=Z_1+Z_2$ with each centered at its own mean and scaled by $\sqrt n$. For any interval $I$ of length one,

$$
\mathbb E_{q^n}\big[e^{\alpha\|Z\|^2}\mathbf 1\{F\in I\}\big]\le K/\sqrt n. \tag{13}
$$

Indeed the exponential is at most the sum of $e^{4\alpha\|Z_i\|^2}$ over the two halves. Each has bounded mean for small $\alpha$, and conditional on its half the other sum has unit interval probabilities at most $K/\sqrt n$. Summing (13) on both sides of $T$ with weights $(1+k/w)^{-2}$ proves the reference cost.

**Uniform tail.** If $z=0$ and $w=\sqrt n$, (8) with $\delta=n^{-1/2}$ and $\mu\le T,\ s\le K\sqrt n$ already gives the result. In every other case $v=V>0$ throughout $\mathcal F$.

Fix any partition into two sets of sites. For a fixed word, let $E_i$ be the vector of flag counts in part $i$ centered at its own mean, divided by $\sqrt n$. Then

$$
\alpha\|Z\|^2\ge \tfrac{\alpha}{2}nd^2-2\alpha(\|E_1\|^2+\|E_2\|^2).
$$

When $w<\sqrt n$, write $H=U-F$. Inactive sites number at most $Kng$ by the strict gap on the finite inactive set (zero sites if that set is empty). Their total contribution to $|H|$ is bounded by $Kng$. The active contributions vanish for $w=1$. For $w=n^{1/4}$ they are centered, vanish on $S$, and have total variance at most $Knu$. In that case let $D_i'$ be the absolute value of the sum of active contributions in part $i$, divided by $\sqrt{1+nu}$, and otherwise set $D_i'=0$. These variables have bounded second moments under the fixed word. In the quarter case $\sqrt{1+nu}/w\le 1+\sqrt R$. Consequently for any $\eta>0$,

$$
2\ln(1+|H|/w)\le\eta R+K_\eta+2D_1'+2D_2'. \tag{14}
$$

This follows by bounding $1+|H|/w$ by $K(1+R)(1+D_1'+D_2')$ and absorbing the logarithm of $1+R$.

Let $l=U-T$. Since $|F-T|\le |l|+|H|$, on $U>A$ we have

$$
l+2\ln(1+|l|)>B+\tfrac{\alpha}{2}nd^2-\eta R-K_\eta-\sum_i(2D_i'+2\alpha\|E_i\|^2).
$$

For $w=\sqrt n$ the inequality follows directly, taking $D_i'=0$. The left side is at most $2l+K$ for $l\ge0$ and $l/2+K$ for $l<0$. Solving these two linear inequalities, keeping half the nonnegative terms and twice the negative terms, then applying (10) with $\eta<c_0/4$, gives the inclusion

$$
\{U>A\}\ \subseteq
\{U>\mu+zs+B/2+cR-K-R_1-R_2\}, \tag{15}
$$

where $R_i=4D_i'+4\alpha\|E_i\|^2$ depends only on its own part, is nonnegative and has uniformly bounded expectation. This use of the two parts avoids a growing cutoff on the residual.

For $s\ge\kappa\sqrt n$, with $\kappa>0$ fixed, split the sites so both parts have variance at least $\kappa^2 n/3$ for the score sum, possible for large $n$ by bounded increments of variance. Removing $R_1+R_2$ at the deterministic threshold on the right of (15) changes the upper bound by at most $K_\kappa/\sqrt n$. Indeed, if the sum lies in the added interval then it lies within $2R_i$ below the threshold for some $i$. Condition on that part and apply the interval bound on the other part. Drop $cR\ge0$ afterward. Berry–Esseen and the positive normal density at $z$ give the second estimate of (12) for sufficiently large fixed $B$, since $s\le K\sqrt n$.

For small $s$, the compact set $v(p)\le V/2$ has $g+d^2+u$ bounded away from zero if nonempty. Indeed $p\in\mathcal P$ supported on $S$ belongs to $\mathcal F$. For $z\ne0$ express the witness $p_0$ as a mixture with positive coefficients of $p$ and a point of $\mathcal P$. This is possible by subtracting a small multiple of $p$ since $p_0$ is positive on $S$. Optimality of the affine objective forces equality. For $z=0$ use $\mathcal F=\mathcal P$. Thus $R\ge c'\sqrt n$ on this compact set. Take $\kappa$ small enough that $s<\kappa\sqrt n$ implies this case and $|z|s\le cc'\sqrt n/4$. Markov's inequality bounds the probability of $R_1+R_2>cc'\sqrt n/4$ by $O(n^{-1/2})$. Outside it the threshold in (15) is at least $\mu+cc'\sqrt n/3$ for large $n$. The tail is at most $9\kappa^2/(cc')^2+O(n^{-1/2})$ by Chebyshev. Choose $\kappa$ small enough to put the constant below $(1-\varepsilon)/2$, before choosing $B$ for the large-variance case. This proves (12).

Combining (4) and (12), any code of success at least $1-\varepsilon$ must satisfy $M\le K e^T w$. The single price in (11) works simultaneously for all input compositions.

## 5. Matching codes for positive selected variance

Use the reference $r=q$ in (5)–(7). We construct $\pi$ in each case. It will be a product or a mixture of products $p^n$, with $p$ supported on $J_*$ and $p=p_0+O(n^{-1/2})$ uniformly. Under each such product the transmitted score has mean $nC$ and variance $nv(p)=nv(p_0)+O(\sqrt n)$, where $v(p_0)>0$. Since $z=0$ or $v(p_0)=V$, its Gaussian $\varepsilon$-quantile is $T+O(1)$.

Take as exceptional flags $\mathcal B$ those with $\|N/n-q\|>\xi$ for a small fixed $\xi>0$. Their probability is exponentially small uniformly over these products. We will show, outside $\mathcal B$,

$$
B_\pi(\mathbf y,s)\le K e^{-s} e^{K\|Z\|}/w
\quad\text{for all real }s. \tag{16}
$$

The likelihood factor in (7) is bounded by $e^{K\|Z\|}$, since

$$
\ln\frac{r_p^n(\mathbf y)}{q^n(\mathbf y)}
=-nD(q\Vert r_p)+\sqrt n\sum_y Z_y\ln(r_p(y)/q(y)).
$$

Thus it suffices to prove that under the mixture of the conditional laws in (7), with the original mixing weights $\nu$, the competitor score has unit interval probabilities at most $K/w$.

* If $w=1$, take $p=p_0$. The bound is automatic.
* If no common $f$ exists, take $p=p_0$. Some flag has strictly positive conditional score variance, since $p_0$ uses all of $S$. There are linearly many occurrences of that flag outside $\mathcal B$ for small $\xi$. The conditional interval bound gives $K/\sqrt n$.
* Otherwise, when $w>1$, choose an active row $x_*$ with nonzero $H_{x_*}$, choosing one with nonzero mean in the drift case. Write

$$
p_\theta=(1-\theta/\sqrt n)p_0+(\theta/\sqrt n)\delta_{x_*},\qquad 1\le\theta\le2 .
$$

In the quarter case use $\theta=1$. In the drift case draw $\theta$ uniformly on $[1,2]$ independently for each codeword, once for the whole word.

Here are the conditional concentration details for the last construction. Write $Q_*=Q_{x_*}$, $W_*=W_{x_*}$ and $r_\theta=p_\theta Q$. Given flag $y$, a competitor residual is zero from the $p_0$ component. The exceptional component places mass

$$
\frac{\theta W_*(y,j)}{\sqrt n\,r_\theta(y)}
\quad\text{at }H_{x_*}(y,j).
$$

Hence each residual has second moment $O(n^{-1/2})$ and mean $O(n^{-1/2})$. For some flag the second moment is at least $c/\sqrt n$ uniformly, so the variance there is also at least $c'/\sqrt n$. For a nonexceptional flag word the total conditional variance lies between $c\sqrt n$ and $K\sqrt n$. Split the sites by dividing the occurrences of each flag as evenly as possible. The same bounds hold in each part. Thus the conditional unit interval probabilities are $O(n^{-1/4})$, proving what is needed in the quarter case.

In the drift case put $m_\theta=\mathbb E_{p_\theta}[U'_q\mid\mathbf y]$. With $b(y)=\sum_j W_*(y,j)H_{x_*}(y,j)$,

$$
m_\theta=F(\mathbf y)+\frac{\theta}{\sqrt n}\sum_y\frac{N_y b(y)}{r_\theta(y)},\qquad
m_\theta'=\frac{1}{\sqrt n}\sum_y\frac{N_y b(y)q(y)}{r_\theta(y)^2}. \tag{17}
$$

For sufficiently small $\xi$ and large $n$, $m_\theta'/\sqrt n$ differs from $\sum_y b(y)=\beta_{x_*}\ne0$ by at most $|\beta_{x_*}|/2$. It has fixed sign. For a unit interval $I$ of midpoint $s_0$ the two-part split above gives

$$
\Pr_{p_\theta}\{U'_q\in I\mid\mathbf y\}
\le \frac{K n^{-1/4}}{1+(m_\theta-s_0)^2/\sqrt n}. \tag{18}
$$

For distance at most $2n^{1/4}$ use the unit interval bound. At larger distance one part must deviate from its mean by at least a third of the distance. Apply Chebyshev to that part and the independent unit interval bound to the other, then sum the two possibilities. Integrating (18) in $\theta$, using (17) and the substitution $(m_\theta-s_0)/n^{1/4}$, gives $K/\sqrt n$. This proves (16) even though each individual product need only give $O(n^{-1/4})$.

To finish, under the **sent** distribution for any of the products above,

$$
\sup_{|I|=1}\mathbb E_p[e^{K\|Z\|}\mathbf 1\{U\in I\}]\le K'/\sqrt n. \tag{19}
$$

The proof is that of (13), using the two halves of the independent sent input-output pairs. The centering shift from $r_p$ to $q$ is bounded after normalization, and both half-scores have variance of order $n$. This holds uniformly, hence after mixing. Take $t=T-B'$ and $M=\lfloor e^t w\rfloor$. By (16), (19) and a geometric sum over unit intervals above $t$, the last term in (6) is at most $K/\sqrt n$ independently of $B'$. By Berry–Esseen, taking $B'$ sufficiently large but fixed lowers the first term below $\varepsilon$ by more than this cost plus $\Pr(\mathcal B)$. The normal density is positive at the fixed $z$, and the quantile errors are uniformly bounded in score units. This proves the lower bound. Rounding is harmless since $C>0$ in this regime. Indeed $D_x$ is relative entropy against masses $h_{xyj}q(y)$ completed by an unused outcome, so $D_x=0$ forces $v_x=0$.

## 6. Zero selected variance

We give the remaining argument to cover all errors for the same class. It follows the tilt and scale choices in [Fang and Song, Sections 8–9](https://arxiv.org/abs/2612.20511v1), with row probabilities on $(y,j)$ and perturbations on $y$ alone.

An input distribution in $\mathcal P$ with variance zero has $U=nC$ almost surely. Taking its product and $r=q$, (7) gives $B_\pi(\mathbf y,nC)\le e^{-nC}$. Thus (6) gives $nC-O(1)$ in log size, using at least one message. For $z<0$ take a fixed small $\delta$ with $z+K_1\delta<0$ in (8). Since the mean for every row sequence is at most $nC$, (4) with constant threshold $nC+K_2$ gives $\ln M\le nC+O(1)$. If all active $v_x$ vanish, for $k$ inactive sites the mean is at most $nC-c k$ and the variance at most $K k$. Thus even for $z\ge0$ the threshold of (8) is at most $nC+O(1)$, with any sufficiently small fixed $\delta$. With no inactive sites the same conclusion holds directly.

Suppose now $z\ge0$, $V_+=0$ and some active $v_x>0$. Put $z_*=z$ if $z>0$, and $z_*=1$ if $z=0$. In the finitely generated closed cone (3), $(0,b)$ with $b>0$ is impossible, since normalizing its generating weights would give a maximizer of positive variance. Consequently $b\le K\|d\|_q$ by compactness on the unit sphere. The objective with $z_*$ tends to $-\infty$ at infinity in the cone and has a positive maximum, as seen by small positive scaling along a generator with positive $v_x$. At a maximizer $(d,b)$, $b>0$. Differentiating along added generators and scaling the ray in both directions gives, for $\lambda=z_*/(2\sqrt b)$,

$$
\sum_y \frac{d(y)}{q(y)}(Q_x(y)-q(y))\ge\lambda v_x\quad(x\in J_*),\qquad
\|d\|_q^2=\lambda b .
$$

Use

$$
t=\begin{cases}n^{-1/3}&z>0,\\ n^{-1/2}&z=0,\end{cases}
\quad \delta=(nt)^{-1/2},\qquad
r(y)=q(y)e^{td(y)/q(y)-\Lambda},\qquad
\Lambda=\tfrac12t^2\|d\|_q^2+O(t^3),
$$

where $\Lambda$ normalizes $r$. Uniformly over rows, for small $t$,

$$
D_x(r)\le C+\Lambda-t\lambda v_x,\qquad
\operatorname{Var}_{W_x} L_x(Y,J;r)\le (1+Kt)v_x+Kt^2 .
$$

The first inequality extends to inactive rows by their strict gap. For the second, the linear covariance term vanishes for $v_x=0$, and only finitely many positive variances occur. For a fixed word, sum the inequalities, eliminate $\sum_i v_{x_i}$ in favor of the total variance $s^2$, and maximize the resulting quadratic in $s$ to get

$$
\mathbb E U_r+(z+K_1\delta)s
\le nC+n\Lambda+O(nt^3)+\frac{(1+Kt)(z+K_1\delta)^2}{4t\lambda}
=nC+Gn^{1/3}+O(1).
$$

For $z>0$ use $\delta=t$, $nt^2=1/t$ and $G=\|d\|_q^2/2+z^2/(4\lambda)$. For $z=0$ use $\delta^2=t$ and $nt^2=1$. By (8) and (4) this costs at most $-\ln\delta+O(1)$ more in log size.

For the direct bound write $(d,b)=\sum_{x\in J_*}a_x(Q_x-q,v_x)$ with $a_x\ge0$. Use $p_t=(1-t\sum_xa_x)p_0+t\sum_x a_x\delta_x$ and now use $r=p_tQ=q+td$. Under one draw from $p_t W$ the mean and variance of $L_X(Y,J;r)$ are

$$
C-\tfrac12 t^2\|d\|_q^2+O(t^3),\qquad tb+O(t^2).
$$

Indeed the mean follows from the identity for $I$. At reference $q$ the mean is $C$, variance $tb$, and the score differs from $C$ with probability $O(t)$. Subtracting the uniformly $O(t)$ log output ratio changes variance by $O(t^2)$. The conditional mean given any flag is $C+O(t)$ and conditional variance is $O(t)$, since $q>0$ and the original component always has score $C$ at $q$. The mean conditional variance is therefore $tb+O(t^2)$. Hoeffding applied to the conditional variances divided by $t$ shows their sum exceeds $ntb/2$ except with exponentially small probability. Both the unconditional sum and the conditional competitor sum off this exception have unit interval probabilities $O(\delta)$.

The Gaussian quantile for $U_r$ is $nC+Gn^{1/3}+O(1)$ by the displayed moment expansions. In (6) take the threshold $s_0=nC+Gn^{1/3}-B'$ and $M=\lfloor e^{s_0}/\delta\rfloor$. By (7) the competitor term in (5) is at most $K\delta e^{-s}$ at score $s$ off the exception. Summing the unconditional unit intervals once more gives last term $O(\delta)$ in (6). Berry–Esseen gives error at most $\varepsilon$ for sufficiently large fixed $B'$, as the standard deviation is of order $1/\delta$. Finally $-\ln\delta$ gives the two asserted logarithmic coefficients. This completes the proof of (2).

## 7. Examples and scope

### Three coefficients at identical positive dispersion

Write $l=\ln 2$. Use four ordinary rows $i=1,2,3,4$ and six outputs ordered as $e_0,e_1,1,2,3,4$. Row $i$ assigns $1/4$ to each erasure flag and $1/2$ to output $i$. Append **one** of the following rows.

| Extra row in that order | $a$ for every fixed error |
|---|---|
| $(3/8,1/8,1/8,1/8,1/8,1/8)$ | $0$ |
| $(1/2,0,1/4,1/4,0,0)$ | $1/4$ |
| $(1/2,1/2,0,0,0,0)$ | $1/2$ |

The uniform distribution on ordinary rows produces $q=(1/4,1/4,1/8,1/8,1/8,1/8)$. Their scores are $0$ on erasures and $2l$ otherwise, with $C=l$ and $V=l^2$. The first extra row has maximum likelihood ratio $3/2<2$. The other two have constant score $l$, so they are active and the same $q$ remains optimal by the identity for $I$. No maximizing distribution uses the extra row. The first is strictly suboptimal, the second unbalances erasure flags and the third increases total erasure probability. The residuals of the second row are $\pm l$ with equal probabilities, and the third has residual $l$ with certainty. All three full channels are nonsingular in the DMC sense, while the optimizing support is singular. Thus even restricting to equal positive dispersion and a singular optimizing support does not fix the correction.

There are quantum counterparts with the same table. Take two qubit input blocks, ordinary and extra. The three output sectors are two one-dimensional erasure flags and a qubit. On the ordinary block erase to each flag with probability $1/4$ and transmit perfectly with probability $1/2$. On the extra block use respectively

1. erasure probabilities $3/8,1/8$ and replacement by a maximally mixed qubit with probability $1/2$,
2. erasure probabilities $1/2,0$ and complete dephasing in a fixed basis with probability $1/2$,
3. erasure probabilities $1/2,1/2$ and zero transmission.

The reference flag law is $(1/4,1/4,1/2)$. Erasure has $h=1$. In the qubit sector the normalized Choi states for perfect transmission, replacement and dephasing are uniform on spaces of ranks $1,4,2$, respectively, satisfying (1). Thus the same score and residual calculations apply. Each channel preserves a maximally entangled pair conditional on ordinary transmission. In particular none is entanglement breaking, since local projection onto the success sector cannot create entanglement from a separable state. The ordinary block is the only optimizing block, and the two blocks have distinct flag laws. These examples do not require a claim of covariance.

**Independent check of the mixing step.** In the third example (either version), condition on a flag word with $m$ erasures. At each erasure the posterior probability of the extra row is $p=2\theta/(\sqrt n+\theta)$, and at each success it is zero. Thus the competitor residual in units of $l$ is exactly $\operatorname{Bin}(m,p)$. When $\theta$ is uniform on $[1,2]$ the density for $p$ is at most $(\sqrt n+2)^2/(2\sqrt n)$. Each mixed atom is bounded by

$$
\frac{(\sqrt n+2)^2}{2\sqrt n}
\int_0^1\binom{m}{k}p^k(1-p)^{m-k}\,dp
=\frac{(\sqrt n+2)^2}{2\sqrt n(m+1)}.
$$

The integral follows by repeated integration by parts. For $m$ proportional to $n$ this gives $O(n^{-1/2})$ per unit interval as well, since the score spacing is fixed. With fixed $\theta$ the standard deviation is only of order $n^{1/4}$, so Chebyshev places a fixed positive mass on $O(n^{1/4})$ consecutive values. This independently explains why a bound of order $n^{-1/2}$ on the largest atom requires more than this single product construction.

### A change at the median with both dispersions positive

Replace the qubit by a four-dimensional system. Keep the ordinary row. Take two extra rows, each erasing with probability $1/2$ to its own flag, and otherwise applying an equal mixture of the identity and a fixed traceless unitary, for example $\operatorname{diag}(1,1,-1,-1)$. The two maximally entangled Choi vectors are orthogonal, so the conditional projection has rank $2$ out of $16$. At $q=(1/4,1/4,1/2)$ the ordinary scores in units of $l$ are $0,4$ and the extra scores $1,3$, each pair equiprobable. Every row has mean $2l$. The output constraint just requires equal weights on the two extra rows. Thus $V_-=l^2$ and $V_+=4l^2$. For either nonzero sign of $z$ the selected support has a common score, and the other rows have residuals $\pm l$ of mean zero. At $z=0$ the union has no common score. Hence $a=1/4$ away from the median and $a=1/2$ at the median. In particular the median rule really needs the whole optimal set.

### What this settles

[Fang and Song](https://arxiv.org/abs/2612.20511v1) give a general $O(\ln n)$ remainder, sharp zero-dispersion cases and a dichotomy for certain irreducibly covariant channels. [Berta and Cheng](https://arxiv.org/abs/2612.24957v1) give the second-order formula with $o(\sqrt n)$ remainder. For the exotic zero-dispersion branch we credit Fang and Song, Theorem 9.1 (classical channels with entanglement assistance and ordinary average error), and [Baghali Khanian et al., Theorem 2.10](https://arxiv.org/abs/2612.47863v1) (ordinary coding on finite-input classical–quantum channels, average and maximal errors). Section 6 makes no priority claim.

The positive-dispersion upper bound of [Tomamichel and Tan](https://arxiv.org/abs/1212.3689) and the singular-channel results of [Altuğ and Wagner](https://arxiv.org/abs/1908.11419) are important classical precedents. In particular, the latter discuss the constant-composition restriction in Section IV-B. [Baghali Khanian et al., Theorem 2.11 and Section 10](https://arxiv.org/abs/2612.47863v1) already address ordinary coding at equal positive dispersion for singular classical–quantum channels and for finite alphabets with a nonsingular maximizing support. Their discussion singles out nonsingularity caused solely by unused inputs. The examples above distinguish three outcomes within that gap for classical channels. The proof covers all finite DMCs under ordinary and entanglement-assisted average error, including distinct dispersion extrema, and extends to (1) with arbitrary allowed assistance.

The common flag structure and the partial traces in (1) matter. For a general quantum channel, a score component of the Choi state need not have input-independent probability or maximally mixed output in a flag sector. In that case (4) and (5) do not follow by this argument. The universal quantifier over all finite-dimensional channels in PC-91372 remains open.
