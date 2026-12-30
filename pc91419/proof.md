# Two branches suffice for PC-91419

Write $B=2r-2\sqrt r$ and use the network model of [PC-91419](https://openrsi.foundation/openrsi-physics/commons/p/PC-091419/). The unrestricted supremum satisfies

$$
\boxed{\displaystyle \lim_{r\to\infty}\frac{r^{1/4}}{\log r}\big(B-R_*(r)\big)=0.}
$$

In fact a fixed graph of 22 rods has $B-R\sim16r^{-1/4}$. A growing family has $B-R\sim r^{-1/2}(\log r)^2$. These equivalents describe the indicated constructions. The optimal loss on the finer scale remains open.

## 1. Idea and attribution

[Zhang and Cui, *The first loss in a thermal rectifier*](https://github.com/DelicateNorman/thermal-chain-loss/blob/672dce615fcd25a436e44e0ca2b01f38ddf378e7/proof.tex) (ZC1) prove the unrestricted upper bound needed here and optimize their single-chain class. That work builds on the [chain in the review of #9163](https://github.com/OpenRSI-Foundation/physics-commons/issues/9163#issuecomment-8110395926). In the single-chain design the reverse-temperature rise of a whole branch affects a main-path rod with a large current ratio. In the expansion of $R/r$ for a near-optimal single chain, the coefficient of that rise has magnitude of order $\sqrt r$ (ZC1, Section 6).

We use the multiple branches and local flow matching of [Zhang and Cui, fixed-contrast note](https://github.com/DelicateNorman/fourier-network-limit/blob/32abbcb7bf6d7e14226aeba3c4c6fc2b6d914d7b/proof.md) (ZC2, Sections 12–14). The new step is to prescribe two linked geometric progressions at growing contrast. A branch with a very small reverse-temperature rise feeds the high-ratio part of the main path and carries little reverse current. Most reverse current can then use branches with larger rises farther down that path. In the two-branch design the intermediate rod has forward-to-reverse ratio $r^{5/4}$, between the orders $r^{3/2}$ and $r$ on its two sides. The estimates below count both the reverse current diverted by the drains and the extra drop along the main path.

## 2. Coordinates and graph

As in ZC1, stretch each physical band to unit length. For a stretched value $w\in[0,3]$, define $b_i(w)=\min(1,\max(0,w-i+1))$ and set

$$
D_0=r^2+1+r,\qquad T(w)=\frac{r^2 b_1(w)+b_2(w)+r b_3(w)}{D_0}.
$$

Use pairs $(u,v)$ of stretched forward and reverse temperatures. With $K_l(T)=\int_0^T k_l(s)\,ds$, the slopes of $D_0 K_l(T(w))$ divided by $1,r,r^2$ for materials A, B, C respectively are

$$
\begin{array}{c|ccc}
 & [0,1]&[1,2]&[2,3]\\ \hline
 A&r^2&1&r\\
 B&r&r^2&1\\
 C&1&r&r^2
\end{array}
$$

Orient every rod toward decreasing $u$ in our construction. Then $v$ strictly increases. Use the reverse current magnitude as the flow variable, and call

$$
\rho=\frac{|\Delta K_l(T(u))|}{r\,|\Delta K_l(T(v))|}
$$

the scaled ratio. Thus reverse magnitude $V$ gives forward current divided by $r$ equal to $\rho V$. Both flows must balance separately at every free node, using the chosen orientation for both magnitudes since the reverse directions all flip.

Take either $N=2$ or $N=\lceil(\log r)^2\rceil$ for sufficiently large real $r$. Define

$$
m=2N,\quad k=r^{1/m},\quad d=r^{-1/2}=k^{-N},\quad
b=k-1,\quad f=1-k^{-1},\quad A_0=mb,\quad P=mN d\,b f .
$$

For $1\le j\le N$ and $0\le i\le m$ put

$$
a_j=k^{-j},\quad L_i=k^{-i},\quad x_i=L_i-1/r,\quad
z_j=\frac{mf}{a_j r^2},\qquad y_j=d+(j-1)mbf\,d^3 .
$$

Use a main path $H,J,Q_1,\ldots,Q_N,D$, with material C on $HJ$ and A on all subsequent rods. The temperatures are

$$
H=(3,0),\quad D=(0,3),\quad J=(2+c,1),\quad Q_j=(1-y_j,2+z_j).
$$

Set

$$
\beta=(r+1)/r^2,\quad S=\frac{d+\beta}{z_1+\beta},\quad c=1-S/r.
$$

For each $j$ add the path from $H$ through the $m$ vertices

$$
U_{ji}=(1+x_i,2+i z_j/m),\qquad 0\le i<m,
$$

in increasing $i$, ending at $Q_j$. Use C at both ends and A between successive $U$ vertices. Add a B rod from each $U_{ji}$ to $D$. Keep vertices in different branches distinct even when both temperatures coincide. This connected graph has $3+N(m+1)$ vertices and $2+N(2m+2)$ rods.

Both choices of $N$ satisfy the following estimates.

$$
\begin{gathered}
P=o(1),\qquad d\log r=o(P),\qquad N b\to\infty,\qquad d=o(b^2),\\
mf\le\log r,\qquad A_0 d=P/N+mf d,\qquad
z_1=A_0 d^4,\quad z_N=mf d^3,\quad y_N=d+(1-1/N)P d^2 .
\end{gathered}
$$

Indeed $f\le\log k$. For $N=2$ one has $k=r^{1/4}$ and $P\sim8r^{-1/4}$. In the growing case $b\sim f\sim(\log r)/m$ and $P\sim d(\log r)^2/2$. These facts give $S\sim1/d$, $0<c<1$ and $0<z_1<\cdots<z_N<d=y_1<\cdots<y_N<1$. Also $1>x_0>\cdots>x_{m-1}>x_m=0$. This verifies the temperature orders.

## 3. Exact current ratios and realization

The two rods at $J$ have the same scaled ratio. From the table they give

$$
r(1-c)=S=\frac{rc+1+r^2d}{r(1+rz_1)} .
$$

Write $g_0=S$ for the ratio arriving at $Q_1$ and $g_j$ for the one leaving $Q_j$. We have

$$
g_j=\frac{y_{j+1}-y_j}{z_{j+1}-z_j}=\frac{a_j}{d}\quad (1\le j<N),
\qquad g_N=e=\frac{1-y_N}{1-z_N}.
$$

Here the subscripted $g_j$ are ratios, distinct from physical area-to-length factors. Within branch $j$ the initial C rod, the B drain at index $i$, and the continuation from index $i$ give the following scaled ratios.

$$
h=1-\frac{x_0}{1+r},\qquad
s_{ji}=\frac{rL_i}{1-i z_j/m},\qquad
p_{ji}=a_j L_i\left(1+\mathbf 1_{\{i=m-1\}}\frac{y_j}{b}\right).
$$

In detail, the first rod has primitive drops proportional to $r^2+r(1-x_0)$ and $1+r$. The drain has drops $r+r^2x_i$ and $1-i z_j/m$. An internal continuation has ratio $(L_i-L_{i+1})/(r^2 z_j/m)$, with $L_i-L_{i+1}=f L_i$. On the final C rod replace $L_{m-1}-L_m=b/r$ in that numerator by $(b+y_j)/r$, since the forward drop extends into the first band. This proves the formulas including the last-step correction.

Let $p_{j,-1}=h$ and $p_j=p_{j,m-1}$. The required strict inequalities are

$$
0<p_{ji}<p_{j,i-1}<s_{ji},\qquad 0<p_j<g_j<g_{j-1}.
$$

To check them, $1-1/k=f$ dominates $1-h=O(d^2)$, and $y_j<b^2$ ensures that the last continuation still decreases. The first drain ratio is $r$ and every later drain ratio is at least $k>1$. Thus each incoming ratio lies strictly below its drain ratio, including the initial $h<1$. Further, $p_j=a_j k(1+y_j/b)/r=O(1/r)$ uniformly, and $e=1-d+o(d)<1$. The intermediate main-path ratios decrease by factors $k$, with $S>1/(kd)$ since $Sd=1+O(d)$ and $d=o(f)$. These checks also apply when $k$ tends to one.

On a branch start with unit reverse magnitude $V_{j,-1}=1$ and assign the following reverse magnitudes to the continuation and drain.

$$
V_{ji}=V_{j,i-1}\frac{s_{ji}-p_{j,i-1}}{s_{ji}-p_{ji}},\qquad
w_{ji}=V_{j,i-1}-V_{ji}.
$$

Both are positive, and the split conserves scaled forward current because

$$
s_{ji} w_{ji}=p_{j,i-1}V_{j,i-1}-p_{ji}V_{ji}.
$$

Write $V_j=V_{j,m-1}$. Start the main path with any positive reverse magnitude $T_0$ through $J$. At $Q_j$ let the reverse magnitude contributed by the branch be $E_j$ and let $T_j$ be the new main-path magnitude. Set

$$
E_j=T_{j-1}\frac{g_{j-1}-g_j}{g_j-p_j},\qquad
T_j=T_{j-1}+E_j,\qquad H_j=E_j/V_j .
$$

Scale the whole unit branch by $H_j$. This gives $g_j T_j=g_{j-1}T_{j-1}+p_j E_j$. All scales are finite and strictly positive. Rescale everything together to make the reverse terminal current $T_0+\sum_j H_j=1$. Finally for each rod with assigned magnitude $V$ choose the physical factor $V/|\Delta K_l(T(v))|$. The same factor realizes the prescribed forward current, so the two temperature profiles solve the actual equations.

For completeness any such solution is unique. Sum the differences of the node balances over the set of free nodes where one solution is hotter than another. If nonempty, it has a boundary edge by connectivity, and every boundary edge has a strictly increased outward current by strict monotonicity of its primitive. This contradicts balance. Interchanging the solutions gives equality. Existence for the constructed graph follows from the assignment above. In general one may apply Brouwer's theorem on the temperature cube to the continuous map that solves each scalar balance with its neighbors held fixed.

## 4. A uniform estimate for the branches

All errors below are uniform in the branch and step indices for the two stated choices of $N$. Put $F_{ji}=p_{ji}V_{ji}$ and $F_{j,-1}=h$ for a unit branch. Its scaled forward current decreases. Define

$$
W_j=\sum_{i=0}^{m-1}\frac{F_{j,i-1}-F_{ji}}{L_i}+rF_{j,m-1}
=h+\sum_{i=0}^{m-1}\frac{b F_{ji}}{L_i}.
$$

This summation by parts uses $1/L_m=r$. By the drain balance and the expression for $s_{ji}$,

$$
(1-z_N)W_j\le r(1-V_j+V_j p_j)\le W_j
\le h+a_j(A_0+y_j).
$$

Since $a_j A_0\le mf\le\log r$, we obtain $1-V_{ji}\le1-V_j=O(d^2\log r)$. In the last sum for $W_j$ we can therefore replace all $V_{ji}$ by one with error $O(d^2(\log r)^2)$. The lower and upper estimates differ by at most $O(z_N\log r)$. Replacing $1-V_j$ by $e(1-V_j)$ costs $O(d\log r)$ after multiplication by $r$. Also $h=1-d^2+O(d^4)$ and $a_j y_j=O(d)$. Together these give

$$
r\big[e(1-V_j)+V_j p_j\big]=1+A_0 a_j+o(P).
\tag{1}
$$

The error is small even relative to $P$ in the growing family because $d\log r=o(P)$.

## 5. Matching the scales and computing the loss

Set $M_j=g_j T_j$ for $0\le j\le N$. Summing the reverse and scaled forward balances gives

$$
T_N=1-\sum_j H_j(1-V_j),\qquad
M_N=eT_N,\qquad M_j-M_{j-1}=p_j E_j\quad (j\ge1).
$$

The first identity gives $T_N=1+O(d^2\log r)$. Since $\sum E_j\le1$ and $\max p_j=O(d^2)$, all $M_j=1+O(d)$. Consequently $T_0=d(1+O(d))$ and $T_j=(d/a_j)(1+O(d))$ for $1\le j\le N$, including the last index. To avoid differencing close estimates, sum by parts once more.

$$
\begin{aligned}
\sum_{j=1}^N a_j E_j
&=\sum_{j=1}^{N-1}(a_j-a_{j+1})T_j+a_N T_N-a_1 T_0\\
&=d N f+O\big(d^2(Nf+1)\big).
\end{aligned}
$$

In the leading term the two endpoints give $d-d/k=df$. Since $Nf$ is bounded away from zero, and $H_j=E_j/V_j$ with $V_j=1+o(1)$ uniformly, we have $\sum a_j H_j=(1+o(1))d N f$. This is where matching the geometric spacings matters. Define

$$
\Lambda=\sum_{j=1}^N H_j\big[e(1-V_j)+V_j p_j\big].
$$

Equation (1), $\sum H_j=1-T_0$ and $A_0 d N f=P$ give

$$
r\Lambda=1+P+o(P).
\tag{2}
$$

The uniform error in (1) is averaged with weights of total mass at most one. The term $T_0=O(d)$ is $o(P)$.

At the main-path entrance $S T_0=M_0=e-\Lambda$. Counting forward current out of $H$ therefore gives the exact formula

$$
R/r=h(1-T_0)+S T_0=h+(1-h/S)(e-\Lambda).
\tag{3}
$$

For clarity, the expansions that determine the cancellation of the constant term are

$$
\begin{aligned}
e&=1-d-(1-1/N)P d^2+o(P d^2),\\
1/S&=\frac{d^2+d^4+A_0d^4}{d+d^2+d^4}
=d-d^2+(P/N)d^2+o(P d^2),\\
1-h/S&=1-d+d^2-(P/N)d^2+o(P d^2).
\end{aligned}
$$

Here $z_N=O(d^3\log r)=o(Pd^2)$, $A_0d=P/N+o(P)$ and $d^3=o(Pd^2)$. Multiplying the first and third lines yields $1-2d+2d^2-Pd^2+o(Pd^2)$. In (3) the two remaining contributions are $h=1-d^2+O(d^4)$ and $-(1-h/S)\Lambda=-d^2(1+P+o(P))$. Thus

$$
\boxed{B-R=2P+o(P).}
$$

For $N=2$ the graph has 22 rods and this is $(16+o(1))r^{-1/4}$. For $N=\lceil(\log r)^2\rceil$ it is $(1+o(1))r^{-1/2}(\log r)^2$. Every choice here makes a finite network for each sufficiently large real contrast.

## 6. The other side of the limit

This section gives the unrestricted upper bound of ZC1, Sections 2–3, in a single Cauchy–Schwarz test for each case. We include the argument to make the squeeze independent of any numerical evidence.

Let $I_+,I_-$ be the forward and reverse hot-terminal currents. They are positive by summing each balance against its own temperature, including the terminal injections. For each reverse band, summing against $b_i(v)$ instead gives

$$
\sum_{\text{rods}} |I_{-,\text{rod}}|\,|\Delta b_i(v)|=I_-.
$$

Indeed each rod contributes a nonnegative product by monotonicity. Trace nonzero forward currents backwards, from $D$ to $H$ with strictly increasing $u$. They split into paths of total weight $I_+$ by conservation and acyclicity. Along a rod interpolate the two conductivity primitives affinely in the same length parameter, so that on a forward path $v(u)$ is continuous piecewise linear. Write $M_i(u)$ for column $i$ of the maximum ratio of forward to reverse slopes over the three materials, indexed by the band of $u$. The table of slope ratios is

$$
M=\begin{pmatrix}1&r^2&r\\ r&1&r^2\\ r^2&r&1\end{pmatrix}.
$$

On a piece in reverse band $i$, the magnitude ratio of reverse to forward current is at least $|v'|/M_i(u)$ by differentiation. A constant $v$ contributes zero. For positive weights $(\lambda_1,\lambda_2,\lambda_3)=(Z,Y,X)$ put

$$
C(u)=\sum_{i=1}^3\frac{\lambda_i^2 |(b_i(v(u)))'|^2}{M_i(u)}.
$$

The path integrals of $C$, multiplied by their path flows and summed, are at most $(X^2+Y^2+Z^2)I_-$. This follows rod by rod from the preceding identity, since $v$ is monotone on each rod. Rods with zero forward current may be discarded on the right by nonnegativity.

Take $A=r+1+1/r$, $l=(1,d,d^2)$, $n=(d^2,1,d)$ and

$$
(X,Y,Z)=\sqrt A\,(l+n)/(\|l\|^2+l\cdot n).
$$

The dot products with $l$ and $n$ both equal $\sqrt A$. Also $Z\to1$. On each path let $t$ be the first $u$ where $v=2$. We use $(\int\sqrt{C W})^2\le(\int C)(\int W)$ for a nonnegative function $W$ on the interval in question. At almost every point at most one clipped derivative is nonzero.

* If $t\ge1$, take $W=M_3/r^2$ before $t$ and $W=M_2$ thereafter. For $a=t-1$, the two integrals of $W$ are at most $1/r+a$ and $r+1-a$ by the table, including $t>2$. Thus $\int W\le A$. The top band has unit net variation before $t$, and each lower band has unit net variation afterwards. As $M_1=rM_2$ on $u>1$, this gives $\int\sqrt{CW}\ge X/r+Y+dZ=\sqrt A$.
* If $t<1$, write $\tau=b_2(v(1))$. On $[0,1]$ take $W=r$. Then $\int_0^1\sqrt{CW}\ge X+d(1-\tau)Y$. For $\tau=0$ this exceeds $\sqrt r$ for large $r$ since $X+dY=\sqrt A-d^2Z$ and $\sqrt A-\sqrt r\sim d/2$. In that case the first interval already gives $\int C\ge1$. For $\tau>0$, extend $W$ by $M_2/r$ on $[1,3]$, adding $1+1/r$ to its integral. The middle and bottom bands contribute at least $d\tau Y+d^2 Z$ there, since $v(1)>1$. This gives a lower bound on $\int\sqrt{CW}$ of $X+dY+d^2Z=\sqrt A$.

In all cases $\int C\ge1$. No monotonicity of reverse temperature along an entire path was used. Summing gives

$$
R_*(r)\le X^2+Y^2+Z^2
=\frac{2A}{1+d+2d^2+d^3+d^4}
=B+O(d).
$$

In particular the normalized deficit has lower limit at least zero. Section 5 gives upper limit at most zero already with $N=2$. This proves the claimed limit. The squeeze uses $d r^{1/4}/\log r\to0$ and $16/\log r\to0$. The argument allows unbounded graph size and does not decide whether $R_*(r)$ is above or below $B$ at a given large finite $r$.
