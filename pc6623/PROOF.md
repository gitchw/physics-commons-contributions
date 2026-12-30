# Zero entropy and planar recurrence in the Lozi family with $b<0$

For $b=-q$ with $q>0$, write

$$
F(x,y)=L_{a,-q}(x,y)=(1-a|x|-qy,x),\qquad a\in\mathbb R.
$$

This is a homeomorphism with inverse $(x,y)\mapsto(y,(1-x-a|y|)/q)$. Both maps are proper, so they extend to inverse homeomorphisms of the one-point compactification, fixing $\infty$. We compute entropy on this compact space.

## Theorem 1 (one-sided)

Let $q_0=(\sqrt{13}-3)/2$, the positive root of $q^2+3q-1=0$. Then

$$
\boxed{\quad (0<q\le q_0\ \text{or}\ q\ge 1/q_0)
\quad\text{and}\quad a\le1+q
\quad\Longrightarrow\quad h_{\rm top}(L_{a,-q})=0.\quad}
$$

For $0<q\le q_0$ and $a\le1+q$, the table lists every recurrent point in $\mathbb R^2$. Recurrence means $F^{n_j}z\to z$ along some $n_j\to\infty$.

| Parameter range | Recurrent points in the plane |
|---|---|
| $a\le-1-q$ | None |
| $-1-q<a<1+q$ | The fixed point $(p,p)$, where $p=1/(1+a+q)$ |
| $a=1+q$, $q<q_0$ | The segment $I_q$ defined below |
| $a=1+q$, $q=q_0$ | $I_q$ and exactly one orbit of least period three |

Here

$$
I_q=\{(x,y)\in\mathbb R^2:x,y\ge0,\ x+y=1/(1+q)\}.
$$

The segment is uncountable. Its midpoint is fixed and every other point has least period two. At $q=q_0$ the additional orbit is

$$
(-1/2,1+q/2)\longmapsto (0,-1/2)
\longmapsto (1+q/2,0)\longmapsto (-1/2,1+q/2).
$$

The compactification adds the fixed point $\infty$ in every case. The theorem leaves $a>1+q$ unclassified and gives no conclusion about membership in the boundary of the zero-entropy set.

## 1. Reduction to small $q$ and an entropy criterion

Let $H(x,y)=(qy,qx)$. Direct substitution gives

$$
H F^{-1}H^{-1}(x,y)=(1-(a/q)|x|-y/q,x)=L_{a/q,-1/q}(x,y).
$$

The extension of $H$ is a conjugacy between the indicated compactified maps. Uniform continuity in both directions preserves entropy. Also, for the orbit metric $d_n^T(z,w)=\max_{0\le i<n}d(T^iz,T^iw)$ of a homeomorphism $T$, the map $T^{n-1}$ is an isometry from $d_n^T$ to $d_n^{T^{-1}}$. Thus $T$ and $T^{-1}$ have equal entropy. For $q\ge1/q_0$, division by $q$ gives $a/q\le1+1/q$ and $0<1/q\le q_0$. This transfers the entropy conclusion alone. We prove the table directly for small $q$.

**Entropy criterion.** Suppose $T$ is continuous on a compact metric space and every recurrent point belongs to $\operatorname{Fix}(T^k)$ for a common integer $k\ge1$. Then $h_{\rm top}(T)=0$.

Here is a proof using separated sets. First, a compact set $C$ containing no recurrent point has uniformly vanishing visit frequency, meaning

$$
\sup_z \frac1n\#\{0\le i<n:T^i z\in C\}\longrightarrow 0.
$$

To see this, call a set frequent if the limsup of this expression is positive. If a finite union is frequent, one member is frequent. If $D$ is frequent, then for every $j\ge1$ some $D\cap T^{-\ell}D$ with $\ell\ge j$ is frequent. Indeed, take arbitrarily long segments having at least $\eta n$ visits to $D$ for a fixed $\eta>0$. Split each into blocks of length $m>4j/\eta$ with a possible shorter last block. Blocks containing at most $j$ visits account for at most $j\lceil n/m\rceil$ visits. For large $n$ at least $\eta n/(2m)$ blocks therefore contain two visits separated by a gap between $j$ and $m$. One such gap occurs in a positive fraction of blocks along a subsequence.

If $C_0=C$ were frequent, recursively choose a frequent compact subset $C_j$ of $C_{j-1}\cap T^{-\ell_j}C_{j-1}$ with $\ell_j\ge j$ and diameter at most $1/j$, by intersecting with a finite cover by closed balls of radius $1/(2j)$. A point $z$ common to these nested sets satisfies $z,T^{\ell_j}z\in C_{j-1}$ for every $j$. This gives recurrence in $C$, a contradiction.

Now fix a scale $\epsilon>0$. Cover $\operatorname{Fix}(T^k)$ by $B\ge1$ balls of radius $\epsilon/3$ in $d_k^T$ centered in that set. The set is nonempty on a nonempty space by the visit argument. The same centers with the same radius in $d_m^T$ still cover it for every $m$, by periodicity. For fixed $m$ the compact complement of these open balls has uniformly vanishing visit frequency. Also cover the full space by $E_m$ sets of $d_m^T$-diameter less than $\epsilon$.

In $N$ consecutive blocks of length $m$, at most $o(N)$ block starts lie in the complement, uniformly for fixed $m$, by the visit estimate over $mN$ times. Code each block start by a covering ball when possible and by a set from the full cover otherwise. There are at most $2^N B^N E_m^{o(N)}$ such names, including the choice of exceptional positions. Equal names give $d_{mN}^T$-distance less than $\epsilon$. Rounding observation length up to a multiple of $m$ bounds the exponential growth rate of separated sets by $\log(2B)/m$. Let $m\to\infty$, then $\epsilon\downarrow0$. This proves the criterion.

## 2. Bounding negative excursions

Throughout Sections 2–4 assume $0<q\le q_0<1/3$. Take arbitrary $x_{-1},x_0\in\mathbb R$. The forward states $(x_n,x_{n-1})$ satisfy

$$
x_{n+1}=1-a|x_n|-q x_{n-1}\qquad(n\ge0).
$$

For $0\le a\le A=1+q$, set

$$
D=\frac{q}{1-q-q^2},\qquad M=1+qD=\frac{1-q}{1-q-q^2}.
$$

The denominator is positive. We have $AM-1=D$ and

$$
\frac12-q(M+D)=\frac{1-3q-q^2}{2(1-q-q^2)}\ge0.
\tag{1}
$$

We prove that every forward state of a recurrent point in the plane belongs to $[-D,M]^2$.

A run is a maximal consecutive string of negative entries among $x_0,x_1,\ldots$. For a run starting at $i$ write $d_j=-x_{i+j}$ during the run and $d_{-1}=-x_{i-1}$. Put $\Delta_j=d_j-d_{j-1}$. For successive entries of the run,

$$
\Delta_{j+1}=(a-1-q)d_j+q\Delta_j-1\le q\Delta_j-1.
$$

Even for a run starting at zero, an infinite run would give $\Delta_j\le q^j\Delta_0-(1-q^j)/(1-q)$, eventually bounded above by a strictly negative constant. This contradicts $d_j>0$. Thus every run is finite.

For a run starting at $i\ge3$, assume only that $x_{i-4},\ldots,x_{i-1}\ge-R$ with $R\ge D$. Write $P=x_{i-1}\ge0$ and $M_R=1+qR$. Then

$$
P\le M_R-a|x_{i-2}|,\qquad
d_0=aP+q x_{i-2}-1\le A M_R-1 .
\tag{2}
$$

Indeed the first inequality uses $x_{i-3}\ge-R$. For $a^2\ge q$ we get $aP+q x_{i-2}\le a M_R-a^2|x_{i-2}|+q x_{i-2}\le A M_R$. For $a^2<q$ use $P\le M_R$, $x_{i-2}\le M_R$ (from $x_{i-4}\ge-R$), and $a<1$, giving $a+q\le A$.

Since $\Delta_0=d_0+P$, we obtain

$$
d_0\le D+Aq(R-D),\qquad
\Delta_0\le D+M+(A+1)q(R-D).
$$

By (1), $q(D+M)-1\le-1/2$. Thus $\Delta_1\le q(A+1)q(R-D)$ if the run continues. Induction gives $\Delta_j\le q^j(A+1)q(R-D)$ for $j\ge1$ in the run. Adding the geometric series gives

$$
d_j\le D+C(R-D),\qquad
C=Aq+\frac{(A+1)q^2}{1-q}=\frac{q(1+2q)}{1-q}<1.
\tag{3}
$$

In fact $C<5/6$ since $q<1/3$. Choose $R\ge D$ so that $-R$ bounds $x_{-1}$ and all entries in runs starting at $0,1,2$ from below. This requires only finitely many entries. At the start of every subsequent run the four preceding entries satisfy the induction hypothesis. Equation (3) gives $d_j\le R$ throughout that run, and nonnegative entries already satisfy the bound. This proves a global lower bound.

Let $R_{\ast}=\limsup_{n\to\infty}\max(0,-x_n)$. If $R_{\ast}>D$, eventually $x_n\ge-(R_{\ast}+\delta)$ for any fixed $\delta>0$. Apply (3) with $R=R_{\ast}+\delta$ to runs starting at least four indices later. Only finitely many earlier runs are omitted, each finite. Consequently $R_{\ast}\le D+C(R_{\ast}+\delta-D)$. Sending $\delta$ to zero contradicts $C<1$. Hence $\liminf x_n\ge-D$, and the recurrence gives $\limsup x_n\le1+qD=M$. For a recurrent starting point $z$, $F^{n_j}z\to z$ implies $F^{n_j+i}z\to F^iz$ for every fixed $i\ge0$. The asymptotic bounds therefore hold at each of its forward states, including both initial coordinates.

## 3. Dissipation and equality cases

For $0\le a\le A$ let

$$
p=\frac1{1+a+q},\qquad c=\frac{a+q-1}{2},\qquad
e=\frac{1+q^2-a(1-q)}2,
$$

$$
V(x,y)=(x-p)^2+2c(x-p)(y-p)+e(y-p)^2.
$$

With $d=\max(0,-x)$ one has

$$
V(x,y)-V(F(x,y))
=\frac{(1-q)(A-a)}2(x-y)^2
 +4ad\left(\frac12-qy-cd\right).
\tag{4}
$$

Center the affine extension $F_+(x,y)=(1-ax-qy,x)$ at $(p,p)$. The matrix of this branch and the matrix of $V$ in centered coordinates are

$
B=\begin{pmatrix}-a&-q\\1&0\end{pmatrix},\qquad
P=\begin{pmatrix}1&c\\c&e\end{pmatrix}.
$

Multiplication gives

$$
P-B^\top PB=
\frac{(1-q)(A-a)}2
\begin{pmatrix}1&-1\\-1&1\end{pmatrix}.
$$

Replacing $F_+$ by $F$ subtracts $2ad$ from its first coordinate. The corresponding extra drop is $4ad[1-ax-qy-p+c(x-p)-ad]$. For $d>0$, $x=-d$ and $(1+c)p=1/2$, yielding (4). For $d=0$ the correction vanishes.

Along a recurrent orbit the bracket in (4) is at least $1/2-q(M+D)$ by Section 2 and $c\le q$. Thus $V$ is nonincreasing there. A subsequence returns to its initial value by continuity, so every drop is zero. This argument requires no positive definiteness at the endpoint.

For $a<A$, the first term forces $x=y$ at every time. Successive equal-coordinate states imply a constant orbit. A negative constant would solve $(1+q-a)x=1$ with $1+q-a>0$, which is impossible. The only remaining solution is $x=y=p$.

For $a=A$ we have $c=q$. If $x<0$ occurs, equality requires $q=q_0$, $d=D$ and $y=M$ by (1) and the strict positivity of $q$. Then $D=1/2$, $M=1+q/2$, and $1-A/2-qM=(1-3q-q^2)/2=0$. Together with $AM-1=D$ this verifies the three distinct states in the theorem. Invertibility forces every orbit meeting those states to be that orbit.

If $a=A$ and all $x_n$ for $n\ge0$ are nonnegative, then

$$
x_{n+1}+x_n-\frac1A=-q\left(x_n+x_{n-1}-\frac1A\right).
$$

The quantity in parentheses tends to zero, so recurrence forces $x_0+x_{-1}=1/A$. On that line $x_1=x_{-1}$, which is therefore nonnegative. Conversely $F$ interchanges the coordinates on $I_q$. This proves the two endpoint rows.

## 4. Negative $a$

Set $t=-a>0$. For $t\ge 1+q$, we have $t|x_n|\ge(1+q)x_n$, hence

$$
x_{n+1}-qx_n\ge1+x_n-qx_{n-1}.
$$

The observable $x-qy$ increases by at least one at every step, excluding recurrence in the plane.

For $0<t<1+q$ the positive fixed coordinate is $p=1/(1+q-t)$. If $t<1-q$, the errors satisfy

$$
|x_{n+1}-p|\le t|x_n-p|+q|x_{n-1}-p|.
$$

The maximum of two successive errors contracts by a factor at most $t+q<1$ every two steps, so all forward orbits converge to $(p,p)$.

It remains to treat $1-q\le t<1+q$. With $d_n=\max(0,-x_n)$ we have

$$
x_{n+1}=1+t x_n-q x_{n-1}+2t d_n .
$$

Let $z_n$ solve this recurrence with the last term deleted and the same initial pair. The roots of $s^2-ts+q=0$ are either complex conjugates of modulus $\sqrt q<1$ or positive reals smaller than one. In the real case the product is $q<1$ and the polynomial is positive at 1. This also covers the double root, for which the homogeneous solutions have the form $(C_1+C_2n)(\sqrt q)^n$. Thus $z_n\to p$. With $G_0=1$, $G_1=t$ and $G_{j+2}=tG_{j+1}-qG_j$, induction gives

$$
x_n=z_n+2t\sum_{i=0}^{n-1}G_{n-1-i}d_i\qquad(n\ge1).
$$

We claim

$$
S=2t\sum_{j\ge0}\max(0,-G_j)<1.
\tag{5}
$$

For real roots $u,v$, $G_j=\sum_{i=0}^j u^i v^{j-i}\ge0$, including repeated roots. Otherwise put $r=\sqrt q$ and $t=2r\cos\theta$ with $0<\theta<\pi/2$. Then $G_j=r^j\sin((j+1)\theta)/\sin\theta$. The first three terms are positive since $G_2=t^2-q\ge1-3q+q^2>0$. The $j=3$ contribution is at most $2q^2$, since $G_3=t(t^2-2q)$ and $2t^2(2q-t^2)=2q^2-2(t^2-q)^2$.

For $G_j<0$, let $v=(j+1)\theta>\pi$. We have $|\sin v|\le v/4$. On $[\pi,4]$ use $v-\pi\le v/4$ and for $v>4$ use $1<v/4$. Hence $2t|G_j|=4r^{j+1}\cot\theta\,|\sin v|\le(j+1)r^{j+1}$ by $\tan\theta\ge\theta$. As $(551/1000)^4+3(551/1000)^2>1$, we have $r<551/1000$. Summing the increasing power series gives

$$
S\le 2r^4+\sum_{j\ge4}(j+1)r^{j+1}
=2r^4+\frac{r^5(5-4r)}{(1-r)^2}
<\frac9{10},
$$

where the last comparison follows by substituting $551/1000$.

Writing $K=\sup_{i\ge0}|z_i|$, the convolution gives $d_n\le K+S\max_{0\le i<n}d_i$. As $d_0\le K$, induction bounds every $d_n$ by $K/(1-S)$. Let $L=\limsup d_n$. For $\delta>0$ choose $N$ with $d_i\le L+\delta$ for $i\ge N$. The terms with $i<N$ tend to zero since $G_j\to0$. The remaining sum, including the factor $2t$, is bounded below by $-S(L+\delta)$. Thus $\liminf x_n\ge p-SL$. If $L>0$, then $\liminf x_n=-L$, contradicting $p>0$ and $S<1$. With $L=0$ we have $\liminf x_n\ge p>0$, so the trajectory eventually follows the stable affine recurrence and converges to $(p,p)$. Only that point can be recurrent.

The table now follows. For $0<q\le q_0$ and $a\le1+q$, every recurrent point on the compactification, including $\infty$, is fixed by $F^6$. Section 1 yields zero entropy for the small-$q$ range and transfers it to the reciprocal range. This proves the stated implication.
