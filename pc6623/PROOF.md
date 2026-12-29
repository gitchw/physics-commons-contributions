# Exact zero-entropy slices for the negative-b Lozi family

Write $F=L_{a,b}$, where
$$
F(x,y)=(1-a|x|+by,x),\qquad a\in\mathbb R,\quad b\ne0 .
$$
All entropies below are topological entropies on the one-point compactification, with infinity fixed. The inverse is $(y,(x-1+a|y|)/b)$, so the map is a homeomorphism and the extension is continuous. Let $Z$ be its zero-entropy parameter set.

## Results

Put $q_0=(\sqrt{13}-3)/2$, the positive root of $q^2+3q=1$.

**Theorem 1.** For $b=-q<0$ with $0<q\le q_0$ or $q\ge1/q_0$, the entire horizontal slice is
$$
(a,-q)\in Z\quad\Longleftrightarrow\quad a\le 1+q.
$$
This is an exact zero-entropy slice theorem. It does not by itself show that the line $a=1-b$ is a boundary of $Z$, because the required positive-entropy side has not been proved here.

For $0<q\le q_0$ the finite recurrent points on the zero side are exactly as follows.

| Range | Recurrent points in the plane |
|---|---|
| $a\le -1-q$ | None |
| $-1-q<a<1+q$ | The fixed point $(p,p)$ with $p=1/(1+a+q)$ |
| $a=1+q$ | The segment $x,y\ge0$, $x+y=1/(1+q)$, together with one extra orbit of least period three only when $q=q_0$ |

On the segment $F$ interchanges the coordinates. At $q=q_0$ the extra orbit is
$$
(-1/2,1+q/2)\ \longmapsto\ (0,-1/2)\
\longmapsto\ (1+q/2,0)\ \longmapsto\ (-1/2,1+q/2).
$$

The proof is a zero-entropy result only. It does not assert positive entropy to the right of the slice.

### Reduction by inversion

Set $H(x,y)=(-by,-bx)$. Direct substitution gives
$$
H F^{-1}H^{-1}=L_{a/|b|,\,1/b}.
$$
These coordinate changes extend to the compactification. Entropy is unchanged by conjugacy by uniform continuity in both directions. For a homeomorphism the length-$n$ orbit metrics of the forward and inverse maps correspond under $F^{n-1}$ by reversing the order of the observations. Thus it suffices to work with $0<|b|\le1$. The transformation preserves the comparisons between $a$ and $1+|b|$ after dividing both sides by $|b|$.

## 1. Entropy criterion

Use a compatible metric on the compactified plane. A point is recurrent if some positive iterates at times tending to infinity converge to it. We use the following standard consequence of the variational principle and Poincare recurrence. If every recurrent point of a continuous map $T$ on a compact metric space belongs to a set $K$ on which $T^k$ is the identity, then $h_{\rm top}(T)=0$. Indeed, a positive-entropy invariant probability would have positive measure-theoretic entropy. Poincare recurrence gives full measure to recurrent points, so the measure is supported on $K$, where $T^k$ is the identity and its entropy is zero, a contradiction.

## 2. Bounding negative excursions for $b=-q$

Throughout Sections 2–4 let $0<q\le q_0$. Write a forward orbit as $(x_n,x_{n-1})$, so
$$
x_{n+1}=1-a|x_n|-q x_{n-1}.
$$
For $0\le a\le A=1+q$ put
$$
D=\frac{q}{1-q-q^2},\qquad M=1+qD.
$$
We have $AM-1=D$ and
$$
\frac12-q(M+D)=\frac{1-3q-q^2}{2(1-q-q^2)}\ge0.
\tag{1}
$$
We claim every recurrent orbit has both coordinates in $[-D,M]$ at every time.

Consider a run of negative entries starting at $i$ with $P=x_{i-1}\ge0$. Let $d_j=-x_{i+j}$ during the run and $d_{-1}=-P$. If preceding entries are bounded below by $-R$, where $R\ge D$, then with $M_R=1+qR$ we have
$$
P\le M_R-a|x_{i-2}|,\qquad d_0=aP+q x_{i-2}-1\le A M_R-1 .
\tag{2}
$$
Only a short preceding history is needed. For $a^2\ge q$ the first inequality absorbs the $q x_{i-2}$ term. For $a^2<q$ use $P,x_{i-2}\le M_R$ and $a+q\le A$. The upper bounds use the recurrence, so (2) holds for $i\ge3$ given the lower bound from index $i-4$ through $i-1$.

Write $\Delta_j=d_j-d_{j-1}$. While the entries are negative,
$$
\Delta_{j+1}=(a-1-q)d_j+q\Delta_j-1\le q\Delta_j-1 .
$$
This also shows any initial negative run is finite, since the increments eventually become bounded above by a negative constant. Now
$$
d_0\le D+Aq(R-D),\qquad
\Delta_0\le D+M+(A+1)q(R-D).
$$
By (1), $q(D+M)-1<0$. Consequently $\Delta_j\le q^j(A+1)q(R-D)$ for $j\ge1$ within the run. Summing gives
$$
d_j\le D+C(R-D),\qquad
C=Aq+\frac{(A+1)q^2}{1-q}=\frac{q(1+2q)}{1-q}<1.
\tag{3}
$$
The strict inequality follows, for example, from $q\le q_0<1/3$.

Choose $R\ge D$ covering all initial entries and the finitely many runs starting before index 3. Induction over runs using (3) gives a global lower bound $-R$. If $R_*=\limsup_{n\to\infty}\max(0,-x_n)>D$, apply (3) to all sufficiently late runs with $R=R_*+\delta$. Since each run is finite, letting $\delta\downarrow0$ gives $R_*\le D+C(R_*-D)$, impossible. Hence $\liminf x_n\ge-D$ and $\limsup x_n\le M$. Recurrence and continuity give the claimed bounds for the entire forward orbit of any recurrent point.

## 3. Dissipation and the endpoint

Keep $0\le a\le A$. Define
$$
p=\frac1{1+a+q},\quad c=\frac{a+q-1}{2},\quad
e=\frac{1+q^2-a(1-q)}2,\quad
V(x,y)=(x-p)^2+2c(x-p)(y-p)+e(y-p)^2 .
$$
For $d=\max(0,-x)$, expansion of the two affine branches gives
$$
V(x,y)-V(F(x,y))
=\frac{(1-q)(A-a)}2(x-y)^2
 +4ad\left(\frac12-qy-cd\right).
\tag{4}
$$
Indeed the first term is the difference for the branch $1-ax-qy$. The actual first coordinate is smaller by $2ad$, producing the second term. Since $c\le q$, (1) makes both terms nonnegative along recurrent orbits. A nonincreasing continuous observable must be constant on such an orbit, by taking a returning subsequence.

If $a<A$, equality forces $x=y$ at every time and the orbit is fixed. The only fixed point here is $(p,p)$. If $a=A$ and a recurrent orbit has $x<0$ at some time, equality requires $q=q_0$, $d=D=1/2$ and $y=M=1+q/2$. Substitution gives the stated three-cycle. Invertibility excludes extra points feeding into it.

Otherwise the recurrent orbit at $a=A$ stays in $x\ge0$. There
$$
x_{n+1}+x_n-\frac1A=-q\left(x_n+x_{n-1}-\frac1A\right).
$$
Recurrence forces $x+y=1/A$, and both coordinates must be nonnegative since $x_1=y$ on this line. Conversely the entire indicated segment is recurrent. This proves the classification for $a\ge0$ on the zero side.

## 4. The rest of each negative-$b$ slice

Let $t=-a>0$. If $t\ge1+q$, then
$$
x_{n+1}-q x_n\ge1+x_n-q x_{n-1},
$$
so there is no finite recurrent point. For $0<t<1-q$ the errors from $p=1/(1+q-t)>0$ satisfy
$$
|x_{n+1}-p|\le t|x_n-p|+q|x_{n-1}-p|.
$$
The maximum of two successive errors contracts by a factor at most $t+q$ every two steps.

For $1-q\le t<1+q$, write $d_n=\max(0,-x_n)$ and
$$
x_{n+1}=1+t x_n-q x_{n-1}+2t d_n .
$$
The solution $z_n$ with the same initial pair and the last term deleted converges to $p$. Indeed the roots of $s^2-ts+q=0$ are either of modulus $\sqrt q$ or positive and less than one (their product is $q<1$ and the polynomial is positive at 1). With $G_0=1$, $G_1=t$ and $G_{j+2}=tG_{j+1}-qG_j$, induction gives
$$
x_n=z_n+2t\sum_{i=0}^{n-1}G_{n-1-i}d_i .
$$
We show
$$
S=2t\sum_{j\ge0}\max(0,-G_j)<1.
\tag{5}
$$
For real roots $u,v$, $G_j=\sum_{i=0}^j u^i v^{j-i}\ge0$, including repeated roots. Otherwise put $r=\sqrt q$ and $t=2r\cos\theta$ with $0<\theta<\pi/2$. Then $G_j=r^j\sin((j+1)\theta)/\sin\theta$. We have $G_2=t^2-q\ge(1-q)^2-q>0$. The contribution at $j=3$ is at most $2q^2$ since $G_3=t(t^2-2q)$. When $G_j<0$, put $v=(j+1)\theta>\pi$. Then $|\sin v|\le v/4$: on $[\pi,4]$ use $v-\pi\le v/4$, and beyond 4 use 1. Using $\cot\theta\le1/\theta$ yields $2t|G_j|\le(j+1)r^{j+1}$ for those negative terms. Thus, with $r<551/1000$,
$$
S\le 2r^4+\sum_{j\ge4}(j+1)r^{j+1}
=2r^4+\frac{r^5(5-4r)}{(1-r)^2}<\frac9{10}.
$$
The last bound follows by substitution at $551/1000$ in the increasing series.

The convolution gives $d_n\le\sup_i |z_i|+S\max_{i<n}d_i$ for $n\ge1$, so the negative parts are uniformly bounded. The kernel is absolutely summable. Splitting off finitely many old inputs and taking a lower limit now gives $\liminf x_n\ge p-S\limsup d_n$. If $\limsup d_n>0$ the left side is $-\limsup d_n$, impossible. Thus the orbit is eventually positive and the stable linear recurrence gives convergence to $p$.

Sections 2–4 and the fixed point at infinity exhaust recurrence. The criterion of Section 1 applies with $k=6$. This proves Theorem 1.
