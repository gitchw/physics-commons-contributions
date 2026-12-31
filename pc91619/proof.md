# A cube-root remainder for the joint query budget of exact unitary transposition

[Denis Titov, submission 16103](https://github.com/OpenRSI-Foundation/physics-commons/issues/16103) already gives the affirmative answer to [PC-91619](https://openrsi.foundation/openrsi-physics/commons/p/PC-091619/). His [fixed proof, Sections 1–5](https://github.com/DTitovAI/physics-commons-research/blob/b3df9b53770cca7a20291c2c52059a2a028ff195/pc-91619/proof.md) gives both leading constants. Its delivery estimate also has a cube-root remainder by the bounds of Zhang, Tang and Wang. Here we quantify the **total and post-delivery** costs. Section 7 compares the two constructions, proves a limitation of the fixed proof's parameter choices and shows that the new displacement loss has optimal order for the stated class of profiles.

**Theorem.** Put $X=\ln d$. There is one family of fixed-order circuits with

$$
q=dX/4+O(dX^{1/3}),\qquad Q=dX/2+O(dX^{1/3}).
$$

After $q$ ordinary queries the data leave permanently in the exact state $U^T|\psi\rangle$. At $Q$ the entire workspace is in $(\det U)^W|0\rangle$, with $W=(Q-1)/d$. All errors in the estimates below concern the existence of nonnegative weights or the query counts. No error in a state or gate is allowed.

The starting point is [Zhang, Tang and Wang, arXiv:2612.48792v1](https://arxiv.org/html/2612.48792v1), denoted by ZTW. Their Appendix D.7 uses one atom per variable short sweep. The limiting ratio of successive scales in that construction is four. Titov reaches any fixed log-scale shift below four and sufficiently close to it, then passes to a diagonal sequence. We superpose atoms **in amplitude** and use a variable log slope to achieve shift $4-1/n^2$ over log span $O(n)$ with explicit margin, for $n=\lfloor X^{1/3}\rfloor$. We change the stage sizes and both end connections to keep the extra cost at $O(n)$ columns. The full-column prefix, physical compensation, compilation and record erasure are from ZTW. We give the interface details since optimizing the two times separately would not prove the theorem.

## 1. Ingredients and clocks

Here are the results from ZTW used below. Section numbers refer to version 1. Columns are listed by height. A mark denotes an addable cell, and a schedule transports nonnegative weights of marked diagrams. The initial diagram has one column of height $d-1$, marked there. Each layer adds one cell. Its physical time before the addition is the current cell count minus $d-1$.

* By Theorem 2 and Appendix A.8, a schedule ending at each occupied parent with the prescribed conditional law $p_i$ on its legal marks compiles to an exact transpose. This law is the dimension of the representation after adding at $i$, divided by $d$ times the parent dimension. Fixed isometries align the frames of successive layers by equality of their Gram kernels. One layer uses one unconditional call on a single wire, even if many moves carry weight. When the parent has a full first column, deleting it gives the record diagram. We use the canonical choice of terminal frame.
* In the full-column construction (Proposition 7 and Lemma 8), put $n=\lfloor X^{1/3}\rfloor$. For sufficiently large $d$, a chain of $N_0$ joins reaches the atom $A^{[b]}$ with $b=\lceil d/2\rceil$ and $N_0d+1\le d(X/4+5\cdot10^{10}n)$. Indeed the partial-chain hypothesis $d\le C(d-b)$ holds with $C=3\le n$. Throughout we take $d$ sufficiently large for Lemma 8, in particular $n\ge 10^6$. Appendix B.4 permits two more joins from index $a$ to index $b'>a$ if $b'\le2a$ and $d+1-a\le2(d+1-b')$. We may also repeat an atom for one join. Its exit cut vanishes through its index, and beyond that index the target entrance prefix is one (B.2). After $N$ joins with final index $b_{\star}$, the last array emits at times $Nd+1+h$, with $N+1$ full columns and a single active mark at height $0\le h\le d-b_{\star}$. This last array is counted in those times.
* Below the full columns we use the short sweeps of B.7–B.11. A list $P$ of previously frozen columns is followed by active heights $(a,t)$ with $0\le t\le a\le m$. A bundle at one active mark has the exact shares $p_i$ at the frozen marks and the remaining weight at that active mark. A short sweep receives bundles on the left at $(a,0)$ and emits at $(m,t)$ with column $m$ newly frozen and the next active mark at height $t$. This is the next sweep's input position $(t,0)$, at the same time.

For a law $D$ on integer heights write $C_D(i)=\sum_{a<i}D_a$. An incoming law $D$ can supply $E$ if $C_D(i)\ge C_E(i)$ at every integer cut and both have unit mass. The carry to height $i$ is this difference. Compensated vertical moves implement the carry, updating the older shares exactly (B.7 and B.11). We use this only when the incoming maximum height fits the receiving sweep.

**Short-sweep guarantee.** In the ideal triangular array of B.8 the amplitudes $H_{a,t},V_{a,t}$ obey the inverse rotation

$$
H_{a,t}=c H_{a,t+1}+s_g V_{a+1,t},\qquad
V_{a,t}=c V_{a+1,t}-s_g H_{a,t+1},
\quad s_g=1/(a-t+1),\quad c=\sqrt{1-s_g^2},
$$

with the missing horizontal successor zero at a tie. The ideal entrance and exit laws are $F_a=H_{a,0}^2$ for $0\le a<m$ and $G_t=V_{m,t}^2$ for $0\le t<m$, normalized to mass one.

Take $1000\le m<d$. Starting at the nearest frozen column, the heights in $P$ are at least $3m/2$ and increase by factors at least $3/2$ toward the left, all below $d$. The list can be empty. Suppose the exit support is $0\le t<\ell\le m$, with $3t\le2m$ and $G_t\ge1/m$ throughout it. Then Lemma 10 and its proof in B.9 give a physical entrance $E$ on $0,\ldots,m$ and exit $D$ on $0,\ldots,\ell-1$ with

$$
C_E(i)\le C_F(i)+1/(10m)\quad(1\le i\le m),
\qquad C_D(i)\ge(1-24/m)C_G(i)\quad(1\le i\le\ell).
\tag{1}
$$

The second estimate uses $v_t\ge(1-4\varepsilon)G_t$ with $\varepsilon=6/m$ in B.9, also used before rounding in D.7. For empty $P$, an ideal zero at $a<m$ remains zero at the physical entrance. These bounds apply to **any** ideal array satisfying the hypotheses. The physical construction works backwards, prescribing the ideal active outputs with a common scaling, putting nonnegative remainders on separate flags, and installing the new frozen share with an exit carry. It implements exact bundles. In particular there is no accumulation of approximation error along a chain of joins.

## 2. Exact formulas for a coherent combination

Titov Section 2 gives the corresponding weighted variance formula for a prescribed exit. We give its pairwise form to control the two edge laws under simultaneous changes of the grid, coefficients and stage size.

For $M=m+1$, use integer knots $1\le z\le m$ and put

$$
L(i)=\ln\frac{i}{M-i},\qquad L(0)=-\infty,\qquad L(M)=+\infty .
$$

The ideal atom of B.11 with parameter $u=z-1$ has edge amplitudes

$$
H^{(z)}_{a,0}
=\frac{\sqrt{Mz/(M-z)}}{\sqrt{(a+1)(a+2)}}\,\mathbf 1_{a+1\ge z},
\qquad
V^{(z)}_{m,t}
=\frac{\sqrt{M(M-z)/z}}{\sqrt{(m-t)(m-t+1)}}\,\mathbf 1_{t<z}.
\tag{2}
$$

Take any finite sum of these arrays with positive coefficients $w_j$ at knots $z_j$. Linearity preserves every ideal rotation. We will normalize **after** taking the sum.

For a finite positive measure $\mu$ of compact support on the log axis define two amplitudes

$$
h(x)=\int_{u\le x} e^{(u-x)/2}\,d\mu(u),\qquad
g(x)=\int_{u>x}e^{(x-u)/2}\,d\mu(u).
$$

Use $\mathcal F_\mu(x)=\int_{-\infty}^x h^2$ and $\mathcal G_\mu(x)=\int_{-\infty}^x g^2$. Their common total is $Z_\mu$. By integrating pairs of terms, the kernels to integrate against $d\mu(u)d\mu(v)$ are, respectively,

$$
K_F=[k-e^{(u+v)/2-x}]_+,\qquad
K_G=\min\{k,e^{x-(u+v)/2}\},\qquad
k=e^{-|u-v|/2},
\tag{3}
$$

where the kernel of $Z_\mu$ is $k$ and $[b]_+=\max(b,0)$. These kernels are globally Lipschitz with an absolute constant. For example, in $K_F$ the subtracted exponential may first be capped at one. The same cap works in $K_G$.

For **any** common shift $b$ put $\mu=\sum_j w_j\delta_{L(z_j)+b}$. The exact normalized discrete laws of (2) satisfy

$$
C_F(i)=\mathcal F_\mu(L(i+1)+b)/Z_\mu,\qquad
C_G(i)=\mathcal G_\mu(L(i)+b)/Z_\mu .
\tag{4}
$$

Indeed for a pair $z_j,z_k$, the first reciprocal sum runs from $a+1=\max(z_j,z_k)$ to $i$, giving $[1/\max(z_j,z_k)-1/(i+1)]_+$. The second runs over $0\le t<p$ with $p=\min(i,z_j,z_k)$, giving $1/(M-p)-1/M$. Multiplication by the two corresponding numerators in (2) gives (3) with exactly the arguments in (4). The full totals are $Z_\mu$. The offset by one in the first argument will matter at small cuts.

## 3. A positive profile with a uniform window inequality

Put $\delta=n^{-2}$, $\sigma=4-\delta$ and $r=e^\sigma$. We construct a measure $\nu$ on $[0,T]$, with $T=\Theta(n)$, such that for all real $x$,

$$
\mathcal G_\nu(x)-\mathcal F_\nu(x+\sigma)
\ \ge\ c_1\delta\,p(x)^2,\qquad p=h+g,
\tag{5}
$$

for an absolute $c_1>0$. The identity underlying this step is the log-coordinate energy identity of ZTW B.3, in the orientation of increasing height. We need strict control of every cut as well as a positive combination of atoms.

First, for $|a|\le1/2$, $n\ge4$, write

$$
J_s(a)=(1/2-a)^2\int_0^s e^{2at}\,dt .
$$

We claim that

$$
1-J_\sigma(a)\ge c_0(a^2+\delta),\qquad c_0=e^{-4}/16 .
\tag{6}
$$

For $b=2|a|\in(0,1)$, direct evaluation gives

$$
1-J_4(a)=
\frac{(1+b)^2}{4b}
\left(1-e^{-4(\operatorname{arctanh} b-b)}\right)
\begin{cases}1 & a>0,\\ e^{-4b}& a<0.\end{cases}
$$

Here $\operatorname{arctanh} b-b\ge b^3/3$ by integration. Concavity gives $1-e^{-4b^3/3}\ge (1-e^{-4/3})b^3\ge b^3/2$. Thus $1-J_4(a)\ge e^{-4}a^2/2$, including the endpoints and zero by continuity. If $|a|\le1/4$, deleting the last $\delta$ of the integral saves at least $e^{-2}\delta/16$. Otherwise $\delta\le a^2$. This proves (6).

Fix $\kappa=10^{-8}$. Let $\alpha$ be $1/2$ to the left of zero, follow

$$
\alpha'=-\kappa(\alpha^2+\delta),\qquad \alpha(0)=1/2
$$

until it hits $-1/2$ at $T=2n\arctan(n/2)/\kappa$, and be constant thereafter. The profile

$$
p(x)=\exp\left(\int_{T/2}^x\alpha(y)\,dy\right)
$$

has maximum one by symmetry of the slope about $T/2$. On $[0,T]$ it is at least $e^{-T/4}$. It is continuously differentiable and piecewise twice differentiable. Use the measure of density

$$
f=p/4-p''=(1/4-\alpha^2-\alpha')p .
$$

It vanishes outside $[0,T]$, with no endpoint masses because $p'$ is continuous. Almost everywhere inside, $\kappa\delta e^{-T/4}\le f\le1$. For $\nu=f\,dx$, the one-sided integrals in Section 2 are exactly

$$
h=p/2-p',\qquad g=p/2+p'.
$$

This follows from $h'+h/2=f$ and $g'-g/2=-f$ with zero left and right boundary values, respectively. Consequently $g^2-h^2=(p^2)'$ and $\mathcal G_\nu(x)-\mathcal F_\nu(x)=p(x)^2$.

To bound the displaced cut, put $a=\alpha(x)$ and $D=a^2+\delta$. The absolute derivative of $\ln(\alpha^2+\delta)$ is at most $\kappa$ almost everywhere. For $0\le t\le4$ we have

$$
0\le a-\alpha(x+t)\le4\kappa e^{4\kappa}D\le8\kappa D,
\qquad p(x+t)\le p(x)e^{at}.
$$

Since $0\le1/2-a\le1$ and $8\kappa D\le1$, replacing $1/2-a$ by $1/2-a+8\kappa D$ increases its square by at most $24\kappa D$. We obtain

$$
\frac{\int_x^{x+\sigma}h(y)^2\,dy}{p(x)^2}
\le J_\sigma(a)+96e^4\kappa D
\le 1-(c_0/2)D .
$$

Here $96e^4\kappa<c_0/2$. Subtracting this integral proves (5) with $c_1=c_0/2$.

## 4. Finite stages and all physical joins

Let $R=e^T$ and $B=\lceil e^{10T}\rceil$. Split $[0,T]$ into $J=\lceil T e^T\rceil$ equal intervals, with midpoints $u_j$. In increasing order use the exact mass $w_j$ of $\nu$ on interval $j$ for $1\le j\le J$. Each interval has length between $e^{-T}/2$ and $e^{-T}$ for large $n$. All these numbers depend only on the dimension. There are finitely many, with

$$
\sum_j w_j\le T,\qquad w_J\ge(\kappa\delta/2)e^{-5T/4}.
\tag{7}
$$

For real scale $s\ge B$ take

$$
m=\lfloor Bs\rfloor,\qquad M=m+1,\qquad
z_j=\lceil s e^{u_j}\rceil,\qquad b=\ln(M/s).
$$

Use (2) with coefficients $w_j$ and normalize. We restrict to $m<d$. Let $\mu_s$ be the measure used in (4), and $Z_s=Z_{\mu_s}$. For any positive integer argument below $M$ the shifted coordinate is

$$
L(i)+b=\ln(i/s)-\ln(1-i/M).
\tag{8}
$$

In particular $z_J\le Rs+1$, so $z_J<m$ and $3(z_J-1)\le2m$ for all sufficiently large $n$. Rounding and the second term in (8) displace a midpoint by $O(1/s+R/B)=O(e^{-9T})$. Moving every point of its interval to this shifted knot displaces it by $O(e^{-T})$. By the Lipschitz bounds in (3) and the total mass bound, uniformly in $s$ and in the real argument,

$$
|\mathcal F_{\mu_s}-\mathcal F_\nu|+
|\mathcal G_{\mu_s}-\mathcal G_\nu|+
|Z_s-Z_\nu|=O(T^2 e^{-T}).
\tag{9}
$$

Each $Z_s$ is positive and at most $T^2$. For $0\le t<z_J$, just the last atom's square in (2) gives

$$
G_t\ge\frac{w_J^2}{Z_s}\frac{M-z_J}{m z_J}
\ge\frac{e^{-5T}}{s}
\tag{10}
$$

for large $n$, since $(M-z_J)/m\ge1/2$, $z_J\le2Rs$, and $T=\Theta(n)$. Indeed the lower bound before simplifying is $\kappa^2\delta^2 e^{-7T/2}/(16 T^2s)$, and every other contribution is nonnegative. Beyond this range the exit vanishes. Thus $\ell=z_J$ and $G_t\ge1/m$ throughout the required support. This verifies the lower mass hypothesis even at the last nonzero height.

**Consecutive scales.** Use old scale $s$ and new scale $s'=s/r\ge B$, with sizes $m,m'$. The ratio of sizes tends uniformly to $e^4$, hence exceeds $3/2$. Also $m'>z_J$ for large $n$. Whenever the preceding frozen heights satisfy the required separation, apply (1). We prove $C_{D_{\rm old}}(i)\ge C_{E_{\rm new}}(i)$ for every cut. It suffices to handle $1\le i<z_J$ as the old exit has then reached mass one at the next cut.

If $i<s/(2r)$, then $i+1<s'$ for large $n$, so the new ideal entrance prefix is zero. By (1) and (10),

$$
C_{D_{\rm old}}(i)\ge (1-24/m)e^{-5T}/s
>1/(10m')\ge C_{E_{\rm new}}(i).
$$

For $s/(2r)\le i<z_J$, put $x=\ln(i/s)$. Then $-\ln(2r)\le x\le T$. The old exit coordinate is $x+O(R/B)$, and the new entrance coordinate is

$$
x+\sigma+\ln(1+1/i)-\ln(1-(i+1)/(m'+1))
=x+\sigma+O(e^{-9T}).
$$

All constants are uniform since $r\le e^4$. Equation (4), followed by (9) and the Lipschitz bounds, gives

$$
\begin{aligned}
Z_s C_{G_{\rm old}}(i)&=\mathcal G_\nu(x)+O(T^2e^{-T}),\\
Z_s C_{F_{\rm new}}(i)&=\mathcal F_\nu(x+\sigma)+O(T^2e^{-T}).
\end{aligned}
$$

For the second equality we first use $Z_{s'}$, then change it to $Z_s$ at cost at most $|Z_s-Z_{s'}|$, because a normalized prefix is at most one. No inverse small normalization enters the error. Applying (1) costs at most $T^2(24/m+1/(10m'))$ in these units. On this whole range $p(x)^2\ge e^{-T/2}/(2r)$, using the left exponential tail when $x<0$. Therefore (5) yields

$$
Z_s\big(C_{D_{\rm old}}(i)-C_{E_{\rm new}}(i)\big)
\ge \frac{c_1\delta}{2r} e^{-T/2}
-O(T^2e^{-T})-T^2\left(\frac{24}{m}+\frac{1}{10m'}\right)>0
$$

for sufficiently large $n$. Both sizes are at least $\lfloor B^2\rfloor$. This proves every required physical inequality with a threshold independent of the stage index. Only the proof of nonnegativity used limiting estimates. Each actual carry uses the exact difference of the physical prefixes.

## 5. The two ends, the clock and the width

Take $s_0=d/(2B)$ and $s_j=s_0 r^{-j}$ down to the last scale $s_{\rm last}\ge B$. Such scales exist for all sufficiently large $d$, since $\ln B=O(n)=o(X)$. The largest size is $\lfloor d/2\rfloor$. Every physical stage sees the necessary separation by construction.

**First join.** Extend the full-column prefix of Section 1 to index $b_{\star}=d-\lfloor s_0/2\rfloor$. For $D_0=d+1$, successively replace $D_0-a$ by

$$
\max\{D_0-b_{\star},\,\lceil(D_0-a)/2\rceil\}
$$

until the target is reached. Each step satisfies both two-join conditions since $a\ge\lceil d/2\rceil$. There are $O(\ln B+1)=O(n)$ such steps. Use the minimum number of repetitions of the final atom needed for $N\ge\lceil X/4\rceil$, hence $N=X/4+O(n)$. Every exit height is at most $\lfloor s_0/2\rfloor$. The first ideal entrance has no weight below $z_1-1\ge s_0-1$, and there are no older frozen columns. The support assertion of Lemma 10 places all physical entrance weight at or above that threshold, including any bypass at $m$. Thus the incoming law supplies the first stage by vertical carries.

**Last join.** Let $P_{\star}$ be the least power of two at least $e^{6T}s_{\rm last}$. Append the dyadic stages of ZTW B.11 with parameters $P_{\star},P_{\star}/2,\ldots,1$ and sizes $2000(u+1)$ for parameter $u$. We choose this enlarged starting parameter to pay for the physical entrance correction. The first such size $m_{\rm tail}=2000(P_{\star}+1)$ is below two thirds of $\lfloor B s_{\rm last}\rfloor$ for large $n$, and $P_{\star}$ exceeds every last exit height. For every cut $1\le i<z_J$ of the last variable stage the new ideal entrance prefix is zero. The actual entrance correction from (1) fits under the physical exit bound from (1) and (10) because

$$
1/(10m_{\rm tail}) < (1-24/m)e^{-5T}/s_{\rm last} .
$$

For all larger cuts the old prefix is one. This gives the exact join, including every small cut. The B.11 proof for subsequent ratios two uses only the size, parameter, and frozen-list separation conditions in Lemma 10, so applies unchanged. In detail, from $2u$ to $u$ the old prefix is at least $(24/25)0.99\,i/(2u+1)$ for $1\le i\le 2u$. The new ideal prefix is zero for $i\le u$ and at most $1.01(1-u/i)$ otherwise. Adding $1/(20000(u+1))$ still fits the old prefix by the B.11 inequality. The last sizes $2000,1000$ of B.11 use ideal exits $(2/3,1/3)$ and $(1)$, with ideal entrance mass at zero at most $17/50$ and $51/100$, respectively. At the only nontrivial cut, the available physical prefixes are at least $(24/25)0.99/2$ and $(24/25)2/3$, sufficient even after the corrections in (1). The last physical exit is concentrated exactly at height zero. All frozen shares are exact and the first empty column gets the remaining probability, giving the required terminal law.

**Counting.** Let $K$ count all short stages, including the two fixed ones, and $S$ be the sum of their sizes. We have $B\le s_{\rm last}<rB$, so the tail adds $O(\ln P_{\star}+1)=O(n)$ stages. Consecutive sizes throughout decrease by a factor at least $3/2$, whence $S=O(d)$. More precisely, the number of variable scales is one plus the integer part of $\ln(s_0/B)/\ln r$. Thus

$$
K=\left\lfloor\frac{X-\ln 2-2\ln B}{4-n^{-2}}\right\rfloor+1+O(n)
=X/4+O(n)
$$

because $X/n^2=O(n)$. After $N+1$ full columns, an active pair $(a,t)$ with older frozen heights $P$ has clock

$$
Nd+1+\sum_{h\in P}h+a+t.
$$

At this clock the frozen list is ordered by construction. Freezing and passing to the next pair preserve the diagram, mark law and time. Carries consume one slot per increment. In a stage of size $m$ and exit support through $\ell-1$, the last move finishes by its base time plus $m+\ell-1$ (B.9–B.11). The next size is at least $\ell-1$ at every join, and the final $\ell$ is one. Adding the moves at equal times thus gives a single schedule with only the initial source and a common terminal time. No branch needs an idle oracle or an extra preparation call.

There is **one** terminal parent, having $N+1$ full columns followed by the $K$ positive frozen heights. After the first full column is deleted the record diagram $\lambda$ has

$$
|\lambda|=Nd+S=q-1,\qquad W=\lambda_1=N+K,\qquad q=Nd+1+S .
$$

Here $\lambda_1$ denotes its first row length. This counts the entire support. There are no low-probability sectors to discard.

## 6. What is delivered and what is reset

Apply the compilation of ZTW Theorem 2, choosing the canonical terminal frame of A.8 and D.1. With $V=U_\lambda$ the irreducible unitary matrix in a fixed basis and $D_\lambda$ its dimension, the state at $q$ is, up to the indicated fixed encodings,

$$
\frac{\operatorname{vec} V}{\sqrt{D_\lambda}}\otimes U^T|\psi\rangle,\qquad
\operatorname{vec}V=\sum_{a,b} V_{ab}|a\rangle|b\rangle .
$$

All scratch space can be padded in fixed zero states. In particular on a maximally entangled input the data and untouched reference have exactly the target pure joint state, independent of the first factor. The data wire is removed here. Neither it nor any reference is acted on in the following steps.

For completeness the eraser in ZTW Proposition 21 uses the representation $(\det U)^W\overline{V}$, with entrywise conjugation in the indicated basis. Its highest weight $(W-\lambda_d,\ldots,W-\lambda_1)$ is nonnegative and has size

$$
a_{\star}=dW-|\lambda|=dK-S .
$$

Thus it occurs in the $a_{\star}$-fold tensor power of the defining representation. A fixed isometric encoding of the second matrix index into that summand, $a_{\star}$ unconditional forward queries on its tensor factors in fixed order, and the inverse fixed encoding on the invariant image implement that matrix. No adjoint or conjugate oracle is invoked. The identity $(I\otimes\overline V)\operatorname{vec}V=\operatorname{vec}I$ leaves a fixed vector times $(\det U)^W$. A fixed unitary maps the vector to the initial workspace. The encodings extend to unitaries with zero padding and return the padding, including reset registers, to zero. Preallocating these finite registers at time zero gives a fixed pure initial state for the entire circuit.

The same circuit therefore has

$$
q=Nd+1+S=dX/4+O(dX^{1/3}),\qquad
Q=q+a_{\star}=1+dW=dX/2+O(dX^{1/3}).
$$

The reset alone uses $dX/4+O(dX^{1/3})$ calls. Thus we retain the improvement from $1/4+1/\ln 4$ in ZTW Appendix D to $1/2$ in Titov's submission and obtain a quantitative remainder for the joint budget. ZTW Theorem 1 gives the matching separate leading lower bounds, as a circuit with early release can also be run with the delivered data held untouched until completion. For any dimensions below the asymptotic range one can take a finite clean circuit from ZTW B.4 with delivery at completion, and one ordinary call suffices for $d=1$. The construction makes no claim of efficient gate synthesis, small memory, or optimal integer budgets in individual dimensions.

## 7. Comparison with the earlier simultaneous solution

Throughout this section "Titov" means [the proof pinned in issue 16103](https://github.com/DTitovAI/physics-commons-research/blob/b3df9b53770cca7a20291c2c52059a2a028ff195/pc-91619/proof.md). Write $c$ for a log-scale shift. Sections 3–5 of that proof work at each fixed $3<c<4$, then let $c$ approach four by unspecified dimension thresholds. Both constructions use a closely related profile test. We first bound its speed in terms of its available log span. Then we show why the linear slope and array sizes of that fixed proof incur a larger error. These restrictions concern particular constructions, with no assertion of a second-order lower bound for arbitrary quantum circuits.

### 7.1. A finite-span bound for the common test

Suppose a nonzero real $g\in L^2(\mathbb R)$ equals $A e^{y/2}$ on $y<0$ and vanishes for $y>Y$, with $Y>0$. Define

$$
p(y)=\int_0^\infty e^{-t/2}g(y-t)\,dt .
$$

Assume for almost every $y$ that

$$
\int_{y-c}^{y}g(u)^2\,du\le p(y)^2.
\tag{11}
$$

This is the non-strict form of Titov's (4). It also follows from (5) for our profile with $Y=T$ and $c=\sigma$. Indeed $p'+p/2=g$ in either notation, and $\mathcal G_\nu-\mathcal F_\nu=p^2$ converts (5) at $x=y-\sigma$ into (11) with slack. Our $g$ has the specified tails.

We claim

$$
c\le\frac{4}{1+4\pi^2/(Y+8)^2}.
\tag{12}
$$

Integrating (11) gives $c\|g\|_2^2\le\|p\|_2^2$. The convolution is locally absolutely continuous with $p'=g-p/2$. On the exterior half-lines $p$ is proportional to $e^{y/2}$ on the left and $e^{-y/2}$ on the right. The boundary terms therefore vanish and

$$
\|g\|_2^2=\|p'\|_2^2+\tfrac14\|p\|_2^2 .
$$

Replace each exterior tail of $p$ by a straight segment of length four ending at zero. For endpoint value $v$, the derivative energy stays $v^2/4$, and the squared norm increases from $v^2$ to $4v^2/3$ or stays zero. The resulting function has zero endpoints on an interval of length $Y+8$. The interval Dirichlet inequality gives $\|p'\|_2^2\ge\pi^2\|p\|_2^2/(Y+8)^2$. To see the inequality directly, translate the interval to $[0,L]$ and expand the integral of $(u'-(\pi/L)\cot(\pi t/L)u)^2$ for the modified function $u$. Integration by parts gives $\int (u')^2-(\pi/L)^2\int u^2$, with zero boundary terms because the new ends are linear. Combining the inequalities proves (12).

Thus the loss $4-c$ is at least of order $Y^{-2}$ for long spans. Section 3 realizes $4-c=n^{-2}=\Theta(T^{-2})$. This matches the **order** of the best possible span dependence under (11).

### 7.2. The linear slope in the pinned proof

Use $B_0$ for the length called $B$ in Titov Section 3. There the log slope of $g$ decreases linearly from $1/2$ to $-1/2$ over $[0,B_0]$, and $Y=B_0+c$. By (12) approaching $c=4$ forces $B_0$ to diverge. At the midpoint $y=B_0/2$,

$$
g(y-t)/g(y)=e^{-t^2/(2B_0)}\quad (0\le t\le B_0/2).
$$

The ratio is at most one thereafter. Dividing (11) by $g(y)^2$ and expanding gives, uniformly for $3<c<4$ and large $B_0$,

$$
c-\frac{c^3}{3B_0}+O(B_0^{-2})
\le \left(2-\frac{8}{B_0}+O(B_0^{-2})\right)^2 .
$$

For the left side integrate $e^{-t^2/B_0}$ up to $c$. On the right, integrate $e^{-t/2}(1-t^2/(2B_0))$ on the positive half-line, using $\int_0^\infty t^2e^{-t/2}\,dt=16$. The Taylor remainder is bounded by the integral of $t^4 e^{-t/2}/(8B_0^2)$ through $B_0/2$. Both the true tail and the removed polynomial tail are exponentially small up to polynomial factors. The test holds at the midpoint by continuity. Consequently

$$
4-c\ge\frac{32-c^3/3}{B_0}-O(B_0^{-2})
\ge\frac{32}{3B_0}-O(B_0^{-2}).
\tag{13}
$$

The variable slope of Section 3 changes particularly slowly as it passes through zero. This is where the $a^2+\delta$ dependence in (6) is needed.

### 7.3. Consequences for the pinned schedule

We keep exactly the size law, cutoff, geometric scales and dyadic ending of Titov Sections 4–5. The following comparison even permits $c$ and $B_0$ to vary with dimension subject to those conditions. Denote the last geometric scale by $s>1$, the size by $m=\lceil s(1+\ln s)^{1/5}\rceil$, and set $D=m+1$. Write $R_0=e^{B_0+c}$. The occupied exit ends at index $\ell$, the largest $j\le m$ with $Dj/(D-j)\le R_0s$. The support requirement $3(\ell-1)\le 2m$ with $m\ge1000$ gives $\ell+1\le 3D/4$. Hence

$$
R_0s < \frac{D(\ell+1)}{D-\ell-1}\le 3D .
$$

Since $s\le d$, this forces $B_0+c\le \tfrac15\ln(1+X)+O(1)$. Equations (12) and (13) imply $4-c=\Omega(1/\ln X)$, using (12) for bounded $B_0$ and (13) above a fixed threshold.

The initial scale in that proof is $s_0=d/[4(1+X)^{1/5}]$. There are $1+\ln(s_0/s)/c$ geometric stages. The dyadic tail starts at a power of two at least $\ell$, and $\ell\ge\lfloor s/2\rfloor$ because $D\ge s$ and $R_0>1$. Its length is at least $\ln s/\ln 2-O(1)$. The coefficient $1/\ln 2$ is larger than $1/c$, and $1/c-1/4=(4-c)/(4c)$. Since $\ln s_0=X-O(\ln X)$, the number $J_{\rm old}$ of positive frozen columns satisfies

$$
J_{\rm old}\ge\frac{\ln s_0}{c}-O(1)
\ge \frac{X}{4}+\Omega\left(\frac{X}{\ln X}\right).
$$

The sum of all their heights is uniformly $O(d)$ by the separation condition. The exact reset count for this record, $dJ_{\rm old}$ minus that sum, is therefore at least $dX/4+\Omega(dX/\ln X)$. ZTW Appendix A.1 gives $q/d\ge X/4-(7/4)\ln X-22$ for large $X$. Together with the upper bound on the full prefix in Titov Section 1 and the height sum, this already places the earlier delivery within $O(dX^{1/3})$ of $dX/4$. Its **total** count, however, is at least

$$
dX/2+\Omega(dX/\ln X)
$$

under the choices just specified. This is consistent with the leading-order result in issue 16103. The new bound in Section 6 improves that remainder to $O(dX^{1/3})$ by changing both the profile and the size regime. It does not establish the optimal remainder over all schedules.
