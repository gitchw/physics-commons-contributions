# Total variation cutoff on the wired comb

## 1. Statement and outline

Let $n\ge 1$, $m=2n+1$ and $L=n+1$, so $m=2L-1$. Take the comb in the square $[-n,n]^2$ with every exiting edge wired to the sink, keeping its multiplicity. In particular, there is a sink edge at each vertical tip and one at each end of the horizontal backbone. The backbone degrees are four and the other nonsink degrees are two. At each discrete step independently choose one of the $m^2$ nonsink vertices uniformly, add one grain there and stabilize. Write $d_m(t)$ for the maximum total variation distance to the uniform law over recurrent starts, as in [PC-91400](https://openrsi.foundation/openrsi-physics/commons/p/PC-091400/).

**Theorem.** With natural logarithms put

$$
B_m=\frac54\log m-\frac12\log\log m.
$$

Then

$$
\lim_{b\to\infty}\limsup_{m\to\infty} d_m(\lceil m(B_m+b)\rceil)=0,\qquad
\lim_{b\to\infty}\liminf_{m\to\infty} d_m(\lfloor m(B_m-b)\rfloor)=1.
$$

Throughout, $m$ runs through odd integers and times with a fixed shift are taken for sufficiently large $m$. Consequently, for every fixed $0<\varepsilon<1$,

$$
t_n(\varepsilon)=m B_m+O_\varepsilon(m).
$$

In particular the ratio in PC-91400 tends to one. Moreover, for every sufficiently small fixed $\varepsilon>0$,

$$
t_n(\varepsilon)-t_n(1-\varepsilon)=\Theta_\varepsilon(m).
$$

We do not identify a limiting profile.

Call each vertical path from a backbone vertex to the sink an arm, excluding its endpoints when counting vertices. A Fourier mode can have a nonzero integer winding label on just one arm if a compensating potential is placed along the backbone. About $m^{1/4}/\sqrt{\log m}$ choices per column retain nearly the same magnitude at the transition. The lower bound uses these choices together. For the upper bound we sum over all the integer windings, including close clusters. The key estimate controls the distance of one inverse-matrix column from the span of earlier ones using a local test function.

## 2. Coordinates for the characters

Here is a short justification of the group method of Jerison, Levine and Pike [JLP, §2], with the sampling law specified above. The commuting addition-and-stabilization maps on the recurrent class are permutations. Indeed the image of each map is nonempty and invariant under every addition, so it is the whole class by irreducibility. They generate a transitive abelian permutation group. Its action is free since a permutation in the group fixing one point fixes every point. Choosing any recurrent state as origin thus identifies the class with this group. All starting distances agree by translation.

A character assigns phases $e(h_v)$ to these generators, where $e(u)=\exp(2\pi i u)$. We set $h_{\rm sink}=0$. For the reduced graph Laplacian $\Delta$ (degree minus adjacency), the condition is precisely

$$
\Delta h=0\pmod 1.
$$

Necessity follows by adding a full degree at a vertex and toppling it once, which has the effect of adding once at each neighbor with multiplicity, discarding sink grains. Conversely, for such an $h$, the function $e(\sum_v h_v(\eta_v-\eta_v^0))$ relative to the chosen origin $\eta^0$ is unchanged by topplings and acquires the prescribed phase at each addition. This gives a character because the generators reach every state. In particular distinct generator phases give distinct characters. With $\chi_h$ denoting the resulting character, the step expectation and the Fourier upper bound are

$$
\lambda_h=m^{-2}\sum_v e(h_v),\qquad
4d_m(t)^2\le \sum_{h\ne 0}|\lambda_h|^{2t}.
\tag{1}
$$

The sum over vertices excludes the sink. The inequality is Cauchy–Schwarz for the density relative to uniform followed by Parseval on the finite abelian group. A unit-modulus eigenvalue would require identical phases at all nonsink vertices by equality in the triangle inequality. The tip equation with one edge to the sink then forces that common phase to be one. Thus the finite chains for $n\ge1$ are aperiodic. No reversibility or extra holding probability is used.

Number the columns $1,\ldots,m$. Lift the backbone values to $a_i\in[-1/2,1/2)$ and set $a_0=a_{m+1}=0$. Use the coordinate $j=1,\ldots,L-1$ from the sink toward the backbone on each arm $\sigma\in\{+,-\}$. The degree-two equations give constant first differences modulo one. Thus

$$
h_{i,\sigma,j}=\frac{j}{L}(a_i+k_i^\sigma)\pmod 1,\qquad
k_i^\sigma\in\mathbb Z\cap[-L/2,L/2).
\tag{2}
$$

The $L$ possible slopes for a fixed $a_i$ explain the choice of representatives. Write $D$ for the Dirichlet path Laplacian $(Da)_i=2a_i-a_{i-1}-a_{i+1}$ and put

$$
A=D+\frac2L I,\qquad G=A^{-1}.
$$

The backbone equations become

$$
z=Aa+\frac{k^++k^-}{L}\in\mathbb Z^m,\qquad
a=Gz-\frac1L G(k^++k^-).
\tag{3}
$$

Indeed each vertical neighbor has value $(L-1)(a_i+k_i^\sigma)/L$ modulo one. The matrix $A$ is positive definite. The integers obey $|z_i|\le4$ by (3) and the chosen ranges. Each set of labels $(k^+,k^-,z)$ determines at most one character, with validity requiring the stated lift of $a$. We may drop this last restriction when upper bounding nonnegative sums after deriving estimates for valid labels.

## 3. Lower bound from one-arm windings

Let $e_i$ be the $i$th coordinate vector. Uniformly in $i$, the column $v=Ge_i$ satisfies

$$
v\ge0,\quad \|v\|_1\le L/2,\quad \|v\|_\infty\le C\sqrt L,\quad
\|v\|_2^2\le C L^{3/2}.
\tag{4}
$$

The minimum principle gives nonnegativity, and summing $Av=e_i$ gives $v_1+v_m+(2/L)\sum v_j=1$. Extend by zero at the two endpoints outside the path and use the norm of all successive differences for $\|\nabla v\|_2$. Telescoping the squares and using Cauchy–Schwarz gives $\|v\|_\infty^2\le2\|v\|_2\|\nabla v\|_2$. Since $\|\nabla v\|_2^2+(2/L)\|v\|_2^2=v_i$, this proves the third bound, and the last follows from the first three. Here and below $C$ can change from line to line.

Fix $0<\rho\le1$, and take

$$
K=\left\lfloor \rho\,m^{1/4}/\sqrt{\log m}\right\rfloor.
$$

Use the $M=mK$ characters with $z=0$, $k^-=0$ and $k^+=k e_i$ for $1\le k\le K$. For all large $m$ these and all their pairwise differences are valid in (2)–(3), since the backbone values have maximum absolute value $O(K/\sqrt L)=o(1)$ by (4). The individual characters are nontrivial and distinct. For an individual character or a difference of two distinct ones, let $u$ count its nonzero arm labels. This is one for a single character or a same-column difference, and two for a different-column difference.

To estimate the eigenvalue define $W=(m^2/L)(\lambda_h-1)$. For all these modes,

$$
\Re W=-u+O(K^2/\sqrt L),\qquad |W|=O(K).
\tag{5}
$$

In fact (4) gives $\|a\|_2^2\le CK^2/\sqrt L$ and $\|a\|_1\le CK$. With $a$ set to zero, every nonzero label contributes exactly $-1$ to $W$ by the sum over the $L$th roots of unity, and the other contributions vanish. Restoring $a$ changes each nonzero-label contribution by at most $C\|a\|_\infty$. The combined contribution from the other arms and the backbone has real part bounded in absolute value by $C\|a\|_2^2$ by the quadratic cosine bound, and modulus at most $C\|a\|_1$. This proves (5).

Set $t=\lfloor m(B_m-b)\rfloor$ with $b>0$ fixed, and $\tau=tL/m^2$. Expanding $\log|1+(L/m^2)W|$ shows that

$$
e^{-u\tau-C\rho^2}\le |\lambda_h|^t\le e^{-u\tau+C\rho^2}.
\tag{6}
$$

Indeed the errors in the exponent are bounded by $C\tau(K^2/\sqrt L+LK^2/m^2)\le C'\rho^2$ for large $m$, with absolute constants. In particular this estimate allows the imaginary parts of the eigenvalues to be much larger than their real deficits.

Start at the group origin. Form $F=\sum_h c_h\chi_h$ over the $M$ single characters, taking $|c_h|=1$ so that $c_h\lambda_h^t=|\lambda_h|^t$. Its mean $\mu$ at time $t$ is at least $M e^{-\tau-C\rho^2}$. Under uniform measure its mean is zero and its second absolute moment is $M$. At time $t$, the diagonal, distinct same-column and different-column terms give, respectively,

$$
\mathbb E_t |F|^2
\le M + MK e^{-\tau+C\rho^2}+M^2 e^{-2\tau+C\rho^2}.
$$

This uses $\chi_h\overline{\chi_g}=\chi_{h-g}$ and the absolute bounds (6), so it needs no independence assumption. Test the event $|F-\mu|<\mu/2$. The complement under the time-$t$ law has probability at most $4\mathbb E_t|F-\mu|^2/\mu^2$, and the event under uniform measure has probability at most $4M/\mu^2$. Therefore

$$
1-d_m(t)\le
4\frac{\mathbb E_t |F|^2-\mu^2 + M}{\mu^2}
\le C\left(\frac{e^{2\tau}}{M}+\frac{e^\tau}{m}+\rho^2\right).
\tag{7}
$$

For the last term use $e^{3C\rho^2}-1=O(\rho^2)$ on $0<\rho\le1$. Since $2\tau=B_m-b+o(1)$, the first fraction tends to $e^{-b}/\rho$ and the second tends to zero. Take $m\to\infty$ first, then $b\to\infty$ and finally $\rho\downarrow0$. This proves the lower half of the theorem.

## 4. Upper bound setup and the phase of the eigenvalue

Now take $t=\lceil m(B_m+b)\rceil$ for fixed $b>0$. Put

$$
q=\frac{2tL}{m^2}=B_m+b+o(1),\qquad
E=\frac{m^2}{L}(1-|\lambda_h|).
$$

Then $|\lambda_h|^{2t}\le \exp(-qE)$, and $q\ge\log m$ for large $m$. Ignore zero eigenvalues and choose $\theta=\arg\lambda_h$ in $[-\pi,\pi]$. The quantity $E$ is the sum over vertices of $(1-\cos(2\pi h_v-\theta))/L$. We can discard the nonnegative backbone part. An arm contributes

$$
d_\theta(w)=\frac1L\sum_{j=1}^{L-1}(1-\cos(2\pi jw/L-\theta)),\qquad w=a_i+k_i^\sigma.
$$

Classify labels as zero, small ($1\le |k_i^\sigma|\le J$), or large ($|k_i^\sigma|>J$), where $J=\lceil(\log m)^2\rceil$. Write $s,H$ for the counts of small and large arms respectively. Let $d$ count columns with two large arms.

* For every rotation and every large label,
  $d_\theta(w)\ge 1-\delta_m$ with $\delta_m=O(1/J)$. Indeed the modulus of the geometric sum for $j=1,\ldots,L-1$ is at most $1/|\sin(\pi w/L)|\le L/(2\,\mathrm{dist}(w,L\mathbb Z))$. The distance is at least $J/2$ for large $m$ by the representative ranges. This includes labels at the extreme ends of the range.
* For a small label, $|w|\ge1/2$. Replacing the normalized exponential sum by $\int_0^1 e(wx)\,dx$ has error $O((J+1)/L)$ by the derivative bound on each mesh interval and the omitted endpoint. The integral has modulus at most $2/\pi$. Its real part $\sin(2\pi w)/(2\pi w)$ is nonpositive for $1/2\le |w|\le1$, and at most $1/(2\pi)$ for $|w|\ge1$. Thus $d_\theta(w)$ is bounded below by a positive constant for every rotation, and is at least $0.82$ for $|\theta|\le 0.01$ and large $m$, since rotation changes the real part by at most $|\theta|$.
* For a zero label, $d_\theta(a_i)\ge a_i^2/4$ for all rotations and large $m$. To see this, let $U$ be the average of $e(ja_i/L)$ over $1\le j<L$. Then $d_\theta(a_i)\ge(1-1/L)(1-|U|^2)/2$. For independent uniform indices $j,j'$ in this range,
  $1-|U|^2\ge8a_i^2\mathbb E[(j-j')^2]/L^2$ by $1-\cos(2\pi x)\ge8x^2$ for $|x|\le1/2$. Here $\mathbb E[(j-j')^2]=((L-1)^2-1)/6$. Also, if $|\theta|>0.01$, all indices $1\le j\le 0.01 L/(2\pi)$ have angular distance at least $0.005$ from $\theta$ modulo $2\pi$. This gives a fixed positive lower bound for $d_\theta(a_i)$ in that case.

It follows that the sum of (1) from $|\theta|>0.01$ tends to zero. Indeed for some fixed $\gamma>0$ each zero or small arm contributes at least $\gamma$, so even allowing arbitrary integer vectors $z$ with entries in $[-4,4]$ the sum is bounded by

$$
9^m\left[L e^{-q(1-\delta_m)}+(2J+1)e^{-q\gamma}\right]^{2m}=o(1).
$$

For $|\theta|\le0.01$ we have the useful bound, with $c=0.02$,

$$
E\ \ge\ (1-\delta_m)H+0.81s+c\|a\|_2^2-\frac c4 d .
\tag{8}
$$

A zero arm contributes at least $c a_i^2$. A small arm contributes at least $0.81+c a_i^2$ since $a_i^2\le1/4$. With two large arms the correction $-c/4$ offsets $c a_i^2$. The next two sections use separate thirds of the resulting Gaussian exponent $cq\|a\|_2^2$. The final third will exclude nontrivial modes with no nonzero arm label.

## 5. Counting the integer backbone corrections

Fix just the positions of all nonzero arm labels. We construct weights $w_z$ depending only on these positions, $m$ and $q$, with

$$
e^{-cq\|a\|_2^2/3}\le w_z\quad\text{for every valid choice},\qquad
\sum_{z\in\{-4,\ldots,4\}^m} w_z\le C^{1+s+H}.
\tag{9}
$$

Uniformity in the label values matters because they will be summed after $z$ has been fixed.

Partition the path into consecutive blocks of a fixed large integer length $R$, the last one possibly shorter. Mark the first and last five blocks and every block within four block indices of a block containing a nonzero arm label. There are at most $10+9(s+H)$ marked blocks. Say an unmarked block is active if it contains a nonzero entry $z_\ell$. On this block and its four neighbors in each direction all arm labels vanish. At $\ell$, (3) forces $|a_i|\ge 1/5$ for some $i\in\{\ell-1,\ell,\ell+1\}$ because $4+2/L\le5$.

On the enlarged block the ordinary second difference of $a$ is an integer plus $2a_j/L$ at site $j$. For $1\le u\le R$ this gives

$$
\mathrm{dist}(a_i-2a_{i+u}+a_{i+2u},\mathbb Z)\le u^2/L.
$$

Indeed this spaced difference is the sum over $0\le r,t'<u$ of unit second differences centered at $i+1+r+t'$, all in the enlarged block. As $|a_i|\le1/2$, for large $L$ we get $|2a_{i+u}-a_{i+2u}|\ge1/5-R^2/L\ge1/6$. Therefore $a_{i+u}^2+a_{i+2u}^2\ge1/180$. Each site occurs at most twice in this sum over $u$. The enlarged block contributes at least $R/360$ to $\|a\|_2^2$, and at most nine enlarged blocks overlap at a site. Thus if $N(z)$ counts active blocks,

$$
\|a\|_2^2\ge R N(z)/3240.
$$

Choose $R$ fixed so large that $cR/(3\cdot3240)\ge 3$ and set $w_z=\exp(-cqR N(z)/(3\cdot3240))$. Summing over all marked blocks gives a factor at most $9^{R(10+9(s+H))}$. For each unmarked block there is one inactive choice and at most $9^R$ active choices. The sum over unmarked blocks is bounded by $(1+9^R m^{-3})^m$ since $q\ge\log m$. This proves (9). The large fixed choice of $R$ affects only the constants and the threshold size for these asymptotic bounds.

If $s=H=0$ and the character is nontrivial then $z\ne0$ by (3). Now $\|a\|_\infty\ge1/5$ follows in the same way at any nonzero entry of $z$, including at the ends by zero extension. In this case the spare third of the exponent contributes at most $e^{-cq/75}$.

## 6. Counting the large labels

Suppose $p$ columns $x_1<\cdots<x_p$ carry large labels, with $x_0=0$. Thus $H=p+d$. At each such column choose one large arm by a fixed rule, taking the upper one if both are large. Fix $z$, the other $d$ large labels and the small labels. The remaining $p$ integers $b_j$ enter the backbone vector as

$$
a=y-\sum_{j=1}^p b_j v_j,\qquad v_j=Ge_{x_j}/L,
$$

for a fixed shift $y$. Define

$$
r_j=\min\{x_j-x_{j-1},\ m+1-x_j,\ \lfloor\sqrt L\rfloor\}.
$$

The distance of $v_j$ from the span of its predecessors is at least $c_1 r_j^{3/2}/L$ for an absolute $c_1>0$. To prove this take $r=r_j$ and $f_i=\phi((i-x_j)/r)$ with $\phi(u)=(1-u^2)^3$ for $|u|\le1$ and zero elsewhere. This twice continuously differentiable function gives $f_{x_j}=1$, vanishes at every previous site and at both exterior endpoints, and satisfies

$$
\|Af\|_2\le C(r^{-3/2}+\sqrt r/L)\le C' r^{-3/2}.
$$

Indeed at most $2r+3$ sites contribute, each second difference is bounded by $\|\phi''\|_\infty/r^2$, and $r^2\le L$. By symmetry $\langle Af,v_\ell\rangle=f_{x_\ell}/L$. Testing against $Af$ proves the distance bound even for $r=1$ or a site next to the sink.

Consequently, uniformly in $y$,

$$
\sum_{b\in\mathbb Z^p}\exp\left(-\frac{cq}{3}
\left\|y-\sum_j b_j v_j\right\|_2^2\right)
\le \prod_{j=1}^p\left(1+\frac{C L}{\sqrt q\,r_j^{3/2}}\right).
\tag{10}
$$

For details, orthogonalize the vectors in the displayed order. Along the $j$th new unit direction the residual has coordinate equal to a shift depending only on $y$ and $b_\ell$ for $\ell>j$, minus $b_j$ times the distance just bounded. Drop any orthogonal complement and sum $b_1$ first, then $b_2$, and so on. Each shifted sum $\sum_{k\in\mathbb Z}\exp(-v(k-u)^2)$ is at most $1+\sqrt{\pi/v}$ for $v>0$, by integrating the counts of integers in its superlevel intervals (length plus one). This proves (10) and permits extending all these labels to arbitrary integers in the bound.

For any previous site $x$ the sum of the next factor in (10) over $x'>x$ up to $m$ is at most

$$
m+\frac{CL}{\sqrt q}
\left(2\sum_{\ell=1}^\infty \ell^{-3/2}
       +m\lfloor\sqrt L\rfloor^{-3/2}\right)
\le C'\frac{m^{5/4}}{\sqrt{\log m}}.
\tag{11}
$$

Here we bounded the maximum of three inverse powers by their sum. Thus the product in (10), summed over increasing positions, is at most the right side of (11) raised to $p$, by successively summing the last position. This controls arbitrarily close groups and the endpoints without a separation assumption.

## 7. Summation and conclusion

Apply (8) at small rotation. For fixed positions and types of nonzero arms use (9) to replace one third of the Gaussian factor by $w_z$. With $z$ fixed use (10) on another third. The right side of (10) is independent of $z$ and of the label values that were held fixed, so we can now sum $w_z$ by (9). We drop the last third except when $s=H=0$, where §5 shows that the nontrivial contribution is $O(e^{-cq/75})$.

For all other cases there are at most $(4mJ)^s$ ways to choose the small arms and their labels. Each of the $p$ large-label columns has three possible large-arm patterns, with at most $L^d$ ways of assigning the extra labels on double columns. Summing the positions using (11), and absorbing constants from (9) and pattern choices, bounds the remaining sum by

$$
C\sum_{\substack{s,p\ge0,\ 0\le d\le p\\s+p>0}} X^s Y^p Z^d,
$$

where, increasing absolute constants as needed,

$$
\begin{aligned}
X&=CmJ e^{-0.81q},\\
Y&=C\frac{m^{5/4}}{\sqrt{\log m}}e^{-(1-\delta_m)q},\\
Z&=CL e^{-(1-\delta_m-c/4)q}.
\end{aligned}
$$

Explicitly, $X$ accounts for each small arm, $Y$ for each occupied large-label column and $Z$ for its possible second large arm. There is one factor $e^{-q(1-\delta_m)}$ per large arm since $H=p+d$. Only the second arm of a double column incurs the loss $e^{qc/4}$. For each fixed $b$, $X=o(1)$ since $0.81\cdot5/4>1$, and $Z=o(1)$ since $(1-c/4)5/4>1$. As $\delta_m q=o(1)$, $Y=C e^{-b}(1+o(1))$. For sufficiently large fixed $b$ the geometric sums converge, with limsup bounded by a constant times $e^{-b}$. This and the large-rotation estimate in §4 prove the upper half of the cutoff assertion by (1). Total variation distance is nonincreasing by contraction, so the two bounds imply the asserted mixing times.

## 8. Lower bound on the width

A second use of the test from §3 shows that the width bound has the right order. For fixed $b\ge0$ take $t=\lceil m(B_m+b)\rceil$, $\rho=1$, and again $\tau=tL/m^2$. Inequality (6) remains valid with an absolute constant, since $\tau\le\log m$ for sufficiently large $m$ for each fixed $b$. Now

$$
M e^{-2\tau}\longrightarrow e^{-b},\qquad K e^{-\tau}\longrightarrow 0.
$$

For the law $Q$ at time $t$ and the uniform law $\pi$, the same first and second moment estimates give

$$
\frac{|\mathbb E_Q F-\mathbb E_\pi F|^2}{M}\ge e^{-2C}M e^{-2\tau},
\qquad
\frac{\mathbb E_Q |F|^2+\mathbb E_\pi |F|^2}{M}
\le 2+e^C(K e^{-\tau}+M e^{-2\tau}).
$$

Cauchy–Schwarz with weights $|Q(x)-\pi(x)|$ bounds the squared difference of means by $2d_m(t)(\mathbb E_Q |F|^2+\mathbb E_\pi |F|^2)$. Consequently

$$
\liminf_{m\to\infty} d_m(\lceil m(B_m+b)\rceil)\ge c_2 e^{-b}
$$

with an absolute $c_2>0$ for every fixed $b\ge0$. Choose $b_0>0$ for which the limsup distance at shift $b_0$ is less than $1/2$, using §7. At shift $b_0+1$ the liminf is positive. For any fixed $0<\varepsilon<\min\{1/2,c_2 e^{-(b_0+1)}\}$, eventually $t_n(1-\varepsilon)$ is at most the first time and $t_n(\varepsilon)$ exceeds the second. Those two integer times differ by $m$, giving the claimed lower bound. The upper bound follows from the mixing-time estimate.

## 9. Scope and references

* [PC-91400](https://openrsi.foundation/openrsi-physics/commons/p/PC-091400/) and [proposal #13667](https://github.com/OpenRSI-Foundation/physics-commons/issues/13667) specify recurrent starts and nonsink sampling. The proposal's one-column character is the opposite-winding pair with $a=0$, $k^+=-k^-$ of unit magnitude modulo $L$ on one column. Each arm loses $L$ from the unnormalized step sum, giving $1-2L/m^2$. Sections 3–8 use different single-arm modes with a compensating backbone and bound the full spectrum.
* R. Kaiser, E. Sava-Huss and J. Überbacher, [Limit shape, avalanches, and stabilisation of abelian sandpiles on comb lattices](https://arxiv.org/pdf/2609.21359v2), Theorem 1.1, pp. 5–6 and Question 6.3. Their stationary and avalanche results concern this geometry. Question 6.3 leaves starting states unspecified. We answer the recurrent-class formulation only.
* [JLP] D. C. Jerison, L. Levine and J. Pike, [Mixing time and eigenvalues of the Abelian sandpile Markov chain](https://lionellevine.github.io/sandpile-mixing.pdf), Theorem 1.3 and §2, also [arXiv:1511.00666](https://arxiv.org/pdf/1511.00666). Their complete-graph result specifies a recurrent start. Their uniform-vertex walk allows the sink. We use the group representation with the step distribution of PC-91400 and analyze its eigenvalue moduli directly.
* B. Hough, D. C. Jerison and L. Levine, [Sandpiles on the square lattice](https://arxiv.org/pdf/1703.00827), Theorem 2, treats the square torus. R. Hough and H. Son, [Cut-off for sandpiles on tiling graphs](https://arxiv.org/pdf/1902.04174), §1.1.2, require periodic tilings with finitely many vertex orbits under the lattice translations. The single horizontal backbone prevents vertical translation symmetry, and distance to the degree-four set takes infinitely many values in the infinite comb. These results provide context. Their asymptotics are not used.

### Comparison with a general abelian cutoff criterion

G. Blachar, J. Hermon and J. Salez, [Cutoff on abelian groups](https://arxiv.org/pdf/2611.23180), Corollaries 1–2, give sufficient conditions in continuous time. The sandpile example just after their Corollary 1 cites their reference [18] on gasket graphs. One can check directly why those criteria leave a gap here.

Use the same step law at rate one solely for this comparison. Its smallest positive atom $\mu_\star$ is at most $2/m^2$ since a fixed nonidentity $L$th root in the proposal character occurs at exactly two vertices, and all vertices representing a given group increment give it the same phase. The group order is at most $9^m L^{2m}$ by (2)–(3) and character duality. Thus $1/\mu_\star$ is too large for their logarithmic sparsity hypothesis. Also the real-part gap is at most $2L/m^2$ by the proposal eigenvalue. The continuous-time mixing time $T$ at their fixed precision is $O(m\log m)$ by the upper sum above, since the squared Fourier magnitudes are now $\exp(-2t(1-\Re\lambda_h))\le\exp(-2t(1-|\lambda_h|))$. Hence the gap times $T$ is $O(\log m)$, whereas $\log(1/(\mu_\star T))\ge \log m-\log\log m-O(1)$. The divergent ratio in their sufficient condition (10) therefore fails. This comparison is a consequence of the estimates above. The discrete-time theorem does not rely on either continuous-time criterion.
