# A logarithmic lifespan gain for doubly periodic gravity–capillary waves

## 1. Statement and the two inputs from the water-wave theory

Consider the system of [Physics Commons PC-16063](https://openrsi.foundation/openrsi-physics/commons/p/PC-016063/) on the square torus of periods $2\pi$. The liquid is irrotational, inviscid and incompressible, of density one and infinite depth. We use the surface variables $(\eta,\psi)$ with $\psi$ taken modulo constants. We subtract the conserved spatial mean of $\eta$. In infinite depth the corresponding vertical translation leaves the Dirichlet–Neumann operator unchanged, and changes the gravity term in the potential equation by a spatial constant. Restoring the mean at the end therefore covers arbitrary small means.

Fix $g>0$. The Hamiltonian, with normalized spatial integrals, is

$$
H=\frac12\int\psi G(\eta)\psi\,dx
   +\frac g2\int\eta^2\,dx
   +\kappa\int\big(\sqrt{1+|\nabla\eta|^2}-1\big)\,dx .
$$

Here $G$ is the Dirichlet–Neumann operator in the graph convention of [FMM, (1.1)](https://link.springer.com/article/10.1007/s40818-026-00262-2). The equations on the reduced space are Hamilton's equations $\eta_t=H_\psi$, $\psi_t=-H_\eta$ with the constant component removed. For $j\in\mathbb Z^2\setminus\{0\}$ put

$$
\omega_j=\sqrt{|j|(g+\kappa |j|^2)},\qquad
M_j=(|j|/\omega_j)^{1/2},\qquad
z_j=2^{-1/2}(M_j^{-1}\eta_j+iM_j\psi_j).
$$

In these coordinates $\{z_j,\bar z_k\}=-i\delta_{jk}$, $H_2=\sum_j\omega_j |z_j|^2$ and $\dot z_j=-i\omega_j z_j$ at the linear level. Indeed $\{\eta_j,\psi_k\}=\delta_{j,-k}$ and the cross terms in the quadratic sum cancel between $j$ and $-j$. The conjugate of $z_j$ uses $\eta_{-j},\psi_{-j}$, and $z_{-j}$ is an independent complex coordinate. Write

$$
I_n(z)=\sum_{|j|^2=n}|z_j|^2,\qquad
\|z\|_s^2=\sum_{n\ge1}(1+n)^s I_n(z),\qquad
D_s(t)=\sum_{n\ge1}(1+n)^s |I_n(z(t))-I_n(z(0))| .
$$

Thus $D_s$ measures the total weighted change across frequency shells at a given time. The norm $\|z\|_s$ is equivalent to the sum of the $H^{s+1/4}$ elevation norm and the homogeneous $H^{s-1/4}$ potential norm, since $M_j$ is comparable to $|j|^{-1/4}$ for fixed positive parameters. All the smallness statements below use $\|z\|_s$.

**Theorem 1.** For almost every $\kappa>0$ the following holds. Take $r$ sufficiently large and $S\ge S_*(r)>r$ sufficiently high but finite. There are $a,C>0$ such that for each $0<d\le 1/12$ and all sufficiently small $0<\varepsilon<1$ (the threshold may depend on $d$), every initial state with $\|z(0)\|_S\le\varepsilon$ gives a unique classical graph solution in the same regularity on

$$
0\le t\le a d\,\varepsilon^{-2}\log(1/\varepsilon).
\tag{1}
$$

On this interval

$$
\|z(t)\|_S\le\varepsilon^{1-d},\qquad D_r(t)\le C\varepsilon^3 .
\tag{2}
$$

In particular for **any** fixed $r\le s<S$, put $\rho=(S-s)/(S-r)$ and take $d=\rho/12$. Then

$$
D_s(t)\le C_s\varepsilon^{2+5\rho/6},
\qquad
\|z(t)\|_s^2\le \|z(0)\|_s^2+C_s\varepsilon^{2+5\rho/6}.
\tag{3}
$$

There is no restriction on the Fourier support, phases or directional symmetry. The gain in (1) concerns the existence time. The linear-in-size control in (3) is below the top data index. The result leaves open a further power of $1/\varepsilon$ and global continuation.

We use two results of Feola, Montalto and Murgante (FMM), [Annals of PDE 12, 38 (2026)](https://link.springer.com/article/10.1007/s40818-026-00262-2), also [arXiv:2604.20968v1](https://arxiv.org/abs/2604.20968v1).

1. By Theorem 1.1, (1.3)–(1.6), outside a null set of tensions there is a base index $b$ such that for each fixed $S\ge b$ the following holds. Data in regularity $S$ with $\|z(t_0)\|_b\le h$ for sufficiently small $h>0$ give a unique classical solution through $t_0+c_S h^{-2}$ and
   $$
   \sup_{t_0\le t\le t_0+c_Sh^{-2}}\|z(t)\|_S\le B_S\|z(t_0)\|_S .
   \tag{4}
   $$
   We absorb the fixed norm equivalence factors into $c_S,B_S$ and the threshold, and use autonomy. Crucially, the smallness hypothesis (1.3) is at $b$, and the right side of (1.6) is proportional to the actual higher norm.
2. By Proposition 3.2, especially (3.14)–(3.18), at every sufficiently high fixed $u$ the Hamiltonian vector field $X_H$ is real analytic near zero from $H^u$ to $H^{u-3/2}$ in the $z$ variables, with $X_H(0)=0$. This uses the surface indices $u+1/4,u-1/4$ in (3.14)–(3.15). FMM normalize gravity to one after Remark 1.2. The map $(\eta(t),\psi(t))\mapsto(\eta(\lambda t),\lambda\psi(\lambda t))$ multiplies both $g,\kappa$ by $\lambda^2$, so the same mapping assertion applies here. For solutions continuous at index $u$, the equation yields continuous differentiability at $u-3/2$.

Fix a threshold $v>3/2$ for the analytic mapping property above, and take $r\ge\max(b,v)$. Most of the proof concerns a lower norm estimate with a finite loss of derivatives. We pay that loss using (4).

## 2. Quantitative separation up to any finite order

We include an elementary estimate since we can afford a large polynomial loss. Fix an integer $m\ge 4$. Consider a signed sum of at most $m$ frequencies of nonzero lattice points, of maximum length $L$. For almost every $\kappa>0$ either each squared radius occurs equally often with both signs, or

$$
\left|\sum_i \sigma_i\omega_{j_i}\right|\ge c_{m,g,\kappa} L^{-B},
\qquad \sigma_i\in\{1,-1\}.
\tag{5}
$$

One possible choice is $A=4(m-1)$, $B=A+(m-1)(2m+A+4)$. No optimality is needed.

To prove this, work on a compact parameter interval $K\subset(0,\infty)$ and an upper frequency cutoff $N\ge2$. After collecting equal squared lengths the nonempty sum reads

$$
F(x)=\sum_{\nu=1}^\ell a_\nu f_{n_\nu}(x),\qquad
f_n(x)=n^{1/4}(g+xn)^{1/2},
\qquad 1\le n_\nu\le N^2 .
$$

The $n_\nu$ are distinct, $1\le\ell\le m$ and the $a_\nu$ are nonzero integers of total absolute value at most $m$. Write $y_n=n/(g+xn)$. For $0\le j\le m$,

$$
f_n^{(j)}=c_j f_n y_n^j,\qquad
c_0=1,\qquad c_j=\prod_{k=0}^{j-1}(1/2-k)\ne0 .
$$

The nodes are bounded and for distinct $n,p$ their separation is

$$
|y_n-y_p|=\frac{g|n-p|}{(g+xn)(g+xp)}\ge c_K N^{-4},
$$

where constants can also depend on $g,m$. The Lagrange polynomial equal to one at $y_{n_\nu}$ and zero at the other nodes has coefficients bounded by $C_K N^{4(\ell-1)}$ by its product formula. Applying its coefficients to the moments $F^{(j)}/c_j$ for $0\le j<\ell$ gives $a_\nu f_{n_\nu}$, of absolute value at least $\sqrt g$. Hence

$$
\max_{0\le j<\ell}|F^{(j)}(x)|\ge c_K N^{-A}.
$$

All derivatives through order $m$ are bounded by $C_K N^{3/2}$. Partition $K$ into at most $C_K N^{A+2}$ intervals of length at most a sufficiently small constant times $N^{-A-2}$. On each interval a single derivative of order $j<\ell$ stays above $c_K N^{-A}/2$ in absolute value, by choosing it at the left endpoint.

For $j=0$ the sublevel set $|F|<N^{-B}$ there is empty for large $N$. For $j\ge1$, if it has length $h>0$ in measure, it contains $j+1$ points mutually separated by at least $h/(4j)$, by successively excluding intervals of that radius. The order-$j$ divided difference at those points is bounded by $(j+1)N^{-B}(4j/h)^j$ and equals $F^{(j)}(\xi)/j!$ for an intervening point. Thus $h\le C_K N^{-(B-A)/(m-1)}$.

There are at most $C_m N^{2m}$ signed tuples, including all smaller degrees. The union of their unbalanced sublevel sets has measure bounded by

$$
C_K N^{2m+A+2-(B-A)/(m-1)}=C_K N^{-2}.
$$

Sum over dyadic $N$. Almost every parameter avoids all these sets for all sufficiently large dyadic $N$. Every fixed unbalanced exact zero would belong to all sufficiently large sets, so is excluded as well. Taking the next dyadic cutoff above $L$ and adjusting the constant for finitely many small tuples gives (5). Intersect over a countable exhaustion of positive parameter values, over $m$, and with the good set of (4). We use this single full-measure set throughout.

In particular there are no cubic resonances on the reduced space for these parameters. The exception really matters for this argument. At $g=2\kappa$ and $|e|=1$ one has $\omega_{2e}^2=2(g+4\kappa)=4(g+\kappa)=4\omega_e^2$. Thus eliminating the phase of the triad $e,e,2e$ by division would fail there. At degree four and higher, shell balance allows exchanges of direction. For instance $z_{(1,0)}z_{(-1,0)}\bar z_{(0,1)}\bar z_{(0,-1)}$ has zero momentum and zero phase for every tension. This example is a phase identity and makes no claim about the value of its water-wave coefficient. It explains the use of radial weights below.

## 3. A shell estimate for the actual solution

**Lemma 2.** For every sufficiently large $u$ and integer $m\ge4$ there is a finite $R=R(u,m)>u$ such that along any classical solution continuous in $H^R$ on $[0,T]$ with $M=\sup_{[0,T]}\|z\|_R$ sufficiently small,

$$
\sup_{0\le t\le T} D_u(t)\le C_{u,m}\big(M^3+T M^{m+1}\big).
\tag{6}
$$

Constants can depend on the parameters. We first do algebra on Taylor coefficients, then give the estimates that implement it without flowing an unbounded vector field.

### 3.1. Formal algebra

Use monomials $P=\prod_{a=1}^k z_{j_a}^{\sigma_a}$, where the superscript $+$ denotes $z_j$ and $-$ denotes $\bar z_j$. Define momentum $\sum_a\sigma_a j_a$ and phase $\Omega(P)=\sum_a\sigma_a\omega_{j_a}$, interpreting signs as numbers. We work with homogeneous sums of fixed finite degree, with zero momentum for every monomial and coefficients bounded by $C(1+\max_a |j_a|)^p$ for some finite $p$. The infinite sums in this step are formal.

The Taylor pieces $H_k$ of $H$, $2\le k\le m$, have these properties. Indeed horizontal translations multiply $z_j$ by $e^{ij\cdot x_0}$ and preserve $H$. For the coefficient bound, restrict to finite Fourier series and use the degree $k-1$ Taylor map of $X_H$ at a fixed large index $v$ from input 2, chosen once independently of $u\ge v$. Its polarized form is continuous from $(H^v)^{k-1}$ to $H^{v-3/2}$. On unit Fourier waves its individual output coefficients are bounded by a constant times the product of the input weights $(1+|j|^2)^{v/2}$, taking $v>3/2$. Real and imaginary polarizations recover the complex coefficients, with fixed degree-dependent factors. Since $\dot z_j=-i\partial_{\bar z_j}H$ and $\dot{\bar z}_j=i\partial_{z_j}H$, the derivatives determine the coefficients of $H_k$ with a polynomial bound, equivalently by Euler's homogeneous identity. These coefficients agree on all finite restrictions.

For the Poisson bracket we use

$$
\{F,G\}=-i\sum_j
  \left(\partial_{z_j}F\,\partial_{\bar z_j}G
       -\partial_{\bar z_j}F\,\partial_{z_j}G\right).
$$

The bracket of degrees $k,l$ has degree $k+l-2$. For a fixed output monomial, assign its factors to the two inputs and choose the sign of the contracted pair. Zero momentum fixes the internal index uniquely, with length at most the sum of the external lengths. If this index vanishes the term is absent. Thus only a bounded number of contractions contribute at a given pair of degrees, and polynomial bounds and zero momentum persist. These facts also justify the Jacobi identity coefficient by coefficient. For any fixed output coefficient in a nested bracket, all the internal indices are bounded by iterating the same rule, so one can check the identity in a sufficiently large finite set of modes.

Work modulo degrees above $m$ in the Lie algebra of degrees at least two. If $\chi$ has degree at least three, $L_\chi F=\{F,\chi\}$ raises degree and $\exp L_\chi$ is a finite sum in this quotient, a bracket automorphism by Jacobi and the binomial formula. Its inverse is $\exp(-L_\chi)$.

Successively for $k=3,\ldots,m$, let $P_k$ be the current degree-$k$ Hamiltonian. For each unbalanced monomial $P$ of coefficient $p_P$ in $P_k$, set the coefficient of $\chi_k$ to $i p_P/\Omega(P)$, setting the balanced coefficients to zero. Equation (5) preserves polynomial growth, and conjugation reverses the phase, so the generators are real. As $\{P,H_2\}=-i\Omega(P)P$, the added term $\{H_2,\chi_k\}$ cancels precisely the unbalanced part of $P_k$. Lower degrees stay fixed. Denote the composite automorphism by $U$. We have

$$
UH = H_2+\sum_{k=3}^m Z_k \pmod{\deg>m},
$$

where every monomial in $Z_k$ is balanced on each shell. In particular the quartic polynomial before its projection is $H_4+\tfrac12\{H_3,\chi_3\}$, since $\{H_2,\chi_3\}=-H_3$. This accounts for the cubic Hamiltonian's contribution to the quartic dynamics.

For real weights $|w_n|\le(1+n)^u$ put $Q_w=\sum_n w_n I_n$. The bracket $\{Q_w,P\}=i(\sum_a\sigma_a w_{|j_a|^2})P$ vanishes for every balanced monomial. Consequently the real polynomial through degree $m$

$$
E_w=U^{-1}Q_w=Q_w+\sum_{k=3}^m E_{w,k}
$$

satisfies $\{E_w,H\}=0$ through degree $m$. Its coefficient bounds are uniform in the weights. This construction uses no assumption that the resonant part itself is zero or depends only on individual modal actions.

### 3.2. Passing to the full equation

Here is an explicit sufficient derivative allowance relative to the fixed analytic index $v$. With $B$ as in (5), put

$$
D=2v+(m-2)(B+2),\qquad
p=2u+(m-2)D,\qquad
R(u,m)=p/2+3 .
\tag{7}
$$

To check this allowance, initially the growth exponent of $H_j$ is at most $2+(j-2)D_0$ with $D_0=2v$. This follows from the linear frequencies at $j=2$ and the bound $(j-1)v$ above at $j\ge3$. Suppose this rule holds for the current Hamiltonian with $D_0$ replaced by $D'$. Division at step $k$ gives $\chi_k$ exponent at most $2+(k-2)D'+B\le(k-2)(D'+B+2)$. Each bracket with $\chi_k$ raises degree by $k-2$ and adds at most this last exponent, since the contracted index is bounded by the external lengths up to a degree-dependent factor. Thus the same rule for the transformed Hamiltonian holds with $D'+B+2$. After $m-2$ steps all generators have exponent at most $(k-2)D$ at degree $k$. Applying their inverse exponentials to $Q_w$ gives exponent at most $2u+(j-2)D$ at degree $j$, hence the common bound $p$.

Write $\nu=R-3/2$. In a zero-momentum monomial of degree $j$, the largest frequency has length at most $j-1$ times the second largest. Thus $(1+\max_a|j_a|)^p$ is at most a constant times the product of the weights $(1+|j_a|)^{p/2}$ on the two largest factors, and the same bound holds with weights on all factors. Since $\nu>p/2+1$,

$$
\sum_{j\ne0}(1+|j|)^{p/2} |z_j|
\le C_{\nu,p}\|z\|_{\nu}
$$

by Cauchy–Schwarz in two dimensions. This proves absolute convergence and bounded multilinearity of all the pieces of $E_w$ at index $\nu$, uniformly in $w$. In particular

$$
|E_w(z)-Q_w(z)|\le C\|z\|_R^3
$$

in a fixed small ball. The derivative of a degree-$k$ piece on an increment $h$ is bounded by $C\|z\|_\nu^{k-1}\|h\|_\nu$.

By input 2 expand $X_H$ through degree $m-1$ at index $R$, with a remainder bounded by $C\|z\|_R^m$ at index $\nu$. In $dE_w(z)[X_H(z)]$ the homogeneous terms through degree $m$ are exactly those canceled above. Indeed on finite Fourier inputs every Taylor output has finite support by momentum, and all these contractions give the stated brackets including the output modes outside the input support. Continuity and density then give cancellation on $H^R$. The remaining polynomial terms have degree at least $m+1$, and the vector-field remainder is multiplied by a derivative vanishing at least linearly at zero. Thus

$$
\left|dE_w(z)[X_H(z)]\right|\le C\|z\|_R^{m+1}.
$$

The chain rule holds in $H^\nu$ along the solution. Integrate and remove the two endpoint corrections to get $|Q_w(z(t))-Q_w(z(0))|\le C(M^3+T M^{m+1})$. For each fixed endpoint $t$, use weights $(1+n)^u$ times the sign of the respective shell change, held constant throughout the integration. This proves (6). No Fourier truncation of the solution and no analytic change of the phase space are required.

## 4. Closing the iteration

Take $q=R(r,5)$ and $S_*(r)=R(q,4)$ from Lemma 2, and fix $S\ge S_*(r)$. For clarity, (5) gives $B=84,136$ for $m=4,5$ respectively. Thus (7) gives $R(u,4)=u+2v+175$ and $R(u,5)=u+3v+624$, so $S_*(r)=r+5v+799$ suffices. This is a deliberately coarse allowance. Increase $B_S$ in (4) to at least two. Set

$$
L=\log(1/\varepsilon),\quad
J=\left\lfloor\frac{d L}{\log B_S}\right\rfloor,\quad
\Delta=\frac{c_S}{4}\varepsilon^{-2}.
$$

For small enough $\varepsilon$, $J\ge dL/(2\log B_S)$. We claim that $J$ successive intervals of length $\Delta$ exist, with $\|z\|_q\le 2\varepsilon$ at their endpoints and the top norm at most $B_S^j\varepsilon$ throughout interval $j$, numbered from one.

The initial bound at $q$ holds. Given the endpoint bound, apply (4) with $h=2\varepsilon$ since $b\le q$. This supplies the entire next interval with the claimed higher bound by induction. On all intervals obtained so far, $B_S^j\varepsilon\le\varepsilon^{1-d}$. Apply (6) at $u=q,m=4$ to the entire elapsed time starting at zero. As $J\Delta\le C\varepsilon^{-2} L$,

$$
D_q(t)\le C\left(\varepsilon^{3(1-d)}
            + L\varepsilon^{5(1-d)-2}\right)
\le C\left(\varepsilon^{11/4}+L\varepsilon^{31/12}\right)
=o(\varepsilon^2).
$$

Thus $\|z(t)\|_q^2\le\varepsilon^2+o(\varepsilon^2)$ uniformly, renewing the endpoint bound without accumulating a separate error per restart. Smallness in Lemma 2 follows from the higher bound already supplied on this interval. This proves the induction, with uniqueness on overlaps by (4). The lifespan in (1) follows with $a=c_S/(8\log B_S)$.

Now use $\sup\|z\|_q\le 2\varepsilon$ in (6) at $u=r,m=5$. This gives $D_r(t)\le C(\varepsilon^3+L\varepsilon^4)$, proving (2). Finally $D_S(t)\le2\varepsilon^{2-2d}$. Hölder's inequality on the shell sum gives

$$
D_s(t)\le D_r(t)^\rho D_S(t)^{1-\rho}
   \le C\varepsilon^{2+\rho-2d(1-\rho)}
   \le C\varepsilon^{2+5\rho/6}
$$

for $d=\rho/12$, with the endpoint $\rho=1$ read directly. This proves (3). The coefficient of the time bound in this last statement decreases to zero as $s$ increases to $S$.

## 5. A necessary growth scenario on longer time scales

The same calculation yields a conditional criterion that separates the high regularity issue from the shell dynamics.

**Corollary 3.** Fix $P>2$, $A>0$ and $r$ as above. For sufficiently high finite $S$ depending also on $P,A$, and data $\|z(0)\|_S\le\varepsilon$ with $\varepsilon$ sufficiently small, at least one of the following holds.

* The solution exists through $\varepsilon^{-P}$ with $D_r(t)\le C\varepsilon^3$ throughout.
* There is a first time $t_*\le\varepsilon^{-P}$ with $\|z(t_*)\|_S=\varepsilon^{-A}$. Up to and including $t_*$ one has $D_r(t)\le C\varepsilon^3$, and the solution exists for at least a further $c\varepsilon^{-2}$ after $t_*$.

Thus to deduce a given polynomial lifespan it would suffice to preclude a sufficiently large polynomial growth at one higher, fixed index while the lower norm stays small. We do not obtain such a bound.

**Proof.** Choose an integer $m\ge 4$ so large that $m+1-P\ge3$ and $(11/12)(m+1)-P>2$. Take $q=R(r,m)$, $V=R(q,m)$ and then $S>V$ so large that

$$
(1+A)\frac{V-r}{S-r}\le\frac1{12}.
$$

Work up to the first of the target time, the high threshold, or $\|z\|_r=2\varepsilon$. As long as the bounds hold, interpolation gives, with $\theta=(V-r)/(S-r)$,

$$
\|z\|_V\le(2\varepsilon)^{1-\theta}
               (\varepsilon^{-A})^\theta\le 2\varepsilon^{11/12}.
$$

By (6) at $q$, $D_q(t)\le C(\varepsilon^{11/4}+\varepsilon^{(11/12)(m+1)-P})=o(\varepsilon^2)$. Hence $\|z\|_q\le2\varepsilon$, and applying (6) at $r$ yields $D_r(t)\le C(\varepsilon^3+\varepsilon^{m+1-P})\le C'\varepsilon^3$. The lower threshold cannot be reached. Nor can the solution end before one of the other two events, since at any earlier time (4) gives a uniform forward interval with $h=2\varepsilon$. This also gives the asserted additional interval at the high threshold. The alternatives can overlap.

## 6. Scope and comparison

* [Ionescu and Pusateri, Theorem 1.1, (1.16)](https://arxiv.org/abs/1807.02932v2) give a lifespan of order $\varepsilon^{-5/3}[\log(2/\varepsilon)]^{-2}$ under their regularity hypotheses. Their Propositions 2.2 and 2.4 address sharper small-divisor phenomena. Estimate (5) here needs only a coarse loss in the largest frequency.
* [FMM, Theorem 1.1](https://link.springer.com/article/10.1007/s40818-026-00262-2) supply the inverse-square bound with tame propagation, including the high-frequency analysis needed in (4). Repeating that theorem alone allows a growing base norm and shrinking intervals. Estimate (6) keeps the base norm small over a logarithmically increasing number of equal intervals. This yields (1) for arbitrary data in a sufficiently high Sobolev ball, with the distinct top and lower bounds in (2)–(3).
* Lemma 2 requires derivatives above the index it controls. Over polynomially many inverse-square intervals the factor $B_S^j$ from (4) would exceed every fixed inverse power of the data size. Corollary 3 isolates this obstacle. Neither a cubic lifespan nor almost-global or global existence follows here.
