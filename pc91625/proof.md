# A sharp logarithmic upper bound for the canonical minus Gaussian free energy

## 1. Statement

Write $M=M_N$, let $Q=\sum_i a_i^\dagger a_i$, and suppose

$$
(1+\delta)N\le M\le RN,\qquad
\|h\|_{\mathrm{op}}+\sum_w |c_w|\le J
$$

with $\delta>0$ and $R,J$ fixed. On the full Fock space take

$$
B(g)=\sum_{i<j}\overline{g_{ij}}a_j a_i,\qquad
b(g)=B(g)/\sqrt N,\qquad
H=d\Gamma(h)+N\sum_w c_w w.
$$

Here $d\Gamma(h)=\sum_{ij}h_{ij}a_i^\dagger a_j$. Use the hypotheses of [PC-91625](https://openrsi.foundation/openrsi-physics/commons/p/PC-091625/). In particular $h=h^\dagger$, the word sum is Hermitian, and each ordered word of length at most $L$ uses equally many $b$ and $b^\dagger$ with unit pair vectors. Thus $[Q,H]=0$. The number of words is finite at each $N$ but unrestricted otherwise.

**Theorem.** For fixed $\beta>0$ and all sufficiently large $N$,

$$
-C(1+\beta^{-1})\sqrt N
\le F_N-F_N^{\mathrm G}
\le \frac{\log N}{2\beta}+C_\beta .
\tag{1}
$$

Here $C$ depends only on $\delta,R,J,L$, while $C_\beta$ and the size threshold may additionally depend on $\beta$. The logarithmic coefficient is optimal. The opposite side is not claimed sharp.

$F_N$ is $-\beta^{-1}$ times the logarithm of the partition function on $Q=N$. The Gaussian minimum is over even Wick states on full Fock space with mean $Q=N$, including mixed states. In both problems the functional is

$$
\mathcal F(\rho)=\rho(H)-\beta^{-1}S(\rho),\qquad
\rho(A)=\operatorname{Tr}(\rho A),\qquad S(\rho)=-\operatorname{Tr}\rho\log\rho .
$$

The sector minimum equals $F_N$ by diagonalizing $H$ there, dephasing in its eigenbasis and minimizing the classical functional. Dephasing cannot decrease entropy by concavity (it is an average of unitary conjugations by diagonal phases). The Gaussian feasible set is compact by the finite Wick identities and contains the product state of occupation $N/M$.

The limit in the question follows because any $M_N/N\to r\in(1,\infty)$ gives such $\delta,R$ eventually. Constants below may change but have only the indicated dependence. Norms of Fock operators are on **all** sectors.

The two comparisons use different constructions. Starting at fixed number, we condition on noisy observations of pair quadratures and then maximize entropy at the resulting two-point functions. For the sharper direction we project a Gaussian minimizer directly onto the target sector. Extensive entropy rules out a second peak of the number characteristic function at the parity angle. Centering at the mean cancels the linear response of both energy and cross entropy. Neither step requires a common basis of pair modes.

[Shen #16045](https://github.com/OpenRSI-Foundation/physics-commons/issues/16045) gives the two-sided square-root estimate by an auxiliary minimization and sector transport. The improvement here is (22) and its sharpness, based on the projection lemma (12)–(13). Sections 2–4 give a self-contained route to the other side, with a simultaneous ensemble estimate. Readers interested in the projection argument can proceed from Section 2 directly to Section 5.

## 2. Pair estimates and Gaussian replacement

For a state $\rho$ put $z(\rho)_{ij}=\rho(a_j a_i)/\sqrt N$ for $i<j$. Equip this complex pair space also with its real Euclidean inner product $\operatorname{Re}\langle g,z\rangle$. The matrix of two-point functions $\rho(f_i^\dagger f_j)$ for the list of all $a_i,a_i^\dagger$ is a positive contraction. Indeed the anticommutator of any linear combination of the list with its adjoint is the squared norm of its coefficient vector times the identity. The anomalous block therefore has squared Hilbert–Schmidt norm at most $M$, giving

$$
\|z(\rho)\|_2^2\le M/(2N),\qquad \rho(b(g))=\langle g,z(\rho)\rangle .
\tag{2}
$$

For estimates on the operators let $G$ be the antisymmetric extension of $g$ with upper triangle $g_{ij}$. It has Hilbert–Schmidt norm $\sqrt 2$ for a unit vector. Writing $B(g)=\frac12\sum_{ij}\overline{G_{ij}}a_j a_i$ and summing the row norms gives $\|B(g)\|\le\sqrt{M/2}$, since the norm of a linear annihilator equals its coefficient norm. In particular $\|b(g)\|\le\sqrt{R/2}$.

We will use two elementary facts about even Gaussian states.

1. Every even state $\rho$ has a Gaussian with the same two-point functions and at least as much entropy. To see this, use Majoranas $a_j+a_j^\dagger$ and $i(a_j^\dagger-a_j)$. Their two-point matrix is the identity plus $i$ times a real skew matrix. An orthogonal change of Majoranas puts the real skew matrix in two-dimensional skew blocks. Pairing the new Majoranas back into modes gives diagonal occupations $p_j\in[0,1]$ and zero anomalous block. These are ordinary fermion modes with an occupation basis (their commuting number projections have all $2^M$ joint outcomes of equal rank, by the Majorana flips). In this basis take independent Bernoulli occupations of parameters $p_j$. The state has Wick moments. For distinct Majoranas a product has zero expectation unless it uses complete blocks, in which case it factors with the reordering sign. Repeated indices reduce by anticommutation, and multilinearity returns Wick's rule in the original variables. Entropy is $\sum_j h_2(p_j)$, with $h_2$ the binary entropy in nats. Dephasing $\rho$ in that basis and applying classical subadditivity proves the bound even at endpoint occupations.

2. In a Gaussian state $\omega$, for $A=b(g)$ or $b(g)^\dagger$ and $\Delta A=A-\omega(A)I$,

$$
\omega(\Delta A^\dagger\Delta A),\ \omega(\Delta A\Delta A^\dagger)\le 1/N,
\qquad \operatorname{Var}_\omega Q\le 2M .
\tag{3}
$$

Indeed Wick subtraction in $\omega(B^\dagger B)$ cancels the anomalous product. With $\gamma_{ij}=\omega(a_i^\dagger a_j)$ the remaining kernel on ordered pairs $i<j,k<l$ is $\gamma_{ik}\gamma_{jl}-\gamma_{il}\gamma_{jk}$. Its norm is at most one as the exterior square of a contraction. The reverse order uses the hole matrix $I-\gamma^{\mathsf T}$ and the same bound. Wick expansion of the number variance gives $\operatorname{Tr}\gamma(I-\gamma)+\sum_{ij}|\omega(a_j a_i)|^2$, bounded by $2M$ as in (2).

For any state define the scalar expression

$$
e(\rho)=\rho(d\Gamma(h))/N+\sum_w c_w\prod_{A\,\mathrm{in}\,w}\rho(A),
$$

with one factor per occurrence. If both centered second moments of every letter are bounded by $u$, then

$$
|\rho(H)/N-e(\rho)|\le C u .
\tag{4}
$$

Expand each letter into its mean plus its centered part. Terms with one centered factor vanish. For two or more, keep the first and last centered factors in place and bound the intervening product by its norm. The state Cauchy–Schwarz inequality gives $|\rho(D_1 T D_2)|\le\|T\|\rho(D_1D_1^\dagger)^{1/2}\rho(D_2^\dagger D_2)^{1/2}$. This uses no reordering. Sum at most $2^L$ terms per word and use the coefficient bound.

## 3. A binary observation

Fix $s=1/(2\max(1,\sqrt{R/2}))$ and let

$$
X=X_g=s\,\frac{b(g)+b(g)^\dagger}{2},\qquad \|g\|_2=1 .
$$

Thus $\|X\|\le 1/2$. In a parent state $\rho$ write $\mu=\rho(X)$ and $v=\rho((X-\mu I)^2)$. For $\epsilon=\pm1$ use effects and posterior states

$$
E_\epsilon=(I+\epsilon X)/2,\quad K_\epsilon=E_\epsilon^{1/2},
\quad p_\epsilon=(1+\epsilon\mu)/2,\quad
\rho_\epsilon=K_\epsilon\rho K_\epsilon/p_\epsilon .
$$

Write $\mathbb E_\rho$ for the average over these two children. They remain even if the parent is even. Since the effects commute with $X$,

$$
\rho_\epsilon(X)=\mu+\frac{\epsilon v}{1+\epsilon\mu},
\qquad \mathbb E_\rho(\rho_\epsilon(X)-\mu)^2=\frac{v^2}{1-\mu^2}.
\tag{5}
$$

**Entropy cost.** The same measurement satisfies

$$
0\le S(\rho)-\mathbb E_\rho S(\rho_\epsilon)\le\frac{v}{1-\mu^2}.
\tag{6}
$$

To prove this, replace each posterior for this calculation by $\tau_\epsilon=\sqrt\rho E_\epsilon\sqrt\rho/p_\epsilon$. These matrices have the posterior spectra by the singular-value identity and average to $\rho$. The entropy difference is $\sum_\epsilon p_\epsilon D(\tau_\epsilon\Vert\rho)$, where $D(\tau\Vert\rho)=\operatorname{Tr}\tau(\log\tau-\log\rho)$ on the support of $\rho$. Concavity gives the lower bound. For the upper bound,

$$
D(\tau\Vert\rho)\le\operatorname{Tr}\tau^2\rho^{-1}-1.
$$

Indeed in the two eigenbases weight $\log(t_i/r_j)\le t_i/r_j-1$ by $t_i$ times the squared eigenvector overlap, for eigenvalues $t_i$ of $\tau$ and $r_j>0$ of $\rho$. Zero weights are omitted. For $\tau_\epsilon$ the trace on the right before subtracting one is $\rho(E_\epsilon P E_\epsilon)/p_\epsilon^2\le\rho(E_\epsilon^2)/p_\epsilon^2$, with $P$ the support projection of $\rho$. Subtracting one leaves at most $v/(4p_\epsilon^2)$. Averaging gives (6).

**Disturbance.** With $\Phi_X(A)=\sum_\epsilon K_\epsilon A K_\epsilon$, the averaged child expectation is $\rho(\Phi_X(A))$. For any $A$,

$$
\|\Phi_X(A)-A\|\le \tfrac14\|[X,[X,A]]\|.
\tag{7}
$$

In fact the difference is $-\tfrac12\sum_\epsilon[K_\epsilon,[K_\epsilon,A]]$. For $K=K_\epsilon\ge I/2$, set $Y=[K,A]$. Then $KY+YK=[E_\epsilon,A]=\epsilon[X,A]/2$. Integrating the derivative of $e^{-tK}Y e^{-tK}$ gives

$$
Y=\frac{\epsilon}{2}\int_0^\infty e^{-tK}[X,A]e^{-tK}\,dt,
\qquad \|Y\|\le\tfrac12\|[X,A]\|.
$$

Apply this estimate twice using $[X,[K,A]]=[K,[X,A]]$. This proves (7).

Here are the required bounds uniform in the measured direction, for $D_0=Q/N-I$ and every unit $f$:

$$
\begin{aligned}
\|\Phi_X(b(f))-b(f)\| &\le C N^{-3/2},\\
\|\Phi_X(H/N)-H/N\| &\le C N^{-3/2},\\
\|\Phi_X(D_0^2)-D_0^2\| &\le C N^{-2}.
\end{aligned}
\tag{8}
$$

For details, let $F$ be the skew extension of $f$. Recall the canonical anticommutation relations (CAR), $\{a_i,a_j^\dagger\}=\delta_{ij}I$ and $\{a_i,a_j\}=0$. For example $[B(g),a_k^\dagger]=\sum_j\overline{G_{kj}}a_j$. Expanding the commutator with each $a_k^\dagger a_l^\dagger$ gives

$$
[B(g),B(f)^\dagger]=\langle g,f\rangle I-d\Gamma(FG^\dagger),
\qquad [B(g),B(f)]=0 .
$$

Here $\|FG^\dagger\|_1\le2$ by the Hilbert–Schmidt bounds, and $\|d\Gamma(T)\|\le\|T\|_1$ by singular-value decomposition into rank-one terms. Also $[d\Gamma(T),B(f)^\dagger]$ creates the pair with skew matrix $TF+FT^{\mathsf T}$, of pair norm at most $2\|T\|_{\mathrm{op}}$. Taking adjoints covers annihilators, using $T^\dagger$ when needed. It follows for each normalized letter $A$ that

$$
\|[X,A]\|\le C/N,\qquad \|[X,[X,A]]\|\le C N^{-3/2}.
$$

For clarity on the second estimate, the first commutator is a scalar plus $1/N$ times a one-body operator whose matrix has bounded trace norm. For such a matrix $T$, $TF+FT^{\mathsf T}$ has **trace norm** at most $2\|T\|_1\|F\|_{\mathrm{op}}$. A pair creator with skew matrix $U$ has norm at most $\|U\|_1/2$, by using the singular-value expansion in $\frac12\sum U_{ij}a_i^\dagger a_j^\dagger$. The second commutator therefore contributes another $N^{-1/2}$.

For $d\Gamma(h)/N$ the first commutator is a combination of normalized letters with bounded coefficient sum divided by $N$, so the second is $O(N^{-2})$. The same holds for $D_0$. Apply the product rule twice to words and $D_0^2$. Terms with two first commutators cost $O(N^{-2})$, while a second commutator on a single letter costs $O(N^{-3/2})$. This proves (8) by (7).

## 4. From the canonical ensemble to Gaussians

Start with any state $\rho_0$ on $Q=N$. At a node with state $\rho$, choose a unit $g$ maximizing $\operatorname{Var}_\rho X_g$ and put $v(\rho)$ equal to this maximum. Compactness suffices. Use the observation of Section 3 and continue for $N$ levels. At level $t$ write $\rho_t$ for the random state, $v_t=v(\rho_t)$, and $\mathbb E$ for the path average. This is a finite existence argument.

The potential is $\|z(\rho)\|_2^2$. At any node,

$$
\left\|\mathbb E_\rho z(\rho_\epsilon)-z(\rho)\right\|_2\le C N^{-3/2}
$$

by duality against **all** unit $f$ in the first line of (8), with the same measurement $X$ throughout this duality. Also $\rho(X_g)=s\operatorname{Re}\langle g,z(\rho)\rangle$. Thus (5) implies $\mathbb E_\rho\|z(\rho_\epsilon)-z(\rho)\|_2^2\ge v(\rho)^2/s^2$. Expanding the potential around the parent and using (2) to control the cross term gives

$$
\mathbb E_\rho\|z(\rho_\epsilon)\|_2^2-\|z(\rho)\|_2^2
\ge v(\rho)^2/s^2-C N^{-3/2}.
$$

Telescoping and using (2) again yields

$$
\sum_{t=0}^{N-1}\mathbb E v_t^2\le C,\qquad
\sum_{t=0}^{N-1}\mathbb E v_t\le C\sqrt N .
\tag{9}
$$

Use a deterministic level $0\le t<N$ with $\mathbb E v_t\le C/\sqrt N$. At this level (6), (8) and (9) give

$$
\begin{aligned}
\mathbb E S(\rho_t)&\ge S(\rho_0)-C\sqrt N,\\
|\mathbb E\rho_t(H)-\rho_0(H)|&\le C\sqrt N,\\
\mathbb E\rho_t(D_0^2)&\le C/N,\qquad
\mathbb E|\rho_t(Q)-N|\le C\sqrt N .
\end{aligned}
\tag{10}
$$

The entropy uses the sum over earlier levels, with $1-\mu^2\ge 3/4$. The energy uses at most $N$ steps on $H/N$ and then multiplication by $N$. For number we start with zero squared deviation and use Cauchy–Schwarz at the end. These are averaged bounds even though the choices adapt to the state.

Each node $\rho$ at the selected level satisfies (4) with $u=4v(\rho)/s^2$. Indeed $X_g$ and $X_{ig}$ are $s$ times the real and imaginary parts of $b(g)$. For self-adjoint centered parts $U,V$ use $(U\pm iV)^\dagger(U\pm iV)\le 2(U^2+V^2)$.

Now enforce the mean **at each node**. Write $m=\rho(Q)$. If $m>N$, mix the state with vacuum with weight $\lambda=(m-N)/m$. If $m<N$, mix with the fully occupied state with weight $\lambda=(N-m)/(M-m)$. Otherwise use $\lambda=0$. Call the mixture $\eta$. Then

$$
\eta(Q)=N,\qquad N\lambda\le \max(1,\delta^{-1})|m-N|,
\quad S(\eta)\ge S(\rho)-\lambda M\log 2 .
$$

Let $\omega_\rho$ be the Gaussian replacement of $\eta$ from Section 2. It has mean $N$ and entropy at least $S(\eta)$. Its scalar energy $e(\omega_\rho)=e(\eta)$ differs from $e(\rho)$ by at most $C\lambda$, by telescoping the bounded scalar factors and using $\|d\Gamma(h)\|\le MJ$. The mixture itself need not have small variances. Equations (3) and (4) applied to the Gaussian and to the **original node** give

$$
|\omega_\rho(H)-\rho(H)|\le C(1+Nv(\rho)+N\lambda).
$$

Average this estimate and the entropy inequality, using (10) and the selected level. Since every $\omega_\rho$ is feasible,

$$
F_N^{\mathrm G}\le\mathbb E\mathcal F(\omega_{\rho_t})
\le\mathcal F(\rho_0)+C(1+\beta^{-1})\sqrt N .
\tag{11}
$$

Taking the canonical Gibbs state as $\rho_0$ proves the first comparison. In fact the same ensemble also controls every bounded-length ordered pair word in expectation, with error $O(N^{-1/2})$ per word, by the same expansion and the product-rule estimate used for (8).

## 5. Direct projection of a Gaussian with extensive entropy

Here is the sharper comparison. Set $P_N=\mathbf 1_{\{Q=N\}}$. For a fixed $a>0$, let $\omega$ be any even Gaussian with $\omega(Q)=N$ and $S(\omega)\ge aM$. Write $V=\operatorname{Var}_\omega Q$ and $p=\omega(P_N)$. We will prove, uniformly as $M$ grows,

$$
V\asymp M,\qquad
p=(2\pi V)^{-1/2}+O(M^{-1}),\qquad
\sigma=P_N\omega P_N/p,
\tag{12}
$$

$$
|\sigma(H)-\omega(H)|\le C_a,\qquad
S(\sigma)\ge S(\omega)+\log p-C_a .
\tag{13}
$$

The projected state is defined for all sufficiently large $M$. Constants in this section may also depend on $a$. We allow pure modes and anomalous correlations. The proof uses the Pfaffian approach to paired counting statistics (see [Klich](https://arxiv.org/pdf/1403.7824) for context). We derive the particular identities and uniform estimates below. We first prove the claims for a given Gaussian and then show that every minimizing Gaussian satisfies the entropy hypothesis at fixed positive temperature.

### 5.1. Fourier tails, including the parity angle

Use the Majoranas $c_{2j-1}=a_j+a_j^\dagger$, $c_{2j}=i(a_j^\dagger-a_j)$ in physical mode order. Put

$$
A_{ij}=\omega(c_i c_j)-\delta_{ij},\qquad
J_0=\bigoplus_{j=1}^M\begin{pmatrix}0&1\\-1&0\end{pmatrix},
\qquad D(t)=\cos(t/2)J_0-\sin(t/2)A .
$$

Here $A$ is purely imaginary and skew. In the normal form of Section 2 its singular values are $|2p_j-1|$, each repeated twice, where the $p_j$ are the independent occupations. Indeed the Gaussian is the independent state in those modes since all Wick moments agree and Majorana products span the full matrix algebra. Thus $\|A\|_{\mathrm{op}}\le1$ and

$$
1-\frac{\|A\|_{\mathrm{HS}}^2}{2M}
=\frac4M\sum_j p_j(1-p_j)\ge b_a>0 .
\tag{14}
$$

For the inequality choose $u\in(0,1/2)$ with $h_2(u)<a/2$. At least $aM/(2\log 2)$ of the occupations lie in $[u,1-u]$, by the entropy bound.

The centered characteristic function is

$$
\chi(t)=\omega(e^{it(Q-N)})=e^{it(M/2-N)}\operatorname{Pf}D(t).
\tag{15}
$$

In fact $2a_j^\dagger a_j-I=i c_{2j-1}c_{2j}$. Expand the product over $j$ of $\cos(t/2)-\sin(t/2)c_{2j-1}c_{2j}$ and use Wick's rule for the selected pairs of Majoranas. This is precisely the Pfaffian expansion, since the terms selected from $J_0$ use disjoint adjacent pairs and hence give positive reordering sign.

For a skew matrix $T$ of size $2d$, the determinant identity $\operatorname{Pf}(T)^2=\det T$ and the arithmetic-geometric mean bound on squared singular values give

$$
|\operatorname{Pf}T|\le \left(\frac{\|T\|_{\mathrm{HS}}^2}{2d}\right)^{d/2}.
\tag{16}
$$

For real $t$ the cross term in $\|D(t)\|_{\mathrm{HS}}^2$ vanishes, since $A$ is purely imaginary. By (14) its squared norm is at most $2M(1-b_a\sin^2(t/2))$. In particular for $|t|\le\pi$,

$$
|\chi(t)|\le e^{-c_a M t^2}.
\tag{17}
$$

For instance one may take $c_a=b_a/(2\pi^2)$ using $|\sin(t/2)|\ge |t|/\pi$. This also implies $V\ge 2c_a M$ by expansion at zero, and (3) supplies the upper bound.

### 5.2. Two kinds of insertions

We need the following properties for
$G(t)=\omega(Y e^{it(Q-N)})$,
first with $Y=H/N$, then with $Y=(\log\omega+S(\omega)I)/M$ where the logarithm is taken on the support. For some fixed $t_0>0$ they are

$$
\begin{aligned}
G(t)&=\chi(t)g(t),\qquad
|g(t)|\le C_a && (|t|\le 2t_0,\ t\ \text{complex}),\\
|G(t)|&\le C_a M^2 e^{-c'_a M} && (t_0\le |t|\le\pi,\ t\ \text{real}),
\end{aligned}
\tag{18}
$$

with $g$ analytic on a neighborhood of the indicated disk. We choose $t_0$ small enough that $\|D(t)-J_0\|_{\mathrm{op}}<1/2$ even on a slightly larger disk. All constants are independent of the individual occupations.

**Energy.** It suffices to treat an ordered product $Y=y_1\cdots y_{2l}$ of a bounded number of linear Majorana fields $y_j=\sum_i T_{ji}c_i$, with coefficient rows of norm at most one. Indeed each pair letter is a sum of products of two such fields with absolute coefficient sum at most $\sqrt{M/(2N)}$, by the row decomposition in Section 2. A unit-norm linear combination of annihilators or of creators has Majorana coefficient norm $1/\sqrt 2$. Similarly a singular-value decomposition of $h$ gives an absolute coefficient sum at most $MJ/N$ for $d\Gamma(h)/N$. Multiply the decompositions in their original order and apply the word bound.

Define $U$ by $U_{jk}=\omega(y_jy_k)$ for $j<k$, completed by skew symmetry with zero diagonal, and $W_{ji}=\omega(y_j c_i)$, so $W=T(I+A)$. Both have bounded Hilbert–Schmidt norm for fixed $l$. For any scalar $r_t$ with $r_t^2=-\sin(t/2)$, Wick expansion as in (15) gives

$$
G(t)=e^{it(M/2-N)}
\operatorname{Pf}\begin{pmatrix} U&r_t W\\-r_t W^{\mathsf T}&D(t)\end{pmatrix}.
\tag{19}
$$

To see the coefficients, a physical pair of indices not joined by the cosine term contributes two indices to the remaining Wick product, each carrying $r_t$. Its contractions with the inserted fields use the ordered two-point function, including the diagonal part of $I+A$. This also handles repeated fields. For real angles the squared Hilbert–Schmidt norm of the enlarged matrix is at most $2M(1-b_a\sin^2(t/2))+O_l(1)$, proving the second line of (18) by (16).

Near zero, block elimination by a determinant-one congruence gives

$$
g(t)=\operatorname{Pf}\big(U+r_t^2 W D(t)^{-1}W^{\mathsf T}\big).
$$

Indeed multiply the matrix in (19) on the left by the block unit upper triangular matrix with upper-right block $-r_t W D(t)^{-1}$ and on the right by its transpose. The Pfaffian congruence rule follows from its alternating multilinear definition. The remaining Pfaffian has fixed size and bounded analytic entries, independent of the square-root choice. This proves (18) for the energy, and for each fixed-length product separately.

**Entropy.** For real $u$ near zero put $\omega_u=\omega^{1+u}/\operatorname{Tr}\omega^{1+u}$. Differentiating $\omega_u(e^{it(Q-N)})$ at $u=0$ with $N$ held fixed gives $M G(t)$ for the second insertion. This includes singular states because the support is fixed. In the same normal modes the occupations become

$$
p_j(u)=\frac{p_j^{1+u}}{p_j^{1+u}+(1-p_j)^{1+u}} .
$$

Their derivatives at zero are $p_j(1-p_j)\log(p_j/(1-p_j))$, uniformly bounded with value zero at the endpoints. Consequently the derivative $\dot A$ of the covariance has bounded operator norm. With $\dot D=-\sin(t/2)\dot A$, differentiation of (15) near zero gives

$$
g(t)=\frac1{2M}\operatorname{Tr}\big(D(t)^{-1}\dot D(t)\big),
\qquad g(0)=0.
$$

For the real tail, differentiate the Pfaffian directly. Each upper-triangular derivative multiplies, up to sign, a principal Pfaffian with two indices removed. Its squared matrix norm in (16) is at most that of $D(t)$ and its size is $2M-2$. Thus each term decays exponentially on the indicated tail, even at a zero of the full Pfaffian. There are $O(M^2)$ terms and each entry of $\dot D$ is bounded. This proves (18) without any lower bound on the nonzero eigenvalues of $\omega$.

### 5.3. Cancellation at the mean

An analytic logarithm of $\chi$ near zero is
$it(M/2-N)+\tfrac12\operatorname{Tr}\log(J_0^{-1}D(t))$, with the matrix logarithm given by its convergent power series. It vanishes at zero and is bounded by $CM$ on the disk of radius $2t_0$. Its first two derivatives at zero are $0$ and $-V$. Hence for real $|t|\le t_0$, by Taylor expansion with Cauchy bounds,

$$
\log\chi(t)=-Vt^2/2+O(M|t|^3),\qquad
|\chi(t)-e^{-Vt^2/2}|\le C M|t|^3 e^{-c M t^2}.
\tag{20}
$$

For the second estimate interpolate linearly between the two exponents. Both real parts are at most $-cMt^2$ by (17) and the variance bound. Since $P_N=(2\pi)^{-1}\int_{-\pi}^{\pi}e^{it(Q-N)}\,dt$, Fourier inversion using (17) and (20) gives (12), since the integral of $M|t|^3e^{-cMt^2}$ is $O(M^{-1})$.

For either insertion, $g(t)-g(0)=g'(0)t+O(t^2)$ with uniform constants by (18). The linear term integrates to zero against the centered Gaussian on $[-t_0,t_0]$. The integrated remainder and the cost of using (20) in the linear term are bounded by

$$
C\int_{\mathbb R}\big(t^2+M|t|^4\big)e^{-c M t^2}\,dt=O(M^{-3/2}).
$$

The tails are exponentially small by (17)–(18). Dividing by $p\asymp M^{-1/2}$ proves

$$
\left|\frac{\omega(Y P_N)}p-\omega(Y)\right|\le C_a/M .
\tag{21}
$$

For $H/N$ this proves the energy bound in (13), since $H$ commutes with $P_N$. For the other insertion, the quotient in (21) need not be the expectation in $\sigma$. Instead define $\tau=\sqrt\omega P_N\sqrt\omega/p$. It has the same nonzero spectrum as $\sigma$, and (21) gives

$$
|-\operatorname{Tr}\tau\log\omega-S(\omega)|\le C_a .
$$

For completeness the projection inequality of [Tanabe and Nakada, Section IV, (94)–(98)](https://arxiv.org/pdf/nucl-th/0410054#page=21) follows by diagonalizing $P_N\omega P_N$ in the sector. For each eigenvector $v$ there, with eigenvalue $x=\langle v,\omega v\rangle$, convexity gives $x\log x\le\langle v,\omega\log\omega\,v\rangle$ with $0\log 0=0$. Sum and normalize to get

$$
S(\sigma)\ge -p^{-1}\operatorname{Tr}(P_N\omega\log\omega)+\log p
=-\operatorname{Tr}\tau\log\omega+\log p .
$$

Combining with the preceding estimate proves (13). In particular this uses no commutation of $P_N$ with $\omega$.

### 5.4. Why minimizers have extensive entropy

Let $\omega$ minimize the Gaussian functional, let $\nu$ be the product state of occupation $\theta=N/M$, and let $\omega_\lambda$ match the two-point functions of $(1-\lambda)\omega+\lambda\nu$ for $0<\lambda<1$. This Gaussian has mean $N$. As in Section 4, bounded scalar products and (3)–(4) imply

$$
|\omega_\lambda(H)-\omega(H)|\le C(N\lambda+1).
$$

Let $\epsilon_0=\min(1/R,\delta/(1+\delta))>0$. Since $|2\theta-1|\le 1-2\epsilon_0$, the skew covariance of $\omega_\lambda$ has operator norm at most $1-2\lambda\epsilon_0$ by convexity. All its normal occupations lie in $[\lambda\epsilon_0,1-\lambda\epsilon_0]$. Minimality now implies

$$
S(\omega)\ge S(\omega_\lambda)-\beta C(N\lambda+1)
\ge M h_2(\lambda\epsilon_0)-\beta C(N\lambda+1).
$$

At fixed $\beta$ choose $\lambda$ sufficiently small that $h_2(\lambda\epsilon_0)>2\beta C\lambda$ using the divergent slope at zero. This gives $S(\omega)\ge aM$ for some fixed $a>0$ and all sufficiently large $M$. This argument does not require a uniform spectral gap for the covariance.

### 5.5. The sharp side of the comparison

Apply (12)–(13) to the minimizer. By the canonical variational principle,

$$
F_N-F_N^{\mathrm G}
\le \mathcal F(\sigma)-\mathcal F(\omega)
\le -\beta^{-1}\log p+C_\beta
\le \frac{\log N}{2\beta}+C_\beta .
\tag{22}
$$

Here $\log M=\log N+O(1)$. To see sharpness, take $H=0$. The independent state of occupation $\theta$ maximizes entropy at the given mean by dephasing in occupation number, subadditivity and concavity of $h_2$. The uniform sector state maximizes entropy at fixed number. Stirling's formula gives

$$
F_N-F_N^{\mathrm G}
=\beta^{-1}\left(M h_2(\theta)-\log\binom{M}{N}\right)
=\frac{\log N}{2\beta}+\frac{\log(2\pi(1-\theta))}{2\beta}+O_\beta(N^{-1}).
$$

This saturates the logarithmic coefficient. Together with (11), (22) proves the theorem. The entropy hypothesis in the projection lemma is essential to this proof. For example the equal-amplitude BCS superposition of vacuum and a filled two-mode pair has mean one and zero one-particle weight. Tensoring with arbitrarily many fully occupied or empty modes can preserve that obstruction even at an interior filling ratio. Positive temperature entered through minimality in Section 5.4.
