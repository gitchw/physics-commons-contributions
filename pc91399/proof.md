# Four isotropic pairs at rank five

## 1. Result and conventions

Let $|\Phi^+\rangle=(|00\rangle+|11\rangle)/\sqrt2$, $\Phi=|\Phi^+\rangle\langle\Phi^+|$ and $\rho(F)=F\Phi+(1-F)(I-\Phi)/3$. Throughout, the cut is **all four Alice qubits versus all four Bob qubits**. Vectorize a complex $16\times16$ matrix $L$ as $\sum_{ij}L_{ij}|i\rangle_A|j\rangle_B$. Its Schmidt rank is the ordinary matrix rank. Write $F_*$ for the largest $F$ with $\mathrm{SN}(\rho(F)^{\otimes4})\le5$.

Call a unit Frobenius-norm matrix of rank at most five a **seed**. Define $\mathcal B$ by requiring a seed to have the form

$$
 L=\sum_{s\in\{0,1\}^3}
 |u_{1s_1}u_{2s_2}u_{3s_3}\rangle
 \langle v_{1s_1}v_{2s_2}v_{3s_3}|\otimes L_s .
$$

Here each $u_i$ and $v_i$ is an orthonormal qubit basis, chosen independently, and the $L_s$ are arbitrary complex two-by-two matrices. One may permute the four sites. The choices may vary between seeds. The ranks of the blocks sum to the rank of $L$. This condition allows different row and column bases on the three sites, complex phases and non-Hermitian blocks. We use the same homogeneous conditions on nonzero unnormalized matrices when convenient.

**Theorem.** There is an algebraic number $f$ specified in Section 3 with

$$
0.74736336186027887816530693817908914997
< f <
0.74736336186027887816530693817908914998 .
$$

1. A single seed, averaged over finitely many local unitaries and permutations, prepares $\rho(f)^{\otimes4}$. Its Schmidt number is exactly five. In particular
   $f\le F_*\le F_B=5^{1/4}/2$ and $F_B-f<0.000311029$.
2. A decomposition using only $\mathcal B$ exists exactly for $0\le F\le f$. At $f$ all its seeds agree with the constructed one up to phase, site permutations and conjugation by a product of qubit unitaries.
3. This same threshold holds if $\mathcal B$ is enlarged to some open neighborhood in the space of all seeds. In every rank-at-most-five preparation at $F\ge0.7476$, the total probability outside that neighborhood exceeds $1/25$. The neighborhood radius is existential.

The result leaves open whether $F_*=F_B$. The witness below is proved nonnegative near $\mathcal B$. Its sign on the rest of the rank-five manifold is unknown.

## 2. Twirling and the witness

Use Hermitian Pauli words $W\in\{I,X,Y,Z\}^{\otimes4}$ and put

$$
 A_j(L)=\sum_{\mathrm{wt}(W)=j}|\mathrm{Tr}(WL)|^2,\qquad
 Q_c(L)=\sum_{j=0}^4 c_j A_j(L).
$$

Product-unitary conjugation preserves each $A_j$ because it preserves the identity and traceless subspaces separately at every site. The total is $\sum_j A_j=16\|L\|_F^2$. On a unit seed the normalized sector masses are $A_j/16$. Indeed, the normalized vectorized Paulis are an orthonormal product Bell basis. Conjugation by the local Pauli group removes cross terms in this basis by sign averaging. Conjugations permuting the three nonidentity Paulis up to signs then uniformize each nonidentity sector independently. For instance the Hadamard and phase gates generate the necessary permutations. Finally average over simultaneous permutations of the pairs. All operations preserve Schmidt rank and membership in $\mathcal B$. Thus the resulting state equals $\rho(F)^{\otimes4}$ precisely when the masses are

$$
 p_j(F)=\binom4j F^{4-j}(1-F)^j .
$$

The same sector projectors give these masses in expectation for **any** decomposition of the target. Hence the expected value of $Q_c/16$ is $g(F)=\sum_j c_j p_j(F)$. For a unit matrix of rank at most $k$, $|\mathrm{Tr} L|\le \sum_i\sigma_i(L)\le\sqrt{k}$. This proves the joint Bell bound $16F^4\le k$.

First consider matching bases, made computational by conjugation. Write each block as $(a_s I+\mathbf b_s\cdot\boldsymbol\sigma)/2$ with complex coefficients. Use the real Walsh matrix $W_{hs}=(-1)^{h\cdot s}$ on three bits, with indices $0,\ldots,7$ and binary dot product. In this formula $W$ denotes the Walsh matrix only. On a specified support $S$ define

$$
 M_{st}=\sum_h W_{hs}W_{ht}c_{|h|},\qquad
 N_{st}=\sum_h W_{hs}W_{ht}c_{|h|+1},\qquad s,t\in S.
$$

Only $I,Z$ contribute on the first three sites. Thus $Q_c=a^*Ma+\sum_{\ell=1}^3 b_\ell^*N b_\ell$, where $b_\ell$ is the column of $\ell$th components. A rank-at-most-one block has $a_s^2=\sum_\ell b_{\ell s}^2$ by its determinant. Consequently $\|\mathbf b_s\|^2\ge |a_s|^2$, including for complex blocks. For a diagonal matrix $D=\operatorname{diag}(d_s)$ with $d_s\ge0$ and $d_s=0$ on blocks allowed rank two, it suffices to prove

$$
 M+D\succeq0,\qquad N-D\succeq0. \tag{1}
$$

Indeed, $Q_c$ is the sum of the corresponding four quadratic forms plus $\sum_s d_s(\|\mathbf b_s\|^2-|a_s|^2)$.

## 3. Simultaneous specification of seed and dual

For the exceptional support $S=(0,1,2,4,6)$, use vectors in the order shown. The eighteen unknowns, in order, are

$$
 z=(a_0,a_1,a_2,x_1,x_2,x_3,y_1,y_2,y_3,r,c_0,c_1,c_2,c_3,d_0,d_1,d_2,d_3).
$$

The subscripts here label parameters. Define the five-entry vectors

$$
\begin{aligned}
 a&=(a_0,a_1,a_2,a_2,5-a_0-a_1-2a_2),\\
 x&=(a_0,x_1,x_2,x_2,x_3),\qquad y=(0,y_1,y_2,y_2,y_3),\\
 d&=(d_0,d_1,d_2,d_2,d_3),\qquad c=(c_0,c_1,c_2,c_3,4).
\end{aligned}
$$

Define $L_0$ by the five blocks $(a_s I+x_s Z+y_s X)/2$, now using site labels for vector entries. Other blocks vanish. Use $f=1/(1+r)$. Let $E(z)$ be the following polynomial residuals in the indicated order.

* Set $x_s^2+y_s^2-a_s^2=0$ at $s=1,2,6$.
* For $j=1,2,3,4$ set
  $$
  \sum_{|h|=j}(Wa)_h^2+
  \sum_{|h|=j-1}\big((Wx)_h^2+(Wy)_h^2\big)
  -25\binom4j r^j=0 ,
  $$
  using zero extension outside $S$.
* Set $(M+D)a=0$ and $(N-D)x=0$ at labels $0,1,2,6$, followed by $(N-D)y=0$ at labels $1,2,6$.

Exchanging the two bits of weights 2 and 4 gives the omitted duplicate rows. The remaining row at 0 for $y$ follows from $x^T(N-D)y=0$ and $x_0=a_0>0$.

Here is a rational specification of the root. Start from the decimals in `approximate()` in [check.py](check.py), interpreted as exact rationals. Take six Newton steps for $E$, rounding coordinates to the nearest multiple of $10^{-65}$ after each step, with ties to even. Denote the output by $z_c$. Use the unique real root in the closed max-norm ball about $z_c$ of radius $\epsilon=10^{-40}$. For orientation, $r$ is about $0.33803722665$ and $c$ is about $(-4.65283506,2.02133663,2.18325861,2.39845243,4)$.

**Existence and uniqueness.** The verifier uses rational arithmetic. The symmetric four-point derivative at steps $\pm1,\pm2$ with coefficients $(1,-8,8,-1)/12$ in order $-2,-1,1,2$ is exact through degree four. For $B=E'(z_c)^{-1}$ the checks give $\|B\|_\infty<10^6$ and $\|BE(z_c)\|_\infty<\epsilon/2$, using the induced matrix norm. On this ball the coordinates have modulus below 31. Every second partial of a component of $E$ has modulus below $10^8$. To see this, each Walsh linear form has coordinate slopes at most 10, each entry of $M+D$ or $N-D$ has slopes at most 9, and the quadratic sums contain at most 24 products with slopes at most 10. The separate powers of $r$ contribute at most $150\cdot12\cdot31^2$. Thus $z\mapsto z-BE(z)$ has Lipschitz constant at most $\|B\|_\infty18^2\,10^8\epsilon<1/2$ and maps the ball into itself. The fixed point is a nonsingular polynomial root, hence algebraic. Indeed, if its coordinates generated an extension of positive transcendence degree over the rationals, partial differentiation with respect to a transcendence basis element would extend through the finite separable algebraic part by implicit differentiation of minimal polynomials. Differentiating the system would then put a nonzero vector in the Jacobian kernel. The isolation and the displayed decimal bounds use `isolate` and `bracket`.

In particular the five entries of $a$ are positive, $y_1>0$, $x_1,x_2>0$, $y_2<0$, every $d_s>0$, and $c_0<c_1<c_2<c_3<c_4$. The sign checks have much more slack than the possible changes of at most $4\epsilon$ in the affine entries.

**Preparation.** The five occupied blocks are positive of rank one. We have $\mathrm{Tr} L_0=5$, $A_0=25$ and $A_j=25\binom4j r^j$. Their sum is $25(1+r)^4$, so normalized $L_0$ gives the target by Section 2. Since $4<16f^4<5$, the Schmidt number is exactly five. The null equations and the five vanishing determinants give $Q_c(L_0)=0$. Thus $g(f)=0$. For a separate implementation check, `replay_paulis` evaluates all 256 real Pauli words up to phase at the rational center. It checks the target residuals and stationarity there to $10^{-45}$, as well as exact Parseval and agreement of the gradient formulas. The contraction proof establishes the actual root. Also $g$ is strictly decreasing on $[0,1]$, since the binomial number of nonidentity outcomes decreases stochastically with $F$ and the coefficients strictly increase.

## 4. Exact block threshold and all equality cases

Assign to the eight labels capacities $0,1,2$ of total five, each dominating its actual block rank. Such an assignment always exists. Bit permutations and XOR translations preserve $M,N$ up to relabeling. The verifier enumerates all 504 assignments and checks their partition into 19 orbits.

On $S$ with five unit capacities, the verifier checks positive definiteness of the principal submatrices of $M+D$ deleting label 0, and of $N-D$ deleting labels 0 and 1. The missing dimensions are accounted for by the kernel vector $a$ and the two kernel vectors $x,y$, respectively. Their deleted entries have full rank since $a_0 y_1\ne0$. By subtracting kernel vectors one can set the deleted coordinates of any argument to zero. This proves (1) with precisely these kernels.

For the other 18 representatives, `TABLE` gives the support as digits and the diagonal multipliers as integers times $40/428656$. A zero marks capacity two. Both matrices in (1) are positive definite on the full support. Specifically, `principal` checks all leading principal minors of each indicated matrix at $z_c$ by exact elimination. They exceed $10^{-15}$. Entries there have modulus below 400 and move by at most $9\epsilon$. By the determinant expansion and telescoping each product, any minor changes by at most $5!\,5\,401^4\,9\epsilon<10^{-15}$. This proves the assertions at the root.

For matching bases, nonzero equality therefore requires the exceptional pattern and scalar column proportional to $a$. If that column vanished, the strictly positive multipliers would force all vector entries to vanish. Rescale to make the scalar column exactly $a$. Equality in the determinant estimate makes every vector entry real, since $\sum_\ell b_{\ell s}^2=\sum_\ell |b_{\ell s}|^2$. The kernel conditions now give $\mathbf b_s=x_s U+y_s V$ for fixed real three-vectors $U,V$. The block at 0 forces $\|U\|=1$. At labels 1 and 2 we have

$$
 2 x_s(U\cdot V)+y_s(\|V\|^2-1)=0 .
$$

The two rows are independent by the signs in Section 3. Hence $U,V$ are orthonormal and a single qubit conjugation maps the original ordered pair of Pauli axes to them. This follows, for example, by composing rotations about Pauli axes, implemented by $\exp(-i\theta\sigma/2)$. The orbit operations on the first three sites are also allowed conjugations and permutations.

**Different bases.** At one of the three sites use the isometry taking label $b$ to the Hilbert–Schmidt unit vector $|u_b\rangle\langle v_b|$. The compression of projection onto the identity direction $I/\sqrt2$ has entries $\overline{\alpha_b}\alpha_{b'}/2$, with $\alpha_b=\langle v_b|u_b\rangle$. Both diagonal overlaps have the same modulus $\sqrt p$ since the basis change is a two-by-two unitary. Absorb their phases into the block coefficients, choosing arbitrary phases if $p=0$. The two compressed effects for identity and traceless sectors become $pE,I-pE$, where $E$ is the all-ones two-by-two matrix divided by two, the matched-basis identity effect. Apply this separately on all three sites. The resulting sector distribution is that of the matched seed with the adjusted phases, followed by independently changing each identity outcome to traceless with probability $1-p$ on that site. These changes preserve total mass and only increase the weight index. The adjusted seed has identical block ranks.

This proves nonnegativity for all of $\mathcal B$. Equality forces matched-seed equality and $p=1$ on each of the three sites, since the matched equality seed has positive all-identity mass. The row and column bases then coincide up to phases. This proves the claimed rigidity and rules out $F>f$ in this class.

To obtain every $1/4\le F\le f$, apply independent one-sided qubit depolarization, retaining each qubit with probability $(F-1/4)/(f-1/4)$ and otherwise replacing it by $I/2$. The replacement channel is a Pauli average, so every resulting pure component still has the allowed form with independent row and column bases. For $0\le F\le1/4$ twirl a product vector of Bell overlap $F$ on each pair, for example $|0\rangle\otimes(\sqrt{2F}|0\rangle+\sqrt{1-2F}|1\rangle)$. Its fourfold product is allowed.

## 5. Local optimality in the unrestricted complex rank manifold

This section proves that the witness still works in a whole neighborhood of the class. The exact Hessian checks are independent of the dual tests on the other 18 patterns.

Define $\mathcal C(L)=\sum_W c_{\mathrm{wt}(W)}\mathrm{Tr}(WL) W$, and $G=\mathcal C(L_0)$. The quadratic form is $\langle L,\mathcal C(L)\rangle$ in the Frobenius inner product. The map has real coefficients in the matrix-unit basis because each Pauli is real or purely imaginary. At an occupied block $t$, the kernel equations give

$$
 G_t=d_t(-a_t I+x_t Z+y_t X).
$$

On all eight labels its blocks have scalar, $Z$ and $X$ coefficients obtained by applying $M,N,N$ to $a,x,y$ with all eight output rows. In particular $G$ annihilates the range of $L_0$ on both sides.

Decompose row and column spaces into that range and its orthogonal complement. Near $L_0$ the upper left five-by-five block is invertible, so rank at most five means the bottom right block is exactly the product of the bottom left block, inverse top left block and top right block. The tangent matrices $Z'$ have zero bottom right block. The constant and linear terms of the witness vanish. Its quadratic term in these tangent coordinates is

$$
 \mathcal H(Z')=Q_c(Z')+2\,\mathrm{Re}\,\mathrm{Tr}(G^\dagger Z' L_0^+ Z'), \tag{2}
$$

where $L_0^+$ inverts the nonzero eigenvalues and is zero on the kernel. This follows by expanding the bottom right block just described. Real and purely imaginary tangent matrices decouple. Writing the latter as $i$ times a real matrix changes only the sign of the curvature term in (2).

### A finite check of the positive directions

For an occupied $t$, put $b_t=y_t/(a_t+x_t)$ and use the orthogonal vectors $u_{t0}=(1,b_t)^T$ and $u_{t1}=(-b_t,1)^T$. For unoccupied labels take the coordinate vectors. The first vector at each occupied label is called active, with eigenvalue $a_t$. Use real dyads $|t,u_{ti}\rangle\langle s,u_{sj}|$ with at least one active index. They form a basis of the 135-dimensional real tangent space. Group them by $m=t\mathbin{\mathrm{xor}}s$.

For clarity, the entries used in `form` can be derived without forming any large matrix. Associate to a dyad with qubit vectors $u,v$ the four real entries

$$
 h=(u^T v,\ u_0v_1+u_1v_0,\ u_0v_1-u_1v_0,\ u_0v_0-u_1v_1).
$$

These are the four Pauli traces up to a fixed phase on the $Y$ coordinate. Different masks are orthogonal for the first term of (2), since the flip pattern of a contributing Pauli is fixed. For two dyads of the same mask with row labels $t,T$ and entries $h,h'$, this term has matrix entry

$$
 \sum_{k=0}^7 W_{kt}W_{kT}
 \left(c_{|m\lor k|}h_0 h'_0+
 c_{|m\lor k|+1}\sum_{\ell=1}^3 h_\ell h'_\ell\right).
$$

Here $\lor$ is bitwise OR. This is obtained by using $X^m Z^k$ on the three label qubits, with an immaterial common phase. The curvature contribution for dyads $D,E$ is the signed sum of $\mathrm{Tr}(G D L_0^+ E)$ and the swapped term. The ordered term requires the inner indices to be the same active vector at some $s$, and the outer vectors to be inactive at the same label $t$. It then equals $(1+b_s^2)/a_s$ times the matrix element of $G_t$ between the outer vectors. This also preserves masks.

Delete the following dyads, specified as $(t,i,s,j)$.

* For $m=0$, delete $(0,0,0,0)$ and $(0,0,0,1)$, plus $(1,0,1,1)$ on the imaginary side.
* For $m=1,2,4$, delete $(0,0,m,1)$ on each side.
* Keep everything for the other masks.

The resulting principal restrictions are positive definite. Here are the error details for the integer test in `positive`. Throughout the isolating ball, $a_s>0.8$, $a_s+x_s>1$, $|y_s|<1$, the affine seed entries have modulus below 2 and $|c_j|<5$, by `geometry` and `isolate`. Along any direction of max norm one the seed entries change at rates at most 4 and the weights at rates at most 1. Thus $|b_s|<1$ and its rate is at most 6 by the quotient rule. The inverse factor $(1+b_s^2)/a_s$ is below 3 with rate below 30. The entries of $G_t$ have modulus at most 1200 and rate at most 5000, by their eight Walsh summands. Each component of $h$ has modulus at most 2 and rate at most 24. The product rule in the two displayed constructions gives an entrywise rate below $10^{15}$, a deliberately loose bound. For example each ordered curvature term has rate at most $4(30\cdot1200+3(12\cdot1200+5000))$.

At the center the code rounds each entry times $10^{14}$ to the nearest integer, subtracts $100 I$ and verifies all leading minors are positive by fraction-free elimination. At each step the pivot is the next leading determinant, by the Schur complement determinant formula, with exact division by the preceding determinant. The root error plus rounding has operator norm at most $32(10^{15}\epsilon+0.5\cdot10^{-14})<100\cdot10^{-14}$ before scaling, since each block has at most 32 rows. This proves positivity on 130 real and 129 imaginary directions.

### Null directions and neighborhood

The 270-dimensional real tangent space contains 11 independent null directions. There are real scaling and global phase, two infinitesimal conjugations on each of the three label qubits generated by $iX,iY$, and all three infinitesimal qubit conjugations on the last qubit. These are in the bilinear kernel by differentiating stationarity along the orbit of zero critical points. For independence, scaling and phase are detected by the trace. The first three pairs have distinct nonzero masks, with one real and one imaginary variation per mask. Neither variation vanishes because flipping the corresponding bit changes the support or a block. The final three have zero mask and are independent since the blocks at 0 and 1 have nonparallel Bloch vectors and have no common nonzero traceless skew-Hermitian commutant.

Together with the 259 positive directions this accounts for the full dimension. To see local nonnegativity explicitly, use the Schur complement chart restricted to those 259 directions, followed by the eleven symmetry parameters near the identity. The derivative is invertible. In the restricted chart the positive quadratic term dominates the higher-order remainder near zero. The symmetry parameters preserve sign, so the inverse function theorem gives a neighborhood in the full rank-five manifold. The same holds at every normalized equality point by Section 4. A neighborhood of such a point among seeds has rank five because a nonzero five-by-five minor persists.

At all other points of $\mathcal B$ strict positivity persists by continuity. This proves the neighborhood assertion. In fact $\mathcal B$ is compact by its unitary and bounded block parametrization with the closed rank constraint, so some uniform positive Frobenius distance around it suffices. No explicit distance is claimed.

For any seed, the Bell bound and increasing coefficients give $Q_c/16\ge (5c_0+11c_1)/16>-0.065$. For $F\ge0.7476$, $g(F)\le g(0.7476)<-0.0027$. Both scalar inequalities use only rational center values with error at most $\epsilon$. The probability outside the nonnegative neighborhood must therefore exceed $0.0027/0.065>1/25$. This is a statement about a fidelity interval and an enlarged seed class. It does not improve every earlier endpoint-only weight estimate.
