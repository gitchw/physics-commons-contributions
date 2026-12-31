# Bell violation from product zeros on conditional supports

**Physics Commons PC-8562**

曹皓玮 | 广州工商学院 | | gitchw | solver

## 1. Result and scope

Let $\rho$ be a density operator on finite-dimensional $A\otimes B$. The following sufficient condition uses one copy to specify data for a finite experiment on identical copies.

**Theorem 1.** Choose effects $0\le E\le I_A$, $0\le H\le I_B$ with
$p=\operatorname{Tr}\rho(E\otimes H)>0$. Choose subspaces $U\subseteq A$, $V\subseteq B$ containing the respective supports of

$$
 \rho_{A|H}=\operatorname{Tr}_B[(I\otimes H)\rho],\qquad
 \rho_{B|E}=\operatorname{Tr}_A[(E\otimes I)\rho].
$$

Let $P,Q$ project onto $U,V$. Suppose there are finitely many products
$u_j\otimes v_j\in\ker\rho$ such that

$$
 \{Pu_j\otimes Qv_j:j\in J\}^{\perp}\ \text{in } U\otimes V
 \quad\text{contains no nonzero product vector}. \tag{1}
$$

Then some finite number of copies gives a two-party Bell violation after invertible local filtering heralded before the settings. Only the supplied copies are shared. If $U=A$, Alice need not filter. The hypotheses can also be tested on any fixed block, counting its size in the final copy number.

Here and below a product vector has the bipartite meaning, allowing arbitrary collective vectors within each laboratory. Condition (1) is a finite rank test. For every red-blue coloring of $J$, either the red $Pu_j$ span $U$ or the blue $Qv_j$ span $V$. Failure gives a nonzero product orthogonal to the list. Conversely, for an orthogonal product, color red wherever the first factor is orthogonal and blue elsewhere. Zero projected products can be deleted.

As a check, for a separable state with $p>0$ some pure product in its decomposition has positive overlap with both effects. Its two factors belong to the corresponding conditional supports and its product is orthogonal to every kernel vector. It therefore contradicts (1), as required.

**Application.** The first real $6\times10$ PPT composition in [Kuprel, Section 9.3](https://github.com/Kuprel/oqm-n12/blob/ee77490c0a9a9b4aed3fb3ea122fc3dbaec55ff0/N12.tex) satisfies Theorem 1 with $U=A$ and $\dim V=9$. Its normalized Choi matrix has rank 45. Filtered realignment fails on every block. No unfiltered power can win a finite game perfectly with a strict classical gap. Even a successful single-copy product filter leaves a product in the range, ruling out perfect play on powers of that output. Sections 4–6 give the certificate, a family and a noise bound.

For $U=A,V=B$, the coloring condition is Huff's sufficient condition for **perfect** play on some tensor power [Huff, Theorem 15 and Corollary 16](https://hexagonmath.org/pdf/2612.02235v1). We use its selection game. Projecting a kernel product need not give a zero of the compressed state. Section 3 handles this issue by lifting measurement effects to the original factors, introducing an invertible filter and charging failures against two extra settings. There is no claim of perfect play in Theorem 1. The general question for arbitrary entanglement remains open here.

## 2. The finite selection game

We give the required form of Huff's construction, following the four-copy presentation in Kuprel, Section 9.4. In this step $a_j=Pu_j$ and $b_j=Qv_j$ are just vector lists. No state with those kernel products is assumed.

There are finite question sets $X,Y$ and $k$ copies, with the following properties.

1. Each ordinary question has a nonempty set of allowed labels. Every pair of deterministic answer functions using allowed labels gives equal labels for some pair of questions.
2. There are POVMs on $U^{\otimes k},V^{\otimes k}$ using just the allowed labels. Each effect is a sum of rank-one terms. Each term has a ket that lifts under $P^{\otimes k}$ or $Q^{\otimes k}$ to the original space. For equal labels on opposite sides **every pair** of lifted kets has tensor product in $\ker\rho^{\otimes k}$ (regrouping copies).

Here is the construction including the lift property. For a spanning red list choose a basis from it and take its dual, padding unused entries with zeros in both lists. This gives $\sum |a_j\rangle\langle\widetilde a_j|=I_U$ on the chosen labels. Use the analogous system for blue on Bob's side. Fix choices for ties and basis selections.

For any coloring of words $\omega\in J^4$, work backwards along the prefix tree. Color a prefix red if its red children span on Alice's side, blue otherwise. In the latter case its blue children span on Bob's side. Starting at the root, keep only a chosen basis of children of its color, repeating at each retained node. A red root gives Alice a family on exclusively red leaves. At these leaves write

$$
 g_\omega=a_1\otimes a_2\otimes\widetilde a_3\otimes\widetilde a_4,\qquad
 h_\omega=\widetilde a_1\otimes\widetilde a_2\otimes a_3\otimes a_4,
$$

where the indices indicate positions of the word, the symbol is the letter there and the dual depends on the prefix. At a blue root Bob uses

$$
 g'_\omega=b_1\otimes\widetilde b_2\otimes b_3\otimes\widetilde b_4,\qquad
 h'_\omega=\widetilde b_1\otimes b_2\otimes\widetilde b_3\otimes b_4.
$$

Sum from the last position to the first, using the basis identity or its adjoint. On the appropriate side $\sum_\omega|g_\omega\rangle\langle h_\omega|=I$. Retain all families obtained this way. On either side set

$$
 p_\omega=\tfrac14|g_\omega+h_\omega\rangle\langle g_\omega+h_\omega|,\qquad
 d_\omega=\tfrac14|g_\omega-h_\omega\rangle\langle g_\omega-h_\omega|,
 \qquad R=\sum p_\omega,\quad S=\sum d_\omega.
$$

Thus $R-S=I$. Choose an integer $L\ge2$ bounding $\|R\|_\infty$ over the finitely many families on both sides. Use $2L-1$ blocks of four copies, so $k=4(2L-1)$. A question specifies $L$ distinct blocks and one family for each. Allowed answers are a specified block and a retained leaf of its family.

For any deterministic Alice strategy, in each block color blue exactly those words she can ever output there. Each block admits an Alice family entirely red or a Bob family entirely blue. At least $L$ blocks admit the same side. Asking Alice for $L$ all-red families is impossible by the coloring definition. Thus Bob can be asked for $L$ all-blue families. Whatever he answers, some Alice question gives the matching label. This proves property 1.

To realize a question put $C=S/(L-1)$ and $D=(LI-R)/(L-1)$ on each specified block, so $C+D=I$ with both positive. For each nonempty subset $T$ of the specified blocks choose its first block $\ell$. On $\ell$ use $p_\omega/L$ for a singleton and $d_\omega/(L-1)$ otherwise. Tensor with $C$ on $T\setminus\{\ell\}$, $D$ on the other specified blocks and identities on unspecified ones. Sum terms giving the same $(\ell,\omega)$. Summation over words on the chosen block gives $C$ for nonsingletons and $R/L=C+D/L$ for singletons. The $L$ extra singleton terms supply exactly the all-$D$ term, proving completeness.

Refine the other blocks spectrally into rank-one terms. Lift each ket on the answer block by replacing each undualized $a_j,b_j$ by $u_j,v_j$, retaining the dual vectors and other blocks in their subspaces. Extend this prescription term by term in the displayed sums and differences. For matching labels, each of the four pairings of the two summands on the two sides shares an undualized position, respectively positions 1, 2, 3 and 4. That copy contains an original kernel product. This proves property 2 by linearity, even when the families differ. A zero term can always be dropped.

## 3. From lifted effects to a Bell inequality

Write $P_k=P^{\otimes k}$, $Q_k=Q^{\otimes k}$ and $\tau=\rho^{\otimes k}$. Let $\widehat A_{a|x},\widehat B_{b|y}$ be sums of outer products of the lifted kets. Their sums need only be identities **on compression**. For example, if $W_x$ has all the lifted Alice kets as columns, then

$$
 \sum_a\widehat A_{a|x}=W_xW_x^\dagger,\qquad
 P_k W_xW_x^\dagger P_k=P_k.
$$

Define $M\ge1$ as the maximum of 1 and the operator norms of all column matrices on both sides. Put

$$
 N=|X|+|Y|,\qquad
 t=\frac{p^k}{4NM},\qquad r=(1+tM)^{-2}.
$$

**Preprocessing.** Use success Kraus operators

$$
 F=tP_k+I-P_k,\qquad G=tQ_k+I-Q_k.
$$

Communicate the success flags before any setting is chosen. The joint probability $Z_s=\operatorname{Tr}\tau(F^2\otimes G^2)$ is at least $t^4>0$. When $U=A$, $F=tI$ cancels from the conditioned state and can be omitted.

**Measurements.** On the successful state, ordinary Alice setting $x$ uses

$$
 A_{a|x}=r t^2 F^{-1}\widehat A_{a|x}F^{-1}
$$

and the positive remainder as a recorded failure $\bot$. Indeed
$\|tF^{-1}W_x\|_\infty\le\|P_kW_x\|_\infty+t\|(I-P_k)W_x\|_\infty\le1+tM$.
Bob uses the same prescription with $G$. Add a binary setting $*$ on each side with yes effects
$t^2 F^{-1} E^{\otimes k} F^{-1}$ and $t^2 G^{-1} H^{\otimes k} G^{-1}$. Both are contractions since $F,G\ge tI$. The extra settings are ordinary choices after successful preprocessing.

**Local bound.** On the conditional behavior, with $+$ denoting yes and $c$ ranging only over common allowed labels, the following Bell inequality holds for local models.

$$
 \Pr(+,+|*,*)\ \le\
 \sum_{x\in X}\Pr(\bot,+|x,*)+
 \sum_{y\in Y}\Pr(+,\bot|*,y)+
 \sum_{x,y}\sum_c\Pr(c,c|x,y). \tag{2}
$$

A deterministic strategy giving both yes answers either fails on at least one ordinary question or has a collision by property 1. Convexity gives (2). The bound zero for left minus right is attained by both parties always answering no on the extra settings and failing on ordinary ones. Outcome lists may depend on the setting, or illegal outcomes may be merged with failure.

**Violation.** Multiply all probabilities by $Z_s$ to pull the effects back through the filters. The left side becomes $t^4p^k$. Every collision probability is zero by property 2. For the first sum, Alice's pulled-back failure effect is $F^2-rt^2W_xW_x^\dagger$, whose compression to $P_k$ is $(1-r)t^2P_k$. Bob's pulled-back yes effect is $t^2 H^{\otimes k}$. The conditional support assumption thus gives

$$
 Z_s\Pr(\bot,+|x,*)=(1-r)t^4(\operatorname{Tr}\rho(I\otimes H))^k
 \le (1-r)t^4.
$$

The other sum obeys the corresponding bound using $Q_k$. Since $1-r\le2tM$, the unnormalized margin is at least

$$
 t^4[p^k-N(1-r)]\ \ge\ t^4p^k/2>0. \tag{3}
$$

No outcomes are discarded after the settings. The parameter $t$ is strictly positive, however small the original joint probability. The use of both extra settings keeps the same fourth power of $t$ on the rare event and its failure penalties. Simply using the projected lists as kernel vectors, or normalizing the lifts independently for different questions and postselecting, would not prove (2) is violated.

## 4. A PPT composition missed by filtered realignment

### 4.1 Exact input

We use Kuprel's **first** composition, Section 9.3, Theorem 9.7 of the [pinned manuscript](https://github.com/Kuprel/oqm-n12/blob/ee77490c0a9a9b4aed3fb3ea122fc3dbaec55ff0/N12.tex). The pencil, weights, determinant representation, eleven residue pairs modulo 7001 and determinant witness below are his data. His second, complex pencil in Proposition 9.9 already admits perfect play. In the introduction he leaves the first example's nonlocality undecided.

For $z=(u,v,w)$ let $m_d(z)$ be the column of all ordinary degree-$d$ monomials, each once, in the order of increasing $u$ exponent and then increasing $v$ exponent. Set

$$
 M(z)=\begin{pmatrix}
 u+w&0&0&0&w\\
 0&v+w&0&0&w\\
 0&0&u+v+3w&0&w\\
 0&0&0&u-v+2w&w\\
 132w&0&2960w&2637w&u\\
 0&318w&2960w&-2637w&v
 \end{pmatrix},\qquad W=\operatorname{diag}(132,318,2960,2637,1,1).
$$

For increasing row lists $i,j$ of lengths 2 and 3 from $\{1,\ldots,6\}$ (overlap allowed between lists), let $d_{ij}$ be the real column of coefficients defined by

$$
 (m_2(x)\otimes m_3(y))^T d_{ij}
 =\det\begin{pmatrix}M(x)_{i,:}\\ M(y)_{j,:}\end{pmatrix}.
$$

Put $w_i=\prod_{\ell\in i}W_{\ell\ell}$, similarly for $j$, and

$$
 Z=\sum_{i,j} w_iw_j d_{ij}d_{ij}^T,\qquad \rho=Z/\operatorname{Tr}Z. \tag{4}
$$

Using ordered words instead multiplies $Z$ by $2!3!$, since repetitions within a list give zero. These definitions fix the normalization of Kuprel's example.

Here are details of the PPT and realignment checks. For all $x,y$ the matrix $M(x)^T W M(y)$ is symmetric, an integer identity on pairs of coordinate vectors. For each ordered pair of rows $i$, make the matrix $L_i$ whose column $(e_1,e_2)$ consists of the coefficients of $\prod_{\ell=1}^2 M(x)_{i_\ell e_\ell}$. For each ordered triple $j$ make the analogous matrix $L_j$ of degree three, then put

$$
 R_j(:,e)=\sum_{g\in\{1,\ldots,5\}^3}\epsilon(e_1,e_2,g_1,g_2,g_3)L_j(:,g),
$$

with $\epsilon$ the alternating symbol. Regard each matrix as a ket with the column index on a middle space of dimension 25. The weighted sums of projectors $X=\sum_i w_i|L_i\rangle\langle L_i|$, $Y=\sum_j w_j|R_j\rangle\langle R_j|$ are positive and invariant under transposition of the monomial factor. Indeed, before the alternating contraction the entry generating polynomial for two monomial indices is a product of entries of $M(x)^TWM(y)$, invariant under exchanging $x,y$. The contraction acts only on the column indices. With $X_{ef},Y_{ef}$ the middle blocks, the link

$$
 X*Y=\sum_{e,f} X_{ef}\otimes Y_{ef}=12 Z
$$

follows from the determinant expansion. Thus (4) is PPT and a normalized composition of two PPT maps. The middle index is part of a mathematical factorization of the density operator. It is never supplied as a resource.

We recall the bound from Kuprel, Theorem 9.1, to specify the extent of the obstruction. For any PPT factors, realignment of the link is a sum of outer products of vectorized blocks. The trace triangle inequality and Cauchy–Schwarz give
$\|\mathcal R(X*Y)\|_1\le\|X\|_2\|Y\|_2$, where 2 denotes Hilbert–Schmidt norm. For $S=\operatorname{Tr}_A X$, $T=(\operatorname{Tr}_B Y)^T$, we have $X\le I\otimes S$ and the analogous inequality for $Y$ with $T^T$. This follows by applying to the partial transpose the Kraus sum with matrices $|i\rangle\langle j|-|j\rangle\langle i|$, $i<j$, implementing $D\mapsto\operatorname{Tr}(D)I-D^T$. Hence $\|X\|_2\le\|S\|_2$ and $\|Y\|_2\le\|T\|_2$. Congruences on the middle factors by $g,g^{-T}$ leave the link unchanged. For invertible marginals choose

$$
 g^\dagger g=S^{-1/2}(S^{1/2}TS^{1/2})^{1/2}S^{-1/2}.
$$

Then the transformed $gSg^\dagger,g^{-\dagger}Tg^{-1}$ are equal and the bound becomes $\operatorname{Tr}(ST)=\operatorname{Tr}(X*Y)$. Add a positive multiple of identity to each factor and pass to the limit for singular marginals. Tensoring factors and applying arbitrary linear filters on the outer legs preserves PPT of the factors. Thus every filtered block $\sigma$ of (4) satisfies $\|\mathcal R(\sigma)\|_1\le\operatorname{Tr}\sigma$. Convexity extends the inequality to sums of product branches. This is a limitation of that test alone.

### 4.2 Kernel points and the field lift

Use the four points

$$
 q_1=(0,1,0),\quad q_2=(1,0,0),\quad q_3=(1,-1,0),\quad q_4=(1,1,0).
$$

All maximal minors vanish there. For $w=1$ write $s=(u,v)^T$ and use the four triples $(h_i,d_i,c_i)$

$$
 ((1,0)^T,1,132),\quad ((0,1)^T,1,318),\quad
 ((1,1)^T,3,2960),\quad ((1,-1)^T,2,2637).
$$

When $\ell_i=h_i^Ts+d_i$ are nonzero, eliminating the first four columns shows that $\operatorname{rank} M(s,1)=4$ exactly when

$$
 f(s)=s-\sum_i c_i h_i/\ell_i=0,\qquad
 Df(s)=I+\sum_i c_i h_i h_i^T/\ell_i^2. \tag{5}
$$

Only the first equation is a root condition. The second formula gives the Jacobian. The eleven residue pairs in the verifier are the eleven given by Kuprel. They satisfy (5) modulo the prime 7001 with all denominators units. In list order the Jacobian determinants modulo 7001 are

$$
 6512,\ 4708,\ 3727,\ 3418,\ 6207,\ 244,\ 3088,\ 5543,\ 400,\ 4117,\ 949.
$$

We need actual simultaneous zeros in characteristic zero, rather than points at which a minor is merely divisible by a prime. For each solution modulo $p_0=7001$, given a lift $s_n$ correct modulo $p_0^n$, choose $e$ modulo $p_0$ by
$Df(s_n)e=-f(s_n)/p_0^n\bmod p_0$ and set $s_{n+1}=s_n+p_0^n e$. Expanding the unit denominators proves correctness modulo $p_0^{n+1}$. This gives eleven exact roots in the ring of $p_0$-adic integers. All nonzero minors certified modulo $p_0$ stay nonzero on these lifts. The subfield of the $p_0$-adic field generated over the rationals by their finitely many coordinates embeds in $\mathbb C$ by sending a transcendence basis to algebraically independent complex numbers and extending through the finite algebraic extension by algebraic closedness. Apply one such embedding to all coordinates. Write the resulting eleven points as $q_5,\ldots,q_{15}$ with last coordinate 1. This step preserves polynomial identities and nonvanishing. It makes no assertion about ordering or conjugation.

There is also an intrinsic real prescription for the points. Write a complex solution as $s=s_R+i s_I$. Taking imaginary parts of (5) gives

$$
 \left(I+\sum_i c_i h_i h_i^T/|\ell_i|^2\right)s_I=0.
$$

All $c_i$ are positive, so the solution is real. The complement of the four real lines has at most $1+1+2+3+4=11$ regions by adding the lines successively. On each convex region $Df$ is positive definite. Integrating along the segment between any two distinct points shows that they cannot both be roots. Hence the eleven lifted points are exactly the unique roots in the eleven regions, in some order. This also specifies the list without choosing a field embedding. Kuprel already describes these regions via a strictly convex potential.

At each point $q_i$ the vector $a_i\otimes b_i=m_2(q_i)\otimes m_3(q_i)$ is in $\ker Z$, by taking $x=y=q_i$ in the determinant. This uses that $d_{ij}$ are real. Rank computations with polynomial evaluations use ordinary transpose. Hilbert space orthogonality uses the Hermitian inner product.

### 4.3 The extra setting and the new rank test

Use $E=|a_2\rangle\langle a_2|$, $H=I$, $U=A=\mathbb C^6$ and $V=b_2^\perp\subset\mathbb C^{10}$. Both $a_2,b_2$ are unit coordinate vectors. The kernel equation at $q_2$ implies that $\rho_{B|E}$ is supported in $V$ by positivity. Taking rows $(1,3)$ at $q_2$ and $(1,2,4)$ at $(-1,-1,-1)$ gives determinant 4, hence $p>0$.

Delete index 2. The verifier establishes the following new full-rank tests by elimination modulo 7001, which suffices by Section 4.2.

- Every six of the remaining 14 quadratic columns are independent (3,003 choices).
- Every nine of the remaining 14 cubic columns together with $b_2$ are independent (2,002 choices). Consequently every nine columns projected onto $V$ are independent over $\mathbb C$.

Every coloring thus has six red letters or nine blue ones. This proves (1) on $6\times9$, hence a Bell violation **on the original $6\times10$ input** with only Bob filtering. In fact the same data work for every density operator annihilating these 15 products with positive Alice mass on $a_2$, irrespective of the weights in its range. No claim about generic PPT states is needed.

## 5. Why a perfect-game test does not already cover (4)

Let $\mathcal S=\operatorname{ran}Z$. The 15 kernel vectors are independent by a modular minor. The coefficient vectors $d_{ij}$ have rank at least 45 by a second modular minor. The verifier evaluates the 300 determinants on a $6$ by $10$ Cartesian grid, using the degree-$d$ grid $(u,v,1)$ for nonnegative integers with $u+v\le d$. Both evaluation matrices are invertible modulo 7001. Thus $\dim\mathcal S=45$ and the 15 constraints exhaust the kernel.

A quadratic divisible by $w$ and vanishing at two affine points, multiplied by a cubic vanishing at the other nine, vanishes at all 15 points. Both polynomials can be chosen nonzero by the dimensions of their coefficient spaces. Taking conjugates of their coefficient columns gives a nonzero product in $\mathcal S$. Its tensor powers are products across the laboratories. If a strategy never loses on a state with such a product in its range, each positive losing effect must annihilate that product. On each local question choose an answer with positive probability on the respective product factor. These choices are a perfect deterministic strategy. Thus no unfiltered power of (4), even after invertible filtering, admits perfect play with a strict classical gap.

**Stronger one-copy statement.** Every nonzero image of $\mathcal S$ under a single-copy product map $C\otimes D$ contains a nonzero product. We give details because an arbitrary projection before applying Huff's test would otherwise be a possible shortcut.

Let $A_0$ be the coordinate space of quadratics divisible by $w$, of dimension 3, and $\mathcal S_0=\mathcal S\cap(A_0\otimes B)$. In these coordinates its constraints are the eleven products of affine evaluation vectors $x_i=m_1(q_i)$ and $y_i=m_3(q_i)$ for $i=5,\ldots,15$ (up to the fixed monomial order). They are independent, and so $\dim\mathcal S_0=19$. The 55 products from choosing the two affine points as above span this space. Indeed, the verifier solves the two homogeneous systems for a linear form and a cubic at each choice by setting a free coordinate to one. Full row ranks modulo 7001 allow the same pivots for solving the systems on the lifts, with one free coordinate. The resulting 55 columns have rank at least 19 by reduction. Conjugating their coefficients over $\mathbb C$ preserves rank and gives the asserted products in $\mathcal S_0$.

The only product rays in $\mathcal S_0^\perp$ within $A_0\otimes B$ are the eleven constraint rays. In a linear combination with $s\le10$ nonzero coefficients, the corresponding $y_i$ are independent (all eleven ten-subsets checked), so the matrix rank is the dimension of the span of the selected $x_i$. Distinct affine points give distinct rays. For $s=11$, the matrix product has rank at least $3+10-11=2$ by the dimension of the intermediate kernel. This proves the assertion.

If $C\otimes D$ does not annihilate $\mathcal S_0$, some spanning product survives. Otherwise
$\operatorname{ran}((C|_{A_0})^\dagger)\otimes\operatorname{ran}(D^\dagger)$ is in that eleven-ray span. If $C|_{A_0}\ne0$, $D$ has rank at most one since a fixed nonzero first factor cannot pair with a two-dimensional second space there. A nonzero output then contains a product.

Finally if $C|_{A_0}=0$, project $\mathcal S$ onto $A_0^\perp\otimes B$. Its annihilator there consists of the four infinity constraints alone, since the restrictions of the eleven affine constraints to $A_0\otimes B$ are independent. The four infinity cubic columns are independent. Complete them to a basis of $B$ and expand the second factor of any vector of the projection in the dual basis. Each of the first four coefficient vectors must be orthogonal to its corresponding infinity quadratic, with the others unrestricted. This is a space spanned by products, so again any nonzero image contains a product.

The support of a positive operator after filtering is the image of its support. The last argument also handles mixtures of single-copy product branches, whose supports contain the supports of their nonzero summands. We make no exclusion of perfect games following **singular collective** filters on several copies.

## 6. Families and noise tolerance

**An arithmetic family.** Replace each of $132,318,2960,2637$ consistently in the last two rows and in $W$ by a positive rational reducing to the original value modulo 7001 (denominator prime to 7001). Keep all other entries fixed. To check the pencil identity, observe that the first four rows have diagonal entry $\ell_i$ in homogeneous form and last entry $w$, and the bottom two entries of column $i$ are $c_i w h_i$. These contributions make the mixed entries with column five symmetric. Between two of the first four columns the only shared rows contribute a multiple of $w_x w_y$. The four points at infinity are unchanged. All modular checks, including the nonzero anchor determinant modulo 7001, persist. Equation (5) and its lifting proof apply with the changed coefficients. Thus the conclusions of Sections 4–5 hold throughout this family, with copy budgets and filters allowed to depend on the input.

**Full-rank balls.** Fix any instance of Theorem 1 and any of the finite constructions above. Let

$$
 B_0=1+N+|X||Y|,\qquad
 \delta=\frac{t^4p^k}{4kB_0}.
$$

Every density operator $\omega$ with $\|\omega-\rho\|_1\le\delta$ violates (2) with the same protocol. Indeed the trace norm of the difference of the $k$-fold powers is at most $k\|\omega-\rho\|_1$ by telescoping. Each unnormalized event is an effect, including the **union** of all matching legal pairs at one question pair. Thus the change of the unnormalized margin is at most $kB_0\delta$, less than (3). This bound uses trace norm without a factor of one half. It is constructive in the finite game parameters and can be extremely small.

For (4) or the arithmetic family, take $0<s\le\delta/3$. All states in the ball

$$
 \left\|\omega-\left[(1-s)\rho+sI_{60}/60\right]\right\|_1
 \le s/1320 \tag{6}
$$

are positive definite, strictly PPT, Bell violating after the specified preprocessing, and undetected by filtered realignment on every block. The Bell assertion follows from $2s+s/1320<\delta$. Here is the remaining argument, a quantitative use of the perturbation method in Kuprel's Proposition 9.9. Set $D=\omega-(1-s)\rho$, let $\Omega=\sum_{i=1}^{10}|ii\rangle$ and put

$$
 X'=D-\tfrac1{11}(\operatorname{Tr}_B D)\otimes I_{10},
 \qquad Y'=I_{100}+|\Omega\rangle\langle\Omega|.
$$

Then $X'*Y'=X'+(\operatorname{Tr}_B X')\otimes I_{10}=D$. At the center $X'=sI_{60}/660$. The linear map from $D$ to $X'$ acts by $1/11$ on the Hilbert–Schmidt subspace of matrices tensor identity and by 1 on its orthogonal complement. Hence the perturbation of $X'$ and its partial transpose has operator norm at most $s/1320$ by Hilbert–Schmidt contraction and invariance of that norm under partial transpose. Both stay positive definite, as do $D,D^\Gamma$ by the same norm bound around $sI_{60}/60$. Also $Y'$ is PPT since its partial transpose is identity plus swap. Thus $\omega$ is a sum of two PPT links, itself a link using a direct sum of the middle spaces and a positive rescaling on one factor. Section 4.1 applies. A full-rank input remains full rank on the local images of every nonzero product filter, even collectively on copies. Thus it also cannot give perfect play with a classical gap by that route.

## 7. Relation to the problem and checks

The [PC-8562 statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-008562/) permits the successful branch used above. No auxiliary shared state enters the construction. This distinction matters for the activation theorem in [Liang et al.](https://arxiv.org/pdf/1210.0548). [Masanes](https://arxiv.org/pdf/quant-ph/0512153) relates filtered CHSH violation to distillation, and [Barizien et al.](https://arxiv.org/pdf/2612.24527) and [Zhang, Wang and Chen](https://arxiv.org/pdf/2612.26335) treat distillable states even without filtering. PPT remains PPT under tensor powers and product filters, so distillation to a singlet cannot supply this result. For instance a two-qubit PPT state has overlap at most $1/2$ with the singlet because the partially transposed projector has largest eigenvalue $1/2$.

The inverse question is discussed in [Tendick, Kampermann and Bruß](https://arxiv.org/pdf/1904.07899). Known single-copy violations include [Vértesi and Brunner](https://arxiv.org/pdf/1405.4502) and [Pál and Vértesi](https://arxiv.org/pdf/1704.08600). [Singh and Banik, Corollary 2](https://arxiv.org/pdf/2610.19905) relates particular low-rank states to UPB complements. Our result gives no single-copy violation and no optimal copy count.

Related Commons contributions [#3293](https://github.com/OpenRSI-Foundation/physics-commons/issues/3293) and [#13747](https://github.com/OpenRSI-Foundation/physics-commons/issues/13747) obstruct prescribed finite budgets. [#13891](https://github.com/OpenRSI-Foundation/physics-commons/issues/13891) proves delayed eventual activation in qutrit balls using realignment for the positive direction. Our criterion addresses a different class. No lower bound on the first violation follows here. [#4058](https://github.com/OpenRSI-Foundation/physics-commons/issues/4058) treats specific Bell operators, a different filtered example, and restrictions on measurement strategies. The argument here uses collective selection measurements. The antecedents used in the proof are the public manuscripts of Huff and Kuprel linked above. We have not verified their formal proof archives. The necessary selection-game and composition arguments are given explicitly.

Run `python -B verify.py` with Python 3.9 or later. The script uses only the standard library. It checks the finite pencil, root, rank and determinant assertions at the base parameters, with rejection tests and elementary sanity checks. Its nonzero modular minors certify lower bounds over characteristic zero via Section 4.2. The analytic proof supplies the upper bound on rank, the measurement construction, the family extension and the neighborhood estimates. The script does not enumerate the Bell game, test arbitrary states or replace expert review.
