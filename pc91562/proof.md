# Cubic strong monogamy on a parity subspace and under arbitrary focus filters

## 1. Statement and scope

Use the definitions of [PC-91562](https://openrsi.foundation/openrsi-physics/commons/p/PC-091562/). For a normalized pure state let

$$
T=4\det\rho_A,\quad C_i=C(\rho_{Ai}),\quad
R_i=R(\rho_{Ajk}),\quad
S_p=T-\sum_i C_i^2-\sum_i R_i^p .
$$

Here $i$ runs over the three partners and $j,k$ are the other two. The subscript on a roof denotes the **omitted** partner. The target is $S_3\ge0$, with the cube taken after minimizing the average of the square root of the pure three-tangle.

**Theorem.** Suppose that, in local orthonormal bases, the vector can be obtained from a vector of fixed computational parity by applying any complex linear map on $A$ and normalizing a nonzero output. Then

$$
T-\sum_i C_i^2 \ \ge\ \frac{\sum_i R_i^3}{\sqrt T}
\qquad (T>0). \tag{1}
$$

Since $T\le1$, this implies the requested inequality. When $T=0$ all six terms vanish. In this family, equality in the requested inequality with any positive roof requires a pure triple of unit three-tangle tensored with the omitted qubit. Conversely such a state saturates the inequality.

The parity vector has arbitrary complex coefficients on all eight strings of even weight, or on all eight strings of odd weight. A local bit flip interchanges the two cases. The statement includes all four choices of focus for unfiltered parity vectors. Equivalently, for rank two at the focus, the two-dimensional range of $\rho_{BCD}$ must have a basis consisting of one even and one odd vector in some local product basis. Indeed those two orthogonal vectors can be normalized, and the two coefficient columns on $A$ give the filter. This is an equivalent description of the hypothesis. We do not assume that such bases exist for an arbitrary input.

Section 6 gives an explicit ball of **unrestricted** perturbations in which $S_3>0>S_2$. Thus even the quantitative squared criterion of [Qian, #15886](https://github.com/OpenRSI-Foundation/physics-commons/issues/15886) cannot certify those states, in any basis. The general sign of $S_3$ outside the cases proved here and in prior work remains open.

## 2. Homogeneity and the two rows

Use homogeneous quantities on subnormalized vectors. The pure cost is $r(v)=2\sqrt{|\Delta(v)|}$ with $\Delta$ the Cayley quartic [CKW]. Equivalently, arrange the amplitudes of a triple into a $4\times2$ matrix $V$ with any qubit indexing the columns. Then

$$
\Delta(v)=-\det\big(V^{\mathsf T}(Y\otimes Y)V\big).
$$

Expanding gives the discriminant in [Qian, Eq. (2)] and the usual CKW polynomial. The sign convention is immaterial inside the absolute value. In particular $r$ scales by $|\det L|$ under a map $L$ on the column qubit. The pure two-qubit concurrence is twice the absolute determinant of the amplitude matrix and has the same scaling. We use its convex-roof representation [Wootters].

For a reduction obtained by discarding a register, use a finite frame of bras $f_l$ on that register with $\sum_l f_l^\dagger f_l=I$. Sum the homogeneous costs on the conditional vectors. Minimization over frames gives exactly the roof, including at deficient rank. To see this, the original coefficient matrix and a matrix of ensemble columns have the same product with their adjoints. Their nonzero singular directions on the left can be chosen identical. After padding the ensemble with zero columns, the isometry between their right singular directions extends to an isometry on the full discarded space. This yields the claimed frame. We use the common-frame argument of [Qian, Sec. 2] also for comparing different input vectors in Section 6.

Write $e_a$ for the four strings $000,011,101,110$, and $\bar e_a$ for their bitwise complements. For the stated family with $T>0$ we may start with

$$
\phi=\frac1{\sqrt2}\sum_{a=0}^3
\left(\alpha_a|0,e_a\rangle+\beta_a|1,\bar e_a\rangle\right),
\qquad \sum_a|\alpha_a|^2=\sum_a|\beta_a|^2=1. \tag{2}
$$

Indeed both original row lengths can be absorbed into the filter. Here $\rho_A=I/2$. Under $L$ on $A$ followed by normalization with squared norm $N$, every $C_i,R_i$ is multiplied by $d=|\det L|/N$, since the same frames can be used and each conditional cost scales by this factor. The new $T$ is $d^2$. Thus proving $S_3\ge0$ for (2) proves (1). A singular filter or a missing row gives a product at $A$.

Set $x_a=|\alpha_a|$, $y_a=|\beta_a|$ and $t_a=x_a y_a$. For each partner $i$ group the even strings by their bit at $i$, writing $ab|cd$ for the resulting partition. These are the three distinct partitions into pairs. Unless stated otherwise we work on (2).

## 3. Exact roofs from paired zeros

For a discarded qubit with bra $(s,t)$ the conditional quartic has the form

$$
P(s,t)=A_0s^4+B_0s^2t^2+D_0t^4,\quad
|A_0|=U=x_a x_b y_c y_d,\quad
|D_0|=V=x_c x_d y_a y_b, \tag{3}
$$

where $a,b$ have bit zero. In fact the two conditional triples at the poles have opposite parity. The CKW quartic contains four squared complementary products, their six pair products with coefficient $-2$, and the two parity products with coefficient $4$. This gives (3), including the factor from (2).

Here is a direct formula which also handles four distinct projective zeros. If both end coefficients vanish the pole frame costs zero. Otherwise interchange poles if necessary so $|A_0|\ge|D_0|$ with $A_0\ne0$. Factor

$$
P=A_0(s^2-z_1t^2)(s^2-z_2t^2),\qquad
h=\max(|z_1|,|z_2|).
$$

Then

$$
R_i=2\sqrt{|A_0|}\,(1-h)_+
\ \le\ 2\big|\sqrt U-\sqrt V\big| . \tag{4}
$$

Indeed $|z_1z_2|=|D_0/A_0|\le1$. If $h\ge1$, the two moduli straddle one. For each $z$ the two zero bras $(\pm\sqrt z,1)/\sqrt2$ contribute the diagonal matrix $\operatorname{diag}(|z|,1)$ to the frame sum. A convex combination of these two matrices gives $I$ (scale the bras by square roots of weights). At modulus one just use that pair. If $h<1$, take the pair for the larger modulus and add $(\sqrt{1-h},0)$. Its cost is the stated answer. For every bra, the reverse triangle inequality gives

$$
2\sqrt{|P(s,t)|}\ge 2\sqrt{|A_0|}\big(|s|^2-h|t|^2\big).
$$

When the right side is positive apply the bound to each factor, and otherwise use nonnegativity. Summing proves optimality. Finally $h\ge\sqrt{|D_0/A_0|}$ gives the upper bound. This use of zero ensembles is related to [Regula and Adesso] and the one-root examples in [ROA]. The elementary lower estimate is included so that no conjecture about optimal decompositions is needed.

## 4. Accounting for all three cubes

Use the following quantities for each partition $ab|cd$.

$$
\begin{aligned}
u&=x_a y_b,\quad v=x_b y_a,\quad z=x_c y_d,\quad w=x_d y_c,\\
F&=u+v,\quad G=z+w,\quad X=u^2+v^2,\quad Y'=z^2+w^2,\\
J&=\sqrt{(x_a^2+x_b^2)(y_a^2+y_b^2)},\qquad
H=\sqrt{(x_c^2+x_d^2)(y_c^2+y_d^2)} .
\end{aligned}
$$

Cauchy–Schwarz gives $F\le J$, $G\le H$, $J+H\le1$. The two-qubit reduction on $Ai$ has only its diagonal and anti-diagonal entries possibly nonzero. In computational order its diagonal is one half of

$$
(x_a^2+x_b^2,\ x_c^2+x_d^2,\ y_c^2+y_d^2,\ y_a^2+y_b^2).
$$

Its two anti-diagonal magnitudes are at most $F/2,G/2$ in the outer and inner blocks respectively, since $e_a$ and $e_b$ are complementary on the two discarded sites, as are $e_c$ and $e_d$. For instance, the outer entry is $(\alpha_a\overline{\beta_b}+\alpha_b\overline{\beta_a})/2$. In each block with diagonal $l,m$ and off-diagonal $b'$, the spin-flip square roots are $\sqrt{lm}\pm|b'|$, by multiplication. Hence

$$
C_i\le K=\max(0,F-H,G-J). \tag{5}
$$

**Regrouping.** We claim

$$
\sum_i R_i^3\le\sum_{ab|cd} (2GX+2FY'). \tag{6}
$$

By (4) each cube costs at most $8(U^{3/2}+V^{3/2})$. The six oriented choices of the two $x$ indices give the six products $U$ or $V$. For one choice use both factorizations

$$
U=(x_a y_c)(x_b y_d)=(x_a y_d)(x_b y_c).
$$

In each factorization $U=mn$ use $4U^{3/2}\le2mn(m+n)$. Assign the first bound to partition $ac|bd$, the second to $ad|bc$. At any receiving partition $ab|cd$ exactly four choices arrive, selecting one $x$ index in each pair. Thus $m$ runs over $u,v$ and $n$ over $z,w$ independently. Summing $2mn(m+n)$ gives (6).

**One partition.** We show

$$
K^2+2GX+2FY'-(X+Y')\le
L_{ab|cd}:=\max\{0,2t_a t_b-t_c^2-t_d^2,2t_c t_d-t_a^2-t_b^2\}. \tag{7}
$$

If $K=0$, $F\le H$ and $F\le J$ imply $F\le1/2$, and likewise $G\le1/2$. The left side is then nonpositive. Otherwise exchange groups so that $F>H$ and $K=F-H$. Use

$$
X=F^2-2t_a t_b,\quad
Y'=G^2-2t_c t_d,\quad H^2=Y'+t_c^2+t_d^2.
$$

The left side of (7) is exactly

$$
\begin{aligned}
&(1-2G)(2t_a t_b-t_c^2-t_d^2)\\
&\quad -2(F-H)\big[H-G(F+H)\big]-2(1-F-G)Y'.
\end{aligned} \tag{8}
$$

Both quantities being subtracted are nonnegative since $F+H\le1$ and $G\le H$. Also $0\le 1-2G\le1$, proving (7).

**Summing the diagonal terms.** For each strictly positive maximum $L$ choose its maximizing edge $ab$, contributing $2t_a t_b-t_c^2-t_d^2$. No two chosen edges are disjoint, as opposite edges belong to the same partition. With $m>0$ edges the graph on its incident vertices is a star or a triangle. We have

$$
\sum_{ab|cd} L_{ab|cd}\le \sum_a t_a^2. \tag{9}
$$

For a star centered at $a$ with leaves $I$, the right side minus the left is

$$
\sum_{b\in I}(t_a/\sqrt m-\sqrt m\,t_b)^2
+(m+1)\sum_{c\notin I\cup\{a\}}t_c^2
$$

for $m>0$. For a triangle it is the sum of $(t_a-t_b)^2$ over the three edges, plus four times the square at the unused vertex. With no edges the inequality is immediate.

Finally $\sum_{ab|cd}(X+Y')=\sum_{a\ne b}x_a^2 y_b^2=1-\sum_a t_a^2$. Adding (5)–(9) proves the theorem's inequality.

## 5. Equality with a positive roof

For equality in $S_3\ge0$ with some $R_i>0$, (1) forces $T=1$. In the reduction to (2) the filter is then proportional to a unitary, since its output marginal is maximally mixed. All inequalities in the sum must be tight. For a positive roof orient its partition so $U>0$. Tightness of $|\sqrt U-\sqrt V|^3\le U^{3/2}+V^{3/2}$ forces $V=0$. Tightness of both arithmetic-geometric mean bounds in Section 4 gives

$$
x_a y_c=x_b y_d=x_a y_d=x_b y_c>0.
$$

In particular $x_a=x_b$ and $y_c=y_d$. In the receiving partition $ac|bd$, both $F,G$ are positive and each contains one of these equal terms. At least one of the two remaining terms $x_c y_a,x_d y_b$ vanishes since their product is $V$.

If $K>0$, relabel this receiving partition as in (8). Tightness with $0<G<1/2$ forces $2t_a t_b-t_c^2-t_d^2=0$ in the **relabeled** variables (a nonzero value would make the first term strictly less than $L$). The two subtractions must vanish, giving $F+G=1$ and $H=G$. Thus $t_c=t_d$ and $t_a t_b=t_c t_d$. The product of all four diagonal factors is zero, so both pair products are zero. Then each group contains just its one positive term, giving $F=G$, contrary to $F>H$. We must therefore have $K=0$. Since $X,Y'>0$, equality in (7) forces $F=G=1/2$.

Returning to the original labels, the two remaining terms must now both vanish. Equality in $F+G\le1$ says the unit vector $x$ equals $y$ permuted by $(ac)(bd)$. Consequently $x_c=x_d=y_a=y_b=0$. The omitted qubit is fixed and the other triple has $r=1$ by (3). Conversely for such a product the only positive roof is one, the pair concurrences vanish by CKW, and $T=1$.

## 6. Strict separation and stability

Let $\omega=\exp(2\pi i/3)$, let $b_i$ be the three weight-one partner strings and put $(\eta_1,\eta_2,\eta_3)=(1,\omega,\omega^2)$. Consider

$$
\psi_*=\frac{4|0,000\rangle+
\sum_i \big(|1,b_i\rangle+\eta_i|0,\bar b_i\rangle\big)}{\sqrt{22}} .
$$

The squared row lengths before normalization are $19,3$. Each balanced amplitude matrix, up to ordering and before normalization, has blocks

$$
\begin{pmatrix}4&\eta_i\\1&0\end{pmatrix},\qquad
\begin{pmatrix}\eta_j&\eta_k\\1&1\end{pmatrix}.
$$

Both determinants are nonzero. The spin-flip square roots before division by 22 are $\sqrt{17}+4,\sqrt{17}-4,3,1$ in some order. For omission of $i$, the quartic before normalization is $16\eta_i s^4$. Its mixed coefficient vanishes because $\sum_i\eta_i=\sum_i\eta_i^2=0$ and its $t^4$ coefficient is zero. Every frame therefore gives $8/22$ for the roof. We obtain

$$
T=57/121,\quad C_i=2/11,\quad R_i=4/11,\qquad
S_2=-3/121,\quad S_3=303/1331.
$$

Here $\sum_i R_i^3=192/1331>176/1331=\max_i R_i^2$. Even using a convex roof of the pure **squared** cost in the maximum, as in [Dong et al., Eqs. (9)–(12)], gives that same maximum at this example. Indeed the two pole vectors are orthogonal. The two bras $(1,\pm1)/\sqrt2$ give equal probabilities and equal normalized costs, so Jensen's lower bound $R_i^2$ is attained. This comparison concerns the size of the triple term.

**A neighborhood with no support restriction.** For normalized pure inputs at Euclidean distance $\epsilon$, the changes satisfy

$$
|\delta T|\le4\epsilon,\qquad |\delta C_i|\le2\epsilon,\qquad
|\delta R_i|\le\sqrt{8\epsilon}. \tag{10}
$$

For the first bound write $T=1-|\mathbf a|^2$ using the Bloch vector. Every unit-direction Pauli expectation changes by at most $2\epsilon$, giving the same bound for the vector distance. For the others fix any common frame as in Section 2. In a single outcome let $p,q$ be the conditional vector norms and $e$ their distance. Then $\sum p^2=\sum q^2=1$ and $\sum e^2=\epsilon^2$. The pure two-qubit spin-flip bilinear form changes in modulus by at most $(p+q)e$. For a triple write $M=V^{\mathsf T}(Y\otimes Y)V$ as in Section 2 and $M'$ for the other vector. Their Frobenius norms are bounded by $p^2,q^2$ and that of their difference by $(p+q)e$. Polarizing the $2\times2$ determinant gives

$$
|\det M-\det M'|\le\tfrac12\|M+M'\|_F\|M-M'\|_F .
$$

This follows by pairing the entries of the difference with the cofactors of the sum. The change of the pure cost is thus bounded by $\sqrt{2(p^2+q^2)(p+q)e}$. Cauchy–Schwarz gives $\sum(p+q)e\le2\epsilon$ and bounds the sum of the square roots by $\sqrt{8\epsilon}$. A uniform difference bound passes to minima, proving (10).

For any normalized vector within $10^{-6}$ of $\psi_*$, use $e_0=10^{-6}$ and $d_0=3/1000>\sqrt{8e_0}$. With the central values $T,C,R$ above we have

$$
\begin{aligned}
S_3&\ge T-4e_0-3(C+2e_0)^2-3(R+d_0)^3>0.224,\\
S_2&\le T+4e_0-3(C-2e_0)^2-3(R-d_0)^2<-0.018 .
\end{aligned}
$$

All six terms stay positive. The same continuity estimates certify neighborhoods around any strict point, using the exact values in Sections 2–4. In particular the ball just proved lies outside both squared certificates of [Qian]. We can also check full rank directly. At the center each unnormalized balanced matrix has determinant magnitude $\sqrt3$, so after normalization the magnitude is $\sqrt3/22^2$. Each normalized row has norm at most one. Telescoping the four rows and using Hadamard's inequality bounds the determinant change by $4e_0$, strictly smaller than $\sqrt3/22^2$. Thus rank four persists.

## 7. Relation to previous results

- [Qian, PCR-15886](https://openrsi.foundation/openrsi-physics/commons/r/PCR-15886/) proves the squared bound from a product vector in any focus-pair kernel and supplies an additional sufficient estimate (7). We use the frame and discriminant methods of that work and its squared conclusions to distinguish domains. The present proof replaces the vanishing-slice step by the paired-root formula and the sum estimates (6)–(9). Taking the union of the two results is a strict enlargement since $S_2<0$ excludes both earlier tests in every basis. We make no inclusion claim about parity alone containing the kernel family.
- [Regula et al. 2014, Eq. (9) and Table I] gives the exponent convention, analytic special cases and numerical tests after local filtering. Equation (2) allows independent complex entries on all eight positions. In particular the entire even-support generating family in [ROA, Eq. (11)] is included, with arbitrary diagonal filters on partners and any filter at the focus. This covers [ROA, Eq. (13)] for focus 1, including the region with negative squared residual. We do not infer arbitrary partner-filter invariance or coverage of all SLOCC orbits. The general numerical evidence in [ROA] is distinct from the analytic inequality here.
- [Park, Eq. (1.12) and Secs. III–V] studies three-tangles for a second-class generator and uses specific parameter families in the power analysis. We ask for a fixed exponent, allow independent amplitudes and include arbitrary focus filters. We make no claim to optimize the exponent.
- No claim of priority is made for the existence of squared violations or the one-root mechanism. The contribution is a cubic theorem on a family crossing the squared-violation region, with an explicit separation that survives arbitrary sufficiently small perturbations.

See [README](README.md) for the reference key, fixed version of Qian's manuscript and reproduction instructions.
