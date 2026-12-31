# The second upper and lower PPT programs agree for two qutrits

## Theorem

Let $\Gamma$ transpose the second factor of $\mathbb C^3\otimes\mathbb C^3$ in a fixed product basis. Write $L\succeq\pm K$ for the two inequalities $L-K\succeq0$ and $L+K\succeq0$. All matrix variables are complex Hermitian. For every density matrix $\rho$, set $A=\rho^\Gamma$ and define

$$
\begin{aligned}
\chi_2(\rho)&=\min\{\operatorname{tr}W\mid U\succeq\pm A,\ V\succeq\pm U^\Gamma,\ W\succeq\pm V^\Gamma\},\\
\kappa_2(\rho)&=\min\{\operatorname{tr}V\mid U\succeq\pm A,\ V\succeq\pm U^\Gamma,\ V^\Gamma\succeq0\}.
\end{aligned}
$$

Then $\boxed{\kappa_2(\rho)=\chi_2(\rho)}$. Thus $\log_2\kappa_2(\rho)$ is the exact asymptotic zero-error PPT entanglement cost by [Lami, Mele and Regula, Eq. (24)](https://arxiv.org/html/2405.09613). The proof of equality works even if one replaces $A$ throughout by any Hermitian matrix of this size.

### Relation to earlier work

[Song, Zong and Yang, v3](https://arxiv.org/html/2611.12993v3) (SZY) prove $\chi_3=\chi_2$ for two qutrits and ask the upper-bound question in Section VII. We adapt their spectral construction (Section III), their antisymmetric test (Section IV.1) and their method of certifying positive maps. We use their analytic Lemma 3 for the small-parameter region.

The distinction is in the hypotheses of the finite step. In SZY Eq. (25), the third lower dual provides an extra positive input $2I-C-2R^\Gamma$. The corresponding upper dual below gives the two signed slacks with $R=0$ but gives no guarantee that $2I-C\succeq0$. For example, $C=|\Omega\rangle\langle\Omega|$ with $\Omega=\sum_{i=0}^2|ii\rangle$ and $H=D=0$ satisfies (1) since $C^\Gamma$ is swap, yet $\|C\|=3$. Here and below $\|\cdot\|$ is the operator norm. Our new finite certificates use just five positive inputs, with separate weights for the leading eigendirection and the remainder. They work directly for the upper dual.

## 1. Reducing the problem to a matrix inequality

Use the trace pairing $\langle L,K\rangle=\operatorname{tr}(LK)$ on Hermitian matrices. Partial transpose is a self-adjoint involution. The dual of $\kappa_2$ maximizes $\langle D,A\rangle$ under

$$
H\succeq\pm D,\qquad C\succeq0,\qquad
Q=I-C^\Gamma-H^\Gamma\succeq0,\qquad
B=I-C^\Gamma+H^\Gamma\succeq0. \tag{1}
$$

Indeed let $P_\pm,T_\pm,C$ be positive multipliers for $U\mp A$, $V\mp U^\Gamma$, $V^\Gamma$, respectively, subtracted in the Lagrangian. Stationarity gives $H=P_++P_-=(T_+-T_-)^\Gamma$ and $T_++T_-=I-C^\Gamma$. Taking $D=P_+-P_-$ yields (1), and conversely $P_\pm=(H\pm D)/2$, $T_+=B/2$, $T_-=Q/2$. Strict primal feasibility follows from $U=hI$, $V=(h+1)I$ for $h>\|A\|$. The value is finite since $V\succeq0$. Slater duality therefore applies, also for singular $\rho$.

We will find $X$ with

$$
0\preceq X\preceq C,\qquad X\preceq2I,\qquad
P=I+(C+H-2X)^\Gamma\succeq0. \tag{2}
$$

Put $Y=H+C-X$. Then $Y\succeq\pm D$ and $I-X^\Gamma\succeq\pm Y^\Gamma$, with slacks $Q,P$. Also $I\succeq\pm(I-X)$. If $L\succeq\pm K$ and $T\succeq\pm S$, then $\langle L,T\rangle\ge\langle K,S\rangle$ by adding the two nonnegative pairings of $L\pm K$ with $T\mp S$. Any $\chi_2$ triple therefore satisfies

$$
\langle D,A\rangle\le\langle Y,U\rangle
=\langle Y^\Gamma,U^\Gamma\rangle
\le\langle I-X^\Gamma,V\rangle
=\langle I-X,V^\Gamma\rangle\le\operatorname{tr}W .
$$

This preserves each first witness $D$. Taking optima gives $\kappa_2\le\chi_2$. The reverse inequality follows with $W=V^\Gamma$ for every upper-program feasible pair. It remains to prove (2).

## 2. Spectrum and boundary

When $c=\|C\|\le2$, take $X=C$, giving $P=B$. Otherwise take a unit top eigenvector $v$ and set $C_0=cvv^\dagger=|r\rangle\langle r|$, $E=C-C_0$. Then $E\succeq0$, $EC_0=0$, $\|E\|\le c$, including in case of degeneracy. Use local Schmidt bases so that

$$
r=x|00\rangle+y|11\rangle+t|22\rangle,\qquad
x\ge y\ge t\ge0,\qquad x^2+y^2+t^2=c>2 .
$$

This is legitimate over the complex field. Under conjugation by $L_1\otimes L_2$, partial transposes transform by conjugation by $L_1\otimes\overline{L_2}$. We may transform $C,H,D$ together and undo the transformation on $X$.

Let $N=C+H$. Since $N\succeq C_0$ and $N^\Gamma\preceq I$, its expectation on any unit product vector is at most one (conjugate the second factor). Hence $x\le1$, $t>0$ and $c\le2+t^2$. All entries of $H$ and $E$ have absolute value at most one by positivity and the diagonal bounds. Write $F=C_0^\Gamma$ and $d=(x,y,t)$, so that $F|ij\rangle=d_i d_j|ji\rangle$.

For $0<t\le1/640$ apply [SZY Lemma 3, Eqs. (48)–(49)](https://arxiv.org/html/2611.12993v3#S5) with $M=H+E$. Its hypotheses are precisely the bounds on $x,y,t,c$ just obtained, $M\succeq0$ and $I-F-M^\Gamma=Q\succeq0$. It yields $I+M^\Gamma-(1-2t)F\succ0$. This is $P$ for $X=(1-t)C_0$, with $\|X\|\le(1-t)(2+t^2)<2$. This use of the analytic lemma is independent of the finite certificates in SZY.

## 3. Finite step for the upper dual

For $1/640\le t\le1$ we prove that some $-1\le\gamma\le\beta\le1$ satisfy

$$
(1+\beta)c\le4,\qquad
I-\beta F+H^\Gamma-\gamma E^\Gamma
\succeq \frac{118271}{10^9} I. \tag{3}
$$

Take $X=((1+\beta)C_0+(1+\gamma)E)/2$. Its two parts have orthogonal supports and $\|X\|\le(1+\beta)c/2\le2$, with $0\preceq X\preceq C$. The matrix on the left of (3) is exactly $P$. Thus (3) finishes the theorem. The rest of the proof gives the finite, independently checkable calculation.

### Five inputs

Let $J$ have columns $|ij\rangle-|ji\rangle$ for $(i,j)=(0,1),(0,2),(1,2)$ in that order. Use

$$
H,\quad E,\quad Q=I-F-H^\Gamma-E^\Gamma,\quad
B=I-F+H^\Gamma-E^\Gamma,\quad S=J^\dagger(I+N^\Gamma)J. \tag{4}
$$

Only $S\succeq0$ needs explanation. Every vector in the range of $J$ has Schmidt rank at most two, because its coefficient matrix is skew-symmetric of odd size. In suitable local bases a unit vector of that rank is $p|00\rangle+q|11\rangle$ with $p,q\ge0$ and $p^2+q^2=1$. Transform $N$ with the conjugation rule above. Its diagonal entries remain in $[0,1]$, so $|N_{01,10}|\le1$. The expectation of $N^\Gamma$ is at least $-2pq\ge-1$. This proves the assertion without assuming positivity of $I+N^\Gamma$ on the full space.

### Encoding of positive maps

The exact data are in [certificate.json](certificate.json). Let $D_* = 10^{10}$. The integers named `beta` and `gamma` have denominator $D_*$. A region stores the rational tuple $(l,u,a,b,m)$ and applies for $l\le x\le u$, $a\le t\le b$. In addition to the order $x\ge y\ge t$, we use $y\ge m$ because $m\le a$ or $m^2\le2-u^2-b^2$ and $c>2$. The checker ensures $(1+\beta)(2u^2+b^2)\le4$.

The first nine Gram factors concern scalar polynomials. The next 92 correspond in order to the common map layout. Each block specifies one input $Z$ in (4) and a list of rows. Row $h$ lists triples $(p,i,s)$ representing the real matrix $K_h=\sum s|i\rangle\langle p|$, with zero-based output index $i$ and input index $p$. Two-qutrit indices are $3i_A+i_B$. For integer factor $L$ of this block, add to $\Phi(H,E)$ the matrix

$$
D_*^{-2}\sum_{h,k}(LL^{\mathsf T})_{hk} K_h Z K_k^\dagger .
$$

It is positive semidefinite, by grouping the terms by column of $L$. Dependence on $x,y,t$ is implicit. With swap $T$ on the two factors put $\tau(Z)=TZ^{\mathsf T}T$ and use

$$
\Psi=\tfrac12\big(\Phi(H,E)+T\Phi(\tau(H),\tau(E))T\big).
$$

Indeed $\tau$ preserves positivity and $(\tau(Z))^\Gamma=T Z^\Gamma T$. Also $TFT=F$ and $TJ=-J$. Consequently the transformed inputs in (4) remain positive, so $\Psi\succeq0$. This averaging is valid for arbitrary complex Hermitian inputs.

### Residual and exact bounds

Subtract $\Psi$ from the left side of (3) before the lower bound is applied, and decompose the difference as

$$
I-\beta F+H^\Gamma-\gamma E^\Gamma-\Psi
=R_0(x,y,t)+R_H(H)+R_E(E).
$$

The constant part $R_0$ is quadratic in the Schmidt coefficients. The remaining maps have constant coefficients. For $Z=H,E$ let $r^Z_{ij,pq}$ be the coefficient of $Z_{pq}$ in entry $ij$ of the corresponding map. Use

$$
\epsilon=\max_i\sum_{j,p,q}\big(|r^H_{ij,pq}|+|r^E_{ij,pq}|\big).
$$

The variable part is Hermitian and has operator norm at most $\epsilon$ by the absolute row sum bound and the entry bounds above. Both directions of each off-diagonal pair are included. The verifier expands the maps using every ordered matrix unit and integer scale $2D_*^2$.

Use the orthogonal basis consisting of $|ii\rangle$ in order, then $|ij\rangle+|ji\rangle$, then $|ij\rangle-|ji\rangle$ in the order used for $J$. All off-diagonal polynomial coefficients of $R_0$ in this basis vanish exactly, as checked. Divide each diagonal quadratic form by its basis vector's squared norm to get $p_h$ for $h=1,\ldots,9$.

Let $z=(1,x,y,t)^{\mathsf T}$ and

$$
g=(x-l,\ u-x,\ x-y,\ y-t,\ t-a,\ b-t,\ y-m).
$$

For each $h$ subtract from $p_h$ the nonnegative polynomial

$$
D_*^{-2}\left(
\|L_h^{\mathsf T}z\|^2+w_0(c-2)+
\sum_{i=1}^7\sum_{j=1}^{i-1} w_{ij}g_i g_j
\right).
$$

Here $L_h$ is the corresponding scalar Gram factor. Each weight row gives the nonnegative integers $w_0$ followed by $w_{ij}$ in the indicated nested order. For the polynomial left over take its constant coefficient minus the sum of the absolute values of all nonconstant coefficients. This is a lower bound $b_h$ since each monomial has absolute value at most one.

### Verification result

Run the standard-library [check.py](check.py) in the materials directory.

```text
python -B -I check.py
```

The 18 closed boxes cover $[81/100,1]\times[1/640,1]$ in $(x,t)$. Coverage is checked by merging the $x$ intervals on every closed strip between consecutive $t$ endpoints. The lower bound on $x$ is sufficient since $3(81/100)^2<2$. All weight signs, spectral caps, polynomial identities and residual bounds are checked with integers or rational numbers. The [recorded output](check_output.txt) gives, on every box,

$$
\min_h b_h-\epsilon\ge\frac{118271}{10^9}.
$$

This is a lower bound on $P$ in (3) after including the positive matrix $\Psi$. It is a certificate margin, unrelated to a difference between the two optimal values. Together with the boundary case it gives (2) for every feasible (1), completing the proof. $\square$
