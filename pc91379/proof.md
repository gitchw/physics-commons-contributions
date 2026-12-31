# A deficit bound and all maximizers of I3322 through local dimension eleven

**A refinement of Falconi v3, Theorems 17–18, on Physics Commons PC-91379.**

## 1. Statement and attribution

Use [the problem's](https://openrsi.foundation/openrsi-physics/commons/p/PC-091379/) outcome-1 effects and normalization. Thus

$$
I_{3322}=-a_2-b_1-2b_2+p_{11}+p_{12}+p_{21}+p_{22}-p_{13}+p_{23}-p_{31}+p_{32}.
$$

For either party with effects $M_1,M_2,M_3$ write $Z=M_1+M_2-I$, $X=M_2-M_1$, $W=2M_3-I$. We suppress tensor identities. Define

$$
\mathcal C=4Z_A Z_B+2X_A W_B+2 W_A X_B,\quad
C=\langle\mathcal C\rangle,\quad L=\tfrac12\langle Z_A-Z_B\rangle,\quad
\Delta=\tfrac14-I_{3322}.
$$

Expansion gives $1+I_{3322}=C/4+L$, as in [Falconi v3](https://arxiv.org/pdf/2612.40716v3) (3), (15). In signed observables $2M_j-I$, $C$ is [Kaniewski](https://arxiv.org/pdf/1910.00706) (1) with parameter 1, ordering the settings as $2,1,3$ on each side.

**Theorem.** For every state and arbitrary binary effects on complex spaces of local dimensions at most eleven,

$$
\boxed{\qquad \Delta\ \ge\ 2^{-64}(5-C)\ \ge\ 0 .\qquad} \tag{1}
$$

The same holds for states of Schmidt number at most eleven on arbitrary finite local spaces, and under shared randomness. In these classes $I_{3322}=1/4$ if and only if $C=5$. The maximizing strategies are given in Section 6. For instance, a pure state of Schmidt rank exactly eleven cannot attain $1/4$. The constant is conservative. There is no uniform gap for rank exactly eleven, since one can approach a padded qubit optimum with rank-eleven states.

[Yu, PCR-13727](https://openrsi.foundation/openrsi-physics/commons/r/PCR-13727/), [pinned proof](https://github.com/hmyuuu/OP/blob/3511b48d3c261ac5a424f77edfaa12b2da7e46f9/problems/op-0087-i3322-bell-local-dimension-eleven/proof.md), proved the bound for aligned states of Schmidt rank at most eleven, including a closed-chain argument through twelve vertices. His estimate with an open-chain weight requires the stated component restrictions. His proof and verifier were used to compare scope and equality examples. No alignment reduction or chain estimate enters (1).

Falconi v3, Section 10, already answers the full yes/no question negatively. It supersedes the v2 range in the [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/13550). His Section 11 asks about equality in dimensions four through eleven. His Proposition 8 assumes a single Jordan angle on each side, and his Theorem 9 treats dimensions at most three. Kaniewski, Section III, already characterized $C=5$. **The new steps** are a certified loss on one diagonal of Falconi's operator, a transfer of that loss to a bound on the observable correlation deficit, and hence necessity of $C=5$ for all the maximizers in the theorem. Neither the threshold nor the classification for the correlation functional alone is claimed here.

## 2. The operator estimate to strengthen

First work with projectors on both sides and with a unit vector. We cite the analytic weight construction of Falconi v3, Sections 4.2 and 10.2–10.5. Section 3 below specifies and justifies the changes needed to use it. All references to numbered lemmas or equations of Falconi use **v3**.

By Lemma 4, $Z^2+X^2=I$ and $ZX=-XZ$ give pairs of labels $\pm z$, $0<z<1$, on which $X$ exchanges the basis vectors with coefficient $s_z=\sqrt{1-z^2}$. Singletons have label $0$ with $X=\pm1$, or label $\pm1$ with $X=0$. This uses no reality assumption on the state or the third observable. There are at most five pairs on either side, counting multiplicities. Orient the parties so the smallest pair parameter occurs on Alice's side if there is any pair. Exchanging the parties while replacing the first two effects on each side by the reversed complements sends $(Z_A,Z_B)$ to $(-Z_B,-Z_A)$ and swaps the $X$'s and $W$'s. It preserves $C,L$ and all pair parameters.

For the five inputs of Falconi's Lemma 30, pad Alice's list by repeats of its minimum. If both lists are empty use five copies of $1/2$. These are inputs to a cover, with no change of the Hilbert spaces. Write $z_1$ for their minimum. All genuine Bob parameters are at least $z_1$. Choose a fitting family as in Lemma 31(b), assigning a class to each occurrence. Removing unused occurrences only decreases the sum of caps in (48).

For an Alice weight $\Lambda\ge\pm X_A/2$, set

$$
D(v)=\tfrac54 I-\Lambda-Z_A/2-v(Z_A-I/2),\qquad
K_b=\begin{pmatrix}D(b)&-s_b W_A/2\\-s_b W_A/2&D(-b)\end{pmatrix}.
$$

The expectation of $X_AW_B/2$ is bounded by that of $\Lambda$ by splitting $W_B=B_3-(I-B_3)$. Hence $\Delta$ dominates the sum of the forms of $K_b$ on the two Alice columns for each Bob pair (Falconi, Lemma 19). A singleton column $u$ of label $+1$ or $-1$ gives the form of $K_1$ on $(u,0)$ or $(0,u)$. For label zero use $K_0$ on $(u,\pm u)/\sqrt2$ with the sign of $X_B$. The sum of squared input norms is one.

**Strengthened certificate.** Put $a=\sqrt3/2$ and $e_b=2^{-36}(b^2-3/4)^2$. For regular $W_A$ in the sense of Falconi (40), the same weight (41) satisfies, for $b=0$ and $z_1\le b\le1$,

$$
K_b\ \ge\ \begin{pmatrix}0&0\\0&e_b I\end{pmatrix},\qquad D(b)\ge I/64. \tag{2}
$$

The weight is common to all Bob blocks. It depends on the actual $W_A$, including couplings between Jordan blocks. We do not use scalar weights in (2).

## 3. Proof and arithmetic of (2)

### 3.1 What stays fixed

For clarity, on the positive and negative halves $E_+,E_-$ of the active pairs identify opposite basis vectors. The remaining space $E_0$ includes the passive pairs and all singletons. With $R=P_- W_A|_{E_+}$ and $V=\sqrt\kappa R$, regular means spectral radius less than one. In Falconi's notation the diagonal data are $f,a_z,\kappa,\omega$ on active pairs (the sequence $a_z$ is distinct from our scalar $a$). The equation

$$
\Xi=\operatorname{diag}(a_z)+V\Xi V^\dagger
$$

has a positive semidefinite solution by the convergent series of iterates. With $H=(\gamma I+\Xi)^{-1}$ (called $C$ in Falconi), the two active blocks of $\Lambda$ are $f-H$ and $s(f-H)^{-1}s/4$. The other weights are $\alpha_z,s_z^2/(4\alpha_z)$ on passive pairs and $(1-|u|)/2$ on singleton labels $u$. Lemma 21 applies because $d_z=\gamma+a_z-1/f_z>0$, so $0<H<f$ and the Schur complement in $\Lambda\pm X_A/2$ vanishes on the active part. This construction works also for empty active space.

We use Lemmas 23–26 unchanged. Their hypotheses include unitarity and Hermiticity of $W_A$, regularity, $\gamma>0$, $\Sigma>\Theta_0>0$, $0\le\kappa_z\le\omega_z\le1$, $\omega_z>0$, and the cap conditions (48). The individual conditions are tested by `check_z` and the total cap condition by the family cover. In particular (49) supplies $\Theta\ge\sum a_z/\omega_z$ even for repeated parameters. These bounds on $H$ and the loss estimate (46) involve no second diagonal of $K_b$.

### 3.2 Why the shifted scalar tests suffice

For $b<1$ let $k=(1-b^2)/4$. Apply the proofs of Lemmas 27 and 28 to the two diagonal blocks $D_+=D(b)$ and $D_-=D(-b)-e_b I$. Even at $b=0$ only the **second occurrence** is shifted. In Falconi (52)–(54) this replaces $N_z$ by $N_z-e_b$ on $E_+$, $q_z$ by $q_z-e_b$ on $E_-$ and each $D(-b)$ entry on $E_0$ by that entry minus $e_b$. The lower bound $3/4-b/2$ for singletons is lowered by $e_b$ only for $D_-$. The quantities $P_z,m_z,d_z,\tau_z$ and the free numbers are unchanged.

* In Lemma 27 the lower estimate (57) on $D_+$ is unchanged, and gives $D_+\ge pI$. The proof retains the full $H$ in (58)–(60). Subtracting $e_b\|\psi\|^2$ from (56), where $\psi$ is the second input, changes the coefficient of $|\psi_{-z}|^2$ in (59) and (61) to $q_z-e_b$. It leaves the cancellation of the two terms with $V\Xi V^\dagger$ intact. On $E_+\oplus E_0$ the final two-variable form has diagonal $r,n-e_b$ and cross coefficient $-\sqrt{k}$, so the required test is $r(n-e_b)\ge k$ for the original lower bound $n$ in 27(2). On each active negative label the Schur complement of $p_z$ in (61) now has diagonal $q_z-e_b-k/p_z,B_z$ and off-diagonal $\mu_z-\tau_z$. The three tests in 27(5) are exactly its two diagonal signs and determinant. All other inequalities used in that proof stay the same. We require $p>1/64$.
* In Lemma 28 form $S_1,S_2$ as in its proof, with $\widetilde N_z$ decreased by $e_b$. Thus $S_2$ drops by $e_b I$ on $E_+$ only. The shifted 28(2) ensures that Lemma 26 still gives $W_A S_i W_A\ge p_i I+\delta_i\mathcal E$ for both $i$. In $D_--S_2$ the changes cancel on $E_+$, on $E_-$ its lower diagonal becomes $q_z-e_b-\tau_z^2/d_z-g_2$, and on $E_0$ the bound uses the shifted 28(4). Thus the first inequality in 28(3) is changed accordingly. The estimates for $D_+-S_1$ are unchanged. The two Schur complements in Lemma 28 now give positivity for the shifted matrix. In particular $D_+\ge S_1\ge p_1 I$. We require $p_1>1/64$.

This checks the use of both criteria without assuming commutation between $W_A$ and the first two measurements. The tests cover $b=0$ and $[z_1,1)$, with the same weight for fixed Alice data. Taking a limit gives (2) at $b=1$. No division by $k=0$ is used.

### 3.3 Finite certificate and how to audit it

Use the [v3 ancillary list](https://arxiv.org/abs/2612.40716v3), specifically [five_pairs.json](https://arxiv.org/src/2612.40716v3/anc/five_pairs.json), [the second verifier](https://arxiv.org/src/2612.40716v3/anc/verify_five_pairs_second.py) and [its proof notes](https://arxiv.org/src/2612.40716v3/anc/verify_five_pairs_second.md). These supply the family data, polynomial arithmetic, generator of scalar tests and coverage algorithm. Our [verify.py](verify.py) pins both inputs by SHA-256 before use. Its `edits` list is exhaustive. The following table specifies the mathematical changes using the ancillary program's variables.

| Target | New expression or change | Occurrences |
|---|---|---:|
| $N_z$ in `active_27` and `active_28` | subtract $e_b$ | 2 |
| `minus` in `rest_27` and `rest_28` | subtract $V e_b$ since the entry is `minus/V` | 1 each |
| first 28(3) | subtract $4 f_z d_z e_b$ from the numerator of the second factor | 1 |
| `q4` in `five_mid`, `five_plain`, `five_right` | replace $4 f_z q_z$ by $4 f_z(q_z-e_b)$ | 3 |
| lower bounds on $p$ and $p_1$ | require strictly more than $1/64$, retaining $p_2>0$ | 1 each |

Here $V$ in the second row is the positive scalar denominator in the program. The cleared expressions in the notes, Section 2(c)–(e), depend on $q_z$ only through `q4`. In particular $B_z$ is independent of $q_z$. The polynomial penalty has no new denominator that changes sign. It vanishes to second order at $b=a$, as required by the local test. We use no inference of strictness from an original non-strict test.

For completeness, the numerical proof works as follows.

1. A family consists of closed label classes with affine data on each interval between nodes, plus common functions of $b$. All decimal data are integers scaled by $10^{-8}$, with the extra node $a$. The class endpoints, family lower limits and the endpoints of the unit interval split it into 29 intervals. For each multiset of five intervals `check_fit` finds a family whose starting value is at most the smallest lower endpoint and whose classes cover the five intervals with total cap at most $\Sigma$. This covers endpoints, ties and multiplicity. The program visits all $\binom{33}{5}=237336$ multisets.
2. For each family the original parser and `tasks_of` cover each label cell and the isolated zero if needed, the low, middle and high regions and both intervals adjacent to $a$. Both criteria are tested where their intervals meet. Quantities with no $z$ dependence and the singleton conditions are tested separately. Active and passive classes are handled with their respective formulas. The values for the central $b$ intervals use Falconi (64).
3. With the positive factors specified in the ancillary notes, each test becomes a polynomial sign test over $\mathbb Q(\sqrt3)$ or a lower bound for $J+C_0s_z$ or $J+C_0s_zs_b$ with $C_0\ge0$. The penalty changes $J$ only in these last two forms. Bernstein coefficients bound values by convexity of the basis. Integer lower bounds use a 192-bit enclosure of $\sqrt3$ and downward rounding, also at subdivisions. For the radical terms one uses lower chords of the concave semicircle on each piece. At the corner $(a,a)$ Taylor lower bounds replace the roots. The program checks that the resulting polynomial has zero constant and linear coefficients. In local coordinates $t,s$ measured from the corner, the two substitutions $(t,s)=(t,ty),(sy,s)$ cover the square with $0\le y\le1$. After removing $t^2$ or $s^2$ respectively the polynomial tests include the boundary. These tests use the **shifted** polynomials. Exceeding the subdivision limit fails the check.
4. [Recorded output](check_output.txt) gives 32 families, 389 parts, 275835 conditions and 277301 certified pieces. A positive constant penalty at the tie fails, as do an oversized penalty and a cover restricted to one family. All acceptance decisions use exact arithmetic or rigorous lower bounds. Counts alone have no role in proving positivity.

This is a computer-assisted proof using Falconi's analytic lemmas and second verification program. The [reproduction instructions](README.md) identify both inputs. We do not claim a separate implementation of his entire certificate.

## 4. From a diagonal loss to a loss on a whole Bob block

For a pair of columns $(\xi,\psi)$ let $R^2=\|\xi\|^2+\|\psi\|^2$. If $\|\xi\|\le128\|\psi\|$, (2) gives the lower bound $e_b R^2/(128^2+1)$. Otherwise $D(-b)\ge0$ and $s_b\|W_A\|\le1$ give the lower bound

$$
\|\xi\|^2/64-\|\xi\|\|\psi\|\ \ge\ \|\xi\|^2/128\ \ge\ R^2/256 .
$$

In both cases the form of $K_b$ is at least $2^{-51}(b^2-3/4)^2R^2$. Here $128^2+1<2^{15}$ and $|b^2-3/4|\le1$. The singleton embeddings of Section 2 preserve norms. Summing the forms and using $(b+a)^2\ge3/4$ gives

$$
\Delta\ \ge\ 2^{-52}\,D_B,\qquad D_B=\langle (|Z_B|-a I)^2\rangle . \tag{3}
$$

To remove regularity, keep the family and the first two measurements fixed. By Falconi Lemma 22 every Hermitian unitary $W_A$ is a limit of regular ones. Indeed, conjugate a diagonal reflection of the same signature by a real-analytic unitary path ending at $W_A$. The determinant of $I-V\otimes\bar V$ equals one at the diagonal end and has isolated zeros. Modulus-one eigenvalues of $V$ force a zero. Along regular points tending to the desired endpoint (3) passes by continuity of the score. There is no need for the weights themselves to converge.

## 5. Eliminating the chosen orientation and the spectral quantity

The following scalar argument is independent of the matrix construction. Its purpose is to recover a bound on $L$. Put $c=9/16$, $\eta=1/256$, and write $v=\sigma b$ with $0\le b\le1$ and $\sigma=\pm1$, choosing either sign at zero. Define

$$
w_c(u,v)=uv+c(u-v),\qquad
h(u)=1-\max_{\tau=\pm1}\{w_c(u,\tau a)+\eta(\tau u-a)^2\},
\qquad
g(\sigma b)=1-ab+\sigma c(b-a).
$$

At zero take a fixed sign in $g$ throughout. For these weights

$$
w_c(u,v)+h(u)+g(v)
\le \tfrac54+(\sigma u-a)(b-a)-\eta(\sigma u-a)^2
\le \tfrac54+64(b-a)^2 . \tag{4}
$$

The first inequality selects $\tau=\sigma$ and uses $a^2=3/4$. The second completes a square.

**Weight tests.** A nonnegative weight $l$ pays for the term containing the local $X$ if $l(z)l(-z)\ge(1-z^2)/4$ for $0<z<1$ and $l(0)\ge1/2$. Indeed the two diagonal weights dominate $\pm X/2$ on a pair by its determinant and on singletons directly. Tensor with the positive effects of the other party as in Section 2.

For $g$ the average of its two values for $b>0$ is $1-ab>0$ and the product minus $(1-b^2)/4$ is $(1-c^2)(b-a)^2$. Both signs at zero give at least $1-ac>1/2$. For $h$ write

$$
h(u)=1-cu-\eta(u^2+a^2)-a|(1-2\eta)u-c|.
$$

For $0\le z\le1$ set $r=c/(1-2\eta)$.

* When $z\ge r$, the two values at $\pm z$ are $1-az-\eta(z-a)^2\mp c(z-a)$. Their mean is positive and the product minus $(1-z^2)/4$ equals
  $(z-a)^2[1-c^2-2\eta(1-az)+\eta^2(z-a)^2]\ge0$.
* When $z\le r$, the values are $H\pm Jz$ with $H=1-ac-\eta(z^2+a^2)>1/2$ and $J=(1-2\eta)a-c$ satisfying $|J|<1/2$. These estimates follow from $3/4<a<7/8$ and $z^2+a^2<2$. The product minus $(1-z^2)/4$ is $H^2-1/4+(1/4-J^2)z^2>0$. This includes the singleton bound at zero.

Thus $h,g$ meet all tests including nonnegativity at $\pm1$. Using them for the two cross terms, then applying (4) on the joint spectral labels of $Z_A,Z_B$ on opposite parties, gives

$$
C/4+c\langle Z_A-Z_B\rangle\le 5/4+64D_B.
$$

There is no joint diagonalization on either party. The left side is $5/4-\Delta+L/8$. By (3),

$$
5/4-C/4=\Delta+L\le9\Delta+512D_B\le(9+2^{61})\Delta\le2^{62}\Delta .
$$

This gives the first inequality of (1). Both $C$ and $L$ are invariant under the reorientation, so the conclusion holds in the original convention.

**General measurements and states.** The final inequality uses only probabilities, with linear dependence on the state and separate affine dependence on each effect. A finite-dimensional effect is a convex combination of nested spectral projections including zero, by taking successive eigenvalue differences. Expanding all six combinations preserves (1) without any dilation. Mixed states follow by linearity. For Schmidt number at most eleven, apply the pure-state argument to each term of a decomposition into vectors of Schmidt rank at most eleven. Compress each effect to the corresponding local Schmidt support before using (1). The compressed operators are effects, and all original marginal and joint probabilities are preserved. Different terms can use different supports. Shared randomness averages the same affine inequality. This last argument does not assign a common Jordan basis to a mixture.

## 6. Equality for arbitrary binary effects

For clarity we give the known correlation equality argument in this convention, following [Kaniewski, Section III](https://arxiv.org/pdf/1910.00706) and [Falconi v3, Section 6](https://arxiv.org/pdf/2612.40716v3). It applies to arbitrary finite dimensions. Expanding squares gives

$$
\begin{aligned}
5I-\mathcal C={}&2(Z_A-Z_B)^2
+\tfrac12(2X_A-W_B)^2+\tfrac12(2X_B-W_A)^2\\
&+\sum_{j=A,B}\left[2(I-Z_j^2-X_j^2)+\tfrac12(I-W_j^2)\right].
\end{aligned}
$$

The local terms are positive since $I-Z^2-X^2=2\sum_{i=1,2}(M_i-M_i^2)$ and $I-W^2=4(M_3-M_3^2)$. Thus $C\le5$ and $C=5$ forces $L=0$, giving $I_{3322}=1/4$. The reverse implication under our dimension or Schmidt-number hypothesis follows from (1).

Here is the full strategy description. Restrict each party to the support of its reduced state. On these supports the measurements are projective. Each side is an orthogonal sum of qubit blocks with bases $(|+\rangle,|-\rangle)$ in which

$$
Z=a\sigma_z,\qquad 2X=\sigma_x,\qquad
W=\begin{pmatrix}0&e^{-i\theta}\\e^{i\theta}&0\end{pmatrix}.
$$

The angles can vary by block. The effects are $(I+Z-X)/2,(I+Z+X)/2,(I+W)/2$. The state can be **any density operator supported on the span** of the vectors

$$
\frac{|+,j\rangle|+,k\rangle+e^{i\theta}|-,j\rangle|-,k\rangle}{\sqrt2}
\quad\text{with}\quad \theta_{A,j}=\theta_{B,k}=\theta\pmod{2\pi}.
$$

Here $j,k$ index the two block lists. Coherences within this span are allowed. The description is subject to the original dimension or Schmidt-number limit. Unused orthogonal complements can carry arbitrary effects in direct sum. For shared randomness the condition applies almost surely to the components.

To see necessity, take a purification of the state. Each square has zero norm on this vector in the sense that its unsquared difference annihilates the vector. In particular $Z_A,Z_B$ have equal actions there, as do $2X_A,W_B$ and $2X_B,W_A$. For any such equality the operator on either side leaves its local support invariant. Indeed projecting onto the complement there kills the opposite operator's action, and the local Schmidt vectors with positive coefficients span that support. This gives invariance for all six effects. The positive local terms vanish on the supports by the same Schmidt argument, giving projectivity there.

Squaring the equal actions using commutation across parties gives $4X^2=I$ on each support and hence $Z^2=3I/4$. By $ZX=-XZ$, the map $2X$ identifies the two eigenspaces of $Z$. Also $ZW+WZ=0$ on each support, by transferring $Z$ and $W$ on the purified vector to the opposite $Z$ and $2X$ in reversed order and using their anticommutation. Thus $W$ has a unitary from the positive to the negative space as its lower off-diagonal block. Diagonalize this unitary after the identification by $2X$. This gives the displayed qubit blocks. In a pair of blocks $Z_A=Z_B$ on the vector leaves only the two equal-sign basis states. The two remaining equalities force the coefficient of the negative pair to be $e^{i\theta_{A,j}}$ and also $e^{i\theta_{B,k}}$ times the positive coefficient, including for vector-valued purification coefficients. This proves the support condition. Conversely the displayed span obeys all three equalities and all local defects vanish. For a pure state the two equal-sign coefficient matrices differ by a unitary on the row index, so the Schmidt rank is even. In dimension eleven it is at most ten.

Consequently the maximizing behaviors are precisely the known line segment. With $E_{xy}=\langle(2A_x-I)(2B_y-I)\rangle$, the marginals are unbiased and

$$
(E_{xy})=\begin{pmatrix}
(3+t)/4&(3-t)/4&-1/2\\
(3-t)/4&(3+t)/4&1/2\\
-1/2&1/2&t
\end{pmatrix},\qquad -1\le t\le1 .
$$

The block-diagonal observables give the average of $\cos\theta$ for $t$. Every such $t$ already occurs on one qubit pair. This is the segment for the correlation functional in Kaniewski's result, now forced by the full score in the theorem.

## 7. Scope of checks

[Crosscheck](crosscheck.py) uses arithmetic in $\mathbb Q(i,\sqrt3)$ and does not import the matrix certificate. It evaluates the original probability expression separately from the signed correlation functional, tests the square identity, and contracts an explicit mixed density matrix. It checks degenerate and ordinary cases, including complex couplings between blocks. The twelve-dimensional control reconstructs the rational example in Falconi Section 7.4 using the [proposal's projector list](https://github.com/hmyuuu/OP/blob/b5787ccebbf5eb42db3f22f05f05c636d2a1252f/proposals/op-0087-i3322-bell-local-dimension-eleven/sources.md). Its value exceeds $1/4$, excluding an extension of (1) to all states of local dimension twelve. The finite examples test normalization and limiting cases. The continuum proof uses (2) and the analytic argument above.
