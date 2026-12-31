# Prescribed tests on a linear number of columns

## 1. Statement

Use exactly the grid, matchings, input, strips, conditioning and two measures of [PC-91534](https://openrsi.foundation/openrsi-physics/commons/p/PC-091534/). In brief, the open square of side $L$ with $6\mid L$ has independent Haar two-qubit gates cycling through horizontal odd, horizontal even, vertical odd and vertical even starts, from the all-zero input. $A,B,C$ are consecutive equal row strips. $U_{AB}$ consists of the gates in the backwards cone of $A\cup B$, and $U_C$ of the rest. Condition on the former gates and the computational Born record $b$ on $B$, giving mean state $\rho$ on $A$. With $f(z)=\langle z^{\otimes k}|O|z^{\otimes k}\rangle$, $P$ averages $f$ over fresh $U_C$ and the Born measurement of $C$. $M$ averages $f$ over normalized $\sqrt\rho\,v$ for a Haar unit vector with density $2^{|A|}\langle v|\rho|v\rangle$.

A test on a set of sites is extended by identity on all other sites in every copy. Write

$$
D=\lfloor d/4\rfloor,\qquad q=2D,\qquad r=d-4D .
$$

**Theorem.** There is an absolute depth threshold. For every fixed depth above it and fixed integer $k\ge2$ there are $\alpha,c>0$ depending only on $d,k$ with the following properties for all sufficiently large $L$ divisible by six. Choose at most $\alpha L$ columns, with arbitrary gaps.

1. If $k\le q$ **or** $r=3$, use all rows of $A$ in those columns.
2. At every such $d,k$, one can use the bottom $q$ rows of $A$ in those columns.

In both cases the test may also act on **all** sites of $A$ at graph distance greater than $4d$ from $B$, across the whole width. For each positive semidefinite test $O$ on the indicated sites in $k$ copies, specified before the draw,

$$
\Pr_{U_{AB},b}\{|P-M|>e^{-cL}M\}\le e^{-cL}.
$$

The test can couple the columns, the bulk and all copies arbitrarily. No lower bound on its trace, nonzero eigenvalues or Scrooge score is assumed. The constants are uniform in the test. The good event can depend on it. In particular, for **each** fixed order the full-height conclusion applies at every sufficiently large fixed depth. This leaves arbitrary tests on the full boundary open.

**Corollary (positive sums).** With possibly smaller $\alpha,c$, the conclusion also holds for each prescribed sum of positive tests of the indicated types, even when their union covers all columns. Group summands by type and chosen column set. The number of groups is at most $2\sum_{j\le\alpha L}\binom Lj$, bounded by $2(e/\alpha)^{\alpha L}$ for $\alpha<1/2$ by the binomial theorem with weight $\alpha$. Keeping the original theorem's exponent fixed first, shrink $\alpha$ so the logarithm of this count is less than half that exponent times $L$ for large $L$. Apply a union bound to these predetermined group sums and add the inequalities using positivity. This does not give a simultaneous guarantee for all decompositions.

The key estimates are additive concentration on a small quantum register and a separate relative scale for a prescribed test. The latter uses a spatial contraction of the original circuit with specially evaluated tensors. These evaluations are used only in a polynomial inequality. There is no change of gate law or sampling order.

## 2. Additive control

Put $\sigma=|\psi\rangle\langle\psi|$ and $\tau=|\phi\rangle\langle\phi|$. Subscripts denote restrictions. We will use the following two bounds for the ordinary **full** Haar circuit with Born outcomes. The [estimates appendix](#7-two-averaged-estimates) gives a derivation, including the local estimates adapted from Kuprel and Dong–Fan. For an absolute depth threshold and some $a=a(d)>0$,

$$
\mathbb E_{U,b}\sqrt{\operatorname{tr}\rho^2}\le e^{-aL},\qquad
\mathbb E_{U,b,x}\left|\operatorname{tr} H(\sigma-\rho)\right|\le e^{-aL}.
\tag{1}
$$

Here $H$ is any fixed Pauli on at most $\delta(d)L$ sites in the bottom $3d$ rows of $A$, for some $\delta(d)>0$. The second bound concerns the actual measurement of $C$. It requires a cancellation absent from the purity estimate.

For a site set $S$ in these rows of size $s\le\delta L$, expand in Paulis. Since each Pauli divided by $2^s$ has trace norm one,

$$
\mathbb E_{U,b,x}\|\sigma_S-\rho_S\|_1\le 4^s e^{-aL}.
\tag{2}
$$

The full-circuit draw here is legitimate. The omitted gates in the backwards scan can commute past later retained gates by disjointness. Their product acts on $C$ alone, independently of the retained gates. Thus $p_b$ and $\rho$ are independent of the omitted gates, and averaging a conditional expectation over the outer draw gives exactly the joint law in (2).

For the comparison ensemble use a circular complex Gaussian $g$ with covariance $\rho$, size-biased by $\|g\|^2$, then normalized. This is precisely the prescribed law by separating the radius and direction of a standard complex Gaussian before applying $\sqrt\rho$. The mean of the bias is one. For any Hermitian contraction $H$ on $A$ put $K=H-I\operatorname{tr}(H\rho)$. The conditional mean absolute deviation is

$$
\mathbb E_\phi|\operatorname{tr}H(\tau-\rho)|
=\mathbb E_g|g^\dagger K g|
\le\sqrt{\operatorname{tr}(\rho K\rho K)}
\le 2\sqrt{\operatorname{tr}\rho^2}.
$$

The second moment follows by pairing the two conjugate Gaussian variables with the two unconjugated ones, using $\operatorname{tr}\rho K=0$. The last inequality is Hilbert–Schmidt Cauchy–Schwarz and $\|K\|\le2$. Thus (2) holds for $\tau$ with an extra factor two. This is the only use of the spectral estimate in controlling the reference.

### Compression

Let $a_j$ be the row of $A$ at distance $j$ from $B$ and $b_i$ the $i$-th row of $B$ from its top. In the full circuit first execute the backwards cone of $B\cup C$, leaving a unitary $W$ on $A$. It is a product of independent gates in $U_{AB}$. Number just the vertical layers starting at 1. The last crossing of $A,B$ is at vertical time $q$. In the cone, bond $j$ between $a_{j-1}$ and $a_j$ (with $a_0=b_1$) is used at

$$
t=q-j+1,\ q-j-1,\ \ldots\quad (t\ge1).
\tag{3}
$$

Indeed the mark expands by one full row at each backwards vertical layer starting with that crossing, while horizontal layers preserve marked rows. Any extra vertical layer $q+1$ is odd and does not cross. The cone touches exactly $Q=a_1,\ldots,a_q$ in $A$. Just before $W$, the other sites of $A$ are zero. Equivalently all states in question lie in the range of $J:z\mapsto W(z\otimes|0\rangle)$, including the Scrooge vectors almost surely by their mean. Call the states pulled back by $J$ logical states.

In case 1 compress $O$ by $J^{\otimes k}$. By the depth bound the result acts on $R=Q_I$, where $I$ consists of the columns within distance $d$ of the chosen columns, intersected with the grid. Conjugation of a bulk operator has no support on $Q$. Expansion in tensor products proves the assertion also for joint tests. Write the resulting positive test as $T$ on $R$ with identity elsewhere. It depends only on $W$ and the prescribed test. Reduced logical states on $R$ can be obtained from physical states on the forward cone of $R$ under $W$ by a channel. Indeed conjugating any operator on $R$ by $W$ gives a unital matrix algebra embedding there, whose dual is the channel. This cone lies inside the fixed bottom $3d$ rows in columns within another $d$ of $I$. Hence (2) controls their trace distances even though $W$ is random.

In case 2 take $I$ to be the original chosen columns and $R$ the physical sites in their bottom $q$ rows. Write $F$ for the additional bulk. The backwards cones of $F$ and of $R\cup B\cup C$ are disjoint, so the joint reduced state before readout factors by the product input. After either readout the actual marginal on $FR$ is $\omega_F\otimes\sigma_R$ or $\omega_F\otimes\rho_R$, with $\omega_F$ independent of the gates used below. For the Scrooge ensemble the same factorization follows for **every** state in the image of $J$ by pulling the product of an $F$ and an $R$ operator through $W$. Their supports are disjoint and the former acts only on the fixed zero inputs. Contract the bulk of $O$ against $\omega_F^{\otimes k}$ to obtain $T\ge0$ on $R$.

Use $\xi,\zeta,\mu$ for the actual pure sample, comparison pure sample and mean **reduced to this register**, respectively. They can be mixed there. Put $m=|I|$. For sufficiently small $\alpha$ the physical sets in (2) have size at most $3d(4d+1)\alpha L$, so after decreasing $a$ there is $b_0=b_0(d)>0$ such that, except with outer probability $e^{-b_0 L}$,

$$
\mathbb E_{U_C,x}\|\xi-\mu\|_1+\mathbb E_\phi\|\zeta-\mu\|_1\le e^{-b_0 L}.
\tag{4}
$$

This is Markov's inequality applied after averaging the two inner deviations. Neither ensemble needs to consist of independent copies here. In a moment the **same** sample is used $k$ times. A telescoping expansion gives

$$
|P-N|+|M-N|\le k e^{-b_0 L}\|T\|,\qquad
N=\operatorname{tr}(T\mu^{\otimes k}).
\tag{5}
$$

The auxiliary number $N$ uses independent copies of the mean. It is not substituted for the Scrooge moment without (4).


## 3. A lower bound at the scale of the chosen test

For each fixed $\lambda>0$ there is $C=C(d,k)$ such that, when $m>0$ is sufficiently small compared to $L$,

$$
\Pr\{N<e^{-\lambda L}\|T\|\}
\le \exp\{Cm-\lambda L/(4k)\}.
\tag{6}
$$

This will be a per-test estimate. Freeze all gates except a deterministic list of $n\le C_0(d,k)m$ retained gates disjoint from those determining $T$. In case 1 use the logical picture before $W$, in case 2 the ordinary output. The independent gates in $W$ do not meet this list in case 1. We can use identity for $U_C$ since the mean traces $C$. For record $b$, let $X$ be the unnormalized vector on the remaining systems, with $p_b=\|X\|^2$, and set $H_b=\max\|X\|$ over unitary choices for this list. Skip $H_b=0$ and $T=0$. The vector polynomial

$$
Y=(\sqrt T\otimes I)X^{\otimes k}
$$

has degree at most $k$ in the entries of each listed gate, with systems reordered. At actual gates $\|Y\|^2=p_b^k N$. We will exhibit matrices of operator norm at most four on the list for which

$$
\|Y\|\ \ge\ e^{-C_1m}\sqrt{\|T\|}\, H_b^k .
\tag{7}
$$

They may depend on the record and test, since this is a polynomial evaluation, not a selection of the observable. A vector holomorphic polynomial on matrix contractions is bounded in norm by its supremum on unitaries. To see this take the singular value decomposition and use the maximum principle in each diagonal entry on the unit disk, testing against a unit covector. By homogeneity, (7) holds at some unitary tuple at a further cost $4^{kn}$.

For clarity we include the two estimates from [Qian and Yu, PC-90565, #4828, Sections 1–2](https://github.com/QingyunQian/OpenProblemHunter/tree/aa71402d89fb6ec3e79ed9a9c173c4b5cf3fb7b2/problems/PC-090565-qubit-strip). For any unitary reference tuple $V$ with nonzero value,

$$
\mathbb E\|Y(U)\|^{-1/(2k)}\le 2^{12n}\|Y(V)\|^{-1/(2k)},
\qquad H_b^2\le16^n\mathbb E p_b .
\tag{8}
$$

For the first bound project onto the direction of $Y(V)$. For each Haar gate use $V_j Z\operatorname{diag}(z_i)Z^\dagger$ with Haar eigenvectors and the unitary Weyl density $\prod_{i<j}|z_i-z_j|^2/4!\le 2^{12}/24$ relative to independent circle phases. For each root $s e^{i\beta}$ the ratio of its distance from 1 to its distance from $e^{it}$ is bounded by $1/|\sin((t-\beta)/2)|$. The circle mean of the inverse square root of that sine modulus is at most two by the chord bound. Factoring the one-variable polynomial and using Hölder with $k$ slots gives a cost of two to replace a phase by 1. Four phases cost at most $16$, proving the claim by iteration. Zero reference values in intermediate inequalities give the trivial extended-real bound. For the second bound expand $X$ in tensor products of the orthonormal entries $2U_{ij}$, whose squared moduli sum to 16 per gate, and apply Cauchy–Schwarz.

The bad event in (6) for this record implies $\|Y\|<e^{-\lambda L/2}\sqrt{\|T\|}H_b^k$. Apply (8) and Markov, then multiply its unweighted probability by $H_b^2$ to bound its Born weight. Summing costs at most $16^n$ because $\sum_b\mathbb E p_b=1$. This proves (6) given (7). In particular, no union bound over all measurement strings is used.

### Separating a patch

The following convention applies to both evaluations. The patch is a set of sites over all times of the evaluated circuit. Take a patch of wires and list every gate touching them in the circuit being evaluated. At a unitary maximizer for $H_b$, expand each crossing gate in products of single-qubit Paulis. The absolute coefficients sum to at most four by orthogonality. One term leaves the exterior vector of norm at least $4^{-n}H_b$ since the interior unitary evolution and projections have norm at most one. Keep its exterior factors. At each crossing we are free to prescribe the **interior** one-site factor to realize the construction. The product input and product readout now separate exactly. Multiple disjoint intervals may be treated as one patch.

In case 2 take the bottom $3q$ rows of $A$ in columns $I$, with all incident gates. The bulk is beyond the cones of these gates. Set interior horizontal gates and boundary factors to identities. Prepare normalized Bell pairs along odd vertical bonds at the first vertical layer, then swap internal vertical bonds through time $q$, ignoring any extra layer. In each column, for odd $j=1,3,\ldots,2q-1$ the pair initially on $j,j+1$ has one leg at $j+q$ and the other at $q-j$ for $j<q$ or $j-q+1$ for $j>q$. This follows by moving outwards one step per layer, with a single idle step on reflection at site 1. These left legs exhaust $1,\ldots,q$. Thus the register is maximally mixed and (7) follows from $\operatorname{tr} T\ge\|T\|$ and $|R|=qm$.

## 4. Spatial transfer for full-height tests

We prove (7) for case 1. The construction needs only constant height in $B$, even for consecutive columns. The constants can depend on $k$. A wire slot below means one binary summation index. In a vertical gate, reading the two legs on one site against the two legs on the other site simply reshapes its four indices. Any array of four binary indices can be placed there since (7) permits general matrices. All entries used have modulus at most one, so the physical operator norm is at most four. The same holds for specified slices with unused entries zero.

### The $A$ side of the crossing

Set all horizontal gates of the patch to identity for now. Read from $A$ into $B$ in a single column using (3). Starting with bond $q$ and ending at bond 1, the step at bond $j$ has $h=q-j+1$ slots on its $a_{j-1}$ side. Its $a_j$ side consists of the previous $h-1$ slots and the desired output bit on $a_j$ appended last. In detail, for vertical time $t>1$ the pre- and post-legs on each side are slots $t-1,t$. Time 1, when present, has two zero inputs and gives a one-slot map from its two outputs. Between successive uses of this bond, the intervening vertical gate is on the next bond on each side. This identifies the slots in time order. The top time $h$ on the $a_j$ side is precisely the wire exiting the cone. Thus the step can pass all slots straight through, or apply any two-bit permutation on the last two when $h\ge2$, and a flip when $h=1$. Identity here refers to the **spatial** map.

At $b_1$ there are now $q$ slots. When $r=3$ they are all free. Otherwise the last slot is fixed by the physical outcome at $b_1$ (set trailing horizontal gates to identity). In that case take any $k$ desired column strings of length $q$. Their differences from the first span at most $k-1<q$ dimensions over the binary field. A nonzero parity is constant on the strings. Make this parity, flipped as needed, the last slot. Specifically, pass slots unchanged until the first participating bit in order $a_q,\ldots,a_1$. Carry that bit in the last slot. At each later step send the old carry $u$ and new bit $v$ to $(v,u\oplus e v)$ with $e$ its parity coefficient. A final flip is allowed. All steps are permutations. If the first participating bit is last, only a possible flip is needed. Thus the same tensors send all $k$ strings to valid words with the required fixed bit. For a guard column with no prescribed strings one can just use a fixed last bit and the identity permutation.

In reverse, the available $p=q-\mathbf 1_{\{r\ne3\}}$ inputs map isometrically in the computational basis to the corresponding column strings, including arbitrary words on guard columns in their allowed image. In particular no amplitudes from incompatible preimages are being added.

### The measured rows

Consider the transfer from deeper in $B$ towards $b_1$. Each bond $(b_i,b_{i+1})$ supplies a layer on the $p$ slots per column.

- For odd $i$, time 1 gives an arbitrary one-slot map on slot 1 using the zero inputs. Times $3,5,\ldots,q-1$ give arbitrary two-slot maps on $(2,3),(4,5),\ldots,(q-2,q-1)$. If $r=3$, time $q+1$ gives a one-slot map on slot $q$ via the prescribed readout bra.
- For even $i$, times $2,4,\ldots,q-2$ supply $(1,2),(3,4),\ldots,(q-3,q-2)$. Time $q$ supplies $(q-1,q)$ if $r=3$ and a one-slot map on $q-1$ by the readout bra otherwise.
- Between consecutive bonds, the wire after time 2 and before time 3 is slot 2. The two horizontal matchings there permit a two-slot operation across any neighboring columns on that slot. If the physical time direction opposes the intended spatial action, put the transpose of the desired matrix there. All unused horizontal gates, including the ones before time 1, can be set to identity.

In each case a readout bra means prescribing the row of the physical matrix indexed by the local record. The list follows by pairing alternating vertical neighbors at successive times. Thus, with identity transfers for padding, any bounded sequence of one- and two-qubit operations on a fixed number of neighboring columns can be realized at bounded height. The graph of slots is connected by the vertical slot pairs in each column and by the horizontal links on slot 2. Swaps route any pair. Disjoint groups can run in parallel. At the deep end cut after an **even** number of measured rows. The missing odd bond there has interior one-site factors on the last row. Time 1 prepares slot 1, intermediate times set both legs, and the final bra if present sets its input. Taking those factors to select zeros starts the transfer with a product of zeros. These are precisely the free interior factors in Section 3. No boundary record is discarded.


## 5. Programming the witness for a positive test

Take a computational diagonal entry of $T$ of size at least $\|T\|2^{-qmk}$. Its index is a tuple of $k$ words on $Q_I$. In Section 4 choose the column permutations for exactly these strings. We need the **same** gate settings in every copy. Preparing the words in different evaluations would not suffice.

Let $l=\lceil\log_2 k\rceil$ and choose a constant block width $h$ with $ph\ge l+1$. Partition the width into blocks of size $h$ to $2h$ by merging a final short remainder. Mark the blocks meeting $I$. For $m$ sufficiently small compared with $L$ at least one block is unmarked. Include also every unmarked block immediately adjacent to a marked block. Each connected run of included blocks has a wholly unused guard block. There are at most $3m$ included blocks. Use these columns of $Q$ and the first even number of rows of $B$ sufficient for the following transfer as the patch in Section 3, in the cone circuit before $W$. All incident gates belong to $U_{AB}$ for large $L$ since the patch is far above $C$. Their number is $O_{d,k}(m)$.

In each run use $l$ slots per block for a label. Prepare the uniform superposition of labels $0,\ldots,k-1$ in each block, with other bits zero. Project onto equality across each neighboring pair of blocks. These commuting diagonal projections, products of two-bit equality filters, can be scheduled in two rounds of disjoint block pairs with swaps and padding. The result on a run of $u$ blocks is

$$
k^{-u/2}\sum_{i=0}^{k-1}|i,0\rangle^{\otimes u}.
$$

Leave one guard block unchanged. On each other block map its $k$ label words to the prescribed $p$-slot words for that block, filling unused columns with any valid inputs. The requested map may have repetitions. It is realized exactly as follows.

1. A permutation of finitely many bits is available using two-qubit gates. Adjacent vertices in the Boolean cube can be exchanged by a multi-controlled flip, and these exchanges generate all permutations. For completeness, a flip controlled on zeros can first have those controls inverted. For a target unitary $U$ controlled by a conjunction $a$ and one further bit $b$, take $V^2=U$. Apply $V$ controlled by $b$, flip $b$ controlled by $a$, apply $V^\dagger$ controlled by $b$, undo that flip and apply $V$ controlled by $a$. The exponent is $b-(b\oplus a)+a=2ab$. Recursion ends at two-qubit gates. A label superposition likewise follows by splitting prefix amplitudes according to counts of allowed suffixes, using controlled rotations.
2. Merge two live words with the same requested image by permuting them into a pair differing only in the last bit, placing all remaining live words in different pairs with last bit zero. There are at least $k$ pairs. Apply the one-bit matrix sending both basis vectors to zero **as a bit**, that is, $|0\rangle(\langle0|+\langle1|)$. Repeat until distinct images remain, then permute into place. This preserves unit coefficient on each individual input.

All operations have bounded circuit length per block or neighboring pair depending only on $d,k$. Their depth in the transfer is independent of run length. They use no physical gate parameters from outside the patch. By Section 4 they can be placed in one common even height with identity padding.

After the column maps the different labels in each run remain orthogonal on its guard. Tracing the guards therefore leaves a diagonal positive mixture on the chosen columns. For any one of the $k$ specified global words choose its label in every run. Its unnormalized weight is at least $k^{-3m}$ before multiplication by the exterior squared norm. Consequently $\|Y\|^2$ at this single evaluation is at least

$$
\|T\|2^{-qmk} (k^{-3m}4^{-2n}H_b^2)^k.
$$

This proves (7), even if the chosen words coincide or $T$ has off-diagonal entries. Positivity is used both for finding a diagonal entry and for retaining just its contribution.

## 6. Conclusion

Set $\lambda=b_0/2$ in (6). Shrink $\alpha$ so $Cm\le\lambda L/(8k)$ and the size conditions in Sections 2 and 5 hold. The threshold on depth in (1) is independent of $k$. The transfer height may depend on $k$ but is accommodated by sufficiently large $L$. On the intersection of (4) and the lower-bound event, (5) gives $M\ge N/2$ for large $L$, and

$$
|P-M|\le 2k e^{-b_0 L/2}M .
$$

If $T=0$ both scores vanish. With no columns the bulk score is deterministic given the circuit and equal in both ensembles. Reducing $c>0$ absorbs the prefactor and the sum of the two failure probabilities. This proves the theorem for each prescribed $O$. In particular, the polynomial estimate was applied to that test, with the random compression held fixed only through independent gates. No event uniform in postselected tests has been asserted.

The construction does not justify setting $\alpha=1$. It spends exponential factors in the number of exposed columns and needs unused columns for label storage. In the first three residues the last fixed slot also restricts the parity argument. These are limitations of the proof.


## 7. Two averaged estimates

This appendix supplies a proof of (1). The purity argument and local swap estimates are due to [Kuprel, Sections 2–9](https://github.com/Kuprel/oqm-a43/blob/1f923bc56eec8b6ba1ace668f151e0b4b87d3da1/StripEntropy.tex). The second argument adapts [Dong and Fan, Sections 2–4 and 6–7](https://zenodo.org/records/25611958), especially their exchange of labels in a difference of products. We need many Pauli insertions, exponential accuracy and no erasures. We give the details so that these bounds can be checked without relying on a formalization or a noise theorem. Constants in this appendix are independent of $k$.

### 7.1. A local estimate

Tile each strip by common column intervals and separate row intervals of lengths in $[b,2b]$, merging short final remainders. Here $b>2d$ is a tile size, locally unrelated to the outcome notation. An empty tile requires all Pauli labels there to be identity. An active tile requires at least one nonidentity.

We use two kinds of arrays from the full output density matrix.

- In a scalar array, measure any specified sites and trace the others, possibly inserting a fixed Pauli on disjoint sites before tracing them. Sum the absolute values over outcomes.
- In a matrix array, keep $A$, measure $B$ and trace $C$. Sum the Hilbert–Schmidt norms of the unnormalized output blocks over outcomes.

Expand each measured projector as $(I+(-1)^x Z)/2$ and each kept block in the Pauli basis. Impose label filters before summing. An empty test on measured sites just averages those outcome coordinates uniformly and an active test is identity minus this averaging. Kept tiles will never be filtered in the wall argument.

For any $\eta>0$, at every sufficiently large fixed $d$ we can choose $b$ so that $P_0$ prescribed side-neighbor pairs, active then empty, have expected filtered norm at most $\eta^{P_0}$, subject to the following conventions.

* The active tile is measured, or, for the matrix array only, it is a tile in $A$ directly above an empty tile in $B$. In the latter contact case no label constraint is imposed in $A$.
* Active centers have mutual maximum-coordinate tile distance at least 20 and distance greater than 10 from any scalar Pauli insertion. Extra empty constraints on measured tiles are allowed. Other unneeded active constraints on measured tiles cost at most two each by expansion. Traced sites count as empty.

Here and below a measured tile may contain traced sites as well. We verify the estimate in Sections 7.2–7.4.

### 7.2. From local averages to swap weights

For a selected tile use a rectangle of nearby sites clipped to the grid. Write $s$ for maximum-coordinate distance in sites from the tile. In a contact case the starting rectangle will instead be a line segment. A patch $\mathcal P(N,u)$ consists at backwards layer $i=0,\ldots,u-1$ of all gates whose smaller endpoint distance is at most $N-i-1$, with $u\le N$. Its gates can be performed last in forward order, since later gates sharing a wire are included. Patches below for distinct centers have disjoint supports.

Read out unfiltered exterior coordinates first. Empty requirements can be implemented by tracing and restoring a uniform outcome. For each exterior outcome let $v$ be the resulting unnormalized state vector before the patch gates, keeping any traced systems as spectators. The squared norms sum to one. On remaining measured sites apply Cauchy–Schwarz to the sum of output norms, then Parseval to the signs. For a filter $f$ the resulting bound for this outcome is the square root of

$$
\sum_y w(y) f(y)^2\langle v'|P_y|v'\rangle^2,
\tag{9}
$$

where $v'$ is after the gates. Indeed the number of outcomes cancels the inverse factor from Fourier normalization. The weights per site are $1/2$ on kept sites by Hilbert–Schmidt Parseval, $1[y\in\{I,Z\}]$ on measured sites and $1[y=I]$ on traced sites. A fixed scalar insertion outside the patches fixes the corresponding label. Filters used inside the patches factor over patches. If an extra measured site is untouched and unconstrained it can be read with the exterior.

A Haar gate averages a squared Pauli coefficient uniformly among the 15 nonidentity pairs while preserving the identity pair. Conjugation leaves the sum of those squares invariant and acts transitively on the Pauli pairs up to unitary equivalence. The rule is symmetric, so run it backwards on weights. On any region write

$$
s_J(y)=2^{-|J|}1[\operatorname{supp} y\subseteq J].
$$

Pairing this weight with the squared coefficients gives a reduced purity bounded by $\|v\|^4$. With a fixed exterior Pauli insertion the same bound follows by tracing against that contraction, obtaining a Hermitian operator with trace norm at most $\|v\|^2$. Kept and traced factors are respectively a swapped and an unswapped site. At a measured site symmetrize the three nonidentity labels before its first twirl, which absorbs this symmetrization. This gives $\tfrac23(s_\varnothing+s_{\{i\}})$ there. Mandatory supports are unaffected and all their sites have a twirl. An edge with equal swap bits leaves a word fixed. Unequal bits become $00$ and $11$ with weight $2/5$ each by the three of fifteen allowed pairs.

Drop support filters initially for an upper bound, retaining required emptiness. After $u$ layers an initially required nonidentity in a set still forces one within distance $u$, because the twirl cannot remove the last nonidentity on an edge. Therefore one may prune all dominating words without a swap in that neighborhood. At labels meeting the requirement those words contribute zero, and elsewhere the true filtered weight vanishes. All updates preserve domination. If the resulting total masses per patch are at most $K_i$, the expected norm is at most $\prod_i\sqrt{K_i}$ by Jensen in (9) and summation over exterior outcomes. The product of swap words is one swap word including any kept exterior. No independence of the patch inputs is needed.

### 7.3. Relaxation of the weights

Let $Z$ be the sum of the nonnegative word weights $a_J$ and let $\theta=(5/4)^{1/4}$. Each $a_J\le1$. Indeed the pairing $\sum_J a_J2^{-|I\triangle J|}$ is at most one for every $I$ initially by the product factors. The edge update is self-adjoint for this pairing by checking the two bits, and the sum of its output coefficients from one word is at most one. Pruning also preserves the bound.

If a sequence visits every edge in $H$ and $m_H$ counts unequal bits across those edges, then

$$
\sum_J a'_J\theta^{m_H(J)}\le Z,\qquad
\text{mass from one initial word }J\ \le\theta^{-m_H(J)} .
\tag{10}
$$

For the first statement charge final disagreements on edges already visited. A flip creates at most three new ones and multiplies total weight by $4/5$, and the just visited edge agrees. For the second, each initial disagreement must be removed or updated. A mismatch update accounts for at most four of them. Follow either child with probability $1/2$ at such updates and charge $4/5$ per update.

For unpruned weights put $W(N,u)=\log(Z/2)$ after $\mathcal P(N,u)$ on the rectangle $s\le N$, with product factors from a fixed larger rectangle restricted to it. Use side bound $\ell=4b$. The entropy of the normalized weights is at least $\log Z$ since $a_J\le1$. A word is determined by one bit and edge disagreements. Each disagreement bit of mean $x$ costs entropy at most $vx+e^{-v}$ for $v\ge0$, by comparison with weights $1,e^{-v}$. These observations give the following two bounds. Choose

$$
n=2^z,\quad J_*=c_* z,\quad R_*=2^{(c_*+1)z},\quad
D_*=32n,\quad T_*=D_*2^{J_*},\quad b=4D_* R_*,
$$

where $c_*$ is a large fixed positive integer. Take $z$ maximal with $T_*\le d$. Then $b/d\to\infty$ since $d<2^{c_*+1}T_*$ and $b/T_*=4n$. All large-size claims use fixed $c_*$ and then large $z$.

**Empty rim.** For $a\le D_*R_*$ with sites $s>a$ traced, $W(a+16n,4n)\le2$. Indeed, through $4n$ layers all swaps have $s\le a+4n$, and every possible final disagreement is visited in each four-layer round in the relevant interior. Price the bits there at $v=4\log\ell$. By (10) and Jensen the expected number of these disagreements at the end of the round is at most $(W_{\rm old}-W_{\rm new})/\log\theta$. Hence, with $\tau=v/\log\theta$,

$$
(1+\tau) W_{\rm new}\le 2\ell^2e^{-v}+\tau W_{\rm old}.
$$

Starting at $W\le \ell^2$ leaves transient at most $\ell^2(\tau/(1+\tau))^n=o(1)$.

**Arbitrary rim.** Set $N_*=D_*R_*+2T_*$. Then

$$
W(N_*,D_*)\le C b\log n+o(1)
\tag{11}
$$

for absolute $C$ independent of $c_*$. Compare $(M+4,u+4)$ to both $(M,u)$ and $(M+4,u)$ in the last $D_*/4$ rounds, with $M$ between $N_*-D_*$ and $N_*$. Each smaller patch can be processed first backwards. Added gates visit every edge with smaller distance at most $M$ in the first comparison and $M-u$ in the second. For the first, an edge of distance $s\le M$ has a new four-layer window starting at $\min(u,M-s)$, and for the second use the four deeper layers. Let these two sets be $H_1,H_2$. Write $W_+=W(M+4,u+4)$. The reset of $O(b)$ rim sites in the first comparison costs a factor at most $(4/3)^{O(b)}$ in total mass. By (10),

$$
(\log\theta)\,\mathbb E m_{H_1}\le W(M,u)+O(b)-W_+,\qquad
(\log\theta)\,\mathbb E m_{H_2}\le W(M+4,u)-W_+ .
$$

Price $H_2$ at $v_2=4\log\ell$, $H_1\setminus H_2$ at $v_1=\log n$, and the rest at zero. The counts in these three regions are at most $2\ell^2,O((u+1)b),O(b)$ by rectangle perimeters. Their total exponential-price remainder is $O(b)$ as $u\le32n$. With $\tau_i=v_i/\log\theta$ this gives

$$
(1+\tau_1+\tau_2)W_+
\le C b\log n+\tau_1 W(M,u)+\tau_2 W(M+4,u).
$$

Only $\tau_1$ multiplies the reset cost. Iteration taking the larger predecessor gives (11) since the transient again tends to zero for fixed $c_*$.


### 7.4. Active beside empty

For a contact take a segment of length at least $b-16$ in the top row of the empty tile, leaving a margin of four at each end. In $\mathcal P(4,4)$ the nearby outputs are kept above and empty on and below the segment. At least $b-16$ initial disagreements are visited. Thus $K\le\theta^{-(b-16)}$.

For an active measured tile split its filter by the first empty band among the $R_*$ bands $(i-1)D_*<s\le iD_*$ of **all** Pauli labels, or by all bands active. This is a disjoint partition before taking the norm. A forced empty kept site has weight at most the traced factor. Empty conditions beyond the patch can likewise be imposed as identity labels in (9) or traced for measured coordinates. For a kept exterior site fixed to identity this only reduces the swap-word bound.

If the first empty band starts after $a$ sites of radius, use $\mathcal P(a+16n,8n)$. By the empty-rim estimate after $4n$ layers the mass is at most $2e^2$. At the start of each remaining four-layer round prune by activity of the original tile. A swap remains within distance $8n$ while sites at distance $a+8n+1$ in the empty neighbor remain unswapped. Such sites exist since the neighbor has width at least $b$. Along a path in the rectangle up to that distance a disagreement is covered in the round. Thus $K_{\rm iso}\le 2e^2\theta^{-n}$ by (10).

If all bands are active use $\mathcal P(N_*,T_*)$. In the empty neighbor choose a square of side $R_*$ at distance greater than $T_*$ from its outside and within $s\le D_*R_*+T_*$. This fits since $R_*+2T_*+2<b$ for large $n$, and the shared side has length at least $b$. The square remains unswapped. After the relaxation (11), at each four-layer checkpoint $D_*2^j\le u<D_*2^{j+1}$, $0\le j<J_*$, prune using every $2^{j+3}$-rd band. The required swap witnesses have distinct positive distances, since for band $i$ the allowed interval is

$$
[(i-1)D_*+1-u,\ iD_*+u].
$$

There are $R_*/2^{j+3}$ witnesses, all in $s\le D_*R_*+T_*$. A completely swapped row or column of this rectangle gives at least $R_*$ disagreements by using perpendicular lines through the unswapped square. Otherwise for each witness choose its row if the vertical distance realizes $s$ and its column otherwise. Distinct distances give distinct lines within each orientation. Each contains a disagreement and the two orientations count different edges. Each round covers the rectangle's edges because $N_*-u-4\ge D_*R_*+T_*$. Over $8n2^j$ rounds per scale, (10) yields

$$
K_{\rm dense}\le 2\exp(C b\log n+o(1))\theta^{-J_* n R_*}.
$$

Choose $c_*$ large so that $c_*\log\theta/128>C\log2$. Then $R_*\sqrt{K_{\rm iso}}+\sqrt{K_{\rm dense}}=o(1)$. All required active sites are inside the visited part of their patches through the first four layers. The patches stay within two tiles of their centers. For each selection of bands, Section 7.2 applies to disjoint patches, and summing the resulting products gives the asserted estimate for any $\eta$ at all sufficiently large depths. All of these calculations allow an arbitrary entangled state before the selected final gates.

### 7.5. Wall counting

Color tiles black or white as specified below. Mark sides between opposite colors. A wall is a connected component of these sides, joined whenever they share a vertex. Record also the colors of every tile at their endpoints. This determines its presence, including the absence of further incident marked sides. A wall of length $s$ requires at most $8s$ colors and there are at most $L^2 C_2^s$ possible decorated walls. For instance traverse the doubled connected edge set by a walk of $2s$ steps from one vertex and specify the colors, absorbing constant factors into $C_2$.

We use two elementary facts. For each wall separately there is a binary function on the tiles whose changes across sides are exactly that wall. Indeed each elementary square of tile centers meets an even number of its sides, since all marked sides incident at an interior corner belong to the same component. Such squares generate all cycles of the rectangular center grid. The function is therefore obtained by integrating changes along a path, modulo two. It is constant on any monochromatic path allowing diagonal steps. For a diagonal between equal colors either neither or both intervening sides on a two-step route are marked, and in the latter case they belong to the same wall. The sum modulo two of the wall functions is the coloring up to a constant.

Second, a wall of length $s$ lies with all incident tiles in a rectangle of span at most $s+2$ in each direction. If this is smaller than both grid spans, the complement of the rectangle in the tile grid is side-connected and the wall function is constant there. Thus if there are opposite-color paths each of diameter at least $4w$ in tile units, for an integer $w$ large enough and smaller than a quarter of the grid spans, some wall has length at least $w$. Otherwise both paths leave every such small rectangle and have equal values for every wall function. Take $w=\lfloor L/(100b)\rfloor$ below.

Expand the indicator of the existence of such a long wall by inclusion–exclusion over the individual decorated walls. For a compatible family of total length $s$ all its marked sides are distinct. For the purity estimate color all of $A$ black and all of $C$ white and color $B$ by activity. Both long paths always exist. Thus this indicator can be inserted in the expansion of the matrix array without changing it. Among the $s$ sides greedily select at least $s/D_1$ pairs with black centers at mutual tile distance at least 20, where $D_1=4\cdot39^2$. Each selected pair is a contact or an active tile beside an empty one. Expanding the remaining active tests and applying the local estimate costs at most $2^{8s}\eta^{s/D_1}$ in expected norm. This bounds a family's contribution to $\mathbb E\sum_b \|p_b\rho\|_2$, the first quantity in (1).

### 7.6. Many-site Pauli insertions

For fixed $H$ in (1), let $g_B,g_{BC}$ be the outcome probabilities and $f_B,f_{BC}$ the same unnormalized arrays with $H$ inserted. The identity case is immediate. With the circuit fixed use

$$
F(b,x)=f_{BC}(b,x)g_B(b)-g_{BC}(b,x) f_B(b),\qquad
\mathcal D(F)=\sum_b\sqrt{\sum_x |F(b,x)|}.
$$

The desired mean absolute deviation at this circuit is bounded by $\mathcal D(F)$. In fact the inner sum is $p_b^2$ times the conditional mean absolute deviation of a variable in $[-1,1]$, which is at most one by variance. The functional is subadditive. For a product $u(b,x)v(b)$, Cauchy–Schwarz first in $b$ and then in the gates gives

$$
\mathbb E\mathcal D(uv)\le
(\mathbb E\|u\|_1\,\mathbb E\|v\|_1)^{1/2}.
\tag{12}
$$

Use Fourier labels $R\subset B\cup C$ and $S\subset B$ for the two factors. Paint black all tiles hit by $H,R,S$ and white the rest. If no black component (allowing corner adjacency) meeting $H$ reaches a tile in $C$, exchange $R,S$ on the union of **all** components meeting $H$. This involution preserves the allowed domains, coloring and common Fourier sign. Different components have disjoint backwards cones because $b>2d$. The product input factors each Pauli coefficient across components. On the selected union all insertions transfer between the factors and the determinant difference changes sign, while outside it the factors remain unchanged. This proves cancellation for the entire disconnected part, also after any multiplier depending only on the coloring.

A surviving black path spans $B$, and a white path runs along the top of $A$. They have diameter at least $4w$ for large $L$. Insert the same long-wall indicator. Discard candidate sides whose black centers lie within tile distance 10 of any insertion. This loses at most $D_0|\operatorname{supp}H|$ sides, $D_0=4\cdot21^2$. Choose $\delta(d)>0$ so small this is at most $w/2$. From a compatible family with total length $s$ at least $s/(2D_1)$ separated pairs remain. A black tile containing an insertion requires no test. For any other prescribed black tile split the condition as active in the first factor, or empty there and active in the second. White means empty in both. Each selected pair is charged to one factor and has a white neighbor empty in that factor. Side constraints on individual arrays now have the form in Section 7.1. From (12), including the expansion of unneeded active constraints, each family costs at most

$$
2\,4^{8s}\eta^{s/(4D_1)}
$$

for the two determinant products. This argument uses the same circuit in both factors.

Finally choose $\eta$ so small that $C_2 4^8\eta^{1/(4D_1)}<1/2$, then the absolute depth threshold from Section 7.1. For either estimate the sum over nonempty compatible families is bounded by

$$
2\left(\exp\left[L^2\sum_{s\ge w}
(C_2 4^8\eta^{1/(4D_1)})^s\right]-1\right).
$$

This follows by the product expansion over possible walls, dropping incompatibility only after taking the bounds. Since $b$ is fixed once $d$ is fixed, the expression is exponentially small in $L$. This proves (1).
