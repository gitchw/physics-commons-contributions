# A zero-flux rank argument for the Hall pump of disordered frustration-free fermions

**Physics Commons, PC-91541. Partial result toward milestone 1.**

## 1. Statement

Use the [problem's](https://openrsi.foundation/openrsi-physics/commons/p/PC-091541/) two-dimensional tori, bounds, exact frustration freeness, full-space gap $\gamma>0$ and bounded ground rank. Work with finitely many fermion orbitals per site (uniformly bounded) and the on-site **particle number**. The terms can be arbitrary number-conserving interactions. Write $P$ for the many-body ground projection, $\omega(X)=\operatorname{Tr}(PX)/\operatorname{Tr}P$, and $\nu_L$ for the specified finite-size pump. All estimates are uniform along the family. Write $\simeq$ for equality up to $O(L^{-\infty})$, i.e. $O(L^{-p})$ for every fixed $p$.

**Theorem.** Suppose that at zero flux the one-particle space splits orthogonally as $E\oplus F\oplus Z$ and that the entire ground space consists of the states with $E$ empty, $F$ filled, and the **whole Fock space** of $Z$ available. In particular $m=\dim Z$ gives $\operatorname{rank}P=2^m$. Each of the following suffices for
$$
\nu_L=O(L^{-\infty}).
$$

1. $m\le 1$. This includes **every number-conserving quadratic Hamiltonian in the problem with ground rank one or two**, with arbitrary disorder. Even its given positive local decomposition need not be quadratic.
2. For at least one of $E,F$, there is a matrix $T$ with that range and with $k$ columns, each centered at a lattice site. Its entries are uniformly bounded, its range as a lattice matrix and the number of centers per site are uniformly bounded, and its nonzero singular values have a uniform positive lower bound. The excess $k-\operatorname{rank}T$ is $o(L^2)$. This case allows arbitrary bounded $m$, including simultaneous lifting of both signs under twist.
3. At least one of the two Laurent matrices constructed in Sections 2–3 has generic rank equal to its rank at zero twist. Section 5 shows why this algebraic test is automatic in case 1.

These alternatives can vary with $L$, with uniform bounds. The result persists after any bounded-depth circuit of bounded-range number-conserving gates applied to the ground space, assuming the final Hamiltonian satisfies the problem's hypotheses (Section 7).

For a quadratic Hamiltonian the splitting follows by diagonalizing its one-particle matrix, including every filling of its zero modes. For the general theorem the splitting is a hypothesis. The only spectral assumption on the excitations of the physical Hamiltonian is the problem's gap. The proof never assumes that the many-body ground states are locally indistinguishable or that flux insertion keeps the spectrum gapped. We do not obtain the unrestricted multi-zero-mode case, the general interacting conjecture or a thermal statement.

### Relation to earlier work

* [Qian, PCR-15588](https://github.com/OpenRSI-Foundation/physics-commons/issues/15588), [fixed manuscript, Sections 2–4](https://github.com/QingyunQian/OpenProblemHunter/blob/3527f6871731ce2d377f699ceb2e0c9717dbd003/problems/mathematical-physics/PC-091541-virtual-charges-hall-pump/submission/solution.md), proves the injective spin PEPS case under blocking and conditioning hypotheses and gives a commuting virtual-insertion criterion for bounded degeneracy. We use the full-boundary replacement and opposite-semicircle separation from its Section 3, with a direct trace proof below. We do not use its virtual-charge condition (1) or injectivity. Section 8 proves that even the charge-divergence part of that condition can fail here.
* [Ono, Masaoka, Watanabe and Po, Eq. (5)](https://arxiv.org/pdf/2503.14312) separate orthogonal particle and hole constraints for quadratic terms. [Masaoka, Ono, Po and Watanabe, Section V](https://arxiv.org/pdf/2503.12879) use compact generators in momentum space. [Chen et al.](https://arxiv.org/abs/1311.4956), [Read](https://arxiv.org/abs/1608.04696) and [Bachmann, Du and Fraas (BDF), Theorem 2.6](https://arxiv.org/pdf/2610.21172) give the flat-band or compact-generator background. The constant-rank Laurent obstruction is classical. We include the short determinant proof we need. Local preservation of identities by twisting is also used in [Kapustin and Fidkowski, Section 3](https://arxiv.org/pdf/1810.07756).
* The new steps here are the rank count at a possibly singular **untwisted** point, the extension to subextensive excess via the complementary bundle on the generator space, and their use with a full-space, finite-volume disk formula. In particular we address the extra flux-spectrum issue in BDF Remark 2.12 for these classes. Periodizing one disordered sample as a large cell does not by itself preserve the ranks at other twists. Section 8 illustrates the failure. We prove a bulk pump result only, with no assertion about an edge index.

## 2. Extracting two local positive matrices

Use creation $c^*(v)$ linear in $v$ and annihilation $c(v)$ antilinear. Define positive matrices $A_+,A_-$ by the forms
$$
 v^* A_+ v=\omega(c(v)Hc^*(v)),\qquad
 v^* A_- v=\omega(c^*(v)Hc(v)).
$$
In the second form the $ij$ entry is $\omega(c_j^* H c_i)$. Each local term gives a positive summand. It has nonzero indices only on that term's support. Indeed, an exterior creation or annihilation operator commutes with the even local term, which kills $P$ on either side. The norm of this summand is at most $\|\Phi_x\|$ by the CAR. Bounded overlap therefore gives finite range, uniformly bounded entries, row sums and operator norm. This step uses exact frustration freeness.

Adding a particle in $F$ gives zero, and adding in $Z$ stays in $P$. Adding in $E$ goes to $1-P$ with squared norm $\|v\|^2$ on each unit ground vector for $v\in E$. Removing a particle gives the exchanged statement. Thus, writing $e,f,z$ for the respective projections,
$$
 A_+=e A_+ e\ge\gamma e,\qquad A_-=f A_- f\ge\gamma f,\qquad A_+ A_-=0.
 \tag{1}
$$
For the convention $C_{ij}=\omega(c_j^*c_i)$ the one-body density of $\omega$ is
$$
 C=f+\tfrac12 z=\tfrac12(f+1-e).
 \tag{2}
$$
This follows by tracing over the occupation basis of $Z$. In particular we have not picked a ground vector. For $H=\mathrm{const}+d\Gamma(h)$ the two forms give the positive and negative parts of $h$ (both taken positive), by the eigenmode calculation. Put $h_0=A_+-A_-$. Its three spectral clusters are separated at zero flux.

## 3. Auxiliary twists, locality and curvature

We specify seams that will also evaluate the disk pump. Use coordinates divided by $L$ with values near the crossing written in $(-1/2,1/2)^2$. Let $p=(0,-\sqrt3/8)$. Near $p$ the inside indicators of the left and right disks, respectively, are the indicators of
$$
 x\le u(y)=-1/8+\sqrt{1/16-y^2},\qquad
 y\ge v(x)=-\sqrt{1/16-(x-1/8)^2}.
$$
Use the same boundary tie convention as the disks. Extend $u,v$ to Lipschitz periodic functions as follows. For a small fixed $\delta$ (say $1/200$), clip the argument to within $\delta$ of its value at $p$, then return the argument continuously and linearly to its central value between distances $2\delta$ and $3\delta$ and keep it there beyond. Use signed circular distance for the argument. The two graphs meet just at $p$. Indeed $v$ varies by less than $0.7\delta$ since $|v'|<0.7$ on the clipped interval, and $u$ there is increasing in its own argument near $p_y$. For a putative intersection, $x>0$ gives $v(x)\le p_y$ and hence $u(v(x))\le0$, and $x<0$ gives the reverse contradiction. The ties at lattice points do not affect separation outside any fixed neighborhood of $p$.

On the universal cover take the two integer step functions
$$
 s_1(x,y)=-\lceil x-u(y)\rceil,\qquad s_2(x,y)=\lfloor y-v(x)\rfloor
$$
for closed disks (change the step value at equality for open disks). Near $p$ they equal the disk indicators up to constants. Their increments under unit translations are $(-1,0)$ and $(0,1)$, respectively, in vector notation for $s=(s_1,s_2)$. For a short matrix entry from $j$ to $i$ take $d_{ij}=s(i)-s(j)$ using nearby lifts and multiply it by $\exp(i\theta\cdot d_{ij})$, $\theta\in[0,2\pi]^2$. Orbitals or column labels at the same center use the same lifts. These differences are independent of simultaneous integer translations and add along paths inside a contractible small box. They are uniformly bounded on short links. Applied to any fixed number of bounded-range factors, twisting preserves products for large $L$, since all paths between those endpoints have the same lifted displacement. In particular $A_+(\theta)A_-(\theta)=0$ exactly. Each local positive summand is conjugated by diagonal phases. Each twisted local entry is a Laurent polynomial in $e^{i\theta_1},e^{i\theta_2}$.

Let $b(x,y)=(-x,y)$. The vector $s-b$ is periodic. For example, the conjugating diagonal entries from seam to spread are $\exp(-i\theta\cdot(s-b))$. Removing the diagonal phases from $s-b$ on target and source gives the spread gauge, with phase differences from $b$ on nearby lifts. For a bounded-range matrix as above the spread version differs from the untwisted matrix by $O(L^{-1})$ in norm, and both angular derivatives are $O(L^{-1})$, by absolute row and column sums. Hence $h_0(\theta)$ has three uniformly separated **clusters** of fixed sizes. Write $e(\theta),f(\theta),z(\theta)$ for the high positive, high negative and central projections, using cuts at $\pm\gamma/2$. Tiny nonzero eigenvalues can occur centrally. Positivity and the zero product show that $e(\theta), f(\theta)$ are precisely the high projections of $A_+(\theta), A_-(\theta)$. This argument says nothing about an exact ground gap at other twists.

For any such seam-gauge projection $W$ define
$$
 \mathcal F_W=-i\,\mathrm{tr}\, W[\partial_1 W,\partial_2 W],\qquad
 n(W)=\frac{1}{2\pi}\int_{[0,2\pi]^2}\mathcal F_W\,d^2\theta .
 \tag{3}
$$
Lowercase trace is the ordinary one-particle trace. We record the needed elementary bundle facts. In an orthonormal frame $V$ of $W$ the curvature form equals $-i\,d\,\mathrm{tr}(V^*dV)$ by expanding $W=VV^*$ and using trace cyclicity. This is also the curvature of the determinant line. A change of frame by a unitary $g$ shifts the connection by $-i\,d\log\det g$. In particular $n$ is integral. To see this, take a smooth frame on the square (parallel transport along the first axis and then the second by the skew generator $[\partial W,W]$). Opposite-edge frames differ by unitaries. Stokes' theorem gives the difference of the two determinant phase increments divided by $2\pi$, an integer by consistency at the four corners. A nowhere-zero determinant section gives $n=0$ by normalization and Stokes. Direct orthogonal sums add $n$ by concatenating frames, and isomorphic bundles have the same $n$ by using a fiberwise polar isometry and identical transition functions.

The spread change of gauge has the same curvature **integral**. Indeed the connection changes by the trace of $-iW U^*dU$ for the diagonal $U$ implementing the change from seam to spread. This one-form is periodic since $U^*dU$ is constant and $W$ is periodic. Thus its exterior derivative integrates to zero even though $U$ need not be periodic. In the spread gauge, the spectral contour formula and its derivative give $\|\partial_j W_{\rm spread}\|=O(1/L)$ for each isolated cluster, by the uniform distance of the contours to the spectra. Consequently
$$
 |n(W)|\le C_0\,\operatorname{rank}(W)/L^2,\qquad n(z)=0
 \tag{4}
$$
for sufficiently large $L$, by integrality. Also $n(e)+n(f)=0$. The same estimate applies to clusters on an auxiliary column space with the same locality bounds.

## 4. The two disks measure the twist curvature

Here we give the local comparison explicitly. In particular this step does not invoke an equality between a single realization and a disorder average.

**Local expansions.** For each $W$ among $e,f,z$, replace the spectral projection by a polynomial in $h_0(\theta)$ of degree at most $\lfloor\sqrt L\rfloor$. The errors in norm and first angular derivatives are $O(L^{-\infty})$. Indeed choose a fixed smooth function equal to the desired values on neighborhoods of the clusters. Scale the matrix to spectrum in $[-1,1]$ and expand the function at $\cos t$ in a cosine series. Its coefficients decay faster than any power by integration by parts. The degree-$j$ Chebyshev polynomial is bounded by one and its derivative by $j^2$ on that interval. In an eigenbasis the matrix derivative multiplies each entry of the perturbation by a divided difference, including the ordinary derivative at coincident eigenvalues (first for monomials, then by summation). The resulting Hilbert–Schmidt bound costs at most a polynomial in $L$, also in seam gauge. This proves the estimates. All subsequent traces, sums and second quantizations cost at most polynomial factors in the errors. For the many-body trace we always use the normalized state.

The polynomials have propagation $O(\sqrt L)$. Every entry of a polynomial is its zero-flux value times the single phase with the short displacement $d_{ij}$, because paths in its expansion have length $O(\sqrt L)$ in lattice units. Differentiation multiplies this by $i d_{ij,a}$ in direction $a$. Writing $W_{\mathrm{pol}}$ for the approximant, a differentiated entry at general $\theta$ is
$$
 (\partial_a W_{\mathrm{pol}}(\theta))_{ij}
 =i d_{ij,a} e^{i\theta\cdot d_{ij}} (W_{\mathrm{pol}}(0))_{ij}.
$$
In each term of the trace of three polynomial factors the short triangle has a common lift, so $d_{ij}+d_{jk}+d_{ki}=0$. The three exponentials multiply to one, leaving the same differentiated trace as at zero. This cancellation applies to the trace, while individual entries keep their phases. Restoring the approximation errors gives, uniformly in $\theta$,
$$
 \mathcal F_W(\theta)\simeq \mathcal F_W(0)\simeq n(W)/(2\pi).
 \tag{5}
$$
A differentiated entry lies near its seam. The two derivative factors can meet in such a triangle only near $p$, by the graph construction. **At $\theta=0$**, each derivative there equals $i[a,W(0)]$ or $i[b_0,W(0)]$ on the relevant entries up to the same errors, where $a,b_0$ are the diagonal indicators of the actual two disks $A,B$. This is the angle used for the disk comparison. Below, commutators with indicators use the untwisted projections unless an angle is displayed.

**Admissible strings.** Denote the problem's quasi-adiabatic strings by $K_A,K_B$. We use [Zhang, Levin and Bachmann (ZLB), Fig. 2 and Eqs. (8)–(11)](https://arxiv.org/pdf/2107.10316). In particular $[K_A-Q_A,P]=0$ and likewise for $B$, with $Q_A=d\Gamma(a)$ and $Q_B=d\Gamma(b_0)$. We need only approximations by even local summands in narrow boundary strips, split by the heights of their centers.

Let a frequency $\lambda$ mean the row energy minus the column energy. On ground-to-excited and excited-to-ground entries, $i[H,Q_A]$ equals $i\lambda$ times the corresponding entry of $Q_A$. The quasi-adiabatic multiplier is $1/(i\lambda)$ for $|\lambda|\ge\gamma$, smoothly continued through the gap. This gives the stated off-diagonal identity, with both orientations, including when the kernel is degenerate. The input is a sum of charge-conserving local commutators at the boundary. The rapidly decaying time tails and finite-range Lieb–Robinson estimate permit truncation to arbitrarily small fixed fractional strips with superpolynomial accuracy, as in [Qian, Section 3](https://github.com/QingyunQian/OpenProblemHunter/blob/3527f6871731ce2d377f699ceb2e0c9717dbd003/problems/mathematical-physics/PC-091541-virtual-charges-hall-pump/submission/solution.md).

Concretely one can evolve each term with the Hamiltonian restricted to a ball of radius $\epsilon L$ about it. Up to time $c\epsilon L$ the error is polynomial times exponentially small by the commutator estimate and Duhamel's formula, and beyond this time use the filter tail. The usual iterated commutator estimate applies here because disjoint even terms commute, with each interaction meeting only boundedly many others (see also [Nachtergaele and Sims](https://arxiv.org/abs/math-ph/0506030) for locality background). These arguments also apply after a fixed number of local circuit layers.

At zero twist define the one-particle operators
$$
 k_A=a-\sum_{w=e,f,z}waw,\qquad k_B=b_0-\sum_{w=e,f,z}wb_0w.
 \tag{6}
$$
Then $[k_A,w]=[a,w]$ and $[k_B,w]=[b_0,w]$. Second quantizing the subtracted block-diagonal part preserves the entire ground space and its orthogonal complement. Thus $D_A=d\Gamma(k_A)$ has $[D_A-Q_A,P]=0$, and similarly for $D_B$. To see the boundary support, write $k_A=\sum_w w[w,a]$, use the local polynomials above, and hermitize the approximation. Each pair of indices in a nonzero entry is within $O(\sqrt L)$ of the boundary and of one another. Split the hoppings by midpoint height using nearby lifts, with superscripts $-,+$ for lower and upper. The $O(L^{-\infty})$ remainder can always be dropped. This construction requires no locality of $P$.

For any $X$, $\omega([X,Y])=0$ if $[Y,P]=0$. Also the lower semicircle of either disk stays a positive fraction of $L$ from the upper semicircle of the other, including on the torus. Thus the full-boundary substitution gives
$$
\begin{aligned}
 i\nu_L&=\omega([K_A^-,Q_B])
 =\omega([K_A^-,D_B])\simeq\omega([K_A^-,D_B^-])\\
 &\simeq\omega([K_A,D_B^-])
 =\omega([D_A,D_B^-])\simeq\omega([D_A^-,D_B^-])\\
 &=\mathrm{tr}\, C[k_A^-,k_B^-].
\end{aligned}
\tag{7}
$$
Here the exact equalities with full strings may equivalently be read up to the truncation errors. The last line uses the CAR commutator identity and (2). This is the step where working with the normalized trace on **all** ground states matters.

**Matching the crossing.** For any projection $W$ and matrices $X,Y$, block multiplication gives
$$
 \mathrm{tr}\,W[X,Y]=-\mathrm{tr}\,W[[X,W],[Y,W]].
$$
Apply this at $\theta=0$ to the untwisted projection with $X=k_A^-$ and $Y=k_B^-$. After polynomial localization the trace on the right sees only a shrinking neighborhood in scaled coordinates of the lower crossing, since it contains factors near both lower boundaries. There the upper pieces are absent, so the two inner commutators can be replaced entrywise by $[a,W]$ and $[b_0,W]$ by (6). More explicitly, all paths in the expanded products have length at most a fixed multiple of $\sqrt L$, and outside any fixed small neighborhood of $p$ those two lower supports are macroscopically separated. The twist trace **at zero** has the same restriction. At $\theta=0$ the differentiated entries there are $i$ times these same commutators, up to $O(L^{-\infty})$ errors. The two factors of $i$ account for the minus sign. This proves
$$
 -i\,\mathrm{tr}\,W[k_A^-,k_B^-]\simeq\mathcal F_W(0)
$$
for $W=e,f$ (also for $z$). Combining (2), (4), (5) and (7), using zero trace of a commutator, gives
$$
 \boxed{\displaystyle
 \nu_L=\frac{n(f)-n(e)}{4\pi}+O(L^{-\infty})=\frac{n(f)}{2\pi}+O(L^{-\infty}).}
 \tag{8}
$$
The seam orientations in Section 3 fix the sign in (8). The relation of the physical pump to curvature is asymptotic. Even when the integer $n(f)$ vanishes for all sufficiently large $L$, no exact finite-size cancellation of $\nu_L$ is asserted.

## 5. Counting the possible rank increases

Write $r_\pm=\operatorname{rank}A_\pm(0)$ and $R_\pm$ for the largest sizes of minors of $A_\pm(\theta)$ which are nonzero Laurent polynomials (zero if there are none). This is a finite algebraic test on the untwisted coefficients. A Laurent polynomial vanishing on an open real angle rectangle vanishes identically by applying the univariate identity twice. Thus the two ranks simultaneously take their maxima on a dense open set. The twisted zero product bounds the sum of these two generic ranks by the dimension of the one-particle space. Subtracting the untwisted ranks gives
$$
 (R_+-r_+)+(R_--r_-)\le m.
 \tag{9}
$$
Both differences are nonnegative. At **every** angle each rank is at least its untwisted rank by the high clusters of Section 3.

The algebraic test of case 3 is that **at least one difference is zero**. For $m\le1$ this is forced. That sign then has constant rank everywhere, and its image is the corresponding high bundle. The other sign may acquire extra rank.

Here is the elementary determinant argument. For a constant rank $r>0$ Laurent matrix on the real torus, its $r$-th exterior power has rank one there. All $2\times 2$ minors of this exterior power vanish as Laurent polynomials, so the columns are proportional over the fraction field. Pick a nonzero column and divide by the greatest common divisor of its entries in $\mathbb C[X^{\pm1},Y^{\pm1}]$, a unique factorization domain by localization of the polynomial ring. The resulting primitive column $u$ generates every column over this ring since a reduced denominator multiplying $u$ would have to divide every component. At any real angle $u$ cannot vanish, since some column is nonzero there. It gives a nowhere-zero section of the determinant of the image. Rank zero is immediate. Thus the high bundle of this sign has zero Chern number. Equation (4) transfers vanishing to the opposite sign, and (8) proves the assertion.

This uses no lower bound on a lifted central eigenvalue. With $m\ge2$, assuming one sign must retain rank would be invalid.

## 6. A separate test using local generators

Take the $T$ of case 2 for $F$, the other choice being symmetric. Twist its rectangular entries with the same rule. At zero flux $A_+T=0$. While this identity persists, we need a sharper comparison to the **high** bundle than it alone would give. Let $W_T$ project onto the high spectrum of $T(\theta)T(\theta)^*$ above half the squared singular-value bound. Similarly let $V_T$ project onto the high spectrum of $T(\theta)^*T(\theta)$ on the column space. The spread estimate gives uniform cluster separation and fixed high ranks. In the common spread gauge $W_T$ and $f(\theta)$ are both $O(L^{-1})$ from $f(0)$ by the contour formula. Hence they are less than one apart also in seam gauge. Projection from one range onto the other is an isomorphism, since it is injective at equal rank and periodic. The matrix $T(\theta)$ itself maps $V_T$ isomorphically onto $W_T$ by singular value decomposition. Consequently
$$
 n(f)=n(W_T)=n(V_T)=-n(1-V_T)=0 .
$$
The last equality uses (4) on the column space with $\operatorname{rank}(1-V_T)=k-\operatorname{rank}T=o(L^2)$. This proves case 2 by (8). The required conditioning concerns only the nonzero singular values at zero twist. A bounded-range spanning matrix with arbitrarily small nonzero singular values would not justify the comparison. Likewise, choosing an independent sublist of a well-conditioned redundant family need not preserve its bound.

## 7. Local changes of the ground space

Here are details of the circuit extension. The proof of (7) with two different admissible strings also shows that the trace pump depends only on the ground projection among gapped local Hamiltonians under consideration. Indeed use a string for $B$ from either prescription, insert it in place of $Q_B$, restrict to its lower part, then exchange the full $A$ string. No ground-state clustering assumption is required.

Let a layer $U$ consist of disjoint even gates conserving the total number on each gate support, and put $\Delta_A=U^*Q_A U-Q_A$, similarly for $B$. These are sums over gates crossing the respective boundaries. If $D_A$ is an admissible string for $P$, then $U(D_A+\Delta_A)U^*$ is one for $UPU^*$, by conjugation. Use the inherited split of the old terms and split each gate correction by its center. Conjugation enlarges supports by a bounded amount. Comparing the two pumps after pulling back by $U$, the extra commutators before the factor $-i$ have expectation
$$
 \omega([D_A^-,\Delta_B]+[\Delta_A^-,Q_B+\Delta_B])
 \simeq \omega([Q_A,\Delta_B^-]+[\Delta_A^-,Q_B+\Delta_B]).
$$
For the first term use separation, enlarge to the full $D_A$ and use the trace substitution. The final expression vanishes gate by gate. Only a gate crossing both boundaries can contribute, and for a lower such gate the sum is the change in the commutator of the two restricted charges under the same conjugation. Both commute before and after it. Iterating proves invariance. If the initial projection has the splitting and comes from the given final Hamiltonian by inverse circuit conjugation, the conjugated Hamiltonian retains frustration freeness, the gap and uniform locality. Thus the initial step of the theorem is applicable as well.

## 8. Examples and separation tests

### A weighted difference with an unstable zero mode

For $L\ge4$ put a scalar degree of freedom on each vertex of a cycle, take $\rho=1/2$, and write $w_j=\rho^{\min(j,L-j)}$ for $0\le j<L$. Orient each edge from larger $w$ to smaller $w$, breaking a tie arbitrarily. The row of $D$ for $a\to b$ is
$$
 (Du)_{ab}=u_b-(w_b/w_a)u_a.
$$
The kernel is spanned by $w$. Delete one of the two edges leading to the minimum for even $L$, or the tie edge for odd $L$. On the two remaining arms $u_j-w_j u_0$ is obtained by summing the successive row errors with weights $1,\rho,\rho^2,\ldots$ back to the root. The triangle inequality for shifts in $\ell^2$ gives
$$
 \operatorname{dist}(u,\mathbb C w)\le \|u-wu_0\|\le 2\|Du\|.
$$
In particular the nonzero singular values are at least $1/2$. Twisting along the cycle makes the matrix invertible at any nontrivial holonomy, since transport around the cycle then disagrees with the starting value. In a gauge putting the phase on the deleted edge, $w$ gives an exponentially small residual there. This is an explicit failure of a uniform gap to **all positive** energies at other angles.

### Two dimensions, simultaneous rank increases

Let $N=L^2$, $X=D\otimes I_L$, $Y=I_L\otimes D$, with edge rows indexed by their underlying coordinate. On two orbitals per site set
$$
 T=\binom{X}{Y},\qquad S=(-Y\ \ X),\qquad A_+=TT^*,\qquad A_-=S^*S .
$$
Here $ST=0$. Both $T^*T=X^*X+Y^*Y$ and $SS^*=YY^*+XX^*$ are Kronecker sums with one-dimensional kernel and positive spectrum at least $1/4$. Thus $r_+=r_-=N-1$, $m=2$ and $\operatorname{rank}P=4$. For a column $t$ of $T$ use the term $c^*(t)c(t)$, and for a column $s$ of $S^*$ use $c(s)c^*(s)$. Group them by center. They are positive, local, uniformly bounded and number conserving. Filling $\operatorname{ran}S^*$ and emptying $\operatorname{ran}T$ minimizes all terms, with every filling of their joint orthogonal complement allowed. Diagonalizing gives a full Fock gap of at least $1/4$ since each excitation costs a sum of positive eigenvalues. The local particle terms can fail to commute. Neighboring columns sharing exactly one difference row have nonzero inner product and are not proportional, so their one-particle rank-one matrices do not commute.

Under twists one can use straight seams in place of the curved ones here, because step functions with the same increments differ by periodic functions and give diagonally equivalent matrices. In that gauge the separated variables use twisted one-dimensional differences. For nontrivial holonomy in even one direction both ranks increase to $N$, and the central energies can be exponentially small (use a twist in just one direction and the cycle bound above for $T^*T$). Case 1 and the algebraic test fail, but case 2 holds with excess one. One can break spatial regularity further by replacing $T,S$ by $GT,SG^{-1}$ for any site-diagonal collection of invertible complex two-by-two matrices $G$ with uniformly bounded norms and inverses. The zero product and the ranks persist. The singular-value bounds persist up to uniform factors by comparing $T^*G^*GT$ and $SG^{-1}(G^{-1})^*S^*$ with the original Gram matrices. No reality or translation assumption enters the theorem.

### An interacting obstruction to the virtual-charge criterion

The following witness distinguishes the two hypotheses. Put one $a$ orbital at every site. On a single horizontal periodic row use the positive number Hamiltonian with one-body matrix $D^*D$ and empty the other $a$ orbitals by on-site number penalties. At every site add orbitals $b,c$ with one particle in the mode $+=(b+c)/\sqrt2$ and the mode $-=(b-c)/\sqrt2$ empty, enforced by $(1-n_+)+n_-$. Use the same positive column construction for the row (columns of $D^*$). All terms conserve number, are bounded and have range at most one. The full gap is at least $1/4$ by the cycle estimate, and the two ground vectors are the product sea $\Omega$ and $c_a^*(w/\|w\|)\Omega$ on the row. The rank of the positive row matrix increases under a twist, so assuming stability of all zero modes would exclude even this example.

Apply the on-site unitary layer $\prod_j(-1)^{n_{a,j}n_{b,j}}$. It commutes with every site number. This introduces interactions by multiplying the $b,c$ hopping by $1-2n_a$. The noncommuting neighboring row penalties remain noncommuting. The gap and ground rank are unchanged. The second ground vector becomes a sum of orthogonal occupation determinants indexed by the row site $j$, each with its $a$ particle at $j$ and its local $+$ replaced by $-$. Two such determinants differ by more than one orbital substitution, so the one-body density is diagonal in this occupation basis with fractional occupations, for example $|w_j|^2/\|w\|^2$ in the $a$ modes. Hence this vector is not a Slater determinant. The normalized ground projection also cannot be a gauge-invariant Gaussian state. Its one-body density has more than one fractional eigenvalue, while a Gaussian state with $d$ such eigenvalues has rank $2^d$ by its independent occupations.

To test [PCR-15588, condition (1)](https://github.com/QingyunQian/OpenProblemHunter/blob/3527f6871731ce2d377f699ceb2e0c9717dbd003/problems/mathematical-physics/PC-091541-virtual-charges-hall-pump/submission/solution.md), undo the on-site layer. This preserves all site charges and supports. Even allowing the same criterion for fermions and arbitrary bounded blocking, summing it over a union $R$ of cells would give
$$
 (1-P)(Q_R-J_{\partial R})P=0
$$
with $J_{\partial R}$ in a bounded collar and conserving total number. Take $R$ to approximate a vertical half-torus so that the row has sites deep inside and deep outside. The ground sector with one extra particle is one-dimensional. Hence $Q_R-J_{\partial R}$ must act on the second vector by a scalar. Test against the bra with the sea unchanged and an $a$ particle at a distant row site $j$. The $J_{\partial R}$ contribution divided by the nonzero amplitude at $j$ is always $\langle\Omega,J_{\partial R}\Omega\rangle$, since the even collar operator commutes with the distant annihilation operator. The corresponding charge contribution is the sea charge of $R$ plus $\mathbf 1_R(j)$. These cannot give the same scalar inside and outside. This contradiction needs neither mutual commutativity of the insertions nor bounds on their norms. It uses exact amplitudes, however small. It rules out the exact criterion for the dressed witness, without ruling out approximate criteria or other proofs of vanishing.

## 9. Scope of the conclusion

A potential counterexample within the undressed splitting class would need both signs to gain rank at generic twists and would have to evade the local-generator test along any subsequence with pump bounded away from zero. Equation (9) alone permits simultaneous rank increase once $m\ge2$. The proof gives no reduction from an extensive excess of local generators to subextensive excess with the necessary conditioning. We have not proved milestone 1 in its full generality, nor inferred anything for arbitrary interacting degenerate ground spaces from a unique-ground-state result.
