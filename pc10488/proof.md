# Exact mutually unbiased measurements in twice a square

[Physics Commons PC-10488](https://openrsi.foundation/openrsi-physics/commons/p/PC-010488/) asks whether for **every** fixed m, **every** sufficiently large positive integer d admits m pairwise mutually unbiased orthonormal bases in complex dimension d. Write N(d) for the unrestricted maximum. Throughout, the squared magnitude of every cross-basis overlap must equal 1/d.

## 1. Results and scope

In dimension 2n², let C(n) be the largest size of such a family for which each measurement can be grouped into n outcomes of rank 2n so that **all the grouped projections commute**, across all measurements. Grouping sums the rank-one projections in each group. Simultaneous diagonalization gives one coordinate system in which each basis is a union of bases of n coordinate blocks of size 2n. Different measurements may use different partitions. This description is equivalent to the commuting condition. In particular C(n) ≤ N(2n²).

**Theorem.**

1. For each fixed m, all sufficiently large n for which a real Hadamard matrix of order 2n exists satisfy C(n) ≥ m. Consequently N(h²/2) tends to infinity through **all** growing real Hadamard orders h. No difference matrix is required.
2. For every fixed m and X tending to infinity,

   `#{1 ≤ t ≤ X : C(2t) < m} = O_m(X / √(log log X)).`

   This uses the prime-set lemma in Farrell [F]. Hence N(8t²) ≥ m for almost every **parameter** t, including almost every odd t. The estimate also holds with C(2t) replaced by N(8t²). For odd t > 1 the least full prime-power factor of 8t² is exactly 8.
3. For **every odd n**, C(n) = 3, even with arbitrary complex unitaries inside the blocks. Thus four bases in this dimension would have to leave this class.

The claims do not decide uniform divergence in unrestricted dimension. In particular, (2) allows exceptions even within its sequence, and (3) gives no upper bound on unrestricted families. For an odd prime p, the dimension 2p is outside the twice-square sequence.

## 2. A design with two colours

Fix k ≥ 3. Make k disjoint parts, each with labels 0 through n−1. A row consists of one label aᵢ and one bit bᵢ at each position i. The simultaneous complement of all bits makes no difference, so use b₁ = 0 as representative. At each pair i < j the row uses the edge between the two selected labels in colour bᵢ XOR bⱼ.

**Lemma.** For fixed k and every sufficiently large even n there is a set of rows covering each possible edge in each of the two colours exactly once. There are 2n² rows. For odd n this requirement is impossible.

For the necessity, consider any three positions. Each row uses an even number of edges of colour 1 on that triangle. The required total is 3n². The row count follows by fixing just one pair of positions.

### 2.1 The integer condition

Here and below all edge coordinates distinguish their two positions. Denote by R(a,S) the incidence vector of a row with label tuple a and ones at positions S, complementing if necessary. Let e(i,j,u,v,c) denote the unit coordinate of the edge at positions i < j, labels u,v and colour c. It suffices first to put the target vector with every coordinate 1 in the integer span of the rows. Negative coefficients are permitted at this step.

Start with the vector having 2 at each colour-0 edge and 0 elsewhere. For a position i let δᵢ(u) denote a formal point mass at u, and let

`Bᵢ = n δᵢ(0),     Dᵢ = Σᵤ δᵢ(u) − Bᵢ.`

Take the product of the k factors Bᵢ + Dᵢ, retaining only terms with at most two D factors. Divide by n^(k−2). The result is an integer weighting of label tuples because every retained term has at least k−2 factors of n. On projecting to any two positions by summing over the others, every discarded term vanishes because each D has total zero. The full product assigns unit mass to each tuple, so the divided projection has value 1 on each ordered label pair. Double these weights and use only empty S to obtain the stated starting vector.

Write Δ(i,j,u,v) = e(i,j,u,v,1) − e(i,j,u,v,0). Put

`Lᵢ(a) = R(a,{i}) − R(a,∅).`

This changes exactly the edges incident with position i in that tuple. For any tuple a with aᵢ = u and aⱼ = v,

`R(a,{i}) + R(a,{j}) − R(a,{i,j}) − R(a,∅) = 2Δ(i,j,u,v).`

Indeed, changes on all other edges cancel. To obtain a unit change on an entire label row, keep aᵢ = u, set aⱼ = v and all other labels to zero, and call the tuple a(v). Then

`Σᵥ [Lᵢ(a(v)) − Lᵢ(a(0))] = Σᵥ Δ(i,j,u,v) − n Δ(i,j,u,0).`

All terms away from the pair i,j cancel. Since n is even the double-change identity supplies the missing n Δ(i,j,u,0). Summing the resulting label rows over u and all i < j changes the starting vector into the target.

### 2.2 From integer weights to an exact decomposition

We use Peter Keevash [K], Theorem 4.18, with the definitions in §§4.2–4.6. We spell out the specialization because a fractional decomposition alone would not produce the measurements.

- **Complex and permitted pieces.** Use q = k, r = 2, D = 2, with trivial permutation group Σ. The host has M = kn vertices and its labelled complex Φ consists of every partial choice of one vertex in its prescribed part for each position in a subset of [k]. It is closed under restriction and Σ-adapted. For each of the 2^(k−1) distinct bit patterns b modulo complement take a separately tagged copy of the complex of restrictions of the identity on [k]. Explicitly, the copy has vertices (b,i) and its unique map on each position subset sends i to (b,i). These are the required copies of Σ≤. On a pair of positions assign γ the appropriate standard unit vector of the two colour coordinates. Embedding a tagged copy gives exactly R(a,S). The target G has vector (1,1) at every labelled pair.
- **Atoms and lattice.** Orbits are singletons. The distinct local atoms at each labelled pair are the two standard unit vectors, hence linearly independent. This is the elementary condition. Both types occur and have target coefficient 1. Section 2.1 gives G in the integer lattice generated by the embeddings.
- **Regularity.** Every embedding is permitted since its local units occur in G. Each edge of a specified colour belongs to 2^(k−2) n^(k−2) embeddings. Use the reciprocal of this count as the common weight. This gives total weight exactly 1 at each type of each labelled pair. The weight is (k/2)^(k−2) times M^(2−k), within the required interval from ω M^(2−k) to M^(2−k)/ω for any sufficiently small fixed ω > 0.
- **Extensions.** Let H be the fixed extension rank called h in [K]. In a rank-H extension there are at most H vertices of each position, hence at most kH vertices altogether. Given a valid embedded part, greedily embed each new vertex in its prescribed part, avoiding previous images. Every additional edge constraint for a fixed tagged copy is automatic since the target contains both colours. For n ≥ 2kH there are at least n/2 choices per new vertex. With v new vertices there are at least (M/(2k))^v ≥ (2k)^(−kH) M^v extensions, including the case v = 0.
- **Parameters.** First fix k. Choose a constant ω small enough for both preceding bounds and strictly below the positive ω₀ of Theorem 4.18. Choose the regularity tolerance c equal to the theorem’s positive upper bound for that ω. The error here is zero. Then take n large enough for M to exceed the theorem's threshold, M^(−δ) < ω for its fixed δ > 0, and the extension bound above.

The theorem now gives a decomposition with coefficients zero or one. Reading off its embedded rows proves the lemma. The proof gives no useful numerical onset for this asymptotic conclusion.

## 3. From rows to exact bases

Set k = max(3,m). For order 2n > 2 a real Hadamard requires n even. To see this, normalize its first row to all plus signs. The next row divides the columns into two equal halves, and orthogonality to both rows forces the third row to balance on each half.

Use the lemma and index the coordinates of complex dimension 2n² by its rows x. The block for measurement i and outcome label u consists of rows with aᵢ(x) = u. It contains 2n rows, by pairing i with any other position and counting the n opposite labels and both colours. Within this block assign its coordinates bijectively to rows of the real Hadamard matrix H of order 2n (entries ±1 and HHᵀ = 2nI), in any order. Write ρ(x) for this local row index and write ι for the imaginary unit. For each column c use a vector that vanishes off the block. Its entries on the block are

`ι^(bᵢ(x)) H[ρ(x),c] / √(2n).`

The row phases preserve orthonormality, and the n blocks are disjoint, giving a full basis. The grouped projections are coordinate projections. Two blocks from distinct measurements intersect in exactly two coordinates, one in each colour. Their contribution to the vector inner product at colour 0 is ±1/(2n), and at colour 1 it is ±ι/(2n), since all Hadamard entries are real signs. The squared modulus is exactly 2/(2n)² = 1/(2n²), independently of the two column choices. This proves part 1.

An infinite example independent of [F] uses the Paley orders h = 3^(2j+1) + 1. For nonnegative integers j the prime power is 3 modulo 8, hence 3 modulo 4 as required in [CT]. Thus h has 2-adic valuation two and h²/2 has 2-adic valuation three, keeping the tensor lower bound bounded.

## 4. Frequency among dimensions 8t²

The square-dimension construction of Wocjan and Beth [WB, Theorem 3 and Corollary 5] supplies k bases in dimension s² for every sufficiently large s, grouped into s commuting coordinate blocks of size s. For clarity, this weaker asymptotic version also follows directly from §2. Use just one colour and one pattern, with target 1 at every pair. Use the starting integer weighting before doubling, and fractional weight 1/n^(k−2) on each tuple. There is one atom at each edge, and the extension argument is unchanged. With n = s the resulting s² rows give blocks meeting once, and the normalized s by s Fourier matrix on each block gives squared overlap 1/s².

Tensor corresponding bases in two families of size k. Cross probabilities multiply, as in [KR, Lemma 3], and products of the commuting grouped projections commute. Thus if p is sufficiently large with a real Hadamard of order 4p, and s is sufficiently large, then C(2ps) ≥ k. Indeed, the factors have dimensions 8p² and s², giving 2ps blocks of size 4ps. Coprimality is unnecessary.

For the frequency estimate we use only [F, Lemma 3.9] as an external number-theoretic input. For sufficiently large X let D be the least power of two at least √(log log X). Take the primes p congruent to 1 modulo D in

`exp(4 (log X)^(9/10)) ≤ p ≤ X^(1/10).`

The cited lemma gives real Hadamards of order 4p for **each** such p and a reciprocal sum S asymptotic to (log log X)/(10 φ(D)), where φ is Euler's totient. Since D is between √(log log X) and twice that quantity and φ(D) = D/2 for large X, S has order √(log log X). This citation is to a recent preprint. Its prime-set lemma uses the dyadic order estimate and primes in progressions. The stronger almost-all Hadamard order theorems of that paper are unnecessary here.

Take X integer without loss of generality. For t uniform on 1 through X let W count these primes dividing t and let L be the number of primes in the set. Counting multiples gives

`E W = S + O(L/X),`
`E W² = S + S² − Σₚ 1/p² + O(L²/X).`

For the second identity, distinct p and q divide together on exactly floor(X/(pq)) integers. Thus E[(W−S)²] ≤ S + O(L²/X), using S ≤ L. As L ≤ X^(1/10), the proportion with W = 0 is at most E[(W−S)²]/S² = O(1/S). For t ≥ √X with W > 0, choose any counted prime p and put s = t/p. The lower endpoint of the prime interval tends to infinity, and s ≥ X^(2/5). Thus both inputs exceed their respective fixed thresholds for all sufficiently large X. Discarding at most √X smaller integers proves part 2.

For p in these growing prime sets the direct result already gives C(2p) ≥ m eventually, while the prime-power tensor bound in dimension 8p² is only 9 for p > 7. Even the entire [CT] family of orders a(a−1) with 4 dividing a cannot occur as a divisor of 8p² for p > 7. Otherwise a−1 is p or p², so a is coprime to p and divides 8, an impossibility.

## 5. Sharp obstruction for odd n

Assume n is odd. We use only commuting grouped projections and exact pairwise unbiasedness. In the common coordinate system take any blocks P,Q from distinct bases, writing P,Q also for their projections. By summing squared overlaps,

`tr(PQ) = (2n)² / (2n²) = 2.`

Hence these coordinate blocks intersect in exactly two coordinates x,y. For each column of the first block, its squared norm on x,y is the sum of its squared overlaps with the 2n columns of the second block, namely 1/n. The same holds in reverse. Thus multiplying each restricted column by √n gives a unit vector in complex dimension two. Opposite families of these vectors have every squared overlap equal to n²/(2n²) = 1/2.

### 5.1 Geometry at a pair of coordinates

For a unit vector z in complex dimension two, use the nonzero traceless Hermitian matrix zz† − I/2, where † denotes adjoint. These matrices lie in a three-dimensional **real** inner product space under tr(AB). The inner product for z,w is |z†w|² − 1/2. For each side of the intersection take the real span of these matrices for all its restricted normalized columns. The two nonzero spans are orthogonal, so at least one has dimension one. Call that side a line at the pair. When three blocks from distinct bases share x,y their spans must all be lines. Four blocks cannot share x,y.

A row at x always means the row in the 2n by 2n unitary of its own block. Call it flat if all entry magnitudes are 1/√(2n). If the row is flat, the paired row at y is flat too by the column norm condition. All of this side's traceless matrices then have zero diagonal, a plane of real dimension two. In particular, when both sides have flat rows at x, both spans are lines in that plane.

### 5.2 A row with no zeros has at most one line partner

Fix the row u at x of one block, with no zero entries. Suppose its row v at y forms a line with it in the sense above. All normalized restricted columns have projectors of the form I/2 plus or minus a single matrix, since their traceless parts have equal norm. The two possible projectors add to I and represent orthogonal rays. Each occurs n times because the sum over all 2n normalized projectors is nI by row orthonormality.

If u is nonflat, the two distinct values of |u| identify the two sets of columns. On each set v is a constant multiple of u, since the corresponding ray is fixed and u has no zero. Thus v lies in the two-dimensional space spanned by the restrictions of u to the two sets, extended by zeros. Its perpendicularity to u fixes its ray. Two distinct rows of the unitary cannot both occupy it.

If u is flat, the ratios v/u are a common phase times a balanced sign sequence, since the two orthogonal rays each have equal coordinate magnitudes. Two different line partners would give two orthogonal balanced sign sequences of length 2n. Normalizing one sequence to plus on the first n entries and minus on the others by reordering, the second would have to sum to zero on each half. Odd n precludes this. This proves the asserted uniqueness in both cases.

### 5.3 Excluding four measurements

Suppose four measurements exist. Fix a coordinate x. For each measurement take the unique block containing x. Each pair of the four blocks shares x and one other coordinate, its partner for that pair.

**Case with a zero.** If some block row at x has a zero, the associated restricted column for every pairing of this block lies on the y axis in the two-coordinate space. Its traceless matrix spans the diagonal direction. Every other block must therefore have a flat row at x by orthogonality to that direction. Among these three flat rows each pair requires lines on both sides. Uniqueness of a line partner forces the same y for all three. Three nonzero orthogonal spans cannot fit in the zero-diagonal plane.

**Case without zeros.** Assign each of the six pairs to one endpoint which is a line at that pair. Some block is chosen twice. Its line partner is unique, so three blocks share x,y and all three use their unique line partner there. The fourth block cannot contain y. Thus in each of its three pairings the fourth block must supply the line. Its own unique partner would then occur in all four blocks, which is impossible in the three-dimensional traceless space.

For attainment use coordinates (u,v) modulo n, with the three partitions by u, by v and by u+v. Blocks from distinct partitions meet once. Put a normalized Fourier matrix of size n on each block. This gives three bases in dimension n² with squared cross overlaps 1/n². Tensor respectively with the qubit coordinate basis and the bases with columns (1,±1)/√2 and (1,±ι)/√2. Group by the original block, keeping both qubit outcomes. This gives the required commuting projections and three exact bases in dimension 2n². For n = 1 the auxiliary factor is just the one-dimensional space and the construction gives the qubit triple. This completes part 3.

## 6. Prior work and dependencies

- **[KR]** Klappenecker and Rötteler, [Constructions of Mutually Unbiased Bases](https://arxiv.org/pdf/quant-ph/0309120), §4, Lemma 3 and Problem 2. This is the all-dimensions question and the tensor comparison.
- **[WB]** Wocjan and Beth, [New Construction of Mutually Unbiased Bases in Square Dimensions](https://arxiv.org/pdf/quant-ph/0407081), Theorem 3 and Corollary 5. Their blocks meet in one coordinate. Section 4 uses that construction, with a derivation of the needed existence statement from [K].
- **[CT]** Cárdenes Wuttig and Tindall, [More mutually unbiased bases](https://arxiv.org/pdf/2609.40311v1), phased Fourier–Hadamard constructions, equation (15), Paley paragraph and example in dimension 648. Their general h(h−1) construction depends on the least full prime-power factor of h−1. The Paley example in §3 uses the same available real matrices in different dimensions.
- **[H]** Xiao Huang, [Physics Commons #4099, PC-259](https://github.com/OpenRSI-Foundation/physics-commons/issues/4099), [fixed proof, Theorem 1](https://github.com/xiaohuang-6/pc-259-mub-5832-dm-hadamard/blob/3257d0e0d825f08a394bc7237d74b4c6e72edc3b/proof.md). A real Hadamard and an abelian difference matrix with k rows of order h give k+1 bases in h²/2. That work and [CT] precede the two-term phase mechanism here. Our new step is to obtain arbitrarily many compatible partitions for every sufficiently large admissible h via a coloured design. We impose no abelian translation structure and give no improvement to the finite count in dimension 5832.
- **[K]** Peter Keevash, [Coloured and directed designs](https://arxiv.org/pdf/1807.05770v2), Theorem 4.18. This external decomposition theorem is used as stated. The specialization and the integer lattice certificate are in §2.
- **[F]** Patrick Farrell, [Hadamard orders after Young](https://hexagonmath.org/pdf/2612.09452v1), Lemma 3.9, p. 15. Only the frequency estimate and its prime-set application use this preprint. Its underlying analytic estimates are taken as cited results and have not been independently reproved here.

For comparison, [PC-10471 #10934](https://github.com/OpenRSI-Foundation/physics-commons/issues/10934), [fixed proof](https://github.com/QingyunQian/OpenProblemHunter/blob/339ab6f497c26c49f0a5c185fb611ecca65e00dc/problems/PC-010471/proof.md), treats specified two-block phase classes and isolation of certain triples. Section 5 instead assumes simultaneous commuting coarse measurements and permits arbitrary entries within each block. No result about a fourth basis in unrestricted dimension 2p is inferred.
