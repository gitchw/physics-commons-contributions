# PC-4402 partial result: Dirichlet gaps survive generic zero-dimensional perforations

## Result

Let D be a bounded connected planar domain whose Dirichlet spectrum has a sequence of consecutive gaps
g_j = lambda_(n_j+1)(D) - lambda_nj(D) tending to infinity. Fix a positive logarithmic capacity c for which the class

X_c(D) = { compact K contained in D : cap_log(K) = c }

is nonempty. In the Hausdorff topology, a residual set of K in X_c(D) has all of the following properties.

1. K has Hausdorff dimension zero.
2. D minus K is connected.
3. Every ordered Dirichlet eigenvalue moves strictly upward, namely
   lambda_i(D minus K) > lambda_i(D) for every i.
4. Along a subsequence of the chosen n_j, both endpoint shifts are o(g_j). Hence
   [lambda_(n_j+1)(D minus K) - lambda_nj(D minus K)] / g_j tends to 1.

This is a partial result for PC-4402. It transfers any already-proved unbounded-gap sequence to a residual family of connected planar domains with a prescribed positive-capacity, totally thin interior obstacle. It does not prove the universal statement for every domain, does not provide a bounded-gap example, and does not cover Lipschitz Neumann conditions.

## Explicit parent domain

The unit equilateral triangle has Dirichlet eigenvalues of the form

lambda_(m,n) = (16 pi^2 / 27) (m^2 + n^2 - m n)

with the standard congruence and nondegeneracy restrictions on the integer pair. The exact formula is recorded in Section 3.5 of the survey cited in sources.md.

The quadratic form Q(m,n) = m^2+n^2-mn has arbitrarily long gaps. For the first K primes p_j congruent to 2 modulo 3, choose N by the Chinese remainder theorem so that

N + j = p_j modulo p_j^2,  j=1,...,K.

If p is congruent to 2 modulo 3 and p divides Q(x,y), then p divides both x and y. Thus p^2 divides Q(x,y). Therefore none of N+1,...,N+K is represented by Q. The restricted Dirichlet spectrum has no values in this integer interval either. Since K is arbitrary, the unit equilateral triangle supplies a Dirichlet parent with unbounded consecutive gaps. The theorem therefore gives, for every 0<c<1/(2 sqrt(3)), a residual family of connected domains T minus K with this inherited relative-gap property.

The CRT argument is only qualitative. The stronger logarithmic constants in the arithmetic literature are not needed for the transfer theorem.

## A deterministic thin-obstacle extension

The additional file thin-sets.md proves a separate statement. If a parent domain has at most C Y / sqrt(log Y) distinct eigenvalues below Y, then a compact obstacle with disk-covering number M_K(r) satisfies

G_(D minus K)(X) >= c_D sqrt(log X) / (1 + M_K(X^-2)/log X)

for all large X, where G is the longest interval in [X,2X] missing from the perforated Dirichlet spectrum. Thus obstacles with M_K(r)=o((log(1/r))^(3/2)) force unbounded gaps in every high-energy shell. A binary Cantor set with level lengths exp(-A 2^(j/beta)) and 1<beta<3/2 is an explicit positive-capacity example.

The same estimate plus continuity under an affine stretch gives a residual set of irrational aspect ratios for a fixed thin obstacle in a square. This is a category statement. It is not an almost-everywhere theorem and does not specify an algebraic irrational aspect ratio.
## Proof outline

The complete proofs are in proof.md and thin-sets.md.

- Logarithmic energy and upper semicontinuity make X_c(D) a Baire space.
- A finite grid of exponentially small disks approximates any prescribed K while retaining capacity exactly c. Logarithmic cutoffs around the disks have total Dirichlet energy at most 2 pi/a plus o(1) on every fixed finite-dimensional parent eigenspace.
- Given a late parent gap, choose the finite spectral prefix first and then refine the grid. The min-max principle bounds all shifts in that prefix by an arbitrarily chosen tolerance b_j tending to infinity. A countable Baire intersection gives infinitely many late gaps with endpoint shifts o(g_j).
- A second countable intersection excludes a minimizing measure from vanishing on any parent eigenspace. A finite-energy measure is a continuous functional on H_0^1(D). This forces every ordered eigenvalue to move strictly under removal of K.
- The dimension-zero and connectedness assertions follow from disk covers with exponentially small radii and a radial-projection argument.

No Weyl mean-spacing argument is used as an individual gap proof.

## Reproduction

No numerical experiment is needed. Review the source-fixed proof and comparison files with

    python -B -c "from pathlib import Path; print(Path('proof.md').read_text())"
    python -B -c "from pathlib import Path; print(Path('sources.md').read_text())"

All displayed constants and inequalities are symbolic. CPU and GPU are not needed.

## Scope and limitations

The theorem assumes an unbounded-gap parent sequence. The equilateral-triangle example verifies this for Dirichlet by the displayed quadratic form and CRT argument. It does not assert that every smooth, convex, simply connected, or generic planar domain has unbounded gaps. It also does not treat Neumann perforations.
