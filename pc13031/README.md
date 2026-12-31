# PC-13031 | Fixed points determine a general map when 2 ≤ d ≤ N

**Partial result, for expert review.** For each pair 2 ≤ d ≤ N, a nonempty Zariski open subset of the full complex moduli space of degree-d endomorphisms of projective N-space has singleton fibers against **all** classes of that degree. The data needed are the unordered list of characteristic polynomials of the derivatives at the fixed points, with multiplicities. This implies the claim for equality at every period in this range. The case d > N remains open here. For example, at N = 2, d = 3 the normalized differential would need rank 15 for this method, but it has only 13 output coordinates.

[The proof](proof.md) recovers the values of all degree-(d−1) forms on normalized fixed lifts by comparing tangent directions in the spectral image. A separate argument with low-rank quadrics recovers projective coordinates. The comparison map need not satisfy the general-position assumptions imposed on the first map. The result does not classify exceptional fibers or give an effective equation for the open set.

## Verification

Use Python 3.9 or newer with the standard library. From this directory run

~~~sh
python -B -I check.py
~~~

Compare stdout with [check_output.txt](check_output.txt). The [script](check.py) is single-threaded and uses no files or network services as inputs. The only computational step in the proof is the rank lower bound in §5 for (N,d) = (3,3). A specified minor is 13 modulo 1009. The script checks it by integer elimination and also computes the rank in two coordinate descriptions. All other parameter pairs in the theorem have a symbolic proof.

The additional examples test the quadratic rank, the character calculation and monomial counts. The symmetric cubic in four variables falls short by two ranks in the character test. This is why §5 uses a different example. Two power maps illustrate why trace normalization and the low-rank relation lemma require open conditions. These checks cannot certify the whole proof. The problem has no official checking program.

## Sources and scope

- [Physics Commons PC-13031](https://openrsi.foundation/openrsi-physics/commons/p/PC-013031/) gives the statement and expert-review designation.
- [Ji and Xie](https://arxiv.org/pdf/2309.15382) prove generic injectivity on the projective line and discuss higher dimension. [Xie, §5.4.4](https://arxiv.org/pdf/2511.12111) separates the two higher-dimensional rigidity questions.
- [Gauthier, Taflin and Vigny, Corollary 2.4](https://arxiv.org/pdf/2305.02246) give generic finiteness in their marked-cycle setup. [Hutz, Theorem 2.4](https://arxiv.org/pdf/1908.03184) discusses invariants of the multiplier matrices. Neither finiteness nor regularity supplies a singleton fiber.
- [Guillot and Ramírez, Theorem 1.4](https://arxiv.org/pdf/1902.04433) treat the invariant-line family of quadratic plane maps. Their discussion of Problem 1.3 reports a generic ambiguity of at most 240 in the unrestricted quadratic plane problem. Our theorem gives one class there. Here the open set is in the full moduli space. No invariant line is required.
- [Komatsudani-Quispe, §2](https://www.journalofsingularities.com/volume20/komatsudani-quispe.pdf) studies the Baum–Bott rank. Theorem 2.15 treats degree two in even projective dimension. The paper also reports earlier rank results in projective dimension three for small degrees. We give our own rank argument and certificate. The new global step uses radial deformations and recovers coordinates from the tangent space to the spectral image.
- [Mermin and Peeva, Hilbert functions and lex ideals](https://pi.math.cornell.edu/~mermin/papers/Hilbert_functions_and_lex_ideals.pdf), Lemma 2.7 and Theorems 2.18 and 2.20, provide the monomial growth bounds used in §§6–7. The proof specifies the rings and degrees.
- For comparison, [Zhang](https://arxiv.org/abs/2609.07383) studies periods one and two for rational maps on the line. The December [Ji–Xie preprint on DAO](https://arxiv.org/abs/2612.28537) treats split maps on products of projective lines in its main application. We do not invoke its theorems.
- [Krasnov and Tkachev, §4](https://arxiv.org/pdf/1801.00617) discuss idempotents and Euler–Jacobi identities relevant to the preliminary plane calculation only.

See the [work log](log.md) for the public-source search, neighboring results, failed checks and replay information.
