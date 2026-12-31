# PC-91425 · Invisible hull changes first occur at total degree 46

The [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/14106) asks for the minimum separation rank of a polynomial perturbation preserving the whole scalar Michell resistance curve. **The unrestricted rank remains between 5 and 9.** This partial result distinguishes the first total degree of invisibility from the degrees that can minimize rank.

* Without any cutoff, both separate degrees are at least **16**, and the total degree is at least eight greater than either one. The [analytic proof](proof.md) also forces moment conditions on the four leading depth coefficients and two leading longitudinal coefficients.
* The **least total degree is 46**. Through that degree the invisible changes form a five-dimensional real space. All its nonzero members have rank at least **14**, and an explicit combination has rank 14 and degrees $(30,34)$.
* Thus **every rank minimizer must have total degree at least 47**. The bound 14 only applies through degree 46. No claim of existence at rank five or at total degree 47 is made.

## Reproduce the certificates

Run both commands in this directory with Python and NumPy (tested with Python 3.13.9 and NumPy 2.3.5). No downloads, prior example files or external checkers are needed.

~~~sh
python -B verify_moments.py
python -B crosscheck.py
~~~

The combined output is in [check_output.txt](check_output.txt). The [official page](https://openrsi.foundation/openrsi-physics/commons/p/PC-091425/) specifies expert review. These are local checks. The unrestricted bounds in Theorem A are analytic.

1. [verify_moments.py](verify_moments.py) reads the five original integer arrays in [basis/](basis/). Row $i$ and column $b$ start at zero and multiply $x^{2i}y^b$. It checks the geometry and moment identities, then certifies all speeds by rational integration of the constant phase and exact polynomial primitives for the remaining phases. This is a reimplementation of the sufficient method in Zhang and Cui, Section 5. For odd arguments in a moment row the common factor $\pi/2$ is removed. No sampling is used.
2. [degree46.py](degree46.py) builds the 400-column total-degree test and verifies the dimension bounds modulo 10007. It also proves the rank lower bound **on all linear combinations** by spanning the 980 coefficients of a polynomial identity. The function **short_member** constructs the attaining integer array directly from the first three basis arrays. The main script checks its rank over the rationals.
3. [crosscheck.py](crosscheck.py) repeats the modular ranks modulo 65537. It uses the rolling recurrence in Zhang and Cui (11), the endpoint tables from the main script, monomial exponent tuples and elimination without pivot normalization. It shares the same input arrays. It is optional for the proof.
4. Negative controls duplicate a basis vector and separately add four admissible products. The edits test the horizontal and depth moments, the prior highest-degree equations and the wave identity. The lowest-degree edit passes all the moment tests but fails the constant phase.

All large coefficients and derivatives use Python integers. The fixed-width NumPy operations are integer operations on reduced factors or small polynomial coefficients. For the main computation there are fewer than 1,300 products in any matrix dot product with factors below 10007. For the cross-check, the rolling sum uses at most 109 reduced source terms and four shifted terms at each position, each a product of residues below 65537. Polynomial recurrences, convolutions and modular elimination also stay below $2^{50}$ in magnitude, well inside signed 64-bit range. The rank tests use only the implication from a nonzero modular minor to a nonzero integer minor. Actual real solutions are certified separately by the five supplied arrays.

## What changed relative to earlier results

* [Zhang and Cui, original note](https://github.com/DelicateNorman/wigley-wave-twins/blob/31bc86e72b9dac8131354ee0677c97ce49fde086/proof.md) established the phase tests, a rank-nine construction and uniqueness up to scale in the rectangle of degrees $(20,79)$. Their [primitive checker](https://raw.githubusercontent.com/DelicateNorman/wigley-wave-twins/31bc86e72b9dac8131354ee0677c97ce49fde086/primitive.py) and [degree calculation](https://raw.githubusercontent.com/DelicateNorman/wigley-wave-twins/31bc86e72b9dac8131354ee0677c97ce49fde086/degree.py) were consulted as source text. The new triangle includes longitudinal degrees above 20 and excludes every degree below 46 in total, using their differential test.
* [Titov, #15502](https://github.com/OpenRSI-Foundation/physics-commons/issues/15502) excluded longitudinal degrees through ten and studied prescribed modes. [Ma, #15525](https://github.com/OpenRSI-Foundation/physics-commons/issues/15525) addressed single-parity rank-four pivots. The [review by u9lyfish](https://github.com/OpenRSI-Foundation/physics-commons/issues/15502#issuecomment-8232941147) already contains the four highest-degree moment tests, the sharp five-term count and rank at least five. These results are credited as prior throughout.
* [Xie, #15608](https://github.com/OpenRSI-Foundation/physics-commons/issues/15608) states longitudinal degree at least 14 without a depth cutoff. Completing the two transforms in one coordinate yields new individual coefficient conditions and raises this to 16. The [maintainer's comparison](https://github.com/OpenRSI-Foundation/physics-commons/issues/15608#issuecomment-8243527947) explains why rank-four restrictions do not improve the unrestricted range.
* The model follows [Dambrine, Pierre and Rousseaux](https://arxiv.org/pdf/1410.2800v1) and the [Wigley profile in Buttle et al.](https://arxiv.org/pdf/2205.01870v3). The result concerns fixed opposite perturbations with the original boundary, area and taper conditions in the stated linear model.

OpenAI Codex (GPT-6) assisted with research, proof, implementation and writing. See the [work log](log.md) for the development and limits.
