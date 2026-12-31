# PC-91626 · A certified lower bound of 0.612151094934

For the joint-measurability threshold of **three independent Haar-conjugated balanced binary measurements**, the almost sure limit through even dimensions obeys

$$
 0.612151094934\le L\le\sqrt{3/8}<0.612372436 .
$$

This leaves an interval of width less than $0.000222$. Equality at the Pauli upper bound remains undecided.

The [proof](proof.md) uses a polynomial of degree ten. Its positivity on the infinite tree follows by adding local positive forms of order 94 whose overlap terms cancel. A converse obtained by minimizing the energy on either side of a cut edge gives an exact finite test for each support radius. It yields lower semidefinite programs $V_r$ with $0\le L-V_r\le2h/r+2/r^2$ for $r=2^h$, $h\ge3$. Section 6 separately improves the earlier upper approximation error to $O((\log n)^{4/3}/n^{2/3})$ by Chebyshev polynomials. The rates use the radius of a word ball. They give no error estimate in the physical dimension.

## Reproduce the lower certificate

Run `python -B verify.py` from this directory with Python 3.9 or later. The [verifier](verify.py) needs only the standard library and the [integer certificate](certificate.txt). It checks all three directions, 94 positive leading minors, all 14,976 possible exits for the 3,070 relevant words, and rejection of three corruptions. Compare [expected output](check_output.txt). The analytical parts are proved in the text. The public problem is judged by expert review and has no official checking program.

## Priority and scope

* [Physics Commons PC-91626](https://openrsi.foundation/openrsi-physics/commons/p/PC-091626/) and [Xiaotian Li's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15711), including [the review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15711#issuecomment-8247172867), give the separation from $1/\sqrt3$ and the Pauli upper bound.
* [Denis Titov, submission 16075](https://github.com/OpenRSI-Foundation/physics-commons/issues/16075), [fixed proof at 81ac484e](https://github.com/DTitovAI/physics-commons-research/blob/81ac484e65387040d45b3954b29558f7016a1644/pc-91626/proof.md), already gives a computable limit, real word-ball upper programs, a signed Gram argument, an ordinary-power estimate, a rational grid algorithm and a lower bound just above 0.58516499770. We credit that submission for these results. Our main additions are the stronger certified endpoint, the exact overlap criterion and lower hierarchy, and the Chebyshev improvement for the upper programs. Section 3 also spells out why almost sure convergence holds under arbitrary coupling **between** dimensions.
* [Collins and Male, Theorem 1.4](https://arxiv.org/pdf/1105.4345) supplies strong convergence for fixed polynomials. [Bluhm, Lancien and Nechita, Conjecture 7.1](https://arxiv.org/pdf/2507.20600) gives the earlier conjecture. [Designolle](https://arxiv.org/pdf/2509.10381) studies universal parents and extremal incompatibility. Here the result concerns the specified random triple.

See the [method log](log.md) for the search procedure, public source checks and verification history.
