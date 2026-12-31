# PC-91620 • Explicit mass bands for spectral instability of concave kites

**Partial result.** Normalize by the common wing mass and set $m=m_0/m_2$ (interior) and $n=m_1/m_2$ (outer axial). For every compatible strictly concave shape and $7/8<e<1$, the full planar monodromy has an eigenvalue of modulus greater than one whenever

$$
m\in[1/24,1/9]
\quad\text{or}\quad
n\in(0,27/100]\cup[23/64,7/10]\cup[9/8,4/3].
$$

Either mass condition suffices on its own. The calculation includes both reflection sectors and their gyroscopic coupling. Two explicit shape rectangles also satisfy $\operatorname{tr}M_e<8-4\pi^2/\sqrt{1-e^2}$ for the eight-dimensional essential return, even across a static singularity in the second rectangle. [The proof](proof.md) gives the chart and all the inequalities.

## Comparison with earlier work

[Hu and Wu, Theorems B and C and §7](https://arxiv.org/pdf/2612.05960v2) give all-mass instability up to $7/8$ and sufficiently close to one. Their all-eccentricity results include $n\le1/4$, outer shape strips, sufficiently small $m$, sufficiently large interior fraction $m/(m+n+2)$, a neighborhood of the centered equilateral family and specified comparison regions. The bands above give explicit sufficient mass ratios through the intermediate eccentricities, raising the small-$n$ cutoff and adding two separated outer-ratio intervals. The explicit inner band makes no assumption on the other mass or on a qualitative threshold. There is overlap with earlier sufficient conditions. No optimality or full solution is claimed.

The proof extends the two-pole trace calculation of their Appendix C to coupled four-position systems. It certifies a negative trace contribution by a rotation or a bound on the positive part of the remaining series. It also uses [Hu and Wu, Theorem A](https://arxiv.org/pdf/2611.40162) for opposite determinant signs and [Wang and Zhou, Theorem 1.3](https://arxiv.org/pdf/2611.21172v1) for a comparison at all unit twists.

## Reproduction

Use a writable working copy, a C++11 compiler with IEEE binary64 and Python 3. No third-party packages or data are needed. Run from the directory containing this file.

~~~sh
g++ -std=c++11 -O3 -Wall -Wextra -fno-fast-math -ffp-contract=off check.cpp -o check
python -B audit.py ./check
./check
~~~

On Windows use check.exe as the output name and pass ./check.exe to both commands. [audit.py](audit.py) checks the resonant coefficients independently by exact arithmetic. [check.cpp](check.cpp) performs both continuous covers and checks the determinant sign change. Any unresolved leaf causes failure. See [recorded output](check_output.txt) and the [method log](log.md).

[Problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-091620/) · [Original proposal and review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15877). Physics Commons specifies expert review. These are local author checks, with no official verdict.
