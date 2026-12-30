# Asymmetric billiards rigid under unmarked length deformations

Partial result for [Physics Commons PC-8848](https://openrsi.foundation/openrsi-physics/commons/p/PC-008848/).

**曹皓玮 | 广州工商学院 | | gitchw | solver**

There are asymmetric, positively curved starting tables arbitrarily close to the disk in $C^4$ through which every $C^3$-continuous positive-curvature deformation preserving the unmarked length set is trivial up to isometry. There is no symmetry or finite-dimensional restriction on the deformation. Lengths include every positive integer multiple of a reflected length or of the perimeter.

- **Theorem A** gives families of any prescribed finite dimension $k\ge3$ at fixed perimeter. Each member is determined, even among all $C^3$ positively curved convex tables, by its unmarked set. In fact one only needs $k$ selected reference lengths to occur on the other table, plus $o(q^{-4})$ distance from that table's single-winding maxima to the reference set along integers containing infinitely many pairs with a common positive difference. Such a set of integers may have density zero.
- **Theorem B** allows an additional small nonnegative summable sequence of weights on maximal polygon lengths, including infinite support. The new minimizers are rigid along entire isospectral paths. Pairwise uniqueness for this extension and rigidity at general starting shapes remain open here.

The references have $C^{4,1}$ boundaries. In A they are piecewise analytic with nonzero jumps in a higher derivative. The construction is variational, with a qualitative smallness threshold. It does not give asymmetric smooth-to-all-orders examples.

## How to review

Read [proof.md](proof.md). Section 2 derives the one-sided energy estimate from shifted polygons at the comparison regularity. Sections 3–5 combine two upper critical lengths and one lower critical length at periods 24, 23 and 25. Their preferred orientations cannot all be realized at once. The remaining two optima are mirror images. Extra periods give independent parameters. Sections 6–7 treat the ambiguities in the unmarked set, including repeats and changes of winding. The ratio of two curvature integrals eliminates a rational rescaling of bounce counts. Section 8 proves the path extension. Section 9 compares the source papers and earlier submissions.

There is no official checking program. For optional exact arithmetic checks run the following in this folder with Python 3.9 or later.

~~~text
python -B -I -S verify.py
~~~

Compare the entire output with [check_output.txt](check_output.txt). The [script](verify.py) checks the period choice, sample harmonic and scaling inequalities, the midpoint expansion and negative controls. It does not compute a table at a particular amplitude or establish the analytic theorems. The [work log](log.md) records the methods, a discarded choice of periods and the scope of validation. The proofs require expert review.

Developed with OpenAI Codex using GPT-6.3 Astra (xhigh).
