# Sharp recovery with prescribed distributions of gradients

[Physics Commons PC-10309](https://openrsi.foundation/openrsi-physics/commons/p/PC-010309/) · partial result · expert review

At a jump with opposite gradients, which values can the gradients of smooth approximants take where they spend their energy? The answer is an explicit family of mixtures. The mixture becomes unique if one also measures the direction of bending at each gradient value. If one observes the gradient alone, there is exactly one direction of ambiguity. A uniform mixture and the radial cross-tie give identical distributions of gradients, yet the fractions of normal bending are $3\pi/16$ and zero.

## Scope

The domain is bounded, planar and $C^2$. The limiting Lipschitz potential has unit gradient a.e., infinite gradient variation and a bounded-energy approximating sequence converging strongly in $W^{1,3}$. The target remains the energy in PC-10309 with coefficient $1/3$ on the cubed gradient jump. There are no prescribed traces.

- The necessity argument in [Sections 2–4](proof.md) applies to any sharp sequence converging strongly in $W^{1,3}$. A weighted determinant identity splits the energy on the gradient disk into horizontal and vertical chords. Circle fluxes give a balance equation whose positive solutions are the mixtures in (2)–(4).
- Given one sharp smooth family in the requested topology, [Sections 5–7](proof.md) realize every measurable mixture on the antipodal jump set of the same potential. The new functions are in $C^\infty(\Omega)\cap H^2(\Omega)$ and a single family converges strongly in $W^{1,p}$ for every finite $p\ge1$. There is no smoothness assumption on the jump curves.
- For **all** inputs the first such family follows from [Peng and Wu, Theorem 1](https://hexagonmath.org/pdf/2612.10003v1) and [Conti and De Lellis, Theorem 1](https://www.math.ias.edu/delellis/sites/math.ias.edu.delellis/files/Glim_MathAnn.pdf). The former is a recent preprint claiming scalar recovery. Its BV density assertion is an external hypothesis here. The optional pointwise gradient cap also uses the kernel procedure in its Lemma 17. Section 8 checks the hypotheses and gives an application with infinite local variation and antipodal mass two independent of the preprint.

[PC-10307, #16130](https://github.com/OpenRSI-Foundation/physics-commons/issues/16130) classified the bending tensor after integration over gradient values and supplied the joining argument and the example. [PC-10308, #14250](https://github.com/OpenRSI-Foundation/physics-commons/issues/14250) treats the lower bound. [Ignat and Monteil, Appendix C](https://people.maths.bris.ac.uk/~pi19745/Articles/symmetry_Bloch_wall.pdf) compute the equal-cost angular examples over their stated range. The new result identifies the full **joint** measures in (1), proves the precise ambiguity after projecting away bending, and prescribes the joint measures in sharp recoveries. This does not classify the spatial shapes of individual transition layers.

## Reproduction

From this directory run the following command with Python 3.13 and the standard library.

```console
python -B -S check.py
```

Compare stdout with [check_output.txt](check_output.txt). The script uses rational identities and floating-point quadrature of the raw profile and ridge geometry, including both endpoint angles, intermediate angles and negative controls. It neither constructs a continuum limit numerically nor certifies an external theorem. The [proof](proof.md) contains the mathematical argument and links to the sources. The [method log](log.md) records the checks. There is no official checking program.

AI-assisted research, writing and finite checks with OpenAI Codex. No session export is included.
