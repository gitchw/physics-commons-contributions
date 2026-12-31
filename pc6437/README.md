# PC-6437 · Exact Bartnik mass at self-contact

**Partial result.** A flat ball whose interior embeds and whose boundary touches itself can have exact Bartnik mass zero even when the contact set contains a continuum. We prove this for every totally disconnected contact image and for the more general separation condition (1) in [the proof](proof.md). Examples include an entire segment with strictly positive mean curvature, a disk of coincidence and a loop trapping a cavity.

For these data we construct smooth scalar-flat asymptotically flat metrics containing the whole prescribed flat ball isometrically. There are no closed immersed minimal surfaces, even in the filled space. The ADM mass is positive, quadratic to leading order in the opening, and tends to zero. Rigidity excludes attainment by *any* exact exterior, in particular by a positive-lapse static vacuum exterior.

A converse applies to arbitrary ball immersions when the glued metric is uniformly comparable to the Euclidean metric in global AF coordinates. The squared distance between preimages of a common point is bounded by a constant times the mass. In particular an interior overlap obstructs such a uniformly controlled zero-mass sequence. The general static nonattainment conjecture for overlaps or contacts outside (1) remains unresolved.

## How to read the argument

- Sections 2–3 show strict positivity for individual exteriors and construct a metric preserving the whole ball, with all curvature errors in a fixed region of the unbounded complement.
- For the qualitative conclusion read §4.1 and §4.3. The short conformal construction permits nonnegative scalar curvature.
- Section 4.2 gives scalar-flat competitors using a supported right inverse and four harmonic coefficients on the end. Sections 5–6 prove the matching lower estimate via degree, a Witten spinor and Euclidean differential forms.

The [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-006437/) is [Anderson's Conjecture 4.1](https://arxiv.org/pdf/1903.03822). Compare [Anderson–Jauregui, §4](https://arxiv.org/pdf/1611.08755) and the [author-hosted Remarks 4.10–4.11](https://www.math.stonybrook.edu/~anderson/bmass.pdf). The [proof](proof.md) gives precise source locations for the geometric and analytic inputs, including [Mao–Oh–Tao](https://arxiv.org/pdf/2308.13031) and [Lee–LeFloch](https://arxiv.org/pdf/1408.4431).

## Reproduction

The official assessment is expert review. From this directory run the following with standard Python 3.

```sh
python -B -I verify.py
```

Compare stdout with [check_output.txt](check_output.txt). The [script](verify.py) uses integer and rational arithmetic to test selected identities and scaling factors, including six negative controls. It cannot certify the analytic estimates, solve a PDE or verify the conjecture. See [log.md](log.md) for sources, methods and checks.
