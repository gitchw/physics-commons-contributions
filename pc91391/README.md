# PC-91391 · Sublinear boundary nodal length on a smooth three-ball

**Answer.** The proposed universal linear lower bound fails. A single smooth metric on the three-ball, inducing the ordinary round sphere on its boundary, admits real Steklov modes with $\sigma_i\to\infty$ and total boundary nodal length $\sigma_i^{1/2+o(1)}$. All their boundary zeros are regular. Thus no power greater than $1/2$ works for every fixed smooth geometry. The example still permits a logarithmic improvement of the general square-root lower bound.

For any prescribed $\omega(x)\to\infty$ one can choose the metric and sequence so that the lengths are $o(\sqrt{\sigma_i\log\sigma_i}\,\omega(\sigma_i))$. The metric may depend on $\omega$. Nothing here settles the lower bound with a jointly analytic metric and boundary, or for smooth domains with the Euclidean metric.

## How the construction works

A rotationally symmetric base metric separates one high-frequency spherical harmonic in a reflection subspace. A thin layer just inside the boundary couples that mode to an equatorial bump. The outward derivative of its Poisson extension has a fixed sign off the band, where the original mode is exponentially small. Projection onto an isolated eigenvalue controls the errors for a true eigenmode. Counting both longitude and height intersections controls all the zeros. Nested neighborhoods preserve the successive modes in one smooth limit.

## How to check the result

Read [proof.md](proof.md) in order. There is no numerical input, simulation, special checker or software dependency. The proof includes the construction and the sources. In particular check

- the separation bound following (3) and the removal of the sine partner by reflection
- the quadratic error (7), the radial average (9) and the residue sign in (11)
- the relative error after (15) all the way down to twice the bump width
- both projections in Section 6, including the tangencies
- the order of choices in Section 7, where the exponent is fixed before the frequency at each stage.

The [problem page](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91391) and [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/13670) specify the boundary observable. [Xie and Zhang](https://arxiv.org/pdf/2610.28391v2) treat surfaces and inspired the use of reflection and a smooth limit. [Huang, Sire, Wang and Zhang](https://ems.press/content/serial-article-files/52776) prove the general lower estimate whose power is tested here. See [the work log](log.md) for the checks and limits of the literature search.

## Attribution

曹皓玮 | 广州工商学院 | | gitchw | solver

OpenAI Codex (GPT-6 family) developed the argument, searched the literature, drafted the files and performed self-checks. Independent expert verification is needed.
