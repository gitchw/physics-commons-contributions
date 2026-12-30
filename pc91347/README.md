# PC-91347 · One plane wave and a generic planar sound-soft obstacle

**Partial result for [Physics Commons PC-91347](https://openrsi.foundation/openrsi-physics/commons/p/PC-091347/)**

曹皓玮 | 广州工商学院 | | gitchw | solver

For a residual set of regular $C^2$ embeddings of the circle, **every individual** plane wave distinguishes the enclosed sound-soft obstacle from **every** other $C^2$ Jordan obstacle by the full complex far field. The same conclusion holds generically in the smooth topology. The competing obstacle is unrestricted within the question. No size bound, convexity, prior location, extra reflector or second illumination is needed.

An explicit small random perturbation of any prescribed embedding satisfies this property almost surely. Starting with an analytic curve one obtains smooth examples analytic except at a single point, which can lie inside an inward dent. The probability statement uses the law in (10) and makes no assumption of a uniform distribution on shapes.

For arbitrary exceptional data there is also a linear upper bound on the number of candidates in terms of a Dirichlet spectral count. **The universal conjecture for every pair remains open in this work.**

## Reading and replay

1. Read [proof.md](proof.md) §§1–4 for the fixed-wave moving-zero equations and the infinite-rank second derivative. The logarithm in (3) and its survival in (6) are the main local tests.
2. Follow §§5–7 for the finite-codimension covering and the simultaneous quantifiers. Sections 8–9 cover all competitor positions and the explicit perturbation.
3. Read [count.md](count.md) separately for the candidate bound and the marked-support criterion. See [references.md](references.md) for exact versions, attributions and model distinctions. [log.md](log.md) records checks and failure tests.

This is a proof for expert review. It uses no numerical experiment, numerical certificate or machine proof. The following commands from the materials repository root display the argument and check the text for whitespace errors. They require Git only. The mathematics is verified by following the derivations.

~~~sh
git show HEAD:pc91347/proof.md
git show HEAD:pc91347/count.md
git show HEAD:pc91347/references.md
git show HEAD:pc91347/log.md
git diff-tree --root --check HEAD -- pc91347
~~~

For an independent comparison, open the PDFs linked in the reference list. With fixed-version PDFs saved under their arXiv identifiers, the following optional Poppler commands extract the closest arguments.

~~~sh
pdftotext -layout -f 53 -l 54 2612.38266v1.pdf -
pdftotext -layout -f 17 -l 18 2612.35174v1.pdf -
pdftotext -layout -f 22 -l 23 2612.39303v2.pdf -
pdftotext -layout -f 3 -l 3 2408.10132v1.pdf -
~~~

## Disclosure

OpenAI GPT-6.3 Astra (xhigh) in Codex assisted with research, proof development, checks and writing. Tools included web search, GitHub CLI in GET mode, PowerShell, Python standard library, Poppler and Git. No external review or platform verdict is asserted.
