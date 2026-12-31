# PC-14996 · Connected escape from visits to translated ray sectors

**Partial result for expert review.** Conjugate a exp(z) by a translation to E(z) = exp(z) + c, where exp(c) = a. Assume every cycle repels and c does not escape. If the orbit of c visits infinitely many distinct 2πi-translates of the region between two periodic rays landing together, then the **escaping set itself** is connected in the plane.

This covers a dense singular orbit whenever a periodic ray pair exists. In particular, the conclusion with all cycles repelling holds on a dense Gδ relative to the exponential bifurcation locus. This is a category statement. The proof needs no access to c from the escaping set and supplies no example of an inaccessible singular value. The universal implication in the [official question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014996/) remains open here.

## Reading guide

[The proof](proof.md) gives the theorem, references and derivation. Sections 2–3 rule out crossings at eventually periodic points. Section 4 uses first entries to construct a ray address with a growth bound. Sections 5–7 use that ray to rule out closed connected separators of the escaping set. Section 8 derives the category consequence.

[Rempe's sufficient conditions](https://arxiv.org/pdf/0910.4680) include singular escape and accessible nonescape with nonperiodic kneading. The contribution is a criterion formulated using visits of an unbounded orbit to open sets, without a landing assumption at the singular value. The [work log](log.md) records the scope of the literature and verification checks.

## Replay

Run from this directory with Python 3 and its standard library.

```text
python -B -I check.py
```

Compare stdout with [check_output.txt](check_output.txt). The script checks finite combinatorics, samples one-step inverse estimates in binary64 and includes negative controls. In particular, for exp(z) − 2 the line Im z = π maps below −2 and then into the invariant real interval [−2,−1]. The points 3 and 3 + 2πi escape on opposite sides, since exp(x) − 2 > x + 1 for x ≥ 3. This parameter has an attracting fixed point in [−2,−1] by contraction. The example illustrates the danger of inferring connected escape from exponential form alone.

There is no official checking program. No finite test detects infinitely many visits, proves the category claim or certifies the argument. The text and code were prepared with OpenAI Codex and require expert review.
