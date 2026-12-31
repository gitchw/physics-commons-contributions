# PC-91612 · Which lengths produce exterior chromatic zeros?

For the free square grid with two nonadjacent extra boundary vertices, **$Q=512$ suffices**. There is a simple zero within $100|q_0|/m$ of any $|q_0|>512$ whenever

$$
m\ge\max\{2000,320/\log(|q_0|/512)\},\qquad
n\ge (1.14|q_0|)^m \log|1-q_0|.
$$

This gives a finite choice for both dimensions in the [original question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091612/).

**The actual threshold depends on the angle.** For arbitrary rectangles with $m_j\to\infty$, an exterior point $q$ is a subsequential limit of their zeros exactly when

$$
|\Phi(q)|\le \limsup_j n_j^{1/m_j}.
$$

Replacing limsup by liminf characterizes convergence of the distance to the zeros to zero along the entire sequence. The analytic function $\Phi(q)=q+1+O(1/q)$ is defined by a scalar generating function in the [proof](proof.md). Thus the single sequence $n=m^m$ works for all exterior targets. Polynomial growth of the length gives no exterior accumulation point.

The proof cuts a marked expansion at clean columns, bounds its pole and counts the lost vertical placements at finite height. A logarithmic equation for the original polynomial gives simple zeros without a fixed-width limit. Sections 6 and 7 describe local counts and the largest root modulus, including its angular correction. The radius is sufficient and may be far from optimal.

## Reproduction

From this directory, run

```sh
python -B check.py
```

Only standard Python is needed. Compare [check_output.txt](check_output.txt). The script checks exact inequalities, two pinned-color counts per grid, an unpinned test of the renewal, phase conventions and five mutations. It is supplementary. This problem is reviewed by experts and has no official checker. See the [method log](log.md).

## Sources and credit

- [Physics Commons PC-91612](https://openrsi.foundation/openrsi-physics/commons/p/PC-091612/) and [proposal #15764](https://github.com/OpenRSI-Foundation/physics-commons/issues/15764).
- [J. Salas and A. D. Sokal, arXiv:1002.3761v2](https://arxiv.org/pdf/1002.3761v2), especially Sections 5.4, 7.1–7.4 and 8.
- [Zixuan He, three abstracts indexed by OpenAIRE](https://api.openaire.eu/search/publications?title=chromatic%20roots%20square%20strips&format=json), Zenodo identifiers 24775689, 24803604 and 24872017. [The query in the problem entry](https://api.openaire.eu/search/publications?title=chromatic-root%20density%20square%20strips&format=json) returned the latter two. The abstracts already announce qualitative density and describe a marked expansion with a width pole. The original uploads were unavailable. We credit the prior claims and do not rely on their proofs.

The contributions relative to those abstracts are explicit dimensions, prescribed-length criteria including equality, the local zero law and the extremal estimate. The argument is supplied in full for review. OpenAI Codex assisted with research, derivation, writing and checks.
