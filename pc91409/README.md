# PC-91409 | How much CLE₄ geometry must the signs encode?

**Partial result for every $1<\alpha<\sqrt 2$.** Suppose the Wick sine has the excursion representation in [Physics Commons PC-91409](https://openrsi.foundation/openrsi-physics/commons/p/PC-091409/). Look at a first-layer CLE₄ loop of the same GFF. Its interior at dyadic resolution $h$ must retain at least order $h^{-3/2}$ of conditional information in every window hit by the loop, even given all unsigned excursions, exterior signs and signs above a fixed diameter. There are smaller windows where this order also bounds the information from above.

Thus a construction that retains the loop as unsigned information is impossible. In fact, given the unsigned data and the loop, the law of the signs must be singular to independent fair coins. The original question gives only conditional independence given the unsigned excursions, so the general conjecture remains open.

A second constraint concerns the actual excursions. In a local band on the inside of the loop, at least a constant times $h^{-3/2}$ different connected excursions must each have diameter at least a constant times $h$ and contribute at least a constant times $h^{2-\alpha^2/2}$ in the test. They have sign opposite to the CLE height. Constants may depend on the realization.

## How to check the proof

Read [proof.md](proof.md) for the definitions and the complete argument, with links to all sources. Sections 2–3 establish the one-sided signal, Sections 4–5 bound exponential moments uniformly over connected grid covers, and Sections 6–7 prove the information and mass bounds. Section 8 compares the result with [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/13675) and prior work. The endpoint $\alpha=1$ is outside the claim.

This is an analytic proof for expert review. There is no numerical certificate, program dependency or official checker. The [work log](log.md) records the source checks and proof checks. OpenAI Codex with GPT-6.3 Astra (xhigh) assisted with research, proof development, drafting and verification.
