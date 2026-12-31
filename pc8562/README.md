# A conditional support criterion for many-copy Bell violation

[Physics Commons PC-8562](https://openrsi.foundation/openrsi-physics/commons/p/PC-008562/) · Partial result

曹皓玮 | 广州工商学院 | | gitchw | solver

[Proof and precise hypotheses](proof.md) · [UTC log](log.md) · [Exact certificate](verify.py) · [Recorded output](check_output.txt)

A finite list of product zeros can force a Bell violation even when a product vector in the range rules out perfect play on every unfiltered power. Test the projected list on the two conditional supports selected by a pair of effects with positive joint probability. If its orthogonal complement there contains no nonzero product, the proof constructs a finite two-party inequality and a heralded filter. After the settings, every failure is counted.

This applies to the **first**, real, rank-45 composition in [Kuprel, Theorem 9.7](https://github.com/Kuprel/oqm-n12/blob/ee77490c0a9a9b4aed3fb3ea122fc3dbaec55ff0/N12.tex). Bob alone needs to filter. The result extends to rational changes of the four weights specified in Section 6 and to full-dimensional strictly PPT balls. Filtered realignment cannot detect these states on any finite block. The measurement construction adapts [Huff's selection game](https://hexagonmath.org/pdf/2612.02235v1) and uses two extra settings to charge failures. The other composition in Kuprel's Proposition 9.9 was already covered by perfect play.

The universal question remains open here. No optimal or practical copy bound, absence of one-copy violations, or violation without preprocessing is claimed.

## Reproduction

From the directory containing this file, run the following with Python 3.9 or newer. No packages or network access are needed.

```console
python -B verify.py
```

Compare the entire output to [check_output.txt](check_output.txt). The finite certificate checks the pencil and rank calculations in Sections 4–5, including negative controls. The Bell inequality and its positive margin are proved analytically. The official problem uses expert review.

OpenAI Codex (GPT-6 family) performed the literature search, derivations, writing, implementation and checks under human task direction. The source links and distinctions from earlier contributions are in [the proof](proof.md).
