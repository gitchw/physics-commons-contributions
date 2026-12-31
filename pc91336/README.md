# How far can two 26-outcome pure-state measurements be compressed?

**PC-91336 · Partial result.** The unrestricted range remains **25 or 26** rank-one outcomes in complex dimension eight. Both public 26-vector examples below require all 26 directions. This addresses the all-state problem, including exceptional states.

* For the [Yu frame, PCR-13539](https://openrsi.foundation/openrsi-physics/commons/r/PCR-13539/), **every** choice of at most 25 rank-one effects in its real operator span fails. This includes signed linear recombinations that end up rank one. The obstruction persists for nearby 26-dimensional spans.
* For [Jihun Kim's v2 twenty-term curve](https://doi.org/10.5281/zenodo.22860179), 25 arbitrary distinct positive samples fail whenever the smallest node is at least 32, or whenever the ordered nodes satisfy tᵢ ≥ 6i for every one-based index. In either regime 26 distinct samples suffice by Kim's theorem. The lower bound also covers ordered disjoint bins as specified in the proof.
* For **each** of Yu's frame and Kim's twenty-term frame at nodes 1 through 26, every single deletion before normalization and every two-outcome merger of the normalized measurement produces a collision. Thus every strict deterministic coarse-graining fails. Simply skipping the readout of one probability preserves the information because the probabilities sum to one.

The [proof](proof.md) specifies the frames, hypotheses, use of prior results and the certificate argument. [PC-91336](https://openrsi.foundation/openrsi-physics/commons/p/PC-091336/) asks about existence at 26. Kim already gave an affirmative answer. [Yu's submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/13539) independently supplied a frame and improved the unrestricted lower bound to 25. The present work supplies **new restricted lower bounds**. It claims no new unrestricted bound, no noise guarantee and no obstruction to general stochastic compression.

## Reproduction

From this directory, with Python 3.10 or newer and its standard library, run

```sh
python -I -B check.py
```

Compare with [check_output.txt](check_output.txt). No network, installation, random input or numerical solver is needed. This checks the new certificates, including negative controls. The upper bounds are cited. The problem is judged by expert review and has no official checker. See the [method log](log.md) for the separate upstream replay.

## Data and attribution

* [yu_frame.json](yu_frame.json) reproduces the integer array `d8_n26.A` from [Huai-Ming Yu's pinned data](https://github.com/hmyuuu/OP/blob/95babb686446b780ccc500875c71e22f29051207/problems/pc-091336-three-qubit-26-outcome-tomography/certificates.json), extracted without changing entries. [Yu's data terms](https://github.com/hmyuuu/OP/blob/95babb686446b780ccc500875c71e22f29051207/README.md) specify CC BY 4.0.
* The polynomial data in the proof and verifier come from equations (1)–(2) of [Jihun Kim's September 2026 v2 manuscript](https://github.com/shblue21/c8-phase-retrieval-proof-candidate/blob/v2/manuscript/PR26_Proof_Candidate.pdf), transcribed as doubled integer coefficients. [Kim's data terms](https://github.com/shblue21/c8-phase-retrieval-proof-candidate/blob/v2/LICENSE.md) specify CC BY 4.0. The verifier checks the digest of the [original v2 array](https://github.com/shblue21/c8-phase-retrieval-proof-candidate/blob/v2/data/v2_sparse_frame_gaussian_integer.json).
* The point files `yu.json`, `kim.json`, the uniform certificate `box.json`, the minor selection `columns.json` and the verifier were produced for this work. The file formats are in the proof.

曹皓玮 | 广州工商学院 | | gitchw | solver

AI-assisted mathematical work, coding and drafting with OpenAI Codex. Verification is limited to the checks described here.
