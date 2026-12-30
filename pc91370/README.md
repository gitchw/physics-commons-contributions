# PC-91370 · Comparing quarter flux at the observed cycle phases

Consider the [Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091370/) on a square of side $L=4n$. For each row and each column of an arbitrary field, take their two straight cycle products as the twists of a uniform quarter-flux field. Average its quarter-filled energy per site over the $L^2$ row-column choices to obtain $e_{\rm cyc}$.

For **all** link phases and $L\ge16$ the energy per site obeys

$$
 E/L^2\ge e_{\rm cyc}+\gamma d,\quad
 d=\langle\cos^2\Phi_f\rangle+\langle 1+\cos(\Phi_f+\Phi_g)\rangle_{f\sim g}.
$$

The coefficient $\gamma$ is $0.000100$ at 16, $0.000930$ at 20 and $0.001070$ from 24 on. In particular, if the straight products are constant within each direction, this compares with the uniform field at **those very twists**, even away from their optimum. The proof uses trace cyclicity to make the cost of exchanging two steps quadratic in the coarse commutator. It then bounds the remaining magnetic terms by a translation estimate.

For **8 and 12** a separate Fourier calculation bounds the nonconstant physical curvature below by $0.033$ for every pair of twists. This gives an explicit local energy comparison for transverse increments with maximum absolute angle at most $0.001$ radians. No global result for these two sides is claimed here.

## Relation to other work

* [Xiaotian Li's proposal #13439](https://github.com/OpenRSI-Foundation/physics-commons/issues/13439) asks about attainment of the minimum at 126 sizes, with both twists free. The global comparison implies attainment on 124 of them.
* [Qiwei Zhang, arXiv:2612.30156v1](https://arxiv.org/pdf/2612.30156v1) proves a plane comparison and gives the large-square result from 512. The proof below uses the interpolation, long-return and Gram inequalities in Section 3 and credits the uniform twist argument. See also the pinned [strip estimates](https://github.com/wildfew/square-lattice-flux/blob/49819e9a358c808b685ae2ab2a181737b80f5c7f/research/global-sos.md), [eight-step proof](https://github.com/wildfew/square-lattice-flux/blob/49819e9a358c808b685ae2ab2a181737b80f5c7f/research/quarter-ratio.md) and [B29 background](https://openquantumproblems.com/p/B29).
* [Zongzheng Zhang's #14574](https://github.com/OpenRSI-Foundation/physics-commons/issues/14574) claims global optimality on all 126 sizes. We make no priority claim for classification. Its [winding argument](https://github.com/ZZongzheng0918/OpenRSI-Physics/blob/b7cf1e1e5d1a4bbc996dd3ee1781b477ed85ce3a/proof.md) supplies the marked-strip rearrangement used here and gives a bound above the optimized uniform energy of $0.000038636d+0.148632|S_n|J$. Our bound retains the distribution of both cycle products and implies at least $0.000100d+3.5|S_n|J$ on those same sizes, in the same normalization. Its [small-side curvature calculation](https://github.com/ZZongzheng0918/OpenRSI-Physics/blob/b7cf1e1e5d1a4bbc996dd3ee1781b477ed85ce3a/local.md) is at the best twists. We keep the full twist continuum for transverse curvature. Its [small-side global certificates](https://github.com/ZZongzheng0918/OpenRSI-Physics/blob/b7cf1e1e5d1a4bbc996dd3ee1781b477ed85ce3a/sos18/proof.md) are separate from our results.

## Verification

Read [the proof](proof.md) for definitions, analytic estimates, dependencies and all truncation bounds. Run the following commands from this directory with CPython 3.10 or later. The proof checks use only the Python standard library. We tested with 3.13.9.

```sh
python -B verify.py
python -B small.py
python -B audit_plane.py
```

The first two programs verify the new bounds, including independent walk counts and negative controls. The third checks the scalar and long-walk numerical inputs of Qiwei Zhang. For the optional independent Gram audit, save [the author's pinned JSON](https://raw.githubusercontent.com/wildfew/square-lattice-flux/49819e9a358c808b685ae2ab2a181737b80f5c7f/verification/quarter-eight.json) as `quarter-eight.json` in the working directory or pass its path instead. The verifier checks the SHA-256 digest before parsing the data.

```sh
python -B audit_gram.py quarter-eight.json
```

[Recorded output](check_output.txt) comes from these author-supplied checks. Physics Commons lists expert review for this problem. The optional exploratory search in [probe8.py](probe8.py) uses NumPy and SciPy and has no role in the proof. See [the work log](log.md) for chronology and limitations.

## Credit

曹皓玮 | 广州工商学院 | | gitchw | solver

AI-assisted research and writing with OpenAI GPT-6.3 Astra (xhigh) in Codex. No external program was executed from a cited repository.