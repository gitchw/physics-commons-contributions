# PC-91646 · Sharp correlation bounds under whole-site resampling

**Proposed result for expert review.** Fix 0 < p < 1. Let u = 1−exp(−t) be the probability of replacing an entire site. For every n ≥ 1 the optimized energies including both endpoints satisfy

    c_p (1−u)/(1+u n^(1/3)) ≤ Corr(T_n,T_n^u) ≤ C_p (1−u)/(1+u n^(1/3)).

Here 0 < c_p ≤ C_p < ∞ are independent of n and u in [0,1]. In particular the answer to [PC-91646](https://openrsi.foundation/openrsi-physics/commons/p/PC-091646/) is **yes** for every sequence in the [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15983). Even at t = n^(−1/3) log log n the correlation is of order 1/log log n. At fixed positive t it is of order n^(−1/3). These are comparisons up to constants. We do not identify a limiting function in the critical window.

The negative derivative of the covariance with respect to **u** has order n/(1+u n^(1/3))². The loss of correlation has order min(1,u n^(1/3)). A small fraction of shared path sites by itself would not establish these energy estimates.

## What is added

[Yaolong Shen, submission #16143](https://github.com/OpenRSI-Foundation/physics-commons/issues/16143) posted the qualitative answer on 31 December 2026 at 14:16:01 UTC. It was pending review at the last check. See the [fixed proof, §§2–4](https://github.com/Brandon3555-ops/pc91646-geometric-lpp/blob/4daf170e26d9758ef30b92d2e20d15550a14b5a0/proof.md) and [regularity note](https://github.com/Brandon3555-ops/pc91646-geometric-lpp/blob/4daf170e26d9758ef30b92d2e20d15550a14b5a0/regularity.md). Its comparison fixes an interior fraction and then sends that fraction to zero. Both arguments use closely related geometric adaptations of the same first-passage methods, including the cover, small-noise meeting and selection arguments. In the pinned note the band controls use conditional essential infima. Here conditional means and a maximal estimate also give positive conditional probability of preserving the crossing when the rest of the band is filled anew, as used in §9.3. We claim no priority for qualitative decorrelation or those shared methods.

The new claim here is a uniform two-sided order for geometric site weights. The end estimates at distance d use d^(2/3) for transverse spread and allow an end block of width s at variance cost O(s^(2/3)). This yields a power bound with fixed constants. Uniformity over a cone of directions then allows tests of local crossing locations. Comparing adjacent sliding intervals without paying a constant at each scale gives the matching upper order. Two common vertices and consistent choices between them resolve the issue of ties for the translated tests.

## Reading and replay

1. [proof.md](proof.md), §§1–8, proves an initial power bound. It already implies the requested limit. Its definitions and estimates are used in the next file.
2. [sharp.md](sharp.md), §§9–11, proves the two-sided bounds in (29). The interval comparison is (35) and the scale iteration uses (37).
3. [log.md](log.md) records the public sources and checks. This is an analytic submission. The platform specifies expert review and supplies no program for this problem.

From this directory run the standard-library checks with Python 3.10 or newer.

```text
python -B verify.py
```

Compare stdout with [check_output.txt](check_output.txt). [verify.py](verify.py) checks the uncapped n=1 geometric identity by projections and joint tails, two finite capped models by enumeration, the local stationary map, the sliding identity and elementary power balances. The binary test checks (4) at every site for the score omitting the origin, then restores the origin variance in the derivative for the full score. Negative controls cover the erroneous inclusion of the origin in the visit bound, a different noise coupling, endpoint overlap and inconsistent tie choices. These tests cannot validate the infinite family of estimates or substitute for mathematical review.

## Sources and scope

- [Ahlberg, Hillairet and Toropova, §§1.4–1.5 and 7](https://arxiv.org/html/2601.05361v1) distinguish the two noise mechanisms and pose Conjecture 1.7(ii) and Problem 7.1. Their bit-noise theorem is not used as a site-noise bound.
- [Johansson, Theorem 1.2](https://arxiv.org/pdf/math/9903134) supplies the diagonal one-point limit. [Baik, Deift, McLaughlin, Miller and Zhou, Theorem 1.1](https://arxiv.org/pdf/math/0112162) supplies the lower tail on compact aspect ranges. [Dauvergne, Nica and Virág, Theorem 1.1](https://arxiv.org/pdf/1907.10160) permits varying dimensions for the tilted extension. These are the integrable probability inputs.
- [Fluctuations and curvature in planar first-passage percolation, Hexagon 2612.02098v1, §§20–21](https://hexagonmath.org/pdf/2612.02098v1), contributed by Scott Armstrong, provides the cover, sparse modification and disjointness ideas. [Mark Gladden, Planar first-passage times under independent edge redraws, Hexagon 2612.10070v1, §§3–9](https://hexagonmath.org/pdf/2612.10070v1) provides the reference construction, selection comparison, conditional variance method and translation strategy. Both are AI-assisted preprints. The latter states a conditional sharp law for undirected first passage with bounded atomless edge times. We prove the required estimates here for the directed model with unbounded integer weights. Neither first-passage theorem is assumed.
- [Shen's pinned materials](https://github.com/Brandon3555-ops/pc91646-geometric-lpp/tree/4daf170e26d9758ef30b92d2e20d15550a14b5a0) were examined for overlap and scope. The proof here does not require the correctness of that submission.

OpenAI Codex assisted with literature review, mathematical development, writing and finite checks. The work has not received independent expert review.
