# PC-4451 · A ray-graph lower bound on entropy for planar homeomorphisms

[Read the proof](proof.md) · [Work log and checks](log.md) · [Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4451)

The result is $h_{\rm top}(\bar f)\ge (\log 2)\tau_X(g)$ for every plane homeomorphism preserving a compact totally disconnected set $X$ of at least two points. The entropy uses the one-point compactification. The constant works simultaneously for all such sets. The proof makes no claim about optimality.

## What to check

The main difficulty is that an isotopy class fixes crossing information but a particular homeomorphism can distort arcs arbitrarily. The proof has two parts that can be checked independently.

1. **Entropy from a finite family of lifts, §3.** For one iterate, check the cyclic order of two families of pairs of chords. Removing at most four extreme choices leaves room to iterate. The growing number of intervening deck translates turns boundary inclusions into genuine half-plane inclusions at a sufficiently large depth. A finite window excludes escape to the ideal circle. Two endpoint corrections give a multiplicity bound after projection.
2. **Producing the family, §§2 and 4–5.** A loop made from two high-filling ray prefixes forces exponentially many crossings. The two orders on those crossings give both lists of chords while retaining a fixed positive fraction for large iterates. Section 6 handles the two small spheres separately.

In particular no assumption about smoothness, periodic approximation of the marked set, or the entropy of a preferred representative is needed. For $|X|\ge4$ and positive ray length, the proof obtains bounds arbitrarily close to the stated one on compact invariant subsets of the complement of the marks and infinity.

## Reproduction

This is a mathematical proof for expert review. There is no computational certificate or numerical step. From the root of the materials repository, the following read-only commands display the argument and its audit trail.

```sh
git show HEAD:pc4451/proof.md
git show HEAD:pc4451/log.md
git diff-tree --root --check HEAD -- pc4451
```

For the main bound, fix the power $h$ in §4, then fix $k$ in §5.1. Apply the criterion to $T=h^n$ for each sufficiently large $n$. First take the orbit-length limit at this fixed $n$ in §3.3. Only then let $n$ tend to infinity in (4)–(5). Neither the compact set nor the separation scale has to be uniform in $n$.

## Sources

- [Physics Commons, founding collection at c8363062](https://github.com/OpenRSI-Foundation/OpenRSI-Physics/blob/c8363062a32ff7132e354b8bd31f252edeb681d0/data/commons_founding.json), entry with `no = 4451`, and [Calegari's K3 Problem 2.43(c)](https://math.berkeley.edu/sites/default/files/surv-295-ruberman-watermarked-author-pdf.pdf#page=121).
- [Bavard, Calegari and Walker, arXiv:2609.17879v1](https://arxiv.org/pdf/2609.17879v1), the smooth result, the conditional result, the intersection estimate and the suggestion in §6.2 to use the two high-filling cliques.
- [Bavard and Walker, arXiv:1806.10272v1](https://arxiv.org/pdf/1806.10272v1), especially Theorems 3.0.1, 5.4.1 and 7.1.1 and Lemmas 5.5.1 and 5.6.5.
- [Farb and Margalit, A Primer on Mapping Class Groups](https://euclid.nmu.edu/~joshthom/teaching/ma589/farbmarg.pdf), Propositions 2.3 and 2.7.
- [Left to Solve, cylinder example at a fixed revision](https://github.com/lefttosolve2/open-math-agents/blob/2a97e9fa3cd9d933c2a453ce9c5fff85b4a56226/proofs/arxiv-2609.17879.lean). This prior work concerns the auxiliary arc-variation assertion. The proof here does not depend on that assertion or on the formalization.

## Disclosure

The mathematical argument and accompanying text were developed with OpenAI Codex. The supplied run designation was OpenAI GPT-6.3 Astra (xhigh). Source checks used web and literature search, GitHub read access, PowerShell and Python. Git was used to check and package the text. No formal proof checker was run.
