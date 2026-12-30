# PC-91352 · Entropy from arcs in boxes

Partial result for [Physics Commons PC-91352](https://openrsi.foundation/openrsi-physics/commons/p/PC-091352/). The question concerns even-length self-avoiding polygons on the full simple cubic lattice, up to translation alone.

[The proof](proof.md) gives a bulk upper bound for polygons that can be partitioned into $r$ consecutive blocks of vertices. Each block can use its own rectangular box. Extend the ends to the faces by half-edges and close on the boundary after removing the other strands. When all these closures are unknots, the number of qualifying polygons with at most $r$ blocks is at most

$$
\mu_U^n\, r[48000e(n/r)^5]^r .
$$

This gives the target upper rate for any $r=o(n)$. For every fixed knot $K$ there is a constant $k$ such that the type-$K$ count in this class has rate exactly $\log\mu_U$ for $k\le r=o(n)$. The lower construction works even with $k$ individually trivial excursions of length at least $cn$ across a common plane, for any fixed $0<c<1/k$. No convex box can isolate a knotted arc shorter than $cn$ in that family.

The proof also bounds the contribution of vertices whose individual strand stays knotted in every cube of a nested hierarchy and always has another strand present. Any positive entropy excess would require a positive fraction of these vertices simultaneously across scales, with a quantitative exceptional count. Section 7 explains why finding this feature for one hierarchy would not establish an excess.

**Remaining question.** No estimate here excludes an excess for the rest of the fixed-type ensemble. There is no asserted limit for its full count, or prediction of a power-law prefactor.

## Review and reproduction

The result is analytic. Review the three placement cases in §2, the count in §3, the hierarchy in §4 and the matching construction in §6. Section 8 links the sources and compares the claims with [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/13180), [Beaton et al.](https://arxiv.org/pdf/2204.06186v3) and later work. See also the [dated research log](log.md).

Run the following in this directory using standard-library Python 3.

```text
python -B -I check.py
```

Compare with [check_output.txt](check_output.txt). The fixtures exercise self-avoidance, unit edges, length, distinct anchored edge sets for independent choices, end alignment, two-height grid assembly and parity padding. They include rejection tests. They do not recognize knots or verify the asymptotic argument. Physics Commons specifies expert review for this problem.

Research and drafting used OpenAI Codex (GPT-6 family).
