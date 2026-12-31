# PC-91569 · A high-energy test for the worldline energy density

**Partial result for expert review. The fixed-coupling question remains open.**

For a scalar mass shell in 2+1 dimensions write the two stress form factors as A(q²) = Z + a(q) and D(q²) = −Z + d/q + o(1/q) at large spacelike transfer q. Assume a is absolutely integrable, with the continuity and packet-domain hypotheses in [the proof](proof.md). A state-independent lower bound for even one nonzero sampling function requires

    ∫₀^∞ a(q) cos(bq) dq ≥ 0   for every b ≥ 0,
    ∫₀^∞ a(q) dq ≥ d/15.

The first test uses angular indices increasing with the packet energy. The second uses the fixed index 2. Strict failure selects individual unit vectors at one fixed sampling width. Theorem 1 also treats a compact invariant-mass profile under a mixed-kernel hypothesis, so a particle pole is optional. Under stronger regularity, Theorems 2 and 3 prove sufficiency on the compressed space, including the critical equality, and give a form core and maximal smooth-cutoff domain there.

With minimal metric coupling and interaction λφ⁴/4!, the formal tree plus one-loop kernel misses the second threshold by λ/480. The first-order term on normalized index-2 packets of central energy R is −λJR/(960π²) + O(1), where J is a strictly positive, fixed sampling factor. Equations (18)–(19) quantify how large the exact correction must be if a lower bound holds. Two example kernels show why fixed-transfer perturbation theory alone cannot decide the question.

The joint constructive stress-tensor insertion, the required exact high-transfer estimates and the full vacuum-representation form domain have **not** been established here. The result does not give an unconditional counterexample or an all-state bound.

## Reproduction

From this directory, with a standard Python 3 interpreter, run

    python -B check.py

Compare with [check_output.txt](check_output.txt). The script uses only the standard library. It checks rational factors, evaluates the bubble by independent quadratures, samples fixed time and energy bumps at unequal energies, and exercises both signs, the critical case and a zero-diagonal control that violates the Hessian hypothesis. For unequal masses it also constructs the full tensor in rational arithmetic, checks the 00 projection and rejects a missing cross term. The printed numbers are floating-point diagnostics except for the indicated rational identities. The proofs are analytic. There is no official checking program for this problem. See the [methods log](log.md) for the search and test record.

## Scope relative to earlier work

* [Physics Commons PC-91569](https://openrsi.foundation/openrsi-physics/commons/p/PC-091569/), [proposal and checking criteria](https://github.com/OpenRSI-Foundation/physics-commons/issues/15716), and [Open Quantum Problems G9](https://openquantumproblems.com/p/G9) specify the target. No earlier same-problem submission was found in the searches recorded in the log.
* [Bostelmann and Cadamuro](https://arxiv.org/abs/1502.01714) and [Bostelmann, Cadamuro and Mandrysch](https://arxiv.org/abs/2302.00063v2), especially Theorems 4.3 and 5.1 of the latter, use form factors and high-rapidity packets in 1+1 dimensions. The angular test here resolves a narrow forward region and a wide-angle contribution in two spatial dimensions, with both fixed and increasing indices.
* [Maynard](https://arxiv.org/abs/2406.08857v3), Eqs. (19)–(21), gives the canonical loop integrands and their dimensional evaluation before the four-dimensional expansion. Section 6 evaluates the three-dimensional minimal coefficient and tests it against the angular obstruction. The loop integrands themselves are prior work.
* [Keyl](https://arxiv.org/abs/math-ph/0012024), Theorem 5.1, treats restriction under a microlocal spectrum condition. Section 2 gives a direct argument for the particular line under joint Wightman hypotheses. [Feldman and Osterwalder](https://inspirehep.net/files/ead1c7d8e3bc37c44d186514eba5ce45) discuss the weakly coupled scalar and its mass gap. [Bailleul, Dang, Ferdinand and Tô](https://arxiv.org/abs/2304.10185) construct measures on compact Riemannian three-manifolds. We do not infer the needed Lorentzian metric insertion from either construction.
* Other benchmarks consulted include the [free scalar inequality](https://arxiv.org/abs/gr-qc/9805024), [approximate modular bound](https://arxiv.org/abs/2210.01145), [operator product approach](https://arxiv.org/abs/0812.4760) and [sine-Gordon inequality](https://arxiv.org/abs/2212.07377). None is used to supply a missing estimate for this theory.

OpenAI Codex assisted with literature search, derivations, writing, programming and consistency checks. No external referee review or formal proof verification is claimed.
