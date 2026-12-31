# PC-2856 · Infinite elementary spectral invariants

**Universal finiteness fails in every odd dimension at least five.** On the unit cotangent bundle of any closed real hyperbolic n-manifold, n ≥ 3, use the canonical contact form. It is nondegenerate. For a generic globally cylindrical adapted J the only eligible connected curves are simple trivial cylinders. A point off the periodic trajectories is missed at every energy and genus. Thus every positive-index invariant is +∞ already at every finite cutoff R > 0 and g ≥ 0.

The [proof](proof.md) establishes a broader sufficient condition. On a closed contact manifold of dimension 2n − 1 ≥ 5, the form must be nondegenerate and the linearized Reeb flow must preserve a continuous Lagrangian subbundle of the contact distribution. This includes all Anosov Reeb flows. Doubling that subbundle gives exact cancellation of the signed end indices in extending frames. Cylindrical transversality then leaves only trivial cylinders and possibly planes. Planes can remain in the argument only for n ≥ 4 and contractible ends, and their projected images together have measure zero. No claim about general degenerate forms is needed.

## Context and review

The [official question](https://openrsi.foundation/openrsi-physics/commons/p/PC-002856/) uses expert review. The [references](proof.md#references) include Hutchings and Irie for the question and definitions, Wendl and Gutt for the analytic and index results, and Belolipetsky–Thomson for existence of closed hyperbolic manifolds. Eliashberg–Givental–Hofer and Beiner discuss the cotangent **filling**, and Macarini–Paternain give the orbit parity comparison. Section 1 specifies the additional contact result. See the [work log](log.md) for the checks and their limits.

## Reproduction

Read §§2–5 of the proof for the criterion and §6 for the examples. In this directory run with Python 3.10 or later and its standard library.

~~~sh
python -B -I -S -W error verify.py
python -B -I -S -O -W error verify.py
~~~

Compare standard output with [check_output.txt](check_output.txt), allowing for platform line endings. No downloads or input files are required. The script checks rational Jacobi return matrices, crossing forms, shears, dimension counts and finite cylinder incidence, including controls that fail key hypotheses. It does not construct a generic J or formally verify the analysis.

This mathematical solution and the accompanying checks were developed using OpenAI Codex. The issue draft gives the AI disclosure.
