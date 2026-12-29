# PC-91309 · The largest internal gap is an end gap

**Partial result for expert review.** Cut the longest gap of any exact
global minimizer and multiply the remaining spacings in turns by $N$.
For all sufficiently large $N$, the largest remaining spacing is the
larger of the two terminal spacings. Each terminal spacing lies strictly
between $0.292$ and $0.400$. Every spacing at least $0.292$ belongs to
one of two strictly ordered end segments of at most six gaps each.

This strengthens both bounds and resolves the location question left open
in §8 of the proposal. The common-limit question remains open.
The proof allows repeated phases and uses no numerical minimizer.

## Reading the argument

- [Proof](proof.md) §§2–3 give the coarse Fourier estimates and the construction
  that compensates a finite change in the number of edge particles.
- §§4–6 combine a cut translation, two one-particle tests and positive force
  sums to bound the spacings and locate their maximum.
- §7 proves a limiting comparison principle for arbitrary finite replacements,
  with control of the interaction tail. It is independent of the final location
  argument.
- §8 explains the [interval certificate](verify.py). [Independent checks](test_verify.py)
  test the kernel via a different series calculation and check seven expected
  rejections. The certified inequalities are part of the proof. The files
  do not implement a global optimizer or a formal proof checker.

## Reproduction

Run these commands from the directory containing this README. They use the
Python standard library only, tested on CPython 3.13.9. No input files,
network access, third-party packages or GPU are required.

```text
python -B -I verify.py
python -B -I test_verify.py
```

Compare with [check_output.txt](check_output.txt). A failing inequality or
an unresolved interval raises an error. Lower margins in the output are
rounded **down** to millionths. The negative tests reject the perturbed
certificates, without ruling out stronger theorems by other methods.
Physics Commons specifies expert review. There is no official checker for
this asymptotic question.

## Sources and attribution

1. [Physics Commons PC-91309](https://openrsi.foundation/openrsi-physics/commons/p/PC-091309/)
   and [proposal #12035](https://github.com/OpenRSI-Foundation/physics-commons/issues/12035)
   for the exact objective, interpretation and prior bounds.
2. X. Zhang and Z. Cui, [The quietest arc of a relativistic ring, fixed note](https://github.com/DelicateNorman/quiet-synchrotron-arc/blob/5aea23851fabcb69fdd8b50312f68b970d977014/proof.md).
   The pair kernel, matching regimes, derivative polynomials, curvature
   argument and spectral estimate in §2 are based on their §§2–4.
   Their [guide](https://github.com/DelicateNorman/quiet-synchrotron-arc/blob/5aea23851fabcb69fdd8b50312f68b970d977014/README.md)
   explains the scope of the [finite comparison script](https://github.com/DelicateNorman/quiet-synchrotron-arc/blob/5aea23851fabcb69fdd8b50312f68b970d977014/compare.py)
   and [root brackets](https://github.com/DelicateNorman/quiet-synchrotron-arc/blob/5aea23851fabcb69fdd8b50312f68b970d977014/roots.py).
   The scripts here are independent implementations. No upstream program
   is imported or executed.
3. H. Primack and R. Blümel, [Synchrotron radiation of crystallized beams](https://arxiv.org/pdf/physics/9811007),
   Eqs. (2.1)–(2.3), and [Suppression of synchrotron radiation due to beam crystallization](https://arxiv.org/pdf/physics/9811006),
   for the radiation and form-factor context. The objective is taken directly
   from PC-91309.
4. NIST DLMF, [10.9.2](https://dlmf.nist.gov/10.9#E2),
   [10.20.7](https://dlmf.nist.gov/10.20#E7) and
   [9.7.6](https://dlmf.nist.gov/9.7#E6), for the Bessel integral, turning
   point expansion and Airy estimate.

## Research record

[log.md](log.md) records the development, including unsuccessful approaches
and dated priority checks. It is a research log only. No session export is
included. The work used OpenAI Codex (GPT-6.3), PowerShell, Git, GitHub CLI
for read-only API queries, web search, Python, NumPy, SciPy and SymPy.
Only the two standard-library scripts above are required to check the
arithmetic.
