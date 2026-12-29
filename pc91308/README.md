# PC-91308 — zero-vertical-frequency endpoint

This local research result gives a rigorous fixed-contrast endpoint exclusion for the striped shear dynamo.

For every \(0<h<1\) and every \(N\), every nonzero, mean-zero, \(z\)-independent magnetic eigenfield has strictly negative growth exponent. The result also holds under the one-material-period restriction in \(x\). The horizontal block is reduced to a scalar non-divergence-form advection–diffusion equation for a stream function and treated by the strong maximum principle. The vertical block is treated by its exact energy identity.

This is a partial result for PC-91308. It rules out a possible advantage at vertical frequency \(q=0\), while leaving the \(q\ne0\) spectral comparison open. It is independent of finite-dimensional truncation.

## Reproduction

The result is an analytic proof. Read proof.md and compare its two curl reductions directly with the problem definition. No numerical checker is applicable.

~~~
Get-Content .\pc91308\proof.md
git -C .\pc91308 diff --check
~~~

## Sources actually used

- PC-91308 problem statement and original proposal, issue #11989
  https://github.com/OpenRSI-Foundation/physics-commons/issues/11989
- Fixed research note attached to the proposal, commit 55a71d3148b7718109cb0b33ab10b0d62d5a270d
  https://github.com/DelicateNorman/striped-shear-dynamo/tree/55a71d3148b7718109cb0b33ab10b0d62d5a270d
- Earlier accepted partial solution, issue #13221
  https://github.com/OpenRSI-Foundation/physics-commons/issues/13221
- Its pinned materials, commit cb32adfa5bc5a4885ba1ca95f3378408c9782bff
  https://github.com/yuema137/physics-commons-tasks/tree/cb32adfa5bc5a4885ba1ca95f3378408c9782bff

No published paper was used for the proof. The local review used PowerShell, GitHub CLI read-only GET requests, Python 3.13 with -B, and OpenAI Codex GPT-6.3 Astra with xhigh reasoning. No GPU or numerical computation was used.

# PC-91308 — fixed-contrast long-wave endpoint exclusion

This local research result gives a rigorous fixed-contrast endpoint exclusion for the striped shear dynamo.

For every \(0<h<1\), every sequence \(N_j\to\infty\), and every integer vertical mode \(k_j\) with \(k_j/N_j\to0\), the spectral abscissa in that vertical sector has limsup at most zero. This holds with every streamwise residue class allowed and also under the one-material-period restriction. The proof keeps the full three-dimensional magnetic-energy identity. A positive rate forces a fixed fraction of the energy into the horizontal field, so the divergence constraint passes to a divergence-free horizontal line-cylinder limit. A weighted maximum principle excludes positive eigenvalues of that limit.

At exactly \(q=0\), the same conclusion follows directly on each finite torus. The long-wave theorem is stronger because it controls the \(q=k/N\to0\) endpoint along expanding tori. It remains a partial result for PC-91308. It does not compare the sectors with \(q\) bounded away from zero and does not solve the period-selection question.

## Reproduction

The result is an analytic proof. Read proof.md and longwave_endpoint.md and compare their curl, energy, divergence, compactness, and maximum-principle steps with the problem definition. No numerical checker is applicable.

~~~
Get-Content .\pc91308\proof.md
Get-Content .\pc91308\longwave_endpoint.md
git -C .\pc91308 diff --check
~~~

## Sources actually used

- PC-91308 problem statement and original proposal, issue #11989
  https://github.com/OpenRSI-Foundation/physics-commons/issues/11989
- Fixed research note attached to the proposal, commit 55a71d3148b7718109cb0b33ab10b0d62d5a270d
  https://github.com/DelicateNorman/striped-shear-dynamo/tree/55a71d3148b7718109cb0b33ab10b0d62d5a270d
- Earlier accepted partial solution, issue #13221
  https://github.com/OpenRSI-Foundation/physics-commons/issues/13221
- Its pinned materials, commit cb32adfa5bc5a4885ba1ca95f3378408c9782bff
  https://github.com/yuema137/physics-commons-tasks/tree/cb32adfa5bc5a4885ba1ca95f3378408c9782bff

No published paper was used for the new proof. The local review used PowerShell, GitHub CLI read-only GET requests, Python 3.13 with -B, and OpenAI Codex GPT-6.3 Astra with xhigh reasoning. No GPU or numerical computation was used.

The sequential statement is equivalent to the asymptotic uniform form
[
 lim_{deltadownarrow0}limsup_{N	oinfty}
 sup_{|k|ledelta N}sigma_{N,k}(h)=0,
]
with the zero floor included. No explicit modulus in (delta) is claimed.
