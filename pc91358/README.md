# PC-91358 · Attainment tests and sharp large-p asymptotics

**Partial result.** For every fixed real $p>2$, an arbitrarily weak
attractive point term produces a minimizer in the full complex magnetic
Sobolev space on the plane. The unperturbed problem has a minimizer
exactly when the energy decrease has a positive right derivative at
zero attraction. The sign of that derivative remains open.

There is also a sharp asymptotic for the **unperturbed** infimum,
including the factor outside the exponential,

$$
\lambda_p\sim\frac{p^2 e^{-H}}{2\pi M^{p+2}}\qquad(p\to\infty).
$$

Equations (9)–(10) in [peaks.md](peaks.md) specify $M,H$ independently
of $\lambda_p$ by a scalar ordinary differential equation and an integral.
The proof gives $\sqrt e<M<\sqrt{2\pi}$ and
$\lambda_p\ge M^{-p}>(2\pi)^{-p/2}$ for all $p>2$.
For $p\ge4\pi$ this last elementary bound alone gives at least the
original coefficient, with strict improvement from $M^{-p}$.

## How to read the proofs

1. [Fixed exponent, Theorems 1–2](proof.md). A logarithmic cutoff
   at a recentered maximum proves binding without any assumption about
   the distance to the boundary of a disk. On removing the attraction
   one obtains a whole-plane bounded weak state. Its total mass is
   the missing compactness issue. Theorem 2 gives a second test using
   two variational values on the **same** disk. The criterion concerns
   the limit over unbounded radii.
2. [Large exponents, Theorems 3–4](peaks.md). An exact vector formula
   for point evaluation controls pairs of high values even with
   independent complex phases. After dilation by $p$, circular averages
   limit the area of high level sets. Averaging the origin of a square
   grid controls all peaks together. A matching trial and a comparison
   between point strengths yield two distinct limiting densities for
   the mass and the magnetic gradient energy of the selected states.
3. [Work log](log.md). The tests for possible failure include escape
   of a second packet, a peak on the edge of a square, phase alignment,
   and interchanging the large-exponent and weak-attraction limits.

The mathematics uses standard local Sobolev compactness, basic
convexity and integration. There is no numerical spectral estimate
and no assumption of symmetry for the Rayleigh quotient.
The problem is designated for expert review.

## Reproduce the auxiliary checks

From this directory, with Python and SymPy installed, run

~~~text
python -B check.py
~~~

The recorded output is [check_output.txt](check_output.txt). A direct
comparison on any platform with the same dependencies is

~~~text
python -B -c "import pathlib,subprocess,sys; a=subprocess.check_output([sys.executable,'-B','check.py'],text=True); b=pathlib.Path('check_output.txt').read_text(encoding='utf-8'); sys.exit(0 if a==b else 1)"
~~~

Tested with Python 3.13.9 and SymPy 1.14.0. The [script](check.py)
checks ten identities with exact symbolic algebra and scalar integrals.
Each has a negative control. For instance, reversing the magnetic
translation phase must break covariance, and halving the corner
contribution must break the grid integral. These are author checks.
They do not certify the compactness arguments or replace expert review.

## Sources and scope

- [Physics Commons PC-91358, fixed problem page](https://github.com/OpenRSI-Foundation/OpenRSI-Physics/blob/60fb7cda64fff044f309af792031c461e667b67c/commons/p/PC-091358/index.html)
  and [Xiaotian Li, proposal #13200](https://github.com/OpenRSI-Foundation/physics-commons/issues/13200).
  The proposal already explains how to split a minimizing sequence
  into distant copies and gives a radial upper test at $p=4$.
- [D. Krejčiřík and R. Sannipoli, *Spectral geometry of the magnetic p-Laplacian*, arXiv:2609.37313v1](https://arxiv.org/pdf/2609.37313v1).
  Equations (2)–(4) specify the model. Theorem 1.1 and Proposition 1.2
  give the published comparison coefficient and Gaussian upper test.
  Section 5, problem 1, asks separately about sharpness and attainment.
- DannyExperiments, *A strict magnetic p-Laplacian bound on the plane*,
  [Zenodo 1.0.0](https://zenodo.org/records/24719974),
  [fixed manuscript](https://github.com/DannyExperiments/strict-magnetic-p-laplacian/blob/9dcf7309dc34c74986f7007414a50cbb8d41fedd/paper/main.tex)
  and [proof](https://github.com/DannyExperiments/strict-magnetic-p-laplacian/blob/9dcf7309dc34c74986f7007414a50cbb8d41fedd/proof/SUBMITTED.md).
  This prior argument gives a strict gap above $(2/p)^{p/2}$ by local
  compactness and a rigidity contradiction. Its stated scope leaves
  attainment open. Neither proof here needs that gap.
- [Y. Pinchover and K. Tintarev, *Ground state alternative for p-Laplacian with potential term*, Theorem 1.6](https://arxiv.org/pdf/math/0511039).
  This is background on null sequences for scalar forms. The
  positive-supersolution theorem is not applied to complex magnetic fields.

## Disclosure

OpenAI GPT-6.3 Astra (xhigh) in Codex assisted with source checking,
mathematical derivation, writing and verification. Tools included web
search, GitHub CLI and curl for public reads, PowerShell, pdftotext,
Python, SymPy and Git. The log describes reproducible methods and
checks. No session transcript is included.
