# PC-5084 · Uniform shape of Mandelbrot hyperbolic components

**Partial result for [PC-5084](https://openrsi.foundation/openrsi-physics/commons/p/PC-005084/).** The argument addresses the entire shape clause of [Dudko's Conjecture 1.2](https://arxiv.org/html/2512.24171v1). It uses two uniform multiplier estimates stated in [Jaswal's preprint](https://hexagonmath.org/pdf/2612.06494v1), Corollary 1.5 and Proposition 10.8. The deduction is subject to those inputs, which are not independently certified here.

Let ψ be the inverse multiplier of any hyperbolic component and f = (ψ−ψ(0))/ψ′(0). Let m(w) = w for a satellite and m(w) = w/2−w²/4 for a primitive component. The result is a plane homeomorphism E with

    E(m(w)) = f(w) for |w| ≤ 1,
    |x−y|/L ≤ |E(x)−E(y)| ≤ L|x−y| for every x,y in the plane.

One absolute L works at every depth. Undoing the normalization gives the requested quasiconformal image with K ≤ L². The proof does not compute L.

## What the argument adds

The uniform multiplier bounds in the cited work give local control. To obtain global control, normalize the components and retain exterior disks supplied by their attached satellites in every limit. Such disks exclude contacts between distinct boundary arcs. At the primitive root, rescaling the two arcs at angles ±2π/q on the cubic scale leaves a strip that must accommodate a disk of definite radius. This bounds the cusp opening from below. A real-analytic interpolation across the exterior cusp then allows use of [Kovalev's plane extension theorem](https://arxiv.org/pdf/1808.04830) on a regularized boundary, while keeping the original conformal map inside.

[Proof and precise references](proof.md) include the dynamical input from [Milnor](https://arxiv.org/pdf/math/9905169), the global satellite collar, the cusp estimate and the gluing argument. The earlier [primitive size result](https://hexagonmath.org/pdf/2612.06496v1) and [satellite estimates](https://hexagonmath.org/pdf/2612.06501v1) are credited separately. The previous problem status is discussed in [§8 of the synthesis](https://hexagonmath.org/pdf/2612.06189v1).

**Remaining issue.** The universal comparison of satellite copy diameter with principal component diameter is unresolved here. Formula (9) in the proof gives a bound for a bounded product of final satellite denominators, with arbitrary earlier history. The plane map has no prescribed values on the rest of a copy.

## Reproduction and limits

Review the analytic argument in [proof.md](proof.md) against the stated inputs. There is no official checking program. Run the auxiliary tests from this directory with standard-library Python 3.

    python -B check.py
    python -B -c "import pathlib,subprocess,sys; a=subprocess.check_output([sys.executable,'-B','check.py']); b=pathlib.Path('check_output.txt').read_bytes(); sys.exit(a.splitlines()!=b.splitlines())"

The second command exits with status zero on agreement up to line endings. See [recorded output](check_output.txt) and the [method log](log.md). Tests cover exact low-period identities, local Taylor coefficients, two numerical rescalings and failure cases. They do not establish uniform estimates, verify the external preprints or replace expert review.

The derivation, writing and checks were AI-assisted in OpenAI Codex. The method log is a reader-facing record of sources and checks.
