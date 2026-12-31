# PC-14995 · Three critical values and bounded open arcs of escaping points

**Result.** One transcendental entire function of infinite order has exactly three critical values, no finite asymptotic values, and exactly one escaping critical value. In a single bounded rectangle it has continuum many distinct connected components of I(f). Each is an arc with both endpoints removed. Both endpoints have unbounded orbits returning infinitely often to a fixed disk.

[Read the proof](proof.md) · [Methods and checks](log.md) · [Physics Commons problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014995/)

## What this adds

[Uyar's four-value example](https://raw.githubusercontent.com/aliuyar1234/eremenko-conjecture-speiser-class-lean4/ffa856bf4a77c21364f1707c046e33aa8310eac3/PAPER.pdf) already answers the existence question in [Bergweiler–Rempe, Question 7.68](https://link.springer.com/article/10.1365/s13291-025-00300-1) and PC-14995. The present improvement reduces four critical values to three and identifies an embedded Cantor family of **entire components** for the same function. Whether two critical values suffice is outside the claim.

The [PC-14993 construction](https://github.com/gitchw/physics-commons-contributions/blob/a6f18dd069a0524dda4461b0740f00c2a6b87a3e/pc14993/proof.md) and [PC-14992 construction](https://github.com/gitchw/physics-commons-contributions/blob/5b1d7afbf4fbb09d2de49abcba2cddcb58643401/pc14992/proof.md) concern finite growth order. Their functions have unbounded singular sets by the [finite-order theorem in class B](https://arxiv.org/abs/0704.3213). Here the singular set is finite and the postsingular set is unbounded. The theorem concerns the escaping set itself in the plane. The proof uses connectedness without assuming path connectivity.

## Construction

1. Use one amplitude throughout Uyar's strip construction. Move the disk around zero off a strip center to trap the two seam values.
2. Shift the auxiliary lift by three periods to avoid branching at the third critical value. Keep the visit lift unshifted to reverse the two ends. Each level has two visit strips.
3. Compare the inverse passages to decreasing interval homeomorphisms. Uniform contraction produces a continuous family of arcs, with escaping interiors and nonescaping endpoints.
4. Use persistent open conditions to bound the visits of every connected subset through an interior point. Pulling back a nearby terminal coordinate then exhausts its full component.

Section 1 of [proof.md](proof.md) explains exactly how the argument uses the external preprint, including the change to the two-amplitude hypothesis. Neither that preprint's Lean build nor its public theorem statements verify the extension here.

## Reproducing the checks

With Python 3.10 or newer, from the directory containing this file, run

    python -I -B check.py

Compare stdout with [check_output.txt](check_output.txt). The [script](check.py) uses the standard library. It checks rational margins, finite subdivisions, local complex inverses at reduced amplitude and transitions of an affine substitute for a rapidly growing map. It also tests five incorrect variants. The script does not evaluate the limiting entire function, prove the analytic assertions or implement an official checker. This is an expert-review problem.

## Authorship and tools

Prepared for Physics Commons, problem PC-14995. OpenAI Codex was used for literature search, mathematical development, writing and local tests. The manuscript is a proposed proof for review. No independent human or formal verification of the extension is claimed.
