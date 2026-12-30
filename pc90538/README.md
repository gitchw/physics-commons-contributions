# PC-90538 · Sup norms in multiple Laplace eigenspaces

For a fixed smooth compact hyperbolic surface from the projective norm-one group of a maximal or Eichler order in an indefinite quaternion division algebra over $\mathbb Q$, let $m$ be the multiplicity of $\lambda^2$ for $-\Delta$. Assume the group acts without torsion. For **every complex unit vector** $\psi$ in that exact eigenspace and every $\epsilon>0$, the [proof](proof.md) gives
$$
 \|\psi\|_\infty\ll_{X,\epsilon}\lambda^\epsilon
 \left(\lambda^{5/12}m^{1/12}+\lambda^{3/8}m^{3/8}\right),
 \qquad\lambda\ge1.
$$
This gives a power saving whenever $m\ll\lambda^{1/3-\eta}$ for some fixed $\eta>0$. Applying the individual Hecke estimate and Cauchy–Schwarz directly would require $m\ll\lambda^{1/6-\eta}$. For example at $m\ll\lambda^{1/4}$ the new exponent is $15/32+\epsilon$.

**Scope.** The displayed estimate is unconditional. We do not establish the sufficient multiplicity bound at all frequencies of any one surface, or settle [the full question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090538/). Section 1 gives an example of a smooth compact quotient in the class.

## How to check the argument

1. Section 2 fixes the normalized Hecke relations and proves the estimate for one translated radial kernel, including the sign of the multiplier on the exceptional spectrum.
2. Section 3 uses one common sum over prime squares when a form has little energy on a block of primes. For the remaining forms, projection onto the span of their Hecke data at products of primes gives a square-root rank cost in one of the two matrix terms.
3. Section 4 chooses the prime scale in two multiplicity ranges and includes every basis index at the exact eigenvalue. The diagonal identity (1) then covers arbitrary complex superpositions.
4. Section 5 gives necessary conditions on the coefficients and on the dimension needed to approximate the Hecke data near a peak. It also proves a pointwise fourth-moment bound for a unit spectral window. Section 6 compares the results with prior work.

## Reproduction

The [problem proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3872) and its [fixed materials](https://github.com/QingyunQian/OpenProblemHunter/tree/7e9d13c9429cd42435b9c013604b926abe499777/proposals/sup-norm-laplace-eigenfunctions-negatively-curved-surfaces) specify the quantifiers. Physics Commons uses expert review. There is no official checker for this problem.

From this directory, run `python -I -B verify.py` with standard Python 3.9 or newer. Compare with [check_output.txt](check_output.txt). The script checks the modular example, sample Hecke expansions, projection identities, rational exponents and six negative controls. It uses no spectral data and does not verify the analytic estimates. See the [work log](log.md).

The main external input is the arithmetic setup in [Marshall, §2](https://arxiv.org/pdf/1204.0781). For the individual estimate and pretrace method see [Iwaniec and Sarnak](https://annals.math.princeton.edu/1995/141-2/p03), [Marshall, §§1–3](https://arxiv.org/pdf/1204.0781) and [Hou and Huang, §3](https://arxiv.org/pdf/2602.05697). The remaining literature comparisons appear in the proof.

Prepared with OpenAI Codex using GPT-6.3 Astra at xhigh reasoning effort.
