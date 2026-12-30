# PC-91403 · Radial resolution in a grazing self-lensing eclipse

**Partial result.** The smooth light from the outer image strictly reduces the exponential rate of signal loss compared with observing the blocked sector alone. The difference can be quantified when the occultation boundary misses a small part of the source.

Let $L_-,L_+$ denote the liminf and limsup of $-n^{-1}\log s_n(\delta)$ with the [original flux and observation norms](https://openrsi.foundation/openrsi-physics/commons/p/PC-091403/). Set $g=2\operatorname{artanh}\sqrt\delta$ and $\ell=\log(1/\delta)$. The [proof](proof.md) gives

$$
\sup_{0<\sigma<1}\frac{A_*t}{A_*+\beta}\ \le L_-\le L_+<g,\qquad
\ell(1-L_\pm/g)=\log\ell+O(1)\quad(\delta\downarrow0).
$$

Section 1 defines $A_*,t,\beta$ explicitly. The inequalities hold at each fixed $0<\delta\le1/2$. The expansion takes the degree limits first. Equality of the two degree limits remains open.

## Comparison and method

- [Xinglang Zhang and Zhiqing Cui, proposal #13961](https://github.com/OpenRSI-Foundation/physics-commons/issues/13961) and their [pinned note](https://github.com/DelicateNorman/grazing-self-lens/blob/9bdea88f2f91304ee1b5bcf50b84e17a38464614/proof.md) give $ah/(a+b+h)\le L_-\le L_+\le8g$ and the pure blocked exponent $g$. They derive the square-root edge and use both continuation from the wing and cancellation of moments.
- Section 2 builds a space of Chebyshev sums from a disk automorphism. The choice $\sigma=1/2$ alone strictly improves their lower estimate throughout the stated range.
- Sections 3–6 control cancellations in the full kernel. A jump on a slit is bounded by the measured outer wing. A separate logarithmic jump of the unblocked angular average recovers polynomial moments. A weighted Taylor test in Sections 7–8 excludes the pure blocked exponent and yields the first relative correction.
- The zero-miss law and the proposers' [finite certificates](https://github.com/DelicateNorman/grazing-self-lens/blob/9bdea88f2f91304ee1b5bcf50b84e17a38464614/certify.py) are outside the new claims. The image convention follows [Agol, Occultation and Microlensing, Eqs. (1)–(6)](https://arxiv.org/pdf/astro-ph/0207228).

## Verification

The problem is reviewed by experts. The proof is analytic. For independent spot checks from this directory, run the following command with Python 3.9 or later.

~~~sh
python -B verify.py
~~~

Compare with [check_output.txt](check_output.txt). The program uses exact rational arithmetic for a small example of the trial space, the flux and moment constraints, contact geometry, boundary terms and a coefficient recurrence. It rejects four altered inputs. The checks do not establish the limiting estimates or compute the minimum response.

[Work log](log.md) · OpenAI Codex with gpt-6.3-astra, xhigh, assisted with research, derivations, code, checks and writing.
