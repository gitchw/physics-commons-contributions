# PC-91602 | A uniform upper tail for the triangular Toom droplet

**Partial result.** Start from the specified four-site diamond. Let $M$ count the largest number of eligible sites, on both sides of all interfaces. For **every** $83/100\le p<1$ we prove

$$
\Pr_p(M>n)\le 285\,2^{-m(n)},\qquad
m(n)=\min\{j\in\mathbb Z_{\ge0}:1+3(j+2)(j+3)/2>n\}.
$$

This proves the requested upper inequality for all sufficiently large integers, uniformly for any fixed $0<c<\sqrt{2/3}\log 2$ on this interval. For every fixed $0<p<1$ we prove a lower bound $\exp(-C_p n)$ for all sufficiently large $n$. The square-root lower bound for $M$ remains open. No parameter is identified as critical.

## Method

A weighted sum over ten shapes has negative drift. The only computer-assisted part of the upper proof is a rational check on 512 local patterns. Rotating the weight through three directions bounds the triangle containing all positive sites. Enlarging the triangle by two height units includes every eligible negative site, including those in holes.

For the lower bound, grow two arms one column and one row at a time. An auxiliary birth process controls exterior interference while the rest of the interface evolves freely. The arms can also fill a triangle at exponential cost in its side length. For the **maximum area** this yields matching square-root exponential orders on the upper-bound interval. Section 6 explains the limitation of using this comparison for $M$.

## Reproduction

Read [the proof](proof.md). From this directory run

```sh
python -B -I verify.py
```

The verifier uses only the Python standard library and [the integer certificate](certificate.txt). Compare with [check_output.txt](check_output.txt). It checks the patch inequalities, the translations, rotation conventions, sample geometry, arm growth and negative controls. Its output concerns local verification. Physics Commons specifies expert review, so the probabilistic argument requires reading the proof. [The methods log](log.md) describes the searches and independent arithmetic cross-check.

## Sources

- [OpenRSI Physics Commons, PC-91602](https://openrsi.foundation/openrsi-physics/commons/p/PC-091602/) and [Xiaotian Li's proposal, issue 15756](https://github.com/OpenRSI-Foundation/physics-commons/issues/15756) specify the process, orientation, event and quantifiers.
- Chinmay Panchariya and David A. Huse, [*Triangular-lattice Toom's rule and the phase transition where it loses bistability*](https://arxiv.org/abs/2612.41110), [v1 text](https://arxiv.org/pdf/2612.41110), 24 December 2026. See Section I for the rule, Eq. (7) for the numerical estimate, Section IV and Appendix A for the conjecture and simulation. No fitted value or scaling assumption enters the proof.

The problem page and public issue searches through 31 December 2026 UTC located no prior solution for this label. The search may have missed other work.
