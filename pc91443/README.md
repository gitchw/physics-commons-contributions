# PC-91443 · Finite beam tests and critical variation

[Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/14208) · [Problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-091443/) · [Proof](proof.md) · [Method log](log.md)

**Partial result.** The open question is whether every fastest monotone loading of an undamped simply supported beam must be singular. All square-frequency moment constraints remain in the definition of optimality. The results below give a uniform obstruction in the finite tests and a new critical case for the full beam.

## Finite tests

Put $s_\ell=4^{-\ell}$. At each level allow any duration $T=T_*+h$ with $0\le h\le4s_\ell$ and any probability with the first $J\ge4\sqrt{\ell/s_\ell}$ square moments zero. Require a submeasure of mass at least a fixed $\beta>0$ dominated by ordinary time measure $dt$. Let $m_\ell$ be the infimum of the smaller endpoint mass at width $s_\ell+h$ over all these candidates, or one for an empty family. Then

$$
 \sum_{\ell\ \mathrm{large}}\frac{2^{-\ell}}{\ell\,m_\ell^4}<\infty .
$$

The infimum allows the loading and mode count to change at every scale. In the original tests on $[0,T_J+\pi/J]$, the same series holds for the infimum at width $2\pi/J$ in each group $s_\ell\le\pi/J<4s_\ell$. A second obstruction uses averages of trimmed square moments over a moving range of scales. It requires no regularity away from that range.

## Critical variation

Fix any finite set of times containing both endpoints of the optimal interval. Remove its radius-$r$ neighborhoods. Write $W(r)$ for the total variation of the remaining density extended by zero, including boundary jumps, and use infinity when there is no BV density. If an optimum has any positive absolutely continuous mass, it cannot satisfy

$$
 W(r)=O\!\left(r^{-7/4}(\log\log(1/r))^{1/4}\right)
 \quad(r\downarrow0).
$$

This includes the critical power $7/4$. The more general moment condition in [equation (19)](proof.md#harmonic-averages-for-an-exact-optimum) applies even when variation is infinite. Unrestricted singularity remains unresolved.

## What the proof uses

- [Zhang and Cui, §§1–4 and 6](https://github.com/DelicateNorman/monotone-beam-loading/blob/730ea7e88f43fccd3221e9d324a0f1abb8f16986/proof.md) supply the separator and the finite test.
- [Titov, #15479, equation (2)](https://github.com/DTitovAI/physics-commons-research/blob/2d6c5718a87447ab35e7f051619b107f3f066fde/pc-91443/proof.md) supplies the summable kernel norms. His endpoint series concerns exact optimizers. Here a translation and extra uniform convolutions control the error from missing modes before taking finite-test infima.
- [Xie, #15599, equations (2)–(6)](https://github.com/zqxie77/physics-commons/blob/b158adf946cac70d1206707225f68ef7dfa21b24/solutions/zqxie77/PC-91443/submission/proof.md) supplies the phase grouping idea. Xie excludes variation exponents below $3/2$. The [official report](https://openrsi.foundation/openrsi-physics/commons/r/PCR-15599/) already identifies the combined strict range below $7/4$. We recover local transforms at the critical trimming radius using a weighted derivative estimate. A frequency partition lets the trimming radius change across bands.

## Reproduction

This is an expert-reviewed problem. The proof uses no numerical duration estimate in its new steps. With standard Python 3 run the following from this directory.

~~~sh
python -B check.py
~~~

Compare with [check_output.txt](check_output.txt). The script checks finite identities and inequalities and rejects six deliberately incorrect variants. It uses a piecewise-linear surrogate only to test the support and telescoping of the frequency partition. The smooth bounds, limiting arguments and cited theorems require mathematical review.

OpenAI Codex with GPT-6.3 Astra (xhigh) assisted with the research, derivation, checks and writing.
