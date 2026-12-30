# PC-91342 · Pair statistics of the last growing bubble modes

**Partial result for the [revised Physics Commons question](https://github.com/OpenRSI-Foundation/physics-commons/issues/11443).** Draw only the energy uniformly on $[X,2X]$. For the actual Floquet growth indicators, the second factorial moment measure converges on every pair of the proposed windows, including whole upper tails. With $\mu(I)=\int_I e^{-t}\,dt$,
$$
 \mathbb E[N(I)N(J)-N(I\cap J)]
   =\mu(I)\mu(J)+O_{I,J}(X^{-1/12}(1+\log X)^6).
$$

The highest point $M$ is tight on the proposed scale. If $a\to+\infty$ with $a\le(1/6-\epsilon)\log X$ for fixed $\epsilon>0$, then
$$
 \Pr(M>a)\sim\Pr(N((a,\infty))=1)\sim e^{-a}.
$$
Conditional on this exceedance, $M-a$ tends to an exponential variable of mean one. The fixed-threshold Gumbel distribution and joint Poisson convergence remain open.

## Reading and checking

1. [Proof and precise uniform estimates](proof.md). Sections 3–4 include the harmonic sum over close degrees, the nonzero-sum resonances and the correction for moving arc endpoints.
2. [Analytic appendix](phase.md). Sections C–D show why the Gamma phase supplies curvature after the shared radial factor cancels. Section E controls the infinite remainder in mean square.
3. [Work log](log.md) and [exact algebra checks](verify.py). The argument is analytic. The script checks selected identities and exponent margins and rejects seven deliberately altered cases. It does not verify the analytic estimates or the limiting law.

From this directory, with Python 3.13.9 and SymPy 1.14.0, run

```sh
python -B verify.py
```

The expected transcript is [check_output.txt](check_output.txt). A different Python or SymPy version changes the first line. No data files, numerical integrations or random seeds are needed. The Commons record specifies expert review. The finite trace checker associated with the proposal concerns individual examples.

## Prior work and sources

- [Physics Commons PC-91342](https://openrsi.foundation/openrsi-physics/commons/p/PC-091342/) and [proposal with the revised statement](https://github.com/OpenRSI-Foundation/physics-commons/issues/11443). The [maintainer's comment](https://github.com/OpenRSI-Foundation/physics-commons/issues/11443#issuecomment-8163810884) suggests moments for the earlier location problem.
- Xinglang Zhang and Zhiqing Cui, [main note](https://github.com/DelicateNorman/bubble-floquet-edge/blob/9870acf7c2055736f34df2116267ffcdb6eee324/proof.md) and [addendum](https://github.com/DelicateNorman/bubble-floquet-edge/blob/9870acf7c2055736f34df2116267ffcdb6eee324/edge-law.md). Their contributions include the radial coordinates, the analytically iterated tail estimate, the cubic Weber comparison, the determinant-based phase test and the fixed-threshold first moment. The appendix adapts these arguments with a different cut and derives the additional estimates for pairs.
- NIST Digital Library of Mathematical Functions, [Weber equation](https://dlmf.nist.gov/12.2#E3), [connection normalization and large-variable formulas](https://dlmf.nist.gov/12.14), [Stirling expansion](https://dlmf.nist.gov/5.11#i).
- For the physical convention, S. Hilgenfeldt, D. Lohse and M. Brenner, [equation (2.1)](https://arxiv.org/pdf/chao-dyn/9608005v1), and V. A. Bogoyavlenskiy, [equation (17)](https://arxiv.org/pdf/physics/0009049v1). The free orbit and constants are those of the Commons question.

## Credit and tools

曹皓玮 | 广州工商学院 | | gitchw | solver

OpenAI GPT-6.3 Astra (xhigh) in Codex assisted with derivation, source checking, verification code and writing. Tools used were web search and page reading, PowerShell, curl, GitHub CLI for public GET requests, Python, SymPy and Git.
