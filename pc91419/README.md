# PC-91419 | The normalized loss tends to zero

A fixed 22-rod network beats the leading loss of the single-chain class of Zhang and Cui. Let $B=2r-2\sqrt r$. For every sufficiently large real $r$, the two-branch construction gives $B-R=(16+o(1))r^{-1/4}$. With more branches one gets $B-R=(1+o(1))r^{-1/2}(\log r)^2$.

Together with Zhang and Cui's unrestricted bound $R_*\le B+O(r^{-1/2})$ this proves

$$
\lim_{r\to\infty}\frac{r^{1/4}}{\log r}(B-R_*)=0 .
$$

The [proof](proof.md) assigns a geometric sequence of ratios along a shared path and a matching sequence of temperature steps on the branches. Sections 2–3 construct both equilibria with the same rods. Sections 4–5 control the error even as the number of branches grows. Section 6 derives the known upper bound for completeness. The two loss equivalents concern specific designs. The sharp next term of the unrestricted optimum is undetermined.

## Reproduce the finite checks

Run the following command from this directory with Python 3.13 and the standard library.

```sh
python -B -I verify.py
```

Compare with [check_output.txt](check_output.txt). The generator uses the scaled ratios. The audit takes only the physical temperatures, materials, factors and endpoints, integrates the original three conductivity functions and checks every signed node balance exactly. It also checks connectivity, current directions, the sample loss bracket and the path bound. Eight corrupted samples must fail for the intended reasons. A separate small-contrast check exercises a geometry guard.

The table uses $r=k^{2N}$ and $P=2N^2 k^{-N}(k-1)^2/k$. Its eleven rational examples illustrate the formulas at finite parameters. The theorem and the passage to the limit use the written argument. Physics Commons lists the problem for expert review. The [proposers' witness checker](https://github.com/DelicateNorman/thermal-chain-loss/blob/672dce615fcd25a436e44e0ca2b01f38ddf378e7/check.py) was read for context and targets a different input format with $r=n^6$.

## Sources and scope

- [PC-91419](https://openrsi.foundation/openrsi-physics/commons/p/PC-091419/) and [proposal #14056](https://github.com/OpenRSI-Foundation/physics-commons/issues/14056) specify the problem.
- [#9163 and the review introducing the chain](https://github.com/OpenRSI-Foundation/physics-commons/issues/9163#issuecomment-8110395926) addressed the earlier scale.
- X. Zhang and Z. Cui, [The first loss in a thermal rectifier](https://github.com/DelicateNorman/thermal-chain-loss/blob/672dce615fcd25a436e44e0ca2b01f38ddf378e7/proof.tex), Sections 2–3 and 4–9, give the upper bound, the single-chain analysis and the limitation of reverse-temperature weights alone.
- X. Zhang and Z. Cui, [#10747](https://github.com/OpenRSI-Foundation/physics-commons/issues/10747) and [fixed-contrast note](https://github.com/DelicateNorman/fourier-network-limit/blob/32abbcb7bf6d7e14226aeba3c4c6fc2b6d914d7b/proof.md), Sections 12–14, give the branch topology and flow matching. [#11442](https://github.com/OpenRSI-Foundation/physics-commons/issues/11442) and [#11471](https://github.com/OpenRSI-Foundation/physics-commons/issues/11471) concern finite attainment at fixed contrast.
- For background only, [#8500](https://github.com/OpenRSI-Foundation/physics-commons/issues/8500) links to Chenyang Lv's [original supplement](https://assets-eu.researchsquare.com/files/rs-11058050/v1/44bc30e69f5ab82f52511e33.zip). Its `certificates/critical.json` has the $r=4$ data. The [abstract](https://api.openalex.org/works/W7213456762) and supplement were accessible. The manuscript PDF was unavailable here, and no theorem from it is needed. [Shih et al.](https://arxiv.org/pdf/1410.5219) study two segments.

The [work log](log.md) records the public methods and verification. OpenAI Codex (gpt-6.3-astra, xhigh) assisted with research, proof, implementation and writing.
