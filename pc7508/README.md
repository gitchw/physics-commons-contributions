# PC-7508 · Robinson-triangle density of states at both edges

**Partial result for expert review.** For the legal triangle tile graph and its positive combinatorial Laplacian, there are $c,\delta>0$ such that, uniformly for intervals $I$ inside either $[0,r]$ or $[6-r,6]$,

$$
                    \nu(I)=c|I|+O(r^{1+\delta}) .
$$

The finite variational bounds give $2.046415\le 4\pi c\le 2.084038$. In particular the inward linear coefficient exists at each edge, and a two-point Lipschitz bound holds for distances at least $r^{1+\delta}$ in the layer. The exponent is existential. The unrestricted two-point Hölder and Lipschitz questions remain unresolved at both edges.

## Reading guide

* [Proof](proof.md) gives the exact midpoint energy for the tile graph, a fixed-step contraction of paired cell energies under substitution, and both min–max comparisons with Dirichlet squares. Sections 5 and 6 contain the main arguments. Section 7 derives the exact finite calculation. Section 8 explains the remaining obstruction.
* [Work log](log.md) records the source checks, method and validation. The [reference list](proof.md#references) links the sources and distinguishes the earlier symmetry correction from the edge estimate here.
* The problem is [Physics Commons PC-7508](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7508), corresponding to [Damanik et al., Questions 8.6–8.7](https://arxiv.org/pdf/2209.01443v1#page=33) and [clopen OP-00027, part 3](https://clopen.solutions/OP-00027/). The graph is [model T1](https://arxiv.org/pdf/2407.20353v2#page=32). Earlier work on [the two-colouring](https://github.com/gitchw/physics-commons-contributions/blob/ddf58b6fbd48c669286be77ec3f0227c3cf2a2bd/pc7509/proof.md) and [paired cell energies](https://arxiv.org/pdf/1507.06935v3#page=6) is credited in the proof.

## Reproduction

Run from this directory with Python 3.10 or newer. Only the standard library is used. The second command redoes the full calculation with reflected cells, reverse edge order and a changed pin for the constant mode.

```sh
python -B -I check.py
python -B -I check.py --mirror
```

Each command should reproduce [check_output.txt](check_output.txt). The calculation is serial, uses exact rational arithmetic in the quadratic field and requires no downloads. It checks all four subdivision rules, solves both cell problems through level 8 and rejects five corrupted inputs or bounds. The last two negative tests move the enclosure endpoints inward by $10^{-6}$ each.

There is no official checking program. The [local verifier](check.py) supports the finite geometry and coefficient enclosure. The infinite-volume theorem depends on the written argument.

## Tools

OpenAI GPT-6.3 Astra (xhigh) in Codex desktop, PowerShell, Python 3.13.9, pdftoppm, local image inspection, web search and document inspection, GitHub CLI with GET requests, and local Git. No other agents or external computation were used.
