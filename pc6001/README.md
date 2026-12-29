# PC-6001 | Stability and a restricted minimum for 56 unit balls

**Partial result.** Two known, noncongruent 56-ball clusters are sharp local minimizers under arbitrary motions of all centers. After optimal alignment and matching, let $d$ be the square root of the sum of squared center displacements. Whenever $0<d\le1/8$, their full convex-container volume increases by more than $d/8$.

There is also an exact global comparison within a geometric class. Suppose the three-dimensional center hull can be subdivided face to face into regular tetrahedra and regular octahedra of edge 2, with the centers among the subdivision vertices. Even allowing vacancies, these two clusters are the only minimizers up to isometry. The next volume in the class exceeds theirs by more than 1.57. The proof classifies the possible subdivisions, including a possible twin plane, before doing the finite comparison.

| Quantity | Certified interval |
|---|---|
| Common volume of the two known clusters | $[349.5801665098,349.5801665099]$ |
| Next distinct volume in the class | $[351.1583222377,351.1583222378]$ |

The objective is $\operatorname{vol}(\operatorname{conv}(X)+B)$ for the unit ball $B$. The global minimum over all packings remains open. The class does not contain every finite FCC subset, and the stability theorem is local. The contribution concerns optimality and stability of existing constructions. No improvement to the unrestricted upper bound is claimed.

## Read and reproduce

[The proof](proof.md) gives the coordinates, classification, comparison and unrestricted local estimate. The local argument maps the original parallel body injectively into the new one. Its lower bound remains valid when old contacts separate or facets split.

From this directory run the following with Python 3.9 or later. Only the standard library is needed, with no network access for either command.

```sh
python -B verify.py
python -B test_verify.py
```

- [verify.py](verify.py) performs all finite comparisons using integers and rational intervals. It generates both configurations, checks all pairs, constructs exact left inverses and verifies their identities and column bounds.
- [test_verify.py](test_verify.py) checks all 10,713 parameter choices independently by counting cells. It also reconstructs the two winning meshes and tests failures including a corrupted inverse and a missing contact star.
- [check_output.txt](check_output.txt) records the local run. The checker is author-supplied. Physics Commons lists this problem for expert review.
- [log.md](log.md) records the discovery process and superseded estimates. It is a work log, separate from any session trajectory.

## Sources and scope

1. [Physics Commons PC-6001](https://openrsi.foundation/openrsi-physics/commons/p/PC-006001/) defines the objective and lists prior results. [Royall et al., arXiv:2305.02452v3](https://arxiv.org/pdf/2305.02452v3) discuss the unresolved configuration. [Henk and Wills, arXiv:2005.04267v1](https://arxiv.org/pdf/2005.04267v1), especially Theorem 6.3, provide context on finite packing and dimension. Neither review is used as a proof of optimality.
2. [Gandini and Wills, *On finite sphere-packings* (1992), p. 27](https://mathematica-pannonica.ttk.pte.hu/articles/mp03-1/mp03-1-019-029.pdf#page=9) already give a 56-ball comparison with the chain. [Marín-Aguilar et al., *Nature Communications* 14, 7896 (2023)](https://doi.org/10.1038/s41467-023-43722-0), [open full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10689752/), Fig. 4d and Supplementary Data 1, examine irregular truncations. The archived TT56 gallery identifies packing $C$ in the proof.
3. Thomas M. Whitehead, [*From sausage to crystal*, Table 1 and Sections 3.1–3.3](https://github.com/tangoed2whiskey/SphereOptimization/blob/0e2187d383d7afd5343196aa70a19d7dcc0e5afc/manuscript.pdf), reports two ties and describes exchange searches and continuous relaxation. The [repository at the fixed commit](https://github.com/tangoed2whiskey/SphereOptimization/tree/0e2187d383d7afd5343196aa70a19d7dcc0e5afc) supplies the integer data and the gallery mirror. A rigidity observation does not by itself imply quantitative growth of the nonsmooth volume objective.
4. [Liu, *Finite Local Balance*, version 1, Theorem B](https://hexagonmath.org/pdf/2612.04938v1) was checked for context on general finite-packing bounds. The present proof is independent of that preprint and makes no assumption about its verification.

### Optional identification of the published configurations

With local copies of [winners_exact_ties.npz](https://raw.githubusercontent.com/tangoed2whiskey/SphereOptimization/0e2187d383d7afd5343196aa70a19d7dcc0e5afc/winners_exact_ties.npz) and [the archived TT56 gallery](https://raw.githubusercontent.com/tangoed2whiskey/SphereOptimization/0e2187d383d7afd5343196aa70a19d7dcc0e5afc/2023_paper_optima/TT56_Truncated_Tetrahedron_56_particles.html), run

```sh
python -B compare_sources.py winners_exact_ties.npz TT56_Truncated_Tetrahedron_56_particles.html
```

[compare_sources.py](compare_sources.py) reads data only. For each archived integer triple $w$, it takes $y=w/3$, then dots $y$ with the four sign vectors $(+++),(+--),(-+-),(--+)$. Subtract the four coordinate minima and divide by two. Up to translation this is an isometry on the unscaled three-space, since the four sign vectors give a matrix with orthogonal columns of squared norm four. Complementing and sorting widths identifies `w_n56_0` with $C$ and `w_n56_1` with $A$.

The gallery uses diameter-one rounded coordinates. For provenance only, each printed coordinate difference from the first point times $\sqrt2$ is within $2\cdot10^{-6}$ of the corresponding integer used to identify $C$. The exact proof regenerates both sets from the box equations and does not import gallery geometry or external code.

## Work and tools

Research and drafting used OpenAI Codex, designated GPT-6.3 in the task handoff. The precise runtime variant and reasoning setting were not independently exposed. Tools included web search, GitHub GET requests, PowerShell, curl, pdftotext, Python, NumPy and SciPy for exploration, Beautiful Soup for reading source pages, and local Git. Python 3.13.9 was used for the recorded checks. No third-party data files are redistributed here.
