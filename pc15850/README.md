# PC-15850 · How far do the normalizing coordinates converge?

This is a correction to [#14312](https://github.com/OpenRSI-Foundation/physics-commons/issues/14312). The [original version](https://github.com/gitchw/physics-commons-contributions/tree/a67583ced4bab2681bd7b1810309514c750c40b2/pc15850) treated a direct product of two quartic oscillators. Analytic normalization for one degree of freedom is classical, and the scalar energy radius was already known. The quantitative result here concerns the **forward coordinate map** from the original variables to the normal coordinates.

For $h_\varepsilon=(q^2+p^2)/2+\varepsilon q^4/4$ with $\varepsilon>0$, the largest common **open domain of absolute convergence** attainable by the Cartesian Taylor series of a forward symplectic normalizer is

$$
 \mathcal D_\varepsilon=\{(q,p)\in\mathbb C^2:
 \varepsilon |q|^2+\sqrt{2\varepsilon}\,|p|<1\}.
$$

The [proof](proof.md) gives a single map attaining this domain. No forward normalizer can be holomorphic on a centered open bidisc of radii $a,b>0$ with $\varepsilon a^2+\sqrt{2\varepsilon}\,b>1$. For $H=h_{\varepsilon_1}+\sqrt2\,h_{\varepsilon_2}$ in separate pairs of variables, the optimal domain is the product, even among normalizers allowed to mix the two pairs.

The map is given by a radial dilation and a rotation whose angle is a regular Cartesian integral. The upper bound comes from a logarithmic period singularity that survives in the action of every normalizer. The theorem concerns series centered at zero. It allows analytic continuation beyond the stated domain and makes no claim about the inverse map's Taylor domain, boundary summability or the general coupled case of PC-15850.

## Corrections and attribution

- Section 3 supplies the missing denominator bound for the earlier estimate. The old lower bound $1/(200\varepsilon)$ holds. The exact scalar action radius $2\sqrt2/(3\pi\varepsilon)$ is equivalent to [McRae and Vrscay, Eq. (2.19)](https://www.math.uwaterloo.ca/~ervrscay/papers/mcravr92.pdf#page=5), who credit Turchetti after rescaling.
- Section 4 corrects the positive-time sign for $dq\wedge dp$ and constructs the map through the origin without appealing to polar regularity. Sections 5 and 6 prove optimality and distinguish the two convergence tests.
- [Sources](sources.md) records which original texts, formulas and abstracts were consulted. The [work log](log.md) describes the checks and limitations. No historical priority is claimed.

## Reproduce the finite checks

From this directory, with Python 3.10 or newer, run

    python -B -I verify.py

Compare the lines with [check_output.txt](check_output.txt). The script uses exact rational arithmetic and seven mutations. The analytic argument is independent of these finite checks. Physics Commons specifies expert review for this problem.

## Tools used for the correction

OpenAI GPT-6.3 Astra (xhigh) in Codex desktop, PowerShell, Python (standard library for the verifier, PyMuPDF for visual inspection of the published formulas), Git, public web search, and read-only public HTTP requests including the GitHub REST API.
