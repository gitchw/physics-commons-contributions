# PC-91629 · A uniform second-order bound for the planar frog front

**Yes.** In the discrete Bernoulli model of [Physics Commons PC-91629](https://openrsi.foundation/openrsi-physics/commons/p/PC-091629/), take the long-time limit at each fixed density. Write $L=\log(1/r)$ and $W=\log L$. The [proof](proof.md) gives

$$
\sup_{\|u\|_2=1}\left|\frac{\mu_r(u)}{\mu_r(e_1)}-1\right|
= O\left(\frac{\log W}{W^3}\right).
$$

The key estimate is a two-term speed expansion, uniform over the same circle,

$$
\frac{\sqrt{L/r}}{\mu_r(u)}
=\sqrt{\pi}\left(1-\frac{\pi^2}{2W^2}
+O\left(\frac{\log W}{W^3}\right)\right).
$$

The second term cancels in the axial ratio. This upper bound on anisotropy need not be sharp.

## Method

A scaled unit of area has $L$ sleepers in expectation away from the origin. A tilted path in a moving strip pays both a cost for its displacement and a cost for staying in the strip. The width at which a high excursion uses up the factor $L$ is close to $W/(2\sqrt\pi)$. Confinement at this width determines the speed correction.

* For the upper bound, cutting a fast ancestry at switches leaves separate sets of frog labels. A product inequality for those sets turns a local excursion estimate into a long-time bound.
* For the lower bound, delayed births and a cap on the number of inspected sites make a strip experiment repeatable. The proof bounds the effect of every previously inspected set, uniformly in its arrangement. Successful tests supply two groups of frogs for further tests.

All sleeper variables in the underlying model remain independent Bernoulli variables. Walks use integer rounds. Brownian motion enters only in a finite-time estimate for tilted mean measures.

## Scope and sources

- [Xiaotian Li's proposal and discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/15875) specify the axial ratio. [Fukushima and Kubota](https://arxiv.org/pdf/2602.07763) give the fixed-density shape theorem in (1.3)–(1.5), the order bounds in Theorems 1.1–1.2 and the scaling question in §1.4.
- [Zixuan He's abstract](https://api.datacite.org/dois/10.5281/zenodo.25258580) claims the leading speed and roundness, and outlines first-discovery counting and blocks with a branching Brownian approximation. The [version record](https://zenodo.org/api/records/25258581) was deleted. The manuscript could not be checked. We claim no priority for the qualitative conclusion or the leading constant. The contribution relative to that abstract is the second term and the uniform error estimate. The proof does not assume He's result.
- [Bérard and Gouéré](https://arxiv.org/pdf/0811.2782), Theorem 1, give a related correction for a branching system with explicit selection. Their theorem is used for context only.

## Reproducible checks

Run from this directory with a standard Python 3 interpreter. No installation, network access or data files are needed.

```sh
python -B -I check.py
```

Compare with [check_output.txt](check_output.txt). The tests enumerate short walks and switches, advance the original process for three rounds, check finite marked-site inequalities and verify exponent margins. Eight deliberately incorrect variants must be rejected. These finite tests do not certify the asymptotic argument. The problem is assigned to expert review and has no official checker.

The [methods log](log.md) records source access, development and checks. OpenAI Codex assisted with the research, mathematical argument, writing and verification.
