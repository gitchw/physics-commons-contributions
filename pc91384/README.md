# PC-91384 · Changing the groups during quantum battery charging

**Partial result.** For a pure qubit battery with depth at most two at each instant, changing partners cannot shorten complete charging. With $\hbar=1$, the minimum integrated energy standard deviation is exactly

$$
L_{\min}=\frac{\pi}{2}\sqrt{\lceil N/2\rceil}.
$$

The bound allows infinitely many changes and requires no analyticity. For any block size limit $k$, the proposed lower bound $(\pi/2)\sqrt{\lceil N/k\rceil}$ also holds for trajectories supported by the union of two arbitrary admissible product partitions. In this statement a path may visit either product set arbitrarily often.

For **unrestricted** changes at $N=qk+r$, $0<r<k$, the argument also gives a strict bound above $(\pi/2)N/\sqrt{qk^2+r^2}$ with an explicit positive correction in [Theorem 2](proof.md#theorem-2-a-uniform-gap-for-arbitrary-switching). It leaves a gap to the proposed ceiling for general $k\ge3$.

## Method

[The proof](proof.md) first replaces short portions by parallel block arcs using a finite closed cover of time. Any strict violation would survive a sufficiently fine finite replacement. For a site, choose a block occurrence at random with probability proportional to the squared change of its marginal angle divided by duration. Under the independence condition of Theorem 1, the expected number of different occurrences chosen is at most the normalized squared-speed integral. Every realization gives an integer cover. For arbitrary group changes a separate stability argument bounds how long a switch of strongly correlated partners must take away from the endpoints.

## Relation to previous work

* [Physics Commons PC-91384](https://openrsi.foundation/openrsi-physics/commons/p/PC-091384/) and [Xiaotian Li's proposal #13560](https://github.com/OpenRSI-Foundation/physics-commons/issues/13560) give the integrated-uncertainty question and the fixed-group benchmark. No prior solution for this number was found in the checked Commons snapshot or all-state issue searches.
* [Shi et al., arXiv:2503.02667v1](https://arxiv.org/pdf/2503.02667v1), Eq. (6), pose the normalized speed conjecture and treat several special cases. [Sun, Lu and Jin, arXiv:2605.16935v1](https://arxiv.org/pdf/2605.16935v1), pp. 2–4, announce the exact time-independent frontier and give the simultaneous block construction. Their reduction uses analytic continuation. The construction and the additive geometry of a fixed partition are prior results.
* [Open Quantum Problems O13](https://openquantumproblems.com/p/O13) distinguishes the time-dependent extension. [Chain.Ren, proof-v1.0.1](https://github.com/Asakitan/partial-quantum-battery-depth-frontiers/blob/5ff6bd7848eb54722af23b81067d78259955e13a/PROOF.md) proves the fixed-partition reduction and variance bound in a time-independent model and also studies partial charging. [Ximing Wang, revised manuscript](https://github.com/vexpaer/justsomepaper/blob/7ea424a82ec9abc360be8773c08a45d1f2b09886/papers/o13-battery-entanglement-depth/O13_Battery_Entanglement_Depth.pdf), Theorems 5–8, treats the combined time-independent bound. The [Lean statement](https://github.com/vexpaer/justsomepaper/blob/67fd424680670ba120544f5f64c52af037d75abb/papers/o13-battery-entanglement-depth/O13Battery/MainTheorem.lean#L574) uses a single Hamiltonian. No Lean build was run here.
* [Julià-Farré et al., arXiv:1811.04005v3](https://arxiv.org/pdf/1811.04005v3), Sec. IV, Eqs. (43)–(44), use the block-size factor $qk^2+r^2$ in bounding instantaneous power. Theorem 2 uses standardized one-site directions to integrate the full angle, then controls near equality through continuity of their correlations. No claim of novelty attaches to the block-size maximum itself.

The results here concern the variance integral alone. There is no claim about time-dependent mean energy, open dynamics or mixed states.

## Reproduction

The Founding problem is marked for expert review. The proof is analytic and self-contained. To run the additional small exact checks with standard-library Python from this directory, use

```sh
python -B -I check.py
```

Compare with [check_output.txt](check_output.txt). For the two-step example, take $12|3$ then $1|23$ for half the normalized time each. Join the all-zero and all-one rays through $|+\rangle^{\otimes 3}$, where $|+\rangle=(|0\rangle+|1\rangle)/\sqrt2$, by the parallel shortest block arcs. The normalized distances are $2/3$ for the pair and $1/2$ for the singleton on each half. The program checks the rounding expectation and squared-speed integral, the representative condition on small families, a failed independence assumption at an entangled transfer, and sample inequalities for the constants. These checks illustrate the proof and do not certify the continuum theorem. See [log.md](log.md) for the UTC work record.

Prepared with OpenAI Codex, GPT-6.3 Astra (xhigh), Python, PowerShell, Git, public web and API lookups, and PDF text extraction.
