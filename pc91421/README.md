# PC-91421 · The restart cost in a polynomial window

For the [critical-density traffic problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091421/), take the stationary mean at each finite ring first. If $N^2p\to\infty$ and $N^2p=o(\sqrt N)$, the per-car delays satisfy

$$
 D_N^F=d_N+p+o(p),\qquad D_N^A=d_N+4p+o(p).
$$

Here $d_N$ is the exact speed-one comparison rate from (5) in [the proof](proof.md). The restart cost is therefore $3p+o(p)$. This extends the diverging window $N^2p=o(\log N)$ in the [proposers' note](https://github.com/DelicateNorman/traffic-restart/blob/8e5bbb9297b96930dd27dc255ed06facf0dea906/proof.md). The unrestricted joint limit remains open in this work.

## Proof guide

* Sections 2–3 derive a projection that charges a new stop and controls its subsequent propagation. They also give bounds on the stationary comparison profile.
* Section 4 relates the derivative of the stationary comparison rate to the covariance of a path maximum with the total mark count. A disjoint-occurrence bound then gives a positive probability of common output slopes in a block of polynomial length.
* Sections 5–6 control all active marks through cyclic total variation. In a typical coupling block their expected count is $O(N^3p^2)$, the source of the additional restriction.
* Sections 7–8 express the two stationary shifts as gains at a time cut. A moment bound justifies counting near-maximal tagged steps in a random walk bridge.

## Reproduction

Read [proof.md](proof.md) for the analytic result. From this directory run the following with Python 3.10 or later, using only the standard library.

~~~sh
python -B verify.py
~~~

Compare with [check_output.txt](check_output.txt), generated using Python 3.13.9. The script checks two-row inequalities against direct car movement, solves small stationary systems over the rationals, and checks covariance, path meeting, variation and reflection formulas. Negative controls include a weaker meeting test that produces false positives. These finite diagnostics cannot establish the joint limit. The problem is assessed by expert review. See [log.md](log.md) for the work log.

## Sources and credit

* Xinglang Zhang and Zhiqing Cui, [proposal #14069](https://github.com/OpenRSI-Foundation/physics-commons/issues/14069) and [fixed proof](https://github.com/DelicateNorman/traffic-restart/blob/8e5bbb9297b96930dd27dc255ed06facf0dea906/proof.md), especially Sections 3–4 and 7–9. They supply the baseline comparison and the one-level bridge count. Their [crossover verifier](https://github.com/DelicateNorman/traffic-restart/blob/8e5bbb9297b96930dd27dc255ed06facf0dea906/verify.py) concerns their finite-parameter limiting expression.
* J. de Gier et al., [Section II](https://arxiv.org/pdf/1907.00636), and C.-J. Fu et al., [equation (3)](https://arxiv.org/pdf/cond-mat/0407275), for the two parallel rules. The proof uses the exact rules in PC-91421.
* J. Černý, [Percolation, Theorem 2.11](https://probability.dmi.unibas.ch/cerny/teaching/percolation.pdf), for the van den Berg–Kesten inequality. Section 4.3 proves the required case.
* D. Schmid and A. Sly, [Mixing times for the TASEP on the circle](https://arxiv.org/pdf/2203.11896), as context for periodic path methods. No mixing estimate is transferred from that model.

OpenAI Codex assisted with research, proof development, writing and the verification code.
