# PC-11030 · Finite exceptional set for analytic vacuum T³-Gowdy data

**Partial result.** For every real analytic set of constrained Gowdy data on a regular areal slice, all spike-affected normal labels are confined to finitely many symmetry tori. Their volume on the reference slice is zero. On compact quotient arcs outside this finite set, normalized spatial derivatives of the Hubble-normalized state decay by a separate estimate.

[Read the proof](proof.md). The key steps are analytic control of a matrix current at zero reduced velocity and a one-sided zero-set argument for the inverse transformations. A periodic cubic-zero example falls outside the nondegenerate regular class of Ringström. The result assumes Gowdy symmetry and analytic Cauchy data. The question for generic unrestricted vacuum data remains open.

## What is added

Ringström gives the cone limits and the pointwise reduction used here, as well as a generic regular class within smooth Gowdy. This proof controls the exceptional set for **all analytic regular-slice data**, with integer velocities and degenerate zeros allowed. Smooth solutions with complicated zero sets were already discussed by Chae and Chruściel. The example illustrates the scope. No priority is claimed for generating spikes by transformations or for the generic smooth Gowdy result.

## Reproduction

From this directory, with Python 3 and its standard library, run

    python -B -I -S check.py

Compare standard output with [check_output.txt](check_output.txt), ignoring platform line endings. [check.py](check.py) uses exact rational first derivatives built from wave-map second derivatives and tests seven deliberate errors. Its finite checks do not certify the infinite-time estimates or the measure argument. The official verification method is expert review. See [log.md](log.md) for the dated checks.

## Sources and comparison

- **PC.** [Physics Commons PC-11030](https://openrsi.foundation/openrsi-physics/commons/p/PC-011030/). [A. A. Coley, Open problems in mathematical physics](https://arxiv.org/pdf/1710.02105), discussion around P15.
- **R.** [H. Ringström, Strong cosmic censorship in T³-Gowdy spacetimes](https://annals.math.princeton.edu/wp-content/uploads/annals-v170-n3-p04-p.pdf), Annals of Mathematics 170 (2009), §§1.3–1.4, Proposition 1, Definitions 2–4, Theorem 2. This is the pointwise input and the comparison class.
- **U.** [C. Uggla, H. van Elst, J. Wainwright and G. F. R. Ellis, The past attractor in inhomogeneous cosmology](https://arxiv.org/pdf/gr-qc/0304002), §§2–3.
- **A.** [L. Andersson, H. van Elst and C. Uggla, Gowdy phenomenology in scale-invariant variables](https://arxiv.org/pdf/gr-qc/0310127), §3.
- **CC.** [M. Chae and P. T. Chruściel, On the dynamics of Gowdy space times](https://homepage.univie.ac.at/piotr.chrusciel/papers/gowdy/grqc.pdf), §3, especially the discussion between (3.19) and (3.20).
- **RW.** [A. D. Rendall and M. Weaver, Manufacture of Gowdy spacetimes with spikes](https://arxiv.org/abs/gr-qc/0103102).
- **KR.** [S. Kichenassamy and A. D. Rendall, Analytic description of singularities in Gowdy spacetimes](https://arxiv.org/pdf/1709.09710), equations (5)–(7), Theorem 1 and periodicity discussion. Used to supply the example only.
- [D. Garfinkle and F. Pretorius, Spike behavior in the approach to spacetime singularities](https://arxiv.org/pdf/2010.01399) and [W. Li, BKL bounces outside homogeneity](https://arxiv.org/pdf/2408.12427) address profiles and bounce dynamics.
- [D. Zhao, Counting BKL bounces in vacuum Gowdy spacetimes](https://arxiv.org/pdf/2612.34109) concerns prescribed finite bounce counts on a common arc.

### Nearby Commons work inspected for scope

- PC-21 [#1964](https://github.com/OpenRSI-Foundation/physics-commons/issues/1964) and [review #1974](https://github.com/OpenRSI-Foundation/physics-commons/issues/1974) concern finite trains. See the [revised proof](https://github.com/bochencs/pc0021-bkl-gowdy-finite-bounce-train/blob/16409667a906c25a4de6a3a27f38359fbb1f55a0/PROOF.md) and [reviewed version](https://github.com/bochencs/pc0021-bkl-gowdy-finite-bounce-train/blob/d82308429513f3f76ab50a34dd7a5a62770bc4c5/PROOF.md).
- PC-11029 [#16137](https://github.com/OpenRSI-Foundation/physics-commons/issues/16137) and [#16157](https://github.com/OpenRSI-Foundation/physics-commons/issues/16157) concern recurrence in particular vacuum examples. See the [periodic construction](https://github.com/sultan11th/physics-commons-research/blob/d7d941145cd9fe437f3d0f21971fbffc1aa3477d/pc-11029/proof.md) and [aperiodic construction](https://github.com/gitchw/physics-commons-contributions/blob/58b299702152b19e845077d90e05fb1fd88a5342/pc11029/proof.md). The latter also reports a dimension result for inhomogeneous pointed limits in that example.

None of these issue submissions is a proof dependency. No earlier submission for PC-11030 was located in the checked records.

## Assistance

Codex assisted with literature search, analysis, writing and local verification. No trajectory is included. There has been no independent expert review of this manuscript.
