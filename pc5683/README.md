# PC-5683 | Immediate loss of BV for open Riemann data

**Proposed full solution.** Fix $p(v)=1-\exp(-v)$ and use the mechanical entropy in [PC-5683](https://openrsi.foundation/openrsi-physics/commons/p/PC-005683/). Every step with

$$
1<v_L<5/4,\qquad |u_L|<1/16,\qquad
7/4<v_R<2,\qquad |u_R-1|<1/16
$$

admits a bounded weak solution with positive volume and infinite spatial variation of **both** components at **every** positive time. This is one explicit box inside the larger open set proved in the paper. The solution has the strong initial trace and dissipates entropy on two rays. On a further nonempty open subset of the larger set we also construct energy-conserving solutions. Each constructed slice fails local $W^{s,1}$ regularity for all $0<s<1$.

## What the construction adds

[Lorent and Peng](https://arxiv.org/pdf/2612.47080v1) developed the energy-preserving filling method. Their Corollary 8.1 gives nonuniqueness for equal exterior volumes. Here two outgoing rays match independent exterior states. Inside their wedge, each group of four rays fixes two different spatial means that survive all subsequent fillings. These differences give variation bounds even on the weak-star continuous slices at exceptional times.

- [Main proof](proof.md) gives the open region, entropy balance, conservative variant and every-time slice argument.
- [Filling lemma](filling.md) derives the needed special case of the Lorent–Peng construction, including the passage to an exact gradient.
- [Methods and verification](log.md) records the prior-art checks, sources, calculations and limits.

The open-data example in [Krupa’s journal article](https://www.researchgate.net/publication/403698095_Non-Uniqueness_and_BV_Blowup_for_Vacuously_Liu-Admissible_Solutions_to_P-System_Via_Computer-Assisted_Proof) uses vacuous shock admissibility and fails the specified entropy criterion. [Krupa’s later preprint](https://arxiv.org/pdf/2609.09353) rules out finite $T_N$ configurations in the genuinely nonlinear setting. The splitting here uses increasingly fine approximations with no finite cycle of physical states.

## Reproduction

Read the two proof files for the existence argument. To reproduce the auxiliary arithmetic checks from this directory, run

```sh
python -B check.py
```

[check.py](check.py) uses only the Python standard library. Compare its stdout with [check_output.txt](check_output.txt). It tests the box bounds, jump algebra, matching, prescribed averages, splitting and Taylor cancellations, including five intentionally incorrect variants. The official review is by experts. This script cannot certify the analytic proof.
