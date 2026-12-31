# PC-14360 · Action transport from a finite neighborhood of the figure-eight

**Partial result.** In the planar equal-mass problem at the orbit's energy and zero angular momentum, an open set inside the linear canonical ball of radius **0.00870** gains more than **0.061** in the second action in **79 iterations of $P^3$**. Every one of those iterations increases that action by more than $2\cdot10^{-7}$. All pair distances stay above 0.049 over this segment, in units with initial reference separation 2.

For any prescribed $\Delta>0$, one can choose such a set with an action gain above $\Delta$ by **iteration 80** and four-volume at least $4\cdot10^{-200}/\sqrt{1+\Delta}$. The final crossing approaches a binary collision as the threshold increases. Each witness remains collision-free up to that crossing. The unbounded tail concerns the specified linear action in the section chart.

**What remains open.** The radius has a positive lower limit. These segments do not establish instability from arbitrarily small perturbations, infinite-time diffusion, or a result for the other eight orbits.

## How to use the certificate

[Proof and time bound](proof.md) · [Verification output](check_output.txt) · [Methods log](log.md) · [Verifier](verify.py)

Run from this directory with standard CPython 3.10 or newer, using binary64 floats for trial steps and frames.

```text
python -B verify.py
```

Allow several minutes on one core. No downloads or third-party packages are needed. The native assessment for this problem is expert review. The included script checks the new trajectory enclosures, action bounds and six negative controls. It takes the earlier figure-eight frame as external data, detailed in Section 2 of the proof.

The rows count **laps remaining** to the terminal syzygy. Read from row 80 toward row 1 for the forward dynamics. A few consequences follow.

| Starting ball radius | Required increase | Upper bound in laps |
|---:|---:|---:|
| 0.00870 | 0.00065 | 70 |
| 0.00870 | 0.061 | 79 |
| 0.00870 | any positive threshold | 80 |
| 0.01000 | any positive threshold | 73 |
| 0.02000 | any positive threshold | 28 |

The construction starts with an open family of near-binary syzygies, solves the energy and angular momentum constraints exactly and follows the family in reverse time. Levi-Civita variables resolve the near-binary end. Integer polynomial enclosures then verify 480 consecutive transverse crossings. Reversing velocities recovers the desired forward flights.

## Sources and scope

* [Physics Commons PC-14360](https://openrsi.foundation/openrsi-physics/commons/p/PC-014360/) and [Richard Montgomery, Four Open Questions for the N-Body Problem, p. 99](https://www.crm.cat/wp-content/uploads/2022/06/bookQ-copy.pdf#page=99) give the open question.
* [Kapela and Simó](https://arxiv.org/abs/1105.3235), [Sonny's report](https://gocheckyourself.org/work/gcy-p75-3body-dual-kam-v1/) and [the Zenodo deposit](https://zenodo.org/records/24634224) concern KAM stability or its hypotheses.
* [Luciano Lilloy, #15294](https://github.com/OpenRSI-Foundation/physics-commons/issues/15294) supplies the [pinned reference frame and normalization](https://github.com/PythonSwapCoin/figure-eight-stability/tree/819e316eec7e7185aafad97afed57c4b257641a6). Rounded center and frame data are adapted from that work with attribution under CC BY 4.0. Both that result and [#16007](https://github.com/OpenRSI-Foundation/physics-commons/issues/16007) address lower bounds on confinement time in [PC-14359](https://openrsi.foundation/openrsi-physics/commons/p/PC-014359/). The present upper bounds come from actual orbits.
