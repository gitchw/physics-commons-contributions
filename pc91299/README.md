# PC-91299 · The six-ion ground state at transverse softening

For six identical Coulomb ions the first transverse softening occurs at **exactly the global threshold**, $g_6=b_6$. At this stiffness the straight chain is the unique ground state up to relabeling. Arbitrary axial relaxation, repeated axial projections and any finite number of equally confined transverse coordinates are allowed.

This is a computer-assisted partial result for [PC-91299](https://openrsi.foundation/openrsi-physics/commons/p/PC-091299/). No other size is claimed.

## What establishes the result

Read [the proof](proof.md) together with the [exact checks](verify.py). All competitors reduce to a cube in five ordered axial gaps. Positive matrix supports remove all transverse coordinates on 3,259 boxes. Seven boxes around the physical chain use an analytic estimate that cancels the leading change of the support in the soft mode and bounds its coupling to the other modes. Section 5 gives a quantitative lower bound involving squared axial strain and the fourth power of the transverse norm.

## Reproduce the checks

From this directory use Python 3.10 or later. Verification uses the standard library alone. The recorded run used CPython 3.13.9.

~~~text
python -I -B verify.py
python -I -B audit.py
python -B negative.py
~~~

Compare the concatenated output with [check_output.txt](check_output.txt). The problem uses expert review. These are author checks, and the reductions and local inequality require reading the proof.

- [verify.py](verify.py) checks equilibrium and spectral enclosures, the local constants, every node in [tree.json.gz](tree.json.gz) and every supported box using integers or exact rational arithmetic.
- [audit.py](audit.py) rechecks the cover by a separate implementation using centered matrices, determinant expansion and 104,288 exact corner comparisons. It uses the coarser reference intervals certified by the primary check.
- [negative.py](negative.py) tests 12 ways to invalidate the data or the partition. The last command imports the adjacent verification module.
- [log.md](log.md) gives the work record, limitations and software disclosure.

The supplied gzip file has SHA-256 `b48de077f2714693061eac87e6d7983f1ea036023052a5502e213953d2fc0886`. Its mathematical content is checked directly.

### Optional regeneration

In a separate copy of this directory run `python -B build.py` with NumPy (tested with 2.3.5), then run the three verification commands again. This replaces the copy of the tree. The generator proposes reciprocal distances using a projected iteration in the axial box and the cone of positive semidefinite transverse Gram matrices. It rounds down after a spectral scaling step, then calls the exact verifier. Different numerical libraries may propose different trees. No convergence assumption or floating-point comparison is used in the proof.

## Prior work and sources

- Xinglang Zhang and Zhiqing Cui posed [the question in #11850](https://github.com/OpenRSI-Foundation/physics-commons/issues/11850). Their [fixed proof](https://github.com/DelicateNorman/ion-chain-escape/blob/9adea2ea7440351cfd4631133430c65842bb3ed8/proof.md) treats sizes through five, gives the scalar factor $64/27$ and reports a six-ion threshold check.
- Yue Ma's [#13049](https://github.com/OpenRSI-Foundation/physics-commons/issues/13049) gives a [small-amplitude barrier](https://github.com/yuema137/physics-commons-tasks/blob/284af7465663786a392b4fb0694cf0b6b7b30690/results/pc-091299-transverse-barrier/ion-escape-strip.md) for sufficiently large chains. Feng-Yuan Kuang's [#13678](https://github.com/OpenRSI-Foundation/physics-commons/issues/13678) gives a [uniform ratio improvement](https://github.com/fykuang02/open-problem/blob/050bef9d1fa51f02db67c54406dfb4814b1e0de6/problems/PC-91299/README.md). A [review by u9lyfish](https://github.com/OpenRSI-Foundation/physics-commons/issues/13678#issuecomment-8191207762) also reports a factor below 2.09.
- Zongzheng Zhang's [#13938](https://github.com/OpenRSI-Foundation/physics-commons/issues/13938) gives a [large-chain argument](https://github.com/ZZongzheng0918/OpenRSI-Physics/blob/229e08d8b673873659216959738971e3d47525e0/proof.md) and [extension to 30,000](https://github.com/ZZongzheng0918/OpenRSI-Physics/blob/229e08d8b673873659216959738971e3d47525e0/advance18.md). A [review by u9lyfish](https://github.com/OpenRSI-Foundation/physics-commons/issues/13938#issuecomment-8194249393) reports an extension to 27,000. The idea of matrix supports on axial boxes comes from the [six-site window](https://github.com/ZZongzheng0918/OpenRSI-Physics/blob/229e08d8b673873659216959738971e3d47525e0/unified9_window.md). The present certificate uses the actual six-ion trap and a new near-chain estimate. It does not use the window's tree, constants or transport theorem.

The earlier results are cited for attribution and scope. The six-ion comparison is self-contained.
