# PC-91379 · A quantitative refinement of Falconi's bound and all equality cases

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091379/) · [Proof](proof.md) · [Methods log](log.md) · [Local output](check_output.txt)

[Yu #13727](https://github.com/OpenRSI-Foundation/physics-commons/issues/13727) treated aligned states. [Falconi v3](https://arxiv.org/abs/2612.40716v3), Theorems 17–18, already proves the unrestricted eleven-dimensional ceiling of $1/4$. His Section 11 leaves equality open in dimensions four to eleven.

**New result.** For arbitrary binary effects and mixed states on complex local spaces of dimensions at most eleven, and for Schmidt number at most eleven in any finite local dimensions, we obtain

$$
\tfrac14-I_{3322}\ \ge\ 2^{-64}(5-C)\ \ge\ 0 .
$$

Here $C$ is the signed correlation part, normalized by $4(1+I_{3322})=C+2\langle Z_A-Z_B\rangle$ with $Z_A=A_1+A_2-I$ and likewise for Bob. Consequently $I_{3322}=1/4$ if and only if $C=5$. [Kaniewski, Section III](https://arxiv.org/pdf/1910.00706) characterized the latter strategies. The full score now has exactly the same maximizers in the stated classes, including mixtures and coherent combinations of matching qubit blocks. A pure state of Schmidt rank eleven cannot attain the bound. Shared randomness is allowed. The coefficient is small and is not asserted optimal.

We certify a loss $2^{-36}(b^2-3/4)^2$ on one diagonal of Falconi's operator $K_b$ and a lower bound on the other diagonal. A separate scalar estimate removes the dependence on the chosen orientation and on the Jordan basis. The proof gives all changes to Falconi's scalar tests. The original threshold and the correlation-only classification are prior results.

## Reproduction

Use Python 3 with the standard library (tested on CPython 3.14.6). From this directory, put these two **unaltered** [v3 ancillary files](https://arxiv.org/abs/2612.40716v3) in an input directory named `anc`. Alternatively pass its path in place of `anc`. Use the original bytes, including line endings.

| Public input by M. Falconi | SHA-256 |
|---|---|
| [five_pairs.json](https://arxiv.org/src/2612.40716v3/anc/five_pairs.json) | `0f19fdeecb1de687e0ae87cff54ccae433dedcafea929f40a38781984d71cb9c` |
| [verify_five_pairs_second.py](https://arxiv.org/src/2612.40716v3/anc/verify_five_pairs_second.py) | `9358fc16d54805bca1c8f9185a7e55cc31c2ba67cf68bdaf02c8f153cf605fc6` |

Read [the accompanying arithmetic notes](https://arxiv.org/src/2612.40716v3/anc/verify_five_pairs_second.md) for the base algorithm. The scripts do not fetch files. The first and third commands check the two digests and execute the pinned public Python source with the edits listed in `verify.py` in memory. The third also loads the unmodified version. Both files on disk remain unchanged.

```sh
python -B -I verify.py anc
python -B -I crosscheck.py
python -B -I audit_shift.py anc
```

Each command runs in a single process. Compare concatenated standard output with [check_output.txt](check_output.txt) after normalizing line endings. Expect exit status zero for all three.

- [verify.py](verify.py) runs all 32 families, 237336 interval multisets and 275835 conditions with the strengthened tests. It includes three negative controls. Allow several minutes on one core.
- [crosscheck.py](crosscheck.py) is independent of the ancillary software. It checks exact examples, the original probabilities, the auxiliary weights, density matrices, and failure of the unrestricted dimension-twelve extension.
- [audit_shift.py](audit_shift.py) compares polynomial differences on representative active, passive and singleton tests across the six regions. It shares the original polynomial arithmetic. This is a regression test, separate from the continuum proof.

The official problem uses expert review. The output is a local computational record. There is no claim of formal verification, peer review or official acceptance. The [pinned source of the proposal](https://github.com/hmyuuu/OP/blob/b5787ccebbf5eb42db3f22f05f05c636d2a1252f/proposals/op-0087-i3322-bell-local-dimension-eleven/sources.md) supplies the block transcription used for the twelve-dimensional control. Further source details appear beside the argument in the proof and in the log.
