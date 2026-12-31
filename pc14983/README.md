# PC-14983 · A modulus for one planar equilibrium

We give an affirmative answer to [Physics Commons problem PC-14983](https://openrsi.foundation/openrsi-physics/commons/p/PC-014983/). An open set of smooth 27-parameter families has a distinguished nilpotent saddle of order 19. A normalized Taylor coefficient is a continuous real modulus for the local family germ there.

The construction splits the equilibrium into groups of multiplicities 5, 5 and 9. Two nearby saddle circuits give rise to loops with winding branches. Two ordered sequences of saddle connections recover a ratio of logarithms. Successive limits recover the coefficient without specifying how a homeomorphism should act on the scales. The argument uses a matching and inverse on neighborhoods of the central pair and preserves time direction. It gives neither a minimal parameter count nor a complete classification.

## Reading and verification

- [Proof](proof.md) gives the construction, the parameter labels and the count. Section 2 proves a projection property for Jordan circuits with an unused exterior branch at each vertex and gives a counterexample without that hypothesis. Sections 4–6 check the hypothesis for the constructed and matched portraits, then identify the connection counts after the loops open. Section 7 returns to the single equilibrium.
- [Research log](log.md) records the public checks and limitations.
- [Integer certificate](check.py) checks the sign in equation (5). Run the following in this directory using Python 3.9 or later, with no external libraries.

```text
python -B check.py
```

Compare the result with [check_output.txt](check_output.txt). The test uses rational enclosures and includes three negative tests. It covers the one integral only. The problem calls for expert review of the mathematical argument.

## Context

The original question appears in [Ilyashenko, Kudryashov and Schurov, §5.6, Problem 8](https://arxiv.org/pdf/1506.06797). [Goncharuk and Kudryashov, §5.2](https://arxiv.org/pdf/2003.01269) distinguish local and global phenomena. We adapt the synchronized loop comparison of [Goncharuk, Kudryashov and Solodovnikov, §§3–4](https://arxiv.org/pdf/1908.02693). The [2025 semilocal result](https://www.mathnet.ru/php/archive.phtml?jrnid=rcd&option_lang=eng&paperid=1325&wshow=paper) starts at an extended polycycle. See the final section of the proof for the specific relations.

OpenAI Codex (GPT-6 family) assisted with research, proof construction, writing and verification. No independent expert assessment is implied.
