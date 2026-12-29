# PC-91315 | Uniqueness away from a shrinking phase arc

**Partial result for expert review.** Write $f=F_\infty$ and $n=\log(1/f)$. At every sufficiently small prescribed flux, the whole flux level is one smooth circle. Outside a phase arc of length $O(n^{-2})$ about the small-$a$, $b=0$ phase, every phase has exactly one preimage. Even on the arc the number of preimages is uniformly bounded. All multiple preimages must have bounded $b a^{3/2}$ and $a\asymp(f/n)^{2/3}$. The constants and the flux threshold are existential.

[The proof](proof.md) also establishes smoothness, properness, surjectivity and degree $-1$ in the coordinate orders $(a,b)$ and $(f,\theta)$. The remaining small-flux region has a one-variable limiting profile. Section 9 gives an exact count at regular values of that profile and proves that its derivative is negative at both ends. Its derivative sign on the intervening compact set and global injectivity of the film map remain open. The arc bound does not assert a fold.

## Method

Normalize the first polynomial bubble by its root in $r^2$ and its incoming slope. Track the source during the neck passage, including cases in which the first incoming flux tends to zero. Control each differentiated passage on its own parameter neighborhood and sum real derivative estimates over all later bubbles. For thin early films, measuring the pressure again before the main bubble separates the long logarithmic flux contribution from a finite inner correction. The winding number then counts preimages on the complete flux level.

## Review and reproduction

Read [proof.md](proof.md) in order, especially Sections 3–4 for the passage and infinite series, Sections 5–7 for coverage of the ends and Section 8 for the complementary arc argument. The problem has expert verification and no official checking program. The theorem uses no computational premise.

For the auxiliary checks, run these commands from the directory containing this file, in an environment with the packages below.

```sh
python -B verify.py
python -B nongrav.py
```

- [verify.py](verify.py) checks algebraic identities and scale inequalities using exact arithmetic. It must reject five deliberate changes to the normalization and phase formulas. A successful run does not validate analytic continuation, uniform bounds or the global proof.
- [nongrav.py](nongrav.py) repeats an early exploratory scan of the auxiliary equation. It uses log time from $-28$ to $30$, a truncated initial expansion and floating-point integration. Its last column estimates $H(\beta)-\log32-(5/3)\log4$. No interpolation, monotonicity inference or certified error bound is intended.
- [check_output.txt](check_output.txt) records both outputs. The original environment used Python 3.13.9, SymPy 1.14.0, NumPy 2.3.5 and SciPy 1.16.3. The last digits of exploratory values can vary.
- [log.md](log.md) records dated development, discarded approaches and checks. The work used OpenAI GPT-6.3 in Codex, PowerShell, Git, GitHub CLI GET requests, web search, Python and the packages above. No session export is included.

## Sources and attribution

- OpenRSI Physics Commons, [PC-91315](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91315), proposed by Xinglang Zhang and Zhiqing Cui in [issue #12128](https://github.com/OpenRSI-Foundation/physics-commons/issues/12128). The [fixed proof](https://github.com/DelicateNorman/levitation-neck-phase/blob/42211e140c798da77b44e37de89df87f7c47a304/proof.md) supplies the global and late-passage inputs, the limiting neck and phase winding used in Section 1. The authors present these arguments for review. Their numerical enclosure of the curvature is unnecessary here.
- R. Brandão and O. Schnitzer, [Leidenfrost levitation of a spherical particle above a liquid bath](https://arxiv.org/pdf/2105.06433v3#page=42), Section V D and Appendix D. This is the physical origin of the central problem and the missing matching condition.
- C. M. Cuesta and J. J. L. Velázquez, [drainage equation preprint](https://arxiv.org/pdf/1107.5917), Theorems 6 and 15. This is background for the limiting autonomous neck. The planar oscillation result does not supply radial parameter bounds.
- S. J. S. Morris, [The Nusselt number of a hot sphere levitated by a volatile pool](https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/nusselt-number-of-a-hot-sphere-levitated-by-a-volatile-pool/F6C164290476C7E13CBA85375D33C28A). Consulted for the distinct small-sphere gravity regime.

The claim concerns the exact reduced equations in the proposal. It makes no assertion about selection by the complete outer free-boundary problem.
