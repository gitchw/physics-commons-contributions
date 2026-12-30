# PC-91383 · A planar elastic loop through one point an odd number of times

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091383/) · [Proof and exact prescription](proof.md) · [Research log](log.md) · [Check output](check_output.txt)

**Result.** For every odd $r\ge3$, the minimum at unit length is the square of the least member of an explicit list of at most $r+1$ numbers. Each number uses one monotone equation in a common slope and a universal function given by a scalar root and integrals. Section 1 of [proof.md](proof.md) gives the full formula and constructs every minimizer. Ties are retained. For three visits there is one shape up to the given equivalences. Each third of the loop returns to the same point with signed turn $4\pi/3$ after choosing orientation. The numerical energy is about $258.233868$.

**Method.** Keep the real change in tangent angle on every returning arc. A weighted total-variation estimate accounts for excursions beyond the two endpoint angles. Its sharp cost in square-root energy is strictly convex on the relevant turn interval. The shorter-turn optimum has two angular reversals. The longer-turn optimum has none. Signed closure and optimal length allocation then determine the finite list. A jump in the derivative of curvature identifies the common point intrinsically. Section 6 gives an asymptotic equivalent for the additive gap above $br^2$.

**Scope.** Unit-speed periodic planar $W^{2,2}$ curves, at least $r$ preimages of a point, no contact penalty or winding restriction. The proof uses [Miura's angle results](https://link.springer.com/article/10.1007/s00526-023-02559-7) and addresses [Problem 4.2](https://arxiv.org/pdf/2408.03020#page=22). Section 8 compares with [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/13558) and related work. The general formula and its equality cases require no computer calculation.

## Reproduction

Run in this directory.

```sh
python -B verify.py
python -B examples.py
python -B examples.py 3 5 11
```

* `verify.py` uses only the Python standard library. It certifies the rational comparisons selecting the three-visit branch and restricting the numerical search window. It includes three negative tests. It also rechecks the known angle bracket. This is a supplementary verifier for Section 7. Physics Commons designates this problem for expert review.
* `examples.py` needs SciPy. It evaluates the finite formula in floating point and checks the selected arcs independently by initial-value integration. The first two commands produced [check_output.txt](check_output.txt) with Python 3.13.9 and SciPy 1.16.3. The last command is an example of choosing multiplicities. Rounding can affect close comparisons, particularly for large inputs. The sample script neither certifies decimal digits nor decides exact ties. Use the exact comparison rule in the proof.
* The submitted mathematical claims are the formula, classification, gap asymptotic and three-visit comparison. The other tabulated numerical selections are illustrations.

The analysis, writing and checks used OpenAI Codex (GPT-6.3 Astra, xhigh). No transcript is included.
