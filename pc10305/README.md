# PC-10305 · Analytic completion of a prescribed billiard arc

曹皓玮 | 广州工商学院 | | gitchw | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-010305/) · [Proof](proof.md) · [Sources](sources.md) · [Work log](log.md) · [Exact checks](check.py) · [Expected output](check_output.txt)

**Result proposed for expert review.** One may prescribe an analytic boundary arc at one end of a double normal and construct the other arc so that the two-impact return is analytically conjugate to one fixed irrational rotation on an open disk. For a Brjuno return angle the only restriction on the prescribed positive-curvature germ is the elementary curvature compatibility in the theorem. No symmetry of the prescribed arc is required.

A concrete choice is a unit circular arc centered at the midpoint of a length-two orbit, with return angle $2\pi\sum_{j\ge1}10^{-j!}$. The other arc has different curvature. Both germs are analytic and the whole closed table is smooth and strictly convex. The proof gives a positive analytic radius in (26). It does not require global analyticity, claim that Brjuno arithmetic is necessary, or estimate the maximal disk.

## What this adds

[Yue Ma's #13398 for PC-13023](https://github.com/OpenRSI-Foundation/physics-commons/issues/13398) already proposes a symmetric Diophantine solution that would imply existence. This work credits and extends that approach. It treats independent arcs, transports the support function when the phase coordinate changes, and controls both components of the alternating reflection law. A degree-by-degree radius budget in doubling blocks allows a Liouville return angle as well. The proof is self-contained.

## Reproduction

Read §§1–2 of [the proof](proof.md) for the physical map and its trace. Sections 3–7 give the convergence argument. Section 8 closes the curve and checks the arithmetic example. There is no official machine checker.

From this directory, with Python 3.10 or newer, run

~~~sh
python -I -B check.py
~~~

Compare the seven lines with [check_output.txt](check_output.txt), allowing platform line endings. No packages, network, or other input files are needed.

The script uses exact Gaussian rational arithmetic at $\lambda=(3+4i)/5$ and uses unscaled formal series with the constant support term included. It applies the corrections for $m=1,2,4$. The prescribed inputs are $p=1$ and $p=1+bt^2/2+t^3/7-t^4/11$ for $b=0,4/5,5$. For each input it reconstructs the two physical impact points and tests collinearity with the reflected velocities through degrees 2, 4 and 8. It also checks the trace, the circular quartic obtained from the mean action, and the presence of odd output terms for the nonsymmetric inputs. Three intentional errors must fail at the physical equation.

The test multiplier is chosen for exact arithmetic. The explicit Liouville angle in the theorem is checked analytically. Finite coefficient tests cannot establish convergence.

## Tools and scope

OpenAI GPT-6.3 Astra (xhigh) in Codex developed and checked the argument with PowerShell, Python, Git, text extraction via pdftotext, web search, and read-only public GitHub access. The log is a dated account of methods and tests. It is not a full session trajectory. No human or external review is claimed.
