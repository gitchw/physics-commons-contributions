# PC-14994 · Bounded escaping components with no postsingular escape

**Result.** Even when the entire closed postsingular set P is disjoint from the escaping set I, one infinite-order entire function with three critical values and no finite asymptotic values has continuum many bounded connected components of I. They are whole open arcs in a common bounded rectangle. Both missing endpoints of every arc have the same finite orbit limit set, the closure of one oscillating critical orbit.

**Sharpness.** Use primes for accumulation points in the plane. In class B, if P ∩ I is empty and I has any bounded component, P″ must be unbounded. In the example P is countable, P″ consists of an unbounded discrete sequence of repelling fixed points and P‴ is empty. For any prescribed h(N) tending to infinity one can choose the map so that eventually both the maximum modulus attained by any singular orbit through time N and the number of times the oscillating critical orbit exceeds modulus 110 through N are at most h(N).

## Prior work and method

[PC-14994](https://openrsi.foundation/openrsi-physics/commons/p/PC-014994/) concerns connected components of I itself in the plane. [Uyar's class B counterexample](https://aliuyar.dev/math/eremenko-conjecture-class-b/) and his [four-value paper](https://raw.githubusercontent.com/aliuyar1234/eremenko-conjecture-speiser-class-lean4/ffa856bf4a77c21364f1707c046e33aa8310eac3/PAPER.pdf) already answer the question. [Physics Commons #16253](https://github.com/OpenRSI-Foundation/physics-commons/issues/16253) gives three critical values and whole open arcs with one escaping critical value. We use its [one-amplitude realization, auxiliary lift and arc comparison](https://github.com/gitchw/physics-commons-contributions/blob/d1f1bd9f352723eb83ae8e7a3b81ffb5d29256f3/pc14995/proof.md).

The new construction sends the critical orbit repeatedly up and down, with long stays at each height. The only new finite limit points of that orbit are eventually fixed. Other points can escape through the very same sequence of strips by crossing them at large horizontal coordinates. A separate compactness argument gives the lower bound on P″. [Rempe's Theorem 1.1](https://arxiv.org/pdf/math/0610453v2) still applies when P is bounded. Here P is unbounded even though all its points fail to escape.

Read [the proof](proof.md) for the theorem, precise dependencies, references and details. Section 1 gives the obstruction. Sections 2–5 construct the orbit and determine its closure. Sections 6–9 verify escape at every time, connected-component equality and endpoint dynamics.

## Reproduction and scope

This problem is reviewed by experts. There is no official checking program. With Python 3 and the standard library, run from this directory

```sh
python -B check.py
```

Compare stdout with [check_output.txt](check_output.txt). The script tests finite symbolic windows, inequalities, local inverse formulas, a simple-zero continuation example, rational affine pullbacks and boundary cases with negative controls. The direct complex arithmetic uses a reduced amplitude. A separate calculation at the specified amplitude omits exponentially small terms and tests the leading split phase. Neither computation constructs the entire map or verifies the infinite proof. The proof relies on the cited analytic realization. No independent Lean replay or human peer review is claimed.

[Public methods log](log.md) · [Finite checks](check.py)
