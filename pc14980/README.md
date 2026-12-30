# PC-14980 · Four parameters suffice

**Partial result.** The minimum number of parameters for a functional modulus in [the stated problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014980/) is at most **four**. The [previous upper bound](https://arxiv.org/pdf/2003.01269) is five. The construction works on a nonempty open set of jointly smooth families on the whole sphere. The distinguished bifurcation persists with a moving center. Every smooth real function germ occurs, with no analyticity or arithmetic condition. Whether fewer parameters suffice remains open here.

[Read the proof](proof.md) · [Research and verification log](log.md)

## What carries the function

Two saddle loops flank two semistable limit cycles, with four independent splitting conditions. Keeping the loops and letting both cycles disappear produces arcs of parameters at which a branch from the first saddle reaches the second. The [Goncharuk–Kudryashov–Solodovnikov invariant](https://arxiv.org/pdf/1908.02693) gives an exact real number at every point of those arcs.

An equivalence must preserve the order on the arcs and their numbering up to a fixed shift. Let $n$ be the arc number. The numerical invariant varies on scale $n^{-2}$. On a descending part of its limiting profile, shorter intervals can still have a positive rise on scale $n^{-3}$. Its largest rescaled rise, as a function of rescaled height, recovers a positive-part integral of the derivative of the middle circle transition. A change of one inverse branch of that derivative prescribes a whole smooth germ, including flat changes.

## How to check the argument

1. Section 2 applies GKS Theorem 5 at nearby bridge parameters. It uses the original central continuity to track the marked branches in a neighborhood. No new moderate continuity is assumed at those parameters.
2. Section 3 proves passage estimates uniform even for unequal times through the two annuli. Equation (7) uses both ends of a passage.
3. Section 4 proves the order statement for arbitrary homeomorphisms of the control base. There is no assumption of bounded error for the individual turn counts.
4. Section 5 defines the invariant by ordered points in (12)–(13) and evaluates it in (14)–(15). The later lower point excludes the increasing side.
5. Section 6 builds the caps, verifies open conditions and realizes arbitrary smooth germs, including a two-coordinate version. Section 7 compares earlier results and the scope of PC-4693.

## Optional arithmetic check

The result is analytic and the problem uses expert review. From this directory run

```text
python -B -I check.py
```

The [script](check.py) uses only the Python standard library. The [recorded output](check_output.txt) tests the leading model $y=n-F(x)$, $J-J_0=x^{-2}+y^{-2}$ with $F'(x)=1+\tfrac12\cos(2\pi x)$. At $q=5/4$ the positive arc runs from $-1/6$ to $1/6$ and its excess integral is $\sqrt{3}/(4\pi)-1/12$. The script compares finite ordered pairs with (15), repeats with labels shifted by seven, and checks the negative signs for a translation and an extra full period. Tolerances are regression checks at the displayed sample sizes. They make no uniform error claim for a general flow. No part of the proof relies on the numerical output.

## Credit

曹皓玮 | 广州工商学院 | | gitchw | solver

AI-assisted research, proof development, checking and writing with OpenAI GPT-6.3 Astra (xhigh) in Codex. Public method notes are in the log.
