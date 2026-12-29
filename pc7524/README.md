# PC-7524 · Exact packing numbers for symplectic shells with moving planar obstacles

**曹皓玮 · 广州工商学院**
[Physics Commons problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007524/) · [Proof and references](proof.md) · [Work log](log.md)

## Result

In real dimension $2n\ge6$, put $S=\{a<\pi\|(z,w)\|^2<R\}$ with $z\in\mathbb C^{n-1}$ and $w\in\mathbb C$. Delete a set $E$ relatively closed in the open outer ball, disjoint from the closed inner ball, and invariant under separate rotations of the first $n-1$ coordinates.

A simple sufficient condition is that, at each fixed vector of first actions $p_j=\pi|z_j|^2$ with $\sum p_j<R$, the remaining slice $Y_p$ has the full disk area $A(p)=R-\sum p_j$, stays connected, and contains $w=0$. Then the continuous section is $\sigma(p)=0$. More generally, [Theorem 1](proof.md#1-the-result) requires a continuous section subject to the core condition and gives an exact equivalence for embeddings preserving all first actions.

There is a single exact symplectic embedding of the outer open ball into its complement of $E$, equal to the identity near the closed core. Consequently $U=S\setminus E$ has precisely the same feasible ball lists as $S$ for all $0<a<R$. For $R/2\le a<R$, the clean-shell construction in the proofs of [OpenAI, Propositions 5.3 and 6.7](https://github.com/openai/math/blob/fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb/preprints/Symplectic-Ball-Packings-in-Higher-Dimensions-September-23-2026/paper.pdf) gives

$$
p_k(U)=\min\left(1,\frac{k(R-a)^n}{R^n-a^n}\right).
$$

For example, in six dimensions at $a/R=3/5$, the last deficit is $p_{12}=48/49$ and $p_{13}=1$. The same formula holds for the example in Section 5 whose deleted set has Hausdorff dimension $2n$. The proof also treats unequal capacities.

This is a **partial result**. It excludes a class of rough targets from the requested counterexamples. Varying the shell makes the last deficient count arbitrarily large. No fixed target with infinitely many deficits is obtained.

## How to review

1. Check Section 2 of [proof.md](proof.md) for support of the relative Moser flow, preservation of the old disks, and local stabilization of the nested maps. The fibers need not form a locally trivial bundle.
2. Check Section 3 for the exact angular correction, the axes and the role of the continuous selection. The condition is deliberately stated as a sufficient local hypothesis. The packing law itself is unrestricted.
3. Check pp. 30 and 41 of the linked preprint for the standard **location** of the reserved ball. The clean-shell argument in Section 4 needs this extra information. Section 5 tests the hypotheses against a full-dimensional null deletion. It does not add a selection-failure example or a new cutoff.

The official problem uses expert review. No official checker or problem-specific data are required. The mathematical argument does not depend on numerical evidence.

## Optional algebra replay

From the directory containing this file, with Python 3.9 or later and only its standard library, run

~~~sh
python -I -B verify.py
~~~

Compare with [check_output.txt](check_output.txt). For an automated comparison that tolerates platform line endings, run

~~~sh
python -I -B -c "import pathlib,subprocess,sys; out=subprocess.check_output([sys.executable,'-I','-B','verify.py'],text=True); sys.exit(0 if out==pathlib.Path('check_output.txt').read_text(encoding='utf-8') else 1)"
~~~

The [script](verify.py) tests the lift on two-parameter translations with mixed derivatives, the Moser and radial signs, and the finite capacity arithmetic. It includes wrong-sign, omitted-term and non-strict inequality controls. It cannot check general smooth families, the geometric existence results or novelty.

## Relation to prior work

[Yu's submission #14185](https://github.com/OpenRSI-Foundation/physics-commons/issues/14185) gives stability results for convex and polyhedral moment regions and a span-restricted estimate. In the present example, restricting to intact moment tori discards positive volume. The contribution here is the relative embedding around moving planar deletions, with sharp packing consequences from the clean shell. See [Section 6](proof.md#6-scope-and-sources) for the dependencies, the earlier suspension formula and the symplectic barrier literature.

For historical context, [McDuff and Polterovich](https://doi.org/10.1007/BF01231766) related packing to algebraic geometry. [Biran](https://doi.org/10.1007/s002220050306) proved stability for closed rational symplectic four-manifolds, and [Buse and Hind](https://arxiv.org/pdf/1112.1149v1) treated closed rational targets in higher dimensions. The [wild ellipsoid construction of Broćić and Matijević](https://arxiv.org/pdf/2512.21393v1) concerns symplectic 2-products of planar star-shaped sets. The proof here allows punctures and changing slice topology.

## Disclosure

OpenAI GPT-6.3 Astra (xhigh) in Codex assisted with literature search, mathematical development, drafting and self-checks. PowerShell, GitHub CLI (GET), web search, Python, PyMuPDF and Git were used. The work log records methods and checks. It is not a conversation transcript.
