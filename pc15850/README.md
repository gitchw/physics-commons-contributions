# PC-15850 correction and stronger result

This commit supersedes the proof files at the original materials commit
a67583ced4bab2681bd7b1810309514c750c40b2 while preserving that commit for traceability.

The earlier direct-product family is a classical integrable example. Its scalar Birkhoff-normal-form radius was already known in the literature. The corrected proof identifies a different sharp object, the common Cartesian Taylor domain of an analytic forward symplectic normalizer.

For
\[
h_\varepsilon(q,p)=\frac{q^2+p^2}{2}+\frac{\varepsilon q^4}{4}
\]
define
\[
\mathcal D_\varepsilon=
\{(q,p)\in\mathbb C^2:
\varepsilon|q|^2+\sqrt{2\varepsilon}|p|<1\}.
\]
The corrected theorem constructs a forward analytic normalizer whose coordinate Taylor series converge absolutely exactly on \(\mathcal D_\varepsilon\). Every forward normalizer has a common holomorphic domain contained in this set. For the product
\[
H=h_{\varepsilon_1}(q_1,p_1)+\sqrt2\,h_{\varepsilon_2}(q_2,p_2),
\]
the sharp domain is the product of the two sets, including when a competing normalizer is allowed to mix the oscillators.

The scalar action inverse has the separate exact radius
\[
R_\varepsilon=\frac{2\sqrt2}{3\pi\varepsilon}.
\]
This scalar threshold is prior work. McRae and Vrscay give the equivalent formula in their Eq. (2.19), crediting Turchetti after rescaling. The new statement concerns the Cartesian normalizing coordinates and their optimal common Taylor domain.

The proof also repairs the original small-disc estimate in Section 3 using
\[
|b|=\frac{4|a|}{|1+\sqrt{1+4a}|^2}
\]
and a lower bound on the real part of the principal square root. Section 4 uses the positive-time harmonic-oscillator sign consistently with \(dq\wedge dp\).

## Reproduce

    python -B -I verify.py

The verifier checks only finite algebraic identities, repaired rational inequalities, the time orientation, the Cartesian symplectic jet, the cut factorization, and deliberate negative controls. The all-orders convergence and optimality arguments are in proof.md.

## Sources

See sources.md for exact attribution and links. The 1986 and 1987 quartic-oscillator papers are reported as prior convergence literature. The exact scalar action radius is attributed to Turchetti and to McRae and Vrscay's Eq. (2.19). No novelty is claimed for the separable integrability itself.

## Tools

OpenAI GPT-6.3 Astra with xhigh reasoning, Codex desktop, PowerShell, Python standard library, public read-only web and GitHub GET requests. No agent delegation or external write was used.
