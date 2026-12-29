# PC-91310 · A necessary high-frequency condition for two silent heave frequencies

**Partial result for expert review.** Let $B=\max f$ be the largest *half-width*, $a=f(0)$ the waterline half-width, and $s=f'(0+)>0$ the outward displacement per unit depth. In the original infinite-depth forced-heave problem, a sequence of convex sections with $s\to0$ and two silent wavenumbers $k_1<k_2$ must satisfy
$$
                         k_2 B\longrightarrow\infty .
$$
The new case is $h/a\to\infty$, with the entire profile allowed to vary. The bounded-draft case follows from the proposers' earlier estimate. Equivalently, for every fixed finite $L$, sufficiently small positive slope allows at most one silent wavenumber with $kB\le L$.

**What remains open.** The slope threshold may depend on $L$. The result neither excludes pairs with $k_2B\to\infty$ nor constructs such a pair. No explicit numerical slope threshold, official verdict or third-party review is claimed.

## Read the proof

1. [Part I · A uniform one-frequency band](proof.md) establishes an absolute small band, allows arbitrarily close frequencies, and proves existence and localization when the leading Laplace root is sufficiently far inside it. Section 9 gives an analytic family whose outward rise is exponentially small.
2. [Part II · Escape from every bounded band](bounded-bands.md) proves the main result. A compactness argument controls the true fields and their divided differences. Below the return to the waterline width, a strip identity turns the mixed-field contribution into the negative Laplace transform of a nonnegative function. The centered comparison uses only the two true endpoint fields. Section 7 also shows that even one zero with $kB$ bounded above and away from zero forces $(B-a)/a=O(s\log(1/s))$ in the deep limit.

For a fixed positive-slope profile contracted horizontally by $\epsilon$, the two parts give **exactly one** zero up to $L/\epsilon$ for every fixed $L>0$ and all sufficiently small $\epsilon$ depending on the profile and $L$. The earlier fixed-profile band was of order $\epsilon^{-1/3}$.

## Independent formula checks

The theorem is analytic. No code, discretization, fitted constant or computed root is needed for the proof. The optional [diagnostic script](check.py) uses Python 3 and mpmath 1.3.0. From this directory, with mpmath available, run

```text
python -B check.py
```

[Recorded output](check_output.txt) was obtained with Python 3.13.9. The program exits with an error on a failed comparison. It checks two distinct identities at 40 and 65 decimal digits.

- For (5) it uses the analytic field in Zhang and Cui's earlier note, §3, at $k=5$, $a^2=5/7$, $h=1$. It rejects omitting the axis, reversing the field sign and changing the test frequency while holding the field fixed.
- For (27) and its centered derivative it uses the independent mixed complex potential $\psi+i u^0=1/(x+iy)$ on the exterior of the unit circle. There $\psi=x$ on the circle and $u^0=0$ on the real ray. Only the arc below $(3/5,4/5)$ and the axis are used. The comparison line is $x=3/5$ and the test wavenumber is $5/2$. The local strip identity is independent of how the upper boundary would be completed. Both reversed-sign tests are rejected.

These floating-point checks cannot verify compactness, the uniform estimates or the existence theorem. There is no official checking program for this problem.

## Sources and provenance

- [Physics Commons PC-91310](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91310), [proposal and replies #12056](https://github.com/OpenRSI-Foundation/physics-commons/issues/12056), [earlier question and replies #10938](https://github.com/OpenRSI-Foundation/physics-commons/issues/10938).
- X. Zhang and Z. Cui, [earlier fixed note](https://github.com/DelicateNorman/convex-heave-zeros/blob/616fa5fb32a997eb5d0ab905c7a9b7d79a00c14c/proof.md), §§3, 7–8, 11–17, and [proposal note](https://github.com/DelicateNorman/heave-waterline-threshold/blob/789b330b570462ed7a3542bd5a69addc4809b8e7/proof.md), especially §§7, 9–10. Part I gives a detailed attribution of the tools used. The all-aspect-ratio corollary in Part II invokes their bounded-draft proposition.
- D. Maity, V. Ocqueteau and M. Tucsnak, [arXiv:2611.14215v1](https://arxiv.org/pdf/2611.14215v1), Lemma 5.5, for the unobstructed vertical moment.
- Background checked for scope only includes the [Yamashita summary](https://www.jstage.jst.go.jp/article/jjasnaoe1968/1981/150/1981_150_158/_article/-char/en) on constricted forms and the [Evans–Porter preprint](https://people.maths.bris.ac.uk/~marp/abstracts/mtm.pdf) on forced motion and motion trapping. Neither supplies an estimate used in the proof.

[Timestamped research log](log.md). Research, drafting and checks used OpenAI Codex with GPT-6.3 (session designation), PowerShell, Python, mpmath, web search, GitHub CLI GET requests, curl and local Git. The precise model variant and reasoning setting were not independently exposed. No agent trajectory is included. The log records the work and is not a transcript.
