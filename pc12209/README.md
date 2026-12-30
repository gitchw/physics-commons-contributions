# PC-12209 · Quantitative separation at deep-water Stokes turns

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-012209/) · [Proof](proof.md) · [Work log](log.md)

Every two-sided change of the even steady Morse index on the nonflat, nonstagnant primary branch is a strict turn of $\lambda=g/c^2$, with exactly one local same-period arc modulo translation. Conversely, every strict turn changes that index by one in absolute value. The proof allows degenerate turns.

**What is added.** The absence of crossings was already reported in December 2026. This note gives explicit inverse and spectral separation bounds and a radius of nonlinear uniqueness in $\mathbb R\times H^1$, all the way along the open branch. The index can be read from the continuous tangent angle of the planar curve consisting of reciprocal $\lambda$ and conformal mean elevation. Its value at a singular point, the direction of a jump and the order of contact of the vanishing eigenvalue are specified in the proof.

For example let $C=1/\lambda$, $a=(C-2w(0))^{3/2}/(3\sqrt C)$ and $d_*=(1-3a)/(387072\pi^2)$. For the linearization of the problem's residual (left minus right), the open interval about zero of half-width

$$
\frac{d_* a^{5/6}}{432 C}
$$

contains at most one even eigenvalue counted with multiplicity. On the odd subspace orthogonal to translations, the lower bound is $a^{16/3}/(1024 C)$. These are conservative bounds. No sharpness or positive uniform gap at the highest wave is asserted.

## How to check

This is an analytic proof. There is no numerical input, executable certificate, interval calculation or official checking program for the problem. Start with the classical branch properties listed in Section 1 of the proof. Sections 2–3 give a scalar margin. The main step is the forced identity (9) and its cancellation of derivatives of the residual. Check the even inverse by duality, the odd gap by the normalized variance in (13)–(14), and the local radius by contraction. For the signed count use (16)–(19) and the initial cosine expansion. The problem concerns fixed fundamental period $2\pi$. Subharmonic and dynamical eigenvalues do not enter.

## Relation to previous work

- **[BDT]** B. Buffoni, E. N. Dancer and J. F. Toland, [The Sub-Harmonic Bifurcation of Stokes Waves](https://www.researchgate.net/publication/2640133_The_Sub-Harmonic_Bifurcation_of_Stokes_Waves), *Arch. Rational Mech. Anal.* **152** (2000), 241–271, DOI 10.1007/s002050000087. Section 3 supplies the primary trail and the turning-or-bifurcation alternative. Theorem 4.3 treats the odd kernel. Section 5 of our proof gives a quantitative gap after phase removal.
- **[Survey]** S. V. Haziot et al., [Traveling water waves — the ebb and flow of two centuries](https://arxiv.org/abs/2109.09208v1), §2.6. The two-sided Morse-index question is the one considered here.
- **[DMP]** S. Dyachenko, R. Marangell and D. E. Pelinovsky, [Recurrent bifurcations of stability spectra for steep Stokes waves in a deep fluid](https://arxiv.org/html/2604.12269v1), §7, especially Assumption 5, Lemmas 7–8 and Remark 19. Their quadratic-fold calculation needs nonzero cubic pairing. We quantify the mean coupling and give the order and signed count without assuming that pairing.
- **[H]** M. Hernanz, [Turning Points and Instability of Stokes Waves](https://www.alphaxiv.org/abs/2612.stokes-waves-turning-points-instability.pdf), Theorems 1, 3, 4 and Lemma 10(a), [referenced code revision](https://github.com/marcoshernanz/stokes-waves-turning-points/tree/d88592993b77). This preprint reports ten certified quadratic folds on an initial segment. We use no certificates and do not locate or recount those folds numerically.
- **[N]** Neko2333OWO, [A proof of Toland's conjecture](https://zenodo.org/records/24900241), 12 December 2026. Corollary 7.4 excludes bifurcations in the even class. Remark 7.5 discusses the distinction between fixed Nekrasov parameter and fixed speed. We use the weighted method of §§3–5 and the subinterval comparison of Appendix A. Proposition A.2 gives a scalar margin on a tail. Our bound (6) applies across the open branch with explicit flat-end dependence. We make no claim that its constant improves the tail estimate.
- **[E]** Neko2333OWO, [Infinitely many energy extrema and classical Tanaka stability exchanges along the deep-water Stokes wave branch](https://zenodo.org/records/24900365), 12 December 2026. Section 2.1 and Lemma 2 already give the extended tangent, the one-dimensional even kernel at speed critical points and nonzero coupling. Appendix A gives a deficit estimate. Section 6.8 gives eventual quadratic order and index asymptotics under the paper's inputs. Our inhomogeneous bounds and radii do not use those asymptotics. The qualitative inverse and coupling are rederived here to show the dependence on the forcing.

Other checks for overlap included the numerical studies [2306.17377](https://arxiv.org/pdf/2306.17377) and [2211.02875](https://arxiv.org/pdf/2211.02875), the earlier [tail contraction](https://zenodo.org/records/24383946), and the companion records on [instability](https://zenodo.org/records/24900260) and [oscillations](https://zenodo.org/records/24900380). These comparisons are independent of the proof. We do not assert that all stationary points are quadratic, that every jump is upward, or that the estimates persist at stagnation.
