# PC-91546 · Power-law spreading in the first Anderson–Landau band

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091546/) · [accepted proposal #5242](https://github.com/OpenRSI-Foundation/physics-commons/issues/5242) · [proof and references](proof.md) · [research log](log.md)

**Partial result on milestone 4.** Keep the full continuum model, the bounded random bumps and the strong-field quantifiers of the question. At every first-band energy E★ outside dynamical localization, the normalized spatial Green response has a diverging tenth-moment radius,

    ξ₁₀(E) ≥ c |E − E★|^(−1/4).

The bound applies, in particular, as one approaches either outer mobility edge from the localized side. For every realization and fixed imaginary part η, normalize the squared Hilbert–Schmidt response from a unit cell by its total mass. Average its spatial p-th moment, take the supremum over 0 < η ≤ 1 at fixed E, then the p-th root. This defines ξₚ without using the location of any edge. Section 6 proves local boundedness throughout dynamical localization. For p > 4 the lower bound works for every exponent strictly between zero and 1/2 − 2/p.

**Transport.** At every such E★ the local lower transport exponent of [Germinet, Klein and Schenker](https://annals.math.princeton.edu/wp-content/uploads/annals-v166-n1-p06.pdf) obeys β(E★) ≥ 1/2, improving their bound of 1/4. Equation (3a) also bounds the Hausdorff dimension of the delocalized set in terms of the growth of a spectrally filtered time moment.

The proof uses the contrapositive of the published finite-volume criterion and its Wegner estimate. Interpolation on a disk free of poles transfers a bad box to vertical and horizontal complex-energy segments. Repeated interior cutoffs force a large whole-plane Green block. The vertical segment controls the radius and the horizontal one controls the transport moment at every sufficiently large time scale.

**Limits.** Uniqueness, absence of a delocalized interval and pure point spectrum across the entire band remain open here. The lower bound concerns the specified moment radius. No equality to a numerical exponent or an exponential decay length is claimed.

## Checking

Read [proof.md](proof.md) in order. The most consequential inputs are [G], (4.8) and Theorem 5.1 in the published numbering, [K], Corollary 2, and [C], Theorem 1.2. Bibliographic links and precise uses are in the proof.

Run from this directory with Python 3.9 or newer, using only the standard library.

    python -B -I check.py

Compare standard output with [check_output.txt](check_output.txt). The script checks arithmetic, finite matrix identities, weight inequalities and negative controls including field reversal at nonreal energy. It does not check the analytical proof. Physics Commons specifies expert review and provides no checking program for this problem.
