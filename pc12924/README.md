# PC-12924 | Strict decrease on expanding radial intervals

**Partial result for expert review.** In units $\hbar=m=c=1$, write $y=\gamma r$. All statements concern the spin trace per unit volume of the complete bound projector.

* **Furry at every subcritical coupling.** On $0<y\le1$ the magnitude of the negative derivative is at least one quarter of the filled ground-level slope magnitude. The proof also gives a two-term nuclear expansion, an explicit finite-cutoff bound (11a), and a locally differentiable, sharp $N^{-2}$ principal-shell truncation asymptotic.
* **Chandrasekhar, Brown–Ravenhall and Furry at weak coupling.** Fix $0<a<1/2$ and $0<b<1$. On $\gamma^a\le y\le\gamma^{-b}$ the scaled radial derivative divided by the strictly negative two-spin Schrödinger derivative tends uniformly to one as $\gamma\downarrow0$. In particular all three decrease strictly on that interval for sufficiently small coupling. For example, take $a=1/4$ and $b=1/2$. For Furry the two theorems then cover $0<r\le\gamma^{-3/2}$.

The outer tail at each fixed coupling remains open. The 2026 Frank–Merz paper cited in `sources.md` supplies sharp pointwise order bounds for the Chandrasekhar and Dirac/Furry densities, but no derivative sign. For the first two models this work also leaves the nuclear region open. The small-coupling threshold is existential.

## Reading and replay

The [proof](proof.md) in §§2–4 pairs the two Dirac angular signs, exploits an exact norm cancellation, and sums a uniform majorant for all higher angular momenta. Sections 5–9 derive a lower bound for the reference slope, handle the accumulation threshold by a localized virial estimate, and turn a localized projection comparison into pointwise derivative control. The free Dirac embedding is retained for Brown–Ravenhall.

The proofs are analytic. The [source notes](sources.md) identify the spectral inputs. See [log.md](log.md) for development and failed approaches. From this directory run the following with Python 3.10 or later and no external packages.

```text
python -I -B verify.py
python -I -B verify.py --negative
```

Compare with [check_output.txt](check_output.txt). The script checks exact polynomial identities on selected rational parameters and the rational majorant for the infinite angular tail. It tests detection of bad signs, an extra level and an unjustified stronger comparison. It does not certify the analysis or replace expert review. Physics Commons lists no official checking program.

## Disclosure

OpenAI Codex developed and checked these arguments in a single session recorded as GPT-6.3 Astra with xhigh reasoning. No other agent or reviewer was used. Tools included PowerShell, Git, GitHub CLI, web search, arXiv PDFs, pdftotext and Python. NumPy and SciPy were used for exploration only. No independent reviewer or other agent is claimed. No session export is included.
