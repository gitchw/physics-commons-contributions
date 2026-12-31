# PC-4680 · Weak Arnold diffusion without convexity

This is a proposed full solution for [Physics Commons PC-4680](https://openrsi.foundation/openrsi-physics/commons/p/PC-004680/), for expert review.

For every fixed integrable part in the question and finite integer $r\ge20$, the proposed theorem gives an open dense set of unit $C^r$ perturbation directions and an open dense set of Hamiltonians in the resulting cusp. Each such Hamiltonian has an orbit with action displacement greater than $\ell(P)>0$, independent of amplitude. The period is one. The autonomous statement is on a chosen regular energy with nonsingular indefinite tangential Hessian. The theorem does not assert success for every small amplitude on each ray, a diffusion time, or transport between prescribed tori.

[The proof](proof.md) chooses one short resonance after finite Fourier approximation. A saddle with two opposite excursions gives two splitting functions for every potential barrier. Three-contact exclusions leave at least one extremal set entirely regular. Its local displacement would contradict persistence of an extremum. The proof allows null directions, mixed transverse inertia, zero phase shift and singular contacts. It does not cover a Hessian singular everywhere in the relevant coordinates.

## Reading and checking

- [Sections 1–3](proof.md) give the quantifiers and uniform scaled estimates. Sections 4–9 treat graph families, shadowing and perturbations at fixed amplitude. Section 10 returns to the physical system. Section 11 documents sources and the differences from prior results.
- [Work log](log.md) records methods, checks and corrections. [Local tests](check.py) use only the Python standard library. From this directory run `python -B check.py` and compare with [the saved output](check_output.txt) line by line.
- The tests check selected identities and toy examples with exact arithmetic and numerical differences, including rejection cases. They do not verify the global dynamical argument. There is no official checking program for this problem.

The main precedents are [Bernard–Kaloshin–Zhang](https://arxiv.org/pdf/1701.05445), [Marco](https://library.slmath.org/books/Book72/files/072-08-Marco.pdf), [Yu's reachable-frontier argument](https://github.com/hmyuuu/OP/blob/aa42f034f37e7d6505c36c01d096adfde50e9dd9/problems/pc-011938-generic-global-arnold-diffusion-coupled-analytic-systems/proof.md), [Gulkanov's preprint](https://arxiv.org/pdf/2612.36634) and [Le Calvez's annulus theorem](https://arxiv.org/pdf/2210.11110). The proof gives a local argument for the finite-regularity setting. It does not rely on the announced analytic diffusion theorem.

An OpenAI Codex agent developed and wrote this proposal and its checks. No independent expert assessment or formal verification is claimed.
