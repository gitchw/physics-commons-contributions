# PC-11984 · Removing the timelike-span hypothesis

**Partial result.** In five-dimensional ungauged minimal supergravity, under Katona and Lucietti's Assumption 1 and a global Maxwell- and spinor-preserving axial circle, their Assumption 2(iv) follows. At every nonfixed exterior point the Gram determinant of V and W is strictly negative. At a fixed point the spinor current V is timelike. Their multicentre necessity theorem therefore applies without a separate restriction on the causal type of the symmetry orbits.

For an existing Maxwell-preserving circle commuting with V it suffices to check that its linear action at the flat end fixes each limiting hyper-Kähler form. There is no claim that every black hole has such a circle. Neither the general classification nor the existence of a solution with no circle is settled here.

## Argument

[The proof](proof.md) uses the three contraction potentials on the free quotient before assuming they are coordinates. At a critical point they have rank one. A smooth planar conformality equation forces either a local surface fibre or an isolated point of local degree at least two. The first gives a closed one-way hypersurface in the exterior. The second is incompatible with the positive orientation of every regular sheet and degree one at infinity. Section 6 checks escape through the horizon ends so that degree cannot be lost there. The appendix tests the local alternatives and the distinction between fixing and rotating the triple.

## Reproduction and limits

Read [proof.md](proof.md) for the mathematical argument and [log.md](log.md) for the dated methods record. From this directory, using Python 3.10 or later with only the standard library, run

    python -B -I -W error verify.py
    python -B -I -W error -O verify.py

Compare stdout with [check_output.txt](check_output.txt) allowing for platform line endings. [verify.py](verify.py) uses integer arithmetic, includes negative controls and performs no file or network access. It checks local polynomial examples, including the opposite rotation and the transverse derivative in the slice equation. The examples are not proposed spacetimes satisfying the global hypotheses. The verifier does not prove the global argument or certify another submission. No official checking program is provided for this problem.

## Sources and prior work

- [PC-11984, Physics Commons](https://openrsi.foundation/openrsi-physics/commons/p/PC-011984/). Expert review.
- [Katona and Lucietti, arXiv:2206.11782](https://arxiv.org/pdf/2206.11782), Assumptions 1 and 2, (1)–(6), (23), (42), (77), Theorem 3, §5 and Appendix A. This is the classification used after proving the missing inequality.
- [Chruściel, Galloway and Solis, arXiv:0808.3233](https://arxiv.org/pdf/0808.3233), §4 and Theorem 5.3, for simple connectivity.
- [Chruściel, arXiv:0812.3424](https://arxiv.org/pdf/0812.3424), proof of Theorem 5.1, for the intersection obstruction.
- [Salo, Topics in differential geometry](https://users.jyu.fi/~salomi/teaching/aom2022/Topics_geometry_lectures.pdf), Theorem 4.2, for oriented isothermal coordinates.
- [Qian, PC-14111, #9069](https://github.com/OpenRSI-Foundation/physics-commons/issues/9069), [fixed proof](https://raw.githubusercontent.com/QingyunQian/OpenProblemHunter/041bec981a6531df6cbfdb1820a99e7d70c5cd7d/problems/PC-014111-solution/proof.md). The globally null Kaluza–Klein case uses propagation along a null leaf. Its final intersection argument is used here.
- [Bai, PC-12994, #6244](https://github.com/OpenRSI-Foundation/physics-commons/issues/6244), [fixed proof](https://raw.githubusercontent.com/wwwbxy123/physics-commons-solutions/f0e3f5ba12e49f55b8e3bfc86a794c3aaa9060aa/pc-12994/proof.md), especially Theorem 1 and §§6–8. The proposed lens has a circle rotating two forms. Its existence proof is not an input.
- [Bai, PC-12993, #6964](https://github.com/OpenRSI-Foundation/physics-commons/issues/6964), [fixed scope and results](https://raw.githubusercontent.com/wwwbxy123/physics-commons-solutions/239f742bcecd878f728540efd96e2e7333176671/pc-12993/README.md). This concerns causality starting from harmonic data. Here global hyperbolicity is an assumption.
- [Katona's thesis](https://era.ed.ac.uk/server/api/core/bitstreams/5faddb0b-933a-4a24-b983-b7c47fb03361/content), Chapter 7, pp. 172–174, and [arXiv:2306.09933](https://arxiv.org/pdf/2306.09933), Assumption (ix), for scope and comparison.

Additional context checked from the problem listing includes the [string-theory lens](https://arxiv.org/abs/1605.01545), [biaxial classification](https://arxiv.org/abs/1712.07092) and [lens examples](https://arxiv.org/abs/1606.06643). The claim here concerns removal of an orbit hypothesis with only one compatible circle.

The Commons listing for #6244 is AI-checked. Its nontriholomorphic construction is attributed to that submission and has not been independently certified here. If valid, it illustrates a distinct branch outside this theorem.

## Authorship and tools

曹皓玮 | 广州工商学院 | solver

OpenAI Codex developed and wrote the argument, checked public sources, and wrote and ran the local tests. This material requires expert review. No redacted AI trajectory is included.
