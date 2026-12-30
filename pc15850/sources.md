# PC-15850 correction sources

## Problem and context

- Physics Commons PC-15850
  https://openrsi.foundation/openrsi-physics/commons/p/PC-015850/
- Fayad and Krikorian, *Some Questions Around Quasi-Periodic Dynamics*, Question 29
  https://webusers.imj-prg.fr/~bassam.fayad/ICM_FayadKrikorian-cor.pdf
- Krikorian, *On the Divergence of Birkhoff Normal Forms*
  https://arxiv.org/abs/1906.01096
- de la Llave and Saprykina, *Convergence of the Birkhoff normal form sometimes implies convergence of a normalizing transformation*
  https://arxiv.org/abs/2103.13535

## One-degree-of-freedom convergence

- Tarama and Francoise, *Analytic extension of Birkhoff normal forms for Hamiltonian systems of one degree of freedom*, Theorem 2.1
  https://www.kurims.kyoto-u.ac.jp/~kenkyubu/bessatsu/open/B52/pdf/B52_013.pdf

This source states the classical analytic convergence of the one-degree-of-freedom canonical normalizer around an elliptic equilibrium. It supports the local construction but does not supply the sharp Cartesian domain proved here.

## Prior quartic-oscillator results

- Ali, Wood and Devitt, *On the summation of the Birkhoff–Gustavson normal form of an anharmonic oscillator*, J. Math. Phys. 27, 1806–1812 (1986)
  https://doi.org/10.1063/1.527048

The publisher abstract says that the classical quartic Birkhoff–Gustavson series has a nonzero radius of convergence and discusses Padé summation. It is prior convergence work, not a source for the sharp Cartesian normalizer domain.

- Arteca, *Convergent renormalized Birkhoff–Gustavson normal form for the quartic anharmonic oscillator*, Phys. Rev. A 35, 4479–4488 (1987)
  https://doi.org/10.1103/PhysRevA.35.4479

The publisher abstract reports a rigorously convergent renormalized sequence, a nonzero Birkhoff–Gustavson radius, an improved lower bound, and critical constants near the closest singularity. The abstract does not establish the Cartesian normalizer domain used here.

- Turchetti, *Classical limit and Stieltjes properties of perturbation series for anharmonic oscillators*, Il Nuovo Cimento B 82, 203–213 (1984)
  https://doi.org/10.1007/BF02732873

The publisher summary identifies the classical canonical perturbation series and its Stieltjes continuation.

- McRae and Vrscay, *Canonical perturbation expansions to large order from classical hypervirial and Hellmann–Feynman theorems*, J. Math. Phys. 33, 3004 (1992), Eq. (2.19)
  https://www.math.uwaterloo.ca/~ervrscay/papers/mcravr92.pdf
  https://doi.org/10.1063/1.529521

Their Eq. (2.19) gives, for the quartic Hamiltonian with term \(\lambda q^4\), the fixed-action perturbation radius
\[
|\lambda_c|=\frac{\sqrt2}{6\pi J}
\]
when mass and harmonic frequency equal one. Substituting \(\lambda=\varepsilon/4\) gives
\[
|I|<\frac{2\sqrt2}{3\pi\varepsilon}.
\]
The corrected proof independently derives the same scalar action threshold and attributes the scalar result to this prior literature.

## Same-topic prior submission

- Physics Commons issue #14256
  https://github.com/OpenRSI-Foundation/physics-commons/issues/14256
- Original PC-15850 materials commit
  https://github.com/gitchw/physics-commons-contributions/tree/a67583ced4bab2681bd7b1810309514c750c40b2/pc15850
