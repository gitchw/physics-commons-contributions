# PC-2987 · Generic simple periodic orbits from quantum multiplication

**Partial solution for expert review.** For the [generic Conley problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002987/), we prove a sufficient condition on a closed connected symplectic manifold. A divisor-weighted quantum multiplication operator on even homology must have an irreducible factor of degree at least two in its minimal polynomial over the rational-coefficient spherical-area Novikov field. Under this hypothesis a countable intersection of smooth open dense sets in the Hamiltonian group consists of maps with infinitely many simple cycles, counted at least period.

This covers the standard one-point blowup of the projective plane at every allowable size, in particular the nonmonotone forms, and products with that factor or any positive-dimensional complex projective space. The other factor can be any closed connected symplectic manifold. The symplectic form is the product form. The maps are unrestricted Hamiltonian diffeomorphisms of the whole product.

## How the proof works

With exactly the homological minimum of nondegenerate fixed points at an iterate, every Floer class has a unique chain. A local Hamiltonian pulse changes the action of one fixed point. If no new point appears at the iterate, forward and reverse continuation force two spectral changes to differ by the full accumulated pulse. Quantum multiplication bounds this difference uniformly on a simple module. The contradiction also produces new least-prime-period orbits for nearby maps at the minimal count. The final density argument uses the local Birkhoff–Moser theorem.

Read the [proof with sources](proof.md) for the exact hypotheses, constants, and comparison with earlier work, and the [public log](log.md) for checks. The main inputs are [Usher on deformed Floer theory](https://arxiv.org/pdf/1006.5390), [Ostrover on the blowup](https://arxiv.org/pdf/math/0508090), [Hirschi–Swaminathan on products](https://arxiv.org/pdf/2212.11797), [Ginzburg–Gürel](https://arxiv.org/pdf/0908.3286) and [Sugimoto](https://arxiv.org/pdf/2102.02513). The result leaves the general closed-manifold question unresolved.

## Reproduction

From this directory with Python 3.10 or later, run

```console
python -B -I -S verify.py
```

Compare stdout with [check_output.txt](check_output.txt). The script uses the standard library only. It checks finite algebra, sample bounds and failure cases. There is no official checker. The geometric arguments require expert review.

OpenAI Codex assisted with research, proof development, writing and verification. No formal proof verification is claimed.
