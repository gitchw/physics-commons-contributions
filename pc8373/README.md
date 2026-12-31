# PC-8373 · Periodic approximation on all globally minimizing orbits

**Partial result.** For each fixed real kick $k$ in the [Chirikov standard map problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008373/), let $M$ be the set of points whose lifted paths minimize the discrete action on every finite segment. Write $s=m(M)$ for its normalized torus area. We keep the original Lebesgue weights and the flat torus $1$-Wasserstein error throughout.

- At most $9Q^2$ periodic orbit laws, of periods at most $3Q^{3/2}$, give integrated nearest-center error at most $54/Q$ on $M$ for every integer $Q\ge2$.
- The rotation distribution of $m|_M$ has density at most one. The full-torus mean error of any $n$ centers is at least $s^2/(128\pi n)$.
- The same list gives error at most $800/Q$ for empirical laws on windows of length $L\ge Q^2$ minimizing just on that window.

Thus superpolynomial emergence for the original map is equivalent to superpolynomial emergence on the complement of $M$. The set $M$ includes all invariant rotational graphs on the cylinder. Its area tends to one for small kicks, yet its complement has positive area for every nonzero kick. The existence of a parameter with high emergence is **open**.

The [proof](proof.md) uses area to count pair crossings. Single crossing then controls the index of an orbit relative to a periodic minimizing orbit. A subdivision of Farey intervals concentrates the extra representatives near small denominators. No regular parametrization of the minimizing laws is assumed.

## Reproduction

This is an expert-review problem. The proof is analytical. Run the optional diagnostics from this directory with Python 3.10 or later, standard library only.

~~~sh
python -B check.py
~~~

Compare with [check_output.txt](check_output.txt). The [script](check.py) tests the rational partitions, phase-averaged crossings, block couplings, disk constants and five negative controls. The two scaled columns bound the elementary error estimates multiplied by $Q$, rounded up to thousandths. The window check uses $L=Q^2$ and applies a separate mass cap to each leaf, a different finite check from the uniform summation in the proof. The values are analytical cost bounds for the tested partitions, not measurements of the map's emergence. The script neither computes periodic minimizers nor checks the infinite-time proof. See the [methods log](log.md).

## Relation to prior work

- [P. Berger, Emergence in dynamical systems, Problem 3.5](https://arxiv.org/html/2609.28264v1) poses the standard-map question.
- [P. Berger and D. Turaev, On Kolmogorov-typical properties of symplectic dynamics](https://arxiv.org/html/2507.11375v1) discuss regular KAM regions and prove a generic-family result in Theorem D. The fixed family here has no genericity assumption.
- [C. Golé, The Aubry-Mather Theorem, §10](https://www.science.smith.edu/~cgole/OLD/KOBO/NEW/chapter2.pdf) covers crossing and periodic minimization. [Chapter 6, Theorem 34.1](https://www.science.smith.edu/~cgole/OLD/KOBO/NEW/chapter6.pdf) gives the KAM input for the small-kick area statement.

The proposed advance is the uniform quantization estimate on the entire variational set and the area and finite-window estimates supporting it. Classical minimization and KAM results are used as prior work.
