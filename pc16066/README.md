# A local-tail classification for finite-depth gravity-capillary Euler waves

This submission records a partial result for Physics Commons PC-16066. It treats the requested regime
`0 < Bo < 1/3`, `Fr > 1` under an explicit small-tail hypothesis in the exact finite-depth Euler spatial-dynamics formulation. The core of the wave is unrestricted. The result rules out a two-frequency tail once the full phase state, rather than only a plotted surface trace, is sufficiently small on a half-line.

## Result

Let `U(x)` be a classical two-dimensional, irrotational, inviscid, finite-depth travelling-wave solution in the standard Levi-Civita spatial-dynamics variables. Assume the free surface is a regular graph and there is no stagnation on the two tails. Fix

```
0 < Bo = sigma/(rho*g*h^2) < 1/3,       Fr = c/sqrt(g*h) > 1.
```

There is a number `delta > 0`, depending on the parameters and the regularity class, with the following property. If for one sign `s` the exact phase state satisfies

```
sup_{s x >= X} ||U(x)||_D < delta
```

for some `X`, where `D` is the Levi-Civita phase space, then exactly one of the following happens on that end.

1. The tail is the flat state.
2. There is an exact finite-depth periodic travelling wave `P_s` and a phase `theta_s` such that

```
||U(x) - P_s(k_s x + theta_s)||_D <= C exp(-gamma_s s x)       (s x -> +infinity).
```

Here `P_s` has one fundamental spatial frequency `k_s > 0`; its Fourier frequencies are integer multiples of `k_s`. The two ends can have different phase origins, but conservation of the spatial Hamiltonian forces their sufficiently small non-flat periodic limits to lie on the same local periodic orbit. Thus the far fields have the same small amplitude and period and may differ only by a phase shift. A tail with two incommensurate spatial frequencies is impossible under this small-tail hypothesis.

The theorem makes no smallness assumption on the core between the two tails.

## What is and is not claimed

This is a local-tail theorem. It does not classify solutions whose persistent tails leave every small neighborhood of the flat laminar state. It also does not prove that a global pulse with such tails exists. Those questions remain outside the result.

## Exact Euler spatial formulation

Use the complex-potential coordinates of Iooss. In a frame moving with speed `c`, the free surface is fixed at the upper coordinate boundary and the unknown phase state is

```
U = (alpha_0, alpha(y), beta(y))
```

with the harmonic Cauchy-Riemann equations, the kinematic condition, the Bernoulli condition including surface tension, and the flat-bottom condition. This is the full steady free-surface Euler problem. In the notation of Iooss, the system is an autonomous reversible evolution

```
U_x = F(Bo, Fr, U)
```

on a finite-depth function space. The reflection `x -> -x` is the reverser. The spatial Hamiltonian is the conserved flow-force/Bernoulli invariant of this formulation.

## Proof

### 1. The exact linear dispersion has one and only one physical wave number

Set the depth and gravity scales to one. The Fourier symbol of the linearized exact Euler problem is equivalent to

```
D(q) = Fr^2 - V_B(q),
V_B(q) = (1 + B q^2) tanh(q)/q,        B = Bo.
```

The value at zero is `V_B(0)=1`. Since `B<1/3`, the expansion is

```
V_B(q) = 1 + (B - 1/3)q^2 + O(q^4),
```

so `V_B` initially decreases. Also `V_B(q) -> infinity` as `q -> infinity`.

For completeness, the derivative vanishes exactly when

```
B = b_*(q) = [sinh(q) cosh(q) - q]
      / [q^2 (sinh(q) cosh(q) + q)].
```

The function `b_*` decreases strictly from `1/3` to `0`. One direct verification is to put `x=2q`. After multiplying `b_*'(q)` by the positive denominator, its sign is the sign of

```
4E(x) = x^2(cosh x + 1) - x sinh x - sinh^2 x
      = - sum_{n>=3} [2^(2n-1)-4n(n-1)] x^(2n)/(2n)! < 0.
```

Therefore `V_B` has one strict minimum. For `Fr^2>1`, the equation `V_B(q)=Fr^2` has exactly one positive root `q=k_0`, and it is simple because it lies on the increasing branch. The only purely imaginary spatial eigenvalues are consequently `+i k_0` and `-i k_0`. There is no zero spatial eigenvalue because `D(0)=Fr^2-1>0`.

Finite depth gives an isolated spectrum of finite multiplicity. The resolvent estimate and sectorial placement of the remaining eigenvalues in the finite-depth spatial problem give a positive spectral gap `gamma_0` between `+-i k_0` and the rest of the spectrum. This is the finite-depth point that fails in the infinite-depth limit.

### 2. Reduction of a small tail to a two-dimensional centre-stable problem

The finite-depth centre-manifold theorem for the exact Euler spatial system supplies a `C^r` centre manifold `W^c` tangent to the real eigenspace of `+-i k_0`. It is two-dimensional. The stable and unstable spectral subspaces are separated from it by `gamma_0`.

The usual Lyapunov-Perron construction on a half-line gives a local centre-stable foliation. Hence every solution which remains in the `delta`-neighbourhood for `x >= X` has a unique centre trajectory `V(x) in W^c` satisfying

```
||U(x)-V(x)||_D <= C exp[-gamma (x-X)]
```

for some `gamma` in `(0,gamma_0)`. The stable component is the exponentially decaying part. The unstable component is absent because the solution is bounded for the whole forward half-line. The same argument with `x` reversed handles the left tail.

This step is a statement about the full phase state. Smallness of the free-surface graph alone is insufficient because it does not control the harmonic velocity field or the distance to stagnation.

### 3. Every non-flat small centre trajectory is periodic

The exact spatial Euler system is Hamiltonian. Restricting its symplectic form and Hamiltonian to `W^c` gives a two-dimensional Hamiltonian system

```
z_x = J grad H_c(z).
```

Because `+-i k_0` is a simple imaginary pair, the quadratic part of `H_c` at the flat state is definite. The Morse lemma therefore provides local canonical coordinates `(p,q)` in which

```
H_c(p,q) = H_c(0,0) +- (p^2+q^2)/2 + O(|(p,q)|^3).
```

For every sufficiently small nonzero value of `H_c-H_c(0,0)`, the level set is one smooth closed curve. A non-equilibrium orbit on that level is periodic. The zero level is the flat equilibrium. Since `V` is an exact trajectory on the exact Euler centre manifold, the periodic curve is an exact periodic travelling wave, not a solution of a reduced model.

Combining this periodicity with the exponential tracking in Step 2 gives the asserted asymptotic formula. The phase is fixed modulo the period because the tracking error is integrable and the periodic orbit has nonzero angular speed.

### 4. The two ends have the same small periodic orbit

The spatial Hamiltonian is constant along the complete wave. Taking the limit along either end and using exponential convergence gives

```
H_c(P_+) = H(U) = H_c(P_-).
```

In the sufficiently small centre chart, each nonzero Hamiltonian level is a single closed curve. Therefore `P_+` and `P_-` are the same local periodic orbit, up to a translation in `x`. Their phases need not agree, which is exactly the allowed phase shift in PC-16066.

### 5. Exclusion of a quasiperiodic tail

A function converging exponentially to `P_s(k_s x+theta_s)` has asymptotic frequency set contained in `k_s Z`. Two incommensurate frequencies would prevent convergence to this periodic orbit. Hence an exact Euler pulse with a uniformly small phase-state tail cannot have a genuinely quasiperiodic tail.

## Relation to the existing literature

The result sharpens the established homoclinic-to-periodic picture by separating the local tail classification from the non-small core. Beale constructed exact capillary-ripple solitary waves. Iooss gave the finite-depth reversible spatial formulation, the isolated-spectrum/resolvent framework, and the finite-dimensional centre-manifold reduction. The 2016 numerical papers compute generalized solitary waves and explicitly state that their numerical tail is treated as one fundamental frequency while more general tails had not been ruled out. The present argument rules out the two-frequency alternative only in the explicit uniformly small full-state tail regime. It does not turn those numerical computations into a proof for arbitrary tail amplitudes.

The recent exact quasiperiodic construction in infinite depth is not a counterexample. It uses infinite depth, whose continuous spatial spectrum is precisely why the finite-depth centre-manifold reduction is unavailable. The finite-depth numerical quasi-periodic study also includes quasi-periodic bottom data and initial-value settings, and does not provide a two-frequency tail of a flat-bottom, two-dimensional, steadily translating pulse in the regime above.

## Reproducibility

No numerical computation is used in the theorem. The only calculation is the displayed one-variable dispersion calculation, which can be checked symbolically or by hand. The proof depends on the exact finite-depth spatial-dynamics centre-manifold theorem and on the stated smallness and no-stagnation hypotheses.

## Sources

- J. T. Beale, “Exact solitary water waves with capillary ripples at infinity,” *Communications on Pure and Applied Mathematics* 44 (1991). https://doi.org/10.1002/cpa.3160440204
- G. Iooss, “Travelling Water-Waves, as a Paradigm for Bifurcations in Reversible Infinite Dimensional Dynamical Systems,” *Documenta Mathematica*, Extra Volume ICM 1998. https://ems.press/content/book-chapter-files/27273
- D. Dutykh, D. Clamond and A. Duran, “Efficient computation of capillary-gravity generalized solitary waves,” arXiv:1510.06605. https://arxiv.org/abs/1510.06605
- T. Gao, Z. Wang and J.-M. Vanden-Broeck, “On asymmetric generalized solitary gravity–capillary waves in finite depth,” *Proceedings of the Royal Society A* 472 (2016). https://pmc.ncbi.nlm.nih.gov/articles/PMC5095445/
- J. Wilkening and X. Zhao, “Spatially quasi-periodic water waves of finite depth,” arXiv:2301.01289. https://arxiv.org/abs/2301.01289
- B. He, H. Xiao and J. Cao, “Spatially quasiperiodic gravity–capillary travelling waves in infinite depth,” arXiv:2612.10925. https://arxiv.org/abs/2612.10925

The independent checks are in validator.py and their output is in check_output.txt. They validate the one-variable algebra only and are not an Euler solver.
