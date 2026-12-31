# PC-91627 · Persistence in the critical diamond network

For rate-one local redraws, let $q_k(T)$ denote uninterrupted conduction over $[0,T/\zeta^k]$ starting in equilibrium. Write $p=(\sqrt5-1)/2$ and $\zeta=4p^2$. At each fixed $T$ the probabilities increase to a limit $q(T)$. The following bounds hold for $T\ge1$ with absolute positive constants $c,C$.

$$
 \max\{p e^{-(1-p)T},\,0.54 e^{-0.26121T}\}
 \le q(T)\le C e^{-cT^\beta},\qquad
 \beta=\frac{\log(1/(4p^4))}{\log(\zeta/(4p^4))}=0.559579909\ldots
$$

A short certificate gives $0.441165<q(1)<0.441589$. There is also a multiplicative equivalent $B(T)$ with $1\le q(T)/B(T)\le1+(6/p)e^{-(1+p)T}$. It is a finite positive sum of exponentials built from a time-independent recursion on binary words. The recursion can be costly. The elementary upper and lower bounds still differ in the power of time, and positivity of the logarithmic decay rate is open here.

The [proof](proof.md) compares every list of required times under a single diamond replacement and then passes to dense grids. A power-mean inequality controls rare large conditional crossing probabilities. For the comparison function, the generator killed on disconnection supplies a moment recursion and positive quadrature bounds. The depth limit always comes first.

## Reproduction

This [Physics Commons problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091627/) uses expert review. The local [finite checks](check.py) require only Python 3.10 or later and the standard library. Run from this directory.

~~~sh
python -B check.py
~~~

Compare with [check_output.txt](check_output.txt). The checks include independent finite generators, negative controls, exact small moment certificates and scalar inequalities. The all-order estimates require the written proof. See the [method log](log.md) for scope and provenance.

## Background

- [Original proposal by Xiaotian Li, issue 15868](https://github.com/OpenRSI-Foundation/physics-commons/issues/15868) for the time convention and stationary loss-rate check.
- [Alves, Baldasso, Moreira and Teixeira, Percolation on hierarchical lattices](https://arxiv.org/html/2606.11503v1), Theorem 4.1 for two times and Section 12, Problem 7 for persistence.
- [Hammond, Mossel and Pete, Exit time tails from pairwise decorrelation in hidden Markov chains, with applications to dynamical percolation](https://arxiv.org/abs/1111.6618) for related work on exit tails.
