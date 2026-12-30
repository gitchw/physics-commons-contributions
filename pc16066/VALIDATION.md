# Reproducibility and validation

This result is analytic. No solver, numerical continuation, GPU, or external dataset is needed.

The displayed dispersion calculation can be checked with any computer algebra system, or with the following independent identities.

1. `V_B(q)=(1+B q^2)tanh(q)/q`.
2. `V_B'(q)=0` is equivalent to `B=b_*(q)` in the submission.
3. With `x=2q`, the numerator controlling `b_*'(q)` is
   `4E(x)=x^2(cosh x+1)-x sinh x-sinh^2 x`.
4. Its Taylor series is
   `-sum_{n>=3}(2^(2n-1)-4n(n-1)) x^(2n)/(2n)!`, whose coefficients are strictly negative.

Negative test. If `B=1/3`, the quadratic term at zero vanishes and the displayed monotonicity argument no longer supplies a strict minimum. If `Fr=1`, zero is a spatial eigenvalue. These are precisely excluded by the theorem. If the tail is small only in surface height while the phase state is not small, the centre-stable argument does not apply. If depth tends to infinity, the isolated-spectrum hypothesis fails.
