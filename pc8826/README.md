# A corrected physical-time survival bound for the cardioid period-2 orbit

This is a correction to the result in commit
91a4f732b26ea6a3d71506ac3a9bcb20bc04f1e1. The review of issue #14218 by
[u9lyfish](https://github.com/OpenRSI-Foundation/physics-commons/issues/14218#issuecomment-8200638332)
identified a factor-of-two error in the last time conversion. The unstable
multiplier 4 belongs to a two-flight return, so the corrected bound is
\[
 \limsup_{t\to\infty}-\frac1t\log P_{s_0}(t)
 \leq \frac{\log 4}{3\sqrt 3}
 =0.266792474189543\ldots .
\]

For every \(s_0\in(-0.4,0.4)\), the same smooth strictly positive initial
density class as in the original statement obeys this bound. The proof below
uses the exact period-2 orbit \((s,p)=(\pm1/2,0)\), its return multiplier 4,
and a nonlinear local stable strip. Two flights have total limiting physical
time \(3\sqrt3\), so the exponent is \(\log4/(3\sqrt3)\).

This remains a partial result. It does not prove escape-rate existence,
equality, a lower bound, or continuity of the full escape-rate function.

## Reproduction

The proof is in `submission/proof.md`. The exact arithmetic verifier is
`submission/check.py`, and its recorded output is in
`submission/check_output.txt`. From this directory, run

    python -B submission/check.py
