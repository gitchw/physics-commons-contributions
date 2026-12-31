# PC-91600 · The speed on wide cycles

For a ring with $K$ columns write $C_K=Kv_K$, the limiting height gained per $K$ arrivals. We prove that $C_K$ converges to the speed $\rho_1$ of the corresponding process on the infinite line. Every nontrivial integer multiple of a width has strictly higher speed. For $K\ge12$ we obtain

$$
3.7448<C_K<\rho_1<4.445.
$$

Whether $\rho_1=4$ remains open. The estimate near $4.057$ in [Matijasevick, §7.2](https://arxiv.org/pdf/2610.21094) is simulation evidence only.

[The proof](proof.md) first compares inverse speeds through the time needed to grow a path of $m$ marks. It gives an explicit error of order $\sqrt{\log K/K}$ and proves strict improvement along multiples by splitting the clocks of a periodic lift. These results are analytic. The last two sections give the numerical bounds using a single retained profile for the lower bound and a collection of dominating profiles for the upper bound.

## Reproduce the certificate

In this directory, using a C++11 compiler with signed 64-bit integers and at least 32-bit `int`, run

```sh
g++ -O3 -std=c++11 -Wall -Wextra -pedantic verify.cpp -o verify
./verify
```

On Windows use `verify.exe` for the output name and `.\verify.exe` to run it. Compare with [check_output.txt](check_output.txt). The [verifier](verify.cpp) builds both tables, rejects incorrect constant potentials, regenerates the two candidate vectors and checks every inequality using integers. No input data or third-party library is needed. This is an author-supplied certificate for an expert-reviewed problem. It checks the numerical inequalities. The path comparison and the link from the finite tables to the original process require the written proof.

## Sources

- [Physics Commons PC-91600](https://openrsi.foundation/openrsi-physics/commons/p/PC-091600/) and [proposal #15744](https://github.com/OpenRSI-Foundation/physics-commons/issues/15744) give the question and normalization.
- [Mansour, Rastegar and Roitershtein](https://arxiv.org/pdf/1903.12548) state the conjecture. [Atar, Athreya and Kang](https://www.maths.tcd.ie/EMIS/journals/EJP-ECP/article/download/1032/1032-3429-1-PB.pdf) develop the strip bounds and a finite-cluster lower process. [Braun](https://arxiv.org/pdf/2001.09836) specifies the width range. [Matijasevick](https://arxiv.org/pdf/2610.21094) gives the fixed-width limit and the remaining convergence question.
- [Penrose, Theorem 2.1](https://arxiv.org/pdf/math/0608540) supplies the infinite-line law of large numbers. [Aldous, Lemma 1](https://arxiv.org/pdf/1604.06418) gives background on remaining-time functions for monotone hitting problems.

The [method log](log.md) records the searches, exploratory calculations and checks.
