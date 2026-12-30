# PC-10667 · A smaller upper factor for arbitrary planar magnetic fields

For the [Physics Commons problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-010667/), the [proof](proof.md) gives the following **partial result** for every real locally square-integrable vector potential and every nonempty planar open set of finite area.

$$
R_\gamma\ \le\ C_\gamma\ \le\
\left(1-\frac{w_\gamma}{3500}\right)
\left(\frac53\right)^{3/2}
\left(\frac{\gamma}{\gamma+1}\right)^\gamma,
\qquad 0\le\gamma<\frac32.
$$

Here $w_\gamma=1$ up to and including order one, and $w_\gamma=1-3^{3/2}(1-1/\gamma)^\gamma$ above one. At zero the last power is one and the count is strict. The known lower factor $R_\gamma$ equals $2$ at zero, $2(\gamma/(\gamma+1))^\gamma$ between zero and one, and $1$ from order one onwards.

The new upper bound at order one is $\frac{3499}{7000}(5/3)^{3/2}$. The corresponding lower bound for the sum of the first $N$ eigenvalues has coefficient $4\pi(3/5)^{3/2}(3500/3499)$ multiplying $N^2/|\Omega|$. Whether the coefficient can reach $2\pi$ remains open.

## What changes in the argument

1. A square retained in the one-dimensional operator-valued Lieb–Thirring estimate, averaged over directions, bounds a weighted distance between the modulus of a projection kernel and an explicit radial function.
2. The projection rank fixes an unweighted norm. A continuous spectral multiplier and the coordinate sum rule control the change of weight even if the chosen rank cuts through a multiple eigenvalue. The mismatch of the two norms forces a positive uniform deficit.
3. A pointwise comparison of three scaled powers propagates the gain above order one. The saving vanishes in the limit at order $3/2$.

## Scope compared with prior work

- [Erdős, Loss and Vougalter, Theorem 1 and pp. 894, 906](https://aif.centre-mersenne.org/item/10.5802/aif.1777.pdf) prove the sharp sum bound for a constant field and ask about general fields. Their failure of a stronger pointwise comparison does not decide the sum bound. [AIM 424](https://raw.githubusercontent.com/MColbrook/AIM/29860350ae22fb3bd104cc0ba0c1051a9219b537/problems/424-does-the-sharp-liyau-bound-hold-for-varying-magnetic-fields.md) records the smooth bounded-domain order-one question.
- [Frank, Loss and Weidl](https://arxiv.org/pdf/0710.1078) give the sharp homogeneous-field factors and the arbitrary-field upper estimate in Appendix A. [Frank, Theorems 3.1 and 3.6](https://arxiv.org/pdf/0903.0561) gives the planar comparison in the problem's normalization. We reduce their general upper factor at every order requested. The main analytic input is [Laptev and Weidl, Theorem 2.2](https://arxiv.org/pdf/math-ph/9903007).
- [Levitin, Polterovich and Speciel](https://arxiv.org/pdf/2610.40223) give a sharp bound from order one on bounded planar domains for potentials of class $C^1$ and curl zero off a finite set of punctures, and estimates involving the curl norm for bounded fields. We use the elementary coordinate sum rule also appearing there. Our bound needs no curl norm.
- [PC-3117 issue 5844](https://github.com/OpenRSI-Foundation/physics-commons/issues/5844) and its [fixed proof](https://github.com/JD-AI-Research-Labs/physics-commons-pc3117/blob/db2a1c863a9a036a1afca0fd23ec930add1317c7/paper.md) give factor one for sufficiently weak periodic perturbations of a positive field up to a fixed energy ceiling at orders at least one. The present argument is independent of that result. It applies at every energy without periodicity or smallness and gives a weaker coefficient on the overlap with the present exponent range.
- The disk results of [Baur and Weidl](https://link.springer.com/article/10.1007/s13324-024-01008-8) and [Baur](https://arxiv.org/abs/2611.38739v2) concern homogeneous or zero fields. [Compensated dimensional lifting, Theorem 1](https://arxiv.org/pdf/2612.37724) starts in dimension three. None of these restrictions is part of (1) of the proof.

## Reproduction and limits

Read [proof.md](proof.md) for the analytic argument. From this directory run

```console
python -B verify.py
```

The script uses only Python's standard library. It checks rational inequalities including the strict separation in (11), then runs finite regression and negative tests. Compare with [check_output.txt](check_output.txt). A failed test of an enlarged saving indicates a limit of this certificate. It gives no counterexample to that stronger estimate. There is no official checking program for this problem. The operator estimates and the proof across the continuum of powers require expert review.

[Research log](log.md) · AI-assisted research and drafting with OpenAI Codex, GPT-6.3 Astra, reasoning effort xhigh.
