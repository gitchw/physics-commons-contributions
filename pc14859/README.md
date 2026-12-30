# PC-14859 · How much mass does an extensive boundary ring require?

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014859/) · [Proof](proof.md) · [Exact checks](verify.py) · [Output](check_output.txt) · [Work log](log.md)

**Partial result.** In the stationary continuum model of Fava, Ginelli and Mahault, a bounded tangential ring of nonvanishing relative width requires a disk mean density

$$
m > \rho_M=\rho_c-2w^2/9, \qquad w=\varpi .
$$

In the large-disk limit its disordered core has density $\rho_M$, and the jump at the inner edge is $2w^2/3$. The core radius divided by the disk radius is $\sqrt{3Y/2}\exp(2/3-Y)$, where $Y>2/3$ solves $Y^2-Y=(m-\rho_c)/w^2$. The ring can lose all its relative width while retaining a finite local contrast. Sections 2–3 of the proof specify the sign, stationarity, boundedness and error assumptions. The derivation keeps diffusion through the inner front. It does not assume a monotone profile.

## Why density alone can be inconclusive

Set $B=(m-\rho_c)/w^2$ and impose the scaled rim amplitude $J=aS(R)/w^2$ on the unforced interior equations, with $a$ defined in §1. Take $m,\rho_M>0$. At $J=2/3$ the threshold $B=-2/9$ is sharp. Fixing $J=1/3$ instead gives two stationary families at the same data throughout $-2/9<B<-1/6$ as the disk grows. One has an extensive annulus. The other has a thin layer of order with vanishing area fraction.

For $B=-1/5$, $J=1/3$ and every $0<\epsilon\le10^{-5}$, §5.6 separates the two solutions at $r/R=0.998$. The first has scaled order at least $2/3$ and the second at most $1/3$. Here $\epsilon$ is a continuum length divided by $R$. This conservative sufficient window does not locate the minimum size for coexistence.

The imposed interior traces give a sharpness construction. The actual light layer and exterior may select different slopes or branches. Section 6 bounds the required global density at fixed illuminated fraction and gives a separate particle-noise test. The microscopic $\beta$ dependence of the coefficients, stability and the sharp-transition versus crossover question for the stochastic particle system remain unresolved. The proof uses no new experimental data or fitted escape rate.

## Reproduction

Read [proof.md](proof.md) for the analytic argument. From this directory, with Python and SymPy available, run

```sh
python -B verify.py
python -B -O verify.py
```

Both commands give [check_output.txt](check_output.txt) with Python 3.13.9 and SymPy 1.14.0. They require no network, input data or randomness. The program checks tensor projections, radial identities, obstacle residuals and exact rational bounds, including negative controls. Compactness, comparison, fixed points and the implication for the physical model require mathematical review. Physics Commons specifies expert review for this problem.

## Sources and relation to prior work

- [Physics Commons PC-14859](https://openrsi.foundation/openrsi-physics/commons/p/PC-014859/) defines the question and records the small-torque observation.
- [G. Fava, doctoral thesis, arXiv:2609.28593v1, ch. 5, printed p. 112](https://arxiv.org/pdf/2609.28593v1#page=127) discusses an apparent density-dependent onset. The [university copy](https://irinsubria.uninsubria.it/retrieve/9e645056-bb98-40c6-b6c8-d4e85308b95d/PhD_Thesis_gfava_final_corrected_pdfA.pdf#page=119) is the source listed by Commons.
- [G. Fava, F. Ginelli and B. Mahault, arXiv:2604.24232v3](https://arxiv.org/pdf/2604.24232v3), Eqs. (1)–(6), Fig. 4, Appendices A and C, and Supplemental Material I, III and V. Their finite-size winding change and large-peak approximation motivate the question. Our contribution is the radial selection proof, finite-size bounds and nonuniqueness construction for their stationary equations.
- [E. Bertin et al., arXiv:1305.0772v1, §4](https://arxiv.org/pdf/1305.0772v1) already give the planar band constants corresponding to $2/9$ and $4/9$. [S. Ngo et al., Eq. (4) and following discussion](https://arxiv.org/pdf/1312.1076) distinguish existence of planar bands from their stability.
- [R. S. Laugesen, Math 554, Theorem 1.17](https://publish.illinois.edu/rlaugesen/files/2023/07/554-Lectures.pdf#page=23) gives the compact fixed-point theorem used in §5.
- Related Commons work [#12001 on PC-14860](https://github.com/OpenRSI-Foundation/physics-commons/issues/12001) treats a [high-noise planar response](https://github.com/fykuang02/open-problem/blob/518ac766880033328f1dda106ba5e2aae80251a1/problems/PC-14860/README.md) of the discrete dynamics. No result from that expansion is assumed here.
