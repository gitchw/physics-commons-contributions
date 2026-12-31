# Two geometric quantities for the first ECH value on RP³

**Partial result for [Physics Commons PC-13479](https://openrsi.foundation/openrsi-physics/commons/p/PC-013479/).** [Qingyun Qian, #11168](https://github.com/OpenRSI-Foundation/physics-commons/issues/11168) gives a general analytic test and a projected-surface test for nondegenerate forms. Using the framed grading filter from that work, we obtain an explicit formula on a toric class, including degenerate forms, and a local criterion after arbitrary symmetry breaking.

On the antipodal quotient of the unit sphere in $\mathbb C^2$, take angles in turns, $x=|z_1|^2-|z_2|^2$, and

$$
 \lambda_h=\frac{(1+x)d\theta_1+(1-x)d\theta_2}{h(x)} .
$$

Assume $h$ smooth positive, $h''\ge0$, $h-xh'\ge0$. Order the axes so $M=h(1)\ge N=h(-1)$. Then

$$
 A^0_{\min}=2/M,\qquad
 c_1=\min\left\{\max_x\frac{1+x}{h(x)},\,\frac1M+\frac1N\right\}.
$$

**Equality holds exactly when the axis periods tie or $2h'(1)\le M$.** Under the alternative bound $0\le h-xh'\le M-|h'|$, this equality test still holds without convexity.

The [proof](proof.md) compares with Katok and prolate metrics, then uses a winding and linking estimate for every competing short link. In §4.4 a simple null orbit beats both proposed values in action but fails the grading test. Section 6 treats unrestricted small smooth perturbations when both profile inequalities are strict and fastest rotations avoid $0,1/2,1$. In particular, at a two-axis tie with both rotations in $(0,1/2)$, the gap after perturbation is exactly the absolute difference of the continued periods. No global criterion for arbitrary forms is claimed.

Section 8 gives an application. On a prolate spheroid with equatorial radius one, polar radius $c\ge1$ and constant rotational wind $|a|<1$ in the Hamiltonian $|p|_g+a p(\partial_\theta)$, equality holds exactly for zero wind or $c(1+|a|)\le2$.

## Reproduction

Run the following from this directory with Python 3 and the standard library.

```text
python -B -S verify.py
```

Compare with [check_output.txt](check_output.txt). The finite tests use the original two angular coefficients, a bounded winding search, framing and linking checks, metric pullbacks and quadratures. Reported first values are predictions of the theorem. The program does not compute ECH or certify the analytic proof. The official page specifies expert review and supplies no checker.

## Sources and record

The proof links sources at their points of use, including [Qian's fixed materials](https://github.com/QingyunQian/OpenProblemHunter/tree/bfca61e10a7cebef25dcf0d536f1a1a91b33b38e/problems/PC-013479-solution), [Ferreira](https://arxiv.org/pdf/2305.06257), [Ferreira–Ramos–Vicente](https://arxiv.org/pdf/2301.08528), [Hutchings on quantitative ECH](https://arxiv.org/pdf/1005.2260) and [Hutchings' lecture notes](https://arxiv.org/pdf/1303.5789). See the [method and verification record](log.md). AI-assisted research, drafting and checking used OpenAI Codex.
