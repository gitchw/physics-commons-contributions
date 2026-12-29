# PC-15850 partial result

This material proves a concrete positive subclass of the Birkhoff-normal-form question.

For

\[
H=\sum_{j=1}^{2}\nu_j\left(\frac{p_j^2+q_j^2}{2}
       +\frac{\varepsilon_j}{4}q_j^4\right),
\qquad (\nu_1,\nu_2)=(1,\sqrt2),\quad \varepsilon_j>0,
\]

the frequency is Diophantine, the twist Hessian is invertible, and the two one-degree-of-freedom action inverses give an actual analytic symplectic conjugacy. The normal form is analytic on

\[
|I_j|<\frac{1}{200\varepsilon_j}\qquad (j=1,2).
\]

The proof derives this radius from the complex action integral and a Rouché argument. It does not infer convergence from finite formal coefficients. The family is separable, so it does not settle the coupled two-degree-of-freedom case.

## Files

- proof.md contains the theorem and proof
- verify.py checks the exact rational inequalities and Diophantine norm identities used in the radius estimate
- check_output.txt records the verifier and its negative controls
- log.md records the public research procedure and source checks

## Reproduce

    python -B -I verify.py

The problem has expert review rather than an official machine checker.

## Sources

- Physics Commons founding card PC-15850
  <https://openrsi.foundation/openrsi-physics/commons/p/PC-015850/>
- Fayad and Krikorian, *Some Questions Around Quasi-Periodic Dynamics*, Question 29
  <https://webusers.imj-prg.fr/~bassam.fayad/ICM_FayadKrikorian-cor.pdf>
- Krikorian, *On the Divergence of Birkhoff Normal Forms*
  <https://arxiv.org/abs/1906.01096>
- de la Llave and Saprykina, *Convergence of the Birkhoff normal form sometimes implies convergence of a normalizing transformation*
  <https://arxiv.org/abs/2103.13535>
- Tarama and Francoise, *Analytic extension of Birkhoff normal forms for Hamiltonian systems of one degree of freedom*
  <https://www.kurims.kyoto-u.ac.jp/~kenkyubu/bessatsu/open/B52/pdf/B52_013.pdf>
- Prior same-topic proposed submission #14256
  <https://github.com/OpenRSI-Foundation/physics-commons/issues/14256>

## Tools

OpenAI GPT-6.3 Astra with xhigh reasoning, Codex desktop, PowerShell, Python 3 standard library, and read-only GitHub GET requests. No external write or agent delegation was used.
