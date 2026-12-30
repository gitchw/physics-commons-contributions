# PC-91382 · Range of a once-reinforced lattice walk

For each fixed $d\ge2$, consider the walk on $\mathbb Z^d$ that changes an undirected edge's weight from $1$ to $\beta$ on its first crossing. The [proof](proof.md) gives the **upper** side of
$$
\mathbb E_\beta |R_n|\asymp_d 1+(n/\beta)^{d/(d+1)}
\qquad(1\le n\le c_d T_d(\beta),\ \beta\ge1),
$$
where $c_d>0$ depends only on the dimension and
$$
T_d(\beta)=
\begin{cases}
\beta^4,&d=2,\\
\beta^{3+4/(d-1)}[\log(2\beta)]^{-(d+1)/(d-1)},&d\ge3 .
\end{cases}
$$

This window contains $n=\lfloor\beta^3\rfloor$ for each fixed $d$ and all sufficiently large $\beta$. There the linear upper bound grows as $\beta^2$, while our upper bound grows as $\beta^{2d/(d+1)}$. The lower side follows from Bou-Rabee and Peres. The [Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091382/) asks for all times at fixed sufficiently large $\beta$, which remains unresolved.

## Method

The proof bounds the depth of the tree formed by first arrivals. For a proposed ancestral path, the resistance losses to the origin telescope as the source moves along the path. An insertion joining two old vertices can change the voltage at both endpoints. A determinant estimate bounds the total cost of these changes. A stopped exponential estimate controls the number of departures from the root. The argument assumes neither mixing nor a particular shape of the visited set.

## Comparison with prior work

- [The original proposal by Xiaotian Li](https://github.com/OpenRSI-Foundation/physics-commons/issues/13553) gives the model, a discovery identity and a two-step check. Our bound covers an unbounded joint range of times and reinforcement strengths.
- [Bou-Rabee and Peres, arXiv:2610.00090v1](https://arxiv.org/pdf/2610.00090v1) prove the lower bound and a lower-tail estimate in Theorems 1.1 and 1.2. Proposition 7.1 gives the general upper bound $2+2dn/\beta$. We use their Lemma 8.1 and first-crossing correction (23), developing an exponential estimate in place of a mean occupation bound. The first part of their Problem 1 is PC-91382.
- [Bou-Rabee, Nguyen, Peres and Singh, arXiv:2610.10162v2](https://arxiv.org/pdf/2610.10162v2) treat a central drift on first departures, with $0<\kappa<1/d$ in Theorem 1.1. Their page 7 discusses the open edge-reinforcement question. The central drift theorem is not used here.
- [Elboim and Kozma, arXiv:2601.17972v1](https://arxiv.org/pdf/2601.17972v1) (Theorem 1, $d\ge6$, $\beta=1+a$) and [Collevecchio and Tarrès, arXiv:2612.32408v1](https://arxiv.org/pdf/2612.32408v1) (Theorem 1.1, lattice case $d\ge4$, $\beta=1/a$) establish transience and diffusion for small reinforcement. Those theorems do not supply a large-$\beta$ threshold for this bound.

## Verification

This is an analytic result subject to expert review. Read [proof.md](proof.md) for all parameter restrictions and the derivation. For optional finite checks, run from this directory using Python 3.9 or newer.

```text
python -B -I verify.py
```

[verify.py](verify.py) uses exact rational arithmetic and the standard library. It checks a cycle update, current balance, the determinant ratio, the leaf and drift identities, and the two-step range. Negative controls reject two incorrect voltage estimates and a directed-edge variant. The cycle shows why the factor in (3) matters. See [check_output.txt](check_output.txt) and [log.md](log.md). These checks do not establish the asymptotic theorem.

The mathematical argument and checks were developed with OpenAI Codex (GPT-6.3 Astra, xhigh).
