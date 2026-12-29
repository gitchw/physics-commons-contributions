# Exact zero-entropy slices for the negative-b Lozi family

This submission gives a rigorous partial result for PC-6623. For the Lozi map
\[
L_{a,b}(x,y)=(1-a|x|+by,x),\qquad b\ne0,
\]
with entropy on the one-point compactification, put
\[
q_0=(\sqrt{13}-3)/2.
\]

For every \(q\) with \(0<q\le q_0\) or \(q\ge q_0^{-1}\), the zero-entropy half-slice \(b=-q,\ a\le1+q\) is proved exactly:
\[
a\le1+q\quad\Longrightarrow\quad h_{\rm top}(L_{a,-q})=0.
\]

For \(0<q\le q_0\), the proof also classifies the finite recurrent set on the zero side. If \(a\le-1-q\) it is empty. If \(-1-q<a<1+q\), it consists of the fixed point
\[
(1/(1+a+q),1/(1+a+q)).
\]
At \(a=1+q\), it is the segment
\[
\{(x,y):x,y\ge0,\ x+y=1/(1+q)\},
\]
with one additional period-three orbit exactly at \(q=q_0\). The orbit is
\[
(-1/2,1+q/2)\to(0,-1/2)\to(1+q/2,0)\to(-1/2,1+q/2).
\]

The range \(q_0\) is the endpoint of this proof. At the exact negative control \(q=1/3\), \(a=1+q\), the orbit
\[
(1/16,1/16)\to(17/16,1/16)\to(-7/16,17/16)\to(1/16,1/16)
\]
shows that the recurrent-set classification above cannot be extended unchanged past \(q_0\).

The proof is analytic. It bounds negative excursions, uses a quadratic dissipation identity, handles the endpoint separately, and transfers the result to \(q\ge q_0^{-1}\) by an explicit inverse conjugacy. The verifier checks exact rational and symbolic identities only.

This is a partial result. It does not prove that \(a=1-b\) is a boundary of the full zero-entropy set because no positive-entropy result arbitrarily close on the right is claimed here.

## Reproduction

From this directory run

~~~powershell
python -B verify.py
~~~

The expected final line is

~~~text
All exact auxiliary checks passed. The theorem proof is analytic.
~~~

## Sources used

- Yildiz, *Monotonicity of the Lozi Family and the Zero Entropy Locus*, arXiv:1007.0070, https://arxiv.org/abs/1007.0070
- Yildiz, *Discontinuity of Topological Entropy for the Lozi Maps*, arXiv:1007.0071, https://arxiv.org/abs/1007.0071
- Misiurewicz and 艩timac, *The zero entropy locus for the Lozi maps*, arXiv:2411.17836, https://arxiv.org/abs/2411.17836
- Kvaternik, *Accumulation sets and zero entropy dynamics in the Lozi map*, arXiv:2604.22632, https://arxiv.org/abs/2604.22632
- Kvaternik, *Tangential homoclinic points for Lozi maps*, arXiv:2412.12536, https://arxiv.org/abs/2412.12536
- Arai and Ishii, *On parameter loci of the H茅non family*, arXiv:1501.01368, https://arxiv.org/abs/1501.01368
- Boro艅ski, Ou, Schuback and Trilles, *Discontinuity of the prime end rotation number of a Conley attractor in the Lozi family*, arXiv:2612.30494, https://arxiv.org/abs/2612.30494

## Tools and settings

OpenAI GPT-6.3 Astra (xhigh), Codex, PowerShell, Python 3.13.9 with SymPy 1.14.0, pdftotext, and GitHub/web GET requests. No external write was made.
