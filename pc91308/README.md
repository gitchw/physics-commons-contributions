# PC-91308 — Long-wave vertical frequencies at fixed contrast

[Main proof](longwave_endpoint.md) · [Original submission #14124](https://github.com/OpenRSI-Foundation/physics-commons/issues/14124) · [Original materials](https://github.com/gitchw/physics-commons-contributions/tree/f18dc5b8f8e28d722158acc41c68f33ceb981766/pc91308)

For each fixed $0<h<1$, no sequence of vertical modes with $N\to\infty$ and $k/N\to0$ can sustain a growth rate bounded below by a positive constant. With $\sigma_{N,k}$ denoting the growth rate in mode $e^{ikz}$ including the zero floor, the result is

$$
 \lim_{\delta\downarrow0}\limsup_{N\to\infty}
 \sup_{|k|\le\delta N}\sigma_{N,k}(h)=0.
$$

The same holds with the one-material-period restriction in $x$. All streamwise residues are allowed in the unrestricted statement, the full $y$ circle is retained, and $k$ may vary with $N$. The proof gives no explicit rate in $\delta$ and leaves the comparison for $|k|/N$ bounded away from zero unresolved.

## What the correction changes

The energy estimate uses the lower diffusivity bound $(1-h)/N^2$. Equation (3) acts on the Bloch amplitude with $L_\alpha$. Equation (4) and the weighted maximum argument use $L_0$ on the squared modulus and its weighted product. The proof details the zero Fourier mode, gauge, growth and local regularity. These corrections preserve the claim of #14124.

## Sources and scope

- [Xinglang Zhang and Zhiqing Cui, proposal #11989](https://github.com/OpenRSI-Foundation/physics-commons/issues/11989) gives the model. Their [fixed research note](https://github.com/DelicateNorman/striped-shear-dynamo/blob/55a71d3148b7718109cb0b33ab10b0d62d5a270d/proof.md), §2 (5)–(6), §3 (8)–(11) and the first paragraph of §4, supplies the horizontal reduction and the compactness direction from expanding tori to a line cylinder. The full-field energy estimate lets us pass the divergence constraint to that limit.
- [Yue Ma, #13221](https://github.com/OpenRSI-Foundation/physics-commons/issues/13221) proves exact period selection for sufficiently small fixed contrast and sufficiently large $N$ depending on $h$. This is related prior work. The endpoint argument does not use the phase-curvature theorem in [Ma's pinned proof](https://github.com/yuema137/physics-commons-tasks/blob/cb32adfa5bc5a4885ba1ca95f3378408c9782bff/results/pc-091308-striped-shear-period/PC-91308.txt).
- [The finite-torus argument](proof.md) covers exactly $k=0$. It is supplementary. The [original work log](log.md) is preserved as submitted.

## Checking the argument

[Physics Commons](https://openrsi.foundation/openrsi-physics/commons/p/PC-091308/) specifies expert review. There is no official checker. To inspect the proof and compare the corrected text with the original, run these commands from the repository root.

~~~powershell
Get-Content -Encoding utf8 ./pc91308/longwave_endpoint.md
git diff --check f18dc5b8f8e28d722158acc41c68f33ceb981766 HEAD -- pc91308
git diff f18dc5b8f8e28d722158acc41c68f33ceb981766 HEAD -- pc91308
~~~

Check the normalization before (1), the passage from (2) to (3), and the ordinary product rule at the positive maximum after (4). No numerical approximation enters the proof.

The original work used OpenAI GPT-6.3 Astra (xhigh) in Codex, PowerShell, Python, Git, GitHub CLI and read-only web access. The correction used Codex, PowerShell, Python with SymPy for algebra checks, Git, public HTTP GET requests and web search.
