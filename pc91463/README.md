# PC-91463 · Strict convexity of the peak position

On the split circular wire at heights $\pm H$, let $D(H)=2-F(H)$. The retained fraction $D(H+s)/D(H)$ has a unique peak at $H_s$ for every increment $s>0$ in the half-height. We study how that maximizing height moves.

**The peak moves toward smaller heights at a strictly decreasing speed.** We prove $H_s''>0$ and $-1/2<H_s'<0$ for every positive step. Its full range is the open interval $(h_\infty,h_*)$, where $h_*$ minimizes $L=F'/D$ and $L(h_\infty)=\pi$. We certify $0.02505<h_\infty<0.02520$. Section 6 gives the positive quadratic correction to $h_*-s/2$ at small steps and the leading correction of order $s e^{-\pi s}$ to $h_\infty$ at large steps.

[Proof](proof.md) · [Verifier](verify.cpp) · [Recorded output](check_output.txt) · [Work log](log.md)

## What is added

The [public review on #15511](https://github.com/OpenRSI-Foundation/physics-commons/issues/15511#issuecomment-8234378188) established unimodality, $-1<H_s'<0$ and $H_s=h_*-s/2+O(s^2)$. [The decision on #15592](https://github.com/OpenRSI-Foundation/physics-commons/issues/15592#issuecomment-8244832374) also confirms the original question has been answered. The public review has a narrower enclosure of $h_*$ than the one used here.

Our additional result compares the two heights where the logarithmic rate agrees. A bound on its third derivative over a central interval and two curvature inequalities outside that comparison give strict convexity for all step sizes. This yields the sharp derivative bounds and the exact common intervals on which every ratio increases or every ratio decreases. Sections 2–5 include a self-contained verification of the single trough needed in Section 6.

## Method and scope

Zhang and Cui gave endpoint results and a diagnostic boundary iteration. We construct the graph from a normalized version of their boundary equation. A reflected strip kernel controls the small-height limit. Taylor enclosures in a function space control the remaining range, including the infinite spatial tail and up to four parameter derivatives. The two descriptions overlap.

The written argument and finite verifier work together. The verifier checks auxiliary constants for Section 4 and the inequalities detailed in Sections 5–6. There is no official platform checker for this problem. The mathematical argument and implementation require review. No formal proof assistant was used.

## Replay

Use a single process on x86-64 with IEEE binary64 arithmetic as specified in Section 5.5. Tested with GNU C++ 4.9.2. From this directory on a POSIX shell run

~~~sh
g++ -std=c++11 -O2 -fno-fast-math -ffp-contract=off -msse2 -mfpmath=sse verify.cpp -o verify
./verify
~~~

On Windows use the same compiler options with output name verify.exe and run it in PowerShell with the current-directory prefix. The expected exit code is zero. Look for the strip check, 44 covered parameter intervals, the bracket, height, curvature and coefficient checks, and six rejected negative controls. Rounded diagnostics may vary with the predictor. No input files, external libraries or network access are needed.

## Attribution and sources

- [Physics Commons PC-91463, original proposal by Xinglang Zhang and Zhiqing Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/14279) and [number assignment](https://github.com/OpenRSI-Foundation/physics-commons/issues/14279#issuecomment-8211001305).
- [Zhang and Cui, *Force saturation in a stretched soap film*, fixed text](https://github.com/DelicateNorman/split-circle-film/blob/97bdae05e9227d4c3df16a3caca5068554296b7a/proof.md) and [their audit](https://github.com/DelicateNorman/split-circle-film/blob/97bdae05e9227d4c3df16a3caca5068554296b7a/audit.md). Sections 1, 3, 6 and 7 supply the geometric starting point, the sufficient criterion and the diagnostic equation. Their two effective decreasing ranges assumed minimum step sizes.
- [Denis Titov, #15511](https://github.com/OpenRSI-Foundation/physics-commons/issues/15511) and [revised proof](https://github.com/DTitovAI/physics-commons-research/blob/76e761a0dda752997ad3314babd0bb2d1cc6c830/pc-91463/proof.md) give a uniform window and the converse criterion. See also the linked public review by u9lyfish above.
- [Zequn Xie, #15592](https://github.com/OpenRSI-Foundation/physics-commons/issues/15592) and [pinned proof](https://github.com/zqxie77/physics-commons/blob/b158adf946cac70d1206707225f68ef7dfa21b24/solutions/zqxie77/PC-91463/submission/proof.md) give an interval proof of the single trough and uniqueness for every step.
- For background we checked [Mazet, Rodríguez and Rosenberg, Theorem 3.3 and Remark 3.4](https://arxiv.org/pdf/0806.0498v1), [Casteras, Heinonen and Holopainen, Lemma 2.3](https://arxiv.org/pdf/1605.01935v2), and [Walzel et al., normal forces between separate frames](https://arxiv.org/pdf/2203.16140v3). The proof here constructs the bounded graph directly. The gradient estimate and separate-frame measurements are not inputs to the certificate.

AI assistance included derivation, programming, checks and exposition using OpenAI Codex with gpt-6.3-astra at xhigh reasoning effort.
