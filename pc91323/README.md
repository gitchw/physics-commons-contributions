# PC-91323 · One frequency and the fifth Michelson minimum

**曹皓玮 | 广州工商学院 | [gitchw](https://github.com/gitchw)**

[Proof and computation](submission/solution.md) · [Complete local output](check_output.txt) · [Research log](log.md)

The minimum with only the alternating frequency protected has the same normalized limit as the original problem. A parity correction makes the relaxed ratios monotone and gives a finite-seed criterion for improving the upper bound. We also sharpen the all-order additive lower bound and prove **$N_5=61$**, with eight ordered pairs in one symmetry orbit. The question whether the limit is 1 remains open.

## Replay

Run from this directory with Python 3.9+ and a C++11 compiler (default `g++`, or set `CXX` to a compiler executable). The scripts use the standard library and need no network or third-party packages.

```sh
python -B submission/replay.py
```

The driver compiles in a temporary subdirectory of the current directory, enumerates all candidate filters, checks the cited 63-entry template, verifies the survivors and compares the transcript with `check_output.txt`. A successful run ends with `Reproduced check_output.txt`. Allow a few minutes on one CPU core. The largest lookup table uses fewer than 44 MB for its keys and chain arrays. Tested with Python 3.13.9 and GCC 4.9.2 on Windows.

For a separate inspection on a POSIX shell, keep the generated rows with

```sh
g++ -O3 -std=c++11 -Wall -Wextra -pedantic submission/enumerate.cpp -o enumerate
./enumerate > filters.txt
python -B submission/template_check.py
python -B submission/verify.py filters.txt
```

The row digests are SHA-256 of the ASCII rows sorted separately by length, each followed by a single LF. The verifier rejects missing groups, omissions, duplicates and changed rows. The embedded negative tests exercise these failures. A digest only checks that the input is intact. The lower bound relies on the generator and its coverage proof. Each `blind` line is an exact sign-change certificate and each `valid` line gives a surviving normalized ordered pair.

There is no official checker for this expert-review problem. The transcript records our own replay. This is an AI-assisted partial result prepared with OpenAI Codex (GPT-6.3), Python, C++, Git and GitHub CLI. The work log is a research summary. No full session export is included.

## Sources and credit

- Xinglang Zhang and Zhiqing Cui, [original proposal and model](https://github.com/OpenRSI-Foundation/physics-commons/issues/12157) and [fixed proof, commit 983e561](https://github.com/DelicateNorman/michelson-blind-frequencies/blob/983e561eabc39feae30b4cc9c93990d4afe93e00/proof.md). We use their affine obstruction, operator lifts, numerical template and joining method. Section 2 of our proof explains why the construction extends to the one-frequency minimum.
- [Physics Commons catalogue](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91323) and [accepted contribution index](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) for scope and overlap checks.
- Background abstracts consulted only for context include [Tinto and Dhurandhar](https://arxiv.org/abs/2307.07585), [Buhler et al.](https://arxiv.org/abs/1912.03491), [Dhurandhar et al.](https://arxiv.org/abs/1001.4911) and Wang's [hybrid Relay](https://arxiv.org/abs/2403.01490) and [PD4L](https://arxiv.org/abs/2502.03983) papers. No proof step depends on those abstracts.
