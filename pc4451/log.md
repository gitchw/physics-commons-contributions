# PC-4451 · Work log

Times are UTC on 2026-12-30. This is a methods record for an AI-developed mathematical proof. Each time marks an observation or a recorded milestone. The paper links and version identifiers are in [README](README.md).

## Sources and prior work

- **01:18:13** — Recorded the problem assignment. Read the contribution instructions and selected the founding entry by integer problem number. The entropy convention and the quantifier over representatives come from the statement.
- **02:14:36–02:16:18** — Checked the founding record and accepted solutions at revision `60fb7cda64fff044f309af792031c461e667b67c`. Searched all issue states, including comments, by number, topic and paper identifier. Checked K3 Problem 2.43(c) and the sole version listed in the [BCW preprint history](https://arxiv.org/abs/2609.17879v1). The smooth result and conditional extension are prior work.
- **02:16:54** — Checked the [cylinder submission](https://github.com/lefttosolve2/open-math-agents/pull/179128) and its source at the revision linked in the README. The final contradiction uses growth of arc crossings and a cover entropy upper bound. It does not produce a positive translation length on a ray graph. This check was by reading the source, without rerunning Lean.
- **02:17–02:25** — Compared the suggested strategy in BCW §6.2 with BW's conical-cover action. A direct count of oscillations cannot justify the entropy step. The construction uses the two orders on intersections of simple geodesics and distinct lifts of one iterate. The resulting criterion separates the problem of finding crossings from that of realizing them for a given representative.
- **02:25:43–02:28:07** — Recorded the proof structure. Checked the Euler characteristic restriction in BW §2.2 and the small-sphere descriptions in Farb–Margalit. The proof uses the stabilizer of a boundary point to rule out equality at the ends of the intervals in §4.
- **02:43:57–02:46:18** — Completed the first written proof, including the compactness and projection arguments and the four-marked sphere entropy comparison.
- **02:47:02–02:49:16** — Reviewed the argument against the tests below. Rechecked BW's first-kind metric, loop straightening and conical dynamics. Compared the current public data with the earlier snapshot. A changed-file comparison was truncated at 300 files, so each dataset was checked by its Git blob identifier instead. At [revision c8363062](https://github.com/OpenRSI-Foundation/OpenRSI-Physics/tree/c8363062a32ff7132e354b8bd31f252edeb681d0/data) the problem record was unchanged. The 8,434 entries in the solutions table had no PC-4451 result. A repeated all-state issue search and a check of recent issues returned no matching submission. These searches are limited to the sources and times indicated.

## Reproducible checks

For a checkout of the public data revision above, the following Python command run from its root rechecks the statement selection and accepted-result count.

```sh
python -B -c "import json; from pathlib import Path; read=lambda name: json.loads(Path('data/commons_'+name+'.json').read_bytes()); p,=[x for x in read('founding')['problems'] if x['no']==4451]; print(p['id'],p['verification'],p['statement']); s=read('contributions')['solutions']; print(len(s),[k for k,v in s.items() if v.get('problem') in ('PC-4451','PC-004451')])"
```

For an updated all-state issue search use the following read-only query, also substituting the padded number, the paper identifier and the terms “ray graph” and “planar homeomorphisms”. Inspect candidate records and their comments for the actual subject. GitHub indexing changes over time.

```sh
gh api --method GET search/issues -f q='repo:OpenRSI-Foundation/physics-commons is:issue in:title,body,comments "PC-4451"' -f per_page=100 --jq '.items[] | [.number,.title,.comments]'
```

## Tests of the proof

- **Counting arbitrary arc excursions.** Oscillations confined to a disk missing the marks can disappear under isotopy. Counting them as separated orbits would invalidate the argument. The only growth estimate in §4 uses a lower bound on crossings from distances between isotopy classes.
- **Same ends and nested lifts.** A shared ideal endpoint could make a transverse angle tend to zero. In §4 equality would produce a nontrivial cyclic stabilizer normalized by the lift and a periodic cusp other than the chosen one. The small finite cases are outside this argument.
- **Counting only one order.** Separation along the forward ray need not imply separation along the backward ray. The deletion count in §5 uses distinct crossings on each of two fixed compact transversals, with a separate spacing bound on each.
- **An arbitrary representative bends walls.** In §3.2 a failed inclusion at unbounded depths would give, after normalizing the middle deck translate, a disk homeomorphism sending two distinct ideal points to the same limit. The gap estimate uses both extreme witnesses in each order. No bound on the displacement from a geodesic is imposed.
- **Escape through a corner.** Avoidance of four deep half-planes at one instant allows escape. For an ideal point the original intervals cover the circle. Either the forward or backward constraints fail within depth plus one steps. The finite list of such windows gives compactness in the open disk.
- **Projection can identify lifts.** If two projected orbit segments stay close, the lift corrections must intertwine every letter. After telescoping, only two corrections remain. Since distinct words of a fixed length give distinct products, the number lost per dynamical ball is bounded independently of orbit length.
- **Branch points and powers.** The four-marked sphere uses a fiber bound of two even at a branch value. The cover comparison costs at most one binary choice per block, so its entropy cost tends to zero. All powers, including a possible orientation correction, divide out of both sides.

These checks concern the written argument. No numerical simulation, formal verification or external review is asserted.
