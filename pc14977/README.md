# PC-14977 · No six-parameter versal unfolding of the sphere polycycle T₂,₁

**Result.** For the field in [Physics Commons PC-14977](https://openrsi.foundation/openrsi-physics/commons/p/PC-014977/), one seven-parameter test unfolding forces a collision of inequivalent directed orbit portraits under every continuous map of its base into six parameters. Thus every six-parameter unfolding through the field is nonversal. The proof leaves existence in dimension seven undecided.

[Read the proof](proof.md) · [Method and verification log](log.md)

## How the obstruction works

1. Open a connection between the first two saddles and vary the third saddle's eigenvalue ratio. Interior and exterior winding connections occur at exactly the same parameter for fields arbitrarily close to the prescribed one.
2. Keep those two connections, the four untouched edges and the double periodic orbit. Remove accidental connections by a perturbation fixing the required orbits. Split the double orbit first. Opening any subset of the six edges to a consistent side then decreases the total connection count by exactly that subset's size.
3. These seven successive changes force disjoint images of opposite faces on a suitably chosen box. Borsuk–Ulam forbids this in dimension six. Tiny copies of the boxes fit into a single smooth test germ.

The original question is [Ilyashenko, Kudryashov and Schurov, §5.2, first sentence of Conjecture 1](https://arxiv.org/pdf/1506.06797#page=35). The definition of versality is the continuous-map one in [Goncharuk and Kudryashov, §5.3](https://arxiv.org/pdf/2003.01269#page=24). The [source comparison](proof.md#7-relation-to-earlier-work-and-scope) credits the related use of Borsuk–Ulam in PC-14976 and distinguishes PC-14980.

## Checking the argument

This is an analytic proof for expert review. The optional check uses Python 3.8 or later with the standard library. Run it from the directory containing this file.

```sh
python -B check.py
```

Compare the five lines with [check_output.txt](check_output.txt). The program traces all left-side routes in the four successor tables allowed by the two edge choices and either side of the heart. Negative controls let a route repeat around the loop or around the heart. The check covers only the finite graph argument in Section 5. The estimates, capture of trajectories and obstruction for continuous maps are proved in the text.

This work used OpenAI Codex for research, analysis, drafting and checks. The log records the scope of the search and the limits of the checks.
