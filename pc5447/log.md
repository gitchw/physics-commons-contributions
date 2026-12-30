# PC-5447 research log (UTC)

## 2026-12-30T05:34:48Z

Read the project instructions and the Founding entry, selecting numeric no 5447 at the supplied snapshot cab074cdb6880bd088a4a07ef30d4cbadaa305c6. Checked solutions by the problem field and the separate collection by number. No match in either. A public GET of the single card confirmed expert review and the diameter convention. GitHub issue search across title, body and comments in both states returned zero for each of PC-5447, PC-005447 and the phrase "narrowing spherical bands". Read the solution form. Broader searches located other problems including #4069 (planar random wave) and #1735 (Bargmann–Fock). Checked the issue pages and pinned summaries. Neither treats this spherical band. Some API requests were rate limited. Public issue pages were accessible.

Read Muirhead and Wigman, arXiv:2406.09659v2, especially Theorems 1.4–1.5, Proposition 1.7, Lemma 3.3 and Propositions 4.6–4.7. Their long-scale induction in the narrowing regime starts at a radius of order the inverse bandwidth. Read Muirhead, arXiv:2302.06309, on sprinkled decoupling. Considered an interpolation bound on products of soft crossing indicators using the sum of cross-covariance bounds. Combining both kernel envelopes along a separated projection suggests a cost proportional to the square root of the number of Gaussian coordinates. A local arm area and the geometry of level loops can separate volume fluctuations from disconnection. The individual steps require verification.

## 2026-12-30T05:38:50Z

Checked the normalized band against (1.9), local convergence against Proposition 2.2 and Examples 2.3, and the reference density against Proposition 1.7. The later sign-balance paper concerns total level volume. The proof here uses the minimum of both bounds from Lemma 3.3. Its integral on a fixed angular interval is of order at most the inverse square root of the band dimension. Spacing selected events by a large constant times this scale times log of the degree pays for choosing their locations. The polynomial annulus input can be amplified to any fixed power by taking a fixed number of separated smaller crossings.

For area control, harmonic extension to a thin three-dimensional shell gives a local supremum estimate by the mean-value inequality. For the geometry, fill the small sides of regular level curves and use coordinate projections of their boundaries. For reverse bounds, checked the Kostlan comparison in Proposition 7.1 and the Darboux formula in DLMF 18.15.4_5. Positive association in the Kostlan proof would be unjustified here. A finite set of latitude barriers can instead be enforced by shifting the zonal coefficients and controlling the fluctuation on the circles.

## 2026-12-30T05:45:06Z

Wrote and read back the proof. Rechecked both versions of the original proposal in the paragraph after Theorem 1.4 and the polynomial step of Proposition 4.7 in v2. A further all-state GitHub search by both forms of the problem number and the source identifier 2406.09659 returned no matches. Broader literature searches found no prior narrowing-band result with these exponents.

The lower-tail argument uses an arm radius 40r with r = n^(-1+(1-beta)/8). At this radius the area concentration power exceeds the target (1+beta)/2 by (1+3beta)/4. A fixed number of smaller separated annuli suffices to beat any prescribed polynomial at scale r. In the projection estimate the larger separation absorbs the cardinality of the net, and selecting a single small cap avoids the antipodal regime. Checked nested circles, a missing level set, disks containing a coordinate pole, ties in diameter, and strict versus non-strict thresholds. Direct sphere-wide comparison using only the local Lipschitz area estimate would miss components separated by level loops. Absolute covariance estimates still leave a gap to power one on the deficit side.

## 2026-12-30T05:47:50Z

Rechecked the different models in the fixed versions linked from #4069 and #1735. Added the intermediate-radius crossing estimate (10a) in the same spherical model. With R = nv the smaller scale is R^alpha/n. The covariance integral up to v is bounded both by 2 sqrt(v/n) and by 4/H. The tuple count is absorbed using the mesoscopic crossing estimate with power 12. The argument requires beta fixed strictly between zero and one. Read back the displayed formulas and checked the zonal shift, the grid argument for correlated Gaussian values and the direction of the Gaussian density comparison. No numerical experiment or machine verification of the mathematical claims was used.

Public source checks used web and literature searches and read-only HTTP requests. File preparation and metadata checks used PowerShell, Python with -B, and Git. The paper is an analytic argument with all steps for the new estimates in proof.md.
