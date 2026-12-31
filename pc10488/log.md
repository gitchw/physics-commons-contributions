# PC-10488 | Method and checks

Times are UTC on 2026-12-31. This is a record of methods and observable checks for readers. Source links and precise locators appear in proof.md.

- 16:02–16:04. Read join.txt, queried the official founding snapshot by no = 10488 and the contributions snapshot by problem, and compared the live page with that entry. The statement uses squared modulus exactly 1/d and all sufficiently large integer dimensions. Expert review applies. No matching solution in the snapshot. Read the live solution template. The joint GitHub search for the two number formats returned zero. Some subsequent requests failed with TLS errors or rate limits, so the individual searches were repeated.
- 16:04–16:12. Checked the three papers linked by the problem and searched for recent composite-dimension lower bounds, including work following Cárdenes Wuttig and Tindall. Read the fixed materials and discussion of #4099 and #10934 on related problems. Searches by both number formats separately and by "uniform divergence" with "bases" returned zero. No proposal, comments or accepted thread identified for this founding entry. The direct record URL returned 404.
- 16:10–16:14. Compared two-point block intersections with the single-point square construction and with the two-term interference in #4099. Examined Keevash's coloured decomposition theorem, especially the allowed colours, degree lattices, fractional weights and extension test. Looked for an unconditional source of many real Hadamard orders with bounded 2-part. Checked the prime set and reciprocal sum in Farrell, Lemma 3.9.
- 16:14–16:15. Tested the boundary of the proposed construction on odd half-orders. The parity of a cut rules out the proposed labels there. For unrestricted unitaries within the same block format, two-row projections give a separate obstruction. The unrestricted measurement question remains outside this obstruction.
- 16:15–16:19. Checked the original square and tensor statements and the definitions in Keevash §4. Used Theorem 4.18 directly, with a signed integer combination of rows to certify lattice membership. Fractional weights alone would not suffice. Derived the frequency bound by counting single and paired prime divisibilities. The two factors in the tensor step must each pass their fixed threshold.
- 16:17–16:18. First run of the finite checks passed. Tightened the odd triangle control to test evenness of every pattern. The examples use representatives of simultaneous bit complements in arrays over fields of order 4 and 8. For order 12 the labels also use four partitions of a 3 by 3 grid. These are finite illustrations, independent of the existence proof at large orders.
- 16:19–16:21. Checked the common-coordinate argument for nonflat rows and zero entries. Verified the cited page, papers and fixed documents by HTTP, with ten successful link responses. Compared the earlier issues against the new claims and repeated searches for recent work on composite dimensions and commuting measurements.
- 16:22. Ran the script from the repository root under Python 3.13.9. Set LF explicitly for repeatability across platforms and added a rotated qubit triple with unequal magnitudes and no zeros. Two runs of the final script produced identical 573-byte output.

## Reproduction

```text
python -B -S pc10488/verify.py
```

The complete output is in check_output.txt. For dimensions 8, 32 and 72, the script tested 384, 15360 and 31104 cross-basis overlaps respectively. It also tested three bases at dimensions 2 and 18, the rotated triple, the integer and fractional conditions at n = 2, 4, 6 and k = 3 through 7, all 64 assignments of the six pairs to endpoints, and small odd sign constraints. It rejected a flipped bit, the corresponding phase error in actual basis columns and a deleted amplitude.

The Gram calculation uses unnormalized columns and compares integer products after clearing norms. It accumulates all coordinates, with no use of the two-point formula to evaluate the overlaps. External existence theorems and asymptotic estimates are mathematical inputs. No official checker is available.
