# Violating graph facets beyond the two-message criterion of Yu

**A partial result for [Physics Commons PC-91397](https://openrsi.foundation/openrsi-physics/commons/p/PC-091397/).**

## 1. Statement and scope

When Alice is asked a question, she names one of Bob's settings. Bob does the same in reverse. Each pays the weight of their own setting if they named the actual remote setting. The loss on a trial is the larger payment. The referee sums expected losses over setting pairs without averaging.

Write X and Y for the two finite setting sets. At x the menu of answers is a subset A(x) of Y, and at y it is B(y) contained in X. Each menu has at least two distinct entries. Give the settings positive weights s(x) and t(y) with the same total S. We use the following loss.

    r_xy(a) = s(x) [a = y]              c_xy(b) = t(y) [b = x]
    L_xy(a,b) = max(r_xy(a), c_xy(b))
    F(p) = Σ_xy Σ_ab L_xy(a,b) p(a,b | x,y) ≥ S.                 (1)

Brackets denote indicators. The score convention of the question is I = −F and β = −S. Form a bipartite graph G on all settings. Join x to y precisely when each is in the other's menu **and** s(x) = t(y). Extra choices in either direction are allowed.

**Theorem 1.** The two ordered minima in (1) are S, and the unrestricted minimum is zero.

1. The inequality defines a facet exactly when G is connected, or G has two components with opposite nonzero imbalances. Imbalance is the number of Alice vertices minus the number of Bob vertices.
2. Suppose every vertex on **one** side has degree at least two in G. Then a finite-dimensional quantum process strictly violates (1). More generally it suffices that a matching leaves every unmatched vertex on one specified side with at least two neighbours among the matched vertices. If the matching is perfect, the violation follows from Yu. Otherwise let H be the sum of its edge weights, counting each matched pair once. The new construction achieves a loss at most

       S − (S − H)/(2k),                                           (2)

   where k = max(|X|, |Y|) always works. Section 4 explains how to use fewer labels. The process and instruments can be real and rational. The two output dimensions can be k and 2k and each input dimension at most `2^(k+1)`.

In particular, take any simple bipartite graph with equally many vertices on each side and minimum degree two, give every vertex weight one and let its neighbours be its menu. This covers every facet of form (1) on such graphs, including graphs with no perfect matching. Theorem 1 does not claim that every inequality on the same outcome alphabets has form (1).

**Theorem 2.** For each integer m ≥ 3 there is an explicit facet of (1) with m + h settings per party, h = 3m(m−1)/2. Each party has m settings with 3(m−1) outcomes and h binary settings. In either fixed order, exactly m distinct classical messages are necessary and sufficient to attain S, even with arbitrary finite-dimensional prior entanglement. Nevertheless a process as in Theorem 1, with k = m, attains F = S − (h−m)/(2m). The message statement concerns perfect saturation in a fixed order. It gives no lower bound on dimensions for general process violations.

**Relation to prior work.** The [proposal by Huai-Ming Yu](https://github.com/OpenRSI-Foundation/physics-commons/issues/13863) fixes the scenario and Choi convention. Yu's [accepted result #13894](https://github.com/OpenRSI-Foundation/physics-commons/issues/13894) is used at [commit 63abf921](https://github.com/hmyuuu/OP/blob/63abf921fa599d45a8c69017823810c09f0e8b6f/problems/op-0091-tight-bipartite-causal-inequalities/proof.md), cited below as Yu. Section 2 of Yu gives the general facet test used in part 1. Sections 3 and 4.3 settle the perfect matching case. Section 7 gives an existence proof of failure of relaxed two-message covers. The new steps here are a simultaneous discrimination construction for the unmatched settings, the resulting weighted graph theorem and an explicit separation for arbitrarily many messages including entanglement assistance. In Theorem 2 every setting is active, each side has at least twelve settings, and the point settings have at least six distinct coefficient profiles. The message lower bound excludes even a local saturator. We leave the general conjecture and the specific random cyclic family in Yu Section 7 unresolved.

## 2. Which graph inequalities are tight?

In the Alice-first order the expected row payment sums to S by independence of Alice's marginal from y. Bob can always avoid naming x because he has at least two answers. This attains S. Interchanging parties proves the second minimum, and independent avoidance within each block proves the unrestricted minimum.

Here is the specialization of Yu Section 2, with the dimension argument included. The causal set spans the product of normalized tables. Changing a deterministic second reply in one block gives differences within a row or, in reverse order, within a column. These span the zero-sum vectors of the block. All ordered behaviours are mixtures of deterministic ones by sampling first answers and conditional replies.

Any linear functional constant on the saturating face must have equal coefficients on the minimizing replies in any one row. Every first answer attains the same total in its order, so this follows by changing just that reply. The same holds for columns. Zero rows and zero columns (those of minimum zero) meet in a nonempty rectangle. Subtract its common coefficient in each block, which only changes a constant. A positive row minimum leaves one variable for the corresponding answer, and likewise for a positive column minimum. A cell belongs to the minimizing set of whichever minimum is larger, or both in a tie, since L is their maximum. Thus these variables determine every coefficient. Positive ties identify the two variables exactly on the edges of G.

Changing a first answer at one setting shows that all its variables are equal, as each answer pays in exactly one block. Consequently each component C carries one variable z(C). Equating the two orders leaves only

    Σ_C ( |X ∩ C| − |Y ∩ C| ) z(C) = 0.                          (3)

Conversely these assignments give constant functionals by using the variable of the original larger minimum, or zero when both vanish. Each variable is visible by pairing a positive minimum with a zero opposite minimum. The solution dimension of (3) is therefore the codimension of the face in the normalized space. The original weights give a strictly positive solution. For one component the equation vanishes. For two components it has rank one exactly for opposite nonzero imbalances. Three or more components leave at least two dimensions. This proves part 1.

## 3. A process for simultaneous pairs of alternatives

For either direction we want a receiver to distinguish two possible remote labels. It is enough to beat success probability 3/4 for **every** pair. Only one side will need to choose between sending and receiving. This asymmetry permits one-sided degree assumptions.

Use k ≥ 2 labels. In a real Euclidean space with orthonormal vectors e_i, f_i, set

    v_i = e_i + f_i − (1/k) Σ_j (e_j + f_j)
    ||v_i||² = 2(k−1)/k,       ||v_i − v_j|| = 2 for i ≠ j
    λ = (2k+1)/(4k) > 1/2.                                        (4)

Let A(v) and B(v) be the linear combinations with coefficients v of 2k pairwise anticommuting traceless real symmetric involutions on the respective inputs. On Bob's input use a further traceless symmetric involution T anticommuting with all his generators. Then A(v)² = ||v||² I and the normalized trace of A(v)A(w) is v·w, and similarly for B.

For explicit generators use the k-qubit Pauli strings consisting of Z on sites before site j, X or Y at j, and identities after it. The extra string is Z on all sites. At the first differing nonidentity axes there is a single anticommutation. Replace each complex matrix U + iV by the real block matrix with block rows (U,−V) and (V,U). This preserves products, turns Hermitian into real symmetric, and doubles dimension. All generator entries are now integers. The same construction works with any smaller representation having the listed identities.

Write d_A and d_B for the two input dimensions. Output bases are i on Alice's side and (j,z) with z = ±1 on Bob's. Reorder the wires temporarily to put both outputs first. W is diagonal in those two registers, with input blocks

    W[i,j,z] = ( I + λ I ⊗ B(v_i) + λ z A(v_j) ⊗ T ) / (d_A d_B).  (5)

This uses the anticommuting directions of the [Oreshkov–Costa–Brukner process, Eq. (7)](https://arxiv.org/pdf/1105.4464) as a design principle. The indexed blocks and the choice of vectors are the construction here.

**Process checks.** The square of the sum of the two nonconstant terms in the numerator is a scalar times I. That scalar is

    4 λ² (k−1)/k = 1 − (3k+1)/(4k³) < 1.

Thus each block is positive definite, and each has trace one. The total trace is the product of output dimensions. Tracing out Bob's input and output removes the dependence on i because B(v_i) is traceless. Tracing out Alice's input and output removes the dependence on (j,z) because A(v_j) is traceless. Finally (5) is a sum of terms independent of at least one output register, giving the third trace-and-replace identity by linearity. Wire permutation back to the question's order changes none of these facts.

**Instruments.** An effect E with prepared output label l means the Choi term E ⊗ |l⟩⟨l|. Add terms with identical reported answers. All effects below are real positive and sum to identity at each setting.

* Alice always prepares her setting's label i. She can report a fixed answer or perform a binary measurement on her input to select the answer.
* At a fixed-answer Bob setting with label j, Bob measures T with effects (I + zT)/2 and prepares (j,z). He reports the fixed answer for both signs.
* At a variable-answer Bob setting, Bob performs a binary measurement to select his answer and prepares a constant output, say (1,+1) with labels numbered from 1.

Contracting (5) with Alice's total Choi operator gives Bob the state (I + λ B(v_i))/d_B for evaluating his effects, since Tr A(v_j) = 0. Conversely Bob's fixed-answer operation gives Alice (I + λ A(v_j))/d_A. Indeed summing over z removes the forward term after tracing, and the normalized sum of z Tr[T(I + zT)/2] is one. A variable-answer Bob setting gives Alice I/d_A after summing the outcomes because Tr T = 0.

To avoid naming the actual remote setting when its label is i or j, set D = (v_i − v_j)/2. For the answer naming the setting labelled i use the effect (I − B(D))/2, and for j use the other effect. The same prescription uses A on Alice's input. These are projectors as ||D|| = 1. Since D·v_i = 1 and D·v_j = −1, the chance of naming the actual setting is (1−λ)/2 in each of the two relevant blocks. The sum of these two error probabilities is **1−λ < 1/2**. No joint independence of the two reported answers is required.

## 4. Turning a matching into a violation

Orient the degree condition on Alice's side. A maximal matching suffices under that condition, since two unmatched neighbours would allow adding an edge. More generally take a matching with the stated property in Theorem 1. Matched settings give fixed answers naming their partners. Every unmatched Alice setting selects two matched Bob neighbours. Every unmatched Bob setting selects any two of its menu entries, even if one or both are unmatched. These selections determine the binary measurements of Section 3. Assign labels on each side so the two members of each selected pair have distinct labels. Injective labels work, and labels can be reused across or within sides subject only to these distinctions.

At a matched pair the loss is exactly the common weight, whereas summing the two payments would count it twice. At all other blocks use max(r,c) ≤ r+c. The total unmatched weight on each side is S−H. Each unmatched setting contributes its weight times 1−λ to its own summed payment by Section 3. Thus

    F ≤ H + 2(1−λ)(S−H) = S − (S−H)/(2k).

In fact equality holds for these choices, because an unmatched Alice setting only names matched Bob settings and a matched setting only names its partner. No other simultaneous positive payments occur. This proves (2) when H < S.

If H = S, every vertex is matched by positivity. The fixed answers are a local deterministic saturator. For clarity, the hypotheses of Yu Sections 3 and 4.3 can be checked directly even without assuming a facet. Fix any x = u and an alternative v in its menu. At u use either its partner with bit zero or v with bit one. All other Alice settings keep their partners and send zero. Bob keeps the original partner on zero and at v on both bits. Elsewhere on one he avoids u. Then c ≤ r for every chosen pair and every y, including v whose partner is not u. The increase at (u,v) is s(u) > 0. Yu's weak-return process, Eq. (3) there with any integer parameter exceeding Σ_xy max_ab L_xy(a,b) divided by s(u), therefore gives a strict violation by Eq. (4) there. This branch is prior work.

### A sufficient condition for more general loss tables

The process also gives a test that does not require answers to designate individual settings. Start with a loss in Yu Section 2 normal form, so L = max(r,c), the row minima for every answer at x sum over y to s(x), the column minima for every answer at y sum over x to t(y), and both totals are S. Other than these identities we only use the following selected answers.

Select one or two answers at each setting. Denote a single answer twice by indices 0 and 1, and call that setting fixed. Write r⁰, r¹ and c⁰, c¹ for the selected profiles. Choose labels i(x), j(y) and define

    H₀ = Σ_xy min(r⁰_xy, r¹_xy, c⁰_xy, c¹_xy)
    U_x = Σ_{y fixed} (r⁰_xy − r¹_xy) v_{j(y)}
    V_y = Σ_x (c⁰_xy − c¹_xy) v_{i(x)}
    D₀ = Σ_x ||U_x|| + Σ_y ||V_y||.

A strict violation follows whenever λ D₀ > 2(S−H₀). To prove this, at a variable Alice setting give answer 0 the effect (I − A(U_x/||U_x||))/2 and answer 1 the complement. Use V_y and B for Bob. Use a fair coin for a zero vector. Fixed settings use their original fixed-answer instruments. The marginal states in Section 3 give the two payment sums S − (λ/2) Σ_x ||U_x|| and S − (λ/2) Σ_y ||V_y||. Variable-answer Bob settings give no bias to Alice, which explains the restriction in U_x. Subtract at least H₀ for overlaps, since max(r,c) = r+c−min(r,c) cell by cell. This proves the test. The normalized directions in this extension need not be rational.

## 5. Facets with an unbounded number of required messages

Fix m ≥ 3. Let P be m points. Let Q consist of three separate settings for each unordered pair of distinct points, so |Q| = h = 3m(m−1)/2. On each side use a copy of P and Q. Point settings can name any opposite test containing them. A test can name either of its two opposite endpoints. All weights are one. This is a scenario with actual, distinct outcomes. For example, naming two different copies of the same pair puts the row payment in two different blocks.

The equal-weight mutual graph is the disjoint union of two connected incidence graphs with imbalances m−h and h−m. By Section 2 this gives a nontrivial facet at S = m+h. Match each point to one incident test in each component, choosing distinct tests. For example use the first copy of each successive pair in a cycle through all m points. All unmatched tests have two matched neighbours. Use distinct labels on the points and arbitrary labels on the tests. Then k = m, H = 2m, and Section 4 gives exactly

    F = m + h − (h−m)/(2m).                                       (6)

**One-way obstruction.** In the Alice-first order, equality requires L = r with probability one in every block, since the expected row payments already sum to S. In particular, when Alice has point i and Bob has a test y containing i, Bob may name i only if Alice names that very test y.

With deterministic classical messages, if distinct i and j send the same message, at least one of their three tests is named by neither. At that test either reply fails on one of the two points. This also rules out Yu's relaxed two-message cover in Section 7. More generally it forces at least m messages.

Here is the stronger argument allowing shared entanglement. In the standard one-way model, let σ(i,a) be the subnormalized state available to Bob, including his message register, conditioned on Alice's input i and answer a, with the probability included in the trace. It is independent of Bob's test. Bob uses a POVM depending on his test. This representation also allows local ancillas and stochastic operations. Take i ≠ j and arbitrary answers a at i and a' at j. Among the three tests for the pair, choose y different from both a and a'. The effect for announcing i at y has probability zero on σ(i,a) and full trace on σ(j,a'). For a positive contraction E, Tr(Eσ) = 0 implies the support of σ lies in the kernel of E, by positivity of the square-root sandwich. Apply this also to I−E on the other state. The supports are orthogonal. The test may depend on a and a' in this argument, since the same conditional states must work for every test.

It follows by taking spans that the normalized states σ_i = Σ_a σ(i,a) have pairwise orthogonal supports. For D classical messages and finite-dimensional prior entanglement write

    σ_i = Σ_l |l⟩⟨l| ⊗ ρ(i,l),       Σ_l ρ(i,l) = ρ.

Here ρ is the same normalized state for every i by trace preservation on Alice's side before delivery of the message. Bob's processing can all be deferred to the measurement. Thus σ_i ≤ I_D ⊗ ρ. With Π_i the orthogonal support projections,

    m = Σ_i Tr(Π_i σ_i) ≤ Tr[(Σ_i Π_i)(I_D ⊗ ρ)] ≤ D.

For an unassisted quantum message the same orthogonality immediately forces dimension at least m. These statements concern exact equality, with no claim about approximate communication.

**Attainment with m messages.** From a point send its identity, so a test can name the other endpoint when incident. From a test send one of two labels according to whether the copy is the first or not. A point receiving such a message can always name an incident test of the other class. Each Bob setting knows which decoding rule to use by its own type. Within-type blocks have no payments. Alice can name any allowed answer, and the column payment is always zero. This achieves the bound. The construction is symmetric under party exchange. This proves Theorem 2.

**Connected variant.** Add a mutual edge between one Alice point and one Bob point. This joins the two components, so the result is still a facet. The matching and all quantum operations are unchanged, with zero operators for the new answers. The point-to-point block has zero loss under these choices. The orthogonality proof still has three binary tests and allows any first answers, including the added one. For the upper bound always use the original menus. Thus (6) and the exact message count also hold on a connected graph.

In particular the many-message obstruction does not require any unverified computational search. The process giving (6) allows errors in both directions and uses only pairwise discrimination. It never has to decode all points perfectly in either direction.

## 6. Independent finite checks

Run [verify.py](verify.py) with Python 3.10 or later. The expected output is in [check_output.txt](check_output.txt). The calculations below check specific instances. The arbitrary-size proofs above do not depend on the script.

* **All 3+3 menus with unit weights.** Each setting can omit one of three targets or none. Enumerating all 4096 choices and identifying independent relabellings and party exchange leaves 85 orbits. Rational rank agrees with the component formula on each representative. There are 66 tight orbits covering 3220 labelled menu tables. These are counts within (1), not counts of all causal facets.
* **Three points.** In lexicographic pair order with three consecutive copies per pair, number the points 0,1,2 and the tests 3 through 11. Use the matching 0–3, 1–4, 2–6 in both components. The checker uses dimensions (8,3,8,6) in the question's order. The two ordered losses are 12. The directly contracted loss is 11. The homogeneous rank is 1152 modulo 1009, equal to the ambient affine dimension. An independent finite search over endpoint messages and first answers rules out two colours in this component. With two copies, two colours suffice for this search, as two equal-coloured endpoints can name different copies. Adding the mutual edge between the points numbered 0 raises the rank and dimension to 1225 and leaves the loss at 11.
* **Unequal weights and directed choices.** Use Alice menus {0,1,2,3} twice and {4,5} three times, with weights (1,1,2,2,2). Use Bob menus {0,1} twice, {0,4} twice and {2,3,4} twice, with weights (1,1,1,1,2,2). Match (0,0), (1,1), (2,4), (3,5). Alice's unmatched setting 4 distinguishes 4 from 5. Bob's unmatched settings 2 and 3 each distinguish Alice's 0 from her unmatched 4. Here S = 8, H = 6, k = 2, and the loss is 15/2. Rational rank is 166.
* **Boundaries.** For the complete two-by-two graph, Yu's perfect matching branch with parameter 5 gives loss 97/52 at bound 2. Two disjoint copies give a valid nonfacet of homogeneous rank 47 in affine dimension 48. Further controls corrupt a bound, an encoding, an instrument and each kind of process constraint tested in the output.

For three labels the checker uses a small rational representation of (4). It takes the first three vectors from (1,0,1/2,1/2), (−1,0,1/2,1/2), (0,1,−1/2,−1/2), (0,−1,−1/2,−1/2) and subtracts their mean. Pairwise distances are two and centering fixes the Gram matrix. With J = XZ for the usual real Pauli matrices, its five generators are XII, ZII, JJI, JXJ, JZJ (tensor products). For two labels the scalar vectors ±1 and generators Z,X suffice. The verifier checks positivity by fraction-free elimination on actual matrices. It tests the two marginal constraints by partial traces and the two-output identity by vanishing mixed differences of the output blocks. For output-diagonal W the latter is equivalent to each block being a sum of a function of each output separately, exactly the trace-and-replace requirement. Each probability is a sum of traces of input effects against those blocks. All unreported Choi terms are zero.

For the affine check the verifier constructs the loss at every cell, optimizes replies in each order and then optimizes first answers. It takes a deterministic baseline in each order, changes one first answer at a time and varies one minimizing reply at a time for each such choice. This spans all saturators because changes for different first settings add on disjoint blocks, as do the individual reply changes once a first answer is specified. Delete one cell per block and prepend a 1. A rank d modulo a prime supplies a nonzero integer minor of order d, while the nonconstant supporting equation gives the upper bound d over the rationals. The nonfacet check uses rational elimination throughout.
