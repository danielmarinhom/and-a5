# Independent review of `paper/and-a5.tex`

*Provenance.* This report was produced by a separate AI agent (Claude) that re-implemented the
verification from the paper and the JSON files, without access to the code in `code/`. All
scripts, logs and result files of the review are in this folder. The paper was corrected
afterwards in response to the findings; see the last section.

## Summary

- **AND exponent 1.6536: verified.** All 15 rules of `data/types_and.json` hold by enumeration, and the certificate holds in exact rationals (exponent 1.65357632). The determinant equals the printed polynomial, u* = 0.3462653262, and the DP table matches. Programs of every type pass on all inputs for n ≤ 12, root programs for n ≤ 20, and `programs_and.json` for n ≤ 16. Lemma "recursion" is correct, with one small unstated step (n_j ≥ 1).
- **Formula exponents 1.7336 and 1.7716: verified.** The 137-type and 5-type systems pass rule enumeration, exact certificates, and brute-force program tests up to depth 5; the worst-case table is reproduced. The 207-type file also verifies (λ = 830679/250000, log2 = 1.732363). One rounding slip: log2(2+√2) = 1.7715533, so "1.77156" should be 1.77155.
- **L_{A5}(4) = 14: verified, more strongly than the paper claims.** My solver reproduces the AND_3 tables (0, 0, 2/6, 3/7, 9/16, identical lists), the pattern counts (743, 2061), and the filter counts (18 and 92). None of the 92 or the 18 survivors is realizable. It also decided, with no filter, all 2061 patterns of length 13 and all 1061 of lengths 8–12: none realizable. The length-14 pattern is realizable. Solver totals match an independent brute force on S3, A4, S4 and A5 (e.g. 174000 and 41280 for the two AND_3 patterns over A5).
- **Lower bounds: proofs correct.** Lemma "restriction" and Corollary "restr" parts (1) and (2) check out, so L_G(n) ≥ 3n for n ≥ 4 and L_{A5}(n) ≥ 4n−2. The older lemmas and Theorems two and three are also correct.
- **Cai–Lipton description: accurate**, checked against the scanned SIAM paper.

Most important problems:

1. **Overclaim in the Model section and abstract.** L_{A5}(n) is not shown to be the minimum length of a width-5 permutation branching program. Such programs may use odd permutations, so the relevant quantity is L_{S5}(n) ≤ L_{A5}(n). For genuine width-5 programs only 12 ≤ L(4) ≤ 14 is established. I did not run S5.
2. **Results list says O(n^{1.72021})**, but Theorem "spine" gives only p > 1.7202100452.
3. **Lemma "rules"** needs 1 ∈ K in items 1 and 3; the stated hypothesis q ∈ K is not the right one.
4. **Discussion says "multiplicities at least (2,2,3)"**; (2,2,3) is excluded by the paper's own Theorem three.
5. **"Admissible reduction" is undefined.** Both natural readings give 92 and 18.
6. **`work/n4_L13.jsonl` has 230 rows, not 92** (the 92 plus 138 from an earlier run, all count 0).
7. **The "18 of 743 agrees with the unfiltered run" check is vacuous**, since nothing is realizable at length 12.
8. **The text after Theorem "formula" is stale**: it calls the longer run "not certified", but a valid certificate now exists.

Not verified: Theorem "main" (17 types) and its table column; the search remarks (2557 rules, 94 types, "closes"); the 1.831 toolbox figure; the Horváth–Nehaniv, Gartside–Greenwood and Cleve citations; and a 4-variable A5 count across inequivalent variable orders (the two orders that finished are related by a pattern symmetry).

## 1. Claims and verdicts

| Claim | Verdict |
|---|---|
| Lemmas rotation, decomposition, two single reads; Theorems two, three | verified by own proof-check; L(3)=8 for S3, A4, S4, A5 also by own code |
| Lemma restriction | verified by own proof-check |
| Corollary restr (1): twice-read variable ⇒ length ≥ 4n−4; L_G(n) ≥ min(3n, 4n−4) | verified by own proof-check |
| Corollary restr (2): any k variables read ≥ L_G(k) times; L_G(4) ≥ 14 ⇒ L_G(n) ≥ 4n−2 | verified by own proof-check; arithmetic by own code (min over read profiles is exactly 4n−2, n = 4..10) |
| Affine maps: 14400, a group; P^α has value α(value of P) | proof-check; 14400 distinct and closure (3000 random pairs) by code; P^α tested on all inputs inside B1/B2 |
| Lemma words | verified by own proof-check |
| Lemma rules | minor gap (needs 1 ∈ K) |
| Lemma recursion | correct; minor gap (n_j ≥ 1 not stated) |
| Theorem spine | correct as stated (p > 1.7202100452); spine column of the table reproduced |
| Theorem main (17 types), 17-type column | not verified |
| Theorem fifteen, Table of 15 types, polynomial, u*, 15-type column | verified by own code |
| Example in Section "fifteen" | verified by own code |
| Remark "how far the search went" | not verified (search claims) |
| Remark "absolute parents are rigid": structural part | verified by own proof-check |
| Remark "rigid": 2557 rules / 94 absolute types | not verified |
| Lemma gates, Lemma balanced recursion | verified by own proof-check |
| Theorem fsmall | verified by own code (rules, table of costs, exact √2 inequalities); rounding slip 1.77156 |
| Theorem formula (137 types, λ = 1662771/500000, v_root < 2.048), worst-case table | verified by own code |
| 207-type system (λ = 830679/250000, log2 = 1.732363) | verified by own code |
| Cai–Lipton description (Thm 4.2, §3, B_k, Conj. 6.2, Thm 5.1) | checked against the scanned SIAM paper: accurate |
| Cai–Lipton toolbox table (1.831) | not verified |
| AND_3 over A5: none at length ≤ 7; 2/6, 3/7, 9/16 at lengths 8, 9, 10 | verified by own code, identical lists |
| 743 and 2061 label patterns; filter keeps 18 and 92 | verified by own code |
| No AND_4 program of length ≤ 13 over A5; L_{A5}(4) = 14 | verified by own code (filtered and unfiltered) |
| Filter keeps the length-14 pattern; AND_2-level filter keeps all 14 realizable AND_3 patterns | verified by own code |
| "L_{A5}(n) is the minimum length of a width-5 permutation branching program" | WRONG as stated / unproven |
| Results: "O(n^{1.72021})" | overclaim (rounding below the threshold) |

## 2. Errors, gaps, ambiguities, overclaims

**F1. Model section, last sentence; abstract "(equivalently, width-5 permutation branching programs)".**
A width-5 permutation branching program may use odd permutations. Its normal form is then a program over S5, so the minimum length is L_{S5}(n) ≤ L_{A5}(n). A sign argument shows only that the accepting value is even and that each variable has an even number of odd elements. Equality is neither proved nor computed. Upper bounds are unaffected. The exact value 14 and the bound 4n−2 hold for programs with even instructions only; for genuine width-5 programs the note establishes 12 ≤ L(4) ≤ 14.
Fix: say "all of whose instructions are even permutations", or repeat the search over S5 (needs new AND_3 tables over S5).

**F2. Results list, first bullet.**
Theorem spine gives O(n^p) for p > 1 + 1/(2 log2 φ) = 1.7202100452. The value 1.72021 lies below that.
Fix: write 1.7203 as in the abstract, or "every p > 1.72021".

**F3. Theorem fsmall.**
log2(2+√2) = 1.7715533. The correct 5-digit rounding is 1.77155; "1.77156" is still a valid upper bound.

**F4. Lemma recursion, proof.**
- "By Hölder" is an exact identity: with w_j = m_j B_{σ_j}, Z = Σ w_j^{−q} and α_j = w_j^{−q}/Z, one gets Σ w_j α_j^p = Z^{1−p} = Z^{−1/q}.
- "Take n_j ≤ α_j n + 1" needs integers with n_1 + n_2 = n and 1 ≤ n_j ≤ n−1.
- Fix: take n_1 = ⌈α_1 n⌉, n_2 = n − n_1, and N_0 ≥ 1/min_j α_j (minimum over the finitely many rules).
- The induction, the choice of D, and the factor (1+ε)^{−1/(2q)} are correct. Multiplicities in {1,2} are not needed.

**F5. Lemma rules.**
Items 1 and 3 give value 1 whenever the absolute child is not all-ones, so they need 1 ∈ K. The stated hypothesis q ∈ K is neither needed nor sufficient. Item 2 is correct without either. The spine is unaffected, since its K contains 1.

**F6. Discussion, "multiplicities at least (2,2,3)".**
The profile (2,2,3) has total 7 < 8 and is excluded by Theorem three and Corollary restr.
Fix: "(2,2,4) or (2,3,3)".

**F7. Computations, "admissible reduction".**
The term is undefined. The lemma's statement allows deleting arbitrary positions; its proof only lets merged runs vanish. I implemented both readings. They give the same counts: 0 survivors for lengths 8–11, 18 of 743, 92 of 2061, 817 of 6327 at length 14.

**F8. `work/n4_L13.jsonl`.**
The file has 230 rows: my 92 survivors plus 138 non-survivors from an earlier run with a weaker filter. All have count 0 and all agree with my results. This should be documented.

**F9. Computations, filter checks.**
"Keeps 18 of 743, in agreement with the unfiltered run" cannot detect an unsound filter, because no pattern of length 12 is realizable. The other two checks are meaningful.

**F10. After Theorem formula.**
The text says the longer run is "not certified". `data/types_formula_long.json` now carries a certificate that verifies. "Had not closed" was not checkable.

**F11. Section "types", list of words; caption of the 15-type table.**
The data contain t3 = x⁻¹yx, and in the formula files xy⁻¹x⁻¹, x⁻¹yx⁻¹, x⁻¹y⁻¹x⁻¹, y⁻¹x⁻¹, y⁻¹x, xy⁻¹x⁻¹y. All are covered by Lemma words. The text should say that single occurrences may be inverted and slot order may be reversed. The doubled slot is always slot 0.

**F12. Cai–Lipton details.**
Their Theorem 4.2 has exponent 1 + log2 λ* + o(1). Their Conjecture 6.2 concerns simulating NC¹ circuits, not AND_n; the "Open questions" sentence reads as if it were about AND_n. "Products for ∨, commutators for ∧" is a simplification: in their §3 the product is applied to x∧y with false ↦ b.

**F13. Convention text of `types_and.json`.**
"Apply the map to every instruction" is ambiguous about whether the constant is included. I used the reading x ↦ aut·x^e·aut⁻¹ with the constant applied once to the last instruction after reversal, and everything verifies. The other reading would give Π(φ(y_i)c) ≠ φ(v)c; I excluded it by that argument and did not test it by code.

**F14.** Stray "%L14CHECK" comment in the tex file.

## 3. Part A, item by item

- **Lemma restriction: correct.** k ≥ 1 gives P([n]∖U) = 1. Q's elements are conjugates, hence non-identity. Reduction terminates and preserves AND_k.
- **Corollary restr (1): correct.** Lemma "two single reads" applies to V with H = C(γ), and to X because X(S) = V(S)⁻¹. So |V|, |X| ≥ 2n−3, total ≥ 4n−4. Tight for n = 2, 3.
- **Corollary restr (2): correct.**
  - σ = 8 gives 6n−10.
  - σ = 9 gives 5n−6.
  - σ ≥ 10 gives m_3 ≥ 4, so L ≥ σ + 4(n−3) ≥ 4n−2.
  - All three are ≥ 4n−2 for n ≥ 4.
- **Affine maps and P^α: correct.** The reversal handles the anti-automorphism. The constant goes on both elements of the last instruction. Odd u is harmless because A5 is normal in S5. The composition formulas check out.
- **Lemma words: correct.**
- **Lemma recursion: correct, minor gap** (F4).
- **Theorem fifteen: correct.** L_{A5}(n) ≤ c_{t0}(n), since a type ({1},T) program has normal-form constant 1.
- **Remark "how far the search went": not verifiable here**; it is labelled as evidence.
- **Remark "absolute parents are rigid": correct.**
  - The restricted program has value κ off all-ones and t ≠ κ on all-ones.
  - Its normal form has constant κ and non-identity elements, since α_j is a bijection.
  - So it computes AND_k with reads equal to the multiplicities ("at most" is safe).
  - Theorem two then applies.
  - The counts 2557 and 94 are not verified.
- **Lemma gates: correct**, including shared variables and the De Morgan remark.
- **Lemma balanced recursion: correct.**
- **Theorem fsmall: correct** (F3).
- **Theorem formula: correct.**
- **Introduction on Cai–Lipton: accurate.** Checked: Theorem 4.2 and λ*(λ*−1)² = 1 (λ* = 1.754878, exponent 1.811370); the alternation assumption; §3 with λ³ = λ²+λ+1 (exponent 1.879146); the 1.842 remark with details omitted; the B_k definition and B_5 remark; Conjecture 6.2; Theorem 5.1.
- **Computations section: reproduced**, apart from F7–F9.
- **Sentences claiming more than proved: F1, F2.**

## 4. Not checked

- Theorem main and `types17.json`; the 17-type column.
- Any claim about the search: closure, optimism factors, 1.3·10⁵ types, 2557 rules.
- The 1.831 toolbox comparison.
- Literature claims: Horváth–Nehaniv, Gartside–Greenwood, Cleve, "no improvement since Cai–Lipton".
- "xyxzyxyz is not a composition of two-slot words".
- L_{S5}(4).
- The code in `code/`. It was never opened; no disagreement arose.
- A 4-variable count over A5 across inequivalent variable orders. Orders 3012 and 3102 both give 619,546,800 but are related by the 0↔1 symmetry of the pattern. Orders 3021 and 3120 did not finish and were stopped. The run by an earlier build with order 0123 did find the witness.
- 435 of the 3122 unfiltered results come from an intermediate build (`solver_v3.exe`). It passed the same cross-check and differs from the final source only in the order heuristic. Its source is not kept separately.

## 5. Why the solver is exhaustive

**Pattern reductions.**
- Identity elements can be deleted.
- Cyclically adjacent equal labels merge (Lemma rotation for the wrap-around).
- Every variable is read at least twice.
- Rotation, reversal (invert and reverse) and renaming preserve realizability.
- So any program of length ≤ 13 yields a reduced pattern of length 8–13 with non-identity elements; all 3122 such patterns were decided.

**Method.**
- Variables are processed in some order. Each non-empty subset S is imposed at the stage of its latest variable.
- With c_t = g_1…g_t, the condition is Π_t c_t b_t(S') c_t⁻¹ = 1, with c_m = 1 and c_t ≠ c_{t−1}.
- This is solved by meet-in-the-middle with a hash join; all matches are enumerated.

**Symmetry.**
- Stage 0 keeps tuples least under S5-conjugation.
- Later non-final stages keep tuples least under the stabilizer of the earlier ones.
- Totals are weighted by orbit size.

**Heuristics.** Variable order and rotation affect speed only.

**Checks.**
- Every solution found is re-verified on all 2^k subsets.
- `crosscheck_solver.py` compares totals with `brute.c` (position-order DFS, different element ordering). It covers S3 (400 patterns), A4 (95), S4 (16) and A5 (9), with symmetry on and off and three random variable orders each: 0 mismatches.
- A5 AND_3 at length 8: 174000 and 41280 agree.
- The 92 and 18 survivors were decided by two different join implementations (`solver_v1.c` and the final one).
- Limitation: the 4-variable instances with positive counts that were checked against brute force are over S3 and A4 only.

## 6. Scripts and key outputs

Run from `review/`, with `../.venv/Scripts/python` where sympy is needed.

| Script | What it does | Output file | Time |
|---|---|---|---|
| `a5.py`, `patterns.py` | own arithmetic; pattern enumeration | – | – |
| `b1_and_system.py 20` | B1 | `b1_output.txt` | 5 s |
| `b2_formula_systems.py` | B2, all three files | `b2_output.txt` | 10 s |
| `b4_misc.py` | Corollary arithmetic, constants, example, spine column, L(3) | `b4_output.txt` | <1 min |
| `solver_ref.c` → `solver_ref.exe GROUP first\|count [-nosym] [-order …]` | final solver | – | – |
| `solver_v1.c` | first version of the solver | – | – |
| `brute.c` | brute-force counter | – | – |
| `crosscheck_solver.py` | solver vs brute force | – | 93 s |
| `and3_table.py` | AND_3 tables | `and3_ref.json`, `and3_output.txt` | 2 s |
| `filter.py` | restriction filter | `filter_counts.json`, `survivors_*_L*.txt` | 53 s |
| `collect_results.py` | summary of `runs/*.jsonl` | `results_summary.txt` | – |

Key outputs:

- **B1.**
  - Min relative margin of the certificate: 2.995e-06.
  - det(I−A−uB) = 2u⁸+u⁷−2u⁶−3u⁵+2u³−6u²−u+1; threshold exponent 1.653573341.
  - Root lengths for n = 1..20: 1, 4, 8, 14, 20, 28, 36, 44, 52, 64, 76, 88, 100, 112, 128, 144, 160, 176, 192, 208.
- **B2, 137 types.**
  - Multiplicities: (2,2) 50, (2,1) 146, (1,1) 78.
  - Min slack 5.687e-07; v_root = 2.0479792377.
  - Worst case for d = 1..12: 4, 14, 48, 156, 512, 1704, 5696, 18928, 63040, 209568, 696832, 2316480.
- **B2, 207 types.** Min slack 4.699e-07; v_root = 2.1044867247.
- **B2, 5 types.** Worst case for d = 1..8: 4, 14, 48, 164, 560, 1912, 6528, 22288. The exact slack λv − Σ is 0 except 1 for t2-or and t3-and.
- **Unfiltered runs** (`results_summary.txt`).

  | Length | Patterns | Realizable | CPU time |
  |---|---|---|---|
  | 8 | 7 | 0 | <1 s |
  | 9 | 17 | 0 | <1 s |
  | 10 | 80 | 0 | 1 s |
  | 11 | 214 | 0 | 25 s |
  | 12 | 743 | 0 | 760 s |
  | 13 | 2061 | 0 | 18043 s (max 904 s for one pattern) |

- **Survivors.** The 92 took 593 CPU-seconds with `solver_v1`; the 18 took 2.6 s. All verdicts agree with all 230 + 743 rows of the paper's files.
- **Read profiles at length 13.** (2,3,4,4): 842; (3,3,3,4): 489; (2,3,3,5): 425; (2,2,4,5): 263; (2,2,3,6): 42.
- **Length-14 program.** Labels 01232310132321, canonical form 01012321010232, reads (2,4,4,4). It survives the filter and is realizable, with the witness verified on all 16 subsets.

### Addendum (last background job of the review)

The A5 brute-force cross-check agrees with the solver on all four length-8 AND_3 patterns tested
(`a5k3_brute.txt`, `a5k3_solver.txt`):

| Pattern | Brute force (`brute.exe A5 -forced`) | Solver, with symmetry | Solver, `-nosym -order 012` |
|---|---|---|---|
| 01020102 | 174000 | 174000 | 174000 |
| 01021012 | 41280 | 41280 | 41280 |
| 01012012 | 0 | 0 | 0 |
| 01010212 | 0 | 0 | 0 |

## Changes made to the paper after this review (not part of the review)

All findings were accepted. Changes made to `paper/and-a5.tex`:

- **F1.** The Model section and the abstract no longer identify L_A5 with the minimum length of a
  width-5 permutation branching program. The text now says that programs over A5 are the width-5
  programs with even instructions, that L_S5(n) ≤ L_A5(n), that the upper bounds therefore hold at
  width 5, and that the exact value 14 and the bound 4n − 2 are for A5. The question was then settled
  for n = 4: running `review/solver_ref.exe S5 first` on the 18 length-12 patterns kept by the filter
  gives programs over S5 for 17 of them (`data/programs_s5_n4.json`, each re-checked on all 16 inputs
  by `work/verify_s5_n4.py`). With the general lower bound 12 of Corollary "restr" (1) this gives
  L_S5(4) = 12 < 14 = L_A5(4). The paper now states this, and reports a type search over S5
  (`code/tsys_g.py`) that found no asymptotic gain. None of this S5 material was seen by the reviewer.
- **F2.** Results list: 1.7203 instead of 1.72021.
- **F3.** O(s^1.7716) instead of 1.77156.
- **F4.** Proof of the recursion lemma: n_1 = ⌈α_1 n⌉, n_2 = n − n_1, with n ≥ 2/min α_j; the
  Hölder step is stated as an identity for the chosen α.
- **F5.** Lemma "rules": hypothesis 1 ∈ K added, the hypotheses q ∈ K removed.
- **F6.** "(2,2,4) or (2,3,3)" instead of "(2,2,3)".
- **F7.** "Admissible reduction" replaced by its definition (delete positions, merge cyclically
  adjacent equal labels).
- **F8.** The paper now says that `work/n4_L13.jsonl` also holds 138 discarded patterns from an
  earlier run.
- **F9.** The "18 of 743" remark was removed from the list of checks on the filter.
- **F10.** The 207-type system is now the system of Theorem "formula" (exponent 1.7324), with its
  certificate; the 137-type system is mentioned after it.
- **F11.** The list of word shapes says that occurrences may be inverted and slots may come in
  either order.
- **F12.** "+ o(1)" added to the Cai–Lipton exponent; Conjecture 6.2 is described as being about
  NC¹ circuits; the description of their construction was reworded.
- **F13.** The convention text in the four JSON files and in the two export scripts now spells out
  how a word occurrence acts on a program.
- **F14.** Removed.
- The unfiltered runs of this review (all 2061 patterns of length 13, all 1061 of lengths 8–12)
  are now cited in the paper as the second, filter-independent confirmation of L_A5(4) = 14.

Items listed under "Not checked" remain unverified by an independent party.

