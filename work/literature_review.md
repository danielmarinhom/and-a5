# Literature check (11–12 November 2026)

Scope: is there a published bound below 1.811 for balanced formulas at width 5, or below n^1.811
for AND_n over A5/S5, and what exactly do Cai and Lipton prove? Method: web searches and reading the
sources below. This is not a citation-graph search; a later improvement published in a venue not
indexed by the searches could have been missed.

## Read in full

**J.-Y. Cai, R. J. Lipton, "Subquadratic simulations of balanced formulae by branching programs",
SIAM J. Comput. 23(3) (1994) 563–572.** DOI 10.1137/S0097539790181336. Scanned copy read:
https://www.cs.umd.edu/~gasarch/TOPICS/ramsey/CaiLipton.pdf (FOCS 1989 version: "Subquadratic
simulations of circuits by branching programs", pp. 568–573).

- Model: balanced formulas are complete binary trees ("we assume our balanced trees are fully
  balanced binary trees, as in Barrington's paper"); size s = tree size ≈ 2^d.
- §3: construction with recurrence λ³ = λ² + λ + 1, λ ≈ 1.839, length O(s^1.879). The four shapes
  u∧(v∨(x∧y)), u∨(v∨(x∧y)), u∨(v∧x∧y), u∨(v∨x∨y) "or their duals" are said to be exhaustive; for
  u∨(x∧(y∧z)) and u∨(x∨(y∨z)) a different construction (six factors a_x b_y c_z a'_x b'_y c'_z) is
  given, with the remark that it is "even slightly better", growth s^1.842, details omitted. Then:
  for the remainder of the paper the trees are assumed balanced and alternating at each level.
- §4, Theorem 4.2: every balanced Boolean formula of size s can be simulated by a width-5
  permutation branching program of length O(s^(1+log2 λ* + o(1))) ≈ O(s^1.811), λ* ≈ 1.7549 the real
  root of (λ−1)²λ = 1. The proof (iterated construction, Lemma 4.1) is for alternating trees.
  Intermediate programs take several values (commuting powers d, d² of a 5-cycle); the last step
  returns to a single value.
- §5, Theorem 5.1: any permutation branching program (over a finite group) computing AND of n
  variables requires length Ω(n log log n). Ramsey-type argument; the constant is 1/4 with log base 3.
- §6: Theorem 6.1 (Cleve): for every ε > 0, width 2^(2^O(1/ε)) and length O(s^(1+ε)). Definition of
  Barrington's constants B_k; Conjecture 6.2: width-k permutation branching programs simulating
  any NC¹ circuit of size s require length Ω(s^(1+ε_k)); "the best known bound for B_5 is 1.811".

Consequence for the note: the comparison "1.7336 < 1.811" is for the same model (complete binary
trees, size = number of leaves, width-5 permutation programs). Our bound holds for every gate
pattern. For AND_n (an all-AND tree), what Cai–Lipton state explicitly is the 1.842 remark of §3,
or 1.811 if Theorem 4.2 is read as stated for all balanced formulas.

## Seen only through search results or abstracts (not read)

- A. Razborov, "Lower bounds for deterministic and nondeterministic branching programs" (FCT 1991
  survey): lists B_5 ≤ 2 (Barrington), B_5 ≤ 1.811 (Cai–Lipton), B_w → 1 (Cleve).
  http://people.cs.uchicago.edu/~razborov/files/fct.pdf
- R. Cleve, "Towards optimal simulations of formulas by bounded-width programs", Comput. Complexity
  1 (1991) 91–105 (STOC 1990). Known here only through Cai–Lipton's Theorem 6.1.
  DOI 10.1007/BF01200059
- D. A. Mix Barrington, H. Straubing, "Superlinear lower bounds for bounded-width branching
  programs" (Structure in Complexity Theory 1991; journal version in JCSS): bounds of the type
  Ω(n log log n) by the same method (cited by Cai–Lipton as [BS]). Listing:
  https://www.semanticscholar.org/paper/6c2872f82077903b0bfadaf6e007bf5dcbd3ab1c
- G. Horváth, C. L. Nehaniv, "Length of polynomials over finite groups", JCSS 81 (2015) 1614–1622
  (cited for about (3/2)n² over A_m; not re-read).
- J. Holmgren, K. Wu, "Improved lower bounds for decomposable randomized encoding",
  arXiv:2609.18020 (Sept. 2026): mentions that Cai–Lipton's analysis confirms an Ω(n log n)
  conjecture for encodings built from constant-read permutation branching programs. Not about
  program length for AND over groups in general. https://arxiv.org/abs/2609.18020
- "Hardness of equations over finite solvable groups under the exponential time hypothesis",
  arXiv:2002.10145: AND-program lengths for solvable groups (not A5). https://arxiv.org/abs/2002.10145

## Searches that returned nothing relevant

Queries on "width-5 permutation branching program" + exponent/improved/1.811; "Barrington's
constant"; shorter programs over A5/S5 for AND; lower bounds for AND over nonsolvable groups beyond
n log log n. No source claiming an exponent below 1.811 at width 5, nor a lower bound above
n log log n for AND over a non-solvable group, was found.

## Papers worth obtaining as PDF (not accessed)

The DOIs below are recalled from memory and were not checked; search by title if they fail.

- Cleve, "Towards optimal simulations of formulas by bounded-width programs", Comput. Complexity 1
  (1991) 91–105: https://doi.org/10.1007/BF01200059
- Barrington–Straubing, "Superlinear lower bounds for bounded-width branching programs", JCSS (1995).
- Horváth–Nehaniv, "Length of polynomials over finite groups", JCSS 81 (2015) 1614–1622.
