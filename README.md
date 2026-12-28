# Two arc values in PG(2,16): m₁₂(2,16) = 180 and m₉(2,16) = 129

Calculations and writing were done with the help of AI Assistant (2026-12-27). Korean version: [README.ko.md](README.ko.md).

m_r(2,q) is the largest number of points in the projective plane PG(2,q) with at most r points on every line. In Simeon Ball's table of bounds (updated 2026-12-14, read on 2026-12-27) the entries for q = 16 include m₉ = 129–130 and m₁₂ = 180–181. This repository closes both.

| Value | Statement proved | Equivalent |
|---|---|---|
| **m₁₂(2,16) = 180** | PG(2,16) has no 5-fold blocking set of 92 points | no (181,12)-arc; no linear [181,3,169]₁₆ code (a Griesmer code) |
| **m₉(2,16) = 129** | PG(2,16) has no 8-fold blocking set of 143 points | no (130,9)-arc; no linear [130,3,121]₁₆ code (a Griesmer code) |

The lower bounds 180 and 129 are the examples listed in Ball's table. A search on 2026-12-27 (Ball's table, arXiv, general web search for "(181,12)-arc", "(130,9)-arc" and multiple blocking sets in PG(2,16)) found no claim settling either value. The result has not been peer reviewed.

This continues the earlier work in this series on PG(2,11) and PG(2,13) (m₉(2,11) = 89, m₁₀(2,11) = 100, m₁₀(2,13) = 118, m₁₁(2,13) = 132, m₁₂(2,13) = 145), but q = 16 needed two new ingredients: a structure theorem for the patterns with excess 6 (step 4 below) and a new search program that uses the Z/16-lattice spanned by the differences of the admissible patterns (program L).

## Method

The complement of an (n,r)-arc is a (17 − r)-fold blocking set of 273 − n points, and a smaller t-fold blocking set becomes one of the given size by adding points, so it suffices to exclude a t-fold blocking set B of size N with (t,N) = (5,92) (for m₁₂) and (t,N) = (8,143) (for m₉). Let e(L) = |L∩B| − t be the excess of a line.

**0. Counting.** In both cases the excesses through a point outside B add up to N − 17t = 7 and through a point of B to N + 16 − 17t = 23. For (5,92): Σe = 199 and Σe² = 1121 > 5·199; for (8,143): Σe = 247 and Σe² = 1313 > 5·247. So some line has e ≥ 6. A line that is not contained in B has a point outside B, so its excess is at most 7.

**1. Local lemma, valid for q = 16.** For P ∈ B and a projective coordinate on the pencil at P, let G_P = ∏_{M∋P} ℓ_M^{e(M)} (a binary form of degree 23) and S = X¹⁶Y + XY¹⁶. Then the coefficient of S^{t−1}G_P at every monomial XᵃYᵇ (a + b = N − 1) with ⌊a/16⌋ + ⌊b/16⌋ < t is zero. The proof in the `arcs-pg2-13` README is written for prime q, but it uses only two facts that hold for every prime power: (X^q − X, Y^q − Y) is the ideal of all points of AG(2,q), and a change of coordinates in GL(2,q) preserves I = (X^q, Y^q), because (aX + bY)^q = a^qX^q + b^qY^q in characteristic p. Over 𝔽₁₆ the power S^{t−1} has few terms (S⁴ = X⁶⁴Y⁴ + X⁴Y⁶⁴), and for t = 5 the condition says that the coefficients of X⁸,…,X¹⁵ in G_P vanish.

**2. Pattern lists.** A pattern is the vector of the 17 excesses through a point of B. We list the patterns whose largest entry E sits at the coordinate ∞ (`src/enum16.c`). For (t,N) = (5,92): E = 12 gives **no pattern**, E = 7 gives **69**, E = 6 gives **1056** (and E = 2,…,5 give 4368, 3620, 8096, 2776). For (8,143) the lists are byte-for-byte the same (E = 9 gives none). Hence no line lies inside B, every line has e ≤ 7, and a longest secant L∞ has E ∈ {6, 7}.

**3. Cases and projection formulation.** L∞ is moved to the line at infinity; its 17 − t − E points outside B are taken up to PGL(2,16) (`src/cases16.py`). m₁₂: E = 7 (5 points outside, 4 cases), E = 6 (6 points outside, 8 cases). m₉: E = 7 (2 points) and E = 6 (3 points), one case each since PGL(2,16) is 3-transitive. For each of the 17 directions D we choose the excess vector over the 16 affine lines of direction D: for D ∈ B a pattern from the list with value E at L∞; for D ∉ B a vector with sum 7 − E, i.e. the zero vector (E = 7) or a unit vector (E = 6). The 17 excesses through every affine point must add up to 7 or 23. As in the earlier work, by Radon inversion on AG(2,16) such a choice comes from a t-fold blocking set of size N and conversely.

**4. Structure of the E = 6 case (new).** (a) Every E = 6 pattern is uniquely w + e_g with w an E = 7 pattern and e_g a unit vector (checked for all 1056). Every E = 7 pattern is constant mod 2. So, writing ℓ_D for the "extra line" of direction D (the line c = g_D; for D ∉ B the line with excess 1), every affine point Q lies on n(Q) ≡ 1 + a (mod 2) of these 17 lines, where a is the number of directions whose w is the all-ones pattern. Since Σ_Q n(Q) = 17·16 and Σ_Q C(n(Q),2) = C(17,2), either all 17 lines pass through one point, or no three of them do (then they form a dual hyperoval together with L∞).
(b) **Dual hyperovals.** `src/dualhyp.c` lists all such 17-line sets with the vertical line and the slope-0 line through the origin (translations normalised): **30,870**, in **2,058** classes under homotheties. Consistency check: 30,870·256·273/18 = 119,857,920, which equals the number of hyperovals of PG(2,16), 1,048,320 regular plus 118,809,600 Lunelli–Sce (from collineation stabiliser orders 16,320 and 144; recalled, not re-read from a source). Mod 4 every E = 7 pattern is ε·1 + 2·1_S, with S empty or one of 48 six-sets. Then the number m(Q) of chosen six-set lines through Q must be h or 1 + h mod 2, where h is the indicator of the 136 intersection points of the extra lines. The 𝔽₂-span of the six-set lines of all directions in B has dimension only 17 (constants included) and contains neither, for every one of the 2,058 classes and in all 9 cases with E = 6 (`src/mod4hyp.py`, `logs/mod4hyp_all.txt`). Program L also excludes every class.
(c) **Concurrent lines.** A translation moves the common point to the origin, so g_D = 0 for all D; the first direction is normalised by homotheties (`src/mkdom_gamma.py`).

**5. Searches.** No case has a solution.

- **Program L** (`src/searchL.c`, keys from `src/mkkeysL.py`): static order. Each candidate list of a direction lies in v₀ + Λ_D, Λ_D = Z/16-span of the differences of its vectors. After some directions are fixed, the residual 7 − p − Σ_{remaining} v₀ must lie in Σ_{remaining} Λ_D (as functions on AG(2,16)); this is tested with annihilator keys, and candidates are found by binary search on keys. For the E = 7 list, Λ_D is small (Smith form: one unit, six factors 2, four factors 4), so the test cuts early. (With Λ_D = all functions, as in the q = 13 work, the same test removed nothing in the first levels of a trial search on an E = 7 case.)
- **Program A** (`src/searchA.c`): dynamic order (fewest candidates first) with candidate filtering, point feasibility and the line rule of the m₁₂(2,13) work, plus the lemma at affine points: the multiset of the 17 excesses through an affine point of B must be one of the 24 multisets of the pattern lists (`lists/types_t5_N92.txt`, option `TYPES`).
- **Program B** (`src/searchB.c`): static order with plain point feasibility and line rule, written separately.

| Case | Branch | L | A | B |
|---|---|---|---|---|
| m₁₂, E = 7 (4 cases) | | 0 sol., ≤ 2 s each | 0 sol., 6 s each | 0 sol., 51–60 s each |
| m₁₂, E = 6 (8 cases) | concurrent | 0 sol. | 0 sol., 2–3 s each | 0 sol., 25–31 s each |
| | dual hyperoval (2,058 classes) | 0 sol. | — (mod 4 argument: 0 survive) | — |
| m₉, E = 7 | | 0 sol., 405 s | 0 sol., 593 s | 2 of 3 parts 0 sol. (1674 s, 2652 s); third part not finished |
| m₉, E = 6 | concurrent | 0 sol. | 0 sol., 143 s | 1 of 3 parts 0 sol. (2119 s); other parts not finished |
| | dual hyperoval (2,058 classes) | 0 sol. | — (mod 4 argument: 0 survive) | — |

Program L needed 3–7 minutes per E = 6 case for all 2,059 configurations (mostly process start-up). Node counts per depth: `logs/`.

## Checks

- **Two enumerators.** `src/enumB.c` expands the full top form Y^{t−1+E}∏(X + aY)^{t−1+e_a} without using S, with log-table arithmetic and a different branching order; for every list used (E = 6, 7, 9, 12 and both (t,N)) the sorted output is identical (`logs/enum_compare.txt`, `logs/enumB.log`).
- **Closure.** Every list is closed under c → λc + b and Frobenius (`logs/closure.log`).
- **Regression on real blocking sets.** Unions of 1 and 2 disjoint Baer subplanes (from a Singer cycle) are blocking and double blocking sets of 21 and 42 points; all their local patterns are in the enumerator's lists (`logs/baer_regression.log`).
- **Three programs** agree (zero solutions) wherever they have finished (program B on the two m₉ cases is slow: it was split into parts with `PART=i/n` and not every part finished; programs L and A cover both m₉ cases completely); the dual hyperoval branch is closed by two independent arguments (program L and the mod 4 test).
- **Positive controls.** `src/control16.py` builds a random minimal t-fold blocking set (t = 5: 116–121 points; t = 8: 167–169 points), moves a longest secant to L∞, and gives each direction the true excess vector plus decoys; `src/checkctl.py` checks that each solution is an image of the planted set and a genuine blocking set. Without normalisation (`scripts/ctlAB.sh`, 6 controls) L, A and B each find exactly the planted set; L also on 7 more controls (`scripts/ctlL.sh`); with normalisation on, on a control whose lists are full orbits under c → λc + b (`scripts/ctlNorm.sh`), L finds the planted set; A and B did not finish within 10 minutes on that control (`logs/controls_norm.txt`).
- **A bug found by the controls.** The first version of program B had an array one row too short (capacity table) and missed the planted set; after the fix all B runs were repeated, and all three programs were run under AddressSanitizer/UBSan on small inputs without errors. The B results in the table are from the fixed version.

## Limits

- The local lemma and the step-4 argument are hand proofs, not formal (Lean) proofs.
- The searches are deterministic and are checked by re-running; no UNSAT certificate is produced.
- The positive controls use larger blocking sets than 92 or 143 points (none of those sizes exist, by this result).
- The hyperoval numbers in step 4(b) are only a consistency check; the enumeration itself is exhaustive.

## Reproduce

Requirements: gcc, Python 3 with numpy.

```
mkdir work && cp src/* lists/* scripts/* work/ && cd work
sh run_all.sh
```

`run_all.sh` rebuilds the lists with both enumerators, the closure and Baer checks, the cases, the dual hyperovals, and runs L, A, B and the mod 4 test on all 14 cases (about 3 hours on one core). One case alone, for example:

```
python3 mkdom.py pat_t5_N92_E7.txt 7 0 1 2 10 13 > c3.dom
python3 mkkeysL.py c3.keys pat_t5_N92_E7.txt 0,1,2,10,13 3 4 5 6 7 8 9 11 12 14 15 16 0 1 2 10 13
./searchL c3.dom c3.keys 5 92 7
```

`CHECK.txt` holds the SHA-256 of every file.

## References

- S. Ball, Table of bounds on three dimensional linear codes or (n,r) arcs in PG(2,q), web.mat.upc.edu/simeon.michael.ball/codebounds.html (2026-12-14).
- S. Ball, Multiple blocking sets and arcs in finite planes, J. London Math. Soc. 54 (1996) 581–593.
- M. Braun, On the automorphism group of putative (n,r)-arcs in PG(2,11) and PG(2,13), arXiv 2106.05908.
- Earlier work in this series: `arcs-pg2-11`, `arcs-pg2-13`, `arcs-pg2-13-m12` (same projection method, prime q).
