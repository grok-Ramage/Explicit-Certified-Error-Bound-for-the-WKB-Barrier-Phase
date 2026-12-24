# Final read (Claude)

**Paper:** "An explicit, certified error bound for the WKB barrier phase"
**Date of the read:** 23 December 2026

## 1. Verdict

**CHANGES NEEDED: the results stand, but some of the text has to change.**

I found no wrong or missing step in the theorem or its proof. Both certificate scripts prove what the paper says they prove, taking Arb as correct. The paper's numbers agree with their sources, and I found no counterexample. What has to change is text: two statements in "How this was made and checked" do not match the review records, and eight passages can be misread.

## 2. Problems, most serious first

There is no problem of type GAP.

### Problem 1. ERROR: what the second review found

Where: "How this was made and checked", the Grok item.

> In a second session on 22 December it wrote its own interval program, then read our script line by line and tried 15 times to make it certify something false. That succeeded once, for a negative δ, which the theorem did not cover at that time. This led to the present theorem for every real δ.

The reviewer did not report a success. `SQ2_REPORT_CD.md` says "No false certification was achieved" and holds that the bound was still true at δ = −10. It was not, under the definitions then in force: the certificate gave I₀+I₂+I₄ the opposite sign, and with the earlier definition I get |Θ − (I₀+I₂+I₄)| = 0.403249 against a bound of 1.07×10⁻⁴. The paper's side questioned the claim (`SQ2_part_e.md`, item 2), and the reviewer then confirmed that it was false (`SQ2_REPORT_E.md`, E4.2). One attempt did produce a false certificate, so the sentence can be defended word for word, but it reads as if the reviewer found it.

Text I want instead:

> In a second session on 22 December it wrote its own interval program, then read our script line by line and tried 15 times to make it certify something false. It reported no success. One of those attempts did certify a case with negative δ, outside the theorem of that time, and the reviewer took the result to be true. We questioned that, and the reviewer then confirmed that it was false under the definitions of that time. This led to the present theorem for every real δ.

### Problem 2. ERROR: what was not checked

> **Not checked independently:** the final wording.

The reviewer also did not check these:

- five of the nine true errors behind "298 to 476 times", including the one that gives the 298. The reviewer's files have true errors at m = 20.5, 100, 41.3 and 80 only; the other five come from `test_all_m.py`.
- the 60 search settings with δ at or near 0. No reviewer report mentions them.
- six of the 12 settings with negative δ (the paper's search section already implies this).
- the run of the reviewer's interval program on all nine cases. `check_second_program.py` was written on the paper's side; the reviewer's reports show the reviewer running only two of the nine (B1 and B2).

I recomputed all of these and they agree, so no number is in doubt.

Text I want instead:

> **Not checked by the reviewer:** five of the nine true errors quoted for the check for every m; the 60 settings of the search with δ at or near 0; six of the 12 settings with negative δ; the run of the reviewer's interval program on all nine cases; and the final wording.

### Problem 3. WORDING: "the exact phase" in the abstract

> The bound compares the exact phase with its three-term WKB value and is computed from one loop in the complex plane.

"The exact phase" reads as a property of the surface and the wave. Θ_Γ is defined with four points of the loop and changes with it. At c = 0.5, m = 20, two other loops moved Θ_Γ by 5.7×10⁻¹⁰ and 4.4×10⁻¹⁰, while changing my step size moved it by about 10⁻¹¹. "Limits" says this; the abstract should not suggest otherwise.

Text I want instead:

> The bound compares an exact phase, defined with a loop in the complex plane, with its three-term WKB value, and is computed from that loop.

### Problem 4. WORDING: what the phase means

> So Θ_Γ measures the phase difference between the even and odd solutions. For δ > −c it is a tunnelling exponent.

u_e and u_o are real, so there is no phase difference between them. The angle in the formula is arg α − arg β, from the coefficients of w₁. Nor is Θ_Γ itself a tunnelling exponent: at c = 0.5, m = 20, δ = 0 it is −0.0214 (I₀ = +0.0391, I₂ = −0.0617), and it is negative in all seven certified cases with δ = 0.

Text I want instead:

> So Θ_Γ is fixed by the difference arg α − arg β between the two coefficients of w₁ in the even and odd solutions. For δ > −c its first term, I₀, is a tunnelling integral, but Θ_Γ itself can be negative, as in the seven certified cases with δ = 0.

### Problem 5. WORDING: how independent the second program is

> The reviewer wrote a second interval program without seeing ours. Run on the nine cases, it certifies all of them, and its ranges for I₀ + I₂ + I₄ overlap ours.

The reviewer had the written description of the method when it wrote the program (`SQ2_added_parts_review.md`, section 5.6, which `SQ2_certify.py` cites), so the two programs share a design. The reviewer also did not do the run on nine cases.

Text I want instead:

> The reviewer wrote a second interval program without seeing our code, although it had our written description of the method. We ran it on the nine cases: it certifies all of them, and its ranges for I₀ + I₂ + I₄ overlap ours.

### Problem 6. WORDING: who computed the nine true errors

> At nine values of m the true error was computed too.

The sentence sits in a paragraph about what the reviewer did. The reviewer computed four of the nine.

Text I want instead:

> The true error was also computed at nine values of m, four by the reviewer and five by our own tests.

### Problem 7. WORDING: H5 at c = 1, m = 20

> For c = 1, m = 20, no loop we tried satisfied H5.

This is right for δ = 0, not for every δ. At δ = 0 my own search, with two and with four cosine terms in the loop, never brought the largest J below 3.18 (H5 needs less than ln 3 = 1.099). At δ = 100, `certify_bound_v2.py` certifies the paper's own loop for c = 1 (J ≤ 0.589, bound ≤ 0.524).

Text I want instead:

> For c = 1, m = 20 and δ = 0, no loop we tried satisfied H5.

### Problem 8. WORDING: "below the phase itself"

> At δ = 0 it falls below the phase itself only from about m = 30 for c = 0.5 and from about m = 55 for c = 1.

At δ = 0 the phase is negative, so a bound is never below it. The size of the phase is meant. In my calculation the theorem's bound crosses |I₀+I₂+I₄| at m = 29.25 and 54.11.

Text I want instead:

> At δ = 0 it falls below the size of the phase only from about m = 30 for c = 0.5 and from about m = 55 for c = 1.

### Problem 9. WORDING: m₀ is never defined

> At δ = 0, one certified check covers every real m from m₀ up.

Text I want instead:

> At δ = 0, one certified check for each surface covers every real m from 20 (c = 0.5) or 40 (c = 1) up.

### Problem 10. WORDING: the integrals do not name their measure

> The WKB values I₀, I₂, I₄ are half the loop integrals of y₀, y₂, y₄ over Γ, all with the branch for which y₀(x₊) = i√|Q(x₊)|.

With ds the sum at c = 0.5, m = 20 is −0.02118. A reader who takes dz gets +0.00318. The proof later writes ds, but the statement should too.

Text I want instead:

> The WKB values I₀, I₂, I₄ are half the loop integrals ∮y₀ ds, ∮y₂ ds, ∮y₄ ds over Γ, all with the branch for which y₀(x₊) = i√|Q(x₊)|.

## 3. Optional suggestions

1. In the search section, say that 7 of the 310 random settings have an inaccurate stored true error, because 512 loop points are too few for I₀+I₂+I₄. Six are too large (up to about 3,500 times) and one is 6% too small. Recomputed, all stay within the bound, and the smallest ratios do not change.
2. Under "Loose", add that the one-check constants do worse: C/m⁵ falls below the size of the phase only from about m = 33 (c = 0.5) and 59 (c = 1).
3. Under "The phase belongs to the loop", give the size seen: about 5×10⁻¹⁰ at c = 0.5, m = 20.
4. After the abstract's sentence on the two kinds of wave, add: "All certified cases are tunnelling cases."
5. If you quote this read, say that a Claude model did it, the same family that wrote the paper, so its agreement is not fully independent.

## 4. What I checked

I unzipped the file into an empty folder. All 91 entries of `MANIFEST.sha256` matched, and they still match. Folder scripts ran in a copy.

### Part A: the proof, derived again

| Item | Finding | Reason |
| --- | --- | --- |
| Step 1 | right | φ_σ solves v″ = (Q+ρ)v, and W(φ₊, φ₋) = −2 |
| Step 2 | right | variation of constants; the bracket is at most 2 because Re σ∫E is monotone on the arc; Gronwall gives \|1+η\| ≤ e^J |
| Step 3 | right | E → −E leaves ρ and J unchanged, and the arc's decaying solution has, up to a factor, the starting data of the next w; H5 gives \|d\| < 1 |
| Step 4 | right | the σ alternate, so the four exponentials add to σ₁∮E ds; and \|ln\|1+d\|\| ≤ −ln(1−\|d\|) |
| Step 5 | right | H2 makes y₀ odd; the conjugation constant κ must be −1, or h would change sign at x₊, which H4 forbids |
| Step 6 | right | y₀ is imaginary at x₊, so h there has the sign of −E/y₀; H6 gives σ₄ = −1 |
| Step 7 | right | (Y₂/Y₀)′ = −2Y₃ cancels two orders, so ρ = ε²R; symmetry and convexity of f give C/m⁵ |
| What I₀ is | right | signs of y₀ on both sides of the segment checked; at δ = −c, y₀ is analytic inside Γ, so I₀ = 0 |
| What the phase means | formulas right | for the words see Problem 4 |

Numerical support from my own code: ρ = ε²R agrees to rounding at 400 random points; (Y₂/Y₀)′ = −2Y₃ holds to 1.2×10⁻¹⁵; at (c, m) = (0.5, 20) and (1, 40), δ = 0, Θ from the Wronskians equals −ln|tan arg αβ̄| to 5×10⁻¹⁵.

### Part B: the two certificate scripts

I read `certify_bound_v2.py` and `certify_all_m.py` line by line. Both prove what the paper says, given Arb, python-flint and the files themselves. I looked in particular at the exact reading of inputs and the domain test, the remainders over whole pieces, the winding numbers, the sign tests for H4, the undecided run of pieces counted in both arcs, the series in ε and the formula in `spread()`, and the convexity step and upward rounding of C. The one heuristic that the second script changes in the first only decides when a piece is halved.

I then computed from the definitions with my own code, which takes nothing from the folder.

| c | m | δ | I₀+I₂+I₄ | true error | certified bound ÷ my true error |
| --- | --- | --- | --- | --- | --- |
| 0.5 | 20 | 0 | −0.0211833676 | 2.58×10⁻⁴ | 463 |
| 0.5 | 40 | 0 | −0.0109439089 | 9.74×10⁻⁶ | 315 |
| 0.5 | 80 | 0 | −0.0055101616 | 3.27×10⁻⁷ | 296 |
| 0.5 | 160 | 0 | −0.0027596578 | 1.04×10⁻⁸ | 291 |
| 1 | 40 | 0 | −0.0116685469 | 1.13×10⁻⁴ | 388 |
| 1 | 80 | 0 | −0.0060187122 | 4.18×10⁻⁶ | 293 |
| 1 | 160 | 0 | −0.0030303300 | 1.39×10⁻⁷ | 276 |
| 0.5 | 80 | 152.8 | 3.0522739328 | 1.42×10⁻⁷ | 224 |
| 1 | 80 | 216.1 | 3.0699917981 | 9.44×10⁻⁷ | 466 |

- All nine meet H1 to H6 in my code (|E/y₀| stays above 0.99 on each loop), and my value of the theorem's bound is at most the certified one in all nine.
- For every m: at 29 values from 20 to 10⁷, f(J₁)+f(J₂) is below C/m⁵ and m⁵J₁, m⁵J₂ are below the script's values. The largest fraction used was 0.9765.
- One check for every m took 13.8 s (c = 0.5, C = 5.2099×10⁵) and 17.8 s (c = 1, C = 5.6210×10⁶).

### Part C: running the files and comparing numbers

- `check_all.py`: all 24 checks passed, in 24.3 minutes on 2 cores (48.2 minutes of computing; other jobs of mine ran at the same time).
- Nine-case table: 9 of 9 rows agree with their sources. The four constants C for every m agree too.
- File table: 16 of 16 SHA-256 values match. All 289 numbers I extracted from `preprint.md` also appear in the text of `preprint.pdf`.
- Search table: 310 of 6,592; smallest ratios 146.46, 95.834 and 220.01; 42 of 60 at δ = 0; δ at most 4.61% of the largest value of m²(1−1/r²).
- Negative δ: all 12 within the bound, ratios 293.8 to 1,669.1. The reviewer's values for six of them agree.
- H6 count: 3,493. Planted mistakes B, C and D still report a proof. The second interval program certifies 9 of 9 with overlapping ranges.
- 14 values of m from 20 to 5,000; "298 to 476" (mine 297.6 to 475.5); "220 to 470" (mine 224.2 to 466.3).
- "3 parts in 10¹¹": the two stored sets of nine true errors are identical in every printed digit.
- No stored source for "m = 30 and 55" or "14 and 18 seconds": my values are in Problem 8 and Part B.

### Part D: trying to break it

No true error reached the bound, and no input produced a false proof.

**The 377 settings, recomputed with my code.** All meet H1 to H6 (|E/y₀| stays above 0.92 on each loop), every |d_j| is within (e^J − 1)/2, and the smallest ratios are those of the paper.

**Seven stored true errors are wrong by more than 1%**, all among the random settings:

| try | stored | true |
| --- | --- | --- |
| 4971 | 7.089×10⁻⁵ | 2.001×10⁻⁸ |
| 348 | 1.442×10⁻⁸ | 4.207×10⁻¹² |
| 5560 | 1.039×10⁻⁷ | 6.567×10⁻¹⁰ |
| 3308 | 1.852×10⁻⁴ | 1.267×10⁻⁶ |
| 936 | 1.805×10⁻⁷ | 4.424×10⁻⁹ |
| 3887 | 1.157×10⁻⁶ | 1.028×10⁻⁶ |
| 5596 | 5.485×10⁻⁷ | 5.832×10⁻⁷ |

The cause is the 512-point trapezoidal rule for I₀+I₂+I₄: |Θ − S₅₁₂| reproduces each stored value, and 1,024 points remove almost all of the discrepancy. In 40-digit arithmetic I get 4.207×10⁻¹² for try 348 and 2.02×10⁻⁸ for try 4971. The reviewer's search labels these values 50-digit verified, but more digits do not help a rule with too few points. The paper quotes none of the seven.

**My own search.** 558,146 random settings, of which 17,387 met H1, H2, H4, H5 and H6 numerically, and 581,304 evaluations in local minimisation (51,020 of them meeting these). This search did not test H3 separately, which can only let more settings in. Random ranges: c from 0.02 to 8, β from 0.05 to 8, m from 0.05 to 250; δ from 0 to the barrier height, down to about −c−3,000, at and near −c, and from −5 to 5 for small m; up to four cosine terms. Six apparent violations were all quadrature error in my search program: recomputed, the true errors are 1.3×10⁻¹⁶ to 3.9×10⁻¹⁴ against bounds of 8.1×10⁻¹² to 2.5×10⁻⁶. Three end points that it could not finish are also inside the bound, by a factor of at least 660.

**H6.** 432,479 random settings; 73,249 had H1, H2 and E/y₀ < 0 at x₊; none met H4.

**The scripts.**

- Ten settings from the searches were given to `certify_bound_v2.py`. It certified nine; in each, its range for I₀+I₂+I₄ holds my value, its bounds are not below mine, and the true error is within its bound. One was stopped after 75 s.
- Sixteen bad inputs to the two scripts (values outside the domain, wrong number formats, bad loops, ranges where the claim cannot be certified): none reported a proof. Thirteen were rejected or refused; three gave no answer in 60 s.

### Part E: the reports and the paper

I compared "How this was made and checked" with the reports in `review/` and read the whole paper, including the abstract and limits. The results are Problems 1 to 10.

## 5. What I did not check

- The inside of Arb and python-flint. There is no formal proof check, and I am not a human expert.
- "Related work" and the remark on novelty. The rules excluded the web, and I did not read the cited papers.
- I did not read all of the reviewer's programs line by line.
- I did not rerun the planted-mistake tests; I read their stored output.
- My searches and recomputations use floating-point arithmetic, not intervals, and one family of loops. Finding no counterexample is not a proof.
- Inputs that gave no answer in the time allowed (three bad inputs, one search setting).
- Who wrote what and when, beyond what the files show.
- The author's separate hypothesis (rule 2).

## 6. How I worked

**Model:** Claude Sonnet 5.6.

**Software:** Linux x86_64 container, 2 cores (Intel Xeon at 2.60 GHz); Python 3.13.18; python-flint 0.9.0 (FLINT 3.6.0); mpmath 1.3.0; gcc 13.3.0.

**Run times:** `check_all.py` 24.3 minutes; recomputing the 377 settings 810 s; four search runs of 420 s or 240 s each; the H6 search 110 s; the 40-digit checks 307 s and 82 s.

I used the files in this folder, the Python and C standard libraries, code I wrote myself and the two packages in `requirements.txt`, and nothing else: no connectors, drives, repositories, saved memory, other chats or web searches.
