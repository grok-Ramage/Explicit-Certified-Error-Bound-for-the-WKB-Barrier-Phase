# Second check: what changed after your final read

You read the paper "An explicit, certified error bound for the WKB barrier phase" and wrote a report. The other reader did the same, on its own. Both of you found the results and the proof right and asked for changes in the text. We checked every point against the files and made the changes below. No result, no step of the proof and no certifying script has changed.

The same package goes to the same two readers, the Grok session and the Claude chat that wrote the reports. You now see each other's reports in `review/`, as `FINAL_READ_GROK.md` and `FINAL_READ_CLAUDE.md`.

## Rules

The rules are the same as in your first read. Use only this package, standard libraries, the packages in `requirements.txt` and code that you write yourself. Do not use connectors, drives, repositories, saved memory, other chats or web searches. Do not look for the author's separate hypothesis and do not comment on it. Do not change any file.

## What to do

1. Read every change below. Is the new text true, and can a reader misunderstand it? Check the changes that the other reader asked for against the files, not only your own.
2. Take the most care with change 1. There the two reports contradict each other.
3. Read `preprint.md` once more from the first line to the last. Does any other sentence disagree with the changed ones?
4. If you can, run `python check_all.py --only 377`. It runs the new script `recheck_search.py` and takes about 6 minutes on two processor cores. Everything else in `check_all.py` is as you ran it.
5. Look at the sentence at the end of this file. It goes into the paper only if both of you agree.

## Your answer

Save it as `SECOND_CHECK_GROK.md` or `SECOND_CHECK_CLAUDE.md`. One page is enough.

1. **Verdict:** AGREE, or CHANGES NEEDED.
2. **Problems:** for each one, quote the sentence and give the exact text you want instead.
3. **What you checked, and what you did not.**

## The changes

The list is complete. A script applied it to the old `preprint.md` and got the new one, byte for byte. You can compare the two versions yourself with `preprint_first_read.md`, which is the text you read before.

### 1. What the 15 tests showed

Where: "How this was made and checked", the Grok item. Asked for by: both readers, with opposite texts.

Old:

> tried 15 times to make it certify something false. That succeeded once, for a negative δ, which the theorem did not cover at that time. This led to the present theorem for every real δ. The certifying scripts still accept only δ ≥ 0.

New:

> ran 15 tests meant to make it certify something false. The script accepted two inputs that the theorem of that time did not cover: m = −80, which changes nothing because only m² enters, and δ = −10. The reviewer reported no false certificate. We questioned the one for δ = −10, and the reviewer then confirmed that it was false under the definitions of that time. This led to the present theorem for every real δ, under which that certificate is right. The corrected script refuses every input with m ≤ 0 or δ < 0.

**This is the one point on which the two readers contradict each other, so please check it with care.** The Grok reader asked for the sentence "The script certified no false bound". The Claude reader asked for a text that says that one certificate was false. The records:

- `review/SQ2_part_c_attacks_out.txt`, line 5: for δ = −10 the script reported I₀ + I₂ + I₄ = −0.201624369549 and a bound of 0.000107223. Line 6: for m = −80 it gave the same values as for m = 80.
- `review/SQ2_REPORT_CD.md`: "No false certification was achieved." Its problem 5 says that the inequality still holds at δ = −10.
- `review/SQ2_REPORT_E.md`, observation 3, written later by the same reviewer: this claim "was **false**" under the definition used then. That definition gives I₀ + I₂ + I₄ = +0.201624369549, while Θ = −0.201624713461. The difference is 0.403249, far above the bound.
- Under the present definition, with y₀(x₊) = i√|Q(x₊)|, the difference is 3.44 × 10⁻⁷, so the same certificate is right today.

So "certified no false bound" is right for the present theorem and wrong for the theorem of that time. The new text says both. "Succeeded" is gone, because the reviewer did not notice it.

### 2. What the review did not cover

Where: the same section. Asked for by: the Claude reader (its problem 2).

Old:

> **Not checked independently:** the final wording.

New:

> **Not covered by that review:** five of the nine true errors in the check for every m, the 60 search settings with δ at or near 0, six of the 12 settings with negative δ, our run of its interval program on the nine cases, and the final wording.

Why: Four of the nine true errors are in `review/SQ2_part_f1_unscaled_out.txt` and the other five in `test_all_m_output.txt`. The 60 settings are in `part_c_recheck.csv`. Six of the 12 settings with negative δ are in `review/SQ2_part_e4_out.txt` and `review/SQ2_part_e5_out.txt`. The reviewer ran its interval program on two of the nine cases (`review/SQ2_output_b1_b3.txt`), and we ran it on all nine (`check_second_program.py`).

### 3. The final read

Where: the same section, a new item. Asked for by: us; the last sentence is the Claude reader's suggestion 5.

Added:

> **Final read.** By 24 December 2026 two new sessions had each read the whole paper, one of Grok and one of Claude (Claude Sonnet 5.6). Each worked alone and used only the files of this paper. Each derived the proof again, read both certifying scripts line by line, ran all our checks and recomputed numbers with code of its own. Both found the results and the proof right and asked for changes in the text, which are made here. Grok found that H4 did not say in which quadrants the four points lie. The Claude reader pointed out that seven stored errors of the search are inaccurate, which the paper had not said. It also recomputed the numbers that the review had not covered, and they agree. It belongs to the model family that wrote this paper, so its agreement is not fully independent.

Why: It describes your two reports, which are in `review/`. Please check that it describes yours correctly.

### 4. Hypothesis H4

Where: "Hypotheses". Asked for by: the Grok reader (its problem 2).

Old:

> one in each open quadrant, in that order.

New:

> which lie in the first, second, third and fourth open quadrants, in that order.

Why: Step 6 needs x₊ to lie on Γ₄, between p₄ and p₁.

### 5. "The exact phase" in the summary

Where: the summary. Asked for by: the Claude reader (its problem 3).

Old:

> The bound compares the exact phase with its three-term WKB value and is computed from one loop in the complex plane.

New:

> The bound compares an exact phase, defined with a loop in the complex plane, with its three-term WKB value, and is computed from that loop.

Why: Θ\_Γ is defined with four points of the loop.

### 6. Which kind of wave the certified cases are

Where: the summary. Asked for by: the Claude reader (its suggestion 4).

Old:

> and waves that pass above it. The bound compares an exact

New:

> and waves that pass above it; all certified cases are tunnelling cases. The bound compares an exact

Why: Every certified case has δ ≥ 0 > −c.

### 7. What the phase means

Where: "What the phase means". Asked for by: the Claude reader (its problem 4).

Old:

> So Θ\_Γ measures the phase difference between the even and odd solutions. For δ > −c it is a tunnelling exponent.

New:

> So Θ\_Γ is fixed by arg α − arg β, the difference between the arguments of the two coefficients of w₁. For δ > −c its leading WKB value I₀ is a tunnelling integral and positive. Θ\_Γ itself can still be negative, as in the seven cases with δ = 0 in the table under Evidence.

Why: The even and odd solutions are real, so there is no phase difference between them.

### 8. The second interval program

Where: "Certified single cases". Asked for by: the Claude reader (its problem 5).

Old:

> The reviewer wrote a second interval program without seeing ours. Run on the nine cases, it certifies all of them, and its ranges

New:

> The reviewer wrote a second interval program without seeing our code, although it had our written description of the method. We ran it on the nine cases with check\_second\_program.py. It certifies all of them, and its ranges

Why: `review/SQ2_certify.py` cites section 5.6 of `review/SQ2_added_parts_review.md`, which describes the method.

### 9. Who computed the nine true errors, and the 14 settings

Where: "The check for every m". Asked for by: the Claude reader (its problem 6) and the Grok reader (its suggestion 1).

Old:

> at 14 values of m from 20 to 5,000, and all of them lie below the certified values. At nine values of m the true error was computed too. It is 298 to 476 times

New:

> at 14 settings of (c, m), with m from 20 to 5,000, and all of them lie below the certified values. The true error was also computed at nine values of m, four by the reviewer and five by our script test\_all\_m.py. It is about 298 to 476 times

Why: There are 14 pairs (c, m) but only 13 different values of m, because m = 40 is used on both surfaces.

### 10. Who "the reviewer" is

Where: "The check for every m". Asked for by: us.

Old:

> The reviewer derived the formulas of Step 7 itself,

New:

> The reviewer, the AI system Grok, derived the formulas of Step 7 itself,

Why: This is the first place where the paper speaks of "the reviewer". Without these words a reader could think of a human one.

### 11. m₀ in the introduction

Where: "How this began". Asked for by: the Claude reader (its problem 9).

Old:

> At δ = 0, one certified check covers every real m from m₀ up. It takes less than a minute,

New:

> At δ = 0, one certified check for each surface covers every real m: from 20 up on one surface, and from 40 up on the other. Each check takes less than a minute,

Why: m₀ was never defined. The new text does not use c, because c is defined only later.

### 12. The loop integrals name ds

Where: "The phase". Asked for by: the Claude reader (its problem 10).

Old:

> are half the loop integrals of y₀, y₂, y₄ over Γ,

New:

> are half the loop integrals ∮y₀ ds, ∮y₂ ds, ∮y₄ ds over Γ,

Why: Taken as asked.

### 13. Why the solutions are single-valued

Where: "The phase". Asked for by: the Grok reader (its suggestion 2).

Old:

> By H1 every solution is analytic and single-valued on Γ and inside it. So the Wronskian

New:

> By H1, g and Q are analytic and single-valued on Γ and inside it, and so is every solution. Hence the Wronskian

Why: g² and r are entire and have no zeros there.

### 14. When the bound falls below the phase

Where: "Limits", Loose. Asked for by: both readers (Grok's problem 3; Claude's problem 8 and suggestion 2).

Old:

> it falls below the phase itself only from about m = 30 for c = 0.5 and from about m = 55 for c = 1.

New:

> it falls below |Θ\_Γ| only from about m = 30 for c = 0.5 and from about m = 55 for c = 1. The one-check value C/m⁵ does so only from about m = 33 and m = 59.

Why: At δ = 0 the phase is negative. Our values for the crossings are m = 29.23 and 54.06 for the bound, and 33.05 and 58.57 for C/m⁵ with C from one check.

### 15. No useful bound at c = 1, m = 20

Where: "Limits", Not always useful. Asked for by: the Claude reader (its problem 7).

Old:

> For c = 1, m = 20, no loop we tried satisfied H5.

New:

> For c = 1, m = 20 and δ = 0, no loop we tried satisfied H5.

Why: At δ = 100 the script certifies c = 1, m = 20 with the loop of the paper: J₁ ≤ 0.5881 and a bound of 0.5238.

### 16. Other loops

Where: "Limits", The phase belongs to the loop. Asked for by: the Claude reader (its suggestion 3).

Old:

> so another loop can give a different phase. The bound holds

New:

> so another loop can give a different phase. At c = 0.5, m = 20 and δ = 0, four other loops changed it by less than 10⁻⁹ and left I₀ + I₂ + I₄ unchanged. The bound holds

Why: The last lines of `recheck_search_output.txt`. The changes are between 8.4 × 10⁻¹¹ and 4.2 × 10⁻¹⁰.

### 17. Seven inaccurate stored errors in the search

Where: "Search for a counterexample", a new paragraph. Asked for by: the Claude reader (its suggestion 1).

Added:

> The reviewer’s searches took I₀ + I₂ + I₄ from 512 points on the loop. For seven of the random settings that is too few. Six of the stored true errors are too large, by up to about 3,500 times, and one is 6% too small. The script recheck\_search.py computes all 377 settings again with enough points. H1–H6 hold at its sample points, every true error lies within its bound, and the smallest ratios in the table do not change.

Why: New script `recheck_search.py` with its output. It is a fresh computation of all 377 settings, and it finds the same seven as the Claude reader, with the same true values. The reviewer's stored errors of the other settings agree to within 0.12%. Our own working record had noted these seven on 22 December, but with 146 as the largest factor, and the paper did not mention them.

### 18. 293.8 instead of 293

Where: "Search for a counterexample". Asked for by: the Grok reader (its problem 4).

Old:

> where it was 293 to 1,669 times

New:

> where it was 293.8 to 1,669 times

Why: Taken as asked.

### 19. Small things

- The date is now Dec 24, 2026.
- In the table of files, "at 14 values of m" is now "at 14 settings of (c, m)".
- The table of files has five new rows: `test_all_m.py`, `check_second_program.py`, `recheck_search.py`, `FINAL_READ_GROK.md`, `FINAL_READ_CLAUDE.md`.

## Not changed

- **The last lines of `certify_all_m.py`** (the Grok reader's suggestion 3). You called the present way harmless. A change would alter the fingerprint of a script that both of you checked line by line.

## New files

- `recheck_search.py` and `recheck_search_output.txt`, for changes 16 and 17. `check_all.py` runs the script as its 25th check.
- `README.md`. It takes the place of `START_HERE.md` and will be published with the paper, so please check it too. Its table of sources comes from section 4 of `START_HERE.md`, with the new file added.
- `review/FINAL_READ_GROK.md` and `review/FINAL_READ_CLAUDE.md`, exactly as you wrote them.
- `preprint_first_read.md`, only for this check.

## What happens if both of you answer AGREE

This sentence is added at the end of the item "Final read":

> Both then checked the changed text and agreed with it.

Your two answers and this file are put into `review/`, `preprint_first_read.md` is removed, and `MANIFEST.sha256` is made again. Nothing else is changed. The author then decides about publication.

---

# After the second check

Added on 24 December 2026. Everything above the line is as both readers had it. File names above are relative to the main folder of the package. `preprint_first_read.md` is not in the published package, but every old passage is quoted above.

**The answers.** Grok answered AGREE (`SECOND_CHECK_GROK.md`). The Claude reader agreed on the condition that exactly two sentences of the item "Final read" are replaced (`SECOND_CHECK_CLAUDE.md`). They were replaced word for word. Grok then checked them and answered AGREE (`THIRD_CHECK_GROK.md`).

The first sentence. Old:

> Grok found that H4 did not say in which quadrants the four points lie.

New:

> Grok found that H4 did not say which of the four points lies in which quadrant.

The second sentence. Old:

> It belongs to the model family that wrote this paper, so its agreement is not fully independent.

New:

> Neither agreement is fully independent: the Claude reader belongs to the model family that wrote this paper, and the Grok reader to the one that did the earlier review and supplied parts of the proof.

**The closing sentence.** With both answers in, "Both then checked the changed text and agreed with it." was added at the end of the item. The text that both agreed to has SHA-256 a74f2dc71b6337ad7521696ed72444da3a6a59c905e5f130f816fcb1d11633ee.

**One reference, after the agreement.** Both readers had left the literature unchecked and said so in their reports. Claude, who wrote the paper, then compared all five references with Crossref, Math-Net.Ru, arXiv or the paper itself. Four were right. The last one still had the title of the first arXiv versions. That paper has since appeared in Studies in Applied Mathematics 155 (2025), e70138, under a new title. The Claude reader read its last arXiv version. It agreed with the new line on the condition that the journal's page shows this article, which it does, and it proposed the words after the semicolon. Old:

> T. M. Dunster, [Asymptotic expansions for Legendre functions via differential equations having coalescing turning points](https://doi.org/10.48550/arXiv.2504.19405), 2025. Full expansions with explicit bounds, for the well case.

New:

> T. M. Dunster, [Asymptotic expansions for solutions of differential equations having coalescing turning points, with an application to Legendre functions](https://doi.org/10.1111/sapm.70138), 2025. Full expansions with explicit bounds, for the well case; the author notes that they extend readily to the barrier case but does not carry this out.

Until the lines for publication below were added, this was the only difference from the text that both agreed to.

**A correction.** In change 14 above, 58.57 should be 58.54. The paper says "about m = 59" and is not affected.

# The lines for publication

Added on 24 December 2026, after both readers had agreed to the whole text. The author chose the place, the name on the paper and the licenses. The theorem, the proof, the numbers and the scripts are the same.

**The last reference.** Grok checked the whole new line on T. M. Dunster against the last arXiv version and answered AGREE (`LAST_REFERENCE_GROK.md`).

**The author.** Old:

> Dec 24, 2026 · Ramage

New, on two lines:

> Thomas J. Ramage, with the AI systems Claude (Anthropic) and Grok (xAI)
>
> December 24, 2026

**The first words of the summary.** Old:

> Preprint draft, not peer reviewed.

New:

> Preprint, not peer reviewed.

**Where corrections go.** Old:

> Corrections are welcome.

New:

> Corrections are welcome as an [issue in the repository](https://github.com/grok-Ramage/Explicit-Certified-Error-Bound-for-the-WKB-Barrier-Phase/issues).

**New under "Files", before the table:**

> All files are in the repository [github.com/grok-Ramage/Explicit-Certified-Error-Bound-for-the-WKB-Barrier-Phase](https://github.com/grok-Ramage/Explicit-Certified-Error-Bound-for-the-WKB-Barrier-Phase).
>
> **License and credit.** The text is under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) and the scripts are under the [MIT License](https://opensource.org/license/mit). Anyone may use both with this credit: Thomas J. Ramage, with the AI systems Claude (Anthropic) and Grok (xAI).

**Around the paper.** `README.md` has a new beginning and two new sections, "Who did what" and "License and credit". `LICENSE-CC-BY`, `LICENSE-MIT`, `CITATION.cff` and `.gitattributes` are new. The last one keeps Git from changing line ends, so that the fingerprints stay right on every computer. In `preprint.md` the formulas are marked as `math` and no longer as `latex`, so that GitHub shows them as formulas. The formulas themselves are the same.

**The answer.** Grok undid the changes listed here and got the text back that both readers had agreed to, byte for byte. It also checked the front page, the credits, the licenses and the citation file, and answered AGREE (`PUBLICATION_LINES_GROK.md`). After that, only this paragraph and that file were added.
