# An explicit, certified error bound for the WKB barrier phase

**Author:** Thomas J. Ramage  
**Credits:** most of the technical work by the AI systems Claude (Anthropic) and Grok (xAI), see [Who did what](#who-did-what)  
**License:** [CC BY 4.0](LICENSE-CC-BY) for the text, [MIT](LICENSE-MIT) for the scripts  
**Status:** preprint of December 24, 2026, not peer reviewed. No human expert has verified the proof yet.

**[Read the paper (PDF)](preprint.pdf)** · [the same words in Markdown](preprint.md) · [report an error](https://github.com/grok-Ramage/Explicit-Certified-Error-Bound-for-the-WKB-Barrier-Phase/issues)

## Summary

We prove an explicit error bound for the phase of a wave at the barrier of a throat-shaped surface of revolution. It covers waves that tunnel through the barrier and waves that pass above it; all certified cases are tunnelling cases. The bound compares an exact phase, defined with a loop in the complex plane, with its three-term WKB value, and is computed from that loop. On two surfaces, at depth δ = 0, one certified check covers every real m from 20 or 40 up, with an error of at most C/m⁵. Nine single cases are certified by two separately written interval-arithmetic programs, and 377 further settings gave no counterexample. No human expert has verified the proof yet, and we invite attempts to break it.

One setting that meets H1 to H6 with a true error above the bound would disprove the theorem.

The paper tells how this work began. Nothing here depends on the author's separate hypothesis, and nothing here is evidence for it.

## Run every check

You need Python 3. We used version 3.13.

```
git clone https://github.com/grok-Ramage/Explicit-Certified-Error-Bound-for-the-WKB-Barrier-Phase.git
cd Explicit-Certified-Error-Bound-for-the-WKB-Barrier-Phase
pip install -r requirements.txt
python check_all.py
```

This first compares the fingerprint of every file with `MANIFEST.sha256`. Then it runs all 25 checks again and compares their output with the stored output. On two processor cores the check of the 377 search settings takes about 6 minutes, and the other 24 together take about 16. `python check_all.py --list` prints the names of the checks, and `--only TEXT` runs only those with TEXT in the name.

## Where the numbers in the paper come from

| In the paper | File |
| --- | --- |
| The constants C for every m | `certify_all_m_output.txt` |
| Nine cases: I₀ + I₂ + I₄ and the certified bound | `certify_output_v2.txt` |
| Nine cases: the true error, by two codes | `verify_output_v3.txt` and `review/SQ1_part_b_output.txt` |
| The second interval program on the nine cases | `check_second_output.txt` |
| 14 settings of (c, m), and four of the nine true errors | `review/SQ2_part_f1_unscaled_out.txt` |
| The other five of the nine true errors | `test_all_m_output.txt` |
| Search for a counterexample, rows 1 and 2 | `review/SQ1_part_c_output.txt` |
| Search for a counterexample, row 3 | `part_c_recheck.csv`, the 60 rows with "near delta=0" |
| All 377 settings again, the seven inaccurate stored errors, and the four other loops | `recheck_search_output.txt` |
| 12 settings with negative δ | `check_negative_depth_output.txt` |
| The reviewer's six of these 12 | `review/SQ2_part_e4_out.txt` and `review/SQ2_part_e5_out.txt` |
| 3,493 loops for H6 | `review/SQ1_h6_output.txt`, the sum of all `h123_pass` |
| Copies with planted mistakes | `review/SQ2_part_f1_planted_out.txt` |
| m = 30 and 55, m = 33 and 59 | Not stored. They follow from the bound, C and the phase |
| 14 and 18 seconds | Measured once and not stored |

Two names differ between the paper and the scripts. The loop numbers a₀, a₁, a₂ are called `p0`, `p1`, `p2` in every script. Y₀ to Y₄ of Step 7 are called `p0` to `p4` inside `certify_all_m.py`.

## The files

- **The certificates:** `certify_bound_v2.py` for single cases and `certify_all_m.py` for every m, each with its output.
- **High-precision checks, not certified:** `verify_bound_v3.py`, `check_negative_depth.py` and `recheck_search.py`, each with its output.
- **Tests of the certificates:** `test_all_m.py`, `refusal_tests_v2.py` and `check_second_program.py`, each with its output.
- **Not used in the paper:** `check_b5_curve_v2.py` and `check_h6_curve.py` study when H6 follows from H1 to H4.
- **Older versions,** kept because the review refers to them: `certify_bound.py`, `check_b5_curve.py`, `verify_bound_v2.py` and their outputs.
- **Tools:** `check_all.py` runs all checks, `MANIFEST.sha256` lists the fingerprint of every other file, and `requirements.txt` lists the packages. `CITATION.cff` tells GitHub how to cite this work, and `.gitattributes` keeps Git from changing line ends.
- **`review/`:** the statements that the reviewer was given, its reports, programs and outputs, the reports of the final read and of the checks after it, and `review/CHANGES.md`, which lists every change of the text since then. Half of the reviewer's programs name folders on its own machine and need a changed path before they run.

## Who did what

- **Thomas J. Ramage**, the author, asked the question that started the work, set the task, directed the work and arranged the review.
- **Claude (Anthropic)** wrote the theorem, the proof in Steps 1–4 and 7, the short form of Step 6, the certifying scripts and the text.
- **Grok (xAI)** reviewed the proof and found gaps in it. It supplied the argument in Step 5, the condition H6, the first proof of the sign and the tunnelling case after Step 7. It also ran the two searches with δ ≥ 14 and wrote its own interval program.
- **Two final readers,** a new session of Grok and one of Claude (Claude Sonnet 5.6), read the whole paper, derived the proof again, ran all checks and asked for changes in the text, which were made.

The section "How this was made and checked" of the paper has the details, and [`review/`](review) has every report.

## License and credit

- **The text,** which is the paper, the reports, the stored outputs and everything else that is not a script, is under [CC BY 4.0](LICENSE-CC-BY).
- **The scripts,** which are all files that end in `.py`, are under the [MIT License](LICENSE-MIT).

Anyone may use both with this credit:

> Thomas J. Ramage, with the AI systems Claude (Anthropic) and Grok (xAI): An explicit, certified error bound for the WKB barrier phase, 2026. https://github.com/grok-Ramage/Explicit-Certified-Error-Bound-for-the-WKB-Barrier-Phase

CC BY 4.0 also asks you to link the license and to say if you changed something.
