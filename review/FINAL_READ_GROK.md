# Final Read Report — Grok Bot

## 1. Verdict

**CHANGES NEEDED** — the results, proof, certifying scripts, and numerical checks all stand, but four minor wording items in `preprint.md` should be changed before publication.

---

## 2. Problems

1. **[WORDING — "How this was made and checked"]**
   - **Quoted sentence:** "In a second session on 22 December it wrote its own interval program, then read our script line by line and tried 15 times to make it certify something false. That succeeded once, for a negative δ, which the theorem did not cover at that time."
   - **Why it should change:** According to `review/SQ2_REPORT_CD.md` (Section 3, C2), the 15 tests in `SQ2_part_c_attacks.py` included valid settings-tampering checks (`ORD = 4`, `N0 = 4` on a valid case) and the script accepted **two** out-of-domain parameter inputs (`delta = -10` and `m = -80`), not just one. Moreover, the mathematical bound still held at `delta = -10` (and `SQ2_REPORT_CD.md` explicitly concluded "No false certification was achieved").
   - **Exact replacement text:** "In a second session on 22 December it wrote its own interval program, then read our script line by line and ran 15 adversarial tests on it. The script certified no false bound, but it accepted two out-of-domain inputs (`m = -80` and `delta = -10`, the latter outside the `delta >= 0` range that the theorem covered at that time)."

2. **[WORDING — "Result → Hypotheses", H4]**
   - **Quoted sentence:** "- **H4.** h changes sign at exactly four points p₁, p₂, p₃, p₄, one in each open quadrant, in that order. Elsewhere it has at most isolated zeros."
   - **Why it should change:** "one in each open quadrant, in that order" does not state that `p₁` lies in the first open quadrant (and `p₂, p₃, p₄` in the second, third, and fourth). Step 6 relies on `x₊` lying on `Γ₄` (between `p₄` and `p₁`) to deduce `σ₄ = -1` and `σ₁ = +1`; a reader who numbered `p₁` in another quadrant would obtain the opposite sign for `σ₁`.
   - **Exact replacement text:** "- **H4.** h changes sign at exactly four points p₁, p₂, p₃, p₄, lying in the first, second, third and fourth open quadrants, in that order. Elsewhere it has at most isolated zeros."

3. **[WORDING — "Limits", bullet "Loose"]**
   - **Quoted sentence:** "At δ = 0 it falls below the phase itself only from about m = 30 for c = 0.5 and from about m = 55 for c = 1."
   - **Why it should change:** At `δ = 0`, the phase `Θ_Γ` is negative (for example, `I₀ + I₂ + I₄ ≈ -0.01448` at `c = 0.5, m = 30` and `-0.008659` at `c = 1, m = 55`). A positive error bound cannot fall below a negative phase; it falls below the magnitude `|Θ_Γ|`.
   - **Exact replacement text:** "At δ = 0 it falls below the magnitude |Θ_Γ| of the phase only from about m = 30 for c = 0.5 and from about m = 55 for c = 1."

4. **[WORDING — "Evidence → Search for a counterexample"]**
   - **Quoted sentence:** "The bound also held in 12 settings with negative δ, from −0.5 to −250, where it was 293 to 1,669 times the true error."
   - **Why it should change:** In `check_negative_depth_output.txt`, the smallest ratio is `293.8` (at `c = 1, m = 80, δ = -1`) and the largest is `1669.0`. Truncating `293.8` to `293` is inconsistent with nearest-integer rounding used elsewhere in the paper (for example, `475.51` rounded to `476` in "The check for every m").
   - **Exact replacement text:** "The bound also held in 12 settings with negative δ, from −0.5 to −250, where it was 293.8 to 1,669 times the true error."

---

## 3. Optional suggestions

1. In "Evidence → The check for every m", change *"at 14 values of m from 20 to 5,000"* to *"at 14 settings of (c, m) with m from 20 to 5,000"* (since `m = 40` is tested for both `c = 0.5` and `c = 1`, giving 13 distinct values of `m` across 14 pairs).
2. In "Result → Hypotheses" or "The phase", add one clause noting that because `g²` and `r` are entire and non-vanishing on and inside the simple closed loop `Γ` (H1), `g` and `Q` are analytic and single-valued on and inside `Γ`, which is why the Argument Principle applies directly to the winding numbers of `r`, `g²`, and `Q`.
3. In `certify_all_m.py` (line 136), format the final `RESULT` constant directly from the upward-rounded string returned by `decimal()` rather than converting the `Fraction` through `'%.5g'` (harmless for the 5-significant-digit rationals printed here, but avoids an unnecessary float conversion).

---

## 4. What you checked

### Part A — The proof

Every step of the written proof in `preprint.md` was re-derived independently from the definitions:

- **Step 1 (comparison functions): right.** Differentiating `φ_σ = E^(-1/2) exp(σ∫E ds)` gives `φ_σ''/φ_σ = E² - E''/(2E) + 3(E')²/(4E²) = Q + ρ` for both `σ = ±1`, with `φ_+ φ_- = 1/E` and `W(φ_+, φ_-) = -2`.
- **Step 2 (the arc lemma): right.** Variation of constants for `v'' - (Q + ρ)v = -ρv` with `v(p) = φ_+(p)`, `v'(p) = φ_+'(p)` yields `η(s) = -∫_p^s (ρ/(2E))(1 - exp(-2∫_t^s E))(1 + η) dt`. Monotonicity of `Re∫E ds` bounds `|1 - exp(-2∫_t^s E)| <= 2`, Gronwall's inequality yields `|1 + η(t)| <= exp(J(t))`, and taking the Wronskian with `φ_-` at `q` eliminates the `φ_-` term, giving `W(v, φ_-)(q) = -2(1 + d)` with `|d| <= (exp(J) - 1)/2`.
- **Step 3 (the four Wronskians): right.** Applying Step 2 to `σ_j E` leaves `ρ` and `J_j` invariant and rescales `E^(-1/2)` by a unit-modulus constant. Matching `w_{j+1}` to the decaying solution at `p_{j+1}` (up to `±exp(σ_j ∫_{Γ_j} E ds)`, absorbing any branch sign of `E^(-1/2)`) yields `|W_{j,j+1}| = 2 |exp(σ_j ∫_{Γ_j} E ds)| |1 + d_j|`. H5 (`J_j < ln 3`) gives `|d_j| < 1`, so all four Wronskians are nonzero and `Θ_Γ` is finite.
- **Step 4 (the cross-ratio): right.** Alternating signs `σ_1 = -σ_2 = σ_3 = -σ_4` combine the four arc integrals into `σ_1 Re∮_Γ E ds`, and `|ln|1 + d|| <= -ln(1 - |d|)` holds for all `|d| < 1` since `ln(1 + x) + ln(1 - x) = ln(1 - x²) <= 0`.
- **Step 5 (two symmetries of E): right.** By H1 and `g(0) = 1`, `g` is even and satisfies `g(z̄) = conj(g(z))`. By H2, `Δ_Γ arg Q = 4π`, so evenness of `Q` gives `Δ arg Q = 2π` per half-loop and `y₀(-z) = -y₀(z)`. Since `d/ds` exchanges odd and even functions, induction gives `y_k(-z) = -y_k(z)` for all `k >= 0`, hence `E(-z) = -E(z)`. Conjugation `f*(z) = conj(f(z̄))` commutes with `d/ds` and satisfies `y₀* = κ y₀` (`κ = ±1`), propagating to `y₂* = κ y₂`, `y₄* = κ y₄`, `E* = κ E`. With `z(-t) = conj(z(t))`, `h(-t) = -κ h(t)`; if `κ = +1`, isolated zeros of `h` (H4) would force a sign change at `x₊`, contradicting H4. Thus `κ = -1` and `E(z̄) = -conj(E(z))`.
- **Step 6 (the sign): right.** Step 5 makes `y₀(x₊)` purely imaginary and H2 gives `Q(x₊) != 0`, so `Q(x₊) < 0` and the branch `y₀(x₊) = i sqrt(|Q(x₊)|)` exists. On the real axis `g² >= 1` and `g(0) = 1`, so `g(x₊) > 0`. Crossing `x₊ ∈ Γ₄` vertically upwards gives `h(0) = -(E/y₀) sqrt(|Q|) g |dz/dt| < 0` by H6, so `σ₄ = -1` and `σ₁ = +1`. Conjugating `∮_Γ E ds` under `z -> z̄` reverses `Γ` and negates `E`, so `∮_Γ E ds` is real and `(1/2) σ₁ Re∮_Γ E ds = I₀ + I₂ + I₄`.
- **Step 7 (one bound for every m): right.** With `ε = 1/m²`, `Q = m² P`, `y_k = m^(1-k) Y_k`, `E = m F`, `F = Y₀(1 + ε u)`, and `(Y₂/Y₀)' = -2 Y₃`, direct substitution gives `F'/F = -2 Y₁ + ε b`, exact cancellation of the `O(1)` and `O(ε)` terms in `ρ`, and `ρ = ε² R` identically, so `|ρ/E||ds| = m^(-5)|R/F||ds|`. Items 1–5 (homotopy invariance of winding numbers and signs in `ε`, direct `P(x₊) < 0` fixing `κ = -1` without H4, inclusion of the full sign-change run in both neighboring arcs, and convexity of `f(x) = -ln(1 - (e^x - 1)/2)` with `f''(x) = 3 e^x / (3 - e^x)² > 0` and `f(0) = 0`) are all rigorous.
- **"What I₀ is": right.** `Q(0) = δ + c`. For `δ > -c`, H2 forces simple real zeros `±x₀ ∈ (-x₊, x₊)`, analytic continuation of `y₀` from `x₊` gives `-sqrt(Q)` above `(-x₀, x₀)` and `+sqrt(Q)` below it, and shrinking `Γ` yields `I₀ = ∫_{-x₀}^{x₀} sqrt(Q) ds > 0`. For `δ = -c`, `0` is a double zero and `y₀` is analytic inside `Γ`, so `I₀ = 0`. For `δ < -c`, Step 5 gives `y₀(iy₊) ∈ R \ {0}` so `Q(iy₊) > 0`, yielding simple imaginary zeros `±iy*` with `0 < y* < y₊`, `y₀ = ±i sqrt(|Q|)` to the right/left of `[-iy*, iy*]`, `g(iy) > 0`, and `I₀ = -∫_{-y*}^{y*} sqrt(|Q(iy)|) g(iy) dy < 0`.
- **"What the phase means": right.** With `w₁ = α u_e + β u_o` and `W(u_e, u_o) = 1`, the symmetries of Step 5 give coefficients `(conj(α), -conj(β))`, `(α, -β)`, `(conj(α), conj(β))` for `w₂, w₃, w₄` up to nonzero constants, yielding `W_{12} W_{34} / (W_{23} W_{41}) = -4 (Re(α conj(β)))² / (4 (Im(α conj(β)))²) = -cot²(arg(α conj(β)))` and `Θ_Γ = -ln|tan arg(α conj(β))|`.

### Part B — The scripts

Read `certify_bound_v2.py` (140 lines) and `certify_all_m.py` (136 lines) line by line:

- Verified exact decimal parsing, domain checks (`c, β, m > 0`, `δ >= 0` in `certify_bound_v2.py`; `c, β > 0`, `0 < m_lo <= m_hi` in `certify_all_m.py`), derivatives `dph`, `rz`, `rzz`, `Q`, `W`, `V`, WKB recursion, Taylor-shift synthetic division in `subs()`, componentwise Lagrange remainder on rectangular `acb` boxes, argument-change enclosure on convex zero-free boxes, endpoint branch matching, winding-number check `(2, 0, 0)` with `rad < 0.1`, H4 sign-change run check, H5/H6 checks, `spread()` / `in_t()` in `certify_all_m.py`, and upward rounding in `decimal()`.
- Verified in `python-flint 0.9.0` that `acb_series.derivative()` reduces `.prec` by 1 on each call (`22 -> 21 -> 20`), so `M = ORD + 8 = 22` preserves exact Taylor coefficients through index `ORD = 14` (verified `min(F.prec, H.prec) > 14`).
- Wrote an independent 50-digit `mpmath` implementation (`/workspace/isolated-review/grok_verify.py`) from the raw definitions in `preprint.md`, computing `S = I₀ + I₂ + I₄`, `J₁, J₂`, `B`, and `Θ_Γ = -ln|tan arg(α conj(β))|` via Taylor-series ODE integration of `u_e, u_o` from `z = 0` to `p₁`:
  - `c=0.5, m=20, δ=0`: `S = -0.0211833676344`, `J₁ = 0.2015242486`, `J₂ = 0.002509822582`, `B = 0.1196275538` (certified `<= 0.119678`), `|Θ_Γ - S| = 2.58339e-4`, ratio `463.065`, `|W - 1| = 6.76e-34`.
  - `c=0.5, m=80, δ=152.8`: `S = 3.05227393282`, `B = 3.186593381e-5` (certified `<= 3.19392e-5`), `|Θ_Γ - S| = 1.42458e-7`, ratio `223.686`, `|W - 1| = 1.73e-24`.
  - `c=1, m=40, δ=0`: `S = -0.0116685469405`, `B = 0.04384996866` (certified `<= 0.0438678`), `|Θ_Γ - S| = 1.1295e-4`, ratio `388.223`, `|W - 1| = 6.18e-29`.
  - `c=1, m=80, δ=216.1`: `S = 3.06999179814`, `B = 0.0004394986161` (certified `<= 0.000440181`), `|Θ_Γ - S| = 9.44034e-7`, ratio `465.554`, `|W - 1| = 1.68e-23`.
  - `c=0.5, m=1000, δ=0`: `m⁵ J₁ = 6.3131588e5`, `m⁵ J₂ = 4.3308695e3`, `m⁵ B = 3.1782337e5` (below both certified constants `3.9688e5` and `5.2099e5`).
  - `c=1, m=1000, δ=0`: `m⁵ J₁ = 8.0239481e6`, `m⁵ J₂ = 3.7629647e3`, `m⁵ B = 4.0138556e6` (below both certified constants `4.6408e6` and `5.621e6`).

### Part C — The numbers

- Ran `python check_all.py` on 8 processor cores: **`PASS fingerprints: 91 of 91 files unchanged`**, **`24 checks on 8 cores in 6.4 minutes (27.1 minutes of computing)`**, **`ALL CHECKS PASSED`**.
- Cross-checked every table entry, count, ratio, and all 16 SHA-256 hashes in `preprint.md` against their sources in Section 4 of `START_HERE.md`:
  - `certify_all_m_output.txt`: `5.2099e5` → `5.21 × 10⁵`, `3.9688e5` → `3.97 × 10⁵`, `5.621e6` → `5.63 × 10⁶`, `4.6408e6` → `4.65 × 10⁶` (all rounded up).
  - Single-core run times of `certify_all_m.py` measured on this machine: `11.3 s` (`c=0.5, m >= 20`) and `14.7 s` (`c=1, m >= 40`).
  - Nine single cases: all 9 `I₀ + I₂ + I₄`, upward-rounded certified bounds, and true errors match `certify_output_v2.txt`, `verify_output_v3.txt`, and `review/SQ1_part_b_output.txt` (all 9 printed 12-digit true errors agree with relative difference `0.000e+00`, well within 3 parts in `10¹¹`). `check_second_output.txt` confirms 9 of 9 certified with overlapping `S` ranges.
  - Nine true errors for the every-`m` check: 5 in `test_all_m_output.txt` (ratios `298, 300, 313, 382, 409`) and 4 in `review/SQ2_part_f1_unscaled_out.txt` (ratios `305.48, 308.49, 396.78, 475.51`), giving range `298 to 476`.
  - Counterexample search: `310` of `6,592` tried (smallest ratio `146.45`), `7` active minimization endpoints (smallest ratio `95.84`), `60` rows in `part_c_recheck.csv` with `"near delta=0"` (`42` with `delta = 0`, smallest ratio `220.008`).
  - Negative depth: `12` settings in `check_negative_depth_output.txt` (`δ` from `-0.5` to `-250`, ratios `293.8` to `1669.0`; 6 confirmed in `SQ2_part_e4_out.txt` and `SQ2_part_e5_out.txt`).
  - H6 search: sum of `h123_pass` in `review/SQ1_h6_output.txt` is `602 + 565 + 605 + 353 + 530 + 166 + 179 + 154 + 165 + 174 = 3,493`, with `0` passing H4.
  - Crossover where `B < |S|` at `δ = 0` (computed in `grok_verify.py`): for `c = 0.5`, `B/|S| = 1.0364` at `m = 29` and `0.90015` at `m = 30`; for `c = 1`, `B/|S| = 1.0082` at `m = 54` and `0.93394` at `m = 55`.
  - All 16 SHA-256 hashes in the Files table match the files in the archive.

### Part D — Try to break it

- **Script-refusal attacks** (`/workspace/isolated-review/part_d_attack_fast.py` and `part_d_clean2.py`):
  - `certify_bound_v2.py` rejected every invalid/malformed input tested: `delta = -10`, `delta = -0.5`, `m = 0`, `c = -0.5`, `'5e-1'`, `'nan'`, `'inf'` (all raised `ValueError`), H1/H2 failure `(p0=0.3, p1=0.3)` (windings `[-2, 6, 2]`), tiny loop `p0=-4` (H6), wiggly loop `(-0.85, 0.30, 0.45)` (H4), and `m = 0.5` (H6). `delta = -0.0` (= 0) was rightly certified.
  - `certify_all_m.py` rejected `m_lo > m_hi`, `m_lo = 0`, `m_lo = -10` (all raised `ValueError`), and `c = 0.5, m ∈ [14, 15]` (`NOT PROVED: H5 not proved: J1 <= 1.54525`). On the point range `m_lo = m_hi = 40` (`c = 0.5`), it proved `C = 3.1627e5` (`B <= 0.00308857`, consistent with `certify_bound_v2.py`'s `0.00306235`).
- **Theorem stress tests** (independent 35-digit `mpmath` evaluator + exact ODE solver):
  - Coalescing turning points (`c=0.5, m=40`, `δ = -0.499999, -0.5, -0.500001`): all 3 HELD (`err = 9.833e-6`, `B = 0.003119`, ratio `317.2`, `|W - 1| = 1.4e-19`).
  - Deep negative depth (`c=0.5, m=80, δ = -400`): HELD (`err = 2.141e-6`, `B = 0.007188`, ratio `3357.2`, `|W - 1| = 6.3e-15`).
  - Near the H5 threshold `ln 3 ≈ 1.0986` (`c=0.5, m=15, δ=0`): `J₁ = 1.0024`, HELD (`err = 9.538e-4`, `B = 1.992`, ratio `2088.1`, `|W - 1| = 1.5e-24`).
  - Small `m` on `c = 1, δ = 0`: `m = 28` HELD (`J₁ = 0.60861`, ratio `940.68`) and `m = 30` HELD (`J₁ = 0.40713`, ratio `684.6`).
  - Large positive depth (`c=0.5, m=80, δ = 500`): HELD (`err = 3.202e-9`, `B = 2.157e-5`, ratio `6735.2`, `|W - 1| = 1.1e-15`).
  - Zero counterexamples and zero false certifications were found.

### Part E — The wording

Only after completing Parts A–D, read all six `review/*REPORT*.md` files and compared them against "How this was made and checked", then re-read `preprint.md` in full from title to the Files table. This surfaced the four `WORDING` items listed in Section 2 and the three optional suggestions in Section 3.

---

## 5. What you did not check

- The internal C implementation of `python-flint` / Arb (treated as a trusted library, as stated in the paper's Limits section).
- The external literature citations in "Related work" (since web searches and external sources are disallowed by Rule 1).
- Re-running the earlier reviewer's standalone scripts inside `review/` that hardcode paths from another machine, beyond `check_second_program.py` (which ran and passed inside `check_all.py`).
- Exhaustive global search over all possible surfaces, depths, and loop families beyond the targeted stress tests in Part D.
- `preprint.pdf` visual typesetting (audited `preprint.md`, which `START_HERE.md` states has the same words).

---

## 6. How you worked

- **Model:** Grok Bot
- **Software:** Python 3.13.5, `python-flint==0.9.0`, `mpmath==1.3.0` (in a clean virtual environment on Linux, 8 CPU cores)
- **Run times:**
  - `check_all.py` (all 24 checks on 8 cores): 6.4 minutes wall time (27.1 minutes total CPU time)
  - `grok_verify.py` (independent 50-digit `mpmath` verification + `m = 30, 55` crossover): 90.3 s
  - `part_d_clean2.py` (script-refusal attacks + Theorem stress tests): 110.3 s
  - Single-core `certify_all_m.py` timing checks: 11.3 s (`c = 0.5`), 14.7 s (`c = 1`)
  - Number/hash audit scripts (`check_all_numbers*.py`): < 2 s total
- **Isolation statement:** I used only the files inside the provided folder, standard Python libraries, the two packages in `requirements.txt` (`python-flint==0.9.0` and `mpmath==1.3.0`), and code that I wrote myself, and I used nothing else.
