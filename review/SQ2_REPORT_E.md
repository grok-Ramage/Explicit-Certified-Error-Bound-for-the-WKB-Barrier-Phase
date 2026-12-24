# SQ2 Part E — Independent Adversarial Review Report

## 1. Verdicts

- **Verdict (E1–E4):** **NOT BROKEN BY THESE TESTS**
- **Verdict (E5 — Proposed wider statement):** **NOT BROKEN BY THESE TESTS**

All `[v2]` changes in `certify_bound_v2.py` and `check_b5_curve_v2.py` are sound, introduce no new holes, and reproduce the committed numerical outputs identically (modulo wall-clock run times). Both newly constructed targeted failure loops (H4-only and H3-only) are rejected by `certify_bound_v2.py`. Both rewritten text items (**5.3** and **5.6(a)**) are **accepted**. Both issues flagged by the author in our earlier report (**E4.1** and **E4.2**) are confirmed as errors in `SQ2_REPORT_CD.md` and corrected below. The proposed E5 extension to all real $\delta$ with the branch $y_0(x_+) = i\sqrt{|Q(x_+)|}$ is mathematically sound, its proof is complete (with one minor wording note), and it holds across all five numerical tests with $\delta < -c$ and the double-zero boundary $\delta = -c$.

---

## 2. Problems First

No `FATAL` error or `FIXABLE GAP` was found in E1–E5. Three minor observations are recorded below:

1. **[WORDING / OBSERVATION — E1.4(b), `certify_bound_v2.py`]** When a loop passes directly through a zero $z_*$ of $E$ in the open first quadrant (failing H3 alone while H1, H2, and H6 pass), `certify_bound_v2.py` correctly rejects the loop (`ok = False`), but because $|\rho/E|$ blows up like $|t - t_*|^{-3}$ approaching $z_*$, the subdivision loop triggers `J too wide near t = 0.74933` (just before $t_* = 0.77099$) after 368.19 s rather than hitting an explicit `E contains 0` message at $t_*$. This is safe (no false certification is possible), though slow when a loop passes through or very close to a zero of $E$.
2. **[WORDING — E5 Proof]** In the E5 proof, *"By 4.2, $y_0$ is imaginary at $x_+$, so $Q(x_+) < 0$ and the branch exists"* implicitly uses $Q(x_+) \neq 0$ (from H2) for strict inequality, and *"$\sigma_4$ is the sign of $h = -(E/y_0)\sqrt{|Q|} g |dz/dt|$ at $x_+$, which is negative by H6"* implicitly uses $g(x_+) > 0$ (which holds for all real $\delta$ because $g^2(x) = 1 + (r'(x))^2 \ge 1$ on $\mathbb{R}$ and $g(0) = 1$).
3. **[CORRECTION TO OUR EARLIER REPORT — E4.1 & E4.2, `SQ2_REPORT_CD.md`]**
   - In `SQ2_REPORT_CD.md` Section D1, we quoted unprinted/erroneous digits `-0.97036...` and `-0.88021...` for the 5.4 maxima; the exact 6-decimal values are **`-0.970147`** and **`-0.880194`** (matching `SQ2_REPORT.md`).
   - In `SQ2_REPORT_CD.md` Problem 5, our parenthetical claim that Section 3's inequality still holds at `delta = -10` was **false** under SQ2 Section 2's definition of $I_0, I_2, I_4$ (the $I_0 > 0$ branch gives $I_0 + I_2 + I_4 = +0.201624369549$, whereas $\Theta_G = -0.201624713461$, so $|\Theta_G - (I_0+I_2+I_4)| = 0.403249 \gg B = 0.000107223$).

---

## 3. Item-by-Item Audit (E1 to E5)

### E1. `certify_bound_v2.py`

#### E1.1 SHA-256 and line-by-line diff (`SQ2_part_e_sha256.txt`, `SQ2_part_e1_diff.txt`)
- **SHA-256:** `515618bf498d2b1198ab79367443422f20022e791e68cb2099fbc18c623bebf4` — **exact match** to `SQ2_part_e.md`.
- **Line-by-line diff against `certify_bound.py`:** Besides docstring updates (filename, plain-decimal wording, and version-2 note) and adding `import re`, **only** the four places marked `[v2]` changed:
  1. Line 18 (`exact`): regex validation `re.fullmatch(r'[+-]?([0-9]+[.]?[0-9]*|[.][0-9]+)', s)`.
  2. Lines 28–29 (`Loop.__init__`): parameter domain assertion `q[0] > 0 and q[1] > 0 and q[2] > 0 and q[3] >= 0` on exact `fmpq` values.
  3. Lines 104–106 (`certify` at $a = 0$): explicit undecided-branch guard `if not ((rg > 0 or rg < 0) and (iy > 0 or iy < 0)): ... return out`.
  4. Line 125 (`certify`): `minE=min(P['minE'] for P in done)` replacing `key=lambda x: float(x)`.
  No formula or other line changed.

#### E1.2 Adversarial audit of each `[v2]` change (`SQ2_part_e1_tests.py`, `SQ2_part_e1_tests_out.txt`)
1. **`exact()` regex (line 18):** Tested 13 valid inputs (`'0'`, `'-0'`, `'+0'`, `'1'`, `'+1.5'`, `'-1.5'`, `'1.'`, `'.5'`, `'-.5'`, `'+.5'`, `'00.050'`, `0.5`, `80`) and 27 invalid inputs (`''`, `'.'`, `'+.'`, `'-.'`, `'--1'`, `'+-1'`, `'-+1'`, `'++1'`, `'1..0'`, `'1.2.3'`, `'1e-3'`, `'1E3'`, `' 1.0'`, `'1.0 '`, `'1.0\n'`, `'\n1.0'`, `'1_000'`, `'inf'`, `'nan'`, `'NaN'`, `'1/2'`, Arabic-Indic digit `'\u0661'`, `'1+2j'`, `1e-5`, `inf`, `nan`, `None`). All 13 valid inputs parsed to exact expected `fmpq` values; all 27 invalid inputs raised `ValueError`. Note that `[0-9]` rejects non-ASCII Unicode digits and `re.fullmatch` rejects trailing newlines. **Sound; no hole found.**
2. **Parameter domain validation (lines 28–29):** Verified that `c=0`, `c=-0.5`, `beta=0`, `beta=-1`, `m=0`, `m=-80`, `delta=-10`, and `delta=-1e-50` all raise `ValueError` via exact `fmpq` comparisons (no rounding), while `delta=0` (B1) is accepted. Matches SQ2 Section 2 (`c > 0, beta > 0, m > 0, delta >= 0`) exactly. **Sound; no hole found.**
3. **Branch undecided guard at $x_+$ (lines 104–106):** Verified that if `rg` or `iy` straddles 0 or is `NaN`, `(rg > 0 or rg < 0) and (iy > 0 or iy < 0)` evaluates to `False` and `certify` returns `ok=False, why='branch at x+ undecided'`. **Sound; no hole found.**
4. **Exact `min(P['minE'] for P in done)` (line 125):** Verified that `acb.abs_lower()` returns an exact `arb` (`rad() == 0`, `is_exact() == True`), and `NaN` cannot enter `done` because `acb('nan').contains(0)` is `True` (and `E1/E` raises `ValueError` when `E` is `NaN` or contains 0). For exact finite `arb` values, `<` is exact and order-independent. **Sound; no hole found.**

#### E1.3 Run on the nine cases (`SQ2_part_e1_run.txt`)
- Ran `certify_bound_v2.py` on all nine cases (45 output lines).
- Compared programmatically line by line against `certify_output.txt`: **every single number, enclosure, and piece count is identical** across all 9 cases. The only differences are the parenthesized wall-clock run times (e.g., case 1: `121.9 s` vs `140.6 s`; case 9: `9.0 s` vs `11.5 s`).

#### E1.4 Targeted H4-only and H3-only failure loops (`SQ2_part_e1_h3_h4.py`, `SQ2_part_e1_h3_verify.py`, `SQ2_part_e1_h3_h4_out.txt`)
- **H4-only failure:** `c=0.5, beta=1, m=80, delta=0, loop=(-0.85, 0.30, 0.45)`.
  - Independent fine sample ($N = 800$ on $[0, \pi/2]$): `min|E| = 21.1261 > 0` (H3 holds), `h(0) = -38.5844`, `h(pi/2) = +15.5301`, with **3 sign changes** of $h$ in $(0, \pi/2)$ (H4 fails).
  - `certify_bound_v2.py` output (42.06 s): `ok = False`, `wind = ['[2.00000 +/- 3e-10]', '[+/- 6.58e-44]', '[+/- 1.16e-44]']` (H1 & H2 pass), `R = [1.000239598 +/- 8.98e-11]` (H6 passes), and **`why = 'H4 not proved: signs of h do not change exactly once'`**.
- **H3-only failure:** On surface `c=0.5, beta=1, m=10, delta=0`, Newton's method located a zero of $E$ in the open first quadrant:
  - $z_* = 0.2578030333843849477937526 + 0.2504805527399342255264613\,i$ ($|E(z_*)| \le 7.43 \times 10^{-42}$, $|Q(z_*)| \approx 12.9975$, $|g^2(z_*)| \approx 1.07282$, $|r(z_*)| \approx 1.01212$, $R_* \approx 0.35944806$, $t_* \approx 0.77099287\text{ rad}$).
  - Loop passing directly through $z_*$: `p0 = -1.040469537844931813274, p1 = 0.6, p2 = 0` ($x_+ = 0.643734, y_+ = 0.193889$).
  - Independent rigorous 256-piece winding check (`SQ2_part_e1_h3_verify.py`): `wind(Q, g^2, r) = ['[2.00000 +/- 3e-10]', '[+/- 1.46e-45]', '[+/- 5.50e-46]']`, `min|Q| >= 4.718861`, `min|g^2| >= 0.956249`, `min|r| >= 0.980198` (H1 & H2 pass).
  - `certify_bound_v2.py` output (368.19 s): `ok = False`, `R = [1.019488935 +/- 3.73e-10]` (H6 passes), and **`why = 'J too wide near t = 0.74933'`** (correctly rejecting the loop just before $t_* = 0.77099$ where $|\rho/E| \sim |t - t_*|^{-3}$ blows up).

---

### E2. `check_b5_curve_v2.py`

#### E2.1 SHA-256, diff, and audit (`SQ2_part_e_sha256.txt`, `SQ2_part_e2_diff.txt`)
- **SHA-256:** `32be0e346bc4c2c342fd1d120cebef8ff248f325a7c072201b9fddbc9844909d` — **exact match** to `SQ2_part_e.md`.
- **Line-by-line diff against `check_b5_curve.py`:** Besides docstring updates, only the marked `[v2]` changes appear:
  1. Line 21: `def larger(x, y): return x if x >= y else y`, used at lines 82, 83, and 107 in place of `max(..., key=float)`. Verified in `SQ2_part_e1_tests.py` that `arb.upper()` returns an exact `arb` (`is_exact() == True`), and all arguments passed to `larger` are exact finite upper endpoints from `.upper()` (with `piece()` asserting that `r, g2, Q` do not contain 0, ruling out `NaN`/`inf`). **Sound.**
  2. Line 73: `assert x0 > 0 and x0 < X and ys > 0 and ys/2 < Y, 'x0 or the midpoint of C is outside the rectangle'`. Since $0 < x_0 < X \implies 0 < x_0/2 < X/2 < X$ and $0 < y_*$ with $y_*/2 < Y$, this rigorously guarantees that both $x_0$ and the midpoint $M = (x_0 + i y_*)/2$ lie strictly inside the verified zero-free rectangle $|\operatorname{Re} z| \le X$, $|\operatorname{Im} z| \le Y$. **Sound.**

#### E2.2 Run (`SQ2_part_e2_run.txt`)
- Ran `check_b5_curve_v2.py`: exit code 0, **100% byte-for-byte identical** to `check_b5_output.txt`.

---

### E3. Corrected Text

- **5.3 Criterion for H6 — ACCEPTED.**
  - Defining $\xi$ on the open upper half-disc $U$ around $x_0$ with $\operatorname{Re}\xi = 0$ on the real diameter segment $(x_0, x_0 + \rho)$ cleanly removes the non-integrable order-$9/2$ pole issue at $x_0$ and makes $\operatorname{Re}\xi$ independent of any loop $G$.
  - Note that $g^2(x) = 1 + (r'(x))^2 \ge 1 > 0$ on $\mathbb{R}$ and $r(x_0) \neq 0$ (since $Q(x_0) = 0$ rather than a pole), so a sufficiently small closed disc around $x_0$ containing no zero of $g^2$ or $r$ and no zero of $Q$ except $x_0$ always exists.
  - Taking $x_0$ simple is justified because a non-simple positive zero would give $\ge 4$ zeros inside any symmetric loop enclosing $\pm x_0$, violating H2; with $Q(0) = \delta + c > 0$, $Q < 0$ immediately right of $x_0$, so $y_0 = i\sqrt{|Q|}$ makes $E\,ds$ purely imaginary there.
  - Any continuous curve $C$ starting at $x_0$ and staying in $Q_1$ afterward enters $U$ immediately, so $\xi$ continues along $C$ from $U$. On $D = \operatorname{int}(G) \cap Q_1$ (simply connected and zero-free by 5.1, H1, H2, 4.3), $\xi$ is single-valued, has $\operatorname{Re}\xi = 0$ on $(x_0, x_+)$ and $\operatorname{Re}\xi = K = (I_0 + I_2 + I_4)/2$ on $(0, i y_+)$ (since $y_0 = -\sqrt{Q}$ above $[-x_0, x_0]$ and $+\sqrt{Q}$ below it gives $I_0 > 0$, and 4.2 gives equal quarter contributions). The first-exit point $P \in A$ and H4 monotonicity argument yield the contradiction if $E/y_0 < 0$ at $x_+$.

- **5.6(a) — ACCEPTED.**
  - Adding the explicit justification for $g(-z) = g(z)$ and $g(\bar{z}) = \overline{g(z)}$ (from $g^2$ symmetries, H1, and $g(0) = 1$) completes the step from the symmetries of $y_0, y_2, y_4, E$ (with $\kappa = -1$ proved directly from $Q(x_+) < 0$) to $h(t + \pi) = h(t)$, $h(-t) = h(t)$, and the same two symmetries for $|\rho/E|\,|ds/dt|$.

---

### E4. Two Points in Our Earlier Report (`SQ2_part_e4_checks.py`, `SQ2_part_e4_out.txt`)

#### E4.1 Recomputing the two 5.4 maxima
Recomputed in Arb at 200-bit precision:
- **5.4(a):** $w^* = \sqrt{(3 + 3\sqrt{67})/16} = 1.312346617599970945026 \pm 9.98 \times 10^{-24}$, giving
  $$f_a(w^*) = -0.9701469713942168458401 \pm 2.86 \times 10^{-23} \quad (\text{6 decimals: } \mathbf{-0.970147}).$$
- **5.4(b):** $X^* = \sqrt{(5 + \sqrt{2235})/144} = 0.6025166353990387083835 \pm 4.12 \times 10^{-23}$, giving
  $$f_b(X^*) = -0.8801937181178449259969 \pm 1.87 \times 10^{-23} \quad (\text{6 decimals: } \mathbf{-0.880194}).$$
- **Comparison:** These match `SQ2_REPORT.md` (`-0.9701469713942168`, `-0.8801937181178449`). The values `-0.97036...` and `-0.88021...` written in `SQ2_REPORT_CD.md` Section D1 were unprinted transcription errors on our part.

#### E4.2 Testing `delta = -10` on B1 against SQ2 Sections 2–4
Case: `c = 0.5, beta = 1, m = 80, delta = -10, loop = (-0.408, 0.472, -0.072)`.
- **Zeros of $Q$ inside $G$:** Since $Q(0) = \delta + c = -9.5 < 0$, the two zeros of $Q$ inside $G$ are **purely imaginary**, $\pm i y_0^*$ with $y_0^* = 0.0384641324242130802182644670638 \pm 4.32 \times 10^{-32}$ ($< y_+ = 0.3859683144$).
- **`certify_bound.py` v1 output (7.05 s):** `ok = True`, $S_{\text{v1}} = -0.20162436954920 \pm 8.11 \times 10^{-15}$, $B = 0.000107223176435083 \pm 3.93 \times 10^{-19}$, $\sigma_1 = +1$, $R(\text{H6}) = 1.00021007830685$.
- **WKB loop integrals (256- vs 512-point periodic quadrature, diff $\le 5.6 \times 10^{-21}$):**
  - On the branch $y_0(x_+) = +i\sqrt{|Q(x_+)|}$ (used by v1):
    - $I_0 = -0.1862506201515771501204 < 0$
    - $I_2 = -0.01539435106970837367651$
    - $I_4 = +2.060167208184737651093 \times 10^{-5}$
    - $I_0 + I_2 + I_4 = -0.2016243695492036764204$ (equals $S_{\text{v1}}$).
  - **Under SQ2 Section 2's definition** (*"the one branch of $y_0$ that makes $I_0 > 0$"*): the branch flips sign, giving
    - $I_0 = +0.1862506201515771501204$
    - $I_2 = +0.01539435106970837367651$
    - $I_4 = -2.060167208184737651093 \times 10^{-5}$
    - $(I_0 + I_2 + I_4)_{\text{Sec 2}} = +0.2016243695492036764204 = -S_{\text{v1}}$.
- **Exact $\Theta_G$ from exact ODE solutions of $v'' = Q v$:**
  - Run 1 (90 dps, 160 steps/arc, order 40, 4.21 s): $\Theta_G = -0.2016247134606654477481771412927349353346719794267471001$, $\max|\det\Phi - 1| \le 1.35 \times 10^{-42}$.
  - Run 2 (110 dps, 240 steps/arc, order 48, 12.33 s): $\Theta_G = -0.2016247134606654477481771412927349353346719831088175935$, $\max|\det\Phi - 1| \le 6.62 \times 10^{-63}$.
  - Agreement: $|\text{Run 1} - \text{Run 2}| = 3.6821 \times 10^{-45}$ (44 decimal places), $\sigma = [+1, -1, +1, -1]$.
- **Does SQ2 Section 3's inequality hold at `delta = -10`?**
  - **NO.** Under Section 2's $I_0 > 0$ branch, $|\Theta_G - (I_0 + I_2 + I_4)_{\text{Sec 2}}| = 0.4032490830 \gg B = 0.000107223$.
  - **Is $S_{\text{v1}}$ equal to Section 2's $I_0 + I_2 + I_4$?** **NO**; $S_{\text{v1}} = -(I_0 + I_2 + I_4)_{\text{Sec 2}}$. (Under the branch $y_0(x_+) = +i\sqrt{|Q(x_+)|}$, $|\Theta_G - S_{\text{v1}}| = 3.439114618 \times 10^{-7} \le B$.)
- **Where $\delta \ge 0$ is used in Section 4:** **Section 4.3 (Sign)** uses $\delta \ge 0$ (specifically $Q(0) = \delta + c > 0$) to conclude that the two zeros of $Q$ inside $G$ are real ($\pm x_0$) and that the branch $y_0(x_+) = +i\sqrt{|Q(x_+)|}$ gives $I_0 = \int_{-x_0}^{x_0}\sqrt{Q}\,ds > 0$. Sections 4.1 and 4.2 do **not** use $\delta \ge 0$.

---

### E5. Proposed Wider Statement (`SQ2_part_e5_tests.py`, `SQ2_part_e5_out.txt`)

#### Theoretical audit
- **Do 4.1 and 4.2 really hold for every real $\delta$?** **Yes.**
  - **4.1 (Core inequality):** Uses only $v'' = Q v$, the WKB approximation $E^{-1/2}\exp(\pm\int E\,ds)$, and Gronwall's inequality on each arc $G_j$ under H1–H5. Moreover, $\Theta_G$ and $(\sigma_1/2)\operatorname{Re}\oint_G E\,ds$ are both invariant under $y_0 \mapsto -y_0$. It never uses $\delta \ge 0$.
  - **4.2 (Symmetry):** Uses only $\delta \in \mathbb{R}$ (so $Q(\bar{z}) = \overline{Q(z)}$), H1 ($g$ single-valued with $g(-z) = g(z)$, $g(\bar{z}) = \overline{g(z)}$), H2 ($\Delta\arg Q = 4\pi \implies y_0(-z) = -y_0(z)$), and H4. Specifically, $\overline{y_0(\bar{z})} = \kappa y_0(z)$ for one $\kappa \in \{\pm 1\}$; if $\kappa = +1$, then $E(\bar{z}) = +\overline{E(z)}$ makes $h(-t) = -h(t)$ odd around $t = 0$, which (since $h$ has at most isolated zeros by H4) forces $h$ to change sign at $x_+$ on the real axis, contradicting H4's requirement that all four sign changes lie in the open quadrants. Hence $\kappa = -1$, so $y_0$ and $E$ are purely imaginary at $x_+$ (and since $Q(x_+) \neq 0$ by H2, $Q(x_+) < 0$). This never uses $\delta \ge 0$.
- **Is the proof complete?** **Yes** (modulo the minor wording note in Problem 2 above: explicitly citing H2 for $Q(x_+) \neq 0$ and $g^2(x) \ge 1, g(0) = 1$ for $g(x_+) > 0$). With $y_0(x_+) = +i\sqrt{|Q(x_+)|}$, $h(x_+) = -(E/y_0)(x_+)\sqrt{|Q(x_+)|}\,g(x_+)\,|dz/dt| < 0$ by H6; since $x_+ \in G_4$ (from $P_4$ to $P_1$), $\sigma_4 = -1$ and $\sigma_1 = +1$. By 4.2, $\oint_G E\,ds \in \mathbb{R}$, so $(\sigma_1/2)\operatorname{Re}\oint_G E\,ds = I_0 + I_2 + I_4$ on the E5 branch, and 4.1 gives $|\Theta_G - (I_0 + I_2 + I_4)| \le B$.
- **Remark check:** For $\delta > -c$, $Q(0) = \delta + c > 0$ and $Q(x_+) < 0$ force real zeros $\pm x_0 \in (-x_+, x_+)$, exhausting both zeros of H2; analytic continuation of $y_0(x_+) = i\sqrt{|Q(x_+)|}$ gives $I_0 = \int_{-x_0}^{x_0}\sqrt{Q}\,ds > 0$, so nothing changes for $\delta \ge 0$ (indeed for all $\delta > -c$). At the boundary $\delta = -c$, $Q(0) = 0$ is a double zero and $I_0 = 0$, where Section 2's $I_0 > 0$ rule breaks down while E5's rule still works cleanly.

#### Numerical tests (5 cases with $\delta < -c$ including E4.2, plus boundary $\delta = -c$)
All cases certified by `certify_bound.py` v1 (which uses the E5 branch $y_0(x_+) = +i\sqrt{|Q(x_+)|}$) and checked against two independent high-order Taylor ODE runs (80/90 dps vs 95/110 dps):

| Case | Parameters $(c,\beta,m,\delta)$ & loop | $Q$ zeros inside $G$ | $I_0$ (E5 branch) | $S = I_0+I_2+I_4$ | Exact $\Theta_G$ (Run 2) | $|\text{Run1}-\text{Run2}|$ | $|\Theta_G - S|$ | $B$ | Ratio | Holds? |
|---|---|---|---|---|---|---|---|---|---|---|
| E4.2 | $(0.5,1,80,-10)$, B1 | $\pm i\,0.038464$ | $-0.186251$ | $-0.201624369549$ | $-0.201624713461$ | $3.68\times 10^{-45}$ | $3.439\times 10^{-7}$ | $1.072\times 10^{-4}$ | $0.00321$ | **Yes** |
| E5-1 | $(0.5,1,80,-1)$, B1 | $\pm i\,0.008835$ | $-0.009813$ | $-0.025143087905$ | $-0.025143416404$ | $4.63\times 10^{-38}$ | $3.285\times 10^{-7}$ | $9.769\times 10^{-5}$ | $0.00336$ | **Yes** |
| E5-2 | $(0.5,1,80,-50)$, B1 | $\pm i\,0.087327$ | $-0.965769$ | $-0.981343840088$ | $-0.981344260481$ | $4.54\times 10^{-38}$ | $4.204\times 10^{-7}$ | $1.631\times 10^{-4}$ | $0.00258$ | **Yes** |
| E5-3 | $(0.5,1,40,-3)$, B1 | $\pm i\,0.039419$ | $-0.097917$ | $-0.128588815824$ | $-0.128599146860$ | $1.39\times 10^{-43}$ | $1.033\times 10^{-5}$ | $3.453\times 10^{-3}$ | $0.00299$ | **Yes** |
| E5-4 | $(0.3,1,40,-5)$, $(-0.35,0.45,-0.05)$ | $\pm i\,0.069644$ | $-0.237323$ | $-0.267156815537$ | $-0.267159957584$ | $1.53\times 10^{-47}$ | $3.142\times 10^{-6}$ | $4.843\times 10^{-3}$ | $0.00065$ | **Yes** |
| E5-5 | $(0.5,1,80,-0.5)$ ($\delta = -c$), B1 | double zero at $0$ | $0$ ($-1.4\times 10^{-24}$) | $-0.015327223162$ | $-0.015327550823$ | $4.63\times 10^{-38}$ | $3.277\times 10^{-7}$ | $9.718\times 10^{-5}$ | $0.00337$ | **Yes** |

- **E5 Verdict:** **NOT BROKEN BY THESE TESTS.** The claim is true, the proof is complete (up to the minor wording note above), and every tested case with $\delta < -c$ as well as the $\delta = -c$ double-zero boundary satisfies $|\Theta_G - (I_0 + I_2 + I_4)| \le B$ with large margin.

---

## 4. What I Did Not Check

- In E4.2 and E5, $\Theta_G$ was computed by two independent high-order Taylor ODE runs (agreeing to 37–47 decimal places with $\max|\det\Phi - 1| \le 6.6 \times 10^{-63}$ / $2.9 \times 10^{-48}$) rather than a fully interval-verified ODE solver.
- In E1.4(b), we did not test a loop passing through a zero of $E$ on the real axis (since that would also violate H6) or a loop passing within $10^{-6}$ of $z_*$ without hitting it.
- In E5, we did not test cases where the two zeros of $Q$ inside $G$ are non-axial (impossible under H2 + evenness + conjugation symmetry unless there are 4 zeros).
- All earlier Parts A–D files (`SQ2_REPORT.md`, `SQ2_REPORT_CD.md`, and earlier scripts/outputs) were left completely untouched.

---

## 5. Model, Software, Precision, and Run Times

- **Model:** Grok Bot
- **Software:** Python 3.13.5, `python-flint` 0.9.0 (Arb), `mpmath` 1.3.0
- **Precision & run times:**
  - `certify_bound_v2.py` (9 cases, 160-bit Arb): ~222.2 s total (case 1: 121.9 s; case 2: 16.3 s; case 3: 6.5 s; case 4: 4.8 s; case 5: 42.6 s; case 6: 9.8 s; case 7: 6.0 s; case 8: 6.3 s; case 9: 9.0 s)
  - `check_b5_curve_v2.py` (200-bit Arb): ~7.0 s
  - `SQ2_part_e1_tests.py`: < 1 s
  - `SQ2_part_e1_h3_h4.py`: H4-only 42.06 s; H3-only 368.19 s; `SQ2_part_e1_h3_verify.py` < 1 s
  - `SQ2_part_e4_checks.py`: v1 certify 7.05 s; ODE runs 4.21 s (90 dps) & 12.33 s (110 dps)
  - `SQ2_part_e5_tests.py` (5 cases, 80/95 dps ODE): ~110 s total

---

## 6. Independence and Honesty Statement

> I used only the SQ2 files provided for Parts A–E, standard libraries, and the code I ran in this review. I used no connector, drive, repository, saved memory, or material from other chats. Every number in this report was printed by code that I ran.

Signed: Independent Review Bot02 (Grok Bot).
