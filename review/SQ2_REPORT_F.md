# SQ2 Independent Adversarial Review — Part F Report

## 1. Verdicts

- **F1 (One bound for every $m$, `certify_all_m.py`):** **NOT BROKEN BY THESE TESTS**
- **F2 (Final wording of the wider statement):** **NOT BROKEN BY THESE TESTS**

---

## 2. Problems First

No `FATAL` errors and no `FIXABLE GAP` items were found in F1 (`certify_all_m.py` and F1(a)–F1(d)) or F2 (all five paragraphs accepted). Four minor `WORDING` / hygiene points are listed below, followed by two honest corrections to our own Part E report (F3):

1. **[WORDING — F1(b), `SQ2_part_f.md`]** The text states "where $M$ lies in every box that contains $f_n$ on the whole interval." Strictly, this requires the box to be **convex** (which holds for Arb rectangular boxes and is already noted in `certify_all_m.py` line 59: "boxes that are convex").
2. **[WORDING — F1(c), `SQ2_part_f.md`]** At $\epsilon = 0$ ($m = \infty$), $Q = m^2 P$ is undefined. Strictly, the homotopy/continuity argument applies to $P(z, \epsilon) = W(z) + \epsilon V(z)$ on $G \times [e_0, e_1]$ (including $\epsilon = 0$), and for every finite $m > 0$ in the range, $Q = m^2 P$ inherits the same winding number, sign at $x_+$, and branch matching because $m^2 > 0$.
3. **[WORDING — F1(d), `SQ2_part_f.md`]** F1(d) does not explicitly explain why the bound holds uniformly when the arc endpoints $P_j(m)$ move with $m$: `certify()` includes the entire sign-change run `z` of pieces in both neighboring arcs (`done[:z[-1]+1]` for $J_2$ and `done[z[0]:]` for $J_1$), so every $m$ in the range has its exact arcs contained in the summed pieces. Adding one sentence stating this makes F1(d) self-contained.
4. **[WORDING — `certify_all_m.py`, line 136]** The summary line prints `max(best[i])` using `'%.5g'`, which converts the exact 5-significant-digit `Fraction` (already rounded upward by `decimal()`) to `float` and formats with round-to-nearest. For exact 5-significant-digit rationals this is harmless, though printing the upward-rounded string from `decimal()` directly would avoid float conversion.
5. **[CORRECTION TO PART E REPORT — F3.1]** In `SQ2_REPORT_E.md`, we did not mention that the two "nearby loops" (`p0 + 0.15`, `p0 - 0.15`) at the end of `SQ2_part_e1_h3_h4.py` did not complete in `SQ2_part_e1_h3_h4_out.txt` (see Section 5.1 below).
6. **[CORRECTION TO PART E REPORT — F3.2]** In `SQ2_REPORT_E.md`, we called the `m = 10` loop passing through the zero $z_*$ of $E$ an "H3-only failure." In fact $h(t)$ has **4 sign changes** on $(0, \pi/2)$, so it also fails H4; moreover, no loop satisfying H1–H2 can fail H3 and still satisfy H5 (see Section 5.2 below).

---

## 3. F1 — Item-by-Item Audit

### F1.1 Derivation of F1(a) Scaling

Derived from scratch in `SQ2_part_f1_algebra.py` (raw output `SQ2_part_f1_algebra_out.txt`) using SymPy with $Q = m^2 P$, $\epsilon = 1/m^2$, $P = W + \epsilon V$, $p_0 = \sqrt{P}$, and the recursion $p_1 = -p_0'/(2 p_0)$, $p_2 = -(p_1' + p_1^2)/(2 p_0)$, $p_3 = -(p_2' + 2 p_1 p_2)/(2 p_0)$, $p_4 = -(p_3' + 2 p_1 p_3 + p_2^2)/(2 p_0)$:

- **Scaling of $y_k$:** $y_k - m^{1-k} p_k = 0$ identically for $k = 0, 1, 2, 3, 4$, so $E = y_0 + y_2 + y_4 = m (p_0 + \epsilon p_2 + \epsilon^2 p_4) = m F$.
- **Key identity:** $(p_2 / p_0)' + 2 p_3 = 0$ identically.
- **Exactness of $\rho = \epsilon^2 R$:** Substituting the four recursion identities for $p_0', p_1', p_2', p_3'$ into $\rho = (F^2 - p_0^2)/\epsilon - F''/(2F) + 3(F')^2/(4F^2)$ and comparing against $\epsilon^2 R$ with $x = p_4/p_0$, $u = p_2/p_0 + \epsilon x$ (so $1 + \epsilon u = F/p_0$ identically), $b_1 = (x' + 2 u p_3)/(1 + \epsilon u)$, $b = \epsilon b_1 - 2 p_3$, and $R = -b_1'/2 - p_1 b_1 + b^2/4 + 2 p_2 p_4 + \epsilon p_4^2$ gives:
  - `numerator(rho - eps^2 R) = 0` identically as a rational function.
  - Laurent/Taylor coefficients of $\rho$ around $\epsilon = 0$: $\epsilon^{-1}$ coeff $= 0$, $\epsilon^0$ coeff $= 0$, $\epsilon^1$ coeff $= 0$. No order-$1$ or order-$\epsilon$ terms are left over.
- **Regularity at $\epsilon = 0$:** The denominator of $R/F$ in terms of $p_0, \dots, p_4$ is $4 F^3 = 4(p_0 + \epsilon p_2 + \epsilon^2 p_4)^3$, while $p_1, \dots, p_4$ only divide by powers of $p_0 = \sqrt{P}$ (and $r, g^2$ via $W, V, D$). Thus nothing is singular at $\epsilon = 0$ whenever $r, g^2, P, F$ have no zeros on $G$. Hence $|\rho/E|\,|ds| = (\epsilon^2 |R|)/(m |F|)\,|ds| = m^{-5} |R/F|\,|ds|$ exactly.

### F1.2 Audit of F1(b), F1(c), and F1(d)

- **F1(b) Boxes:** Valid for complex-valued analytic $f$ of a real variable. For $k < n$, the $k$-th Taylor coefficient $f_k(t) = f^{(k)}(t)/k!$ has $j$-th Taylor coefficient $f_k^{(j)}(T)/j! = \binom{k+j}{k} f_{k+j}(T)$, and its order-$(n-k)$ integral remainder is
  $$\frac{1}{(n-k-1)!}\int_0^x (x-u)^{n-k-1} f_k^{(n-k)}(T+u)\,du = \binom{n}{k} \int_0^x (n-k)(x-u)^{n-k-1} f_n(T+u)\,du.$$
  Because $(n-k)(x-u)^{n-k-1}$ does not change sign between $0$ and $x$ and integrates to $x^{n-k}$, the remainder equals $\binom{n}{k} x^{n-k} M$ where $M$ lies in the closed convex hull of $f_n([T-d, T+d])$, hence in every convex box (such as an Arb `acb` rectangle) enclosing $f_n$ on $[T-d, T+d]$. Applying `spread` first in $\epsilon$ at the piece midpoint $T$ ($N = 6$) to every intermediate step of `Range.series`, and then in $t$ on the whole piece $B$ via `in_t`, is valid by induction over the operations. (Minor wording note #1 above: state convexity of the box.)
- **F1(c) Ends of the pieces:** Valid. Because `Range.wkb` (line 96) and `certify` (line 69 of `certify_bound_v2.py`) verify $0 \notin P(B, [e_0, e_1])$ on every piece $B$ covering $[0, \pi/2]$ (and by symmetry on all of $G$), $P(z, \epsilon) = W(z) + \epsilon V(z)$ is continuous and nonvanishing on $G \times [e_0, e_1]$, including at $\epsilon = 0$. Therefore:
  1. $\operatorname{wind}(P(\cdot, \epsilon), G)$ is a continuous integer-valued function of $\epsilon \in [e_0, e_1]$, hence constant; checking it at $\epsilon_{\text{mid}}$ suffices.
  2. $P(x_+, \epsilon)$ is real, continuous, and nonzero on $[e_0, e_1]$, so $P(x_+, \epsilon_{\text{mid}}) < 0$ implies $P(x_+, \epsilon) < 0$ for all $\epsilon \in [e_0, e_1]$ (and hence $Q(x_+) = m^2 P(x_+, \epsilon) < 0$ for all finite $m > 0$ in the range).
  3. On each piece $k$, `L.wkb(Sb, br_k)` checks $\operatorname{Re}(P(B_k, [e_0, e_1])/v_k) > 0$, giving a continuous branch $p_{0,k}(t, \epsilon)$ on $B_k \times [e_0, e_1]$. Thus the boundary sign ratio $p_{0,k}(t_k, \epsilon)/p_{0,k-1}(t_k, \epsilon) \in \{\pm 1\}$ and the initial sign at $x_+$ are continuous in $\epsilon$, hence constant on $[e_0, e_1]$.
  4. H6 ($E/y_0 = F/p_0 > 0$ at $x_+$) is checked at line 107 of `certify_bound_v2.py` using `L.surface(arb(0), M)` ($M = 22 \neq 1$), which uses the **full** $\epsilon$-interval `s.eps`, not just `s.ec`. (Minor wording note #2 above.)
- **F1(d) Constant and moving arc endpoints:** Valid.
  - *Moving arc endpoints:* Outside the contiguous sign-change run `z`, $h(t, m) = m \operatorname{Re}(F(t, \epsilon) g(t) z'(t))$ has strict constant sign uniformly for all $\epsilon \in [e_0, e_1]$ (negative before `z[0]`, positive after `z[-1]`), and inside `z`, $h'(t, m)$ has strict constant sign uniformly for all $\epsilon \in [e_0, e_1]$. Thus for every $m$ in the range, the unique zero $t_1(m) \in (0, \pi/2)$ lies inside the interval covered by `z`. Because `certify()` sums `J2` over `done[:z[-1]+1]` and `J1` over `done[z[0]:]`, and the integrand $|R/F|\,|ds| \ge 0$, including the entire run `z` in both arcs yields uniform upper bounds $K_1, K_2$ for every $m$ in the range regardless of how $t_1(m)$ moves within `z`. (Minor wording note #3 above.)
  - *Convexity:* For $f(x) = -\ln(1 - (e^x - 1)/2) = -\ln((3 - e^x)/2)$ on $[0, \ln 3)$, we have $f(0) = 0$, $f'(x) = e^x/(3 - e^x) > 0$, and $f''(x) = 3 e^x/(3 - e^x)^2 > 0$. By convexity, $f(qx) \le q f(x)$ for $0 \le q \le 1$. Setting $q = (m_{\text{lo}}/m)^5 \in (0, 1]$ gives $B(m) = f(J_1(m)) + f(J_2(m)) \le q(f(\hat{J}_1) + f(\hat{J}_2)) = C / m^5$ with $C = m_{\text{lo}}^5 (f(\hat{J}_1) + f(\hat{J}_2))$.
  - *Eight-range coverage:* `CUTS` uses `(20, 21, 23, 26, 30, 36, 46, 70, 'inf')` for $c = 0.5$ and `(40, 42, 45, 50, 57, 68, 90, 140, 'inf')` for $c = 1$, covering $[20, \infty)$ and $[40, \infty)$ contiguously with zero gaps.

### F1.3 Fingerprints and Line-by-Line Audit of `certify_all_m.py`

- **SHA-256 verification** (`SQ2_part_f_sha256.txt`):
  - `certify_all_m.py`: `4ac5d690a47a73234cf6dd3900c9cbc6b16f7aaf14add8989ab1ba2da2896e37` — **EXACT MATCH**.
  - `certify_all_m_output.txt`: `2c7fded0a939ac2bd9401ab558118357e9387730744ffe2dc3bcd0e0ddac5851` — **EXACT MATCH**.
- **Line-by-line audit (lines 1–137, read in full before running):**
  - Lines 26–29 (`OLD`/`NEW` patch to `certify_bound_v2.certify()`): replaces `if J.rad() > arb('0.02')*J.mid()+arb('1e-9')*w: raise Fail('J too wide')` with `if J.rad() > arb('0.02')*J.mid()+L.slack(Wm)*w: raise Fail('J too wide')`, guarded by `assert _src.count(OLD) == 1`. **Can this change affect more than the size of the bounds and the run time? No.** That line only controls whether a piece is subdivided (`Fail('J too wide')`); widening the tolerance can only produce looser upper bounds on `J1`, `J2`, `B` (or cause H5 to fail), and cannot weaken any interval enclosure or bypass any hypothesis check.
  - Lines 31–55 (`class T`): exact truncated power-series arithmetic (`+`, `-`, `*`, `/`, `root`, `derivative`) in $\epsilon$ over `acb_series` coefficients.
  - Lines 57–65 (`spread`, `in_t`): sound Taylor-shift tightening using `comb(k+j, k)` and `b[n]`, checking `assert len(m) >= n` and using `n = min(m.prec, b.prec)` for `acb_series`.
  - Lines 67–110 (`class Range(cb.Loop)`): enforces `c > 0`, `beta > 0`, `0 <= e0 <= e1`, `e1 > 0` (line 71); computes $W = -q(2+q)/r^2$ and $V$ directly; checks `r`, `g2`, `P`, `F` against containing `0`; checks `assert t0.contains(s.mid)` and `assert min(F.prec, H.prec) > cb.ORD`; returns `G = H*gz*s.scale` with `s.scale = arb(e1).sqrt()**5` enclosing $m_{\text{lo}}^{-5}$. Note that `t0.rad() < arb('1e-30')` (line 95) safely separates midpoint calls ($\text{rad} \sim 10^{-48}$) from whole-piece calls ($\text{rad} \ge 7.5 \times 10^{-7}$ at `DEPTH = 14`), and the H6 call at `t0 = arb(0)` (line 107 of `certify_bound_v2.py`) happens after `piece(0, b)` completes, so resetting `s.mid, s.log` does not corrupt piece state.
  - Lines 112–117 (`decimal`): exact rational upward/downward rounding to `n` significant digits from `x.upper()` / `x.lower()`.
  - Lines 118–137 (`CUTS`, `prove`, `__main__`): validates `0 < m_lo <= m_hi`, computes `m5 = 1/L.scale`, rounds `o['B']*m5`, `o['J1']*m5`, `o['J2']*m5` upward via `decimal()`. (Minor hygiene note #4 on `%.5g` at line 136.)

### F1.4 Independent Run of `certify_all_m.py`

- Ran `/workspace/SQ2_review/SQ2_venv/bin/python certify_all_m.py` (stdout saved to `SQ2_part_f1_run.txt`, stderr to `SQ2_part_f1_run_stderr.txt`).
- Wall-clock time: **37.99 s** on 8 CPU cores (individual job times 11.3 s–15.5 s).
- Byte-for-byte comparison via `cmp -s`: **EXACT MATCH** (`5889` bytes vs `5889` bytes).

### F1.5 Independent Unscaled Verification (Section 2 Definitions Only)

Implemented in `SQ2_part_f1_unscaled.py` (raw output `SQ2_part_f1_unscaled_out.txt`) using ONLY the unscaled SQ2 Section 2 definitions ($Q, y_0, \dots, y_4, E, \rho$) at 300–350 bits of precision with 8-point symmetric Gauss-Legendre quadrature (80 panels per half-arc, weights verified to 60+ digits). Tested **14 real values of $m$** across both surfaces, including **6 non-integers** (`20.5`, `24.7`, `1250.25`, `41.3`, `53.8`, `1500.5`) and **4 values above 1000** (`1250.25`, `5000`, `1500.5`, `4000`):

| $c$ | $m$ | Unscaled $m^5 J_1$ | 1-range $K_1$ | 8-range $K_1$ | Unscaled $m^5 J_2$ | 1-range $K_2$ | 8-range $K_2$ | OK |
|---|---|---|---|---|---|---|---|---|
| 0.5 | 20 | `6.448840e+05` | `8.3418e+05` | `6.6507e+05` | `8.031432e+03` | `1.0069e+04` | `8.2248e+03` | True |
| 0.5 | 20.5 | `6.398023e+05` | `8.3418e+05` | `6.6507e+05` | `7.806790e+03` | `1.0069e+04` | `8.2248e+03` | True |
| 0.5 | 24.7 | `6.203533e+05` | `8.3418e+05` | `6.5814e+05` | `6.474897e+03` | `1.0069e+04` | `7.2134e+03` | True |
| 0.5 | 40 | `6.184036e+05` | `8.3418e+05` | `6.4974e+05` | `4.933911e+03` | `1.0069e+04` | `5.4350e+03` | True |
| 0.5 | 100 | `6.285057e+05` | `8.3418e+05` | `6.5602e+05` | `4.401491e+03` | `1.0069e+04` | `4.7626e+03` | True |
| 0.5 | 1250.25 | `6.313266e+05` | `8.3418e+05` | `6.5602e+05` | `4.330632e+03` | `1.0069e+04` | `4.7626e+03` | True |
| 0.5 | 5000 | `6.313446e+05` | `8.3418e+05` | `6.5602e+05` | `4.330236e+03` | `1.0069e+04` | `4.7626e+03` | True |
| 1 | 40 | `8.425225e+06` | `1.0389e+07` | `8.6906e+06` | `4.375715e+03` | `5.3943e+03` | `4.4891e+03` | True |
| 1 | 41.3 | `8.350824e+06` | `1.0389e+07` | `8.6906e+06` | `4.315506e+03` | `5.3943e+03` | `4.4891e+03` | True |
| 1 | 53.8 | `8.049613e+06` | `1.0389e+07` | `8.4698e+06` | `4.002740e+03` | `5.3943e+03` | `4.2447e+03` | True |
| 1 | 80 | `7.978389e+06` | `1.0389e+07` | `8.4024e+06` | `3.838730e+03` | `5.3943e+03` | `4.0783e+03` | True |
| 1 | 200 | `8.010733e+06` | `1.0389e+07` | `8.2854e+06` | `3.771086e+03` | `5.3943e+03` | `3.9130e+03` | True |
| 1 | 1500.5 | `8.024281e+06` | `1.0389e+07` | `8.2854e+06` | `3.762792e+03` | `5.3943e+03` | `3.9130e+03` | True |
| 1 | 4000 | `8.024511e+06` | `1.0389e+07` | `8.2854e+06` | `3.762675e+03` | `5.3943e+03` | `3.9130e+03` | True |

**Exact ODE verification of $\Theta_G$ for 4 cases** (two independent high-order Taylor ODE runs per case, 100 dps vs 120 dps, agreeing to 47–51 decimal places):

| $c$ | $m$ | $|\text{Run 1} - \text{Run 2}|$ | $|\Theta_G - (I_0+I_2+I_4)|$ | $m^5 |\Theta_G - S|$ | 1-range $C$ | 8-range $C$ | OK |
|---|---|---|---|---|---|---|---|
| 0.5 | 20.5 | `3.87e-52` | `2.30532614109e-4` | `8.346448e+02` | `5.2099e+05` | `3.9688e+05` | True |
| 0.5 | 100 | `7.05e-50` | `1.08185744685e-7` | `1.081857e+03` | `5.2099e+05` | `3.3049e+05` | True |
| 1 | 41.3 | `7.41e-48` | `9.73400692029e-5` | `1.169612e+04` | `5.6210e+06` | `4.6408e+06` | True |
| 1 | 80 | `1.33e-47` | `4.17622437142e-6` | `1.368465e+04` | `5.6210e+06` | `4.2216e+06` | True |

No value exceeded either its 1-range or its 8-range certified bound.

### F1.6 Adversarial Attacks & Planted-Mistake Tests

Run in `SQ2_part_f1_attacks.py` (`SQ2_part_f1_attacks_out.txt`) and `SQ2_part_f1_planted_tests.py` (`SQ2_part_f1_planted_out.txt`):

- **Ranges where H5 fails (4 tests):**
  - `c=1, m in [20, inf)`: `NOT PROVED: H5 not proved: J1 <= 6019.79`
  - `c=1, m in [20, 25]`: `NOT PROVED: H5 not proved: J1 <= 5.38027`
  - `c=0.5, m in [10, inf)`: `NOT PROVED: h and h' both undecided near t = 1.34159`
  - `c=0.5, m in [10, 15]`: `NOT PROVED: H5 not proved: J1 <= 2.77427e+5`
- **Loops breaking H2, H4, or H6 (4 tests):**
  - Large circle `(0.5, 0, 0)` on `c=0.5, m in [20, inf)`: `NOT PROVED: H1/H2: windings [0, 6, 2]`
  - Tiny circle `(-3.0, 0, 0)` on `c=0.5, m in [20, inf)`: `NOT PROVED: leading term in denominator is not nonzero near t = 0.00000`
  - H4-only 3-sign-change loop `(-0.85, 0.30, 0.45)` on `c=0.5, m in [80, inf)`: `NOT PROVED: H4 not proved: signs of h do not change exactly once`
  - Tiny $m$ range `m in [0.5, 1]`: `NOT PROVED: leading term in denominator is not nonzero near t = 0.00000`
- **Extreme, degenerate, and invalid inputs (9 tests):**
  - Very wide range `m in [1, inf)`: `NOT PROVED`
  - Degenerate single-point range `m in [20, 20]` (`s.d = 0`): `PROVED` with `C = 3.8790e5` (consistent with `certify_bound_v2.py` giving `m^5 B = 3.8297e5`).
  - Invalid `m_lo=0`, `m_lo=-20`, `m_lo=40 > m_hi=20`, `c=-0.5`, `beta=0`, `m_hi='INF'`, `m_lo='1e2'`: all 7 raised `ValueError` immediately (`rc = 1`).
- **Planted mistakes on a temporary copy (4 tests):**
  - *Planted A* (wrong `OLD` patch string): immediately caught by `assert _src.count(OLD) == 1` (`AssertionError`, `rc = 1`).
  - *Planted B* (dropping `b*b/4` in `R`), *Planted C* (dropping the Taylor remainder in `spread()`), and *Planted D* (replacing `s.eps` by `s.ec` in `wkb()`): all three ran to completion with `PROVED` and silently produced unproved/wrong constants (`C = 3.9630e5`, `5.2941e5` in 77 pieces, `5.2080e5`). This is expected for a direct interval-arithmetic verifier without an internal symbolic cross-check, and confirms why the script's docstring conditions its claim on the correctness of the code and why independent checks (F1.1 and F1.5) are necessary.

### F1.7 Assessment of the Proposed Paper Sentence

Proposed sentence: *"At delta = 0, on each of these two surfaces, one certified check covers every real m from m0 up. It takes less than a minute, and no sweep over m is needed."*

- **Verdict: JUSTIFIED.** Standalone single-range runs via the 7-argument CLI (`SQ2_part_f1_attacks_out.txt`) took **11.1 s** (`c = 0.5, m >= 20`, 188 pieces) and **14.8 s** (`c = 1, m >= 40`, 239 pieces) on a single core — 26 s combined, well under a minute — and each genuinely covers every real $m \ge m_0$ in one pass with no sweep over $m$.

---

## 4. F2 — Final Wording of the Wider Statement (Paragraph by Paragraph)

- **Definition:** **accepted.** Unambiguously extends $\delta$ to all real numbers and fixes the branch of $y_0$ via $y_0(x_+) = i\sqrt{|Q(x_+)|}$.
- **Claim:** **accepted.**
- **Proof:** **accepted.** Every step is complete and rigorous: 4.1 and 4.2 hold for every real $\delta$; 4.2 and H2 give $Q(x_+) < 0$ so the branch exists; $g^2 = 1 + r_z^2 \ge 1$ on $\mathbb{R}$ with $g(0) = 1$ gives $g(x_+) > 0$; upward crossing at $x_+$ gives $dz/dt = i|dz/dt|$ and hence $h(x_+) = -(E/y_0)\sqrt{|Q|} g |dz/dt| < 0$ by H6, so $\sigma_4 = -1$ and $\sigma_1 = +1$; 4.2 gives $\oint_G E\,ds \in \mathbb{R}$, so $(\sigma_1/2)\operatorname{Re}\oint_G E\,ds = I_0 + I_2 + I_4$ and 4.1 yields the claim.
- **Remark: what $I_0$ is:** **accepted.** All three regimes ($\delta > -c$, $\delta = -c$, $\delta < -c$) are exact. For $\delta < -c$, verified numerically at $\delta = -10$ on B1 (`SQ2_part_f2_f3_checks.py`, `SQ2_part_f2_f3_out.txt`):
  - $y^* = 0.0384641324242130802182644670637568778902469683$
  - $-\int_{-y^*}^{y^*} \sqrt{|Q(iy)|}\,g(iy)\,dy = -0.186250620151577150120388005463266892060487241$
  - $\frac{1}{2}\oint_G y_0\,ds = -0.186250620151577150120388005463266892060487241$
  - Agreement: `4.41e-60`.
- **Proof of the last case:** **accepted.** Every step is justified: $Q(0) = \delta + c < 0$; 4.2 and H2 give $Q(i y_+) > 0$; $Q$ is real on $i\mathbb{R}$ so IVT gives $i y^*$ with $0 < y^* < y_+$, evenness gives $-i y^*$, and H2 allows no other zeros inside $G$; hence $Q < 0$ on $[0, x_+]$, continuing $y_0 = i\sqrt{|Q|}$ to the right side of $[-i y^*, i y^*]$, and oddness gives $y_0 = -i\sqrt{|Q|}$ on the left side; $g^2(iy) \in \mathbb{R} \setminus \{0\}$ with $g(0) = 1$ gives $g(iy) > 0$; shrinking $G$ counterclockwise onto $[-i y^*, i y^*]$ gives $y_0 g\,dz = -\sqrt{|Q|} g\,dy$ on both sides, so half the loop integral is $-\int_{-y^*}^{y^*} \sqrt{|Q(iy)|}\,g(iy)\,dy$.

---

## 5. F3 — Two Points on Our Part E Report

### F3.1 Missing "nearby loops" output in `SQ2_part_e1_h3_h4_out.txt`

In `SQ2_part_e1_h3_h4.py` (lines 118–125), after certifying the `m = 10` loop through $z_*$ (which took **368.19 s** on its own), the script printed the header `Nearby loops (verifying H1, H2, H4, H6 hold around z*):` and then started `certify()` on `p0 + 0.15` and `p0 - 0.15`. That run did not finish those two loops (it timed out / was terminated after printing the header), and the subsequent `Independent rigorous H1/H2 verification on the exact H3-only loop:` block was appended afterward to `SQ2_part_e1_h3_h4_out.txt`. Leaving the incomplete header in `SQ2_part_e1_h3_h4_out.txt` without noting in `SQ2_REPORT_E.md` that the two nearby loops were not completed was an oversight in our Part E report.

### F3.2 Sign changes of $h(t)$ on the Part E H3 loop, and whether H3 can fail while H5 holds

- **Sign changes on the Part E H3 loop** (`c=0.5, beta=1, m=10, delta=0, p0=-1.040469537844931813274, p1=0.6, p2=0`, tested in `SQ2_part_f2_f3_checks.py` on a 2000-point grid plus a 200-point zoom on `[0.76, 0.78]`):
  - $h(0) = -3.231742$, $h(\pi/2) = -13.093278$ (same sign at both ends!).
  - $h(t)$ has **4 sign changes** on $(0, \pi/2)$:
    1. $t \in [0.523075, 0.523861]$ ($- \to +$, $h' \approx +5.06$)
    2. $t \in [0.755553, 0.756338]$ ($+ \to -$, $h' \approx -0.59$)
    3. $t \in [0.770900, 0.771000]$ ($- \to +$, $h' \approx +0.68$, right at the zero $z_*$ of $E$)
    4. $t \in [1.336748, 1.337533]$ ($+ \to -$, $h' \approx -91.14$)
  - Therefore **it does NOT satisfy H4.** Calling it an "H3-only failure" in `SQ2_REPORT_E.md` was wrong; it fails H3, H4, and H5 simultaneously.
- **Can any loop fail H3 and still satisfy H5? No.**
  - *Proof:* Suppose $G$ satisfies H1 and H2 (so $Q, g, r$ are analytic and nonzero on $G$, and $ds = g(z)\,dz \neq 0$ along $G$), and suppose $E$ has a zero at $s_* \in G$ of finite multiplicity $k \ge 1$ (if $E \equiv 0$, $J_j$ is undefined). Then $E(s) = c_0 (s - s_*)^k (1 + O(s - s_*))$ with $c_0 \neq 0$, so $E'(s) = k c_0 (s - s_*)^{k-1}(1 + O(s - s_*))$ and $E''(s) = k(k-1) c_0 (s - s_*)^{k-2}(1 + O(s - s_*))$. Substituting into $\rho/E = E - E''/(2E^2) + 3(E')^2/(4E^3) - Q/E$ gives:
    $$-\frac{E''}{2E^2} + \frac{3(E')^2}{4E^3} = \frac{-2k(k-1) + 3k^2}{4 c_0 (s - s_*)^{k+2}}(1 + O(s - s_*)) = \frac{k(k+2)}{4 c_0 (s - s_*)^{k+2}}(1 + O(s - s_*)).$$
    Since $k \ge 1$, the coefficient $k(k+2)/4 \ge 3/4 > 0$ never vanishes, and the pole order $k + 2 \ge 3$ strictly dominates $-Q/E = O((s - s_*)^{-k})$ and $E = O((s - s_*)^k)$. Hence $|\rho(s)/E(s)|\,|ds| \sim \frac{k(k+2)}{4|c_0|}|s - s_*|^{-(k+2)}|ds|$ near $s_*$, which is non-integrable along $G$ since $k + 2 \ge 3 > 1$. Therefore whichever arc $G_j$ contains $s_*$ has $J_j = +\infty \not< \ln 3$, so H5 **must** fail. An "H3-only" failure that satisfies H5 is mathematically impossible.

---

## 6. F4 — What Still Stops You?

Across SQ2 Parts A through F (the written Section 5 revisions accepted in Parts D and E, `certify_bound_v2.py`, `check_b5_curve_v2.py`, `certify_all_m.py`, F1, and F2): **nothing** still stops me from agreeing with F1 or with F2, subject only to the standard qualification stated in the scripts themselves (correctness of Arb/`python-flint`, Python, and SQ2 Section 4 which was taken as already checked per Section 0) and the four minor wording/hygiene notes in Section 2.

---

## 7. What I Did Not Check

- SQ2 Section 4 (4.1–4.3) was taken as already checked per SQ2 Section 0 (though we verified in Part E that 4.1 and 4.2 do not use $\delta \ge 0$).
- We did not audit the C implementation of Arb / FLINT or `python-flint` itself.
- In F1.5, exact ODE verification of $\Theta_G$ was performed on 4 cases (with two independent high-order Taylor ODE runs agreeing to 47–51 decimal places) rather than all 14 values of $m$ or via a fully interval-verified ODE solver.
- We did not re-run the two nearby loops from `SQ2_part_e1_h3_h4.py` (per F3.1 instructions).

---

## 8. Model, Software, Precision, and Run Times

- **Model:** Grok Bot
- **Software:** Python 3.13.5, `python-flint` 0.9.0 (Arb), `sympy` 1.14.0, `mpmath` 1.3.0
- **Precision & run times:**
  - `SQ2_part_f1_algebra.py` (SymPy exact): < 1 s
  - `certify_all_m.py` full default run (18 jobs, 8 cores, 160-bit Arb): **37.99 s** wall clock (11.3 s–15.5 s per job)
  - `certify_all_m.py` standalone 1-range CLI runs (single core): **11.1 s** (`c = 0.5, m >= 20`), **14.8 s** (`c = 1, m >= 40`)
  - `SQ2_part_f1_unscaled.py` (300–350-bit Arb quadrature for 14 $m$ values + 100/120-dps Taylor ODE for 4 cases): ~87 s total
  - `SQ2_part_f1_attacks.py` (18 CLI tests): ~195 s total; `SQ2_part_f1_planted_tests.py` (4 planted tests): ~26 s total
  - `SQ2_part_f2_f3_checks.py` (60-dps `mpmath` + 200-bit Arb): ~2 s

---

## 9. Independence and Honesty Statement

> I used only the SQ2 files, standard libraries and the publications cited here. I used no connector, drive, repository, saved memory or material from other chats. Every number in this report was printed by code that I ran.

Signed: Independent Review Bot02 (Grok Bot).
