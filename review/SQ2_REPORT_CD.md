# SQ2 Independent Adversarial Review — Parts C and D Report

## 1. Verdict
**GAP FOUND**

No fatal error was found in `certify_bound.py`, `check_b5_curve.py`, or the rewritten Section 5 (D1). Every committed SHA-256 hash matches Section 8 and Part D, every number in our independent runs of `certify_bound.py` and `check_b5_curve.py` matches the committed outputs bit-for-bit, and every B1/B2/B3 enclosure of `certify_bound.py` overlaps our independent Part B enclosures (and B4 exact $\Theta_G$). However, six **FIXABLE GAPS** and two **WORDING** points remain across Part C and Part D, plus three corrections to our own earlier report (D3).

---

## 2. Problems First

1. **[FIXABLE GAP — Part D1, Section 5.3]** The rewritten *Claim* states: *"Continue $\xi$ along $C$, starting from $x_0$."* Because $E\,ds$ has a non-integrable algebraic pole of order $11/2$ at $x_0$ ($y_2 \sim (s-s_0)^{-5/2}$, $y_4 \sim (s-s_0)^{-11/2}$, so $\xi \sim (z-x_0)^{-9/2} \to \infty$), $\xi$ does not exist at $x_0$ and cannot be continued starting from $x_0$. Furthermore, in the *Setting*, $\xi$ is defined on the $G$-dependent domain $D$, whereas the *Claim* applies to all H1–H4 loops $G$. **Fix:** Define $\xi$ locally on a small open first-quadrant neighborhood of $(x_0, x_0+\epsilon)$ (independent of $G$), normalized by $\operatorname{Re}\xi = 0$ on $(x_0, x_0+\epsilon)$, and continue $\xi$ along $C \setminus \{x_0\}$ starting from a point of $C$ inside that neighborhood; for any H1–H4 loop $G$, this initial segment lies in $D$, so the two continuations agree up to the first crossing $P$.
2. **[FIXABLE GAP — Part C1, `certify_bound.py` line 118]** `min((P['minE'] for P in done), key=lambda x: float(x))` compares `arb` balls using 53-bit IEEE `float(x)` outside the interval library. Demonstrated in `SQ2_part_c_attacks.py` to return the strictly larger `arb` when two values agree beyond 53 bits. This does not affect H3 (which is checked piece-by-piece via `E[0].contains(0)`), $S$, $B$, or $\Theta_G$, only the reported `|E| >=` lower bound beyond 15 digits. **Fix:** Compare using `arb` bounds (e.g., track `m = m.min(P['minE'])` or `key=lambda x: x.lower()` with exact `arb` comparison).
3. **[FIXABLE GAP — Part D2, `check_b5_curve.py` lines 79, 80, 104]** `max(top, ..., key=float)` and `max(tops, key=float)` likewise compare `arb` balls via 53-bit `float(x)` outside the interval library (demonstrated in `SQ2_part_d_attacks.py` to return the strictly smaller `arb` when two values agree beyond 53 bits). Here the margin between $\max \operatorname{Re}\xi \le -17.74$ and $K \approx -1.23$ is $> 16$, so it does not affect the B5 conclusion, but it should use exact `arb` comparison (e.g. `x if x.upper() >= y.upper() else y`).
4. **[FIXABLE GAP — Part C1, `certify_bound.py` line 99]** `sgn_g = 1 if e0['g'].real > 0 else -1; sgn_y = 1 if e0['y0'].imag > 0 else -1` uses a bare `else -1` without checking `< 0`. If `e0['g'].real` or `e0['y0'].imag` ever contained 0 (undecided), the code would silently assign `-1` instead of raising `Fail`. (Interestingly, because `s1 = -sg[0]` and `S = 2*s1*K`, an overall sign flip of `sgn_g` or `sgn_y` at $t=0$ cancels out in `S`, though it would report the wrong `sigma1`.) **Fix:** Require `elif ... < 0: ... else: raise Fail('initial branch undecided')`.
5. **[FIXABLE GAP — Part C1, `certify_bound.py` lines 23–25]** `Loop.__init__` does not enforce Section 2's parameter domain ($c > 0, \beta > 0, m > 0, \delta \ge 0$). In C2, `certify_bound.py` certified `delta = -10` and `m = -80`. (Mathematically, Section 3's inequality still holds for real $\delta$ whenever H1–H6 hold, and $Q$ depends only on $m^2$, so this is a specification check gap rather than a false inequality.) **Fix:** Assert `c > 0, b > 0, m > 0, d >= 0`.
6. **[FIXABLE GAP — Part D2, `check_b5_curve.py` lines 71–72]** The script assumes that $x_0$ and the midpoint $M = (x_0 + i y_*)/2$ lie inside the zero-free rectangle $|\operatorname{Re} z| \le 0.5$, $|\operatorname{Im} z| \le 0.08$ (so that analytic continuation from $(x_0, 0.5]$ to $M$ via `A -> B1 -> B2 -> M` agrees with continuation along $C$ from $x_0$ to $M$), without explicitly asserting `x0 > 0 and x0 < X` and `ys/2 > 0 and ys/2 < Y`. Both inequalities hold on the B5 surface ($0.1245 < 0.5$ and $0.0734 < 0.08$, verified in `SQ2_part_d_attacks.py`), so the B5 proof itself is unaffected, but adding those assertions makes the script self-verifying.
7. **[WORDING — Part D1, Section 5.6(a)]** Deducing $h(t+\pi) = h(t)$ and $h(-t) = h(t)$ uses $g(-z) = g(z)$ and $g(\bar{z}) = \overline{g(z)}$ (which follow from H1 and $g^2(x_+) > 0$); stating this explicitly closes the one-line jump from $E$ to $h = \operatorname{Re}(E g z')$.
8. **[WORDING — Part C1, `certify_bound.py` line 17]** `exact(s)` uses `s.lstrip('+-')`, so malformed inputs like `'+-1'` and `'-+1'` parse silently as `1` and `-1`, while scientific notation (`'1e-2'`) raises `ValueError`.

*(See also Part D3 below for three factual corrections to our own earlier report `SQ2_REPORT.md`.)*

---

## 3. Part C — Audit of `certify_bound.py`

### SHA-256 Verification (`SQ2_part_c_sha256.txt`)
All files in the provided archive were hashed with `sha256sum`:
- `certify_bound.py`: `d89610a2d40273eff6da84bb30171231f7a109d46182486741f7859df93212fe` — **EXACT MATCH** with Section 8.
- `certify_output.txt`: `14e58ecf5ebd06f14c35067a8bba12ef385be12e55e8c49922e962a633ba639e` — **EXACT MATCH** with Section 8.
- `check_b5_curve.py`: `5508cf3243d48b706625b7113f69719d9bbb4b72ca73545b5eb0fcfba0eb3b2d` — **EXACT MATCH** with `SQ2_part_d.md` D2.
- `SQ2_part_d.md`: `1679d30b53a8663f6b0421cec00372ecb6001d0c116ff8f553eadefc9bd0e95a`.
- `check_b5_output.txt`: `29f88abbfbc82040c885f1a2b37ddabf7da978ced61fe425bffebf563b80fa9f`.

### C1. Line-by-Line Audit of `certify_bound.py` (lines 1–133)
- **Lines 12–20 (Setup, `exact`, `ball`, `point`):** `ctx.prec = 160` (~48 decimal digits). `exact(s)` converts decimal strings to exact `fmpq` rationals, then `arb(exact(x))` encloses them rigorously. (`lstrip('+-')` quirk noted in Problem #8.) `ball(a, b)` uses `arb.union`. `point(x)` takes an exact complex midpoint used solely as a fixed reference point `u` for `sqrt(f, u, ru)`, which is rigorous because `(f/u).sqrt() * u.sqrt()` is a valid holomorphic square root of `f` whenever `Re(f/u) > 0`.
- **Lines 22–37 (`Loop.__init__`, `surface`):** Missing parameter domain check ($c, \beta, m > 0, \delta \ge 0$, Problem #5). Formulas for $\phi(t)$, $\phi'(t)$ (using $i(e^{2it}-e^{-2it}) = -2\sin 2t$ and $2i(e^{4it}-e^{-4it}) = -4\sin 4t$), $z, z', r, r_z, r_{zz}, g^2$, and $Q$ (using $1 - 1/r^2 = q(2+q)/r^2$) match Section 2 exactly. Lines 34–35 reject any piece where `r[0]` or `g2[0]` contains 0 (verified in `python-flint` 0.9.0 that `acb(nan).contains(0)` is `True`).
- **Lines 38–51 (`sqrt`, `wkb`):** `sqrt` checks `if not v[0].real > 0: raise Fail('root branch')`. Verified experimentally in `python-flint` 0.9.0 that `arb > 0` returns `False` for overlapping/undecided balls and `NaN`. Series cap is `M = ORD + 8 = 22`: after 4 derivatives for `y4` (length 18) and 2 more for `E2` (length 16), `F` has length 18 and `G` has length 16, so index `ORD = 14` is always valid. `Q[0].contains(0)` and `E[0].contains(0)` are both checked.
- **Lines 53–88 (`certify`, `piece`):**
  - Endpoints `ta, tb`, midpoint `T`, half-width `w`, and whole-piece ball `B = ball(ta, tb)` are all `arb` balls derived from exact `fmpq` endpoints `a, b` and `H = arb.pi()/2`.
  - Lines 63–65 (argument change): `Sb[i][0]` is a rectangular `acb` enclosure not containing 0, so it lies in an open half-plane through 0 and the true argument change lies in $(-\pi, \pi)$. Verified experimentally that if `ends[1][k]/ends[0][k]` meets $(-\infty, 0]$, `acb.log().imag` returns `[+/- 3.15]`, which causes line 112 (`x.rad() < 0.1`) to reject.
  - Lines 66–77 (`subs`): Exact Taylor-shift synthetic division re-centering the degree-$(n-1)$ polynomial at sub-piece midpoint `mid` and evaluating on `x = (hi-lo)/2 * arb(0, 1)`, plus remainder `f(W, n) * (w**n * arb(0, 1))`. Valid for both `shift=0` ($n=14$) and `shift=1` ($n=13$, using $(j+1)S[j+1]$) and for complex-valued functions via componentwise Lagrange remainder on rectangular `acb` boxes.
  - Lines 78–87: Strict sign checks (`all(v > 0)` / `all(v < 0)`) for $h$ and $h'$; sub-piece upper bound for $J$; midpoint-Taylor + whole-piece remainder enclosure for $I = \int_{t_a}^{t_b} \operatorname{Re} F\,dt$.
- **Lines 89–110 (Subdivision stack & branch continuation):** LIFO stack initialized with `(0, 1/N0)` on top; halving pushes `(mid, b)` then `(a, mid)`, guaranteeing strictly contiguous left-to-right coverage of $[0, \pi/2]$ with no gaps and `a == 0` processed first. Line 98 checks `e0['Q'].real < 0`. Line 99 has the `else -1` hygiene gap (Problem #4). Line 100–101 checks H6 (`R = Re(E/y0) > 0`, independent of branch signs). Lines 104–107 match branches at shared endpoints with `if plus == minus: raise RuntimeError(...)` (fail-safe).
- **Lines 111–121 (Global hypotheses, bounds, output):**
  - Line 111–112: Windings `4*x/(2*pi)` checked against `(2, 0, 0)` with `x.contains(k) and x.rad() < 0.1`. Verified `nan.rad() < 0.1` is `False`. Together with entireness of $r, g^2$, proves H1 and H2.
  - Line 113–115: Verifies a single non-empty contiguous zero-crossing run `z`, non-empty definite-sign prefixes (`z[0] > 0`) and suffixes (`z[-1] < len(done)-1`) of opposite signs, and constant transition sign `dsg == -sg[0]` on `z`. Rigorously proves H4.
  - Line 116–121: Symmetry factor of 2 for `J1 (= J3)` and `J2 (= J4)` including run `z` in both sums; `arb(J1.upper())` verified to have radius 0 and `>= J1`. Line 118 uses `key=lambda x: float(x)` for `minE` (Problem #2). Line 119 checks `J1 < ln 3 and J2 < ln 3` (H5). Lines 120–121 compute rigorous upper bound `B` and rigorous enclosure `Theta` of $[S-B, S+B]$.

### C2. Adversarial Falsification Suite (`SQ2_part_c_attacks.py`, `SQ2_part_c_attacks_out.txt`)
We attempted to make `certify_bound.py` certify false claims across 15 test cases:
- **B3 refusal:** `c=1, beta=1, m=20, delta=0, loop B` $\to$ **REFUSED** (517.85 s): `H5 not proved: J1 <= [4.60639 +/- 4.52e-6], J2 <= [0.00282029 +/- 4.89e-9]`.
- **Invalid parameter domain:**
  - `delta = -10` (B1 loop): **CERTIFIED** (6.70 s, `S = [-0.201624369549 +/- 2.09e-13]`, `B <= 1.07223e-4`) — exposes missing domain check (Problem #5), though the mathematical bound still holds for negative $\delta$.
  - `m = -80` (B1 loop): **CERTIFIED** (6.41 s, identical to `m = 80` since $Q$ depends on $m^2$).
  - `c = -0.5`: **REFUSED** (`Q(x+) not negative`); `beta = -1`: **REFUSED** (`H1/H2: windings [2, 4, 0]`).
- **Loop geometry attacks:**
  - Tiny loop (`p0 = -4.0`, $x_+ \approx 0.0183 > x_0$): **REFUSED** (`H6 fails or is undecided`).
  - Huge loop (`p0 = 0.5`): **REFUSED** (`H1/H2: windings [0, 6, 2]`).
  - Wiggly loop (`p2 = -0.5`): **REFUSED** (`H1/H2: windings [2, 4, 0]`).
  - B5 surface loops with $x_+ \in (x_0, 0.327)$ (`p0 = -1.5`) and $x_+ \in (0.9436, 1.2889)$ (`p0 = 0.1`): both **REFUSED** (`H6 fails or is undecided`).
- **Settings tampering on B1:**
  - `ctx.prec = 30` and `15`: **REFUSED** (`J too wide`).
  - `ORD = 4`: **CERTIFIED** (10.72 s, 3130 pieces) with wider, still-sound enclosure `S = [-0.00551016 +/- 6.14e-9]`, `B <= 9.67610e-5`.
  - `N0 = 4`: **CERTIFIED** (6.56 s, 765 pieces, identical to `N0 = 64`).
  - `DEPTH = 1`: **REFUSED** (`J too wide`).
- **Code hygiene probes:** Confirmed `min([a2, a1], key=float)` returns `a2 > a1` when `a1 = 2 + 1e-20, a2 = 2 + 2e-20`; confirmed `exact('+-1') == 1`, `exact('-+1') == -1`, and `exact('1e-2')` raises `ValueError`.

**No false certification was achieved.**

### C3. Independent Run & Enclosure Comparison (`SQ2_part_c_run.txt`, `SQ2_part_c_compare.py`, `SQ2_part_c_compare_out.txt`)
1. **Confirmation of `certify_output.txt`:** Running `certify_bound.py` on all 9 cases took **225.55 s** (3m45.6s). A `diff -u` against `certify_output.txt` showed **every single certified number, radius, and piece count is bit-for-bit identical** across all 9 cases (only wall-clock times differed).
2. **Overlap with our Part B enclosures (`SQ2_output_b1_b3.txt`) and B4 exact $\Theta_G$:**
   - **B1 (`c=0.5, beta=1, m=80, delta=0`):**
     - Windings of $Q, g^2, r$: all overlap (`2, 0, 0`).
     - $E/y_0$ at $x_+$: `[1.0002123715923 +/- 3.13e-15]` vs ours `[1.0002123715923 +/- 3.14e-15]` — **overlap = True**.
     - Sign-change $t_1$: `[0.714 +/- 8.36e-4]` vs ours `[0.713301..., 0.714835...]` — **overlap = True**.
     - $J_1$ upper bound: `0.00019194889` lies inside our Part B `[0.000173627, 0.000212385]`.
     - $J_2$ upper bound: `1.3621017e-6` lies inside our Part B `[2.84176e-7, 7.03348e-6]`.
     - $S = I_0+I_2+I_4$: `[-0.00551016162418 +/- 9.44e-15]` vs ours `[-0.0055101616 +/- 8.54e-11]` — **overlap = True**.
     - $B$ upper bound: `9.6669315e-5 <= 0.000109726` (ours).
     - Certified $\Theta_G$: `[-0.005606830939, -0.005413492309]` overlaps ours `[-0.005619888, -0.005400435]` and contains our B4 exact $\Theta_G = -0.00551048844937129...$ (**overlap = True**).
     - $\min|E|$: `certify_bound.py` gives `>= 26.540`, ours gives `>= 35.6885` (both valid lower bounds).
   - **B2 (`c=1, beta=1, m=40, delta=0`):**
     - Windings of $Q, g^2, r$: all overlap (`2, 0, 0`).
     - $E/y_0$ at $x_+$: `[1.0004208255110 +/- 1.30e-14]` vs ours `[1.0004208255110 +/- 1.30e-14]` — **overlap = True**.
     - Sign-change $t_1$: `[0.59 +/- 2.12e-3]` vs ours `[0.590582..., 0.592116...]` — **overlap = True**.
     - $J_1$ upper bound: `0.082315166` lies inside our Part B `[0.080837, 0.084619]`.
     - $J_2$ upper bound: `4.2899801e-5` lies inside our Part B `[6.71149e-6, 0.000385018]`.
     - $S = I_0+I_2+I_4$: `[-0.01166854694050 +/- 4.51e-15]` vs ours `[-0.01166855 +/- 5.87e-9]` — **overlap = True**.
     - $B$ upper bound: `0.043867786 <= 0.045348308` (ours).
     - Certified $\Theta_G$: `[-0.05553633277, 0.03219923889]` overlaps ours `[-0.057016858, 0.033679764]` — **overlap = True**.
     - $\min|E|$: `certify_bound.py` gives `>= 5.3996`, ours gives `>= 16.2169` (both valid lower bounds).
   - **B3 (`c=1, beta=1, m=20, delta=0`):** Both refuse on H5, and `certify_bound.py`'s upper bound `J1 <= 4.60639` lies inside our Part B enclosure `[3.98610, 5.82238]`.

---

## 4. Part D — Audit of Rewritten Section 5, `check_b5_curve.py`, and D3 Corrections

### D1. Audit of Rewritten Section 5 (5.1 to 5.6)
- **5.1 Axis crossings — ACCEPTED.** The winding-number orientation reversal ($+1 \to -1$), angle-lift argument ($\phi(\theta) - \theta$ strictly decreasing by $4\pi$ over one turn $\implies$ exactly two fixed points), $\pm x_+$ and $\pm i y_+$, and the four open arcs lying one in each open quadrant are complete and rigorous.
- **5.2 Independence of the loop — ACCEPTED.** Proves $(-x_+, x_+) \subset \operatorname{int}(G)$, identifies $x_0$ as the smallest positive zero of $Q$ via 4.3 and H2, establishes single-valuedness of $g$ (H1) and $y_0, y_2, y_4$ off $S = [-x_0, x_0]$ ($\Delta\arg Q = 4\pi$ around $S$ by H2), and invokes a common thin loop inside $\operatorname{int}(G_1) \cap \operatorname{int}(G_2)$.
- **5.3 Criterion for H6 — NOT ACCEPTED (FIXABLE GAP).** The setting ($D$ simply connected, zero-free, single-valued $\xi$ on $D$, $\operatorname{Re}\xi = 0$ on $(x_0, x_+)$ and $\operatorname{Re}\xi = K$ on $(0, i y_+)$), the first-crossing argument on $A$, and the sign check $h = -(E/y_0)\sqrt{|Q|} g |dz/dt| > 0$ at $x_+$ are all sound. However, *"Continue $\xi$ along $C$, starting from $x_0$"* is invalid as stated because $\xi$ has a non-integrable pole of order $9/2$ at $x_0$ and does not exist at $x_0$, and $\xi$ along $C$ should be defined locally on a small open first-quadrant neighborhood of $(x_0, x_0+\epsilon)$ independently of $G$ before continuing along $C \setminus \{x_0\}$ (Problem #1).
- **5.4 Two limiting models — ACCEPTED.** Both models now specify $k > 0$, $Q = -a(s-s_0)$ with $a > 0$, the $60^\circ$ ray in the $s$-plane, and the branch/normalization upfront; both formulas and bounds ($-0.97036... \le -0.970$ and $-0.88021... \le -0.880$) are verified.
- **5.5 One constant for all $m$ — ACCEPTED.** Adding $\hat{H}_j > 0$, $m_0 > 0$, explicit $f', f'' > 0$ on $[0, \ln 3)$, and the $J_j = 0$ remark closes the $0/0$ gap completely.
- **5.6 Method of the certificate — ACCEPTED** (with one minor **WORDING** point on (a): explicitly noting $g(-z) = g(z)$ and $g(\bar{z}) = \overline{g(z)}$ from H1 and $g^2(x_+) > 0$ when passing from $E$ to $h$). Items (b) convex box + negative-axis cut handling, (c) componentwise Taylor remainder on rectangular boxes, (d) three non-empty groups + symmetry to all four quadrants, and (e) arc indexing and factor of 2 are all rigorous.

### D2. Line-by-Line Audit and Run of `check_b5_curve.py` (`SQ2_part_d_b5_run.txt`, `SQ2_part_d_attacks.py`, `SQ2_part_d_attacks_out.txt`)
- **Run confirmation:** Running `check_b5_curve.py` took **7.00 s** and produced stdout **100% bit-for-bit identical** to `check_b5_output.txt`:
  - `x0 = [0.124528572558208814995524402563 +/- 2.30e-31]`, `ystar = [0.146756247544454366486256713965 +/- 8.18e-32]`.
  - `K = [-1.23 +/- 5.82e-3]`, `Re xi(M) = [-18.11 +/- 7.97e-3]`.
  - Towards $x_0$: 856 pieces down to $w = 9.9971 \times 10^{-5}$, $\operatorname{Re}\xi \le -18.1116673$, and on $(0, w]$: $w^{11/2} \frac{d(\operatorname{Re}\xi)}{dw} \in [1.24 \pm 8.60 \times 10^{-3}] > 0$.
  - Towards $i y_*$: 3288 pieces down to $w = 9.9660 \times 10^{-7}$, $\operatorname{Re}\xi \le -17.7411773$, and on $(0, w]$: $w^{5/2} \frac{d(\operatorname{Re}\xi)}{dw} \in [4.6 \pm 0.0413] > 0$.
- **Audit of Parts (1)–(3):**
  - (1) Bisection locates $x_0$ and $y_*$; line 62 rigorously proves $Q > 0$ on $[0, x_0)$ and $Q' < 0$ across $x_0$ (simple smallest positive zero).
  - (2) Winding numbers `(2, 0, 0)` on $|\operatorname{Re} z| \le 0.5, |\operatorname{Im} z| \le 0.08$ prove $\pm x_0$ are the only zeros of $Q, g^2, r$ inside. Path `A -> B1 -> B2 -> M` computes $K$ and $\operatorname{Re}\xi(M)$. Minor gap: lines 71–72 do not explicitly `assert` $x_0 < 0.5$ and $y_*/2 < 0.08$ (Problem #6), though both are true.
  - (3) `sweep` integrates from $w = 0.5$ down to $w \le W$ with no gaps, enclosing $d(\operatorname{Re}\xi)/dw$ on every piece via degree-8 complex Taylor enclosure + remainder. Minor gap: lines 79, 80, 104 use `max(..., key=float)` (Problem #3).
- **Audit of Part (4) (`end_cover`, lines 82–98) — MATHEMATICALLY SOUND:**
  - The key step is `shift(f)` (line 84–85): if $f(z_{\text{end}}) = 0$ and $q(\zeta) = f(z_{\text{end}} + \zeta)/\zeta$, then differentiating $q(\zeta) = \int_0^1 f'(z_{\text{end}} + t\zeta)\,dt$ $k$ times gives
    $$\frac{q^{(k)}(\zeta)}{k!} = \int_0^1 (k+1) t^k \frac{f^{(k+1)}(z_{\text{end}} + t\zeta)}{(k+1)!}\,dt.$$
    Because $(k+1) t^k\,dt$ is a probability measure on $[0, 1]$, $z_{\text{end}} + t\zeta \in \text{end} + Z = \text{box}$ by convexity of $Z$, and `f[k+1]` is a convex rectangular box enclosing $f_{k+1}$ on `box`, the $k$-th Taylor coefficient of $q$ at every $\zeta \in Z$ lies strictly inside `f[k+1]`. Verified independently on $(e^z-1)/z$ in `SQ2_part_d_attacks.py`.
  - The power-law factorization $y_k = \zeta^{a_k} Y_k(\zeta)$ with $(\alpha, \gamma) = (1/2, 0)$ at $x_0$ (giving $p=6, N=11/2$) and $(\alpha, \gamma) = (-1, 1/2)$ at $i y_*$ (giving $p=2, N=5/2$), the recurrence $D(f, a) = (a f + \zeta f')/G_0$, and the series length $L = 6$ (yielding `Y4.prec = 2 >= 1`) are all exact.
  - Because `root(Y, ...)` and `root(G, ...)` succeed on `box`, $Q, g^2, r$ are proved non-vanishing on $(0, W]$ as well. Matching the overall sign of `phi(dirn*W)*unit` against `direct` at $w = W$ (line 97) rigorously determines the constant sign on $(0, W]$, so `cover > 0` proves $\frac{d(\operatorname{Re}\xi)}{dw} > 0$ on ALL of $(0, W]$, hence $\operatorname{Re}\xi(w) < \operatorname{Re}\xi(W) \le \text{top} < K_{\text{lower}} \le \min(0, K)$ all the way to both endpoints!
- **Does `check_b5_curve.py` prove what its header says?** **Yes**, up to the two minor code-hygiene fixes noted in Problems #3 and #6 (neither of which invalidates the B5 result).

### D3. Three Corrections to `SQ2_REPORT.md` (`SQ2_part_d3_checks.py`, `SQ2_part_d3_checks_out.txt`)
1. **A7 (real-axis interval where $E/y_0 < 0$ on the B5 surface):** Recomputed rigorously with 200-bit Arb bisection:
   - First interval $(x_0, x_{R,1})$: `(0.124529, 0.326966)`, with $x_0 = 0.12452857255820881500 \pm 4.48 \times 10^{-21}$ and root of $E/y_0 = 0$ at $0.32696615760327648598 \pm 2.10 \times 10^{-21}$.
   - Second interval $(x_{R,2}, x_{Q,2})$ (previously written coarsely as `(0.942, 1.289)`):
     - **Left end** (root of $E/y_0 = 0$): **`0.943600`** (`[0.94359986283836632576 +/- 3.86e-21]`).
     - **Right end** (second positive zero of $Q(x) = 0$): **`1.288897`** (`[1.2888973818336397149 +/- 3.13e-20]`).
2. **B5 (exact limit of $c_{\text{right}}$ as $\epsilon \to 0^+$):**
   Near $i y_*$, $g^2(z) = \alpha \zeta + O(\zeta^2)$ with $\alpha = (g^2)'(i y_*) = 17.043308773617155706\,i$, $Q(z) = A \zeta^{-2} + O(\zeta^{-1})$ with $A = \frac{r_{zz}(i y_*)}{2\alpha^2 r(i y_*)} = -0.015754379831309323476$, and $\zeta = \epsilon(x_0 - i y_*)$. Exact WKB at $\zeta \to 0$ gives $Y_4(0) = \frac{1}{16 Y_0(0)^3 G_0(0)^4}$, whence:
   $$\lim_{\epsilon \to 0^+} \epsilon^{5/2}\frac{d(\operatorname{Re}\xi)}{d\epsilon} = 4.628997322186923832549247 \pm 2.29 \times 10^{-25},$$
   $$\lim_{\epsilon \to 0^+} \epsilon^{3/2}\operatorname{Re}\xi(C(1-\epsilon)) = -\frac{2}{3}\cdot 4.628997322186923832549247 = \mathbf{-3.085998214791282555032831 \pm 1.82 \times 10^{-25}}.$$
   The value `-3.08468245311` reported in `SQ2_REPORT.md` was evaluated at finite $\epsilon$ rather than in the $\epsilon \to 0^+$ limit, differing by `-0.001315761681`.
3. **Section 6 (model name and version):** **Grok Bot** — the exact underlying model version string is not exposed in my environment; I cannot see a version identifier beyond `Grok Bot`.

---

## 5. What I Did Not Check
- Internal C implementation of `python-flint` / Arb itself (taken as trusted library per the script headers).
- The 7 additional cases in `certify_bound.py` beyond B1 and B2 were run and verified bit-for-bit against `certify_output.txt`, but were not cross-checked against an independent ODE solver (only B1 was cross-checked against our 49-decimal-place B4 ODE integration).
- Exhaustive search over parameter/loop space in C2 beyond our 15 targeted adversarial attacks.

---

## 6. Model, Software, Precision, and Run Times
- **Model:** Grok Bot (exact underlying model version not visible in my environment)
- **Software:** Python 3.13.5, `python-flint` 0.9.0 (Arb), `sympy` 1.14.0, `mpmath` 1.3.0
- **Precision & Run Times:**
  - `certify_bound.py` (all 9 cases, 160-bit precision): 225.55 s (3m45.6s)
  - `check_b5_curve.py` (200-bit precision): 7.00 s
  - `SQ2_part_c_attacks.py` (15 adversarial tests including B3): ~580 s (517.85 s on B3 alone)
  - `SQ2_part_c_compare.py` (B1, B2, B3 programmatic overlap check): ~570 s
  - `SQ2_part_d3_checks.py` (200-bit precision): < 1 s
  - `SQ2_part_d_attacks.py` (200-bit precision): < 1 s

---

## 7. Independence and Honesty Statement
> I used only the SQ2 file, the Part C/D archive provided for this review, standard libraries and the publications cited here. I used no connector, drive, repository, saved memory or material from other chats. Every number in this report was printed by code that I ran.

Signed: Independent Review Bot02 (Grok Bot).
