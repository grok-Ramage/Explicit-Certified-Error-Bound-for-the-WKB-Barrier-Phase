# SQ1 Adversarial Audit Report (Parts A, B and C — Final)

> **Status:** Final report. Parts A and B are preserved verbatim from the earlier report; Part C (counterexample search) is complete.

---

## 1. Verdict

**GAP FOUND** — main inequality **NOT BROKEN BY THESE TESTS** / no counterexample found (Part C: 310/310 valid random-search settings and 7/7 actively minimized points HOLD at 50 digits; smallest verified $B/\text{error} = 95.8437885672 > 1$), but the proof as written still has the fixable gaps found in Part A (A5/Step 5, A6, A7, implicit hypotheses in A8).

(Section 8 of the SQ1 file asks for one of BROKEN / GAP FOUND / NOT BROKEN BY THESE TESTS; under that wording the verdict is **GAP FOUND**. In the PASS / GAP FOUND / COUNTEREXAMPLE FOUND wording it is also **GAP FOUND**: no counterexample, but proof gaps remain.)

---

## 2. Problems First

1. **FIXABLE GAP — Task A6 (Section 2 / WKB value sign claim):** The claim that $(\sigma_1/2)\operatorname{Re}(\oint_G y_0\,ds) > 0$ when $\delta > 0$ and H1–H4 hold is **not proved** in Section 4. By our derivation in A6, H1, H2, and H4 (even for $\delta \ge 0$) force the two zeros of $Q$ inside $G$ to be a simple real pair $\{-x_0, +x_0\}$ and yield
   $$\frac{\sigma_1}{2}\operatorname{Re}\!\left(\oint_G y_0\,ds\right) = \operatorname{sgn}\!\left(\frac{E(x_+)}{y_0(x_+)}\right) \int_{-x_0}^{x_0} \sqrt{Q(x)}\,g(x)\,dx,$$
   where $x_+ = z(0) > x_0$ is the positive real crossing of $G$. Thus $I_0 > 0$ holds **if and only if** $E(x_+)/y_0(x_+) > 0$. Because $y_4(x_+)/y_0(x_+) \sim -\frac{1105}{2048 a^2 (x_+ - x_0)^6} < 0$ as $x_+ \to x_0^+$, $E(x_+)$ can flip sign relative to $y_0(x_+)$ near $x_0$; whether H4 alone always prevents this on an arbitrary smooth symmetric loop $G$ is unproved (adding $E(x_+)/y_0(x_+) > 0$ closes the gap immediately). Part C follow-up: the separate H6-failure search (Section 5.4) found **0** loops meeting H1–H4 with $E(x_+)/y_0(x_+) < 0$ across 5 loop families and 12,500 trials, so the gap is not exhibited by a counterexample, but it remains unproved.
2. **FIXABLE GAP — Step 5 (Task A5):** Step 5 asserts "By symmetry, up to constant factors, $w_4$ is the conjugate of $w_1$, $w_2(s) = w_4(-s)$ and $w_3(s) = w_1(-s)$" without proving the two branch-sign identities required for the logarithmic derivatives to match:
   - $E(-z) = -E(z)$ (which follows from H2: $Q$ has winding number $2$ around $G$, so $\Delta_{[0,\pi]} \arg Q = 2\pi$ and $y_0(-z) = -y_0(z)$, propagating by induction to all $y_k$);
   - $E(\bar{z}) = -\overline{E(z)}$ (which is forced by H4: if $E(\bar{z}) = +\overline{E(z)}$, then $h(t) = \operatorname{Re}(E g z')$ satisfies $h(2\pi - t) = -h(t)$ and changes sign on the real axis $t = 0$, contradicting H4).
   With these two lemmas supplied, Step 5's identities and shortcut formula are **correct**.
3. **FIXABLE GAP — Step 3 / Step 4 (Task A4 & A8):**
   - Step 3 applies Step 2 on arcs with $\sigma_j = -1$ without noting that Step 2 is invoked with $\widetilde{E} = \sigma_j E$ (which leaves $\rho$, $|\rho/E|$, $J_j$, and $|W|$ invariant).
   - Step 3 / Step 4 do not mention that $E$ has winding number $n_E$ around $G$ (generically $n_E = 1$), so continuing $E^{-1/2}$ once around $G$ multiplies it by $(-1)^{n_E} = -1$. This sign cancels in $|W_{j,j+1}|$ and in $|X|$, and accounts for the minus sign in $X = -\cot^2(\arg(a\bar{b})) < 0$.
   - The definition of $G$ says "smooth closed loop" without explicitly saying **simple** (Jordan) curve enclosing $0$, which is implicitly needed for "inside $G$", simply connected interior (single-valued $g$), and the Argument Principle in H1–H2 / A7.
4. **WORDING — Step 1 (Task A1):** The letter $s$ is overloaded: in Section 2, $s$ is the arc-length variable ($ds = g\,dz$, $' = d/ds$), while in Step 1, $s \in \{+1, -1\}$ is the sign index in $\phi_s$.
5. **WORDING — Section 2 / Task A6:** The hypothesis $\delta > 0$ in A6 is unnecessary: $Q(0) = \delta + c > 0$ already holds for $\delta \ge 0$ since $c > 0$ (and Part B Cases 1–7 all have $\delta = 0$ with $I_0 > 0$). Also, the initial branch of $y_0 = \sqrt{Q}$ on $G$ is not explicitly fixed, though $y_0 \mapsto -y_0$ negates $E$ and every $\sigma_j$ simultaneously and leaves $I_0, I_2, I_4, J_j, B, \Theta_G$ invariant.

**Part C found no numerical problem:** no setting satisfying H1–H5 violated $\text{error} \le B$.

---

## 3. Part A — Item-by-Item Hand Audit

### A1 — **CORRECT** (minor wording collision on $s$)
Write $\varepsilon \in \{+1, -1\}$ for the sign index so $s$ remains the arc-length variable ($' = d/ds$). With $\phi_\varepsilon(s) = E(s)^{-1/2} \exp\!\left(\varepsilon \int_{s_0}^s E(t)\,dt\right)$:
$$\frac{\phi_\varepsilon'}{\phi_\varepsilon} = \varepsilon E - \frac{E'}{2E}.$$
Using $\phi_\varepsilon''/\phi_\varepsilon = (\phi_\varepsilon'/\phi_\varepsilon)' + (\phi_\varepsilon'/\phi_\varepsilon)^2$:
$$\left(\varepsilon E - \frac{E'}{2E}\right)' = \varepsilon E' - \frac{E''}{2E} + \frac{(E')^2}{2E^2}, \qquad \left(\varepsilon E - \frac{E'}{2E}\right)^2 = E^2 - \varepsilon E' + \frac{(E')^2}{4E^2}.$$
Adding the two, $\pm\varepsilon E'$ cancels and $\frac{1}{2} + \frac{1}{4} = \frac{3}{4}$:
$$\frac{\phi_\varepsilon''}{\phi_\varepsilon} = E^2 - \frac{E''}{2E} + \frac{3(E')^2}{4E^2} = Q + \rho.$$
Both signs and the coefficient $3/4$ are exact. With common base point $s_0$ and the same branch of $E^{-1/2}$:
$$\phi_+ \phi_- = \frac{1}{E}, \qquad W(\phi_+, \phi_-) = \phi_+ \phi_- \left(\frac{\phi_-'}{\phi_-} - \frac{\phi_+'}{\phi_+}\right) = \frac{1}{E}(-2E) = -2.$$

### A2 — **CORRECT**
Since $E \ne 0$ on $G$ (H3), $\phi_+$ never vanishes on the arc, so writing $v = \phi_+(1 + \eta)$ is valid. The ODE $v'' - (Q + \rho)v = -\rho v =: F$ has fundamental solutions $\phi_+, \phi_-$ with $W(\phi_+, \phi_-) = -2$. Variation of constants $v = c_1 \phi_+ + c_2 \phi_-$ with $c_1' \phi_+ + c_2' \phi_- = 0$ and $c_1' \phi_+' + c_2' \phi_-' = F$ gives:
$$c_1' = \frac{-F \phi_-}{W(\phi_+, \phi_-)} = -\frac{\rho v \phi_-}{2}, \qquad c_2' = \frac{F \phi_+}{W(\phi_+, \phi_-)} = +\frac{\rho v \phi_+}{2}.$$
Initial conditions $v(p) = \phi_+(p), v'(p) = \phi_+'(p)$ give $c_1(p) = 1, c_2(p) = 0$. Integrating from $p$ to $s$, substituting $v(t) = \phi_+(t)(1 + \eta(t))$, and using $\phi_+(t)\phi_-(t) = 1/E(t)$ and $\phi_+(t)^2 \phi_-(s)/\phi_+(s) = E(t)^{-1}\exp\!\left(-2\int_t^s E(\tau)\,d\tau\right)$:
$$\eta(s) = (c_1(s) - 1) + c_2(s)\frac{\phi_-(s)}{\phi_+(s)} = -\int_p^s \frac{\rho(t)}{2E(t)}\left(1 - \exp\!\left(-2\int_t^s E(\tau)\,d\tau\right)\right)(1 + \eta(t))\,dt.$$
The factor $1/(2E(t))$, overall minus sign, exponent $-2\int_t^s E$, and integration direction $p \to s$ are all exact. With the bracket bounded by $2$ (A3),
$$|1 + \eta(s)| \le 1 + \int_p^s \left|\frac{\rho(t)}{E(t)}\right| |1 + \eta(t)|\,|dt|.$$
By Gronwall's inequality along the arc (setting $U(\tau) = 1 + \int_0^\tau k(u) f(u)\,du$, so $U' \le k U$ and $(U e^{-J})' \le 0$), $|1 + \eta(t)| \le \exp(J(t))$. Finally, since $v' = c_1 \phi_+' + c_2 \phi_-'$,
$$W(v, \phi_-)(q) = c_1(q) W(\phi_+, \phi_-)(q) = -2(1 + d), \qquad d = -\int_p^q \frac{\rho(t)}{2E(t)}(1 + \eta(t))\,dt,$$
giving $|d| \le \frac{1}{2}\int_0^J e^x\,dx = (e^J - 1)/2$.

### A3 — **CORRECT**
On an arc from $p$ to $q$ where $\operatorname{Re}(\int_p^s E)$ is non-decreasing, every $t$ between $p$ and $s$ satisfies $\operatorname{Re}(\int_t^s E) = \operatorname{Re}(\int_p^s E) - \operatorname{Re}(\int_p^t E) \ge 0$. Hence $|\exp(-2\int_t^s E)| = \exp(-2\operatorname{Re}\int_t^s E) \le 1$, and by the triangle inequality $|1 - \exp(-2\int_t^s E)| \le 1 + 1 = 2$. On arcs where $\sigma_j = -1$, Step 2 is applied to $\widetilde{E} = \sigma_j E$: $\rho$ is unchanged, $|\rho/\widetilde{E}| = |\rho/E|$ so $J_j$ is unchanged, and the comparison functions $\widetilde{\phi}_\pm = \widetilde{E}^{-1/2}\exp(\pm\int_{P_j}^s \widetilde{E})$ differ from $E^{-1/2}\exp(\pm\sigma_j\int_{P_j}^s E)$ only by the unimodular constant $\sigma_j^{-1/2}$.

### A4 — **CORRECT** (minor omission of $E^{-1/2}$ monodromy noted)
On arc $G_j$ from $P_j$ to $P_{j+1}$, let $\psi_{j,\pm}(s) = E(s)^{-1/2}\exp(\pm\sigma_j\int_{P_j}^s E)$ with a continuous branch of $E^{-1/2}$ along $G_j$. Then $W(\psi_{j,+}, \psi_{j,-}) = -2\sigma_j$, and $w_j(P_j) = \varepsilon_j \psi_{j,+}(P_j)$ ($\varepsilon_j \in \{\pm 1\}$) with the same logarithmic derivative at $P_j$. Step 2 gives $W(w_j, \psi_{j,-})(P_{j+1}) = -2\sigma_j \varepsilon_j (1 + d_j)$.
At $P_{j+1}$, since $E$ is single-valued on $G$ (A7) and $\sigma_{j+1} = -\sigma_j$ (H4):
$$\frac{\psi_{j,-}'(P_{j+1})}{\psi_{j,-}(P_{j+1})} = -\sigma_j E(P_{j+1}) - \frac{E'(P_{j+1})}{2E(P_{j+1})} = \sigma_{j+1} E(P_{j+1}) - \frac{E'(P_{j+1})}{2E(P_{j+1})} = \frac{w_{j+1}'(P_{j+1})}{w_{j+1}(P_{j+1})}.$$
The values at $P_{j+1}$ satisfy $\psi_{j,-}(P_{j+1}) = \eta_{j+1}\exp(-\sigma_j \int_{G_j} E\,ds)\,w_{j+1}(P_{j+1})$, where $\eta_{j+1} \in \{\pm 1\}$ accounts for any branch mismatch of $E(P_{j+1})^{-1/2}$ (including the global monodromy $(-1)^{n_E} = -1$ at $P_5 = P_1$ when $E$ has odd winding number $n_E = 1$ around $G$). Thus
$$W_{j,j+1} = -2\sigma_j \varepsilon_j \eta_{j+1} \exp\!\left(+\sigma_j \int_{G_j} E\,ds\right)(1 + d_j),$$
so $|W_{j,j+1}| = 2|\exp(\sigma_j\int_{G_j} E\,ds)|\,|1 + d_j|$ holds unconditionally. Moreover, each $w_j$ appears once in the numerator and once in the denominator of $X = W_{12}W_{34}/(W_{23}W_{41})$, so any nonzero rescaling of $w_j$ (including any branch sign of $E(P_j)^{-1/2}$) cancels identically in $X$.

### A5 — **INCOMPLETE** (conclusions are **correct**, but Step 5 omits the proof of $E(-z) = -E(z)$ and $E(\bar{z}) = -\overline{E(z)}$)
Since $r, g^2, Q$ are even ($f(-z) = f(z)$) and real-symmetric ($f(\bar{z}) = \overline{f(z)}$) with $g(0) = 1$, H1 gives $g(-z) = g(z)$ and $g(\bar{z}) = \overline{g(z)}$. Thus $d/ds$ anticommutes with $z \mapsto -z$ ($(f(-\cdot))'(z) = -f'(-z)$) and commutes with $f \mapsto \overline{f(\bar{\cdot})}$. Consequently $u_e(-z) = u_e(z)$, $u_o(-z) = -u_o(z)$, and both $u_e, u_o$ are real-symmetric.

1. **Oddness of $E$:** By H2, $\Delta_G \arg Q = 4\pi$. Since $Q(-z) = Q(z)$, each half of $G$ ($t \in [0,\pi]$ and $[\pi,2\pi]$) contributes $\Delta \arg Q = 2\pi$, so $\Delta_{[0,\pi]} \arg y_0 = \pi$, giving $y_0(-z) = -y_0(z)$. Since $s$-differentiation flips parity, induction on the WKB recursion shows every $y_k$ ($k \ge 0$) is odd, so $E(-z) = -E(z)$ and $E'(-z) = +E'(z)$. Under $t \mapsto t+\pi$, $E g z'$ is invariant, so $P_3 = -P_1$, $P_4 = -P_2$, $\sigma_3 = \sigma_1$, $\sigma_4 = \sigma_2$. Checking the logarithmic derivative of $\tilde{w}_1(z) = w_1(-z)$ at $P_3 = -P_1$:
   $$\frac{\tilde{w}_1'(P_3)}{\tilde{w}_1(P_3)} = -\left(\sigma_1 E(P_1) - \frac{E'(P_1)}{2E(P_1)}\right) = \sigma_3 E(P_3) - \frac{E'(P_3)}{2E(P_3)} = \frac{w_3'(P_3)}{w_3(P_3)},$$
   so $w_3(z) \propto w_1(-z)$, and similarly $w_2(z) \propto w_4(-z)$.
2. **Conjugation sign $\kappa_* = -1$:** Since $Q(\bar{z}) = \overline{Q(z)}$, $y_0(\bar{z}) = \kappa_* \overline{y_0(z)}$ for a constant $\kappa_* \in \{\pm 1\}$. By induction on the WKB recursion (conjugation commutes with $d/ds$), $y_{2n}(\bar{z}) = \kappa_* \overline{y_{2n}(z)}$ and $y_{2n+1}(\bar{z}) = +\overline{y_{2n+1}(z)}$, so $E(\bar{z}) = \kappa_* \overline{E(z)}$ and $E'(\bar{z}) = \kappa_* \overline{E'(z)}$. Under $t \mapsto 2\pi - t$ ($z \mapsto \bar{z}$), $z'(2\pi - t) = -\overline{z'(t)}$, so
   $$h(2\pi - t) = -\kappa_* h(t), \qquad h(t) := \operatorname{Re}(E(z(t)) g(z(t)) z'(t)).$$
   If $\kappa_* = +1$, then $h(-t) = -h(t)$ changes sign across $t = 0$ (on the positive real axis, inside arc $G_4$), contradicting H4. Therefore **H4 forces $\kappa_* = -1$**, i.e., $E(\bar{z}) = -\overline{E(z)}$. Then $P_4 = \overline{P_1}$ and $w_1^*(z) = \overline{w_1(\bar{z})}$ has logarithmic derivative at $P_4$:
   $$\frac{(w_1^*)'(P_4)}{w_1^*(P_4)} = \sigma_1 \overline{E(P_1)} - \frac{\overline{E'(P_1)}}{2\overline{E(P_1)}} = -\sigma_1 E(P_4) - \frac{E'(P_4)}{2E(P_4)} = \sigma_4 E(P_4) - \frac{E'(P_4)}{2E(P_4)} = \frac{w_4'(P_4)}{w_4(P_4)},$$
   so $w_4(z) \propto \overline{w_1(\bar{z})}$.
3. **Wronskian algebra:** With $w_1 = a u_e + b u_o$, we get $w_4 \propto \bar{a} u_e + \bar{b} u_o$, $w_3 \propto a u_e - b u_o$, $w_2 \propto \bar{a} u_e - \bar{b} u_o$. Using $W_{jk} = a_j b_k - b_j a_k$:
   $$W_{12} = -2\operatorname{Re}(a\bar{b}), \quad W_{34} = +2\operatorname{Re}(a\bar{b}) \implies W_{12} W_{34} = -4(\operatorname{Re}(a\bar{b}))^2,$$
   $$W_{23} = 2i\operatorname{Im}(a\bar{b}), \quad W_{41} = -2i\operatorname{Im}(a\bar{b}) \implies W_{23} W_{41} = +4(\operatorname{Im}(a\bar{b}))^2,$$
   so $X = -\cot^2(\arg(a\bar{b}))$ and $\Theta_G = \frac{1}{2}\ln|X| = -\ln|\tan(\arg(a\bar{b}))|$ (under H5, $|d_j| < 1$ guarantees all $W_{jk} \ne 0$, so neither $\operatorname{Re}(a\bar{b})$ nor $\operatorname{Im}(a\bar{b})$ vanishes).

### A6 — **INCOMPLETE (FIXABLE GAP)**
Under H1, H2, H4 (for any $\delta \ge 0$, $c > 0$):
- At $z = 0$, $r(0) = 1, r_z(0) = 0, r_{zz}(0) = 2c, g(0) = 1$, so $Q(0) = \delta + c > 0$.
- By A5, H4 forces $y_0(\bar{z}) = -\overline{y_0(z)}$, so at the positive real crossing $x_+ = z(0) > 0$, $y_0(x_+)$ is purely imaginary and $Q(x_+) = y_0(x_+)^2 < 0$.
- By IVT and evenness, $Q$ has at least one zero in $(0, x_+)$ and its negative in $(-x_+, 0)$; by H2, these are the **only** two zeros of $Q$ inside $G$, so they are a simple real pair $\{-x_0, +x_0\}$ with $Q(x) > 0$ on $(-x_0, x_0)$ and $Q(x) < 0$ on $(x_0, x_+]$.
- Write $y_0(x_+) = +i\tau\sqrt{|Q(x_+)|}$ with $\tau = \operatorname{sgn}(\operatorname{Im}(y_0(x_+))) \in \{\pm 1\}$. Analytically continuing $y_0$ in the upper half-plane around $+x_0$ (where $Q'(x_0) < 0$) multiplies $y_0$ by $e^{i\pi/2}$, giving $y_0(x + i0^+) = -\tau\sqrt{Q(x)}$ on the top of $(-x_0, x_0)$ and $+\tau\sqrt{Q(x)}$ on the bottom. Deforming the anticlockwise loop $G$ to $[-x_0, x_0]$ yields
  $$\oint_G y_0\,ds = +2\tau \int_{-x_0}^{x_0} \sqrt{Q(x)}\,g(x)\,dx,$$
  which is purely real and nonzero with exact sign $\tau$.
- At $t = 0$ (strictly inside arc $G_4$), $z'(0) = i\alpha$ ($\alpha > 0$) and $g(x_+) > 0$, so $h(0) = \operatorname{Re}(E(x_+) g(x_+) i\alpha) = -\alpha g(x_+)\operatorname{Im}(E(x_+))$. Hence $\sigma_4 = -\operatorname{sgn}(\operatorname{Im}(E(x_+)))$ and $\sigma_1 = -\sigma_4 = +\operatorname{sgn}(\operatorname{Im}(E(x_+)))$.
- Combining both:
  $$\frac{\sigma_1}{2}\operatorname{Re}\!\left(\oint_G y_0\,ds\right) = \operatorname{sgn}\!\left(\frac{E(x_+)}{y_0(x_+)}\right) \int_{-x_0}^{x_0} \sqrt{Q(x)}\,g(x)\,dx.$$
- **Where the gap lies:** Near a simple zero $x_0$ with $Q(s) \approx -a s$ ($s = x - x_0 > 0, a > 0$), $y_2/y_0 \sim +\frac{5}{32 a s^3} > 0$ but $y_4/y_0 \sim -\frac{1105}{2048 a^2 s^6} < 0$, so $E(x_+)/y_0(x_+) < 0$ whenever $x_+$ is sufficiently close to $x_0$. In our numerical scans of $z(t) = \exp(p_0 + p_1\cos 2t)e^{it}$, loops with $E(x_+)/y_0(x_+) < 0$ consistently developed $>4$ turning points (e.g., 12 turning points on $N=1024$ for $c=0.2, m=5, \delta=0.1, p_0=-1.537643566, p_1=-0.25$), violating H4. However, no proof is given that H1–H4 alone rule out $E(x_+)/y_0(x_+) < 0$ on all smooth symmetric loops $G$. Adding $E(x_+)/y_0(x_+) > 0$ (e.g., $|y_2(x_+) + y_4(x_+)| < |y_0(x_+)|$) makes A6 a complete theorem for all $\delta \ge 0$.

### A7 — **INCOMPLETE** (single-valuedness is **correct** even without H3; loop independence needs H4 and consistent $\sigma_1$)
- **Single-valuedness:** Assuming $G$ is a simple closed curve enclosing $0$, H1 makes $g$ and $Q$ holomorphic and $g, r$ nonvanishing on an open neighborhood of $\overline{\operatorname{int}(G)}$. By H2 and the Argument Principle, $\Delta_G \arg Q = 4\pi$, so $\Delta_G \arg y_0 = 2\pi$ and $y_0 = \sqrt{Q}$ is single-valued, holomorphic, and nonvanishing on an open annular neighborhood $A$ of $G$. Since $d/ds = (1/g)\,d/dz$ preserves holomorphy on $A$, induction on the WKB recursion shows every $y_k$ and hence $E = y_0 + y_2 + y_4$ is single-valued and holomorphic on $A$. (H3 is not needed for this.)
- **Loop independence:** Under H1, H2, and **H4**, A6 shows that every allowed loop encloses the exact same pair of zeros $\{-x_0, +x_0\}$ (the smallest positive real zero of $Q$ and its negative) and no other zeros of $Q, g^2, r$. Hence $E\,ds = E(z)g(z)\,dz$ is single-valued and holomorphic on $(\overline{\operatorname{int}(G)} \cup \overline{\operatorname{int}(G')}) \setminus [-x_0, x_0]$, so by Cauchy's theorem $\oint_G E\,ds = \oint_{G'} E\,ds$ (for the same branch of $y_0$). Without H4, H1–H3 alone do not rule out two loops enclosing different pairs of zeros of $Q$, and in $I_0 + I_2 + I_4 = \frac{\sigma_1}{2}\operatorname{Re}(\oint_G E\,ds)$, the sign $\sigma_1$ is also loop-independent only if $\operatorname{sgn}(E(x_+)/y_0(x_+))$ does not flip between $G$ and $G'$.

### A8 — **Hypotheses audit**
- **Missing (implicit) hypotheses:**
  1. $G$ must be a **simple** (Jordan) closed curve enclosing $0$.
  2. For A6 (and consistent sign of $I_0 + I_2 + I_4$ in A7): $E(x_+)/y_0(x_+) > 0$ (unless proved from H1–H4).
- **Not needed for the main inequality (Steps 1–4):**
  1. Symmetry of $G$ ($z \mapsto -z$, $z \mapsto \bar{z}$) and the open-quadrant placement of $P_1, \dots, P_4$ in H4 are only needed for Step 5 (the shortcut) and A6; Steps 1–4 only need $2n$ alternating monotone arcs.
  2. The exact zero count "2" in H2 can be any **even** count for Steps 1–4; the exact count 2 is needed for Step 5 ($y_0(-z) = -y_0(z)$) and A6–A7.
  3. $\delta > 0$ is not needed anywhere (including A6, since $Q(0) = \delta + c > 0$ for $\delta \ge 0$).
  4. H3 ($E \ne 0$ on $G$) is needed for Steps 1–4 ($E^{-1/2}, \rho/E$), but not for single-valuedness of $E$ in A7.
  5. Note that H5 ($J_j < \ln 3$) automatically implies $|d_j| \le (e^{J_j}-1)/2 < 1$, which guarantees $W_{12}, W_{23}, W_{34}, W_{41}$ are all nonzero (no separate non-vanishing hypothesis on $W_{jk}$ is needed).

---

## 4. Part B — Independent Code, Warm-ups, and Nine Cases

### Method & Verification
- Script: `/workspace/SQ1_part_b.py` (raw output: `/workspace/SQ1_part_b_output.txt`).
- WKB terms $y_0, \dots, y_4, E, E', E'', \rho$ are computed via exact truncated Taylor-series (jet) arithmetic of degree 9 in `mpmath` (zero finite-difference truncation error).
- Exact solutions $u_e, u_o$ are integrated from $z = 0$ to each $P_j$ along the straight ray via adaptive 28th-order Taylor stepping of $v_{zz} = (g_z/g)v_z + g^2 Q v$.
- Base run: `dps = 40`, `N_loop = 256`, 128 Gauss-Legendre nodes per arc (`n_panels = 8` × 16-pt GL).
- Refined run: `dps = 50`, `N_loop = 512`, 256 Gauss-Legendre nodes per arc (`n_panels = 16` × 16-pt GL).

### Warm-up W1 ($Q = A - k^2 s^2$, $A = 5, k = 2, R = 2.5, g = 1$, `dps = 40`, `N_loop = 256`)
- $\sigma_1 = +1$
- $I_0$ exact ($\pi A / (2k)$) $= 3.9269908169872415480783042290993786$
- $I_0$ computed $= 3.9269908169872415480783042290993786$
- $|I_0 - I_{0,\text{exact}}| = 9.18355 \times 10^{-41}$
- $|I_2| = 8.51989 \times 10^{-43}$ ($|\oint y_2\,ds| = 1.81789 \times 10^{-42}$)
- $|I_4| = 5.04467 \times 10^{-44}$ ($|\oint y_4\,ds| = 1.02525 \times 10^{-43}$)

### Warm-up W2 (Four Wronskians vs. Shortcut)
Across all 9 cases (at `dps = 50`), $|\Theta_{G,\text{full}} - \Theta_{G,\text{shortcut}}|$ is between $1.58 \times 10^{-51}$ and $1.50 \times 10^{-49}$ (exact to working precision).

### Nine Cases Summary Table (Refined Run: `dps = 50`, `N_loop = 512`, 256 GL nodes/arc)

All 9 cases have winding numbers $(w_Q, w_{g^2}, w_r) = (2, 0, 0)$ (verified by both unwrapped argument and contour integral), exactly **4** turning points in quadrants `[1, 2, 3, 4]`, $\sigma = [+1, -1, +1, -1]$, and satisfy **H1–H5** ($J_j < \ln 3 \approx 1.098612289$). By symmetry, $J_3 = J_1$, $J_4 = J_2$, $P_2 = -\overline{P_1}$, $P_3 = -P_1$, $P_4 = \overline{P_1}$.

| Case | $(c, m, \delta, \text{Loop})$ | $\min|E|$ | $P_1\;(t_1,\; z_1)$ | $J_1 = J_3$ | $J_2 = J_4$ | $I_0+I_2+I_4$ | $\Theta_G$ | True Error | Bound $B$ | $B/\text{err}$ | Status |
|---:|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---|
| 1 | $(0.5, 20, 0, \text{A})$ | `9.066935341` | `t=0.713531133642`, `0.5763812259+0.4989658963i` | `0.2015382926`* | `0.002509822582` | `-0.0211833676344357` | `-0.0214417061430116` | `2.58338508576e-4` | `0.119637223052`* | `463.10` | **HOLDS** |
| 2 | $(0.5, 40, 0, \text{A})$ | `17.9337725` | `t=0.713444222703`, `0.5764673016+0.4989527696i` | `0.006039097821` | `4.818272607e-5` | `-0.0109439089024309` | `-0.0109536447470552` | `9.73584462435e-6` | `0.00305737294972` | `314.03` | **HOLDS** |
| 3 | $(0.5, 80, 0, \text{A})$ | `35.68874092` | `t=0.713430879958`, `0.576480516+0.4989507531i` | `0.0001913574289` | `1.356863707e-6` | `-0.00551016162417545` | `-0.00551048844937129` | `3.26825195841e-7` | `9.63708803748e-5` | `294.87` | **HOLDS** |
| 4 | $(0.5, 160, 0, \text{A})$ | `71.271821` | `t=0.713428081503`, `0.5764832876+0.4989503302i` | `6.010059337e-6` | `4.154961085e-8` | `-0.00275965782883306` | `-0.0027596682658649` | `1.04370318398e-8` | `3.02581801974e-6` | `289.91` | **HOLDS** |
| 5 | $(1.0, 40, 0, \text{B})$ | `16.21696543` | `t=0.59099777744`, `0.5509869398+0.3697131722i` | `0.08225623897`* | `4.273158831e-5` | `-0.0116685469405023` | `-0.0117814972881896` | `1.12950347687e-4` | `0.0438342780584`* | `388.08` | **HOLDS** |
| 6 | $(1.0, 80, 0, \text{B})$ | `32.13180649` | `t=0.59094435339`, `0.5510422837+0.369707616i` | `0.00243481098` | `1.171487437e-6` | `-0.0060187122270745` | `-0.00602288845144593` | `4.17622437142e-6` | `0.00122021796296` | `292.18` | **HOLDS** |
| 7 | $(1.0, 160, 0, \text{B})$ | `64.03410129` | `t=0.590931210162`, `0.5510558995+0.3697062484i` | `7.633252652e-5` | `3.601514621e-8` | `-0.00303033004613574` | `-0.00303046886966022` | `1.38823524474e-7` | `3.81864559391e-5` | `275.07` | **HOLDS** |
| 8 | $(0.5, 80, 152.8, \text{A})$ | `37.74189005` | `t=0.708793593905`, `0.5810720395+0.4982304297i` | `6.206872941e-5` | `1.660244665e-6` | `3.05227393281841` | `3.05227379036007` | `1.42458341448e-7` | `3.18659328293e-5` | `223.69` | **HOLDS** |
| 9 | $(1.0, 80, 216.1, \text{B})$ | `35.25348956` | `t=0.586713377185`, `0.5554299381+0.3692531826i` | `0.0008769576426` | `1.462459577e-6` | `3.06999179813696` | `3.069990854103` | `9.44033953265e-7` | `0.000439498616106` | `465.55` | **HOLDS** |

*\*Note on Cases 1 and 5:* $|\rho/E|$ has a sharp near-zero/cusp on arc $G_1$, so we additionally checked $J_1, B$ with 1024 Gauss-Legendre nodes (`dps = 40`):
- Case 1 (1024 GL): $J_1 = 0.201525942259$, $J_2 = 0.00250982258242$, $B = 0.119628719868$.
- Case 5 (1024 GL): $J_1 = 0.082275192521$, $J_2 = 4.27315883071 \times 10^{-5}$, $B = 0.043845028298$.

### Refinement Deltas (Base `dps=40, N=256, 128 GL` $\to$ Refined `dps=50, N=512, 256 GL`) & W2 Check

| Case | $\Delta(I_0+I_2+I_4)$ | $\Delta\Theta_G$ | $\Delta(\text{err})$ | $\max\Delta J_j$ | $\Delta B$ | $|\Theta_{\text{full}} - \Theta_{\text{short}}|$ |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | `4.946e-18` | `2.189e-41` | `4.946e-18` | `2.685e-5` | `1.848e-5` | `3.25743e-51` |
| 2 | `1.752e-19` | `7.854e-41` | `1.752e-19` | `2.465e-10` | `1.244e-10` | `4.00915e-51` |
| 3 | `5.670e-21` | `3.503e-40` | `5.670e-21` | `1.431e-12` | `7.155e-13` | `1.57651e-51` |
| 4 | `2.047e-22` | `1.465e-39` | `2.047e-22` | `3.779e-14` | `1.890e-14` | `6.17033e-51` |
| 5 | `2.702e-16` | `2.203e-41` | `2.702e-16` | `6.381e-6` | `3.619e-6` | `9.89758e-51` |
| 6 | `1.338e-17` | `2.583e-40` | `1.338e-17` | `2.176e-11` | `1.092e-11` | `2.13508e-50` |
| 7 | `2.864e-18` | `7.772e-40` | `2.864e-18` | `4.780e-13` | `2.390e-13` | `7.64244e-51` |
| 8 | `6.418e-21` | `9.393e-40` | `6.418e-21` | `2.162e-9` | `1.081e-9` | `6.94919e-50` |
| 9 | `1.544e-17` | `1.021e-39` | `1.544e-17` | `9.191e-12` | `4.601e-12` | `1.49675e-49` |

(Also note: $I_0 > 0$ in all 9 cases, including Cases 1–7 with $\delta = 0$, while $I_0 + I_2 + I_4 < 0$ in Cases 1–7 because $I_2 < 0$ dominates $I_0$ when $\delta = 0$.)

---

## 5. Part C — Counterexample Search

Scripts and raw outputs: `/workspace/SQ1_part_c.py` → `/workspace/SQ1_part_c_output.txt` (random search, 50-digit verification, active minimization); `/workspace/SQ1_h6_search.py` → `/workspace/SQ1_h6_output.txt` (H6-failure search); `/workspace/SQ1_a6_check.py` → `/workspace/SQ1_a6_output.txt` (A6 candidate check).

**Terminology.** The Part C code additionally records **H6: $E(x_+)/y_0(x_+) > 0$** (the sign condition identified in A6). H6 is *not* one of the hypotheses H1–H5 of the SQ1 file; it is an extra condition used by the code. Every valid setting below satisfied H1–H5, so every valid setting counts for the bound test of Section 7.

### 5.1 Phase 1 — Random search

- Seed: `20261222`; workers: `8`.
- Parameter ranges: $c \in [0.1, 3]$, $\beta \in [0.2, 3]$, $m \in [5, 200]$, $\delta$ from $0$ up to just below the value where H2 fails; loop $z(t) = \exp(p_0 + p_1\cos 2t + p_2\cos 4t)\,e^{it}$.
- Screening: NumPy complex128 screen on $N=256$, then mpmath at `dps = 25`, `N_loop = 512`.
- **Total tries: `6592`** (well above the 500 required).
- **Total meeting H1–H6: `310`.**
- **Rejection breakdown:** `{'H1': 4481, 'H4': 1479, 'H5': 238, 'H2': 84}` (sum `6282`; $310 + 6282 = 6592$).
- Screening-flagged valid settings (wErr > 1e-6, dTheta > 1e-3, or needed dps_ode > 60): `0`.
- Screening $B/\text{error}$ range: min=`147.398083`, median=`16786.089142`, max=`11899070608.105097`.
- Max $J_j$ distribution: max=`1.056803` (ln 3 = `1.098612`), count(max_J > 0.5)=`34`, count(max_J > 0.8·ln 3)=`13`.
- Apparent violations or $B/\text{error} < 1.5$ in screening: `0`.
- Phase 1 runtime: `1819.57s`.

### 5.2 Phase 2 — 50-digit verification of all 310 valid random settings

- Settings: `dps = 50`, `N_loop = 512`, `4x64 = 256` GL points per arc, $\Theta_G$ from the full 4-Wronskian computation, cross-checked against the shortcut.
- Result: **310/310** verified, **310 HOLDS**, **0 REJECTED**, **0 VIOLATED**. Across the 310, the largest $|\Theta_{\text{full}} - \Theta_{\text{shortcut}}|$ (`dTheta`) was `4.78959e-48`; the printed H6 values ranged from `0.980771226449` to `1.03649093806` (all positive).
- No 70-digit re-check was triggered (the code runs one automatically only if a 50-digit result is violated).
- Phase 2 runtime: `4602.44s`.
- Smallest verified random-search ratio: **$B/\text{error} = 146.451867926$** at `Rand#1 (try 4312)`: $c=0.223580$, $\beta=1.117487$, $m=114.882968$, $\delta=1499.218486$, $p_0=-0.403141$, $p_1=0.395893$, $p_2=-0.032491$.

**Top 20 smallest $B/\text{error}$ (50-digit verified; exact printed values):**

| Rank | Label | Status | B/error | error | B | max J_j | dTheta (full vs shortcut) | H6 | Parameters |
|---:|---|---|---:|---:|---:|---:|---:|---:|---|
| 1 | Rand#1 (try 4312) | HOLDS | `146.451867926` | `1.5514700126727e-5` | `0.0022721568138634` | `0.004518` | `8.55285e-50` | `1.01237687886` | `(c=0.223580, beta=1.117487, m=114.882968, delta=1499.218486, p0=-0.403141, p1=0.395893, p2=-0.032491)` |
| 2 | Rand#2 (try 6176) | HOLDS | `153.450854706` | `0.00074322055390282` | `0.11404782923119` | `0.185849` | `7.48374e-50` | `1.03649093806` | `(c=0.114543, beta=2.418005, m=36.604862, delta=19.823514, p0=-0.415349, p1=0.114787, p2=-0.098215)` |
| 3 | Rand#3 (try 5879) | HOLDS | `171.59035928` | `2.2367333969258e-5` | `0.0038380188719158` | `0.007484` | `4.27642e-50` | `1.01445877327` | `(c=1.035450, beta=2.381343, m=94.197016, delta=1922.522920, p0=-0.922652, p1=0.611529, p2=-0.109125)` |
| 4 | Rand#4 (try 4171) | HOLDS | `190.439892059` | `8.3320758504821e-5` | `0.015867596255926` | `0.029671` | `0.0` | `1.02226708766` | `(c=0.242264, beta=1.022763, m=34.274936, delta=128.533052, p0=-0.394516, p1=0.492865, p2=-0.099679)` |
| 5 | Rand#5 (try 140) | HOLDS | `196.472873853` | `1.8619115861361e-8` | `3.6581512018804e-6` | `0.000006` | `4.27642e-49` | `1.00098383698` | `(c=0.503788, beta=1.568896, m=166.375999, delta=3629.383477, p0=-0.682350, p1=0.608598, p2=-0.120440)` |
| 6 | Rand#6 (try 3131) | HOLDS | `198.36864447` | `3.6199935558523e-5` | `0.007180932146653` | `0.014062` | `3.84878e-49` | `1.01692733231` | `(c=0.114105, beta=0.572301, m=44.872941, delta=208.148586, p0=-0.114837, p1=0.489269, p2=-0.101793)` |
| 7 | Rand#7 (try 1171) | HOLDS | `248.949190069` | `2.1970093767749e-6` | `0.0005469437049222` | `0.000842` | `8.55285e-50` | `1.00620601594` | `(c=0.290837, beta=1.614813, m=78.562359, delta=456.652866, p0=-0.670554, p1=0.516282, p2=-0.064768)` |
| 8 | Rand#8 (try 971) | HOLDS | `273.17490111` | `3.3722409281445e-6` | `0.00092121158206403` | `0.001815` | `2.56585e-49` | `1.00734074436` | `(c=0.221900, beta=0.631849, m=55.269282, delta=508.299568, p0=-0.175790, p1=0.453123, p2=-0.071417)` |
| 9 | Rand#9 (try 5994) | HOLDS | `275.816559868` | `1.1701023798483e-5` | `0.0032273361310253` | `0.005948` | `8.55285e-50` | `1.01145815255` | `(c=0.436466, beta=0.495530, m=38.072095, delta=534.284314, p0=-0.192743, p1=0.521023, p2=0.061887)` |
| 10 | Rand#10 (try 3871) | HOLDS | `352.998869196` | `5.8085214385553e-7` | `0.00020504014995095` | `0.000356` | `2.13821e-49` | `1.00360514547` | `(c=0.210847, beta=1.006592, m=109.954107, delta=1220.537996, p0=-0.362957, p1=0.268876, p2=0.099171)` |
| 11 | Rand#11 (try 96) | HOLDS | `391.830546246` | `0.00019344214510293` | `0.075796541382744` | `0.100855` | `0.0` | `1.02709808726` | `(c=0.141262, beta=1.189294, m=37.201081, delta=73.875394, p0=-0.447686, p1=0.321888, p2=0.090026)` |
| 12 | Rand#12 (try 3239) | HOLDS | `402.888231942` | `5.4747258257698e-6` | `0.0022057026083092` | `0.002923` | `1.49675e-49` | `1.00883439042` | `(c=0.187973, beta=2.121957, m=95.609300, delta=324.115966, p0=-0.776411, p1=0.409280, p2=0.013339)` |
| 13 | Rand#13 (try 4675) | HOLDS | `408.630393746` | `3.5243525828491e-5` | `0.014401575836301` | `0.018720` | `2.13821e-50` | `1.01824228961` | `(c=0.344393, beta=1.308372, m=29.433609, delta=85.226804, p0=-0.593568, p1=0.554709, p2=-0.077332)` |
| 14 | Rand#14 (try 5580) | HOLDS | `415.358759985` | `9.677922553392e-5` | `0.040198099110121` | `0.058835` | `8.55285e-50` | `1.02302097594` | `(c=0.115668, beta=2.430021, m=78.276457, delta=118.254624, p0=-0.677227, p1=0.139709, p2=0.130091)` |
| 15 | Rand#15 (try 1069) | HOLDS | `426.704120374` | `0.00059796728652706` | `0.2551551050097` | `0.316852` | `1.06911e-49` | `1.02916963989` | `(c=0.312522, beta=0.767331, m=19.135854, delta=67.157919, p0=-0.408721, p1=0.503259, p2=0.050667)` |
| 16 | Rand#16 (try 2752) | HOLDS | `435.58583724` | `1.2625593004546e-5` | `0.005499529499538` | `0.008771` | `6.41464e-50` | `1.01197768232` | `(c=0.343553, beta=2.859518, m=97.607522, delta=509.933605, p0=-0.843471, p1=0.237909, p2=0.092381)` |
| 17 | Rand#17 (try 799) | HOLDS | `436.987655205` | `4.5783409717726e-8` | `2.0006784859855e-5` | `0.000031` | `2.56585e-49` | `1.00156763876` | `(c=0.881165, beta=1.567833, m=137.457492, delta=4435.937871, p0=-0.818033, p1=0.645700, p2=-0.005836)` |
| 18 | Rand#18 (try 3) | HOLDS | `452.766030793` | `1.3293882631127e-6` | `0.00060190184727184` | `0.001199` | `6.84228e-49` | `1.005904103` | `(c=0.298160, beta=0.380142, m=79.311447, delta=2250.085824, p0=0.051192, p1=0.451739, p2=0.049915)` |
| 19 | Rand#19 (try 3867) | HOLDS | `465.583038303` | `3.9152401615233e-5` | `0.018228694100888` | `0.033725` | `4.27642e-50` | `1.01877962146` | `(c=0.251767, beta=0.593190, m=19.945978, delta=67.512622, p0=-0.010010, p1=0.353906, p2=-0.139124)` |
| 20 | Rand#20 (try 2623) | HOLDS | `475.493858759` | `2.6794247943896e-6` | `0.00127405003474` | `0.001602` | `1.71057e-49` | `1.00691741262` | `(c=0.593967, beta=2.324939, m=115.155587, delta=1621.395297, p0=-0.733875, p1=0.312154, p2=-0.027921)` |

(The next-smallest ratio after these 20 is `499.452894036`, `Other (try 6516)`.)

### 5.3 Phases 3 and 4 — Active minimization of $B/\text{error}$

Phase 3: Nelder–Mead (SciPy) on the 25-digit screening objective (`dps = 25`, `N_loop = 512`, `n_gl = 24`), at most `120` evaluations per start, run in parallel from **7** starting points chosen from the random search (the 5 smallest screening ratios, the smallest-ratio setting with max $J_j > 0.7$, and the smallest-ratio setting with $m > 30$). Every start used all `120` evaluations. Phase 3 runtime: `1960.07s`.

Phase 4: each optimized point re-verified at `dps = 50`, `N_loop = 512`, 256 GL points per arc, full 4-Wronskian. Phase 4 runtime: `129.88s`.

| Starting point | Initial $B/\text{error}$ (50-digit, Phase 2) | Minimized screening $B/\text{error}$ (Phase 3) | 50-digit verified $B/\text{error}$ (Phase 4) | Phase 4 status | dTheta | Optimized parameters (c, β, m, δ, p0, p1, p2) |
|---|---:|---:|---:|---|---:|---|
| OptStart#1_try4312 | `146.451867926` | `107.099259` | `107.525301855` | HOLDS | `3.42114e-49` | `0.18858008, 1.37797900, 179.02509299, 1963.95380132, -0.30874766, 0.31701549, -0.14789234` |
| OptStart#2_try6176 | `153.450854706` | `95.160489` | **`95.8437885672`** | HOLDS | `1.18938e-49` | `0.10004023, 2.77551085, 53.67412444, 14.34224789, -0.45341902, 0.12932847, -0.11401679` |
| OptStart#3_try5879 | `171.59035928` | `144.490496` | `147.305815481` | HOLDS | `8.55285e-50` | `0.83596997, 2.17651383, 103.26631800, 2166.97947939, -0.84663013, 0.61896609, -0.15042692` |
| OptStart#4_try4171 | `190.439892059` | `134.226300` | `136.141413292` | HOLDS | `1.06911e-49` | `0.24084843, 1.02068327, 35.75950820, 134.91973410, -0.29992193, 0.47855181, -0.16649781` |
| OptStart#5_try140 | `196.472873853` | `118.775294` | `120.854217776` | HOLDS | `5.98699e-49` | `0.49818546, 1.67815056, 172.44276368, 4771.76123744, -0.67191528, 0.62728591, -0.20405120` |
| OptStart#LargeM_try3131 | `198.36864447` | `114.451448` | `115.948145129` | HOLDS | `1.71057e-49` | `0.13342442, 0.54319177, 44.03482724, 209.09694786, 0.04386199, 0.47679318, -0.19323574` |
| OptStart#HighJ_try4168 | `747.637906965` | `512.146268` | `512.146267551` | HOLDS | `5.88008e-50` | `0.72574912, 2.74357291, 190.74789519, 317.71123464, -1.88274402, -0.07361397, 0.13707523` |

Additional Phase 4 details for the best point, `Opt(OptStart#2_try6176)`: error=`6.2067125312454e-5`, B=`0.0059487484354187`, maxJ=`0.009798`, $I_0+I_2+I_4$ = `0.89288144797873004`, $\Theta_G$ = `0.892819380853417586`, H6=`1.02271662211`, min|E|=`7.91061`, $J_j$ = `['0.0020240425441985', '0.0097979049231166', '0.0020240425441985', '0.0097979049231166']`.

- **7/7 optimized points HOLDS; 0 rejected; 0 violated** at 50 digits. No 70-digit check was triggered.
- **Smallest overall $B/\text{error}$ achieved: `95.8437885672`**, at the optimized point from `OptStart#2_try6176` ($c=0.10004023$, $\beta=2.77551085$, $m=53.67412444$, $\delta=14.34224789$, $p_0=-0.45341902$, $p_1=0.12932847$, $p_2=-0.11401679$). This is well above 1: the bound still exceeds the error by nearly two orders of magnitude.
- Total Part C runtime (`SQ1_part_c.py`, Phases 1–4): `8512.08s`.

### 5.4 Separate H6-failure search (`SQ1_h6_search.py`, seed `20261223`)

Goal: find any simple symmetric closed curve enclosing 0 that meets H1–H4 while H6 fails ($E(x_+)/y_0(x_+) < 0$). Five loop families were tested: `exp3` (the $p_0,p_1,p_2$ family), `exp5` (adds $\cos 6t, \cos 8t$), `superellipse`, `pinched_polar`, `fourier_xy`.

| Family | Stage-1 tried | Stage-1 H1–H3 & H6<0 | Stage-1 min turning pts | Stage-1 H4 pass | Dual-flip tried | Dual-flip H1–H3 (& H6<0) | Dual-flip min turning pts | Dual-flip H4 pass | 50-digit genuine |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| exp3 | 1500 | 602 | 8 | 0 | 1000 | 166 | 12 | 0 | 0 |
| exp5 | 1500 | 565 | 8 | 0 | 1000 | 179 | 12 | 0 | 0 |
| superellipse | 1500 | 605 | 8 | 0 | 1000 | 154 | 12 | 0 | 0 |
| pinched_polar | 1500 | 353 | 8 | 0 | 1000 | 165 | 12 | 0 | 0 |
| fourier_xy | 1500 | 530 | 8 | 0 | 1000 | 174 | 12 | 0 | 0 |
| **Total** | **7500** | **2655** | **8** | **0** | **5000** | **838** | **12** | **0** | **0** |

- **Total trials: `12,500`**; **`3,493`** settings passed H1–H3 with H6 < 0 (`2655` + `838`); **`0`** of them satisfied H4 (exactly 4 turning points). The smallest turning-point count among H1–H3 & H6<0 settings was **8** in stage 1 and **12** in the targeted dual-flip stage.
- `TOTAL GENUINE H1-H4 LOOPS WITH H6 < 0 VERIFIED AT 50 DIGITS: 0` (stage 1, `31.55s`); `PHASE 2 GENUINE H1-H4 LOOPS WITH H6 < 0 VERIFIED AT 50 DIGITS: 0` (dual-flip, `24.96s`).

### 5.5 `SQ1_a6_check.py` — A6 candidate loop

Checked at `dps=50`, `N_loop=1024`: $c=0.2$, $\beta=1.0$, $m=5.0$, $\delta=0.1$, $p_0=-1.537643566$, $p_1=-0.25$, $p_2=0.0$.
- Winding numbers: Q=`2.0`, g²=`-7.34633e-53`, r=`6.39997e-53` (H1, H2 hold); min |E| = `10.22741162` (H3 holds).
- **Turning points: `12`** (3 per quadrant), so **H4 fails** and the loop is NOT APPLICABLE to A6 or the bound.
- $E(x_+)/y_0(x_+)$ = `-2.116721561e+15`; $I_0 = (\sigma_1/2)\operatorname{Re}(\oint y_0 ds)$ = `-0.141958700240898` (< 0); $J_1..J_4$ = `8.355037e+10, 1.0656047e+10, 20790199.0, 3.6781968e+11` (H5 fails too).
- Note: the docstring of `SQ1_a6_check.py` says the loop confirms $I_0 < 0$ "while delta > 0 and H1-H4 all hold", but its own output shows 12 turning points. So this loop is **not** a counterexample to A6; it agrees with the H6 search, where every H6 < 0 loop found had at least 8 turning points.

### 5.6 Part C conclusion

No violation of $|\Theta_G - (I_0+I_2+I_4)| \le B$ was found among 310 verified random settings or 7 actively minimized points. The smallest verified ratio is $B/\text{error} = 95.8437885672$. Because no apparent violation appeared at 50 digits, the 70-digit / doubled-resolution genuineness check of Section 7 was not needed.

---

## 6. What Was Not Checked

- Loops outside the family $z(t) = \exp(p_0 + p_1\cos 2t + p_2\cos 4t)\,e^{it}$ were not tested against the **bound** itself (the bound search varied only $p_0, p_1, p_2$). The other four families were used only in the H6-failure search.
- The Nelder–Mead searches are local and capped at 120 evaluations each; they do not rule out a smaller ratio elsewhere in parameter space.
- No 70-digit re-verification was run in Part C, because nothing was violated at 50 digits.
- For A6, no proof was found that H1–H4 alone force $E(x_+)/y_0(x_+) > 0$; the H6 search is numerical evidence only.
- The reference values mentioned in Section 3 of the SQ1 file were not available to us and were not compared.

---

## 7. Software Versions, Precision, and Run Times

- Python: `3.13.5`; `mpmath`: `1.3.0`; `numpy`: `2.5.5` (all printed by `SQ1_part_c.py`). SciPy `1.18.1` (Nelder–Mead; version from `scipy.__version__`).
- Part B: `dps = 40` (base, N=256, 128 GL/arc) and `dps = 50` (refined, N=512, 256 GL/arc); extra 1024-GL check for Cases 1 & 5.
- Part C screening: NumPy complex128 (N=256) + mpmath `dps = 25`, `N_loop = 512`, `n_gl = 24`.
- Part C verification (Phases 2 and 4): `dps = 50`, `N_loop = 512`, `n_gl = 64` × 4 sub-panels = 256 GL points per arc, full 4-Wronskian $\Theta_G$. Built-in 70-digit fallback (`dps = 70`, `N_loop = 1024`, `n_gl = 128`) was never triggered.
- A6 check: `dps = 50`, `N_loop = 1024`. H6 search: N=512 screening, 50-digit mpmath verification of any H4 pass.
- Run times (printed):
  - Part B: `978.19s`; extra 1024-GL check `53.14s`.
  - Part C Phase 1: `1819.57s`; Phase 2: `4602.44s`; Phase 3: `1960.07s`; Phase 4: `129.88s`; **total `8512.08s`**.
  - H6 search: `31.55s` + `24.96s`.
- Files: `/workspace/SQ1_REPORT.md`, `/workspace/SQ1_part_b.py`, `/workspace/SQ1_part_b_output.txt`, `/workspace/SQ1_a6_check.py`, `/workspace/SQ1_a6_output.txt`, `/workspace/SQ1_part_c.py`, `/workspace/SQ1_part_c_output.txt`, `/workspace/SQ1_part_c_phase1.json`, `/workspace/SQ1_h6_search.py`, `/workspace/SQ1_h6_output.txt`.

---

## 8. Independence Statement

> I used only the SQ1 file, standard libraries and the publications cited here. I used no connector, drive, repository, saved memory or material from other chats. Every number in this report was printed by code that I ran.

Visibility disclosure (same as for Parts A & B): only `/workspace/SQ1_loop_bound_review.md` and our own `SQ1_*` files were opened. No connectors, drives, repositories, saved memory, web search or material from other chats were used. A `/workspace/SQ1_diag/` folder holding earlier `SQ1_*` diagnostic scripts and logs from the Part C development was visible in directory listings but was not opened or used.
