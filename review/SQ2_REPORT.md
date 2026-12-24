# SQ2 Independent Adversarial Review — Parts A & B

## 1. Verdict
**GAP FOUND**

No fatal mathematical error was found in Section 5 (or Section 4), and all computational checks in Part B (B1–B5) succeeded consistently. However, Section 5 contains five **FIXABLE GAPS** and four **WORDING** omissions in its written proofs.

---

## 2. Problems First

1. **[FIXABLE GAP — Section 5.3]** $\xi(z)$ is introduced as *"the integral of $E\,ds$ in the open first quadrant"*, which is **not** globally single-valued on the entire open first quadrant $Q_1$ because $Q, g^2, r$ can have zeros in $Q_1$ outside $G$ (for instance, on the B5 surface, $g^2(0.5531+0.1860i)=0$ and $Q(0.0420+0.1667i)=0$). Moreover, $E$ has non-integrable algebraic poles at $x_0$ ($y_2 \sim (s-s_0)^{-5/2}$, $y_4 \sim (s-s_0)^{-11/2}$), so $\xi$ cannot be defined as $\int_{x_0}^z E\,ds$. **Fix:** define $\xi$ on the simply connected zero-free domain $\operatorname{int}(G) \cap Q_1$ as an antiderivative of $E\,ds$ normalized by $\operatorname{Re}\xi = 0$ on $(x_0, x_+)$, and along $C$ by analytic continuation up to its first exit from $\operatorname{int}(G)$ (which is all the proof uses).
2. **[FIXABLE GAP — Section 5.1]** The one-sentence proof omits why reflection in an axis reverses the orientation of $G$ ($z \mapsto \bar{z}$ maps $\operatorname{wind}(G, 0) = +1$ to $-1$) and why an orientation-reversing homeomorphism of $S^1$ has exactly two fixed points.
3. **[FIXABLE GAP — Section 5.2]** States without proof that $x_0$ is the smallest positive zero of $Q$ (which follows from 5.1 giving $(-x_+, x_+) \subset \operatorname{int}(G)$, H2, and $Q(0) \neq 0$ by evenness) and omits why $y_0 = \sqrt{Q}$ (and hence $y_2, y_4, E\,ds$) is single-valued on $\operatorname{int}(G) \setminus [-x_0, x_0]$ (the winding of $Q$ around $[-x_0, x_0]$ is $2$, so $\sqrt{Q}$ has integer winding $1$).
4. **[FIXABLE GAP — Section 5.5]** If $\hat{H}_j = 0$ (so $\hat{J}_j = 0$), the expression $f(\hat{J}_j)/\hat{J}_j$ is $0/0$. One must assume $\hat{H}_j > 0$ or interpret $f(0)/0 := f'(0) = 1/2$.
5. **[FIXABLE GAP — Section 5.6(d)]** Does not explicitly require that at least one piece lies strictly *before* the sign-change run (covering $t = 0$) and at least one piece lies strictly *after* the run (covering $t = \pi/2$), which is needed to guarantee $P_1$ lies in the *open* first quadrant $(0, \pi/2)$, nor does it state the symmetry step extending H4 from $[0, \pi/2]$ to all four quadrants.
6. **[WORDING — Section 5.6(c)]** Valid for complex-valued $f$ of a real variable $t$, but omits the justification (componentwise Lagrange remainder on $\operatorname{Re}f, \operatorname{Im}f$ for rectangular boxes, or integral remainder for any convex enclosure $F_n$), which is nontrivial because the naive single-point complex mean-value theorem fails.
7. **[WORDING — Section 5.6(b)]** Valid for rectangular interval boxes $B$ with $0 \notin B$ (convexity forces $B$ into an open half-plane through $0$, so $|\Delta\arg f| < \pi$), provided the interval ratio $f(\text{end})/f(\text{start})$ is also verified not to straddle the principal-argument branch cut $(-\infty, 0]$.
8. **[WORDING — Section 5.4(b)]** Implicitly assumes $Q(s) = -a(s - s_0)$ with $a > 0$ ($Q < 0$ to the right of $x_0$ as in 5.3) and that the $60^\circ$ ray is in the $s$-plane ($\arg(s - s_0) = \pi/3$).
9. **[WORDING — Section 5.6(e)]** Omits stating the symmetry factor of $2$ (half-arcs in $[0, \pi/2]$ doubled to full arcs $G_1, G_4$, with $J_3 = J_1$ and $J_2 = J_4$).

---

## 3. Part A — Item-by-Item Audit

### 5.1 Axis crossings — **INCOMPLETE** (FIXABLE GAP)
- **Conclusion:** Correct.
- **Derivation:** Since $G$ is a smooth simple closed loop around $0$ run anticlockwise, $\operatorname{wind}(G, 0) = +1$. Complex conjugation $z \mapsto \bar{z}$ maps $G$ homeomorphically onto itself (by symmetry of $G$) and sends $\operatorname{wind}(G, 0) = +1$ to $\operatorname{wind}(\bar{G}, 0) = -1$, so it induces an orientation-reversing homeomorphism $\phi: S^1 \to S^1$. Lifting $\phi$ to a continuous strictly decreasing map $\tilde{\phi}: \mathbb{R} \to \mathbb{R}$ with $\tilde{\phi}(\theta + 2\pi) = \tilde{\phi}(\theta) - 2\pi$, the continuous strictly decreasing function $\psi(\theta) = \tilde{\phi}(\theta) - \theta$ satisfies $\psi(\theta + 2\pi) = \psi(\theta) - 4\pi$. By the Intermediate Value Theorem, $\psi(\theta)$ crosses $0 \pmod{2\pi}$ at exactly two points modulo $2\pi$, so $\phi$ has exactly two fixed points on $S^1$. The fixed points of $z \mapsto \bar{z}$ on $G$ are precisely $G \cap \mathbb{R}$. Since $0 \notin G$ and $G$ is symmetric under $z \mapsto -z$, these two points are $\pm x_+$ with $x_+ > 0$. Applying the identical argument to reflection in the imaginary axis $z \mapsto -\bar{z}$ gives $G \cap i\mathbb{R} = \{\pm i y_+\}$ with $y_+ > 0$.
- **Why incomplete:** The text asserts the conclusion in one sentence without proving that reflection reverses orientation of $G$ or that an orientation-reversing involution of $S^1$ has exactly two fixed points.

### 5.2 Independence of the loop (A1) — **INCOMPLETE** (FIXABLE GAP)
- **Conclusion:** Correct.
- **Derivation (answering A1):**
  1. *Same zeros $\pm x_0$:* By 5.1, $G \cap \mathbb{R} = \{\pm x_+\}$ and $0 \in \operatorname{int}(G)$, so the open interval $(-x_+, x_+)$ (the connected component of $\mathbb{R} \setminus \{\pm x_+\}$ containing $0$) lies inside $\operatorname{int}(G)$. By H2 and 4.3, $Q$ has exactly two zeros inside $G$, namely $\pm x_0$ with $0 < x_0 < x_+$. Any positive zero $x' < x_0$ would also lie in $(-x_+, x_+) \subset \operatorname{int}(G)$, contradicting H2. Also $Q(0) \neq 0$, because $Q$ is even so a zero at $0$ would have multiplicity $\ge 2$, contradicting $0 < x_0$ and H2. Thus $x_0$ is the smallest positive zero of $Q$, independent of $G$.
  2. *One thin loop inside both interiors:* Since $[-x_0, x_0]$ is compact and contained in the open set $\operatorname{int}(G_1) \cap \operatorname{int}(G_2)$, there exists $\epsilon > 0$ such that the $\epsilon$-neighborhood $U_\epsilon([-x_0, x_0]) \subset \operatorname{int}(G_1) \cap \operatorname{int}(G_2)$. Hence a smooth symmetric thin loop around $[-x_0, x_0]$ lies inside both interiors.
  3. *Single-valuedness of $E\,ds$:* By H1, $r \neq 0$ and $g^2 \neq 0$ on $\overline{\operatorname{int}(G)}$. Since $\operatorname{int}(G)$ is simply connected (Jordan Curve Theorem), $g = \sqrt{g^2}$ with $g(0) = 1$ is single-valued and analytic on $\operatorname{int}(G)$, and $Q$ is analytic on $\operatorname{int}(G)$. On the doubly connected annulus $\operatorname{int}(G) \setminus [-x_0, x_0]$, $Q$ has no zeros and has winding number $2$ around $[-x_0, x_0]$ (by H2). Therefore $y_0 = \sqrt{Q}$ has integer winding number $1$ around $[-x_0, x_0]$ and is single-valued and analytic on $\operatorname{int}(G) \setminus [-x_0, x_0]$ (with the unique branch determined by $I_0 > 0$). By Section 2's recurrence, $y_k$ ($k \ge 1$) are rational combinations of $y_0$, $g^{-1}$, and derivatives of $Q$, so they have no additional singularities off $[-x_0, x_0]$. Thus $y_0\,ds, y_2\,ds, y_4\,ds$, and $E\,ds$ are single-valued and analytic on $\operatorname{int}(G) \setminus [-x_0, x_0]$, and Cauchy's theorem equates each loop integral to the integral over the common thin loop.
- **Why incomplete:** Both the proof that $x_0$ is the smallest positive zero and the winding argument for single-valuedness of $y_0 = \sqrt{Q}$ off $[-x_0, x_0]$ are omitted.

### 5.3 Criterion for H6 (A2, A3) — **INCOMPLETE** (FIXABLE GAP)
- **Conclusion:** Correct once the domain of $\xi$ is properly restricted.
- **Derivation (answering A2):**
  1. *Domain and single-valuedness of $\xi$:* $\xi$ is **not** globally single-valued on the entire open first quadrant $Q_1$, because $Q, g^2, r$ can vanish in $Q_1$ outside $G$. Also $E$ has non-integrable poles at $x_0$ ($y_2 \sim (s-s_0)^{-5/2}$, $y_4 \sim (s-s_0)^{-11/2}$), so $\xi$ cannot be defined as $\int_{x_0}^z E\,ds$. However, for any loop $G$ satisfying H1–H2, 5.1 implies $G \cap \overline{Q_1}$ is a single simple arc from $x_+$ to $i y_+$, so $\operatorname{int}(G) \cap Q_1$ is simply connected and free of zeros of $Q, g^2, r$. Hence $E\,ds$ has a single-valued analytic antiderivative $\xi$ on $\operatorname{int}(G) \cap Q_1$ (extending analytically across $G \cap \overline{Q_1}$, $(x_0, x_+)$, and $(0, i y_+)$), unique up to an additive constant whose real part is fixed by $\operatorname{Re}\xi = 0$ on $(x_0, x_+)$. Along $C$, $\xi$ is defined by analytic continuation from near $x_0$ up to its first exit from $\operatorname{int}(G)$.
  2. *Constant $\operatorname{Re}\xi$ on both axes and value $K$:* On $(x_0, x_+)$, $Q < 0$, $g > 0$, $y_0 = +i\sqrt{|Q|}$, $E \in i\mathbb{R}$ (by 4.2, $E(\bar{z}) = -\overline{E(z)}$), and $ds = g\,dx \in \mathbb{R}$, so $E\,ds \in i\mathbb{R}$ and $\operatorname{Re}\xi$ is constant ($= 0$). On $(0, i y_+)$, $z = iy$ satisfies $\bar{z} = -z$; by 4.2, $E(iy) = -E(-iy) = -E(\overline{iy}) = \overline{E(iy)} \in \mathbb{R}$ and $g(iy) \in \mathbb{R}$, while $dz = i\,dy \in i\mathbb{R}$, so $E\,ds \in i\mathbb{R}$ and $\operatorname{Re}\xi$ is constant. By the symmetries $E(-z) = -E(z)$ and $E(\bar{z}) = -\overline{E(z)}$, the four quarters of $G$ contribute $(A+iB) + (A-iB) + (A+iB) + (A-iB) = 4A$ to $\oint_G E\,ds$, where $A = \operatorname{Re}\int_{x_+}^{i y_+} E\,ds$. Since $I_0 + I_2 + I_4 = \frac{1}{2}\oint_G E\,ds = 2A$, we obtain $\operatorname{Re}\xi(i y_+) = A = (I_0 + I_2 + I_4)/2 = K$. Moreover, continuing $y_0 = +i\sqrt{|Q|}$ from $(x_0, x_+)$ around $x_0$ in the upper half-plane gives $y_0 = -\sqrt{Q}$ on the top of $(-x_0, x_0)$ and $+\sqrt{Q}$ on the bottom, so the anticlockwise loop integral is $\oint_G y_0\,ds = +2\int_{-x_0}^{x_0} \sqrt{Q}\,ds > 0$, matching the $I_0 > 0$ branch.
  3. *Sign of $h(0)$ and crossing behavior:* At $t = 0$, $z(0) = x_+$ and $z'(0) = i v$ with $v > 0$ (vertical tangent by conjugation symmetry, upward by anticlockwise orientation). Thus
     $$h(0) = \operatorname{Re}\!\big(E(x_+) g(x_+) i v\big) = -\frac{E(x_+)}{y_0(x_+)}\sqrt{|Q(x_+)|}\,g(x_+)\,v.$$
     If $E(x_+)/y_0(x_+) < 0$, then $h(0) > 0$, so $\operatorname{Re}\xi$ rises as $G$ leaves $x_+$. By H4, $h$ changes sign once in $(0, \pi/2)$ (at $P_1$), so $\operatorname{Re}\xi$ rises monotonically from $0$ to a maximum at $P_1$ and falls monotonically to $K$ at $i y_+$; hence $\operatorname{Re}\xi \ge \min(0, K)$ on all of $G \cap \overline{Q_1}$. Since $C \subset Q_1$ starts at $x_0 \in \operatorname{int}(G)$ and ends outside $\overline{\operatorname{int}(G)}$, let $u_1 = \inf\{u > 0 : C(u) \notin \operatorname{int}(G)\}$. Because $\operatorname{int}(G)$ is open and $x_0 \in \operatorname{int}(G)$, we have $u_1 > 0$, $C(u_1) \in \partial(\operatorname{int}(G)) = G$, and $C((0, u_1)) \subset \operatorname{int}(G) \cap Q_1$. Since $C \subset Q_1$, $C(u_1)$ cannot lie on an axis. Even if $C$ later re-enters $G$ or only touches $G$ tangentially at $C(u_1)$, $\xi$ takes the same value on $C$ and $G$ at $C(u_1)$, giving $\operatorname{Re}\xi(C(u_1)) < \min(0, K)$, a contradiction.
- **Derivation (answering A3):**
  By H1, $g^2$ and $r$ have no zeros on or inside $G$ (whether in the open quadrants or on the axes). By H2 and 4.3, $Q$'s only zeros inside $G$ are $\pm x_0$, and $Q$ has no zeros on $G$. Because $C \subset Q_1$, its far endpoint lies in $\overline{Q_1}$, which does not contain $-x_0 < 0$; $x_0$ is excluded by "another zero"; and $0$ is not a zero of $Q$ (5.2). Therefore any other zero of $Q, g^2,$ or $r$ in $\overline{Q_1}$ — **even if it lies on the positive real axis ($> x_+$) or positive imaginary axis ($> i y_+$, as $i y_*$ does in B5)** — lies strictly outside $\overline{\operatorname{int}(G)}$.

### 5.4 Two limiting models (A4) — **CORRECT** (minor WORDING in (b))
Derived symbolically from Section 2's WKB recurrence in `SQ2_part_a_checks.py` (raw output in `SQ2_output_part_a.txt`):
- **(a) $Q(s) = -k^2 s^2$ ($k > 0$), branch $y_0 = iks$ on $s > 0$:**
  - $y_0 = iks$, $y_1 = -\frac{1}{2s}$, $y_2 = \frac{3i}{8 k s^3}$, $y_3 = \frac{3}{4 k^2 s^5}$, $y_4 = -\frac{297 i}{128 k^3 s^7}$.
  - $\xi(s) = \int (y_0 + y_2 + y_4)\,ds = \frac{i(128 k^4 s^8 - 48 k^2 s^4 + 99)}{256 k^3 s^6}$, which is purely imaginary ($\operatorname{Re}\xi = 0$) on $s > 0$.
  - On $s = k^{-1/2} r e^{i\pi/4}$ with $w = r^2 > 0$: $\operatorname{Im}\xi = 0$ and $\operatorname{Re}\xi = -(w/2 + 3/(16 w) + 99/(256 w^3))$.
  - Derivative: $\frac{d}{dw}\operatorname{Re}\xi = -(128 w^4 - 48 w^2 - 297)/(256 w^4) = 0$ has unique positive root $w^* = \sqrt{(3 + 3\sqrt{67})/16} \approx 1.312346617599971$, with $\frac{d^2}{dw^2}\operatorname{Re}\xi(w^*) \approx -1.3581 < 0$ and global maximum $\operatorname{Re}\xi(w^*) = (-23\sqrt{3} - \sqrt{201})/(2(1 + \sqrt{67})^{3/2}) \approx -0.9701469713942168 \le -0.970$.
- **(b) $Q(u) = -a u$ ($u = s - s_0$, $a > 0$), branch $y_0 = i\sqrt{a}\,u^{1/2}$ on $u > 0$:**
  - $y_0 = i\sqrt{a}\,u^{1/2}$, $y_1 = -\frac{1}{4u}$, $y_2 = \frac{5i}{32\sqrt{a}\,u^{5/2}}$, $y_3 = \frac{15}{64 a u^4}$, $y_4 = -\frac{1105 i}{2048 a^{3/2} u^{11/2}}$.
  - $\xi(u) = \int (y_0 + y_2 + y_4)\,du = \frac{i(6144 a^2 u^6 - 960 a u^3 + 1105)}{9216 a^{3/2} u^{9/2}}$, with $\operatorname{Re}\xi = 0$ on $u > 0$.
  - On $u = \rho e^{i\pi/3}$ with $X = |\int_0^u y_0\,du'| = \frac{2}{3}\sqrt{a}\,\rho^{3/2} > 0$: $\operatorname{Im}\xi = 0$ and $\operatorname{Re}\xi = -(X + 5/(72 X) + 1105/(31104 X^3))$.
  - Derivative: $\frac{d}{dX}\operatorname{Re}\xi = -(10368 X^4 - 720 X^2 - 1105)/(10368 X^4) = 0$ has unique positive root $X^* = \sqrt{(5 + \sqrt{2235})/144} \approx 0.6025166353990387$, with $\frac{d^2}{dX^2}\operatorname{Re}\xi(X^*) \approx -6.0038 < 0$ and global maximum $\operatorname{Re}\xi(X^*) = 5(-457 - 3\sqrt{2235})/(9(5 + \sqrt{2235})^{3/2}) \approx -0.8801937181178449 \le -0.880$.
  - *Wording note:* The text does not explicitly state $Q(s) = -a(s - s_0)$ with $a > 0$ or that the $60^\circ$ ray is in the $s$-plane.

### 5.5 One constant for all $m$ (A5) — **INCOMPLETE** (FIXABLE GAP for $\hat{H}_j = 0$)
- **Derivation (answering A5):** For $f(x) = -\ln(1 - (e^x - 1)/2) = -\ln((3 - e^x)/2)$ on $[0, \ln 3)$: $f(0) = 0$, $f'(x) = e^x/(3 - e^x) > 0$, $f''(x) = 3 e^x/(3 - e^x)^2 > 0$. Hence $f$ is strictly convex and strictly increasing on $[0, \ln 3)$, so $f(x)/x$ is strictly increasing on $(0, \ln 3)$ (with $\lim_{x \to 0^+} f(x)/x = f'(0) = 1/2$). For $m \ge m_0 > 0$, $0 \le J_j(m) \le \hat{H}_j m^{-5} \le \hat{H}_j m_0^{-5} = \hat{J}_j < \ln 3$ (so H5 holds for all $m \ge m_0$). If $J_j > 0$, $f(J_j) = J_j \frac{f(J_j)}{J_j} \le \hat{H}_j m^{-5} \frac{f(\hat{J}_j)}{\hat{J}_j}$; if $J_j = 0$, $f(0) = 0$ makes the inequality trivial. Summing over $j = 1..4$ and multiplying by $1/2$ gives $B \le C m^{-5}$.
- **Missing hypothesis:** One must assume $\hat{H}_j > 0$ (so $\hat{J}_j > 0$) or explicitly define $f(0)/0 := 1/2$.

### 5.6 Method of the certificate (A6) — **INCOMPLETE** (FIXABLE GAP in (d), WORDING in (b),(c),(e))
- **(a) Correct:** $R(t) = \exp(p_0 + p_1\cos 2t + p_2\cos 4t) > 0$ is smooth, even, and $\pi$-periodic, so $z(t) = R(t) e^{it}$ is smooth, star-shaped (hence simple), anticlockwise, with $z(t+\pi) = -z(t)$ and $z(-t) = \overline{z(t)}$. Since $Q(-z) = Q(z)$ and H2 gives $\operatorname{wind}(Q, G) = 2$, walking halfway around $G$ changes $\arg Q$ by $2\pi$ and $\arg y_0$ by $\pi$, so $y_0(-z) = -y_0(z)$. Checking $Q(x_+) < 0$ directly forces $y_0(x_+) \in i\mathbb{R}$, so $y_0(\overline{x_+}) = -\overline{y_0(x_+)}$, and analytic continuation along the conjugation-symmetric loop $G$ yields $y_0(\bar{z}) = -\overline{y_0(z)}$ without invoking H4. All of H1–H6 then reduce to $[0, \pi/2]$ by symmetry.
- **(b) Correct (WORDING):** A rectangular interval box $B \subset \mathbb{C}$ is convex. If $0 \notin B$, then by hyperplane separation $B$ lies in an open half-plane through $0$, so the continuous argument change $\Delta\arg f$ over the piece satisfies $|\Delta\arg f| < \pi$, hence $\Delta\arg f = \operatorname{Arg}(f(\text{end})/f(\text{start}))$. Implementations using interval arithmetic must also verify that the interval ratio $f(\text{end})/f(\text{start})$ does not intersect the principal-argument cut $(-\infty, 0]$.
- **(c) Correct (WORDING):** Valid for complex-valued $f$ of a real variable $t \in [t_0 - w, t_0 + w]$. Although a single $\xi$ fails in general for complex $f$, applying Lagrange's remainder separately to $u = \operatorname{Re}f$ and $v = \operatorname{Im}f$ gives $u(t) - P_{n-1}^u(t) = \frac{u^{(n)}(\xi_1)}{n!}(t-t_0)^n$ and $v(t) - P_{n-1}^v(t) = \frac{v^{(n)}(\xi_2)}{n!}(t-t_0)^n$ for some $\xi_1, \xi_2 \in [t_0 - w, t_0 + w]$. For a rectangular box $F_n = [a, b] + i[c, d]$ enclosing $f^{(n)}/n!$ on $[t_0 - w, t_0 + w]$, we have $u^{(n)}(\xi_1)/n! \in [a, b]$ and $v^{(n)}(\xi_2)/n! \in [c, d]$, so $f(t) - P_{n-1}(t) \in F_n \cdot [-1, 1] \cdot w^n$. More generally, the integral remainder $f(t) - P_{n-1}(t) = \frac{(t-t_0)^n}{(n-1)!}\int_0^1 (1-s)^{n-1} f^{(n)}(t_0 + s(t-t_0))\,ds \in (t-t_0)^n F_n \subseteq F_n \cdot [-1, 1] \cdot w^n$ holds for *any* convex enclosure $F_n$ (including complex disks/balls).
- **(d) Incomplete (FIXABLE GAP):** Provided there is **at least one piece strictly before** the run (including $t = 0$) and **at least one piece strictly after** it (including $t = \pi/2$), the run lies strictly inside $(0, \pi/2)$, $h$ has opposite signs at the endpoints of the run, and $h' \neq 0$ on the run makes $h$ strictly monotone there. By IVT + strict monotonicity, $h$ has a unique zero $P_1 \in (0, \pi/2)$ (where $h$ changes sign) and no zeros elsewhere in $[0, \pi/2]$. By the symmetries from (a), $z(\pi - t) = -\overline{z(t)}$ gives $z'(\pi - t) = +\overline{z'(t)}$, $g(-\bar{z}) = \overline{g(z)}$, $E(-\bar{z}) = +\overline{E(z)}$, so $h(\pi - t) = +h(t)$; similarly $z(t + \pi) = -z(t)$ gives $h(t + \pi) = +h(t)$, and $z(-t) = \overline{z(t)}$ gives $h(-t) = +h(t)$. Therefore $h$ changes sign at $P_1$ ($t = t_1$), $P_2 = -\overline{P_1}$ ($t = \pi - t_1$), $P_3 = -P_1$ ($t = \pi + t_1$), and $P_4 = \overline{P_1}$ ($t = 2\pi - t_1$), one in each open quadrant in that order, establishing H4.
- **(e) Correct (WORDING):** In $[0, \pi/2]$, the half-arc $[0, t_{P_1}]$ is half of $G_4$ and $[t_{P_1}, \pi/2]$ is half of $G_1$. Counting the sign-change run in full in both half-arcs and multiplying each sum by $2$ (using the symmetry $J_2 = J_4$ and $J_3 = J_1$) yields valid upper bounds on $J_1, J_2, J_3, J_4$.

### A7 ("H1 to H4 always imply H6") — **UNPROVED (no counterexample found)**
We have neither a general proof that H1–H4 always imply H6 across all $(c, \beta, m, \delta)$ nor an explicit counterexample loop. On the B5 test surface (where $E/y_0 < 0$ on $(x_0, 0.327)$ and $(0.942, 1.289)$ and $K < 0$), Criterion 5.3 holds via an explicit curve $C$, proving that no H1–H4 loop can violate H6 there.

---

## 4. Part B — Rigorous Computational Results

All scripts and raw outputs are saved in `/workspace/SQ2_review/`:
- `SQ2_part_a_checks.py` → `SQ2_output_part_a.txt`
- `SQ2_certify.py` → `SQ2_output_b1_b3.txt`
- `SQ2_b4_theta.py` → `SQ2_output_b4.txt`
- `SQ2_b5_test.py` → `SQ2_output_b5.txt`

Every input decimal is parsed via `fractions.Fraction` into an exact `arb` rational ball (zero floating-point conversion). `SQ2_certify.py` checks H1–H6 on whole subintervals $[t_a, t_b]$ partitioning $[0, \pi/2]$ using `python-flint` (`arb`, `acb`, `acb_series`), closed-form $r', r'', y_2, y_4$ (verified identically equal to Section 2's recurrence), branch-cut-free rotated `sqrt` with ball-overlap continuity, midpoint Taylor polynomials + whole-piece Taylor remainders (5.6(c)), and adaptive subdivision.

### B1 (`c = 0.5, beta = 1, m = 80, delta = 0, p0 = -0.408, p1 = 0.472, p2 = -0.072`) — **CERTIFIED**
- **Pieces / precision / time:** 945 adaptive pieces covering $[0, \pi/2]$ (max depth 3), `taylor_n = 6`, `rho_n = 4`, **50 dps**, **2.621 s**.
- **Windings:** $\operatorname{wind}(r) = 0$ (`[+/- 1.69e-47]`), $\operatorname{wind}(g^2) = 0$ (`[+/- 1.08e-46]`), $\operatorname{wind}(Q) = 2$ (`[2.00000000000 +/- 3e-16]`).
- **H1–H6:** All **True**; at $t = 0$, $x_+ = 0.992031914837 \pm 6.07 \times 10^{-14}$, $Q(x_+) = -1834.29139215419 \pm 3.46 \times 10^{-12} < 0$, $E(x_+)/y_0(x_+) = 1.00021237159229687 \pm 4.58 \times 10^{-18} > 0$.
- **Lower limit of $|E|$:** $\min |E| \ge 35.6885360479355$.
- **Interval of $t$ holding sign change:** $t \in [0.713301066366823172,\ 0.714835047154708813]$ (piece 280 of 0..944, $h: -1 \to +1$, $h' > 0$).
- **Upper limits of $J_1, J_2$:**
  - $J_1 (= J_3) \le 0.0002123853541146041$ (enclosure $[0.000173627162971296732,\ 0.000212385354114604043]$)
  - $J_2 (= J_4) \le 7.033477508020512 \times 10^{-6}$ (enclosure $[2.84175557450689604 \times 10^{-7},\ 7.03347750802051101 \times 10^{-6}]$)
- **$I_0 + I_2 + I_4$:** $-0.0055101616 \pm 8.54 \times 10^{-11}$ ($I_0 = 0.0098146265 \pm 4.97 \times 10^{-11} > 0$, $I_2 = -0.01534488733 \pm 6.08 \times 10^{-12}$, $I_4 = 2.00992 \times 10^{-5} \pm 8.61 \times 10^{-11}$).
- **$B$:** $B \le 0.000109726352084962262$.
- **Certified $\Theta_G$ range:** $[-0.005619888037387536976123494,\ -0.005400435210858378811974538]$.

### B2 (`c = 1, beta = 1, m = 40, delta = 0, p0 = -0.672, p1 = 0.670, p2 = -0.011`) — **CERTIFIED**
- **Pieces / precision / time:** 1756 adaptive pieces covering $[0, \pi/2]$ (max depth 4), `taylor_n = 6`, `rho_n = 4`, **50 dps**, **4.938 s**.
- **Windings:** $\operatorname{wind}(r) = 0$ (`[+/- 2.62e-47]`), $\operatorname{wind}(g^2) = 0$ (`[+/- 2.52e-46]`), $\operatorname{wind}(Q) = 2$ (`[2.00000000000 +/- 3e-16]`).
- **H1–H6:** All **True**; at $t = 0$, $x_+ = 0.987084135020 \pm 2.88 \times 10^{-13}$, $Q(x_+) = -745.275368212686 \pm 1.10 \times 10^{-13} < 0$, $E(x_+)/y_0(x_+) = 1.00042082551101294 \pm 3.57 \times 10^{-19} > 0$.
- **Lower limit of $|E|$:** $\min |E| \ge 16.2169452607632$.
- **Interval of $t$ holding sign change:** $t \in [0.590582603335971873,\ 0.592116584123857515]$ (piece 257 of 0..1755, $h: -1 \to +1$, $h' > 0$).
- **Upper limits of $J_1, J_2$:**
  - $J_1 (= J_3) \le 0.08461941296600717$ (enclosure $[0.0808371597026916705,\ 0.0846194129660071692]$)
  - $J_2 (= J_4) \le 0.0003850177695702432$ (enclosure $[6.71148762390542842 \times 10^{-6},\ 0.000385017769570243128]$)
- **$I_0 + I_2 + I_4$:** $-0.01166855 \pm 5.87 \times 10^{-9}$ ($I_0 = 0.0277113659 \pm 2.91 \times 10^{-11} > 0$, $I_2 = -0.040114519 \pm 1.15 \times 10^{-10}$, $I_4 = 0.00073461 \pm 6.50 \times 10^{-9}$).
- **$B$:** $B \le 0.0453483079904630059$.
- **Certified $\Theta_G$ range:** $[-0.05701685773393190803212119,\ 0.03367976385262944165463288]$.

### B3 (`c = 1, beta = 1, m = 20, delta = 0, p0 = -0.672, p1 = 0.670, p2 = -0.011`) — **REFUSED (H5)**
- **Pieces / precision / time:** 9131 adaptive pieces covering $[0, \pi/2]$ (max depth 7), `taylor_n = 6`, `rho_n = 2`, **50 dps**, **26.574 s**.
- H1, H2, H3 ($\min |E| \ge 8.13030970096588$), H4 ($t \in [0.590582603335971873,\ 0.592116584123857515]$), and H6 ($E/y_0 = 1.00169551440481830 > 0$) all **pass**.
- **Stopping hypothesis: H5**, with a **rigorous disproof**: $J_1 (= J_3) \in [3.98609958508072856,\ 5.82237578648703128]$, strictly exceeding $\ln 3 = 1.09861228866811$.

### B4 (Exact $\Theta_G$ for B1 at 40+ digits)
Computed by integrating $v'' = Qv$ along the four arcs $G_1, \dots, G_4$ with a high-order Taylor ODE method (`SQ2_b4_theta.py`, `SQ2_output_b4.txt`), verified by two independent runs:
- **Run 1** (100 dps, 160 steps/arc, order 44, **5.156 s**):
  - $t_1 = 0.713430879958456907923843392984244625146210769356554650974712$, $|h(t_1)| \le 2.16 \times 10^{-97}$, $\sigma = [+1, -1, +1, -1]$
  - $\max|\det\Phi - 1| \le 1.86 \times 10^{-45}$
  - $\Theta_G = -0.005510488449371290089822087257520029829182686448989749641$
- **Run 2** (120 dps, 320 steps/arc, order 52, **15.585 s**):
  - $\max|\det\Phi - 1| \le 1.04 \times 10^{-65}$
  - $\Theta_G = -0.005510488449371290089822087257520029829182686449009954275$
- **Agreement:** $|\text{Run 1} - \text{Run 2}| = 2.020463397 \times 10^{-50}$, which corresponds to **49 decimal places** (absolute difference $< 0.5 \times 10^{-49}$) and **47 significant digits** (relative difference $|\text{Run 1} - \text{Run 2}| / |\Theta_G| \approx 3.67 \times 10^{-48}$).
- **Inside certified B1 range:** **True.** $|\Theta_G - (I_0+I_2+I_4)| \approx 3.26825248332 \times 10^{-7}$, which is **$0.00297855\,B$** ($B \le 0.000109726352085$).

### B5 (Test of Claim 5.3 on `c = 3, beta = 3, m = 5, delta = 1.1638833865`)
- **Valid curve $C$ found** (`SQ2_b5_test.py`, `SQ2_output_b5.txt`, 50 dps, **2.833 s**): the straight line $C(u) = (1 - u) x_0 + u (i y_*)$, $u \in (0, 1)$, in the open first quadrant from:
  - $x_0 = 0.12452857255820881499552440256322975 \pm 3.66 \times 10^{-36}$ (smallest positive zero of $Q$), to
  - $i y_*$ with $y_* = 0.14675624754445436648625671396508176 \pm 2.55 \times 10^{-36}$ (smallest positive imaginary zero of $g^2$).
  - Length $L = |i y_* - x_0| = 0.192470157626356 \pm 2.06 \times 10^{-16}$, angle $\theta_C = 130.3159433^\circ \pm 3.08 \times 10^{-8}$.
- **Rigorous WKB integrals:** $I_0 = 0.39712156450 \pm 3.23 \times 10^{-12}$, $I_2 = -0.4487369 \pm 3.51 \times 10^{-8}$, $I_4 = -2.403 \pm 3.53 \times 10^{-4}$, giving $K = (I_0 + I_2 + I_4)/2 = -1.227 \pm 4.84 \times 10^{-4} < 0$, so $\min(0, K) = K \approx -1.227$.
- **Rigorous interior enclosure:** On the exact covered interval $u \in [u_{\text{lo}}, u_{\text{hi}}] = [0.00188894659315,\ 0.998111053407]$ (2000 Arb pieces: 1000 downward from $0.5$ to $u_{\text{lo}} = 0.5 \cdot 0.8^{25}$ and 1000 upward from $0.5$ to $u_{\text{hi}} = 1 - 0.5 \cdot 0.8^{25}$), $Q, g^2, r$ have no zeros on $C([u_{\text{lo}}, u_{\text{hi}}])$ and
  $$\max_{u \in [u_{\text{lo}}, u_{\text{hi}}]} \operatorname{Re}\xi(C(u)) \le -17.7670897017524189 < K = -1.227 \pm 4.84 \times 10^{-4}.$$
- **Justification of both endpoints:**
  - *Left end ($u \to 0^+$, $z \to x_0$):* $Q(s) = -a(s - s_0) + O((s - s_0)^2)$ with $g(x_0) = 1.20931289304$, $Q'(x_0) = -44.5236975254$, $a = -Q'(x_0)/g(x_0) = 36.8173512263 > 0$. By 5.4(b), the $y_4$ term dominates: $\operatorname{Re}\xi(C(u)) \sim c_{\text{left}} u^{-9/2}$ with $c_{\text{left}} = \frac{1105}{9216 a^{3/2}(g(x_0)L)^{9/2}} \sin(\frac{9}{2}\theta_C) = -0.274587121400 < 0$ ($\sin(\frac{9}{2}\theta_C) = -0.724433534821 < 0$), so $\operatorname{Re}\xi \to -\infty$ monotonically as $u \to 0^+$. At $u_{\text{lo}} = 0.001888946593$: actual $\operatorname{Re}\xi = -4.970766 \times 10^{11}$ vs leading term $-4.962398 \times 10^{11}$ (ratio $1.0016863$).
  - *Right end ($\epsilon = 1 - u \to 0^+$, $z \to i y_*$):* Near the simple zero $i y_*$ of $g^2$, $g^2(z) = \alpha w + O(w^2)$ ($w = z - i y_* = -\epsilon(i y_* - x_0)$), $Q(z) \sim A w^{-2}$, $\sigma = s - s_* \sim \frac{2}{3} g(z) w$, so $Q(\sigma) \sim C \sigma^{-4/3}$. Exact WKB gives $y_0 = C^{1/2}\sigma^{-2/3}$, $y_2 = \frac{1}{9 C^{1/2}}\sigma^{-4/3}$, $y_4 = \frac{1}{81 C^{3/2}}\sigma^{-2}$, so $\xi_4(z) \sim -\frac{1}{81 C^{3/2}\sigma} \sim -\frac{1}{24 y_0(z)^3 g(z)^3 w^3} \sim c_{\text{right}} \epsilon^{-3/2}$ with $c_{\text{right}} = -3.08468245311 < 0$. Thus $\operatorname{Re}\xi \to -\infty$ monotonically as $u \to 1^-$. At $u_{\text{hi}} = 0.9981110534$ ($\epsilon = 0.001888946593$): actual $\operatorname{Re}\xi = -4 \times 10^4 \pm 3.07 \times 10^3$ vs leading term $-37573.44$ (ratio $1.0 \pm 0.0190$).

---

## 5. What I Did Not Check
- Section 4 (4.1–4.3) was taken as already checked by an earlier reviewer per the SQ2 instructions (only checked for consistency with Section 5 and B4, not re-proved from scratch).
- A7 ("H1 to H4 always imply H6") was not settled in full generality across all $(c, \beta, m, \delta)$.
- In B5, the rigorous interval enclosure covers $u \in [0.00188894659315,\ 0.998111053407]$; the two small singular endpoint intervals $(0, u_{\text{lo}})$ and $(u_{\text{hi}}, 1)$ are justified by exact leading-order asymptotics and verified numerical agreement at $u_{\text{lo}}, u_{\text{hi}}$ rather than a formal interval-arithmetic singular-remainder bound all the way to $u = 0, 1$.
- In B4, $\Theta_G$ was verified by two independent high-order Taylor ODE runs (100 dps vs 120 dps, agreeing to 49 decimal places / 47 significant digits with $|\det\Phi - 1| \le 1.04 \times 10^{-65}$) rather than a fully interval-verified ODE enclosure.
- Part C has not been started (stopping after Parts A & B as instructed).

---

## 6. Model, Software Versions, Precision, and Run Times
- **Model:** Grok Bot
- **Software:** Python 3.13.5, `python-flint` 0.9.0 (Arb), `sympy` 1.14.0, `mpmath` 1.3.0, `numpy` 2.5.5, `scipy` 1.18.1
- **Precision & run times:**
  - Part A symbolic checks (`SQ2_part_a_checks.py`): exact SymPy + 50 dps Arb
  - B1 (`SQ2_certify.py`): 50 dps, 945 pieces, 2.621 s
  - B2 (`SQ2_certify.py`): 50 dps, 1756 pieces, 4.938 s
  - B3 (`SQ2_certify.py`): 50 dps, 9131 pieces, 26.574 s
  - B4 (`SQ2_b4_theta.py`): 100 dps (5.156 s) and 120 dps (15.585 s)
  - B5 (`SQ2_b5_test.py`): 50 dps, 2000 pieces on $[u_{\text{lo}}, u_{\text{hi}}]$, 2.833 s

---

## 7. Independence and Honesty Statement
> I used only the SQ2 file, standard libraries and the publications cited here. I used no connector, drive, repository, saved memory or material from other chats. Every number in this report was printed by code that I ran.

Signed: Independent Review Bot02 (Grok Bot).
