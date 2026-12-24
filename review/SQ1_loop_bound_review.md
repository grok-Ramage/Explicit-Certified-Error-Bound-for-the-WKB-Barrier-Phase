# SQ1: try to break the loop bound

Type: independent adversarial review of one mathematical inequality.
This file is complete. You need no other document, and there is no earlier conversation to look for.

---

## 0. Rules

**Independence**
- Work only from this file, standard software libraries, textbooks and published papers. Cite any paper you use.
- Do not use connectors, cloud drives, repositories, saved memory or files from any other chat or project.
- If you can see any such material, do not open it. Say in your report that it was visible.
- Do not search the web for this file or its results.

**What you need**
- A way to run code with at least 30-digit arithmetic, for example Python with mpmath.
- If you cannot run code, say so at once. Do Part A only, and never estimate or invent numerical results.

**Honesty**
- Report only numbers that your own code printed.
- If something is unclear or seems wrong, say so and ask. Do not fill the gap by guessing.
- Start every file name with `SQ1_`.

**Before you start,** reply with three things: a one-sentence summary of the claim, whether you can run code and with what precision, and anything in this file that is unclear.

---

## 1. The question

Is the following inequality true under hypotheses H1 to H5?

    | Theta_G - (I0 + I2 + I4) |  <=  B
    B = -(1/2) * sum_{j=1..4} ln( 1 - (exp(J_j) - 1)/2 )

Your job is to break it. A clear failure is as useful as a confirmation.
The proof in section 4 was written by an AI model and has not been independently checked.

---

## 2. Definitions (complete; nothing else is needed)

**Surface and equation**

    r(z) = 1 + c z^2 exp(-beta z^2)
    g^2  = 1 + (dr/dz)^2,   ds = g dz,   g = 1 at z = 0, continued without a jump
    v'' = Q v,   where ' always means d/ds = (1/g) d/dz

    Q = delta - m^2 (1 - 1/r^2) + r_zz/(2 g^4 r) - (r_z)^2/(4 g^2 r^2)

Parameters: c > 0, beta > 0, m > 0, delta >= 0.

**WKB terms**

    y0 = sqrt(Q)
    y1 = -y0'/(2 y0)
    yk = -( y_{k-1}' + sum_{i=1..k-1} y_i y_{k-i} ) / (2 y0),   k >= 2
    E   = y0 + y2 + y4
    rho = E^2 - E''/(2E) + 3 (E')^2/(4 E^2) - Q

**Loop.** G is a smooth closed loop in the z-plane, run anticlockwise, symmetric under z -> -z and under complex conjugation. The test loops are

    z(t) = exp( p0 + p1 cos 2t + p2 cos 4t ) * exp(i t),   0 <= t <= 2 pi

**Hypotheses**

- **H1.** g^2 and r have no zeros on G or inside it.
- **H2.** Q has exactly two zeros inside G, counted with multiplicity, and none on G.
- **H3.** E has no zeros on G.
- **H4.** Along G, Re(integral of E ds) changes direction at exactly four points P1, P2, P3, P4, one in each open quadrant (P1 in the first), in anticlockwise order.
- **H5.** J_j < ln 3 for j = 1..4, where G_j is the arc from P_j to P_{j+1} (P5 = P1) and J_j = integral over G_j of |rho/E| |ds|.

**Finding P_j.** With z(t) as above, P_j are the points where Re( E g dz/dt ) changes sign. Locate them by root-finding to working precision, not to the nearest loop sample.

**Signs.** sigma_j = +1 or -1 is chosen so that Re( sigma_j * integral of E ds ) does not decrease along G_j. By H4 the signs alternate.

**WKB value**

    I0 + I2 + I4 = (sigma_1/2) * Re( closed integral of E ds over G )

I_k is the part that comes from y_k. The claim that this sign gives I0 > 0 when delta > 0 is task A6.

**Exact phase.** Let w_j be the exact solution of v'' = Q v with

    w_j(P_j) = E(P_j)^(-1/2)
    w_j'(P_j) / w_j(P_j) = sigma_j E(P_j) - E'(P_j) / (2 E(P_j))

With W(a,b) = a b' - a' b and W_jk = W(w_j, w_k):

    X = W_12 W_34 / ( W_23 W_41 ),     Theta_G = (1/2) ln |X|

The scaling of each w_j cancels in X.

**Even and odd solutions.** At z = 0 set

    u_e = 1, u_e' = 0      and      u_o = 0, u_o' = 1

so W(u_e, u_o) = 1. In the variable z the equation reads, with subscript z meaning d/dz,

    v_zz = (g_z/g) v_z + g^2 Q v,      v_z = g v'

It has no singularity inside the loop, so both solutions can be continued from z = 0 to every P_j. Then w_j = a_j u_e + b_j u_o with

    a_j = W(w_j, u_o),   b_j = -W(w_j, u_e)      (evaluate at P_j)

and W_jk = a_j b_k - b_j a_k. Each W_jk is a constant.

**Shortcut (to be checked in task A5).** With a = a_1 and b = b_1,

    Theta_G = -ln | tan( arg( a * conj(b) ) ) |

---

## 3. Order of work

1. Part A: audit the proof by hand.
2. Part B: write your own code and run the nine cases.
3. Report parts A and B and stop. Wait for a reply before Part C.
4. Part C: search for a counterexample.

Reference values exist and are held back so that your numbers are independent. The script that produced them is fixed in advance by its SHA-256:

    c98f938fcf999c5171d7f65d48a83a749ad3f8bf2ad8f0b5011db2cacf4b8753

---

## 4. The proof to attack

**Step 1, comparison functions.** For s = +1 or -1 put phi_s = E^(-1/2) exp( s * integral of E ds ). Then phi_s'/phi_s = sE - E'/(2E), and

    phi_s''/phi_s = E^2 - E''/(2E) + 3(E')^2/(4E^2) = Q + rho

With a common base point and the same branch of the root, phi_+ phi_- = 1/E and W(phi_+, phi_-) = -2.

**Step 2, arc lemma.** Take an arc from p to q on which Re(integral of E ds) does not decrease. Let v solve v'' = Q v with the value and derivative of phi_+ at p. Let J be the integral of |rho/E| |ds| over the arc. Then

    W(v, phi_-)(q) = -2 (1 + d),     |d| <= (exp(J) - 1)/2

Proof. Write v = phi_+ (1 + eta). Since v'' - (Q + rho) v = -rho v, variation of constants gives

    eta(s) = - integral_p^s  rho(t)/(2E(t)) * ( 1 - exp(-2 integral_t^s E) ) * (1 + eta(t)) dt

The bracket is at most 2 in modulus. Gronwall gives |1 + eta(t)| <= exp(J(t)), with J(t) the integral from p to t. The Wronskian with phi_- gives

    d = - integral_p^q  rho/(2E) * (1 + eta) dt

so |d| <= (1/2) * integral_0^J exp(x) dx = (exp(J) - 1)/2.

**Step 3, four Wronskians.** On G_j, w_j is the solution v of the lemma for the function growing with sign sigma_j. At P_{j+1} the decaying function has logarithmic derivative -sigma_j E - E'/(2E). Since sigma_{j+1} = -sigma_j, that is the starting condition of w_{j+1}. Hence

    |W_{j,j+1}| = 2 * | exp( sigma_j * integral over G_j of E ds ) | * |1 + d_j|,    |d_j| <= (exp(J_j) - 1)/2

**Step 4, cross-ratio.** Arcs 1 and 3 are in the numerator of X, arcs 2 and 4 in the denominator, and the signs alternate. So

    ln|X| = sigma_1 Re( closed integral of E ds ) + ln|1+d_1| - ln|1+d_2| + ln|1+d_3| - ln|1+d_4|

Since | ln|1+d| | <= -ln(1 - |d|) for |d| < 1, halving gives the inequality.

**Step 5, meaning of Theta_G.** By symmetry, up to constant factors, w_4 is the conjugate of w_1, w_2(s) = w_4(-s) and w_3(s) = w_1(-s). With w_1 = a u_e + b u_o this gives

    W_12 W_34 = -4 (Re a conj(b))^2,    W_23 W_41 = 4 (Im a conj(b))^2,    X = -cot^2( arg a conj(b) )

---

## 5. PART A: audit the proof by hand

For each item answer **correct**, **wrong** or **incomplete**, and show your own derivation. "Looks fine" is not an answer.

- **A1.** Derive phi_s''/phi_s = Q + rho yourself. Check the 3/4 and both signs.
- **A2.** Derive the kernel in Step 2 yourself. Check the factor 1/(2E), the sign of the exponent and the direction of integration.
- **A3.** Check that monotonicity is used correctly: is the bracket at most 2 for every t between p and s?
- **A4.** Check that w_{j+1} matches the decaying function at P_{j+1} when E is continued along the loop. Check that the factors E^(-1/2) cancel in X up to sign.
- **A5.** Check the symmetry claims in Step 5, above all that w_4 is the conjugate of w_1, including the possible sign change of E under conjugation.
- **A6.** The weakest point. Prove or refute: with P1 in the first quadrant, (sigma_1/2) * Re(closed integral of y0 ds) > 0 when delta > 0 and H1 to H4 hold.
- **A7.** Check that H1 to H3 make sqrt(Q) and E single-valued on G, and that the loop integral does not depend on which allowed loop is used.
- **A8.** Is any hypothesis missing? Is any not needed?

---

## 6. PART B: your own code, nine cases

Write the code from sections 2 and 4 only.

**Two warm-up tests**

- **W1.** Replace Q by A - k^2 s^2 with A, k > 0, set g = 1 and z = s, and use a circle that encloses both zeros of Q. Theory gives I0 = pi A/(2k) and I2 = I4 = 0. Your loop integrals must reproduce this.
- **W2.** Compute Theta_G both from the four Wronskians and from the shortcut. They must agree to your working precision.

**The nine cases** (beta = 1 throughout)

- Loop A: p0 = -0.408, p1 = 0.472, p2 = -0.072
- Loop B: p0 = -0.672, p1 = 0.670, p2 = -0.011

| Case | c | m | delta | Loop |
|---|---|---|---|---|
| 1 | 0.5 | 20 | 0 | A |
| 2 | 0.5 | 40 | 0 | A |
| 3 | 0.5 | 80 | 0 | A |
| 4 | 0.5 | 160 | 0 | A |
| 5 | 1 | 40 | 0 | B |
| 6 | 1 | 80 | 0 | B |
| 7 | 1 | 160 | 0 | B |
| 8 | 0.5 | 80 | 152.8 | A |
| 9 | 1 | 80 | 216.1 | B |

**For every case report**

1. Zeros of Q, g^2 and r inside the loop, by winding number.
2. The smallest |E| on the loop.
3. The number of turning points of Re(integral of E ds), and their positions.
4. J_1 to J_4.
5. I0 + I2 + I4, Theta_G, the true error and B, each to at least 6 significant digits.
6. HOLDS, VIOLATED or NOT APPLICABLE (a hypothesis fails).

**Numerical rules**

- Use at least 30 digits. Double precision is not enough: the error is a small difference of larger numbers.
- Compute Theta_G by integrating the exact equation (for example Taylor steps in complex z). Do not use WKB for the wave itself.
- Integrate on the loop given. A much smaller loop close to the turning points loses many digits in the higher terms.
- Repeat each case with twice the loop points and 10 more digits. Report the change.

**Then report parts A and B, and stop.**

---

## 7. PART C: search for a counterexample

- Try at least 500 random settings with c from 0.1 to 3, beta from 0.2 to 3, m from 5 to 200, and delta from 0 up to where H2 fails.
- Vary p0, p1 and p2. Look hardest where B is small compared with the error, and where J_j is close to ln 3.
- Record the random seed, and report how many settings met H1 to H5. Settings that fail a hypothesis do not count for or against the bound.

**A violation counts as genuine only if**

1. H1 to H5 all hold with a clear margin, not by rounding;
2. error > B still holds with twice the loop points and 20 more digits;
3. both ways of computing Theta_G agree.

One genuine violation disproves the theorem. Send it at once with all parameters.

Also report the smallest ratio B/error found, and where.

---

## 8. Report format

Files: `SQ1_REPORT.md`, plus your code and raw output. If you cannot create files, put the report, the full code and the raw output in your reply.

1. **Verdict in one line:** BROKEN, GAP FOUND, or NOT BROKEN BY THESE TESTS. Do not write "proved" or "certified".
2. **Problems first,** each marked FATAL, FIXABLE GAP or WORDING, with the step number.
3. Part A, item by item.
4. Part B, warm-ups and the nine-case table.
5. Part C, the counts, the seed and the smallest ratio.
6. **What you did not check.**
7. Software versions, precision and run times.
8. This statement, true and signed, or corrected where it is not true:

> I used only the SQ1 file, standard libraries and the publications cited here. I used no connector, drive, repository, saved memory or material from other chats. Every number in this report was printed by code that I ran.
