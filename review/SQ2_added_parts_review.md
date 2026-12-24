# SQ2: try to break the added parts and certify one case yourself

Type: independent adversarial review of a mathematical proof and of a computer-assisted certificate.
This file is complete. You need no other document, and there is no earlier conversation to look for.

---

## 0. Rules

**Independence**
- Work only from this file, standard software libraries, textbooks and published papers. Cite any paper you use.
- Do not use connectors, cloud drives, repositories, saved memory or files from any other chat or project.
- If you can see any such material, do not open it. Say in your report that it was visible.
- Do not search the web for this file or its results.

**Honesty**
- Report only numbers that your own code printed.
- If something is unclear or seems wrong, say so. Do not fill a gap by guessing.
- If you cannot run code, do Part A only, and never estimate or invent numerical results.
- Describe each check as what the code really does. Two sums from the same integration are not two independent methods.
- Start every file name with `SQ2_`.

**Before you start,** reply with three things: a one-sentence summary of the claim, whether you can run code (Python with an interval library such as python-flint/Arb is best), and anything in this file that is unclear.

---

## 1. Background

An inequality for the "barrier phase" of a wave equation has a written proof. An earlier reviewer checked the core of it (section 4). Parts were then added that nobody has checked (section 5). They were written by an AI model.

**Your job is to break the added parts.** A clear failure is as useful as a confirmation.

---

## 2. Definitions

**Surface and equation**

    r(z) = 1 + c z^2 exp(-beta z^2)
    g^2  = 1 + (dr/dz)^2,   ds = g dz,   g = 1 at z = 0, continued without a jump
    v'' = Q v,   where ' always means d/ds = (1/g) d/dz
    Q = delta - m^2 (1 - 1/r^2) + r_zz/(2 g^4 r) - (r_z)^2/(4 g^2 r^2)

Parameters: c > 0, beta > 0, m > 0, delta >= 0.

**WKB terms**

    y0 = sqrt(Q)
    y_k = -( y_{k-1}' + sum_{i=1..k-1} y_i y_{k-i} ) / (2 y0),   k >= 1
    E   = y0 + y2 + y4
    rho = E^2 - E''/(2E) + 3 (E')^2/(4 E^2) - Q

**Loop.** G is a smooth, simple closed loop around 0 in the z-plane, run anticlockwise, symmetric under z -> -z and under complex conjugation. Follow it as z(t), and put h(t) = Re( E g dz/dt ).

**Hypotheses**

- **H1.** g^2 and r have no zeros on G or inside it.
- **H2.** Q has exactly two zeros inside G, counted with multiplicity, and none on G.
- **H3.** E has no zeros on G.
- **H4.** h changes sign at exactly four points P1, P2, P3, P4, one in each open quadrant, in that order. Elsewhere it has at most isolated zeros.
- **H5.** J_j < ln 3 for j = 1..4, where G_j is the arc from P_j to P_{j+1} (P5 = P1) and J_j is the integral over G_j of |rho/E| |ds|.
- **H6.** E/y0 > 0 at x+, the point where G crosses the positive real axis.

**Signs.** sigma_j = +1 or -1 is chosen so that Re( sigma_j * integral of E ds ) does not decrease along G_j.

**Exact phase.** w_j is the exact solution of v'' = Q v with w_j(P_j) = E(P_j)^(-1/2) and w_j'/w_j (P_j) = sigma_j E(P_j) - E'(P_j)/(2E(P_j)). With W(a,b) = a b' - a' b and W_jk = W(w_j, w_k):

    Theta_G = (1/2) ln |X|,     X = W_12 W_34 / ( W_23 W_41 )

**WKB value.** I0, I2, I4 are half the loop integrals of y0, y2, y4 over G, all with the one branch of y0 that makes I0 > 0.

---

## 3. The claim

    | Theta_G - (I0 + I2 + I4) |  <=  B,     B = -(1/2) sum_{j=1..4} ln( 1 - (exp(J_j) - 1)/2 )

---

## 4. Already checked by an earlier reviewer (you may use it; report any error you see)

**4.1 Core inequality.** H1 to H5 give | Theta_G - (sigma_1/2) Re(closed integral of E ds) | <= B, by comparing each w_j with E^(-1/2) exp( +- integral of E ds ) and using Gronwall's inequality on each arc.

**4.2 Symmetry.** Under H1, H2, H4: E(-z) = -E(z) and E(conj z) = -conj E(z) on G, and the same for y0. So y0 and E are imaginary at x+, and real where G crosses the imaginary axis.

**4.3 Sign.** Under H1 to H4 the two zeros of Q inside G are real, +-x0 with 0 < x0 < x+, and

    (sigma_1/2) * closed integral of y0 ds = sgn( E(x+)/y0(x+) ) * integral_{-x0}^{x0} sqrt(Q) ds

---

## 5. The added parts: attack these

**5.1 Axis crossings.** Each reflection in an axis reverses the direction of G, so G meets the real axis in exactly two points +-x+ and the imaginary axis in exactly two points +-i y+.

**5.2 Independence of the loop.** Take two loops that satisfy H1 to H4 for the same c, beta, m, delta. Both enclose the same zeros +-x0, because x0 is the smallest positive zero of Q. Inside either loop, y0, y2, y4 and g are analytic off the segment [-x0, x0]. So each loop integral equals the one around a thin loop close to that segment, and one thin loop serves for both. Hence I0, I2, I4 depend only on c, beta, m, delta.

**5.3 Criterion for H6.** Take the branch y0 = i sqrt|Q| just right of x0. Let xi(z) be the integral of E ds in the open first quadrant, with Re xi = 0 on the real axis just right of x0. Then Re xi = K = (I0+I2+I4)/2 on the part of the imaginary axis inside G.

*Claim.* Let a curve C in the open first quadrant run from x0 to infinity, or to another zero of Q, g^2 or r. If Re xi < min(0, K) all along C, then every loop that satisfies H1 to H4 also satisfies H6.

*Proof.* By H1 and H2 the far end of C lies outside G, so C crosses the part of G between x+ and i y+. Up to its first crossing C stays inside G, so xi takes the same value on both curves there. Suppose E/y0 < 0 at x+. Then Re xi starts at 0 and rises as G leaves x+. By H4 it changes direction only once before i y+, where it equals K. So it never drops below min(0, K) on this part of G, which contradicts the crossing.

**5.4 Two limiting models.** (a) For Q = -k^2 s^2 and s = k^(-1/2) r e^(i pi/4), with w = r^2:

    Re xi = -( w/2 + 3/(16 w) + 99/(256 w^3) )  <=  -0.970

(b) For Q linear in s with a simple zero at x0, on the ray at 60 degrees from x0, with X = |integral of y0 ds|:

    Re xi = -( X + 5/(72 X) + 1105/(31104 X^3) )  <=  -0.880

**5.5 One constant for all m (conditional).** At delta = 0, suppose one fixed loop satisfies H1 to H4 and H6 for every m >= m0, and numbers H^_j satisfy m^5 J_j(m) <= H^_j for all m >= m0. Put J^_j = H^_j / m0^5 and suppose J^_j < ln 3. Then for all m >= m0

    | Theta_G - (I0+I2+I4) |  <=  C m^(-5),   C = (1/2) sum_j H^_j f(J^_j)/J^_j,   f(x) = -ln( 1 - (e^x - 1)/2 )

*Proof.* f is convex with f(0) = 0, so f(x)/x does not decrease. Since J_j <= H^_j m^(-5) <= J^_j, each term obeys f(J_j) <= H^_j m^(-5) f(J^_j)/J^_j.

**5.6 Method of the certificate.** Loops here are z(t) = exp(p0 + p1 cos 2t + p2 cos 4t) e^{it}. These claims are used:

- (a) Only 0 <= t <= pi/2 is needed. H2 gives y0(-z) = -y0(z). Checking Q(x+) < 0 directly gives y0(conj z) = -conj y0(z), without using H4.
- (b) If an interval box containing f on a whole piece of the loop does not contain 0, the change of arg f over the piece is the principal argument of f(end)/f(start).
- (c) On a piece of half-width w about its midpoint, f equals its Taylor polynomial of degree n-1 in t plus an error in F_n * [-1,1] * w^n, where F_n is an interval box for the n-th Taylor coefficient over the whole piece. This is used for complex-valued f of the real variable t.
- (d) If h has one definite sign on every piece before a short run of pieces, the opposite sign on every piece after it, and h' has a definite sign throughout that run, then h has exactly one zero in the quarter, and H4 holds.
- (e) If the run in (d) is counted in full in both neighbouring arcs, the sums give upper bounds of the J_j.

---

## 6. Order of work

1. Part A: audit section 5 by hand.
2. Part B: write your own certificate.
3. Report A and B, and stop. Part C needs one more file, which you get only then.

---

## 7. PART A: audit by hand

Answer **correct**, **wrong** or **incomplete** for each of 5.1 to 5.6, with your own derivation. "Looks fine" is not an answer. Pay special attention to:

- **A1.** 5.2: is there always one thin loop inside both interiors? Is E ds single-valued where it is used?
- **A2.** 5.3: is xi single-valued on the region used? Is Re xi really constant on both axes there, and equal to K? Can C leave and re-enter, touch G, or meet G on an axis?
- **A3.** 5.3: does "another zero of Q, g^2 or r" always lie outside G? What if it lies on an axis?
- **A4.** 5.4: derive both formulas and both maxima yourself.
- **A5.** 5.5: is f convex on [0, ln 3)? Does the step need anything not stated?
- **A6.** 5.6: is each of (a) to (e) valid as stated, above all (c) for complex-valued functions?
- **A7.** Prove, or refute with an explicit loop: H1 to H4 always imply H6. An unproved answer is acceptable if you say so.

---

## 8. PART B: your own certificate

**B1.** Write your own interval-arithmetic program from sections 2 to 4. Prove H1 to H6 on whole pieces of the loop, never at sample points only, and give a guaranteed enclosure of I0+I2+I4 and a guaranteed upper bound of B, for

    c = 0.5, beta = 1, m = 80, delta = 0,   p0 = -0.408, p1 = 0.472, p2 = -0.072

Treat every decimal as an exact number.

**B2.** Do the same for c = 1, beta = 1, m = 40, delta = 0, p0 = -0.672, p1 = 0.670, p2 = -0.011.

**B3.** Show that your program refuses c = 1, beta = 1, m = 20, delta = 0 with the loop of B2, and say which hypothesis stops it.

**B4.** For B1, also compute Theta_G at 40 digits or more from exact solutions of the equation, and check that it lies in the certified range.

**B5.** Test claim 5.3 on the surface c = 3, beta = 3, m = 5, delta = 1.1638833865 (H5 fails there, which does not matter). Find a valid curve C, or show that none exists, or find a loop with H1 to H4 that breaks H6.

Report for B1 and B2: windings of Q, g^2, r; a lower limit of |E|; the interval of t that holds the sign change; upper limits of J_1 and J_2; I0+I2+I4; B; number of pieces; precision.

Reference results exist and are held back. They are fixed in advance by SHA-256:

    script:  d89610a2d40273eff6da84bb30171231f7a109d46182486741f7859df93212fe
    output:  14e58ecf5ebd06f14c35067a8bba12ef385be12e55e8c49922e962a633ba639e

**Then report parts A and B, and stop.**

---

## 9. PART C: audit the reference script (only after you receive it)

You will get `certify_bound.py`. Check its SHA-256 against section 8 first. Then:

- **C1.** Read every line. Look for any step that is not rigorous: a midpoint used as if exact, a rounding outside the interval library, a comparison that can pass when undecided, a branch chosen wrongly, a missing piece of the loop.
- **C2.** Try to make it certify something false: change the loop, the parameters or the settings.
- **C3.** Compare its enclosures with yours. They must overlap.

---

## 10. Report format

1. **Verdict in one line:** BROKEN, GAP FOUND, or NOT BROKEN BY THESE TESTS. Do not write "proved".
2. **Problems first,** each marked FATAL, FIXABLE GAP or WORDING, with the section number.
3. Part A, item by item.
4. Part B, with all code and raw output as files.
5. **What you did not check.**
6. Your model name and version, software versions, precision and run times.
7. This statement, true and signed, or corrected where it is not true:

> I used only the SQ2 file, standard libraries and the publications cited here. I used no connector, drive, repository, saved memory or material from other chats. Every number in this report was printed by code that I ran.
