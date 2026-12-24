# SQ2 Part E: check the last changes

This continues SQ2 Parts C and D. The rules of SQ2 section 0 and the definitions of SQ2 sections 2 to 4 still apply.

Everything you flagged in `SQ2_REPORT_CD.md` has been changed. Nobody has checked the changes yet.

**Your job is to break them.** Do not accept an item because it follows your own suggestion.

---

## E1. `certify_bound_v2.py`

    SHA-256:  515618bf498d2b1198ab79367443422f20022e791e68cb2099fbc18c623bebf4

1. Compare it with `certify_bound.py` line by line. The code changes should be the four places marked `[v2]`, plus `import re`. Is anything else different?
2. Is each change right? Does any of them open a new hole?
3. Run it on the nine cases. Every number except the run times should equal `certify_output.txt`.
4. Your attacks in Part C2 never reached two of its rules: no loop failed H4 alone, and none failed H3 alone. Build at least one loop of each kind and report what version 2 says.

## E2. `check_b5_curve_v2.py`

    SHA-256:  32be0e346bc4c2c342fd1d120cebef8ff248f325a7c072201b9fddbc9844909d

1. Compare it with `check_b5_curve.py` line by line, and judge each change marked `[v2]`.
2. Run it. The output should be identical to `check_b5_output.txt`.

---

## E3. Corrected text

For each of the two items answer **accepted**, or say exactly what is missing or wrong.

**5.3 Criterion for H6.** *Definition of xi.* xi is an integral of E ds. It blows up at x0, so it is fixed next to x0 and not at x0. Let U be the open upper half of a disc around x0. Choose the disc so small that U lies in the open first quadrant, and that the closed disc contains no zero of g^2 or r, and no zero of Q except x0. We may take x0 to be a simple zero, because otherwise no loop satisfies H2. Since Q(0) = delta + c > 0, Q is then negative just right of x0. Take the branch with y0 = i sqrt|Q| on that part of the real axis. There E ds is imaginary. So E ds has an integral xi on U with Re xi = 0 on that part of the axis. This determines Re xi, and it depends only on the surface, not on a loop.

*Claim.* Put K = (I0 + I2 + I4)/2. Let a curve C start at x0, stay in the open first quadrant after that, meet no zero of Q, g^2 or r on the way, and end at infinity or at another zero of Q, g^2 or r, which may lie on an axis. Its first part lies in U, so xi can be continued from U along C. If Re xi < min(0, K) at every point of C between its ends, then every loop that satisfies H1 to H4 also satisfies H6.

*Proof.* Let G satisfy H1 to H4, and let D be the part of the open first quadrant inside G. By 5.1 the boundary of D consists of the segment from 0 to x+, one arc A of G from x+ to i y+, and the segment from i y+ to 0. So D is simply connected. It contains no zero of g^2 or r by H1, and none of Q because the zeros of Q inside G are +-x0. Since x0 lies inside G, the part of U close to x0 lies in D. So xi continues from there to a single-valued function on D, and on to the boundary of D away from the segment from 0 to x0.

E ds is imaginary on (x0, x+), so Re xi = 0 there. On the imaginary axis from 0 to i y+, E and g are real and dz is imaginary, so Re xi is constant there. Continued past x0, y0 equals -sqrt(Q) just above S = [-x0, x0] and +sqrt(Q) just below it, so the anticlockwise integral of y0 ds is twice the integral of sqrt(Q) ds over S. This is positive, so the branch is the one with I0 > 0. By 4.2 the four quarters of G contribute equally to the real part of the closed integral of E ds, which is 2 (I0 + I2 + I4). So the constant is K.

No zero of g^2 or r, and no zero of Q other than +-x0, lies inside or on G. So the far end of C lies outside G. Let P be the first point of C on G. It is not on an axis, so it lies on A. Between x0 and P, C runs inside D, so xi has the same value at P on C and on A.

Suppose E/y0 < 0 at x+. G crosses x+ upwards, so there h = -(E/y0) sqrt|Q| g |dz/dt| > 0, and Re xi rises from 0 as G leaves x+. By H4, h changes sign exactly once on A, so Re xi first rises and then falls to K. Hence Re xi >= min(0, K) on all of A, and in particular at P. This contradicts Re xi(P) < min(0, K).

**5.6(a).** Only 0 <= t <= pi/2 is needed. Q is even, so by H2 its argument grows by 2 pi over half a turn, and y0(-z) = -y0(z). The function conj(y0(conj z)) is also a continuous square root of Q on G, so it equals kappa y0(z) with one constant kappa = +-1. Checking Q(x+) < 0 directly shows that y0 is imaginary at x+, so kappa = -1. The recurrence carries both symmetries to y2, y4 and E. Also g(-z) = g(z) and g(conj z) = conj g(z), because g^2 has these symmetries, has no zero on G or inside it by H1, and g = 1 at 0. Hence h(t + pi) = h(t) and h(-t) = h(t), and |rho/E| |ds/dt| has the same two symmetries.

---

## E4. Two points in your own report

1. Section D1 of `SQ2_REPORT_CD.md` quotes two maxima for 5.4. No output you sent shows those digits. Recompute both to six decimals and compare them with your first report.
2. Problem 5 says that the certificate at delta = -10 is still mathematically valid. Test this against the definitions in SQ2 section 2. For that case compute I0, I2 and I4 from their definition, and Theta_G from exact solutions of the equation. Does the inequality of SQ2 section 3 hold? Is the S that version 1 printed equal to I0 + I2 + I4? If delta >= 0 matters, say exactly where 4.1, 4.2 or 4.3 uses it.

---

## E5. A wider statement (proposed, not adopted)

Do E4 first. Then judge this change to the theorem.

*Change.* Let delta be any real number. In SQ2 section 2, define I0, I2 and I4 with the branch for which y0(x+) = i sqrt|Q(x+)|, instead of the branch that makes I0 > 0. Everything else stays as it is.

*Claim.* Under H1 to H6, | Theta_G - (I0 + I2 + I4) | <= B for every real delta.

*Proof.* 4.1 and 4.2 do not use delta >= 0. By 4.2, y0 is imaginary at x+, so Q(x+) < 0 and the branch exists. x+ lies on the arc from P4 to P1, and G crosses it upwards. So sigma_4 is the sign of h = -(E/y0) sqrt|Q| g |dz/dt| at x+, which is negative by H6. Hence sigma_4 = -1 and sigma_1 = +1. By 4.2 the closed integral of E ds is real. So (sigma_1/2) Re(closed integral of E ds) = I0 + I2 + I4, and 4.1 gives the claim.

*Remark.* If delta > -c, then Q(0) = delta + c > 0, and the proof of 4.3 shows that this branch is the one with I0 = integral of sqrt(Q) ds from -x0 to x0, which is positive. So nothing changes for delta >= 0.

Is the claim true? Is the proof complete? Do 4.1 and 4.2 really hold for every real delta? Test the claim numerically for at least three cases with delta < -c, and try to find one that breaks it.

---

## Report

Write `SQ2_REPORT_E.md`: a one-line verdict, problems first, then E1 to E5 item by item, with all code and raw output as files. Give a separate verdict for E5. Leave the earlier reports as they are. Then stop.
