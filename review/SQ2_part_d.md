# SQ2 Part D: check the corrected text

This continues SQ2. **Do Part C first.** The rules of SQ2 section 0 and the definitions of SQ2 sections 2 to 4 still apply.

Your Part A found five fixable gaps and four points of wording in section 5. D1 is section 5 rewritten to close them. Most of the added reasons are yours, shortened by an AI model. Nobody has checked the shortened text.

**Your job is to break it.** Do not accept an item because it resembles your report.

---

## D1. Section 5, corrected

For each of 5.1 to 5.6 answer **accepted**, or say exactly what is missing or wrong.

**5.1 Axis crossings.** Reflection in an axis maps G onto itself. It turns winding number +1 around 0 into -1, so it reverses the direction of G. A continuous one-to-one map of a closed curve onto itself that reverses direction has exactly two fixed points: written with an angle, it is a decreasing function phi with phi(theta + 2 pi) = phi(theta) - 2 pi, so phi(theta) - theta falls by 4 pi over one turn and is a multiple of 2 pi exactly twice. The fixed points are the points of G on the axis. Since 0 is not on G and G is symmetric under z -> -z, they are +-x+ on the real axis and +-i y+ on the imaginary axis.

These four points cut G into four open arcs. Each arc lies in one open quadrant. The two reflections carry any arc into all four quadrants, so each quadrant holds exactly one arc.

**5.2 Independence of the loop.** Let G satisfy H1 to H4. The real interval (-x+, x+) contains 0 and does not meet G, so it lies inside G. By 4.3 the zeros of Q inside G are +-x0 with 0 < x0 < x+. A smaller positive zero would lie in that interval and be a third zero inside G, against H2. So x0 is the smallest positive zero of Q, which depends only on c, beta, m and delta.

Take two such loops for the same parameters. Both contain the segment S = [-x0, x0] in their interior. Inside either loop, g is analytic and single-valued by H1. Q is analytic there, has no zeros off S, and its argument grows by 4 pi around S by H2. So y0 = sqrt(Q) is analytic and single-valued off S. The same holds for y2 and y4, because the recurrence divides only by y0 and, through d/ds, by g. So each loop integral equals the one around a thin loop close to S. One thin loop lies inside both loops and serves for both. With the branch fixed by I0 > 0, the numbers I0, I2, I4 depend only on c, beta, m and delta.

**5.3 Criterion for H6.** *Setting.* Let G satisfy H1 to H4, and let D be the part of the open first quadrant inside G. By 5.1 the boundary of D consists of the segment from 0 to x+, one arc A of G from x+ to i y+, and the segment from i y+ to 0. So D is simply connected. It contains no zero of g^2 or r by H1, and none of Q because the zeros of Q inside G are +-x0. So the integral of E ds is single-valued on D.

Take the branch with y0 = i sqrt|Q| on (x0, x+). Continued past x0 it equals -sqrt(Q) just above S and +sqrt(Q) just below S. So the anticlockwise integral of y0 ds is twice the integral of sqrt(Q) ds over S, which is positive, and this is the branch with I0 > 0.

Let xi be the integral of E ds on D, continued to its boundary away from S, with Re xi = 0 on (x0, x+). This is possible because E ds is imaginary there. On the imaginary axis from 0 to i y+, E and g are real and dz is imaginary, so Re xi is constant there too. By 4.2 the four quarters of G contribute equally to the real part of the closed integral of E ds, which is 2 (I0 + I2 + I4). So this constant is K = (I0 + I2 + I4)/2.

*Claim.* Let a curve C start at x0, stay in the open first quadrant, meet no zero of Q, g^2 or r on the way, and end at infinity or at another zero of Q, g^2 or r. That zero may lie on an axis. Continue xi along C, starting from x0. If Re xi < min(0, K) all along C, then every loop that satisfies H1 to H4 also satisfies H6.

*Proof.* No zero of g^2 or r, and no zero of Q other than +-x0, lies inside or on G. So the far end of C lies outside G. Let P be the first point of C on G. It is not on an axis, so it lies on A. Before P, C runs inside D, so xi has the same value at P on C and on A.

Suppose E/y0 < 0 at x+. G crosses x+ upwards, so there h = -(E/y0) sqrt|Q| g |dz/dt| > 0, and Re xi rises from 0 as G leaves x+. By H4, h changes sign exactly once on A, so Re xi first rises and then falls to K. Hence Re xi >= min(0, K) on all of A, and in particular at P. This contradicts Re xi(P) < min(0, K).

**5.4 Two limiting models.** In both, y0 = i sqrt|Q| and Re xi = 0 on the real s-axis to the right of the turning point.

(a) For Q = -k^2 s^2 with k > 0, on the ray s = k^(-1/2) R e^(i pi/4), with w = R^2:

    Re xi = -( w/2 + 3/(16 w) + 99/(256 w^3) )  <=  -0.970

(b) For Q = -a (s - s0) with a > 0, on the ray arg(s - s0) = 60 degrees in the s-plane, with X = |integral of y0 ds from s0|:

    Re xi = -( X + 5/(72 X) + 1105/(31104 X^3) )  <=  -0.880

**5.5 One constant for all m (conditional).** At delta = 0, suppose one fixed loop satisfies H1 to H4 and H6 for every m >= m0 > 0, and **positive** numbers H^_j satisfy m^5 J_j(m) <= H^_j for all m >= m0. Put J^_j = H^_j / m0^5 and suppose J^_j < ln 3. Then for all m >= m0

    | Theta_G - (I0+I2+I4) |  <=  C m^(-5),   C = (1/2) sum_j H^_j f(J^_j)/J^_j,   f(x) = -ln( 1 - (e^x - 1)/2 )

*Proof.* On [0, ln 3) we have f(0) = 0, f' = e^x/(3 - e^x) > 0 and f'' = 3 e^x/(3 - e^x)^2 > 0. So f is increasing and convex, and f(x)/x does not decrease on (0, ln 3). Since J_j <= H^_j m^(-5) <= J^_j < ln 3, H5 holds for every m >= m0, and f(J_j) <= H^_j m^(-5) f(J^_j)/J^_j. If J_j = 0 this is trivial. The bound B is half the sum of the f(J_j).

**5.6 Method of the certificate.** Loops are z(t) = exp(p0 + p1 cos 2t + p2 cos 4t) e^{it}. The factor in front of e^{it} is positive, so G is simple and runs once anticlockwise around 0. Also z(t + pi) = -z(t) and z(-t) = conj z(t).

- (a) Only 0 <= t <= pi/2 is needed. Q is even, so by H2 its argument grows by 2 pi over half a turn, and y0(-z) = -y0(z). The function conj(y0(conj z)) is also a continuous square root of Q on G, so it equals kappa y0(z) with one constant kappa = +-1. Checking Q(x+) < 0 directly shows that y0 is imaginary at x+, so kappa = -1. The recurrence carries both symmetries to y2, y4 and E. Hence h(t + pi) = h(t) and h(-t) = h(t), and |rho/E| |ds/dt| has the same two symmetries.
- (b) Let a box (a rectangle with sides parallel to the axes) contain f on a whole piece of the loop, and not contain 0. The box is convex, so it lies strictly on one side of some line through 0. So arg f changes by less than pi over the piece, and the change is the principal argument of f(end)/f(start). If the computed interval for this ratio meets the negative real axis, its argument must come out as an interval that covers -pi to pi, so that nothing can be concluded from it.
- (c) On a piece of half-width w about its midpoint, f equals its Taylor polynomial of degree n-1 in t plus an error in F_n * [-1,1] * w^n, where F_n is a box for the n-th Taylor coefficient over the whole piece. For complex-valued f this holds because Taylor's theorem applies to Re f and to Im f separately, each with its own intermediate point, and F_n is a rectangle.
- (d) Suppose the pieces of [0, pi/2], in order, fall into three groups, **none of them empty**: pieces on which h has one definite sign, a run of pieces on which h' has one and the same definite sign, and pieces on which h has the opposite definite sign. Then h has exactly one zero t1 in [0, pi/2]. It lies strictly inside, and h changes sign there. By (a), h changes sign exactly at t1, pi - t1, pi + t1 and 2 pi - t1. These points lie one in each open quadrant, in order, which is H4.
- (e) The arc from P4 to P1 is -t1 <= t <= t1, and the arc from P1 to P2 is t1 <= t <= pi - t1. So J_2 = J_4 is twice the integral from 0 to t1, and J_1 = J_3 is twice the integral from t1 to pi/2. If the run in (d) is counted in full in both sums, the sums give upper bounds of all four J_j.

---

## D2. The two ends of your curve in B5

Your intervals cover the curve from u = 0.00189 to u = 0.99811, and leading terms cover the two ends. The script `check_b5_curve.py` is meant to cover the whole curve by intervals, both ends included.

    SHA-256:  5508cf3243d48b706625b7113f69719d9bbb4b72ca73545b5eb0fcfba0eb3b2d

Read every line, then run it. Does it prove what its header says? Look above all at part (4), the last stretch next to each end.

---

## D3. Three points in your own report

- **A7.** You state that E/y0 < 0 on (0.942, 1.289) on the B5 surface. No code or output you sent shows this. Recompute both ends of that interval to six digits.
- **B5.** You call c_right = -3.08468245311 the coefficient of the leading term at the right end. Compute the limit of that coefficient as eps -> 0.
- **Section 6.** The model is given only as "Grok Bot". State the model name and version, or say that you cannot see it.

Leave `SQ2_REPORT.md` as it is. Put corrections in the new report.

---

## Report

Put Parts C and D in one file, `SQ2_REPORT_CD.md`, in the format of SQ2 section 10, with all code and raw output as files. Then stop.
