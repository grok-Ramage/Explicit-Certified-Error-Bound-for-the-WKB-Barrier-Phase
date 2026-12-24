# SQ2 Part F: one bound for every m, and the final wording

This continues SQ2 Parts C to E. The rules of SQ2 section 0 and the definitions of SQ2 sections 2 to 4 still apply.

This is the last part. Nothing new will be added after it.

**Your job is to break it.** Do not accept an item because it follows your own suggestion.

---

## F1. One bound for every m

SQ2 section 5.5 was conditional: it assumed bounds for m^5 J_j that hold for all m >= m0. A new script now supplies them. An AI model wrote it, and nobody else has checked it. It needs `certify_bound_v2.py`, which you already have from Part E, in the same folder.

    certify_all_m.py
    SHA-256:  4ac5d690a47a73234cf6dd3900c9cbc6b16f7aaf14add8989ab1ba2da2896e37
    certify_all_m_output.txt
    SHA-256:  2c7fded0a939ac2bd9401ab558118357e9387730744ffe2dc3bcd0e0ddac5851

**Claim.** Let beta = 1 and delta = 0. For every real m in the table, H1 to H6 hold on the loop given, and | Theta_G - (I0 + I2 + I4) | <= C / m^5.

| c | p0, p1, p2 | m | C, one range of m | C, eight ranges |
|---|---|---|---|---|
| 0.5 | -0.408, 0.472, -0.072 | every real m >= 20 | 5.2099e5 | 3.9688e5 |
| 1 | -0.672, 0.670, -0.011 | every real m >= 40 | 5.621e6 | 4.6408e6 |

With one range, a single pass over the loop covers all m from m0 to infinity. Cutting that range into eight gives smaller constants.

**Sentence proposed for the paper.** "At delta = 0, on each of these two surfaces, one certified check covers every real m from m0 up. It takes less than a minute, and no sweep over m is needed."

**F1(a) Scaling.** Put eps = 1/m^2 and Q = m^2 P. Then P = W + eps V, with

    W = -(1 - 1/r^2),     V = r_zz/(2 g^4 r) - (r_z)^2/(4 g^2 r^2)

Let p0 = sqrt(P), and let p1, ..., p4 come from P by the recursion of SQ2 section 2, with P in place of Q. Then y_k = m^(1-k) p_k. So E = m F with F = p0 + eps p2 + eps^2 p4. With ' = d/ds put

    x  = p4/p0
    u  = p2/p0 + eps x
    b1 = (x' + 2 u p3) / (1 + eps u)
    b  = eps b1 - 2 p3
    R  = -b1'/2 - p1 b1 + b^2/4 + 2 p2 p4 + eps p4^2

Then rho = eps^2 R exactly, because the terms of order 1 and of order eps cancel. Hence |rho/E| |ds| = m^(-5) |R/F| |ds|. Nothing here is singular at eps = 0 as long as P and F have no zero on G.

**F1(b) Boxes.** The script treats eps as an interval, which stands for a whole range of m. Boxes come from Taylor's formula. Let f be analytic on an interval with midpoint T and half-width d, and let f_k = f^(k)/k!. Then for |x| <= d and k < n

    f_k(T + x) = sum_{j=0}^{n-k-1} C(k+j, k) f_{k+j}(T) x^j  +  C(n, k) x^(n-k) M

where M lies in every box that contains f_n on the whole interval. This also holds for complex-valued f of a real variable. The script uses it for every intermediate result: first in eps, at the midpoint of a piece of the loop (n = 6), then in t, on the whole piece.

**F1(c) Ends of the pieces.** For the winding number of Q, for the sign of Q(x+) and for matching the branches, the script uses P only at the middle value of eps. This is enough. On every piece it has shown that P has no zero for any eps of the range, so none of the three can change with eps.

**F1(d) Constant.** Let m_lo be the smallest m of a range, so that 0 <= eps <= 1/m_lo^2 if the range runs to infinity. The script bounds the integral K_j of |R/F| |ds| over G_j for all eps of the range at once. Put J^_j = K_j / m_lo^5. Then J_j(m) <= (m_lo/m)^5 J^_j < ln 3 for every m of the range. The function f(x) = -ln(1 - (e^x - 1)/2) is convex with f(0) = 0, so f(q x) <= q f(x) for 0 <= q <= 1. Hence B <= C/m^5 with C = m_lo^5 ( f(J^_1) + f(J^_2) ). With eight ranges the table gives the largest C of the eight. They cover every m from 20 or 40 up, without gaps.

**Tasks**

1. Derive F1(a) yourself. Is rho = eps^2 R exact? Is any term of order 1 or eps left over?
2. Are F1(b), F1(c) and F1(d) right and complete? Look above all at complex values, at eps = 0, and at arcs whose end points move with m.
3. Check the fingerprints. Then read every line of `certify_all_m.py`. It imports `certify_bound_v2.py`, which you have audited, and runs its function `certify()` with one line changed. Can that change affect more than the size of the bounds and the run time?
4. Run it. It takes about two and a half minutes on two processor cores. The standard output should equal `certify_all_m_output.txt` byte for byte.
5. Make your own numbers, from the definitions in SQ2 section 2 and not from the scaled formulas or this script. Compute m^5 J_1 and m^5 J_2 for at least 12 real m, with at least 4 that are not integers and 2 above 1000. For at least 4 of them compute the true error as well. No value may exceed its bound.
6. Try to make the script certify something false. With seven arguments it takes any surface, loop and range of m. Try ranges where H5 fails, loops that break H2, H4 or H6, very wide ranges, and planted mistakes in a copy of the script.
7. Is the sentence proposed for the paper justified?

The author's own tests of this script exist and are held back until you have reported. They are fixed in advance:

    test_all_m.py
    SHA-256:  3429ae7165485176ded5fbf33f13c80bae6317e2a502f33d5c050f3d0e695f41
    test_all_m_output.txt
    SHA-256:  efc69305347e4d275b1f2ff3fa22093b9fbc2f1ef18cd146cfc359a088cbd67d

---

## F2. The wider statement, final wording

This is the wording proposed for the paper. For each paragraph answer **accepted**, or say exactly what is missing or wrong.

**Definition.** delta is any real number. I0, I2 and I4 are half the loop integrals of y0, y2 and y4 over G, all with the branch of y0 for which y0(x+) = i sqrt|Q(x+)|. The rest of SQ2 section 2 stays as it is.

**Claim.** Under H1 to H6, | Theta_G - (I0 + I2 + I4) | <= B.

**Proof.** 4.1 and 4.2 hold for every real delta. By 4.2, y0 is imaginary at x+, and H2 excludes a zero of Q there. So Q(x+) < 0, and the branch exists. On the real axis g^2 = 1 + (r_z)^2 >= 1 and g(0) = 1, so g(x+) > 0. The point x+ lies on the arc from P4 to P1, and G crosses it upwards. So sigma_4 is the sign of h = -(E/y0) sqrt|Q| g |dz/dt| at x+, which is negative by H6. Hence sigma_4 = -1 and sigma_1 = +1. By 4.2 the closed integral of E ds is real. So (sigma_1/2) Re(closed integral of E ds) = I0 + I2 + I4, and 4.1 gives the claim.

**Remark: what I0 is.** Under H1 to H4:

- If delta > -c, the zeros of Q inside G are real, +-x0, and I0 is the integral of sqrt(Q) ds from -x0 to x0. It is positive: the wave tunnels through a barrier. So nothing changes for delta >= 0.
- If delta = -c, Q has a double zero at 0, and I0 = 0.
- If delta < -c, the zeros are imaginary, +-i y*, and I0 = - integral from -y* to y* of sqrt|Q(iy)| g(iy) dy. It is negative: the wave passes above the barrier.

**Proof of the last case.** Q(0) = delta + c < 0. By 4.2 and H2, y0 is real and not zero at i y+, so Q(i y+) > 0. Q is real on the imaginary axis, so it has a zero i y* with 0 < y* < y+. Then -i y* is another zero, and H2 allows no more. So Q < 0 on the real axis from 0 to x+, and y0 = i sqrt|Q| just to the right of the segment from -i y* to i y*. Since y0 is odd, y0 = -i sqrt|Q| just to its left. On the segment g^2 is real and has no zero, and g(0) = 1, so g > 0. Shrinking G onto the segment gives the formula.

---

## F3. Two points on your Part E report

1. `SQ2_part_e1_h3_h4.py` ends with two "nearby loops", with p0 changed by 0.15 and -0.15. Their results are missing from `SQ2_part_e1_h3_h4_out.txt`, and the report does not say so. What happened? You need not run them again.
2. The report calls the loop through the zero of E an "H3-only failure". Count the sign changes of h on that loop for t between 0 and pi/2. Does it satisfy H4? Then decide: can any loop fail H3 and still satisfy H5?

---

## F4. What still stops you?

Name anything in SQ2 Parts A to F that would stop you from agreeing with F1 or with F2. If there is nothing, say so.

---

## Report

Write `SQ2_REPORT_F.md`: a one-line verdict for F1 and one for F2, problems first, then F1 to F4 item by item, with all code and raw output as files. Leave the earlier reports as they are. Then stop.
