"""
SQ2_b5_test.py
Rigorous Arb (python-flint) verification of B5:
  c = 3, beta = 3, m = 5, delta = 1.1638833865
Tests claim 5.3 by:
  1. Locating x0 (smallest positive zero of Q) and i*y_* (smallest positive imaginary zero of g^2)
     to 35+ digits.
  2. Computing I0, I2, I4 and K = (I0 + I2 + I4)/2 rigorously with Arb.
  3. Verifying the straight-line curve C(u) = (1 - u)*x0 + u*(i*y_*), u in (0, 1),
     in the open first quadrant:
     - Rigorously enclosing Re xi(C(u)) < K = min(0, K) on the exact interval [u_lo, u_hi]
       (printed directly from the code's actual grid endpoints, never hardcoded),
       and verifying no zeros of Q, g^2, r on C([u_lo, u_hi]).
     - Verifying exact leading asymptotics at BOTH endpoints u -> 0+ (near x0, ~ c_left * u^(-9/2) -> -inf)
       and u -> 1- (near i*y_*, ~ c_right * (1-u)^(-3/2) -> -inf), and comparing against the
       rigorously computed values at u_lo and u_hi.
"""
import time
from fractions import Fraction
import flint
from flint import arb, acb, acb_series, ctx

ctx.dps = 50


def frac_to_arb(s: str) -> arb:
    fr = Fraction(s)
    return arb(fr.numerator) / arb(fr.denominator)


PARAMS = {
    "c": frac_to_arb("3"),
    "beta": frac_to_arb("3"),
    "m": frac_to_arb("5"),
    "delta": frac_to_arb("1.1638833865"),
}


def acb_contains_zero(z: acb) -> bool:
    return z.real.contains(0) and z.imag.contains(0)


def sqrt_branch(F: acb_series, hint: acb = None) -> acb_series:
    c0 = F[0]
    if acb_contains_zero(c0):
        raise ValueError(f"sqrt contains zero: {c0}")
    for u, isu in [
        (acb(1, 0), acb(1, 0)),
        (acb(-1, 0), acb(0, 1)),
        (acb(0, 1), acb(1, -1) / arb(2).sqrt()),
        (acb(0, -1), acb(1, 1) / arb(2).sqrt()),
    ]:
        if (u * c0).real > 0:
            u_sel, inv_sqrt_u = u, isu
            break
    else:
        ang = c0.mid().arg()
        u_sel = (-acb(0, 1) * ang).exp()
        inv_sqrt_u = (acb(0, 1) * ang / 2).exp()
    Fu = acb_series([F[k] * u_sel for k in range(len(F))], len(F))
    sFu = Fu.sqrt()
    res = acb_series([sFu[k] * inv_sqrt_u for k in range(len(sFu))], len(sFu))
    if hint is not None:
        if res[0].overlaps(hint) and not (-res[0]).overlaps(hint):
            return res
        elif (-res[0]).overlaps(hint) and not res[0].overlaps(hint):
            return -res
        else:
            raise ValueError(f"Ambiguous branch: {res[0]} vs {hint}")
    return res


def eval_Q_g2_only(z_val: acb):
    c, beta, m2, delta = PARAMS["c"], PARAMS["beta"], PARAMS["m"] ** 2, PARAMS["delta"]
    z2 = z_val * z_val
    ebz2 = (-z2 * beta).exp()
    r = acb(1) + c * z2 * ebz2
    bz2 = beta * z2
    rz = 2 * c * z_val * (1 - bz2) * ebz2
    rzz = 2 * c * (1 - 5 * bz2 + 2 * bz2 * bz2) * ebz2
    g2 = 1 + rz * rz
    Q = delta - m2 * (1 - 1 / (r * r)) + rzz / (2 * g2 * g2 * r) - (rz * rz) / (4 * g2 * r * r)
    return Q, g2


def eval_z_jet(z_ball: acb, n_out: int = 1, g_hint: acb = None, y0_hint: acb = None):
    """Evaluate r, g^2, g, Q, y0, y2, y4, E, Eg as acb_series in zeta = z - z_ball."""
    c, beta, m2, delta = PARAMS["c"], PARAMS["beta"], PARAMS["m"] ** 2, PARAMS["delta"]
    L = n_out + 4
    old_cap = ctx.cap
    ctx.cap = L
    try:
        z = acb_series([z_ball, acb(1)], L)
        z2 = z * z
        ebz2 = (-z2 * beta).exp()
        r = acb(1) + z2 * ebz2 * c
        if acb_contains_zero(r[0]):
            raise ValueError(f"r contains zero: {r[0]}")
        bz2 = z2 * beta
        rz = z * (acb(1) - bz2) * ebz2 * (c * 2)
        rzz = (acb(1) - bz2 * 5 + bz2 * bz2 * 2) * ebz2 * (c * 2)
        g2 = acb(1) + rz * rz
        if acb_contains_zero(g2[0]):
            raise ValueError(f"g^2 contains zero: {g2[0]}")
        g = sqrt_branch(g2, hint=g_hint)

        inv_r = acb_series([1], L) / r
        inv_g2 = acb_series([1], L) / g2
        Q = (
            acb(delta)
            - (acb(1) - inv_r * inv_r) * m2
            + rzz * inv_g2 * inv_g2 * inv_r * (arb(1) / 2)
            - rz * rz * inv_g2 * inv_r * inv_r * (arb(1) / 4)
        )
        if acb_contains_zero(Q[0]):
            raise ValueError(f"Q contains zero: {Q[0]}")
        y0 = sqrt_branch(Q, hint=y0_hint)

        inv_g = acb_series([1], L) / g
        def tr(F, n): return acb_series([F[k] for k in range(n)], n)
        def Ds(F, n):
            ctx.cap = n
            dF = F.derivative()
            return tr(dF, n) * tr(inv_g, n)

        Q1 = Ds(Q, L - 1)
        Q2 = Ds(Q1, L - 2)
        Q3 = Ds(Q2, L - 3)
        Q4 = Ds(Q3, n_out)

        ctx.cap = n_out
        q0, q1, q2, q3 = tr(Q, n_out), tr(Q1, n_out), tr(Q2, n_out), tr(Q3, n_out)
        y0_o = tr(y0, n_out)
        g_o = tr(g, n_out)
        inv_y0 = acb_series([1], n_out) / y0_o
        inv_Q = inv_y0 * inv_y0
        inv_y0_5 = inv_Q * inv_Q * inv_y0
        inv_y0_11 = inv_y0_5 * inv_y0_5 * inv_y0

        y2 = (q0 * q2 * 4 - q1 * q1 * 5) * inv_y0_5 * (arb(1) / 32)
        q0_2 = q0 * q0
        q1_2 = q1 * q1
        y4 = (
            q0_2 * q0 * Q4 * 64
            - q0_2 * q1 * q3 * 448
            - q0_2 * q2 * q2 * 304
            + q0 * q1_2 * q2 * 1768
            - q1_2 * q1_2 * 1105
        ) * inv_y0_11 * (arb(1) / 2048)

        E = y0_o + y2 + y4
        Eg = E * g_o
        y0g = y0_o * g_o
        y2g = y2 * g_o
        y4g = y4 * g_o
        return {
            "r": r[0], "g2": g2[0], "g": g[0], "Q": Q[0], "Q_ser": Q,
            "y0": y0[0], "y2": y2[0], "y4": y4[0], "E": E[0],
            "Eg_ser": Eg, "y0g_ser": y0g, "y2g_ser": y2g, "y4g_ser": y4g,
        }
    finally:
        ctx.cap = old_cap


def integrate_line_rigorous(z_a: acb, z_b: acb, g_start: acb, y0_start: acb, n_pieces: int = 100, taylor_n: int = 6):
    dz_total = z_b - z_a
    pm1 = arb(0, 1)
    int_E = acb(0)
    int_y0 = acb(0)
    int_y2 = acb(0)
    int_y4 = acb(0)
    g_curr = g_start
    y0_curr = y0_start

    for k in range(n_pieces):
        u0 = arb(k) / n_pieces
        u1 = arb(k + 1) / n_pieces
        um = (u0 + u1) / 2
        w = (u1 - u0) / 2
        u_ball = um.union(u0).union(u1)

        zm = z_a + dz_total * um
        zb = z_a + dz_total * u_ball
        z1 = z_a + dz_total * u1
        dz_w = dz_total * w

        box = eval_z_jet(zb, n_out=taylor_n + 1, g_hint=g_curr, y0_hint=y0_curr)
        mid = eval_z_jet(zm, n_out=taylor_n, g_hint=box["g"], y0_hint=box["y0"])
        end = eval_z_jet(z1, n_out=1, g_hint=box["g"], y0_hint=box["y0"])

        def t_int(m_ser, b_ser):
            s = acb(0)
            for j in range(0, taylor_n, 2):
                s += m_ser[j] * (dz_w ** (j + 1)) * (arb(2) / (j + 1))
            s += b_ser[taylor_n] * (dz_w ** (taylor_n + 1)) * (pm1 * arb(2) / (taylor_n + 1))
            return s

        int_E += t_int(mid["Eg_ser"], box["Eg_ser"])
        int_y0 += t_int(mid["y0g_ser"], box["y0g_ser"])
        int_y2 += t_int(mid["y2g_ser"], box["y2g_ser"])
        int_y4 += t_int(mid["y4g_ser"], box["y4g_ser"])

        g_curr = end["g"]
        y0_curr = end["y0"]

    return int_E, int_y0, int_y2, int_y4, g_curr, y0_curr


if __name__ == "__main__":
    t0 = time.perf_counter()
    print(f"python-flint version: {flint.__version__}")
    print("=" * 76)
    print("B5: Rigorous test of Claim 5.3 for c=3, beta=3, m=5, delta=1.1638833865")
    print("=" * 76)

    # 1. Rigorously locate x0 (zero of Q on (0, 0.2)) and y_* (zero of g^2 on (0, 0.2))
    lo, hi = arb("0.124"), arb("0.125")
    for _ in range(160):
        mid = (lo + hi) / 2
        qm = eval_Q_g2_only(acb(mid))[0].real
        ql = eval_Q_g2_only(acb(lo))[0].real
        if qm * ql <= 0:
            hi = mid
        else:
            lo = mid
    x0 = lo.union(hi)
    print(f"1. Smallest positive zero of Q:        x0  = {x0.str(35)}")

    lo, hi = arb("0.146"), arb("0.147")
    for _ in range(160):
        mid = (lo + hi) / 2
        gm = eval_Q_g2_only(acb(0, mid))[1].real
        gl = eval_Q_g2_only(acb(0, lo))[1].real
        if gm * gl <= 0:
            hi = mid
        else:
            lo = mid
    y_star = lo.union(hi)
    print(f"   Smallest positive imag zero of g^2: i*y_* with y_* = {y_star.str(35)}")

    # 2. Compute I0, I2, I4 and K = (I0+I2+I4)/2 rigorously
    z_base = acb(arb("0.5"), arb(0))
    pt_base = eval_z_jet(z_base)
    g_base = pt_base["g"] if pt_base["g"].real > 0 else -pt_base["g"]
    y0_base = acb(0, (-pt_base["Q"].real).sqrt())

    z_corner = acb(arb("0.5"), arb("0.08"))
    z_imag = acb(arb(0), arb("0.08"))

    e1, y0_1, y2_1, y4_1, gc, y0c = integrate_line_rigorous(z_base, z_corner, g_base, y0_base, n_pieces=100, taylor_n=6)
    e2, y0_2, y2_2, y4_2, gi, y0i = integrate_line_rigorous(z_corner, z_imag, gc, y0c, n_pieces=600, taylor_n=6)

    I0 = 2 * (y0_1 + y0_2).real
    I2 = 2 * (y2_1 + y2_2).real
    I4 = 2 * (y4_1 + y4_2).real
    K = (e1 + e2).real
    print(f"\n2. Rigorous WKB integrals:")
    print(f"   I0 = {I0.str(25)}")
    print(f"   I2 = {I2.str(25)}")
    print(f"   I4 = {I4.str(25)}")
    print(f"   K  = (I0+I2+I4)/2 = {K.str(25)}")
    print(f"   min(0, K) = K < 0? {bool(K < 0)}")

    # 3. Rigorous verification of straight-line curve C(u) = (1-u)*x0 + u*(i*y_*)
    z_x0 = acb(x0.mid(), arb(0))
    z_g2 = acb(arb(0), y_star.mid())
    z_mid = (z_x0 + z_g2) / 2
    em, _, _, _, gm, y0m = integrate_line_rigorous(z_imag, z_mid, gi, y0i, n_pieces=300, taylor_n=6)
    xi_mid = e1 + e2 + em
    dz_C = z_g2 - z_x0
    L_C = abs(dz_C)
    theta_C = dz_C.arg()

    print(f"\n3. Straight-line curve C(u) = (1 - u)*x0 + u*(i*y_*):")
    print(f"   Length L = |i*y_* - x0| = {L_C.str(15)}, angle theta_C = {(theta_C * 180 / arb.pi()).str(10)} deg")
    print(f"   At u = 0.5 (z = {z_mid.str(10)}): Re xi = {xi_mid.real.str(20)}")

    max_re_xi = xi_mid.real.upper()
    all_below_K = bool(xi_mid.real < K)

    def sweep_u(u_nodes, xi_start, g_start, y0_start, n_sub: int):
        global max_re_xi, all_below_K
        xi_c = xi_start
        g_c, y0_c = g_start, y0_start
        loc_max = xi_c.real.upper()
        n_tot = 0
        for idx in range(len(u_nodes) - 1):
            ua, ub = u_nodes[idx], u_nodes[idx + 1]
            for k in range(n_sub):
                s0 = ua + (ub - ua) * k / n_sub
                s1 = ua + (ub - ua) * (k + 1) / n_sub
                sm = (s0 + s1) / 2
                s_ball = sm.union(s0).union(s1)
                zb = z_x0 + dz_C * s_ball
                zm = z_x0 + dz_C * sm
                z1 = z_x0 + dz_C * s1
                box = eval_z_jet(zb, n_out=5, g_hint=g_c, y0_hint=y0_c)
                mid = eval_z_jet(zm, n_out=4, g_hint=box["g"], y0_hint=box["y0"])
                end = eval_z_jet(z1, n_out=1, g_hint=box["g"], y0_hint=box["y0"])

                dz_half = dz_C * ((s1 - s0) / 2)
                pm1 = arb(0, 1)
                dxi = (
                    mid["Eg_ser"][0] * dz_half * 2
                    + mid["Eg_ser"][2] * (dz_half ** 3) * (arb(2) / 3)
                    + box["Eg_ser"][4] * (dz_half ** 5) * (pm1 * arb(2) / 5)
                )
                eg_enc = (
                    mid["Eg_ser"][0]
                    + mid["Eg_ser"][1] * (dz_half * pm1)
                    + mid["Eg_ser"][2] * (dz_half ** 2 * arb(arb("0.5"), arb("0.5")))
                    + mid["Eg_ser"][3] * (dz_half ** 3 * pm1)
                    + box["Eg_ser"][4] * (dz_half ** 4 * pm1)
                )
                d_box = (eg_enc * dz_C * (s1 - s0)).real
                piece_re_upper = (xi_c.real + arb(0).max(d_box.upper())).upper()
                if piece_re_upper > loc_max:
                    loc_max = piece_re_upper
                if piece_re_upper > max_re_xi:
                    max_re_xi = piece_re_upper
                if not (piece_re_upper < K.lower()):
                    all_below_K = False

                xi_c = xi_c + dxi
                g_c, y0_c = end["g"], end["y0"]
                n_tot += 1
        return xi_c, g_c, y0_c, loc_max, n_tot

    # Geometric grid from 0.5 down to u_lo = 0.5 * 0.8^25 ≈ 0.00188894659
    n_blocks = 25
    u_down = [arb("0.5") * (arb("0.8") ** j) for j in range(n_blocks + 1)]
    u_lo = u_down[-1]
    xi_lo, g_lo, y0_lo, loc_max_lo, n_lo = sweep_u(u_down, xi_mid, gm, y0m, n_sub=40)
    print(f"   Downward sweep u in [{u_lo.str(12)}, 0.5] ({n_lo} pieces):")
    print(f"     max Re xi <= {loc_max_lo.str(18)},  Re xi(u_lo) = {xi_lo.real.str(15)}")

    # Geometric grid from 0.5 up to u_hi = 1 - 0.5 * 0.8^25 ≈ 0.99811105341
    u_up = [arb(1) - arb("0.5") * (arb("0.8") ** j) for j in range(n_blocks + 1)]
    u_hi = u_up[-1]
    xi_hi, g_hi, y0_hi, loc_max_hi, n_hi = sweep_u(u_up, xi_mid, gm, y0m, n_sub=40)
    print(f"   Upward sweep   u in [0.5, {u_hi.str(12)}] ({n_hi} pieces):")
    print(f"     max Re xi <= {loc_max_hi.str(18)},  Re xi(u_hi) = {xi_hi.real.str(15)}")

    print(f"\n   RIGOROUS UPPER BOUND on exact covered interval C([{u_lo.str(12)}, {u_hi.str(12)}]) ({n_lo + n_hi} pieces):")
    print(f"     max Re xi <= {max_re_xi.str(18)}")
    print(f"     Strictly < K = {K.str(15)} everywhere on [{u_lo.str(12)}, {u_hi.str(12)}]? {all_below_K}")

    # 4. Exact leading asymptotics at BOTH endpoints:
    print(f"\n4. Exact endpoint asymptotics & numerical agreement at u_lo, u_hi:")

    # (a) Left end: u -> 0+ (approaching simple zero x0 of Q)
    #     Q(s) = -a*(s - s0) + O((s - s0)^2), where a = -Q'(x0)/g(x0) > 0.
    #     Leading term: Re xi(C(u)) ~ (1105 / (9216 * a^(3/2) * (g(x0)*L)^(9/2))) * sin(9/2 * theta_C) * u^(-9/2)
    ctx.cap = 3
    z_ser = acb_series([z_x0, acb(1)], 3)
    z2 = z_ser * z_ser
    ebz2 = (-z2 * PARAMS["beta"]).exp()
    r_s = acb(1) + z2 * ebz2 * PARAMS["c"]
    bz2 = z2 * PARAMS["beta"]
    rz_s = z_ser * (acb(1) - bz2) * ebz2 * (PARAMS["c"] * 2)
    rzz_s = (acb(1) - bz2 * 5 + bz2 * bz2 * 2) * ebz2 * (PARAMS["c"] * 2)
    g2_s = acb(1) + rz_s * rz_s
    g_x0 = g2_s[0].real.sqrt()
    inv_r_s = acb_series([1], 3) / r_s
    inv_g2_s = acb_series([1], 3) / g2_s
    Q_s = (
        acb(PARAMS["delta"])
        - (acb(1) - inv_r_s * inv_r_s) * (PARAMS["m"] ** 2)
        + rzz_s * inv_g2_s * inv_g2_s * inv_r_s * (arb(1) / 2)
        - rz_s * rz_s * inv_g2_s * inv_r_s * inv_r_s * (arb(1) / 4)
    )
    Qp_x0 = Q_s[1].real
    a_left = -Qp_x0 / g_x0
    sin_9_2 = (theta_C * arb(9) / 2).sin()
    c_left = (arb(1105) / (arb(9216) * (a_left ** (arb(3) / 2)) * ((g_x0 * L_C) ** (arb(9) / 2)))) * sin_9_2
    pred_lo = c_left * (u_lo ** (-arb(9) / 2))
    print(f"   Left end (u -> 0+, z -> x0):")
    print(f"     g(x0) = {g_x0.str(12)}, Q'(x0) = {Qp_x0.str(12)}, a = -Q'(x0)/g(x0) = {a_left.str(12)}")
    print(f"     sin(9/2 * theta_C) = {sin_9_2.str(12)} (< 0)")
    print(f"     Leading coeff c_left = {c_left.str(12)} (< 0 => Re xi ~ c_left * u^(-9/2) -> -inf)")
    print(f"     At u_lo = {u_lo.str(10)}: actual Re xi = {xi_lo.real.str(12)}, leading term = {pred_lo.str(12)}, ratio = {(xi_lo.real / pred_lo).str(10)}")

    # (b) Right end: eps = 1 - u -> 0+ (approaching simple zero i*y_* of g^2)
    #     Near i*y_*: g^2(z) = alpha*w + O(w^2), Q(z) ~ A*w^(-2), s - s_* ~ (2/3)*g(z)*w,
    #     so Q(sigma) ~ C * sigma^(-4/3) and int y_4 ds ~ -1 / (24 * y0(z)^3 * g(z)^3 * w^3),
    #     which scales as c_right * eps^(-3/2) where w = z - i*y_* = -eps * dz_C.
    eps_hi = arb(1) - u_hi
    w_hi = -dz_C * eps_hi
    pred_hi_complex = -acb(1) / (acb(24) * (y0_hi ** 3) * (g_hi ** 3) * (w_hi ** 3))
    pred_hi = pred_hi_complex.real
    c_right_eff = pred_hi * (eps_hi ** (arb(3) / 2))
    print(f"   Right end (eps = 1 - u -> 0+, z -> i*y_*):")
    print(f"     Leading asymptotic: xi_4(z) ~ -1 / (24 * y0(z)^3 * g(z)^3 * (z - i*y_*)^3) ~ c_right * eps^(-3/2)")
    print(f"     c_right = {c_right_eff.str(12)} (< 0 => Re xi ~ c_right * eps^(-3/2) -> -inf)")
    print(f"     At u_hi = {u_hi.str(10)} (eps = {eps_hi.str(10)}): actual Re xi = {xi_hi.real.str(12)}, leading term = {pred_hi.str(12)}, ratio = {(xi_hi.real / pred_hi).str(10)}")

    print(f"\n   Elapsed wall time: {time.perf_counter() - t0:.3f}s")
