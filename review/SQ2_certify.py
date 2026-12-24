"""
SQ2_certify.py
Independent rigorous interval/ball-arithmetic certificate for SQ2 Part B (B1, B2, B3)
using python-flint (Arb: arb, acb, acb_series).

Checks H1..H6 on whole pieces covering [0, pi/2] (never at sample points only),
using closed-form r', r'', y2, y4 (verified identically equal to the Section 2
recurrence) together with midpoint Taylor polynomials + whole-piece Taylor
remainder (5.6(c)) and adaptive subdivision where needed.
"""
import time
from fractions import Fraction
import flint
from flint import arb, acb, acb_series, ctx


def frac_to_arb(val_str: str) -> arb:
    """Convert an exact decimal/integer string to an exact arb ball via Fraction."""
    fr = Fraction(val_str)
    return arb(fr.numerator) / arb(fr.denominator)


def acb_contains_zero(z: acb) -> bool:
    """True if the complex rectangular ball z contains 0."""
    return z.real.contains(0) and z.imag.contains(0)


def acb_series_sqrt_branch(F: acb_series, sign_hint: acb = None) -> acb_series:
    """
    Compute sqrt(F) as an acb_series without hitting the principal branch cut (-inf, 0].
    Verifies 0 is strictly outside F[0].
    """
    c0 = F[0]
    if acb_contains_zero(c0):
        raise ValueError(f"sqrt input ball contains zero: {c0}")

    candidates = [
        (acb(1, 0), acb(1, 0)),
        (acb(-1, 0), acb(0, 1)),
        (acb(0, 1), acb(1, -1) / arb(2).sqrt()),
        (acb(0, -1), acb(1, 1) / arb(2).sqrt()),
    ]
    u_sel = None
    inv_sqrt_u = None
    for u, isu in candidates:
        if (u * c0).real > 0:
            u_sel = u
            inv_sqrt_u = isu
            break
    if u_sel is None:
        ang = c0.mid().arg()
        u_sel = (-acb(0, 1) * ang).exp()
        inv_sqrt_u = (acb(0, 1) * ang / 2).exp()
        if not ((u_sel * c0).real > 0):
            raise ValueError(f"Could not rotate ball away from branch cut: {c0}")

    Fu = acb_series([F[k] * u_sel for k in range(len(F))], len(F))
    sFu = Fu.sqrt()
    res = acb_series([sFu[k] * inv_sqrt_u for k in range(len(sFu))], len(sFu))

    if sign_hint is not None:
        pos_ov = res[0].overlaps(sign_hint)
        neg_ov = (-res[0]).overlaps(sign_hint)
        if pos_ov and not neg_ov:
            return res
        elif neg_ov and not pos_ov:
            return -res
        else:
            raise ValueError(
                f"Ambiguous sqrt branch continuity: res[0]={res[0]}, hint={sign_hint}"
            )
    return res


def taylor_enclose_acb(mid_ser: acb_series, box_ser: acb_series, n: int, w: arb) -> acb:
    """
    Rigorous enclosure of f(t) on [t0 - w, t0 + w] using 5.6(c):
      f(t) in sum_{k=0}^{n-1} mid_ser[k] * tau^k + box_ser[n] * [-1, 1] * w^n
    """
    pm1 = arb(0, 1)
    res = mid_ser[0]
    wk = arb(1)
    for k in range(1, n):
        wk = wk * w
        if k % 2 == 0:
            tau_k = arb(wk / 2, wk / 2)
        else:
            tau_k = pm1 * wk
        res = res + mid_ser[k] * tau_k
    wn = wk * w
    res = res + box_ser[n] * (pm1 * wn)
    return res


def taylor_enclose_deriv_acb(mid_ser: acb_series, box_ser: acb_series, n: int, w: arb) -> acb:
    """
    Rigorous enclosure of f'(t) on [t0 - w, t0 + w] using 5.6(c).
    """
    pm1 = arb(0, 1)
    res = mid_ser[1]
    wk = arb(1)
    for k in range(1, n - 1):
        wk = wk * w
        if k % 2 == 0:
            tau_k = arb(wk / 2, wk / 2)
        else:
            tau_k = pm1 * wk
        res = res + mid_ser[k + 1] * ((k + 1) * tau_k)
    wn1 = wk * w
    res = res + box_ser[n] * (n * pm1 * wn1)
    return res


def eval_wkb_jet_in_t(t_ball: arb, params: dict, n_rho: int, n_f: int, g_hint: acb = None, y0_hint: acb = None):
    c = params["c"]
    beta = params["beta"]
    m2 = params["m"] ** 2
    delta = params["delta"]
    p0 = params["p0"]
    p1 = params["p1"]
    p2 = params["p2"]

    L_q = max(n_rho + 6, n_f + 4, 7)
    L_init = L_q + 1  # only need 1 derivative of z for dz/dt!

    old_cap = ctx.cap
    ctx.cap = L_init
    try:
        t_ser = acb_series([acb(t_ball), acb(1)], L_init)
        two_t = t_ser * 2
        four_t = t_ser * 4
        exponent = acb(p0) + two_t.cos() * p1 + four_t.cos() * p2 + t_ser * acb(0, 1)
        z = exponent.exp()
        dz = z.derivative()  # length L_q

        ctx.cap = L_q
        def trunc(F: acb_series, out_len: int) -> acb_series:
            return acb_series([F[k] for k in range(out_len)], out_len)

        z_q = trunc(z, L_q)
        dz_q = trunc(dz, L_q)
        if acb_contains_zero(dz_q[0]):
            raise ValueError(f"dz/dt contains zero: {dz_q[0]}")

        # Closed-form r, r_z, r_zz (eliminates 2 derivatives and 2 divisions by dz/dt!)
        z2 = z_q * z_q
        ebz2 = (-z2 * beta).exp()
        r_q = acb(1) + z2 * ebz2 * c
        if acb_contains_zero(r_q[0]):
            raise ValueError(f"r contains zero: {r_q[0]}")

        bz2 = z2 * beta
        rz_q = z_q * (acb(1) - bz2) * ebz2 * (c * 2)
        rzz_q = (acb(1) - bz2 * 5 + bz2 * bz2 * 2) * ebz2 * (c * 2)

        g2 = acb(1) + rz_q * rz_q
        if acb_contains_zero(g2[0]):
            raise ValueError(f"g^2 contains zero: {g2[0]}")
        g = acb_series_sqrt_branch(g2, sign_hint=g_hint)

        inv_r = acb_series([1], L_q) / r_q
        inv_r2 = inv_r * inv_r
        inv_g2 = acb_series([1], L_q) / g2
        inv_g4 = inv_g2 * inv_g2

        Q = (
            acb(delta)
            - (acb(1) - inv_r2) * m2
            + rzz_q * inv_g4 * inv_r * (arb(1) / 2)
            - rz_q * rz_q * inv_g2 * inv_r2 * (arb(1) / 4)
        )
        if acb_contains_zero(Q[0]):
            raise ValueError(f"Q contains zero: {Q[0]}")

        y0 = acb_series_sqrt_branch(Q, sign_hint=y0_hint)

        ds_dt = g * dz_q
        inv_ds_dt = acb_series([1], L_q) / ds_dt

        def Ds(F: acb_series, out_len: int) -> acb_series:
            ctx.cap = out_len
            dF = F.derivative()
            return trunc(dF, out_len) * trunc(inv_ds_dt, out_len)

        # Compute Q', Q'', Q''', Q^(4) (with ' = d/ds)
        Q1 = Ds(Q, L_q - 1)
        Q2 = Ds(Q1, L_q - 2)
        Q3 = Ds(Q2, L_q - 3)
        L4 = L_q - 4
        Q4 = Ds(Q3, L4)

        ctx.cap = L4
        Q_0 = trunc(Q, L4)
        Q_1 = trunc(Q1, L4)
        Q_2 = trunc(Q2, L4)
        Q_3 = trunc(Q3, L4)
        y0_4 = trunc(y0, L4)

        inv_y0 = acb_series([1], L4) / y0_4
        inv_Q = inv_y0 * inv_y0
        inv_Q2 = inv_Q * inv_Q
        inv_y0_5 = inv_Q2 * inv_y0
        inv_y0_11 = inv_y0_5 * inv_y0_5 * inv_y0

        # Exact closed-form y2 and y4:
        # y2 = (4 Q Q'' - 5 (Q')^2) / (32 y0^5)
        y2 = (Q_0 * Q_2 * 4 - Q_1 * Q_1 * 5) * inv_y0_5 * (arb(1) / 32)

        # y4 = (64 Q^3 Q^(4) - 448 Q^2 Q' Q''' - 304 Q^2 (Q'')^2 + 1768 Q (Q')^2 Q'' - 1105 (Q')^4) / (2048 y0^11)
        Q_0_2 = Q_0 * Q_0
        Q_1_2 = Q_1 * Q_1
        num4 = (
            Q_0_2 * Q_0 * Q4 * 64
            - Q_0_2 * Q_1 * Q_3 * 448
            - Q_0_2 * Q_2 * Q_2 * 304
            + Q_0 * Q_1_2 * Q_2 * 1768
            - Q_1_2 * Q_1_2 * 1105
        )
        y4 = num4 * inv_y0_11 * (arb(1) / 2048)

        E_corr = y2 + y4
        E = y0_4 + E_corr

        if acb_contains_zero(E[0]):
            raise ValueError(f"E contains zero: {E[0]}")

        L5 = L4 - 1
        E1 = Ds(E, L5)
        L6 = L4 - 2
        E2 = Ds(E1, L6)

        ctx.cap = L6
        E_6 = trunc(E, L6)
        E1_6 = trunc(E1, L6)
        y0_6 = trunc(y0_4, L6)
        Ec_6 = trunc(E_corr, L6)
        inv_E_6 = acb_series([1], L6) / E_6

        rho = (
            y0_6 * Ec_6 * 2
            + Ec_6 * Ec_6
            - E2 * inv_E_6 * (arb(1) / 2)
            + E1_6 * E1_6 * inv_E_6 * inv_E_6 * (arb(3) / 4)
        )
        j_complex = rho * inv_E_6 * trunc(ds_dt, L6)

        ctx.cap = L4
        ds_dt_4 = trunc(ds_dt, L4)
        f_ser = E * ds_dt_4
        f0_ser = y0_4 * ds_dt_4
        f2_ser = y2 * ds_dt_4
        f4_ser = y4 * ds_dt_4

        return {
            "z": z_q[0],
            "r_ser": trunc(r_q, L4),
            "g2_ser": trunc(g2, L4),
            "Q_ser": Q_0,
            "E_ser": E,
            "g": g[0],
            "y0": y0[0],
            "Q": Q[0],
            "E": E[0],
            "r": r_q[0],
            "g2": g2[0],
            "j_complex_ser": j_complex,
            "f_ser": f_ser,
            "f0_ser": f0_ser,
            "f2_ser": f2_ser,
            "f4_ser": f4_ser,
        }
    finally:
        ctx.cap = old_cap


def certify_case(
    name: str,
    param_strs: dict,
    init_pieces: int = 256,
    taylor_n: int = 6,
    rho_n: int = 2,
    dps: int = 50,
    max_depth: int = 10,
    j_tol: str = "1e-5",
):
    t_start = time.perf_counter()
    ctx.dps = dps

    params = {k: frac_to_arb(v) for k, v in param_strs.items()}
    pi_half = arb.pi() / 2

    print("=" * 76)
    print(f"CASE: {name}")
    print(f"Params: {param_strs}")
    print(f"Settings: init_pieces={init_pieces}, taylor_n={taylor_n}, rho_n={rho_n}, dps={dps}, max_depth={max_depth}")
    print("=" * 76)

    pt0 = eval_wkb_jet_in_t(arb(0), params, n_rho=1, n_f=2)
    if pt0["g"].real < 0:
        g_hint_0 = -pt0["g"]
    elif pt0["g"].real > 0:
        g_hint_0 = pt0["g"]
    else:
        print("FAIL at t=0: g(x+) sign undecided:", pt0["g"])
        return {"passed": False, "failed": ["H1"]}

    if not (pt0["Q"].real < 0 and pt0["Q"].imag.contains(0)):
        print("FAIL at t=0: Q(x+) is not strictly negative real:", pt0["Q"])
        return {"passed": False, "failed": ["H2"]}
    y0_hint_0 = acb(0, (-pt0["Q"].real).sqrt())

    pt0 = eval_wkb_jet_in_t(arb(0), params, n_rho=1, n_f=2, g_hint=g_hint_0, y0_hint=y0_hint_0)
    ratio_xplus = pt0["E"] / pt0["y0"]
    h6_ok = bool(ratio_xplus.real > 0)
    print(f"At t=0 (x+ = {pt0['z'].real.str(12)}):")
    print(f"  Q(x+)       = {pt0['Q'].real.str(15)}")
    print(f"  g(x+)       = {pt0['g'].real.str(15)}")
    print(f"  E(x+)/y0(x+)= {ratio_xplus.real.str(18)}  (H6 > 0? {h6_ok})")

    stack = []
    for k in range(init_pieces - 1, -1, -1):
        t_a = pi_half * k / init_pieces
        t_b = pi_half * (k + 1) / init_pieces
        stack.append((t_a, t_b, 0))

    darg_r = arb(0)
    darg_g2 = arb(0)
    darg_Q = arb(0)

    min_abs_E = None
    h_signs = []
    hp_signs = []
    piece_bounds = []
    j_piece_upper = []
    j_piece_lower = []

    int_E = acb(0)
    int_y0 = acb(0)
    int_y2 = acb(0)
    int_y4 = acb(0)

    prev_end = pt0
    prev_g = pt0["g"]
    prev_y0 = pt0["y0"]

    h1_ok = True
    h2_ok = True
    h3_ok = True
    fail_reason = None
    n_accepted = 0
    max_used_depth = 0

    n_f_box = taylor_n + 1
    n_rho_box = rho_n + 1

    while stack:
        t_a, t_b, depth = stack.pop()
        t_mid = (t_a + t_b) / 2
        w = (t_b - t_a) / 2
        t_ball = t_mid.union(t_a).union(t_b)

        need_split = False
        err_msg = None
        try:
            box = eval_wkb_jet_in_t(t_ball, params, n_rho=n_rho_box, n_f=n_f_box, g_hint=prev_g, y0_hint=prev_y0)
            mid = eval_wkb_jet_in_t(t_mid, params, n_rho=rho_n, n_f=taylor_n, g_hint=box["g"], y0_hint=box["y0"])
            end = eval_wkb_jet_in_t(t_b, params, n_rho=1, n_f=2, g_hint=box["g"], y0_hint=box["y0"])

            r_enc = taylor_enclose_acb(mid["r_ser"], box["r_ser"], taylor_n, w)
            g2_enc = taylor_enclose_acb(mid["g2_ser"], box["g2_ser"], taylor_n, w)
            Q_enc = taylor_enclose_acb(mid["Q_ser"], box["Q_ser"], taylor_n, w)
            E_enc = taylor_enclose_acb(mid["E_ser"], box["E_ser"], taylor_n, w)

            if acb_contains_zero(r_enc) or acb_contains_zero(g2_enc):
                need_split = True
                err_msg = "H1 enclosure contains 0"
            elif acb_contains_zero(Q_enc):
                need_split = True
                err_msg = "H2 Q enclosure contains 0"
            elif acb_contains_zero(E_enc):
                need_split = True
                err_msg = "H3 E enclosure contains 0"
            else:
                for key in ("r", "g2", "Q"):
                    ratio = end[key] / prev_end[key]
                    if ratio.imag.contains(0) and not (ratio.real > 0):
                        need_split = True
                        err_msg = f"arg ratio for {key} hits branch cut"
                        break
                if not need_split:
                    j_enc = taylor_enclose_acb(mid["j_complex_ser"], box["j_complex_ser"], rho_n, w)
                    j_mid_abs = abs(mid["j_complex_ser"][0]).upper()
                    j_rad = max(j_enc.real.rad(), j_enc.imag.rad())
                    if depth < max_depth and j_rad * (t_b - t_a) > arb(j_tol) and j_rad > arb("0.05") * j_mid_abs:
                        need_split = True
                        err_msg = "j_enc remainder too wide"
        except ValueError as exc:
            need_split = True
            err_msg = str(exc)

        if need_split:
            if depth < max_depth:
                stack.append((t_mid, t_b, depth + 1))
                stack.append((t_a, t_mid, depth + 1))
                continue
            else:
                fail_reason = f"[{t_a.str(8)}, {t_b.str(8)}] (depth {depth}): {err_msg}"
                if "r contains zero" in err_msg or "g^2 contains zero" in err_msg or "H1" in err_msg:
                    h1_ok = False
                elif "Q contains zero" in err_msg or "H2" in err_msg:
                    h2_ok = False
                elif "E contains zero" in err_msg or "H3" in err_msg:
                    h3_ok = False
                print("  STOPPED:", fail_reason)
                break

        n_accepted += 1
        if depth > max_used_depth:
            max_used_depth = depth
        piece_bounds.append((t_a, t_b))

        for key in ("r", "g2", "Q"):
            da = (end[key] / prev_end[key]).arg()
            if key == "r":
                darg_r += da
            elif key == "g2":
                darg_g2 += da
            else:
                darg_Q += da

        e_low = abs(E_enc).lower()
        if min_abs_E is None or e_low < min_abs_E:
            min_abs_E = e_low

        f_enc = taylor_enclose_acb(mid["f_ser"], box["f_ser"], taylor_n, w)
        fp_enc = taylor_enclose_deriv_acb(mid["f_ser"], box["f_ser"], taylor_n, w)
        h_box = f_enc.real
        hp_box = fp_enc.real

        if h_box > 0:
            h_signs.append(+1)
        elif h_box < 0:
            h_signs.append(-1)
        else:
            h_signs.append(0)

        if hp_box > 0:
            hp_signs.append(+1)
        elif hp_box < 0:
            hp_signs.append(-1)
        else:
            hp_signs.append(0)

        j_piece_upper.append((abs(j_enc) * (t_b - t_a)).upper())
        j_piece_lower.append((abs(j_enc) * (t_b - t_a)).lower())

        pm1 = arb(0, 1)
        rem_factor = pm1 * (2 * (w ** (taylor_n + 1)) / (taylor_n + 1))

        def taylor_int(mid_ser, box_ser):
            s_val = acb(0)
            for j in range(0, taylor_n, 2):
                s_val += mid_ser[j] * (2 * (w ** (j + 1)) / (j + 1))
            s_val += box_ser[taylor_n] * rem_factor
            return s_val

        int_E += taylor_int(mid["f_ser"], box["f_ser"])
        int_y0 += taylor_int(mid["f0_ser"], box["f0_ser"])
        int_y2 += taylor_int(mid["f2_ser"], box["f2_ser"])
        int_y4 += taylor_int(mid["f4_ser"], box["f4_ser"])

        prev_end = end
        prev_g = end["g"]
        prev_y0 = end["y0"]

    elapsed = time.perf_counter() - t_start

    if fail_reason is not None:
        print(f"RESULT: REFUSED ({fail_reason}) after {n_accepted} pieces in {elapsed:.3f}s")
        return {"passed": False, "failed": [fail_reason], "elapsed": elapsed}

    w_r = 2 * darg_r / arb.pi()
    w_g2 = 2 * darg_g2 / arb.pi()
    w_Q = 2 * darg_Q / arb.pi()

    def check_winding(w_ball: arb, expected: int) -> bool:
        return w_ball.contains(expected) and abs(w_ball - expected) < arb(1) / 2

    w_r_ok = check_winding(w_r, 0)
    w_g2_ok = check_winding(w_g2, 0)
    w_Q_ok = check_winding(w_Q, 2)
    h1_ok = h1_ok and w_r_ok and w_g2_ok
    h2_ok = h2_ok and w_Q_ok

    h4_ok = False
    run_start = None
    run_end = None
    t_change_lo = None
    t_change_hi = None
    if h_signs[0] != 0 and h_signs[-1] != 0 and h_signs[0] == -h_signs[-1]:
        first_sign = h_signs[0]
        last_sign = h_signs[-1]
        i = 0
        while i < n_accepted and h_signs[i] == first_sign:
            i += 1
        j = n_accepted - 1
        while j >= 0 and h_signs[j] == last_sign:
            j -= 1
        if i <= j:
            run_start, run_end = i, j
            hp_run = hp_signs[i:j + 1]
            if all(s == hp_run[0] and s != 0 for s in hp_run):
                h4_ok = True
                t_change_lo = piece_bounds[i][0]
                t_change_hi = piece_bounds[j][1]
        else:
            run_start, run_end = j, i
            hp_run = hp_signs[j:i + 1]
            if all(s == hp_run[0] and s != 0 for s in hp_run):
                h4_ok = True
                t_change_lo = piece_bounds[j][0]
                t_change_hi = piece_bounds[i][1]

    J1_upper = None
    J2_upper = None
    J1_lower = None
    J2_lower = None
    B_upper = None
    h5_ok = False
    if h4_ok:
        J2_upper = (arb(2) * sum(j_piece_upper[:run_end + 1], arb(0))).upper()
        J1_upper = (arb(2) * sum(j_piece_upper[run_start:], arb(0))).upper()
        J2_lower = (arb(2) * sum(j_piece_lower[:run_start], arb(0))).lower()
        J1_lower = (arb(2) * sum(j_piece_lower[run_end + 1:], arb(0))).lower()
        ln3 = arb(3).log()
        if J1_upper < ln3 and J2_upper < ln3:
            h5_ok = True
            term1 = -(arb(1) - (J1_upper.exp() - 1) / 2).log()
            term2 = -(arb(1) - (J2_upper.exp() - 1) / 2).log()
            B_upper = (term1 + term2).upper()

    I0 = 2 * int_y0.real
    I2 = 2 * int_y2.real
    I4 = 2 * int_y4.real
    I_sum = 2 * int_E.real
    i0_pos = bool(I0 > 0)

    print(f"Partition: {n_accepted} pieces covering [0, pi/2] (max subdivision depth: {max_used_depth})")
    print(f"Windings (exact integer checks):")
    print(f"  wind(r)  = {w_r.str(12)}  -> 0? {w_r_ok}")
    print(f"  wind(g2) = {w_g2.str(12)}  -> 0? {w_g2_ok}")
    print(f"  wind(Q)  = {w_Q.str(12)}  -> 2? {w_Q_ok}")
    print(f"Hypotheses:")
    print(f"  H1 (r, g^2 nonzero & wind 0): {h1_ok}")
    print(f"  H2 (Q nonzero & wind 2):      {h2_ok}")
    print(f"  H3 (E nonzero on G):          {h3_ok},  min |E| >= {min_abs_E.str(15)}")
    print(f"  H4 (unique sign change in Q1):{h4_ok}")
    if h4_ok:
        print(f"     h signs before/after: {h_signs[0]:+d} -> {h_signs[-1]:+d}, h' on run: {hp_signs[run_start]:+d}")
        print(f"     run pieces: [{run_start}..{run_end}] out of 0..{n_accepted-1}")
        print(f"     t in [{t_change_lo.lower().str(18)}, {t_change_hi.upper().str(18)}]")
    else:
        print(f"     h_signs summary: first={h_signs[0]}, last={h_signs[-1]}, zero_count={h_signs.count(0)}")
    print(f"  H5 (J_j < ln 3 = {arb(3).log().str(12)}): {h5_ok}")
    if J1_upper is not None:
        print(f"     J1 (= J3) in [{J1_lower.str(18)}, {J1_upper.str(18)}]")
        print(f"     J2 (= J4) in [{J2_lower.str(18)}, {J2_upper.str(18)}]")
        if not h5_ok and J1_lower > arb(3).log():
            print(f"     RIGOROUS DISPROOF OF H5: J1 >= {J1_lower.str(15)} > ln 3 = {arb(3).log().str(15)}")
    print(f"  H6 (E/y0 > 0 at x+):          {h6_ok}")
    print(f"WKB integrals (I0 > 0? {i0_pos}):")
    print(f"  I0         = {I0.str(35)}")
    print(f"  I2         = {I2.str(35)}")
    print(f"  I4         = {I4.str(35)}")
    print(f"  I0+I2+I4   = {I_sum.str(35)}")
    if B_upper is not None:
        print(f"  B          <= {B_upper.str(18)}")
        lo_theta = (I_sum - B_upper).lower()
        hi_theta = (I_sum + B_upper).upper()
        print(f"  Certified Theta_G in [{lo_theta.str(25)}, {hi_theta.str(25)}]")

    all_ok = h1_ok and h2_ok and h3_ok and h4_ok and h5_ok and h6_ok and i0_pos
    failed = []
    if not h1_ok: failed.append("H1")
    if not h2_ok: failed.append("H2")
    if not h3_ok: failed.append("H3")
    if not h4_ok: failed.append("H4")
    if not h5_ok: failed.append("H5")
    if not h6_ok: failed.append("H6")
    if not i0_pos: failed.append("I0>0")
    print(f"OVERALL: {'CERTIFIED' if all_ok else 'REFUSED (' + ', '.join(failed) + ')'}  (wall time: {elapsed:.3f}s)")
    print()

    return {
        "passed": all_ok,
        "failed": failed,
        "n_pieces": n_accepted,
        "I_sum": I_sum,
        "B_upper": B_upper,
        "J1_upper": J1_upper,
        "J2_upper": J2_upper,
        "min_abs_E": min_abs_E,
        "t_change": (t_change_lo, t_change_hi),
        "elapsed": elapsed,
    }


if __name__ == "__main__":
    print(f"python-flint version: {flint.__version__}")
    certify_case(
        "B1",
        {"c": "0.5", "beta": "1", "m": "80", "delta": "0", "p0": "-0.408", "p1": "0.472", "p2": "-0.072"},
        init_pieces=256,
        taylor_n=6,
        rho_n=4,
        dps=50,
        j_tol="1e-7",
    )
    certify_case(
        "B2",
        {"c": "1", "beta": "1", "m": "40", "delta": "0", "p0": "-0.672", "p1": "0.670", "p2": "-0.011"},
        init_pieces=256,
        taylor_n=6,
        rho_n=4,
        dps=50,
        j_tol="1e-5",
    )
    certify_case(
        "B3",
        {"c": "1", "beta": "1", "m": "20", "delta": "0", "p0": "-0.672", "p1": "0.670", "p2": "-0.011"},
        init_pieces=256,
        taylor_n=6,
        rho_n=2,
        dps=50,
        j_tol="1e-3",
    )
