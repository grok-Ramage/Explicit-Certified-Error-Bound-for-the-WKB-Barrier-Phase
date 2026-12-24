"""F1.5: Independent unscaled verification directly from SQ2 Section 2 definitions.
Uses ONLY unscaled Q, y0..y4, E, rho (no F1(a) scaling, no certify_all_m.py).
Computes m^5 J1, m^5 J2 for 14 real m (6 non-integers, 4 > 1000) across both surfaces,
and exact Theta_G via two independent high-order Taylor ODE runs (Wronskian cross-ratio) for 4 cases.
"""
import time
import mpmath as mp
from flint import arb, acb, acb_series, ctx

# Certified upper bounds copied verbatim from certify_all_m_output.txt
BOUNDS_1RANGE = {
    "0.5": dict(K1=8.3418e5, K2=1.0069e4, C=5.2099e5),
    "1":   dict(K1=1.0389e7, K2=5.3943e3, C=5.6210e6),
}
BOUNDS_8RANGE = {
    "0.5": [
        (20, 21, 6.6507e5, 8.2248e3, 3.9688e5),
        (21, 23, 6.6460e5, 7.8721e3, 3.8175e5),
        (23, 26, 6.5814e5, 7.2134e3, 3.5977e5),
        (26, 30, 6.5115e5, 6.5088e3, 3.4272e5),
        (30, 36, 6.4992e5, 5.9189e3, 3.3456e5),
        (36, 46, 6.4974e5, 5.4350e3, 3.3023e5),
        (46, 70, 6.5232e5, 5.0731e3, 3.2947e5),
        (70, float("inf"), 6.5602e5, 4.7626e3, 3.3049e5),
    ],
    "1": [
        (40, 42, 8.6906e6, 4.4891e3, 4.6408e6),
        (42, 45, 8.6191e6, 4.4210e3, 4.5348e6),
        (45, 50, 8.5709e6, 4.3617e3, 4.4417e6),
        (50, 57, 8.4698e6, 4.2447e3, 4.3247e6),
        (57, 68, 8.4149e6, 4.1534e3, 4.2541e6),
        (68, 90, 8.4024e6, 4.0783e3, 4.2216e6),
        (90, 140, 8.3409e6, 3.9935e3, 4.1769e6),
        (140, float("inf"), 8.2854e6, 3.9130e3, 4.1452e6),
    ],
}

LOOPS = {
    "0.5": ("-0.408", "0.472", "-0.072"),
    "1":   ("-0.672", "0.670", "-0.011"),
}

def make_gl_nodes_weights(n_gl=8):
    """Exact symmetric n_gl-point Gauss-Legendre nodes and weights on [-1, 1]."""
    assert n_gl % 2 == 0
    mp.mp.dps = 80
    nodes, weights = [], []
    for k in range(1, n_gl // 2 + 1):
        x0 = mp.cos(mp.pi * (k - mp.mpf("0.25")) / (n_gl + mp.mpf("0.5")))
        xk = mp.findroot(lambda x: mp.legendre(n_gl, x), x0)
        dp = mp.diff(lambda x: mp.legendre(n_gl, x), xk)
        wk = 2 / ((1 - xk**2) * dp**2)
        nodes.append(xk); weights.append(wk)
        nodes.append(-xk); weights.append(wk)
    # Sort and verify sum(weights) == 2 and exactness on x^6
    pairs = sorted(zip(nodes, weights), key=lambda p: p[0])
    assert abs(sum(w for _, w in pairs) - 2) < mp.mpf("1e-60")
    assert abs(sum(w * x**6 for x, w in pairs) - mp.mpf(2) / 7) < mp.mpf("1e-60")
    return [arb(mp.nstr(x, 68)) for x, _ in pairs], [arb(mp.nstr(w, 68)) for _, w in pairs]

ctx.prec = 350
GL_NODES, GL_WEIGHTS = make_gl_nodes_weights(8)

def eval_unscaled_wkb_point(c_a, b_a, m_a, p0_a, p1_a, p2_a, t_val, g_hint=None, y0_hint=None):
    """Evaluate unscaled E*g*z'(t), (rho/E)*g*z'(t), E, E'=dE/ds, g, y0 at real t directly from Section 2."""
    n = 8
    ctx.cap = n
    t = acb_series([acb(t_val), 1], n)
    I = acb(0, 1)
    e2, e4 = (2*I*t).exp(), (4*I*t).exp()
    i2, i4 = (-2*I*t).exp(), (-4*I*t).exp()
    half = acb(1) / 2
    ph = p0_a + p1_a * half * (e2 + i2) + p2_a * half * (e4 + i4) + I * t
    dph = p1_a * I * (e2 - i2) + 2 * p2_a * I * (e4 - i4) + I
    z = ph.exp()
    dz = dph * z
    z2 = z * z
    e = (-b_a * z2).exp()
    q = c_a * z2 * e
    r = 1 + q
    rz = c_a * e * z * (2 - 2 * b_a * z2)
    rzz = c_a * e * (2 - 10 * b_a * z2 + 4 * b_a * b_a * z2 * z2)
    g2 = 1 + rz * rz
    Q = -m_a * m_a * (1 - 1 / (r * r)) + rzz / (2 * g2 * g2 * r) - rz * rz / (4 * g2 * r * r)

    u_g = acb(g2[0].real.mid(), g2[0].imag.mid())
    g_raw = (g2 / u_g).sqrt() * u_g.sqrt()
    if g_hint is not None:
        if (g_raw[0] * g_hint.conjugate()).real < 0:
            g_raw = -g_raw
    else:
        if float(g_raw[0].real.mid()) < 0:
            g_raw = -g_raw

    u_q = acb(Q[0].real.mid(), Q[0].imag.mid())
    y0_raw = (Q / u_q).sqrt() * u_q.sqrt()
    if y0_hint is not None:
        if (y0_raw[0] * y0_hint.conjugate()).real < 0:
            y0_raw = -y0_raw
    else:
        if float(y0_raw[0].imag.mid()) < 0:
            y0_raw = -y0_raw

    k = 1 / (g_raw * dz)
    D = lambda f: f.derivative() * k
    h_op = -1 / (2 * y0_raw)
    y1 = h_op * D(y0_raw)
    y2 = h_op * (D(y1) + y1 * y1)
    y3 = h_op * (D(y2) + 2 * y1 * y2)
    y4 = h_op * (D(y3) + 2 * y1 * y3 + y2 * y2)
    E = y0_raw + y2 + y4
    E1 = D(E)
    E2 = D(E1)
    rho = E * E - E2 / (2 * E) + (3 * E1 * E1) / (4 * E * E) - Q
    F0 = (E * g_raw * dz)[0]
    G0 = (rho / E * g_raw * dz)[0]
    return F0, G0, E[0], E1[0], g_raw[0], y0_raw[0]

def compute_unscaled_J_and_S(c_s, m_s, n_panels=80):
    ctx.prec = 300
    c_a, b_a, m_a = arb(c_s), arb("1"), arb(m_s)
    p0_a, p1_a, p2_a = [arb(x) for x in LOOPS[c_s]]
    H = arb.pi() / 2

    N_grid = 200
    g_prev, y0_prev = None, None
    ts = [H * arb(i) / N_grid for i in range(N_grid + 1)]
    hs, gs, y0s = [], [], []
    for tv in ts:
        F0, _, _, _, g0, y0 = eval_unscaled_wkb_point(c_a, b_a, m_a, p0_a, p1_a, p2_a, tv, g_prev, y0_prev)
        hs.append(float(F0.real.mid()))
        gs.append(g0); y0s.append(y0)
        g_prev, y0_prev = g0, y0

    idx = next(i for i in range(N_grid) if hs[i] * hs[i + 1] <= 0)
    lo_t, hi_t = ts[idx], ts[idx + 1]
    g_ref, y0_ref = gs[idx], y0s[idx]
    h_lo = hs[idx]
    for _ in range(180):
        mid_t = (lo_t + hi_t) / 2
        F0, _, _, _, _, _ = eval_unscaled_wkb_point(c_a, b_a, m_a, p0_a, p1_a, p2_a, mid_t, g_ref, y0_ref)
        h_mid = float(F0.real.mid())
        if h_lo * h_mid <= 0:
            hi_t = mid_t
        else:
            lo_t = mid_t
            h_lo = h_mid
    t1 = (lo_t + hi_t) / 2

    def integrate_arc(ta, tb, g_start, y0_start, panels):
        dt = (tb - ta) / panels
        J_acc = arb(0)
        I_acc = arb(0)
        g_cur, y0_cur = g_start, y0_start
        for p in range(panels):
            a = ta + dt * p
            b = ta + dt * (p + 1)
            mid = (a + b) / 2
            half_w = (b - a) / 2
            _, _, _, _, g_mid, y0_mid = eval_unscaled_wkb_point(c_a, b_a, m_a, p0_a, p1_a, p2_a, mid, g_cur, y0_cur)
            for xk, wk in zip(GL_NODES, GL_WEIGHTS):
                tv = mid + half_w * xk
                F0, G0, _, _, _, _ = eval_unscaled_wkb_point(c_a, b_a, m_a, p0_a, p1_a, p2_a, tv, g_mid, y0_mid)
                J_acc += wk * half_w * abs(G0)
                I_acc += wk * half_w * F0.real
            g_cur, y0_cur = g_mid, y0_mid
        return J_acc, I_acc, g_cur, y0_cur

    J2_half, I2_half, g_t1, y0_t1 = integrate_arc(arb(0), t1, gs[0], y0s[0], n_panels)
    J1_half, I1_half, _, _ = integrate_arc(t1, H, g_t1, y0_t1, n_panels)
    J2 = 2 * J2_half
    J1 = 2 * J1_half
    # sigma_1 is the sign of h on (t1, pi/2)
    sigma1 = 1 if hs[-1] > 0 else -1
    S = 2 * sigma1 * (I2_half + I1_half)
    return t1, J1, J2, S

def compute_exact_theta_ode(c_s, m_s, t1_str, dps, steps_per_arc, order):
    """Compute exact Theta_G = (1/2) ln|W12 W34 / (W23 W41)| via high-order Taylor ODE integration."""
    ctx.prec = int(dps * 3.35) + 32
    c_a, b_a, m_a = arb(c_s), arb("1"), arb(m_s)
    p0_a, p1_a, p2_a = [arb(x) for x in LOOPS[c_s]]
    pi_a = arb.pi()
    t1_a = arb(t1_str)

    def track_to(t_target, n_track=200):
        _, _, _, _, g_cur, y0_cur = eval_unscaled_wkb_point(c_a, b_a, m_a, p0_a, p1_a, p2_a, arb(0))
        for k in range(1, n_track + 1):
            tk = t_target * k / n_track
            F0, _, E0, E1, g_cur, y0_cur = eval_unscaled_wkb_point(c_a, b_a, m_a, p0_a, p1_a, p2_a, tk, g_cur, y0_cur)
        return F0, E0, E1, g_cur, y0_cur

    def get_AB_series(t0_a, ord_s, g_hint):
        ctx.cap = ord_s
        t = acb_series([acb(t0_a), 1], ord_s)
        I = acb(0, 1)
        e2, e4 = (2*I*t).exp(), (4*I*t).exp()
        i2, i4 = (-2*I*t).exp(), (-4*I*t).exp()
        half = acb(1) / 2
        ph = p0_a + p1_a * half * (e2 + i2) + p2_a * half * (e4 + i4) + I * t
        dph = p1_a * I * (e2 - i2) + 2 * p2_a * I * (e4 - i4) + I
        z = ph.exp()
        dz = dph * z
        z2 = z * z
        e = (-b_a * z2).exp()
        q = c_a * z2 * e
        r = 1 + q
        rz = c_a * e * z * (2 - 2 * b_a * z2)
        rzz = c_a * e * (2 - 10 * b_a * z2 + 4 * b_a * b_a * z2 * z2)
        g2 = 1 + rz * rz
        Q = -m_a * m_a * (1 - 1 / (r * r)) + rzz / (2 * g2 * g2 * r) - rz * rz / (4 * g2 * r * r)
        u_g = acb(g2[0].real.mid(), g2[0].imag.mid())
        g_s = (g2 / u_g).sqrt() * u_g.sqrt()
        if (g_s[0] * g_hint.conjugate()).real < 0:
            g_s = -g_s
        A = g_s * dz
        B = A * Q
        return [A[k] for k in range(ord_s)], [B[k] for k in range(ord_s)], g_s[0]

    def propagate(ta, tb, n_steps, ord_s, g_start):
        M = [[acb(1), acb(0)], [acb(0), acb(1)]]
        dt = (tb - ta) / n_steps
        g_cur = g_start
        for step in range(n_steps):
            t0 = ta + dt * step
            A_c, B_c, g_cur = get_AB_series(t0, ord_s, g_cur)
            new_cols = []
            for col in range(2):
                vc = [M[0][col]]
                wc = [M[1][col]]
                for k in range(ord_s - 1):
                    sv = acb(0)
                    sw = acb(0)
                    for j in range(k + 1):
                        sv += A_c[j] * wc[k - j]
                        sw += B_c[j] * vc[k - j]
                    inv_k1 = arb(1) / (k + 1)
                    vc.append(sv * inv_k1)
                    wc.append(sw * inv_k1)
                v_end = acb(0)
                w_end = acb(0)
                for k in range(ord_s - 1, -1, -1):
                    v_end = v_end * dt + vc[k]
                    w_end = w_end * dt + wc[k]
                new_cols.append((v_end, w_end))
            M = [[new_cols[0][0], new_cols[1][0]], [new_cols[0][1], new_cols[1][1]]]
        return M

    t_pts = [t1_a, pi_a - t1_a, pi_a + t1_a, 2*pi_a - t1_a]
    infos = [track_to(tp, 200) for tp in t_pts]
    arc_bounds = [
        (t_pts[0], t_pts[1]),
        (t_pts[1], t_pts[2]),
        (t_pts[2], t_pts[3]),
        (t_pts[3], t_pts[0] + 2*pi_a),
    ]
    sigmas = []
    for ta, tb in arc_bounds:
        F_mid, _, _, _, _ = track_to((ta + tb) / 2, 200)
        sigmas.append(1 if F_mid.real > 0 else -1)

    init_vecs = []
    for j in range(4):
        _, Ej, Epj, _, _ = infos[j]
        wj = acb(1) / Ej.sqrt()
        wpj = wj * (sigmas[j] * Ej - Epj / (2 * Ej))
        init_vecs.append((wj, wpj))

    wronskians = []
    max_det_err = arb(0)
    for j in range(4):
        ta, tb = arc_bounds[j]
        k = (j + 1) % 4
        Phi = propagate(ta, tb, steps_per_arc, order, infos[j][3])
        det_err = abs(Phi[0][0]*Phi[1][1] - Phi[0][1]*Phi[1][0] - 1)
        if det_err > max_det_err:
            max_det_err = det_err
        wj, wpj = init_vecs[j]
        wj_end = Phi[0][0]*wj + Phi[0][1]*wpj
        wpj_end = Phi[1][0]*wj + Phi[1][1]*wpj
        wk, wpk = init_vecs[k]
        wronskians.append(wj_end * wpk - wpj_end * wk)

    W12, W23, W34, W41 = wronskians
    X = (W12 * W34) / (W23 * W41)
    Theta_G = abs(X).log() / 2
    return Theta_G, max_det_err, sigmas

if __name__ == "__main__":
    TEST_CASES = [
        ("0.5", "20"),
        ("0.5", "20.5"),
        ("0.5", "24.7"),
        ("0.5", "40"),
        ("0.5", "100"),
        ("0.5", "1250.25"),
        ("0.5", "5000"),
        ("1",   "40"),
        ("1",   "41.3"),
        ("1",   "53.8"),
        ("1",   "80"),
        ("1",   "200"),
        ("1",   "1500.5"),
        ("1",   "4000"),
    ]

    print("=== F1.5 PART 1: Unscaled m^5 J1, m^5 J2 vs 1-range and 8-range certified bounds ===")
    print(f"{'c':>4} {'m':>8} | {'m^5 J1':>13} {'1R_K1':>10} {'8R_K1':>10} {'OK1':>4} | {'m^5 J2':>13} {'1R_K2':>10} {'8R_K2':>10} {'OK2':>4} | {'t1':>10}")
    print("-" * 116)

    all_ok = True
    saved_data = {}
    for c_s, m_s in TEST_CASES:
        t0 = time.time()
        t1, J1, J2, S = compute_unscaled_J_and_S(c_s, m_s, n_panels=80)
        m_f = float(m_s)
        m5J1 = float((J1 * arb(m_s)**5).mid())
        m5J2 = float((J2 * arb(m_s)**5).mid())
        b1 = BOUNDS_1RANGE[c_s]
        b8 = next((k1, k2, c8) for lo, hi, k1, k2, c8 in BOUNDS_8RANGE[c_s] if lo <= m_f <= hi)
        ok1 = (m5J1 <= b1["K1"]) and (m5J1 <= b8[0])
        ok2 = (m5J2 <= b1["K2"]) and (m5J2 <= b8[1])
        if not (ok1 and ok2):
            all_ok = False
        saved_data[(c_s, m_s)] = (t1, J1, J2, S, b1["C"], b8[2])
        print(f"{c_s:>4} {m_s:>8} | {m5J1:13.6e} {b1['K1']:10.4e} {b8[0]:10.4e} {str(ok1):>4} | {m5J2:13.6e} {b1['K2']:10.4e} {b8[1]:10.4e} {str(ok2):>4} | {float(t1.mid()):10.7f}  ({time.time()-t0:.2f}s)", flush=True)

    print("ALL_J_BOUNDS_OK =", all_ok)

    print("\n=== F1.5 PART 2: Exact Theta_G via two independent ODE runs (4 cases) ===")
    ODE_CASES = [
        ("0.5", "20.5", 100, 140, 40, 120, 220, 48),
        ("0.5", "100",  100, 180, 44, 120, 280, 52),
        ("1",   "41.3", 100, 160, 42, 120, 260, 50),
        ("1",   "80",   100, 200, 44, 120, 320, 52),
    ]
    all_err_ok = True
    for c_s, m_s, dps1, st1, ord1, dps2, st2, ord2 in ODE_CASES:
        t1, J1, J2, S, C1, C8 = saved_data[(c_s, m_s)]
        t1_str = t1.str(60, radius=False)
        t0 = time.time()
        th1, det1, sig1 = compute_exact_theta_ode(c_s, m_s, t1_str, dps1, st1, ord1)
        dt1 = time.time() - t0
        t0 = time.time()
        th2, det2, sig2 = compute_exact_theta_ode(c_s, m_s, t1_str, dps2, st2, ord2)
        dt2 = time.time() - t0
        agree = abs(th1 - th2)
        err = abs(th2 - S)
        m5_err = float((err * arb(m_s)**5).mid())
        ok_c = (m5_err <= C1) and (m5_err <= C8)
        if not ok_c:
            all_err_ok = False
        print(f"Case c={c_s}, m={m_s} (sigmas={sig2}):")
        print(f"  S = I0+I2+I4     = {S.str(45)}")
        print(f"  Theta_G (Run 1)  = {th1.str(45)}  (max|det-1| <= {det1.str(4)}, {dt1:.2f}s)")
        print(f"  Theta_G (Run 2)  = {th2.str(45)}  (max|det-1| <= {det2.str(4)}, {dt2:.2f}s)")
        print(f"  |Run1 - Run2|    = {agree.str(6)}")
        print(f"  |Theta_G - S|    = {err.str(12)}")
        print(f"  m^5 |Theta - S|  = {m5_err:.6e}  vs 1-range C = {C1:.5e}, 8-range C = {C8:.5e}  --> OK={ok_c}", flush=True)

    print("ALL_ODE_ERROR_BOUNDS_OK =", all_err_ok)
