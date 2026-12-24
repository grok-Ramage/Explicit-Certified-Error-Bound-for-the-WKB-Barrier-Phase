import sys, time
sys.path.insert(0, '/workspace/SQ2_review/SQ2_part_cd_input')
import certify_bound as v1
from flint import arb, acb, acb_series, ctx
ctx.prec = 200

def find_Q_zeros_axis(c_s, b_s, m_s, d_s, x_plus, y_plus):
    c_a, b_a, m_a, d_a = arb(c_s), arb(b_s), arb(m_s), arb(d_s)
    Q0 = d_a + c_a
    if abs(float(Q0)) < 1e-15:
        return "double zero at z = 0 (Q(0) = 0)"
    if float(Q0) > 0:
        # real axis zero in (0, x_plus)
        x = arb(str(x_plus * 0.2))
        for _ in range(40):
            ctx.cap = 3
            z = acb_series([acb(x), 1], 3)
            z2 = z*z; e = (-b_a*z2).exp(); r = 1 + c_a*z2*e
            rz = 2*c_a*z*(1 - b_a*z2)*e; rzz = 2*c_a*(1 - 5*b_a*z2 + 2*b_a*b_a*z2*z2)*e
            g2 = 1 + rz*rz; Q = d_a - m_a*m_a*(1 - 1/(r*r)) + rzz/(2*g2*g2*r) - rz*rz/(4*g2*r*r)
            x = (x - Q[0].real / Q[1].real).mid()
        return f"real +/- x0, x0 = {x.str(20)}"
    else:
        # imaginary axis zero in (0, y_plus)
        # bracket first
        def Q_imag(yv):
            ctx.cap = 1
            z = acb_series([acb(0, arb(yv)), 1], 1)
            z2 = z*z; e = (-b_a*z2).exp(); r = 1 + c_a*z2*e
            rz = 2*c_a*z*(1 - b_a*z2)*e; rzz = 2*c_a*(1 - 5*b_a*z2 + 2*b_a*b_a*z2*z2)*e
            g2 = 1 + rz*rz; Q = d_a - m_a*m_a*(1 - 1/(r*r)) + rzz/(2*g2*g2*r) - rz*rz/(4*g2*r*r)
            return float(Q[0].real)
        lo, hi = 0.0, y_plus * 0.99
        for k in range(1, 200):
            yv = y_plus * k / 200.0
            if Q_imag(yv) > 0:
                hi = yv; lo = y_plus * (k-1) / 200.0; break
        y = arb(str((lo + hi)/2))
        for _ in range(40):
            ctx.cap = 3
            z = acb_series([acb(0, y), 1], 3)
            z2 = z*z; e = (-b_a*z2).exp(); r = 1 + c_a*z2*e
            rz = 2*c_a*z*(1 - b_a*z2)*e; rzz = 2*c_a*(1 - 5*b_a*z2 + 2*b_a*b_a*z2*z2)*e
            g2 = 1 + rz*rz; Q = d_a - m_a*m_a*(1 - 1/(r*r)) + rzz/(2*g2*g2*r) - rz*rz/(4*g2*r*r)
            dQ_dy = (acb(0, 1) * Q[1]).real
            y = (y - Q[0].real / dQ_dy).mid()
        return f"imag +/- i*y0*, y0* = {y.str(20)}"

def compute_I0_I2_I4(c_str, b_str, m_str, d_str, p0_str, p1_str, p2_str, N=256):
    ctx.prec = 200
    L = v1.Loop(c_str, b_str, m_str, d_str, p0_str, p1_str, p2_str)
    dt = 2*arb.pi()/N
    I0 = acb(0); I2 = acb(0); I4 = acb(0)
    prev_g = None; prev_y = None
    for k in range(N):
        t = k * dt
        dz, r, g2, Q = L.surface(t, 6)
        ug, uq = v1.point(g2[0]), v1.point(Q[0])
        g0 = ug.sqrt(); y0 = uq.sqrt()
        if prev_g is None:
            if float(g0.real) < 0: g0 = -g0
            if float(y0.imag) < 0: y0 = -y0
        else:
            if abs(g0 - prev_g) > abs(-g0 - prev_g): g0 = -g0
            if abs(y0 - prev_y) > abs(-y0 - prev_y): y0 = -y0
        prev_g, prev_y = g0, y0
        ctx.cap = 6
        g = L.sqrt(g2, ug, g0)
        y0s = L.sqrt(Q, uq, y0)
        D = lambda f: f.derivative() / (g * dz)
        y1s = -D(y0s) / (2*y0s)
        y2s = -(D(y1s) + y1s*y1s) / (2*y0s)
        y3s = -(D(y2s) + 2*y1s*y2s) / (2*y0s)
        y4s = -(D(y3s) + 2*y1s*y3s + y2s*y2s) / (2*y0s)
        ds = g[0] * dz[0] * dt
        I0 += y0s[0] * ds; I2 += y2s[0] * ds; I4 += y4s[0] * ds
    return I0.real/2, I2.real/2, I4.real/2

def solve_theta_ode(c_str, b_str, m_str, d_str, p0_str, p1_str, p2_str, t1_approx, dps=85, n_steps=140, order=38):
    old_prec = ctx.prec
    ctx.prec = int(dps * 3.35) + 40
    L = v1.Loop(c_str, b_str, m_str, d_str, p0_str, p1_str, p2_str)
    t1 = arb(t1_approx)
    def get_branch_at(t_target, steps=64):
        prev_g = None; prev_y = None
        for k in range(steps+1):
            tk = t_target * k / steps
            dz, r, g2, Q = L.surface(tk, 1)
            g0 = v1.point(g2[0]).sqrt(); y0 = v1.point(Q[0]).sqrt()
            if prev_g is None:
                if float(g0.real) < 0: g0 = -g0
                if float(y0.imag) < 0: y0 = -y0
            else:
                if abs(g0 - prev_g) > abs(-g0 - prev_g): g0 = -g0
                if abs(y0 - prev_y) > abs(-y0 - prev_y): y0 = -y0
            prev_g, prev_y = g0, y0
        return prev_g, prev_y

    g_t1, y_t1 = get_branch_at(t1)
    for _ in range(15):
        dz, r, g2, Q = L.surface(t1, 8)
        g0 = v1.point(g2[0]).sqrt()
        if abs(g0 - g_t1) > abs(-g0 - g_t1): g0 = -g0
        y0 = v1.point(Q[0]).sqrt()
        if abs(y0 - y_t1) > abs(-y0 - y_t1): y0 = -y0
        g_t1, y_t1 = g0, y0
        W = L.wkb((dz, r, g2, Q), [(v1.point(g2[0]), g0), (v1.point(Q[0]), y0)])
        t1 = (t1 - W['F'][0].real / W['F'][1].real).mid()

    pi = arb.pi()
    pts = [t1, pi - t1, pi + t1, 2*pi - t1]
    g_mid, y_mid = get_branch_at(pi/2)
    dz, r, g2, Q = L.surface(pi/2, 6)
    W_mid = L.wkb((dz, r, g2, Q), [(v1.point(g2[0]), g_mid), (v1.point(Q[0]), y_mid)])
    s1 = 1 if float(W_mid['F'][0].real) > 0 else -1
    sigmas = [s1, -s1, s1, -s1]

    def eval_data_at(t_val, g_hint, y_hint):
        dz, r, g2, Q = L.surface(t_val, 8)
        g0 = v1.point(g2[0]).sqrt()
        if abs(g0 - g_hint) > abs(-g0 - g_hint): g0 = -g0
        y0 = v1.point(Q[0]).sqrt()
        if abs(y0 - y_hint) > abs(-y0 - y_hint): y0 = -y0
        W = L.wkb((dz, r, g2, Q), [(v1.point(g2[0]), g0), (v1.point(Q[0]), y0)])
        E0 = W['E'][0]
        Ep0 = W['E'][1] / (g0 * dz[0])
        return g0, y0, E0, Ep0

    def propagate(ta, tb, g_start):
        h = (tb - ta) / n_steps
        p00, p01, p10, p11 = acb(1), acb(0), acb(0), acb(1)
        g_cur = g_start
        for step in range(n_steps):
            t0_s = ta + step * h
            ctx.cap = order + 1
            dz, r, g2, Q = L.surface(t0_s, order + 1)
            g0 = v1.point(g2[0]).sqrt()
            if abs(g0 - g_cur) > abs(-g0 - g_cur): g0 = -g0
            g_cur = g0
            g_ser = L.sqrt(g2, v1.point(g2[0]), g0)
            ds_ser = g_ser * dz
            qds_ser = Q * ds_ser
            a_c = [ds_ser[k] for k in range(order)]
            b_c = [qds_ser[k] for k in range(order)]
            cols = []
            for v0, vp0 in ((p00, p10), (p01, p11)):
                vc = [acb(0)] * (order + 1)
                vpc = [acb(0)] * (order + 1)
                vc[0] = v0; vpc[0] = vp0
                for k in range(order):
                    sv = acb(0); svp = acb(0)
                    for j in range(k + 1):
                        sv += a_c[j] * vpc[k - j]
                        svp += b_c[j] * vc[k - j]
                    vc[k + 1] = sv / (k + 1)
                    vpc[k + 1] = svp / (k + 1)
                vh = acb(0); vph = acb(0)
                for k in range(order, -1, -1):
                    vh = vh * h + vc[k]
                    vph = vph * h + vpc[k]
                cols.append((vh, vph))
            p00, p10 = cols[0]
            p01, p11 = cols[1]
            dz_e, r_e, g2_e, Q_e = L.surface(t0_s + h, 1)
            g_e = v1.point(g2_e[0]).sqrt()
            if abs(g_e - g_cur) > abs(-g_e - g_cur): g_e = -g_e
            g_cur = g_e
        return (p00, p01, p10, p11), g_cur

    g_p1, y_p1 = get_branch_at(pts[0], 64)
    w_init = []; Phis = []; max_det_err = arb(0)
    g_cur, y_cur = g_p1, y_p1
    for j in range(4):
        ta = pts[j]; tb = pts[j+1] if j < 3 else pts[0] + 2*pi
        g_cur, y_cur, E0, Ep0 = eval_data_at(ta, g_cur, y_cur)
        w0 = E0**(-acb(1)/2)
        wp0 = w0 * (sigmas[j] * E0 - Ep0 / (2*E0))
        w_init.append((w0, wp0))
        Phi, g_next = propagate(ta, tb, g_cur)
        det_err = abs(Phi[0]*Phi[3] - Phi[1]*Phi[2] - 1)
        if float(det_err) > float(max_det_err): max_det_err = det_err
        Phis.append(Phi)
        for kk in range(1, 33):
            tk = ta + (tb - ta) * kk / 32
            _, _, g2k, Qk = L.surface(tk, 1)
            yk = v1.point(Qk[0]).sqrt()
            if abs(yk - y_cur) > abs(-yk - y_cur): yk = -yk
            y_cur = yk
        g_cur = g_next

    Ws = []
    for j in range(4):
        p00, p01, p10, p11 = Phis[j]
        wj0, wjp0 = w_init[j]
        wj_at_next = p00*wj0 + p01*wjp0
        wjp_at_next = p10*wj0 + p11*wjp0
        wn0, wnp0 = w_init[(j+1) % 4]
        Ws.append(wj_at_next * wnp0 - wjp_at_next * wn0)
    X = (Ws[0] * Ws[2]) / (Ws[1] * Ws[3])
    Theta = abs(X).log() / 2
    ctx.prec = old_prec
    return Theta, sigmas, max_det_err

# 5 test cases: 4 with delta < -c, plus 1 boundary case delta = -c (double zero of Q at 0)
cases = [
    ("Case 1 (B1 loop, delta = -1 < -0.5)",     ("0.5", "1", "80", "-1",   "-0.408", "0.472", "-0.072")),
    ("Case 2 (B1 loop, delta = -50 < -0.5)",    ("0.5", "1", "80", "-50",  "-0.408", "0.472", "-0.072")),
    ("Case 3 (m=40, delta = -3 < -0.5)",        ("0.5", "1", "40", "-3",   "-0.408", "0.472", "-0.072")),
    ("Case 4 (c=0.3, m=40, delta = -5 < -0.3)", ("0.3", "1", "40", "-5",   "-0.35",  "0.45",  "-0.05")),
    ("Case 5 (boundary delta = -c = -0.5)",     ("0.5", "1", "80", "-0.5", "-0.408", "0.472", "-0.072")),
]

for label, params in cases:
    print("==========================================================", flush=True)
    print(label, ":", params, flush=True)
    c_s, b_s, m_s, d_s, p0_s, p1_s, p2_s = params
    L = v1.Loop(*params)
    t0 = time.time()
    res = v1.certify(L)
    print(f"  v1.certify: ok={res['ok']} ({time.time()-t0:.2f}s), why={res.get('why')}", flush=True)
    if not res['ok']:
        continue
    x_plus = float((arb(p0_s)+arb(p1_s)+arb(p2_s)).exp())
    y_plus = float((arb(p0_s)-arb(p1_s)+arb(p2_s)).exp())
    zinfo = find_Q_zeros_axis(c_s, b_s, m_s, d_s, x_plus, y_plus)
    print(f"  Q zeros inside G: {zinfo}", flush=True)
    I0, I2, I4 = compute_I0_I2_I4(*params, N=256)
    S_E5 = I0 + I2 + I4
    print(f"  E5 branch (y0(x+) = +i sqrt|Q(x+)|):", flush=True)
    print(f"    I0 = {I0.str(18)}, I2 = {I2.str(18)}, I4 = {I4.str(18)}", flush=True)
    print(f"    S  = {S_E5.str(20)} (v1 S = {res['S'].str(20)})", flush=True)
    print(f"    B  = {res['B'].str(14)}, J1 = {res['J1'].str(10)}, J2 = {res['J2'].str(10)}, R(H6) = {res['R'].str(12)}", flush=True)
    Th1, sig1, det1 = solve_theta_ode(*params, float(res['t1'].mid()), dps=80, n_steps=140, order=36)
    Th2, sig2, det2 = solve_theta_ode(*params, float(res['t1'].mid()), dps=95, n_steps=200, order=44)
    err = abs(Th2 - S_E5)
    print(f"  Exact ODE Theta_G:", flush=True)
    print(f"    Run 1: {Th1.str(45)} (max|det-1|={det1.str(4)})", flush=True)
    print(f"    Run 2: {Th2.str(45)} (max|det-1|={det2.str(4)})", flush=True)
    print(f"    |Run1 - Run2| = {abs(Th1-Th2).str(4)}, sigmas = {sig2}", flush=True)
    print(f"  |Theta_G - S_E5| = {err.str(10)} <= B ({res['B'].str(10)})? {bool(err <= res['B'])}  (ratio = {float(err/res['B']):.6f})", flush=True)
