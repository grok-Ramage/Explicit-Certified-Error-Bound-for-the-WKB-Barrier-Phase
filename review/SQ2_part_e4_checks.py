import sys, time
import mpmath as mp
sys.path.insert(0, '/workspace/SQ2_review/SQ2_part_cd_input')
import certify_bound as v1
from flint import arb, acb, acb_series, ctx
ctx.prec = 200

print("==========================================================")
print("E4.1: Recompute both 5.4 maxima in Arb (200-bit precision)")
print("==========================================================")
w_star = ((arb(3) + 3*arb(67).sqrt()) / 16).sqrt()
fa = -(w_star/2 + arb(3)/(16*w_star) + arb(99)/(256*w_star**3))
dfa = -(128*w_star**4 - 48*w_star**2 - 297)/(256*w_star**4)
print(f"5.4(a): w*     = {w_star.str(22)}")
print(f"        f_a(w*)= {fa.str(22)}")
print(f"        6 dec  = {float(fa.mid()):.6f}")
print(f"        f_a'(w*)={dfa.str(6)}")

X_star = ((arb(5) + arb(2235).sqrt()) / 144).sqrt()
fb = -(X_star + arb(5)/(72*X_star) + arb(1105)/(31104*X_star**3))
dfb = -(10368*X_star**4 - 720*X_star**2 - 1105)/(10368*X_star**4)
print(f"5.4(b): X*     = {X_star.str(22)}")
print(f"        f_b(X*)= {fb.str(22)}")
print(f"        6 dec  = {float(fb.mid()):.6f}")
print(f"        f_b'(X*)={dfb.str(6)}")

print("\n==========================================================")
print("E4.2: Test delta = -10 on B1 loop against SQ2 Section 2 & 3")
print("==========================================================")
c_s, b_s, m_s, d_s = "0.5", "1", "80", "-10"
p0_s, p1_s, p2_s = "-0.408", "0.472", "-0.072"

L_v1 = v1.Loop(c_s, b_s, m_s, d_s, p0_s, p1_s, p2_s)
t0 = time.time()
res_v1 = v1.certify(L_v1)
print(f"v1.certify (delta=-10): ok={res_v1['ok']} ({time.time()-t0:.2f}s)")
print(f"  S (v1)   = {res_v1['S'].str(20)}")
print(f"  B (v1)   = {res_v1['B'].str(15)}")
print(f"  J1, J2   = {res_v1['J1'].str(12)}, {res_v1['J2'].str(12)}")
print(f"  R (H6)   = {res_v1['R'].str(15)}")
print(f"  sigma1   = {res_v1['sigma1']}")
print(f"  t1       = {res_v1['t1'].str(15)}")
print(f"  wind     = {[w.str(6) for w in res_v1['wind']]}")

c_a, b_a, m_a, d_a = arb(c_s), arb(b_s), arb(m_s), arb(d_s)
y = arb("0.04")
for _ in range(40):
    ctx.cap = 3
    z = acb_series([acb(0, y), 1], 3)
    z2 = z*z; e = (-b_a*z2).exp(); r = 1 + c_a*z2*e
    rz = 2*c_a*z*(1 - b_a*z2)*e; rzz = 2*c_a*(1 - 5*b_a*z2 + 2*b_a*b_a*z2*z2)*e
    g2 = 1 + rz*rz; Q = d_a - m_a*m_a*(1 - 1/(r*r)) + rzz/(2*g2*g2*r) - rz*rz/(4*g2*r*r)
    dQ_dy = (acb(0, 1) * Q[1]).real
    y = (y - Q[0].real / dQ_dy).mid()
ctx.cap = 2
z = acb_series([acb(0, y), 1], 2)
z2 = z*z; e = (-b_a*z2).exp(); r = 1 + c_a*z2*e
rz = 2*c_a*z*(1 - b_a*z2)*e; rzz = 2*c_a*(1 - 5*b_a*z2 + 2*b_a*b_a*z2*z2)*e
g2 = 1 + rz*rz; Q = d_a - m_a*m_a*(1 - 1/(r*r)) + rzz/(2*g2*g2*r) - rz*rz/(4*g2*r*r)
print(f"\nExact zeros of Q inside G at delta = -10: z = +/- i * y0*")
print(f"  y0* = {y.str(30)}, |Q(i*y0*)| = {abs(Q[0]).str(5)}")
print(f"  y+  = {float((arb(p0_s)-arb(p1_s)+arb(p2_s)).exp()):.10f} (> y0*, so +/- i*y0* are inside G!)")

def compute_I0_I2_I4(c_str, b_str, m_str, d_str, p0_str, p1_str, p2_str, N=400):
    ctx.prec = 200
    L = v1.Loop(c_str, b_str, m_str, d_str, p0_str, p1_str, p2_str)
    dt = 2*arb.pi()/N
    I0 = acb(0); I2 = acb(0); I4 = acb(0)
    prev_g = None; prev_y = None
    for k in range(N):
        t = k * dt
        dz, r, g2, Q = L.surface(t, 6)
        g2_0, Q_0 = g2[0], Q[0]
        if prev_g is None:
            g0 = v1.point(g2_0).sqrt()
            if float(g0.real) < 0: g0 = -g0
            y0 = v1.point(Q_0).sqrt()
            if float(y0.imag) < 0: y0 = -y0
        else:
            g0 = v1.point(g2_0).sqrt()
            if abs(g0 - prev_g) > abs(-g0 - prev_g): g0 = -g0
            y0 = v1.point(Q_0).sqrt()
            if abs(y0 - prev_y) > abs(-y0 - prev_y): y0 = -y0
        prev_g, prev_y = g0, y0
        ctx.cap = 6
        ug, uq = v1.point(g2_0), v1.point(Q_0)
        g = L.sqrt(g2, ug, g0)
        y0s = L.sqrt(Q, uq, y0)
        D = lambda f: f.derivative() / (g * dz)
        y1s = -D(y0s) / (2*y0s)
        y2s = -(D(y1s) + y1s*y1s) / (2*y0s)
        y3s = -(D(y2s) + 2*y1s*y2s) / (2*y0s)
        y4s = -(D(y3s) + 2*y1s*y3s + y2s*y2s) / (2*y0s)
        ds = g[0] * dz[0] * dt
        I0 += y0s[0] * ds
        I2 += y2s[0] * ds
        I4 += y4s[0] * ds
    return I0/2, I2/2, I4/2

I0_A, I2_A, I4_A = compute_I0_I2_I4(c_s, b_s, m_s, d_s, p0_s, p1_s, p2_s, N=256)
I0_A2, I2_A2, I4_A2 = compute_I0_I2_I4(c_s, b_s, m_s, d_s, p0_s, p1_s, p2_s, N=512)
print("\nBranch A (y0(x+) = +i sqrt|Q(x+)|):")
print(f"  I0 = {I0_A2.real.str(22)} (imag {I0_A2.imag.str(4)}, diff256={abs(I0_A2-I0_A).str(4)})")
print(f"  I2 = {I2_A2.real.str(22)} (imag {I2_A2.imag.str(4)}, diff256={abs(I2_A2-I2_A).str(4)})")
print(f"  I4 = {I4_A2.real.str(22)} (imag {I4_A2.imag.str(4)}, diff256={abs(I4_A2-I4_A).str(4)})")
S_A = (I0_A2 + I2_A2 + I4_A2).real
print(f"  I0 + I2 + I4 (Branch A) = {S_A.str(22)}")

sgn_sec2 = 1 if float(I0_A2.real) > 0 else -1
I0_B, I2_B, I4_B = sgn_sec2*I0_A2.real, sgn_sec2*I2_A2.real, sgn_sec2*I4_A2.real
S_B = I0_B + I2_B + I4_B
print(f"\nBranch B (SQ2 Section 2: branch making I0 > 0; sign flip = {sgn_sec2}):")
print(f"  I0 = {I0_B.str(22)}")
print(f"  I2 = {I2_B.str(22)}")
print(f"  I4 = {I4_B.str(22)}")
print(f"  I0 + I2 + I4 (Sec 2)    = {S_B.str(22)}")

def solve_theta_ode(c_str, b_str, m_str, d_str, p0_str, p1_str, p2_str, t1_approx, dps=90, n_steps=160, order=40):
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
        W = L.wkb((dz, r, g2, Q), [(g2[0], g0), (Q[0], y0)])
        h0 = W['F'][0].real
        h1 = W['F'][1].real
        t1 = (t1 - h0 / h1).mid()

    pi = arb.pi()
    pts = [t1, pi - t1, pi + t1, 2*pi - t1]
    g_mid, y_mid = get_branch_at(pi/2)
    dz, r, g2, Q = L.surface(pi/2, 6)
    W_mid = L.wkb((dz, r, g2, Q), [(g2[0], g_mid), (Q[0], y_mid)])
    s1 = 1 if float(W_mid['F'][0].real) > 0 else -1
    sigmas = [s1, -s1, s1, -s1]

    def eval_data_at(t_val, g_hint, y_hint):
        dz, r, g2, Q = L.surface(t_val, 8)
        g0 = v1.point(g2[0]).sqrt()
        if abs(g0 - g_hint) > abs(-g0 - g_hint): g0 = -g0
        y0 = v1.point(Q[0]).sqrt()
        if abs(y0 - y_hint) > abs(-y0 - y_hint): y0 = -y0
        W = L.wkb((dz, r, g2, Q), [(g2[0], g0), (Q[0], y0)])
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
            g_ser = L.sqrt(g2, g2[0], g0)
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
    w_init = []
    Phis = []
    max_det_err = arb(0)
    g_cur, y_cur = g_p1, y_p1
    for j in range(4):
        ta = pts[j]
        tb = pts[j+1] if j < 3 else pts[0] + 2*pi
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
        W_val = wj_at_next * wnp0 - wjp_at_next * wn0
        Ws.append(W_val)
    X = (Ws[0] * Ws[2]) / (Ws[1] * Ws[3])
    Theta = abs(X).log() / 2
    ctx.prec = old_prec
    return Theta, t1, sigmas, max_det_err

t0 = time.time()
Th1, t1_1, sig1, det1 = solve_theta_ode(c_s, b_s, m_s, d_s, p0_s, p1_s, p2_s, float(res_v1['t1'].mid()), dps=90, n_steps=160, order=40)
dt1 = time.time() - t0
t0 = time.time()
Th2, t1_2, sig2, det2 = solve_theta_ode(c_s, b_s, m_s, d_s, p0_s, p1_s, p2_s, float(res_v1['t1'].mid()), dps=110, n_steps=240, order=48)
dt2 = time.time() - t0

print(f"\nExact ODE Theta_G (delta = -10):")
print(f"  Run 1 (90 dps, 160 steps, ord 40, {dt1:.2f}s): Theta_G = {Th1.str(55)}")
print(f"    max|det(Phi)-1| = {det1.str(5)}, sigmas = {sig1}")
print(f"  Run 2 (110 dps, 240 steps, ord 48, {dt2:.2f}s): Theta_G = {Th2.str(55)}")
print(f"    max|det(Phi)-1| = {det2.str(5)}, sigmas = {sig2}")
print(f"  |Run1 - Run2| = {abs(Th1 - Th2).str(5)}")

err_A = abs(Th2 - S_A)
err_B = abs(Th2 - S_B)
B_val = res_v1['B']
print(f"\nComparison at delta = -10:")
print(f"  Theta_G                 = {Th2.str(22)}")
print(f"  S (v1 printed)          = {res_v1['S'].str(22)}")
print(f"  I0+I2+I4 (Branch A)     = {S_A.str(22)}")
print(f"  I0+I2+I4 (Sec 2, I0>0)  = {S_B.str(22)}")
print(f"  B                       = {B_val.str(15)}")
print(f"  |Theta_G - S_BranchA|   = {err_A.str(10)} <= B? {bool(err_A <= B_val)}")
print(f"  |Theta_G - S_Sec2|      = {err_B.str(10)} <= B? {bool(err_B <= B_val)}")
