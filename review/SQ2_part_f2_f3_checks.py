"""F2 & F3 numerical checks:
1. F2: Verify I0 = -int_{-y*}^{y*} sqrt|Q(iy)| g(iy) dy for delta < -c (B1 at delta = -10)
   matches (1/2) oint_G y0 ds with y0(x+) = i sqrt|Q(x+)|.
2. F3.2: Count exact sign changes of h(t) = Re(E g z'(t)) on t in (0, pi/2) for the Part E H3 loop
   passing through z* (zero of E) on c=0.5, beta=1, m=10, delta=0.
"""
import math
import mpmath as mp
from flint import arb, acb, acb_series, ctx

print("=== F2: Numerical verification of I0 formula for delta < -c (delta = -10 on B1) ===")
ctx.prec = 250
mp.mp.dps = 60

c_a, b_a, m_a, d_a = arb("0.5"), arb("1"), arb("80"), arb("-10")
p0_a, p1_a, p2_a = arb("-0.408"), arb("0.472"), arb("-0.072")

def Q_and_g_imag(y_mp):
    """Evaluate Q(iy) and g(iy) for real y."""
    z = mp.mpc(0, y_mp)
    z2 = -y_mp**2
    e = mp.exp(-mp.mpf("1") * z2)
    q = mp.mpf("0.5") * z2 * e
    r = 1 + q
    rz = mp.mpf("0.5") * e * z * (2 - 2 * z2)  # purely imaginary -> rz^2 <= 0
    rzz = mp.mpf("0.5") * e * (2 - 10 * z2 + 4 * z2**2)
    g2 = 1 + rz**2  # real
    Q = mp.mpf("-10") - mp.mpf("80")**2 * q * (2 + q) / (r**2) + rzz / (2 * g2**2 * r) - rz**2 / (4 * g2 * r**2)
    return mp.re(Q), mp.sqrt(mp.re(g2))

# Find positive zero y* of Q(iy) = 0
y_star = mp.findroot(lambda y: Q_and_g_imag(y)[0], mp.mpf("0.038"))
Q_at_0, _ = Q_and_g_imag(mp.mpf("0"))
print(f"  Q(0) = {mp.nstr(Q_at_0, 20)}  (delta + c = -9.5)")
print(f"  y*   = {mp.nstr(y_star, 45)}")
print(f"  Q(i y*) = {mp.nstr(Q_and_g_imag(y_star)[0], 10)}")

# Compute -int_{-y*}^{y*} sqrt|Q(iy)| g(iy) dy = -2 int_0^{y*} sqrt(-Q(iy)) g(iy) dy
# Substitute y = y* sin(theta) to remove endpoint square-root singularity!
def integrand_theta(th):
    y = y_star * mp.sin(th)
    Qv, gv = Q_and_g_imag(y)
    return mp.sqrt(-Qv) * gv * y_star * mp.cos(th)

I0_formula = -2 * mp.quad(integrand_theta, [0, mp.pi / 2])
print(f"  I0 from F2 formula (-int_-y*^{{y*}} sqrt|Q| g dy) = {mp.nstr(I0_formula, 45)}")

# Compute I0 = (1/2) oint_G y0 ds = 2 * Re(int_0^{pi/2} y0(z(t)) g(z(t)) z'(t) dt) with y0(x+) = +i sqrt|Q(x+)|
def eval_y0_g_dz(t_mp, g_hint, y0_hint):
    ph = mp.mpf("-0.408") + mp.mpf("0.472") * mp.cos(2 * t_mp) + mp.mpf("-0.072") * mp.cos(4 * t_mp) + 1j * t_mp
    dph = -2 * mp.mpf("0.472") * mp.sin(2 * t_mp) - 4 * mp.mpf("-0.072") * mp.sin(4 * t_mp) + 1j
    z = mp.exp(ph)
    dz = dph * z
    z2 = z * z
    e = mp.exp(-z2)
    q = mp.mpf("0.5") * z2 * e
    r = 1 + q
    rz = mp.mpf("0.5") * e * z * (2 - 2 * z2)
    rzz = mp.mpf("0.5") * e * (2 - 10 * z2 + 4 * z2**2)
    g2 = 1 + rz * rz
    Q = mp.mpf("-10") - mp.mpf("80")**2 * q * (2 + q) / (r * r) + rzz / (2 * g2 * g2 * r) - rz * rz / (4 * g2 * r * r)
    g = mp.sqrt(g2)
    if g_hint is not None and mp.re(g * mp.conj(g_hint)) < 0:
        g = -g
    elif g_hint is None and mp.re(g) < 0:
        g = -g
    y0 = mp.sqrt(Q)
    if y0_hint is not None and mp.re(y0 * mp.conj(y0_hint)) < 0:
        y0 = -y0
    elif y0_hint is None and mp.im(y0) < 0:
        y0 = -y0
    return y0 * g * dz, g, y0

# Integrate on [0, pi/2] by trapezoidal rule (periodic/symmetric analytic integrand -> spectral accuracy? Half-period is even -> exact!)
# Use 200 panels of 8-pt GL or 256-pt midpoint rule (on [0, pi/2], Re(y0 g dz) is even around 0 and pi/2 so midpoint rule is spectrally accurate!)
N_mid = 400
dt = (mp.pi / 2) / N_mid
_, g_cur, y0_cur = eval_y0_g_dz(mp.mpf("0"), None, None)
acc = mp.mpf("0")
for k in range(N_mid):
    tk = (k + mp.mpf("0.5")) * dt
    val, g_cur, y0_cur = eval_y0_g_dz(tk, g_cur, y0_cur)
    acc += mp.re(val) * dt
I0_loop = 2 * acc  # Note: sigma_1 = +1 -> I0 = (1/2) oint y0 ds = 2 * Re(int_0^{pi/2} y0 g dz)
print(f"  I0 from loop integral (1/2) oint_G y0 ds         = {mp.nstr(I0_loop, 45)}")
print(f"  |I0_formula - I0_loop|                           = {mp.nstr(abs(I0_formula - I0_loop), 10)}")

print("\n=== F3.2: Count sign changes of h(t) on Part E H3 loop (t in [0, pi/2]) ===")
ctx.prec = 200
c_a, b_a, m_a, d_a = arb("0.5"), arb("1"), arb("10"), arb("0")
p0_a, p1_a, p2_a = arb("-1.040469537844931813274"), arb("0.6"), arb("0")

def eval_h_E(t_val, g_hint, y0_hint):
    n = 6
    ctx.cap = n
    t = acb_series([acb(t_val), 1], n)
    I = acb(0, 1)
    e2, i2 = (2*I*t).exp(), (-2*I*t).exp()
    half = acb(1) / 2
    ph = p0_a + p1_a * half * (e2 + i2) + I * t
    dph = p1_a * I * (e2 - i2) + I
    z = ph.exp()
    dz = dph * z
    z2 = z * z
    e = (-b_a * z2).exp()
    q = c_a * z2 * e
    r = 1 + q
    rz = c_a * e * z * (2 - 2 * b_a * z2)
    rzz = c_a * e * (2 - 10 * b_a * z2 + 4 * b_a * b_a * z2 * z2)
    g2 = 1 + rz * rz
    Q = d_a - m_a * m_a * q * (2 + q) / (r * r) + rzz / (2 * g2 * g2 * r) - rz * rz / (4 * g2 * r * r)
    ug = acb(g2[0].real.mid(), g2[0].imag.mid())
    g = (g2 / ug).sqrt() * ug.sqrt()
    if g_hint is not None and (g[0] * g_hint.conjugate()).real < 0:
        g = -g
    elif g_hint is None and float(g[0].real.mid()) < 0:
        g = -g
    uq = acb(Q[0].real.mid(), Q[0].imag.mid())
    y0 = (Q / uq).sqrt() * uq.sqrt()
    if y0_hint is not None and (y0[0] * y0_hint.conjugate()).real < 0:
        y0 = -y0
    elif y0_hint is None and float(y0[0].imag.mid()) < 0:
        y0 = -y0
    k = 1 / (g * dz)
    D = lambda f: f.derivative() * k
    h_op = -1 / (2 * y0)
    y1 = h_op * D(y0)
    y2 = h_op * (D(y1) + y1 * y1)
    y3 = h_op * (D(y2) + 2 * y1 * y2)
    y4 = h_op * (D(y3) + 2 * y1 * y3 + y2 * y2)
    E = y0 + y2 + y4
    F = E * g * dz
    return float(F[0].real.mid()), float(F[1].real.mid()), float(abs(E[0]).mid()), g[0], y0[0]

H = arb.pi() / 2
N_scan = 2000
g_cur, y0_cur = None, None
sign_changes = []
prev_h = None
prev_t = None
min_E = (1e99, 0.0)
for i in range(N_scan + 1):
    tv = H * arb(i) / N_scan
    h_val, hp_val, absE, g_cur, y0_cur = eval_h_E(tv, g_cur, y0_cur)
    tf = float(tv.mid())
    if absE < min_E[0]:
        min_E = (absE, tf)
    if prev_h is not None and (prev_h * h_val <= 0):
        sign_changes.append((prev_t, tf, prev_h, h_val, hp_val))
    prev_h, prev_t = h_val, tf

print(f"  Grid N={N_scan} on [0, pi/2]:")
print(f"  h(0) = {eval_h_E(arb(0), None, None)[0]:.6f},  h(pi/2) = {h_val:.6f}")
print(f"  min |E| on grid = {min_E[0]:.6e} at t = {min_E[1]:.8f}")
print(f"  Total sign changes of h on (0, pi/2): {len(sign_changes)}")
for idx_sc, (ta, tb, ha, hb, hp) in enumerate(sign_changes, 1):
    print(f"    Sign change #{idx_sc}: t in [{ta:.8f}, {tb:.8f}], h: {ha:+.6e} -> {hb:+.6e}, h' ~ {hp:+.6f}")

# Zoom tightly around t* = 0.7709928701 to verify no extra oscillations near the zero of E
print("  Fine zoom around t* = 0.7709928701 (t in [0.76, 0.78], 200 steps):")
g_cur, y0_cur = None, None
for i in range(100):
    _, _, _, g_cur, y0_cur = eval_h_E(arb("0.76") * i / 100, g_cur, y0_cur)
zoom_sc = []
ph_z, pt_z = None, None
for i in range(201):
    tv = arb("0.76") + arb("0.02") * i / 200
    h_val, hp_val, absE, g_cur, y0_cur = eval_h_E(tv, g_cur, y0_cur)
    tf = float(tv.mid())
    if ph_z is not None and ph_z * h_val <= 0:
        zoom_sc.append((pt_z, tf, ph_z, h_val, hp_val, absE))
    ph_z, pt_z = h_val, tf
print(f"  Sign changes in [0.76, 0.78]: {len(zoom_sc)}")
for ta, tb, ha, hb, hp, ae in zoom_sc:
    print(f"    t in [{ta:.8f}, {tb:.8f}], h: {ha:+.6e} -> {hb:+.6e}, h' ~ {hp:+.6f}, |E| ~ {ae:.3e}")
