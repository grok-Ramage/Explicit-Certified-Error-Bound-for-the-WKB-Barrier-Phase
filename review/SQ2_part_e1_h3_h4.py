import sys, math, time
import mpmath as mp
sys.path.insert(0, '/workspace/SQ2_review/SQ2_part_e_input')
import certify_bound_v2 as v2
from flint import arb, acb, acb_series, ctx
ctx.prec = 160
mp.mp.dps = 40

def eval_E_point(c, b, m, d, z_acb, n=8):
    ctx.cap = n
    z = acb_series([z_acb, 1], n)
    z2 = z*z
    e = (-b*z2).exp()
    r = 1 + c*z2*e
    rz = 2*c*z*(1 - b*z2)*e
    rzz = 2*c*(1 - 5*b*z2 + 2*b*b*z2*z2)*e
    g2 = 1 + rz*rz
    Q = d - m*m*(1 - 1/(r*r)) + rzz/(2*g2*g2*r) - rz*rz/(4*g2*r*r)
    g = g2.sqrt()
    y0 = Q.sqrt()
    D = lambda f: f.derivative() / g
    y = [y0]
    for k in range(1, 5):
        s = D(y[k-1])
        for i in range(1, k):
            s = s + y[i]*y[k-i]
        y.append(-s / (2*y0))
    E = y[0] + y[2] + y[4]
    return E[0], E[1], Q[0], g2[0], r[0]

def sample_h(c, b, m, d, p0, p1, p2, N=400):
    L = v2.Loop(c, b, m, d, p0, p1, p2)
    ts = [i * math.pi / (2*N) for i in range(N+1)]
    hs = []
    minE = 1e99
    prev_g = None
    prev_y = None
    for t in ts:
        dz, r, g2, Q = L.surface(arb(str(t)), 6)
        g2_0, Q_0 = v2.point(g2[0]), v2.point(Q[0])
        if prev_g is None:
            g0 = g2_0.sqrt()
            if float(g0.real) < 0: g0 = -g0
            y0 = Q_0.sqrt()
            if float(y0.imag) < 0: y0 = -y0
        else:
            g0 = g2_0.sqrt()
            if abs(complex(g0) - complex(prev_g)) > abs(-complex(g0) - complex(prev_g)):
                g0 = -g0
            y0 = Q_0.sqrt()
            if abs(complex(y0) - complex(prev_y)) > abs(-complex(y0) - complex(prev_y)):
                y0 = -y0
        prev_g, prev_y = g0, y0
        W = L.wkb((dz, r, g2, Q), [(g2_0, g0), (Q_0, y0)])
        E0 = W['E'][0]
        minE = min(minE, abs(complex(E0)))
        h = float((E0 * W['g'][0] * dz[0]).real)
        hs.append(h)
    sc = sum(1 for i in range(len(hs)-1) if hs[i]*hs[i+1] < 0)
    return sc, minE, hs[0], hs[-1]

print("==========================================================", flush=True)
print("E1.4(a): Targeted H4-ONLY failure", flush=True)
print("==========================================================", flush=True)
params_h4 = ("0.5", "1", "80", "0", "-0.85", "0.30", "0.45")
L_h4 = v2.Loop(*params_h4)
t0 = time.time()
res_h4 = v2.certify(L_h4)
dt_h4 = time.time() - t0
sc, minE, h0, h1 = sample_h(*params_h4, N=800)
print("Loop:", L_h4.name, flush=True)
print(f"  ok: {res_h4['ok']} ({dt_h4:.2f}s)", flush=True)
print("  why:", res_h4.get('why'), flush=True)
print("  wind (H1, H2):", [w.str(6) for w in res_h4.get('wind', [])], flush=True)
print("  R (H6):", res_h4['R'].str(10) if 'R' in res_h4 else None, flush=True)
print(f"  Fine sample (N=800): sign_changes={sc}, min|E|={minE:.6g}, h(0)={h0:.6g}, h(pi/2)={h1:.6g}", flush=True)

print("\n==========================================================", flush=True)
print("E1.4(b): Targeted H3-ONLY failure (G passes through a zero of E in Q1)", flush=True)
print("==========================================================", flush=True)
# Surface c=0.5, beta=1, m=10, delta=0: z* in Q1 with p1=0.6, p2=0 so x+ is well past real-axis zero of E!
c_a, b_a, m_a, d_a = arb("0.5"), arb("1"), arb("10"), arb("0")
z = acb(arb("0.258"), arb("0.250"))
for it in range(40):
    E0, dE, Q0, g20, r0 = eval_E_point(c_a, b_a, m_a, d_a, z, n=8)
    step = E0 / dE
    z = z - step
    z = acb(z.real.mid(), z.imag.mid())
    if abs(complex(step)) < 1e-35:
        break
E0, dE, Q0, g20, r0 = eval_E_point(c_a, b_a, m_a, d_a, z, n=8)
R_star = abs(z)
t_star = z.arg()
print(f"FOUND zero of E in Q1 on c=0.5, beta=1, m=10, delta=0:", flush=True)
print(f"  z* = {z.real.str(25)} + {z.imag.str(25)}i", flush=True)
print(f"  |E(z*)| = {abs(E0).str(5)}, |Q(z*)| = {abs(Q0).str(6)}, |g2(z*)| = {abs(g20).str(6)}, |r(z*)| = {abs(r0).str(6)}", flush=True)
print(f"  R* = {R_star.str(20)}, t* = {t_star.str(20)} rad ({float(t_star)*180/math.pi:.4f} deg)", flush=True)

p1_s, p2_s = "0.6", "0"
p0_a = R_star.log() - arb(p1_s)*(2*t_star).cos()
p0_s = mp.nstr(mp.mpf(p0_a.mid().str(30, radius=False)), 22)
if 'e' in p0_s or 'E' in p0_s:
    p0_s = f"{float(p0_a):.18f}"
x_plus = math.exp(float(p0_s) + float(p1_s))
y_plus = math.exp(float(p0_s) - float(p1_s))
print(f"  Loop passing through z*: p0={p0_s}, p1={p1_s}, p2={p2_s}", flush=True)
print(f"  x+ = {x_plus:.6f}, y+ = {y_plus:.6f}", flush=True)

t0 = time.time()
L_h3 = v2.Loop("0.5", "1", "10", "0", p0_s, p1_s, p2_s)
res_h3 = v2.certify(L_h3)
dt_h3 = time.time() - t0
print("  --> certify_bound_v2 result:", flush=True)
print(f"      ok: {res_h3['ok']} ({dt_h3:.2f}s)", flush=True)
print("      why:", res_h3.get('why'), flush=True)
print("      R (H6):", res_h3['R'].str(10) if 'R' in res_h3 else None, flush=True)

# Check nearby loops (p0 + 0.15 and p0 - 0.15) to verify H1, H2, H4, H6 hold around z*
print("  Nearby loops (verifying H1, H2, H4, H6 hold around z*):", flush=True)
for eps_s in ["0.15", "-0.15"]:
    p0_n = mp.nstr(mp.mpf(p0_s) + mp.mpf(eps_s), 16)
    if 'e' in p0_n or 'E' in p0_n: p0_n = f"{float(p0_s)+float(eps_s):.14f}"
    t0 = time.time()
    res_n = v2.certify(v2.Loop("0.5", "1", "10", "0", p0_n, p1_s, p2_s))
    print(f"    p0{eps_s:6} ({time.time()-t0:.2f}s): ok={res_n['ok']}, why={res_n.get('why')}, wind={[w.str(4) for w in res_n.get('wind', [])]}, R={res_n['R'].str(6) if 'R' in res_n else None}", flush=True)
