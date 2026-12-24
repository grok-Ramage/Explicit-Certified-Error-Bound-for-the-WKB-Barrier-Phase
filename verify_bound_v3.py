"""verify_bound_v3.py -- standalone check of the explicit remainder bound for the barrier phase, version 3.
Needs only Python 3 and mpmath.
   python verify_bound_v3.py                              the nine cases of the document
   python verify_bound_v3.py c beta m delta p0 p1 p2      one case
Surface r = 1 + c z^2 exp(-beta z^2), arclength ds = g dz, equation v'' = Q v (' = d/ds),
Q = delta - m^2 (1 - 1/r^2) + r_zz/(2 g^4 r) - r_z^2/(4 g^2 r^2),  g^2 = 1 + r_z^2.
Loop: z(t) = exp(p0 + p1 cos 2t + p2 cos 4t) e^{it}.
Version 2 against version 1: the arc ends are found by root-finding instead of the nearest loop sample; the arc integrals use
graded Gauss-Legendre panels; hypothesis H6 is tested, at both axis crossings; Theta comes from all four Wronskians and from the
shortcut; the margins of the hypotheses are printed.
Version 3 against version 2: the loop integrals are repeated with twice the points until they change by less than 1e-14; loops that pass
close to a zero of g^2 or r can need several thousand points.
Ordinary high-precision arithmetic, NOT interval arithmetic: a printed bound is not a certificate."""
import sys, time, json
import mpmath as mp
DPS = 45
mp.mp.dps = DPS

# ---- truncated Taylor series: lists of coefficients in z
def mul(a, b): return [mp.fdot(a[:k+1], b[k::-1]) for k in range(min(len(a), len(b)))]
def inv(a):
    b = [1/a[0]]
    for k in range(1, len(a)): b.append(-mp.fdot(a[1:k+1], b[k-1::-1])*b[0])
    return b
def root(a, r0):
    s = [r0]
    for k in range(1, len(a)): s.append((a[k]-(mp.fdot(s[1:k], s[k-1:0:-1]) if k > 1 else 0))/(2*r0))
    return s
def expo(a):
    e = [mp.exp(a[0])]
    for k in range(1, len(a)): e.append(mp.fdot([i*a[i] for i in range(1, k+1)], e[k-1::-1])/k)
    return e
def der(a): return [(k+1)*a[k+1] for k in range(len(a)-1)]
def sc(a, s): return [s*x for x in a]
def add(a, b): return [x+y for x, y in zip(a, b)]
def near(x, prev): return x if prev is None or abs(x-prev) <= abs(x+prev) else -x

def surface_Q(z, c, b, m, d, n, gprev=None):
    """Taylor coefficients (n of them) at z of r, g^2, g, Q; and of g_z"""
    Z = [mp.mpmathify(z), mp.mpf(1)] + [mp.mpf(0)]*(n+1); z2 = mul(Z, Z)
    q = sc(mul(z2, expo(sc(z2, -b))), c); r = [1+q[0]] + q[1:]; rz = der(q); rzz = der(rz)
    g2 = mul(rz, rz); g2[0] += 1; g = root(g2, near(mp.sqrt(g2[0]), gprev)); gz = der(g)
    cut = lambda a: a[:n]
    ir = inv(cut(r)); ir2 = mul(ir, ir); ig2 = inv(cut(g2))
    V = sc(mul(mul(cut(q), [2+q[0]]+q[1:n]), ir2), -m*m)                                    # -m^2 (1 - 1/r^2) without cancellation
    W = add(sc(mul(mul(cut(rzz), mul(ig2, ig2)), ir), mp.mpf(1)/2), sc(mul(mul(mul(cut(rz), cut(rz)), ig2), ir2), -mp.mpf(1)/4))
    Q = add(V, W); Q[0] += d
    return cut(r), cut(g2), cut(g), Q, cut(gz)

def point(z, c, b, m, d, gprev=None, Yprev=None):
    r, g2, g, Q, _ = surface_Q(z, c, b, m, d, 8, gprev); ig = inv(g)
    D = lambda a: mul(ig[:len(a)-1], der(a))
    y = [root(Q, near(mp.sqrt(Q[0]), Yprev))]; h = sc(inv(y[0]), -mp.mpf(1)/2)
    for k in range(1, 5):
        t = D(y[-1])
        for i in range(1, k): t = add(t, mul(y[i][:len(t)], y[k-i][:len(t)]))
        y.append(mul(t, h[:len(t)]))
    E = [y[0][i]+y[2][i]+y[4][i] for i in range(len(y[4]))]; E1 = D(E); E2 = D(E1); e, e1, e2 = E[0], E1[0], E2[0]
    return dict(Q=Q[0], g=g[0], g2=g2[0], r=r[0], y0=y[0][0], y2=y[2][0], y4=y[4][0], E=e, E1=e1,
                rho=e*e - e2/(2*e) + 3*e1*e1/(4*e*e) - Q[0])

def gauss(n):
    X = []
    for k in range(1, n+1):
        x = mp.cos(mp.pi*(k-mp.mpf(1)/4)/(n+mp.mpf(1)/2))
        for _ in range(60):
            p0, p1 = mp.mpf(1), x
            for j in range(2, n+1): p0, p1 = p1, ((2*j-1)*x*p1-(j-1)*p0)/j
            dp = n*(x*p1-p0)/(x*x-1); dx = -p1/dp; x += dx
            if abs(dx) < mp.mpf(10)**(-mp.mp.dps+4): break
        X.append((x, 2/((1-x*x)*dp*dp)))
    return X

class Case:
    def __init__(s, c, b, m, d, p, N=256):
        s.c, s.b, s.m, s.d = (x if isinstance(x, mp.mpf) else mp.mpf(str(x)) for x in (c, b, m, d)); s.p = [x if isinstance(x, mp.mpf) else mp.mpf(str(x)) for x in p]; s.N = N; s.P = []
        gp = Yp = None
        for k in range(N):
            t = 2*mp.pi*k/N; P = s.at(t, gp, Yp)
            if k == 0 and mp.im(P['y0']) < 0: P = s.at(t, P['g'], -P['y0'])                 # branch: y0 = +i sqrt|Q| at the crossing x+ > 0
            s.P.append(P); gp, Yp = P['g'], P['y0']
        s.closed = abs(near(mp.sqrt(s.P[0]['Q']), Yp)-s.P[0]['y0']) < mp.mpf(10)**(-DPS+12)*abs(s.P[0]['y0'])
    def z(s, t): return mp.exp(s.p[0]+s.p[1]*mp.cos(2*t)+s.p[2]*mp.cos(4*t))*mp.expj(t)
    def dz(s, t): return (-2*s.p[1]*mp.sin(2*t)-4*s.p[2]*mp.sin(4*t)+1j)*s.z(t)
    def at(s, t, gp=None, Yp=None):
        z = s.z(t); P = point(z, s.c, s.b, s.m, s.d, gp, Yp); P['t'], P['z'], P['dz'] = t, z, s.dz(t); P['h'] = mp.re(P['E']*P['g']*P['dz']); return P
    def close(s, t):
        q = s.P[int(mp.nint(t*s.N/(2*mp.pi))) % s.N]; return s.at(t, q['g'], q['y0'])
    def dens(s, P): return abs(P['rho']/P['E'])*abs(P['g']*P['dz'])                           # does not depend on the branches
    def winding(s, key):
        v = [P[key] for P in s.P]; a = [mp.arg(v[(k+1) % s.N]/v[k]) for k in range(s.N)]
        return int(mp.nint(mp.fsum(a)/(2*mp.pi))), max(abs(x) for x in a)                     # second number: largest step, must stay well below pi
    def turnings(s):
        T = []
        for k in range(s.N):
            A, B = s.P[k], s.P[(k+1) % s.N]
            if (A['h'] > 0) == (B['h'] > 0): continue
            a, fa = A['t'], A['h']; b, fb = (B['t'] if k+1 < s.N else 2*mp.pi), B['h']; side = 0
            for it in range(200):                                                            # Illinois method, bracketed
                x = (a*fb-b*fa)/(fb-fa) if it % 8 else (a+b)/2; fx = s.close(x)['h']
                if fx == 0 or abs(b-a) < mp.mpf(10)**(-DPS+10): break
                if (fx > 0) == (fb > 0):
                    b, fb = x, fx
                    if side == 1: fa /= 2
                    side = 1
                else:
                    a, fa = x, fx
                    if side == -1: fb /= 2
                    side = -1
            T.append(x)
        return T
    def arc(s, a, b, G):
        """integral of |rho/E| |ds| over a <= t <= b, panels graded towards the minima of the integrand; two orders for an error estimate"""
        n = 24; ts = [a+(b-a)*k/n for k in range(n+1)]; F = lambda t: s.dens(s.at(t)); f = [F(t) for t in ts]; edges = set([a, b]+[a+(b-a)*k/6 for k in range(7)])
        for k in range(1, n):
            if f[k] < f[k-1] and f[k] < f[k+1]:
                lo, hi = ts[k-1], ts[k+1]
                for _ in range(36):
                    u, v = lo+(hi-lo)*mp.mpf('0.381966'), lo+(hi-lo)*mp.mpf('0.618034')
                    if F(u) < F(v): hi = v
                    else: lo = u
                x = (lo+hi)/2; edges.add(x); w = (b-a)/6
                for j in range(11):
                    for y in (x-w/3**j, x+w/3**j):
                        if a < y < b: edges.add(y)
        e = sorted(edges); out = []
        for g in G: out.append(mp.fsum(w*(v-u)/2*F((u+v)/2+(v-u)/2*x) for u, v in zip(e, e[1:]) for x, w in g))
        return out[-1], abs(out[-1]-out[0])
    def waves(s, z1, T=40):
        """even and odd exact solutions (v, v') at z1, by Taylor steps of v_zz = (g_z/g) v_z + g^2 Q v along the ray from 0; no WKB"""
        n = max(16, int(mp.ceil(s.m*abs(z1)*mp.mpf('1.5')))); h = z1/n; Y = [[mp.mpc(1), mp.mpc(0)], [mp.mpc(0), mp.mpc(1)]]; z = mp.mpc(0); gp = mp.mpf(1)
        for _ in range(n):
            r, g2, g, Q, gz = surface_Q(z, s.c, s.b, s.m, s.d, T, gp); gp = g[0]; A = mul(gz, inv(g)); B = mul(g2, Q)
            for w in Y:
                u = [w[0], w[1]]; du = [w[1]]                                                # du[k] = (k+1) u[k+1]
                for k in range(T-2):
                    x = (mp.fdot(A[:k+1], du[k::-1])+mp.fdot(B[:k+1], u[k::-1])); du.append(x/(k+1)); u.append(x/((k+1)*(k+2)))
                w[0], w[1] = mp.polyval(u[::-1], h), mp.polyval(du[::-1], h)
            z += h
        g = surface_Q(z1, s.c, s.b, s.m, s.d, 2, gp)[2][0]; return [(w[0], w[1]/g) for w in Y], g
    def run(s):
        o = dict(c=s.c, beta=s.b, m=s.m, delta=s.d); wind = {k: s.winding(k) for k in ('Q', 'g2', 'r', 'E')}; o['winding'] = {k: v[0] for k, v in wind.items()}
        o['largest_step'] = max(v[1] for v in wind.values()); o['minE'] = min(abs(P['E']) for P in s.P); T = s.turnings(); o['turnings'] = T
        quad = lambda z: {(1, 1): 1, (-1, 1): 2, (-1, -1): 3, (1, -1): 4}.get((int(mp.sign(mp.re(z))), int(mp.sign(mp.im(z)))), 0)
        E0, Ei = s.P[0], s.P[s.N//4]; o['R_real'], o['R_imag'] = mp.re(E0['E']/E0['y0']), mp.re(Ei['E']/Ei['y0'])   # E/y0 at the two axis crossings
        o['H1'] = o['winding']['g2'] == 0 and o['winding']['r'] == 0; o['H2'] = o['winding']['Q'] == 2 and s.closed; o['H3'] = o['minE'] > 0
        o['H4'] = [quad(s.z(t)) for t in T] == [1, 2, 3, 4]; o['H6'] = o['R_real'] > 0
        half = lambda C: {k: mp.re(mp.fsum(P[k]*P['g']*P['dz'] for P in C.P))*mp.pi/C.N for k in ('y0', 'y2', 'y4')}    # half the loop integrals, branch y0 = +i sqrt|Q| at x+
        C, I = s, half(s); o['I_err'] = mp.inf
        while o['I_err'] > mp.mpf(10)**-14 and C.N < 8192:                                         # double the loop points until the sums settle
            C = Case(s.c, s.b, s.m, s.d, s.p, 2*C.N); J2 = half(C); o['I_err'] = max(abs(J2[k]-I[k]) for k in I); I = J2
        o['N_used'] = C.N
        for k in I: o['I'+k[1]] = I[k]
        S = o['S'] = o['I0']+o['I2']+o['I4']
        if not o['H4']: o['status'] = 'NOT APPLICABLE'; return o
        sg = [1 if s.close((T[j]+(T[(j+1) % 4]+(2*mp.pi if j == 3 else 0)))/2)['h'] > 0 else -1 for j in range(4)]; o['sigma'] = sg
        G = [gauss(10), gauss(16)]; a1, e1 = s.arc(mp.mpf(0), T[0], G); a2, e2 = s.arc(T[0], mp.pi/2, G)             # quarter arcs; the rest follows from the symmetry lemma
        J = o['J'] = [2*a2, 2*a1, 2*a2, 2*a1]; o['J_err'] = 2*max(e1, e2); o['H5'] = all(j < mp.log(3) for j in J)
        o['B'] = -mp.fsum(mp.log(1-mp.expm1(j)/2) for j in J)/2 if o['H5'] else mp.inf
        co = []; o['W_err'] = mp.mpf(0)
        for j in range(4):
            P = s.close(T[j]); ((ue, ue1), (uo, uo1)), g = s.waves(P['z']); assert abs(g-P['g']) < mp.mpf(10)**(-DPS+15)
            L = sg[j]*P['E']-P['E1']/(2*P['E']); co.append((uo1-L*uo, -(ue1-L*ue))); o['W_err'] = max(o['W_err'], abs(ue*uo1-ue1*uo-1))
        W = lambda i, k: co[i][0]*co[k][1]-co[i][1]*co[k][0]
        X = o['X'] = W(0, 1)*W(2, 3)/(W(1, 2)*W(3, 0)); o['Theta'] = mp.log(abs(X))/2; o['Theta_short'] = -mp.log(abs(mp.tan(mp.arg(co[0][0]*mp.conj(co[0][1])))))
        o['error'] = abs(o['Theta']-sg[0]*S); o['sign_ok'] = (sg[0] == 1) == (o['R_real'] > 0)
        hyp = all(o[k] for k in ('H1', 'H2', 'H3', 'H4', 'H5', 'H6')); o['status'] = 'NOT APPLICABLE' if not hyp else 'HOLDS' if o['error'] <= o['B'] else 'VIOLATED'
        return o

A, Bp = ('-0.408', '0.472', '-0.072'), ('-0.672', '0.670', '-0.011')
CASES = [('0.5', 1, m, 0, A) for m in (20, 40, 80, 160)] + [('1', 1, m, 0, Bp) for m in (40, 80, 160)] + [('0.5', 1, 80, '152.8', A), ('1', 1, 80, '216.1', Bp)]
def show(o, sec):
    f = lambda x, n=12: mp.nstr(x, n)
    print('c=%s beta=%s m=%s delta=%s   %s   (%.0f s)' % (f(o['c'], 6), f(o['beta'], 6), f(o['m'], 6), f(o['delta'], 6), o['status'], sec))
    print('   hypotheses', {k: o.get(k) for k in ('H1', 'H2', 'H3', 'H4', 'H5', 'H6')}, 'windings', o['winding'], 'largest step', f(o['largest_step'], 3), 'min|E|', f(o['minE'], 8))
    print('   E/y0 at x+', f(o['R_real'], 10), ' at iy+', f(o['R_imag'], 10), ' turnings', [f(t, 14) for t in o['turnings']])
    print('   I0', f(o['I0'], 16), ' I2', f(o['I2'], 16), ' I4', f(o['I4'], 16), ' sum', f(o['S'], 16), ' loop points', o['N_used'], 'last change', f(o['I_err'], 2))
    if 'Theta' in o:
        print('   sigma', o['sigma'], ' J', [f(j, 12) for j in o['J']], '+-', f(o['J_err'], 2))
        print('   Theta', f(o['Theta'], 16), ' minus shortcut', f(o['Theta']-o['Theta_short'], 2), ' arg X/pi', f(mp.arg(o['X'])/mp.pi, 6), ' sign rule', o['sign_ok'], ' Wronskian', f(o['W_err'], 2))
        print('   true error', f(o['error'], 12), '  bound', f(o['B'], 12), '  ratio', f(o['B']/o['error'], 8))
    sys.stdout.flush()
if __name__ == '__main__':
    a = sys.argv[1:]; todo = [(a[0], a[1], a[2], a[3], a[4:7])] if len(a) == 7 else CASES if not a else [CASES[int(x)-1] for x in a]
    for q in todo: t = time.time(); show(Case(*q).run(), time.time()-t)
