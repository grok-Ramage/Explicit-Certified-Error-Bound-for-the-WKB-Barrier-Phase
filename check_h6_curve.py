"""check_h6_curve.py -- when does H6 follow from H1-H4?  Numerical test of the crossing criterion.  Python 3 only, no packages.
   python check_h6_curve.py            the limiting models and the nine cases of the document
   python check_h6_curve.py random N   N random surfaces (fixed seed)
   python check_h6_curve.py grid       81 surfaces with small m and large c, where the margin is smallest
   python check_h6_curve.py c beta m delta     one surface
Surface r = 1 + c z^2 exp(-beta z^2), ds = g dz, g^2 = 1 + r_z^2, v'' = Q v, E = y0 + y2 + y4 as in the document.
Branch: y0 = +i sqrt|Q| on the real axis just right of the turning point x0.  xi = integral of E ds in the open first quadrant,
with Re xi = 0 on the real axis right of x0.  Then Re xi = K = (I0+I2+I4)/2 on the imaginary axis, up to the first zero of g^2 or r.
Criterion: a curve C in the open first quadrant from x0 to a point that no allowed loop can enclose (infinity, or a zero of Q, g^2 or r
other than x0), with Re xi < min(0, K) all along it.  If C exists, every loop with H1-H4 also satisfies H6.
Here C is made of the two steepest-descent paths of Re xi that leave a zero e0 of E near x0, so the largest value on C is Re xi(e0).
If the zero in the direction of about 60 degrees does not give a good curve, all zeros of E around x0 are tried.
Double precision, NOT interval arithmetic: this is evidence, not a certificate."""
import sys, math, cmath, random, time

# ---- truncated Taylor series in z: lists of coefficients
def mul(a, b): n = min(len(a), len(b)); return [sum([a[i]*b[k-i] for i in range(k+1)]) for k in range(n)]
def inv(a):
    b = [1/a[0]]
    for k in range(1, len(a)): b.append(-sum([a[i]*b[k-i] for i in range(1, k+1)])*b[0])
    return b
def root(a, r0):
    s = [r0]
    for k in range(1, len(a)): s.append((a[k]-sum([s[i]*s[k-i] for i in range(1, k)]))/(2*r0))
    return s
def expo(a):
    e = [cmath.exp(a[0])]
    for k in range(1, len(a)): e.append(sum([i*a[i]*e[k-i] for i in range(1, k+1)])/k)
    return e
def der(a): return [(k+1)*a[k+1] for k in range(len(a)-1)]
def sc(a, s): return [s*x for x in a]
def add(a, b): return [x+y for x, y in zip(a, b)]
def near(x, p): return x if p is None or abs(x-p) <= abs(x+p) else -x

class Surface:
    def __init__(s, c, b, m, d): s.c, s.b, s.m, s.d = float(c), float(b), float(m), float(d); s.L = 1/math.sqrt(s.b); s.name = 'c=%.6g beta=%.6g m=%.6g delta=%.6g' % (s.c, s.b, s.m, s.d)
    def jets(s, z, n=8):
        Z = [complex(z), 1.] + [0.]*(n+1); z2 = mul(Z, Z); q = sc(mul(z2, expo(sc(z2, -s.b))), s.c); r = [1+q[0]]+q[1:]; rz = der(q); rzz = der(rz); g2 = mul(rz, rz); g2[0] += 1
        ir = inv(r[:n]); ir2 = mul(ir, ir); ig2 = inv(g2[:n]); V = sc(mul(mul(q[:n], [2+q[0]]+q[1:n]), ir2), -s.m**2)
        W = add(sc(mul(mul(rzz[:n], mul(ig2, ig2)), ir), .5), sc(mul(mul(mul(rz[:n], rz[:n]), ig2), ir2), -.25)); Q = add(V, W); Q[0] += s.d
        return Q, g2[:n], r[0]
    def Qx(s, x): return s.jets(x, 1)[0][0].real
    def raw(s, z):
        """Q, g^2, r by the plain formulas; used to identify the zero at which a path ends"""
        e = cmath.exp(-s.b*z*z); q = s.c*z*z*e; r = 1+q; rz = s.c*e*(2*z-2*s.b*z**3); rzz = s.c*e*(2-10*s.b*z*z+4*s.b**2*z**4); g2 = 1+rz*rz
        return s.d-s.m**2*q*(2+q)/r**2+rzz/(2*g2*g2*r)-rz*rz/(4*g2*r*r), g2, r
    def turning(s):
        n = 4000; x = [s.L*k/n for k in range(n+1)]; k = next((k for k in range(1, n+1) if s.Qx(x[k]) < 0), None)
        if k is None: return None
        lo, hi = x[k-1], x[k]
        for _ in range(60): mid = (lo+hi)/2; lo, hi = (mid, hi) if s.Qx(mid) > 0 else (lo, mid)
        return (lo+hi)/2
class Parabola:
    """Q = a - z^2 with g = 1: the limit of the surfaces near the barrier top, lengths in units of k^(-1/2)"""
    def __init__(s, a): s.a = float(a); s.L = 6.; s.b = 1/36; s.name = 'parabola a=%g' % a
    def jets(s, z, n=8): return [s.a-z*z, -2*z, -1.]+[0.]*(n-3), [1.]+[0.]*(n-1), 1.
    def turning(s): return math.sqrt(s.a)
    def raw(s, z): return s.a-z*z, 1., 1.

def field(S, z, st=None):
    """E, g, y0 and dE/dz at z; st = (y0, g) at a nearby point fixes the branches"""
    Q, g2, r = S.jets(z); y, g0 = (None, None) if st is None else st; g = root(g2, near(cmath.sqrt(g2[0]), g0)); ig = inv(g); D = lambda a: mul(ig[:len(a)-1], der(a))
    Y = [root(Q, near(cmath.sqrt(Q[0]), y))]; h = sc(inv(Y[0]), -.5)
    for k in range(1, 5):
        t = D(Y[-1])
        for i in range(1, k): t = add(t, mul(Y[i][:len(t)], Y[k-i][:len(t)]))
        Y.append(mul(t, h[:len(t)]))
    E = [Y[0][i]+Y[2][i]+Y[4][i] for i in range(len(Y[4]))]; return E[0], g[0], Y[0][0], E[1], g[1], Q[0], g2[0], r
def start(S, x):
    """state on the real axis right of x0"""
    f = field(S, x); y, g = f[2], f[1]; return (y if y.imag > 0 else -y), (g if g.real > 0 else -g)
def arc(S, path, t0, t1, st, n=600):
    """integral of E ds along path(t) by Simpson's rule, and the state at the end"""
    h = (t1-t0)/n; tot = 0
    for k in range(n+1):
        z, dz = path(t0+k*h); f = field(S, z, st); st = (f[2], f[1]); tot += (1 if k in (0, n) else 4 if k % 2 else 2)*f[0]*f[1]*dz
    return tot*h/3, st
def value_K(S, x0):
    """K = Re of the integral of E ds over a quarter ellipse; the quarter must turn arg Q by pi and arg g^2, arg r by 0"""
    for fy in (.6, .45, .3, .75, .2):
        for fx in (1.6, 1.35, 1.2, 2.2, 1.1):
            if isinstance(S, Parabola): ax = ay = x0+2.
            else: ax = max(fx*x0, min(2*(S.m*math.sqrt(2*S.c))**-.5, 1.3*x0+.05*S.L)); ay = fy*S.y1
            n = 400; st = None; tot = 0; ang = [0., 0., 0.]; last = None
            for k in range(n+1):
                t = math.pi/2*k/n; z = complex(ax*math.cos(t), ay*math.sin(t)); dz = complex(-ax*math.sin(t), ay*math.cos(t))
                if st is None: st = start(S, z.real)
                f = field(S, z, st); st = (f[2], f[1]); tot += (.5 if k in (0, n) else 1)*(f[0]*f[1]*dz).real; now = (f[5], f[6], f[7])
                if last: ang = [a+cmath.phase(u/v) for a, u, v in zip(ang, now, last)]
                last = now
            if [round(a/math.pi, 6) for a in ang] == [1, 0, 0]: return tot*math.pi/2/n
    return None
def first_g2_zero(S):
    """first zero of g^2 on the positive imaginary axis, where |r_z| = 1 (r has none before it if c y^2 exp(beta y^2) < 1 there)"""
    F = lambda y: S.c*math.exp(min(S.b*y*y, 300))*(2*y+2*S.b*y**3)-1; lo, hi = 0., 1/S.c
    for _ in range(200): mid = (lo+hi)/2; lo, hi = (lo, mid) if F(mid) > 0 else (mid, hi)
    return hi
def saddles(S, x0, wide=False):
    """zeros of E in the open first quadrant around x0, by Newton's method: first near the 60 degree direction, or (wide) all around x0"""
    Q, g2, r = S.jets(x0 if x0 > 1e-9 else 1e-9); A = -Q[1].real if x0 > 1e-6 else 0.; k = math.sqrt(max(-Q[2].real, 1e-300)); gg = math.sqrt(complex(g2[0]).real)
    rho = min((.9037756/(math.sqrt(A)*gg))**(2/3) if A > 1e-12 else 1e9, 1.2/math.sqrt(k) if k > 1e-6 else 1e9); out = []
    for u in ((.12, .2, .3, .45, .65, .9, 1.2, 1.6) if wide else (1., .8, 1.25, .6, 1.6)):
        for deg in (range(8, 176, 11) if wide else (60, 52, 68, 44, 76, 36)):
            z = x0+rho*u*cmath.exp(1j*math.radians(deg)); ok = False
            if z.real <= 0: continue
            try:
                for _ in range(60):
                    f = field(S, z); dz = -f[0]/f[3]; cap = .3*max(abs(z-x0), .05*rho); dz *= min(1., cap/max(abs(dz), 1e-300)); z += dz
                    if abs(dz) < 1e-12*max(abs(z), rho): ok = True; break
            except (OverflowError, ZeroDivisionError, ValueError): continue
            if ok and z.real > 1e-6*rho and z.imag > 1e-6*rho and abs(z-x0) < 6*rho and all(abs(z-w) > 1e-6*rho for w in out): out.append(z)
    return out, rho
def descend(S, e0, xi, st, u, stop, x0, rho, far):
    """steepest descent of Re xi from e0 in direction u.  Returns (end, last point, highest and last Re xi, steps)"""
    z = e0; f = field(S, z, st); F = f[0]*f[1]; hstep = .05*rho; top = -1e300; val = xi.real; d = u
    for k in range(6000):
        w = z+hstep*d/2; fw = field(S, w, st); Fw = fw[0]*fw[1]; d2 = -Fw.conjugate()/abs(Fw) if k else u; zn = z+hstep*d2; mid = (z+zn)/2
        fm = field(S, mid, (fw[2], fw[1])); fn = field(S, zn, (fm[2], fm[1])); Fm, Fn = fm[0]*fm[1], fn[0]*fn[1]; dv = ((zn-z)/6*(F+4*Fm+Fn)).real
        if k and (dv >= 0 or abs(Fn-F) > .8*abs(F)):
            hstep /= 2
            if hstep > 1e-9*rho: continue
            return 'stuck', z, top, val, k
        val += dv; z, F, st = zn, Fn, (fn[2], fn[1]); top = max(top, val); d = -F.conjugate()/abs(F)
        if stop(z): return 'x0', z, top, val, k
        if z.real <= 0 or z.imag <= 0: return ('imaginary axis' if z.real <= 0 else 'real axis'), z, top, val, k
        if abs(z) > far: return 'far', z, top, val, k
        lam = abs(F/(fn[3]*fn[1]+fn[0]*fn[4]))                                              # length over which E ds changes
        if lam < 1e-4*S.L and abs(z-x0) > .5*abs(e0-x0):                                             # running into a zero of g^2, r or Q
            for name, i in (('zero of Q', 0), ('zero of g^2', 1), ('zero of r', 2)):
                q = z
                try:
                    for _ in range(60):                                                          # Newton's method, steps kept short
                        h = 1e-3*lam; a, b, c = S.raw(q+h)[i], S.raw(q-h)[i], S.raw(q)[i]
                        if a == b: break
                        t = -c*2*h/(a-b); t *= min(1., 3*lam/max(abs(t), 1e-300)); q += t
                        if abs(t) < 1e-10*lam: break
                    if abs(q-z) < 60*lam and abs(S.raw(q)[i]) < 1e-5*abs(S.raw(z)[i]): return name, q, top, val, k
                except (OverflowError, ZeroDivisionError, ValueError): pass
        hstep = min(1.5*hstep, .2*lam, .04*S.L, max(.25*abs(z-x0), .02*rho))
    return 'step limit', z, top, val, k
def around(S, x0, z, n=800):
    """xi at z and the state there, along the circle about x0 from the real axis right of x0"""
    R = abs(z-x0); return arc(S, lambda t: (x0+R*cmath.exp(1j*t), 1j*R*cmath.exp(1j*t)), 0., cmath.phase(z-x0), start(S, x0+R), n)
def curves(S, x0, wide):
    """all curves C made of the two steepest-descent paths from a zero e0 of E, one ending at x0 and the other at a point outside every allowed loop"""
    E0, rho = saddles(S, x0, wide); out = []
    for e0 in E0:
        R = abs(e0-x0)
        if any(S.raw(x0+R*k/40)[0].real >= 0 for k in range(1, 41)): continue                    # Re xi = 0 must hold on the real axis up to x0+R
        xi, st = around(S, x0, e0); f = field(S, e0, st); u = 1j*cmath.sqrt((f[1]*f[3]).conjugate()); u /= abs(u); near_x0 = min(.15*rho, .3*R); stop = lambda z: abs(z-x0) < near_x0
        a = descend(S, e0, xi, st, u, stop, x0, rho, 8*S.L); b = descend(S, e0, xi, st, -u, stop, x0, rho, 8*S.L)
        if (a[0] == 'x0') == (b[0] == 'x0'): continue
        inn, o = (a, b) if a[0] == 'x0' else (b, a)
        if o[0] not in ('far', 'zero of g^2', 'zero of r', 'zero of Q'): continue
        w = around(S, x0, inn[1])[0].real                                                          # self-check: Re xi near x0, computed directly
        out.append(dict(e0=e0, value=xi.real, check=abs(w-inn[3])/abs(w), end=o[0], z_end=o[1], last=o[3]))
    return out
def test(S):
    x0 = S.turning()
    if x0 is None: return None
    if not isinstance(S, Parabola): S.y1 = first_g2_zero(S)
    K = value_K(S, x0); o = dict(name=S.name, x0=x0, K=K, level=None if K is None else min(0., K), ok=False, wide=False)
    if K is None: return o
    for wide in (False, True):
        C = [q for q in curves(S, x0, wide) if q['check'] < 1e-4]
        if C: o.update(min(C, key=lambda q: q['value'])); o['wide'] = wide; o['ok'] = o['value'] < o['level']
        if o['ok']: break
    return o
def show(o, s=''):
    if 'value' not in o: print('  %-44s x0 %.5f  K %s  no curve found' % (o['name'], o['x0'], o['K'])); return
    print('  %-44s x0 %.5f  largest Re xi on C %.6f at %.4f%+.4fi  must be below %.6f  C ends: %s at %.3f%+.3fi (Re xi %.3g)  self-check %.0e  %s%s'
          % (o['name'], o['x0'], o['value'], o['e0'].real, o['e0'].imag, o['level'], o['end'], o['z_end'].real, o['z_end'].imag, o['last'], o['check'], 'CRITERION MET' if o['ok'] else 'NOT DECIDED', s)); sys.stdout.flush()
def summary(done, none=0):
    good = [o for o in done if o['ok']]; bad = [o for o in done if not o['ok']]; first = [o for o in good if not o['wide']]; ends = {}
    for o in good: ends[o['end']] = ends.get(o['end'], 0)+1
    print('surfaces %d, no turning point %d | criterion met %d, not decided %d | first curve enough %d' % (len(done), none, len(good), len(bad), len(first)))
    if good: print('largest Re xi on C: from %.4f to %.4f | must be below: from %.4f to 0 | smallest margin %.4f | worst self-check %.0e | ends %s' % (min(o['value'] for o in good), max(o['value'] for o in good), min(o['level'] for o in good), min(o['level']-o['value'] for o in good), max(o['check'] for o in good), ends))
    for o in good:
        if o['wide']: show(o, ' (second search)')
    for o in bad: show(o)
def barrier(c, b, m): return m*m*(1-1/(1+c/b*math.exp(-1))**2)
CASES = [(.5, 1, m, 0) for m in (20, 40, 80, 160)]+[(1, 1, m, 0) for m in (40, 80, 160)]+[(.5, 1, 80, 152.8), (1, 1, 80, 216.1)]
def limits():
    w = math.sqrt((48+math.sqrt(48**2+4*128*297))/256); A = -(w/2+3/(16*w)+99/(256*w**3)); X = math.sqrt((5/72+math.sqrt((5/72)**2+4*1105/10368))/2); B = -(X+5/(72*X)+1105/(31104*X**3)); return A, B
if __name__ == '__main__':
    a = sys.argv[1:]; t0 = time.time()
    if not a:
        A, B = limits(); print('Exact largest value on C: turning points merged %.6f, turning points far apart %.6f' % (A, B)); print('Parabola model, computed:')
        for v in (1e-6, .02, .1, .3, 1, 3, 10, 100): show(test(Parabola(v)))
        print('The nine cases:')
        for q in CASES: show(test(Surface(*q)))
    elif a[0] == 'random':
        n = int(a[1]); R = random.Random(20261222); done = []; none = 0
        while len(done) < n:
            c = math.exp(R.uniform(math.log(.1), math.log(3))); b = R.uniform(.2, 3); m = math.exp(R.uniform(math.log(5), math.log(200))); top = barrier(c, b, m); d = 0. if R.random() < .4 else R.uniform(0, .8)*top*R.random()
            o = test(Surface(c, b, m, d))
            if o is None: none += 1; continue
            done.append(o)
        summary(done, none)
    elif a[0] == 'grid':
        done = [test(Surface(c, b, m, f*barrier(c, b, m))) for c in (1, 2, 3) for b in (1, 2, 3) for m in (5, 8, 12) for f in (0, .1, .3)]; summary([o for o in done if o], sum(o is None for o in done))
    else: show(test(Surface(*a[:4])))
    print('%.0f s' % (time.time()-t0))
