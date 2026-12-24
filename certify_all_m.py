"""certify_all_m.py -- one interval-arithmetic certificate for every real m from m0 up, at delta = 0.  Needs python-flint (Arb) and certify_bound_v2.py.
   python certify_all_m.py                              c = 0.5 for every m >= 20 and c = 1 for every m >= 40, both with beta = 1: first with one range of m from there
                                                        to infinity, then with eight ranges, which gives smaller constants (uses all processor cores)
   python certify_all_m.py c beta p0 p1 p2 m_lo m_hi    one range of m, for any surface and loop; m_hi may be inf
The results go to the standard output, the run times to the standard error output.
PROVED BY THE RUN, up to the correctness of Arb, python-flint and the two files: for every real m of a range, H1-H6 hold on the loop and
   m^5 J_1 = m^5 J_3 <= K_1,   m^5 J_2 = m^5 J_4 <= K_2.     TAKEN FROM THE WRITTEN PROOF: |Theta - (I0+I2+I4)| <= f(J_1) + f(J_2) with f(x) = -ln(1-(e^x-1)/2).
SCALING.  Put eps = 1/m^2 and Q = m^2 P.  Then P = W + eps V with W = -(1-1/r^2) and V = r_zz/(2 g^4 r) - r_z^2/(4 g^2 r^2).  The recursion gives y_k = m^(1-k) p_k,
where p_0 = sqrt(P) and the p_k come from P exactly as the y_k from Q.  So E = m F with F = p0 + eps p2 + eps^2 p4.  With ' = d/ds, put
   x = p4/p0,   u = p2/p0 + eps x,   b1 = (x' + 2 u p3)/(1 + eps u),   b = eps b1 - 2 p3,   R = -b1'/2 - p1 b1 + b^2/4 + 2 p2 p4 + eps p4^2.
In rho the terms of order 1 and of order eps cancel identically, because (p2/p0)' = -2 p3, and rho = eps^2 R.  Hence |rho/E||ds| = m^(-5) |R/F||ds|, and nothing
is singular at eps = 0, that is m = infinity.
BOXES.  eps is an interval, so every enclosure holds for all m of the range.  A box for a function on an interval is first found roughly, by evaluating its formula on
the whole interval, and then made small by Taylor's formula about the midpoint (see spread).  This is done to every intermediate result: at the midpoint of a piece in
the variable eps, and on the whole piece in the variable t.
CONSTANT.  J_1 and J_2 are bounded at the smallest m of the range, m_lo, with the largest |R/F| of the range.  For m >= m_lo in the range J_j(m) <= (m_lo/m)^5 J_j, and
f(q x) <= q f(x) for 0 <= q <= 1, because f is convex and f(0) = 0.  So the error is at most C/m^5 with C = m_lo^5 (f(J_1) + f(J_2)).
The function certify() is taken from certify_bound_v2.py, where Loop.wkb() is called at the midpoint of a piece and then on the whole piece.  One line of it is changed:
the rule that decides when a piece is short enough.  That rule affects the size of the bounds and the run time, not their correctness."""
import sys, os, time, inspect
from math import comb
from fractions import Fraction
from multiprocessing import Pool
from flint import arb, acb, acb_series, fmpq, ctx
import certify_bound_v2 as cb
N = 6                                                                      # order of the expansion in eps
OLD = "if J.rad() > arb('0.02')*J.mid()+arb('1e-9')*w: raise Fail('J too wide')"
NEW = "if J.rad() > arb('0.02')*J.mid()+L.slack(Wm)*w: raise Fail('J too wide')"
_src = inspect.getsource(cb.certify); assert _src.count(OLD) == 1; _ns = dict(vars(cb)); exec(_src.replace(OLD, NEW), _ns); certify = _ns['certify']

class T:
    """power series in eps, cut after len(c) terms; each coefficient is a Taylor series in t"""
    def __init__(s, c): s.c = list(c)
    def _co(s, o): return o.c if isinstance(o, T) else [o]+[0]*(len(s.c)-1)
    def __add__(s, o): return T([a+b for a, b in zip(s.c, s._co(o))])
    __radd__ = __add__
    def __neg__(s): return T([-a for a in s.c])
    def __sub__(s, o): return T([a-b for a, b in zip(s.c, s._co(o))])
    def __rsub__(s, o): return (-s)+o
    def __mul__(s, o):
        if not isinstance(o, T): return T([a*o for a in s.c])
        return T([sum((s.c[j]*o.c[k-j] for j in range(1, k+1)), s.c[0]*o.c[k]) for k in range(len(s.c))])
    __rmul__ = __mul__
    def __truediv__(s, o):
        if not isinstance(o, T): return T([a/o for a in s.c])
        q = []; i = 1/o.c[0]
        for k in range(len(s.c)): q.append((s.c[k]-sum((o.c[j]*q[k-j] for j in range(1, k+1)), 0*s.c[k]))*i)
        return T(q)
    def __rtruediv__(s, o): return T(s._co(o))/s
    def root(s, r0):
        """square root; r0 is the root of the first coefficient on the wanted branch"""
        r = [r0]; i = 1/(2*r0)
        for k in range(1, len(s.c)): r.append((s.c[k]-sum((r[j]*r[k-j] for j in range(1, k)), 0*s.c[k]))*i)
        return T(r)
    def derivative(s): return T([a.derivative() for a in s.c])

def spread(m, b, d):
    """boxes for the Taylor coefficients f_0, ..., f_n of f at every point of an interval of half-width d.  m: those at its midpoint.  b: rough boxes for the whole
    interval, of which only the last one is used.  Taylor's formula for f_k, with |x| <= d and boxes that are convex:
       f_k = sum_{j < n-k} C(k+j,k) m_(k+j) x^j + C(n,k) x^(n-k) * (a mean value of f_n)"""
    n = len(b)-1; x = [d**j*arb(0, 1) for j in range(n+1)]; assert len(m) >= n
    return [sum((m[k+j]*(comb(k+j, k)*x[j]) for j in range(1, n-k)), m[k])+b[n]*(comb(n, k)*x[n-k]) for k in range(n)]+[b[n]]
def in_t(m, b, d):
    """the same for two Taylor series in t"""
    n = min(m.prec, b.prec); return acb_series(spread([m[k] for k in range(n)], [b[k] for k in range(n)], d), n)

class Range(cb.Loop):
    """all eps with e0 <= eps <= e1 (exact rationals), delta = 0"""
    def __init__(s, c, b, p0, p1, p2, e0, e1):
        q = [cb.exact(x) for x in (c, b, p0, p1, p2)]; s.c, s.b, s.p0, s.p1, s.p2 = [arb(x) for x in q]
        if not (q[0] > 0 and q[1] > 0 and 0 <= e0 <= e1 and e1 > 0): raise ValueError('need c > 0, beta > 0 and 0 <= e0 <= e1, e1 > 0')
        s.name = 'eps from %s to %s' % (e0, e1); s.eps, s.ec, s.d = arb(e0).union(arb(e1)), arb((e0+e1)/2), arb((e1-e0)/2); s.scale = arb(e1).sqrt()**5; s.mid = s.log = None
    def surface(s, T0, n):
        """as in certify_bound_v2.py, with P in place of Q.  n = 1 is used by certify() at the ends of the pieces only, for the change of argument, the sign of Q(x+)
        and the choice of branch.  There P is taken at the centre of the range.  That is enough: P has no zero on the piece for any eps of the range (tested on every
        piece), so the winding number, the sign on the real axis and the branch that fits are the same for all eps of the range."""
        ctx.cap = n; t = acb_series([acb(T0), 1], n); I = acb(0, 1)
        e2, e4 = (2*I*t).exp(), (4*I*t).exp(); i2, i4 = (-2*I*t).exp(), (-4*I*t).exp(); half = acb(1)/2
        ph = s.p0+s.p1*half*(e2+i2)+s.p2*half*(e4+i4)+I*t; dph = s.p1*I*(e2-i2)+2*s.p2*I*(e4-i4)+I
        z = ph.exp(); dz = dph*z; z2 = z*z; e = (-s.b*z2).exp(); q = s.c*z2*e; r = 1+q
        rz = s.c*e*z*(2-2*s.b*z2); rzz = s.c*e*(2-10*s.b*z2+4*s.b*s.b*z2*z2); g2 = 1+rz*rz
        for nm, f in (('r', r), ('g2', g2)):
            if f[0].contains(0): raise cb.Fail(nm+' may vanish')
        V = rzz/(2*g2*g2*r)-rz*rz/(4*g2*r*r); W = -q*(2+q)/(r*r)
        return dz, r, g2, W+(s.ec if n == 1 else s.eps)*V, W, V, arb(T0)
    def series(s, P, eps, root, k, step):
        """p0, F and R/F.  step() is given every intermediate result, and what it returns is used from there on"""
        D = lambda f: f.derivative()*k; p0 = step(P.root(root)); h = step(-1/(2*p0)); p1 = step(h*D(p0)); p2 = step(h*(D(p1)+p1*p1))
        p3 = step(h*(D(p2)+2*(p1*p2))); p4 = step(h*(D(p3)+2*(p1*p3)+p2*p2)); F = step(p0+eps*(p2+eps*p4))
        if F.c[0][0].contains(0): raise cb.Fail('E may vanish')
        x = step(p4/p0); u = step(p2/p0+eps*x); b1 = step((D(x)+2*(u*p3))*p0/F); b = eps*b1-2*p3                                             # 1 + eps u = F/p0
        return p0, F, step((-1*D(b1)/2-p1*b1+b*b/4+2*(p2*p4)+eps*(p4*p4))/F)
    def wkb(s, S, br):
        """called at the midpoint of a piece (t0 is a number) and then on the whole piece (t0 is an interval)"""
        dz, r, g2, P, W, V, t0 = S; (ug, rg), (up, rp) = br; one = acb_series([acb(1)], ctx.cap); zero = 0*one; number = t0.rad() < arb('1e-30')
        if P[0].contains(0): raise cb.Fail('Q may vanish')
        if number: s.mid, s.log = t0, []; step = lambda f: s.log.append(f) or f                       # keep every result, already valid for the whole range of eps
        else: assert t0.contains(s.mid); old, s.log, w = iter(s.log), None, (t0-s.mid).abs_upper(); step = lambda f: in_t(next(old), f, w)
        dz, g2, W, V = step(dz), step(g2), step(W), step(V); g = step(s.sqrt(g2, ug, rg)); gz = step(g*dz); k = step(1/gz)
        def near(e, n): return T(([W+e*V, V]+[zero]*n)[:n+1]), T(([e*one, one]+[zero]*n)[:n+1]), s.sqrt(W+e*V, up, rp), k                      # P and eps to order n about e
        if number:
            A = []; s.series(*near(s.ec, N-1), lambda f: A.append(f) or f); centre = iter(A)
            def both(f): f = T(spread(next(centre).c, f.c, s.d)); step(f.c[0]); return f
            out = s.series(*near(s.eps, N), both)
        else: out = s.series(*near(s.eps, 0), lambda f: T([step(f.c[0])]))
        p0, F, H = [f.c[0] for f in out]; assert min(F.prec, H.prec) > cb.ORD
        return dict(F=F*gz, G=H*gz*s.scale, y0=p0, E=F, g=g)
    def slack(s, Wm):
        """width allowed for J per unit of half-width: the true change of the integrand with eps, which shorter pieces cannot remove"""
        c = Wm['G'][0]; return 4*(arb(c.real.rad())+arb(c.imag.rad()))

def decimal(x, up=True, n=5):
    """n significant digits of x > 0, rounded up from its upper end (or down from its lower end): the exact value and its text"""
    man, ex = (x.upper() if up else x.lower()).man_exp(); q = Fraction(int(man))*Fraction(2)**int(ex); k = 0; assert q > 0
    while q/Fraction(10)**k >= 10**n: k += 1
    while q/Fraction(10)**k < 10**(n-1): k -= 1
    c = q/Fraction(10)**k; c = -(-c.numerator//c.denominator) if up else c.numerator//c.denominator; t = str(c); return c*Fraction(10)**k, '%s.%se%d' % (t[0], t[1:n], k+len(t)-1)
LOOP = {'0.5': ('0.5', '1')+cb.A, '1': ('1', '1')+cb.Bp}
CUTS = [('0.5', (20, 'inf')), ('1', (40, 'inf')), ('0.5', (20, 21, 23, 26, 30, 36, 46, 70, 'inf')), ('1', (40, 42, 45, 50, 57, 68, 90, 140, 'inf'))]
def prove(a):
    t = time.time(); lo = cb.exact(a[5]); hi = None if a[6] == 'inf' else cb.exact(a[6])
    if not (lo > 0 and (hi is None or hi >= lo)): raise ValueError('need 0 < m_lo <= m_hi')
    L = Range(*a[:5], fmpq(0) if hi is None else 1/hi**2, 1/lo**2); o = certify(L)
    name = 'c=%s beta=%s delta=0 loop=(%s, %s, %s), every real m from %s to %s' % a
    if not o['ok']: return None, '%s\n   NOT PROVED: %s' % (name, o['why']), time.time()-t
    m5 = 1/L.scale; C, text = decimal(o['B']*m5); f = lambda x: decimal(x*m5)[1]
    return C, '%s\n   PROVED: H1-H6 hold.  E/y0 at x+ %s   sign change of h in t in %s   |E|/m >= %s\n   m^5 J1, m^5 J3 <= %s   m^5 J2, m^5 J4 <= %s   error <= C/m^5 with C = %s   pieces %d' % (
        name, o['R'].str(5), o['t1'].str(5), decimal(o['minE'], up=False)[1], f(o['J1']), f(o['J2']), text, o['stats']['pieces']), time.time()-t
if __name__ == '__main__':
    a = sys.argv[1:]; one = len(a) == 7; best = {}
    jobs = [(0, tuple(a))] if one else [(i, LOOP[c]+x) for i, (c, cut) in enumerate(CUTS) for x in zip(cut, cut[1:])]
    with Pool(min(os.cpu_count() or 1, len(jobs))) as P:
        for (i, _), (C, text, sec) in zip(jobs, P.imap(prove, [x for _, x in jobs], 1)):
            print(text); sys.stdout.flush(); print('   %.1f s' % sec, file=sys.stderr); best.setdefault(i, []).append(C)
    for i, (c, cut) in enumerate([] if one else CUTS):
        print('RESULT c=%s, %d range%s of m: %s' % (c, len(cut)-1, 's' if len(cut) > 2 else '', 'NOT PROVED' if None in best[i] else 'for every real m >= %s,  |Theta - (I0+I2+I4)| <= %.5g / m^5' % (cut[0], max(best[i]))))
