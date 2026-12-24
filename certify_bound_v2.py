"""certify_bound_v2.py -- interval-arithmetic certificate for single cases of the loop bound.  Needs python-flint (Arb).
   python certify_bound_v2.py                          the nine cases
   python certify_bound_v2.py c beta m delta p0 p1 p2  one case (plain decimal numbers, taken as exact)
Loop z(t) = exp(p0 + p1 cos 2t + p2 cos 4t) e^{it}: |z| > 0 with argument t, so it is simple, goes round 0 and has both symmetries.
PROVED BY THE RUN, up to the correctness of Arb, python-flint and this file: H1-H6; an enclosure of S = I0+I2+I4; an upper bound of B.
TAKEN FROM THE WRITTEN PROOF: |Theta - S| <= B.
Method.  By symmetry only 0 <= t <= pi/2 is needed.  Q and g^2 have the two symmetries, so y0(-z) = -y0(z) once H2 holds, and
y0(conj z) = -conj y0(z) because Q(x+) < 0 is checked directly (no use of H4).  The quarter is cut into pieces.  On each piece a
function f of t is enclosed by its Taylor polynomial at the midpoint plus f_n(whole piece) w^n, where f_n is the n-th Taylor
coefficient evaluated on an interval containing the piece.  A piece on which any test fails is halved; nothing is ever sampled.
VERSION 2 differs from certify_bound.py in four places marked [v2], all asked for by the independent review.  No formula changed."""
import re, sys, time
from flint import arb, acb, arb_series, acb_series, fmpq, ctx
N0, ORD, SUB, DEPTH = 64, 14, 8, 14                 # first pieces, Taylor order n, sub-pieces for sign and J, most halvings
ctx.prec = 160
class Fail(Exception): pass
def exact(s):
    s = str(s)
    if not re.fullmatch(r'[+-]?([0-9]+[.]?[0-9]*|[.][0-9]+)', s): raise ValueError('not a plain decimal number: %r' % s)   # [v2]
    neg = s.startswith('-'); s = s.lstrip('+-'); a, _, b = s.partition('.'); q = fmpq(int((a or '0')+b), 10**len(b)); return -q if neg else q
def ball(a, b): return arb(a).union(arb(b))
def coef(f, k): return f[k]
def point(x): return acb(x.real.mid(), x.imag.mid())

class Loop:
    def __init__(s, c, b, m, d, p0, p1, p2):
        s.name = 'c=%s beta=%s m=%s delta=%s loop=(%s, %s, %s)' % (c, b, m, d, p0, p1, p2)
        q = [exact(x) for x in (c, b, m, d, p0, p1, p2)]
        if not (q[0] > 0 and q[1] > 0 and q[2] > 0 and q[3] >= 0): raise ValueError('need c > 0, beta > 0, m > 0 and delta >= 0')   # [v2]
        s.c, s.b, s.m, s.d, s.p0, s.p1, s.p2 = [arb(x) for x in q]
    def surface(s, T, n):
        """Taylor series in t at T (a number or an interval) of z', r, g^2, Q"""
        ctx.cap = n; t = acb_series([acb(T), 1], n); I = acb(0, 1)
        e2, e4 = (2*I*t).exp(), (4*I*t).exp(); i2, i4 = (-2*I*t).exp(), (-4*I*t).exp(); half = acb(1)/2
        ph = s.p0+s.p1*half*(e2+i2)+s.p2*half*(e4+i4)+I*t
        dph = s.p1*I*(e2-i2)+2*s.p2*I*(e4-i4)+I
        z = ph.exp(); dz = dph*z; z2 = z*z; e = (-s.b*z2).exp(); q = s.c*z2*e; r = 1+q
        rz = s.c*e*z*(2-2*s.b*z2); rzz = s.c*e*(2-10*s.b*z2+4*s.b*s.b*z2*z2); g2 = 1+rz*rz
        for nm, f in (('r', r), ('g2', g2)):
            if f[0].contains(0): raise Fail(nm+' may vanish')
        Q = s.d-s.m*s.m*q*(2+q)/(r*r)+rzz/(2*g2*g2*r)-rz*rz/(4*g2*r*r)
        return dz, r, g2, Q
    @staticmethod
    def sqrt(f, u, ru):
        """square root of the series f on the branch that is ru = sqrt(u) at the point u; valid while Re(f/u) > 0"""
        v = f/u
        if not v[0].real > 0: raise Fail('root branch')
        return v.sqrt()*ru
    def wkb(s, S, br):
        dz, r, g2, Q = S; (ug, rg), (uq, rq) = br
        if Q[0].contains(0): raise Fail('Q may vanish')
        g = s.sqrt(g2, ug, rg); y0 = s.sqrt(Q, uq, rq); k = 1/(g*dz); D = lambda f: f.derivative()*k; h = -1/(2*y0)
        y1 = h*D(y0); y2 = h*(D(y1)+y1*y1); y3 = h*(D(y2)+2*y1*y2); y4 = h*(D(y3)+2*y1*y3+y2*y2); E = y0+y2+y4
        if E[0].contains(0): raise Fail('E may vanish')
        E1 = D(E); E2 = D(E1); L = E1/E; rho = E*E-E2/(2*E)+L*L*3/4-Q
        return dict(F=E*g*dz, G=rho/E*g*dz, y0=y0, E=E, g=g)

def certify(L):
    H = arb.pi()/2; out = dict(name=L.name); st = dict(g=None, y0=None); argQ = arb(0); argg = arb(0); argr = arb(0); K = arb(0); done = []; stats = dict(pieces=0, halvings=0)
    M = ORD+8
    def piece(a, b):
        """all enclosures on t in [a, b] (a, b rational multiples of pi/2)"""
        ta, tb = H*arb(a), H*arb(b); T = H*arb((a+b)/2); w = (H*arb((b-a)/2)); B = ball(ta, tb)
        Sm = L.surface(T, M); Sb = L.surface(B, M); u, v = point(Sm[2][0]), point(Sm[3][0]); br = [(u, u.sqrt()), (v, v.sqrt())]
        Wm, Wb = L.wkb(Sm, br), L.wkb(Sb, br); ends = []
        for t in (ta, tb):
            S = L.surface(t, 1); ends.append(dict(r=S[1][0], g2=S[2][0], Q=S[3][0], g=L.sqrt(S[2], *br[0])[0], y0=L.sqrt(S[3], *br[1])[0]))
        for nm, i in (('r', 1), ('g2', 2), ('Q', 3)):                       # enclosures are convex and miss 0: the principal argument of the ratio is the true change
            if Sb[i][0].contains(0): raise Fail(nm)
        da = [(ends[1][k]/ends[0][k]).log().imag for k in ('Q', 'g2', 'r')]
        def subs(m, W, shift=0):
            """enclosures on SUB sub-pieces of the function (or its first derivative) from midpoint and whole-piece series"""
            res = []; f = lambda S, j: S[j] if not shift else S[j+1]*(j+1)
            for i in range(SUB):
                lo, hi = w*(arb(2*i)/SUB-1), w*(arb(2*i+2)/SUB-1); mid = (lo+hi)/2; x = (hi-lo)/2*arb(0, 1)
                n = ORD-shift; c = [f(m, j) for j in range(n)]; acc = acb(0)                 # polynomial re-centred at mid, then |x| <= r
                q = c[:]
                for j in range(n):
                    for k in range(n-2, j-1, -1): q[k] = q[k]+mid*q[k+1]
                for k in range(n-1, -1, -1): acc = acc*x+q[k]
                res.append(acc+f(W, n)*(w**n*arb(0, 1)))
            return res
        Fv = [v.real for v in subs(Wm['F'], Wb['F'])]; sg = 1 if all(v > 0 for v in Fv) else -1 if all(v < 0 for v in Fv) else 0; dsg = None
        if sg == 0:
            if (b-a) > fmpq(1, 2**9): raise Fail('sign of h')                                 # make the piece holding the sign change short
            dv = [v.real for v in subs(Wm['F'], Wb['F'], 1)]; dsg = 1 if all(v > 0 for v in dv) else -1 if all(v < 0 for v in dv) else 0
            if dsg == 0: raise Fail("h and h' both undecided")
        Gv = subs(Wm['G'], Wb['G']); J = sum((abs(v)*(2*w/SUB) for v in Gv), arb(0)); 
        if J.rad() > arb('0.02')*J.mid()+arb('1e-9')*w: raise Fail('J too wide')
        I = arb(0)
        for j in range(0, ORD, 2): I += Wm['F'][j].real*2*w**(j+1)/(j+1)
        I += (Wb['F'][ORD]*(w**ORD*arb(0, 1))).real*2*w
        return dict(a=a, b=b, ends=ends, da=da, sg=sg, dsg=dsg, J=J, I=I, minE=Wb['E'][0].abs_lower())
    todo = [(fmpq(k, N0), fmpq(k+1, N0), 0) for k in range(N0-1, -1, -1)]
    while todo:
        a, b, dep = todo.pop()
        try: P = piece(a, b)
        except (Fail, ZeroDivisionError, ValueError) as e:
            if dep >= DEPTH: out.update(ok=False, why='%s near t = %.5f' % (e, float(H.mid())*float(a.p)/float(a.q))); return out
            mid = (a+b)/2; todo += [(mid, b, dep+1), (a, mid, dep+1)]; stats['halvings'] += 1; continue
        e0, e1 = P['ends']
        if a == 0:                                                                             # the crossing x+: all real there
            if not e0['Q'].real < 0: out.update(ok=False, why='Q(x+) not negative'); return out
            rg, iy = e0['g'].real, e0['y0'].imag
            if not ((rg > 0 or rg < 0) and (iy > 0 or iy < 0)): out.update(ok=False, why='branch at x+ undecided'); return out   # [v2]
            sgn_g = 1 if rg > 0 else -1; sgn_y = 1 if iy > 0 else -1
            br = [(point(e0['g2']), point(e0['g2']).sqrt()), (point(e0['Q']), point(e0['Q']).sqrt())]; W = L.wkb(L.surface(arb(0), M), br); R = (W['E'][0]/W['y0'][0]).real; out['R'] = R
            if not R > 0: out.update(ok=False, why='H6 fails or is undecided'); return out
        else:
            s = []
            for k in ('g', 'y0'):
                plus, minus = e0[k].overlaps(st[k]), (-e0[k]).overlaps(st[k])
                if plus == minus: raise RuntimeError('branch matching undecided')
                s.append(1 if plus else -1)
            sgn_g, sgn_y = s
        st = dict(g=sgn_g*e1['g'], y0=sgn_y*e1['y0']); f = sgn_g*sgn_y                         # E and F are odd in y0; F is odd in g; y2, y4 are even in g
        P['sg'] *= f; P['dsg'] = None if P['dsg'] is None else P['dsg']*f; P['I'] = P['I']*f; K += P['I']; argQ += P['da'][0]; argg += P['da'][1]; argr += P['da'][2]; done.append(P); stats['pieces'] += 1
    wind = [4*x/(2*arb.pi()) for x in (argQ, argg, argr)]; want = (2, 0, 0); out['wind'] = wind
    if not all(x.contains(k) and x.rad() < arb('0.1') for x, k in zip(wind, want)): out.update(ok=False, why='H1/H2: windings %s' % [x.str(5) for x in wind]); return out
    sg = [P['sg'] for P in done]; z = [i for i, x in enumerate(sg) if x == 0]                 # H4: -...-, a run with h' > 0, +...+
    if not z or z != list(range(z[0], z[-1]+1)) or z[0] == 0 or z[-1] == len(done)-1 or any(x != sg[0] for x in sg[:z[0]]) or any(x != -sg[0] for x in sg[z[-1]+1:]) or any(done[i]['dsg'] != -sg[0] for i in z):
        out.update(ok=False, why='H4 not proved: signs of h do not change exactly once'); return out
    s1 = -sg[0]; J2 = 2*sum((P['J'] for P in done[:z[-1]+1]), arb(0)); J1 = 2*sum((P['J'] for P in done[z[0]:]), arb(0)); J1, J2 = arb(J1.upper()), arb(J2.upper())
    fl = lambda q: H*arb(q); out['t1'] = ball(fl(done[z[0]]['a']), fl(done[z[-1]]['b']))
    out.update(J1=J1, J2=J2, minE=min(P['minE'] for P in done), stats=stats, sigma1=s1, S=2*s1*K)   # [v2] abs_lower() is an exact number, so min compares exactly
    if not (J1 < arb(3).log() and J2 < arb(3).log()): out.update(ok=False, why='H5 not proved: J1 <= %s, J2 <= %s' % (J1.str(6), J2.str(6))); return out
    B = -(1-(J1.exp()-1)/2).log()-(1-(J2.exp()-1)/2).log(); out['B'] = arb(B.upper()); out['ok'] = True
    S = out['S']; out['Theta'] = (S-out['B']).lower().union((S+out['B']).upper()); return out
A, Bp = ('-0.408', '0.472', '-0.072'), ('-0.672', '0.670', '-0.011')
CASES = [('0.5', '1', m, '0')+A for m in ('20', '40', '80', '160')]+[('1', '1', m, '0')+Bp for m in ('40', '80', '160')]+[('0.5', '1', '80', '152.8')+A, ('1', '1', '80', '216.1')+Bp]
def show(o, sec):
    print(o['name']); f = lambda x, n=12: x.str(n)
    if not o['ok']: print('   NOT CERTIFIED:', o['why'], '(%.1f s)' % sec); sys.stdout.flush(); return
    print('   CERTIFIED: H1-H6 hold.  windings of Q, g^2, r:', [f(x, 5) for x in o['wind']], ' |E| >=', f(o['minE'].lower(), 5), ' E/y0 at x+', f(o['R'], 10))
    print('   sign change of h in t in', f(o['t1'], 8), ' J1, J3 <=', f(o['J1'], 8), ' J2, J4 <=', f(o['J2'], 8))
    print('   S = I0+I2+I4 in', f(o['S'], 25), '  B <=', f(o['B'], 8)); print('   so Theta lies between', f((o['S']-o['B']).lower(), 10), 'and', f((o['S']+o['B']).upper(), 10), '  pieces', o['stats']['pieces'], '(%.1f s)' % sec); sys.stdout.flush()
if __name__ == '__main__':
    a = sys.argv[1:]; todo = [tuple(a)] if len(a) == 7 else CASES
    for q in todo: t = time.time(); o = certify(Loop(*q)); show(o, time.time()-t)
