"""recheck_search.py -- recompute the true error of every setting of the search for a counterexample, and try other loops for one case.  Needs python-flint, and certify_bound_v2.py in the same folder.
   python recheck_search.py          about 6 minutes on two processor cores
Why: the reviewer's search used 512 points on the loop for I0+I2+I4, and for some loops that is too few.  Here the number of points is doubled until the sum settles.
Settings: the 310 random ones and the 7 end points of review/SQ1_part_c_output.txt, and the 60 near delta = 0 of part_c_recheck.csv.  The parameters of the 310 are stored with 6 decimals.
Method: I0+I2+I4 by the trapezoidal rule on a quarter of the loop; Theta = -ln|tan arg(alpha conj(beta))| from the even and odd solutions, by Taylor series along the segment from 0 to p1; J_j by Gauss quadrature.
Every line also tests H1-H6 at the sample points: winding numbers 2, 0, 0 of Q, g^2, r; |E/y0| away from 0; one sign change of h in the quarter; J_j < ln 3; E/y0 > 0 at x+.
Ordinary arithmetic with 70 digits or more, not a certificate: the solutions are computed again with more digits until two runs agree."""
import sys, os, re, csv, math
from decimal import Decimal
from multiprocessing import Pool
from flint import arb, acb, acb_poly, acb_series, ctx
import certify_bound_v2 as cb
HERE = os.path.dirname(os.path.abspath(__file__)); BITS, N0, NMAX = 235, 512, 16384
LOOPS = [('-0.408', '0.472', '-0.072'), ('-0.40', '0.45', '-0.07'), ('-0.45', '0.47', '-0.06'), ('-0.35', '0.45', '-0.08'), ('-0.42', '0.50', '-0.05')]   # the first is the loop of the paper
fl = float
def pt(x): return acb(x.real.mid(), x.imag.mid())
class Setting:
    def __init__(s, c, b, m, d, p):
        s.L = object.__new__(cb.Loop); s.L.edit = None; s.q = [cb.exact(x) for x in (c, b, m, d, *p)]; s.digits(BITS)   # built without the range check of the class, so that every real delta is allowed
    def digits(s, bits):
        ctx.prec = bits; s.L.c, s.L.b, s.L.m, s.L.d, s.L.p0, s.L.p1, s.L.p2 = [arb(x) for x in s.q]
    def at(s, t, near=None):
        """Taylor data in t at one point of the loop; near = a neighbouring point whose roots are known"""
        S = s.L.surface(arb(t), 9); g2, Q = pt(S[2][0]), pt(S[3][0])
        if near is None:
            assert fl(Q.real) < 0; br = ((g2, g2.sqrt()), (Q, acb(0, 1)*(-Q).sqrt()))                    # g > 0 and y0 = i sqrt|Q| at x+
        else:
            br = tuple((u, r*(u/v).sqrt()) for u, (v, r) in zip((g2, Q), near['br'])); assert all(fl((u/v).real) > 0 for u, (v, r) in zip((g2, Q), near['br']))
        o = s.L.wkb(S, br); o['br'] = tuple((pt(u), pt(r)) for u, r in br); o['dz'] = S[0]; o['turn'] = (Q, g2, pt(S[1][0])); return o
    def grid(s, n):
        """h, F = E ds/dt and |rho/E| |ds/dt| at t = 2 pi k/n, 0 <= k <= n/4"""
        out, o = [], None
        for k in range(n//4+1): o = s.at(arb.pi()*2*k/n, o); out.append(o)
        return out
    def run(s):
        S, n = {}, N0
        while True:
            G = s.grid(n); f = [o['F'][0].real.mid() for o in G]; S[n] = (sum(f[1:-1], arb(0))+(f[0]+f[-1])/2)*2*arb.pi()*2/n
            if n > N0 and abs(fl(S[n]-S[n//2])) < 1e-4*max(abs(fl(S[n]))*1e-13, 1e-19) or n >= NMAX: break
            n *= 2
        S = {k: v.mid() for k, v in S.items()}; settled = abs(fl(S[n]-S[n//2])); turns = tuple(round(4*sum(fl((q['turn'][i]/o['turn'][i]).arg()) for o, q in zip(G, G[1:]))/(2*math.pi), 6)+0. for i in range(3))   # winding numbers of Q, g^2, r
        ch = [k for k in range(len(f)-1) if fl(f[k])*fl(f[k+1]) < 0]; k = ch[0]; a, b = [arb.pi()*2*j/n for j in (k, k+1)]; o = G[k]; t = a+(b-a)*(f[k]/(f[k]-f[k+1]))
        for _ in range(8):                                                                                 # Newton for the zero of h
            t = t.mid(); o = s.at(t, G[k]); h = o['F'][0].real; dh = o['F'][1].real; t = t-h/dh
        t1 = t.mid(); w = 2*math.pi/n
        def J(lo, hi):                                                                                     # integral of |rho/E| |ds| over a piece of the quarter: Gauss, 24 pieces of 8 points
            X = (0.1834346424956498, 0.525532409916329, 0.7966664774136267, 0.9602898564975363); W = (0.362683783378362, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763); T = 0.
            for i in range(24):
                u, v = lo+(hi-lo)*i/24, lo+(hi-lo)*(i+1)/24
                for x, y in zip(X, W):
                    for q in (x, -x): z = (u+v)/2+(v-u)/2*q; T += y*(v-u)/2*fl(abs(s.at(arb(z), G[min(int(round(z/w)), len(G)-1)])['G'][0]))
            return T
        J1, J2 = 2*J(fl(t1), math.pi/2), 2*J(0., fl(t1)); fb = lambda x: -math.log(1-(math.exp(x)-1)/2) if x < math.log(3) else float('inf')
        bits, last = BITS, None                                                                            # more digits until Theta settles
        while True:
            s.digits(bits); th, w0 = s.theta(t1, s.at(t1, G[k]), bits)
            if last is not None and abs(fl(th-last)) < 1e-5*abs(fl(th-S[n])) and w0 < 1e-20: break
            assert bits < 6000, 'Theta does not settle'
            last = th; bits = bits*3//2
        return dict(bits=bits, n=n, S=S, turns=turns, low=min(fl(abs(o['E'][0]/o['y0'][0])) for o in G), settled=settled, changes=len(ch), H6=fl((G[0]['E'][0]/G[0]['y0'][0]).real), Theta=th, W=w0, J=(J1, J2), B=fb(J1)+fb(J2), err=abs(fl(th-S[n])), err512=abs(fl(th-S[N0])))
    def theta(s, t1, P, bits):
        """Theta from the even and the odd solution at p1.  Along the segment from 0 to p1 the system  v_z = g w,  w_z = g Q v  (w = dv/ds) is solved by Taylor series, one solution matrix for each step."""
        L = s.L; N = bits//2; end = pt((L.p0+L.p1*(2*t1).cos()+L.p2*(4*t1).cos()+acb(0, 1)*t1).exp()); z = acb(0); root = acb(1); U = [[acb(1), acb(0)], [acb(0), acb(1)]]
        while True:
            ctx.cap = N; Z = acb_series([z, 1], N); z2 = Z*Z; e = (-L.b*z2).exp(); q = L.c*z2*e; r = 1+q; rz = L.c*e*Z*(2-2*L.b*z2); rzz = L.c*e*(2-10*L.b*z2+4*L.b*L.b*z2*z2); g2 = 1+rz*rz
            Q = L.d-L.m*L.m*q*(2+q)/(r*r)+rzz/(2*g2*g2*r)-rz*rz/(4*g2*r*r); g = g2.sqrt(); g = -g if fl((g[0]/root).real) < 0 else g; f = g*Q
            Y = solution_matrix(*[acb_series([pt(x[i]) for i in range(N)], N) for x in (g, f)], N)
            h = min(math.exp(fl((arb(2)**(24-bits)/(abs(y[k])+arb(10)**-3000)).log()/k)) for row in Y for y in row for k in range(N-8, N)); left = end-z; last = h >= fl(abs(left)); dz = pt(left if last else left*(h/abs(left)).mid())
            M = [[acb_poly(y)(dz) for y in row] for row in Y]; U = [[pt(M[i][0]*U[0][j]+M[i][1]*U[1][j]) for j in (0, 1)] for i in (0, 1)]; root = pt(acb_poly([g[i] for i in range(N)])(dz)); z = pt(z+dz)
            if last: break
        ctx.cap = 9; g1 = pt(P['g'][0]); assert abs(fl(abs(g1/root-1))) < 1e-9                              # the same g as on the loop
        E = pt(P['E'][0]); dE = pt((P['E'].derivative()/(P['g']*P['dz']))[0]); w = 1/E.sqrt(); dw = w*(E-dE/(2*E)); (e0, o0), (e1, o1) = U
        W = e0*o1-e1*o0; al, be = (w*o1-dw*o0)/W, (e0*dw-e1*w)/W; x = al*be.conjugate(); return (-(abs(x.imag/x.real)).log()).mid(), fl(abs(W-1))
def solution_matrix(a, b, N):
    """Taylor coefficients below order N of the matrix Y with Y(0) = 1 whose columns solve  v_z = a w,  w_z = b v.  Newton's method, which doubles the number of right coefficients; det Y = 1."""
    Y = [[[acb(1)], [acb(0)]], [[acb(0)], [acb(1)]]]; n = 1
    while n < N:
        old, n = n, min(2*n, N); ctx.cap = n; y = [[acb_series(e, n) for e in row] for row in Y]
        R = [[y[i][j].derivative()-(a*y[1][j] if i == 0 else b*y[0][j]) for j in (0, 1)] for i in (0, 1)]; R = [[acb_series([acb(0)]*(old-1)+[pt(e[k]) for k in range(old-1, n-1)], n-1) for e in row] for row in R]
        D = [[(y[1][1]*R[0][j]-y[0][1]*R[1][j]).integral() for j in (0, 1)], [(y[0][0]*R[1][j]-y[1][0]*R[0][j]).integral() for j in (0, 1)]]
        Y = [[[pt(e[k]) for k in range(n)] for e in (y[i][j]-(y[i][0]*D[0][j]+y[i][1]*D[1][j]) for j in (0, 1))] for i in (0, 1)]
    return Y
def job(a):
    kind, name, q, err, bound = a
    try: o = Setting(*q[:4], q[4:]).run(); o['S'] = {k: fl(v) for k, v in o['S'].items()}; o['Theta'] = fl(o['Theta'])
    except Exception as e: return a, None, repr(e)
    return a, o, ''
def settings():
    T = open(os.path.join(HERE, 'review', 'SQ1_part_c_output.txt'), encoding='utf-8').read(); out = []; seen = set()
    for nm, er, bd, ps in re.findall(r'^  ([^\n]*?): HOLDS \| B/err=\S+ \| err=(\S+) \| B=(\S+) \|[^\n]*\n    params=\(([^)]*)\)', T, re.M):
        k = re.search(r'\(try (\d+)\)', nm)
        if k and k.group(1) not in seen: seen.add(k.group(1)); out.append(('random', 'try '+k.group(1), re.findall(r'=(-?[\d.e+-]+)', ps), float(er), float(bd)))
    for r in csv.DictReader(open(os.path.join(HERE, 'part_c_recheck.csv'), encoding='utf-8')):
        q = [format(Decimal(r[k]), 'f') for k in ('c', 'beta', 'm', 'delta', 'p0', 'p1', 'p2')]
        if r['source'].startswith('Opt'): out.append(('end point', r['source'], q, float(r['Grok_error']), float(r['bound'])))
        elif 'near delta' in r['source']: out.append(('near 0', r['source'], q, float(r['true_error']), float(r['bound'])))
    return out
if __name__ == '__main__':
    good = lambda o: o['turns'] == (2, 0, 0) and o['low'] > .5 and o['changes'] == 1 and o['H6'] > 0 and max(o['J']) < math.log(3) and o['err'] < o['B'] and o['settled'] < 1e-3*o['err']
    A = settings(); bad = []; low = {}; n = {}; out = 0; e0 = 9.
    with Pool(os.cpu_count() or 1) as P:
        for a, o, why in P.imap(job, A, 1):
            kind, name, q, err, bound = a; n[kind] = n.get(kind, 0)+1
            if o is None: print('%-9s %-32s NOT COMPUTED %s' % (kind, name, why)); out += 1; continue
            ok = good(o); e0 = min(e0, o['low']); out += not ok; rat = o['B']/o['err']; low[kind] = min(low.get(kind, 1e99), rat)
            off = abs(err/o['err']-1) > .01; bad += [(name, err, o['err512'], o['err'], o['B'])] if off else []
            print('%-9s %-32s stored error %.6e  with 512 points %.6e  settled (%d points) %.6e  bound %.6e  ratio %.6g  %s%s' % (kind, name, err, o['err512'], o['n'], o['err'], o['B'], rat, 'ok' if ok else 'CHECK', '  <-- STORED ERROR OFF BY MORE THAN 1%' if off else '')); sys.stdout.flush()
    print('\nsettings: %s;  failing a test or not computed: %d;  smallest ratio of bound to true error: %s' % (n, out, {k: '%.5g' % v for k, v in low.items()}))
    print('smallest |E/y0| at a sample point: %.4f' % e0)
    print('stored errors off by more than 1%%: %d' % len(bad))
    for b in sorted(bad, key=lambda b: -b[1]/b[3]): print('  %-10s stored %.4e  recomputed with 512 points %.4e  settled %.4e  bound %.4e' % b)
    print('\nother loops for c = 0.5, beta = 1, m = 20, delta = 0'); first = None
    for p in LOOPS:
        o = Setting('0.5', '1', '20', '0', p).run(); s, th = o['S'][o['n']], o['Theta']; first = first or (s, th); ok = good(o)
        print('  (%s, %s, %s)  I0+I2+I4 %.12f  changed by %.1e   Theta %.12f  changed by %+.2e   true error %.6e  bound %.6f  %s' % (*p, fl(s), abs(fl(s-first[0])), fl(th), fl(th-first[1]), o['err'], o['B'], 'ok' if ok else 'CHECK'))
