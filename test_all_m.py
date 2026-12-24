"""test_all_m.py -- tests that try to break certify_all_m.py.  Needs python-flint, mpmath, certify_bound_v2.py, verify_bound_v3.py and certify_all_m_output.txt.
 1  the scaled formulas against the unscaled ones of certify_bound_v2.py, at random m and t
 2  the Taylor boxes of spread() on 1/(1-x), where they are nearly sharp; then boxes for a random range of m, at the midpoint of a random piece and on the whole piece, must contain the unscaled values at random m and t inside, both end values of m included
 3  m^5 J1 and m^5 J2 by ordinary quadrature at random real m, against the certified bounds
 4  true errors at random real m, against C/m^5
 5  planted mistakes: each changed copy of the script must fail test 1 or 2
 6  inputs that must be refused, one each for H1/H2, H4, H5 and Q(x+), and five settings outside the theorem
Tests 1, 2, 5 and 6 use interval arithmetic; tests 3 and 4 use ordinary floating-point numbers.  No such test can show a remainder term that is slightly too small,
for example a last coefficient taken at the middle of a range and not on the whole range.  Only reading the script can."""
import sys, os, re, math, random, types
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import certify_bound_v2 as v2
from flint import arb, acb, fmpq, ctx
SRC = open(os.path.join(HERE, 'certify_all_m.py')).read(); ERR = (v2.Fail, ZeroDivisionError, ValueError)
def load(src): M = types.ModuleType('all_m'); M.__file__ = 'all_m'; exec(compile(src, 'all_m', 'exec'), M.__dict__); return M
q = lambda f: (v2.point(f[0]), v2.point(f[0]).sqrt())
def direct(a, m, t, n=22):
    """E g dz/dt / m  and  (rho/E) g dz/dt  from the unscaled formulas"""
    c, b, *p = a; L = v2.Loop(c, b, m, '0', *p); S = L.surface(t, n); W = L.wkb(S, [q(S[2]), q(S[3])]); return W['F']/arb(v2.exact(m)), W['G']
def test1(M, rnd, n=80):
    for _ in range(n):
        a = M.LOOP[rnd.choice(('0.5', '1'))]; m = '%.2f' % rnd.uniform(8, 900); t = arb(fmpq(rnd.randint(1, 15707), 10000)); e = 1/v2.exact(m)**2
        if rnd.random() < 0.5: a = ('%.2f' % rnd.uniform(0.1, 3), '%.2f' % rnd.uniform(0.2, 3))+a[2:]                  # any other surface, away from beta = 1
        R = M.Range(*a, e, e); S = R.surface(t, 22); W = R.wkb(S, [q(S[2]), q(S[3])])
        for x, y in zip((W['F'], W['G']), direct(a, m, t)):
            if not any(all((x[k]-s*y[k]).abs_upper() <= arb('1e-20')*(1+abs(y[k])).abs_upper() for k in range(15)) for s in (1, -1)): return False       # the sign of the branch is free
    return True
def sharp(M):
    """spread() on f(x) = 1/(1-x) about x = 0, where every Taylor coefficient is 1 and the boxes are nearly sharp at the right end"""
    for n in (3, 6, 15, 21):
        for d in ('0.02', '0.1', '0.2'):
            d = arb(v2.exact(d)); B = M.spread([acb(1)]*n, [acb(0)]*n+[acb(((1+d)**(-n-1)).union((1-d)**(-n-1)))], d)
            if not all(B[k].contains(acb((1-x)**(-k-1))) for x in (d*999/1000, -d*999/1000, d/3) for k in range(n+1)): return False
    return True
def test2(M, rnd, n=40):
    """number of boxes tested, or 0 if one of them misses a value"""
    count = 0
    for _ in range(n):
        c = rnd.choice(('0.5', '1')); a = M.LOOP[c]; lo = rnd.uniform(20, 60) if c == '0.5' else rnd.uniform(40, 90); hi = lo*rnd.uniform(1.02, 1.5); lo, hi = '%.1f' % lo, '%.1f' % hi
        R = M.Range(*a, 1/v2.exact(hi)**2, 1/v2.exact(lo)**2); T = fmpq(rnd.randint(200, 15500), 10000); h = fmpq(1, rnd.choice((160, 300, 600, 1200)))
        try: S = R.surface(arb(T), 22); br = [q(S[2]), q(S[3])]; A = R.wkb(S, br); B = R.wkb(R.surface(arb(T-h).union(arb(T+h)), 22), br)
        except ERR: continue                                                                             # refused: the piece is too long for this range
        for j in range(6):
            m = (lo, hi)[j] if j < 2 else '%.3f' % rnd.uniform(float(lo), float(hi)); t = T+h*rnd.choice((-1, 1)) if j % 2 else T+h*fmpq(rnd.randint(-999, 999), 1000)
            for box, t1 in ((A, T), (B, t)):
                F, G = direct(a, m, arb(t1)); G = G*arb(v2.exact(m))**5; count += 1
                if not any(all((box['F'][k]).contains(s*F[k]) and (box['G'][k]/R.scale).contains(s*G[k]) for k in range(15)) for s in (1, -1)): return 0
    return count
def quadrature(a, m, N=6000):
    """m^5 J1 and m^5 J2 by the midpoint rule, with the sign change of h between two neighbouring points"""
    v = []; pg = py = None; c, b, *p = a; L = v2.Loop(c, b, m, '0', *p)
    for i in range(N):
        t = (i+0.5)*math.pi/(2*N); S = L.surface(arb(t), 7); x, y = v2.point(S[2][0]), v2.point(S[3][0]); g, w = x.sqrt(), y.sqrt()
        if pg is not None:
            if abs(complex(g)-complex(pg)) > abs(complex(g)+complex(pg)): g = -g
            if abs(complex(w)-complex(py)) > abs(complex(w)+complex(py)): w = -w
        pg, py = g, w; W = L.wkb(S, [(x, g), (y, w)]); v.append((float(W['F'][0].real), abs(complex(W['G'][0]))))
    k = next(i for i in range(1, N) if v[i][0]*v[i-1][0] < 0); d = math.pi/(2*N)*2*float(m)**5; return d*sum(x[1] for x in v[k:]), d*sum(x[1] for x in v[:k])
def certified():
    out = []; num = r'(\d\.\d+e[+-]?\d+)'
    for c, lo, hi, H1, H2, C in re.findall(r'c=(\S+) beta=1 delta=0 .*every real m from (\S+) to (\S+)\n   PROVED.*\n   m\^5 J1, m\^5 J3 <= '+num+r'   m\^5 J2, m\^5 J4 <= '+num+r'   error <= C/m\^5 with C = '+num, open(os.path.join(HERE, 'certify_all_m_output.txt')).read()):
        out.append((c, float(lo), float(hi), float(H1), float(H2), float(C)))
    return out
if __name__ == '__main__':
    rnd = random.Random(20261223); M = load(SRC); ok = True
    a = test1(M, rnd); print('1  scaled against unscaled formulas, 15 Taylor coefficients at 80 random points, half of them on random surfaces:', 'agree to 20 digits' if a else 'DIFFER'); ok &= a; sys.stdout.flush()
    a = sharp(M); print('2  Taylor boxes on 1/(1-x):', 'right' if a else 'WRONG'); ok &= a; a = test2(M, rnd); print('2  boxes for random ranges and pieces contain the unscaled values: %s' % ('yes, %d of %d' % (a, a) if a else 'NO')); ok &= a > 0; sys.stdout.flush()
    worst = 0; low = [9, 9]; n = 0; bounds = certified()
    for c, lo, hi, H1, H2, C in bounds:
        for m in ('%.4f' % rnd.uniform(lo, min(hi, 3*lo)), '%.4f' % (rnd.uniform(2, 60)*lo if hi == math.inf else rnd.uniform(lo, hi))):
            j1, j2 = quadrature(M.LOOP[c], m); n += 1; worst = max(worst, j1/H1, j2/H2); i = int(hi == math.inf and lo in (20, 40)); low[i] = min(low[i], j1/H1)
    a = 0 < worst <= 1; print('3  m^5 J1 and m^5 J2 at %d random real m: largest value/bound %.4f; for J1 never below %.3f with eight ranges, %.3f with one: %s' % (n, worst, low[0], low[1], a)); ok &= a; sys.stdout.flush()
    import verify_bound_v3 as vb
    for c, m in (('0.5', '23.71'), ('0.5', '61.3'), ('0.5', '333.3'), ('1', '43.19'), ('1', '97.7')):
        o = vb.Case(c, 1, m, 0, M.LOOP[c][2:]).run(); C = min(x[5] for x in bounds if x[0] == c and x[1] <= float(m) <= x[2]); e = float(o['error'])*float(m)**5; ok &= e <= C
        print('4  c=%s m=%s: true error %.4g, certified bound %.4g, ratio %.0f: %s' % (c, m, float(o['error']), C/float(m)**5, C/e, e <= C)); sys.stdout.flush()
    CHANGES = [('+b*b/4+', '-b*b/4+'), ('+eps*(p4*p4)', '+0*(p4*p4)'), ('2*(p1*p3)', '1*(p1*p3)'), ('/2-p1*b1+', '/2+p1*b1+'), ('(D(x)+2*(u*p3))', '(D(x)-2*(u*p3))'), ('p0+eps*(p2+eps*p4)', 'p0+eps*(p2+p4)'), ('b = eps*b1-2*p3 ', 'b = eps*b1+2*p3 '),
               ('rz*rz/(4*g2*r*r)', 'rz*rz/(2*g2*r*r)'), ('i = 1/(2*r0)', 'i = 1/r0'), ('arb(e1).sqrt()**5', 'arb(e1).sqrt()**4'), ('arb((e1-e0)/2)', 'arb((e1-e0)/4)'), ('(t0-s.mid).abs_upper()', '(t0-s.mid).abs_upper()/2'),
               ('comb(k+j, k)*x[j]', 'x[j]'), ('b[n]*(comb(n, k)*x[n-k])', '0*b[n]'), ('range(1, n-k)', 'range(1, n-k-1)')]
    caught = 0
    for x, y in CHANGES:
        assert SRC.count(x) == 1, (SRC.count(x), x)
        try: Z = load(SRC.replace(x, y)); r2 = random.Random(5); bad = not (test1(Z, r2, 6) and sharp(Z) and test2(Z, r2, 25))
        except Exception as z: bad = True
        caught += bad
        if not bad: print('   NOT CAUGHT:', x, '->', y)
    print('5  planted mistakes caught: %d of %d' % (caught, len(CHANGES))); ok &= caught == len(CHANGES)
    A, B = M.LOOP['0.5'], M.LOOP['1']
    for a, want in ((B+('20', '21'), 'H5'), (('0.5', '1', '-0.85', '0.30', '0.45', '80', '90'), 'H4'), (('0.5', '1', '-4', '0', '0', '20', '21'), 'Q(x+)'), (('0.5', '1', '0.3', '0.3', '0', '40', '50'), 'H1/H2')):
        C, text = M.prove(a)[:2]; good = C is None and ('NOT PROVED: '+want) in text; ok &= good; print('6  refused:' if good else '6  NOT REFUSED:', text.replace('\n  ', '')); sys.stdout.flush()
    bad = 0
    for a in (A+('0', '21'), A+('-20', '30'), A+('50', '40'), ('0', '1')+A[2:]+('40', '50'), ('0.5', '-1')+A[2:]+('40', '50')):
        try: M.prove(a); print('6  ACCEPTED:', a)
        except ValueError: bad += 1
    print('6  settings outside the theorem refused: %d of 5' % bad); ok &= bad == 5
    print('ALL TESTS PASSED' if ok else 'A TEST FAILED')
