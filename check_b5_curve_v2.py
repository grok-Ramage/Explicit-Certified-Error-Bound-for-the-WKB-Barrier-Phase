"""check_b5_curve_v2.py -- interval-arithmetic proof that the criterion for H6 holds on one surface.  Needs python-flint (Arb).
Surface: c = 3, beta = 3, m = 5, delta = 1.1638833865.   Curve: the straight line C from x0 to i*ystar found by the reviewer (SQ2, B5), where
x0 is the smallest positive zero of Q and i*ystar is a zero of g^2 on the imaginary axis.
PROVED BY THE RUN, up to the correctness of Arb, python-flint and this file: Q, g^2 and r have no zero on C between its ends, and
Re xi < min(0, K) on ALL of C, both ends included.  Here xi is the integral of E ds along C with Re xi = 0 on the real axis just right of x0,
and K = (I0+I2+I4)/2.
Method.  (1) x0 and ystar by bisection; Q > 0 on [0, x0).  (2) Winding numbers: the only zeros of Q, g^2, r in the rectangle |Re z| <= 0.5,
|Im z| <= 0.08 are +-x0.  So the integral of E ds along 0.5 -> 0.5+0.08i -> 0.08i -> midpoint of C gives K and Re xi at the midpoint.
(3) From the midpoint towards each end, C is cut into short pieces; the derivative of Re xi is enclosed on each whole piece.
(4) Next to an end, z = end + w e with 0 < w <= W.  There Q and g^2 are written as a power of (z - end) times a function without zeros, so
w^N * d(Re xi)/dw is a bounded function that can be enclosed on the whole interval 0 < w <= W at once.  It is positive, so Re xi falls towards the end.
VERSION 2 differs from check_b5_curve.py in the places marked [v2], all asked for by the independent review.  No formula changed."""
from flint import arb, acb, acb_series, fmpq, ctx
ctx.prec = 200
c, b, m, d = arb(3), arb(3), arb(5), arb(fmpq(11638833865, 10**10)); PM = arb(0, 1); ORD = 8
def hull(*zs):
    x, y = zs[0].real, zs[0].imag
    for z in zs[1:]: x, y = x.union(z.real), y.union(z.imag)
    return acb(x, y)
def mid(z): return acb(z.real.mid(), z.imag.mid())
def larger(x, y): return x if x >= y else y                       # [v2] used only on exact numbers, so the comparison is exact
def geometry(z0, n):
    """Taylor series in z - z0 of r, r', r'', g^2 (z0 may be a box)"""
    ctx.cap = n; z = acb_series([acb(z0), 1], n); z2 = z*z; e = (-b*z2).exp()
    r = 1+c*z2*e; rz = 2*c*z*(1-b*z2)*e; rzz = 2*c*(1-5*b*z2+2*b*b*z2*z2)*e; return r, rz, rzz, 1+rz*rz
def Qof(S):
    r, rz, rzz, g2 = S; return d-m*m*(1-1/(r*r))+rzz/(2*g2*g2*r)-rz*rz/(4*g2*r*r)
def root(f, u):
    """the square root of f that equals sqrt(u) at the number u; needs Re(f/u) > 0"""
    v = f/u; assert v[0].real > 0, 'root branch undecided'; return v.sqrt()*u.sqrt()
def Eg(S, Q, ug, uq):
    """series of E*g by the recursion of section 2"""
    g = root(S[3], ug); y0 = root(Q, uq); k = 1/g; h = -1/(2*y0); D = lambda f: f.derivative()*k
    y1 = h*D(y0); y2 = h*(D(y1)+y1*y1); y3 = h*(D(y2)+2*y1*y2); y4 = h*(D(y3)+2*y1*y3+y2*y2); return (y0+y2+y4)*g
def at(z, ug, uq):
    S = geometry(z, 1); return root(S[3], ug)[0], root(Qof(S), uq)[0]
def piece(za, zb, st):
    """E*g on the straight piece from za to zb: enclosure on the whole piece, integral, and the branch (g, y0) at zb"""
    h = (zb-za)/2; box = hull(za, zb); Sb = geometry(box, ORD+5); Qb = Qof(Sb)
    for nm, f in (('r', Sb[0]), ('g^2', Sb[3]), ('Q', Qb)): assert not f[0].contains(0), nm+' may vanish'
    Sm = geometry((za+zb)/2, ORD+5); Qm = Qof(Sm); ug, uq = mid(Sm[3][0]), mid(Qm[0]); Fm, Fb = Eg(Sm, Qm, ug, uq), Eg(Sb, Qb, ug, uq); s = []; assert min(Fm.prec, Fb.prec) > ORD   # no coefficient is read past its known order
    for new, old in zip(at(za, ug, uq), st):
        p, n = new.overlaps(old), (-new).overlaps(old); assert p != n, 'branch matching undecided'; s.append(1 if p else -1)
    sg = s[0]*s[1]; F, I, hk = acb(0), acb(0), acb(1)                 # E*g is odd in g and in y0
    for k in range(ORD):
        F += Fm[k]*hk*(PM if k else 1)
        if k % 2 == 0: I += Fm[k]*hk*h*2/(k+1)
        hk *= h
    F += Fb[ORD]*hk*PM; I += Fb[ORD]*hk*h*PM*2/(ORD+1); g1, y1 = at(zb, ug, uq); return sg*F, sg*I, (s[0]*g1, s[1]*y1)
def path(za, zb, st, n):
    tot = acb(0)
    for k in range(n): _, I, st = piece(za+(zb-za)*k/n, za+(zb-za)*(k+1)/n, st); tot += I
    return tot, st
# (1) the two ends
def bisect(f, lo, hi):
    lo, hi = arb(lo), arb(hi); up = bool(f(hi) > 0); assert (f(lo) < 0) if up else (f(lo) > 0 and f(hi) < 0)
    while True:
        x = ((lo+hi)/2).mid(); v = f(x)
        if v > 0: lo, hi = (lo, x) if up else (x, hi)
        elif v < 0: lo, hi = (x, hi) if up else (lo, x)
        else: return lo.union(hi)
Qr = lambda x: Qof(geometry(acb(x), 1))[0].real; g2i = lambda y: geometry(acb(0, y), 1)[3][0].real
x0 = bisect(Qr, '0.124', '0.125'); ys = bisect(g2i, '0.146', '0.147'); print('x0 =', x0.str(30), '  ystar =', ys.str(30))
lo = x0.lower(); n = 400; assert all(Qr((lo*k/n).union(lo*(k+1)/n)) > 0 for k in range(n-1)); H = acb((lo*(n-1)/n).union(x0.upper())); dQ = Qof(geometry(H, 2))[1].real; assert dQ < 0
print('Q > 0 on [0, x0) and x0 is a simple zero: True')
# (2) zeros in the rectangle, then K and Re xi at the midpoint of C
X, Y = arb('0.5'), arb('0.08'); cs = [acb(X, -Y), acb(X, Y), acb(-X, Y), acb(-X, -Y), acb(X, -Y)]; w = [arb(0)]*3; N = 1500
val = lambda z: (lambda S: (Qof(S)[0], S[3][0], S[0][0]))(geometry(z, 1))
for p, q in zip(cs, cs[1:]):
    for k in range(N):
        u, v = p+(q-p)*k/N, p+(q-p)*(k+1)/N; assert not any(f.contains(0) for f in val(hull(u, v))); w = [t+(B/A).log().imag for t, A, B in zip(w, val(u), val(v))]
w = [t/(2*arb.pi()) for t in w]; print('zeros of Q, g^2, r in the rectangle |Re z| <= 0.5, |Im z| <= 0.08:', [t.str(5) for t in w]); assert all(t.contains(k) and t.rad() < 0.1 for t, k in zip(w, (2, 0, 0)))
assert x0 > 0 and x0 < X and ys > 0 and ys/2 < Y, 'x0 or the midpoint of C is outside the rectangle'       # [v2]
A, B1, B2 = acb(X), acb(X, Y), acb(0, Y); zx, zg = acb(x0), acb(0, ys); e = zg-zx; M = (zx+zg)/2; SA = geometry(A, 1); QA = Qof(SA)[0].real; assert QA < 0
st = (SA[3][0].real.sqrt()+acb(0), acb(0, (-QA).sqrt())); i1, st = path(A, B1, st, 100); i2, st = path(B1, B2, st, 400); i3, stM = path(B2, M, st, 200)
K = (i1+i2).real; xiM = (i1+i2+i3).real; level = K.lower() if K < 0 else arb(0); assert K < 0; print('K = (I0+I2+I4)/2 =', K.str(12), '  Re xi at the midpoint of C =', xiM.str(12))
# (3) from the midpoint to within W of each end: z = end + w*dirn, w falling from 1/2 to W
def sweep(end, dirn, W, ratio):
    ratio = arb(ratio); w = arb('0.5'); st = stM; U = xiM.upper(); top = U; mono = arb('0.5'); n = 0
    while w > W:
        w1 = (w/ratio).mid(); F, _, st = piece(end+dirn*w, end+dirn*w1, st); D = (F*dirn).real; dw = w-w1; n += 1    # D encloses d(Re xi)/dw on the whole piece
        if not D > 0: top = larger(top, (U+(-D).upper()*dw).upper()); mono = w1
        U = (U-D.lower()*dw).upper(); top = larger(top, U); w = w1
    return dict(pieces=n, top=top, mono=mono, w=w, st=st)
# (4) next to an end: y_k = zeta^(a_k) * Y_k(zeta), zeta = z - end
def end_cover(kind, end, dirn, W, st):
    Z = hull(acb(0), dirn*W); box = end+Z; L = 6; ctx.cap = L+1; r, rz, rzz, g2 = geometry(box, L+1); shift = lambda f: acb_series([f[k+1] for k in range(L)], L)
    # if f(end) = 0, the k-th Taylor coefficient of f/zeta lies in the box of the (k+1)-st coefficient of f (integral mean value, convex box)
    if kind == 'zero of Q': al, ga = fmpq(1, 2), fmpq(0); Y = shift(Qof((r, rz, rzz, g2))); G = acb_series([g2[k] for k in range(L)], L)
    else:
        al, ga = fmpq(-1), fmpq(1, 2); G = shift(g2); cut = lambda f: acb_series([f[k] for k in range(L)], L); r, rz, rzz = cut(r), cut(rz), cut(rzz); ctx.cap = L; z = acb_series([Z, 1], L)
        Y = z*z*(d-m*m*(1-1/(r*r)))+rzz/(2*G*G*r)-z*rz*rz/(4*G*r*r)       # zeta^2 Q, with g^2 = zeta G
    ctx.cap = L; z = acb_series([Z, 1], L); Y0 = root(Y, mid(Y[0])); G0 = root(G, mid(G[0])); ka = 1+ga; h = -1/(2*Y0); A = lambda q: arb(q)
    D = lambda f, a: (A(a)*f+z*f.derivative())/G0                                            # d/ds of zeta^a f is zeta^(a-ka) D(f, a)
    Y1 = h*D(Y0, al); Y2 = h*(D(Y1, -ka)+Y1*Y1); Y3 = h*(D(Y2, -2*ka-al)+2*Y1*Y2); Y4 = h*(D(Y3, -3*ka-2*al)+2*Y1*Y3+Y2*Y2)
    p = int((4*ka+4*al).p)//int((4*ka+4*al).q); assert p % 2 == 0; NN = 4*ka+3*al-ga; v = arb(0).union(W); assert Y4.prec >= 1
    phi = lambda t: G0[0]*(t**p*Y0[0]+t**(p//2)*Y2[0]+Y4[0]); unit = (dirn.log()*arb(1-NN)).exp()    # E g dz/dw = w^(-NN) * phi(w dirn) * unit, up to one overall sign
    whole = (phi(dirn*v)*unit).real; S = geometry(end+dirn*W, 5); Q = Qof(S); ug, uq = mid(S[3][0]), mid(Q[0]); f = Eg(S, Q, ug, uq)[0]
    for new, old in zip(at(end+dirn*W, ug, uq), st): f = f if new.overlaps(old) else -f; assert new.overlaps(old) != (-new).overlaps(old)
    direct = ((f*dirn).real)*(W.log()*arb(NN)).exp(); there = (phi(dirn*W)*unit).real; assert there.overlaps(direct) != (-there).overlaps(direct)
    return whole if there.overlaps(direct) else -whole, direct, NN
ok = True; tops = []
for name, kind, end, dirn, W, ratio in (('x0', 'zero of Q', zx, e, '1e-4', '1.01'), ('i*ystar', 'zero of g^2', zg, -e, '1e-6', '1.004')):
    s = sweep(end, dirn, arb(W), ratio); cover, direct, NN = end_cover(kind, end, dirn, s['w'], s['st']); good = bool(s['top'] < level) and bool(cover > 0); ok &= good; tops.append(s['top'])
    print('towards %-8s %5d pieces from w = 0.5 to w = %s: Re xi <= %s, and Re xi falls steadily for w < %s' % (name+':', s['pieces'], s['w'].str(5), s['top'].str(9), s['mono'].str(4)))
    print('   last stretch 0 < w <= %s:  w^(%s) d(Re xi)/dw lies in %s on all of it (direct value at its start: %s)  positive: %s' % (s['w'].str(5), NN, cover.str(5), direct.str(7), bool(cover > 0)))
print('RESULT:', 'Re xi <= %s < K = %s on the whole curve C, ends included.  The criterion holds on this surface.' % (larger(*tops).str(9), K.str(7)) if ok else 'NOT PROVED')
