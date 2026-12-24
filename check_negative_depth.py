"""check_negative_depth.py -- the bound at negative depth delta, in 12 settings.  Needs mpmath and verify_bound_v3.py (which must lie in the same folder).
The theorem holds for every real delta, with the branch y0(x+) = i sqrt|Q(x+)|.  verify_bound_v3.py uses that branch.
For delta > -c the wave tunnels through the barrier (I0 > 0), at delta = -c the two zeros of Q meet (I0 = 0), and for delta < -c the wave passes above the barrier (I0 < 0).
Ordinary high-precision arithmetic, not a certificate.  The last three settings are from Part E of the second review, which also ran delta = -0.5, -1 and -10 at c = 0.5, m = 80."""
import sys, os
from multiprocessing import Pool
import mpmath as mp
import verify_bound_v3 as vb
A, B, C = vb.A, vb.Bp, ('-0.35', '0.45', '-0.05')
SET = [('0.5', 80, '-0.5', A), ('0.5', 80, '-1', A), ('0.5', 80, '-10', A), ('0.5', 80, '-60', A), ('0.5', 80, '-160', A), ('0.5', 40, '-20', A), ('1', 80, '-1', B), ('1', 80, '-100', B), ('1', 80, '-250', B),
       ('0.5', 80, '-50', A), ('0.5', 40, '-3', A), ('0.3', 40, '-5', C)]
def one(q):
    c, m, d, p = q; o = vb.Case(c, 1, m, d, p).run(); f = lambda x, n: mp.nstr(x, n)
    ok = o['status'] == 'HOLDS' and all(o['H%d' % k] for k in range(1, 7)) and o['sigma'] == [1, -1, 1, -1]
    return ok, o['B']/o['error'], 'c=%s m=%s delta=%s: H1-H6 %s  I0 %s  I0+I2+I4 %s  Theta %s  true error %s  bound %s  ratio %s  %s' % (
        c, m, d, 'hold' if all(o['H%d' % k] for k in range(1, 7)) else 'FAIL', f(mp.chop(o['I0'], mp.mpf(10)**-12), 9), f(o['S'], 12), f(o['Theta'], 12), f(o['error'], 6), f(o['B'], 6), f(o['B']/o['error'], 4), o['status'])
if __name__ == '__main__':
    with Pool(min(os.cpu_count() or 1, len(SET))) as P: R = []; [(R.append(r), print(r[2]), sys.stdout.flush()) for r in P.imap(one, SET, 1)]
    print('the bound holds in %d of %d settings; bound/true error from %s to %s' % (sum(r[0] for r in R), len(R), mp.nstr(min(r[1] for r in R), 4), mp.nstr(max(r[1] for r in R), 4)))
