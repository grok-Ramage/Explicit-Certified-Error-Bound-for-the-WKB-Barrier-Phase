"""check_second_program.py -- run the reviewer's own interval program (review/SQ2_certify.py, unchanged) on the nine cases and compare it with
certify_output_v2.txt.  For each case it prints the reviewer's range for S = I0+I2+I4 and its bound B, and tests that the two ranges for S overlap.
The settings are the reviewer's for its case B1; only its tolerance for J is coarser for m = 20 and 40."""
import sys, os, re, io, contextlib
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, 'review'))
import SQ2_certify as second
from flint import arb
A, B = ('-0.408', '0.472', '-0.072'), ('-0.672', '0.670', '-0.011')
NINE = [('0.5', m, '0', A) for m in ('20', '40', '80', '160')]+[('1', m, '0', B) for m in ('40', '80', '160')]+[('0.5', '80', '152.8', A), ('1', '80', '216.1', B)]
ours = re.findall(r'S = I0\+I2\+I4 in \[(\S+) \+/- (\S+)\]\s+B <= \[(\S+)', open(os.path.join(HERE, 'certify_output_v2.txt')).read()); good = 0
for (c, m, d, L), (S, rad, bound) in zip(NINE, ours):
    with contextlib.redirect_stdout(io.StringIO()):
        R = second.certify_case('x', dict(c=c, beta='1', m=m, delta=d, p0=L[0], p1=L[1], p2=L[2]), init_pieces=256, taylor_n=6, rho_n=4, dps=50, j_tol='1e-5' if float(m) < 80 else '1e-7')
    ok = bool(R['passed']) and bool(R['I_sum'].overlaps(arb(S, rad))); good += ok
    print('c=%s m=%s delta=%s: %s  S in %s  overlaps ours: %s  B <= %s (ours %s)' % (c, m, d, 'CERTIFIED' if R['passed'] else 'NOT CERTIFIED', R['I_sum'].str(12), ok, R['B_upper'].str(7, radius=False), bound)); sys.stdout.flush()
print('both programs certify %d of %d cases, with overlapping ranges' % (good, len(NINE)))
