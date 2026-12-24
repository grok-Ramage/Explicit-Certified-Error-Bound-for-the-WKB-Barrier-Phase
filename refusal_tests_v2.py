"""refusal_tests_v2.py -- inputs and loops that certify_bound_v2.py must refuse.  Needs python-flint and certify_bound_v2.py beside this file."""
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import certify_bound_v2 as cb
A = ('-0.408', '0.472', '-0.072')
TESTS = [
 ('outside the stated range', [('0.5', '1', '80', '-10')+A, ('0.5', '1', '-80', '0')+A, ('0.5', '1', '0', '0')+A, ('-0.5', '1', '80', '0')+A, ('0.5', '0', '80', '0')+A]),
 ('not plain decimal numbers', [('0.5', '+-1', '80', '0')+A, ('0.5', '1', '80', '1e-2')+A, ('0.5', '1', '80', '')+A, ('0.5', '1', '0x10', '0')+A]),
 ('only H4 fails: h changes sign 12 times (plain floating-point arithmetic finds nothing else wrong)',
  [('0.5', '1', '160', '0', '-0.815', '0.279', '0.32'), ('0.5', '1', '160', '0', '-0.982', '0.032', '0.182'), ('0.5', '1', '160', '0', '-0.848', '0.275', '0.308'), ('0.5', '1', '160', '0', '-0.892', '0.212', '0.315')]),
 ('H3 fails: a circle through a zero of E', [('0.5', '1', '80', '0', '-2.055237791044942159234', '0', '0')])]
bad = 0
for title, cases in TESTS:
    print(title); sys.stdout.flush()
    for a in cases:
        t = time.time()
        try: o = cb.certify(cb.Loop(*a)); ans = 'CERTIFIED' if o['ok'] else 'refused: '+o['why']
        except ValueError as e: ans = 'refused: %s' % e
        bad += ans == 'CERTIFIED'; print('   %-62s %s (%.1f s)' % (' '.join(x or "''" for x in a), ans, time.time()-t)); sys.stdout.flush()
print('wrongly certified:', bad)
