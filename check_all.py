"""check_all.py -- run every check of the barrier-phase bound with one command.
   python check_all.py              fingerprints, then all checks on all processor cores
   python check_all.py --files      fingerprints only (a second or two)
   python check_all.py --list       the names of all checks
   python check_all.py --only TEXT  fingerprints, then only the checks whose name contains TEXT, for example --only "true error"
Needs Python 3 with python-flint 0.9.0 and mpmath, and the folder review/ beside this file.  Every script is run again from the start and its output is compared with the stored
output; only the printed run times may differ.  The last line is ALL CHECKS PASSED or the number of failures."""
import sys, os, re, time, hashlib, subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
HERE = os.path.dirname(os.path.abspath(__file__))
read = lambda n: open(os.path.join(HERE, n), encoding='utf-8').read()
mask = lambda s: '\n'.join(re.sub(r'\(\d+(\.\d+)? s\)', '( s)', l).rstrip() for l in s.strip().splitlines())      # drop the run times
def blocks(name, start='c='):
    """the stored output, cut before every line that begins a new case"""
    out = []
    for l in read(name).strip().splitlines():
        if l.startswith(start): out.append([])
        out[-1].append(l)
    return ['\n'.join(b) for b in out]
A, B = ['-0.408', '0.472', '-0.072'], ['-0.672', '0.670', '-0.011']
NINE = [['0.5', '1', m, '0']+A for m in ('20', '40', '80', '160')]+[['1', '1', m, '0']+B for m in ('40', '80', '160')]+[['0.5', '1', '80', '152.8']+A, ['1', '1', '80', '216.1']+B]
def jobs():
    cert, ver = blocks('certify_output_v2.txt'), blocks('verify_output_v3.txt')
    name = lambda a: 'c=%s m=%s delta=%s' % (a[0], a[2], a[3])
    J = [('certificate, '+name(a), ['certify_bound_v2.py']+a, cert[i]) for i, a in enumerate(NINE)]
    order = [0, 1, 2, 3, 5, 6, 7, 4, 8]                                          # place of each of the nine cases in verify_output_v3.txt
    J += [('true error, '+name(a), ['verify_bound_v3.py']+a, ver[order[i]]) for i, a in enumerate(NINE)]
    J += [('H6 criterion on one surface', ['check_b5_curve_v2.py'], read('check_b5_output.txt')),
          ('inputs that must be refused', ['refusal_tests_v2.py'], read('refusal_tests_v2_output.txt')),
          ("reviewer's program on the nine cases", ['check_second_program.py'], read('check_second_output.txt')),
          ('one bound for every m', ['certify_all_m.py'], read('certify_all_m_output.txt')),
          ('tests of the script for every m', ['test_all_m.py'], read('test_all_m_output.txt')),
          ('the bound at negative depth', ['check_negative_depth.py'], read('check_negative_depth_output.txt')),
          ('the 377 search settings', ['recheck_search.py'], read('recheck_search_output.txt'))]
    slow = ('the 377', 'inputs', 'tests of', 'the bound at', 'one bound', 'certificate, c=0.5 m=20', 'true error, c=1 m=160', 'true error, c=0.5 m=160', 'certificate, c=1 m=40', 'H6')
    return sorted(J, key=lambda j: next((k for k, s in enumerate(slow) if j[0].startswith(s)), 99))       # longest first
def run(job):
    name, cmd, want = job; t = time.time(); env = {k: v for k, v in os.environ.items() if k != 'PYTHONSAFEPATH'}
    r = subprocess.run([sys.executable]+cmd, cwd=HERE, capture_output=True, text=True, env=env)
    return name, r.returncode == 0 and mask(r.stdout) == mask(want), time.time()-t, r
def fingerprints():
    bad = n = 0
    for l in read('MANIFEST.sha256').splitlines():
        h, f = l.split(None, 1); f = f.lstrip('*'); p = os.path.join(HERE, f); n += 1
        got = hashlib.sha256(open(p, 'rb').read()).hexdigest() if os.path.isfile(p) else None
        if got != h: bad += 1; print('FAIL  fingerprint of %s: %s' % (f, 'file missing' if got is None else 'file has changed'))
    print('%s  fingerprints: %d of %d files unchanged' % ('PASS' if not bad else 'FAIL', n-bad, n)); sys.stdout.flush(); return bad
if __name__ == '__main__':
    t0 = time.time(); a = sys.argv[1:]; J = jobs(); total = len(J)
    if not (a in ([], ['--files'], ['--list']) or len(a) == 2 and a[0] == '--only'): sys.exit(__doc__)
    if a == ['--list']: print('\n'.join(j[0] for j in J)); sys.exit()
    if len(a) == 2:
        J = [j for j in J if a[1] in j[0]]
        if not J: sys.exit('no check has %r in its name; see --list' % a[1])
    bad = fingerprints()
    if a != ['--files']:
        cores = os.cpu_count() or 1; work = 0
        with ThreadPoolExecutor(cores) as ex:
            for f in as_completed([ex.submit(run, j) for j in J]):
                name, ok, sec, r = f.result(); bad += not ok; work += sec
                print('%s  %-46s %4.0f s' % ('PASS' if ok else 'FAIL', name, sec)); sys.stdout.flush()
                if not ok: print('      got:\n'+(r.stdout[-1500:] or r.stderr[-1500:]))
        print('%d checks on %d cores in %.1f minutes (%.1f minutes of computing)' % (len(J), cores, (time.time()-t0)/60, work/60))
    print('%d FAILED' % bad if bad else 'FILES UNCHANGED (no check was run)' if a == ['--files'] else 'ALL CHECKS PASSED' if len(J) == total else '%d OF %d CHECKS RUN, NONE FAILED' % (len(J), total)); sys.exit(bool(bad))
