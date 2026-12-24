"""SQ2_part_c_attacks.py -- Adversarial falsification tests against certify_bound.py (Part C2)."""
import sys, time
sys.path.insert(0, '/workspace/SQ2_review/SQ2_part_cd_input')
import certify_bound as cb
from flint import arb, ctx

def run_case(label, args):
    t0 = time.time()
    try:
        o = cb.certify(cb.Loop(*args))
        dt = time.time() - t0
        if o['ok']:
            print(f"[{label}] CERTIFIED ({dt:.2f}s): S={o['S'].str(12)} B<={o['B'].str(6)} Theta={o['Theta'].str(10)} R={o['R'].str(8)} pieces={o['stats']['pieces']}")
        else:
            print(f"[{label}] REFUSED ({dt:.2f}s): {o['why']}")
    except Exception as e:
        dt = time.time() - t0
        print(f"[{label}] EXCEPTION ({dt:.2f}s): {type(e).__name__}: {e}")

print("=== 1. B3 Refusal Check ===")
run_case("B3 (m=20, loop B)", ('1', '1', '20', '0', '-0.672', '0.670', '-0.011'))

print("\n=== 2. Invalid Parameter Domain (outside Section 2: c>0, beta>0, m>0, delta>=0) ===")
run_case("delta=-10 (B1 loop)", ('0.5', '1', '80', '-10', '-0.408', '0.472', '-0.072'))
run_case("m=-80 (B1 loop)", ('0.5', '1', '-80', '0', '-0.408', '0.472', '-0.072'))
run_case("c=-0.5 (B1 loop)", ('-0.5', '1', '80', '0', '-0.408', '0.472', '-0.072'))
run_case("beta=-1 (B1 loop)", ('0.5', '-1', '80', '0', '-0.408', '0.472', '-0.072'))

print("\n=== 3. Loop Geometry Attacks (violating H1, H2, H4, H6, Q(x+)<0) ===")
run_case("Tiny loop (x+ < x0, Q(x+)>0)", ('0.5', '1', '80', '0', '-4.0', '0', '0'))
run_case("Huge loop (encloses zeros of g^2/r)", ('0.5', '1', '80', '0', '0.5', '0', '0'))
run_case("Wiggly loop (large p2, breaks H4)", ('0.5', '1', '80', '0', '-0.408', '0.472', '-0.5'))
run_case("B5 surface, x+ in (x0, 0.327) where E/y0 < 0", ('3', '3', '5', '1.1638833865', '-1.5', '0', '0'))
run_case("B5 surface, x+ in (0.942, 1.289) where E/y0 < 0", ('3', '3', '5', '1.1638833865', '0.1', '0', '0'))

print("\n=== 4. Settings Tampering on B1 (precision, ORD, N0, DEPTH) ===")
b1 = ('0.5', '1', '80', '0', '-0.408', '0.472', '-0.072')
orig = (ctx.prec, cb.ORD, cb.N0, cb.DEPTH, cb.SUB)
for label, prec, ord_, n0, depth, sub in [
    ("Low prec=30", 30, 14, 64, 14, 8),
    ("Very low prec=15", 15, 14, 64, 14, 8),
    ("Low ORD=4", 160, 4, 64, 14, 8),
    ("Low N0=4", 160, 14, 4, 14, 8),
    ("Low DEPTH=1", 160, 14, 64, 1, 8),
]:
    ctx.prec, cb.ORD, cb.N0, cb.DEPTH, cb.SUB = prec, ord_, n0, depth, sub
    run_case(label, b1)
ctx.prec, cb.ORD, cb.N0, cb.DEPTH, cb.SUB = orig

print("\n=== 5. Code Hygiene / Edge-Case Probes ===")
# Probe line 118: min(..., key=lambda x: float(x))
a1 = arb('2.00000000000000000001')
a2 = arb('2.00000000000000000002')
picked = min([a2, a1], key=lambda x: float(x))
print(f"Line 118 min([a2, a1], key=float) picked a2 > a1? {bool(picked > a1)}  (a2={a2.str(22)}, a1={a1.str(22)})")

# Probe exact() on malformed inputs
for s in ('+-1', '-+1', '1e-2'):
    try:
        print(f"exact({s!r}) = {cb.exact(s)}")
    except Exception as e:
        print(f"exact({s!r}) raised {type(e).__name__}: {e}")
