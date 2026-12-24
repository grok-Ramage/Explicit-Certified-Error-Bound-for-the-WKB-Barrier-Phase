import sys, math
sys.path.insert(0, '/workspace/SQ2_review/SQ2_part_e_input')
import certify_bound_v2 as v2
from flint import arb, acb, ctx
ctx.prec = 160

print("=== 1. exact() regex edge cases ===")
valid_cases = [
    ("0", "0"), ("-0", "0"), ("+0", "0"), ("1", "1"), ("+1.5", "3/2"), ("-1.5", "-3/2"),
    ("1.", "1"), (".5", "1/2"), ("-.5", "-1/2"), ("+.5", "1/2"), ("00.050", "1/20"),
    (0.5, "1/2"), (80, "80"),
]
for inp, exp in valid_cases:
    try:
        res = v2.exact(inp)
        print(f"  VALID   {inp!r:12} -> {res} (expected {exp}, match={str(res)==exp})")
    except Exception as e:
        print(f"  ERROR   {inp!r:12} -> {type(e).__name__}: {e}")

invalid_cases = [
    "", ".", "+.", "-.", "--1", "+-1", "-+1", "++1", "1..0", "1.2.3",
    "1e-3", "1E3", " 1.0", "1.0 ", "1.0\n", "\n1.0", "1_000", "inf", "nan",
    "NaN", "1/2", "\u0661", "1+2j", 1e-5, float('inf'), float('nan'), None,
]
for inp in invalid_cases:
    try:
        res = v2.exact(inp)
        print(f"  UNEXPECTED PASS {inp!r:12} -> {res}")
    except Exception as e:
        print(f"  REJECT  {inp!r:12} -> {type(e).__name__}: {e}")

print("\n=== 2. Parameter domain validation ===")
dom_cases = [
    ("c=0",     ("0", "1", "80", "0", "-0.408", "0.472", "-0.072")),
    ("c=-0.5",  ("-0.5", "1", "80", "0", "-0.408", "0.472", "-0.072")),
    ("beta=0",  ("0.5", "0", "80", "0", "-0.408", "0.472", "-0.072")),
    ("beta=-1", ("0.5", "-1", "80", "0", "-0.408", "0.472", "-0.072")),
    ("m=0",     ("0.5", "1", "0", "0", "-0.408", "0.472", "-0.072")),
    ("m=-80",   ("0.5", "1", "-80", "0", "-0.408", "0.472", "-0.072")),
    ("delta=-10", ("0.5", "1", "80", "-10", "-0.408", "0.472", "-0.072")),
    ("delta=-1e-50", ("0.5", "1", "80", "-0." + "0"*49 + "1", "-0.408", "0.472", "-0.072")),
    ("delta=0 (B1)", ("0.5", "1", "80", "0", "-0.408", "0.472", "-0.072")),
]
for label, args in dom_cases:
    try:
        L = v2.Loop(*args)
        print(f"  ACCEPTED {label:14}: {L.name}")
    except Exception as e:
        print(f"  REJECTED {label:14}: {type(e).__name__}: {e}")

print("\n=== 3. arb min(), abs_lower(), upper(), larger() behavior ===")
a1 = acb(arb(1, 0.2), arb(0, 0.1)).abs_lower()
a2 = acb(arb(2, 0.5), arb(0, 0.1)).abs_lower()
print("  abs_lower rad:", a1.rad(), a2.rad(), "exact?", a1.is_exact(), a2.is_exact())
print("  min(a1, a2):", min([a1, a2]), "min(a2, a1):", min([a2, a1]))

# Overlapping inexact arbs
b1 = arb(1.0, 0.5)
b2 = arb(1.1, 0.5)
print("  inexact b1<b2:", bool(b1 < b2), "b2<b1:", bool(b2 < b1))
print("  min([b1,b2]):", min([b1, b2]), "min([b2,b1]):", min([b2, b1]))

# NaN behavior
nan_a = arb('nan')
print("  min([arb(1), nan]):", min([arb(1), nan_a]), "min([nan, arb(1)]):", min([nan_a, arb(1)]))
print("  acb('nan').contains(0):", acb('nan').contains(0))

# arb.upper() exactness (for check_b5_curve_v2.py larger())
u1 = arb(1, 0.3).upper()
u2 = (arb(1)/arb(3)).upper()
u3 = arb('nan').upper()
u4 = arb('inf').upper()
print("  upper() is_exact:", u1.is_exact(), u2.is_exact(), "nan.upper():", u3, "inf.upper():", u4)
def larger(x, y): return x if x >= y else y
print("  larger(u1, u2):", larger(u1, u2), "larger(u2, u1):", larger(u2, u1))
print("  larger(arb(1), nan):", larger(arb(1), nan_a), "larger(nan, arb(1)):", larger(nan_a, arb(1)))
print("  larger(b1, b2) [inexact]:", larger(b1, b2), "larger(b2, b1):", larger(b2, b1))

print("\n=== 4. Branch undecided check at x+ (line 104-106) ===")
# Check what happens with rg = arb(0, 1e-10) or nan
for name, rg, iy in [
    ("rg straddles 0", arb(0, 1e-10), arb(1)),
    ("iy straddles 0", arb(1), arb(0, 1e-10)),
    ("rg is nan", arb('nan'), arb(1)),
    ("iy is nan", arb(1), arb('nan')),
    ("both decided +,-", arb(1, 0.1), arb(-1, 0.1)),
]:
    ok = bool((rg > 0 or rg < 0) and (iy > 0 or iy < 0))
    print(f"  {name:18}: decided={ok}")
