import sys, math
sys.path.insert(0, '/workspace/SQ2_review/SQ2_part_e_input')
import certify_bound_v2 as v2
from flint import arb, acb, ctx
ctx.prec = 160

L = v2.Loop("0.5", "1", "10", "0", "-1.040469537844931813274", "0.6", "0")
# Compute exact windings of Q, g^2, r on [0, pi/2] directly by 256-step rigorous argument change!
N = 256
H = arb.pi() / 2
argQ = arb(0); argg = arb(0); argr = arb(0)
minQ = 1e99; ming2 = 1e99; minr = 1e99
prev = L.surface(arb(0), 1)
for k in range(1, N+1):
    t = H * k / N
    cur = L.surface(t, 1)
    # Check midpoint box too
    B = v2.ball(H*(k-1)/N, t)
    Sb = L.surface(B, 1)
    assert not Sb[1][0].contains(0) and not Sb[2][0].contains(0) and not Sb[3][0].contains(0)
    minr = min(minr, float(Sb[1][0].abs_lower()))
    ming2 = min(ming2, float(Sb[2][0].abs_lower()))
    minQ = min(minQ, float(Sb[3][0].abs_lower()))
    argQ += (cur[3][0] / prev[3][0]).log().imag
    argg += (cur[2][0] / prev[2][0]).log().imag
    argr += (cur[1][0] / prev[1][0]).log().imag
    prev = cur
wind = [4*x/(2*arb.pi()) for x in (argQ, argg, argr)]
print("Independent rigorous H1/H2 verification on the exact H3-only loop:")
print("  wind (Q, g^2, r) =", [w.str(6) for w in wind])
print(f"  min|Q| >= {minQ:.6f}, min|g^2| >= {ming2:.6f}, min|r| >= {minr:.6f}")
