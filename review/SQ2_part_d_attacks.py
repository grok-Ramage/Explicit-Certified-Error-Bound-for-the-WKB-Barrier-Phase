"""SQ2_part_d_attacks.py -- Verification & adversarial probes of check_b5_curve.py (Part D2)."""
from flint import arb, acb, acb_series, fmpq, ctx
ctx.prec = 200

# 1. Verify M is strictly inside the zero-free rectangle |Re z| <= 0.5, |Im z| <= 0.08
x0 = arb('0.124528572558208814995524402563', '2.30e-31')
ys = arb('0.146756247544454366486256713965', '8.18e-32')
X, Y = arb('0.5'), arb('0.08')
print("=== 1. Geometry of M and C relative to rectangle [-0.5,0.5] x [-0.08,0.08] ===")
print("0 < x0 < X?", bool(x0 > 0 and x0 < X))
print("0 < ystar/2 < Y?", bool(ys/2 > 0 and ys/2 < Y))
print("ystar > Y?", bool(ys > Y), "(so C exits rectangle above M on its way to i*ystar, which is fine because sweep continues from M to i*ystar checking no zeros on every piece)")

# 2. Verify the integral mean value identity used in end_cover's shift(f)
print("\n=== 2. Independent check of end_cover shift(f) identity ===")
# For f(z) = z^m, q(z) = f(z)/z = z^(m-1). Check q_k(z0) vs (k+1) * int_0^1 t^k f_{k+1}(t*z0) dt
# Numerically check on a non-trivial analytic function f(z) = exp(z) - 1 at z0 = 0.1 + 0.2i
z0 = acb('0.1', '0.2')
Z = acb(arb(0).union(z0.real), arb(0).union(z0.imag))
L = 6
ctx.cap = L + 1
zs = acb_series([Z, 1], L + 1)
f_box = zs.exp() - 1
q_encl = [f_box[k+1] for k in range(L)]
# True Taylor series of (exp(z)-1)/z at z0:
ctx.cap = L + 1
z_pt = acb_series([z0, 1], L + 1)
q_true = (z_pt.exp() - 1) / z_pt
for k in range(L):
    inside = q_encl[k].contains(q_true[k])
    print(f"  k={k}: true q_k(z0) in f_box[k+1]? {inside}")
    assert inside

# 3. Check max(..., key=float) precision loss in check_b5_curve.py lines 79, 80, 104
print("\n=== 3. Line 79/80/104 max(..., key=float) probe ===")
a1 = arb('-17.741177300000000001')
a2 = arb('-17.741177300000000002')
picked = max(a2, a1, key=float)
print(f"max(a2, a1, key=float) picked a2 < a1? {bool(picked < a1)} (a2={a2.str(22)}, a1={a1.str(22)})")

# 4. Check that exact lim_{w->0+} w^(11/2) d(Re xi)/dw at x0 matches check_b5_curve.py output (~1.235728)
print("\n=== 4. Exact leading coefficient at x0 vs check_b5_curve.py ===")
c, b, m, d = arb(3), arb(3), arb(5), arb(fmpq(11638833865, 10**10))
ctx.cap = 3
zx = acb_series([acb(x0), 1], 3)
z2 = zx*zx; e_x = (-b*z2).exp()
r_x = 1 + c*z2*e_x; rz_x = 2*c*zx*(1-b*z2)*e_x; rzz_x = 2*c*(1-5*b*z2+2*b*b*z2*z2)*e_x; g2_x = 1 + rz_x*rz_x
Q_x = d - m*m*(1 - 1/(r_x*r_x)) + rzz_x/(2*g2_x*g2_x*r_x) - rz_x*rz_x/(4*g2_x*r_x*r_x)
g0 = g2_x[0].real.sqrt()
Qp = Q_x[1].real
a_val = -Qp / g0
dirn_x = acb(0, ys) - acb(x0)  # i*ystar - x0
L_len = abs(dirn_x)
theta = dirn_x.arg()
# From 5.4(b): Re xi ~ c_left * w^(-9/2), so d(Re xi)/dw ~ -(9/2) * c_left * w^(-11/2)
c_left = arb(1105) / (arb(9216) * a_val**(arb(3)/2) * (g0 * L_len)**(arb(9)/2)) * (arb(9)/2 * theta).sin()
deriv_x0 = -(arb(9)/2) * c_left
print("Exact c_left                         =", c_left.str(15))
print("Exact lim w^(11/2) d(Re xi)/dw at x0 =", deriv_x0.str(15))
print("check_b5_curve.py direct at w=1e-4   = 1.235728 +/- 2.53e-7")
