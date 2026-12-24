"""SQ2_part_d3_checks.py -- Rigorous Arb computations for Part D3 (A7 interval ends & B5 c_right limit)."""
from flint import arb, acb, acb_series, fmpq, ctx
ctx.prec = 200

c, b, m, d = arb(3), arb(3), arb(5), arb(fmpq(11638833865, 10**10))

def eval_R_real(x):
    """Evaluate R(x) = E(x)/y0(x) at real x where Q(x) < 0 (and r, g^2 > 0)."""
    ctx.cap = 8
    z = acb_series([acb(x), 1], 8)
    z2 = z*z; e = (-b*z2).exp()
    r = 1 + c*z2*e
    rz = 2*c*z*(1 - b*z2)*e
    rzz = 2*c*(1 - 5*b*z2 + 2*b*b*z2*z2)*e
    g2 = 1 + rz*rz
    Q = d - m*m*(1 - 1/(r*r)) + rzz/(2*g2*g2*r) - rz*rz/(4*g2*r*r)
    g = g2.sqrt()
    # Q < 0 on (x0, inf), so y0 = i * sqrt(-Q)
    y0 = acb(0, 1) * (-Q).sqrt()
    k = 1/g; D = lambda f: f.derivative()*k; h = -1/(2*y0)
    y1 = h*D(y0)
    y2 = h*(D(y1) + y1*y1)
    y3 = h*(D(y2) + 2*y1*y2)
    y4 = h*(D(y3) + 2*y1*y3 + y2*y2)
    E = y0 + y2 + y4
    return (E[0]/y0[0]).real, Q[0].real

def bisect_fn(fn, lo, hi, tol_bits=120):
    lo, hi = arb(lo), arb(hi)
    flo, fhi = fn(lo), fn(hi)
    up = bool(fhi > 0)
    assert (flo < 0 and fhi > 0) if up else (flo > 0 and fhi < 0), f"Not bracketed: {flo}, {fhi}"
    for _ in range(tol_bits):
        mid = ((lo + hi)/2).mid()
        fm = fn(mid)
        if fm > 0:
            lo, hi = (lo, mid) if up else (mid, hi)
        elif fm < 0:
            lo, hi = (mid, hi) if up else (lo, mid)
        else:
            break
    return lo.union(hi)

print("=== D3-A7: Scan real axis x > x0 for E/y0 < 0 on B5 surface ===")
# First find x0
Q_real = lambda x: eval_R_real(x)[1] if False else (
    lambda z: (d - m*m*(1 - 1/( (1+c*z*z*(-b*z*z).exp())**2 ))
               + (2*c*(1-5*b*z*z+2*b*b*z**4)*(-b*z*z).exp()) / (2*(1+(2*c*z*(1-b*z*z)*(-b*z*z).exp())**2)**2*(1+c*z*z*(-b*z*z).exp()))
               - (2*c*z*(1-b*z*z)*(-b*z*z).exp())**2 / (4*(1+(2*c*z*(1-b*z*z)*(-b*z*z).exp())**2)*(1+c*z*z*(-b*z*z).exp())**2))
)(x)
x0 = bisect_fn(Q_real, '0.124', '0.125')
print("x0 =", x0.str(20))

# Scan x from 0.13 to 3.0 to find all sign changes of Q(x) and R(x) = E(x)/y0(x)
xs = [0.13 + 0.005*k for k in range(580)]
prev_x = xs[0]
prev_R, prev_Q = eval_R_real(arb(str(prev_x)))
brackets_R = []
brackets_Q = []
for x in xs[1:]:
    R_val, Q_val = eval_R_real(arb(str(x)))
    if bool(prev_Q * Q_val < 0):
        brackets_Q.append((prev_x, x))
    if bool(prev_Q < 0 and Q_val < 0 and prev_R * R_val < 0):
        brackets_R.append((prev_x, x))
    prev_x, prev_R, prev_Q = x, R_val, Q_val

print("Sign-change brackets of Q(x) on [0.13, 3.0]:", brackets_Q)
print("Sign-change brackets of R(x)=E/y0 on [0.13, 3.0]:", brackets_R)

R_only = lambda x: eval_R_real(x)[0]
for a, b_ in brackets_R:
    root_R = bisect_fn(R_only, str(a), str(b_))
    print(f"  Root of E/y0 = 0 in [{a:.3f}, {b_:.3f}]: {root_R.str(20)}")
    # Check signs just left and right
    Rl = R_only(root_R.lower() - arb('1e-5'))
    Rr = R_only(root_R.upper() + arb('1e-5'))
    print(f"    sign left: {'+' if Rl > 0 else '-'}, sign right: {'+' if Rr > 0 else '-'}")

# Check if Q has a second positive zero (where Q becomes positive again!)
for a, b_ in brackets_Q:
    root_Q = bisect_fn(Q_real, str(a), str(b_))
    print(f"  Root of Q = 0 in [{a:.3f}, {b_:.3f}]: {root_Q.str(20)}")

print("\n=== D3-B5: Exact analytical limit of c_right as eps -> 0+ ===")
# Near z = i*ystar (simple zero of g^2):
# Let w = z - i*ystar = -eps * (i*ystar - x0) = eps * dirn, where dirn = x0 - i*ystar.
# g^2(z) = alpha * w + O(w^2), where alpha = (g^2)'(i*ystar) = 2 * r_z(i*ystar) * r_zz(i*ystar)
# Q(z) = r_zz / (2 g^4 r) + O(w^-1) = A * w^(-2) + O(w^-1), where A = r_zz(i*ystar) / (2 * alpha^2 * r(i*ystar)).
# Let's compute y_star, r, r_z, r_zz, alpha, A rigorously!
def g2_imag(y):
    z = acb(0, y)
    z2 = z*z; e = (-b*z2).exp()
    rz = 2*c*z*(1 - b*z2)*e
    return (1 + rz*rz).real

ystar = bisect_fn(g2_imag, '0.146', '0.147')
print("ystar =", ystar.str(25))

z_star = acb(0, ystar)
ctx.cap = 4
zs = acb_series([z_star, 1], 4)
z2 = zs*zs; e_s = (-b*z2).exp()
r_s = 1 + c*z2*e_s
rz_s = 2*c*zs*(1 - b*z2)*e_s
rzz_s = 2*c*(1 - 5*b*z2 + 2*b*b*z2*z2)*e_s
g2_s = 1 + rz_s*rz_s

r0 = r_s[0]
rz0 = rz_s[0]
rzz0 = rzz_s[0]
alpha = g2_s[1]   # (g^2)'(i*ystar)
A = rzz0 / (2 * alpha * alpha * r0)
print("r(i*ystar)    =", r0.str(20))
print("r_zz(i*ystar) =", rzz0.str(20))
print("alpha=(g^2)'  =", alpha.str(20))
print("A = lim w^2 Q =", A.str(20))

# Exact leading term of y4 * g * dz/dw as w = eps * dirn -> 0:
# Using exact series from check_b5_curve.py's algebraic factorization at zeta = 0:
# Q = zeta^(-2) Y(zeta) with Y(0) = A, g^2 = zeta G(zeta) with G(0) = alpha.
# y0 = zeta^(-1) Y0, g = zeta^(1/2) G0, ka = 3/2, al = -1, ga = 1/2.
# At zeta = 0 (leading terms only, since zeta * f' vanishes at zeta = 0!):
# D(Y0, -1)(0) = (-1) * Y0(0) / G0(0)
# Y1(0) = (-1/(2 Y0(0))) * (-Y0(0)/G0(0)) = +1 / (2 G0(0))
# D(Y1, -3/2)(0) = (-3/2) * Y1(0) / G0(0) = -3 / (4 G0(0)^2)
# Y1(0)^2 = +1 / (4 G0(0)^2)
# Y2(0) = (-1/(2 Y0(0))) * (-3/4 + 1/4) / G0(0)^2 = +1 / (4 Y0(0) G0(0)^2)
# D(Y2, -2)(0) = (-2) * Y2(0) / G0(0) = -1 / (2 Y0(0) G0(0)^3)
# 2 Y1(0) Y2(0) = 2 * (1/(2 G0)) * (1/(4 Y0 G0^2)) = +1 / (4 Y0(0) G0(0)^3)
# Y3(0) = (-1/(2 Y0(0))) * (-1/2 + 1/4) / (Y0(0) G0(0)^3) = +1 / (8 Y0(0)^2 G0(0)^3)
# D(Y3, -5/2)(0) = (-5/2) * Y3(0) / G0(0) = -5 / (16 Y0(0)^2 G0(0)^4)
# 2 Y1(0) Y3(0) = 2 * (1/(2 G0)) * (1/(8 Y0^2 G0^3)) = +1 / (8 Y0(0)^2 G0(0)^4)
# Y2(0)^2 = +1 / (16 Y0(0)^2 G0(0)^4)
# Sum inside Y4: (-5/16 + 2/16 + 1/16) = -2/16 = -1/8!
# Y4(0) = (-1/(2 Y0(0))) * (-1/8) / (Y0(0)^2 G0(0)^4) = +1 / (16 Y0(0)^3 G0(0)^4)
# WAIT A SECOND!! CHECK THAT!!
# In sigma = (2/3) G0(0) zeta^(3/2):
# Q ~ A zeta^(-2) = A * ((3/2) sigma / G0)^(-4/3) = C sigma^(-4/3), where C = A * (2 G0 / 3)^(4/3).
# Let's check BOTH formulas:
# Formula 1 (direct in zeta):
#   E g dz/deps ~ y4 * g * dirn = (zeta^(-3) Y4(0)) * (zeta^(1/2) G0(0)) * dirn
#               = zeta^(-5/2) * dirn * (1 / (16 Y0(0)^3 G0(0)^3))
#               = eps^(-5/2) * dirn^(-3/2) / (16 * A^(3/2) * alpha^(3/2))  (up to sign +-1!)
#   Wait: integrate eps^(-5/2) d(eps):  int eps^(-5/2) d(eps) = -(2/3) eps^(-3/2)!
#   Wait: since xi(eps) = const - int_eps d(xi)/d(eps), Wait: d(Re xi)/d(eps) = +L_deriv * eps^(-5/2) > 0,
#   so Re xi(eps) = - (2/3) * L_deriv * eps^(-3/2) + O(eps^(-1/2))!!
#   And (2/3) * (1/16) = 1/24!!
#   SO |c_right| = |Re( dirn^(-3/2) / (24 * A^(3/2) * alpha^(3/2)) )| !!

dirn = acb(x0) - acb(0, ystar)   # x0 - i*ystar
val_deriv = (dirn.log() * arb('-1.5')).exp() / (16 * (A * alpha).sqrt()**3)
# Check sign! We know from check_b5_curve.py that lim eps^(5/2) d(Re xi)/d(eps) = +4.628998... > 0!
L_deriv = abs(val_deriv.real)
c_right_exact = -arb(2)/arb(3) * L_deriv

print("Exact lim_{eps->0+} eps^(5/2) d(Re xi)/d(eps) =", L_deriv.str(25))
print("Exact lim_{eps->0+} eps^(3/2) Re xi(1-eps)    =", c_right_exact.str(25))
print("Previous SQ2_REPORT.md value                  = -3.08468245311")
print("Difference (exact - previous)                 =", (c_right_exact - arb('-3.08468245311')).str(10))
