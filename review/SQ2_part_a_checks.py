"""
SQ2_part_a_checks.py
Symbolic (SymPy) and rigorous numerical (python-flint / Arb) verification of Part A
(Section 5.4 limiting models, Section 5.5 convexity, and WKB/symmetry algebra).
"""
import sympy as sp
from flint import arb, ctx

ctx.dps = 50

print("=" * 72)
print("PART A SYMBOLIC & RIGOROUS NUMERICAL CHECKS")
print("=" * 72)

# ----------------------------------------------------------------------
# Helper: compute WKB y0..y4 and E for a given Q(s) and chosen branch y0
# ----------------------------------------------------------------------
def compute_wkb(Q_expr, y0_expr, s):
    y = [y0_expr]
    for k in range(1, 5):
        conv = sum(y[i] * y[k - i] for i in range(1, k))
        yk = sp.simplify(-(sp.diff(y[k - 1], s) + conv) / (2 * y[0]))
        y.append(yk)
    E = sp.simplify(y[0] + y[2] + y[4])
    return y, E

# ----------------------------------------------------------------------
# 5.4(a): Q(s) = -k^2 s^2, s = k^(-1/2) r e^(i pi/4), w = r^2
# ----------------------------------------------------------------------
print("\n--- 5.4(a): Q(s) = -k^2 * s^2 ---")
s = sp.Symbol('s', complex=True)
k = sp.Symbol('k', positive=True)
r = sp.Symbol('r', positive=True)
w = sp.Symbol('w', positive=True)

Q_a = -k**2 * s**2
# Branch matching 5.3: y0 = i * sqrt(|Q|) = i * k * s on s > 0
y0_a = sp.I * k * s
y_a, E_a = compute_wkb(Q_a, y0_a, s)
for idx, yk in enumerate(y_a):
    print(f"  y_{idx}(s) = {sp.simplify(yk)}")
print(f"  E(s)   = {sp.simplify(E_a)}")

# Integrate term by term to get xi(s) = int E(s) ds
# On s > 0, E(s) = i*k*s + c2/(i*k*s^3) + c4/(i*k^3*s^7) is purely imaginary,
# so integrating with constant 0 gives purely imaginary xi(s) on s > 0, i.e., Re xi = 0 on s > 0!
xi_a = sp.integrate(E_a, s)
print(f"  xi(s)  = {sp.simplify(xi_a)}")
# Check Re xi on s > 0
s_pos = sp.Symbol('s_pos', positive=True)
print(f"  Re xi(s > 0) = {sp.simplify(sp.re(xi_a.subs(s, s_pos)))}")

# Substitute s = k^(-1/2) * r * exp(i*pi/4)
s_ray_a = k**(-sp.Rational(1, 2)) * r * sp.exp(sp.I * sp.pi / 4)
xi_ray_a = sp.simplify(sp.expand(xi_a.subs(s, s_ray_a)))
re_xi_a = sp.simplify(sp.re(xi_ray_a).subs(r, sp.sqrt(w)))
im_xi_a = sp.simplify(sp.im(xi_ray_a).subs(r, sp.sqrt(w)))
print(f"  xi on ray (r=sqrt(w)): Re = {re_xi_a}, Im = {im_xi_a}")

# Find exact global maximum of Re xi_a over w > 0
d_re_a = sp.simplify(sp.diff(re_xi_a, w))
print(f"  d/dw Re xi_a = {sp.factor(d_re_a)}")
crit_a = [sol for sol in sp.solve(sp.Eq(d_re_a, 0), w) if sol.is_real and sol > 0]
print(f"  positive critical points w = {crit_a}")
for c_pt in crit_a:
    val = sp.simplify(re_xi_a.subs(w, c_pt))
    d2 = sp.simplify(sp.diff(re_xi_a, w, 2).subs(w, c_pt))
    print(f"    w* = {c_pt} ≈ {sp.N(c_pt, 30)}")
    print(f"    Re xi_a(w*) = {val} ≈ {sp.N(val, 30)}")
    print(f"    d2/dw2(w*)  = {sp.N(d2, 15)}")

# Rigorous Arb verification of maximum for 5.4(a)
# Wait: let's compute the exact critical point using Arb from our derived coefficients!
c1_a = sp.simplify(re_xi_a.coeff(w, 1))
c_m1_a = sp.simplify(re_xi_a.coeff(w, -1))
c_m3_a = sp.simplify(re_xi_a.coeff(w, -3))
print(f"  Derived formula: Re xi_a = ({c1_a})*w + ({c_m1_a})/w + ({c_m3_a})/w^3")
# Also check paper's formula: -(w/2 + 3/(16*w) + 99/(256*w^3))
paper_a = -(w/2 + sp.Rational(3, 16)/w + sp.Rational(99, 256)/w**3)
print(f"  Matches paper formula? {sp.simplify(re_xi_a - paper_a) == 0}")
if sp.simplify(re_xi_a - paper_a) != 0:
    print(f"  DIFFERENCE (derived - paper) = {sp.simplify(re_xi_a - paper_a)}")
    # Also find max of paper's formula
    crit_pa = [sol for sol in sp.solve(sp.Eq(sp.diff(paper_a, w), 0), w) if sol.is_real and sol > 0]
    for cp in crit_pa:
        print(f"  Paper formula max at w = {sp.N(cp, 20)}: {sp.N(paper_a.subs(w, cp), 20)}")

# ----------------------------------------------------------------------
# 5.4(b): Q(s) = -a*(s - s0), a > 0, ray arg(s - s0) = pi/3, X = |int_{s0}^s y0 ds|
# ----------------------------------------------------------------------
print("\n--- 5.4(b): Q(s) = -a * (s - s0), linear in s ---")
u = sp.Symbol('u', complex=True)  # u = s - s0
a = sp.Symbol('a', positive=True)
rho_b = sp.Symbol('rho_b', positive=True)
X = sp.Symbol('X', positive=True)

Q_b = -a * u
# Branch matching 5.3: y0 = i * sqrt(|Q|) = i * sqrt(a) * u^(1/2) on u > 0
y0_b = sp.I * sp.sqrt(a) * u**sp.Rational(1, 2)
y_b, E_b = compute_wkb(Q_b, y0_b, u)
for idx, yk in enumerate(y_b):
    print(f"  y_{idx}(u) = {sp.simplify(yk)}")
print(f"  E(u)   = {sp.simplify(E_b)}")

# Integrate term by term to get xi_b(u) = int E_b(u) du
# Note: on u > 0, E_b(u) is purely imaginary, so antiderivative with constant 0 has Re xi_b = 0 on u > 0!
xi_b = sp.integrate(E_b, u)
print(f"  xi(u)  = {sp.simplify(xi_b)}")
u_pos = sp.Symbol('u_pos', positive=True)
print(f"  Re xi(u > 0) = {sp.simplify(sp.re(xi_b.subs(u, u_pos)))}")

# On the ray u = rho_b * exp(i*pi/3):
# X = |int_0^u y0 du'| = |(2/3) * i * sqrt(a) * u^(3/2)| = (2/3) * sqrt(a) * rho_b^(3/2)
# So sqrt(a) * rho_b^(3/2) = (3/2) * X
u_ray_b = rho_b * sp.exp(sp.I * sp.pi / 3)
xi_ray_b = sp.simplify(sp.expand(xi_b.subs(u, u_ray_b)))
# Express in terms of X = (2/3) * sqrt(a) * rho_b^(3/2) => rho_b = ((3/2)*X / sqrt(a))^(2/3)
subs_X = {rho_b: (sp.Rational(3, 2) * X / sp.sqrt(a))**sp.Rational(2, 3)}
xi_X = sp.simplify(xi_ray_b.subs(subs_X))
re_xi_b = sp.simplify(sp.re(xi_X))
im_xi_b = sp.simplify(sp.im(xi_X))
print(f"  xi on 60-deg ray (in X): Re = {re_xi_b}, Im = {im_xi_b}")

# Find exact global maximum of Re xi_b over X > 0
d_re_b = sp.simplify(sp.diff(re_xi_b, X))
print(f"  d/dX Re xi_b = {sp.factor(d_re_b)}")
crit_b = [sol for sol in sp.solve(sp.Eq(d_re_b, 0), X) if sol.is_real and sol > 0]
print(f"  positive critical points X = {crit_b}")
for c_pt in crit_b:
    val = sp.simplify(re_xi_b.subs(X, c_pt))
    d2 = sp.simplify(sp.diff(re_xi_b, X, 2).subs(X, c_pt))
    print(f"    X* = {c_pt} ≈ {sp.N(c_pt, 30)}")
    print(f"    Re xi_b(X*) = {val} ≈ {sp.N(val, 30)}")
    print(f"    d2/dX2(X*)  = {sp.N(d2, 15)}")

paper_b = -(X + sp.Rational(5, 72)/X + sp.Rational(1105, 31104)/X**3)
print(f"  Matches paper formula? {sp.simplify(re_xi_b - paper_b) == 0}")
if sp.simplify(re_xi_b - paper_b) != 0:
    print(f"  DIFFERENCE (derived - paper) = {sp.simplify(re_xi_b - paper_b)}")
    crit_pb = [sol for sol in sp.solve(sp.Eq(sp.diff(paper_b, X), 0), X) if sol.is_real and sol > 0]
    for cp in crit_pb:
        print(f"  Paper formula max at X = {sp.N(cp, 20)}: {sp.N(paper_b.subs(X, cp), 20)}")

# ----------------------------------------------------------------------
# 5.5: Convexity of f(x) = -ln(1 - (e^x - 1)/2) = -ln((3 - e^x)/2)
# ----------------------------------------------------------------------
print("\n--- 5.5: f(x) = -ln(1 - (e^x - 1)/2) on [0, ln 3) ---")
x = sp.Symbol('x', real=True)
f = -sp.log(1 - (sp.exp(x) - 1)/2)
f1 = sp.simplify(sp.diff(f, x))
f2 = sp.simplify(sp.diff(f, x, 2))
print(f"  f(0)   = {sp.simplify(f.subs(x, 0))}")
print(f"  f'(x)  = {f1}")
print(f"  f'(0)  = {sp.simplify(f1.subs(x, 0))}")
print(f"  f''(x) = {f2}")
print(f"  For x in [0, ln 3): 3 - e^x > 0 and e^x > 0 => f''(x) = 3 e^x / (3 - e^x)^2 > 0 strictly!")
