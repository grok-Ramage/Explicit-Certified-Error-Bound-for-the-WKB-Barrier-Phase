"""F1.1: Symbolic derivation of rho = eps^2 R from scratch using SymPy."""
import sympy as sp

s, m, eps = sp.symbols('s m eps', nonzero=True)
P = sp.Function('P')(s)
p0 = sp.Function('p0')(s)  # represents sqrt(P), so p0^2 = P and p0' = P'/(2 p0)

def D(expr):
    return sp.diff(expr, s)

# 1. Recursion for p1..p4 from p0 (using P = p0^2)
p1 = -D(p0) / (2 * p0)
p2 = -(D(p1) + p1**2) / (2 * p0)
p3 = -(D(p2) + 2 * p1 * p2) / (2 * p0)
p4 = -(D(p3) + 2 * p1 * p3 + p2**2) / (2 * p0)

# Verify y_k = m^(1-k) p_k satisfies the SQ2 Section 2 recursion for Q = m^2 P
y0 = m * p0
y1 = -D(y0) / (2 * y0)
y2 = -(D(y1) + y1**2) / (2 * y0)
y3 = -(D(y2) + 2 * y1 * y2) / (2 * y0)
y4 = -(D(y3) + 2 * y1 * y3 + y2**2) / (2 * y0)

print("=== Check 1: y_k = m^(1-k) p_k ===")
for k, (yk, pk) in enumerate([(y0, p0), (y1, p1), (y2, p2), (y3, p3), (y4, p4)]):
    diff_k = sp.simplify(yk - m**(1 - k) * pk)
    print(f"  k={k}: y_{k} - m^({1-k}) p_{k} = {diff_k}")

# 2. Check key identity (p2/p0)' = -2 p3
id_check = sp.simplify(D(p2 / p0) + 2 * p3)
print("\n=== Check 2: (p2/p0)' + 2 p3 ===")
print("  (p2/p0)' + 2 p3 =", id_check)

# 3. Symbolic verification of rho = eps^2 R
# Work with abstract functions p0(s), p1(s), p2(s), p3(s), p4(s) obeying the 4 recursion identities:
#   p0' = -2 p0 p1
#   p1' = -2 p0 p2 - p1^2
#   p2' = -2 p0 p3 - 2 p1 p2
#   p3' = -2 p0 p4 - 2 p1 p3 - p2^2
P0, P1, P2, P3, P4 = [sp.Function(f'P{k}')(s) for k in range(5)]
subs_deriv = {
    D(P0): -2 * P0 * P1,
    D(P1): -2 * P0 * P2 - P1**2,
    D(P2): -2 * P0 * P3 - 2 * P1 * P2,
    D(P3): -2 * P0 * P4 - 2 * P1 * P3 - P2**2,
}

def D_sub(expr):
    return sp.diff(expr, s).subs(subs_deriv)

# Exact rho from SQ2 Section 2: rho = E^2 - E''/(2E) + 3(E')^2/(4E^2) - Q
# With E = m F, Q = m^2 P0^2, eps = 1/m^2:
#   E^2 - Q = m^2 (F^2 - P0^2) = (F^2 - P0^2)/eps
#   -E''/(2E) + 3(E')^2/(4E^2) = -F''/(2F) + 3(F')^2/(4F^2)  (m cancels!)
F = P0 + eps * P2 + eps**2 * P4
F1 = D_sub(F)
F2 = D_sub(F1)

rho_exact = (F**2 - P0**2) / eps - F2 / (2 * F) + 3 * F1**2 / (4 * F**2)

# F1(a) formulas:
x = P4 / P0
u = P2 / P0 + eps * x
x1 = D_sub(x)
b1 = (x1 + 2 * u * P3) / (1 + eps * u)
b1_prime = D_sub(b1)
b = eps * b1 - 2 * P3
R = -b1_prime / 2 - P1 * b1 + b**2 / 4 + 2 * P2 * P4 + eps * P4**2

diff_rho = sp.together(rho_exact - eps**2 * R)
num_diff = sp.expand(sp.numer(diff_rho))
print("\n=== Check 3: rho - eps^2 R (abstract recursion level, exact rational) ===")
print("  numerator(rho - eps^2 R) =", num_diff)

# Also check F1(a) claim: 1 + eps u = F / p0
u_check = sp.simplify((1 + eps * u) - F / P0)
print("  (1 + eps u) - F/p0 =", u_check)

# Also expand rho_exact in Laurent/Taylor series around eps = 0 up to eps^3
rho_series = sp.series(rho_exact, eps, 0, 4)
R_series = sp.series(eps**2 * R, eps, 0, 4)
print("\n=== Check 4: Series expansion in eps around eps = 0 ===")
print("  coeff of eps^(-1) in rho:", sp.simplify(rho_series.coeff(eps, -1)))
print("  coeff of eps^(0)  in rho:", sp.simplify(rho_series.coeff(eps, 0)))
print("  coeff of eps^(1)  in rho:", sp.simplify(rho_series.coeff(eps, 1)))
print("  coeff of eps^(2)  in (rho - eps^2 R):", sp.simplify((rho_series - R_series).coeff(eps, 2)))
print("  coeff of eps^(3)  in (rho - eps^2 R):", sp.simplify((rho_series - R_series).coeff(eps, 3)))

# Check what R(eps=0) is:
R0 = sp.simplify(R.subs(eps, 0))
print("\n=== Check 5: R at eps = 0 (regularity at eps = 0) ===")
print("  R(eps=0) =", R0)
print("  Denominator of b1:", sp.denom(sp.together(b1)))
print("  Denominator of R:", sp.factor(sp.denom(sp.together(R))))
print("  Denominator of R/F:", sp.factor(sp.denom(sp.together(R / F))))
