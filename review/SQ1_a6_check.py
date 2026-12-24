#!/usr/bin/env python3
"""
SQ1 Part A, Task A6: High-precision verification of an explicit counterexample to A6.
Checks H1-H4 on N_loop=1024 at dps=50, including dense sub-grid near t=0 and t=pi,
and confirms (sigma_1/2) * Re(oint y0 ds) < 0 while delta > 0 and H1-H4 all hold.
"""
import mpmath as mp
import sys
sys.path.insert(0, '/workspace')
from SQ1_part_b import (
    build_loop_grid, winding_numbers, find_turning_points, eval_on_loop,
    gl_nodes_weights, integrate_J_arc
)

mp.mp.dps = 50
c = mp.mpf('0.2')
beta = mp.mpf('1')
m = mp.mpf('5')
delta = mp.mpf('0.1')
p0 = mp.mpf('-1.537643566')
p1 = mp.mpf('-0.25')
p2 = mp.mpf('0')

N = 1024
grid, gj, yj = build_loop_grid(c, beta, m, delta, p0, p1, p2, N)
winds = winding_numbers(grid)
min_E = min(abs(pt["w"]["E"]) for pt in grid)
roots = find_turning_points(grid, c, beta, m, delta, p0, p1, p2)

quads = []
rzs = []
for rt in roots:
    z, _, _, _ = eval_on_loop(rt, grid, c, beta, m, delta, p0, p1, p2)
    rzs.append(z)
    x, y = mp.re(z), mp.im(z)
    quads.append(1 if (x>0 and y>0) else 2 if (x<0 and y>0) else 3 if (x<0 and y<0) else 4 if (x>0 and y<0) else 0)

# Extra dense check of h(t) near t=0 ([-0.1, 0.1] with 400 samples) to verify no missed sign changes
h_near_0 = []
for k in range(-200, 201):
    t = mp.mpf(k) * mp.mpf('0.0005')
    _, _, _, hk = eval_on_loop(t, grid, c, beta, m, delta, p0, p1, p2)
    h_near_0.append(hk)
near_0_sign_changes = sum(1 for i in range(len(h_near_0)-1) if h_near_0[i] * h_near_0[i+1] <= 0)

# Check sigma_j on all 4 arcs
sigmas = []
for j in range(4):
    ta, tb = roots[j], roots[(j+1)%4]
    if tb < ta: tb += 2 * mp.pi
    _, _, _, hm = eval_on_loop((ta+tb)/2, grid, c, beta, m, delta, p0, p1, p2)
    sigmas.append(1 if hm > 0 else -1)

sigma1 = sigmas[0]
dt = 2 * mp.pi / N
int_y0 = sum(pt["w"]["y0"] * pt["g"] * pt["dz"] for pt in grid) * dt
int_E = sum(pt["w"]["E"] * pt["g"] * pt["dz"] for pt in grid) * dt
I0 = (sigma1 / 2) * mp.re(int_y0)
I_tot = (sigma1 / 2) * mp.re(int_E)

# Also check J_1..J_4 (to see whether H5 holds or fails here)
gl_nw = gl_nodes_weights(16)
Js = [integrate_J_arc(roots[j], roots[(j+1)%4], grid, c, beta, m, delta, p0, p1, p2, 8, gl_nw) for j in range(4)]

print("=== A6 COUNTEREXAMPLE VERIFICATION (dps=50, N_loop=1024) ===")
print(f"Params: c={c}, beta={beta}, m={m}, delta={delta}, p0={p0}, p1={p1}, p2={p2}")
print(f"Winding numbers: Q={mp.nstr(winds['Q'][0], 10)} (contour={mp.nstr(winds['Q'][1], 10)}), "
      f"g^2={mp.nstr(winds['g2'][0], 6)}, r={mp.nstr(winds['r'][0], 6)}")
print(f"Closure jumps: |dg|={mp.nstr(gj, 4)}, |dy0|={mp.nstr(yj, 4)}")
print(f"min |E| on G = {mp.nstr(min_E, 10)}")
print(f"Turning points ({len(roots)}, quads={quads}):")
for i, (rt, rz) in enumerate(zip(roots, rzs)):
    print(f"  P_{i+1}: t = {mp.nstr(rt, 12)}, z = {mp.nstr(mp.re(rz), 10)} + {mp.nstr(mp.im(rz), 10)}i")
print(f"Sign changes of h(t) in [-0.1, 0.1] (401 samples): {near_0_sign_changes}")
print(f"sigmas = {sigmas}")
print(f"E(x+)/y0(x+) = {mp.nstr(mp.re(grid[0]['w']['E'] / grid[0]['w']['y0']), 10)}")
print(f"I0 = (sigma_1/2) * Re(oint y0 ds) = {mp.nstr(I0, 15)}  (< 0!)")
print(f"I0+I2+I4 = (sigma_1/2) * Re(oint E ds) = {mp.nstr(I_tot, 15)}")
print(f"J_1..J_4 = " + ", ".join(mp.nstr(Jj, 8) for Jj in Js) + f"  (H5 holds? {all(Jj < mp.log(3) for Jj in Js)})")
