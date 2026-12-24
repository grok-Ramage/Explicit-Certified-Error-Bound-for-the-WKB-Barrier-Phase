#!/usr/bin/env python3
"""
SQ1 H6-failure search (Part C, Requirement 6):
Search for ANY simple symmetric closed curve G enclosing 0 that meets H1-H4
while H6 fails (E(x_+)/y_0(x_+) < 0, which gives I0 < 0).

Tests 5 loop families:
  1. exp3:         z(t) = exp(p0 + p1 cos 2t + p2 cos 4t) e^{it}
  2. exp5:         z(t) = exp(p0 + p1 cos 2t + p2 cos 4t + p3 cos 6t + p4 cos 8t) e^{it}
  3. superellipse: R(t) = (cos^{2q}(t)/a^{2q} + sin^{2q}(t)/b^{2q})^{-1/(2q)}, z(t)=R(t)e^{it}
  4. pinched_polar: R(t) = a + (b-a) sin^2(t) + d1 sin^2(2t) + d2 sin^4(2t), z(t)=R(t)e^{it}
  5. fourier_xy:   x(t) = a1 cos t + a3 cos 3t + a5 cos 5t, y(t) = b1 sin t + b3 sin 3t + b5 sin 5t
                   (with explicit simplicity / non-self-intersection & winding-number-1 checks)

Any candidate passing H1-H4 on N=512 with H6<0 is immediately zoomed on t in [0, 0.2] and [0, pi/2]
with 2000+ points and verified at 50 digits in mpmath.
"""

import math
import os
import sys
import time
import numpy as np
import mpmath as mp

import SQ1_part_c as pc

SEED_H6 = 20261223

# ============================================================
# Loop evaluators (NumPy complex128 and mpmath)
# ============================================================

def eval_loop_np(family, shape_params, t):
    if family == "exp3":
        p0, p1, p2 = shape_params
        phi = p0 + p1 * np.cos(2*t) + p2 * np.cos(4*t)
        dphi = -2*p1 * np.sin(2*t) - 4*p2 * np.sin(4*t)
        z = np.exp(phi + 1j * t)
        dz = (dphi + 1j) * z
        return z, dz
    elif family == "exp5":
        p0, p1, p2, p3, p4 = shape_params
        phi = p0 + p1*np.cos(2*t) + p2*np.cos(4*t) + p3*np.cos(6*t) + p4*np.cos(8*t)
        dphi = -2*p1*np.sin(2*t) - 4*p2*np.sin(4*t) - 6*p3*np.sin(6*t) - 8*p4*np.sin(8*t)
        z = np.exp(phi + 1j * t)
        dz = (dphi + 1j) * z
        return z, dz
    elif family == "superellipse":
        a, b, q = shape_params
        ct = np.cos(t)
        st = np.sin(t)
        u = (ct**(2*q)) / (a**(2*q)) + (st**(2*q)) / (b**(2*q))
        du = (2*q) * (-(ct**(2*q - 1))*st / (a**(2*q)) + (st**(2*q - 1))*ct / (b**(2*q)))
        R = u ** (-1.0 / (2*q))
        dR = (-1.0 / (2*q)) * (u ** (-1.0 / (2*q) - 1.0)) * du
        eit = np.exp(1j * t)
        z = R * eit
        dz = (dR + 1j * R) * eit
        return z, dz
    elif family == "pinched_polar":
        a, b, d1, d2 = shape_params
        s = np.sin(t)
        c = np.cos(t)
        s2 = np.sin(2*t)
        c2 = np.cos(2*t)
        R = a + (b - a) * (s**2) + d1 * (s2**2) + d2 * (s2**4)
        dR = (b - a) * 2*s*c + d1 * 4*s2*c2 + d2 * 8*(s2**3)*c2
        eit = np.exp(1j * t)
        z = R * eit
        dz = (dR + 1j * R) * eit
        return z, dz
    elif family == "fourier_xy":
        a1, a3, a5, b1, b3, b5 = shape_params
        x = a1*np.cos(t) + a3*np.cos(3*t) + a5*np.cos(5*t)
        y = b1*np.sin(t) + b3*np.sin(3*t) + b5*np.sin(5*t)
        dx = -a1*np.sin(t) - 3*a3*np.sin(3*t) - 5*a5*np.sin(5*t)
        dy = b1*np.cos(t) + 3*b3*np.cos(3*t) + 5*b5*np.cos(5*t)
        return x + 1j * y, dx + 1j * dy
    else:
        raise ValueError(f"Unknown family: {family}")

def eval_loop_mp(family, shape_params, t):
    if family == "exp3":
        p0, p1, p2 = [mp.mpf(repr(v)) for v in shape_params]
        phi = p0 + p1*mp.cos(2*t) + p2*mp.cos(4*t)
        dphi = -2*p1*mp.sin(2*t) - 4*p2*mp.sin(4*t)
        z = mp.exp(phi + 1j*t)
        dz = (dphi + 1j) * z
        return z, dz
    elif family == "exp5":
        p0, p1, p2, p3, p4 = [mp.mpf(repr(v)) for v in shape_params]
        phi = p0 + p1*mp.cos(2*t) + p2*mp.cos(4*t) + p3*mp.cos(6*t) + p4*mp.cos(8*t)
        dphi = -2*p1*mp.sin(2*t) - 4*p2*mp.sin(4*t) - 6*p3*mp.sin(6*t) - 8*p4*mp.sin(8*t)
        z = mp.exp(phi + 1j*t)
        dz = (dphi + 1j) * z
        return z, dz
    elif family == "superellipse":
        a, b, q = mp.mpf(repr(shape_params[0])), mp.mpf(repr(shape_params[1])), int(shape_params[2])
        ct = mp.cos(t)
        st = mp.sin(t)
        u = (ct**(2*q)) / (a**(2*q)) + (st**(2*q)) / (b**(2*q))
        du = (2*q) * (-(ct**(2*q - 1))*st / (a**(2*q)) + (st**(2*q - 1))*ct / (b**(2*q)))
        R = u ** (-mp.mpf(1) / (2*q))
        dR = (-mp.mpf(1) / (2*q)) * (u ** (-mp.mpf(1) / (2*q) - 1)) * du
        eit = mp.exp(1j * t)
        z = R * eit
        dz = (dR + 1j * R) * eit
        return z, dz
    elif family == "pinched_polar":
        a, b, d1, d2 = [mp.mpf(repr(v)) for v in shape_params]
        s = mp.sin(t)
        c = mp.cos(t)
        s2 = mp.sin(2*t)
        c2 = mp.cos(2*t)
        R = a + (b - a) * (s**2) + d1 * (s2**2) + d2 * (s2**4)
        dR = (b - a) * 2*s*c + d1 * 4*s2*c2 + d2 * 8*(s2**3)*c2
        eit = mp.exp(1j * t)
        z = R * eit
        dz = (dR + 1j * R) * eit
        return z, dz
    elif family == "fourier_xy":
        a1, a3, a5, b1, b3, b5 = [mp.mpf(repr(v)) for v in shape_params]
        x = a1*mp.cos(t) + a3*mp.cos(3*t) + a5*mp.cos(5*t)
        y = b1*mp.sin(t) + b3*mp.sin(3*t) + b5*mp.sin(5*t)
        dx = -a1*mp.sin(t) - 3*a3*mp.sin(3*t) - 5*a5*mp.sin(5*t)
        dy = b1*mp.cos(t) + 3*b3*mp.cos(3*t) + 5*b5*mp.cos(5*t)
        return x + 1j * y, dx + 1j * dy
    else:
        raise ValueError(f"Unknown family: {family}")

def check_simple_encloses_zero(z, dz):
    """Explicit simplicity (no self-intersections), regularity (|dz|>0), and winding number +1 around 0."""
    N = len(z)
    if np.min(np.abs(z)) < 1e-6 or np.min(np.abs(dz)) < 1e-6:
        return False
    # Winding number around 0
    w0 = float(np.sum(np.angle(np.roll(z, -1) / z)) / (2.0 * np.pi))
    if abs(w0 - 1.0) > 0.1:
        return False
    # Fast segment-segment intersection check on 128-point subsample (or full N)
    # Use vectorized orientation test for non-adjacent edges
    step = max(1, N // 128)
    zs = z[::step]
    M = len(zs)
    x1 = np.real(zs)
    y1 = np.imag(zs)
    x2 = np.roll(x1, -1)
    y2 = np.roll(y1, -1)
    for i in range(M):
        # Check against j > i + 1 (excluding adjacent wrap-around)
        j_end = M - 1 if i == 0 else M
        if i + 2 >= j_end:
            continue
        ax, ay, bx, by = x1[i], y1[i], x2[i], y2[i]
        cx = x1[i+2:j_end]
        cy = y1[i+2:j_end]
        dx = x2[i+2:j_end]
        dy = y2[i+2:j_end]
        # Bounding box prefilter
        mask = (
            (np.maximum(ax, bx) >= np.minimum(cx, dx)) &
            (np.maximum(cx, dx) >= np.minimum(ax, bx)) &
            (np.maximum(ay, by) >= np.minimum(cy, dy)) &
            (np.maximum(cy, dy) >= np.minimum(ay, by))
        )
        if not np.any(mask):
            continue
        cx, cy, dx, dy = cx[mask], cy[mask], dx[mask], dy[mask]
        d1 = (bx - ax)*(cy - ay) - (by - ay)*(cx - ax)
        d2 = (bx - ax)*(dy - ay) - (by - ay)*(dx - ax)
        d3 = (dx - cx)*(ay - cy) - (dy - cy)*(ax - cx)
        d4 = (dx - cx)*(by - cy) - (dy - cy)*(bx - cx)
        if np.any(((d1 * d2) <= 0) & ((d3 * d4) <= 0)):
            return False
    return True

# ============================================================
# Find exact H6-negative interval (x0, x_star) on positive real axis
# ============================================================

def find_h6_negative_interval(c, beta, m, delta):
    """Find (x0, x_star) on positive real axis where Q(x) < 0 and E(x)/y0(x) < 0."""
    delta_crit, x0 = pc.find_delta_crit_and_x0(c, beta, m, delta)
    if delta >= delta_crit * 0.999:
        return None
    # Sample logarithmically spaced points x = x0 + eps for eps in [1e-5, 2.0]
    eps = np.geomspace(1e-5, 1.5, 400)
    xs = x0 + eps
    # Evaluate E/y0 on real axis using vectorized jets
    N = len(xs)
    z = xs.astype(np.complex128)
    deg = 9
    n = deg + 1
    zj = [np.zeros(N, dtype=np.complex128) for _ in range(n)]
    zj[0] = z
    zj[1] = np.ones(N, dtype=np.complex128)
    z2 = pc.np_j_mul(zj, zj)
    exp_term = pc.np_j_exp([-beta * x for x in z2])
    r = pc.np_j_mul([c * x for x in z2], exp_term)
    r[0] = r[0] + 1.0
    r_z = pc.np_j_dz(r)
    r_zz = pc.np_j_dz(r_z)
    rz2 = pc.np_j_mul(r_z, r_z)
    g2 = [x.copy() for x in rz2]
    g2[0] = g2[0] + 1.0
    g = pc.np_j_sqrt(g2, np.sqrt(g2[0]))

    L = n - 2
    r_L = r[:L]
    r2_L = pc.np_j_mul(r_L, r_L)
    inv_r2 = pc.np_j_inv(r2_L)
    g2_L = g2[:L]
    g4_L = pc.np_j_mul(g2_L, g2_L)
    term1 = [np.zeros(N, dtype=np.complex128) for _ in range(L)]
    term1[0] = np.full(N, delta - m*m, dtype=np.complex128)
    term2 = [(m*m) * x for x in inv_r2]
    term3 = pc.np_j_div(r_zz, [2.0 * x for x in pc.np_j_mul(g4_L, r_L)])
    term4 = pc.np_j_div(rz2[:L], [4.0 * x for x in pc.np_j_mul(g2_L, r2_L)])
    Q = [term1[i] + term2[i] + term3[i] - term4[i] for i in range(L)]

    # Keep only points before Q turns positive again (if there's a second real zero)
    q_real = np.real(Q[0])
    pos_idx = np.where(q_real >= 0)[0]
    if len(pos_idx) > 0:
        cut = pos_idx[0]
        if cut < 5:
            return None
        Q = [arr[:cut] for arr in Q]
        g = [arr[:cut] for arr in g]
        xs = xs[:cut]
        N = cut

    y0 = pc.np_j_sqrt(Q, np.sqrt(Q[0]))
    y0_p = pc.np_j_ds(y0, g)
    y1 = [-0.5 * x for x in pc.np_j_div(y0_p, y0)]
    y1_p = pc.np_j_ds(y1, g)
    y1_sq = pc.np_j_mul(y1, y1)
    y2 = [-0.5 * x for x in pc.np_j_div([y1_p[i] + y1_sq[i] for i in range(len(y1_p))], y0)]
    y2_p = pc.np_j_ds(y2, g)
    y1y2 = pc.np_j_mul(y1, y2)
    y3 = [-0.5 * x for x in pc.np_j_div([y2_p[i] + 2.0 * y1y2[i] for i in range(len(y2_p))], y0)]
    y3_p = pc.np_j_ds(y3, g)
    y1y3 = pc.np_j_mul(y1, y3)
    y2y2 = pc.np_j_mul(y2, y2)
    num4 = [y3_p[i] + 2.0 * y1y3[i] + y2y2[i] for i in range(len(y3_p))]
    y4 = [-0.5 * x for x in pc.np_j_div(num4, y0)]
    E0 = y0[0] + y2[0] + y4[0]
    ratio = np.real(E0 / y0[0])

    neg_idx = np.where(ratio < 0)[0]
    if len(neg_idx) == 0:
        return None
    # Find largest contiguous negative block starting from index 0
    pos_after = np.where(ratio > 0)[0]
    x_star = float(xs[pos_after[0]]) if len(pos_after) > 0 else float(xs[-1])
    return (x0, x_star)

# ============================================================
# Screen general loop for H1, H2, H3, H4 AND H6 < 0
# ============================================================

def screen_h6_failure(c, beta, m, delta, family, shape_params, N=512):
    t = np.linspace(0.0, 2.0 * np.pi, N, endpoint=False)
    z, dz = eval_loop_np(family, shape_params, t)
    dt = 2.0 * np.pi / N

    if not (np.all(np.isfinite(z)) and np.all(np.isfinite(dz))):
        return False, "NONFINITE", {}

    # Check simplicity & winding number 1 around 0
    if family == "fourier_xy":
        if not check_simple_encloses_zero(z, dz):
            return False, "NOT_SIMPLE", {}
    else:
        if np.min(np.abs(z)) < 1e-6 or np.min(np.abs(dz)) < 1e-6:
            return False, "NOT_SIMPLE", {}
        # Check radial R(t) > 0
        R = np.real(z * np.exp(-1j * t))
        if np.min(R) <= 1e-5:
            return False, "NOT_SIMPLE", {}

    x_plus = float(np.real(z[0]))
    if not (1e-4 < x_plus < 50.0) or abs(np.imag(z[0])) > 1e-10:
        return False, "BAD_XPLUS", {}

    # Continue g along [0, x_+]
    xs = np.linspace(0.0, x_plus, 65)
    ex = np.exp(-beta * xs * xs)
    r_ax = 1.0 + c * xs * xs * ex
    rz_ax = c * (2.0 * xs - 2.0 * beta * xs**3) * ex
    g2_ax = 1.0 + rz_ax * rz_ax
    if np.min(np.abs(r_ax)) < 1e-8 or np.min(np.abs(g2_ax)) < 1e-8:
        return False, "H1", {}
    g_start = pc.np_continue_sqrt(g2_ax.astype(np.complex128), start_val=1.0+0.0j)[-1]

    deg = 9
    n = deg + 1
    zj = [np.zeros(N, dtype=np.complex128) for _ in range(n)]
    zj[0] = z
    zj[1] = np.ones(N, dtype=np.complex128)
    z2 = pc.np_j_mul(zj, zj)
    exp_term = pc.np_j_exp([-beta * x for x in z2])
    r = pc.np_j_mul([c * x for x in z2], exp_term)
    r[0] = r[0] + 1.0
    r_z = pc.np_j_dz(r)
    r_zz = pc.np_j_dz(r_z)
    rz2 = pc.np_j_mul(r_z, r_z)
    g2 = [x.copy() for x in rz2]
    g2[0] = g2[0] + 1.0

    if not (np.all(np.isfinite(r[0])) and np.all(np.isfinite(g2[0]))):
        return False, "H1", {}
    if np.min(np.abs(r[0])) < 1e-6 or np.min(np.abs(g2[0])) < 1e-6:
        return False, "H1", {}
    w_r = float(np.sum(np.angle(np.roll(r[0], -1) / r[0])) / (2.0 * np.pi))
    w_g2 = float(np.sum(np.angle(np.roll(g2[0], -1) / g2[0])) / (2.0 * np.pi))
    if abs(w_r) > 0.2 or abs(w_g2) > 0.2:
        return False, "H1", {}

    g0_arr = pc.np_continue_sqrt(g2[0], start_val=g_start)
    g_end = np.sqrt(g2[0][0])
    if abs(-g_end - g0_arr[-1]) < abs(g_end - g0_arr[-1]):
        g_end = -g_end
    if abs(g_end - g0_arr[0]) > 1e-4 * abs(g0_arr[0]):
        return False, "H1", {}
    g = pc.np_j_sqrt(g2, g0_arr)

    L = n - 2
    r_L = r[:L]
    r2_L = pc.np_j_mul(r_L, r_L)
    inv_r2 = pc.np_j_inv(r2_L)
    g2_L = g2[:L]
    g4_L = pc.np_j_mul(g2_L, g2_L)
    term1 = [np.zeros(N, dtype=np.complex128) for _ in range(L)]
    term1[0] = np.full(N, delta - m*m, dtype=np.complex128)
    term2 = [(m*m) * x for x in inv_r2]
    term3 = pc.np_j_div(r_zz, [2.0 * x for x in pc.np_j_mul(g4_L, r_L)])
    term4 = pc.np_j_div(rz2[:L], [4.0 * x for x in pc.np_j_mul(g2_L, r2_L)])
    Q = [term1[i] + term2[i] + term3[i] - term4[i] for i in range(L)]

    if not np.all(np.isfinite(Q[0])) or np.min(np.abs(Q[0])) < 1e-6:
        return False, "H2", {}
    w_Q = float(np.sum(np.angle(np.roll(Q[0], -1) / Q[0])) / (2.0 * np.pi))
    if abs(w_Q - 2.0) > 0.2:
        return False, "H2", {}

    y0_0 = pc.np_continue_sqrt(Q[0], start_val=None)
    y0_end = np.sqrt(Q[0][0])
    if abs(-y0_end - y0_0[-1]) < abs(y0_end - y0_0[-1]):
        y0_end = -y0_end
    if abs(y0_end - y0_0[0]) > 1e-4 * abs(y0_0[0]):
        return False, "H2", {}

    y0 = pc.np_j_sqrt(Q, y0_0)
    y0_p = pc.np_j_ds(y0, g)
    y1 = [-0.5 * x for x in pc.np_j_div(y0_p, y0)]
    y1_p = pc.np_j_ds(y1, g)
    y1_sq = pc.np_j_mul(y1, y1)
    y2 = [-0.5 * x for x in pc.np_j_div([y1_p[i] + y1_sq[i] for i in range(len(y1_p))], y0)]
    y2_p = pc.np_j_ds(y2, g)
    y1y2 = pc.np_j_mul(y1, y2)
    y3 = [-0.5 * x for x in pc.np_j_div([y2_p[i] + 2.0 * y1y2[i] for i in range(len(y2_p))], y0)]
    y3_p = pc.np_j_ds(y3, g)
    y1y3 = pc.np_j_mul(y1, y3)
    y2y2 = pc.np_j_mul(y2, y2)
    num4 = [y3_p[i] + 2.0 * y1y3[i] + y2y2[i] for i in range(len(y3_p))]
    y4 = [-0.5 * x for x in pc.np_j_div(num4, y0)]
    E0 = y0[0] + y2[0] + y4[0]

    if not np.all(np.isfinite(E0)) or np.min(np.abs(E0)) < 1e-6:
        return False, "H3", {}

    h6 = E0[0] / y0[0][0]
    if np.real(h6) >= 0.0:
        return False, "H6_POS", {"h6": float(np.real(h6))}

    # Check H4: sign changes of h(t) = Re(E g dz/dt)
    h = np.real(E0 * g[0] * dz)
    changes = []
    for k in range(N):
        hk, hn = h[k], h[(k + 1) % N]
        if hk == 0.0:
            changes.append(t[k])
        elif (hk > 0 and hn < 0) or (hk < 0 and hn > 0):
            frac = abs(hk) / (abs(hk) + abs(hn))
            changes.append(t[k] + frac * dt)

    if len(changes) != 4:
        return False, f"H4_ntp={len(changes)}", {"n_tp": len(changes), "h6": float(np.real(h6)), "min_E": float(np.min(np.abs(E0)))}

    q_bounds = [(0.0, np.pi/2), (np.pi/2, np.pi), (np.pi, 1.5*np.pi), (1.5*np.pi, 2.0*np.pi)]
    for idx_q, (lo, hi) in enumerate(q_bounds):
        if not (lo + 1e-5 < changes[idx_q] < hi - 1e-5):
            return False, "H4_quad", {"n_tp": len(changes), "h6": float(np.real(h6))}

    return True, "CANDIDATE_H6_FAIL", {
        "h6": float(np.real(h6)),
        "min_E": float(np.min(np.abs(E0))),
        "t1": changes[0],
        "changes": changes,
    }


def dense_zoom_and_mp50_verify(c, beta, m, delta, family, shape_params):
    """
    Zoom densely on [0, pi/2] (4000 pts) and [0, 0.2] (2000 pts) in complex128,
    then verify at 50 digits in mpmath if it still has exactly 1 turning point in (0, pi/2)!
    """
    # Check dense grid on full [0, 2pi] with N=4096
    ok_4096, reason_4096, info_4096 = screen_h6_failure(c, beta, m, delta, family, shape_params, N=4096)
    if not ok_4096:
        return False, f"ZOOM4096_FAILED:{reason_4096}", info_4096

    # Ultra-fine zoom near t=0: t in [0, 0.15] with 2000 points
    ts = np.linspace(0.0, 0.15, 2000)
    z, dz = eval_loop_np(family, shape_params, ts)
    x_plus = float(np.real(z[0]))
    xs = np.linspace(0.0, x_plus, 65)
    ex = np.exp(-beta * xs * xs)
    rz_ax = c * (2.0 * xs - 2.0 * beta * xs**3) * ex
    g_start = pc.np_continue_sqrt((1.0 + rz_ax*rz_ax).astype(np.complex128), start_val=1.0+0.0j)[-1]

    N = len(ts)
    deg = 9
    n = deg + 1
    zj = [np.zeros(N, dtype=np.complex128) for _ in range(n)]
    zj[0] = z
    zj[1] = np.ones(N, dtype=np.complex128)
    z2 = pc.np_j_mul(zj, zj)
    exp_term = pc.np_j_exp([-beta * x for x in z2])
    r = pc.np_j_mul([c * x for x in z2], exp_term)
    r[0] = r[0] + 1.0
    r_z = pc.np_j_dz(r)
    r_zz = pc.np_j_dz(r_z)
    rz2 = pc.np_j_mul(r_z, r_z)
    g2 = [x.copy() for x in rz2]
    g2[0] = g2[0] + 1.0
    g = pc.np_j_sqrt(g2, pc.np_continue_sqrt(g2[0], start_val=g_start))

    L = n - 2
    r_L = r[:L]
    r2_L = pc.np_j_mul(r_L, r_L)
    inv_r2 = pc.np_j_inv(r2_L)
    g2_L = g2[:L]
    g4_L = pc.np_j_mul(g2_L, g2_L)
    term1 = [np.zeros(N, dtype=np.complex128) for _ in range(L)]
    term1[0] = np.full(N, delta - m*m, dtype=np.complex128)
    term2 = [(m*m) * x for x in inv_r2]
    term3 = pc.np_j_div(r_zz, [2.0 * x for x in pc.np_j_mul(g4_L, r_L)])
    term4 = pc.np_j_div(rz2[:L], [4.0 * x for x in pc.np_j_mul(g2_L, r2_L)])
    Q = [term1[i] + term2[i] + term3[i] - term4[i] for i in range(L)]
    y0 = pc.np_j_sqrt(Q, pc.np_continue_sqrt(Q[0], start_val=None))
    y0_p = pc.np_j_ds(y0, g)
    y1 = [-0.5 * x for x in pc.np_j_div(y0_p, y0)]
    y1_p = pc.np_j_ds(y1, g)
    y1_sq = pc.np_j_mul(y1, y1)
    y2 = [-0.5 * x for x in pc.np_j_div([y1_p[i] + y1_sq[i] for i in range(len(y1_p))], y0)]
    y2_p = pc.np_j_ds(y2, g)
    y1y2 = pc.np_j_mul(y1, y2)
    y3 = [-0.5 * x for x in pc.np_j_div([y2_p[i] + 2.0 * y1y2[i] for i in range(len(y2_p))], y0)]
    y3_p = pc.np_j_ds(y3, g)
    y1y3 = pc.np_j_mul(y1, y3)
    y2y2 = pc.np_j_mul(y2, y2)
    num4 = [y3_p[i] + 2.0 * y1y3[i] + y2y2[i] for i in range(len(y3_p))]
    y4 = [-0.5 * x for x in pc.np_j_div(num4, y0)]
    E0 = y0[0] + y2[0] + y4[0]
    h = np.real(E0 * g[0] * dz)
    sc_near0 = int(np.sum((h[:-1] * h[1:]) < 0))
    # Expected: 1 if t1 < 0.15, else 0
    expected_near0 = 1 if info_4096["t1"] < 0.15 else 0
    if sc_near0 != expected_near0:
        return False, f"ZOOM0_FAILED:sc={sc_near0}_vs_{expected_near0}", info_4096

    # 50-digit mpmath verification!
    with mp.workdps(50):
        cm = mp.mpf(repr(c))
        bm = mp.mpf(repr(beta))
        mm = mp.mpf(repr(m))
        dm = mp.mpf(repr(delta))
        N_mp = 512
        dt = 2 * mp.pi / N_mp
        z0, _ = eval_loop_mp(family, shape_params, mp.mpf(0))
        g_prev = pc.continue_g_from_origin(z0, cm, bm, steps=80)
        y0_prev = None
        grid = []
        for k in range(N_mp):
            tk = 2 * mp.pi * k / N_mp
            zk, dzk = eval_loop_mp(family, shape_params, tk)
            r, r_z, r_zz, g2, g, Q = pc.surface_jets(zk, cm, bm, mm, dm, deg=9, g_prev=g_prev)
            g_prev = g[0]
            w = pc.wkb_from_g_Q(g, Q, y0_prev=y0_prev)
            y0_prev = w["y0"]
            hk = mp.re(w["E"] * g[0] * dzk)
            grid.append({"t": tk, "z": zk, "dz": dzk, "r": r[0], "g2": g2[0], "Q": Q[0], "g": g[0], "w": w, "h": hk})

        # Winding numbers
        w_r = sum(mp.arg(grid[(k+1)%N_mp]["r"] / grid[k]["r"]) for k in range(N_mp)) / (2*mp.pi)
        w_g2 = sum(mp.arg(grid[(k+1)%N_mp]["g2"] / grid[k]["g2"]) for k in range(N_mp)) / (2*mp.pi)
        w_Q = sum(mp.arg(grid[(k+1)%N_mp]["Q"] / grid[k]["Q"]) for k in range(N_mp)) / (2*mp.pi)
        min_E = min(abs(pt["w"]["E"]) for pt in grid)
        h6_mp = grid[0]["w"]["E"] / grid[0]["w"]["y0"]
        # Count sign changes on N_mp
        brackets = []
        for k in range(N_mp):
            h0 = grid[k]["h"]
            h1 = grid[(k+1)%N_mp]["h"]
            if (h0 > 0 and h1 < 0) or (h0 < 0 and h1 > 0):
                brackets.append((grid[k]["t"], grid[(k+1)%N_mp]["t"] if k+1<N_mp else 2*mp.pi))
        if abs(w_r) > mp.mpf('0.05') or abs(w_g2) > mp.mpf('0.05') or abs(w_Q - 2) > mp.mpf('0.05') or len(brackets) != 4 or mp.re(h6_mp) >= 0:
            return False, f"MP50_FAILED:wR={float(w_r):.2f},wG2={float(w_g2):.2f},wQ={float(w_Q):.2f},ntp={len(brackets)}", {}

        # Compute sigma1, I0, I_tot, J_1..J_4
        def eval_at_mp(t_val):
            t_mod = t_val % (2*mp.pi)
            idx = int(mp.nint(t_mod / (2*mp.pi) * N_mp)) % N_mp
            zk, dzk = eval_loop_mp(family, shape_params, t_val)
            _, _, _, _, g, Q = pc.surface_jets(zk, cm, bm, mm, dm, deg=9, g_prev=grid[idx]["g"])
            w = pc.wkb_from_g_Q(g, Q, y0_prev=grid[idx]["w"]["y0"])
            return zk, dzk, w, mp.re(w["E"] * g[0] * dzk)

        # Root-find turning points
        tps = []
        tol_r = mp.mpf('1e-45')
        for a, b in brackets:
            lo, hi = a, b
            _, _, _, hlo = eval_at_mp(lo)
            _, _, _, hhi = eval_at_mp(hi)
            for _ in range(200):
                mid = (lo + hi) / 2
                _, _, _, hmid = eval_at_mp(mid)
                if abs(hi - lo) < tol_r or abs(hmid) < tol_r:
                    break
                if (hlo > 0 and hmid > 0) or (hlo < 0 and hmid < 0):
                    lo, hlo = mid, hmid
                else:
                    hi, hhi = mid, hmid
            tps.append((lo + hi) / 2)

        tmid1 = (tps[0] + tps[1]) / 2
        _, _, _, hmid1 = eval_at_mp(tmid1)
        sigma1 = 1 if hmid1 > 0 else -1

        int_y0 = sum(pt["w"]["y0"] * pt["g"] * pt["dz"] * dt for pt in grid)
        int_E = sum(pt["w"]["E"] * pt["g"] * pt["dz"] * dt for pt in grid)
        I0 = (mp.mpf(sigma1) / 2) * mp.re(int_y0)
        I_tot = (mp.mpf(sigma1) / 2) * mp.re(int_E)

        # Compute J_1, J_2 (64 GL nodes * 2 subpanels)
        nodes = pc.gl_nodes_simple(64)
        Js = []
        for j in range(4):
            ta = tps[j]
            tb = tps[(j+1)%4]
            if tb <= ta:
                tb += 2*mp.pi
            tot = mp.mpf(0)
            for s_idx in range(2):
                sa = ta + (tb - ta) * s_idx / 2
                sb = ta + (tb - ta) * (s_idx + 1) / 2
                mid = (sa + sb) / 2
                half = (sb - sa) / 2
                for x, wt in nodes:
                    _, dzk, wk, _ = eval_at_mp(mid + half * x)
                    tot += wt * half * abs(wk["rho"] / wk["E"]) * abs(wk["g"] * dzk)
            Js.append(tot)

        h5_holds = all(J < mp.log(3) for J in Js)
        out = {
            "w_r": float(w_r), "w_g2": float(w_g2), "w_Q": float(w_Q),
            "min_E": mp.nstr(min_E, 10),
            "h6_mp": mp.nstr(mp.re(h6_mp), 14),
            "h6_im": mp.nstr(mp.im(h6_mp), 6),
            "tps": [mp.nstr(tp, 12) for tp in tps],
            "sigma1": sigma1,
            "I0": mp.nstr(I0, 14),
            "I_tot": mp.nstr(I_tot, 14),
            "Js": [mp.nstr(J, 12) for J in Js],
            "h5_holds": h5_holds,
        }
        return True, "GENUINE_H6_FAIL_MP50", out


def main():
    t0 = time.time()
    rng = np.random.default_rng(SEED_H6)
    print(f"SQ1 H6-failure search starting | Seed: {SEED_H6}")
    print("Searching for simple symmetric closed curves enclosing 0 meeting H1-H4 with E(x_+)/y0(x_+) < 0")
    sys.stdout.flush()

    families = ["exp3", "exp5", "superellipse", "pinched_polar", "fourier_xy"]
    trials_per_family = 1500

    genuine_hits = []

    for fam in families:
        t_fam = time.time()
        stats = {"tried": 0, "no_interval": 0, "h6_neg_tested": 0, "h123_pass": 0, "h4_pass_512": 0, "mp50_genuine": 0}
        reasons = {}
        ntp_hist = {}

        for k in range(trials_per_family):
            stats["tried"] += 1
            # Sample (c, beta, m, delta) across box, focusing extra on smaller m where (x0, x_star) is wider
            c = float(rng.uniform(0.1, 3.0))
            beta = float(rng.uniform(0.2, 3.0))
            if k % 2 == 0:
                m = float(rng.uniform(5.0, 25.0))
            else:
                m = float(math.exp(rng.uniform(math.log(5.0), math.log(200.0))))

            delta_crit, _ = pc.find_delta_crit_and_x0(c, beta, m, 0.0)
            if delta_crit <= 0:
                delta = 0.0
            elif k % 4 == 0:
                delta = 0.0
            else:
                delta = float(rng.uniform(0.0, 0.95) * delta_crit)

            interval = find_h6_negative_interval(c, beta, m, delta)
            if interval is None:
                stats["no_interval"] += 1
                continue
            x0, x_star = interval
            # Pick x_+ strictly inside (x0, x_star) so H6 fails!
            u = float(rng.uniform(0.05, 0.95))
            x_plus = x0 + u * (x_star - x0)
            y_r = pc.find_imag_r_zero(c, beta)
            y_plus = y_r * float(rng.uniform(0.15, 0.90))

            if fam == "exp3":
                p2 = float(rng.uniform(-0.35, 0.35))
                ln_x = math.log(x_plus)
                ln_y = math.log(y_plus)
                p1 = 0.5 * (ln_x - ln_y)
                p0 = 0.5 * (ln_x + ln_y) - p2
                shape_params = (p0, p1, p2)
            elif fam == "exp5":
                p2 = float(rng.uniform(-0.45, 0.45))
                p3 = float(rng.uniform(-0.30, 0.30))
                p4 = float(rng.uniform(-0.25, 0.25))
                ln_x = math.log(x_plus)
                ln_y = math.log(y_plus)
                # x_+ = exp(p0 + p1 + p2 + p3 + p4), y_+ = exp(p0 - p1 + p2 - p3 + p4)
                p1 = 0.5 * (ln_x - ln_y) - p3
                p0 = 0.5 * (ln_x + ln_y) - p2 - p4
                shape_params = (p0, p1, p2, p3, p4)
            elif fam == "superellipse":
                q = int(rng.choice([1, 2, 3, 4]))
                shape_params = (x_plus, y_plus, q)
            elif fam == "pinched_polar":
                # R(t) = a + (b-a) sin^2 t + d1 sin^2(2t) + d2 sin^4(2t), a = x_plus, b = y_plus
                # Allow bulging out in quadrants (d1 > 0) or slight pinching (d1 < 0)
                d1 = float(rng.uniform(-0.3 * min(x_plus, y_plus), 1.5 * y_r))
                d2 = float(rng.uniform(-0.2 * min(x_plus, y_plus), 0.8 * y_r))
                shape_params = (x_plus, y_plus, d1, d2)
            elif fam == "fourier_xy":
                # x(0) = a1 + a3 + a5 = x_plus, y(pi/2) = b1 - b3 + b5 = y_plus
                a3 = float(rng.uniform(-0.25 * x_plus, 0.25 * x_plus))
                a5 = float(rng.uniform(-0.15 * x_plus, 0.15 * x_plus))
                a1 = x_plus - a3 - a5
                b3 = float(rng.uniform(-0.25 * y_plus, 0.25 * y_plus))
                b5 = float(rng.uniform(-0.15 * y_plus, 0.15 * y_plus))
                b1 = y_plus + b3 - b5
                shape_params = (a1, a3, a5, b1, b3, b5)

            stats["h6_neg_tested"] += 1
            ok, reason, info = screen_h6_failure(c, beta, m, delta, fam, shape_params, N=512)
            reasons[reason] = reasons.get(reason, 0) + 1
            if reason.startswith("H4") or ok:
                stats["h123_pass"] += 1
                if "n_tp" in info:
                    ntp_hist[info["n_tp"]] = ntp_hist.get(info["n_tp"], 0) + 1
            if ok:
                stats["h4_pass_512"] += 1
                if len(genuine_hits) < 10:
                    ok50, reason50, out50 = dense_zoom_and_mp50_verify(c, beta, m, delta, fam, shape_params)
                    print(f"  [HIT CHECK {fam} k={k}] {reason50} | params=({c:.5f},{beta:.5f},{m:.5f},{delta:.5f}) shape={shape_params}")
                    if ok50:
                        stats["mp50_genuine"] += 1
                        genuine_hits.append((fam, (c, beta, m, delta), shape_params, out50))
                        print(f"    MP50 VERIFIED: {out50}")
                    sys.stdout.flush()

        print(f"\n=== FAMILY: {fam} ({time.time() - t_fam:.2f}s) ===")
        print(f"  Stats: {stats}")
        print(f"  H4 turning-point count histogram (among H1-H3 & H6<0 passes): {dict(sorted(ntp_hist.items()))}")
        print(f"  Top reasons: {dict(sorted(reasons.items(), key=lambda kv: -kv[1])[:8])}")
        sys.stdout.flush()

    print("\n============================================================")
    print(f"TOTAL GENUINE H1-H4 LOOPS WITH H6 < 0 VERIFIED AT 50 DIGITS: {len(genuine_hits)}")
    for idx, (fam, p, sp, out) in enumerate(genuine_hits, start=1):
        print(f"  Hit #{idx}: family={fam}, (c,beta,m,delta)={p}, shape={sp}")
        print(f"    out={out}")
    print(f"Total H6-search runtime: {time.time() - t0:.2f}s")




# ============================================================
# Phase 2: Targeted dual-flip search (both E(x_+)/y0(x_+) < 0 AND E(i y_+)/y0(i y_+) < 0)
# ============================================================

def find_imag_h6_negative_interval(c, beta, m, delta):
    """Find interval (y_lo, y_hi) on (0, y_sing) where E(i y)/y0(i y) < 0."""
    y_r = pc.find_imag_r_zero(c, beta)
    # Also find smallest positive y where g^2(i y) = 0
    ys = np.linspace(1e-4, y_r * 0.9999, 2000)
    z = 1j * ys
    z2 = z * z
    ez = np.exp(-beta * z2)
    rz = c * (2*z - 2*beta*z2*z) * ez
    g2 = 1.0 + rz * rz
    # On imaginary axis, rz is purely imaginary, so g2 = 1 - |rz|^2 is real!
    g2_real = np.real(g2)
    neg_g2 = np.where(g2_real <= 0)[0]
    y_sing = float(ys[neg_g2[0]]) if len(neg_g2) > 0 else y_r
    if y_sing < 1e-3:
        return None

    # Sample densely approaching y_sing from below
    eps = np.geomspace(1e-5, 0.5 * y_sing, 400)
    y_test = y_sing - eps[::-1]
    y_test = y_test[y_test > 1e-4]
    N = len(y_test)
    if N < 10:
        return None
    z = 1j * y_test
    deg = 9
    n = deg + 1
    zj = [np.zeros(N, dtype=np.complex128) for _ in range(n)]
    zj[0] = z
    zj[1] = np.ones(N, dtype=np.complex128)
    z2 = pc.np_j_mul(zj, zj)
    exp_term = pc.np_j_exp([-beta * x for x in z2])
    r = pc.np_j_mul([c * x for x in z2], exp_term)
    r[0] = r[0] + 1.0
    r_z = pc.np_j_dz(r)
    r_zz = pc.np_j_dz(r_z)
    rz2 = pc.np_j_mul(r_z, r_z)
    g2 = [x.copy() for x in rz2]
    g2[0] = g2[0] + 1.0
    g = pc.np_j_sqrt(g2, np.sqrt(g2[0]))

    L = n - 2
    r_L = r[:L]
    r2_L = pc.np_j_mul(r_L, r_L)
    inv_r2 = pc.np_j_inv(r2_L)
    g2_L = g2[:L]
    g4_L = pc.np_j_mul(g2_L, g2_L)
    term1 = [np.zeros(N, dtype=np.complex128) for _ in range(L)]
    term1[0] = np.full(N, delta - m*m, dtype=np.complex128)
    term2 = [(m*m) * x for x in inv_r2]
    term3 = pc.np_j_div(r_zz, [2.0 * x for x in pc.np_j_mul(g4_L, r_L)])
    term4 = pc.np_j_div(rz2[:L], [4.0 * x for x in pc.np_j_mul(g2_L, r2_L)])
    Q = [term1[i] + term2[i] + term3[i] - term4[i] for i in range(L)]
    if np.any(np.real(Q[0]) <= 0):
        # keep only Q > 0
        mask = np.real(Q[0]) > 0
        if np.sum(mask) < 5:
            return None
        Q = [arr[mask] for arr in Q]
        g = [arr[mask] for arr in g]
        y_test = y_test[mask]

    y0 = pc.np_j_sqrt(Q, np.sqrt(Q[0]))
    y0_p = pc.np_j_ds(y0, g)
    y1 = [-0.5 * x for x in pc.np_j_div(y0_p, y0)]
    y1_p = pc.np_j_ds(y1, g)
    y1_sq = pc.np_j_mul(y1, y1)
    y2 = [-0.5 * x for x in pc.np_j_div([y1_p[i] + y1_sq[i] for i in range(len(y1_p))], y0)]
    y2_p = pc.np_j_ds(y2, g)
    y1y2 = pc.np_j_mul(y1, y2)
    y3 = [-0.5 * x for x in pc.np_j_div([y2_p[i] + 2.0 * y1y2[i] for i in range(len(y2_p))], y0)]
    y3_p = pc.np_j_ds(y3, g)
    y1y3 = pc.np_j_mul(y1, y3)
    y2y2 = pc.np_j_mul(y2, y2)
    num4 = [y3_p[i] + 2.0 * y1y3[i] + y2y2[i] for i in range(len(y3_p))]
    y4 = [-0.5 * x for x in pc.np_j_div(num4, y0)]
    E0 = y0[0] + y2[0] + y4[0]
    ratio = np.real(E0 / y0[0])
    neg = np.where(ratio < 0)[0]
    if len(neg) == 0:
        return None
    return (float(y_test[neg[0]]), float(y_test[neg[-1]]), float(y_sing))


def run_phase2_dual_flip():
    t0 = time.time()
    rng = np.random.default_rng(SEED_H6 + 100)
    print("\n============================================================")
    print("PHASE 2: TARGETED DUAL-FLIP SEARCH (E(x_+)/y0(x_+) < 0 AND E(i y_+)/y0(i y_+) < 0)")
    print("============================================================")
    sys.stdout.flush()

    families = ["exp3", "exp5", "superellipse", "pinched_polar", "fourier_xy"]
    trials_per_family = 1000
    dual_hits = []

    for fam in families:
        t_fam = time.time()
        stats = {"tried": 0, "both_intervals": 0, "h123_pass": 0, "h4_pass_512": 0, "mp50_genuine": 0}
        ntp_hist = {}

        for k in range(trials_per_family):
            stats["tried"] += 1
            c = float(rng.uniform(0.1, 3.0))
            beta = float(rng.uniform(0.2, 3.0))
            m = float(rng.uniform(5.0, 25.0)) if k % 2 == 0 else float(math.exp(rng.uniform(math.log(5.0), math.log(200.0))))
            delta_crit, _ = pc.find_delta_crit_and_x0(c, beta, m, 0.0)
            delta = 0.0 if (delta_crit <= 0 or k % 4 == 0) else float(rng.uniform(0.0, 0.95) * delta_crit)

            ix = find_h6_negative_interval(c, beta, m, delta)
            iy = find_imag_h6_negative_interval(c, beta, m, delta)
            if ix is None or iy is None:
                continue
            stats["both_intervals"] += 1
            x0, x_star = ix
            y_lo, y_hi, y_sing = iy
            x_plus = x0 + float(rng.uniform(0.05, 0.95)) * (x_star - x0)
            y_plus = y_lo + float(rng.uniform(0.05, 0.95)) * (y_hi - y_lo)

            if fam == "exp3":
                p2 = float(rng.uniform(-0.30, 0.30))
                ln_x, ln_y = math.log(x_plus), math.log(y_plus)
                p1 = 0.5 * (ln_x - ln_y)
                p0 = 0.5 * (ln_x + ln_y) - p2
                shape_params = (p0, p1, p2)
            elif fam == "exp5":
                p2 = float(rng.uniform(-0.35, 0.35))
                p3 = float(rng.uniform(-0.25, 0.25))
                p4 = float(rng.uniform(-0.20, 0.20))
                ln_x, ln_y = math.log(x_plus), math.log(y_plus)
                p1 = 0.5 * (ln_x - ln_y) - p3
                p0 = 0.5 * (ln_x + ln_y) - p2 - p4
                shape_params = (p0, p1, p2, p3, p4)
            elif fam == "superellipse":
                q = int(rng.choice([1, 2, 3, 4]))
                shape_params = (x_plus, y_plus, q)
            elif fam == "pinched_polar":
                d1 = float(rng.uniform(-0.2 * min(x_plus, y_plus), 1.0 * y_sing))
                d2 = float(rng.uniform(-0.15 * min(x_plus, y_plus), 0.5 * y_sing))
                shape_params = (x_plus, y_plus, d1, d2)
            elif fam == "fourier_xy":
                a3 = float(rng.uniform(-0.2 * x_plus, 0.2 * x_plus))
                a5 = float(rng.uniform(-0.1 * x_plus, 0.1 * x_plus))
                a1 = x_plus - a3 - a5
                b3 = float(rng.uniform(-0.2 * y_plus, 0.2 * y_plus))
                b5 = float(rng.uniform(-0.1 * y_plus, 0.1 * y_plus))
                b1 = y_plus + b3 - b5
                shape_params = (a1, a3, a5, b1, b3, b5)

            ok, reason, info = screen_h6_failure(c, beta, m, delta, fam, shape_params, N=512)
            if reason.startswith("H4") or ok:
                stats["h123_pass"] += 1
                if "n_tp" in info:
                    ntp_hist[info["n_tp"]] = ntp_hist.get(info["n_tp"], 0) + 1
            if ok:
                stats["h4_pass_512"] += 1
                if len(dual_hits) < 10:
                    ok50, reason50, out50 = dense_zoom_and_mp50_verify(c, beta, m, delta, fam, shape_params)
                    print(f"  [DUAL-FLIP HIT {fam} k={k}] {reason50} | params=({c:.5f},{beta:.5f},{m:.5f},{delta:.5f}) shape={shape_params}")
                    if ok50:
                        stats["mp50_genuine"] += 1
                        dual_hits.append((fam, (c, beta, m, delta), shape_params, out50))
                        print(f"    MP50 VERIFIED: {out50}")
                    sys.stdout.flush()

        print(f"\n=== PHASE 2 FAMILY: {fam} ({time.time() - t_fam:.2f}s) ===")
        print(f"  Stats: {stats}")
        print(f"  H4 turning-point count histogram: {dict(sorted(ntp_hist.items()))}")
        sys.stdout.flush()

    print(f"\nPHASE 2 GENUINE H1-H4 LOOPS WITH H6 < 0 VERIFIED AT 50 DIGITS: {len(dual_hits)} ({time.time()-t0:.2f}s)")

if __name__ == "__main__":
    main()
    run_phase2_dual_flip()
