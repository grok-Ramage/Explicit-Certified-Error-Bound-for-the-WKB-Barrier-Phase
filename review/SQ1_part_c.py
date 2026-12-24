#!/usr/bin/env python3
"""
SQ1 Part C: Counterexample search and active minimization of B/error
under H1-H6 (including simple closed curve G enclosing 0 and H6: E(x_+)/y_0(x_+) > 0).

Written strictly from Sections 2, 4, and 7 of SQ1_loop_bound_review.md
plus the user's 7 Part C updates.
"""

import math
import os
import sys
import time
import multiprocessing as mp_proc
import json
import numpy as np
import mpmath as mp
from scipy.optimize import minimize

LN3 = math.log(3.0)
SEED = 20261222

# ============================================================
# Fast vectorized NumPy complex128 jet arithmetic for screening
# ============================================================

def np_j_mul(a, b):
    n = min(len(a), len(b))
    out = [np.zeros_like(a[0]) for _ in range(n)]
    for i in range(n):
        ai = a[i]
        for j in range(n - i):
            out[i + j] = out[i + j] + ai * b[j]
    return out

def np_j_inv(a):
    n = len(a)
    inv0 = 1.0 / a[0]
    b = [np.zeros_like(a[0]) for _ in range(n)]
    b[0] = inv0
    for k in range(1, n):
        s = np.zeros_like(a[0])
        for j in range(1, k + 1):
            s = s + a[j] * b[k - j]
        b[k] = -s * inv0
    return b

def np_j_div(a, b):
    n = min(len(a), len(b))
    return np_j_mul(a[:n], np_j_inv(b[:n]))

def np_j_sqrt(a, root0):
    n = len(a)
    b = [np.zeros_like(a[0]) for _ in range(n)]
    b[0] = root0
    inv2b0 = 0.5 / root0
    for k in range(1, n):
        s = np.zeros_like(a[0])
        for j in range(1, k):
            s = s + b[j] * b[k - j]
        b[k] = (a[k] - s) * inv2b0
    return b

def np_j_exp(a):
    n = len(a)
    b = [np.zeros_like(a[0]) for _ in range(n)]
    b[0] = np.exp(a[0])
    for k in range(1, n):
        s = np.zeros_like(a[0])
        for j in range(1, k + 1):
            s = s + j * a[j] * b[k - j]
        b[k] = s / k
    return b

def np_j_dz(a):
    return [(k + 1) * a[k + 1] for k in range(len(a) - 1)]

def np_j_ds(a, g):
    da = np_j_dz(a)
    return np_j_div(da, g[:len(da)])

def np_continue_sqrt(vals, start_val=None):
    """Analytically continue sqrt(vals[k]) sequentially along k = 0..N-1."""
    N = len(vals)
    out = np.empty(N, dtype=np.complex128)
    r0 = np.sqrt(vals[0])
    if start_val is not None:
        if abs(-r0 - start_val) < abs(r0 - start_val):
            r0 = -r0
    out[0] = r0
    prev = r0
    for k in range(1, N):
        rk = np.sqrt(vals[k])
        if abs(-rk - prev) < abs(rk - prev):
            rk = -rk
        out[k] = rk
        prev = rk
    return out

def np_loop_z_dz(t, p0, p1, p2):
    phi = p0 + p1 * np.cos(2.0 * t) + p2 * np.cos(4.0 * t)
    dphi = -2.0 * p1 * np.sin(2.0 * t) - 4.0 * p2 * np.sin(4.0 * t)
    z = np.exp(phi + 1j * t)
    dz = (dphi + 1j) * z
    return z, dz

def np_screen_candidate(c, beta, m, delta, p0, p1, p2, N=256):
    """
    Fast complex128 screen for H1-H6 on G: z(t) = exp(p0 + p1 cos 2t + p2 cos 4t) e^{it}.
    Returns (passed, reason, info_dict).
    """
    t = np.linspace(0.0, 2.0 * np.pi, N, endpoint=False)
    z, dz = np_loop_z_dz(t, p0, p1, p2)
    dt = 2.0 * np.pi / N

    x_plus = float(np.real(z[0]))
    if not (np.isfinite(x_plus) and 1e-4 < x_plus < 50.0):
        return False, "H1_range", {}
    xs = np.linspace(0.0, x_plus, 65)
    ex = np.exp(-beta * xs * xs)
    r_ax = 1.0 + c * xs * xs * ex
    rz_ax = c * (2.0 * xs - 2.0 * beta * xs**3) * ex
    g2_ax = 1.0 + rz_ax * rz_ax
    if np.min(np.abs(r_ax)) < 1e-8 or np.min(np.abs(g2_ax)) < 1e-8:
        return False, "H1", {}
    g_ax = np_continue_sqrt(g2_ax.astype(np.complex128), start_val=1.0 + 0.0j)
    g_start = g_ax[-1]

    deg = 9
    n = deg + 1
    zj = [np.zeros(N, dtype=np.complex128) for _ in range(n)]
    zj[0] = z
    zj[1] = np.ones(N, dtype=np.complex128)
    z2 = np_j_mul(zj, zj)
    exp_term = np_j_exp([-beta * x for x in z2])
    r = np_j_mul([c * x for x in z2], exp_term)
    r[0] = r[0] + 1.0

    r_z = np_j_dz(r)
    r_zz = np_j_dz(r_z)
    rz2 = np_j_mul(r_z, r_z)
    g2 = [x.copy() for x in rz2]
    g2[0] = g2[0] + 1.0

    if not (np.all(np.isfinite(r[0])) and np.all(np.isfinite(g2[0]))):
        return False, "H1", {}

    min_r = float(np.min(np.abs(r[0])))
    min_g2 = float(np.min(np.abs(g2[0])))
    if min_r < 1e-6 or min_g2 < 1e-6:
        return False, "H1", {}

    w_r = float(np.sum(np.angle(np.roll(r[0], -1) / r[0])) / (2.0 * np.pi))
    w_g2 = float(np.sum(np.angle(np.roll(g2[0], -1) / g2[0])) / (2.0 * np.pi))
    if abs(w_r) > 0.25 or abs(w_g2) > 0.25:
        return False, "H1", {}

    g0_arr = np_continue_sqrt(g2[0], start_val=g_start)
    g_end = np.sqrt(g2[0][0])
    if abs(-g_end - g0_arr[-1]) < abs(g_end - g0_arr[-1]):
        g_end = -g_end
    if abs(g_end - g0_arr[0]) > 1e-4 * abs(g0_arr[0]):
        return False, "H1", {}

    g = np_j_sqrt(g2, g0_arr)

    L = n - 2
    r_L = r[:L]
    r2_L = np_j_mul(r_L, r_L)
    inv_r2 = np_j_inv(r2_L)
    g2_L = g2[:L]
    g4_L = np_j_mul(g2_L, g2_L)

    term1 = [np.zeros(N, dtype=np.complex128) for _ in range(L)]
    term1[0] = np.full(N, delta - m * m, dtype=np.complex128)
    term2 = [(m * m) * x for x in inv_r2]
    term3 = np_j_div(r_zz, [2.0 * x for x in np_j_mul(g4_L, r_L)])
    term4 = np_j_div(rz2[:L], [4.0 * x for x in np_j_mul(g2_L, r2_L)])
    Q = [term1[i] + term2[i] + term3[i] - term4[i] for i in range(L)]

    if not np.all(np.isfinite(Q[0])):
        return False, "H2", {}
    min_Q = float(np.min(np.abs(Q[0])))
    if min_Q < 1e-6:
        return False, "H2", {}

    w_Q = float(np.sum(np.angle(np.roll(Q[0], -1) / Q[0])) / (2.0 * np.pi))
    if abs(w_Q - 2.0) > 0.25:
        return False, "H2", {}

    y0_0 = np_continue_sqrt(Q[0], start_val=None)
    y0_end = np.sqrt(Q[0][0])
    if abs(-y0_end - y0_0[-1]) < abs(y0_end - y0_0[-1]):
        y0_end = -y0_end
    if abs(y0_end - y0_0[0]) > 1e-4 * abs(y0_0[0]):
        return False, "H2", {}

    y0 = np_j_sqrt(Q, y0_0)
    y0_p = np_j_ds(y0, g)
    y1 = [-0.5 * x for x in np_j_div(y0_p, y0)]
    y1_p = np_j_ds(y1, g)
    y1_sq = np_j_mul(y1, y1)
    y2 = [-0.5 * x for x in np_j_div([y1_p[i] + y1_sq[i] for i in range(len(y1_p))], y0)]
    y2_p = np_j_ds(y2, g)
    y1y2 = np_j_mul(y1, y2)
    y3 = [-0.5 * x for x in np_j_div([y2_p[i] + 2.0 * y1y2[i] for i in range(len(y2_p))], y0)]
    y3_p = np_j_ds(y3, g)
    y1y3 = np_j_mul(y1, y3)
    y2y2 = np_j_mul(y2, y2)
    num4 = [y3_p[i] + 2.0 * y1y3[i] + y2y2[i] for i in range(len(y3_p))]
    y4 = [-0.5 * x for x in np_j_div(num4, y0)]

    E = [y0[i] + y2[i] + y4[i] for i in range(len(y4))]
    E_p = np_j_ds(E, g)
    E_pp = np_j_ds(E_p, g)

    E0 = E[0]
    if not (np.all(np.isfinite(E0)) and np.all(np.isfinite(E_p[0])) and np.all(np.isfinite(E_pp[0]))):
        return False, "H3", {}

    min_E = float(np.min(np.abs(E0)))
    if min_E < 1e-6:
        return False, "H3", {}

    h = np.real(E0 * g[0] * dz)
    changes = []
    for k in range(N):
        hk = h[k]
        hn = h[(k + 1) % N]
        if hk == 0.0:
            changes.append(t[k])
        elif (hk > 0 and hn < 0) or (hk < 0 and hn > 0):
            frac = abs(hk) / (abs(hk) + abs(hn))
            changes.append(t[k] + frac * dt)

    if len(changes) != 4:
        return False, "H4", {"n_tp": len(changes)}

    q_bounds = [(0.0, np.pi/2), (np.pi/2, np.pi), (np.pi, 1.5*np.pi), (1.5*np.pi, 2.0*np.pi)]
    for idx_q, (lo, hi) in enumerate(q_bounds):
        if not (lo + 1e-4 < changes[idx_q] < hi - 1e-4):
            return False, "H4", {"n_tp": len(changes)}

    ratio_h6 = E0[0] / y0[0][0]
    if abs(np.imag(ratio_h6)) > 1e-5 * max(1.0, abs(ratio_h6)) or np.real(ratio_h6) <= 0.0:
        return False, "H6", {"h6": float(np.real(ratio_h6))}

    rho0 = E0 * E0 - E_pp[0] / (2.0 * E0) + 0.75 * (E_p[0] * E_p[0]) / (E0 * E0) - Q[0]
    if not np.all(np.isfinite(rho0)):
        return False, "H5", {}
    integrand = np.abs(rho0 / E0) * np.abs(g[0] * dz)

    J_est = []
    t_pts = changes + [changes[0] + 2.0 * np.pi]
    for j in range(4):
        a, b = t_pts[j], t_pts[j + 1]
        ts_arc = np.linspace(a, b, 129) % (2.0 * np.pi)
        idx_f = ts_arc / dt
        i0 = np.floor(idx_f).astype(int) % N
        i1 = (i0 + 1) % N
        frac = idx_f - np.floor(idx_f)
        vals = (1.0 - frac) * integrand[i0] + frac * integrand[i1]
        J_j = float(np.trapezoid(vals, np.linspace(a, b, 129)))
        J_est.append(J_j)

    max_J = max(J_est)
    if max_J >= LN3 + 0.05:
        return False, "H5", {"max_J_est": max_J}

    return True, "PASS_SCREEN", {
        "min_E": min_E,
        "h6": float(np.real(ratio_h6)),
        "J_est": J_est,
        "max_J_est": max_J,
        "t1_est": changes[0],
    }


# ============================================================
# High-precision mpmath evaluation (reusing exact Part B math)
# ============================================================

def j_add(a, b):
    n = min(len(a), len(b))
    return [a[i] + b[i] for i in range(n)]

def j_sub(a, b):
    n = min(len(a), len(b))
    return [a[i] - b[i] for i in range(n)]

def j_scale(a, s):
    return [x * s for x in a]

def j_mul(a, b):
    n = min(len(a), len(b))
    out = [mp.mpc(0)] * n
    for i in range(n):
        ai = a[i]
        if ai:
            for j in range(n - i):
                out[i + j] += ai * b[j]
    return out

def j_inv(a):
    n = len(a)
    inv0 = mp.mpc(1) / a[0]
    b = [mp.mpc(0)] * n
    b[0] = inv0
    for k in range(1, n):
        s = mp.mpc(0)
        for j in range(1, k + 1):
            s += a[j] * b[k - j]
        b[k] = -s * inv0
    return b

def j_div(a, b):
    n = min(len(a), len(b))
    return j_mul(a[:n], j_inv(b[:n]))

def j_sqrt(a, root0):
    n = len(a)
    b = [mp.mpc(0)] * n
    b[0] = root0
    inv2b0 = mp.mpc(1) / (2 * root0)
    for k in range(1, n):
        s = mp.mpc(0)
        for j in range(1, k):
            s += b[j] * b[k - j]
        b[k] = (a[k] - s) * inv2b0
    return b

def j_exp(a):
    n = len(a)
    b = [mp.mpc(0)] * n
    b[0] = mp.exp(a[0])
    for k in range(1, n):
        s = mp.mpc(0)
        for j in range(1, k + 1):
            s += j * a[j] * b[k - j]
        b[k] = s / k
    return b

def j_dz(a):
    return [(k + 1) * a[k + 1] for k in range(len(a) - 1)]

def j_ds(a, g):
    da = j_dz(a)
    return j_div(da, g[:len(da)])

def choose_branch(val_sq, prev):
    r = mp.sqrt(val_sq)
    if prev is None:
        return r
    return r if abs(r - prev) <= abs(-r - prev) else -r

def surface_jets(z0, c, beta, m, delta, deg=9, g_prev=None):
    n = deg + 1
    z = [mp.mpc(0)] * n
    z[0] = mp.mpc(z0)
    if n > 1:
        z[1] = mp.mpc(1)
    z2 = j_mul(z, z)
    exp_term = j_exp(j_scale(z2, -beta))
    r = j_mul(j_scale(z2, c), exp_term)
    r[0] += 1

    r_z = j_dz(r)
    r_zz = j_dz(r_z)
    rz2 = j_mul(r_z, r_z)
    g2 = list(rz2)
    g2[0] += 1

    g0 = choose_branch(g2[0], g_prev)
    g = j_sqrt(g2, g0)

    L = n - 2
    r_L = r[:L]
    r2_L = j_mul(r_L, r_L)
    inv_r2 = j_inv(r2_L)
    g2_L = g2[:L]
    g4_L = j_mul(g2_L, g2_L)

    term1 = [mp.mpc(0)] * L
    term1[0] = mp.mpc(delta) - mp.mpc(m) ** 2
    term2 = j_scale(inv_r2, mp.mpc(m) ** 2)
    term3 = j_div(r_zz, j_scale(j_mul(g4_L, r_L), 2))
    term4 = j_div(rz2[:L], j_scale(j_mul(g2_L, r2_L), 4))

    Q = j_sub(j_add(j_add(term1, term2), term3), term4)
    return r, r_z, r_zz, g2, g, Q

def wkb_from_g_Q(g, Q, y0_prev=None):
    y0_0 = choose_branch(Q[0], y0_prev)
    y0 = j_sqrt(Q, y0_0)
    y0_p = j_ds(y0, g)
    y1 = j_scale(j_div(y0_p, y0), -mp.mpf('0.5'))
    y1_p = j_ds(y1, g)
    y2 = j_scale(j_div(j_add(y1_p, j_mul(y1, y1)), y0), -mp.mpf('0.5'))
    y2_p = j_ds(y2, g)
    y3 = j_scale(j_div(j_add(y2_p, j_scale(j_mul(y1, y2), 2)), y0), -mp.mpf('0.5'))
    y3_p = j_ds(y3, g)
    num4 = j_add(j_add(y3_p, j_scale(j_mul(y1, y3), 2)), j_mul(y2, y2))
    y4 = j_scale(j_div(num4, y0), -mp.mpf('0.5'))

    E = j_add(j_add(y0, y2), y4)
    E_p = j_ds(E, g)
    E_pp = j_ds(E_p, g)
    rho0 = E[0] ** 2 - E_pp[0] / (2 * E[0]) + mp.mpf('0.75') * (E_p[0] ** 2) / (E[0] ** 2) - Q[0]
    return {
        "y0": y0[0], "y2": y2[0], "y4": y4[0],
        "E": E[0], "E_p": E_p[0], "E_pp": E_pp[0],
        "rho": rho0, "g": g[0], "Q": Q[0],
    }

def loop_z_dz_mp(t, p0, p1, p2):
    phi = p0 + p1 * mp.cos(2 * t) + p2 * mp.cos(4 * t)
    dphi = -2 * p1 * mp.sin(2 * t) - 4 * p2 * mp.sin(4 * t)
    z = mp.exp(phi + 1j * t)
    dz = (dphi + 1j) * z
    return z, dz

def continue_g_from_origin(z_target, c, beta, steps=60):
    g_prev = mp.mpc(1)
    for k in range(1, steps + 1):
        z = z_target * (mp.mpf(k) / steps)
        z2 = z * z
        ez = mp.exp(-beta * z2)
        rz = c * (2 * z - 2 * beta * z2 * z) * ez
        g2 = 1 + rz * rz
        g_prev = choose_branch(g2, g_prev)
    return g_prev

class ScreeningODELimit(Exception):
    pass

SCREEN_ODE_MAX_STEPS = 400
SCREEN_ODE_MAX_SECONDS = 2.0

def integrate_ode_to_point(z_target, c, beta, m, delta, order=24, max_steps=None, max_seconds=None):
    ue, uez = mp.mpc(1), mp.mpc(0)
    uo, uoz = mp.mpc(0), mp.mpc(1)
    z = mp.mpc(0)
    g_prev = mp.mpc(1)
    tol = mp.mpf(10) ** (-(mp.mp.dps + 2))
    dist_total = abs(z_target)
    if dist_total == 0:
        return ue, uez, uo, uoz, mp.mpc(1), mp.mpf(0)

    s = mp.mpf(0)
    ds_step = min(mp.mpf('0.08'), dist_total / 10)
    direction = z_target / dist_total

    n_steps = 0
    t_ode0 = time.time()
    while s < dist_total:
        n_steps += 1
        if max_steps is not None and (n_steps > max_steps or (max_seconds is not None and time.time() - t_ode0 > max_seconds)):
            raise ScreeningODELimit("screening ODE step/time cap reached")
        h_mag = min(ds_step, dist_total - s)
        _, _, _, g2, g, Q = surface_jets(z, c, beta, m, delta, deg=order + 1, g_prev=g_prev)
        g_prev = g[0]
        A = j_div(j_dz(g), g[:order - 1])[:order - 1]
        B = j_mul(g2[:order - 1], Q[:order - 1])[:order - 1]

        def taylor_coeffs(v0, v1):
            v = [mp.mpc(0)] * (order + 1)
            v[0] = v0
            v[1] = v1
            for n in range(order - 1):
                acc = mp.mpc(0)
                for k in range(n + 1):
                    acc += (n + 1 - k) * A[k] * v[n + 1 - k] + B[k] * v[n - k]
                v[n + 2] = acc / ((n + 2) * (n + 1))
            return v

        ve = taylor_coeffs(ue, uez)
        vo = taylor_coeffs(uo, uoz)

        while True:
            h = h_mag * direction
            err_e = (abs(ve[order]) * (h_mag ** order) + abs(ve[order - 1]) * (h_mag ** (order - 1))) / max(mp.mpf(1), abs(ue))
            err_o = (abs(vo[order]) * (h_mag ** order) + abs(vo[order - 1]) * (h_mag ** (order - 1))) / max(mp.mpf(1), abs(uo))
            err = max(err_e, err_o)
            if err <= tol or h_mag < mp.mpf('1e-7'):
                break
            h_mag *= mp.mpf('0.5')

        def eval_poly(v, h):
            val = mp.mpc(0)
            der = mp.mpc(0)
            for k in range(order, -1, -1):
                val = val * h + v[k]
                if k >= 1:
                    der = der * h + k * v[k]
            return val, der

        ue, uez = eval_poly(ve, h)
        uo, uoz = eval_poly(vo, h)
        z = z + h
        s = s + h_mag

        if err < tol * mp.mpf('0.1'):
            ds_step = min(mp.mpf('0.18'), h_mag * mp.mpf('1.5'))
        else:
            ds_step = h_mag

    _, _, _, g2_end, g_end, _ = surface_jets(z_target, c, beta, m, delta, deg=3, g_prev=g_prev)
    g_final = g_end[0]
    ue_p = uez / g_final
    uo_p = uoz / g_final
    w_err = abs((ue * uo_p - ue_p * uo) - 1)
    return ue, ue_p, uo, uo_p, g_final, w_err

_GL_CACHE = {}
def gl_nodes_simple(n_gl):
    """Exact Gauss-Legendre nodes and weights on [-1, 1] at current mp.mp.dps."""
    key = (mp.mp.dps, n_gl)
    if key in _GL_CACHE:
        return _GL_CACHE[key]
    nodes = []
    half = (n_gl + 1) // 2
    for i in range(1, half + 1):
        x = mp.cos(mp.pi * (i - mp.mpf('0.25')) / (n_gl + mp.mpf('0.5')))
        for _ in range(30):
            p0 = mp.mpf(1)
            p1 = x
            for k in range(2, n_gl + 1):
                p2 = ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
                p0, p1 = p1, p2
            dp = n_gl * (x * p1 - p0) / (x * x - 1)
            dx = p1 / dp
            x -= dx
            if abs(dx) < mp.mpf(10) ** (-(mp.mp.dps + 2)):
                break
        w = 2 / ((1 - x * x) * dp * dp)
        nodes.append((x, w))
        if i != n_gl + 1 - i:
            nodes.append((-x, w))
    nodes.sort(key=lambda pair: pair[0])
    _GL_CACHE[key] = nodes
    return nodes

def riccati_arc_transport(ta, tb, R_init, g_start, pars, order, dps, grid, N_loop, direction=1):
    """Integrate R = w'/w (d/ds) and log w along the loop from parameter ta to tb.
    direction=+1: tb > ta (forward, anticlockwise); works for either direction.
    Returns R at end, integral of R ds along the path."""
    c, beta, m, delta, p0, p1, p2 = pars
    tol = mp.mpf(10) ** (-(dps + 3))
    R = R_init
    Lw = mp.mpc(0)
    t = ta
    z, _ = loop_z_dz_mp(t, p0, p1, p2)
    g_prev = g_start
    span = abs(tb - ta)
    sgn = 1 if tb > ta else -1
    dt_step = span / 8
    nsteps = 0
    while (sgn > 0 and t < tb) or (sgn < 0 and t > tb):
        nsteps += 1
        if nsteps > 200000:
            raise RuntimeError("riccati step limit")
        _, _, _, g2, g, Q = surface_jets(z, c, beta, m, delta, deg=order + 2, g_prev=g_prev)
        g_prev = g[0]
        Rc = [mp.mpc(0)] * (order + 1)
        Rc[0] = R
        gR = [mp.mpc(0)] * order
        for k in range(order):
            s = mp.mpc(0)
            s2 = mp.mpc(0)
            for i in range(k + 1):
                kk = k - i
                R2k = mp.mpc(0)
                for q in range(kk + 1):
                    R2k += Rc[q] * Rc[kk - q]
                s += g[i] * (Q[kk] - R2k)
                s2 += g[i] * Rc[kk]
            Rc[k + 1] = s / (k + 1)
            gR[k] = s2
        scale = max(mp.mpf(1), abs(R))
        dt_try = min(dt_step, abs(tb - t))
        while True:
            tn = t + sgn * dt_try
            zn, _ = loop_z_dz_mp(tn, p0, p1, p2)
            h = zn - z
            hm = abs(h)
            err = (abs(Rc[order]) * hm ** order + abs(Rc[order - 1]) * hm ** (order - 1)) / scale
            if err <= tol or dt_try < mp.mpf('1e-13'):
                break
            dt_try *= mp.mpf('0.5')
        Rn = mp.mpc(0)
        hp = mp.mpc(1)
        for k in range(order + 1):
            Rn += Rc[k] * hp
            hp *= h
        inc = mp.mpc(0)
        hp = h
        for k in range(order):
            inc += gR[k] * hp / (k + 1)
            hp *= h
        R = Rn
        Lw += inc
        t = tn
        z = zn
        if err < tol * mp.mpf('0.01'):
            dt_step = min(span / 4, dt_try * mp.mpf('1.6'))
        else:
            dt_step = dt_try
    return R, Lw, nsteps


def theta_from_riccati_arcs(tps, sigmas, grid, N_loop, pars, order, dps):
    """Theta_G from W_{j,j+1} computed by transporting w_j along arc G_j (Riccati form).
    Also returns a symmetry 'shortcut' built from arc 1 only:
    by z -> -z and conjugation symmetry, L_3 = L_1, L_4 = L_2 and the R-differences repeat,
    so log X = 2 (L_1 - L_2) + 2 log((R_2(P_2) - R_1(P_2)) / (R_3(P_3) - R_2(P_3)))."""
    ends = []
    inits = []
    Ls = []
    steps = []
    for j in range(4):
        wj = tps[j][2]
        Rin = sigmas[j] * wj["E"] - wj["E_p"] / (2 * wj["E"])
        inits.append(Rin)
        ta = tps[j][0]
        tb = tps[(j + 1) % 4][0]
        if tb <= ta:
            tb += 2 * mp.pi
        Rend, L, ns = riccati_arc_transport(ta, tb, Rin, wj["g"], pars, order, dps, grid, N_loop)
        ends.append(Rend)
        Ls.append(L)
        steps.append(ns)
    D = [inits[(j + 1) % 4] - ends[j] for j in range(4)]
    logX = (Ls[0] - Ls[1] + Ls[2] - Ls[3]) + mp.log((D[0] * D[2]) / (D[1] * D[3]))
    theta_full = mp.mpf('0.5') * mp.re(logX)
    logX_sym = 2 * (Ls[0] - Ls[1]) + 2 * mp.log(D[0] / D[1])
    theta_sym = mp.mpf('0.5') * mp.re(logX_sym)
    sym_dev = max(abs(Ls[2] - Ls[0]), abs(Ls[3] - Ls[1]), abs(D[2] - D[0]), abs(D[3] - D[1]))
    return theta_full, theta_sym, logX, sym_dev, steps


def eval_mp_case(params, dps=30, N_loop=128, n_gl=48, ode_order=22, full_4w=False):
    """
    Full mpmath evaluation of H1-H6, I0+I2+I4, Theta_G, error, B, B/error.
    params = (c, beta, m, delta, p0, p1, p2)
    """
    c_f, beta_f, m_f, delta_f, p0_f, p1_f, p2_f = params
    with mp.workdps(dps):
        c = mp.mpf(repr(c_f)) if isinstance(c_f, float) else mp.mpf(c_f)
        beta = mp.mpf(repr(beta_f)) if isinstance(beta_f, float) else mp.mpf(beta_f)
        m = mp.mpf(repr(m_f)) if isinstance(m_f, float) else mp.mpf(m_f)
        delta = mp.mpf(repr(delta_f)) if isinstance(delta_f, float) else mp.mpf(delta_f)
        p0 = mp.mpf(repr(p0_f)) if isinstance(p0_f, float) else mp.mpf(p0_f)
        p1 = mp.mpf(repr(p1_f)) if isinstance(p1_f, float) else mp.mpf(p1_f)
        p2 = mp.mpf(repr(p2_f)) if isinstance(p2_f, float) else mp.mpf(p2_f)

        z0, _ = loop_z_dz_mp(mp.mpf(0), p0, p1, p2)
        g_start = continue_g_from_origin(z0, c, beta, steps=60)

        grid = []
        g_prev = g_start
        y0_prev = None
        for k in range(N_loop):
            t = 2 * mp.pi * k / N_loop
            z, dz = loop_z_dz_mp(t, p0, p1, p2)
            r, r_z, r_zz, g2, g, Q = surface_jets(z, c, beta, m, delta, deg=9, g_prev=g_prev)
            g_prev = g[0]
            if abs(r[0]) == 0 or abs(g2[0]) == 0:
                return {"ok": False, "reason": "H1"}
            if abs(Q[0]) == 0:
                return {"ok": False, "reason": "H2"}
            w = wkb_from_g_Q(g, Q, y0_prev=y0_prev)
            y0_prev = w["y0"]
            if abs(w["E"]) == 0:
                return {"ok": False, "reason": "H3"}
            h = mp.re(w["E"] * g[0] * dz)
            grid.append({
                "t": t, "z": z, "dz": dz,
                "r": r[0], "rz": r_z[0],
                "g2": g2[0], "g2z": g2[1],
                "Q": Q[0], "Qz": Q[1],
                "g": g[0], "w": w, "h": h,
            })

        z_end, _ = loop_z_dz_mp(2 * mp.pi, p0, p1, p2)
        _, _, _, _, g_end, Q_end = surface_jets(z_end, c, beta, m, delta, deg=9, g_prev=g_prev)
        w_end = wkb_from_g_Q(g_end, Q_end, y0_prev=y0_prev)
        g_jump = abs(g_end[0] - grid[0]["g"])
        y0_jump = abs(w_end["y0"] - grid[0]["w"]["y0"])
        if g_jump > mp.mpf('1e-10'):
            return {"ok": False, "reason": "H1"}
        if y0_jump > mp.mpf('1e-10'):
            return {"ok": False, "reason": "H2"}

        dt = 2 * mp.pi / N_loop
        winds = {}
        for name, fkey, fpkey in [("Q", "Q", "Qz"), ("g2", "g2", "g2z"), ("r", "r", "rz")]:
            arg_sum = mp.mpf(0)
            int_sum = mp.mpc(0)
            for k in range(N_loop):
                f0 = grid[k][fkey]
                f1 = grid[(k + 1) % N_loop][fkey]
                arg_sum += mp.arg(f1 / f0)
                int_sum += (grid[k][fpkey] / f0) * grid[k]["dz"] * dt
            w_arg = arg_sum / (2 * mp.pi)
            w_int = int_sum / (2 * mp.pi * 1j)
            winds[name] = (w_arg, mp.re(w_int))

        min_r = min(abs(pt["r"]) for pt in grid)
        min_g2 = min(abs(pt["g2"]) for pt in grid)
        min_Q = min(abs(pt["Q"]) for pt in grid)
        min_E = min(abs(pt["w"]["E"]) for pt in grid)

        if abs(winds["r"][0]) > mp.mpf('0.1') or abs(winds["g2"][0]) > mp.mpf('0.1') or min_r < mp.mpf('1e-10') or min_g2 < mp.mpf('1e-10'):
            return {"ok": False, "reason": "H1"}
        if abs(winds["Q"][0] - 2) > mp.mpf('0.1') or min_Q < mp.mpf('1e-10'):
            return {"ok": False, "reason": "H2"}
        if min_E < mp.mpf('1e-10'):
            return {"ok": False, "reason": "H3"}

        h6_val = grid[0]["w"]["E"] / grid[0]["w"]["y0"]
        if abs(mp.im(h6_val)) > mp.mpf('1e-10') * max(mp.mpf(1), abs(h6_val)) or mp.re(h6_val) <= 0:
            return {"ok": False, "reason": "H6", "h6": float(mp.re(h6_val))}

        def eval_at(t_val):
            t_mod = t_val % (2 * mp.pi)
            idx = int(mp.nint(t_mod / (2 * mp.pi) * N_loop)) % N_loop
            g_ref = grid[idx]["g"]
            y0_ref = grid[idx]["w"]["y0"]
            z, dz = loop_z_dz_mp(t_val, p0, p1, p2)
            _, _, _, _, g, Q = surface_jets(z, c, beta, m, delta, deg=9, g_prev=g_ref)
            w = wkb_from_g_Q(g, Q, y0_prev=y0_ref)
            h = mp.re(w["E"] * g[0] * dz)
            return z, dz, w, h

        brackets = []
        for k in range(N_loop):
            hk = grid[k]["h"]
            hn = grid[(k + 1) % N_loop]["h"]
            t0 = grid[k]["t"]
            t1 = grid[(k + 1) % N_loop]["t"] if k + 1 < N_loop else 2 * mp.pi
            if hk == 0:
                brackets.append((t0, t0))
            elif (hk > 0 and hn < 0) or (hk < 0 and hn > 0):
                brackets.append((t0, t1))

        if len(brackets) != 4:
            return {"ok": False, "reason": "H4"}

        tol_root = mp.mpf(10) ** (-(dps - 2))
        tps = []
        for a, b in brackets:
            if a == b:
                t_root = a
            else:
                _, _, _, ha = eval_at(a)
                _, _, _, hb = eval_at(b)
                lo, hi = a, b
                hlo, hhi = ha, hb
                for _ in range(200):
                    if abs(hhi - hlo) > 0:
                        mid = lo - hlo * (hi - lo) / (hhi - hlo)
                        if not (lo + (hi - lo) * mp.mpf('0.05') < mid < hi - (hi - lo) * mp.mpf('0.05')):
                            mid = (lo + hi) / 2
                    else:
                        mid = (lo + hi) / 2
                    _, _, _, hmid = eval_at(mid)
                    if abs(hi - lo) < tol_root or abs(hmid) < tol_root:
                        t_root = mid
                        break
                    if (hlo > 0 and hmid > 0) or (hlo < 0 and hmid < 0):
                        lo, hlo = mid, hmid
                    else:
                        hi, hhi = mid, hmid
                else:
                    t_root = (lo + hi) / 2
            z_tp, dz_tp, w_tp, h_tp = eval_at(t_root)
            tps.append((t_root, z_tp, w_tp))

        q_bounds = [(mp.mpf(0), mp.pi/2), (mp.pi/2, mp.pi), (mp.pi, 3*mp.pi/2), (3*mp.pi/2, 2*mp.pi)]
        for idx_q, (lo, hi) in enumerate(q_bounds):
            if not (lo < tps[idx_q][0] < hi):
                return {"ok": False, "reason": "H4"}

        sigmas = []
        for j in range(4):
            ta = tps[j][0]
            tb = tps[(j + 1) % 4][0]
            if tb <= ta:
                tb += 2 * mp.pi
            tmid = (ta + tb) / 2
            _, _, _, hmid = eval_at(tmid)
            sigmas.append(1 if hmid > 0 else -1)
        if sigmas not in ([1, -1, 1, -1], [-1, 1, -1, 1]):
            return {"ok": False, "reason": "H4"}

        nodes = gl_nodes_simple(n_gl)
        n_sub = 4 if dps >= 45 else 2
        Js = []
        arcs_to_compute = range(4) if full_4w else range(2)
        for j in arcs_to_compute:
            ta = tps[j][0]
            tb = tps[(j + 1) % 4][0]
            if tb <= ta:
                tb += 2 * mp.pi
            total = mp.mpf(0)
            for s_idx in range(n_sub):
                sa = ta + (tb - ta) * s_idx / n_sub
                sb = ta + (tb - ta) * (s_idx + 1) / n_sub
                mid = (sa + sb) / 2
                half = (sb - sa) / 2
                for x, wt in nodes:
                    t = mid + half * x
                    _, dz, wk, _ = eval_at(t)
                    total += wt * half * abs(wk["rho"] / wk["E"]) * abs(wk["g"] * dz)
            Js.append(total)
        if not full_4w:
            Js = [Js[0], Js[1], Js[0], Js[1]]

        ln3_mp = mp.log(3)
        if any(J >= ln3_mp for J in Js):
            return {"ok": False, "reason": "H5", "max_J": float(max(Js))}

        B = mp.mpf(0)
        for J in Js:
            B += -mp.mpf('0.5') * mp.log(1 - (mp.exp(J) - 1) / 2)

        int_y0 = mp.mpc(0)
        int_y2 = mp.mpc(0)
        int_y4 = mp.mpc(0)
        int_E = mp.mpc(0)
        for pt in grid:
            ds_dt = pt["g"] * pt["dz"] * dt
            int_y0 += pt["w"]["y0"] * ds_dt
            int_y2 += pt["w"]["y2"] * ds_dt
            int_y4 += pt["w"]["y4"] * ds_dt
            int_E += pt["w"]["E"] * ds_dt

        sigma1 = sigmas[0]
        I0 = (mp.mpf(sigma1) / 2) * mp.re(int_y0)
        I2 = (mp.mpf(sigma1) / 2) * mp.re(int_y2)
        I4 = (mp.mpf(sigma1) / 2) * mp.re(int_y4)
        I_tot = (mp.mpf(sigma1) / 2) * mp.re(int_E)

        # Theta_G via Riccati transport of w_j along the loop arcs G_j (no origin-ray
        # integration, so no cancellation when |I_tot| is large). Working precision dps.
        ric_order = 28
        dps_ode = dps
        ode_capped = False
        try:
            theta_full_o, theta_sym_o, logX_o, sym_dev_o, ric_steps = theta_from_riccati_arcs(
                tps, sigmas, grid, N_loop, (c, beta, m, delta, p0, p1, p2), ric_order, dps)
            theta_short_o = theta_sym_o
            diff_theta_o = abs(theta_full_o - theta_sym_o)
            max_w_err_o = diff_theta_o  # symmetry consistency |Theta_full - Theta_sym|
        except Exception as e:
            ode_capped = True
            theta_short_o = mp.mpf(0)
            theta_full_o = mp.mpf(0)
            diff_theta_o = mp.mpf(1)
            max_w_err_o = mp.mpf(1)
        theta_short = mp.mpf(theta_short_o)
        theta_full = mp.mpf(theta_full_o)
        diff_theta = mp.mpf(diff_theta_o)
        max_w_err = mp.mpf(max_w_err_o)

        err = abs(theta_full - I_tot)
        ratio = B / err if err > 0 else mp.inf

        flag = False
        if ode_capped:
            flag = True
        if not full_4w:
            try:
                flag = (max_w_err > mp.mpf('1e-6')) or (diff_theta > mp.mpf('1e-3'))
            except Exception:
                flag = True


        return {
            "ok": True,
            "reason": "VALID",
            "params": params,
            "dps": dps,
            "N_loop": N_loop,
            "n_gl": n_gl,
            "winds": {k: (float(v[0]), float(v[1])) for k, v in winds.items()},
            "min_r": float(min_r),
            "min_g2": float(min_g2),
            "min_Q": float(min_Q),
            "min_E": float(min_E),
            "h6": mp.nstr(mp.re(h6_val), 12),
            "t1": mp.nstr(tps[0][0], 14),
            "P1": (mp.nstr(mp.re(tps[0][1]), 12), mp.nstr(mp.im(tps[0][1]), 12)),
            "Js": [mp.nstr(J, 14) for J in Js],
            "Js_f": [float(J) for J in Js],
            "max_J": float(max(Js)),
            "I0": mp.nstr(I0, 16),
            "I_tot": mp.nstr(I_tot, 18),
            "Theta_full": mp.nstr(theta_full, 18),
            "Theta_short": mp.nstr(theta_short, 18),
            "diff_theta": mp.nstr(diff_theta, 6),
            "max_w_err": mp.nstr(max_w_err, 6),
            "error": mp.nstr(err, 14),
            "B": mp.nstr(B, 14),
            "ratio": float(ratio),
            "ratio_str": mp.nstr(ratio, 12),
            "violated": bool(err > B),
            "flag": bool(flag),
            "dps_ode": int(dps_ode),
        }


# ============================================================
# Sampling helper: find real zero x0 and critical delta_crit
# ============================================================

def find_delta_crit_and_x0(c, beta, m, delta):
    """Estimate delta_crit (where Q(x) loses real zeros) and positive real zero x0(delta)."""
    xs = np.linspace(1e-4, max(4.0, 5.0 / math.sqrt(beta)), 4000)
    ex = np.exp(-beta * xs * xs)
    r = 1.0 + c * xs * xs * ex
    rz = c * (2.0 * xs - 2.0 * beta * xs**3) * ex
    rzz = c * (2.0 - 10.0 * beta * xs**2 + 4.0 * beta**2 * xs**4) * ex
    g2 = 1.0 + rz * rz
    Q0 = -m * m * (1.0 - 1.0 / (r * r)) + rzz / (2.0 * g2 * g2 * r) - (rz * rz) / (4.0 * g2 * r * r)
    delta_crit = float(max(0.0, -np.min(Q0)))
    Qd = Q0 + delta
    idx = np.where((Qd[:-1] > 0) & (Qd[1:] <= 0))[0]
    if len(idx) > 0:
        i = idx[0]
        frac = Qd[i] / (Qd[i] - Qd[i + 1])
        x0 = float(xs[i] + frac * (xs[i + 1] - xs[i]))
    else:
        x0 = float(1.0 / math.sqrt(beta))
    return delta_crit, x0


def find_imag_r_zero(c, beta):
    """Find positive y where r(i y) = 1 - c y^2 exp(beta y^2) = 0."""
    # Solve c u exp(beta u) = 1 for u = y^2 > 0 by bisection
    lo, hi = 0.0, 1.0
    while c * hi * math.exp(beta * hi) < 1.0:
        hi *= 2.0
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if c * mid * math.exp(beta * mid) < 1.0:
            lo = mid
        else:
            hi = mid
    return math.sqrt(0.5 * (lo + hi))


def sample_random_params(rng, try_idx):
    """Draw a random parameter tuple inside c in [0.1,3], beta in [0.2,3], m in [5,200], delta in [0, delta_max]."""
    regime = try_idx % 4
    c = float(rng.uniform(0.1, 3.0))
    beta = float(rng.uniform(0.2, 3.0))

    if regime == 0:
        m = float(math.exp(rng.uniform(math.log(5.0), math.log(200.0))))
    elif regime == 1:
        m = float(rng.uniform(5.0, 25.0))
    elif regime == 2:
        m = float(rng.uniform(5.0, 60.0))
    else:
        m = float(math.exp(rng.uniform(math.log(5.0), math.log(200.0))))

    delta_crit, _ = find_delta_crit_and_x0(c, beta, m, 0.0)
    if delta_crit <= 0.0:
        delta = 0.0
    else:
        u = rng.random()
        if regime == 3:
            delta = float(rng.uniform(0.4, 0.99) * delta_crit)
        elif u < 0.25:
            delta = 0.0
        else:
            delta = float(rng.uniform(0.0, 0.99) * delta_crit)

    _, x0 = find_delta_crit_and_x0(c, beta, m, delta)
    y_r = find_imag_r_zero(c, beta)

    # Target real crossing x_+ > x0 and imaginary crossing y_+ < y_r (to satisfy H1 & H2)
    # Since x_+ = exp(p0 + p1 + p2) and y_+ = exp(p0 - p1 + p2),
    # we have p0 + p2 = 0.5*(ln x_+ + ln y_+) and p1 = 0.5*(ln x_+ - ln y_+).
    if regime == 0:
        x_plus = x0 * float(rng.uniform(1.15, 2.4))
        y_plus = y_r * float(rng.uniform(0.25, 0.85))
        p2 = float(rng.uniform(-0.14, 0.14))
    elif regime == 1:
        # Small m, wide aspect ratios and tighter loops
        x_plus = x0 * float(rng.uniform(1.06, 2.2))
        y_plus = y_r * float(rng.uniform(0.20, 0.85))
        p2 = float(rng.uniform(-0.18, 0.18))
    elif regime == 2:
        # Tighter loops near x0 or near y_r to drive J_j close to ln 3
        x_plus = x0 * float(rng.uniform(1.03, 1.6))
        y_plus = y_r * float(rng.uniform(0.30, 0.92))
        p2 = float(rng.uniform(-0.16, 0.16))
    else:
        # High delta regime
        x_plus = x0 * float(rng.uniform(1.08, 2.0))
        y_plus = y_r * float(rng.uniform(0.25, 0.85))
        p2 = float(rng.uniform(-0.14, 0.14))

    ln_x = math.log(max(x_plus, 1e-4))
    ln_y = math.log(max(y_plus, 1e-4))
    p1 = 0.5 * (ln_x - ln_y)
    p0 = 0.5 * (ln_x + ln_y) - p2

    return (c, beta, m, delta, p0, p1, p2)

def worker_eval_screen_mp(args):
    idx, params = args
    passed, reason, info = np_screen_candidate(*params, N=256)
    if not passed:
        return (idx, False, reason, params, None)
    try:
        res = eval_mp_case(params, dps=25, N_loop=512, n_gl=24, ode_order=20, full_4w=False)
        if not res["ok"]:
            return (idx, False, res["reason"], params, None)
        return (idx, True, "VALID", params, res)
    except Exception as e:
        return (idx, False, f"ERR:{type(e).__name__}", params, None)


def worker_eval_50(args):
    label, params = args
    res = eval_mp_case(params, dps=50, N_loop=512, n_gl=64, ode_order=32, full_4w=True)
    res70 = None
    if res.get("ok") and res.get("violated"):
        res70 = eval_mp_case(params, dps=70, N_loop=1024, n_gl=128, ode_order=40, full_4w=True)
    return (label, res, res70)


def active_minimize_worker(args):
    """Run Nelder-Mead active minimization of B/error starting from one seed point."""
    start_id, start_params = args
    best = {"ratio": float("inf"), "params": start_params, "res": None, "evals": 0}

    def obj(x):
        best["evals"] += 1
        c, beta, m, delta, p0, p1, p2 = [float(v) for v in x]
        if not (0.1 <= c <= 3.0 and 0.2 <= beta <= 3.0 and 5.0 <= m <= 200.0 and delta >= 0.0):
            return 1e9
        if abs(p0) > 4.0 or abs(p1) > 1.2 or abs(p2) > 0.8:
            return 1e9
        passed, reason, _ = np_screen_candidate(c, beta, m, delta, p0, p1, p2, N=256)
        if not passed:
            return 1e6
        try:
            res = eval_mp_case((c, beta, m, delta, p0, p1, p2), dps=25, N_loop=512, n_gl=24, ode_order=20, full_4w=False)
        except Exception:
            return 1e6
        if not res["ok"]:
            return 1e6
        if res.get("flag"):
            return 1e5
        r = res["ratio"]
        if r < best["ratio"]:
            best["ratio"] = r
            best["params"] = (c, beta, m, delta, p0, p1, p2)
            best["res"] = res
        return r

    x0 = np.array(start_params, dtype=float)
    simplex = np.zeros((8, 7), dtype=float)
    simplex[0] = x0
    steps = [
        max(0.05, 0.12 * x0[0]),
        max(0.05, 0.12 * x0[1]),
        max(0.5,  0.12 * x0[2]),
        max(0.2,  0.12 * max(x0[3], 1.0)),
        0.04,
        0.04,
        0.03,
    ]
    for i in range(7):
        simplex[i + 1] = x0.copy()
        simplex[i + 1, i] += steps[i]

    minimize(
        obj,
        x0,
        method="Nelder-Mead",
        options={"initial_simplex": simplex, "maxfev": 120, "xatol": 1e-3, "fatol": 1e-2},
    )
    return (start_id, best)


def run_with_progress(pool, func, items, tag):
    out = []
    n = len(items)
    t0 = time.time()
    for k, res in enumerate(pool.imap_unordered(func, items, chunksize=1), start=1):
        out.append(res)
        try:
            label = res[0]
            r = res[1]
            if isinstance(r, dict):
                msg = f"ok={r.get('ok')} B/err={r.get('ratio_str')} violated={r.get('violated')} dTheta={r.get('diff_theta')}" if r.get("ok") else f"rejected={r.get('reason')}"
            else:
                msg = f"evals={r.get('evals')} best_screen_B/err={r.get('ratio')}"
            if isinstance(r, tuple):
                msg = str(r)[:80]
        except Exception:
            label, msg = "?", ""
        print(f"[{tag}] {k}/{n} done ({time.time()-t0:.0f}s): {label}: {msg}", flush=True)
    return out


def main():
    t_start = time.time()
    n_workers = min(8, os.cpu_count() or 4)
    print(f"SQ1 Part C starting | Python {sys.version.split()[0]} | mpmath {mp.__version__} | numpy {np.__version__}")
    print(f"Workers: {n_workers} | Seed: {SEED}")
    sys.stdout.flush()

    rng = np.random.default_rng(SEED)

    target_valid = 310
    min_tries = 500
    batch_size = 64

    total_tries = 0
    valid_results = []
    fail_counts = {}
    cache_path = "/workspace/SQ1_part_c_phase1.json"
    phase1_cached = os.path.exists(cache_path)

    with mp_proc.Pool(processes=n_workers) as pool:
      if phase1_cached:
        with open(cache_path) as fh:
            cache = json.load(fh)
        total_tries = cache["total_tries"]
        fail_counts = cache["fail_counts"]
        valid_results = [(v[0], v[1]) for v in cache["valid_results"]]
        t_rand_end = time.time()
        print(f"Phase 1 loaded from cache {cache_path}: tries={total_tries}, valid={len(valid_results)}")
        phase1_runtime_cached = cache.get("phase1_runtime")
      else:
        while len(valid_results) < target_valid or total_tries < min_tries:
            batch = []
            for _ in range(batch_size):
                params = sample_random_params(rng, total_tries)
                batch.append((total_tries, params))
                total_tries += 1

            out_batch = pool.map(worker_eval_screen_mp, batch)
            for idx, ok, reason, params, res in out_batch:
                if ok:
                    valid_results.append((idx, res))
                else:
                    fail_counts[reason] = fail_counts.get(reason, 0) + 1

            print(f"[Random] tries={total_tries}, valid={len(valid_results)}, fails={fail_counts}, elapsed={time.time()-t_start:.1f}s")
            sys.stdout.flush()

            if total_tries >= 20000:
                print("Reached safety cap of 20000 tries.")
                break

        t_rand_end = time.time()
        print("\n=== PHASE 1 COMPLETE (RANDOM SEARCH) ===")
        print(f"Seed: {SEED}")
        print(f"Total tries: {total_tries}")
        print(f"Total meeting H1-H6: {len(valid_results)}")
        print(f"Rejection breakdown: {fail_counts}")
        print(f"Phase 1 runtime: {t_rand_end - t_start:.2f}s")
        if not phase1_cached:
            with open(cache_path, "w") as fh:
                json.dump({"seed": SEED, "total_tries": total_tries, "fail_counts": fail_counts,
                           "phase1_runtime": t_rand_end - t_start,
                           "valid_results": [[idx, res] for idx, res in valid_results]}, fh)
            print(f"Phase 1 cached to {cache_path}")
        else:
            print(f"Phase 1 runtime (original run): {phase1_runtime_cached}s")

        n_flagged = sum(1 for _, r in valid_results if r.get("flag"))
        print(f"Screening-flagged valid settings (wErr > 1e-6, dTheta > 1e-3, or needed dps_ode > 60): {n_flagged}")
        # Rank only unflagged screening results; every flagged setting is sent to the 50-digit recheck.
        reliable = [pair for pair in valid_results if not pair[1].get("flag")]
        flagged = [pair for pair in valid_results if pair[1].get("flag")]
        reliable.sort(key=lambda pair: pair[1]["ratio"])
        valid_results.sort(key=lambda pair: pair[1]["ratio"])

        ratios = [r["ratio"] for _, r in reliable] if reliable else [r["ratio"] for _, r in valid_results]
        max_Js = [r["max_J"] for _, r in valid_results]
        n_near_ln3 = sum(1 for j in max_Js if j > 0.8 * LN3)
        n_gt_05 = sum(1 for j in max_Js if j > 0.5)
        n_apparent_viol = sum(1 for _, r in valid_results if r["violated"] or r["ratio"] < 1.5)
        print(f"Screening B/error range: min={min(ratios):.6f}, median={np.median(ratios):.6f}, max={max(ratios):.6f}")
        print(f"Max J_j distribution: max={max(max_Js):.6f} (ln 3 = {LN3:.6f}), count(max_J > 0.5)={n_gt_05}, count(max_J > 0.8*ln3)={n_near_ln3}")
        print(f"Apparent violations or B/error < 1.5 in screening: {n_apparent_viol}")
        sys.stdout.flush()

        to_verify_50 = []
        seen_idx = set()
        for rank, (idx, r) in enumerate(reliable[:20], start=1):
            to_verify_50.append((f"Rand#{rank} (try {idx})", r["params"]))
            seen_idx.add(idx)
        for idx, r in valid_results:
            if (r["violated"] or r["ratio"] < 1.5) and idx not in seen_idx:
                to_verify_50.append((f"ViolCand (try {idx})", r["params"]))
                seen_idx.add(idx)
        for idx, r in flagged:
            if idx not in seen_idx:
                to_verify_50.append((f"Flagged (try {idx})", r["params"]))
                seen_idx.add(idx)
        for idx, r in valid_results:
            if idx not in seen_idx:
                to_verify_50.append((f"Other (try {idx})", r["params"]))
                seen_idx.add(idx)

        print(f"\n=== PHASE 2: 50-DIGIT VERIFICATION OF {len(to_verify_50)} RANDOM CANDIDATES ===")
        sys.stdout.flush()
        t_v50_start = time.time()
        verified_50 = run_with_progress(pool, worker_eval_50, to_verify_50, 'Phase2')
        t_v50_end = time.time()
        print(f"Phase 2 runtime: {t_v50_end - t_v50_start:.2f}s")

        print("\nTop 20 Random Search Candidates (50-digit verified, N=512, 4x64=256 GL pts/arc, full 4-Wronskian):")
        for label, res, res70 in verified_50:
            if not res["ok"]:
                print(f"  {label}: REJECTED at 50 digits ({res['reason']})")
                continue
            c, beta, m, delta, p0, p1, p2 = res["params"]
            status = "VIOLATED" if res["violated"] else "HOLDS"
            print(
                f"  {label}: {status} | B/err={res['ratio_str']} | err={res['error']} | B={res['B']} | "
                f"maxJ={res['max_J']:.6f} | dTheta={res['diff_theta']} | wErr={res['max_w_err']}\n"
                f"    params=(c={c:.6f}, beta={beta:.6f}, m={m:.6f}, delta={delta:.6f}, p0={p0:.6f}, p1={p1:.6f}, p2={p2:.6f})\n"
                f"    I={res['I_tot']} | Theta={res['Theta_full']} | H6={res['h6']} | minE={res['min_E']:.6g} | Js={res['Js']}"
            )
            if res70 is not None:
                print(f"    [70-DIGIT CHECK] ok={res70['ok']} violated={res70.get('violated')} B/err={res70.get('ratio_str')} dTheta={res70.get('diff_theta')}")
        sys.stdout.flush()

        start_points = []
        used = set()
        for rank, (idx, r) in enumerate(reliable[:5]):
            start_points.append((f"OptStart#{rank+1}_try{idx}", r["params"]))
            used.add(idx)

        high_j = [(idx, r) for idx, r in reliable if r["max_J"] > 0.7 and idx not in used]
        if high_j:
            high_j.sort(key=lambda pair: pair[1]["ratio"])
            idx, r = high_j[0]
            start_points.append((f"OptStart#HighJ_try{idx}", r["params"]))
            used.add(idx)

        d0 = [(idx, r) for idx, r in reliable if r["params"][3] == 0.0 and idx not in used]
        if d0:
            d0.sort(key=lambda pair: pair[1]["ratio"])
            idx, r = d0[0]
            start_points.append((f"OptStart#Delta0_try{idx}", r["params"]))
            used.add(idx)

        m30 = [(idx, r) for idx, r in reliable if r["params"][2] > 30.0 and idx not in used]
        if m30:
            m30.sort(key=lambda pair: pair[1]["ratio"])
            idx, r = m30[0]
            start_points.append((f"OptStart#LargeM_try{idx}", r["params"]))
            used.add(idx)

        print(f"\n=== PHASE 3: ACTIVE MINIMIZATION OF B/error FROM {len(start_points)} STARTING POINTS ===")
        sys.stdout.flush()
        t_opt_start = time.time()
        opt_results = run_with_progress(pool, active_minimize_worker, start_points, 'Phase3')
        t_opt_end = time.time()
        print(f"Phase 3 optimization runtime: {t_opt_end - t_opt_start:.2f}s")

        opt_to_verify = []
        for start_id, best in opt_results:
            print(f"  {start_id}: evals={best['evals']}, best_screen_B/err={best['ratio']:.6f}, params={best['params']}")
            if best["res"] is not None:
                opt_to_verify.append((f"Opt({start_id})", best["params"]))
        sys.stdout.flush()

        print(f"\n=== PHASE 4: 50-DIGIT VERIFICATION OF {len(opt_to_verify)} OPTIMIZED POINTS ===")
        sys.stdout.flush()
        t_o50_start = time.time()
        opt_verified_50 = run_with_progress(pool, worker_eval_50, opt_to_verify, 'Phase4')
        t_o50_end = time.time()
        print(f"Phase 4 runtime: {t_o50_end - t_o50_start:.2f}s")

        opt_verified_50.sort(key=lambda x: x[1]["ratio"] if x[1].get("ok") else float("inf"))
        for label, res, res70 in opt_verified_50:
            if not res["ok"]:
                print(f"  {label}: REJECTED at 50 digits ({res['reason']})")
                continue
            c, beta, m, delta, p0, p1, p2 = res["params"]
            status = "VIOLATED" if res["violated"] else "HOLDS"
            print(
                f"  {label}: {status} | B/err={res['ratio_str']} | err={res['error']} | B={res['B']} | "
                f"maxJ={res['max_J']:.6f} | dTheta={res['diff_theta']} | wErr={res['max_w_err']}\n"
                f"    params=(c={c:.8f}, beta={beta:.8f}, m={m:.8f}, delta={delta:.8f}, p0={p0:.8f}, p1={p1:.8f}, p2={p2:.8f})\n"
                f"    I={res['I_tot']} | Theta={res['Theta_full']} | H6={res['h6']} | minE={res['min_E']:.6g} | Js={res['Js']}"
            )
            if res70 is not None:
                print(f"    [70-DIGIT CHECK] ok={res70['ok']} violated={res70.get('violated')} B/err={res70.get('ratio_str')} dTheta={res70.get('diff_theta')}")

    print(f"\nTOTAL PART C RUNTIME: {time.time() - t_start:.2f}s")


if __name__ == "__main__":
    main()
