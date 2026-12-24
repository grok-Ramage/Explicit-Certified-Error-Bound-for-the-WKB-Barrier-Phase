#!/usr/bin/env python3
"""
SQ1 Part B: Independent high-precision audit of the WKB loop bound.
Written strictly from Sections 2 and 4 of SQ1_loop_bound_review.md.
"""

import sys
import time
import mpmath as mp


# ============================================================
# Exact truncated Taylor series (jet) arithmetic in mpmath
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


# ============================================================
# Surface, Q, and WKB jets
# ============================================================

def choose_branch(val_sq, prev):
    r = mp.sqrt(val_sq)
    if prev is None:
        return r
    return r if abs(r - prev) <= abs(-r - prev) else -r

def surface_jets(z0, c, beta, m, delta, deg=9, g_prev=None):
    """Return jets (r, r_z, r_zz, g2, g, Q) around z0."""
    n = deg + 1
    z = [mp.mpc(0)] * n
    z[0] = mp.mpc(z0)
    if n > 1:
        z[1] = mp.mpc(1)
    z2 = j_mul(z, z)
    exp_term = j_exp(j_scale(z2, -beta))
    r = j_mul(j_scale(z2, c), exp_term)
    r[0] += 1

    r_z = j_dz(r)        # len n-1
    r_zz = j_dz(r_z)     # len n-2
    rz2 = j_mul(r_z, r_z)
    g2 = list(rz2)
    g2[0] += 1

    g0 = choose_branch(g2[0], g_prev)
    g = j_sqrt(g2, g0)

    # Q = delta - m^2 (1 - 1/r^2) + r_zz/(2 g^4 r) - (r_z)^2/(4 g^2 r^2)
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
    """Compute (y0, y1, y2, y3, y4, E, E_p, E_pp, rho) at center from jets g, Q."""
    y0_0 = choose_branch(Q[0], y0_prev)
    y0 = j_sqrt(Q, y0_0)                      # len L (8)
    y0_p = j_ds(y0, g)                        # len L-1 (7)
    y1 = j_scale(j_div(y0_p, y0), -mp.mpf('0.5'))  # len 7

    y1_p = j_ds(y1, g)                        # len 6
    y2 = j_scale(j_div(j_add(y1_p, j_mul(y1, y1)), y0), -mp.mpf('0.5'))  # len 6

    y2_p = j_ds(y2, g)                        # len 5
    y3 = j_scale(j_div(j_add(y2_p, j_scale(j_mul(y1, y2), 2)), y0), -mp.mpf('0.5'))  # len 5

    y3_p = j_ds(y3, g)                        # len 4
    num4 = j_add(j_add(y3_p, j_scale(j_mul(y1, y3), 2)), j_mul(y2, y2))
    y4 = j_scale(j_div(num4, y0), -mp.mpf('0.5'))  # len 4

    E = j_add(j_add(y0, y2), y4)              # len 4
    E_p = j_ds(E, g)                          # len 3
    E_pp = j_ds(E_p, g)                       # len 2

    E0 = E[0]
    Ep0 = E_p[0]
    Epp0 = E_pp[0]
    Q0 = Q[0]
    rho0 = E0**2 - Epp0 / (2 * E0) + mp.mpf(3) * (Ep0**2) / (4 * E0**2) - Q0

    return {
        "y0": y0[0], "y1": y1[0], "y2": y2[0], "y3": y3[0], "y4": y4[0],
        "E": E0, "Ep": Ep0, "Epp": Epp0, "rho": rho0, "Q": Q0, "g": g[0]
    }


# ============================================================
# Loop parameterization and continuation
# ============================================================

def loop_z_dz(t, p0, p1, p2):
    R = mp.exp(p0 + p1 * mp.cos(2 * t) + p2 * mp.cos(4 * t))
    dlogR = -2 * p1 * mp.sin(2 * t) - 4 * p2 * mp.sin(4 * t)
    eit = mp.exp(1j * t)
    z = R * eit
    dz = z * (dlogR + 1j)
    return z, dz

def continue_g_from_origin(z_target, c, beta, n_steps=40):
    g_prev = mp.mpc(1)
    for k in range(1, n_steps + 1):
        zk = z_target * (mp.mpf(k) / n_steps)
        _, _, _, g2, g, _ = surface_jets(zk, c, beta, 0, 0, deg=2, g_prev=g_prev)
        g_prev = g[0]
    return g_prev

def build_loop_grid(c, beta, m, delta, p0, p1, p2, N_loop):
    ts = [2 * mp.pi * k / N_loop for k in range(N_loop)]
    z0, _ = loop_z_dz(ts[0], p0, p1, p2)
    g_prev = continue_g_from_origin(z0, c, beta)
    y0_prev = None

    grid = []
    for k, t in enumerate(ts):
        z, dz = loop_z_dz(t, p0, p1, p2)
        r, r_z, r_zz, g2, g, Q = surface_jets(z, c, beta, m, delta, deg=9, g_prev=g_prev)
        g_prev = g[0]
        w = wkb_from_g_Q(g, Q, y0_prev=y0_prev)
        y0_prev = w["y0"]
        h = mp.re(w["E"] * g[0] * dz)
        grid.append({
            "t": t, "z": z, "dz": dz,
            "r": r[0], "rz": r_z[0],
            "g2": g2[0], "g2z": g2[1],
            "Q": Q[0], "Qz": Q[1],
            "g": g[0], "w": w, "h": h
        })

    # Check closure after full loop
    z_end, _ = loop_z_dz(2 * mp.pi, p0, p1, p2)
    _, _, _, _, g_end, Q_end = surface_jets(z_end, c, beta, m, delta, deg=9, g_prev=g_prev)
    w_end = wkb_from_g_Q(g_end, Q_end, y0_prev=y0_prev)
    g_jump = abs(g_end[0] - grid[0]["g"])
    y0_jump = abs(w_end["y0"] - grid[0]["w"]["y0"])
    return grid, g_jump, y0_jump

def eval_on_loop(t, grid, c, beta, m, delta, p0, p1, p2):
    N = len(grid)
    t_mod = t % (2 * mp.pi)
    idx = int(mp.nint(t_mod / (2 * mp.pi) * N)) % N
    g_ref = grid[idx]["g"]
    y0_ref = grid[idx]["w"]["y0"]
    z, dz = loop_z_dz(t, p0, p1, p2)
    r, r_z, r_zz, g2, g, Q = surface_jets(z, c, beta, m, delta, deg=9, g_prev=g_ref)
    w = wkb_from_g_Q(g, Q, y0_prev=y0_ref)
    h = mp.re(w["E"] * g[0] * dz)
    return z, dz, w, h

def winding_numbers(grid):
    """Compute winding numbers of Q, g^2, r by both unwrapped arg and contour integral."""
    N = len(grid)
    dt = 2 * mp.pi / N
    res = {}
    for name, fkey, fpkey in [("Q", "Q", "Qz"), ("g2", "g2", "g2z"), ("r", "r", "rz")]:
        arg_sum = mp.mpf(0)
        int_sum = mp.mpc(0)
        for k in range(N):
            f0 = grid[k][fkey]
            f1 = grid[(k + 1) % N][fkey]
            arg_sum += mp.arg(f1 / f0)
            int_sum += (grid[k][fpkey] / f0) * grid[k]["dz"] * dt
        w_arg = arg_sum / (2 * mp.pi)
        w_int = int_sum / (2 * mp.pi * 1j)
        res[name] = (w_arg, mp.re(w_int), abs(mp.im(w_int)))
    return res


# ============================================================
# Root-finding for turning points P_j
# ============================================================

def find_turning_points(grid, c, beta, m, delta, p0, p1, p2):
    N = len(grid)
    brackets = []
    for k in range(N):
        t0 = grid[k]["t"]
        t1 = grid[(k + 1) % N]["t"] if k + 1 < N else 2 * mp.pi
        h0 = grid[k]["h"]
        h1 = grid[(k + 1) % N]["h"]
        if h0 == 0:
            brackets.append((t0, t0))
        elif h0 * h1 < 0:
            brackets.append((t0, t1))

    roots = []
    tol = mp.mpf(10) ** (-(mp.mp.dps - 3))
    for a, b in brackets:
        if a == b:
            roots.append(a)
            continue
        fa = eval_on_loop(a, grid, c, beta, m, delta, p0, p1, p2)[3]
        fb = eval_on_loop(b, grid, c, beta, m, delta, p0, p1, p2)[3]
        # Safeguarded secant + bisection
        lo, hi = a, b
        flo, fhi = fa, fb
        for _ in range(300):
            if abs(hi - lo) < tol:
                break
            mid = (lo + hi) / 2
            # Try secant
            if fhi != flo:
                sec = hi - fhi * (hi - lo) / (fhi - flo)
                if lo < sec < hi:
                    fsec = eval_on_loop(sec, grid, c, beta, m, delta, p0, p1, p2)[3]
                    if fsec == 0:
                        lo = hi = sec
                        break
                    if flo * fsec < 0:
                        hi, fhi = sec, fsec
                    else:
                        lo, flo = sec, fsec
                    if abs(hi - lo) < tol:
                        break
            fmid = eval_on_loop(mid, grid, c, beta, m, delta, p0, p1, p2)[3]
            if fmid == 0:
                lo = hi = mid
                break
            if flo * fmid < 0:
                hi, fhi = mid, fmid
            else:
                lo, flo = mid, fmid
        roots.append((lo + hi) / 2)
    return roots


# ============================================================
# Composite Gauss-Legendre quadrature for J_j
# ============================================================

def gl_nodes_weights(order=16):
    # Compute Gauss-Legendre nodes and weights on [-1, 1] via Legendre polynomial roots
    # mpmath has mp.calculus.quadrature.GaussLegendre
    # Or directly via Newton on P_n(x)
    nodes = []
    weights = []
    n = order
    for k in range(1, n + 1):
        x = mp.cos(mp.pi * (k - mp.mpf('0.25')) / (n + mp.mpf('0.5')))
        for _ in range(40):
            # Evaluate P_n(x) and P_n'(x) via recurrence
            p0 = mp.mpf(1)
            p1 = x
            for j in range(2, n + 1):
                p2 = ((2 * j - 1) * x * p1 - (j - 1) * p0) / j
                p0, p1 = p1, p2
            dp = n * (x * p1 - p0) / (x * x - 1)
            dx = -p1 / dp
            x += dx
            if abs(dx) < mp.mpf(10) ** (-(mp.mp.dps - 2)):
                break
        w = 2 / ((1 - x * x) * dp * dp)
        nodes.append(x)
        weights.append(w)
    return nodes, weights

def integrate_J_arc(t_start, t_end, grid, c, beta, m, delta, p0, p1, p2, n_panels, gl_nw):
    if t_end < t_start:
        t_end += 2 * mp.pi
    nodes, weights = gl_nw
    total = mp.mpf(0)
    dt_panel = (t_end - t_start) / n_panels
    for p in range(n_panels):
        a = t_start + p * dt_panel
        b = a + dt_panel
        mid = (a + b) / 2
        half = (b - a) / 2
        for x, w in zip(nodes, weights):
            t = mid + half * x
            _, dz, wk, _ = eval_on_loop(t, grid, c, beta, m, delta, p0, p1, p2)
            integrand = abs(wk["rho"] / wk["E"]) * abs(wk["g"] * dz)
            total += w * half * integrand
    return total


# ============================================================
# Exact ODE integration via high-order Taylor series in z
# v_zz = (g_z/g) v_z + g^2 Q v
# ============================================================

def integrate_ode_to_point(z_target, c, beta, m, delta, order=28):
    """
    Integrate u_e (u=1, u'=0) and u_o (u=0, u'=1) from z=0 to z_target
    along the straight line z(s) = s * z_target, s in [0, 1].
    Note: at z=0, g(0)=1, so v_z(0) = g(0) v'(0) = v'(0).
    Returns (ue, ue_p, uo, uo_p, g_end, wronskian_err).
    """
    # Initial states: (v, v_z)
    ue, uez = mp.mpc(1), mp.mpc(0)
    uo, uoz = mp.mpc(0), mp.mpc(1)

    z = mp.mpc(0)
    g_prev = mp.mpc(1)
    tol = mp.mpf(10) ** (-(mp.mp.dps + 2))

    # Choose initial step size
    dist_total = abs(z_target)
    if dist_total == 0:
        return ue, uez, uo, uoz, mp.mpc(1), mp.mpf(0)

    s = mp.mpf(0)
    ds_step = min(mp.mpf('0.08'), dist_total / 10)
    direction = z_target / dist_total

    while s < dist_total:
        h_mag = min(ds_step, dist_total - s)
        # Build jets of A = g_z/g and B = g^2 Q of length order-1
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

        # Adapt step size if truncation error too large
        while True:
            h = h_mag * direction
            err_e = (abs(ve[order - 1] * h**(order - 1)) + abs(ve[order] * h**order)) / (abs(ve[0]) + abs(ve[1] * h) + 1)
            err_o = (abs(vo[order - 1] * h**(order - 1)) + abs(vo[order] * h**order)) / (abs(vo[0]) + abs(vo[1] * h) + 1)
            if max(err_e, err_o) < tol or h_mag < mp.mpf('1e-6'):
                break
            h_mag *= mp.mpf('0.5')

        # Evaluate Taylor series at h using Horner's method
        def eval_jet_and_deriv(v, h):
            val = v[order]
            dval = order * v[order]
            for k in range(order - 1, 0, -1):
                val = val * h + v[k]
                dval = dval * h + k * v[k]
            val = val * h + v[0]
            return val, dval

        ue, uez = eval_jet_and_deriv(ve, h)
        uo, uoz = eval_jet_and_deriv(vo, h)
        z += h
        s += h_mag
        # Grow step gently if very accurate
        if max(err_e, err_o) < tol * mp.mpf('1e-4'):
            ds_step = min(ds_step * mp.mpf('1.25'), mp.mpf('0.15'))
        else:
            ds_step = h_mag

    # Final g at z_target
    _, _, _, _, g_end, _ = surface_jets(z_target, c, beta, m, delta, deg=2, g_prev=g_prev)
    g0 = g_end[0]
    ue_p = uez / g0
    uo_p = uoz / g0
    W_uo = ue * uo_p - ue_p * uo
    return ue, ue_p, uo, uo_p, g0, abs(W_uo - 1)


# ============================================================
# Warm-up W1: Harmonic oscillator Q = A - k^2 s^2, g = 1
# ============================================================

def run_warmup_W1(dps=40, N_loop=256):
    mp.mp.dps = dps
    A = mp.mpf(5)
    k = mp.mpf(2)
    R = mp.mpf('2.5')  # encloses +-sqrt(5)/2 ~= +-1.118

    g_jet = [mp.mpc(1)] + [mp.mpc(0)] * 8
    y0_prev = None
    I0_sum = mp.mpc(0)
    I2_sum = mp.mpc(0)
    I4_sum = mp.mpc(0)
    dt = 2 * mp.pi / N_loop

    hs = []
    for j in range(N_loop):
        t = j * dt
        s = R * mp.exp(1j * t)
        ds = 1j * s
        # Q(s + h) = (A - k^2 s^2) - 2 k^2 s h - k^2 h^2
        Q_jet = [mp.mpc(0)] * 8
        Q_jet[0] = A - k**2 * s**2
        Q_jet[1] = -2 * k**2 * s
        Q_jet[2] = -k**2
        w = wkb_from_g_Q(g_jet, Q_jet, y0_prev=y0_prev)
        y0_prev = w["y0"]
        I0_sum += w["y0"] * ds * dt
        I2_sum += w["y2"] * ds * dt
        I4_sum += w["y4"] * ds * dt
        hs.append((t, mp.re(w["E"] * ds)))

    # Find sigma_1 from Q1->Q2 arc (around t = pi/2)
    idx_q12 = N_loop // 4
    sigma1 = mp.mpf(1) if hs[idx_q12][1] > 0 else mp.mpf(-1)

    I0 = (sigma1 / 2) * mp.re(I0_sum)
    I2 = (sigma1 / 2) * mp.re(I2_sum)
    I4 = (sigma1 / 2) * mp.re(I4_sum)
    I0_exact = mp.pi * A / (2 * k)

    print("=== WARM-UP W1 (Q = A - k^2 s^2, A=5, k=2, R=2.5) ===")
    print(f"dps={dps}, N_loop={N_loop}, sigma_1={int(sigma1)}")
    print(f"I0 exact    = {mp.nstr(I0_exact, 35)}")
    print(f"I0 computed = {mp.nstr(I0, 35)}")
    print(f"|I0 - exact|= {mp.nstr(abs(I0 - I0_exact), 6)}")
    print(f"|I2|        = {mp.nstr(abs(I2), 6)}  (|oint y2 ds| = {mp.nstr(abs(I2_sum), 6)})")
    print(f"|I4|        = {mp.nstr(abs(I4), 6)}  (|oint y4 ds| = {mp.nstr(abs(I4_sum), 6)})")
    print()


# ============================================================
# Run a single case
# ============================================================

def run_case(case_id, c, beta, m, delta, p0, p1, p2, dps, N_loop, n_panels):
    t_start = time.time()
    mp.mp.dps = dps
    c = mp.mpf(str(c))
    beta = mp.mpf(str(beta))
    m = mp.mpf(str(m))
    delta = mp.mpf(str(delta))
    p0 = mp.mpf(str(p0))
    p1 = mp.mpf(str(p1))
    p2 = mp.mpf(str(p2))

    grid, g_jump, y0_jump = build_loop_grid(c, beta, m, delta, p0, p1, p2, N_loop)
    winds = winding_numbers(grid)
    min_E = min(abs(pt["w"]["E"]) for pt in grid)

    roots = find_turning_points(grid, c, beta, m, delta, p0, p1, p2)

    # Check hypotheses H1..H4
    wQ = int(mp.nint(winds["Q"][0]))
    wg2 = int(mp.nint(winds["g2"][0]))
    wr = int(mp.nint(winds["r"][0]))
    H1 = (wg2 == 0 and wr == 0 and abs(winds["g2"][0]) < 1e-6 and abs(winds["r"][0]) < 1e-6)
    H2 = (wQ == 2 and abs(winds["Q"][0] - 2) < 1e-6)
    H3 = (min_E > 0)

    # Check H4: exactly 4 turning points, one in each open quadrant
    quads = []
    root_zs = []
    for rt in roots:
        z, _, _, _ = eval_on_loop(rt, grid, c, beta, m, delta, p0, p1, p2)
        root_zs.append(z)
        x, y = mp.re(z), mp.im(z)
        if x > 0 and y > 0:
            quads.append(1)
        elif x < 0 and y > 0:
            quads.append(2)
        elif x < 0 and y < 0:
            quads.append(3)
        elif x > 0 and y < 0:
            quads.append(4)
        else:
            quads.append(0)

    H4 = (len(roots) == 4 and quads == [1, 2, 3, 4])

    # Sort roots starting at Q1 if H4 holds
    out = {
        "case": case_id, "dps": dps, "N_loop": N_loop, "n_panels": n_panels,
        "winds": winds, "wQ": wQ, "wg2": wg2, "wr": wr,
        "g_jump": g_jump, "y0_jump": y0_jump,
        "min_E": min_E, "roots": roots, "root_zs": root_zs, "quads": quads,
        "H1": H1, "H2": H2, "H3": H3, "H4": H4,
    }

    if not (H1 and H2 and H3 and H4):
        out["H5"] = False
        out["status"] = "NOT APPLICABLE"
        out["elapsed"] = time.time() - t_start
        return out

    # Compute sigma_j on each arc
    sigmas = []
    for j in range(4):
        t_a = roots[j]
        t_b = roots[(j + 1) % 4]
        if t_b < t_a:
            t_b += 2 * mp.pi
        t_mid = (t_a + t_b) / 2
        _, _, _, h_mid = eval_on_loop(t_mid, grid, c, beta, m, delta, p0, p1, p2)
        sigmas.append(mp.mpf(1) if h_mid > 0 else mp.mpf(-1))

    sigma1 = sigmas[0]
    out["sigmas"] = sigmas

    # Loop integrals I0, I2, I4
    dt = 2 * mp.pi / N_loop
    int_y0 = sum(pt["w"]["y0"] * pt["g"] * pt["dz"] for pt in grid) * dt
    int_y2 = sum(pt["w"]["y2"] * pt["g"] * pt["dz"] for pt in grid) * dt
    int_y4 = sum(pt["w"]["y4"] * pt["g"] * pt["dz"] for pt in grid) * dt
    int_E = int_y0 + int_y2 + int_y4

    I0 = (sigma1 / 2) * mp.re(int_y0)
    I2 = (sigma1 / 2) * mp.re(int_y2)
    I4 = (sigma1 / 2) * mp.re(int_y4)
    I_tot = I0 + I2 + I4

    out["I0"] = I0
    out["I2"] = I2
    out["I4"] = I4
    out["I_tot"] = I_tot
    out["im_int_E"] = abs(mp.im(int_E))

    # Arc integrals J_1..J_4
    gl_nw = gl_nodes_weights(16)
    Js = []
    for j in range(4):
        Jj = integrate_J_arc(roots[j], roots[(j + 1) % 4], grid, c, beta, m, delta, p0, p1, p2, n_panels, gl_nw)
        Js.append(Jj)
    out["Js"] = Js

    H5 = all(Jj < mp.log(3) for Jj in Js)
    out["H5"] = H5

    if H5:
        B = -mp.mpf('0.5') * sum(mp.log(1 - (mp.exp(Jj) - 1) / 2) for Jj in Js)
    else:
        B = mp.nan
    out["B"] = B

    # Exact ODE integration to all four P_j
    a_list = []
    b_list = []
    w_errs = []
    for j in range(4):
        z_j, _, wk, _ = eval_on_loop(roots[j], grid, c, beta, m, delta, p0, p1, p2)
        ue, ue_p, uo, uo_p, g_ode, w_err = integrate_ode_to_point(z_j, c, beta, m, delta, order=28)
        # Check g agreement
        assert abs(g_ode - wk["g"]) < mp.mpf('1e-10'), f"g mismatch at P_{j+1}"
        w_errs.append(w_err)
        wj = wk["E"] ** (-mp.mpf('0.5'))
        wj_p = wj * (sigmas[j] * wk["E"] - wk["Ep"] / (2 * wk["E"]))
        aj = wj * uo_p - wj_p * uo
        bj = -(wj * ue_p - wj_p * ue)
        a_list.append(aj)
        b_list.append(bj)

    def W(i, k):
        return a_list[i] * b_list[k] - b_list[i] * a_list[k]

    W12 = W(0, 1)
    W34 = W(2, 3)
    W23 = W(1, 2)
    W41 = W(3, 0)
    X = (W12 * W34) / (W23 * W41)
    Theta_full = mp.mpf('0.5') * mp.log(abs(X))

    # Shortcut from a_1, b_1
    a1, b1 = a_list[0], b_list[0]
    Theta_short = -mp.log(abs(mp.tan(mp.arg(a1 * mp.conj(b1)))))
    shortcut_diff = abs(Theta_full - Theta_short)

    err = abs(Theta_full - I_tot)

    out["X"] = X
    out["Theta_full"] = Theta_full
    out["Theta_short"] = Theta_short
    out["shortcut_diff"] = shortcut_diff
    out["max_W_err"] = max(w_errs)
    out["err"] = err

    if not H5:
        out["status"] = "NOT APPLICABLE"
    elif err <= B:
        out["status"] = "HOLDS"
    else:
        out["status"] = "VIOLATED"

    out["elapsed"] = time.time() - t_start
    return out


def main():
    t_all = time.time()
    print(f"Python: {sys.version.split()[0]}, mpmath: {mp.__version__}")
    print()

    # Warm-up W1
    run_warmup_W1(dps=40, N_loop=256)

    # Loop definitions
    LoopA = (-0.408, 0.472, -0.072)
    LoopB = (-0.672, 0.670, -0.011)

    cases = [
        (1, 0.5, 1.0,  20,   0.0, LoopA),
        (2, 0.5, 1.0,  40,   0.0, LoopA),
        (3, 0.5, 1.0,  80,   0.0, LoopA),
        (4, 0.5, 1.0, 160,   0.0, LoopA),
        (5, 1.0, 1.0,  40,   0.0, LoopB),
        (6, 1.0, 1.0,  80,   0.0, LoopB),
        (7, 1.0, 1.0, 160,   0.0, LoopB),
        (8, 0.5, 1.0,  80, 152.8, LoopA),
        (9, 1.0, 1.0,  80, 216.1, LoopB),
    ]

    # Base: dps=40, N_loop=256, n_panels=8 (128 GL nodes per arc)
    # Refined: dps=50, N_loop=512, n_panels=16 (256 GL nodes per arc)
    base_cfg = (40, 256, 8)
    ref_cfg = (50, 512, 16)

    print(f"Base config:    dps={base_cfg[0]}, N_loop={base_cfg[1]}, GL_nodes_per_arc={16*base_cfg[2]}")
    print(f"Refined config: dps={ref_cfg[0]}, N_loop={ref_cfg[1]}, GL_nodes_per_arc={16*ref_cfg[2]}")
    print()

    for cid, c, beta, m, delta, (p0, p1, p2) in cases:
        b = run_case(cid, c, beta, m, delta, p0, p1, p2, *base_cfg)
        r = run_case(cid, c, beta, m, delta, p0, p1, p2, *ref_cfg)

        print(f"================ CASE {cid} (c={c}, m={m}, delta={delta}, Loop={'A' if (p0,p1,p2)==LoopA else 'B'}) ================")
        print(f"  Winding numbers (arg / contour): Q=({mp.nstr(r['winds']['Q'][0],8)} / {mp.nstr(r['winds']['Q'][1],8)}), "
              f"g^2=({mp.nstr(r['winds']['g2'][0],8)} / {mp.nstr(r['winds']['g2'][1],8)}), "
              f"r=({mp.nstr(r['winds']['r'][0],8)} / {mp.nstr(r['winds']['r'][1],8)})")
        print(f"  Loop closure jumps: |dg|={mp.nstr(r['g_jump'],4)}, |dy0|={mp.nstr(r['y0_jump'],4)}")
        print(f"  Smallest |E| on loop: {mp.nstr(r['min_E'], 10)}")
        print(f"  Turning points ({len(r['roots'])}, quads={r['quads']}):")
        for idx, (rt, rz) in enumerate(zip(r["roots"], r["root_zs"])):
            print(f"    P_{idx+1}: t = {mp.nstr(rt, 12)}, z = {mp.nstr(mp.re(rz), 10)} + {mp.nstr(mp.im(rz), 10)}i")
        print(f"  Hypotheses: H1={r['H1']}, H2={r['H2']}, H3={r['H3']}, H4={r['H4']}, H5={r['H5']}")
        if "Js" in r:
            print(f"  sigmas: {[int(s) for s in r['sigmas']]}")
            print(f"  J_1..J_4: " + ", ".join(mp.nstr(Jj, 10) for Jj in r["Js"]) + f"  (ln 3 = {mp.nstr(mp.log(3), 10)})")
            print(f"  I0      = {mp.nstr(r['I0'], 15)}")
            print(f"  I2      = {mp.nstr(r['I2'], 15)}")
            print(f"  I4      = {mp.nstr(r['I4'], 15)}")
            print(f"  I0+I2+I4= {mp.nstr(r['I_tot'], 15)}")
            print(f"  Theta_G = {mp.nstr(r['Theta_full'], 15)}")
            print(f"  |Theta_full - Theta_shortcut| (W2 check) = {mp.nstr(r['shortcut_diff'], 6)}")
            print(f"  max |W(u_e,u_o) - 1| = {mp.nstr(r['max_W_err'], 6)}")
            print(f"  True error |Theta_G - (I0+I2+I4)| = {mp.nstr(r['err'], 12)}")
            if r["H5"]:
                print(f"  Bound B                           = {mp.nstr(r['B'], 12)}")
                print(f"  Ratio B / error                   = {mp.nstr(r['B'] / r['err'], 8)}")
            else:
                print(f"  Bound B                           = N/A (H5 fails: J_j >= ln 3)")
            # Refinement deltas
            dI = abs(r["I_tot"] - b["I_tot"])
            dT = abs(r["Theta_full"] - b["Theta_full"])
            dE = abs(r["err"] - b["err"])
            dJ = max(abs(r["Js"][j] - b["Js"][j]) for j in range(4))
            dB = abs(r["B"] - b["B"]) if (r["H5"] and b["H5"]) else mp.nan
            print(f"  Refinement deltas (base->ref): dI={mp.nstr(dI,4)}, dTheta={mp.nstr(dT,4)}, dErr={mp.nstr(dE,4)}, max_dJ={mp.nstr(dJ,4)}, dB={mp.nstr(dB,4)}")
        print(f"  STATUS: {r['status']}  (base={b['elapsed']:.2f}s, ref={r['elapsed']:.2f}s)")
        print()

    print(f"Total runtime: {time.time() - t_all:.2f}s")

if __name__ == "__main__":
    main()
