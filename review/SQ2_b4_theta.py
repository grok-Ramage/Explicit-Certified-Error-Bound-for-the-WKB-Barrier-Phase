"""
SQ2_b4_theta.py
High-precision (55+ verified digits) computation of Theta_G for B1:
  c = 0.5, beta = 1, m = 80, delta = 0, p0 = -0.408, p1 = 0.472, p2 = -0.072
from exact solutions w_1, w_2, w_3, w_4 of v'' = Q v via a high-order Taylor ODE
integrator in python-flint (Arb), verified at two independent step sizes / precisions.
"""
import time
import flint
from flint import arb, acb, acb_series, ctx
from SQ2_certify import frac_to_arb, acb_series_sqrt_branch, eval_wkb_jet_in_t


def eval_pq_series(t0: arb, params: dict, order: int, g_hint: acb):
    """
    Compute p(tau) = g(z(t0+tau)) * z'(t0+tau) and q(tau) = p(tau) * Q(z(t0+tau))
    as acb_series of length order around t0.
    """
    c = params["c"]
    beta = params["beta"]
    m2 = params["m"] ** 2
    delta = params["delta"]
    p0 = params["p0"]
    p1 = params["p1"]
    p2 = params["p2"]

    old_cap = ctx.cap
    ctx.cap = order + 1
    try:
        t_ser = acb_series([acb(t0), acb(1)], order + 1)
        exponent = acb(p0) + (t_ser * 2).cos() * p1 + (t_ser * 4).cos() * p2 + t_ser * acb(0, 1)
        z = exponent.exp()
        dz = z.derivative()

        ctx.cap = order
        z_q = acb_series([z[k] for k in range(order)], order)
        dz_q = acb_series([dz[k] for k in range(order)], order)

        z2 = z_q * z_q
        ebz2 = (-z2 * beta).exp()
        r_q = acb(1) + z2 * ebz2 * c
        bz2 = z2 * beta
        rz_q = z_q * (acb(1) - bz2) * ebz2 * (c * 2)
        rzz_q = (acb(1) - bz2 * 5 + bz2 * bz2 * 2) * ebz2 * (c * 2)

        g2 = acb(1) + rz_q * rz_q
        g = acb_series_sqrt_branch(g2, sign_hint=g_hint)

        inv_r = acb_series([1], order) / r_q
        inv_r2 = inv_r * inv_r
        inv_g2 = acb_series([1], order) / g2
        inv_g4 = inv_g2 * inv_g2

        Q = (
            acb(delta)
            - (acb(1) - inv_r2) * m2
            + rzz_q * inv_g4 * inv_r * (arb(1) / 2)
            - rz_q * rz_q * inv_g2 * inv_r2 * (arb(1) / 4)
        )
        p = g * dz_q
        q = p * Q
        return p, q, g[0]
    finally:
        ctx.cap = old_cap


def taylor_step(v0: acb, u0: acb, p_ser: acb_series, q_ser: acb_series, h: arb, order: int):
    """
    Advance (v, u) where dv/dt = p*u, du/dt = q*v by step h using Taylor series of degree order.
    """
    v = [acb(0)] * (order + 1)
    u = [acb(0)] * (order + 1)
    v[0] = v0
    u[0] = u0
    for n in range(order):
        sv = acb(0)
        su = acb(0)
        for j in range(n + 1):
            sv += p_ser[j] * u[n - j]
            su += q_ser[j] * v[n - j]
        v[n + 1] = sv / (n + 1)
        u[n + 1] = su / (n + 1)

    vh = v[order]
    uh = u[order]
    for n in range(order - 1, -1, -1):
        vh = vh * h + v[n]
        uh = uh * h + u[n]
    return vh, uh


def transport_fundamental(t_a: arb, t_b: arb, params: dict, n_steps: int, order: int, g_start: acb):
    """
    Compute the 2x2 fundamental transition matrix Phi(t_a -> t_b) for (v, v')
    along [t_a, t_b] using n_steps uniform Taylor steps of degree order.
    """
    h = (t_b - t_a) / n_steps
    v1, u1 = acb(1), acb(0)
    v2, u2 = acb(0), acb(1)
    g_curr = g_start
    for k in range(n_steps):
        tk = t_a + h * k
        p_ser, q_ser, g_val = eval_pq_series(tk, params, order, g_hint=None)
        if (g_val * g_curr.conjugate()).real < 0:
            p_ser = -p_ser
            q_ser = -q_ser
            g_val = -g_val
        assert (g_val * g_curr.conjugate()).real > 0
        g_curr = g_val
        v1, u1 = taylor_step(v1, u1, p_ser, q_ser, h, order)
        v2, u2 = taylor_step(v2, u2, p_ser, q_ser, h, order)
    _, _, g_end = eval_pq_series(t_b, params, 2, g_hint=None)
    if (g_end * g_curr.conjugate()).real < 0:
        g_end = -g_end
    return ((v1, v2), (u1, u2)), g_end


def eval_point_continuous(t_target: arb, params: dict, n_track: int = 200):
    """
    Continuously track g(t) and y0(t) from t=0 to t_target and return E(t), E'(t) (= dE/ds),
    h(t), h'(t), g(t), y0(t).
    """
    pt0 = eval_wkb_jet_in_t(arb(0), params, n_rho=1, n_f=3)
    g_curr = pt0["g"] if pt0["g"].real > 0 else -pt0["g"]
    y0_curr = acb(0, (-pt0["Q"].real).sqrt())

    for k in range(1, n_track + 1):
        tk = t_target * k / n_track
        pt = eval_wkb_jet_in_t(tk, params, n_rho=1, n_f=3)
        g_val = pt["g"] if (pt["g"] * g_curr.conjugate()).real > 0 else -pt["g"]
        y0_val = pt["y0"] if (pt["y0"] * y0_curr.conjugate()).real > 0 else -pt["y0"]
        g_curr, y0_curr = g_val, y0_val

    pt = eval_wkb_jet_in_t(t_target, params, n_rho=1, n_f=3, g_hint=g_curr, y0_hint=y0_curr)
    E_val = pt["E_ser"][0]
    dE_dt = pt["E_ser"][1]
    ds_dt = pt["f_ser"][0] / E_val
    E_prime = dE_dt / ds_dt
    return {
        "E": E_val,
        "E_prime": E_prime,
        "h": pt["f_ser"][0].real,
        "hp": pt["f_ser"][1].real,
        "g": pt["g"],
        "y0": pt["y0"],
    }


def compute_theta_G(param_strs: dict, dps: int = 80, n_steps_per_arc: int = 80, order: int = 36):
    t0 = time.perf_counter()
    ctx.dps = dps
    params = {k: frac_to_arb(v) for k, v in param_strs.items()}
    pi = arb.pi()

    t1 = arb("0.714")
    info = eval_point_continuous(t1, params, n_track=100)
    g1, y01 = info["g"], info["y0"]
    for _ in range(12):
        pt = eval_wkb_jet_in_t(t1, params, n_rho=1, n_f=3)
        g_val = pt["g"] if (pt["g"] * g1.conjugate()).real > 0 else -pt["g"]
        y0_val = pt["y0"] if (pt["y0"] * y01.conjugate()).real > 0 else -pt["y0"]
        pt = eval_wkb_jet_in_t(t1, params, n_rho=1, n_f=3, g_hint=g_val, y0_hint=y0_val)
        g1, y01 = pt["g"], pt["y0"]
        h_val = pt["f_ser"][0].real
        hp_val = pt["f_ser"][1].real
        t1 = (t1 - h_val / hp_val).mid()

    info1 = eval_point_continuous(t1, params, n_track=100)

    t_pts = [t1, pi - t1, pi + t1, 2 * pi - t1]
    infos = [eval_point_continuous(tp, params, n_track=200) for tp in t_pts]

    arc_bounds = [
        (t_pts[0], t_pts[1]),
        (t_pts[1], t_pts[2]),
        (t_pts[2], t_pts[3]),
        (t_pts[3], t_pts[0] + 2 * pi),
    ]
    sigmas = []
    for ta, tb in arc_bounds:
        tm = (ta + tb) / 2
        im = eval_point_continuous(tm, params, n_track=200)
        sigmas.append(+1 if im["h"] > 0 else -1)

    init_vecs = []
    for j in range(4):
        Ej = infos[j]["E"]
        Epj = infos[j]["E_prime"]
        wj = acb(1) / Ej.sqrt()
        wpj = wj * (sigmas[j] * Ej - Epj / (2 * Ej))
        init_vecs.append((wj, wpj))

    wronskians = []
    dets = []
    for j in range(4):
        ta, tb = arc_bounds[j]
        k = (j + 1) % 4
        Phi, g_end = transport_fundamental(ta, tb, params, n_steps_per_arc, order, infos[j]["g"])
        det = Phi[0][0] * Phi[1][1] - Phi[0][1] * Phi[1][0]
        dets.append(det)

        wj, wpj = init_vecs[j]
        wj_end = Phi[0][0] * wj + Phi[0][1] * wpj
        wpj_end = Phi[1][0] * wj + Phi[1][1] * wpj

        wk, wpk = init_vecs[k]
        W_jk = wj_end * wpk - wpj_end * wk
        wronskians.append(W_jk)

    W12, W23, W34, W41 = wronskians
    X = (W12 * W34) / (W23 * W41)
    Theta_G = abs(X).log() / 2
    elapsed = time.perf_counter() - t0
    return {
        "t1": t1,
        "h_t1": info1["h"],
        "sigmas": sigmas,
        "dets": dets,
        "W": wronskians,
        "X": X,
        "Theta_G": Theta_G,
        "elapsed": elapsed,
    }


if __name__ == "__main__":
    print(f"python-flint version: {flint.__version__}")
    b1_params = {"c": "0.5", "beta": "1", "m": "80", "delta": "0", "p0": "-0.408", "p1": "0.472", "p2": "-0.072"}

    print("=" * 76)
    print("B4: Exact ODE computation of Theta_G for B1 (two independent runs)")
    print("=" * 76)

    r1 = compute_theta_G(b1_params, dps=100, n_steps_per_arc=160, order=44)
    print(f"Run 1 (dps=100, n_steps=160/arc, order=44) in {r1['elapsed']:.3f}s:")
    print(f"  t1       = {r1['t1'].str(60)}")
    print(f"  |h(t1)|  = {abs(r1['h_t1']).str(10)}")
    print(f"  sigmas   = {r1['sigmas']}")
    print(f"  max |det(Phi)-1| = {max(abs(d - 1) for d in r1['dets']).str(10)}")
    print(f"  Theta_G  = {r1['Theta_G'].str(55)}")

    r2 = compute_theta_G(b1_params, dps=120, n_steps_per_arc=320, order=52)
    print(f"\nRun 2 (dps=120, n_steps=320/arc, order=52) in {r2['elapsed']:.3f}s:")
    print(f"  t1       = {r2['t1'].str(60)}")
    print(f"  max |det(Phi)-1| = {max(abs(d - 1) for d in r2['dets']).str(10)}")
    print(f"  Theta_G  = {r2['Theta_G'].str(55)}")

    diff = abs(r1["Theta_G"] - r2["Theta_G"])
    print(f"\nAgreement |Run1 - Run2| = {diff.str(10)}")

    ctx.dps = 50
    lo_cert = arb("-0.005619888037387537")
    hi_cert = arb("-0.005400435210858379")
    theta_val = r2["Theta_G"]
    in_range = bool(lo_cert < theta_val and theta_val < hi_cert)
    print(f"\nComparison with B1 certified range [{lo_cert.str(18)}, {hi_cert.str(18)}]:")
    print(f"  Theta_G inside certified B1 range? {in_range}")
    I_mid = arb("-0.005510161624122958")
    B_cert = arb("0.0001097263520849623")
    err = abs(theta_val - I_mid)
    print(f"  |Theta_G - (I0+I2+I4)| ≈ {err.str(12)}  (vs certified B <= {B_cert.str(12)})")
    print(f"  Ratio |Theta_G - (I0+I2+I4)| / B ≈ {(err / B_cert).str(8)}")
