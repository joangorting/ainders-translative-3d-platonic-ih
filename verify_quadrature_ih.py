#!/usr/bin/env python3
"""
Independent 3D Real-Axis Gauss-Hermite Quadrature Cross-Check for Exact Q(sqrt(5)) I_h Certificates.

Evaluates the continuous 3D inverse Fourier integral:
  f(x) = int_{R^3} g_hat(sqrt(pi)*u) exp(-pi ||u||^2) exp(2*pi*i * x.u) du
       = pi^{-3/2} int_{R^3} g_hat(w) exp(-||w||^2) exp(2*i * z.w) dw   (z = sqrt(pi)*x)
directly on a Q^3 tensor-product Gauss-Hermite grid (Q = 2*d + 24; 58^3 = 195,112 nodes for d=17,
54^3 = 157,464 nodes for d=15) WITHOUT using the analytical Fourier transform FT_1d, H_prod,
or even-Hermite conversion!

Verifies:
  1. min(g_hat_grid) >= -1e-10 across all Q^3 grid points.
  2. |Im(f_quad)| < 1e-11 and |Re(f_quad) - P_even_herm(z) * exp(-||z||^2)| < 1e-10
     at the origin, vertices, edge midpoints, face centers, and generic Weyl-chamber points.
  3. Both f_quad < 0 and f_cert < 0 at every non-origin exterior test point.
"""
import fractions
import json
import math
import os
import sys
import numpy as np
from numpy.polynomial.hermite import hermgauss

if not __debug__:
    raise SystemExit("QUADRATURE CROSS-CHECK FAIL: run without -O / -OO")

F = fractions.Fraction
PHI = 0.5 * (1.0 + math.sqrt(5.0))
INV_PHI = 0.5 * (math.sqrt(5.0) - 1.0)
PHI2 = 0.5 * (3.0 + math.sqrt(5.0))


def check(cond, msg):
    if not cond:
        raise SystemExit(f"QUADRATURE CROSS-CHECK FAIL: {msg}")


def exact_dyadic_scale(n: int) -> int:
    val = (1 << n) * math.factorial(n)
    return 1 << ((val.bit_length() - 1) // 2)


def eval_even_hermite_q(d: int, z: float) -> np.ndarray:
    t = z * z
    D = [float(exact_dyadic_scale(2 * k)) for k in range(d + 1)]
    q = np.empty(d + 1, dtype=np.float64)
    q[0] = 1.0
    if d >= 1:
        q[1] = (8.0 * t - 2.0) / D[1]
    for k in range(1, d):
        sc = D[k] / D[k + 1]
        sc2 = D[k - 1] / D[k + 1]
        q[k + 1] = (8.0 * sc * t - (8 * k + 2) * sc) * q[k] - 8 * k * (2 * k - 1) * sc2 * q[k - 1]
    return q


def eval_g_hat_direct_on_grid(cert: dict, sys_q5: dict, nodes_w: np.ndarray) -> np.ndarray:
    """
    Evaluate g_hat(w) directly from W_int / DEN and the symmetry-adapted Harmonic-Laguerre
    basis psi_{full, r, i}(w) on the Q x Q x Q tensor grid WITHOUT using H_prod!
    """
    d = int(cert["d"])
    DEN = float(cert["DEN"])
    Q = len(nodes_w)
    Q3 = Q * Q * Q

    # Precompute 1D monomial powers w^a on nodes_w for a=0..d
    w_pows = [nodes_w ** a for a in range(d + 1)]
    R2_grid = (w_pows[2][:, None, None] + w_pows[2][None, :, None] + w_pows[2][None, None, :]).ravel()

    # Precompute radial polynomials L_{j,l}(||w||^2) on Q^3 flattened grid
    L_grid = {}
    for (j, l), poly_q in sys_q5["lag_scaled"].items():
        val = np.zeros(Q3, dtype=np.float64)
        for cf in reversed(poly_q):
            val = val * R2_grid + float(cf)
        L_grid[(j, l)] = val

    G_flat = np.zeros(Q3, dtype=np.float64)
    for full in ("Ag", "T1g", "T2g", "Gg", "Hg", "Au", "T1u", "T2u", "Gu", "Hu"):
        entries = sys_q5["entries_d"][full]
        m = len(entries)
        if m == 0:
            continue
        W_mat = np.array(cert["W_int"][full], dtype=np.float64) / DEN
        nm = full[:-1]
        d_pi, _, W_pi = sys_q5["irreps"][nm]
        copies = sys_q5["harm_copies"][full]

        # Pre-evaluate angular polynomials h_{p, i}(w) for each component i
        for comp in range(d_pi):
            wi = float(W_pi[comp])
            H_comp = []
            for (_, comps) in copies:
                acc = np.zeros((Q, Q, Q), dtype=np.float64)
                for (a, b, c), q5v in comps[comp].items():
                    vf = q5v.to_float()
                    if vf != 0.0:
                        acc += vf * (w_pows[a][:, None, None] * w_pows[b][None, :, None] * w_pows[c][None, None, :])
                H_comp.append(acc.ravel())

            Psi = np.empty((m, Q3), dtype=np.float64)
            for r, (j, l, p_idx) in enumerate(entries):
                Psi[r] = L_grid[(j, l)] * H_comp[p_idx]
            WPsi = W_mat @ Psi
            G_flat += wi * np.sum(Psi * WPsi, axis=0)

    return G_flat.reshape(Q, Q, Q)


def run_crosscheck(json_path: str):
    here = os.path.dirname(os.path.abspath(__file__))
    if here not in sys.path:
        sys.path.insert(0, here)
    import verify_exact_ih as vex

    cert = vex.load_json_no_dups(json_path)
    body = cert["body"]
    d = int(cert["d"])
    s = float(F(cert["geom"]["s_q"]))
    sys_q5 = vex.build_exact_q5_system_from_cert(d, cert["T_q_harm"])

    Q = 2 * d + 24
    nodes_w, weights_w = hermgauss(Q)
    G_grid = eval_g_hat_direct_on_grid(cert, sys_q5, nodes_w)
    inv_pi32 = math.pi ** (-1.5)

    min_G = float(np.min(G_grid))
    check(min_G >= -1e-10, f"g_hat negative on {Q}^3 quadrature grid: {min_G:.3e}")

    # Parse certified even-Hermite coefficients (independent of monomial expansion!)
    eh_terms = []
    for kstr, pair in cert["c_even_herm_Q5"].items():
        k1, k2, k3 = (int(x) for x in kstr.split(","))
        cf = float(F(pair[0])) + float(F(pair[1])) * math.sqrt(5.0)
        if cf != 0.0:
            eh_terms.append((k1, k2, k3, cf))

    if body == "dodecahedron":
        lam_f = (1.0 + math.sqrt(5.0) / 5.0) * s
        pts = [
            ("origin",            (0.0, 0.0, 0.0)),
            ("face_center_5fold", (0.0, lam_f * PHI, lam_f)),
            ("edge_mid_2fold",    (0.0, 2.0 * PHI * s, 0.0)),
            ("vertex_3fold",      (2.0 * INV_PHI * s, 2.0 * PHI * s, 0.0)),
            ("vertex_cube",       (2.0 * s, 2.0 * s, 2.0 * s)),
            ("facet_mid_5_2",     (0.0, 0.5 * (lam_f * PHI + 2.0 * PHI * s), 0.5 * lam_f)),
            ("generic_1",         (0.35 * s, 3.15 * s, 0.70 * s)),
            ("generic_2",         (0.60 * s, 3.05 * s, 0.45 * s)),
        ]
    else:
        lam_f = (2.0 * PHI2 / 3.0) * s
        pts = [
            ("origin",            (0.0, 0.0, 0.0)),
            ("face_center_3fold", (lam_f * INV_PHI, lam_f * PHI, 0.0)),
            ("edge_mid_2fold",    (0.0, 2.0 * PHI * s, 0.0)),
            ("vertex_5fold",      (0.0, 2.0 * PHI * s, 2.0 * s)),
            ("facet_mid_3_5",     (0.5 * lam_f * INV_PHI, 0.5 * (lam_f * PHI + 2.0 * PHI * s), s)),
            ("facet_mid_3_2",     (0.5 * lam_f * INV_PHI, 0.5 * (lam_f * PHI + 2.0 * PHI * s), 0.0)),
            ("generic_1",         (0.45 * s, 3.10 * s, 0.85 * s)),
            ("generic_2",         (0.25 * s, 3.35 * s, 1.10 * s)),
        ]

    max_abs_err = 0.0
    max_imag_err = 0.0
    for lbl, (z1, z2, z3) in pts:
        # Full complex exponential e^{2 i z.w} (does NOT even assume parity!)
        e1 = weights_w * np.exp(2j * z1 * nodes_w)
        e2 = weights_w * np.exp(2j * z2 * nodes_w)
        e3 = weights_w * np.exp(2j * z3 * nodes_w)
        f_quad_c = inv_pi32 * complex(np.einsum("ijk,i,j,k->", G_grid, e1, e2, e3))
        f_quad = f_quad_c.real
        imag_err = abs(f_quad_c.imag)
        max_imag_err = max(max_imag_err, imag_err)
        check(imag_err < 1e-11, f"Non-zero imaginary Fourier integral at {lbl}: {imag_err:.3e}")

        q1 = eval_even_hermite_q(d, z1)
        q2 = eval_even_hermite_q(d, z2)
        q3 = eval_even_hermite_q(d, z3)
        P_val = sum(cf * q1[k1] * q2[k2] * q3[k3] for (k1, k2, k3, cf) in eh_terms)
        f_cert = P_val * math.exp(-(z1 * z1 + z2 * z2 + z3 * z3))
        err = abs(f_quad - f_cert)
        max_abs_err = max(max_abs_err, err)
        check(err < 1e-10, f"Quadrature mismatch at {lbl}: quad={f_quad:.12e} vs cert={f_cert:.12e} (err={err:.3e})")
        if lbl != "origin":
            check(f_quad < 0.0 and f_cert < 0.0, f"Non-negative f(x) at {lbl}: quad={f_quad:.3e}, cert={f_cert:.3e}")

    py_ver = f"{sys.version_info.major}.{sys.version_info.minor}.{sys.version_info.micro}"
    print(
        f"[IH QUADRATURE CROSS-CHECK PASS] {body} (d={d}, Q={Q}^3={Q**3} nodes, Python {py_ver}, NumPy {np.__version__}): "
        f"min(g_hat_grid)={min_G:+.3e} (gate >= -1e-10), max|Im|={max_imag_err:.2e}, "
        f"max|f_quad - f_cert|={max_abs_err:.3e} (gate < 1e-10 across {len(pts)} points)!",
        flush=True,
    )


def main():
    if len(sys.argv) != 2:
        sys.exit("Usage: verify_quadrature_ih.py <cert.json>")
    run_crosscheck(sys.argv[1])


if __name__ == "__main__":
    main()
