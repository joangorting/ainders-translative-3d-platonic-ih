#!/usr/bin/env python3
"""
Deterministic Canonical ASCII Header Generator for Exact Q(sqrt(5)) 3D Translative I_h Polytopes
(Regular Dodecahedron & Regular Icosahedron, degree 2*d).

Reads cert_<body_name>_ih_d<d>.json and emits a pure-ASCII C++17 header with:
  - Exact outward-rounded binary64 intervals CertIv {lo, hi} for every Q(sqrt(5)) coefficient
    in the dyadic even-Hermite polynomial basis q_k(z^2) = H_{2k}(sqrt(2)*z)/D_{2k},
    verified in EXACT Q(sqrt(5)) arithmetic: Fraction(lo) <= a + b*sqrt(5) <= Fraction(hi)!
  - Exact binary64 dyadic recurrence arrays CERT_REC_ALPHA, CERT_REC_BETA, CERT_REC_GAMMA.
  - Exact outward-rounded binary64 intervals for sqrt(5), phi, phi^2, phi^{-1}, phi^{-2},
    R_tail^2, R_tail, active facet height H_FACET, and bounding radii for the single-facet
    1/120 I_h Weyl chamber C = {z1 >= 0, z3 >= 0, z2 >= phi^2 z1 + phi z3}.
"""
import fractions
import json
import math
import sys

if not __debug__:
    raise SystemExit("Run without -O / -OO")

F = fractions.Fraction
BODY_IDS = {"dodecahedron": 4, "icosahedron": 5}

def check(cond, msg):
    if not cond:
        raise SystemExit(f"HDR GEN FAIL: {msg}")

def exact_dyadic_scale(n: int) -> int:
    val = (1 << n) * math.factorial(n)
    return 1 << ((val.bit_length() - 1) // 2)

def q5_sign(a: F, b: F) -> int:
    A = a.numerator * b.denominator
    B = b.numerator * a.denominator
    if A == 0 and B == 0: return 0
    if A >= 0 and B >= 0: return 1
    if A <= 0 and B <= 0: return -1
    if A > 0: return 1 if A * A > 5 * B * B else -1
    return 1 if 5 * B * B > A * A else -1

def q5_le_rat(a: F, b: F, r: F) -> bool:
    """Exact test: a + b*sqrt(5) <= r."""
    return q5_sign(a - r, b) <= 0

def rat_le_q5(r: F, a: F, b: F) -> bool:
    """Exact test: r <= a + b*sqrt(5)."""
    return q5_sign(a - r, b) >= 0

def q5_to_iv_exact(a: F, b: F):
    """Exact outward-rounded binary64 enclosure [lo, hi] with lo <= a + b*sqrt(5) <= hi in R!"""
    if a == 0 and b == 0:
        return 0.0, 0.0
    # High-precision integer bracket for sqrt(5) to get tight initial float guess
    scale = 1 << 120
    m = math.isqrt(5 * scale * scale)
    s5_lo = F(m, scale)
    s5_hi = F(m + 1, scale)
    val_lo_q = a + (b * s5_lo if b >= 0 else b * s5_hi)
    val_hi_q = a + (b * s5_hi if b >= 0 else b * s5_lo)
    lo = float(val_lo_q)
    hi = float(val_hi_q)
    while not rat_le_q5(F(lo), a, b):
        lo = math.nextafter(lo, -math.inf)
    while not q5_le_rat(a, b, F(hi)):
        hi = math.nextafter(hi, math.inf)
    # Tighten inward if possible while staying exact!
    nxt_lo = math.nextafter(lo, math.inf)
    while nxt_lo <= hi and rat_le_q5(F(nxt_lo), a, b):
        lo = nxt_lo
        nxt_lo = math.nextafter(lo, math.inf)
    prv_hi = math.nextafter(hi, -math.inf)
    while prv_hi >= lo and q5_le_rat(a, b, F(prv_hi)):
        hi = prv_hi
        prv_hi = math.nextafter(hi, -math.inf)
    check(math.isfinite(lo) and math.isfinite(hi) and lo <= hi, f"Bad Q5 enclosure for ({a},{b})")
    check(rat_le_q5(F(lo), a, b) and q5_le_rat(a, b, F(hi)), f"Exact Q5 bracket failed for ({a},{b})")
    return lo, hi

def mul_up_exact(a: float, b: float) -> float:
    ex = F(a) * F(b)
    x = float(ex)
    while F(x) < ex: x = math.nextafter(x, math.inf)
    return x

def mul_dn_exact(a: float, b: float) -> float:
    ex = F(a) * F(b)
    x = float(ex)
    while F(x) > ex: x = math.nextafter(x, -math.inf)
    return x

def sqrt_q5_to_iv_exact(a: F, b: F, lo_bound: float, hi_bound: float):
    """Exact outward-rounded binary64 enclosure [lo, hi] for sqrt(a + b*sqrt(5)) > 0,
    verifying BOTH exact R-inequalities lo^2 <= a + b*sqrt(5) <= hi^2 AND hardware FE_UPWARD checks."""
    check(q5_sign(a, b) > 0, f"Non-positive sqrt_q5 arg ({a}, {b})")
    x = math.sqrt(float(a) + float(b) * math.sqrt(5.0))
    lo, hi = x, x
    while (not rat_le_q5(F(lo) * F(lo), a, b)) or mul_up_exact(lo, lo) > lo_bound:
        lo = math.nextafter(lo, -math.inf)
    while (not q5_le_rat(a, b, F(hi) * F(hi))) or mul_dn_exact(hi, hi) < hi_bound:
        hi = math.nextafter(hi, math.inf)
    check(lo > 0.0 and lo <= hi and math.isfinite(lo) and math.isfinite(hi), "Bad sqrt_q5")
    check(rat_le_q5(F(lo) * F(lo), a, b) and q5_le_rat(a, b, F(hi) * F(hi)), "sqrt_q5 exact fail")
    check(mul_up_exact(lo, lo) <= lo_bound and mul_dn_exact(hi, hi) >= hi_bound, "sqrt_q5 hw fail")
    return lo, hi


def add_up_exact(a: float, b: float) -> float:
    ex = F(a) + F(b)
    x = float(ex)
    while F(x) < ex: x = math.nextafter(x, math.inf)
    return x

def add_dn_exact(a: float, b: float) -> float:
    ex = F(a) + F(b)
    x = float(ex)
    while F(x) > ex: x = math.nextafter(x, -math.inf)
    return x

def sub_up_exact(a: float, b: float) -> float:
    return add_up_exact(a, -b)

def sub_dn_exact(a: float, b: float) -> float:
    return add_dn_exact(a, -b)

def q5_hw_quad_iv(a_q: F, b_q: F, mult2_offset: float, sq_target: float, negate: bool = False):
    """Outward enclosure [lo, hi] for a_q + b_q*sqrt(5) satisfying hardware FE_UPWARD check:
    if not negate: (2*x + mult2_offset)^2 == sq_target (monotone increasing in x)
    if negate:     (mult2_offset - 2*x)^2 == sq_target (monotone decreasing in x)."""
    lo, hi = q5_to_iv_exact(a_q, b_q)
    if not negate:
        while True:
            t = add_up_exact(mul_up_exact(2.0, lo), mult2_offset)
            if t > 0.0 and mul_up_exact(t, t) <= sq_target:
                break
            lo = math.nextafter(lo, -math.inf)
        while True:
            t = add_dn_exact(mul_dn_exact(2.0, hi), mult2_offset)
            if t > 0.0 and mul_dn_exact(t, t) >= sq_target:
                break
            hi = math.nextafter(hi, math.inf)
    else:
        while True:
            t = sub_dn_exact(mult2_offset, mul_up_exact(2.0, lo))
            if t > 0.0 and mul_dn_exact(t, t) >= sq_target:
                break
            lo = math.nextafter(lo, -math.inf)
        while True:
            t = sub_up_exact(mult2_offset, mul_dn_exact(2.0, hi))
            if t > 0.0 and mul_up_exact(t, t) <= sq_target:
                break
            hi = math.nextafter(hi, math.inf)
    check(rat_le_q5(F(lo), a_q, b_q) and q5_le_rat(a_q, b_q, F(hi)), "q5_hw_quad_iv exact fail")
    return lo, hi

def fmt_d(x: float) -> str:
    if x == 0.0: return "0.0"
    s = repr(float(x))
    check(float(s) == x, f"Non-round-trip float repr: {x}")
    return s

def fmt_iv(lo: float, hi: float) -> str:
    return "{" + fmt_d(lo) + ", " + fmt_d(hi) + "}"

def render_header_text(cert: dict):
    body = cert["body"]
    check(body in BODY_IDS, f"Unknown body: {body}")
    body_id = BODY_IDS[body]
    d = int(cert["d"])
    c_eh = cert["c_even_herm_Q5"]

    terms = []
    for key_s, ab in c_eh.items():
        k1, k2, k3 = (int(x) for x in key_s.split(","))
        a_q, b_q = F(ab[0]), F(ab[1])
        lo, hi = q5_to_iv_exact(a_q, b_q)
        terms.append((k1, k2, k3, lo, hi))
    terms.sort(key=lambda x: (x[0], x[1], x[2]))
    expected_n_terms = (d + 1) * (d + 2) * (d + 3) // 6
    check(len(terms) == expected_n_terms, f"Expected {expected_n_terms} terms, got {len(terms)}")

    # Exact dyadic recurrence constants
    D = [exact_dyadic_scale(2 * k) for k in range(d + 1)]
    alpha_list, beta_list, gamma_list = [], [], []
    for k in range(d):
        if k == 0:
            a_q, b_q, g_q = F(8, D[1]), F(2, D[1]), F(0)
        else:
            a_q = F(8 * D[k], D[k + 1])
            b_q = F((8 * k + 2) * D[k], D[k + 1])
            g_q = F(8 * k * (2 * k - 1) * D[k - 1], D[k + 1])
        af, bf, gf = float(a_q), float(b_q), float(g_q)
        check(F(af) == a_q and F(bf) == b_q and F(gf) == g_q, f"Recurrence not exact binary64 at k={k}")
        alpha_list.append(af); beta_list.append(bf); gamma_list.append(gf)

    # Exact algebraic geometry constants in Q(sqrt(5))!
    geom = cert["geom"]
    s_q = F(geom["s_q"])
    R2_q = F(geom["R2_tail_q"])
    check(s_q > 0 and R2_q > 0, "Positive s_q and R2_tail_q required")

    r2_lo, r2_hi = q5_to_iv_exact(R2_q, F(0))
    rt_lo, rt_hi = sqrt_q5_to_iv_exact(R2_q, F(0), r2_lo, r2_hi)
    s5_lo, s5_hi = sqrt_q5_to_iv_exact(F(5), F(0), 5.0, 5.0)
    phi_lo, phi_hi = q5_hw_quad_iv(F(1, 2), F(1, 2), -1.0, 5.0, negate=False)
    phi2_lo, phi2_hi = q5_hw_quad_iv(F(3, 2), F(1, 2), -3.0, 5.0, negate=False)
    inv_phi_lo, inv_phi_hi = q5_hw_quad_iv(F(-1, 2), F(1, 2), 1.0, 5.0, negate=False)
    inv_phi2_lo, inv_phi2_hi = q5_hw_quad_iv(F(3, 2), F(-1, 2), 3.0, 5.0, negate=True)

    # Norms of chamber facet normals & chamber coordinate caps:
    #   ||n_dod||^2 = 1 + phi^2 = (5 + sqrt5)/2
    #   ||n_ico||^2 = 1 + phi^4 = (9 + 3*sqrt5)/2   (for n = (1, phi^2, 0))
    n1_sq_lo, n1_sq_hi = q5_hw_quad_iv(F(5, 2), F(1, 2), -5.0, 5.0, negate=False)
    n1_lo, n1_hi = sqrt_q5_to_iv_exact(F(5, 2), F(1, 2), n1_sq_lo, n1_sq_hi)
    n2_sq_lo, n2_sq_hi = q5_hw_quad_iv(F(9, 2), F(3, 2), -9.0, 45.0, negate=False)
    n2_lo, n2_hi = sqrt_q5_to_iv_exact(F(9, 2), F(3, 2), n2_sq_lo, n2_sq_hi)

    if body == "dodecahedron":
        # Active facet: phi*z2 + z3 >= 2*phi^2*s = (3 + sqrt5)*s
        # Exact quadratic form: (s_den * H - 3 * s_num)^2 = 5 * s_num^2
        s_num, s_den = s_q.numerator, s_q.denominator
        hf_lo, hf_hi = q5_to_iv_exact(3 * s_q, s_q)
        while mul_up_exact(sub_up_exact(mul_up_exact(float(s_den), hf_lo), 3.0 * float(s_num)),
                           sub_up_exact(mul_up_exact(float(s_den), hf_lo), 3.0 * float(s_num))) > 5.0 * float(s_num * s_num):
            hf_lo = math.nextafter(hf_lo, -math.inf)
        while mul_dn_exact(sub_dn_exact(mul_dn_exact(float(s_den), hf_hi), 3.0 * float(s_num)),
                           sub_dn_exact(mul_dn_exact(float(s_den), hf_hi), 3.0 * float(s_num))) < 5.0 * float(s_num * s_num):
            hf_hi = math.nextafter(hf_hi, math.inf)
    else:
        # Active facet: z1 + phi^2*z2 >= 2*phi^3*s = (4 + 2*sqrt5)*s
        # Exact quadratic form: (s_den * H - 4 * s_num)^2 = 20 * s_num^2
        s_num, s_den = s_q.numerator, s_q.denominator
        hf_lo, hf_hi = q5_to_iv_exact(4 * s_q, 2 * s_q)
        while mul_up_exact(sub_up_exact(mul_up_exact(float(s_den), hf_lo), 4.0 * float(s_num)),
                           sub_up_exact(mul_up_exact(float(s_den), hf_lo), 4.0 * float(s_num))) > 20.0 * float(s_num * s_num):
            hf_lo = math.nextafter(hf_lo, -math.inf)
        while mul_dn_exact(sub_dn_exact(mul_dn_exact(float(s_den), hf_hi), 4.0 * float(s_num)),
                           sub_dn_exact(mul_dn_exact(float(s_den), hf_hi), 4.0 * float(s_num))) < 20.0 * float(s_num * s_num):
            hf_hi = math.nextafter(hf_hi, math.inf)

    # Also ensure R2_tail hardware check passes directly against R2_num / R2_den
    r2_num, r2_den = R2_q.numerator, R2_q.denominator
    while mul_up_exact(r2_lo, float(r2_den)) > float(r2_num):
        r2_lo = math.nextafter(r2_lo, -math.inf)
    while mul_dn_exact(r2_hi, float(r2_den)) < float(r2_num):
        r2_hi = math.nextafter(r2_hi, math.inf)
    rt_lo, rt_hi = sqrt_q5_to_iv_exact(R2_q, F(0), r2_lo, r2_hi)

    lines = [
        "// AUTO-GENERATED CANONICAL TRANSLATIVE 3D IH CERTIFICATE HEADER",
        "#pragma once",
        "#include <cstdint>",
        "struct CertIv { double lo; double hi; };",
        "struct CertTerm { int k1; int k2; int k3; CertIv c; };",
        f"static constexpr int CERT_BODY_ID = {body_id};",
        f"static constexpr int CERT_DEG_HALF = {d};",
        f"static constexpr int CERT_N_TERMS = {len(terms)};",
        f"static constexpr uint64_t CERT_S_NUM = {s_q.numerator}ULL;",
        f"static constexpr uint64_t CERT_S_DEN = {s_q.denominator}ULL;",
        f"static constexpr uint64_t CERT_R2_TAIL_NUM = {R2_q.numerator}ULL;",
        f"static constexpr uint64_t CERT_R2_TAIL_DEN = {R2_q.denominator}ULL;",
        f"static constexpr CertIv CERT_R2_TAIL = {fmt_iv(r2_lo, r2_hi)};",
        f"static constexpr CertIv CERT_R_TAIL = {fmt_iv(rt_lo, rt_hi)};",
        f"static constexpr CertIv CERT_SQRT5 = {fmt_iv(s5_lo, s5_hi)};",
        f"static constexpr CertIv CERT_PHI = {fmt_iv(phi_lo, phi_hi)};",
        f"static constexpr CertIv CERT_PHI2 = {fmt_iv(phi2_lo, phi2_hi)};",
        f"static constexpr CertIv CERT_INV_PHI = {fmt_iv(inv_phi_lo, inv_phi_hi)};",
        f"static constexpr CertIv CERT_INV_PHI2 = {fmt_iv(inv_phi2_lo, inv_phi2_hi)};",
        f"static constexpr CertIv CERT_N1_SQ = {fmt_iv(n1_sq_lo, n1_sq_hi)};",
        f"static constexpr CertIv CERT_N1 = {fmt_iv(n1_lo, n1_hi)};",
        f"static constexpr CertIv CERT_N2_SQ = {fmt_iv(n2_sq_lo, n2_sq_hi)};",
        f"static constexpr CertIv CERT_N2 = {fmt_iv(n2_lo, n2_hi)};",
        f"static constexpr CertIv CERT_H_FACET = {fmt_iv(hf_lo, hf_hi)};",
        f"static constexpr double CERT_REC_ALPHA[{d}] = {{" + ", ".join(fmt_d(v) for v in alpha_list) + "};",
        f"static constexpr double CERT_REC_BETA[{d}] = {{" + ", ".join(fmt_d(v) for v in beta_list) + "};",
        f"static constexpr double CERT_REC_GAMMA[{d}] = {{" + ", ".join(fmt_d(v) for v in gamma_list) + "};",
        f"static constexpr CertTerm CERT_TERMS[{len(terms)}] = {{",
    ]
    for k1, k2, k3, lo, hi in terms:
        lines.append(f"  {{{k1}, {k2}, {k3}, {fmt_iv(lo, hi)}}},")
    lines.append("};")
    out_text = "\n".join(lines) + "\n"
    check(all(ch == "\n" or (32 <= ord(ch) <= 126) for ch in out_text), "Non-printable ASCII")
    check("/*" not in out_text, "Forbidden /*")
    return out_text, body, body_id, d, len(terms)

def main():
    if len(sys.argv) != 3:
        sys.exit("Usage: gen_ih_headers.py <cert.json> <cert.h>")
    with open(sys.argv[1], encoding="utf-8") as fp:
        cert = json.load(fp)
    txt, body, bid, d, nt = render_header_text(cert)
    with open(sys.argv[2], "w", encoding="ascii") as fp:
        fp.write(txt)
    print(f"[IH HDR GEN PASS] {sys.argv[2]}: body={body} (id={bid}), d={d}, terms={nt}, bytes={len(txt)}")

if __name__ == "__main__":
    main()
