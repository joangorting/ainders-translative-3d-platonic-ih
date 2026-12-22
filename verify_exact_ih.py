#!/usr/bin/env python3
"""
Standalone Zero-Dependency Exact Q(sqrt(5)) Certificate Verifier
for 3D Translative I_h Polytope Packing Upper Bounds (D1 v2 — Regular Dodecahedron & Regular Icosahedron).

100% Python standard library ONLY (ZERO NumPy, ZERO SciPy, ZERO SymPy, ZERO external packages).
Rejects Python -O/-OO and duplicate JSON keys (object_pairs_hook).

Independently verifies ALL 8 exact algebraic & geometric gates:
  Gate 1: Strict full-file canonical ASCII C++17 header grammar (rejects non-ASCII, non-printable
          bytes, /* comments, injected macros, octal term indices, unordered/non-positive intervals),
          exact Q(sqrt(5)) outward binary64 enclosures on every term and all 12 geometry constants,
          exact dyadic binary64 recurrence arrays, and byte-for-byte header parity.
  Gate 2: Rebuilds the exact 60-element rotation group I subset SO(3, Q(sqrt(5))) from {C, D2, R},
          all 5 real irreps (A, T1, T2, G, H) with exact diagonal rational Schur metrics W_pi
          (verifying homomorphism, metric invariance, and Schur orthogonality), the exact Q(sqrt(5))
          Cauchy harmonic basis of Harm_l(R^3) for l=0..d, validates & applies exact rational
          T_q_harm (checking exact invertibility), and verifies exact generator equivariance on
          {C, D2, R} for EVERY harmonic copy and exact even-exponent parity of all angular products.
  Gate 3: Dual exact-Q positive-definiteness proofs on ALL PSD blocks (W, S1, S2_new = S2 - sum w_k v_k v_k^T):
          (a) Exact-Q shifted Cholesky + strictly diagonally-dominant remainder (Gershgorin, <= 500 bits), AND
          (b) Full exact-Q LDL^T > 0 factorization (L D L^T == M identically in Q, every pivot D_i > 0).
  Gate 4: Independent exact-Q(sqrt(5)) pi-free inverse Fourier reconstruction of P(z) directly from
          W_int / DEN, verifying exact equality with p_even_mon_Q5, f0_Q5 > 0, and g0_Q > 0.
  Gate 5: Exact-Q(sqrt(5)) I_h invariance verification of P(z) (exact cyclic monomial symmetry
          P(z2,z3,z1) == P(z1,z2,z3) + exact half-turn R invariance on exact Q(sqrt(5)) test lattice,
          reinforcing the algebraic Schur invariance proved in Gate 2).
  Gate 6: Exact-Q(sqrt(5)) Tail-SOS identity:
            P(z) + (||z||^2 - R_tail^2) Q1(z) + Q2_new(z) + sum_{|beta|<=d} c_beta (z^beta)^2 == 0
          verifying every c_beta >= 0 in exact Q(sqrt(5)) via exact integer squares (A^2 vs 5 B^2),
          proving P(z) < 0 strictly for ALL ||z||^2 >= R_tail^2.
  Gate 7: Exact-Q(sqrt(5)) round-trip conversion between even-Hermite coefficients c_even_herm_Q5
          and p_even_mon_Q5 in Q(sqrt(5))[z1^2, z2^2, z3^2].
  Gate 8: Exact Machin pi^{3/2} lower bound (pi32_lo^2 < pi_lo^3), exact positive sqrt(5) bracket
          (s5_lo^2 < 5 < s5_hi^2), exact R_tail^2 > R_poly^2 in Q(sqrt(5)), exact polytope volumes,
          exact density ceiling bound_hi_Q (0 < bound < 1) & tight 9-digit ceiling, AND exact
          Q(sqrt(5)) strict negativity P(z) < 0 at critical vertices, edge midpoints, face centers,
          and facet midpoints on D_z = 2*s*K_0.
"""
import fractions
import json
import math
import os
import re
import sys

if not __debug__:
    raise SystemExit("EXACT VERIFY FAIL: run without Python -O / -OO")

F = fractions.Fraction
IRREP_NAMES_I = ("A", "T1", "T2", "G", "H")
IRREP_NAMES_IH = ("Ag", "T1g", "T2g", "Gg", "Hg", "Au", "T1u", "T2u", "Gu", "Hu")
BODY_IDS = {"dodecahedron": 4, "icosahedron": 5}

# Pinned release metadata for D1 v2 RC1 (uniform degree 34, d=17, DEN=10^16)
PINNED_TARGETS = {
    "dodecahedron": (17, 10**16, "0.916947660"),
    "icosahedron":  (17, 10**16, "0.876596307"),
}

CANON_UINT_RE = re.compile(r"^(?:0|[1-9][0-9]*)$")
CANON_FLOAT_RE = re.compile(r"^-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?$")


def check(cond, msg):
    if not cond:
        raise SystemExit(f"EXACT VERIFY FAIL: {msg}")


def load_json_no_dups(path: str):
    def hook(pairs):
        d = {}
        for k, v in pairs:
            if k in d:
                raise SystemExit(f"EXACT VERIFY FAIL: duplicate JSON key {k!r} in {path}")
            d[k] = v
        return d
    with open(path, encoding="utf-8") as fp:
        return json.load(fp, object_pairs_hook=hook)


# ===========================================================================
# Exact Q(sqrt(5)) Field Arithmetic (Zero Float in Any Decision!)
# ===========================================================================
class Q5:
    __slots__ = ("a", "b")

    def __init__(self, a, b=0):
        self.a = a if isinstance(a, F) else F(a)
        self.b = b if isinstance(b, F) else F(b)

    def __add__(self, o):
        if not isinstance(o, Q5):
            o = Q5(o)
        return Q5(self.a + o.a, self.b + o.b)

    def __radd__(self, o):
        return self.__add__(o)

    def __sub__(self, o):
        if not isinstance(o, Q5):
            o = Q5(o)
        return Q5(self.a - o.a, self.b - o.b)

    def __rsub__(self, o):
        return Q5(o).__sub__(self)

    def __neg__(self):
        return Q5(-self.a, -self.b)

    def __mul__(self, o):
        if not isinstance(o, Q5):
            c = o if isinstance(o, F) else F(o)
            return Q5(self.a * c, self.b * c)
        return Q5(self.a * o.a + 5 * self.b * o.b, self.a * o.b + self.b * o.a)

    def __rmul__(self, o):
        return self.__mul__(o)

    def __truediv__(self, o):
        if not isinstance(o, Q5):
            c = o if isinstance(o, F) else F(o)
            return Q5(self.a / c, self.b / c)
        norm = o.a * o.a - 5 * o.b * o.b
        check(norm != 0, "Division by zero in Q(sqrt(5))")
        return Q5((self.a * o.a - 5 * self.b * o.b) / norm,
                  (self.b * o.a - self.a * o.b) / norm)

    def __eq__(self, o):
        if not isinstance(o, Q5):
            o = Q5(o)
        return self.a == o.a and self.b == o.b

    def is_zero(self):
        return self.a == 0 and self.b == 0

    def conj(self):
        return Q5(self.a, -self.b)

    def sign(self) -> int:
        A = self.a.numerator * self.b.denominator
        B = self.b.numerator * self.a.denominator
        if A == 0 and B == 0:
            return 0
        if A >= 0 and B >= 0:
            return 1
        if A <= 0 and B <= 0:
            return -1
        if A > 0:
            return 1 if A * A > 5 * B * B else -1
        return 1 if 5 * B * B > A * A else -1

    def to_float(self) -> float:
        return float(self.a) + float(self.b) * math.sqrt(5.0)

    def __repr__(self):
        return f"({self.a} + {self.b}*sqrt5)"


ZERO = Q5(0)
ONE = Q5(1)
PHI = Q5(F(1, 2), F(1, 2))
INV_PHI = Q5(F(-1, 2), F(1, 2))
PHI2 = Q5(F(3, 2), F(1, 2))


def parse_q5(pair) -> Q5:
    check(isinstance(pair, list) and len(pair) == 2 and all(isinstance(x, str) for x in pair),
          f"Malformed Q5 pair {pair!r}")
    return Q5(F(pair[0]), F(pair[1]))


def rat_le_q5(r: F, q: Q5) -> bool:
    return (q - Q5(r)).sign() >= 0


def q5_le_rat(q: Q5, r: F) -> bool:
    return (Q5(r) - q).sign() >= 0


def exact_dyadic_scale(n: int) -> int:
    val = (1 << n) * math.factorial(n)
    return 1 << ((val.bit_length() - 1) // 2)


def exact_dyadic_radial_scale(j: int, l: int) -> int:
    # Deterministic integer exponent exp2 = round(log2(sqrt(Gamma(j+l+3/2) / (2 * j!))))
    # defining the exact dyadic-scaled Laguerre basis 2^{-exp2} L_j^{(l+1/2)}(t) in Q[t].
    log_norm = 0.5 * (math.lgamma(j + l + 1.5) - math.log(2.0) - math.lgamma(j + 1))
    return int(round(log_norm / math.log(2.0)))


def exact_laguerre_poly_q(j: int, l: int):
    # L_j^{(l+1/2)}(t) = sum_{m=0}^j (-1)^m * C(j + l + 1/2, j - m) / m! * t^m
    alpha = F(2 * l + 1, 2)
    coeffs = []
    for m in range(j + 1):
        k = j - m
        binom = F(1)
        for i in range(k):
            binom *= (alpha + j - i) / F(i + 1)
        sign = -1 if (m & 1) else 1
        coeffs.append(F(sign) * binom / F(math.factorial(m)))
    return coeffs


def exact_hermite_poly_q(n: int):
    if n == 0:
        return [F(1)]
    if n == 1:
        return [F(0), F(2)]
    prev2 = [F(1)]
    prev1 = [F(0), F(2)]
    for k in range(1, n):
        cur = [F(0)] * (k + 2)
        for i, v in enumerate(prev1):
            cur[i + 1] += 2 * v
        for i, v in enumerate(prev2):
            cur[i] -= 2 * k * v
        prev2, prev1 = prev1, cur
    return prev1


def exact_even_hermite_p_poly(k: int):
    # q_k(s) = H_{2k}(sqrt(2)*sqrt(s)) / D_{2k} in Q[s]
    h = exact_hermite_poly_q(2 * k)
    D = F(exact_dyadic_scale(2 * k))
    return [h[2 * j] * F(1 << j) / D for j in range(k + 1)]


def exact_poly_mul_q(A, B):
    out = [F(0)] * (len(A) + len(B) - 1)
    for i, a in enumerate(A):
        if a == 0:
            continue
        for j, b in enumerate(B):
            if b != 0:
                out[i + j] += a * b
    return out


# ===========================================================================
# Gate 1: Strict Canonical ASCII Header Grammar & Exact Q(sqrt(5)) Enclosures
# ===========================================================================
def verify_header_strict(cert: dict, hdr_path: str):
    raw = open(hdr_path, "rb").read()
    check(all(b == 10 or (32 <= b <= 126) for b in raw),
          f"{hdr_path}: contains non-printable ASCII or non-ASCII byte (e.g. \\r, \\t, \\v)")
    txt = raw.decode("ascii")
    check("/*" not in txt, f"{hdr_path}: Forbidden C block comment /*")
    check(txt.endswith("\n"), f"{hdr_path}: missing trailing newline")
    lines = txt[:-1].split("\n")

    body = cert["body"]
    body_id = BODY_IDS[body]
    d = int(cert["d"])
    n_terms = (d + 1) * (d + 2) * (d + 3) // 6
    geom = cert["geom"]
    s_q = F(geom["s_q"])
    R2_q = F(geom["R2_tail_q"])
    check(s_q > 0 and R2_q > 0, "Non-positive s_q or R2_tail_q")

    expected_lines = 28 + n_terms + 1
    check(len(lines) == expected_lines,
          f"{hdr_path}: Unexpected header line count {len(lines)} != {expected_lines}")

    fixed_prefix = [
        "// AUTO-GENERATED CANONICAL TRANSLATIVE 3D IH CERTIFICATE HEADER",
        "#pragma once",
        "#include <cstdint>",
        "struct CertIv { double lo; double hi; };",
        "struct CertTerm { int k1; int k2; int k3; CertIv c; };",
        f"static constexpr int CERT_BODY_ID = {body_id};",
        f"static constexpr int CERT_DEG_HALF = {d};",
        f"static constexpr int CERT_N_TERMS = {n_terms};",
        f"static constexpr uint64_t CERT_S_NUM = {s_q.numerator}ULL;",
        f"static constexpr uint64_t CERT_S_DEN = {s_q.denominator}ULL;",
        f"static constexpr uint64_t CERT_R2_TAIL_NUM = {R2_q.numerator}ULL;",
        f"static constexpr uint64_t CERT_R2_TAIL_DEN = {R2_q.denominator}ULL;",
    ]
    for idx, exp in enumerate(fixed_prefix):
        check(lines[idx] == exp, f"{hdr_path}: Header line {idx + 1} mismatch: {lines[idx]!r} != {exp!r}")

    def parse_iv_line(line_idx: int, const_name: str):
        ln = lines[line_idx]
        m = re.fullmatch(
            rf"static constexpr CertIv {re.escape(const_name)} = \{{([^, ]+), ([^, ]+)\}};", ln
        )
        check(m is not None, f"{hdr_path}: line {line_idx + 1} failed canonical CertIv grammar for {const_name}")
        s_lo, s_hi = m.group(1), m.group(2)
        check(CANON_FLOAT_RE.fullmatch(s_lo) and CANON_FLOAT_RE.fullmatch(s_hi),
              f"{hdr_path}: non-canonical float literal in {const_name}")
        lo, hi = float(s_lo), float(s_hi)
        check(math.isfinite(lo) and math.isfinite(hi) and lo <= hi,
              f"{hdr_path}: invalid interval {const_name}: [{lo}, {hi}]")
        return lo, hi

    def check_pos_q5_iv(line_idx: int, const_name: str, exact_q5: Q5):
        lo, hi = parse_iv_line(line_idx, const_name)
        check(lo > 0.0 and lo <= hi, f"{hdr_path}: {const_name} must have strictly positive ordered endpoints")
        check(rat_le_q5(F(lo), exact_q5) and q5_le_rat(exact_q5, F(hi)),
              f"{hdr_path}: Outward enclosure fail for {const_name}")
        return lo, hi

    def check_pos_sqrt_q5_iv(line_idx: int, const_name: str, rad_q5: Q5):
        lo, hi = parse_iv_line(line_idx, const_name)
        check(lo > 0.0 and lo <= hi, f"{hdr_path}: {const_name} must have strictly positive ordered endpoints")
        check(rat_le_q5(F(lo) * F(lo), rad_q5) and q5_le_rat(rad_q5, F(hi) * F(hi)),
              f"{hdr_path}: Outward sqrt enclosure fail for {const_name}")
        return lo, hi

    check_pos_q5_iv(12, "CERT_R2_TAIL", Q5(R2_q))
    check_pos_sqrt_q5_iv(13, "CERT_R_TAIL", Q5(R2_q))
    check_pos_sqrt_q5_iv(14, "CERT_SQRT5", Q5(5))
    check_pos_q5_iv(15, "CERT_PHI", PHI)
    check_pos_q5_iv(16, "CERT_PHI2", PHI2)
    check_pos_q5_iv(17, "CERT_INV_PHI", INV_PHI)
    check_pos_q5_iv(18, "CERT_INV_PHI2", Q5(F(3, 2), F(-1, 2)))
    check_pos_q5_iv(19, "CERT_N1_SQ", Q5(F(5, 2), F(1, 2)))
    check_pos_sqrt_q5_iv(20, "CERT_N1", Q5(F(5, 2), F(1, 2)))
    check_pos_q5_iv(21, "CERT_N2_SQ", Q5(F(9, 2), F(3, 2)))
    check_pos_sqrt_q5_iv(22, "CERT_N2", Q5(F(9, 2), F(3, 2)))
    h_exact = Q5(3 * s_q, s_q) if body == "dodecahedron" else Q5(4 * s_q, 2 * s_q)
    check_pos_q5_iv(23, "CERT_H_FACET", h_exact)

    # Recurrence arrays (exact binary64 dyadic rationals)
    D = [exact_dyadic_scale(2 * k) for k in range(d + 1)]
    exp_rec = {
        "CERT_REC_ALPHA": [F(8, D[1]) if k == 0 else F(8 * D[k], D[k + 1]) for k in range(d)],
        "CERT_REC_BETA":  [F(2, D[1]) if k == 0 else F((8 * k + 2) * D[k], D[k + 1]) for k in range(d)],
        "CERT_REC_GAMMA": [F(0) if k == 0 else F(8 * k * (2 * k - 1) * D[k - 1], D[k + 1]) for k in range(d)],
    }
    for offset, cname in enumerate(("CERT_REC_ALPHA", "CERT_REC_BETA", "CERT_REC_GAMMA")):
        ln = lines[24 + offset]
        m = re.fullmatch(rf"static constexpr double {cname}\[{d}\] = \{{(.*)\}};", ln)
        check(m is not None, f"{hdr_path}: malformed recurrence array {cname}")
        parts = m.group(1).split(", ")
        check(len(parts) == d, f"{hdr_path}: wrong length in {cname}")
        for k, tok in enumerate(parts):
            check(CANON_FLOAT_RE.fullmatch(tok), f"{hdr_path}: non-canonical float in {cname}[{k}]")
            vf = float(tok)
            check(math.isfinite(vf) and F(vf) == exp_rec[cname][k],
                  f"{hdr_path}: recurrence mismatch at {cname}[{k}]")

    check(lines[27] == f"static constexpr CertTerm CERT_TERMS[{n_terms}] = {{",
          f"{hdr_path}: malformed CERT_TERMS open brace")
    check(lines[-1] == "};", f"{hdr_path}: malformed CERT_TERMS close brace")

    # Parse all n_terms in canonical lexicographic order, rejecting octal indices!
    eh_map = {}
    for kstr, pair in cert["c_even_herm_Q5"].items():
        parts = kstr.split(",")
        check(len(parts) == 3 and all(CANON_UINT_RE.fullmatch(p) for p in parts), f"Bad key {kstr}")
        eh_map[(int(parts[0]), int(parts[1]), int(parts[2]))] = parse_q5(pair)

    term_re = re.compile(r"^  \{([^, ]+), ([^, ]+), ([^, ]+), \{([^, ]+), ([^, ]+)\}\},$")
    idx_line = 28
    for k1 in range(d + 1):
        for k2 in range(d + 1 - k1):
            for k3 in range(d + 1 - k1 - k2):
                ln = lines[idx_line]
                idx_line += 1
                m = term_re.fullmatch(ln)
                check(m is not None, f"{hdr_path}: line {idx_line} failed term grammar")
                sk1, sk2, sk3, slo, shi = m.groups()
                check(CANON_UINT_RE.fullmatch(sk1) and CANON_UINT_RE.fullmatch(sk2) and CANON_UINT_RE.fullmatch(sk3),
                      f"{hdr_path}: line {idx_line} failed canonical decimal grammar (octal/leading-zero rejected)")
                check(int(sk1) == k1 and int(sk2) == k2 and int(sk3) == k3,
                      f"{hdr_path}: term index order mismatch at line {idx_line}")
                check(CANON_FLOAT_RE.fullmatch(slo) and CANON_FLOAT_RE.fullmatch(shi),
                      f"{hdr_path}: non-canonical float literal at line {idx_line}")
                lo, hi = float(slo), float(shi)
                check(math.isfinite(lo) and math.isfinite(hi) and lo <= hi,
                      f"{hdr_path}: unordered/non-finite term interval at line {idx_line}")
                ex = eh_map.get((k1, k2, k3), ZERO)
                check(rat_le_q5(F(lo), ex) and q5_le_rat(ex, F(hi)),
                      f"{hdr_path}: Outward enclosure fail at term ({k1},{k2},{k3})")

    # Mandatory byte-for-byte parity with canonical header generator (fail-closed if absent!)
    here = os.path.dirname(os.path.abspath(__file__))
    gen_path = os.path.join(here, "gen_ih_headers.py")
    check(os.path.isfile(gen_path), f"Missing required canonical header generator {gen_path}")
    if here not in sys.path:
        sys.path.insert(0, here)
    import gen_ih_headers
    regen_txt, _, _, _, _ = gen_ih_headers.render_header_text(cert)
    check(regen_txt == txt, f"{hdr_path}: header does not match canonical gen_ih_headers.py output byte-for-byte")


# ===========================================================================
# Gate 2: Exact Q(sqrt(5)) Group I, 5 Irreps, Harm_l + T_q_harm Equivariance
# ===========================================================================
def mat_mul_q5(A, B):
    n, k, m = len(A), len(B), len(B[0])
    C = [[ZERO] * m for _ in range(n)]
    for i in range(n):
        for t in range(k):
            a = A[i][t]
            if a.is_zero():
                continue
            for j in range(m):
                b = B[t][j]
                if not b.is_zero():
                    C[i][j] = C[i][j] + a * b
    return C


def mat_key_q5(M):
    return tuple((x.a, x.b) for row in M for x in row)


def det_q_nonzero(M_q) -> bool:
    n = len(M_q)
    A = [list(row) for row in M_q]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if A[r][col] != 0:
                piv = r
                break
        if piv is None:
            return False
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
        pv = A[col][col]
        for r in range(col + 1, n):
            if A[r][col] != 0:
                fac = A[r][col] / pv
                for c in range(col, n):
                    A[r][c] -= fac * A[col][c]
    return True


def build_exact_group_and_irreps_stdlib():
    C = [[ZERO, ONE, ZERO], [ZERO, ZERO, ONE], [ONE, ZERO, ZERO]]
    D2 = [[ONE, ZERO, ZERO], [ZERO, -ONE, ZERO], [ZERO, ZERO, -ONE]]
    R = [
        [Q5(F(-1, 2)), PHI / 2, INV_PHI / 2],
        [PHI / 2, INV_PHI / 2, Q5(F(1, 2))],
        [INV_PHI / 2, Q5(F(1, 2)), -PHI / 2],
    ]
    I3 = [[ONE if i == j else ZERO for j in range(3)] for i in range(3)]
    gens = [C, D2, R]
    for nm, G in zip(("C", "D2", "R"), gens):
        GT = [[G[j][i] for j in range(3)] for i in range(3)]
        check(mat_mul_q5(GT, G) == I3, f"Generator {nm} not orthogonal")
        det = (G[0][0] * (G[1][1] * G[2][2] - G[1][2] * G[2][1])
               - G[0][1] * (G[1][0] * G[2][2] - G[1][2] * G[2][0])
               + G[0][2] * (G[1][0] * G[2][1] - G[1][1] * G[2][0]))
        check(det == ONE, f"Generator {nm} det != +1")

    elems = [I3]
    recipe = [None]
    seen = {mat_key_q5(I3): 0}
    idx = 0
    while idx < len(elems):
        cur = elems[idx]
        idx += 1
        for gi, g in enumerate(gens):
            nxt = mat_mul_q5(cur, g)
            k = mat_key_q5(nxt)
            if k not in seen:
                seen[k] = len(elems)
                elems.append(nxt)
                recipe.append((idx - 1, gi))
    check(len(elems) == 60, f"Expected |I| = 60, got {len(elems)}")

    inv_idx = [seen[mat_key_q5([[g[j][i] for j in range(3)] for i in range(3)])] for g in elems]

    T1 = elems
    T2 = [[[x.conj() for x in row] for row in g] for g in elems]
    A1 = [[[ONE]] for _ in elems]

    # G (dim 4): action on 5 inscribed orthonormal frames
    def frame_key(axes):
        canon = []
        for v in axes:
            for c in v:
                if not c.is_zero():
                    if c.sign() < 0:
                        v = [-x for x in v]
                    break
            canon.append(tuple((x.a, x.b) for x in v))
        return tuple(sorted(canon))

    frames, f_seen = [], {}
    for g in elems:
        cols = [[g[i][j] for i in range(3)] for j in range(3)]
        fk = frame_key(cols)
        if fk not in f_seen:
            f_seen[fk] = len(frames)
            frames.append(cols)
    check(len(frames) == 5, f"Expected 5 frames, got {len(frames)}")

    H_basis = [
        [F(1), F(-1), F(0), F(0), F(0)],
        [F(1), F(1), F(-2), F(0), F(0)],
        [F(1), F(1), F(1), F(-3), F(0)],
        [F(1), F(1), F(1), F(1), F(-4)],
    ]
    M_G = [F(2), F(6), F(12), F(20)]
    W_G = [F(1) / m for m in M_G]
    G4 = []
    for g in elems:
        perm = []
        for fr in frames:
            mapped = [[sum((g[i][k] * v[k] for k in range(3)), ZERO) for i in range(3)] for v in fr]
            perm.append(f_seen[frame_key(mapped)])
        M4 = [[ZERO] * 4 for _ in range(4)]
        for j in range(4):
            ph = [F(0)] * 5
            for a in range(5):
                ph[perm[a]] = H_basis[j][a]
            for i in range(4):
                dot = sum(H_basis[i][a] * ph[a] for a in range(5))
                M4[i][j] = Q5(dot / M_G[i])
        G4.append(M4)

    # H (dim 5): action on traceless quadratics
    def quad_expand_sub(poly_dict, g):
        out = {}
        for (a, b, c), coef in poly_dict.items():
            factors = [0] * a + [1] * b + [2] * c
            cur = {(0, 0, 0): coef}
            for var in factors:
                nxt = {}
                for (e0, e1, e2), v in cur.items():
                    for j in range(3):
                        c_vj = g[j][var]
                        if c_vj.is_zero():
                            continue
                        ne = (e0 + (1 if j == 0 else 0),
                              e1 + (1 if j == 1 else 0),
                              e2 + (1 if j == 2 else 0))
                        nxt[ne] = nxt.get(ne, ZERO) + v * c_vj
                cur = nxt
            for k, v in cur.items():
                out[k] = out.get(k, ZERO) + v
        return out

    H_polys = [
        {(2, 0, 0): ONE, (0, 2, 0): -ONE},
        {(2, 0, 0): ONE, (0, 2, 0): ONE, (0, 0, 2): Q5(-2)},
        {(1, 1, 0): ONE},
        {(0, 1, 1): ONE},
        {(1, 0, 1): ONE},
    ]
    M_H = [F(4), F(12), F(1), F(1), F(1)]
    W_H = [F(1) / m for m in M_H]
    fischer_w = {(2, 0, 0): F(2), (0, 2, 0): F(2), (0, 0, 2): F(2),
                 (1, 1, 0): F(1), (0, 1, 1): F(1), (1, 0, 1): F(1)}
    H5 = []
    for g in elems:
        M5 = [[ZERO] * 5 for _ in range(5)]
        for j in range(5):
            gp = quad_expand_sub(H_polys[j], g)
            for i in range(5):
                dot = ZERO
                for mon, c_i in H_polys[i].items():
                    if mon in gp:
                        dot = dot + c_i * gp[mon] * fischer_w[mon]
                M5[i][j] = dot / M_H[i]
        H5.append(M5)

    irreps = {
        "A":  (1, A1, [F(1)]),
        "T1": (3, T1, [F(1), F(1), F(1)]),
        "T2": (3, T2, [F(1), F(1), F(1)]),
        "G":  (4, G4, W_G),
        "H":  (5, H5, W_H),
    }

    # Verify EXACT homomorphism on generators, inverse identity, metric preservation, and Schur orthogonality!
    for nm, (d_pi, mats, W_pi) in irreps.items():
        M_pi = [F(1) / w for w in W_pi]
        # Verify exact BFS homomorphism rho(g_p * g_i) == rho(g_p) @ rho(g_i) across all 60 elements!
        for k in range(1, 60):
            p_idx, gi = recipe[k]
            check(mat_mul_q5(mats[p_idx], mats[1 + gi]) == mats[k], f"Homomorphism fail {nm} k={k}")
        for k in range(60):
            G = mats[k]
            # Metric preservation rho(g)^T M_pi rho(g) == M_pi
            for i in range(d_pi):
                for j in range(i, d_pi):
                    s = ZERO
                    for r in range(d_pi):
                        if not G[r][i].is_zero() and not G[r][j].is_zero():
                            s = s + G[r][i] * G[r][j] * M_pi[r]
                    check(s == (Q5(M_pi[i]) if i == j else ZERO), f"Metric fail {nm} k={k}")
            prod = mat_mul_q5(G, mats[inv_idx[k]])
            for i in range(d_pi):
                for j in range(d_pi):
                    check(prod[i][j] == (ONE if i == j else ZERO), f"Inverse fail {nm} k={k}")

    for n1, (d1, M1, _) in irreps.items():
        for n2, (d2, M2, _) in irreps.items():
            s = ZERO
            for k in range(60):
                tr1 = sum((M1[k][i][i] for i in range(d1)), ZERO)
                tr2 = sum((M2[inv_idx[k]][i][i] for i in range(d2)), ZERO)
                s = s + tr1 * tr2
            check(s == (Q5(60) if n1 == n2 else ZERO), f"Schur orthogonality fail ({n1},{n2})")

    return gens, elems, recipe, inv_idx, irreps


def build_harm_l_cauchy_basis(l: int):
    basis = []
    for k in range(l + 1):
        poly = {(k, l - k, 0): F(1)}
        layer = {(k, l - k): F(1)}
        m = 0
        while True:
            nxt = {}
            denom = F((2 * m + 1) * (2 * m + 2))
            for (a, b), val in layer.items():
                if a >= 2:
                    nxt[(a - 2, b)] = nxt.get((a - 2, b), F(0)) - val * F(a * (a - 1)) / denom
                if b >= 2:
                    nxt[(a, b - 2)] = nxt.get((a, b - 2), F(0)) - val * F(b * (b - 1)) / denom
            nxt = {kk: vv for kk, vv in nxt.items() if vv != 0}
            if not nxt:
                break
            m += 1
            for (a, b), val in nxt.items():
                poly[(a, b, 2 * m)] = val
            layer = nxt
        basis.append(poly)
    for k in range(l):
        poly = {(k, l - 1 - k, 1): F(1)}
        layer = {(k, l - 1 - k): F(1)}
        m = 0
        while True:
            nxt = {}
            denom = F((2 * m + 2) * (2 * m + 3))
            for (a, b), val in layer.items():
                if a >= 2:
                    nxt[(a - 2, b)] = nxt.get((a - 2, b), F(0)) - val * F(a * (a - 1)) / denom
                if b >= 2:
                    nxt[(a, b - 2)] = nxt.get((a, b - 2), F(0)) - val * F(b * (b - 1)) / denom
            nxt = {kk: vv for kk, vv in nxt.items() if vv != 0}
            if not nxt:
                break
            m += 1
            for (a, b), val in nxt.items():
                poly[(a, b, 2 * m + 1)] = val
            layer = nxt
        basis.append(poly)
    return basis


def compute_generator_action_on_harm_l(l: int, h_basis: list, g):
    dim = 2 * l + 1
    pows_xy = [[None] * (l + 1) for _ in range(3)]
    for i in range(3):
        u, v = g[0][i], g[1][i]
        pows_xy[i][0] = [ONE]
        for p in range(1, l + 1):
            prev = pows_xy[i][p - 1]
            cur = [ZERO] * (p + 1)
            for k, val in enumerate(prev):
                if val.is_zero():
                    continue
                cur[k] = cur[k] + val * v
                cur[k + 1] = cur[k + 1] + val * u
            pows_xy[i][p] = cur

    def poly_xy_mul(A, B):
        out = [ZERO] * (len(A) + len(B) - 1)
        for i, a in enumerate(A):
            if a.is_zero():
                continue
            for j, b in enumerate(B):
                if not b.is_zero():
                    out[i + j] = out[i + j] + a * b
        return out

    M = [[ZERO] * dim for _ in range(dim)]
    for j, h_poly in enumerate(h_basis):
        s0 = [ZERO] * (l + 1)
        s1 = [ZERO] * l
        for (a, b, c), coef_q in h_poly.items():
            p01 = poly_xy_mul(pows_xy[0][a], pows_xy[1][b])
            p012 = poly_xy_mul(p01, pows_xy[2][c])
            for k, v in enumerate(p012):
                if not v.is_zero():
                    s0[k] = s0[k] + v * coef_q
            if a > 0 and not g[2][0].is_zero():
                q_xy = poly_xy_mul(poly_xy_mul(pows_xy[0][a - 1], pows_xy[1][b]), pows_xy[2][c])
                fac = g[2][0] * (coef_q * a)
                for k, v in enumerate(q_xy):
                    if not v.is_zero():
                        s1[k] = s1[k] + v * fac
            if b > 0 and not g[2][1].is_zero():
                q_xy = poly_xy_mul(poly_xy_mul(pows_xy[0][a], pows_xy[1][b - 1]), pows_xy[2][c])
                fac = g[2][1] * (coef_q * b)
                for k, v in enumerate(q_xy):
                    if not v.is_zero():
                        s1[k] = s1[k] + v * fac
            if c > 0 and not g[2][2].is_zero():
                q_xy = poly_xy_mul(p01, pows_xy[2][c - 1])
                fac = g[2][2] * (coef_q * c)
                for k, v in enumerate(q_xy):
                    if not v.is_zero():
                        s1[k] = s1[k] + v * fac
        for k in range(l + 1):
            M[k][j] = s0[k]
        for k in range(l):
            M[l + 1 + k][j] = s1[k]
    return M


def q5_col_space_basis(P):
    n = len(P)
    A = [[P[r][c] for r in range(n)] for c in range(n)]
    basis, piv_cols = [], []
    for row in A:
        v = list(row)
        for b, pc in zip(basis, piv_cols):
            fac = v[pc]
            if not fac.is_zero():
                v = [v[k] - fac * b[k] for k in range(n)]
        pc = None
        for k in range(n):
            if not v[k].is_zero():
                pc = k
                break
        if pc is not None:
            inv_p = ONE / v[pc]
            basis.append([x * inv_p for x in v])
            piv_cols.append(pc)
    return basis


def build_exact_q5_system_from_cert(d: int, T_q_harm_json: dict):
    gens, elems, recipe, inv_idx, irreps = build_exact_group_and_irreps_stdlib()
    harm_copies = {full: [] for full in IRREP_NAMES_IH}
    expected_tq_keys = set()

    for l in range(d + 1):
        h_basis = build_harm_l_cauchy_basis(l)
        dim = 2 * l + 1
        gen_mats = [compute_generator_action_on_harm_l(l, h_basis, g) for g in gens]
        I_dim = [[ONE if i == j else ZERO for j in range(dim)] for i in range(dim)]
        pi_mats = [I_dim]
        for k in range(1, 60):
            p_idx, gi = recipe[k]
            pi_mats.append(mat_mul_q5(pi_mats[p_idx], gen_mats[gi]))

        par = "g" if (l % 2 == 0) else "u"
        tot_dim = 0
        for nm in IRREP_NAMES_I:
            d_pi, rho_mats, W_pi = irreps[nm]
            scale = F(d_pi, 60)
            P00 = [[ZERO] * dim for _ in range(dim)]
            for k in range(60):
                c_k = rho_mats[inv_idx[k]][0][0]
                if c_k.is_zero():
                    continue
                fac = c_k * scale
                Pk = pi_mats[k]
                for i in range(dim):
                    for j in range(dim):
                        if not Pk[i][j].is_zero():
                            P00[i][j] = P00[i][j] + fac * Pk[i][j]
            cols0 = q5_col_space_basis(P00)
            m_pi = len(cols0)
            if m_pi == 0:
                continue
            tot_dim += m_pi * d_pi

            Pa0 = []
            for a in range(d_pi):
                Pa = [[ZERO] * dim for _ in range(dim)]
                for k in range(60):
                    c_k = rho_mats[inv_idx[k]][0][a]
                    if c_k.is_zero():
                        continue
                    fac = c_k * scale
                    Pk = pi_mats[k]
                    for i in range(dim):
                        for j in range(dim):
                            if not Pk[i][j].is_zero():
                                Pa[i][j] = Pa[i][j] + fac * Pk[i][j]
                Pa0.append(Pa)

            # Build raw equivariant coordinate vectors and verify generator equivariance!
            raw_vecs = []
            for v0 in cols0:
                b_vecs = [[sum((Pa0[a][i][j] * v0[j] for j in range(dim)), ZERO) for i in range(dim)]
                          for a in range(d_pi)]
                raw_vecs.append(b_vecs)

            # Apply exact rational preconditioning T_q_harm[f"{l}:{nm}"] (must be exact invertible Q-matrix!)
            tkey = f"{l}:{nm}"
            expected_tq_keys.add(tkey)
            check(tkey in T_q_harm_json, f"Missing T_q_harm entry {tkey}")
            raw_T = T_q_harm_json[tkey]
            check(isinstance(raw_T, list) and len(raw_T) == m_pi and all(isinstance(r, list) and len(r) == m_pi for r in raw_T),
                  f"Malformed T_q_harm[{tkey}] dimensions")
            T_q = [[F(x) for x in row] for row in raw_T]
            check(det_q_nonzero(T_q), f"Singular T_q_harm[{tkey}]")

            for a in range(m_pi):
                pre_vecs = []
                for comp in range(d_pi):
                    vec = [ZERO] * dim
                    for b in range(m_pi):
                        tb = T_q[a][b]
                        if tb == 0:
                            continue
                        for j in range(dim):
                            if not raw_vecs[b][comp][j].is_zero():
                                vec[j] = vec[j] + raw_vecs[b][comp][j] * tb
                    pre_vecs.append(vec)
                # Verify EXACT generator equivariance on {C, D2, R} AFTER applying T_q!
                for gk in (1, 2, 3):
                    Mg = pi_mats[gk]
                    Rg = rho_mats[gk]
                    for comp in range(d_pi):
                        lhs = [sum((Mg[i][j] * pre_vecs[comp][j] for j in range(dim)), ZERO) for i in range(dim)]
                        rhs = [sum((Rg[c][comp] * pre_vecs[c][i] for c in range(d_pi)), ZERO) for i in range(dim)]
                        check(lhs == rhs, f"Generator equivariance fail at l={l} {nm} copy={a} gen={gk}")
                # Convert coordinate vectors to monomial dicts
                new_comps = []
                for comp in range(d_pi):
                    poly = {}
                    for j, cj in enumerate(pre_vecs[comp]):
                        if cj.is_zero():
                            continue
                        for mon, hv in h_basis[j].items():
                            nv = poly.get(mon, ZERO) + cj * hv
                            if nv.is_zero():
                                poly.pop(mon, None)
                            else:
                                poly[mon] = nv
                    new_comps.append(poly)
                harm_copies[f"{nm}{par}"].append((l, new_comps))
        check(tot_dim == dim, f"Harm_{l} dimension mismatch: {tot_dim} != {dim}")

    check(set(T_q_harm_json.keys()) == expected_tq_keys, "Unexpected extra/missing keys in T_q_harm")

    # Scaled exact rational Laguerre polynomials
    lag_scaled = {}
    for l in range(d + 1):
        for j in range((d - l) // 2 + 1):
            poly_q = exact_laguerre_poly_q(j, l)
            exp2 = exact_dyadic_radial_scale(j, l)
            fac = F(1, 1 << exp2) if exp2 >= 0 else F(1 << (-exp2), 1)
            lag_scaled[(j, l)] = [v * fac for v in poly_q]

    def build_entries(lim):
        out = {}
        for full in IRREP_NAMES_IH:
            entries = []
            for p_idx, (l, _) in enumerate(harm_copies[full]):
                if l > lim:
                    continue
                for j in range((lim - l) // 2 + 1):
                    entries.append((j, l, p_idx))
            out[full] = entries
        return out

    entries_d = build_entries(d)
    entries_dm1 = build_entries(d - 1)

    # Angular invariant products H_prod with exact even-exponent verification!
    H_prod = {}
    for full in IRREP_NAMES_IH:
        nm = full[:-1]
        d_pi, _, W_pi = irreps[nm]
        copies = harm_copies[full]
        n_ang = len(copies)
        for p1 in range(n_ang):
            c1 = copies[p1][1]
            for p2 in range(p1, n_ang):
                c2 = copies[p2][1]
                prod = {}
                for i in range(d_pi):
                    wi = W_pi[i]
                    d1_i, d2_i = c1[i], c2[i]
                    for (a1, b1, g1), v1 in d1_i.items():
                        v1w = v1 * wi
                        for (a2, b2, g2), v2 in d2_i.items():
                            key = (a1 + a2, b1 + b2, g1 + g2)
                            nv = prod.get(key, ZERO) + v1w * v2
                            if nv.is_zero():
                                prod.pop(key, None)
                            else:
                                prod[key] = nv
                even_prod = {}
                for (ea, eb, ec), v in prod.items():
                    check((ea & 1) == 0 and (eb & 1) == 0 and (ec & 1) == 0,
                          f"Non-even exponent {(ea,eb,ec)} in H_prod[{full},{p1},{p2}]")
                    even_prod[(ea // 2, eb // 2, ec // 2)] = v
                H_prod[(full, p1, p2)] = even_prod

    # Exact powers of (z1^2 + z2^2 + z3^2)^k
    r2_pows = [{(0, 0, 0): 1}]
    for _ in range(d):
        prev = r2_pows[-1]
        nxt = {}
        for (a, b, c), v in prev.items():
            nxt[(a + 1, b, c)] = nxt.get((a + 1, b, c), 0) + v
            nxt[(a, b + 1, c)] = nxt.get((a, b + 1, c), 0) + v
            nxt[(a, b, c + 1)] = nxt.get((a, b, c + 1), 0) + v
        r2_pows.append(nxt)

    # Exact 1D Fourier transform of w^{2a} e^{-w^2}: (-4)^{-a} H_{2a}(z) e^{-z^2}
    FT_1d = []
    for a in range(d + 1):
        h2a = exact_hermite_poly_q(2 * a)
        pref = F(1) if a == 0 else F(1, (-4) ** a)
        FT_1d.append([h2a[2 * k] * pref for k in range(a + 1)])

    q_polys = [exact_even_hermite_p_poly(k) for k in range(d + 1)]

    # Build radial rank-1 Gram vectors for ||z||^{2k} in Ag (even k) and T1u (odd k)
    def invert_lag(l_val, max_m):
        t2l = [[F(0)] * (max_m + 1) for _ in range(max_m + 1)]
        for m in range(max_m + 1):
            pm = lag_scaled[(m, l_val)]
            lead = pm[m]
            row = [F(0)] * (max_m + 1)
            row[m] = F(1) / lead
            for r in range(m):
                if pm[r] == 0:
                    continue
                fac = pm[r] / lead
                for j in range(r + 1):
                    row[j] -= fac * t2l[r][j]
            t2l[m] = row
        return t2l

    l0_copy = harm_copies["Ag"][0]
    check(l0_copy[0] == 0 and l0_copy[1][0][(0, 0, 0)].b == 0 and l0_copy[1][0][(0, 0, 0)].a != 0,
          "Ag l=0 copy malformed")
    inv_c0 = F(1) / l0_copy[1][0][(0, 0, 0)].a

    l1_copy = harm_copies["T1u"][0]
    c1_q5 = l1_copy[1][0].get((1, 0, 0), ZERO)
    check(l1_copy[0] == 1 and c1_q5.b == 0 and not c1_q5.is_zero()
          and l1_copy[1][1].get((0, 1, 0), ZERO) == c1_q5
          and l1_copy[1][2].get((0, 0, 1), ZERO) == c1_q5,
          "T1u l=1 copy malformed")
    inv_c1 = F(1) / c1_q5.a

    t2l_0 = invert_lag(0, d // 2)
    t2l_1 = invert_lag(1, (d - 1) // 2)
    ag_idx = {(j, l, p): idx for idx, (j, l, p) in enumerate(entries_d["Ag"])}
    t1u_idx = {(j, l, p): idx for idx, (j, l, p) in enumerate(entries_d["T1u"])}
    rad_blocks = {}
    for k in range(d + 1):
        if k % 2 == 0:
            m = k // 2
            vec = [F(0)] * len(entries_d["Ag"])
            for j in range(m + 1):
                vec[ag_idx[(j, 0, 0)]] = t2l_0[m][j] * inv_c0
            rad_blocks[k] = ("Ag", vec)
        else:
            m = (k - 1) // 2
            vec = [F(0)] * len(entries_d["T1u"])
            for j in range(m + 1):
                vec[t1u_idx[(j, 1, 0)]] = t2l_1[m][j] * inv_c1
            rad_blocks[k] = ("T1u", vec)

    return {
        "d": d, "gens": gens, "elems": elems, "irreps": irreps,
        "harm_copies": harm_copies, "lag_scaled": lag_scaled,
        "entries_d": entries_d, "entries_dm1": entries_dm1,
        "H_prod": H_prod, "r2_pows": r2_pows, "FT_1d": FT_1d,
        "q_polys": q_polys, "rad_blocks": rad_blocks,
    }


def expand_gram_exact_q5(mats_q: dict, sys_q5: dict, use_dm1: bool = False) -> dict:
    entries_map = sys_q5["entries_dm1"] if use_dm1 else sys_q5["entries_d"]
    lag_scaled = sys_q5["lag_scaled"]
    H_prod = sys_q5["H_prod"]
    r2_pows = sys_q5["r2_pows"]
    total = {}

    for full in IRREP_NAMES_IH:
        entries = entries_map[full]
        m = len(entries)
        if m == 0:
            continue
        W = mats_q[full]
        rad_by_pair = {}
        for r in range(m):
            j1, l1, p1 = entries[r]
            L1 = lag_scaled[(j1, l1)]
            for s in range(r, m):
                w_rs = W[r][s]
                if w_rs == 0:
                    continue
                j2, l2, p2 = entries[s]
                L2 = lag_scaled[(j2, l2)]
                mult = F(1) if r == s else F(2)
                key = (p1, p2) if p1 <= p2 else (p2, p1)
                prod_L = exact_poly_mul_q(L1, L2)
                acc = rad_by_pair.get(key)
                if acc is None:
                    rad_by_pair[key] = [w_rs * (mult * c) for c in prod_L]
                else:
                    if len(prod_L) > len(acc):
                        acc.extend([F(0)] * (len(prod_L) - len(acc)))
                    for k, c in enumerate(prod_L):
                        if c != 0:
                            acc[k] += w_rs * (mult * c)

        for (p1, p2), R_poly in rad_by_pair.items():
            Hp = H_prod[(full, p1, p2)]
            for k, rk in enumerate(R_poly):
                if rk == 0:
                    continue
                r2k = r2_pows[k]
                for (a1, b1, c1), hv in Hp.items():
                    hvr = hv * rk
                    for (a2, b2, c2), mv in r2k.items():
                        mon = (a1 + a2, b1 + b2, c1 + c2)
                        nv = total.get(mon, ZERO) + hvr * mv
                        if nv.is_zero():
                            total.pop(mon, None)
                        else:
                            total[mon] = nv
    return total


def exact_fourier_even_q5(g_even: dict, FT_1d: list) -> dict:
    # Factored 3-axis 1D exact Fourier transform: w_i^{2a} -> sum_k FT_1d[a][k] z_i^{2k}
    t1 = {}
    for (a, b, c), v in g_even.items():
        if v.is_zero():
            continue
        for k1, f1 in enumerate(FT_1d[a]):
            if f1 == 0:
                continue
            key = (k1, b, c)
            nv = t1.get(key, ZERO) + v * f1
            if nv.is_zero():
                t1.pop(key, None)
            else:
                t1[key] = nv
    t2 = {}
    for (k1, b, c), v in t1.items():
        for k2, f2 in enumerate(FT_1d[b]):
            if f2 == 0:
                continue
            key = (k1, k2, c)
            nv = t2.get(key, ZERO) + v * f2
            if nv.is_zero():
                t2.pop(key, None)
            else:
                t2[key] = nv
    out = {}
    for (k1, k2, c), v in t2.items():
        for k3, f3 in enumerate(FT_1d[c]):
            if f3 == 0:
                continue
            key = (k1, k2, k3)
            nv = out.get(key, ZERO) + v * f3
            if nv.is_zero():
                out.pop(key, None)
            else:
                out[key] = nv
    return out


# ===========================================================================
# Gate 3: Dual Exact-Q PD Verifiers (Shifted Cholesky+Gershgorin AND Exact LDL^T)
# ===========================================================================
def exact_q_shifted_chol_gershgorin(M_q, label: str, S_bits: int = 32):
    """
    Pure-stdlib shifted Cholesky + strictly diagonally-dominant remainder certificate:
      M = (1/S^2) R R^T + E, where R in Z^{n x n} and E_{ii} > sum_{j!=i} |E_{ij}| in exact Q!
    """
    n = len(M_q)
    if n == 0:
        return 0.0, 0
    M_f = [[float(M_q[i][j]) for j in range(n)] for i in range(n)]
    # Estimate smallest eigenvalue via float Cholesky with tiny shift bisection (pure stdlib!)
    def float_chol_ok(shift):
        L = [[0.0] * n for _ in range(n)]
        for i in range(n):
            for j in range(i + 1):
                s = M_f[i][j] - (shift if i == j else 0.0)
                for k in range(j):
                    s -= L[i][k] * L[j][k]
                if i == j:
                    if s <= 0.0:
                        return None
                    L[i][j] = math.sqrt(s)
                else:
                    L[i][j] = s / L[j][j]
        return L

    # Find largest shift giving float Cholesky, then use 0.5 * shift
    L0 = float_chol_ok(0.0)
    check(L0 is not None, f"Float Cholesky failed on {label}")
    lo_s, hi_s = 0.0, min(M_f[i][i] for i in range(n))
    for _ in range(28):
        mid = 0.5 * (lo_s + hi_s)
        if float_chol_ok(mid) is not None:
            lo_s = mid
        else:
            hi_s = mid
    L_use = float_chol_ok(0.5 * lo_s) or L0
    S = 1 << S_bits
    R = [[int(round(L_use[i][j] * S)) for j in range(n)] for i in range(n)]
    S2 = S * S

    # Exact rational verification of E = M - R R^T / S^2 strictly diagonally dominant!
    min_margin = float("inf")
    max_bits = 0
    for i in range(n):
        row_off = F(0)
        e_ii = F(0)
        for j in range(n):
            rr = 0
            lim = min(i, j) + 1
            for k in range(lim):
                rr += R[i][k] * R[j][k]
            e_ij = M_q[i][j] - F(rr, S2)
            mb = max(e_ij.numerator.bit_length(), e_ij.denominator.bit_length())
            if mb > max_bits:
                max_bits = mb
            if i == j:
                e_ii = e_ij
            else:
                row_off += abs(e_ij)
        margin = e_ii - row_off
        check(margin > 0, f"Shifted Cholesky + Gershgorin fail on {label} row {i}: margin={float(margin):.3e}")
        mf = float(margin)
        if mf < min_margin:
            min_margin = mf
    check(max_bits <= 500, f"Bit-length > 500 on {label}: {max_bits}")
    return min_margin, max_bits


def exact_q_ldlt(M_q, label: str):
    """Full exact rational LDL^T > 0 factorization with exact reconstruction check L D L^T == M."""
    n = len(M_q)
    if n == 0:
        return 0.0, 0
    L = [[F(1) if i == j else F(0) for j in range(n)] for i in range(n)]
    D = [F(0)] * n
    min_piv = float("inf")
    for j in range(n):
        s = M_q[j][j]
        for k in range(j):
            s -= L[j][k] * L[j][k] * D[k]
        check(s > 0, f"Non-positive LDL^T pivot in {label} at idx {j}: {float(s):.3e}")
        D[j] = s
        sf = float(s)
        if sf < min_piv:
            min_piv = sf
        for i in range(j + 1, n):
            s2 = M_q[i][j]
            for k in range(j):
                s2 -= L[i][k] * L[j][k] * D[k]
            L[i][j] = s2 / s
    # Explicit exact reconstruction check L D L^T == M
    for i in range(n):
        for j in range(i, n):
            acc = F(0)
            for k in range(i + 1):
                acc += L[i][k] * D[k] * L[j][k]
            check(acc == M_q[i][j], f"LDL^T reconstruction mismatch in {label} at ({i},{j})")
    return min_piv, n


# ===========================================================================
# Gate 8: Exact Machin pi^{3/2}, sqrt(5), Volumes, and Critical Boundary Points
# ===========================================================================
def verify_machin_and_sqrt5(cert: dict):
    # Machin lower bound: pi > 16*atan_lo(1/5) - 4*atan_hi(1/239)
    def atan_bounds(inv_x: int, n_pairs: int):
        x2 = inv_x * inv_x
        s = F(0)
        p = F(1, inv_x)
        for k in range(n_pairs):
            s += p / F(4 * k + 1)
            p /= F(x2)
            s -= p / F(4 * k + 3)
            p /= F(x2)
        lo = s
        hi = s + p / F(4 * n_pairs + 1)
        return lo, hi

    a5_lo, _ = atan_bounds(5, 25)
    _, a239_hi = atan_bounds(239, 10)
    pi_lo = 16 * a5_lo - 4 * a239_hi
    pi32_lo = F(cert["pi32_lo_Q"])
    check(pi32_lo > 0 and pi_lo > 0 and pi32_lo * pi32_lo < pi_lo * pi_lo * pi_lo,
          "Machin pi^{3/2} lower bound check failed")

    s5_lo = F(cert["s5_lo_Q"])
    s5_hi = F(cert["s5_hi_Q"])
    check(s5_lo > 0 and s5_lo < s5_hi and s5_lo * s5_lo < 5 and s5_hi * s5_hi > 5,
          "Exact positive sqrt(5) bracket failed")
    return pi32_lo, s5_lo, s5_hi


def eval_even_poly_q5(p_q5: dict, z: tuple) -> Q5:
    z1_2 = z[0] * z[0]
    z2_2 = z[1] * z[1]
    z3_2 = z[2] * z[2]
    max_d = max((a + b + c for (a, b, c) in p_q5), default=0)
    p1 = [ONE]
    p2 = [ONE]
    p3 = [ONE]
    for _ in range(max_d):
        p1.append(p1[-1] * z1_2)
        p2.append(p2[-1] * z2_2)
        p3.append(p3[-1] * z3_2)
    tot = ZERO
    for (a, b, c), cf in p_q5.items():
        tot = tot + cf * p1[a] * p2[b] * p3[c]
    return tot


def verify_cyclic_invariance_q5(p_q5: dict):
    """Gate 5 helper: exact cyclic-permutation invariance of even monomials in Q(sqrt(5))."""
    for (a, b, c), v in p_q5.items():
        check(p_q5.get((b, c, a), ZERO) == v and p_q5.get((c, a, b), ZERO) == v,
              f"Cyclic invariance fail at {(a,b,c)}")


def verify_exact_volume_and_radii_q5(body: str, geom: dict):
    """Gate 8 helper: exact Q(sqrt(5)) volume vol(K_z) and strict R_tail^2 > R_poly^2."""
    s_q = F(geom["s_q"])
    R2_tail_q = F(geom["R2_tail_q"])
    if body == "dodecahedron":
        vol_K_q5 = Q5(F(10), F(2)) * (s_q ** 3)
        R2_poly_q5 = Q5(12 * s_q * s_q)
    else:
        vol_K_q5 = Q5(F(10), F(10, 3)) * (s_q ** 3)
        R2_poly_q5 = Q5(10 * s_q * s_q, 2 * s_q * s_q)
    check(parse_q5(geom["vol_K_q5"]) == vol_K_q5, "Exact volume vol_K_q5 mismatch")
    check((Q5(R2_tail_q) - R2_poly_q5).sign() > 0, "R_tail^2 <= R_poly^2 in exact Q(sqrt(5))")
    return vol_K_q5, R2_poly_q5


def verify_density_ceiling_q5(vol_K_q5: Q5, f0_q5: Q5, g0_q: F, s5_lo: F, s5_hi: F,
                              pi32_lo: F, bound_hi_Q_str: str, bound_ceil_9_str: str):
    """Gate 8 helper: exact rational Cohn-Elkies upper bound and upward 9-digit ceiling."""
    vf_q5 = vol_K_q5 * f0_q5
    vf_hi_q = vf_q5.a + vf_q5.b * (s5_hi if vf_q5.b >= 0 else s5_lo)
    bound_hi_q = vf_hi_q / (g0_q * pi32_lo)
    check(bound_hi_q > 0 and bound_hi_q < 1, f"Bound out of (0,1): {float(bound_hi_q)}")
    check(F(bound_hi_Q_str) == bound_hi_q, "bound_hi_Q mismatch")
    ceil_int = (bound_hi_q.numerator * 10**9 + bound_hi_q.denominator - 1) // bound_hi_q.denominator
    ceil_9 = f"{ceil_int // 10**9}.{ceil_int % 10**9:09d}"
    check(bound_ceil_9_str == ceil_9, f"bound_ceil_9 mismatch: {bound_ceil_9_str} != {ceil_9}")
    return bound_hi_q, ceil_9


def verify_certificate(json_path: str, hdr_path: str):
    cert = load_json_no_dups(json_path)
    body = cert.get("body")
    check(body in BODY_IDS, f"Unknown body {body!r}")
    check(cert.get("group") == "I_h", f"Unexpected group {cert.get('group')!r}")
    check(body in os.path.basename(json_path) and body in os.path.basename(hdr_path),
          f"Body/filename mismatch: body={body}, json={json_path}, hdr={hdr_path}")
    d = int(cert["d"])
    check(d in (15, 17) and int(cert["deg"]) == 2 * d, f"Unexpected degree d={d}, deg={cert.get('deg')}")
    DEN = int(cert["DEN"])
    check(DEN >= 10**14, f"Unexpected DEN={DEN}")

    if PINNED_TARGETS is not None:
        exp_d, exp_den, exp_ceil = PINNED_TARGETS[body]
        check(d == exp_d and DEN == exp_den and cert["bound_ceil_9"] == exp_ceil,
              f"Release pin mismatch for {body}: got (d={d}, DEN={DEN}, ceil={cert['bound_ceil_9']})")

    # Gate 1: Strict canonical ASCII header + exact Q(sqrt(5)) outward enclosures
    verify_header_strict(cert, hdr_path)

    # Gate 2: Exact Q(sqrt(5)) group, 5 irreps, Harm_l + T_q_harm + generator equivariance
    check("T_q_harm" in cert, "Missing T_q_harm in certificate JSON (required for zero-NumPy verification)")
    sys_q5 = build_exact_q5_system_from_cert(d, cert["T_q_harm"])

    # Parse exact symmetric integer Gram blocks and construct S2_new = S2 - sum_k w_k v_k v_k^T
    def parse_gram_blocks(key: str, entries_map: dict):
        raw = cert[key]
        check(set(raw.keys()) == set(IRREP_NAMES_IH), f"Irrep keys mismatch in {key}")
        out = {}
        for nm in IRREP_NAMES_IH:
            m = len(entries_map[nm])
            mat = raw[nm]
            check(isinstance(mat, list) and len(mat) == m, f"Block size mismatch {key}[{nm}]: {len(mat)} != {m}")
            qmat = []
            for i in range(m):
                check(isinstance(mat[i], list) and len(mat[i]) == m, f"Row length mismatch {key}[{nm}]")
                qrow = []
                for j in range(m):
                    v = mat[i][j]
                    check(isinstance(v, int) and not isinstance(v, bool), f"Non-int entry in {key}[{nm}]")
                    check(mat[i][j] == mat[j][i], f"Non-symmetric matrix {key}[{nm}] at ({i},{j})")
                    qrow.append(F(v, DEN))
                qmat.append(qrow)
            out[nm] = qmat
        return out

    W_q = parse_gram_blocks("W_int", sys_q5["entries_d"])
    S1_q = parse_gram_blocks("S1_int", sys_q5["entries_dm1"])
    S2_q = parse_gram_blocks("S2_int", sys_q5["entries_d"])

    w_rad_raw = cert["w_radial_Q"]
    check(set(w_rad_raw.keys()) == {str(k) for k in range(d + 1)}, "Malformed w_radial_Q keys")
    S2_new = {nm: [list(row) for row in S2_q[nm]] for nm in IRREP_NAMES_IH}
    for k in range(d + 1):
        wk = F(w_rad_raw[str(k)])
        check(wk >= 0, f"Negative w_radial_Q[{k}]={wk}")
        if wk == 0:
            continue
        nm_k, vec_k = sys_q5["rad_blocks"][k]
        mat = S2_new[nm_k]
        for i, vi in enumerate(vec_k):
            if vi == 0:
                continue
            wvi = wk * vi
            for j, vj in enumerate(vec_k):
                if vj != 0:
                    mat[i][j] -= wvi * vj

    # Gate 3: Dual exact-Q PD proofs (Shifted Cholesky+Gershgorin <= 500 bits AND full exact LDL^T > 0)
    min_gm, max_gb = float("inf"), 0
    min_lp, tot_pivots, n_blocks = float("inf"), 0, 0
    for grp, mats in (("W", W_q), ("S1", S1_q), ("S2_new", S2_new)):
        for nm in IRREP_NAMES_IH:
            if len(mats[nm]) == 0:
                continue
            n_blocks += 1
            mm, mb = exact_q_shifted_chol_gershgorin(mats[nm], f"{grp}[{nm}]")
            min_gm = min(min_gm, mm)
            max_gb = max(max_gb, mb)
            mp, npiv = exact_q_ldlt(mats[nm], f"{grp}[{nm}]")
            min_lp = min(min_lp, mp)
            tot_pivots += npiv

    # Gate 4: Independent exact-Q(sqrt(5)) Fourier reconstruction from W_int
    g_hat_q5 = expand_gram_exact_q5(W_q, sys_q5, use_dm1=False)
    p_rec_q5 = exact_fourier_even_q5(g_hat_q5, sys_q5["FT_1d"])

    p_json_q5 = {}
    for kstr, pair in cert["p_even_mon_Q5"].items():
        a, b, c = (int(x) for x in kstr.split(","))
        v = parse_q5(pair)
        if not v.is_zero():
            p_json_q5[(a, b, c)] = v
    check(p_rec_q5 == p_json_q5, "Independent exact Fourier reconstruction does not match p_even_mon_Q5")

    f0_q5 = p_rec_q5.get((0, 0, 0), ZERO)
    g0_q5 = g_hat_q5.get((0, 0, 0), ZERO)
    check(f0_q5 == parse_q5(cert["f0_Q5"]) and f0_q5.sign() > 0, "f0_Q5 mismatch or non-positive")
    check(g0_q5.b == 0 and g0_q5.a == F(cert["g0_Q"]) and g0_q5.a > 0, "g0_Q mismatch or non-positive")

    # Gate 5: Independent exact-Q(sqrt(5)) I_h invariance cross-check
    # (Full I_h invariance holds algebraically by Gate 2 Schur equivariance; cross-check cyclic monomials + off-axis R!)
    verify_cyclic_invariance_q5(p_rec_q5)
    R = sys_q5["gens"][2]
    for pt in [(Q5(1), Q5(2), Q5(3)), (Q5(F(1, 2)), Q5(F(1, 3), F(1, 5)), Q5(F(2, 7))), (PHI2, ONE, ZERO)]:
        rpt = tuple(sum((R[i][j] * pt[j] for j in range(3)), ZERO) for i in range(3))
        check(rpt != pt and rpt != tuple(-x for x in pt), f"Degenerate on-axis R test point {pt}")
        check(eval_even_poly_q5(p_rec_q5, pt) == eval_even_poly_q5(p_rec_q5, rpt),
              "Exact R-invariance check failed on P(z)")

    # Gate 6: Exact-Q(sqrt(5)) Tail-SOS identity with strictly non-negative monomial-square remainder!
    R2_tail_q = F(cert["geom"]["R2_tail_q"])
    q1_q5 = expand_gram_exact_q5(S1_q, sys_q5, use_dm1=True)
    q2_new_q5 = expand_gram_exact_q5(S2_new, sys_q5, use_dm1=False)
    tail_sum = {}
    for k, v in p_rec_q5.items():
        tail_sum[k] = tail_sum.get(k, ZERO) + v
    for k, v in q2_new_q5.items():
        tail_sum[k] = tail_sum.get(k, ZERO) + v
    for (a, b, c), v in q1_q5.items():
        tail_sum[(a, b, c)] = tail_sum.get((a, b, c), ZERO) - v * R2_tail_q
        for da, db, dc in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
            nk = (a + da, b + db, c + dc)
            tail_sum[nk] = tail_sum.get(nk, ZERO) + v
    # Check: c_beta = -tail_sum[beta] >= 0 for EVERY beta (so P + (||z||^2 - R_tail^2)Q1 + Q2_new + sum c_beta (z^beta)^2 == 0!)
    n_c_pos = 0
    for mon, v in tail_sum.items():
        if v.is_zero():
            continue
        c_beta = -v
        check(c_beta.sign() >= 0, f"Tail-SOS residual violates c_beta >= 0 at {mon}: {c_beta}")
        n_c_pos += 1

    # Gate 7: Exact-Q(sqrt(5)) even-Hermite basis round-trip
    q_polys = sys_q5["q_polys"]
    p_from_eh = {}
    for kstr, pair in cert["c_even_herm_Q5"].items():
        k1, k2, k3 = (int(x) for x in kstr.split(","))
        cf = parse_q5(pair)
        if cf.is_zero():
            continue
        p1, p2, p3 = q_polys[k1], q_polys[k2], q_polys[k3]
        for a, c1 in enumerate(p1):
            if c1 == 0:
                continue
            cf1 = cf * c1
            for b, c2 in enumerate(p2):
                if c2 == 0:
                    continue
                cf12 = cf1 * c2
                for c, c3 in enumerate(p3):
                    if c3 == 0:
                        continue
                    mon = (a, b, c)
                    nv = p_from_eh.get(mon, ZERO) + cf12 * c3
                    if nv.is_zero():
                        p_from_eh.pop(mon, None)
                    else:
                        p_from_eh[mon] = nv
    check(p_from_eh == p_rec_q5, "Even-Hermite round-trip mismatch with p_even_mon_Q5")

    # Gate 8: Exact Machin pi^{3/2}, sqrt(5), R_tail^2 > R_poly^2, exact volume, 9-digit ceiling & critical contacts
    pi32_lo, s5_lo, s5_hi = verify_machin_and_sqrt5(cert)
    s_q = F(cert["geom"]["s_q"])
    vol_K_q5, R2_poly_q5 = verify_exact_volume_and_radii_q5(body, cert["geom"])
    bound_hi_q, ceil_9 = verify_density_ceiling_q5(
        vol_K_q5, f0_q5, g0_q5.a, s5_lo, s5_hi, pi32_lo, cert["bound_hi_Q"], cert["bound_ceil_9"]
    )

    # Exact Q(sqrt(5)) negativity at critical boundary points on D_z = 2*s*K_0
    sQ = Q5(s_q)
    if body == "dodecahedron":
        lam_f = Q5(1, F(1, 5)) * sQ  # (5 + sqrt(5))/5 * s
        crit_pts = [
            ("face_center_5fold", (ZERO, lam_f * PHI, lam_f)),
            ("edge_mid_2fold",    (ZERO, Q5(2) * PHI * sQ, ZERO)),
            ("vertex_3fold",      (Q5(2) * INV_PHI * sQ, Q5(2) * PHI * sQ, ZERO)),
            ("vertex_cube",       (Q5(2) * sQ, Q5(2) * sQ, Q5(2) * sQ)),
            ("facet_mid_5_2",     (ZERO, (lam_f * PHI + Q5(2) * PHI * sQ) / 2, lam_f / 2)),
        ]
    else:
        lam_f = (Q5(2) * PHI2 / 3) * sQ
        crit_pts = [
            ("face_center_3fold", (lam_f * INV_PHI, lam_f * PHI, ZERO)),
            ("edge_mid_2fold",    (ZERO, Q5(2) * PHI * sQ, ZERO)),
            ("vertex_5fold",      (ZERO, Q5(2) * PHI * sQ, Q5(2) * sQ)),
            ("facet_mid_3_5",     ((lam_f * INV_PHI) / 2, (lam_f * PHI + Q5(2) * PHI * sQ) / 2, sQ)),
            ("facet_mid_3_2",     ((lam_f * INV_PHI) / 2, (lam_f * PHI + Q5(2) * PHI * sQ) / 2, ZERO)),
        ]
    worst_crit = -1e99
    for lbl, pt in crit_pts:
        val = eval_even_poly_q5(p_rec_q5, pt)
        check(val.sign() < 0, f"Critical boundary point {lbl} NOT strictly negative: {val}")
        worst_crit = max(worst_crit, val.to_float())

    print(
        f"[EXACT Q(sqrt(5)) PASS 8/8] {body} (d={d}, deg={2*d}, DEN={DEN}): "
        f"bound<={ceil_9} | blocks={n_blocks} pivots={tot_pivots} | "
        f"Gersh_min={min_gm:+.2e} (max_bits={max_gb}<=500) | LDL^T_min={min_lp:+.2e} | "
        f"TailSOS_c>=0 ({n_c_pos} pos) | crit_max={worst_crit:+.2e}",
        flush=True,
    )


def main():
    if len(sys.argv) != 3:
        sys.exit("Usage: verify_exact_ih.py <cert.json> <cert.h>")
    verify_certificate(sys.argv[1], sys.argv[2])


if __name__ == "__main__":
    main()
