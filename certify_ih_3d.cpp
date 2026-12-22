/*
 * Zero-Gap, Zero-FMA, Hardware FE_UPWARD Pure-Polynomial 3D TM2 Certifier
 * for Exact Q(sqrt(5)) 3D Translative I_h Polytope Packing Upper Bounds
 * (Regular Dodecahedron & Regular Icosahedron, degree 2*d).
 *
 * Certifies P(z) < 0 everywhere on the compact 1/120 I_h Weyl-chamber exterior:
 *   Omega = { z1 >= 0, z3 >= 0, z2 >= phi^2*z1 + phi*z3,
 *             n_active . z >= H_facet, ||z||^2 <= R_tail^2 }
 * where P(z) is represented EXACTLY in the dyadic even-Hermite polynomial basis
 *   q_k(z^2) = H_{2k}(sqrt(2) * z) / D_{2k}  in Q[z^2]  (ZERO exp, ZERO sqrt in eval, ZERO pi!).
 *
 * Soundness hardening (matching D1 v1.0.0 standards):
 *   - Compiles cleanly with -O3 -std=c++17 -Wall -Wextra -frounding-math -ffp-contract=off -pthread.
 *   - Rejects __FAST_MATH__, non-IEC559 binary64, or non-zero FLT_EVAL_METHOD at compile time.
 *   - Per-thread fesetround(FE_UPWARD) + integer-bit gradual_underflow_ok() (rejecting DAZ/FTZ)
 *     + directed add/sub/mul/div/sqrt self-test + final fetestexcept(INVALID|DIVBYZERO|OVERFLOW).
 *   - Runtime hardware verification of ALL algebraic Q(sqrt(5)) geometry constants directly against 5.0.
 *   - Exact __int128 dyadic binary-tree coverage accounting (tree_ok=1).
 *   - Zero-dependency FIPS-180-4 SHA-256 runtime executable digest plus compile-time header/source digests.
 */
#if !defined(__GNUC__) || defined(__clang__)
#pragma STDC FENV_ACCESS ON
#endif

#include <algorithm>
#include <atomic>
#include <cassert>
#include <cfenv>
#include <cfloat>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

#if defined(__APPLE__)
#include <climits>
#include <mach-o/dyld.h>
#elif defined(__linux__)
#include <climits>
#include <unistd.h>
#endif

#ifndef CERT_HEADER
#define CERT_HEADER "cert_dodecahedron_ih_d17.h"
#endif
#ifndef CERT_HDR_SHA256
#define CERT_HDR_SHA256 "UNBOUND"
#endif
#ifndef CERT_SRC_SHA256
#define CERT_SRC_SHA256 "UNBOUND"
#endif
#include CERT_HEADER

#ifdef __FAST_MATH__
#error "Fast math invalidates directed interval arithmetic."
#endif
static_assert(FLT_EVAL_METHOD == 0 && std::numeric_limits<double>::is_iec559
    && std::numeric_limits<double>::digits == 53
    && std::numeric_limits<double>::max_exponent == 1024,
    "IEEE-754 binary64 with FLT_EVAL_METHOD == 0 required");

#ifndef TRANSLATIVE_LIB_MODE
static std::string compute_file_sha256(const char* path) {
    static const uint32_t K[64] = {
        0x428a2f98u,0x71374491u,0xb5c0fbcfu,0xe9b5dba5u,0x3956c25bu,0x59f111f1u,0x923f82a4u,0xab1c5ed5u,
        0xd807aa98u,0x12835b01u,0x243185beu,0x550c7dc3u,0x72be5d74u,0x80deb1feu,0x9bdc06a7u,0xc19bf174u,
        0xe49b69c1u,0xefbe4786u,0x0fc19dc6u,0x240ca1ccu,0x2de92c6fu,0x4a7484aau,0x5cb0a9dcu,0x76f988dau,
        0x983e5152u,0xa831c66du,0xb00327c8u,0xbf597fc7u,0xc6e00bf3u,0xd5a79147u,0x06ca6351u,0x14292967u,
        0x27b70a85u,0x2e1b2138u,0x4d2c6dfcu,0x53380d13u,0x650a7354u,0x766a0abbu,0x81c2c92eu,0x92722c85u,
        0xa2bfe8a1u,0xa81a664bu,0xc24b8b70u,0xc76c51a3u,0xd192e819u,0xd6990624u,0xf40e3585u,0x106aa070u,
        0x19a4c116u,0x1e376c08u,0x2748774cu,0x34b0bcb5u,0x391c0cb3u,0x4ed8aa4au,0x5b9cca4fu,0x682e6ff3u,
        0x748f82eeu,0x78a5636fu,0x84c87814u,0x8cc70208u,0x90befffau,0xa4506cebu,0xbef9a3f7u,0xc67178f2u
    };
    auto rotr = [](uint32_t x, uint32_t n) { return (x >> n) | (x << (32u - n)); };
    uint32_t H[8] = {
        0x6a09e667u,0xbb67ae85u,0x3c6ef372u,0xa54ff53au,
        0x510e527fu,0x9b05688cu,0x1f83d9abu,0x5be0cd19u
    };
    auto compress = [&](const uint8_t blk[64]) {
        uint32_t w[64];
        for (int i = 0; i < 16; ++i)
            w[i] = ((uint32_t)blk[4*i] << 24) | ((uint32_t)blk[4*i+1] << 16)
                 | ((uint32_t)blk[4*i+2] << 8) | blk[4*i+3];
        for (int i = 16; i < 64; ++i) {
            uint32_t s0 = rotr(w[i-15], 7) ^ rotr(w[i-15], 18) ^ (w[i-15] >> 3);
            uint32_t s1 = rotr(w[i-2], 17) ^ rotr(w[i-2], 19) ^ (w[i-2] >> 10);
            w[i] = w[i-16] + s0 + w[i-7] + s1;
        }
        uint32_t a=H[0],b=H[1],c=H[2],d=H[3],e=H[4],f=H[5],g=H[6],h=H[7];
        for (int i = 0; i < 64; ++i) {
            uint32_t S1 = rotr(e, 6) ^ rotr(e, 11) ^ rotr(e, 25);
            uint32_t ch = (e & f) ^ ((~e) & g);
            uint32_t t1 = h + S1 + ch + K[i] + w[i];
            uint32_t S0 = rotr(a, 2) ^ rotr(a, 13) ^ rotr(a, 22);
            uint32_t maj = (a & b) ^ (a & c) ^ (b & c);
            uint32_t t2 = S0 + maj;
            h=g; g=f; f=e; e=d+t1; d=c; c=b; b=a; a=t1+t2;
        }
        H[0]+=a; H[1]+=b; H[2]+=c; H[3]+=d; H[4]+=e; H[5]+=f; H[6]+=g; H[7]+=h;
    };
    std::FILE* fp = std::fopen(path, "rb");
    if (!fp) return "UNAVAILABLE";
    uint8_t buf[65536], tail[64];
    size_t tail_len = 0;
    uint64_t total_bytes = 0;
    size_t nread = 0;
    while ((nread = std::fread(buf, 1, sizeof(buf), fp)) > 0) {
        total_bytes += nread;
        size_t pos = 0;
        if (tail_len > 0) {
            size_t need = 64 - tail_len;
            size_t take = (nread < need) ? nread : need;
            std::memcpy(tail + tail_len, buf, take);
            tail_len += take; pos += take;
            if (tail_len == 64) { compress(tail); tail_len = 0; }
        }
        while (pos + 64 <= nread) { compress(buf + pos); pos += 64; }
        if (pos < nread) { tail_len = nread - pos; std::memcpy(tail, buf + pos, tail_len); }
    }
    int read_err = std::ferror(fp);
    int close_err = (std::fclose(fp) != 0);
    if (read_err || close_err) return "IO_ERROR";
    tail[tail_len++] = 0x80u;
    if (tail_len > 56) {
        std::memset(tail + tail_len, 0, 64 - tail_len);
        compress(tail);
        tail_len = 0;
    }
    std::memset(tail + tail_len, 0, 56 - tail_len);
    uint64_t bits = total_bytes * 8ULL;
    for (int i = 0; i < 8; ++i) tail[56 + i] = (uint8_t)((bits >> (56 - 8*i)) & 0xffu);
    compress(tail);
    char hex[65];
    for (int i = 0; i < 8; ++i) std::snprintf(hex + 8*i, 9, "%08x", H[i]);
    hex[64] = '\0';
    return std::string(hex);
}

static std::string compute_self_sha256(const char* argv0) {
#if defined(__APPLE__)
    uint32_t sz = 0;
    _NSGetExecutablePath(nullptr, &sz);
    std::vector<char> pbuf(sz + 1, 0);
    if (_NSGetExecutablePath(pbuf.data(), &sz) == 0) {
        char resolved[PATH_MAX];
        const char* p = realpath(pbuf.data(), resolved) ? resolved : pbuf.data();
        return compute_file_sha256(p);
    }
#elif defined(__linux__)
    char pbuf[PATH_MAX];
    ssize_t len = readlink("/proc/self/exe", pbuf, sizeof(pbuf) - 1);
    if (len > 0) {
        pbuf[len] = '\0';
        return compute_file_sha256(pbuf);
    }
#endif
    return compute_file_sha256(argv0);
}
#endif

// ===========================================================================
// 1. Hardware FE_UPWARD Primitives & Gradual Underflow Guard
// ===========================================================================
static void fail_tm(const char* msg) {
    std::fprintf(stderr, "TM audit failed: %s\n", msg);
    std::abort();
}

static inline double add_up(double a, double b) { return a + b; }
static inline double add_dn(double a, double b) { return -((-a) + (-b)); }
static inline double sub_up(double a, double b) { return a - b; }
static inline double sub_dn(double a, double b) { return -(b - a); }
static inline double mul_up(double a, double b) { return a * b; }
static inline double mul_dn(double a, double b) { return -((-a) * b); }
static inline double div_up(double a, double b) { return a / b; }
static inline double div_dn(double a, double b) { return -((-a) / b); }

static inline double sqrt_up(double a) {
    if (a <= 0.0) return 0.0;
    double r = std::sqrt(a);
    if (mul_dn(r, r) < a) r = std::nextafter(r, std::numeric_limits<double>::infinity());
    if (!(mul_dn(r, r) >= a && std::isfinite(r))) fail_tm("sqrt_up enclosure");
    return r;
}

static inline double sqrt_dn(double a) {
    if (a <= 0.0) return 0.0;
    double r = std::sqrt(a);
    r = std::nextafter(r, -1e300);
    r = std::nextafter(r, -1e300);
    if (r < 0.0) r = 0.0;
    if (mul_up(r, r) > a) r = std::nextafter(r, -1e300);
    if (r < 0.0) r = 0.0;
    if (!(mul_up(r, r) <= a)) fail_tm("sqrt_dn enclosure");
    return r;
}

static bool gradual_underflow_ok() {
    if (std::fegetround() != FE_UPWARD) return false;
    auto bits = [](double value) {
        uint64_t word = 0;
        std::memcpy(&word, &value, sizeof(value));
        return word;
    };
    volatile double tiny = 0x1p-1074, min_norm = 0x1p-1022;
    volatile double half = 0.5, scale = 0x1p+52;
    const uint64_t recovered = bits(tiny * scale);
    const uint64_t divided = bits(min_norm * half);
    const uint64_t up = bits(tiny * half);
    const uint64_t down = bits(-((-tiny) * half));
    return recovered == (UINT64_C(1) << 52)
        && divided == (UINT64_C(1) << 51)
        && up == 1
        && (down & UINT64_C(0x7fffffffffffffff)) == 0;
}

static void start_tm() {
    if (std::fesetround(FE_UPWARD) || std::fegetround() != FE_UPWARD)
        fail_tm("rounding mode");
    if (!gradual_underflow_ok())
        fail_tm("gradual underflow (DAZ/FTZ detected)");
    volatile double one = 1.0, p53 = 0x1p-53, p54 = 0x1p-54;
    volatile double three = 3.0, one_p = 0x1.0000000000001p0;
    if (add_up(one, p53) != one_p || add_dn(one, p53) != 1.0 ||
        add_up(one, p54) != one_p || add_dn(one, p54) != 1.0 ||
        sub_up(one, p54) != 1.0 || sub_dn(one, p54) != 0x1.fffffffffffffp-1 ||
        !(mul_up(one_p, one_p) > mul_dn(one_p, one_p)))
        fail_tm("add/sub/mul directed rounding");
    double d_hi = div_up(one, three), d_lo = div_dn(one, three);
    if (!(d_hi > d_lo && mul_up(three, d_hi) >= 1.0 && mul_dn(three, d_lo) <= 1.0))
        fail_tm("div directed rounding");
    const double sq_tests[4] = {2.0, 3.0, 5.0, 0x1.0000000000001p0};
    for (double x : sq_tests) {
        volatile double vx = x;
        double ru = sqrt_up(vx), rd = sqrt_dn(vx);
        if (!(rd <= ru && mul_up(rd, rd) <= vx && mul_dn(ru, ru) >= vx))
            fail_tm("sqrt directed rounding");
    }
    if (std::feclearexcept(FE_ALL_EXCEPT))
        fail_tm("clear exceptions");
}

static void finish_tm() {
    if (std::fegetround() != FE_UPWARD ||
        std::fetestexcept(FE_INVALID | FE_DIVBYZERO | FE_OVERFLOW))
        fail_tm("arithmetic exception or rounding mode change");
}

struct Iv {
    double lo, hi;
    Iv() : lo(0.0), hi(0.0) {}
    explicit Iv(double v) : lo(v), hi(v) {}
    Iv(double l, double h) : lo(l), hi(h) {}
    explicit Iv(CertIv c) : lo(c.lo), hi(c.hi) {}
};

static inline Iv iv_add(Iv a, Iv b) { return Iv(add_dn(a.lo, b.lo), add_up(a.hi, b.hi)); }
static inline Iv iv_sub(Iv a, Iv b) { return Iv(sub_dn(a.lo, b.hi), sub_up(a.hi, b.lo)); }
static inline Iv iv_mul(Iv a, Iv b) {
    double p1 = mul_dn(a.lo, b.lo), p2 = mul_dn(a.lo, b.hi);
    double p3 = mul_dn(a.hi, b.lo), p4 = mul_dn(a.hi, b.hi);
    double q1 = mul_up(a.lo, b.lo), q2 = mul_up(a.lo, b.hi);
    double q3 = mul_up(a.hi, b.lo), q4 = mul_up(a.hi, b.hi);
    return Iv(std::min(std::min(p1, p2), std::min(p3, p4)),
              std::max(std::max(q1, q2), std::max(q3, q4)));
}
static inline Iv iv_div_pos(Iv num, Iv den) {
    double p1 = div_dn(num.lo, den.lo), p2 = div_dn(num.lo, den.hi);
    double p3 = div_dn(num.hi, den.lo), p4 = div_dn(num.hi, den.hi);
    double q1 = div_up(num.lo, den.lo), q2 = div_up(num.lo, den.hi);
    double q3 = div_up(num.hi, den.lo), q4 = div_up(num.hi, den.hi);
    return Iv(std::min(std::min(p1, p2), std::min(p3, p4)),
              std::max(std::max(q1, q2), std::max(q3, q4)));
}
static inline double iv_abs_hi(Iv a) {
    double alo = (a.lo < 0.0) ? -a.lo : a.lo;
    double ahi = (a.hi < 0.0) ? -a.hi : a.hi;
    return (alo > ahi) ? alo : ahi;
}

// ===========================================================================
// 2. Pure-Polynomial Even-Hermite 1D TM4 -> 1D TM2 -> Factored 3D TM2
// ===========================================================================
struct Tm1D { Iv c0, c1, c2; double rem; double poly_abs; };
struct Tm2D { Iv c0, c2, c3, c22, c23, c33; double rem; };
struct Tm3D { Iv c0, c1, c2, c3, c11, c22, c33, c12, c13, c23; double rem; };

static void build_1d_even_hermite_tm2(double z_lo, double z_hi, Tm1D out[CERT_DEG_HALF + 1]) {
    const double t_lo = mul_dn(z_lo, z_lo);
    const double t_hi = mul_up(z_hi, z_hi);
    const double t0 = 0.5 * add_up(t_lo, t_hi);
    const double dt = std::max(sub_up(t_hi, t0), sub_up(t0, t_lo));
    const double dt2_lo = mul_dn(dt, dt);
    const double dt2_hi = mul_up(dt, dt);
    const double dt3_hi = mul_up(dt2_hi, dt);
    const double dt4_hi = mul_up(dt2_hi, dt2_hi);
    const double dt5_hi = mul_up(dt4_hi, dt);

    Iv c[CERT_DEG_HALF + 1][5];
    double r[CERT_DEG_HALF + 1];

    c[0][0] = Iv(1.0);
    for (int j = 1; j <= 4; ++j) c[0][j] = Iv(0.0);
    r[0] = 0.0;

    if (CERT_DEG_HALF >= 1) {
        const double a0 = CERT_REC_ALPHA[0];
        const double b0 = CERT_REC_BETA[0];
        c[1][0] = iv_sub(iv_mul(Iv(a0), Iv(t0)), Iv(b0));
        c[1][1] = Iv(a0);
        for (int j = 2; j <= 4; ++j) c[1][j] = Iv(0.0);
        r[1] = 0.0;
    }

    for (int k = 1; k < CERT_DEG_HALF; ++k) {
        const double ak_d = CERT_REC_ALPHA[k];
        const double bk_d = CERT_REC_BETA[k];
        const double gk_d = CERT_REC_GAMMA[k];
        const Iv ak(ak_d), bk(bk_d), gk(gk_d);
        const Iv A = iv_sub(iv_mul(ak, Iv(t0)), bk);

        c[k + 1][0] = iv_sub(iv_mul(A, c[k][0]), iv_mul(gk, c[k - 1][0]));
        for (int j = 1; j <= 4; ++j) {
            c[k + 1][j] = iv_sub(
                iv_add(iv_mul(A, c[k][j]), iv_mul(ak, c[k][j - 1])),
                iv_mul(gk, c[k - 1][j]));
        }
        const double lin_abs = add_up(iv_abs_hi(A), mul_up(ak_d, dt));
        const double t_rem = mul_up(lin_abs, r[k]);
        const double t_deg5 = mul_up(mul_up(ak_d, iv_abs_hi(c[k][4])), dt5_hi);
        const double t_prev = mul_up(gk_d, r[k - 1]);
        r[k + 1] = add_up(add_up(t_rem, t_deg5), t_prev);
    }

    const Iv dt_iv(dt);
    const Iv dt2_iv(dt2_lo, dt2_hi);
    for (int k = 0; k <= CERT_DEG_HALF; ++k) {
        out[k].c0 = c[k][0];
        out[k].c1 = iv_mul(c[k][1], dt_iv);
        out[k].c2 = iv_mul(c[k][2], dt2_iv);
        const double fold3 = mul_up(iv_abs_hi(c[k][3]), dt3_hi);
        const double fold4 = mul_up(iv_abs_hi(c[k][4]), dt4_hi);
        out[k].rem = add_up(add_up(r[k], fold3), fold4);
        out[k].poly_abs = add_up(add_up(iv_abs_hi(out[k].c0), iv_abs_hi(out[k].c1)),
                                 iv_abs_hi(out[k].c2));
    }
}

struct PairSpan { int k2; int begin; int end; };
struct FactoredTable {
    std::vector<PairSpan> k1_spans[CERT_DEG_HALF + 1];
    std::vector<CertTerm> terms;
};

static FactoredTable build_factored_table(double coeff_shift = 0.0) {
    const int expected_n_terms =
        (CERT_DEG_HALF + 1) * (CERT_DEG_HALF + 2) * (CERT_DEG_HALF + 3) / 6;
    if (CERT_N_TERMS != expected_n_terms) fail_tm("Invalid CERT_N_TERMS count");
    FactoredTable ft;
    ft.terms.assign(CERT_TERMS, CERT_TERMS + CERT_N_TERMS);
    for (int i = 0; i < CERT_N_TERMS; ++i) {
        const auto& tm = ft.terms[i];
        if (tm.k1 < 0 || tm.k2 < 0 || tm.k3 < 0 || tm.k1 + tm.k2 + tm.k3 > CERT_DEG_HALF)
            fail_tm("Out-of-range term index");
        if (!std::isfinite(tm.c.lo) || !std::isfinite(tm.c.hi) || tm.c.lo > tm.c.hi)
            fail_tm("Malformed coefficient interval");
        if (i > 0) {
            const auto& prev = ft.terms[i - 1];
            bool strictly_greater = (tm.k1 > prev.k1) ||
                (tm.k1 == prev.k1 && tm.k2 > prev.k2) ||
                (tm.k1 == prev.k1 && tm.k2 == prev.k2 && tm.k3 > prev.k3);
            if (!strictly_greater) fail_tm("Non-sorted or duplicate term index");
        }
    }
    if (coeff_shift != 0.0) {
        if (!std::isfinite(coeff_shift)) fail_tm("Non-finite coeff_shift");
        for (auto& tm : ft.terms) {
            if (tm.k1 == 0 && tm.k2 == 0 && tm.k3 == 0) {
                tm.c.lo = add_dn(tm.c.lo, coeff_shift);
                tm.c.hi = add_up(tm.c.hi, coeff_shift);
            }
        }
    }
    int idx = 0;
    while (idx < CERT_N_TERMS) {
        int k1 = ft.terms[idx].k1, k2 = ft.terms[idx].k2, beg = idx;
        while (idx < CERT_N_TERMS && ft.terms[idx].k1 == k1 && ft.terms[idx].k2 == k2) ++idx;
        ft.k1_spans[k1].push_back(PairSpan{k2, beg, idx});
    }
    return ft;
}

static inline double bound_1d_quad_on_unit(Iv lin, Iv quad) {
    const double L = iv_abs_hi(lin);
    const double Q = quad.hi;
    if (Q >= 0.0) return add_up(L, Q);
    const double M = -Q;
    if (mul_up(2.0, M) <= L) return sub_up(L, M);
    const double apex = div_up(mul_up(L, L), mul_dn(4.0, M));
    return (apex < L) ? apex : L;
}

static inline double eval_tm3d_ub(const Tm3D& P) {
    double ub = P.c0.hi;
    ub = add_up(ub, bound_1d_quad_on_unit(P.c1, P.c11));
    ub = add_up(ub, bound_1d_quad_on_unit(P.c2, P.c22));
    ub = add_up(ub, bound_1d_quad_on_unit(P.c3, P.c33));
    ub = add_up(ub, iv_abs_hi(P.c12));
    ub = add_up(ub, iv_abs_hi(P.c13));
    ub = add_up(ub, iv_abs_hi(P.c23));
    ub = add_up(ub, P.rem);
    return ub;
}

// Weighted tangent-Lagrange facet relaxation for a[0]*z1 + a[1]*z2 + a[2]*z3 >= h_lo (a[i] >= 0, z_i >= 0):
// For each i: z_i <= (s0_i^2 + t0_i)/(2*s0_i) + (dt_i/(2*s0_i)) * u_i = beta_i + alpha_i * u_i.
// Hence for any lambda >= 0:
//   0 <= lambda * (sum a_i z_i - h_lo) <= lambda * (sum a_i beta_i - h_lo) + sum (lambda * a_i * alpha_i) * u_i!
static double eval_zbox_upper_tm2(const FactoredTable& ft,
                                  const double z_lo[3], const double z_hi[3],
                                  double h_lo_constraint, const Iv facet_w[3]) {
    Tm1D Q1[CERT_DEG_HALF + 1], Q2[CERT_DEG_HALF + 1], Q3[CERT_DEG_HALF + 1];
    build_1d_even_hermite_tm2(z_lo[0], z_hi[0], Q1);
    build_1d_even_hermite_tm2(z_lo[1], z_hi[1], Q2);
    build_1d_even_hermite_tm2(z_lo[2], z_hi[2], Q3);

    Tm3D P;
    P.c0 = P.c1 = P.c2 = P.c3 = P.c11 = P.c22 = P.c33 = P.c12 = P.c13 = P.c23 = Iv(0.0);
    P.rem = 0.0;

    for (int k1 = 0; k1 <= CERT_DEG_HALF; ++k1) {
        if (ft.k1_spans[k1].empty()) continue;
        Tm2D S2;
        S2.c0 = S2.c2 = S2.c3 = S2.c22 = S2.c23 = S2.c33 = Iv(0.0);
        S2.rem = 0.0;

        for (const PairSpan& sp : ft.k1_spans[k1]) {
            Iv s0(0.0), s1(0.0), s2(0.0);
            double srem = 0.0;
            for (int t = sp.begin; t < sp.end; ++t) {
                const Iv cf(ft.terms[t].c);
                const Tm1D& q3 = Q3[ft.terms[t].k3];
                s0 = iv_add(s0, iv_mul(cf, q3.c0));
                s1 = iv_add(s1, iv_mul(cf, q3.c1));
                s2 = iv_add(s2, iv_mul(cf, q3.c2));
                srem = add_up(srem, mul_up(iv_abs_hi(cf), q3.rem));
            }
            const double b0_a = iv_abs_hi(s0), b1_a = iv_abs_hi(s1), b2_a = iv_abs_hi(s2);
            const double B_bound = add_up(add_up(b0_a, b1_a), b2_a);
            const Tm1D& q2 = Q2[sp.k2];
            S2.c0  = iv_add(S2.c0,  iv_mul(q2.c0, s0));
            S2.c2  = iv_add(S2.c2,  iv_mul(q2.c1, s0));
            S2.c3  = iv_add(S2.c3,  iv_mul(q2.c0, s1));
            S2.c22 = iv_add(S2.c22, iv_mul(q2.c2, s0));
            S2.c23 = iv_add(S2.c23, iv_mul(q2.c1, s1));
            S2.c33 = iv_add(S2.c33, iv_mul(q2.c0, s2));

            const double a1_a = iv_abs_hi(q2.c1), a2_a = iv_abs_hi(q2.c2);
            const double deg34 = add_up(mul_up(a2_a, add_up(b1_a, b2_a)), mul_up(a1_a, b2_a));
            const double rcross = add_up(add_up(mul_up(q2.poly_abs, srem), mul_up(B_bound, q2.rem)),
                                         mul_up(q2.rem, srem));
            S2.rem = add_up(S2.rem, add_up(deg34, rcross));
        }

        const Tm1D& q1 = Q1[k1];
        P.c0  = iv_add(P.c0,  iv_mul(q1.c0, S2.c0));
        P.c1  = iv_add(P.c1,  iv_mul(q1.c1, S2.c0));
        P.c2  = iv_add(P.c2,  iv_mul(q1.c0, S2.c2));
        P.c3  = iv_add(P.c3,  iv_mul(q1.c0, S2.c3));
        P.c11 = iv_add(P.c11, iv_mul(q1.c2, S2.c0));
        P.c22 = iv_add(P.c22, iv_mul(q1.c0, S2.c22));
        P.c33 = iv_add(P.c33, iv_mul(q1.c0, S2.c33));
        P.c12 = iv_add(P.c12, iv_mul(q1.c1, S2.c2));
        P.c13 = iv_add(P.c13, iv_mul(q1.c1, S2.c3));
        P.c23 = iv_add(P.c23, iv_mul(q1.c0, S2.c23));

        const double a1_a = iv_abs_hi(q1.c1), a2_a = iv_abs_hi(q1.c2);
        const double b0_a = iv_abs_hi(S2.c0), b2_a = iv_abs_hi(S2.c2), b3_a = iv_abs_hi(S2.c3);
        const double b22_a = iv_abs_hi(S2.c22), b23_a = iv_abs_hi(S2.c23), b33_a = iv_abs_hi(S2.c33);
        const double b_deg2 = add_up(add_up(b22_a, b23_a), b33_a);
        const double b_deg12 = add_up(add_up(b2_a, b3_a), b_deg2);
        const double B_bound = add_up(b0_a, b_deg12);
        const double deg34 = add_up(mul_up(a1_a, b_deg2), mul_up(a2_a, b_deg12));
        const double rcross = add_up(add_up(mul_up(q1.poly_abs, S2.rem), mul_up(B_bound, q1.rem)),
                                     mul_up(q1.rem, S2.rem));
        P.rem = add_up(P.rem, add_up(deg34, rcross));
    }

    double ub = eval_tm3d_ub(P);
    if (h_lo_constraint > 0.0 && !(std::isfinite(ub) && ub < 0.0)) {
        Iv wa[3], wb[3];
        bool ok_tan = true;
        for (int i = 0; i < 3; ++i) {
            if (facet_w[i].hi == 0.0 && facet_w[i].lo == 0.0) {
                wa[i] = Iv(0.0); wb[i] = Iv(0.0); continue;
            }
            const double a = z_lo[i], b = z_hi[i];
            if (a < 0.0 || b < a || !std::isfinite(a) || !std::isfinite(b)) { ok_tan = false; break; }
            const double s0 = 0.5 * add_up(a, b);
            if (s0 <= 0.0) {
                if (b == 0.0) { wa[i] = Iv(0.0); wb[i] = Iv(0.0); continue; }
                ok_tan = false; break;
            }
            const double t_lo = mul_dn(a, a), t_hi = mul_up(b, b);
            const double t0 = 0.5 * add_up(t_lo, t_hi);
            const double dt = std::max(sub_up(t_hi, t0), sub_up(t0, t_lo));
            const Iv s0_sq(mul_dn(s0, s0), mul_up(s0, s0));
            const Iv two_s0(mul_dn(2.0, s0), mul_up(2.0, s0));
            if (two_s0.lo <= 0.0) { ok_tan = false; break; }
            Iv beta_i = iv_div_pos(iv_add(s0_sq, Iv(t0)), two_s0);
            Iv alpha_i = iv_div_pos(Iv(dt), two_s0);
            wb[i] = iv_mul(facet_w[i], beta_i);
            wa[i] = iv_mul(facet_w[i], alpha_i);
            if (!std::isfinite(wb[i].hi) || !std::isfinite(wa[i].hi)) ok_tan = false;
        }
        if (ok_tan) {
            double num_l = 0.0, den_l = 0.0;
            const Iv lin[3] = {P.c1, P.c2, P.c3};
            for (int i = 0; i < 3; ++i) {
                double al_m = 0.5 * (wa[i].lo + wa[i].hi);
                double ci_m = 0.5 * (lin[i].lo + lin[i].hi);
                num_l += -ci_m * al_m;
                den_l += al_m * al_m;
            }
            if (den_l > 0.0 && num_l > 0.0) {
                double lam = num_l / den_l;
                if (std::isfinite(lam) && lam > 0.0) {
                    Tm3D Pl = P;
                    Iv bsum = iv_add(iv_add(wb[0], wb[1]), wb[2]);
                    Iv slack = iv_sub(bsum, Iv(h_lo_constraint));
                    Iv lam_iv(lam);
                    Pl.c0 = iv_add(Pl.c0, iv_mul(lam_iv, slack));
                    Pl.c1 = iv_add(Pl.c1, iv_mul(lam_iv, wa[0]));
                    Pl.c2 = iv_add(Pl.c2, iv_mul(lam_iv, wa[1]));
                    Pl.c3 = iv_add(Pl.c3, iv_mul(lam_iv, wa[2]));
                    double ub_lag = eval_tm3d_ub(Pl);
                    if (std::isfinite(ub_lag) && ub_lag < ub) ub = ub_lag;
                }
            }
        }
    }
    return ub;
}

// ===========================================================================
// 3. Exact 1/120 I_h Weyl Chamber Single-Facet Chart & Hardware Validation
// ===========================================================================
struct Box {
    double l[3]; // (h, z1, z3)
    double u[3];
    int depth;
};

static bool box_to_ih_weyl_zbox(const Box& b, double z_lo[3], double z_hi[3]) {
    double h_lo = b.l[0], h_hi = b.u[0];
    double z1_lo = std::max(0.0, b.l[1]), z1_hi = b.u[1];
    double z3_lo = std::max(0.0, b.l[2]), z3_hi = b.u[2];
    if (z1_lo > z1_hi || z3_lo > z3_hi || h_lo > h_hi) return false;

    double z2_lo, z2_hi;
    if (CERT_BODY_ID == 4) {
        // Dodecahedron: h = phi*z2 + z3  =>  z2 = inv_phi * (h - z3)
        double diff_lo = sub_dn(h_lo, z3_hi);
        double diff_hi = sub_up(h_hi, z3_lo);
        if (diff_hi < 0.0) return false;
        z2_lo = (diff_lo > 0.0) ? mul_dn(CERT_INV_PHI.lo, diff_lo) : 0.0;
        z2_hi = mul_up(CERT_INV_PHI.hi, diff_hi);
    } else {
        // Icosahedron: h = z1 + phi^2*z2  =>  z2 = inv_phi2 * (h - z1)
        double diff_lo = sub_dn(h_lo, z1_hi);
        double diff_hi = sub_up(h_hi, z1_lo);
        if (diff_hi < 0.0) return false;
        z2_lo = (diff_lo > 0.0) ? mul_dn(CERT_INV_PHI2.lo, diff_lo) : 0.0;
        z2_hi = mul_up(CERT_INV_PHI2.hi, diff_hi);
    }

    // Enforce Weyl cone z2 >= phi^2 * z1 + phi * z3 and ||z|| <= R_tail:
    z2_hi = std::min(z2_hi, CERT_R_TAIL.hi);
    double w_lo = add_dn(mul_dn(CERT_PHI2.lo, z1_lo), mul_dn(CERT_PHI.lo, z3_lo));
    z2_lo = std::max(z2_lo, w_lo);
    if (z2_lo > z2_hi) return false;

    // Tighten z1_hi <= (z2_hi - phi*z3_lo)/phi^2, z3_hi <= (z2_hi - phi^2*z1_lo)/phi
    double z1_cap = div_up(sub_up(z2_hi, mul_dn(CERT_PHI.lo, z3_lo)), CERT_PHI2.lo);
    double z3_cap = div_up(sub_up(z2_hi, mul_dn(CERT_PHI2.lo, z1_lo)), CERT_PHI.lo);
    z1_hi = std::min(z1_hi, z1_cap);
    z3_hi = std::min(z3_hi, z3_cap);
    if (z1_lo > z1_hi || z3_lo > z3_hi) return false;

    // Second pass tighten z2 from active facet using tightened z1/z3!
    if (CERT_BODY_ID == 4) {
        double dlo = sub_dn(h_lo, z3_hi), dhi = sub_up(h_hi, z3_lo);
        if (dhi < 0.0) return false;
        if (dlo > 0.0) z2_lo = std::max(z2_lo, mul_dn(CERT_INV_PHI.lo, dlo));
        z2_hi = std::min(z2_hi, mul_up(CERT_INV_PHI.hi, dhi));
    } else {
        double dlo = sub_dn(h_lo, z1_hi), dhi = sub_up(h_hi, z1_lo);
        if (dhi < 0.0) return false;
        if (dlo > 0.0) z2_lo = std::max(z2_lo, mul_dn(CERT_INV_PHI2.lo, dlo));
        z2_hi = std::min(z2_hi, mul_up(CERT_INV_PHI2.hi, dhi));
    }
    if (z2_lo > z2_hi) return false;

    // Outer tail ball pruning: ||z||^2 <= R_tail^2
    double n2_lo = add_dn(add_dn(mul_dn(z1_lo, z1_lo), mul_dn(z2_lo, z2_lo)), mul_dn(z3_lo, z3_lo));
    if (n2_lo > CERT_R2_TAIL.hi) return false;

    z_lo[0] = z1_lo; z_hi[0] = z1_hi;
    z_lo[1] = z2_lo; z_hi[1] = z2_hi;
    z_lo[2] = z3_lo; z_hi[2] = z3_hi;
    return true;
}

static inline bool leaf_ub_accepts(double ub) {
    return std::isfinite(ub) && ub < 0.0;
}

static void validate_pos_iv(const CertIv& iv, const char* name) {
    if (!std::isfinite(iv.lo) || !std::isfinite(iv.hi) || !(iv.lo > 0.0) || iv.lo > iv.hi) {
        char buf[128];
        std::snprintf(buf, sizeof(buf), "Invalid positive geometry interval %s", name);
        fail_tm(buf);
    }
}

static void validate_all_q5_constants() {
    validate_pos_iv(CERT_R2_TAIL, "CERT_R2_TAIL");
    validate_pos_iv(CERT_R_TAIL, "CERT_R_TAIL");
    validate_pos_iv(CERT_SQRT5, "CERT_SQRT5");
    validate_pos_iv(CERT_PHI, "CERT_PHI");
    validate_pos_iv(CERT_PHI2, "CERT_PHI2");
    validate_pos_iv(CERT_INV_PHI, "CERT_INV_PHI");
    validate_pos_iv(CERT_INV_PHI2, "CERT_INV_PHI2");
    validate_pos_iv(CERT_N1_SQ, "CERT_N1_SQ");
    validate_pos_iv(CERT_N1, "CERT_N1");
    validate_pos_iv(CERT_N2_SQ, "CERT_N2_SQ");
    validate_pos_iv(CERT_N2, "CERT_N2");
    validate_pos_iv(CERT_H_FACET, "CERT_H_FACET");

    // Direct hardware verification of sqrt(5) and all Q(sqrt(5)) derived constants against exact integers!
    if (mul_up(CERT_SQRT5.lo, CERT_SQRT5.lo) > 5.0 || mul_dn(CERT_SQRT5.hi, CERT_SQRT5.hi) < 5.0)
        fail_tm("CERT_SQRT5 enclosure");
    // 2*phi - 1 = sqrt(5)
    double p_lo = sub_up(mul_up(2.0, CERT_PHI.lo), 1.0);
    double p_hi = sub_dn(mul_dn(2.0, CERT_PHI.hi), 1.0);
    if (!(p_lo > 0.0 && mul_up(p_lo, p_lo) <= 5.0 && p_hi > 0.0 && mul_dn(p_hi, p_hi) >= 5.0))
        fail_tm("CERT_PHI enclosure");
    // 2*phi2 - 3 = sqrt(5)
    double p2_lo = sub_up(mul_up(2.0, CERT_PHI2.lo), 3.0);
    double p2_hi = sub_dn(mul_dn(2.0, CERT_PHI2.hi), 3.0);
    if (!(p2_lo > 0.0 && mul_up(p2_lo, p2_lo) <= 5.0 && p2_hi > 0.0 && mul_dn(p2_hi, p2_hi) >= 5.0))
        fail_tm("CERT_PHI2 enclosure");
    // 2*inv_phi + 1 = sqrt(5)
    double ip_lo = add_up(mul_up(2.0, CERT_INV_PHI.lo), 1.0);
    double ip_hi = add_dn(mul_dn(2.0, CERT_INV_PHI.hi), 1.0);
    if (!(ip_lo > 0.0 && mul_up(ip_lo, ip_lo) <= 5.0 && ip_hi > 0.0 && mul_dn(ip_hi, ip_hi) >= 5.0))
        fail_tm("CERT_INV_PHI enclosure");
    // 3 - 2*inv_phi2 = sqrt(5)  (reversed monotonicity: inv_phi2.lo <= (3-sqrt5)/2 <=> 3-2*inv_phi2.lo >= sqrt5)
    double ip2_from_lo = sub_dn(3.0, mul_up(2.0, CERT_INV_PHI2.lo));
    double ip2_from_hi = sub_up(3.0, mul_dn(2.0, CERT_INV_PHI2.hi));
    if (!(ip2_from_lo > 0.0 && mul_dn(ip2_from_lo, ip2_from_lo) >= 5.0 &&
          ip2_from_hi > 0.0 && mul_up(ip2_from_hi, ip2_from_hi) <= 5.0))
        fail_tm("CERT_INV_PHI2 enclosure");
    // 2*N1_SQ - 5 = sqrt(5)
    double n1s_lo = sub_up(mul_up(2.0, CERT_N1_SQ.lo), 5.0);
    double n1s_hi = sub_dn(mul_dn(2.0, CERT_N1_SQ.hi), 5.0);
    if (!(n1s_lo > 0.0 && mul_up(n1s_lo, n1s_lo) <= 5.0 && n1s_hi > 0.0 && mul_dn(n1s_hi, n1s_hi) >= 5.0))
        fail_tm("CERT_N1_SQ enclosure");
    // 2*N2_SQ - 9 = 3*sqrt(5) => squared = 45
    double n2s_lo = sub_up(mul_up(2.0, CERT_N2_SQ.lo), 9.0);
    double n2s_hi = sub_dn(mul_dn(2.0, CERT_N2_SQ.hi), 9.0);
    if (!(n2s_lo > 0.0 && mul_up(n2s_lo, n2s_lo) <= 45.0 && n2s_hi > 0.0 && mul_dn(n2s_hi, n2s_hi) >= 45.0))
        fail_tm("CERT_N2_SQ enclosure");
    // Square root checks
    if (mul_up(CERT_R_TAIL.lo, CERT_R_TAIL.lo) > CERT_R2_TAIL.lo ||
        mul_dn(CERT_R_TAIL.hi, CERT_R_TAIL.hi) < CERT_R2_TAIL.hi)
        fail_tm("CERT_R_TAIL enclosure");
    if (mul_up(CERT_N1.lo, CERT_N1.lo) > CERT_N1_SQ.lo ||
        mul_dn(CERT_N1.hi, CERT_N1.hi) < CERT_N1_SQ.hi)
        fail_tm("CERT_N1 enclosure");
    if (mul_up(CERT_N2.lo, CERT_N2.lo) > CERT_N2_SQ.lo ||
        mul_dn(CERT_N2.hi, CERT_N2.hi) < CERT_N2_SQ.hi)
        fail_tm("CERT_N2 enclosure");

    // Exact integer validation of CERT_R2_TAIL against CERT_R2_TAIL_NUM / CERT_R2_TAIL_DEN
    if (CERT_S_NUM == 0 || CERT_S_DEN == 0 || CERT_R2_TAIL_NUM == 0 || CERT_R2_TAIL_DEN == 0)
        fail_tm("Zero rational geometry numerator/denominator");
    if (CERT_S_NUM >= (UINT64_C(1) << 18) || CERT_S_DEN >= (UINT64_C(1) << 18) ||
        CERT_R2_TAIL_NUM >= (UINT64_C(1) << 22) || CERT_R2_TAIL_DEN >= (UINT64_C(1) << 22))
        fail_tm("Geometry integer exceeds overflow-safe exact range");
    const double s_num_d = (double)CERT_S_NUM;
    const double s_den_d = (double)CERT_S_DEN;
    const double r2_num_d = (double)CERT_R2_TAIL_NUM;
    const double r2_den_d = (double)CERT_R2_TAIL_DEN;
    if (mul_up(CERT_R2_TAIL.lo, r2_den_d) > r2_num_d ||
        mul_dn(CERT_R2_TAIL.hi, r2_den_d) < r2_num_d)
        fail_tm("CERT_R2_TAIL rational enclosure");

    // Exact hardware validation of CERT_H_FACET directly against CERT_S_NUM, CERT_S_DEN, and 5 / 20!
    const double s2_d = (double)(CERT_S_NUM * CERT_S_NUM);
    if (CERT_BODY_ID == 4) {
        // (s_den * H - 3 * s_num)^2 = 5 * s_num^2
        double h_lo = sub_up(mul_up(s_den_d, CERT_H_FACET.lo), 3.0 * s_num_d);
        double h_hi = sub_dn(mul_dn(s_den_d, CERT_H_FACET.hi), 3.0 * s_num_d);
        if (!(h_lo > 0.0 && mul_up(h_lo, h_lo) <= 5.0 * s2_d &&
              h_hi > 0.0 && mul_dn(h_hi, h_hi) >= 5.0 * s2_d))
            fail_tm("CERT_H_FACET dodecahedron enclosure");
        // Exact integer R_tail^2 > R_poly^2 = 12 * s^2
        if (!((__uint128_t)CERT_R2_TAIL_NUM * CERT_S_DEN * CERT_S_DEN >
              (__uint128_t)12 * CERT_S_NUM * CERT_S_NUM * CERT_R2_TAIL_DEN))
            fail_tm("CERT_R2_TAIL <= R_poly^2 for dodecahedron");
    } else if (CERT_BODY_ID == 5) {
        // (s_den * H - 4 * s_num)^2 = 20 * s_num^2
        double h_lo = sub_up(mul_up(s_den_d, CERT_H_FACET.lo), 4.0 * s_num_d);
        double h_hi = sub_dn(mul_dn(s_den_d, CERT_H_FACET.hi), 4.0 * s_num_d);
        if (!(h_lo > 0.0 && mul_up(h_lo, h_lo) <= 20.0 * s2_d &&
              h_hi > 0.0 && mul_dn(h_hi, h_hi) >= 20.0 * s2_d))
            fail_tm("CERT_H_FACET icosahedron enclosure");
        // Exact integer R_tail^2 > R_poly^2 = (10 + 2*sqrt(5)) * s^2
        __uint128_t lhs_r = (__uint128_t)CERT_R2_TAIL_NUM * CERT_S_DEN * CERT_S_DEN;
        __uint128_t rhs_10 = (__uint128_t)10 * CERT_S_NUM * CERT_S_NUM * CERT_R2_TAIL_DEN;
        if (!(lhs_r > rhs_10))
            fail_tm("CERT_R2_TAIL <= 10*s^2 for icosahedron");
        __uint128_t diff = lhs_r - rhs_10;
        __uint128_t rhs_s2 = (__uint128_t)CERT_S_NUM * CERT_S_NUM * CERT_R2_TAIL_DEN;
        // Exact check diff^2 > 20 * rhs_s2^2 using double/128-bit safe check (small ints)
        if (!(diff * diff > (__uint128_t)20 * rhs_s2 * rhs_s2))
            fail_tm("CERT_R2_TAIL <= R_poly^2 for icosahedron");
    } else {
        fail_tm("Unknown CERT_BODY_ID");
    }
}

static std::vector<Box> build_root_charts(double facet_scale = 1.0) {
    if (!std::isfinite(facet_scale) || !(facet_scale > 0.0))
        fail_tm("Invalid facet_scale");
    validate_all_q5_constants();
    if (CERT_BODY_ID != 4 && CERT_BODY_ID != 5) fail_tm("Unknown I_h CERT_BODY_ID");

    const double h_lo = mul_dn(CERT_H_FACET.lo, facet_scale);
    const double h_hi = (CERT_BODY_ID == 4)
        ? mul_up(CERT_N1.hi, CERT_R_TAIL.hi)
        : mul_up(CERT_N2.hi, CERT_R_TAIL.hi);
    const double z1_max = div_up(CERT_R_TAIL.hi, CERT_N2.lo);
    const double z3_max = div_up(CERT_R_TAIL.hi, CERT_N1.lo);
    if (!(h_lo > 0.0 && h_lo <= h_hi && z1_max > 0.0 && z3_max > 0.0))
        fail_tm("Malformed I_h root chart bounds");

    std::vector<Box> roots;
    roots.push_back(Box{{h_lo, 0.0, 0.0}, {h_hi, z1_max, z3_max}, 0});
    return roots;
}

static const char* body_name_from_id(int id) {
    if (id == 4) return "dodecahedron";
    if (id == 5) return "icosahedron";
    return "unknown";
}

#ifndef TRANSLATIVE_LIB_MODE
struct WorkerStats {
    uint64_t leaves_eval = 0, leaves_geom = 0;
    int max_depth = 0;
    double worst_ub = -std::numeric_limits<double>::infinity();
    unsigned __int128 mass = 0;
    int failed = 0, fail_depth = 0;
    double fail_ub = 0.0, fail_z[3] = {0.0, 0.0, 0.0};
};

static std::string u128_to_hex(unsigned __int128 v) {
    uint64_t hi = (uint64_t)(v >> 64);
    uint64_t lo = (uint64_t)(v & UINT64_C(0xffffffffffffffff));
    char buf[40];
    std::snprintf(buf, sizeof(buf), "0x%016llx%016llx", (unsigned long long)hi, (unsigned long long)lo);
    return std::string(buf);
}

int main(int argc, char** argv) {
    int n_threads = 4;
    int max_depth_limit = 58;
    double facet_scale = 1.0;
    double coeff_shift = 0.0;
    std::string log_path;

    for (int i = 1; i < argc; ++i) {
        if (std::strcmp(argv[i], "--threads") == 0 && i + 1 < argc) n_threads = std::atoi(argv[++i]);
        else if (std::strcmp(argv[i], "--max-depth") == 0 && i + 1 < argc) max_depth_limit = std::atoi(argv[++i]);
        else if (std::strcmp(argv[i], "--facet-scale") == 0 && i + 1 < argc) facet_scale = std::atof(argv[++i]);
        else if (std::strcmp(argv[i], "--coeff-shift") == 0 && i + 1 < argc) coeff_shift = std::atof(argv[++i]);
        else if (std::strcmp(argv[i], "--log") == 0 && i + 1 < argc) log_path = argv[++i];
        else { std::fprintf(stderr, "Usage: %s [--threads N] [--max-depth D] [--log FILE] [--facet-scale S] [--coeff-shift C]\n", argv[0]); return 2; }
    }
    if (n_threads < 1 || n_threads > 64 || max_depth_limit < 4 || max_depth_limit > 62) return 2;

    start_tm();
    auto t0 = std::chrono::steady_clock::now();

    const std::string bin_sha = compute_self_sha256(argv[0]);
    const FactoredTable ft = build_factored_table(coeff_shift);
    const std::vector<Box> roots = build_root_charts(facet_scale);
    const Iv facet_w[3] = {
        (CERT_BODY_ID == 4) ? Iv(0.0) : Iv(1.0),
        (CERT_BODY_ID == 4) ? Iv(CERT_PHI) : Iv(CERT_PHI2),
        (CERT_BODY_ID == 4) ? Iv(1.0) : Iv(0.0)
    };

    const unsigned __int128 ROOT_UNIT = ((unsigned __int128)1) << 64;
    const unsigned __int128 expected_mass = ROOT_UNIT * (unsigned __int128)roots.size();

    const int pre_depth = std::min(9, max_depth_limit - 1);
    std::vector<Box> work_items;
    unsigned __int128 pre_mass = 0;
    uint64_t pre_geom = 0, pre_eval = 0;
    double pre_worst_ub = -std::numeric_limits<double>::infinity();
    int pre_max_depth = 0;

    {
        std::vector<Box> stk = roots;
        while (!stk.empty()) {
            Box b = stk.back(); stk.pop_back();
            double z_lo[3], z_hi[3];
            if (!box_to_ih_weyl_zbox(b, z_lo, z_hi)) {
                pre_geom++;
                if (b.depth > pre_max_depth) pre_max_depth = b.depth;
                pre_mass += (ROOT_UNIT >> b.depth); continue;
            }
            double ub = eval_zbox_upper_tm2(ft, z_lo, z_hi, b.l[0], facet_w);
            if (leaf_ub_accepts(ub)) {
                pre_eval++;
                if (ub > pre_worst_ub) pre_worst_ub = ub;
                if (b.depth > pre_max_depth) pre_max_depth = b.depth;
                pre_mass += (ROOT_UNIT >> b.depth);
                continue;
            }
            if (b.depth >= pre_depth) { work_items.push_back(b); continue; }
            int axis = 0;
            double w0 = sub_up(b.u[0], b.l[0]), w1 = sub_up(b.u[1], b.l[1]), w2 = sub_up(b.u[2], b.l[2]);
            if (w1 > w0) { axis = 1; w0 = w1; }
            if (w2 > w0) { axis = 2; }
            double mid = 0.5 * add_up(b.l[axis], b.u[axis]);
            if (!(mid > b.l[axis] && mid < b.u[axis])) return 2;
            Box b1 = b, b2 = b;
            b1.u[axis] = mid; b1.depth = b.depth + 1;
            b2.l[axis] = mid; b2.depth = b.depth + 1;
            stk.push_back(b1); stk.push_back(b2);
        }
    }

    std::atomic<size_t> next_item{0};
    std::atomic<int> abort_flag{0};
    std::vector<WorkerStats> stats(n_threads);

    auto worker_fn = [&](int tid) {
        start_tm();
        WorkerStats& st = stats[tid];
        std::vector<Box> stk;
        stk.reserve(256);
        while (!abort_flag.load(std::memory_order_relaxed)) {
            size_t idx = next_item.fetch_add(1, std::memory_order_relaxed);
            if (idx >= work_items.size()) break;
            stk.clear();
            stk.push_back(work_items[idx]);
            while (!stk.empty()) {
                if (abort_flag.load(std::memory_order_relaxed)) break;
                Box b = stk.back(); stk.pop_back();
                double z_lo[3], z_hi[3];
                if (!box_to_ih_weyl_zbox(b, z_lo, z_hi)) {
                    st.leaves_geom++;
                    if (b.depth > st.max_depth) st.max_depth = b.depth;
                    st.mass += (ROOT_UNIT >> b.depth); continue;
                }
                double ub = eval_zbox_upper_tm2(ft, z_lo, z_hi, b.l[0], facet_w);
                if (leaf_ub_accepts(ub)) {
                    st.leaves_eval++;
                    if (b.depth > st.max_depth) st.max_depth = b.depth;
                    if (ub > st.worst_ub) st.worst_ub = ub;
                    st.mass += (ROOT_UNIT >> b.depth);
                    continue;
                }
                if (b.depth >= max_depth_limit) {
                    st.failed = 1; st.fail_depth = b.depth; st.fail_ub = ub;
                    st.fail_z[0] = z_lo[0]; st.fail_z[1] = z_lo[1]; st.fail_z[2] = z_lo[2];
                    abort_flag.store(1, std::memory_order_relaxed);
                    break;
                }
                int axis = 0;
                double w0 = sub_up(b.u[0], b.l[0]), w1 = sub_up(b.u[1], b.l[1]), w2 = sub_up(b.u[2], b.l[2]);
                if (w1 > w0) { axis = 1; w0 = w1; }
                if (w2 > w0) { axis = 2; }
                double mid = 0.5 * add_up(b.l[axis], b.u[axis]);
                if (!(mid > b.l[axis] && mid < b.u[axis])) {
                    st.failed = 1; st.fail_depth = b.depth; st.fail_ub = ub;
                    st.fail_z[0] = z_lo[0]; st.fail_z[1] = z_lo[1]; st.fail_z[2] = z_lo[2];
                    abort_flag.store(1, std::memory_order_relaxed);
                    break;
                }
                Box b1 = b, b2 = b;
                b1.u[axis] = mid; b1.depth = b.depth + 1;
                b2.l[axis] = mid; b2.depth = b.depth + 1;
                stk.push_back(b1); stk.push_back(b2);
            }
        }
        finish_tm();
    };

    std::vector<std::thread> threads;
    threads.reserve(n_threads);
    for (int t = 0; t < n_threads; ++t) threads.emplace_back(worker_fn, t);
    for (auto& th : threads) th.join();

    finish_tm();
    double wall_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();

    uint64_t total_eval = pre_eval, total_geom = pre_geom;
    int max_depth = pre_max_depth;
    double worst_ub = pre_worst_ub;
    unsigned __int128 total_mass = pre_mass;
    int any_fail = 0;
    WorkerStats fail_info;
    for (const auto& st : stats) {
        total_eval += st.leaves_eval;
        total_geom += st.leaves_geom;
        if (st.max_depth > max_depth) max_depth = st.max_depth;
        if (st.worst_ub > worst_ub) worst_ub = st.worst_ub;
        total_mass += st.mass;
        if (st.failed && !any_fail) { any_fail = 1; fail_info = st; }
    }
    int tree_ok = (!any_fail && total_mass == expected_mass) ? 1 : 0;
    int pass = (!any_fail && tree_ok == 1 && std::isfinite(worst_ub) && worst_ub < 0.0) ? 1 : 0;

    char summary[2048];
    const bool perturbed = (facet_scale != 1.0 || coeff_shift != 0.0);
    if (pass) {
        std::snprintf(summary, sizeof(summary),
            "%s body=%s body_id=%d deg=%d n_terms=%d charts=%zu threads=%d "
            "leaves_eval=%llu leaves_geom=%llu max_depth=%d worst_ub=%.9e worst_ub_hex=%a "
            "tree_ok=%d mass=%s expected=%s wall_s=%.4f "
            "gradual_underflow_ok=1 facet_scale=%.17g coeff_shift=%.17g "
            "bin_sha256=%s hdr_sha256=%s src_sha256=%s\n",
            perturbed ? "DIAGNOSTIC" : "PASS",
            body_name_from_id(CERT_BODY_ID), CERT_BODY_ID, 2 * CERT_DEG_HALF, CERT_N_TERMS,
            roots.size(), n_threads,
            (unsigned long long)total_eval, (unsigned long long)total_geom,
            max_depth, worst_ub, worst_ub, tree_ok,
            u128_to_hex(total_mass).c_str(), u128_to_hex(expected_mass).c_str(),
            wall_s, facet_scale, coeff_shift,
            bin_sha.c_str(), CERT_HDR_SHA256, CERT_SRC_SHA256);
    } else {
        std::snprintf(summary, sizeof(summary),
            "FAIL body=%s body_id=%d depth=%d ub=%.9e z=[%.9f,%.9f,%.9f] "
            "leaves_eval=%llu leaves_geom=%llu tree_ok=%d wall_s=%.4f "
            "facet_scale=%.17g coeff_shift=%.17g\n",
            body_name_from_id(CERT_BODY_ID), CERT_BODY_ID,
            fail_info.fail_depth, fail_info.fail_ub,
            fail_info.fail_z[0], fail_info.fail_z[1], fail_info.fail_z[2],
            (unsigned long long)total_eval, (unsigned long long)total_geom,
            tree_ok, wall_s, facet_scale, coeff_shift);
    }
    if (std::fputs(summary, stdout) == EOF || std::fflush(stdout) != 0) return 2;
    if (!log_path.empty()) {
        std::FILE* fp = std::fopen(log_path.c_str(), "w");
        if (!fp) return 2;
        int werr = (std::fputs(summary, fp) == EOF);
        int cerr = (std::fclose(fp) != 0);
        if (werr || cerr) return 2;
    }
    return pass ? 0 : 2;
}
#endif
