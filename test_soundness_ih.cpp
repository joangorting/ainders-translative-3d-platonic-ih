/*
 * External #include Soundness Harness for certify_ih_3d.cpp (D1 v2 Exact Q(sqrt(5)) I_h).
 * Directly includes the exact production source under -DTRANSLATIVE_LIB_MODE and verifies:
 *   1. gradual_underflow_ok() passes under FE_UPWARD and rejects FE_TONEAREST,
 *      plus explicit NaN / Inf / -0.0 / +0.0 rejection on the leaf acceptance predicate.
 *   2. validate_all_q5_constants() passes hardware checks directly against exact integers.
 *   3. bound_1d_quad_on_unit() bounds max_{u in [-1,1]} (c1*u + c2*u^2) across all regimes.
 *   4. eval_zbox_upper_tm2() (both plain and weighted tangent-Lagrange) strictly upper-bounds
 *      independent binary64 evaluation across 400 random boxes (25,600 sample points).
 *   5. build_root_charts() + box_to_ih_weyl_zbox() covers 100% of deterministic boundary cases
 *      (vertex, edge midpoint, face center, Weyl-wall, and outer-sphere points) plus 10,000 random
 *      samples in the 1/120 I_h Weyl chamber exterior Omega (on both root and depth-4 partitions).
 */
#define TRANSLATIVE_LIB_MODE
#include "certify_ih_3d.cpp"
#include <array>
#include <random>

static double eval_point_binary64_ref(const FactoredTable& ft, double z1, double z2, double z3) {
    auto eval1d = [](double z, double q[CERT_DEG_HALF + 1]) {
        double t = z * z;
        q[0] = 1.0;
        if (CERT_DEG_HALF >= 1) q[1] = CERT_REC_ALPHA[0] * t - CERT_REC_BETA[0];
        for (int k = 1; k < CERT_DEG_HALF; ++k)
            q[k + 1] = (CERT_REC_ALPHA[k] * t - CERT_REC_BETA[k]) * q[k] - CERT_REC_GAMMA[k] * q[k - 1];
    };
    double q1[CERT_DEG_HALF + 1], q2[CERT_DEG_HALF + 1], q3[CERT_DEG_HALF + 1];
    eval1d(z1, q1); eval1d(z2, q2); eval1d(z3, q3);
    double tot = 0.0;
    for (const auto& tm : ft.terms) {
        double cm = 0.5 * (tm.c.lo + tm.c.hi);
        tot += cm * q1[tm.k1] * q2[tm.k2] * q3[tm.k3];
    }
    return tot;
}

int main() {
    if (std::fesetround(FE_TONEAREST) != 0) fail_tm("set FE_TONEAREST");
    if (gradual_underflow_ok()) fail_tm("gradual_underflow_ok accepted FE_TONEAREST!");

    start_tm();
    if (!gradual_underflow_ok()) fail_tm("gradual_underflow_ok failed under FE_UPWARD!");
    validate_all_q5_constants();

    {
        volatile double qnan = std::numeric_limits<double>::quiet_NaN();
        volatile double ninf = -std::numeric_limits<double>::infinity();
        volatile double pinf = std::numeric_limits<double>::infinity();
        volatile double mzero = -0.0;
        if (leaf_ub_accepts(qnan) || leaf_ub_accepts(ninf) || leaf_ub_accepts(pinf) ||
            leaf_ub_accepts(mzero) || leaf_ub_accepts(0.0))
            return 1;
        if (!leaf_ub_accepts(-1e-300)) return 1;
    }

    // bound_1d_quad_on_unit exhaustive regime test
    {
        const double lins[7] = {-5.0, -1.2, -0.1, 0.0, 0.1, 1.2, 5.0};
        const double quads[7] = {-3.0, -1.0, -0.25, 0.0, 0.25, 1.0, 3.0};
        for (double l : lins) {
            for (double q : quads) {
                Iv li(l - 0.05, l + 0.05), qi(q - 0.05, q + 0.05);
                double ub = bound_1d_quad_on_unit(li, qi);
                if (!std::isfinite(ub)) return 1;
                for (int k = -100; k <= 100; ++k) {
                    double u = 0.01 * k;
                    double v1 = li.lo * u + qi.hi * u * u;
                    double v2 = li.hi * u + qi.hi * u * u;
                    if (!std::isfinite(v1) || !std::isfinite(v2) || v1 > ub + 1e-13 || v2 > ub + 1e-13)
                        return 1;
                }
            }
        }
    }

    const FactoredTable ft = build_factored_table(0.0);
    const Iv facet_w[3] = {
        (CERT_BODY_ID == 4) ? Iv(0.0) : Iv(1.0),
        (CERT_BODY_ID == 4) ? Iv(CERT_PHI) : Iv(CERT_PHI2),
        (CERT_BODY_ID == 4) ? Iv(1.0) : Iv(0.0)
    };
    const double phi = 0.5 * (CERT_PHI.lo + CERT_PHI.hi);
    const double phi2 = 0.5 * (CERT_PHI2.lo + CERT_PHI2.hi);
    const double inv_phi = 0.5 * (CERT_INV_PHI.lo + CERT_INV_PHI.hi);

    // 3. eval_zbox_upper_tm2 soundness across 400 random boxes (25,600 sample points)
    std::mt19937_64 rng(20261222ULL + (uint64_t)CERT_BODY_ID);
    std::uniform_real_distribution<double> U01(0.0, 1.0);
    // Chamber corner rays: v5 = (0, phi, 1), v3 = (1/phi, phi, 0), v2 = (0, 1, 0)
    const double v5[3] = {0.0, phi, 1.0};
    const double v3[3] = {inv_phi, phi, 0.0};
    const double v2[3] = {0.0, 1.0, 0.0};

    int n_checked_pts = 0;
    for (int trial = 0; trial < 400; ++trial) {
        double a = U01(rng), b = U01(rng), c = U01(rng);
        double dvec[3] = {
            a * v5[0] + b * v3[0] + c * v2[0],
            a * v5[1] + b * v3[1] + c * v2[1],
            a * v5[2] + b * v3[2] + c * v2[2]
        };
        double nrm = std::sqrt(dvec[0]*dvec[0] + dvec[1]*dvec[1] + dvec[2]*dvec[2]);
        for (int i = 0; i < 3; ++i) dvec[i] /= nrm;
        double r = 0.4 + U01(rng) * (CERT_R_TAIL.lo - 0.45);
        double zc[3] = {r * dvec[0], r * dvec[1], r * dvec[2]};
        double hw = (trial % 2 == 0) ? 0.012 : 0.002;
        double z_lo[3] = {std::max(0.0, zc[0] - hw), std::max(0.0, zc[1] - hw), std::max(0.0, zc[2] - hw)};
        double z_hi[3] = {zc[0] + hw, zc[1] + hw, zc[2] + hw};

        double ub_plain = eval_zbox_upper_tm2(ft, z_lo, z_hi, 0.0, facet_w);
        double h_lo_t = (CERT_BODY_ID == 4) ? (phi * zc[1] + zc[2]) : (zc[0] + phi2 * zc[1]);
        double ub_lag = eval_zbox_upper_tm2(ft, z_lo, z_hi, h_lo_t, facet_w);
        if (!std::isfinite(ub_plain) || !std::isfinite(ub_lag)) return 1;

        for (int s = 0; s < 64; ++s) {
            double p0 = z_lo[0] + U01(rng) * (z_hi[0] - z_lo[0]);
            double p1 = z_lo[1] + U01(rng) * (z_hi[1] - z_lo[1]);
            double p2 = z_lo[2] + U01(rng) * (z_hi[2] - z_lo[2]);
            double ref_val = eval_point_binary64_ref(ft, p0, p1, p2);
            if (!std::isfinite(ref_val)) return 1;
            double tol = 1e-11 * (1.0 + std::fabs(ref_val));
            if (ref_val > ub_plain + tol) {
                std::fprintf(stderr, "TM2 plain FAIL: ref=%.12e > ub=%.12e\n", ref_val, ub_plain);
                return 1;
            }
            double h_pt = (CERT_BODY_ID == 4) ? (phi * p1 + p2) : (p0 + phi2 * p1);
            if (h_pt >= h_lo_t + 1e-12 && ref_val > ub_lag + tol) {
                std::fprintf(stderr, "TM2 lag FAIL: ref=%.12e > ub_lag=%.12e\n", ref_val, ub_lag);
                return 1;
            }
            n_checked_pts++;
        }
    }

    // 4. Deterministic boundary / corner / wall / outer-sphere coverage + 10,000 random samples in Omega
    //    Tested BOTH on root chart AND on depth-4 subdivided partition (16 sub-boxes)!
    const std::vector<Box> roots = build_root_charts(1.0);
    std::vector<Box> sub_boxes = roots;
    for (int lvl = 0; lvl < 4; ++lvl) {
        std::vector<Box> nxt;
        for (const Box& b : sub_boxes) {
            int axis = lvl % 3;
            double mid = 0.5 * add_up(b.l[axis], b.u[axis]);
            Box b1 = b, b2 = b;
            b1.u[axis] = mid; b1.depth = b.depth + 1;
            b2.l[axis] = mid; b2.depth = b.depth + 1;
            nxt.push_back(b1); nxt.push_back(b2);
        }
        sub_boxes.swap(nxt);
    }
    auto check_point_in_partition = [&](const std::vector<Box>& part, const double z[3], const char* label) -> bool {
        double h_val = (CERT_BODY_ID == 4) ? (phi * z[1] + z[2]) : (z[0] + phi2 * z[1]);
        for (const Box& rb : part) {
            if (h_val >= rb.l[0] - 1e-13 && h_val <= rb.u[0] + 1e-13 &&
                z[0] >= rb.l[1] - 1e-13 && z[0] <= rb.u[1] + 1e-13 &&
                z[2] >= rb.l[2] - 1e-13 && z[2] <= rb.u[2] + 1e-13) {
                double zl[3], zh[3];
                if (!box_to_ih_weyl_zbox(rb, zl, zh)) {
                    std::fprintf(stderr, "COVERAGE FAIL: valid point (%s) pruned!\n", label);
                    return false;
                }
                if (z[0] >= zl[0] - 1e-12 && z[0] <= zh[0] + 1e-12 &&
                    z[1] >= zl[1] - 1e-12 && z[1] <= zh[1] + 1e-12 &&
                    z[2] >= zl[2] - 1e-12 && z[2] <= zh[2] + 1e-12)
                    return true;
            }
        }
        std::fprintf(stderr, "COVERAGE GAP (%s) at z=[%.12f,%.12f,%.12f] h=%.12f\n", label, z[0], z[1], z[2], h_val);
        return false;
    };
    auto check_point_covered = [&](const double z[3], const char* label) -> bool {
        return check_point_in_partition(roots, z, label) && check_point_in_partition(sub_boxes, z, label);
    };

    auto ray_facet_pt = [&](const double v[3], double rad_frac) {
        double nrm = std::sqrt(v[0]*v[0] + v[1]*v[1] + v[2]*v[2]);
        double u[3] = {v[0]/nrm, v[1]/nrm, v[2]/nrm};
        double h_u = (CERT_BODY_ID == 4) ? (phi * u[1] + u[2]) : (u[0] + phi2 * u[1]);
        double r_min = CERT_H_FACET.hi / h_u;
        double r_max = CERT_R_TAIL.lo;
        double r = r_min + rad_frac * (r_max - r_min);
        return std::array<double, 3>{r * u[0], r * u[1], r * u[2]};
    };

    const double v53[3] = {v5[0]+v3[0], v5[1]+v3[1], v5[2]+v3[2]};
    const double v52[3] = {v5[0]+v2[0], v5[1]+v2[1], v5[2]+v2[2]};
    const double v32[3] = {v3[0]+v2[0], v3[1]+v2[1], v3[2]+v2[2]};
    const double vmid[3] = {v5[0]+v3[0]+v2[0], v5[1]+v3[1]+v2[1], v5[2]+v3[2]+v2[2]};
    const std::pair<const char*, const double*> rays[7] = {
        {"v5", v5}, {"v3", v3}, {"v2", v2}, {"v53", v53}, {"v52", v52}, {"v32", v32}, {"vmid", vmid}
    };
    int n_det = 0;
    for (const auto& [nm, rv] : rays) {
        for (double rf : {0.0, 0.5, 1.0}) {
            auto pt = ray_facet_pt(rv, rf);
            if (!check_point_covered(pt.data(), nm)) return 1;
            n_det++;
        }
    }

    int n_cov = 0;
    for (int trial = 0; trial < 10000; ++trial) {
        double a = U01(rng), b = U01(rng), c = U01(rng);
        double v[3] = {a*v5[0]+b*v3[0]+c*v2[0], a*v5[1]+b*v3[1]+c*v2[1], a*v5[2]+b*v3[2]+c*v2[2]};
        double rf = (trial % 4 == 0) ? 0.0 : U01(rng);
        auto pt = ray_facet_pt(v, rf);
        if (!check_point_covered(pt.data(), "random_omega")) return 1;
        n_cov++;
    }

    finish_tm();
    std::printf("[IH SOUNDNESS HARNESS PASS] body=%s gradual_guard=OK nan_guard=OK q5_consts=OK quad1d=OK tm2_pts=%d det_boundary=%d coverage_pts=%d\n",
                body_name_from_id(CERT_BODY_ID), n_checked_pts, n_det, n_cov);
    return 0;
}
