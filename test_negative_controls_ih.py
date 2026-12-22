#!/usr/bin/env python3
"""
Adversarial Negative-Control & Mutation Test Suite for Exact Q(sqrt(5)) 3D Translative I_h Polytopes (D1 v2).
Tests 48 targeted adversarial mutations on arm64 (47 on x86_64) across the verification pipeline:
  [NC1-3]    Inward polytope facet perturbation (--facet-scale 0.996) on both bodies & upward shift -> FAIL (rc=2)
  [NC4a-c]   Corrupted PSD diagonal entry in JSON (float Cholesky pre-check) + direct exact_q_ldlt & exact_q_shifted_chol_gershgorin
  [NC5-7e]   Corrupted Tail-SOS, singular T_q_harm, corrupted header term, Fourier, even-Hermite, release-pin, and Gate 8 ceiling gates
  [NC8a-k]   Header canonical ASCII grammar injections, octal index, & corrupted Q(sqrt(5)) constants
             (CERT_SQRT5, CERT_PHI, CERT_INV_PHI2, CERT_R_TAIL, inflated CERT_H_FACET, jointly shrunk CERT_R2_TAIL+CERT_R_TAIL)
  [NC9a-b]   Compiled hostile FMA binaries: std::fma (all archs) + AArch64 fcmla.2d -> audit_fma.py rejects
  [NC10a-h]  Corrupted & DIAGNOSTIC (--coeff-shift -100) logs (hdr_sha256, tree_ok=0, facet_scale, gradual_underflow, coeff_shift, leaf count, worst_ub_hex, DIAGNOSTIC tag)
  [NC11-13]  verify_all_ih.py --logdir NONE (rc=2), Python -O mode, and duplicate JSON key injection
  [NC14a-d]  Direct Gate 8 (Machin pi32_lo_Q, sqrt(5) bracket, exact volume) & Gate 5 (cyclic invariance) controls
"""
import copy
import json
import os
import platform
import subprocess
import sys
import tempfile

if not __debug__:
    raise SystemExit("NEGATIVE CONTROLS FAIL: run without -O / -OO")

base = os.path.dirname(os.path.abspath(__file__))
cxx = os.environ.get("CXX", "c++")
deg_half = int(os.environ.get("DEG_HALF", "17"))
py = sys.executable
passed = 0


def expect_fail(label, cmd, expected_rc=None, expect_substr=None):
    global passed
    r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    combined = (r.stdout or "") + "\n" + (r.stderr or "")
    if r.returncode == 0:
        raise SystemExit(f"NEGATIVE CONTROL FAILED (erroneously passed!): {label}\n{combined}")
    if expected_rc is not None and r.returncode != expected_rc:
        raise SystemExit(f"NEGATIVE CONTROL WRONG EXIT CODE ({r.returncode} != {expected_rc}): {label}\n{combined}")
    if expect_substr is not None and expect_substr.lower() not in combined.lower():
        raise SystemExit(
            f"NEGATIVE CONTROL WRONG DIAGNOSTIC for {label}:\n"
            f"  expected substring: {expect_substr!r}\n"
            f"  got output:\n{combined}"
        )
    passed += 1
    print(f"  [IH NC PASS #{passed:02d}] {label} -> rejected (rc={r.returncode})", flush=True)


def main():
    cxx_flags = ["-O3", "-std=c++17", "-Wall", "-Wextra", "-Werror", "-frounding-math", "-ffp-contract=off", "-pthread", f"-I{base}"]

    with tempfile.TemporaryDirectory(prefix="translative_ih_nc_") as td:
        # NC1-NC3: Compiled certifiers with inward facet perturbation & upward coeff shift
        for body, bid in (("dodecahedron", 4), ("icosahedron", 5)):
            bin_p = os.path.join(td, f"cert_{body}")
            subprocess.run([
                cxx, *cxx_flags,
                f'-DCERT_HEADER="certs/cert_{body}_ih_d{deg_half}.h"',
                os.path.join(base, "certify_ih_3d.cpp"),
                "-o", bin_p, "-lm",
            ], check=True)
            expect_fail(f"NC({body}): inward facet perturbation (--facet-scale 0.996)",
                        [bin_p, "--threads", "4", "--facet-scale", "0.996"],
                        expected_rc=2, expect_substr=f"FAIL body={body} body_id={bid} depth=58")
            if body == "dodecahedron":
                expect_fail("NC3: upward polynomial shift (--coeff-shift 1.0) on dodecahedron",
                            [bin_p, "--threads", "4", "--coeff-shift", "1.0"],
                            expected_rc=2, expect_substr="FAIL body=dodecahedron body_id=4 depth=58")

        orig_json = os.path.join(base, "certs", f"cert_dodecahedron_ih_d{deg_half}.json")
        orig_hdr = os.path.join(base, "certs", f"cert_dodecahedron_ih_d{deg_half}.h")
        cert = json.load(open(orig_json, encoding="utf-8"))

        # NC4a: Corrupted PSD diagonal entry in JSON (caught by float Cholesky pre-check)
        c_psd = copy.deepcopy(cert)
        c_psd["W_int"]["Ag"][0][0] = -abs(c_psd["W_int"]["Ag"][0][0]) - 1
        p_psd = os.path.join(td, "bad_dodecahedron_psd.json")
        json.dump(c_psd, open(p_psd, "w", encoding="utf-8"))
        expect_fail("NC4a: corrupted PSD diagonal entry in JSON (float Cholesky pre-check)",
                    [py, "-I", os.path.join(base, "verify_exact_ih.py"), p_psd, orig_hdr],
                    expect_substr="Cholesky failed")

        # NC4b-c: Direct unit controls on exact_q_ldlt and exact_q_shifted_chol_gershgorin
        expect_fail("NC4b: exact_q_ldlt rejects singular/indefinite exact-Q matrix directly",
                    [py, "-I", "-c",
                     f"import sys; sys.path.insert(0, {base!r}); from fractions import Fraction as F; "
                     "import verify_exact_ih as v; v.exact_q_ldlt([[F(1), F(2)], [F(2), F(1)]], 'unit_indef')"],
                    expect_substr="Non-positive LDL^T pivot")
        expect_fail("NC4c: exact_q_shifted_chol_gershgorin rejects tiny-eigenvalue non-DD remainder directly",
                    [py, "-I", "-c",
                     f"import sys; sys.path.insert(0, {base!r}); from fractions import Fraction as F; "
                     "import verify_exact_ih as v; "
                     "eps = F(1, 10**12); v.exact_q_shifted_chol_gershgorin([[F(1), F(1)-eps], [F(1)-eps, F(1)]], 'unit_gersh')"],
                    expect_substr="Shifted Cholesky + Gershgorin fail")

        # NC5: Corrupted Tail-SOS identity (perturb S1_int slightly)
        c_sos = copy.deepcopy(cert)
        c_sos["S1_int"]["Ag"][0][0] += 10**15
        p_sos = os.path.join(td, "bad_dodecahedron_sos.json")
        json.dump(c_sos, open(p_sos, "w", encoding="utf-8"))
        expect_fail("NC5: corrupted Tail-SOS residual in JSON",
                    [py, "-I", os.path.join(base, "verify_exact_ih.py"), p_sos, orig_hdr],
                    expect_substr="Tail-SOS residual violates")

        # NC6: Singular T_q_harm
        c_tq = copy.deepcopy(cert)
        c_tq["T_q_harm"]["0:A"] = [["0"]]
        p_tq = os.path.join(td, "bad_dodecahedron_tq.json")
        json.dump(c_tq, open(p_tq, "w", encoding="utf-8"))
        expect_fail("NC6: singular T_q_harm matrix in JSON",
                    [py, "-I", os.path.join(base, "verify_exact_ih.py"), p_tq, orig_hdr],
                    expect_substr="Singular T_q_harm")

        # NC7: Corrupted header term interval
        hdr_txt = open(orig_hdr, encoding="ascii").read()
        hdr_lines = hdr_txt.splitlines()
        bad_coeff_lines = list(hdr_lines)
        bad_coeff_lines[28] = "  {0, 0, 0, {999.0, 1000.0}},"
        p_bad_coeff = os.path.join(td, "bad_dodecahedron_coeff.h")
        open(p_bad_coeff, "w", encoding="ascii").write("\n".join(bad_coeff_lines) + "\n")
        expect_fail("NC7: corrupted header coefficient interval missing exact Q(sqrt(5))",
                    [py, "-I", os.path.join(base, "verify_exact_ih.py"), orig_json, p_bad_coeff],
                    expect_substr="Outward enclosure fail")

        # NC7b-d: Additional exact-verifier JSON gates (Fourier mismatch, even-Hermite round-trip, density ceiling)
        c_ft = copy.deepcopy(cert)
        c_ft["p_even_mon_Q5"]["0,0,0"] = ["999", "0"]
        p_ft = os.path.join(td, "bad_dodecahedron_ft.json")
        json.dump(c_ft, open(p_ft, "w", encoding="utf-8"))
        expect_fail("NC7b: corrupted p_even_mon_Q5 rejected by Fourier reconstruction gate",
                    [py, "-I", os.path.join(base, "verify_exact_ih.py"), p_ft, orig_hdr],
                    expect_substr="Fourier reconstruction does not match")

        c_eh = copy.deepcopy(cert)
        c_eh["c_even_herm_Q5"]["0,0,0"] = ["999", "0"]
        p_eh = os.path.join(td, "bad_dodecahedron_eh.json")
        json.dump(c_eh, open(p_eh, "w", encoding="utf-8"))
        # Regenerate matching header for c_eh so Gate 1 passes and Gate 7 is specifically tested!
        h_eh = os.path.join(td, "bad_dodecahedron_eh.h")
        subprocess.run([py, "-I", os.path.join(base, "gen_ih_headers.py"), p_eh, h_eh], check=True, stdout=subprocess.DEVNULL)
        expect_fail("NC7c: corrupted c_even_herm_Q5 rejected by even-Hermite round-trip gate",
                    [py, "-I", os.path.join(base, "verify_exact_ih.py"), p_eh, h_eh],
                    expect_substr="Even-Hermite round-trip mismatch")

        c_ceil = copy.deepcopy(cert)
        c_ceil["bound_ceil_9"] = "0.900000000"
        p_ceil = os.path.join(td, "bad_dodecahedron_ceil.json")
        json.dump(c_ceil, open(p_ceil, "w", encoding="utf-8"))
        expect_fail("NC7d: lowered bound_ceil_9 rejected by release-pin gate",
                    [py, "-I", os.path.join(base, "verify_exact_ih.py"), p_ceil, orig_hdr],
                    expect_substr="Release pin mismatch")

        expect_fail("NC7e: lowered bound_ceil_9 rejected directly by Gate 8 verify_density_ceiling_q5",
                    [py, "-I", "-c",
                     f"import sys, json; sys.path.insert(0, {base!r}); import verify_exact_ih as v; "
                     f"c = json.load(open({orig_json!r})); pi32, s5l, s5h = v.verify_machin_and_sqrt5(c); "
                     "vol, _ = v.verify_exact_volume_and_radii_q5(c['body'], c['geom']); "
                     "v.verify_density_ceiling_q5(vol, v.parse_q5(c['f0_Q5']), v.F(c['g0_Q']), s5l, s5h, pi32, c['bound_hi_Q'], '0.900000000')"],
                    expect_substr="bound_ceil_9 mismatch")

        # NC8a-e: Header grammar & octal index injections
        p_inj_c = os.path.join(td, "inj_dodecahedron_comment.h")
        open(p_inj_c, "w", encoding="ascii").write("/* injected */\n" + hdr_txt)
        expect_fail("NC8a: injected /* block comment in header",
                    [py, "-I", os.path.join(base, "verify_exact_ih.py"), orig_json, p_inj_c],
                    expect_substr="Forbidden C block comment")

        p_inj_m = os.path.join(td, "inj_dodecahedron_macro.h")
        open(p_inj_m, "w", encoding="ascii").write("#define EVIL 1\n" + hdr_txt)
        expect_fail("NC8b: prepended #define macro in header",
                    [py, "-I", os.path.join(base, "verify_exact_ih.py"), orig_json, p_inj_m],
                    expect_substr="Unexpected header line count")

        same_len_lines = list(hdr_lines)
        same_len_lines[0] = "#define EVIL 1"
        p_inj_same = os.path.join(td, "inj_dodecahedron_same.h")
        open(p_inj_same, "w", encoding="ascii").write("\n".join(same_len_lines) + "\n")
        expect_fail("NC8c: same-line-count #define substitution in header",
                    [py, "-I", os.path.join(base, "verify_exact_ih.py"), orig_json, p_inj_same],
                    expect_substr="Header line 1 mismatch")

        p_inj_v = os.path.join(td, "inj_dodecahedron_vtab.h")
        open(p_inj_v, "wb").write(hdr_txt.replace("struct", "struct\x0b", 1).encode("ascii"))
        expect_fail("NC8d: injected vertical tab (\\v) in header",
                    [py, "-I", os.path.join(base, "verify_exact_ih.py"), orig_json, p_inj_v],
                    expect_substr="non-printable ASCII")

        oct_txt = hdr_txt.replace("  {0, 0, 10, ", "  {0, 0, 010, ", 1)
        assert oct_txt != hdr_txt
        p_oct = os.path.join(td, "oct_dodecahedron_010.h")
        open(p_oct, "w", encoding="ascii").write(oct_txt)
        expect_fail("NC8e: octal term index 010 in header",
                    [py, "-I", os.path.join(base, "verify_exact_ih.py"), orig_json, p_oct],
                    expect_substr="canonical decimal grammar")

        # NC8f-k: Corrupted Q(sqrt(5)) geometry intervals (including CERT_H_FACET and joint CERT_R2_TAIL+CERT_R_TAIL!)
        for tag, key, bad_decl, py_diag, cpp_diag in [
            ("NC8f: negative CERT_SQRT5.lo", "static constexpr CertIv CERT_SQRT5 = ",
             "static constexpr CertIv CERT_SQRT5 = {-1.0, 2.23606797749979};",
             "strictly positive ordered endpoints", "Invalid positive geometry interval CERT_SQRT5"),
            ("NC8g: invalid singleton CERT_PHI", "static constexpr CertIv CERT_PHI = ",
             "static constexpr CertIv CERT_PHI = {1.618033988749895, 1.618033988749895};",
             "Outward enclosure fail", "CERT_PHI enclosure"),
            ("NC8h: invalid singleton CERT_INV_PHI2", "static constexpr CertIv CERT_INV_PHI2 = ",
             "static constexpr CertIv CERT_INV_PHI2 = {0.3819660112501051, 0.3819660112501051};",
             "Outward enclosure fail", "CERT_INV_PHI2 enclosure"),
            ("NC8i: shrunk singleton CERT_R_TAIL", "static constexpr CertIv CERT_R_TAIL = ",
             "static constexpr CertIv CERT_R_TAIL = {1.0, 1.0};",
             "Outward sqrt enclosure fail", "CERT_R_TAIL enclosure"),
            ("NC8j: inflated CERT_H_FACET", "static constexpr CertIv CERT_H_FACET = ",
             "static constexpr CertIv CERT_H_FACET = {4.1, 4.2};",
             "Outward enclosure fail", "CERT_H_FACET dodecahedron enclosure"),
        ]:
            slug = tag.split(":")[0]
            mut_h = os.path.join(td, f"{slug}_dodecahedron.h")
            mut_lines = [bad_decl if ln.startswith(key) else ln for ln in hdr_lines]
            open(mut_h, "w", encoding="ascii").write("\n".join(mut_lines) + "\n")
            expect_fail(f"{tag} (Python exact verifier)",
                        [py, "-I", os.path.join(base, "verify_exact_ih.py"), orig_json, mut_h],
                        expect_substr=py_diag)
            bin_mut = os.path.join(td, f"bin_{slug}")
            subprocess.run([
                cxx, *cxx_flags, f"-I{td}",
                f'-DCERT_HEADER="{slug}_dodecahedron.h"',
                os.path.join(base, "certify_ih_3d.cpp"),
                "-o", bin_mut, "-lm",
            ], check=True)
            expect_fail(f"{tag} (C++17 hardware verifier)",
                        [bin_mut, "--threads", "2"],
                        expect_substr=cpp_diag)

        # NC8k (M1): Jointly shrunk CERT_R2_TAIL and CERT_R_TAIL MUST be rejected by BOTH Python AND C++!
        mut_r2 = []
        for ln in hdr_lines:
            if ln.startswith("static constexpr CertIv CERT_R2_TAIL = "):
                mut_r2.append("static constexpr CertIv CERT_R2_TAIL = {4.0, 4.0};")
            elif ln.startswith("static constexpr CertIv CERT_R_TAIL = "):
                mut_r2.append("static constexpr CertIv CERT_R_TAIL = {2.0, 2.0};")
            else:
                mut_r2.append(ln)
        p_mut_r2 = os.path.join(td, "NC8k_dodecahedron.h")
        open(p_mut_r2, "w", encoding="ascii").write("\n".join(mut_r2) + "\n")
        expect_fail("NC8k: jointly shrunk CERT_R2_TAIL+CERT_R_TAIL (Python exact verifier)",
                    [py, "-I", os.path.join(base, "verify_exact_ih.py"), orig_json, p_mut_r2],
                    expect_substr="Outward enclosure fail")
        bin_r2 = os.path.join(td, "bin_NC8k")
        subprocess.run([
            cxx, *cxx_flags, f"-I{td}",
            '-DCERT_HEADER="NC8k_dodecahedron.h"',
            os.path.join(base, "certify_ih_3d.cpp"),
            "-o", bin_r2, "-lm",
        ], check=True)
        expect_fail("NC8k: jointly shrunk CERT_R2_TAIL+CERT_R_TAIL (C++17 hardware verifier)",
                    [bin_r2, "--threads", "2"],
                    expect_substr="CERT_R2_TAIL rational enclosure")

        # NC9a-b: Compiled hostile FMA binaries rejected by audit_fma.py
        fma_cpp = os.path.join(td, "evil_fma.cpp")
        fma_bin = os.path.join(td, "evil_fma")
        open(fma_cpp, "w", encoding="utf-8").write(
            "#include <cmath>\n#include <cstdio>\n"
            "int main(int argc, char**) {\n"
            "  volatile double a = 1.1 + argc, b = 2.2, c = 3.3;\n"
            "  std::printf(\"%g\\n\", std::fma(a, b, c) * a);\n"
            "  return 0;\n"
            "}\n"
        )
        subprocess.run([cxx, "-O2", "-std=c++17", fma_cpp, "-o", fma_bin, "-lm"], check=True)
        expect_fail("NC9a: compiled std::fma C++ binary rejected by audit_fma.py",
                    [py, "-I", "-S", "-B", os.path.join(base, "audit_fma.py"), fma_bin],
                    expect_substr="ValueError: FMA")

        if platform.machine().lower() in ("arm64", "aarch64"):
            fcmla_cpp = os.path.join(td, "evil_fcmla.cpp")
            fcmla_bin = os.path.join(td, "evil_fcmla")
            open(fcmla_cpp, "w", encoding="utf-8").write(
                "#include <cstdio>\n"
                "__attribute__((noinline)) double evil_c(double x) {\n"
                "  double out;\n"
                "  asm volatile(\n"
                "    \"movi v0.2d, #0\\nmovi v1.2d, #0\\nmovi v2.2d, #0\\n\"\n"
                "    \"fcmla v2.2d, v0.2d, v1.2d, #0\\nfmul %d0, %d1, d2\\n\"\n"
                "    : \"=w\"(out) : \"w\"(x) : \"v0\", \"v1\", \"v2\");\n"
                "  return out;\n"
                "}\n"
                "int main(int argc, char**) { std::printf(\"%g\\n\", evil_c(1.5 + argc)); return 0; }\n"
            )
            subprocess.run([cxx, "-O2", "-std=c++17", fcmla_cpp, "-o", fcmla_bin], check=True)
            expect_fail("NC9b: compiled AArch64 fcmla.2d binary rejected by audit_fma.py",
                        [py, "-I", "-S", "-B", os.path.join(base, "audit_fma.py"), fcmla_bin],
                        expect_substr="fused=['fcmla.2d']")

        # NC10a-g: Corrupted production logs (required — fail closed if archived logs are missing!)
        log_dir = os.path.join(base, "logs")
        d_log_path = os.path.join(log_dir, f"cert_dodecahedron_ih_d{deg_half}.log")
        i_log_path = os.path.join(log_dir, f"cert_icosahedron_ih_d{deg_half}.log")
        assert os.path.isfile(d_log_path) and os.path.isfile(i_log_path), "Missing archived production logs for NC10!"
        if True:
            orig_d_log = open(os.path.join(log_dir, f"cert_dodecahedron_ih_d{deg_half}.log"), encoding="utf-8").read()
            orig_i_log = open(os.path.join(log_dir, f"cert_icosahedron_ih_d{deg_half}.log"), encoding="utf-8").read()
            for tag, old, new, exp in [
                ("NC10a: corrupted hdr_sha256", "hdr_sha256=", "hdr_sha256=0", "hdr_sha256 mismatch"),
                ("NC10b: tree_ok=0", "tree_ok=1", "tree_ok=0", "tree_ok != 1"),
                ("NC10c: facet_scale=0.99", "facet_scale=1", "facet_scale=0.99", "facet_scale != 1"),
                ("NC10d: gradual_underflow_ok=0", "gradual_underflow_ok=1", "gradual_underflow_ok=0", "gradual_underflow_ok != 1"),
                ("NC10e: lossy coeff_shift=1e-400", "coeff_shift=0", "coeff_shift=1e-400", "coeff_shift != 0"),
                ("NC10f: impossible binary-tree leaf count", "LEAF_COUNT", "", "impossible binary-tree leaf count"),
                ("NC10g: inconsistent worst_ub_hex", "HEX_BAD", "", "inconsistent with worst_ub_hex"),
            ]:
                ld = os.path.join(td, tag.split(":")[0])
                os.makedirs(ld, exist_ok=True)
                toks = orig_d_log.split()
                if tag.startswith("NC10a"):
                    toks = [("hdr_sha256=" + "0" * 64) if t.startswith("hdr_sha256=") else t for t in toks]
                    mut_d = " ".join(toks) + "\n"
                elif tag.startswith("NC10f"):
                    toks = ["leaves_eval=1" if t.startswith("leaves_eval=") else ("leaves_geom=0" if t.startswith("leaves_geom=") else t) for t in toks]
                    mut_d = " ".join(toks) + "\n"
                elif tag.startswith("NC10g"):
                    toks = ["worst_ub_hex=-0x1.0p+0" if t.startswith("worst_ub_hex=") else t for t in toks]
                    mut_d = " ".join(toks) + "\n"
                else:
                    mut_d = orig_d_log.replace(old, new, 1)
                open(os.path.join(ld, f"cert_dodecahedron_ih_d{deg_half}.log"), "w", encoding="utf-8").write(mut_d)
                open(os.path.join(ld, f"cert_icosahedron_ih_d{deg_half}.log"), "w", encoding="utf-8").write(orig_i_log)
                expect_fail(tag,
                            [py, "-I", os.path.join(base, "verify_cert_logs_ih.py"), base, ld, "--deg-half", str(deg_half)],
                            expect_substr=exp)

            # NC10h: Diagnostic run (--coeff-shift -100) must emit DIAGNOSTIC (never PASS) and be rejected by verify_cert_logs_ih.py
            r_diag = subprocess.run(
                [os.path.join(td, "cert_dodecahedron"), "--threads", "4", "--coeff-shift", "-100"],
                stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, check=True,
            )
            if not r_diag.stdout.startswith("DIAGNOSTIC ") or "PASS " in r_diag.stdout:
                raise SystemExit(f"NC10h FAILED: expected DIAGNOSTIC (not PASS) for --coeff-shift -100, got:\n{r_diag.stdout}")
            ld_diag = os.path.join(td, "NC10h")
            os.makedirs(ld_diag, exist_ok=True)
            open(os.path.join(ld_diag, f"cert_dodecahedron_ih_d{deg_half}.log"), "w", encoding="utf-8").write(r_diag.stdout)
            open(os.path.join(ld_diag, f"cert_icosahedron_ih_d{deg_half}.log"), "w", encoding="utf-8").write(orig_i_log)
            expect_fail("NC10h: --coeff-shift -100 emits DIAGNOSTIC (not PASS) and is rejected by verify_cert_logs_ih.py",
                        [py, "-I", os.path.join(base, "verify_cert_logs_ih.py"), base, ld_diag, "--deg-half", str(deg_half)],
                        expect_substr="status is not PASS (DIAGNOSTIC)")

        # NC11: verify_all_ih.py --logdir NONE must fail closed with rc=2
        expect_fail("NC11: verify_all_ih.py --logdir NONE fails closed (rc=2)",
                    [py, "-I", os.path.join(base, "verify_all_ih.py"), "--logdir", os.path.join(td, "NONEXISTENT")],
                    expected_rc=2, expect_substr="does not exist")

        # NC12a-b: Python -O mode rejected
        expect_fail("NC12a: Python -O rejected by verify_exact_ih.py",
                    [py, "-O", "-I", os.path.join(base, "verify_exact_ih.py"), orig_json, orig_hdr],
                    expect_substr="without Python -O")
        expect_fail("NC12b: Python -O rejected by audit_fma.py",
                    [py, "-O", "-I", "-S", "-B", os.path.join(base, "audit_fma.py"), "--test"],
                    expect_substr="-O")

        # NC13: Duplicate JSON key rejected
        p_dup = os.path.join(td, "dup_dodecahedron.json")
        raw_j = open(orig_json, encoding="utf-8").read().strip()
        assert raw_j.endswith("}")
        open(p_dup, "w", encoding="utf-8").write(raw_j[:-1] + ', "body": "dodecahedron"}')
        expect_fail("NC13: duplicate JSON key injection rejected by verify_exact_ih.py",
                    [py, "-I", os.path.join(base, "verify_exact_ih.py"), p_dup, orig_hdr],
                    expect_substr="duplicate JSON key")

        # NC14a-d: Direct Gate 8 (Machin pi^{3/2}, sqrt(5) bracket, exact volume) & Gate 5 (cyclic invariance) controls
        expect_fail("NC14a: Gate 8 rejects inflated Machin pi32_lo_Q",
                    [py, "-I", "-c",
                     f"import sys, json; sys.path.insert(0, {base!r}); import verify_exact_ih as v; "
                     f"c = json.load(open({orig_json!r})); c['pi32_lo_Q'] = '10'; v.verify_machin_and_sqrt5(c)"],
                    expect_substr="Machin pi^{3/2} lower bound check failed")
        expect_fail("NC14b: Gate 8 rejects invalid sqrt(5) bracket s5_hi_Q",
                    [py, "-I", "-c",
                     f"import sys, json; sys.path.insert(0, {base!r}); import verify_exact_ih as v; "
                     f"c = json.load(open({orig_json!r})); c['s5_hi_Q'] = '2'; v.verify_machin_and_sqrt5(c)"],
                    expect_substr="Exact positive sqrt(5) bracket failed")
        expect_fail("NC14c: Gate 8 verify_exact_volume_and_radii_q5 rejects corrupted vol_K_q5",
                    [py, "-I", "-c",
                     f"import sys, json; sys.path.insert(0, {base!r}); import verify_exact_ih as v; "
                     f"c = json.load(open({orig_json!r})); c['geom']['vol_K_q5'] = ['1', '0']; "
                     "v.verify_exact_volume_and_radii_q5(c['body'], c['geom'])"],
                    expect_substr="Exact volume vol_K_q5 mismatch")
        expect_fail("NC14d: Gate 5 verify_cyclic_invariance_q5 rejects asymmetric polynomial",
                    [py, "-I", "-c",
                     f"import sys; sys.path.insert(0, {base!r}); import verify_exact_ih as v; "
                     "v.verify_cyclic_invariance_q5({(1,0,0): v.ONE})"],
                    expect_substr="Cyclic invariance fail")

    expected_nc = 48 if platform.machine().lower() in ("arm64", "aarch64") else 47
    if passed != expected_nc:
        raise SystemExit(f"NEGATIVE CONTROL COUNT MISMATCH: {passed} != {expected_nc}")
    print(f"\n[IH NEGATIVE CONTROLS PASS] All {passed}/{expected_nc} adversarial mutations rejected fail-closed!")


if __name__ == "__main__":
    main()
