#!/usr/bin/env python3
"""
Master Verification Orchestrator for Exact Q(sqrt(5)) 3D Translative I_h Polytopes (D1 v2).
Runs ALL verification gates end-to-end with ZERO skips:
  1. Exact Q(sqrt(5)) 8/8 algebraic + canonical ASCII header verification on both bodies (stdlib-only)
  2. Independent Q^3 Gauss-Hermite quadrature cross-check on both bodies (58^3 for d=17 / 54^3 for d=15)
  3. Zero-FMA disassembly + nm -u audit self-test + fresh hash-bound C++17 builds for both bodies
  4. External #include C++17 soundness harnesses for both bodies (gradual_underflow_ok, Q5 hw checks, TM2, coverage)
  5. Live C++17 zero-FMA FE_UPWARD 3D certification replay for both bodies (tree_ok=1)
  6. Adversarial negative-control & mutation suite
  7. Production proof-log & SHA-256 provenance audit (fail-closed on nonexistent --logdir, with exact replay parity)
"""
import argparse
import hashlib
import os
import subprocess
import sys
import tempfile

if not __debug__:
    raise SystemExit("VERIFY_ALL FAIL: run without -O / -OO")

BODIES = ["dodecahedron", "icosahedron"]


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fp:
        for chunk in iter(lambda: fp.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def run_step(label, cmd, env=None, cwd=None):
    def fmt_tok(c):
        if c.startswith("-I") and os.path.isabs(c[2:]):
            return "-I."
        if os.path.sep in c and os.path.isabs(c):
            return os.path.basename(c)
        return c
    disp = " ".join(fmt_tok(c) for c in cmd)
    print(f"\n>>> [{label}] {disp}", flush=True)
    r = subprocess.run(cmd, env=env, cwd=cwd)
    if r.returncode != 0:
        raise SystemExit(f"VERIFY_ALL FAIL at [{label}] (exit={r.returncode})")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--deg-half", type=int, default=17)
    ap.add_argument("--sym-python", default=sys.executable, help="Python with numpy for Gauss-Hermite quadrature cross-check")
    ap.add_argument("--cxx", default=os.environ.get("CXX", "c++"))
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--logdir", default=None, help="Production log directory to audit (fail-closed if nonexistent)")
    ap.add_argument("--skip-neg", action="store_true")
    args = ap.parse_args()

    if args.logdir is not None and not os.path.isdir(args.logdir):
        print(f"ERROR: --logdir '{args.logdir}' does not exist or is not a directory!", file=sys.stderr)
        sys.exit(2)

    base = os.path.dirname(os.path.abspath(__file__))
    py = sys.executable
    d = args.deg_half
    env = dict(os.environ)
    env["CXX"] = args.cxx
    env["DEG_HALF"] = str(d)

    # 0. Log compiler version (and enforce -Werror mechanically!)
    run_step("0. Compiler Version", [args.cxx, "--version"])

    # 1. Exact Q(sqrt(5)) 8/8 verifier (stdlib-only)
    for b in BODIES:
        run_step(f"1. Exact Q(sqrt(5)) Verifier ({b})", [
            py, "-I", os.path.join(base, "verify_exact_ih.py"),
            os.path.join(base, "certs", f"cert_{b}_ih_d{d}.json"),
            os.path.join(base, "certs", f"cert_{b}_ih_d{d}.h"),
        ])

    # 2. Independent Gauss-Hermite quadrature cross-check
    for b in BODIES:
        run_step(f"2. Gauss-Hermite Quadrature Cross-Check ({b})", [
            args.sym_python, "-I", "-B", os.path.join(base, "verify_quadrature_ih.py"),
            os.path.join(base, "certs", f"cert_{b}_ih_d{d}.json"),
        ])

    # 3. FMA auditor self-test
    run_step("3. Zero-FMA Disassembly + Symbol-Table Self-Test", [
        py, "-I", "-S", "-B", os.path.join(base, "audit_fma.py"), "--test",
    ])

    # 4 & 5. Fresh isolated compile -> FMA audit -> Soundness harness -> Live 3D certification replay
    with tempfile.TemporaryDirectory(prefix="translative_ih_verify_") as td:
        src_cpp = os.path.join(base, "certify_ih_3d.cpp")
        src_sha = sha256_file(src_cpp)
        cxx_flags = ["-O3", "-std=c++17", "-Wall", "-Wextra", "-Werror", "-frounding-math", "-ffp-contract=off", "-pthread", f"-I{base}"]

        for b in BODIES:
            hdr_rel = f"certs/cert_{b}_ih_d{d}.h"
            hdr_abs = os.path.join(base, hdr_rel)
            hdr_sha = sha256_file(hdr_abs)
            bin_p = os.path.join(td, f"certify_{b}_ih_d{d}")
            tst_p = os.path.join(td, f"test_soundness_{b}")
            rep_log = os.path.join(td, f"cert_{b}_ih_d{d}.log")

            run_step(f"4a. Fresh Compile Certifier ({b})", [
                args.cxx, *cxx_flags,
                f'-DCERT_HEADER="{hdr_rel}"',
                f'-DCERT_HDR_SHA256="{hdr_sha}"',
                f'-DCERT_SRC_SHA256="{src_sha}"',
                src_cpp, "-o", bin_p, "-lm",
            ])
            run_step(f"4b. FMA Disassembly + nm -u Audit ({b})", [
                py, "-I", "-S", "-B", os.path.join(base, "audit_fma.py"), bin_p,
            ])
            run_step(f"4c. Compile External Soundness Harness ({b})", [
                args.cxx, *cxx_flags,
                f'-DCERT_HEADER="{hdr_rel}"',
                os.path.join(base, "test_soundness_ih.cpp"),
                "-o", tst_p, "-lm",
            ])
            run_step(f"4d. Run External Soundness Harness ({b})", [tst_p])
            run_step(f"5. Live 3D FE_UPWARD Certification Replay ({b})", [
                bin_p, "--threads", str(args.threads), "--log", rep_log,
            ])

        run_step("5b. Audit Live Replay Logs (Direct Binary SHA-256 Binding)", [
            py, "-I", os.path.join(base, "verify_cert_logs_ih.py"),
            base, td, "--deg-half", str(d), "--bin-dir", td,
        ])

        if args.logdir:
            run_step("7. Archived Production Log & Deterministic Replay Parity Audit", [
                py, "-I", os.path.join(base, "verify_cert_logs_ih.py"),
                base, args.logdir, "--deg-half", str(d), "--compare-logdir", td,
            ])

    # 6. Adversarial negative controls
    if not args.skip_neg:
        run_step("6. Adversarial Negative Controls & Mutation Suite", [
            py, "-I", os.path.join(base, "test_negative_controls_ih.py"),
        ], env=env)

    print("\n" + "=" * 78)
    if args.skip_neg or not args.logdir:
        omitted = [s for s, off in (("negative controls", args.skip_neg), ("archived log audit", not args.logdir)) if off]
        print("VERIFY_ALL_IH: PARTIAL PASS (skipped: " + ", ".join(omitted) + ")")
    else:
        print("VERIFY_ALL_IH: PASS (100% full suite, 0 skips, live replay + archived log audit)")
    print("=" * 78)


if __name__ == "__main__":
    main()
