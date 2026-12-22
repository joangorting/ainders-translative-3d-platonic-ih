#!/usr/bin/env python3
"""
Production Proof-Log & SHA-256 Provenance Auditor for 3D Translative I_h Polytope Packing (D1 v2).

Verifies both production logs in <logdir>:
  - cert_dodecahedron_ih_d<D>.log  (body_id=4)
  - cert_icosahedron_ih_d<D>.log   (body_id=5)

Enforces strict 21-key schema, canonical integers/decimals, charts == 1,
mass == expected == 0x00000000000000010000000000000000, tree_ok == 1,
gradual_underflow_ok == 1, exact facet_scale == 1, exact coeff_shift == 0,
finite worst_ub < 0, binary-tree leaf consistency, exact hdr_sha256 & src_sha256 binding,
optional live bin_sha256 binding (--bin-dir), and optional deterministic replay parity
(--compare-logdir).
"""
import argparse
import decimal
import hashlib
import math
import os
import re
import sys

if not __debug__:
    raise SystemExit("LOG AUDIT FAIL: run without -O / -OO")

BODIES = [
    ("dodecahedron", 4),
    ("icosahedron", 5),
]
HEX64_RE = re.compile(r"^[0-9a-f]{64}$")
UINT_RE = re.compile(r"^(?:0|[1-9][0-9]*)$")
REQUIRED_KEYS = {
    "body", "body_id", "deg", "n_terms", "charts", "threads",
    "leaves_eval", "leaves_geom", "max_depth", "worst_ub", "worst_ub_hex",
    "tree_ok", "mass", "expected", "wall_s", "gradual_underflow_ok",
    "facet_scale", "coeff_shift", "bin_sha256", "hdr_sha256", "src_sha256",
}
DETERMINISTIC_KEYS = (
    "body", "body_id", "deg", "n_terms", "charts",
    "leaves_eval", "leaves_geom", "max_depth", "worst_ub", "worst_ub_hex",
    "tree_ok", "mass", "expected", "gradual_underflow_ok",
    "facet_scale", "coeff_shift", "hdr_sha256", "src_sha256",
)


def check(cond, msg):
    if not cond:
        raise SystemExit(f"IH LOG AUDIT FAIL: {msg}")


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fp:
        for chunk in iter(lambda: fp.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_uint(kv, key, log_path):
    val = kv.get(key, "")
    check(UINT_RE.fullmatch(val) is not None, f"{log_path}: {key} not canonical uint ({val!r})")
    return int(val)


def parse_finite_float(kv, key, log_path):
    val = kv.get(key, "")
    try:
        x = float(val)
    except ValueError:
        check(False, f"{log_path}: {key} not a float ({val!r})")
    check(math.isfinite(x), f"{log_path}: {key} not finite ({val!r})")
    return x


def parse_exact_decimal(kv, key, log_path):
    val = kv.get(key, "")
    try:
        d = decimal.Decimal(val)
    except decimal.InvalidOperation:
        check(False, f"{log_path}: {key} not a decimal ({val!r})")
    check(d.is_finite(), f"{log_path}: {key} not finite decimal ({val!r})")
    return d


def parse_log_file(log_path: str):
    lines = [ln.strip() for ln in open(log_path, encoding="utf-8").read().splitlines() if ln.strip()]
    check(len(lines) == 1, f"{log_path}: expected 1 summary line, got {len(lines)}")
    toks = lines[0].split()
    check(toks and toks[0] == "PASS", f"{log_path}: status is not PASS ({toks[0] if toks else 'empty'})")
    kv = {}
    for tok in toks[1:]:
        check("=" in tok, f"{log_path}: malformed token {tok!r}")
        k, v = tok.split("=", 1)
        check(k not in kv, f"{log_path}: duplicate key {k}")
        kv[k] = v
    missing = sorted(REQUIRED_KEYS - set(kv.keys()))
    extra = sorted(set(kv.keys()) - REQUIRED_KEYS)
    check(not missing and not extra, f"{log_path}: schema mismatch missing={missing} extra={extra}")
    return kv


def audit_logs(bundle_dir: str, logdir: str, deg_half: int, bin_dir: str = None, compare_logdir: str = None):
    check(os.path.isdir(logdir), f"Log directory does not exist: {logdir}")
    src_path = os.path.join(bundle_dir, "certify_ih_3d.cpp")
    expected_src_sha = sha256_file(src_path)
    expected_deg = 2 * deg_half
    expected_terms = (deg_half + 1) * (deg_half + 2) * (deg_half + 3) // 6

    for body, expected_id in BODIES:
        hdr_path = os.path.join(bundle_dir, "certs", f"cert_{body}_ih_d{deg_half}.h")
        log_path = os.path.join(logdir, f"cert_{body}_ih_d{deg_half}.log")
        check(os.path.isfile(hdr_path), f"Missing header: {hdr_path}")
        check(os.path.isfile(log_path), f"Missing log: {log_path}")
        expected_hdr_sha = sha256_file(hdr_path)

        kv = parse_log_file(log_path)
        check(kv["body"] == body, f"{log_path}: body mismatch {kv['body']}")
        check(parse_uint(kv, "body_id", log_path) == expected_id, f"{log_path}: body_id mismatch")
        check(parse_uint(kv, "deg", log_path) == expected_deg, f"{log_path}: deg != {expected_deg}")
        check(parse_uint(kv, "n_terms", log_path) == expected_terms, f"{log_path}: n_terms != {expected_terms}")
        check(parse_uint(kv, "charts", log_path) == 1, f"{log_path}: charts != 1")
        threads = parse_uint(kv, "threads", log_path)
        check(1 <= threads <= 64, f"{log_path}: threads out of range ({threads})")
        leaves_eval = parse_uint(kv, "leaves_eval", log_path)
        leaves_geom = parse_uint(kv, "leaves_geom", log_path)
        max_depth = parse_uint(kv, "max_depth", log_path)
        check(leaves_eval > 0, f"{log_path}: leaves_eval <= 0")
        check(leaves_geom >= 0, f"{log_path}: leaves_geom < 0")
        check(0 <= max_depth <= 62, f"{log_path}: max_depth out of range ({max_depth})")
        total_leaves = leaves_eval + leaves_geom
        check(total_leaves >= 1 + max_depth,
              f"{log_path}: impossible binary-tree leaf count ({total_leaves} < 1+max_depth={1 + max_depth})")
        check(total_leaves <= (1 << max_depth),
              f"{log_path}: impossible binary-tree leaf count ({total_leaves} > 2^max_depth={1 << max_depth})")
        check(parse_uint(kv, "tree_ok", log_path) == 1, f"{log_path}: tree_ok != 1")
        check(kv["mass"] == "0x00000000000000010000000000000000", f"{log_path}: mass mismatch {kv['mass']}")
        check(kv["expected"] == kv["mass"], f"{log_path}: mass != expected")
        wall_s = parse_exact_decimal(kv, "wall_s", log_path)
        check(not wall_s.is_signed() and wall_s >= decimal.Decimal(0), f"{log_path}: negative wall_s")
        check(parse_uint(kv, "gradual_underflow_ok", log_path) == 1, f"{log_path}: gradual_underflow_ok != 1")
        check(parse_exact_decimal(kv, "facet_scale", log_path) == decimal.Decimal(1),
              f"{log_path}: facet_scale != 1 ({kv['facet_scale']!r})")
        check(parse_exact_decimal(kv, "coeff_shift", log_path) == decimal.Decimal(0),
              f"{log_path}: coeff_shift != 0 ({kv['coeff_shift']!r})")
        wub = parse_finite_float(kv, "worst_ub", log_path)
        check(wub < 0.0, f"{log_path}: worst_ub not strictly negative ({wub})")
        try:
            wub_hex = float.fromhex(kv["worst_ub_hex"])
        except ValueError:
            check(False, f"{log_path}: invalid hex float worst_ub_hex ({kv['worst_ub_hex']!r})")
        check(math.isfinite(wub_hex) and wub_hex < 0.0, f"{log_path}: worst_ub_hex not strictly negative")
        check(abs(wub_hex - wub) <= 1e-8 * abs(wub_hex) + 1e-300,
              f"{log_path}: worst_ub ({wub}) inconsistent with worst_ub_hex ({wub_hex})")
        check(HEX64_RE.fullmatch(kv["bin_sha256"]) is not None, f"{log_path}: invalid bin_sha256")
        check(kv["hdr_sha256"] == expected_hdr_sha, f"{log_path}: hdr_sha256 mismatch")
        check(kv["src_sha256"] == expected_src_sha, f"{log_path}: src_sha256 mismatch")

        bin_note = "archived_bin_sha256(record_only)"
        if bin_dir is not None:
            bin_path = os.path.join(bin_dir, f"certify_{body}_ih_d{deg_half}")
            check(os.path.isfile(bin_path), f"Missing binary for bin_sha256 binding: {bin_path}")
            actual_bin_sha = sha256_file(bin_path)
            check(kv["bin_sha256"] == actual_bin_sha, f"{log_path}: bin_sha256 mismatch")
            bin_note = "live_bin_sha256=MATCH"

        if compare_logdir is not None:
            ref_path = os.path.join(compare_logdir, f"cert_{body}_ih_d{deg_half}.log")
            check(os.path.isfile(ref_path), f"Missing comparison log: {ref_path}")
            ref_kv = parse_log_file(ref_path)
            for dk in DETERMINISTIC_KEYS:
                check(kv[dk] == ref_kv[dk],
                      f"{log_path}: deterministic field {dk} differs from replay ({kv[dk]!r} != {ref_kv[dk]!r})")
            bin_note += "+replay_parity=EXACT"

        print(f"  [IH LOG PASS] {body}: leaves_eval={leaves_eval}, leaves_geom={leaves_geom}, "
              f"depth={max_depth}, worst_ub={kv['worst_ub']}, wall_s={kv['wall_s']}s, "
              f"tree_ok=1, hdr/src_sha256=OK, {bin_note}")
    print("[IH CERT LOG AUDIT PASS] Both production logs verified with exact schema & SHA-256 provenance!")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("bundle_dir")
    ap.add_argument("logdir")
    ap.add_argument("--deg-half", type=int, default=17)
    ap.add_argument("--bin-dir", default=None)
    ap.add_argument("--compare-logdir", default=None)
    args = ap.parse_args()
    audit_logs(args.bundle_dir, args.logdir, args.deg_half, bin_dir=args.bin_dir, compare_logdir=args.compare_logdir)


if __name__ == "__main__":
    main()
