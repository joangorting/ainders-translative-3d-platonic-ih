#!/usr/bin/env python3
"""
Hardened Binary Disassembly & Symbol-Table FMA Auditor for 3D Translative Polytope Packing (v1.0.0).
Usage:
  python3 -I -S -B audit_fma.py <binary_path> [objdump_cmd] [nm_cmd]
  python3 -I -S -B audit_fma.py --test

Audits the decoded executable instructions and named undefined imports of the target binary
(this checks the target executable and its named imports, not internal instructions inside
dynamically loaded system libraries):
  1. Disassembly (`objdump -d --no-show-raw-insn`) of the actual compiled executable for:
     - x86 / x86_64 FMA3, FMA4 & AVX-512 FP16 complex FMA: v?f(c|n)?m(add|sub|addsub|subadd).*
     - AArch64 scalar / NEON / SVE: fmadd, fmsub, fnmadd, fnmsub, fmla*, fmls*, fmad, fmsb, fnmad, fnmsb
     - POWER VSX: x[sv](n)?m(add|sub).*
     - s390x: maeb*, madb*, mseb*, msdb*, wfn?m[as]db
     - RISC-V scalar & vector: f(n)?m(add|sub).*, vfw?n?m(acc|sac|add|sub).*
     - Undecoded / opaque instructions (`<unknown>`, `(bad)`, `.long`, `.word`, `.byte`, `.inst`, etc.)
       are rejected fail-closed so no undecoded fused opcode can slip past disassembly inspection.
     - Software libm FMA calls: call/bl/jmp to _*fma* including IEC 60559 type-specific & narrowing
       names (fma, fmaf, fmal, fmaf64, f32fmaf64, dfma, __fma_finite, Mach-O stubs, ELF PLT).
     Eliminates false positives on AArch64 fmax/fmaxnm/fmaxp/fmaxv/fmin* instructions.
  2. Mandatory undefined-symbol table inspection (`nm -u` on macOS, `nm -D -u` + `nm -u` on Linux/ELF),
     rejecting any imported FMA symbol matching FMA_SYMBOL.

Note: Complemented by per-thread runtime IEEE-754 FE_UPWARD + gradual_underflow_ok() self-tests inside each C++ binary.
"""
import hashlib
import os
import re
import subprocess
import sys
from pathlib import Path

if not __debug__:
    sys.exit("Run without -O / -OO")

FMA_RE = re.compile(
    r"^(?:"
    r"v?f(?:c|n)?m(?:add|sub|addsub|subadd)[0-9a-z.]*"  # x86 FMA3/FMA4/AVX-512 FP16 complex (vfcmaddcph/sh), AArch64 fmadd/fmsub/fnmadd/fnmsub, RISC-V scalar
    r"|vfw?n?m(?:acc|sac)[0-9a-z.]*"               # RISC-V vector vfmacc/vfnmacc/vfmsac/vfnmsac/vfwmacc/...
    r"|fn?m(?:ad|sb)(?:\.[a-z0-9]+)?"              # AArch64 SVE fmad/fmsb/fnmad/fnmsb
    r"|v?fn?ml[as][a-z0-9.]*"                      # AArch64 NEON/SVE fmla/fmls/fmlal/fmlsl
    r"|fcmla[a-z0-9.]*"                            # AArch64 complex fused multiply-add (FCMLA)
    r"|bfmla[a-z0-9.]*"                            # AArch64 BFloat16 FMA (BFMLA/BFMLALB/BFMLALT)
    r"|(?:bf|f)mmla[a-z0-9.]*"                     # AArch64 matrix multiply-accumulate (FMMLA/BFMMLA)
    r"|(?:bf|f)mop[as][a-z0-9.]*"                  # AArch64 SME outer-product fused accumulate (FMOPA/FMOPS)
    r"|x[sv]n?m(?:add|sub)[a-z0-9.]*"              # POWER VSX
    r"|(?:m[as][ed]b[r]?|wfn?m[as]db)"             # s390x
    r")$"
)

# Include IEC 60559 type-specific and narrowing names (e.g. fmaf64, f32fmaf64, fmaf32x, dfma).
FMA_SYMBOL = r"_*(?:[fd]|f(?:16|32|64|128)x?)?fma(?:[flq]|f(?:16|32|64|128)x?)?(?:_finite)?"
SW_FMA_RE = re.compile(
    rf"^\s*(?:0x)?[0-9a-f]+:\s+(?:callq?|bl|b|jmp|j|jal)\s+[^<\n]*<\s*{FMA_SYMBOL}(?:(?:\$stub|@[A-Za-z0-9_.]+|\+0x[0-9a-f]+)*)\s*>",
    re.I | re.M,
)

SYM_FMA_RE = re.compile(rf"^{FMA_SYMBOL}$", re.I)

MUL_RE = re.compile(
    r"^(?:"
    r"v?mul[ps][dsh]"                              # x86 scalar/packed FP mul
    r"|fmulx?(?:\.[0-9]*[dsh])?"                   # AArch64 scalar/NEON/SVE FP mul
    r"|fmul\.[dsq]"                                # RISC-V
    r"|x[sv]mul[sd]p"                              # POWER VSX
    r")$"
)


ADDR_LINE_RE = re.compile(r"^\s*(?:0x)?[0-9a-f]+:\s*(.*)$", re.I)
MNEMONIC_RE = re.compile(r"^[a-z][a-z0-9_.]*$")
X86_PREFIXES = {
    "lock", "rep", "repe", "repz", "repne", "repnz", "bnd", "notrack",
    "cs", "ds", "es", "fs", "gs", "ss", "data16", "addr16", "addr32",
    "rex", "rex.w", "rex.r", "rex.x", "rex.b",
}


def inspect(text):
    ops = []
    undecoded = []
    for raw_ln in text.splitlines():
        m = ADDR_LINE_RE.match(raw_ln)
        if not m:
            continue
        rest = m.group(1).strip().lower()
        if not rest:
            undecoded.append("<empty>")
            continue
        toks = rest.split()
        tok = toks[0]
        if not MNEMONIC_RE.fullmatch(tok) or tok in ("unknown", "bad"):
            undecoded.append(tok)
            continue
        ops.append(tok)
        if tok in X86_PREFIXES and len(toks) >= 2:
            tok2 = toks[1]
            if not MNEMONIC_RE.fullmatch(tok2) or tok2 in ("unknown", "bad"):
                undecoded.append(tok2)
            else:
                ops.append(tok2)
    fused = [op for op in ops if FMA_RE.match(op)]
    if SW_FMA_RE.search(text):
        fused.append("call:fma")
    mul = [op for op in ops if MUL_RE.match(op)]
    print(
        "instructions", len(ops),
        "FP mul", len(mul),
        "undecoded", len(undecoded),
        "FMA candidates", len(fused), sorted(set(fused)),
    )
    if not ops or not mul or fused or undecoded:
        raise ValueError(
            f"FMA audit failed: ops={len(ops)}, mul={len(mul)}, "
            f"undecoded={sorted(set(undecoded))}, fused={sorted(set(fused))}"
        )


def inspect_symbols_text(nm_text):
    syms = []
    bad = []
    for raw in nm_text.splitlines():
        ln = raw.strip()
        if not ln or ln.endswith(":"):
            continue
        tok = ln.split()[-1]
        base_sym = tok.split("@", 1)[0].split("$", 1)[0]
        syms.append(base_sym)
        if SYM_FMA_RE.match(base_sym):
            bad.append(tok)
    if not syms:
        raise ValueError("Mandatory undefined-symbol check returned no symbols")
    bad_uniq = sorted(set(bad))
    print("undefined symbols checked", len(syms), "FMA imports", len(bad_uniq), bad_uniq)
    if bad_uniq:
        raise ValueError(f"FMA symbol import audit failed: forbidden imports {bad_uniq}")


def run_nm_check(binary_path, nm_cmd="nm"):
    if sys.platform == "darwin":
        res = subprocess.run(
            [nm_cmd, "-u", str(binary_path)],
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            check=True,
        )
        inspect_symbols_text(res.stdout)
        return

    combined = []
    for flags in (["-D", "-u"], ["-u"]):
        res = subprocess.run(
            [nm_cmd, *flags, str(binary_path)],
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
        )
        if res.returncode != 0 or not res.stdout.strip():
            raise RuntimeError(
                f"Mandatory undefined-symbol check failed: {nm_cmd} {' '.join(flags)} {binary_path}: {res.stderr.strip()}"
            )
        combined.append(res.stdout)
    inspect_symbols_text("\n".join(combined))


def run_self_tests():
    for snippet in [
        "  1b: mulss xmm0, xmm1",
        "  1b: vmulpd ymm0, ymm1, ymm2",
        "  1b: fmul d0, d1, d2",
        "  1b: fmul.2d v0, v1, v2",
        "  1b: fmul d0, d1, d2\n  1f: fmax d0, d1, d2\n  23: fmaxnm d0, d1, d2\n  27: fmaxv s0, v1.4s",
        "  1b: fmul d0, d1, d2\n  20: bl 0x100000524 <_fmax+0x100000524>",
    ]:
        inspect(snippet)

    inspect_symbols_text("_sin\n_cos\n_exp\n_log\n_pow\n_nextafter\n_fmax\nU fmax@GLIBC_2.2.5\n")

    bad_ops = (
        "vfmadd132pd", "vfmadd213sd", "vfmsub231pd", "vfnmadd132sd", "vfnmsub231ss",
        "vfmaddsub213pd", "vfmsubadd132pd", "fmaddpd", "fmsubsd",
        "vfcmaddcph", "vfcmaddcsh", "vfmaddcph", "vfmaddcsh",
        "fmadd", "fmsub", "fnmadd", "fnmsub",
        "fmla", "fmla.2d", "fmls", "fmls.2d", "fmlal",
        "fcmla", "fcmla.2d", "bfmla", "bfmlalb", "fmmla", "bfmmla", "fmopa", "fmops",
        "fmad", "fmsb", "fnmad", "fnmsb",
        "xvmaddadp", "xvnmaddmdp", "xsmaddadp", "xsnmsubmdp",
        "madbr", "msdb", "wfmadb", "wfnmsdb",
        "fmadd.d", "fnmsub.d",
        "vfmacc.vv", "vfnmacc.vf", "vfmsac.vv", "vfnmsac.vf", "vfwmacc.vv", "vfwnmsac.vv",
    )
    bad_undecoded = [
        "  b: fmul d0, d1, d2\n  10: <unknown>",
        "  b: fmul d0, d1, d2\n  10: .long 0xdeadbeef",
        "  b: fmul d0, d1, d2\n  10: .word 0x1234",
        "  b: mulpd xmm0, xmm1\n  10: (bad)",
        "  b: fmul d0, d1, d2\n  10: .inst 0x00000000",
    ]
    bad_sw_calls = [
        "  b: fmul d0, d1, d2\n  10: bl 0x1000 <_fma>",
        "  1000004f8: fmul d0, d0, d1\n  10000050c: bl 0x100000524 <_fma+0x100000524>",
        "  1000004f8: fmul d0, d0, d1\n  10000050c: bl 0x100000524 <_fmaf+0x100000524>",
        "  1000004f8: fmul d0, d0, d1\n  10000050c: bl 0x100000524 <_fmal$stub>",
        "  1000004f8: fmul d0, d0, d1\n  10000050c: bl 0x100000524 <_fmaf64+0x100000524>",
        "  1000004f8: fmul d0, d0, d1\n  10000050c: bl 0x100000524 <_f32fmaf64$stub>",
        "  b: mulpd xmm0, xmm1\n  10: callq 0x401000 <fma@plt>",
        "  b: mulpd xmm0, xmm1\n  10: callq 0x401000 <fmaf@plt>",
        "  b: mulpd xmm0, xmm1\n  10: callq 0x401000 <fmal@plt>",
        "  b: mulpd xmm0, xmm1\n  10: callq 0x401000 <fmaf64@plt>",
        "  b: mulpd xmm0, xmm1\n  10: callq 0x401000 <f32fmaf64@plt>",
        "  b: mulpd xmm0, xmm1\n  10: callq 0x401000 <dfma@plt>",
        "  b: mulpd xmm0, xmm1\n  10: callq 0x401000 <__fma_finite@plt>",
    ]
    bad_snippets = (
        ["", "  3: add rax, rbx"]
        + [f"  b: fmul d0, d1, d2\n  2: {op} x" for op in bad_ops]
        + bad_undecoded
        + bad_sw_calls
    )
    for bad in bad_snippets:
        try:
            inspect(bad)
        except ValueError:
            continue
        raise RuntimeError(f"Negative control was erroneously accepted: {bad!r}")

    bad_syms = [
        "_fma\n",
        "_fmaf\n",
        "_fmal\n",
        "_fmaf64\n",
        "_f32fmaf64\n",
        "_fmaf32x\n",
        "_dfma\n",
        "                 U fma\n",
        "                 U fmaf@GLIBC_2.2.5\n",
        "                 U fmal@GLIBC_2.2.5\n",
        "                 U fmaf64@GLIBC_2.35\n",
        "                 U f32fmaf64@GLIBC_2.35\n",
        "                 U __fma_finite@GLIBC_2.15\n",
    ]
    for bad in bad_syms:
        try:
            inspect_symbols_text(bad)
        except ValueError:
            continue
        raise RuntimeError(f"Negative symbol control was erroneously accepted: {bad!r}")

    print(
        f"Controls OK ({len(bad_snippets)} disassembly + {len(bad_syms)} symbol-table FMA negative controls rejected, fmax/fmaxnm accepted)"
    )


def main():
    if sys.argv[1:] == ["--test"]:
        run_self_tests()
        return
    if len(sys.argv) < 2:
        sys.exit("Usage: audit_fma.py <binary> [objdump] [nm]  OR  audit_fma.py --test")
    p = Path(sys.argv[1]).resolve(strict=True)
    print("sha256", hashlib.sha256(p.read_bytes()).hexdigest())
    objdump = sys.argv[2] if len(sys.argv) > 2 else os.environ.get("OBJDUMP", "objdump")
    nm_cmd = sys.argv[3] if len(sys.argv) > 3 else os.environ.get("NM", "nm")
    out = subprocess.run(
        [objdump, "-d", "--no-show-raw-insn", str(p)],
        text=True,
        stdout=subprocess.PIPE,
        check=True,
    )
    inspect(out.stdout)
    run_nm_check(p, nm_cmd=nm_cmd)


if __name__ == "__main__":
    main()
