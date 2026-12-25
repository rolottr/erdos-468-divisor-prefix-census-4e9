#!/usr/bin/env python3
"""Erdos Problem #468: deterministic verifier for the dual-verified exact census
of divisor-prefix debut counts a(n) = |D_n \ union_{m<n} D_m| (OEIS A387502)
for all 1 <= n <= 4 * 10^9 (4x past the Dec 23, 2026 10^9 frontier).

Python 3.9+ standard library only (< 1 s). Checks performed:
  1. SHA-256 integrity of all archived result files against results.json.
  2. Exact bit-for-bit agreement between independent C Implementations A
     (Lemma 2 two-sweep, 2M blocks, 1 MiB slabs) and B (explicit factorization
     and sorted divisor lists, 1.5M blocks, 512 KiB slabs) at every checkpoint
     (10^4, 10^5, 10^6, 10^7, 10^8, 10^9, 2e9, 3e9, 4e9), including 64-hex-digit
     byte-stream SHA-256 digests, U(x), Z(x), Z_p(x), pi(x), RECORDS, and HIST.
  3. Exact histogram conservation laws at N = 4 * 10^9:
       sum(hist[v]) == N, sum(v * hist[v]) == U(N), hist[0] == Z(N).
  4. Exact baseline reproduction of jartox11 (Dec 23, 2026) at N = 10^9:
       SHA-256 = ccd40bd439d7cb474907f6b5524534d12fd6b814f55c8bea36c25997a144f0c6,
       U = 776,649,757, Z = 555,640,762, max = 68 @ 563,603,040, max_sum = 5,079,674,879.
  5. Complete from-scratch pure-Python computation of a(1..10,000) directly from
     the literal definition of D_n (no Lemma 1 shortcut), verifying every term
     against run4e9_a_first10000.txt (OEIS A387502) and exact SHA-256 at N=10^4.

Options:
  --self-test        plant 6 direction-aware faults in child processes; each
                     must exit 10 + VIOLATION:, positive control 0 + CONTROL_OK.
  --emit-constants F write constants.json binding README markers.
  --doc FILE         with --emit-constants, filter to markers used in FILE.
"""
import argparse
import hashlib
import json
import math
import os
import re
import subprocess
import sys

EXIT_VIOLATION = 10
EXIT_FAIL = 1
HERE = os.path.dirname(os.path.abspath(__file__))

# Exact jartox11 Dec 23, 2026 10^9 baseline (verified independently on EPAD ty4w37)
BASELINE_1E9_SHA = "ccd40bd439d7cb474907f6b5524534d12fd6b814f55c8bea36c25997a144f0c6"
BASELINE_1E9_U = 776649757
BASELINE_1E9_Z = 555640762
BASELINE_1E9_MAX_A = 68
BASELINE_1E9_MAX_N = 563603040
BASELINE_1E9_MAX_SUM = 5079674879

_OVERRIDE = {}


class CheckError(Exception):
    pass


def fail(msg):
    raise CheckError(msg)


def read_text(path):
    if path in _OVERRIDE:
        return _OVERRIDE[path]
    with open(path, "r", encoding="utf-8") as fh:
        return fh.read()


def sha256_text(text):
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def parse_summary(text):
    ckpts = {}
    final = None
    records = None
    hist = None
    for line in text.splitlines():
        s = line.strip()
        if not s:
            continue
        parts = s.split("\t")
        tag = parts[0]
        if tag in ("ckpt", "FINAL"):
            rec = {}
            for tok in parts[1:]:
                k, v = tok.split("=", 1)
                rec[k] = v if k == "sha256" else int(v)
            if tag == "ckpt":
                ckpts[rec["N"]] = rec
            else:
                final = rec
        elif tag == "RECORDS":
            records = [(int(a), int(b)) for a, b in (tok.split(":") for tok in parts[1].split(",") if tok)]
        elif tag == "HIST":
            hist = {int(a): int(b) for a, b in (tok.split(":") for tok in parts[1].split(",") if tok)}
    if final is None or records is None or hist is None:
        fail("incomplete summary file")
    return {"ckpts": ckpts, "final": final, "records": records, "hist": hist}


def scratch_10000():
    """Compute a(1..10,000) directly from literal definition of D_n in pure Python."""
    N = 10000
    seen = set()
    a = bytearray(N)
    U = 0
    Z = 1  # a(1) = 0
    Zp = 0
    pi_cnt = 0
    for n in range(2, N + 1):
        # Collect all divisors > 1 directly
        small, large = [], []
        r = math.isqrt(n)
        for d in range(2, r + 1):
            if n % d == 0:
                small.append(d)
                q = n // d
                if q != d:
                    large.append(q)
        divs = small + large[::-1] + [n]
        is_p = (len(divs) == 1)
        acc = 0
        debuts = 0
        for d in divs:
            acc += d
            if acc not in seen:
                seen.add(acc)
                debuts += 1
        a[n - 1] = debuts
        U += debuts
        if debuts == 0:
            Z += 1
        if is_p:
            pi_cnt += 1
            if debuts == 0:
                Zp += 1
    sha = hashlib.sha256(bytes(a)).hexdigest()
    return {
        "bytes": a,
        "U": U,
        "Z": Z,
        "Zp": Zp,
        "pi": pi_cnt,
        "sha256": sha,
    }


def main_check(_opts):
    p_res = os.path.join(HERE, "results.json")
    p_sa = os.path.join(HERE, "results", "run4e9_a_summary.txt")
    p_sb = os.path.join(HERE, "results", "run4e9_b_summary.txt")
    p_f10k = os.path.join(HERE, "results", "run4e9_a_first10000.txt")

    res = json.loads(read_text(p_res))
    t_sa = read_text(p_sa)
    t_sb = read_text(p_sb)
    t_f10k = read_text(p_f10k)

    # 1. Check SHA-256 digests
    for key, txt in [
        ("summary_a_sha256", t_sa),
        ("summary_b_sha256", t_sb),
        ("first10000_sha256", t_f10k),
    ]:
        got = sha256_text(txt)
        if got != res[key]:
            fail("%s mismatch: got %s != expected %s" % (key, got, res[key]))

    sa = parse_summary(t_sa)
    sb = parse_summary(t_sb)

    # 2. Exact A/B agreement at every checkpoint and FINAL
    expected_ckpts = [10000, 100000, 1000000, 10000000, 100000000, 1000000000, 2000000000, 3000000000, 4000000000]
    for ck in expected_ckpts:
        if ck not in sa["ckpts"] or ck not in sb["ckpts"]:
            fail("missing checkpoint %d" % ck)
        ca, cb = sa["ckpts"][ck], sb["ckpts"][ck]
        for fld in ("U", "Z", "Zp", "pi", "max_a", "max_n", "sha256"):
            if ca[fld] != cb[fld]:
                fail("A/B disagreement at ckpt %d on %s: A=%r vs B=%r" % (ck, fld, ca[fld], cb[fld]))

    fa, fb = sa["final"], sb["final"]
    for fld in ("N", "U", "Z", "Zp", "pi", "max_a", "max_n", "max_sum", "sha256"):
        if fa[fld] != fb[fld]:
            fail("A/B FINAL disagreement on %s: A=%r vs B=%r" % (fld, fa[fld], fb[fld]))
    if sa["records"] != sb["records"]:
        fail("A/B RECORDS disagreement")
    if sa["hist"] != sb["hist"]:
        fail("A/B HIST disagreement")

    # 3. Verify results.json matches FINAL
    if fa["N"] != 4_000_000_000 or fa["N"] != res["N"]:
        fail("FINAL N=%d != expected 4e9" % fa["N"])
    for fld in ("U", "Z", "Zp", "pi", "max_a", "max_n", "max_sum"):
        if fa[fld] != res[fld]:
            fail("results.json %s mismatch: %d != %d" % (fld, fa[fld], res[fld]))
    if fa["sha256"] != res["stream_sha256_4e9"]:
        fail("results.json stream_sha256_4e9 mismatch")

    # 4. Histogram conservation laws
    h = sa["hist"]
    if sum(h.values()) != fa["N"]:
        fail("sum(hist) = %d != N = %d" % (sum(h.values()), fa["N"]))
    if sum(v * c for v, c in h.items()) != fa["U"]:
        fail("sum(v*hist[v]) = %d != U = %d" % (sum(v * c for v, c in h.items()), fa["U"]))
    if h.get(0, -1) != fa["Z"]:
        fail("hist[0] = %d != Z = %d" % (h.get(0, -1), fa["Z"]))
    if max(v for v, c in h.items() if c > 0) != fa["max_a"]:
        fail("max nonzero hist key != max_a")

    # 5. Exact jartox11 10^9 baseline reproduction
    c1e9 = sa["ckpts"][1000000000]
    if c1e9["sha256"] != BASELINE_1E9_SHA:
        fail("10^9 baseline sha256 mismatch: %s != %s" % (c1e9["sha256"], BASELINE_1E9_SHA))
    if c1e9["U"] != BASELINE_1E9_U or c1e9["Z"] != BASELINE_1E9_Z:
        fail("10^9 baseline U/Z mismatch")
    if c1e9["max_a"] != BASELINE_1E9_MAX_A or c1e9["max_n"] != BASELINE_1E9_MAX_N:
        fail("10^9 baseline max mismatch")
    if c1e9["max_sum"] != BASELINE_1E9_MAX_SUM:
        fail("10^9 baseline max_sum mismatch: %d != %d" % (c1e9["max_sum"], BASELINE_1E9_MAX_SUM))

    # 6. Check new records strictly exceed 10^9 frontier
    new_recs = [(n, v) for n, v in sa["records"] if n > 1_000_000_000]
    if not new_recs or new_recs[-1][1] <= BASELINE_1E9_MAX_A:
        fail("no new record > %d above 10^9" % BASELINE_1E9_MAX_A)

    # 7. From-scratch literal definition check on 1..10,000
    sc = scratch_10000()
    c10k = sa["ckpts"][10000]
    if sc["sha256"] != c10k["sha256"]:
        fail("from-scratch 10^4 sha256 %s != archived %s" % (sc["sha256"], c10k["sha256"]))
    if sc["U"] != c10k["U"] or sc["Z"] != c10k["Z"] or sc["Zp"] != c10k["Zp"] or sc["pi"] != c10k["pi"]:
        fail("from-scratch 10^4 stats mismatch")
    lines = [ln.strip() for ln in t_f10k.splitlines() if ln.strip()]
    if len(lines) != 10000:
        fail("first10000 has %d lines != 10000" % len(lines))
    for idx, ln in enumerate(lines):
        n_s, a_s = ln.split()
        if int(n_s) != idx + 1 or int(a_s) != sc["bytes"][idx]:
            fail("first10000 mismatch at n=%d: file=%s vs scratch=%d" % (idx + 1, a_s, sc["bytes"][idx]))

    return {
        "final": fa,
        "ckpts": sa["ckpts"],
        "records": sa["records"],
        "new_recs": new_recs,
        "summary_a_sha256": res["summary_a_sha256"],
        "summary_b_sha256": res["summary_b_sha256"],
        "first10000_sha256": res["first10000_sha256"],
    }


def child(case):
    p_res = os.path.join(HERE, "results.json")
    p_sa = os.path.join(HERE, "results", "run4e9_a_summary.txt")
    p_sb = os.path.join(HERE, "results", "run4e9_b_summary.txt")
    p_f10k = os.path.join(HERE, "results", "run4e9_a_first10000.txt")

    res = json.loads(read_text(p_res))
    t_sa = read_text(p_sa)
    t_sb = read_text(p_sb)
    t_f10k = read_text(p_f10k)

    if case == "mismatch_a_b_sha":
        old_sha = res["stream_sha256_4e9"]
        bad_sha = ("0" if old_sha[0] != "0" else "1") + old_sha[1:]
        t_sb = t_sb.replace(old_sha, bad_sha)
    elif case == "wrong_baseline_1e9":
        bad_sha = "f" + BASELINE_1E9_SHA[1:]
        t_sa = t_sa.replace(BASELINE_1E9_SHA, bad_sha)
        t_sb = t_sb.replace(BASELINE_1E9_SHA, bad_sha)
    elif case == "hist_sum_mismatch":
        t_sa = t_sa.replace("81:1", "81:2")
        t_sb = t_sb.replace("81:1", "81:2")
    elif case == "wrong_first10000":
        t_f10k = t_f10k.replace("12 3\n", "12 4\n", 1)
    elif case == "wrong_new_max_record":
        t_sa = t_sa.replace("max_a=81", "max_a=82")
        t_sb = t_sb.replace("max_a=81", "max_a=82")
        res["max_a"] = 82
    elif case == "tampered_digest":
        res["summary_a_sha256"] = "0" * 64
    elif case != "control":
        fail("unknown self-test case %r" % case)

    if case != "tampered_digest":
        res["summary_a_sha256"] = sha256_text(t_sa)
        res["summary_b_sha256"] = sha256_text(t_sb)
        res["first10000_sha256"] = sha256_text(t_f10k)

    _OVERRIDE[p_res] = json.dumps(res)
    _OVERRIDE[p_sa] = t_sa
    _OVERRIDE[p_sb] = t_sb
    _OVERRIDE[p_f10k] = t_f10k

    try:
        main_check(argparse.Namespace())
    except CheckError as exc:
        print("VIOLATION: %s" % exc)
        return EXIT_VIOLATION
    if case == "control":
        print("CONTROL_OK")
        return 0
    print("planted fault %s was NOT rejected" % case)
    return EXIT_FAIL


def self_test():
    cases = [
        "mismatch_a_b_sha",
        "wrong_baseline_1e9",
        "hist_sum_mismatch",
        "wrong_first10000",
        "wrong_new_max_record",
        "tampered_digest",
    ]
    ok = True
    for c in cases:
        proc = subprocess.run([sys.executable, os.path.abspath(__file__), "--child", c],
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        txt = proc.stdout.decode()
        det = proc.returncode == EXIT_VIOLATION and "VIOLATION:" in txt
        print("%s: %s -> %s" % (c, "detected" if det else "NOT DETECTED",
                                txt.strip().splitlines()[-1] if txt.strip() else ""))
        if not det:
            ok = False
    proc = subprocess.run([sys.executable, os.path.abspath(__file__), "--child", "control"],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    txt = proc.stdout.decode()
    ctrl = proc.returncode == 0 and "CONTROL_OK" in txt
    print("positive control: %s" % ("CONTROL_OK" if ctrl else "FAILED"))
    if not ctrl:
        print(txt)
        ok = False
    if not ok:
        print("SELF-TEST FAILED")
        return EXIT_FAIL
    print("SELF-TEST PASSED: %d planted violations rejected, control accepted" % len(cases))
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--child", default=None, help=argparse.SUPPRESS)
    ap.add_argument("--emit-constants", default=None)
    ap.add_argument("--doc", default=None)
    opts = ap.parse_args(argv)
    if opts.child:
        return child(opts.child)
    if opts.self_test:
        return self_test()
    try:
        out = main_check(opts)
    except CheckError as exc:
        print("FAIL: %s" % exc)
        return EXIT_FAIL

    f = out["final"]
    print("Erdos #468 exact 4*10^9 divisor-prefix debut census verification report")
    print("range: 1 <= n <= %d (4x past Dec 2026 10^9 frontier)" % f["N"])
    print("dual A/B byte-stream SHA-256 (1..4*10^9): %s (exact match)" % f["sha256"])
    print("exact 10^9 baseline match (jartox11): SHA-256=%s U=%d Z=%d max=%d@%d" % (
        BASELINE_1E9_SHA, BASELINE_1E9_U, BASELINE_1E9_Z, BASELINE_1E9_MAX_A, BASELINE_1E9_MAX_N))
    print("4*10^9 totals: U=%d (mean=%.6f), Z=%d (%.4f%%), Z_p=%d / pi=%d (%.4f%%)" % (
        f["U"], f["U"] / f["N"], f["Z"], 100.0 * f["Z"] / f["N"],
        f["Zp"], f["pi"], 100.0 * f["Zp"] / f["pi"]))
    print("new records above 10^9: %r (global max a(%d) = %d)" % (out["new_recs"], f["max_n"], f["max_a"]))
    print("from-scratch literal check on a(1..10,000) / OEIS A387502: exact match")
    print("PASS")

    if opts.emit_constants:
        c2 = out["ckpts"][2000000000]
        c3 = out["ckpts"][3000000000]
        consts = {
            "N_LIMIT": f["N"],
            "U_4E9": f["U"],
            "Z_4E9": f["Z"],
            "ZP_4E9": f["Zp"],
            "PI_4E9": f["pi"],
            "MAX_A_4E9": f["max_a"],
            "MAX_N_4E9": f["max_n"],
            "MAX_SUM_4E9": f["max_sum"],
            "SHA_4E9": f["sha256"],
            "U_2E9": c2["U"],
            "Z_2E9": c2["Z"],
            "SHA_2E9": c2["sha256"],
            "U_3E9": c3["U"],
            "Z_3E9": c3["Z"],
            "SHA_3E9": c3["sha256"],
            "SHA_1E9": BASELINE_1E9_SHA,
            "SUMMARY_A_SHA256": out["summary_a_sha256"],
            "SUMMARY_B_SHA256": out["summary_b_sha256"],
        }
        if opts.doc:
            with open(opts.doc, "r", encoding="utf-8") as fh:
                used = set(re.findall(r"const:([A-Z0-9_]+)", fh.read()))
            consts = {k: v for k, v in consts.items() if k in used}
        consts["script"] = "verify.py"
        consts["script_sha256"] = hashlib.sha256(open(os.path.abspath(__file__), "rb").read()).hexdigest()
        with open(opts.emit_constants, "w", encoding="utf-8") as fh:
            json.dump(consts, fh, indent=1, sort_keys=True)
            fh.write("\n")
        print("constants written to %s" % opts.emit_constants)
    return 0


if __name__ == "__main__":
    sys.exit(main())
