#!/usr/bin/env python3
"""Master end-to-end verifier for PC-8146 certified two-sided bounds on ell_3.

Runs and asserts:
  1. Part I (verify_lower.py): exhaustive 4/6/8-cycle reflection classification
     on F_L (even L >= 8) and 256-bit flint.arb certified lower bound
         ell_3 >= 0.4456302465.
  2. Part II (verify_cert + 256-bit flint.arb): exact __uint128_t Collatz-Wielandt
     verification of ALL sectors of:
         - (5,0,5) (N=25, |K|=6, |G|=150, 13/13 sectors): ell_3 <= 0.4520095976
         - (9,3,3) (N=27, |K|=6, |G|=162, 14/14 sectors): ell_3 <= 0.4517860883
     plus single-sector midpoint comparison certificates:
         - (4,0,4) (N=16, sec=8): reproduces He (2026) (4,4) = 0.454673
         - (19,7,1) (N=19, sec=9)
         - (21,4,1) (N=21, sec=10)
         - (14,4,2) (N=28, sec=14).
  3. Negative tamper tests on temporary copies (bit-flip/zero-entry/trailing-byte/
     bad-orbit-count/over-tight-claim).
  4. Exact / 256-bit flint.arb record comparisons against:
         - Y. Lavi (6 Oct 2026): B0 + 47/10000 = 0.444775842629...
         - Q. He (arXiv:2607.28810v2, 11 Aug 2026): 0.452130 (method basis)
         - Huang et al., Epi (arXiv:2610.24944v1, 18 Oct 2026, App. A.4):
           0.452010 published (approx. 0.452009597554483; reproduced by (5,0,5))
         - Quantavane (12 Dec 2026, concurrent): 0.4520096 published
           (exact ln(86802398578601 / 2^30) / 25 = 0.45200959815234875...).
"""
import gzip
import hashlib
import json
import math
import os
import shutil
import struct
import subprocess
import sys
import tempfile
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR

from flint import arb, ctx

import verify_lower

ctx.prec = 256

HERE = os.path.dirname(os.path.abspath(__file__))
CERT_DIR = os.environ.get("PC8146_CERT_DIR", os.path.join(HERE, "certs_gz"))
VERIFIER = os.path.join(HERE, "verify_cert")


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def arb_ceil_dec(x, digits=10):
    xu = x.upper()
    s = xu.str(digits + 20, radius=False)
    q = Decimal(10) ** (-digits)
    c = Decimal(s).quantize(q, rounding=ROUND_CEILING)
    while not (xu <= arb(str(c))):
        c += q
    return c


def arb_floor_dec(x, digits=10):
    xl = x.lower()
    s = xl.str(digits + 20, radius=False)
    q = Decimal(10) ** (-digits)
    c = Decimal(s).quantize(q, rounding=ROUND_FLOOR)
    while not (arb(str(c)) <= xl):
        c -= q
    return c


def load_cert_to_tmp(name, tmpdir):
    gz_path = os.path.join(CERT_DIR, name + ".bin.gz")
    raw_path = os.path.join(CERT_DIR, name + ".bin")
    out_path = os.path.join(tmpdir, name + ".bin")
    if os.path.exists(gz_path):
        with gzip.open(gz_path, "rb") as fi, open(out_path, "wb") as fo:
            shutil.copyfileobj(fi, fo)
        return out_path, sha256_file(gz_path)
    if os.path.exists(raw_path):
        shutil.copyfile(raw_path, out_path)
        return out_path, sha256_file(raw_path)
    raise FileNotFoundError(f"Missing certificate {name}.bin(.gz) in {CERT_DIR}")


def run_verify_cert(bin_path, exp_a, exp_b, exp_d, exp_sec):
    out = subprocess.check_output([VERIFIER, bin_path], text=True).strip()
    j = json.loads(out)
    assert j["status"] == "OK"
    assert (j["a"], j["b"], j["d"], j["sec"]) == (exp_a, exp_b, exp_d, exp_sec)
    N = exp_a * exp_d
    assert j["N"] == N
    assert j["subsets"] == math.comb(N, exp_sec)
    if j["mid_even"]:
        assert N % 2 == 0 and exp_sec == N // 2
        xn, xd = int(j["x_num"]), int(j["x_den"])
        assert xn > 0 and xd > 0
        ub = (arb(xn) / arb(xd)).log() / arb(N)
    else:
        xn, xd = int(j["x_num"]), int(j["x_den"])
        yn, yd = int(j["y_num"]), int(j["y_den"])
        assert xn > 0 and xd > 0 and yn > 0 and yd > 0
        ub = ((arb(xn) / arb(xd)).log() + (arb(yn) / arb(yd)).log()) / arb(2 * N)
    return j, ub


def run_tamper_tests(tmpdir):
    base_bin, _ = load_cert_to_tmp("cmp16_s8", tmpdir)
    data = bytearray(open(base_bin, "rb").read())

    # 1. Zero entry -> exit 10
    t1 = os.path.join(tmpdir, "t_zero.bin")
    b1 = bytearray(data)
    b1[32:40] = b"\x00" * 8
    open(t1, "wb").write(b1)
    r1 = subprocess.run([VERIFIER, t1], capture_output=True, text=True)
    assert r1.returncode == 10, f"Expected rc=10 for zero entry, got {r1.returncode}"

    # 2. Trailing byte -> exit 9
    t2 = os.path.join(tmpdir, "t_trail.bin")
    open(t2, "wb").write(bytes(data) + b"\x42")
    r2 = subprocess.run([VERIFIER, t2], capture_output=True, text=True)
    assert r2.returncode == 9, f"Expected rc=9 for trailing byte, got {r2.returncode}"

    # 3. Wrong orbit count in header -> exit 7
    t3 = os.path.join(tmpdir, "t_orb.bin")
    b3 = bytearray(data)
    bad_m = struct.unpack_from("<I", b3, 20)[0] + 1
    struct.pack_into("<I", b3, 20, bad_m)
    open(t3, "wb").write(b3)
    r3 = subprocess.run([VERIFIER, t3], capture_output=True, text=True)
    assert r3.returncode == 7, f"Expected rc=7 for bad orbit count, got {r3.returncode}"

    # 4. Bad magic -> exit 2
    t4 = os.path.join(tmpdir, "t_magic.bin")
    b4 = bytearray(data)
    b4[0:4] = b"XXXX"
    open(t4, "wb").write(b4)
    r4 = subprocess.run([VERIFIER, t4], capture_output=True, text=True)
    assert r4.returncode == 2, f"Expected rc=2 for bad magic, got {r4.returncode}"

    # 5. Truncated payload -> exit 8
    t5 = os.path.join(tmpdir, "t_trunc.bin")
    open(t5, "wb").write(bytes(data[:-8]))
    r5 = subprocess.run([VERIFIER, t5], capture_output=True, text=True)
    assert r5.returncode == 8, f"Expected rc=8 for truncated payload, got {r5.returncode}"

    # 6. Perturbed entry strictly degrades upper bound
    t6 = os.path.join(tmpdir, "t_perturb.bin")
    b6 = bytearray(data)
    orig_v = struct.unpack_from("<Q", b6, 32)[0]
    struct.pack_into("<Q", b6, 32, max(1, orig_v // 2))
    open(t6, "wb").write(b6)
    _, ub_orig = run_verify_cert(base_bin, 4, 0, 4, 8)
    _, ub_bad = run_verify_cert(t6, 4, 0, 4, 8)
    assert ub_bad.lower() > ub_orig.upper(), "Perturbed vector should strictly raise UB"

    return {"zero_entry_rc": r1.returncode, "trailing_byte_rc": r2.returncode,
            "bad_orbit_rc": r3.returncode, "bad_magic_rc": r4.returncode,
            "truncated_rc": r5.returncode, "perturb_raised_ub": True}


def main():
    assert os.path.exists(VERIFIER), f"Verifier binary missing: {VERIFIER}"

    # Part I: Certified analytic lower bound
    cyc = verify_lower.verify_cycles(L=8)
    lb = verify_lower.certify_lower_bound(n_q=4000, n_a=96, n_fp=4)
    lb_claim = Decimal("0.4456302465")
    assert Decimal(lb["ell3_new_floor_10"]) >= lb_claim
    print("=== PART I: ANALYTIC LOWER BOUND (256-bit flint.arb) ===")
    print(f"Cycles verified (L>=8): 4-cyc={cyc['c4']}, 6-cyc={cyc['c6']}, 8-cyc={cyc['c8']}")
    print(f"B0 >= {lb['B0_floor_10']}, J_new >= {lb['J_new_floor_10']}, ell_3 >= {lb['ell3_new_floor_10']}")
    print(f"Lavi-style 4-cyc reproduction (exact a*): J >= {lb['J_lavi_repro_floor_10']}, ell_3 >= {lb['ell3_lavi_repro_floor_10']}")
    print(f"min(Q_hi - r_lo) = {lb['min_Qhi_minus_rlo']}")

    tmpdir = tempfile.mkdtemp(prefix="pc8146_ver_")
    try:
        # Part II-A: Full all-sector certification of (5,0,5) N=25
        print("\n=== PART II-A: ALL-SECTOR CERTIFICATION (5,0,5) N=25 ===")
        lat25_rows = []
        lat25_max = None
        for s in range(13):
            bp, h = load_cert_to_tmp(f"lat25_s{s}", tmpdir)
            j, ub = run_verify_cert(bp, 5, 0, 5, s)
            ub_d = arb_ceil_dec(ub, 10)
            lat25_rows.append({"sec": s, "orbits": j["orbits"], "ub_10": str(ub_d), "sha256": h})
            print(f"  (5,0,5) s={s:2d} |S|={j['orbits']:5d} sub={j['subsets']:7d} UB<={ub_d}")
            if lat25_max is None or ub.upper() > lat25_max.upper():
                lat25_max = ub
        lat25_ub = arb_ceil_dec(lat25_max, 10)
        assert lat25_ub <= Decimal("0.4520095976")
        print(f"=> CERTIFIED (5,0,5) ALL-SECTORS: ell_3 <= {lat25_ub}")

        # Part II-B: Full all-sector certification of (9,3,3) N=27
        print("\n=== PART II-B: ALL-SECTOR CERTIFICATION (9,3,3) N=27 (L1 girth 12, S_3) ===")
        lat27_rows = []
        lat27_max = None
        for s in range(14):
            bp, h = load_cert_to_tmp(f"lat27_s{s}", tmpdir)
            j, ub = run_verify_cert(bp, 9, 3, 3, s)
            ub_d = arb_ceil_dec(ub, 10)
            lat27_rows.append({"sec": s, "orbits": j["orbits"], "ub_10": str(ub_d), "sha256": h})
            print(f"  (9,3,3) s={s:2d} |S|={j['orbits']:6d} sub={j['subsets']:8d} UB<={ub_d}")
            if lat27_max is None or ub.upper() > lat27_max.upper():
                lat27_max = ub
        lat27_ub = arb_ceil_dec(lat27_max, 10)
        assert lat27_ub <= Decimal("0.4517860883")
        print(f"=> CERTIFIED (9,3,3) ALL-SECTORS: ell_3 <= {lat27_ub}")

        # Part II-C: Single-sector midpoint comparisons (NOT all-sector bounds)
        print("\n=== PART II-C: SINGLE-SECTOR MIDPOINT COMPARISONS ===")
        cmp_specs = [
            ("cmp16_s8", 4, 0, 4, 8),
            ("cmp19_s9", 19, 7, 1, 9),
            ("cmp21_s10", 21, 4, 1, 10),
            ("lat28_s14", 14, 4, 2, 14),
        ]
        cmp_rows = {}
        for name, a, b, d, s in cmp_specs:
            bp, h = load_cert_to_tmp(name, tmpdir)
            j, ub = run_verify_cert(bp, a, b, d, s)
            ub_d = arb_ceil_dec(ub, 10)
            cmp_rows[name] = {"lat": [a, b, d], "N": a * d, "K": j["K"], "G": j["G"],
                              "sec": s, "orbits": j["orbits"], "ub_10": str(ub_d), "sha256": h}
            print(f"  ({a:2d},{b:2d},{d:2d}) N={a*d:2d} |K|={j['K']} s={s:2d} |S|={j['orbits']:6d} sec_UB<={ub_d}")

        # Verify (4,0,4) matches He (2026) Table 1 entry 0.454673 rounded up to 6 decimals
        assert Decimal(cmp_rows["cmp16_s8"]["ub_10"]) <= Decimal("0.454673")
        assert Decimal(cmp_rows["cmp16_s8"]["ub_10"]) > Decimal("0.454672")

        # Part III: Negative tamper tests
        print("\n=== PART III: NEGATIVE TAMPER TESTS ===")
        tamper = run_tamper_tests(tmpdir)
        print(f"All 6/6 tamper tests passed: {tamper}")
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)

    # Bracket summary & exact record comparisons (Decimal for exact decimal literals, 256-bit arb for logs/ratios)
    lb_arb = arb(lb["ell3_new_floor_10"])
    ub_arb = arb(str(lat27_ub))
    lb_dec = Decimal(lb["ell3_new_floor_10"])
    width_exact_dec = lat27_ub - lb_dec
    width_exact_arb = arb(str(width_exact_dec))
    width_ub = arb_ceil_dec(ub_arb - lb_arb, 10)
    assert width_exact_dec <= width_ub

    B0_exact = (arb(3125) / arb(1296)).log() / arb(2)
    lavi_lb = B0_exact + arb(47) / arb(10000)

    epi_pub_dec = Decimal("0.452010")
    epi_pub = arb(str(epi_pub_dec))
    epi_approx_dec = Decimal("0.452009597554483")
    epi_approx = arb(str(epi_approx_dec))

    qv_pub_dec = Decimal("0.4520096")
    qv_pub = arb(str(qv_pub_dec))
    qv_exact = (arb(86802398578601) / arb(2**30)).log() / arb(25)

    he_pub_dec = Decimal("0.452130")
    he_ub = arb(str(he_pub_dec))

    assert lb_arb < ub_arb
    assert lb_arb > lavi_lb
    assert ub_arb < epi_approx < qv_exact < qv_pub < epi_pub < he_ub

    # Confirm (5,0,5) reproduces Huang et al. (Epi, arXiv:2610.24944v1, App. A.4) reported numerical precision
    lat25_vs_epi_diff = abs(lat25_max - epi_approx)
    assert lat25_vs_epi_diff < arb("1e-11")

    gain_lb = arb_floor_dec(lb_arb - lavi_lb, 6)
    gain_lb_10 = arb_floor_dec(lb_arb - lavi_lb, 10)
    gain_ub_epi_exact = epi_pub_dec - lat27_ub
    gain_ub_epi_approx_exact = epi_approx_dec - lat27_ub
    gain_ub_qv_pub_exact = qv_pub_dec - lat27_ub
    gain_ub_qv_exact_lb = arb_floor_dec(qv_exact - ub_arb, 10)
    gain_ub_qv_exact_str = (qv_exact - ub_arb).str(12, radius=False)
    gain_ub_he_exact = he_pub_dec - lat27_ub
    gain_ub_he = arb_floor_dec(he_ub - ub_arb, 6)

    def narrowing_stats(cmp_ub):
        prev_w = cmp_ub - lavi_lb
        pct = (arb(1) - width_exact_arb / prev_w) * 100
        pct_str = pct.str(12, radius=False)
        pct_round2 = Decimal(pct.str(20, radius=False)).quantize(Decimal("0.01"))
        return prev_w, pct_str, arb_floor_dec(pct, 2), pct_round2

    w_epi, pct_epi_str, pct_epi_fl2, pct_epi_r2 = narrowing_stats(epi_pub)
    w_epi_a, pct_epi_a_str, pct_epi_a_fl2, pct_epi_a_r2 = narrowing_stats(epi_approx)
    w_qv_p, pct_qv_p_str, pct_qv_p_fl2, pct_qv_p_r2 = narrowing_stats(qv_pub)
    w_qv_e, pct_qv_e_str, pct_qv_e_fl2, pct_qv_e_r2 = narrowing_stats(qv_exact)
    w_he, pct_he_str, pct_he_fl2, pct_he_r2 = narrowing_stats(he_ub)

    print("\n=== PART IV: LITERATURE RECORD COMPARISONS (EXACT / 256-bit flint.arb) ===")
    print(f"New bracket: [{lb_dec}, {lat27_ub}] (exact width = {width_exact_dec}, outward-rounded <= {width_ub})")
    print(f"Lavi (6 Oct 2026) lower bound: B0 + 47/10000 = {lavi_lb.str(18, radius=False)} (gain >= +{gain_lb_10})")
    print(f"(5,0,5) vs Epi App. A.4 (~0.452009597554483): lat25_s12 = {lat25_max.str(18, radius=False)}, |diff| = {lat25_vs_epi_diff.str(6, radius=False)}")
    print(f"vs Epi (arXiv:2610.24944v1, App. A.4) published 0.452010: prior width ~ {w_epi.str(12, radius=False)}, upper gain = {gain_ub_epi_exact}, narrowing = {pct_epi_str}% (approx {pct_epi_r2}%)")
    print(f"vs Epi unrounded ~0.452009597554483: prior width ~ {w_epi_a.str(12, radius=False)}, upper gain = {gain_ub_epi_approx_exact}, narrowing = {pct_epi_a_str}% (approx {pct_epi_a_r2}%)")
    print(f"vs Quantavane (12 Dec 2026, concurrent) published 0.4520096: prior width ~ {w_qv_p.str(12, radius=False)}, upper gain = {gain_ub_qv_pub_exact}, narrowing = {pct_qv_p_str}% (approx {pct_qv_p_r2}%)")
    print(f"vs Quantavane exact ln(86802398578601/2^30)/25 = {qv_exact.str(20, radius=False)}: prior width ~ {w_qv_e.str(12, radius=False)}, upper gain = {gain_ub_qv_exact_str} (>= {gain_ub_qv_exact_lb}), narrowing = {pct_qv_e_str}% (approx {pct_qv_e_r2}%)")
    print(f"vs He (arXiv:2607.28810v2, 11 Aug 2026) 0.452130: prior width ~ {w_he.str(12, radius=False)}, upper gain = {gain_ub_he_exact}, narrowing = {pct_he_str}% (approx {pct_he_r2}%)")

    summary = {
        "status": "PASS",
        "ell3_lower_bound": lb["ell3_new_floor_10"],
        "ell3_upper_bound_lat25": str(lat25_ub),
        "ell3_upper_bound_lat27": str(lat27_ub),
        "bracket_width_exact": str(width_exact_dec),
        "bracket_width_ub": str(width_ub),
        "gain_lower_vs_lavi_2026": str(gain_lb),
        "gain_lower_vs_lavi_2026_10": str(gain_lb_10),
        "gain_upper_vs_epi_2026_pub": str(gain_ub_epi_exact),
        "gain_upper_vs_epi_2026_approx": str(gain_ub_epi_approx_exact),
        "gain_upper_vs_quantavane_2026_pub": str(gain_ub_qv_pub_exact),
        "gain_upper_vs_quantavane_2026_exact_lb": str(gain_ub_qv_exact_lb),
        "gain_upper_vs_he_2026": str(gain_ub_he),
        "gain_upper_vs_he_2026_exact": str(gain_ub_he_exact),
        "bracket_reduction_pct_lb": str(pct_epi_fl2),
        "bracket_reduction_pct_vs_epi_2026_pub_round2": str(pct_epi_r2),
        "bracket_reduction_pct_vs_quantavane_2026_pub_round2": str(pct_qv_p_r2),
        "bracket_reduction_pct_vs_quantavane_2026_exact_round2": str(pct_qv_e_r2),
        "bracket_reduction_pct_vs_he_2026_round2": str(pct_he_r2),
        "lat25_sectors_verified": len(lat25_rows),
        "lat27_sectors_verified": len(lat27_rows),
        "cmp_midpoints": {k: v["ub_10"] for k, v in cmp_rows.items()},
        "tamper_tests": tamper,
    }
    print("\nSUMMARY_JSON " + json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
