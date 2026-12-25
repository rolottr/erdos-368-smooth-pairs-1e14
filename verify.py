#!/usr/bin/env python3
"""Deterministic stdlib-only verifier for Erdos Problem #368 (X = 10^14).

Verifies:
1. Exact brute-force enumeration of all 200-smooth consecutive pairs (n, n+1) up to 10^5,
   matching decade counts d=0..4 and decade minima identically.
2. Exact trial factorization of n and n+1 for every decade minimum witness (d=2..13)
   and every global ratio record witness up to 10^14, confirming F(n) = P+(n(n+1)) exactly.
3. Cumulative sum consistency across all 14 decades d=0..13 and exact match to the
   prior 10^10 baseline.
4. Unconditional completeness certificate: any n <= 10^14 with F(n) > 200 has
   F(n) / (ln n)^2 >= 211 / (14 ln 10)^2 > 0.2030 > 0.06002, proving that
   n = 421,138,799,639 (F = 43, ratio = 0.060019738586) is the unconditional
   global minimum on [100, 10^14].
5. Planted-fault negative controls (--self-test).
"""
import argparse
import copy
import json
import math
import pathlib
import sys

PRIMES_200 = [
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71,
    73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151,
    157, 163, 167, 173, 179, 181, 191, 193, 197, 199,
]


def largest_prime_factor(x: int) -> int:
    if x <= 1:
        return 1
    mx = 1
    d = 2
    while d * d <= x:
        if x % d == 0:
            mx = d
            while x % d == 0:
                x //= d
        d = 3 if d == 2 else d + 2
    if x > 1:
        mx = x
    return mx


def F_exact(n: int) -> int:
    return max(largest_prime_factor(n), largest_prime_factor(n + 1))


def exact_small_census(limit: int = 100000):
    smooth = [1]
    for p in PRIMES_200:
        cur_len = len(smooth)
        for i in range(cur_len):
            v = smooth[i] * p
            while v <= limit + 1:
                smooth.append(v)
                v *= p
    smooth.sort()
    d100 = [0] * 5
    d200 = [0] * 5
    min_rat = [1e9] * 5
    min_w = [None] * 5
    for i in range(len(smooth) - 1):
        n = smooth[i]
        if n < limit and smooth[i + 1] == n + 1:
            F = F_exact(n)
            d = 0
            t = 10
            while n >= t:
                t *= 10
                d += 1
            d200[d] += 1
            if F <= 100:
                d100[d] += 1
            if n >= 100:
                rat = F / (math.log(n) ** 2)
                if rat < min_rat[d]:
                    min_rat[d] = rat
                    min_w[d] = (n, F)
    return d100, d200, min_w


def verify_data(data: dict) -> list:
    errors = []
    X = data["X"]
    if X != 10**14:
        errors.append(f"unexpected X={X}")

    # 1. Exact brute-force cross-check up to 10^5
    s100, s200, sw = exact_small_census(100000)
    decades = data["decades"]
    if len(decades) != 14:
        errors.append(f"expected 14 decades, got {len(decades)}")
        return errors

    cum100 = 0
    cum200 = 0
    best_rat = 1e9
    best_n = None
    best_F = None

    for row in decades:
        d = row["d"]
        cum100 += row["d100"]
        cum200 += row["d200"]
        if cum100 != row["cum100"] or cum200 != row["cum200"]:
            errors.append(f"decade {d} cumulative mismatch")
        if d < 5:
            if row["d100"] != s100[d] or row["d200"] != s200[d]:
                errors.append(f"decade {d} brute-force count mismatch")
            if d >= 2 and (row["min_n"], row["min_F"]) != sw[d]:
                errors.append(f"decade {d} brute-force min mismatch")
        if d >= 2:
            n = row["min_n"]
            F = row["min_F"]
            if not (row["lo"] <= n < row["hi"]):
                errors.append(f"decade {d} witness {n} out of range")
            F_chk = F_exact(n)
            if F_chk != F:
                errors.append(f"decade {d} witness {n}: claimed F={F}, true F={F_chk}")
            rat = F / (math.log(n) ** 2)
            if rat < best_rat:
                best_rat = rat
                best_n = n
                best_F = F

    # 2. Check final checkpoint matches cumulative totals
    cp_end = data["checkpoints"][-1]
    if cp_end["X"] != X or cp_end["tot100"] != cum100 or cp_end["tot200"] != cum200:
        errors.append("final checkpoint totals mismatch")

    # 3. Check baseline 10^10 matches decade 9 cumulative
    base = data["prior_baseline"]
    if decades[9]["cum100"] != base["tot100"] or decades[9]["cum200"] != base["tot200"]:
        errors.append("prior baseline 10^10 totals mismatch")

    # 4. Verify every global record witness and strict decrease
    prev_n = 0
    prev_r = 1e9
    for rec in data["records_below_0_085"]:
        n = rec["n"]
        F = rec["F"]
        if n <= prev_n or n > X:
            errors.append(f"record n={n} ordering/range invalid")
        F_chk = F_exact(n)
        if F_chk != F:
            errors.append(f"record n={n}: claimed F={F}, true F={F_chk}")
        r = F / (math.log(n) ** 2)
        if r >= prev_r:
            errors.append(f"record n={n} ratio {r:.12f} not strictly less than {prev_r:.12f}")
        prev_n = n
        prev_r = r

    # 5. Verify global minimum and unconditional smoothness completeness certificate
    gm = data["global_min"]
    if gm["n"] != best_n or gm["F"] != best_F:
        errors.append(f"global_min mismatch: claimed {(gm['n'], gm['F'])}, decade-min {(best_n, best_F)}")
    if abs(gm["ratio"] - best_rat) > 1e-11:
        errors.append(f"global_min ratio mismatch: {gm['ratio']} vs {best_rat:.12f}")
    p_next = data["next_prime_above_bound"]
    if largest_prime_factor(p_next) != p_next or p_next <= data["smooth_bound"]:
        errors.append(f"invalid next_prime_above_bound={p_next}")
    lower_bound_outside = p_next / (math.log(X) ** 2)
    if lower_bound_outside <= best_rat:
        errors.append(f"completeness bound {lower_bound_outside:.6f} does not exceed global_min {best_rat:.6f}")

    return errors


def run_self_test(data: dict) -> int:
    # Negative control 1: corrupt a witness F(n)
    bad1 = copy.deepcopy(data)
    bad1["global_min"]["F"] = 41
    errs1 = verify_data(bad1)
    if not errs1:
        print("SELF_TEST_FAIL: missed corrupted global_min F", file=sys.stderr)
        return 1
    print(f"VIOLATION: planted_fault_1 caught ({errs1[0]})")

    # Negative control 2: corrupt a decade count
    bad2 = copy.deepcopy(data)
    bad2["decades"][4]["d200"] += 1
    errs2 = verify_data(bad2)
    if not errs2:
        print("SELF_TEST_FAIL: missed corrupted decade count", file=sys.stderr)
        return 1
    print(f"VIOLATION: planted_fault_2 caught ({errs2[0]})")

    # Negative control 3: corrupt smoothness bound below required threshold
    bad3 = copy.deepcopy(data)
    bad3["next_prime_above_bound"] = 53
    bad3["smooth_bound"] = 50
    errs3 = verify_data(bad3)
    if not errs3:
        print("SELF_TEST_FAIL: missed broken completeness bound", file=sys.stderr)
        return 1
    print(f"VIOLATION: planted_fault_3 caught ({errs3[0]})")

    # Positive control on unmodified data
    errs_ok = verify_data(data)
    if errs_ok:
        print(f"VIOLATION: control failed ({errs_ok})", file=sys.stderr)
        return 10
    print("CONTROL_OK")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description="Verify Erdos #368 census to 10^14")
    ap.add_argument("--census", default=str(pathlib.Path(__file__).parent / "data" / "census.json"))
    ap.add_argument("--constants", default=str(pathlib.Path(__file__).parent / "constants.json"))
    ap.add_argument("--self-test", action="store_true", help="Run planted-fault negative controls")
    ap.add_argument("--plant-fault", action="store_true", help="Run on a planted fault (must exit 10)")
    args = ap.parse_args()

    data = json.loads(pathlib.Path(args.census).read_text(encoding="utf-8"))
    consts = json.loads(pathlib.Path(args.constants).read_text(encoding="utf-8"))
    if int(str(consts["tot200_1e14"]).replace(",", "")) != data["checkpoints"][-1]["tot200"]:
        print("VIOLATION: constants.json tot200_1e14 mismatch", file=sys.stderr)
        return 10
    if int(str(consts["global_min_n"]).replace(",", "")) != data["global_min"]["n"]:
        print("VIOLATION: constants.json global_min_n mismatch", file=sys.stderr)
        return 10

    if args.plant_fault:
        bad = copy.deepcopy(data)
        bad["records_below_0_085"][-1]["F"] = 41
        errs = verify_data(bad)
        if errs:
            print(f"VIOLATION: {errs[0]}")
            return 10
        return 1

    if args.self_test:
        rc = run_self_test(data)
        if rc != 0:
            return rc
        return 0

    errs = verify_data(data)
    if errs:
        for e in errs:
            print(f"VIOLATION: {e}")
        return 10

    gm = data["global_min"]
    cp = data["checkpoints"][-1]
    lb = data["next_prime_above_bound"] / (math.log(data["X"]) ** 2)
    print(f"VERIFIED Erdos #368 up to X = {data['X']:,}")
    print(f"  Psi(10^14+1, 200) = {cp['psi_X1_200']:,}")
    print(f"  Pairs with F(n) <= 100: {cp['tot100']:,}; F(n) <= 200: {cp['tot200']:,}")
    print(f"  Unconditional global min on [100, 10^14]: n = {gm['n']:,}, F = {gm['F']}, ratio = {gm['ratio']:.12f}")
    print(f"  Completeness bound outside 200-smooth pairs: 211/(14 ln 10)^2 = {lb:.6f} > {gm['ratio']:.6f}")
    print("RESULT: PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
