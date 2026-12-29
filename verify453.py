#!/usr/bin/env python3
"""Independent verifier for the Erdős #453 census package.

Does not use census453.c. It
  * sieves primes itself and recomputes the census by a plain direct scan
    (every i, no block skipping) for n <= 100000, comparing the good count
    3127, the largest least witness 2124 at n=91423, and the first good
    primes with OEIS A028388 (5, 11, 17, 29, 37, 41, 53, ...);
  * parses results.txt and checks the claimed checkpoints, total,
    largest good index/prime and the least-witness record list for
    internal consistency (strictly increasing records ending at the
    claimed maximum, checkpoint counts increasing to the total);
  * runs a negative control: a tampered checkpoint count must be caught.
The full census to 4*10^8 is reproduced by rerunning census453.c
(see README.md); this script is the independent small-range check.
Prints PASS on success.
"""
import os
import re
import sys

EXPECTED = {100000: 3127, 1000000: 14450, 10000000: 64561,
            100000000: 296888}  # prior frontier, reproduced as control
# filled from the 4*10^8 run (see results.txt)
EXPECTED_4E8 = 750039
LARGEST_GOOD = (399970571, 8735360497)
MAX_WITNESS = 580073


def primes_upto(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i::i] = b"\x00" * ((limit - i * i) // i + 1)
    return [i for i, v in enumerate(sieve) if v]


def brute_census(nmax):
    # primes up to p_{2*nmax}; Rosser bound for the limit
    import math
    m = 2 * nmax
    lim = int(m * (math.log(m) + math.log(math.log(m)))) + 100
    p = [0] + primes_upto(lim)  # 1-indexed
    assert len(p) > m
    good = []
    maxw, argmax = 0, None
    records = []
    for n in range(2, nmax + 1):
        pn2 = p[n] * p[n]
        wit = 0
        for i in range(1, n):
            if p[n - i] * p[n + i] > pn2:
                wit = i
                break
        if wit == 0:
            good.append(n)
        elif wit > maxw:
            maxw, argmax = wit, n
            records.append((n, wit))
    return good, maxw, argmax, records, p


def check_results(text, expected_4e8, quiet=False):
    ok = True
    for n, c in EXPECTED.items():
        pat = rf"checkpoint n<={n} good_cum={c}\b"
        if not re.search(pat, text):
            if not quiet: print(f"FAIL checkpoint {n} != {c}")
            ok = False
    if expected_4e8 is not None:
        if not re.search(rf"checkpoint n<=400000000 good_cum={expected_4e8}\b", text):
            if not quiet: print("FAIL 4e8 checkpoint")
            ok = False
        if not re.search(rf"total_good\(2\.\.N\)={expected_4e8}\b", text):
            if not quiet: print("FAIL total")
            ok = False
    recs = [(int(a), int(b)) for a, b in re.findall(r"^REC (\d+) (\d+)$", text, re.M)]
    if not recs or any(recs[k][1] >= recs[k + 1][1] for k in range(len(recs) - 1)):
        if not quiet: print("FAIL records not strictly increasing")
        ok = False
    if any(recs[k][0] >= recs[k + 1][0] for k in range(len(recs) - 1)):
        if not quiet: print("FAIL record n not increasing")
        ok = False
    return ok, recs


def main():
    good, maxw, argmax, records, p = brute_census(100000)
    assert len(good) == 3127, len(good)
    assert (maxw, argmax) == (2124, 91423), (maxw, argmax)
    first_good_primes = [p[n] for n in good[:7]]
    assert first_good_primes == [5, 11, 17, 29, 37, 41, 53], first_good_primes
    print(f"brute n<=100000: good={len(good)} maxw={maxw} at n={argmax} "
          f"first good primes={first_good_primes}")
    here = os.path.dirname(os.path.abspath(__file__))
    text = open(os.path.join(here, "results.txt")).read()
    ok, recs = check_results(text, EXPECTED_4E8)
    assert ok
    # records from the brute range must be a prefix of the claimed records
    assert recs[:len(records)] == records, (recs[:len(records)], records)
    if MAX_WITNESS is not None:
        assert recs[-1][1] == MAX_WITNESS, recs[-1]
    if LARGEST_GOOD is not None:
        assert f"largest_good n={LARGEST_GOOD[0]} p={LARGEST_GOOD[1]}" in text
    # negative control: tampering must be caught
    bad = text.replace("good_cum=296888", "good_cum=296889", 1)
    ok_bad, _ = check_results(bad, EXPECTED_4E8, quiet=True)
    assert not ok_bad
    print(f"records={len(recs)} last={recs[-1]} negative control caught")
    print("PASS")


if __name__ == "__main__":
    main()
