# Erdős Problem #453: good-prime census to n = 4·10^8

## Claim (finite partial advance; not a solution of #453)

Write `p_n` for the `n`-th prime (`p_1 = 2`). An index `n >= 2` is
*exceptional* (and `p_n` is a classical **good prime**, OEIS A028388) if

    p_n^2 > p_{n-i} * p_{n+i}   for every 1 <= i < n.

For non-exceptional `n`, the *least witness* is the smallest `i` with
`p_{n-i} * p_{n+i} > p_n^2` (equality is impossible). Then:

- there are exactly **750039** exceptional indices `n <= 4·10^8`
  (453151 of them new, in `(10^8, 4·10^8]`);
- checkpoint counts: 3127 (10^5), 14450 (10^6), 64561 (10^7),
  296888 (10^8), 473927 (2·10^8), 750039 (4·10^8);
- the largest exceptional index `<= 4·10^8` is `n = 399970571`,
  `p_n = 8735360497`;
- the largest least witness for `n <= 4·10^8` is **580073**, first at
  `n = 335813465`; the full list of 272 least-witness records is in
  `results.txt`.

This extends the verified census to `10^8` of backlands420 (see Prior
work) by a factor of 4. #453 itself was disproved by Pomerance (1979):
there are infinitely many exceptional `n`. This package is only an
exact finite census; it proves nothing about density (Pomerance's
question whether the good primes have density zero remains open).

## Prior work and credit

- Erdős–Straus asked whether every large `n` has a witness; Selfridge
  conjectured not, and **Pomerance (1979**, *The prime number graph*,
  Math. Comp. 33, 399–408) proved there are infinitely many exceptional
  `n`. The exceptional primes are the good primes of OEIS A028388
  (5, 11, 17, 29, 37, 41, 53, ...).
- **David Balsa** (Erdős Problem a Day submission `hwfei0`, VERIFIED
  2026-12-26) computed the census to `n <= 10^6`: 14450 exceptional
  indices, largest least witness 6605 at `n = 838372`.
- **backlands420** (`backlands420/erdos-453-pomerance-census-1e8`,
  commit 41d3a8e; submission `zpsnrn`, VERIFIED 2026-12-27) extended it
  to `n <= 10^8`: 64561 exceptional to `10^7`, 296888 to `10^8`,
  largest least witness 36265 at `n = 9712133` (to `10^7`) and 252603
  at `n = 98473486` (to `10^8`).

Our program reproduces every one of those figures exactly (all
checkpoint counts and both record maxima with their locations) as a
positive control before the new range is trusted. No code from those
repositories was used; the implementation here is our own, following
the same mathematical outline (exact scan with block skipping).

## Novelty check (2026-12-29)

Checked before computing: Erdős Problem a Day submissions `hwfei0`
and `zpsnrn` for #453; web and GitHub search for an Erdős #453 /
good-prime (A028388) census beyond `n = 10^8` (only the two
repositories above located). Absence of a located source is not proof
none exists; no priority claim is made. Re-checked before submission.

## Method and exactness

`census453.c` (own implementation, OpenMP, standard library only):

1. Segmented sieve (odd-only) generates the first `2N` primes
   (`N = 4·10^8`, so primes up to `p_{8·10^8} = 18054236957`, inside
   Rosser's bound `p_m < m (ln m + ln ln m)`). Only prime gaps
   (`uint16`, computed maximum gap 382) and a checkpoint prime every
   32 indices are stored.
2. Each `n` is scanned with `i` increasing, maintaining `p_{n-i}` and
   `p_{n+i}` exactly from the gaps, comparing with exact `__int128`
   products. The first `i` with `p_{n-i} p_{n+i} > p_n^2` is the
   least witness.
3. If no witness appears in the first `T = 16384` values of `i`, blocks
   are skipped rigorously: for `j` in `(i, i+delta]`,
   `p_{n-j} <= p_{n-i}` and `p_{n+j}` is at most the next stored
   checkpoint prime at or after index `n+i+delta`. The largest `delta`
   whose bound product is `<= p_n^2` is found by binary search, so no
   witness can hide inside a skipped block; endpoint values after a
   jump are refreshed exactly from checkpoints. No heuristic,
   floating-point comparison or prime-gap estimate classifies any `n`.

Measured run (4 threads): sieve 43.2 s, scan 256.7 s, total 299.8 s;
57,855,813,238 direct steps, 1,759,708 block-mode survivors,
1,250,661,539 block jumps. A second complete run with a different
direct-scan threshold (`T = 4096`, hence different block boundaries)
reproduced identical checkpoint counts and the identical 272-record
list. Full output in `results.txt`.

## Reproduce

    gcc -O3 -march=native -fopenmp -o census453 census453.c -lm
    OMP_NUM_THREADS=4 ./census453 400000000 16384
    python3 verify453.py

`verify453.py` (independent, standard library only) recomputes the
census by a plain direct scan for `n <= 100000` (3127 exceptional,
largest least witness 2124 at `n = 91423`, first good primes
5, 11, 17, 29, 37, 41, 53), checks `results.txt` for consistency
against all claimed checkpoints, the total, the largest good prime
and the record list, and runs a tampering negative control. It prints
`PASS`. It does not by itself re-verify the range above `10^5`; that
is the rerun of `census453.c` above (~5 minutes on 4 threads).

## AI disclosure

Prepared by Aleznox with the help of an AI agent (Muse), which wrote
the programs and this text and executed the computations. No external
referee; the verdict, if any, will say what was checked.
